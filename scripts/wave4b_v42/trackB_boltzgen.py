#!/usr/bin/env python3
"""Wave-4B Track B: BoltzGen v0.3.2 Pure-Binder Mode (sfgfp_Hwin.pdb, 0-Cys, 1UBQ FTO Fixed)."""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import yaml
from Bio.PDB import MMCIFParser, PDBIO
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import (  # noqa: E402
    DEFAULT_REF_PDB_DIR,
    deduplicate_ranked_candidates,
    run_1ubq_fto_positive_control,
    score_split_complex_wave4b,
)
from score_bakeoff_filters import compute_charge_and_pi  # noqa: E402

BOLTZGEN_BIN = "<DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen"
BOLTZGEN_CACHE = "<DATA_ROOT>/pd/weights/boltzgen"


def _build_boltzgen_yaml(tmpl: Dict[str, Any], yaml_path: Path) -> Path:
    """Build BoltzGen pure-binder YAML pointing to sfgfp_Hwin.pdb with dynamic 251-aa indices."""
    tot_len = int(tmpl["total_len"])
    tag_idx = [int(x) for x in tmpl["tag_indices_1"]]
    hotspots = ",".join(str(x) for x in tmpl["apical_hotspots_1"])
    # Host indices excluding linkers & tag: 1..(min(linker)-1) and (max(linker)+1)..tot_len
    link_idx = [int(x) for x in tmpl["linker_indices_1"]]
    lo_host_end = min(link_idx) - 1
    hi_host_start = max(link_idx) + 1
    not_binding = f"1..{lo_host_end},{hi_host_start}..{tot_len}"

    spec = {
        "entities": [
            {
                "protein": {
                    "id": "B",
                    "sequence": "94..104",
                }
            },
            {
                "file": {
                    "path": tmpl["pdb_path"],  # Override 3: MUST pass .pdb, NOT .cif!
                    "include": [{"chain": {"id": "A"}}],
                    "binding_types": [
                        {
                            "chain": {
                                "id": "A",
                                "binding": hotspots,
                                "not_binding": not_binding,
                            }
                        }
                    ],
                }
            },
        ]
    }
    yaml_path.parent.mkdir(parents=True, exist_ok=True)
    yaml_path.write_text(yaml.safe_dump(spec, sort_keys=False))
    return yaml_path


def _split_boltzgen_cif(
    cif_path: Path,
    tmpl: Dict[str, Any],
    ab_pdb: Path,
    full_pdb: Path,
) -> int:
    src = MMCIFParser(QUIET=True).get_structure("bg", str(cif_path))[0]
    chains_map = {
        cid: [r for r in src[cid].get_residues() if r.id[0] == " "]
        for cid in src.child_dict
    }
    tot_len = int(tmpl["total_len"])
    # Identify target chain (251 aa) and Catcher chain (94..104 aa) dynamically
    target_res = None
    catcher_res = None
    for cid, rlist in chains_map.items():
        if len(rlist) == tot_len:
            target_res = rlist
        elif 94 <= len(rlist) <= 104:
            catcher_res = rlist
    assert target_res is not None and catcher_res is not None, (
        f"Unexpected chain lengths in {cif_path}: { {k: len(v) for k, v in chains_map.items()} }"
    )

    st_ab = Structure("ab")
    m_ab = Model(0)
    ch_a = Chain("A")
    for i, r in enumerate(catcher_res, 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_a.add(rc)
    ch_b = Chain("B")
    for i, r_idx1 in enumerate(tmpl["tag_indices_1"], 1):
        rc = target_res[r_idx1 - 1].copy()
        rc.id = (" ", i, " ")
        ch_b.add(rc)
    m_ab.add(ch_a)
    m_ab.add(ch_b)
    st_ab.add(m_ab)
    ab_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st_ab)
    io.save(str(ab_pdb))

    st_abc = Structure("abc")
    m_abc = Model(0)
    m_abc.add(ch_a.copy())
    m_abc.add(ch_b.copy())
    ch_c = Chain("C")
    ch_l = Chain("L")
    host_set = set(int(x) for x in tmpl["host_indices_1"])
    link_set = set(int(x) for x in tmpl["linker_indices_1"])
    ci, li = 1, 1
    for r_idx1, r in enumerate(target_res, 1):
        rc = r.copy()
        if r_idx1 in host_set:
            rc.id = (" ", ci, " ")
            ch_c.add(rc)
            ci += 1
        elif r_idx1 in link_set:
            rc.id = (" ", li, " ")
            ch_l.add(rc)
            li += 1
    m_abc.add(ch_c)
    m_abc.add(ch_l)
    st_abc.add(m_abc)
    io.set_structure(st_abc)
    io.save(str(full_pdb))
    return len(catcher_res)


def _collect_boltzgen_cifs(bg_out: Path) -> Tuple[List[Path], Dict[str, Dict[str, Any]]]:
    metrics_by_id: Dict[str, Dict[str, Any]] = {}
    for csv_p in sorted(bg_out.rglob("*metrics*.csv")):
        with csv_p.open() as fh:
            for row in csv.DictReader(fh):
                rid = str(row.get("id") or row.get("design_id") or row.get("name") or "")
                if rid:
                    metrics_by_id[rid] = row

    cifs: List[Path] = []
    final_dir = bg_out / "final_ranked_designs"
    if final_dir.exists():
        refolded = sorted(
            p for p in final_dir.rglob("*.cif")
            if "native" not in p.name.lower() and "before_refolding" not in p.parts
        )
        cifs.extend(refolded or sorted(p for p in final_dir.rglob("*.cif") if "native" not in p.name.lower()))
    if not cifs:
        inv_dir = bg_out / "intermediate_designs_inverse_folded"
        if inv_dir.exists():
            refold_cifs = sorted((inv_dir / "refold_cif").glob("*.cif")) if (inv_dir / "refold_cif").exists() else []
            cifs.extend(refold_cifs or sorted(inv_dir.glob("*.cif")))
    # Deduplicate by resolved path
    seen_p = set()
    uniq_cifs = []
    for p in cifs:
        rp = p.resolve()
        if rp not in seen_p:
            seen_p.add(rp)
            uniq_cifs.append(p)
    return uniq_cifs, metrics_by_id


def run_trackB(h_win_manifest_path: Path, out_root: Path, gpu_device: int = 0, dry_test: bool = False) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    tmpl = json.loads(h_win_manifest_path.read_text())
    yaml_path = _build_boltzgen_yaml(tmpl, out_root / "boltzgen_Hwin_binder.yaml")

    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)

    # Mandatory boltzgen check (Override 3: pass --cache!)
    check_cmd = [BOLTZGEN_BIN, "check", str(yaml_path), "--cache", BOLTZGEN_CACHE]
    subprocess.run(check_cmd, env=env, cwd=str(out_root), check=True)

    bg_out = out_root / ("bg_dry" if dry_test else "bg_run")
    if dry_test:
        if bg_out.exists():
            shutil.rmtree(bg_out)
        n_designs, budget = 1, 1
    else:
        n_designs, budget = 16, 8

    # Check resume in production mode
    done_marker = out_root / ".done_wave4b_trackB"
    cifs, metrics_map = _collect_boltzgen_cifs(bg_out) if bg_out.exists() else ([], {})
    if dry_test or len(cifs) < (1 if dry_test else 5):
        if bg_out.exists() and dry_test:
            shutil.rmtree(bg_out)
        run_cmd = [
            BOLTZGEN_BIN, "run", str(yaml_path),
            "--output", str(bg_out),
            "--protocol", "protein-anything",
            "--num_designs", str(n_designs),
            "--budget", str(budget),
            "--inverse_fold_avoid", "C",
            "--config", "filtering", "filter_cysteine=true",
            "--use_kernels", "false",
            "--devices", "1",
            "--cache", BOLTZGEN_CACHE,
        ]
        subprocess.run(run_cmd, env=env, check=True)
        cifs, metrics_map = _collect_boltzgen_cifs(bg_out)

    assert len(cifs) >= 1, f"BoltzGen produced 0 CIFs in {bg_out}"

    rows: List[Dict[str, Any]] = []
    for idx, cp in enumerate(cifs, 1):
        bid = f"bg_{cp.stem}"
        ab_pdb = out_root / "pdbs" / f"{bid}_ab.pdb"
        full_pdb = out_root / "pdbs" / f"{bid}_full.pdb"
        try:
            lc = _split_boltzgen_cif(cp, tmpl, ab_pdb, full_pdb)
        except AssertionError:
            continue
        sc = score_split_complex_wave4b(ab_pdb, full_pdb, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
        _, pi_val = compute_charge_and_pi(sc["catcher_seq"])
        m_row = metrics_map.get(cp.stem, {})
        bg_iptm = float(m_row.get("design_to_target_iptm", m_row.get("iptm", 0.0)) or 0.0)
        rows.append({
            "design_id": f"bg_{idx:02d}_{cp.stem}",
            "bb_id": bid,
            "track": "TrackB_BoltzGen",
            "variant": "boltzgen_protein_anything",
            "L_c": lc,
            "cif_path": str(cp),
            "bg_iptm": round(bg_iptm, 4),
            "pI": round(pi_val, 2),
            **sc,
        })

    if dry_test:
        r = rows[0]
        ubq_ctrl = run_1ubq_fto_positive_control(DEFAULT_REF_PDB_DIR)
        dry_res = {"boltzgen_1bb": r, "ubq_positive_control": ubq_ctrl}
        (out_root / "dry_test_trackB.json").write_text(json.dumps(dry_res, indent=2) + "\n")
        print("[Track B Dry Test]", json.dumps(dry_res, indent=2), flush=True)
        assert r["cys_count"] == 0, f"Cys leaked in BoltzGen dry test: {r['cys_count']}"
        assert ubq_ctrl["fto_pass"] is False and ubq_ctrl["catcher_max_sym_tm"] >= 0.98
        return 0

    rows.sort(
        key=lambda r: (
            int(r["strict_pass"]),
            int(r["hard_invariant_ok"]),
            int(r["n_contacts_S1"] >= 3 and r["n_contacts_S2"] >= 3),
            r["bg_iptm"],
            r["bb_hbs"],
            -abs(r["tag_bsa_2sided"] - 1950.0),
        ),
        reverse=True,
    )
    (out_root / "trackB_all_scored.json").write_text(json.dumps(rows, indent=2) + "\n")

    eligible = [r for r in rows if r["hard_invariant_ok"]]
    if len(eligible) < 5:
        eligible = [r for r in rows if r["cys_count"] == 0 and r["bad_cn"] == 0 and r["fto_strict_ok"]]
    top5 = deduplicate_ranked_candidates(eligible, k=5)

    (out_root / "trackB_top5.json").write_text(json.dumps(top5, indent=2) + "\n")
    done_marker.write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} total={len(rows)} top5={len(top5)} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Track B COMPLETE] {len(top5)} unique candidates in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h-win-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackB_boltzgen"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_trackB(args.h_win_manifest, args.out_root, gpu_device=args.gpu_device, dry_test=args.dry_test)


if __name__ == "__main__":
    raise SystemExit(main())
