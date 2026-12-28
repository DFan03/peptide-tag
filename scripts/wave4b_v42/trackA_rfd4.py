#!/usr/bin/env python3
"""Wave-4B Track A: Fixed RFD4-Proteina PPI Mode (C_CRDGRP:1, Chain B=Catcher / Chain A=251) + Surface-Only SolubleMPNN."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import yaml
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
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
    score_split_complex_wave4b,
)
from score_bakeoff_filters import MAX_ASA, THREE_TO_ONE, compute_charge_and_pi, parse_structure_atoms  # noqa: E402
from score_wave2_v30 import compute_fast_atom_sasa  # noqa: E402

RFD4_GEN = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
LIGANDMPNN_RUN = "<DATA_ROOT>/pd/tools/LigandMPNN/run.py"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt"
PACKER_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt"
HF_HOME_DEFAULT = "<DATA_ROOT>/hf_cache"


def _build_c_hot_select(tmpl: Dict[str, Any]) -> str:
    """Build sparse 6-atom +Face-A C_HOT selector verified against target PDB atoms."""
    h1, h2, h3, h4 = [int(x) for x in tmpl["apical_hotspots_1"]]
    atoms = parse_structure_atoms(Path(tmpl["pdb_path"]))
    by_r = {}
    for a in atoms:
        if a["chain"] == "A":
            by_r.setdefault(int(a["resseq"]), set()).add(str(a["atom"]))

    clauses: List[str] = []
    for h_res, want in ((h1, ["CE1", "OH"]), (h2, ["CG1"]), (h3, ["CE1", "OH"]), (h4, ["CG1"])):
        avail = [an for an in want if an in by_r.get(h_res, set())]
        if not avail:
            avail = ["CB"]
        if len(avail) == 1:
            clauses.append(f"sel('A/*/{h_res}/{avail[0]}')")
        else:
            clauses.append(f"sel('A/*/{h_res}/[{','.join(avail)}]')")
    return " or ".join(clauses)


def _build_trackA_yamls(tmpl: Dict[str, Any], yaml_dir: Path, dry_test: bool = False) -> List[Dict[str, Any]]:
    yaml_dir.mkdir(parents=True, exist_ok=True)
    tot_len = int(tmpl["total_len"])
    c_hot_expr = _build_c_hot_select(tmpl)

    if dry_test:
        specs_cfg = [(96, "3.30.x", 1, 1)]
    else:
        specs_cfg = [
            (96, None, 4, 4),
            (102, None, 4, 4),
            (96, "3.30.x", 4, 4),
            (102, "3.40.x", 4, 4),
        ]

    specs: List[Dict[str, Any]] = []
    for lc, cath, n_rep, bsz in specs_cfg:
        cath_tag = cath.replace(".", "") if cath else "uncond"
        key = f"rfd4_{tmpl['template_id']}_L{lc}_{cath_tag}"
        conditions: Dict[str, Any] = {
            "C_CRDGRP": {
                1: [{"select": "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"}],
            },
            "C_SEQ": {
                True: [{"select": "sel('A/*/*/*')"}],
            },
            "C_HOT": {
                True: [{"select": c_hot_expr}],
            },
            "C_SEQ_PROB_CYS": {
                0.0: [{"select": "sel('*/E1')"}],
            },
        }
        if cath is not None:
            conditions["C_CATH"] = {cath: [{"select": "sel('*/E1')"}]}

        yobj = {
            key: {
                "input": tmpl["cif_path"],
                "input_as_annotated_cif": False,
                "contig": f"E1:{lc}-{lc}, /0, A1-{tot_len}",
                "conditions": conditions,
            }
        }
        yp = yaml_dir / f"{key}.yaml"
        yp.write_text(yaml.safe_dump(yobj, sort_keys=False))
        specs.append({
            "key": key,
            "L_c": lc,
            "cath": cath,
            "n_rep": n_rep,
            "batch_size": bsz,
            "yaml_path": str(yp),
        })
    return specs


def _run_rfd4_batch(yaml_path: Path, out_dir: Path, n_rep: int, batch_size: int, gpu_device: int = 0) -> List[Path]:
    existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
    if len(existing) >= n_rep:
        return existing[:n_rep]
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["HF_HOME"] = HF_HOME_DEFAULT
    env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)
    cmd = [
        RFD4_GEN,
        f"inputs={yaml_path}",
        "recycle_strategy=medium/front_loaded",
        f"num_replicates={n_rep}",
        f"batch_size={batch_size}",
        "prevalidate_inputs=true",
        "compile_lengths=null",
        f"out_dir={out_dir}",
        "~metrics",
    ]
    subprocess.run(cmd, env=env, check=True)
    cifs = sorted((out_dir / "inference_samples").rglob("*_generated.cif"))
    assert len(cifs) >= n_rep, f"RFD4 generated {len(cifs)} < {n_rep} CIFs in {out_dir}"
    return cifs[:n_rep]


def _split_raw_rfd4_cif(
    cif_path: Path,
    tmpl: Dict[str, Any],
    expected_lc: int,
    ab_pdb: Path,
    full_pdb: Path,
) -> Dict[str, Any]:
    """Split raw RFD4 CIF (Chain B=Catcher, Chain A=251-aa sfGFP+Tag) into ab.pdb and full.pdb."""
    src = MMCIFParser(QUIET=True).get_structure("rfd4", str(cif_path))[0]
    chains_map = {
        cid: [r for r in src[cid].get_residues() if r.id[0] == " "]
        for cid in src.child_dict
    }
    tot_len = int(tmpl["total_len"])
    assert "A" in chains_map and "B" in chains_map, f"Expected A and B in {cif_path}, got {list(chains_map)}"
    assert len(chains_map["B"]) == expected_lc, f"Expected Chain B Catcher len={expected_lc}, got {len(chains_map['B'])}"
    assert len(chains_map["A"]) == tot_len, f"Expected Chain A target len={tot_len}, got {len(chains_map['A'])}"

    catcher_res = chains_map["B"]
    target_res = chains_map["A"]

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
    return {"raw_chain_lengths": {k: len(v) for k, v in chains_map.items()}}


def _run_surface_only_solublempnn(
    ab_pdb: Path,
    full_pdb: Path,
    out_dir: Path,
    seed: int,
    orig_seq: str,
) -> Optional[Tuple[Path, Path, str]]:
    """Freeze core (rASA_apo < 0.25) and Tag pocket (d <= 5.5 A); redesign outer surface with temp=0.10, omit CW, 0 D/E bias."""
    atoms = parse_structure_atoms(ab_pdb)
    c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    sa_apo = compute_fast_atom_sasa(c_atoms)
    t_pts = np.asarray([a["xyz"] for a in t_atoms], dtype=np.float64)

    by_r: Dict[int, List[Tuple[Dict[str, Any], float]]] = {}
    for a, s in zip(c_atoms, sa_apo):
        by_r.setdefault(int(a["resseq"]), []).append((a, float(s)))

    fixed_pos: List[str] = []
    redesign_pos: List[int] = []
    for rn in sorted(by_r):
        aa1 = THREE_TO_ONE.get(str(by_r[rn][0][0]["resname"]), "A")
        rasa = sum(s for _, s in by_r[rn]) / MAX_ASA.get(aa1, 170.0)
        pts = np.asarray([a["xyz"] for a, _ in by_r[rn]], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        if rasa < 0.25 or d_tag <= 5.5:
            fixed_pos.append(f"A{rn}")
        else:
            redesign_pos.append(rn)

    t_rnums = sorted({int(a["resseq"]) for a in t_atoms})
    fixed_pos.extend([f"B{r}" for r in t_rnums])
    if not redesign_pos:
        return None

    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(ab_pdb),
        "--chains_to_design", "A",
        "--fixed_residues", " ".join(fixed_pos),
        "--omit_AA", "CW",
        "--temperature", "0.10",
        "--batch_size", "4",
        "--number_of_batches", "2",
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(out_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    packed = sorted((out_dir / "packed").glob("*.pdb"))
    for p in packed:
        st_p = PDBParser(QUIET=True).get_structure("mp", str(p))[0]
        seq_new = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["A"].get_residues() if r.id[0] == " ")
        if "C" in seq_new or seq_new == orig_seq:
            continue
        # Rebuild full.pdb replacing Chain A with surface-polished Chain A
        st_full = PDBParser(QUIET=True).get_structure("f", str(full_pdb))
        m_f = st_full[0]
        m_f.detach_child("A")
        ch_new = st_p["A"].copy()
        m_f.add(ch_new)
        new_full = out_dir / "surface_full.pdb"
        io = PDBIO()
        io.set_structure(st_full)
        io.save(str(new_full))
        return p, new_full, seq_new
    return None


def run_trackA(h_win_manifest_path: Path, out_root: Path, gpu_device: int = 0, dry_test: bool = False) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    tmpl = json.loads(h_win_manifest_path.read_text())
    specs = _build_trackA_yamls(tmpl, out_root / "yamls", dry_test=dry_test)

    rows: List[Dict[str, Any]] = []
    for sp in specs:
        cifs = _run_rfd4_batch(
            Path(sp["yaml_path"]),
            out_root / "rfd4" / sp["key"],
            n_rep=sp["n_rep"],
            batch_size=sp["batch_size"],
            gpu_device=gpu_device,
        )
        for i, cp in enumerate(cifs, 1):
            bid = f"{sp['key']}__bb{i:02d}"
            ab_pdb = out_root / "pdbs" / f"{bid}_ab.pdb"
            full_pdb = out_root / "pdbs" / f"{bid}_full.pdb"
            split_info = _split_raw_rfd4_cif(cp, tmpl, sp["L_c"], ab_pdb, full_pdb)
            sc = score_split_complex_wave4b(ab_pdb, full_pdb, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
            _, pi_val = compute_charge_and_pi(sc["catcher_seq"])
            rows.append({
                "design_id": f"{bid}__raw",
                "bb_id": bid,
                "track": "TrackA_RFD4",
                "variant": "raw_rfd4",
                "L_c": sp["L_c"],
                "cath": sp["cath"] or "uncond",
                "cif_path": str(cp),
                "pI": round(pi_val, 2),
                **split_info,
                **sc,
            })

    if dry_test:
        r = rows[0]
        (out_root / "dry_test_trackA.json").write_text(json.dumps(r, indent=2) + "\n")
        print("[Track A Dry Test]", json.dumps(r, indent=2), flush=True)
        assert r["raw_chain_lengths"] == {"A": int(tmpl["total_len"]), "B": 96}, f"Unexpected chains: {r['raw_chain_lengths']}"
        assert r["bad_cn"] == 0, f"bad_cn={r['bad_cn']} != 0"
        return 0

    rows.sort(
        key=lambda r: (
            int(r["strict_pass"]),
            int(r["hard_invariant_ok"]),
            int(r["n_contacts_S1"] >= 3 and r["n_contacts_S2"] >= 3),
            int(3.6 <= r["pI"] <= 6.5),
            r["bb_hbs"],
            r["ge14_count"],
            -abs(r["tag_bsa_2sided"] - 1950.0),
        ),
        reverse=True,
    )
    (out_root / "trackA_raw_scored.json").write_text(json.dumps(rows, indent=2) + "\n")

    # 3 raw 0-Cys + 2 core/pocket-frozen surface-only SolubleMPNN
    eligible = [r for r in rows if r["hard_invariant_ok"]]
    if len(eligible) < 3:
        eligible = [r for r in rows if r["cys_count"] == 0 and r["bad_cn"] == 0 and r["fto_strict_ok"]]
    top3_raw = deduplicate_ranked_candidates(eligible, k=3)
    seen_hashes = {r["pair_sha1"] for r in top3_raw}

    surf_cands: List[Dict[str, Any]] = []
    for idx_s, base in enumerate(eligible[:6], 1):
        if len(surf_cands) >= 2:
            break
        res_mpnn = _run_surface_only_solublempnn(
            Path(base["ab_pdb"]),
            Path(base["full_pdb"]),
            out_root / "surface_mpnn" / base["bb_id"],
            seed=900 + idx_s,
            orig_seq=base["catcher_seq"],
        )
        if res_mpnn is None:
            continue
        surf_ab, surf_full, _ = res_mpnn
        sc_s = score_split_complex_wave4b(surf_ab, surf_full, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
        if not (sc_s["cys_count"] == 0 and sc_s["bad_cn"] == 0 and sc_s["fto_strict_ok"]):
            continue
        if sc_s["pair_sha1"] in seen_hashes:
            continue
        seen_hashes.add(sc_s["pair_sha1"])
        _, pi_s = compute_charge_and_pi(sc_s["catcher_seq"])
        surf_cands.append({
            "design_id": f"{base['bb_id']}__surfMPNN",
            "bb_id": base["bb_id"],
            "track": "TrackA_RFD4",
            "variant": "surface_mpnn",
            "L_c": base["L_c"],
            "cath": base["cath"],
            "cif_path": base["cif_path"],
            "pI": round(pi_s, 2),
            **sc_s,
        })

    # If < 2 surface-polished succeeded, fill remaining slots from deduplicated raw eligible so Track A outputs 5
    top5 = top3_raw + surf_cands
    if len(top5) < 5:
        top5.extend(deduplicate_ranked_candidates(eligible, k=5 - len(top5), seen_hashes=seen_hashes))

    (out_root / "trackA_top5.json").write_text(json.dumps(top5, indent=2) + "\n")
    (out_root / ".done_wave4b_trackA").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} total={len(rows)} top5={len(top5)} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Track A COMPLETE] {len(top5)} unique candidates in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h-win-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackA_rfd4"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_trackA(args.h_win_manifest, args.out_root, gpu_device=args.gpu_device, dry_test=args.dry_test)


if __name__ == "__main__":
    raise SystemExit(main())
