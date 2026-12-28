#!/usr/bin/env python3
"""Wave-4B Step 1: Symmetric 3-Way Pre-Triad AF3 Bake-Off (15 Designs x 7 Modes -> summary_wave4b_3way_af3.tsv)."""

from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR), str(WAVE2B_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import WT_HALO, WT_SFGFP_238, pair_sha1  # noqa: E402
from run_af3_controls_r2 import HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX, parse_mmcif_chains  # noqa: E402
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd, parse_design_pdb  # noqa: E402
from run_wave2B_v31_funnel import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    _execute_and_score_af3_jobs,
    _write_tsv,
)
from score_bakeoff_filters import parse_structure_atoms  # noqa: E402


def _measure_tag_d_nc(cif_path: Path, tag_chain: str) -> float:
    atoms = [a for a in parse_structure_atoms(cif_path) if a["chain"] == tag_chain and not a["is_het"]]
    by_r: Dict[int, Dict[str, np.ndarray]] = {}
    for a in atoms:
        if a["atom"] in ("N", "C"):
            by_r.setdefault(int(a["resseq"]), {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
    if not by_r:
        return 99.0
    rnums = sorted(by_r)
    if "N" not in by_r[rnums[0]] or "C" not in by_r[rnums[-1]]:
        return 99.0
    return float(np.linalg.norm(by_r[rnums[0]]["N"] - by_r[rnums[-1]]["C"]))


def _build_pretriad_7mode_jobs(designs: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(designs, 1):
        did = str(row["design_id"])
        parsed = parse_design_pdb(Path(row["ab_pdb"]))
        c_seq = parsed["catcher_seq"]
        t_seq = parsed["tag_seq"]
        base = {
            "design_idx": idx,
            "design_id": did,
            "arm": row.get("track", ""),
            "branch": row.get("variant", ""),
            "generator": row.get("track", ""),
            "subtrack": "pre_triad",
            "chemistry": "NONE",
            "mode": "pre_triad",
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": bool(row.get("strict_pass", False)),
            "lys": None,
            "asx": None,
            "glu": None,
        }

        jobs.append({
            **base,
            "job_id": f"{did}__holo",
            "eval_mode": "holo",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", t_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
        })
        jobs.append({
            **base,
            "job_id": f"{did}__apo1x",
            "eval_mode": "apo1x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq)],
            "chain_msa_modes": ["single_seq"],
            "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
        })
        jobs.append({
            **base,
            "job_id": f"{did}__apo2x",
            "eval_mode": "apo2x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", c_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
        })

        # Matched 2-aa GS/SG sfGFP Loop A (258 aa, Tag at 175..190, msa_insert_len=20)
        gfp_seq = WT_SFGFP_238[:172] + "GS" + t_seq + "SG" + WT_SFGFP_238[172:]
        assert len(gfp_seq) == 258
        jobs.append({
            **base,
            "job_id": f"{did}__loop_gfp",
            "eval_mode": "loop_gfp",
            "msa_mode": "chimeric_msa",
            "chains": [("A", gfp_seq), ("B", c_seq)],
            "chain_msa_modes": ["chimeric", "single_seq"],
            "wt_host_seq": WT_SFGFP_238,
            "prefix_len": 172,
            "msa_insert_len": len(gfp_seq) - len(WT_SFGFP_238),
            "host": "gfp",
            "host_chain": "A",
            "catcher_chain": "B",
            "insert_range": (175, 190),
        })

        # Unseen HaloTag7SS + Tag (6-aa GSGSGS linkers; WT_HALO omits both 6-aa linkers -> msa_insert_len=28)
        halo_seq = HALOTAG7SS_PREFIX + t_seq + HALOTAG7SS_SUFFIX
        h_start = len(HALOTAG7SS_PREFIX)
        h_wt_prefix_len = h_start - 6
        assert WT_HALO[:h_wt_prefix_len] == HALOTAG7SS_PREFIX[:-6]
        assert WT_HALO[h_wt_prefix_len:] == HALOTAG7SS_SUFFIX[6:]
        jobs.append({
            **base,
            "job_id": f"{did}__loop_halo",
            "eval_mode": "loop_halo",
            "msa_mode": "chimeric_msa",
            "chains": [("A", halo_seq), ("B", c_seq)],
            "chain_msa_modes": ["chimeric", "single_seq"],
            "wt_host_seq": WT_HALO,
            "prefix_len": h_wt_prefix_len,
            "msa_insert_len": len(halo_seq) - len(WT_HALO),
            "host": "halo",
            "host_chain": "A",
            "catcher_chain": "B",
            "insert_range": (h_start + 1, h_start + len(t_seq)),
        })

        for hname, wt_seq in (("gfp", WT_SFGFP_238), ("halo", WT_HALO)):
            jobs.append({
                **base,
                "job_id": f"{did}__bare_host_{hname}",
                "eval_mode": f"bare_host_{hname}",
                "msa_mode": "chimeric_msa",
                "chains": [("A", wt_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": wt_seq,
                "prefix_len": 0,
                "msa_insert_len": len(wt_seq) - len(wt_seq),
                "host": None,
                "host_chain": None,
                "catcher_chain": "B",
                "insert_range": None,
            })
    return jobs


def run_step1_bakeoff(
    out_root: Path,
    msa_root: Path = DEFAULT_MSA_CACHE,
    jax_cache_dir: Path = DEFAULT_JAX_CACHE,
    cal_json: Path = DEFAULT_CAL_JSON,
    gpu_device: int = 0,
) -> int:
    t0 = time.time()
    all_designs: List[Dict[str, Any]] = []
    for sub in ("trackA_rfd4/trackA_top5.json", "trackB_boltzgen/trackB_top5.json", "trackC_colabdesign/trackC_top5.json"):
        p = out_root / sub
        if p.exists():
            all_designs.extend(json.loads(p.read_text()))

    # Global deduplication verification across all 3 tracks
    seen: set[str] = set()
    uniq_designs: List[Dict[str, Any]] = []
    for d in all_designs:
        h = pair_sha1(d["catcher_seq"], d["tag_seq"])
        if h not in seen:
            seen.add(h)
            uniq_designs.append(d)
    assert len(uniq_designs) == len(all_designs), f"Duplicate (catcher, tag) across tracks: {len(uniq_designs)} vs {len(all_designs)}"
    (out_root / "wave4b_15_manifest.json").write_text(json.dumps(uniq_designs, indent=2) + "\n")
    print(f"[Wave-4B Step 1] Running 7-mode AF3 on {len(uniq_designs)} unique designs...", flush=True)

    jobs = _build_pretriad_7mode_jobs(uniq_designs)
    rows = _execute_and_score_af3_jobs(
        jobs,
        af3_root=out_root / "af3_bakeoff",
        msa_root=msa_root,
        jax_cache_dir=jax_cache_dir,
        cal_json=cal_json,
        gpu_device=gpu_device,
        seeds=[101],
        num_samples=5,
    )

    # Annotate predicted Tag d_NC on holo samples
    for r in rows:
        if r["eval_mode"] == "holo" and Path(r["cif_path"]).exists():
            r["tag_d_nc_A"] = round(_measure_tag_d_nc(Path(r["cif_path"]), "B"), 3)
        else:
            r["tag_d_nc_A"] = float("nan")

    tsv_path = out_root / "summary_wave4b_3way_af3.tsv"
    _write_tsv(tsv_path, rows)

    # Per-design aggregation + Section 3.2/3.3 Pre-Triad Pass Gate
    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    design_rows: List[Dict[str, Any]] = []
    for d in uniq_designs:
        did = d["design_id"]
        holo_l = by_dm.get((did, "holo"), [])
        apo1_l = by_dm.get((did, "apo1x"), [])
        apo2_l = by_dm.get((did, "apo2x"), [])
        gfp_l = by_dm.get((did, "loop_gfp"), [])
        halo_l = by_dm.get((did, "loop_halo"), [])
        bgfp_l = by_dm.get((did, "bare_host_gfp"), [])
        bhalo_l = by_dm.get((did, "bare_host_halo"), [])

        holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
        holo_med_ip = statistics.median([float(r["ipsae"]) for r in holo_l]) if holo_l else 0.0
        holo_med_rmsd = statistics.median([float(r["catcher_ca_rmsd_A"]) for r in holo_l]) if holo_l else 99.0
        holo_med_dnc = statistics.median([float(r["tag_d_nc_A"]) for r in holo_l]) if holo_l else 99.0

        apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
        apo1_med_plddt = statistics.median([float(r["catcher_plddt"]) for r in apo1_l]) if apo1_l else 0.0
        apo_holo_rmsd = 99.0
        if apo1_l and holo_l:
            b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"]))
            b_holo = max(holo_l, key=lambda r: float(r["ranking_score"]))
            ca_a = _extract_chain_ca(parse_mmcif_chains(Path(b_apo["cif_path"])), "A")
            ca_h = _extract_chain_ca(parse_mmcif_chains(Path(b_holo["cif_path"])), "A")
            apo_holo_rmsd = kabsch_ca_rmsd(ca_a, ca_h)

        gfp_max_ip = max([float(r["ipsae_tag"]) for r in gfp_l], default=0.0)
        gfp_med_ip = statistics.median([float(r["ipsae_tag"]) for r in gfp_l]) if gfp_l else 0.0
        gfp_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in gfp_l], default=99.0)
        gfp_max_nt_bsa = max([float(r["nontag_bsa_1sided_A2"]) for r in gfp_l], default=999.0)

        apo2_max_ip = max([float(r["ipsae"]) for r in apo2_l], default=99.0)
        apo2_max_iptm = max([float(r["iptm"]) for r in apo2_l], default=99.0)

        halo_max_ip = max([float(r["ipsae_tag"]) for r in halo_l], default=0.0)
        halo_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in halo_l], default=99.0)

        bgfp_max_ip = max([float(r["ipsae"]) for r in bgfp_l], default=0.0)
        bhalo_max_ip = max([float(r["ipsae"]) for r in bhalo_l], default=0.0)

        core_pass = (
            holo_max_ip >= 0.55
            and holo_med_ip >= 0.45
            and holo_med_rmsd <= 2.0
            and holo_med_dnc <= 6.5
            and apo1_med_ptm >= 0.75
            and apo1_med_plddt >= 80.0
            and apo_holo_rmsd <= 2.0
            and gfp_max_ip >= 0.50
            and gfp_med_ip >= 0.40
            and gfp_max_nt < 0.15
            and gfp_max_nt_bsa <= 250.0
        )
        full_pass = (
            core_pass
            and apo2_max_ip < 0.25
            and apo2_max_iptm < 0.30
            and halo_max_ip >= 0.45
            and halo_max_nt < 0.15
        )
        design_rows.append({
            "design_id": did,
            "track": d["track"],
            "variant": d.get("variant", ""),
            "L_c": d["L_c"],
            "holo_max_ipsae": round(holo_max_ip, 4),
            "holo_med_ipsae": round(holo_med_ip, 4),
            "holo_med_ca_rmsd_A": round(holo_med_rmsd, 3),
            "holo_med_tag_d_nc_A": round(holo_med_dnc, 3),
            "apo1x_med_ptm": round(apo1_med_ptm, 4),
            "apo1x_med_plddt": round(apo1_med_plddt, 2),
            "apo_vs_holo_rmsd_A": round(apo_holo_rmsd, 3),
            "loop_gfp_max_ipsae_tag": round(gfp_max_ip, 4),
            "loop_gfp_med_ipsae_tag": round(gfp_med_ip, 4),
            "loop_gfp_max_nontag": round(gfp_max_nt, 4),
            "loop_gfp_max_nontag_bsa": round(gfp_max_nt_bsa, 1),
            "apo2x_max_ipsae": round(apo2_max_ip, 4),
            "apo2x_max_iptm": round(apo2_max_iptm, 4),
            "loop_halo_max_ipsae_tag": round(halo_max_ip, 4),
            "loop_halo_max_nontag": round(halo_max_nt, 4),
            "bare_gfp_max_ipsae": round(bgfp_max_ip, 4),
            "bare_halo_max_ipsae": round(bhalo_max_ip, 4),
            "core_pass": int(core_pass),
            "full_pretriad_pass": int(full_pass),
        })

    _write_tsv(out_root / "summary_wave4b_3way_design_level.tsv", design_rows)
    (out_root / "wave4b_3way_gate_summary.json").write_text(json.dumps(design_rows, indent=2) + "\n")
    (out_root / ".done_wave4b_v42").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} designs={len(uniq_designs)} rows={len(rows)} wall_s={round(time.time()-t0, 1)}\n"
    )
    n_pass = sum(r["full_pretriad_pass"] for r in design_rows)
    print(f"[Wave-4B Step 1 COMPLETE] {n_pass}/{len(design_rows)} full passers in {time.time()-t0:.1f}s -> {tsv_path}", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42"))
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=DEFAULT_JAX_CACHE)
    ap.add_argument("--cal-json", type=Path, default=DEFAULT_CAL_JSON)
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_step1_bakeoff(args.out_root, args.msa_root, args.jax_cache_dir, args.cal_json, args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
