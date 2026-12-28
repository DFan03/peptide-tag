#!/usr/bin/env python3
"""Wave-3 v3.2 Two-Stage Orthogonal AF3 Funnel (32-44 Designs = 16 bb06 + 16 bb02 + optional 12 Arm B v3.2).

Stage 1: [apo1x, holo_1seq] -> summary_wave3_stage1_af3.tsv + .done_wave3_stage1
Stage 2: [apo2x, loop_halo (6-aa GSGSGS), loop_gfp (5-aa GGGGS)] on ALL survivors with
         (apo1x pTM >= 0.72 AND holo dKA <= 4.5 A) UNION top-12 by holo ipSAE
         -> summary_wave3_stage2_af3.tsv + .done_wave3_v32
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(WAVE2B_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_wave2B_v31_funnel import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    _build_af3_jobs_for_designs,
    _execute_and_score_af3_jobs,
    _write_tsv,
)


def select_wave3_stage2_survivors(
    designs: List[Dict[str, Any]],
    s1_rows: List[Dict[str, Any]],
    top_k_ipsae: int = 12,
) -> Tuple[List[Dict[str, Any]], Dict[str, float]]:
    """Select ALL designs with (apo1x pTM >= 0.72 & holo dKA <= 4.5 A) UNION top-12 by holo ipSAE."""
    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s1_rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    apo1x_rg_ref: Dict[str, float] = {}
    records: List[Dict[str, Any]] = []

    for d in designs:
        did = d["design_id"]
        apo_list = by_dm.get((did, "apo1x"), [])
        holo_list = by_dm.get((did, "holo"), [])

        best_apo = max(apo_list, key=lambda r: float(r["ranking_score"])) if apo_list else None
        apo_ptm = float(best_apo["ptm"]) if best_apo else 0.0
        if best_apo and math.isfinite(float(best_apo["rg_core_A"])):
            apo1x_rg_ref[did] = float(best_apo["rg_core_A"])

        holo_dkas = [float(r["d_lys_asx_A"]) for r in holo_list if math.isfinite(float(r["d_lys_asx_A"]))]
        min_dka = min(holo_dkas) if holo_dkas else 99.0
        max_ipsae = max([float(r["ipsae"]) for r in holo_list], default=0.0)
        passed = (apo_ptm >= 0.72) and (min_dka <= 4.5)
        records.append({"design": d, "did": did, "passed": passed, "apo_ptm": apo_ptm, "min_dka": min_dka, "max_ipsae": max_ipsae})

    top_ipsae_ids = {
        rec["did"]
        for rec in sorted(records, key=lambda x: (x["max_ipsae"], x["apo_ptm"], -x["min_dka"]), reverse=True)[:top_k_ipsae]
    }
    chosen_ids = {rec["did"] for rec in records if rec["passed"] or rec["did"] in top_ipsae_ids}
    ordered = sorted(
        [rec for rec in records if rec["did"] in chosen_ids],
        key=lambda x: (int(x["passed"]), x["max_ipsae"], x["apo_ptm"], -x["min_dka"]),
        reverse=True,
    )
    return [rec["design"] for rec in ordered], apo1x_rg_ref


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave3_v32"))
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=DEFAULT_JAX_CACHE)
    ap.add_argument("--cal-json", type=Path, default=DEFAULT_CAL_JSON)
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()

    t0 = time.time()
    out_root = args.out_root
    out_root.mkdir(parents=True, exist_ok=True)

    bb06 = json.loads((out_root / "bb06_mature" / "bb06_top16.json").read_text())
    bb02 = json.loads((out_root / "bb02_cradle" / "bb02_top16.json").read_text())
    armB_p = out_root / "armB_v32" / "armB_top12.json"
    armB = json.loads(armB_p.read_text()) if armB_p.exists() else []
    all_designs = bb06 + bb02 + armB
    (out_root / "wave3_manifest.json").write_text(json.dumps(all_designs, indent=2) + "\n")
    print(f"[Wave-3 Funnel] Loaded {len(all_designs)} designs: bb06={len(bb06)}, bb02={len(bb02)}, armB={len(armB)}", flush=True)

    # Stage 1: single-seq AF3 (apo1x + holo)
    s1_jobs = _build_af3_jobs_for_designs(all_designs, modes=("apo1x", "holo"))
    s1_rows = _execute_and_score_af3_jobs(
        s1_jobs,
        af3_root=out_root / "af3_stage1",
        msa_root=args.msa_root,
        jax_cache_dir=args.jax_cache_dir,
        cal_json=args.cal_json,
        gpu_device=args.gpu_device,
        seeds=[101],
        num_samples=5,
    )
    s1_tsv = out_root / "summary_wave3_stage1_af3.tsv"
    _write_tsv(s1_tsv, s1_rows)
    (out_root / ".done_wave3_stage1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} designs={len(all_designs)} rows={len(s1_rows)}\n"
    )
    print(f"[Wave-3 Stage 1] COMPLETE ({len(s1_rows)} rows) -> {s1_tsv}", flush=True)

    # Stage 2: apo2x + Chimeric-MSA HaloTag7SS (6-aa GSGSGS) + sfGFP LoopA (5-aa GGGGS)
    survivors, apo1x_rg_ref = select_wave3_stage2_survivors(all_designs, s1_rows, top_k_ipsae=12)
    (out_root / "wave3_stage2_survivors.json").write_text(json.dumps(survivors, indent=2) + "\n")
    print(f"[Wave-3 Stage 2] Advancing {len(survivors)}/{len(all_designs)} designs to [apo2x, loop_halo, loop_gfp]...", flush=True)

    s2_jobs = _build_af3_jobs_for_designs(survivors, modes=("apo2x", "loop_halo", "loop_gfp"))
    s2_rows = _execute_and_score_af3_jobs(
        s2_jobs,
        af3_root=out_root / "af3_stage2",
        msa_root=args.msa_root,
        jax_cache_dir=args.jax_cache_dir,
        cal_json=args.cal_json,
        gpu_device=args.gpu_device,
        seeds=[101],
        num_samples=5,
        apo1x_rg_ref=apo1x_rg_ref,
    )
    s2_tsv = out_root / "summary_wave3_stage2_af3.tsv"
    _write_tsv(s2_tsv, s2_rows)
    (out_root / ".done_wave3_v32").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"s1_rows={len(s1_rows)} s2_designs={len(survivors)} s2_rows={len(s2_rows)} wall_s={round(time.time()-t0,1)}\n"
    )
    print(f"[Wave-3 Stage 2] COMPLETE ({len(s2_rows)} rows) in {time.time()-t0:.1f}s -> {s2_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
