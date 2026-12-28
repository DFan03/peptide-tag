#!/usr/bin/env python3
"""Run 6 fast 5 ns apo MD runs (res3_D41S_K43E_0cys, az21_dc3_0cys, az21_dc3_E78Q_0cys @ 310K/350K) on cloud:0."""
from __future__ import annotations

import argparse
import sys
import traceback
from pathlib import Path

REPO_ROOT = Path("<DATA_ROOT>/peptide_tag")
for p in (
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
    str(REPO_ROOT / "scripts" / "r2_calibration"),
    str(REPO_ROOT / "scripts" / "option1"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_apo_bidir_md import run_apo_md


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()

    md_root = args.out_root / "stage2_micro_md"
    md_root.mkdir(parents=True, exist_ok=True)
    preds = args.out_root / "stage1a_af3" / "preds"

    apo_items = [
        (
            "res3_D41S_K43E_0cys",
            "bb08_s1_res3",
            sorted((preds / "res3_D41S_K43E_0cys__apo1x").rglob("*_model.cif"))[0],
            sorted((preds / "res3_D41S_K43E_0cys__T2_WT__holo").rglob("*_model.cif"))[0],
        ),
        (
            "az21_dc3_0cys",
            "bb08_s1_res3",
            sorted((preds / "az21_dc3_0cys__apo1x").rglob("*_model.cif"))[0],
            sorted((preds / "az21_dc3_0cys__T2_WT__holo").rglob("*_model.cif"))[0],
        ),
        (
            "az21_dc3_E78Q_0cys",
            "bb08_s1_res3",
            sorted((preds / "az21_dc3_E78Q_0cys__apo1x").rglob("*_model.cif"))[0],
            sorted((preds / "az21_dc3_E78Q_0cys__T2_WT__holo").rglob("*_model.cif"))[0],
        ),
    ]

    for cid, sys_key, apo_cif, holo_cif in apo_items:
        for temp_k in (310.0, 350.0):
            run_tag = f"{cid}_apo_pH74_{int(temp_k)}K"
            summary_path = md_root / run_tag / f"{run_tag}_summary.json"
            if summary_path.exists():
                print(f"[SKIP] {run_tag}", flush=True)
                continue
            try:
                run_apo_md(
                    run_tag=run_tag, sys_key=sys_key, input_struct=apo_cif, holo_ref_cif=holo_cif,
                    outdir=md_root, temp_k=temp_k, duration_ns=5.0, dt_fs=4.0,
                    platform_name="CUDA", gpu_index=args.gpu_device, ph=7.4,
                    box_shape="dodecahedron", hmr_mass_amu=3.0, eq_preset="fast233k", direct_step=True,
                )
            except Exception as exc:
                print(f"[FAIL] {run_tag}: {exc}", flush=True)
                traceback.print_exc()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
