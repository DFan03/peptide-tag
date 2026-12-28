#!/usr/bin/env python3
"""Stage-2 TI-MD for pf05738 Tag-steering variants on work:0: 3x2ns TI_ASP_4H ONLY (skip apo)."""
from __future__ import annotations

import argparse
import csv
import sys
import traceback
from pathlib import Path

REPO_ROOT = Path("<DATA_ROOT>/peptide_tag")
for p in (
    str(REPO_ROOT / "scripts" / "r2_calibration"),
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_cloud_md_r2 import run_system

TARGETS = (
    "pf05738_A0A087ECV4_331_n2dKD_T1R_D3K_I14K",
    "pf05738_A0A087ECV4_331_n2dKD_T1K_D3K",
)


def _top_cif_for_seed(holo_dir: Path, seed: int) -> Path:
    """Return the top-ranked CIF for a given AF3 seed using ranking_scores.csv."""
    rfile = next(holo_dir.glob("*ranking_scores.csv"), None)
    best_sample = 0
    if rfile and rfile.exists():
        best_score = float("-inf")
        with open(rfile, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if int(row["seed"]) == int(seed):
                    sc = float(row["ranking_score"])
                    if sc > best_score:
                        best_score = sc
                        best_sample = int(row["sample"])
    cand = holo_dir / f"seed-{seed}_sample-{best_sample}" / f"{holo_dir.name}_seed-{seed}_sample-{best_sample}_model.cif"
    if cand.exists():
        return cand
    return next(holo_dir.glob(f"seed-{seed}_sample-*/*_model.cif"))


def _run_with_retry(
    *,
    sys_name: str,
    md_root: Path,
    pdb_cache: Path,
    model_roots: list[Path],
    params_dir: Path,
    gpu_index: int,
    replicate: int,
    duration_ns: float,
    temp_k: float,
    dt_fs: float,
    spec_override: dict,
) -> None:
    try:
        run_system(
            sys_name,
            md_root,
            pdb_cache=pdb_cache,
            model_roots=model_roots,
            params_dir=params_dir,
            gpu_index=gpu_index,
            replicate=replicate,
            duration_ns=duration_ns,
            temp_k=temp_k,
            dt_fs=dt_fs,
            eq_dt_fs=1.0,
            platform_name="CUDA",
            spec_override=spec_override,
            box_shape="dodecahedron",
            hmr_amu=3.0,
            eq_preset="fast233k",
            direct_step=True,
        )
    except Exception as exc:
        if "NaN" in str(exc) or "nan" in str(exc).lower():
            print(f"[RETRY_STD_0.5FS] {sys_name} rep={replicate}: {exc}", flush=True)
            run_system(
                sys_name,
                md_root,
                pdb_cache=pdb_cache,
                model_roots=model_roots,
                params_dir=params_dir,
                gpu_index=gpu_index,
                replicate=replicate,
                duration_ns=duration_ns,
                temp_k=temp_k,
                dt_fs=(1.0 if spec_override.get("mode") == "b2_ti" else 2.0),
                eq_dt_fs=0.5,
                platform_name="CUDA",
                spec_override=spec_override,
                box_shape="dodecahedron",
                hmr_amu=None,
                eq_preset="standard",
                direct_step=True,
            )
        else:
            raise


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument(
        "--out-root",
        type=Path,
        default=REPO_ROOT / "r1_final_sprints" / "sprint3" / "pf05738_umini_paired" / "stage2_micro_md",
    )
    args = ap.parse_args()

    md_root = args.out_root
    md_root.mkdir(parents=True, exist_ok=True)
    params_dir = REPO_ROOT / "scripts" / "r2_calibration"
    pdb_cache = REPO_ROOT / "reference" / "structures"
    preds_dir = REPO_ROOT / "r1_final_sprints" / "sprint3" / "track3b_wave6" / "af3_stage1" / "preds"
    model_roots = [preds_dir, md_root / "inputs"]

    for cid in TARGETS:
        holo_dir = preds_dir / f"{cid}__holo"
        sys_name = f"{cid}__ti_4h"
        for rep, seed in ((1, 101), (2, 202), (3, 303)):
            run_tag = f"{sys_name}_rep{rep}"
            summary_path = md_root / run_tag / f"{run_tag}_summary.json"
            if summary_path.exists():
                print(f"[SKIP] {run_tag} already has {summary_path}", flush=True)
                continue
            holo_cif = _top_cif_for_seed(holo_dir, seed)
            spec_ti = {
                "mode": "b2_ti",
                "chemistry": "Lys-Asp",
                "variant": "TI_ASP_4H",
                "source": f"CIF_{holo_cif}",
                "default_ns": 2.0,
                "default_temp_K": 300.0,
                "lys": ("A", "5"),
                "asx": ("B", "10"),
                "glu": ("A", "66"),
                "oxyanion_donor": None,
                "glu_var": "GLH",
                "max_t0_d_nz_cg_A": 4.5,
            }
            try:
                _run_with_retry(
                    sys_name=sys_name,
                    md_root=md_root,
                    pdb_cache=pdb_cache,
                    model_roots=model_roots,
                    params_dir=params_dir,
                    gpu_index=args.gpu_device,
                    replicate=rep,
                    duration_ns=2.0,
                    temp_k=300.0,
                    dt_fs=3.0,
                    spec_override=spec_ti,
                )
            except Exception as exc:
                print(f"[FAIL] {run_tag}: {exc}", flush=True)
                traceback.print_exc()

    print("DONE pf05738 Tag-steering Stage-2 TI-MD", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
