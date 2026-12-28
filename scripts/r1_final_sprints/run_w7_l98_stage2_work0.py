#!/usr/bin/env python3
"""Stage-2 MD (3x2 ns 1.0 fs TI_ASP_4H + 2x5 ns NO-HMR apo 310K/350K) for Wave-7 L98_310x_1_s4."""
from __future__ import annotations

import argparse
import json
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

CID = "w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4"
LYS = ("A", "48")
ASX = ("B", "8")
GLU = ("A", "87")


def _top_cif_for_seed(holo_dir: Path, seed: int) -> Path:
    best_sc = -1.0
    best_cif: Path | None = None
    for sp in sorted(holo_dir.glob(f"seed-{seed}_sample-*/*_summary_confidences.json")):
        sc = float(json.loads(sp.read_text()).get("ranking_score", -1.0))
        cif = sp.parent / sp.name.replace("_summary_confidences.json", "_model.cif")
        if cif.exists() and sc > best_sc:
            best_sc = sc
            best_cif = cif
    if best_cif is None:
        cands = sorted(holo_dir.glob(f"seed-{seed}_sample-*/*_model.cif"))
        if not cands:
            raise FileNotFoundError(f"Missing seed-{seed} model CIF in {holo_dir}")
        best_cif = cands[0]
    return best_cif


def _is_done(md_root: Path, run_tag: str) -> bool:
    rdir = md_root / run_tag
    return (rdir / f"{run_tag}_summary.json").exists() and (rdir / f".done_{run_tag}").exists()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dt-fs", type=float, default=1.0)
    ap.add_argument(
        "--w7-dir",
        type=Path,
        default=REPO_ROOT / "r1_final_sprints" / "sprint3" / "track3b_wave7",
    )
    args = ap.parse_args()

    af3_out = args.w7_dir / "pre_af3_funnel" / "af3_out"
    md_root = args.w7_dir / "stage2_micro_md"
    md_root.mkdir(parents=True, exist_ok=True)
    params_dir = REPO_ROOT / "scripts" / "r2_calibration"
    pdb_cache = REPO_ROOT / "reference" / "structures"
    model_roots = [af3_out]

    holo_dir = af3_out / f"{CID}__holo"
    apo1x_cif = _top_cif_for_seed(af3_out / f"{CID}__apo1x", 101)

    sys_name = "w7_L98_310x_1_s4__ti_2ns"
    for rep, seed in ((1, 101), (2, 202), (3, 303)):
        run_tag = f"{sys_name}_rep{rep}"
        if _is_done(md_root, run_tag):
            print(f"[SKIP] {run_tag}", flush=True)
            continue
        holo_cif = _top_cif_for_seed(holo_dir, seed)
        spec_ti = {
            "mode": "b2_ti",
            "chemistry": "Lys-Asp",
            "variant": "TI_ASP_4H",
            "source": f"CIF_{holo_cif}",
            "default_ns": 2.0,
            "default_temp_K": 300.0,
            "lys": LYS,
            "asx": ASX,
            "glu": GLU,
            "oxyanion_donor": None,
            "glu_var": "GLH",
            "max_t0_d_nz_cg_A": 4.5,
        }
        try:
            run_system(
                sys_name,
                md_root,
                pdb_cache=pdb_cache,
                model_roots=model_roots,
                params_dir=params_dir,
                gpu_index=args.gpu_device,
                replicate=rep,
                duration_ns=2.0,
                temp_k=300.0,
                dt_fs=args.dt_fs,
                eq_dt_fs=1.0,
                platform_name="CUDA",
                spec_override=spec_ti,
                box_shape="dodecahedron",
                hmr_amu=None,
                eq_preset="standard",
                direct_step=True,
            )
        except Exception as exc:
            print(f"[FAIL] {run_tag}: {exc}", flush=True)
            traceback.print_exc()

    apo_base = "w7_L98_310x_1_s4_apo_pH74"
    for temp_k in (310.0, 350.0):
        run_tag = f"{apo_base}_{int(temp_k)}K"
        if _is_done(md_root, run_tag):
            print(f"[SKIP] {run_tag}", flush=True)
            continue
        spec_apo = {
            "mode": "b1_apo",
            "chemistry": "apo",
            "variant": "APO",
            "source": f"CIF_{apo1x_cif}",
            "default_ns": 5.0,
            "default_temp_K": temp_k,
            "lys": LYS,
            "asx": None,
            "glu": GLU,
            "glu_var": None,
        }
        try:
            run_system(
                apo_base,
                md_root,
                pdb_cache=pdb_cache,
                model_roots=model_roots,
                params_dir=params_dir,
                gpu_index=args.gpu_device,
                replicate=1,
                duration_ns=5.0,
                temp_k=temp_k,
                dt_fs=2.0,
                eq_dt_fs=1.0,
                platform_name="CUDA",
                spec_override=spec_apo,
                box_shape="dodecahedron",
                hmr_amu=0.0,
                eq_preset="standard",
                direct_step=True,
            )
        except Exception as exc:
            print(f"[FAIL] {run_tag}: {exc}", flush=True)
            traceback.print_exc()

    print("DONE w7_L98_310x_1_s4 Stage-2 MD", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
