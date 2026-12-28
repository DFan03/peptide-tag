#!/usr/bin/env python3
"""Stage 3 unapproximated MD (3x20 ns 1.0 fs TI + 50 ns apo pH 7.4 + 50 ns apo pH 5.5) for bb08 finalists."""
from __future__ import annotations

import argparse
import json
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
from run_cloud_md_r2 import run_system

TARGETS = {
    0: ("res3_D41S_K43E_0cys", "T2_WT", "bb08_s1_res3", {"E86": "GLH"}),
    1: ("az21_dc3_E78Q_0cys", "T2_WT", "bb08_s1_az21", {"E86": "GLH", "E87": "GLH"}),
}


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


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1"))
    ap.add_argument("--gpu-device", type=int, required=True)
    ap.add_argument("--shard", type=int, choices=(0, 1), required=True)
    ap.add_argument("--dt-fs", type=float, default=1.0)
    ap.add_argument("--lean", action=argparse.BooleanOptionalAction, default=True, help="Lean Finalist Lock: 1x 10/20ns b1_holo_neut + 1x50ns apo pH7.4 (default True).")
    ap.add_argument("--holo-neut-ns", type=float, default=20.0)
    ap.add_argument("--include-ph55-short", action="store_true", help="Include cheap 5 ns pH 5.5 apo (only for buried His / borderline pI).")
    args = ap.parse_args()

    cid, tid, sys_key, ph55_prot = TARGETS[args.shard]
    md_root = args.out_root / "stage3_md"
    md_root.mkdir(parents=True, exist_ok=True)
    params_dir = REPO_ROOT / "scripts" / "r2_calibration"
    pdb_cache = REPO_ROOT / "reference" / "structures"
    preds = args.out_root / "stage1a_af3" / "preds"
    model_roots = [preds, args.out_root / "inputs"]

    holo_dir = preds / f"{cid}__{tid}__holo"
    apo_cif = sorted((preds / f"{cid}__apo1x").rglob("*_model.cif"))[0]
    holo_ref_cif = _top_cif_for_seed(holo_dir, 101)

    if args.lean:
        sys_neut = f"b1_holo_neut_{cid}"
        run_tag = f"{sys_neut}_rep1"
        if (md_root / run_tag / f"{run_tag}_summary.json").exists():
            print(f"[SKIP] {run_tag}", flush=True)
        else:
            spec_neut = {
                "mode": "b1_holo_neut", "chemistry": "Lys-Asp", "variant": "HOLO_NEUT_ASP_4H",
                "source": f"CIF_{holo_ref_cif}", "default_ns": float(args.holo_neut_ns), "default_temp_K": 310.0,
                "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
            }
            try:
                run_system(
                    sys_neut, md_root, pdb_cache=pdb_cache, model_roots=model_roots,
                    params_dir=params_dir, gpu_index=args.gpu_device, replicate=1,
                    duration_ns=float(args.holo_neut_ns), temp_k=310.0, dt_fs=2.0, eq_dt_fs=1.0,
                    platform_name="CUDA", spec_override=spec_neut, box_shape="dodecahedron",
                    hmr_amu=None, eq_preset="standard", direct_step=True,
                )
            except Exception as exc:
                print(f"[FAIL] {run_tag}: {exc}", flush=True)
                traceback.print_exc()
    else:
        for rep, seed in ((1, 101), (2, 202), (3, 303)):
            sys_name = f"{cid}__{tid}__ti_4h_20ns"
            run_tag = f"{sys_name}_rep{rep}"
            if (md_root / run_tag / f"{run_tag}_summary.json").exists():
                print(f"[SKIP] {run_tag}", flush=True)
                continue
            seed_cif = _top_cif_for_seed(holo_dir, seed)
            spec_ti = {
                "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
                "source": f"CIF_{seed_cif}", "default_ns": 20.0, "default_temp_K": 300.0,
                "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"),
                "oxyanion_donor": ("A", "66", "OH"), "glu_var": "GLH", "max_t0_d_nz_cg_A": 4.5,
            }
            try:
                run_system(
                    sys_name, md_root, pdb_cache=pdb_cache, model_roots=model_roots,
                    params_dir=params_dir, gpu_index=args.gpu_device, replicate=rep,
                    duration_ns=20.0, temp_k=300.0, dt_fs=args.dt_fs, eq_dt_fs=1.0,
                    platform_name="CUDA", spec_override=spec_ti, box_shape="dodecahedron",
                    hmr_amu=None, eq_preset="standard", direct_step=True,
                )
            except Exception as exc:
                print(f"[FAIL] {run_tag}: {exc}", flush=True)
                traceback.print_exc()

    if args.lean:
        apo_runs = [(7.4, "pH74", None, 50.0)]
        if args.include_ph55_short:
            apo_runs.append((5.5, "pH55", ph55_prot, 5.0))
    else:
        apo_runs = [(7.4, "pH74", None, 50.0), (5.5, "pH55", ph55_prot, 50.0)]

    for ph_val, ph_tag, prot, apo_ns in apo_runs:
        run_tag = f"{cid}_apo_{ph_tag}_310K_{int(apo_ns)}ns"
        if (md_root / run_tag / f"{run_tag}_summary.json").exists():
            print(f"[SKIP] {run_tag}", flush=True)
            continue
        try:
            run_apo_md(
                run_tag=run_tag, sys_key=sys_key, input_struct=apo_cif, holo_ref_cif=holo_ref_cif,
                outdir=md_root, temp_k=310.0, duration_ns=apo_ns, dt_fs=2.0,
                platform_name="CUDA", gpu_index=args.gpu_device, ph=ph_val,
                box_shape="dodecahedron", hmr_mass_amu=None, eq_preset="standard",
                direct_step=True, protonate_res=prot,
            )
        except Exception as exc:
            print(f"[FAIL] {run_tag}: {exc}", flush=True)
            traceback.print_exc()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
