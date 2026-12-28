#!/usr/bin/env python3
"""
Neon Real-Artifact Dry Tests for Tier 2 (T2.1, T2.2, T2.3) on `cloud` CPU (`--platform CPU`).
Zero GPU interference with GPU 0/1/2/3!
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from analyze_xval_tier2 import analyze_apo_trajectory  # noqa: E402
from run_cloud_md_r2 import run_system  # noqa: E402
from run_tier2_md import (  # noqa: E402
    DEFAULT_CONTROLS_JSON,
    build_tier2_spec,
    load_controls,
    select_best_cif,
)


def main() -> int:
    ap = argparse.ArgumentParser(description="Tier 2 Neon Real-Artifact Dry Tests (T2.1-T2.3)")
    ap.add_argument("--dry-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier2/dry_test"))
    ap.add_argument("--pdb-cache", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r2_md/pdb_cache"))
    ap.add_argument("--params-dir", type=Path, default=R2_CAL_DIR)
    ap.add_argument("--inputs-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier2/inputs"))
    ap.add_argument("--r2-apo-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo"))
    ap.add_argument("--controls-json", type=Path, default=DEFAULT_CONTROLS_JSON)
    ap.add_argument("--dry-steps", type=int, default=2000)
    ap.add_argument("--platform", type=str, default="CUDA", choices=["CUDA", "CPU"])
    ap.add_argument("--gpu-index", type=int, default=1)
    ap.add_argument("--cpu-threads", type=int, default=4)
    args = ap.parse_args()

    if args.platform == "CUDA" and args.gpu_index not in (0, 1):
        raise ValueError("HARD RULE: ONLY gpu_index 0 or 1 allowed (never touch cloud:2 or cloud:3)!")

    if args.dry_root.exists():
        shutil.rmtree(args.dry_root)
    args.dry_root.mkdir(parents=True, exist_ok=True)

    controls = load_controls(args.controls_json)
    af3_roots = [
        Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds"),
        Path("<DATA_ROOT>/peptide_tag/r2_af3/preds"),
    ]
    report: dict[str, Any] = {}

    # === T2.1: ctl_spy003_e77q (GLN) & ctl_spy001_e77d (ASP/ASH) ===
    spy003_cif = select_best_cif("ctl_spy003", "holo", controls["ctl_spy003"], af3_roots, args.inputs_dir)
    sys_e77q, spec_e77q = build_tier2_spec(
        "ctl_spy003_e77q", "cat", controls["ctl_spy003_e77q"], spy003_cif,
        mutations_by_chain={"A": ["GLU-80-GLN"]},
    )
    res_e77q = run_system(
        sys_name=sys_e77q, outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=1, dry_test=True, dry_steps=args.dry_steps,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True, spec_override=spec_e77q,
    )
    assert res_e77q["glu_res_name"] == "GLN", res_e77q
    assert abs(res_e77q["patch"]["total_system_charge_e"]) < 1e-4, res_e77q
    assert res_e77q["e_min_kj_mol"] < 0.0 and res_e77q["patch"]["max_cg_sp2_k"] == 0.0
    assert 1.48 <= res_e77q["d_nz_cg_mean_A"] <= 1.56
    assert res_e77q["chiral_sign_match_frac"] == 1.0
    assert res_e77q["mean_p_shuttle"] == 0.0 and res_e77q["mean_p_dual_reach"] == 0.0
    assert math.isfinite(res_e77q["mean_d_glu_lys_A"]) and math.isfinite(res_e77q["mean_d_glu_leave_A"])

    e77d_cif = select_best_cif("ctl_spy001_e77d", "holo", controls["ctl_spy001_e77d"], af3_roots, args.inputs_dir)
    sys_e77d, spec_e77d = build_tier2_spec("ctl_spy001_e77d", "cat", controls["ctl_spy001_e77d"], e77d_cif)
    res_e77d = run_system(
        sys_name=sys_e77d, outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=1, dry_test=True, dry_steps=args.dry_steps,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True, spec_override=spec_e77d,
    )
    assert res_e77d["glu_res_name"] in ("ASP", "ASH"), res_e77d
    assert abs(res_e77d["patch"]["total_system_charge_e"]) < 1e-4
    assert res_e77d["e_min_kj_mol"] < 0.0 and res_e77d["patch"]["max_cg_sp2_k"] == 0.0
    assert 1.48 <= res_e77d["d_nz_cg_mean_A"] <= 1.56
    assert res_e77d["chiral_sign_match_frac"] == 1.0
    assert math.isfinite(res_e77d["mean_d_glu_lys_A"]) and math.isfinite(res_e77d["mean_d_glu_leave_A"])
    report["T2.1"] = {"ctl_spy003_e77q": res_e77q, "ctl_spy001_e77d": res_e77d}

    # === T2.2: ctl_lemon_dead (NO_ELECTROPHILE) + ctl_3phs (TI_ASN_5H) + Spy003 regression ===
    ld_cif = select_best_cif("ctl_lemon_dead", "holo", controls["ctl_lemon_dead"], af3_roots, args.inputs_dir)
    sys_ld, spec_ld = build_tier2_spec("ctl_lemon_dead", "cat", controls["ctl_lemon_dead"], ld_cif)
    res_ld = run_system(
        sys_name=sys_ld, outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=1, dry_test=True, dry_steps=args.dry_steps,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True, spec_override=spec_ld,
    )
    assert res_ld["ti_mode_status"] == "NO_ELECTROPHILE_UNTETHERED", res_ld
    assert res_ld["patch"] == {}
    assert res_ld["e_min_kj_mol"] < 0.0
    assert res_ld["mean_p_shuttle"] == 0.0 and res_ld["mean_p_dual_reach"] == 0.0
    assert res_ld["d_nz_cg_mean_A"] is None and math.isfinite(res_ld["mean_waters_4A_nz"]) and res_ld["mean_waters_4A_nz"] >= 0.0

    sd_cif = select_best_cif("ctl_snoopjr_dogc_nonreactive", "holo", controls["ctl_snoopjr_dogc_nonreactive"], af3_roots, args.inputs_dir)
    sys_sd, spec_sd = build_tier2_spec("ctl_snoopjr_dogc_nonreactive", "cat", controls["ctl_snoopjr_dogc_nonreactive"], sd_cif)
    res_sd = run_system(
        sys_name=sys_sd, outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=1, dry_test=True, dry_steps=args.dry_steps,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True, spec_override=spec_sd,
    )
    assert res_sd["ti_mode_status"] == "NO_ELECTROPHILE_UNTETHERED" and res_sd["patch"] == {}
    assert res_sd["mean_p_shuttle"] == 0.0 and res_sd["mean_p_dual_reach"] == 0.0
    assert res_sd["d_nz_cg_mean_A"] is None and math.isfinite(res_sd["mean_waters_4A_nz"]) and res_sd["mean_waters_4A_nz"] >= 0.0

    sys_3phs, spec_3phs = build_tier2_spec(
        "ctl_3phs", "cat", controls["ctl_3phs"], None, source_override="3PHS_SPLIT"
    )
    res_3phs = run_system(
        sys_name=sys_3phs, outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=1, dry_test=True, dry_steps=args.dry_steps,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True, spec_override=spec_3phs,
    )
    assert res_3phs["patch"]["exc_delta"] == 24
    assert abs(res_3phs["patch"]["total_system_charge_e"]) < 1e-4
    assert 1.48 <= res_3phs["d_nz_cg_mean_A"] <= 1.56
    assert res_3phs["chiral_sign_match_frac"] == 1.0 and res_3phs["e_min_kj_mol"] < 0.0

    # Zero-regression Spy003 TI check
    sys_spy3, spec_spy3 = build_tier2_spec("ctl_spy003", "cat", controls["ctl_spy003"], spy003_cif)
    res_spy3 = run_system(
        sys_name=sys_spy3, outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=1, dry_test=True, dry_steps=200,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True, spec_override=spec_spy3,
    )
    assert res_spy3["glu_res_name"] in ("GLU", "GLH") and res_spy3["patch"]["exc_delta"] == 23
    assert 1.48 <= res_spy3["d_nz_cg_mean_A"] <= 1.56 and res_spy3["chiral_sign_match_frac"] == 1.0
    report["T2.2"] = {"ctl_lemon_dead": res_ld, "ctl_3phs": res_3phs, "ctl_spy003_regcheck": res_spy3}

    # === T2.3: Deterministic Replicate Seed Independence + Dynamic Apo Analyzer ===
    res_r2 = run_system(
        sys_name="3kptN_apo", outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=2, temp_k=310.0, dry_test=True, dry_steps=args.dry_steps,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True,
    )
    res_r3 = run_system(
        sys_name="3kptN_apo", outdir=args.dry_root, pdb_cache=args.pdb_cache, model_roots=[],
        params_dir=args.params_dir, gpu_index=args.gpu_index, replicate=3, temp_k=310.0, dry_test=True, dry_steps=args.dry_steps,
        platform_name=args.platform, cpu_threads=args.cpu_threads, force_rep_tag=True,
    )
    assert res_r2["run_tag"] == "3kptN_apo_310K_rep2_dry" and res_r3["run_tag"] == "3kptN_apo_310K_rep3_dry"
    assert res_r2["vel_seed"] != res_r3["vel_seed"]
    assert abs(res_r2["mean_pe_kj_mol"] - res_r3["mean_pe_kj_mol"]) > 1.0, (res_r2["mean_pe_kj_mol"], res_r3["mean_pe_kj_mol"])

    sdy_long_holo = select_best_cif("ctl_sdy_dang_long", "holo", controls["ctl_sdy_dang_long"], af3_roots, args.inputs_dir)
    sdy_dc6_holo = select_best_cif("ctl_sdy_dang_short", "holo", controls["ctl_sdy_dang_short"], af3_roots, args.inputs_dir)
    apo_long = analyze_apo_trajectory(args.r2_apo_dir / "sdy_long_apo_310K", holo_cif=sdy_long_holo, lys_1based=26, max_frames=100)
    apo_dc6 = analyze_apo_trajectory(args.r2_apo_dir / "sdy_dC6_apo_310K", holo_cif=sdy_dc6_holo, lys_1based=26, max_frames=100)
    for nm, ao in [("sdy_long", apo_long), ("sdy_dC6", apo_dc6)]:
        assert ao["analyze_sec"] < 15.0, (nm, ao)
        assert math.isfinite(ao["dyn_hyd_sasa_per_res_A2"]) and math.isfinite(ao["dyn_max_hyd_patch_A2"])
        assert math.isfinite(ao["cleft_ca_rmsf_A"])
        assert 0.0 <= ao["p_cleft_open"] <= 1.0 and 0.0 <= ao["p_tail_self_occlude"] <= 1.0

    report["T2.3"] = {
        "rep2": res_r2, "rep3": res_r3,
        "abs_pe_diff_kj_mol": round(abs(res_r2["mean_pe_kj_mol"] - res_r3["mean_pe_kj_mol"]), 2),
        "apo_sdy_long_310K": apo_long,
        "apo_sdy_dC6_310K": apo_dc6,
    }
    out_json = args.dry_root / "tier2_dry_tests_report.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("ALL_T2_DRY_TESTS_PASS", str(out_json))
    print(json.dumps({
        "T2.1_e77q": {
            "glu_res_name": res_e77q["glu_res_name"],
            "q_sys": res_e77q["patch"]["total_system_charge_e"],
            "e_min": res_e77q["e_min_kj_mol"],
            "d_nz_cg": res_e77q["d_nz_cg_mean_A"],
            "chiral": res_e77q["chiral_sign_match_frac"],
            "p_shuttle": res_e77q["mean_p_shuttle"],
            "p_dual_reach": res_e77q["mean_p_dual_reach"],
            "d_glu_lys": res_e77q["mean_d_glu_lys_A"],
            "d_glu_leave": res_e77q["mean_d_glu_leave_A"],
        },
        "T2.1_e77d": {
            "glu_res_name": res_e77d["glu_res_name"],
            "q_sys": res_e77d["patch"]["total_system_charge_e"],
            "e_min": res_e77d["e_min_kj_mol"],
            "d_nz_cg": res_e77d["d_nz_cg_mean_A"],
            "p_shuttle": res_e77d["mean_p_shuttle"],
            "d_glu_lys": res_e77d["mean_d_glu_lys_A"],
            "d_glu_leave": res_e77d["mean_d_glu_leave_A"],
        },
        "T2.2_lemon_dead": {
            "status": res_ld["ti_mode_status"],
            "e_min": res_ld["e_min_kj_mol"],
            "p_shuttle": res_ld["mean_p_shuttle"],
            "d_nz_cg": res_ld["d_nz_cg_mean_A"],
            "waters_4A_nz": res_ld["mean_waters_4A_nz"],
        },
        "T2.2_snoopjr_dogc": {
            "status": res_sd["ti_mode_status"],
            "e_min": res_sd["e_min_kj_mol"],
            "p_shuttle": res_sd["mean_p_shuttle"],
            "d_nz_cg": res_sd["d_nz_cg_mean_A"],
            "waters_4A_nz": res_sd["mean_waters_4A_nz"],
        },
        "T2.2_3phs": {
            "exc_delta": res_3phs["patch"]["exc_delta"],
            "q_sys": res_3phs["patch"]["total_system_charge_e"],
            "d_nz_cg": res_3phs["d_nz_cg_mean_A"],
            "chiral": res_3phs["chiral_sign_match_frac"],
            "e_min": res_3phs["e_min_kj_mol"],
        },
        "T2.2_spy003_reg": {
            "exc_delta": res_spy3["patch"]["exc_delta"],
            "d_nz_cg": res_spy3["d_nz_cg_mean_A"],
            "chiral": res_spy3["chiral_sign_match_frac"],
            "e_min": res_spy3["e_min_kj_mol"],
        },
        "T2.3_seeds": {
            "rep2_tag": res_r2["run_tag"], "rep2_seed": res_r2["vel_seed"], "rep2_pe": res_r2["mean_pe_kj_mol"],
            "rep3_tag": res_r3["run_tag"], "rep3_seed": res_r3["vel_seed"], "rep3_pe": res_r3["mean_pe_kj_mol"],
            "abs_pe_diff": report["T2.3"]["abs_pe_diff_kj_mol"],
        },
        "T2.3_apo_analyzer": {
            "sdy_long": apo_long,
            "sdy_dC6": apo_dc6,
        },
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
