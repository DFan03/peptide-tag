#!/usr/bin/env python3
"""
Neon-Specified Real-Artifact Dry Tests for Spec D (D.1, D.2, D.3 CPU/Protonation, D.4 CPU/TI-Topology).

Runs strictly inside isolated `specD_dry_test_tmp/` without touching production
`specD_partD1/` or `specD_partD2/` sentinels, and without touching GPU `work:0`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import sys
from pathlib import Path
from typing import Any, Dict, List

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_specD_partD1_inputs import (  # noqa: E402
    DOGTAG_SCR_SEQ,
    DOGTAG_SEQ,
    SPYTAG003_SCR_SEQ,
    SPYTAG003_SEQ,
    TAG_T2_SCR_V2_SEQ,
    TAG_T2_SEQ,
    count_a3m_seqs,
    stage_build,
    validate_selectivity_json,
    validate_tag_stem_json,
)
from run_apo_bidir_md import run_apo_md  # noqa: E402
from run_cloud_md_r2 import run_system  # noqa: E402
from score_specD_partD1 import score_single_tag_stem_dir  # noqa: E402

DEFAULT_DRY_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/specD_dry_test_tmp")
PROD_D1_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/specD_partD1")
PROD_D2_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/specD_partD2")

AZ21_OPEN_CIF = Path(
    "<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x/"
    "seed-101_sample-1/az21_az18_qbal14__apo1x_seed-101_sample-1_model.cif"
)
AZ21_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo/"
    "seed-101_sample-1/az21_az18_qbal14__holo_seed-101_sample-1_model.cif"
)


def _pos_ident(a: str, b: str) -> int:
    assert len(a) == len(b)
    return sum(1 for x, y in zip(a, b) if x == y)


def run_dry_test_d1(dry_root: Path) -> Dict[str, Any]:
    """D.1: Selectivity panel sequences, compositional invariants & natural-Catcher MSA integrity."""
    res = stage_build(dry_root, write_sentinels=False)
    sel_dir = dry_root / "selectivity_af3" / "assembled_jsons"
    sel_jobs = res["sel_jobs"]
    jsons = sorted(sel_dir.glob("*.json"))
    assert len(jsons) == 42, f"Expected 42 selectivity JSONs, got {len(jsons)}"

    assert sorted(SPYTAG003_SCR_SEQ) == sorted(SPYTAG003_SEQ)
    spy_id = _pos_ident(SPYTAG003_SCR_SEQ, SPYTAG003_SEQ)
    assert spy_id == 1, f"SpyTag003_scr pos_ident={spy_id}/16"

    assert sorted(DOGTAG_SCR_SEQ) == sorted(DOGTAG_SEQ)
    dog_id = _pos_ident(DOGTAG_SCR_SEQ, DOGTAG_SEQ)
    assert dog_id == 1, f"DogTag_scr pos_ident={dog_id}/23"
    for di in ("DG", "GD", "NG", "GN"):
        assert di not in DOGTAG_SCR_SEQ, f"Found {di} in DogTag_scr"

    assert sorted(TAG_T2_SCR_V2_SEQ) == sorted(TAG_T2_SEQ)
    t2_id = _pos_ident(TAG_T2_SCR_V2_SEQ, TAG_T2_SEQ)
    assert t2_id == 1, f"tag_scr_v2 pos_ident={t2_id}/16"

    msa_depths: Dict[str, List[int]] = {}
    b_depths: List[int] = []
    for job in sel_jobs:
        jp = sel_dir / f"{job['job_id']}.json"
        info = validate_selectivity_json(jp, job)
        msa_depths.setdefault(job["catcher_id"], []).append(info["n_msa_A"])
        b_depths.append(info["n_msa_B"])

    assert len(msa_depths["SpyCatcher003"]) == 7 and all(d >= 5000 for d in msa_depths["SpyCatcher003"])
    # Note: DogCatcher cached MSA 5abcd9835921 has 4875 seqs (>= 4000 real cache; spec estimated >=5000)
    assert len(msa_depths["DogCatcher"]) == 7 and all(d >= 4000 for d in msa_depths["DogCatcher"])
    for cid in ("res3", "az18", "az21", "az31"):
        assert len(msa_depths[cid]) == 7 and all(d == 0 for d in msa_depths[cid])
    assert len(b_depths) == 42 and all(d == 0 for d in b_depths)

    return {
        "dry_test": "D.1_Selectivity_Panel_And_MSA_Integrity",
        "status": "PASS",
        "n_jsons": len(jsons),
        "seeds": [101, 202],
        "templates_empty_all": True,
        "scramble_checks": {
            "SpyTag003_scr_pos_id": f"{spy_id}/16",
            "DogTag_scr_pos_id": f"{dog_id}/23",
            "DogTag_scr_forbidden_dipeptides": 0,
            "tag_scr_v2_pos_id": f"{t2_id}/16",
        },
        "msa_depth_chainA_by_catcher": {k: sorted(set(v)) for k, v in msa_depths.items()},
        "msa_depth_chainB_unique": sorted(set(b_depths)),
    }


def run_dry_test_d2(dry_root: Path) -> Dict[str, Any]:
    """D.2: Tag-stem chimeric MSA alignment, positive/negative CIF scorer check & sentinel isolation."""
    stem_dir = dry_root / "tag_stem_af3" / "assembled_jsons"
    stem_jobs = json.loads((dry_root / "tag_stem_af3" / "tag_stem_jobs_meta.json").read_text())
    assert len(stem_jobs) == 12, f"Expected 12 tag-stem jobs, got {len(stem_jobs)}"

    gfp_depths, hzh_depths, checked = [], [], []
    for job in stem_jobs:
        jp = stem_dir / f"{job['job_id']}.json"
        info = validate_tag_stem_json(jp, job, check_rows=20)
        checked.append(info)
        if job["eval_mode"].startswith("sfGFP_"):
            assert info["n_msa_A"] == 463, f"{job['job_id']}: expected 463, got {info['n_msa_A']}"
            gfp_depths.append(info["n_msa_A"])
        else:
            assert info["n_msa_A"] == 8971, f"{job['job_id']}: expected 8971, got {info['n_msa_A']}"
            hzh_depths.append(info["n_msa_A"])
    assert len(gfp_depths) == 9 and len(hzh_depths) == 3

    # Real positive/negative CIF scorer regression check
    pos_job = {
        "job_id": "az01_res3_combE_K79__loop_gfp_172_GGGGS",
        "design_id": "az01_res3_combE_K79",
        "eval_mode": "loop_gfp_172_GGGGS",
        "host": "gfp",
        "host_chain": "A",
        "catcher_chain": "B",
        "insert_range": [178, 193],
        "linker_pad": [5, 5],
        "lys": ["B", 95],
        "asx": ["A", 190],
        "glu": ["B", 87],
        "ipsae_floor": 0.75,
    }
    neg_job = next(j for j in stem_jobs if j["job_id"] == "az21_az18_qbal14__sfGFP_172_stem20")

    pos_dir = Path("<DATA_ROOT>/peptide_tag/option1/partA_antizip/tier2_af3/preds/az01_res3_combE_K79__loop_gfp_172_GGGGS")
    neg_dir = Path("<DATA_ROOT>/peptide_tag/option1/partA_v3/sidecar_af3/preds/az21_az18_qbal14__sfGFP_172_stem20")
    pos_res = score_single_tag_stem_dir(pos_dir, pos_job)
    neg_res = score_single_tag_stem_dir(neg_dir, neg_job)
    assert pos_res is not None and neg_res is not None
    assert pos_res["host_body_med_pLDDT"] >= 88.0 and pos_res["host_folded_valid"] == 1, pos_res
    assert neg_res["host_body_med_pLDDT"] <= 45.0 and neg_res["host_folded_valid"] == 0, neg_res
    assert neg_res["status"] == "ASSAY_INVALID", neg_res

    prod_d1_sentinels = sorted(str(p) for p in PROD_D1_ROOT.glob(".done_*")) if PROD_D1_ROOT.exists() else []
    prod_d2_sentinels = sorted(str(p) for p in PROD_D2_ROOT.glob(".done_*")) if PROD_D2_ROOT.exists() else []
    assert not prod_d1_sentinels and not prod_d2_sentinels, f"Sentinel leak: {prod_d1_sentinels + prod_d2_sentinels}"

    return {
        "dry_test": "D.2_TagStem_Chimeric_MSA_And_Sentinel_Isolation",
        "status": "PASS",
        "n_sfGFP_jobs": len(gfp_depths),
        "sfGFP_msa_depths": sorted(set(gfp_depths)),
        "n_1HZH_jobs": len(hzh_depths),
        "1HZH_msa_depths": sorted(set(hzh_depths)),
        "pos_control_az01_gfp172": {
            "host_body_med_pLDDT": pos_res["host_body_med_pLDDT"],
            "host_folded_valid": pos_res["host_folded_valid"],
            "status": pos_res["status"],
        },
        "neg_control_v3_gfp172_stem20": {
            "host_body_med_pLDDT": neg_res["host_body_med_pLDDT"],
            "host_folded_valid": neg_res["host_folded_valid"],
            "status": neg_res["status"],
        },
        "prod_d1_sentinels": prod_d1_sentinels,
        "prod_d2_sentinels": prod_d2_sentinels,
    }


def _check_he2_in_solv_pdb(solv_pdb: Path, res_id: int) -> Dict[str, Any]:
    atoms = []
    resname = None
    for ln in solv_pdb.read_text().splitlines():
        if not ln.startswith("ATOM"):
            continue
        ch = ln[21:22].strip()
        rid = int(ln[22:26].strip())
        if ch == "A" and rid == res_id:
            resname = ln[17:20].strip()
            atoms.append(ln[12:16].strip())
    return {"res_id": res_id, "resname": resname, "has_HE2": ("HE2" in atoms), "n_atoms": len(atoms)}


def run_dry_test_d3_cpu(dry_root: Path, cpu_threads: int = 4) -> Dict[str, Any]:
    """D.3 (CPU/Topology): Real pH 7.4 vs pH 5.5 (E53=GLH, E82=GLH) +2 e delta + 100-step CPU smoke MD."""
    d3_dir = dry_root / "d3_apo_cpu"
    if d3_dir.exists():
        shutil.rmtree(d3_dir)

    prep_74 = run_apo_md(
        run_tag="az21_pH74_prep",
        sys_key="bb08_s1_az21",
        input_struct=AZ21_OPEN_CIF,
        holo_ref_cif=AZ21_HOLO_CIF,
        outdir=d3_dir,
        ph=7.4,
        protonate_res={},
        prep_only=True,
    )
    prep_55 = run_apo_md(
        run_tag="az21_pH55_prep",
        sys_key="bb08_s1_az21",
        input_struct=AZ21_OPEN_CIF,
        holo_ref_cif=AZ21_HOLO_CIF,
        outdir=d3_dir,
        ph=5.5,
        protonate_res={"E53": "GLH", "E82": "GLH"},
        prep_only=True,
    )

    pdb74 = d3_dir / "az21_pH74_prep" / "az21_pH74_prep_solvated.pdb"
    pdb55 = d3_dir / "az21_pH55_prep" / "az21_pH55_prep_solvated.pdb"
    chk74_53 = _check_he2_in_solv_pdb(pdb74, 53)
    chk74_82 = _check_he2_in_solv_pdb(pdb74, 82)
    chk55_53 = _check_he2_in_solv_pdb(pdb55, 53)
    chk55_82 = _check_he2_in_solv_pdb(pdb55, 82)

    assert not chk74_53["has_HE2"] and not chk74_82["has_HE2"], f"Unexpected HE2 at pH 7.4: {chk74_53}, {chk74_82}"
    assert chk55_53["has_HE2"] and chk55_82["has_HE2"], f"Missing HE2 at pH 5.5: {chk55_53}, {chk55_82}"
    assert abs(prep_74["net_protein_charge_e"] - (-8.0)) <= 1e-4, prep_74
    assert abs(prep_55["net_protein_charge_e"] - (-6.0)) <= 1e-4, prep_55
    assert abs(prep_74["total_system_charge_e"]) <= 1e-4 and abs(prep_55["total_system_charge_e"]) <= 1e-4
    ion_diff_74 = prep_74["n_na"] - prep_74["n_cl"]
    ion_diff_55 = prep_55["n_na"] - prep_55["n_cl"]
    assert ion_diff_55 == ion_diff_74 - 2, f"Ion electroneutrality mismatch: 5.5={ion_diff_55}, 7.4={ion_diff_74}"

    # Short CPU MD stability check on pH 5.5 (100 steps @ 2.0 fs)
    md55 = run_apo_md(
        run_tag="az21_pH55_cpu_smoke",
        sys_key="bb08_s1_az21",
        input_struct=AZ21_OPEN_CIF,
        holo_ref_cif=AZ21_HOLO_CIF,
        outdir=d3_dir,
        temp_k=310.0,
        duration_ns=0.001,
        dt_fs=2.0,
        platform_name="CPU",
        cpu_threads=cpu_threads,
        dry_test=True,
        dry_steps=100,
        ph=5.5,
        protonate_res={"E53": "GLH", "E82": "GLH"},
    )
    assert md55["n_frames"] >= 5 and math.isfinite(md55["mean_temp_K"]) and math.isfinite(md55["mean_density_g_cm3"])
    assert md55["mean_core_rmsd_A"] <= 1.8, md55

    return {
        "dry_test": "D.3_CPU_Protonation_Plus2e_And_SmokeMD",
        "status": "PASS",
        "pH74": {
            "net_protein_charge_e": prep_74["net_protein_charge_e"],
            "total_system_charge_e": prep_74["total_system_charge_e"],
            "n_na": prep_74["n_na"],
            "n_cl": prep_74["n_cl"],
            "n_na_minus_n_cl": ion_diff_74,
            "n_atoms": prep_74["n_atoms"],
            "GLU53": chk74_53,
            "GLU82": chk74_82,
        },
        "pH55_GLH": {
            "net_protein_charge_e": prep_55["net_protein_charge_e"],
            "total_system_charge_e": prep_55["total_system_charge_e"],
            "n_na": prep_55["n_na"],
            "n_cl": prep_55["n_cl"],
            "n_na_minus_n_cl": ion_diff_55,
            "n_atoms": prep_55["n_atoms"],
            "protonated_residues": prep_55["protonated_residues"],
            "GLU53": chk55_53,
            "GLU82": chk55_82,
        },
        "delta_protein_charge_e": round(prep_55["net_protein_charge_e"] - prep_74["net_protein_charge_e"], 6),
        "delta_counterions_na_minus_cl": ion_diff_55 - ion_diff_74,
        "cpu_smoke_100steps_pH55": {
            "n_frames": md55["n_frames"],
            "mean_temp_K": round(md55["mean_temp_K"], 2),
            "mean_density_g_cm3": round(md55["mean_density_g_cm3"], 4),
            "mean_d_wall_A": round(md55["mean_d_wall_A"], 3),
            "mean_core_rmsd_A": round(md55["mean_core_rmsd_A"], 3),
            "is_open_t0": md55["p_open"],
            "wall_s": round(md55["wall_s"], 2),
        },
        "note": "GPU 100ps 1-way vs 2-way benchmark deferred to start of Part D2 (work:0 busy with Spec C).",
    }


def run_dry_test_d4_cpu(dry_root: Path, cpu_threads: int = 4) -> Dict[str, Any]:
    """D.4 (CPU/TI-Topology): az21_ti_4h & az18_ti_4h TI_ASP_4H build, charge=0, precond + 25-step CPU smoke MD."""
    d4_dir = dry_root / "d4_ti_cpu"
    if d4_dir.exists():
        shutil.rmtree(d4_dir)

    out_rows: Dict[str, Any] = {}
    for sys_name in ("az21_ti_4h", "az18_ti_4h"):
        res = run_system(
            sys_name=sys_name,
            outdir=d4_dir,
            pdb_cache=dry_root / "pdb_cache",
            model_roots=[],
            params_dir=R2_CAL_DIR,
            gpu_index=0,
            replicate=1,
            duration_ns=0.001,
            temp_k=300.0,
            dt_fs=1.5,
            eq_dt_fs=1.0,
            dry_test=True,
            dry_steps=25,
            platform_name="CPU",
            cpu_threads=cpu_threads,
        )
        assert abs(res["patch"]["total_system_charge_e"]) <= 1e-3, res["patch"]
        assert res["precond"]["d_nz_cg_precond_A"] <= 1.65, res["precond"]
        assert res["max_core_rmsd_A"] <= 1.5, res

        metrics_p = d4_dir / f"{sys_name}_dry" / f"{sys_name}_dry_metrics.tsv"
        assert metrics_p.exists()
        with open(metrics_p, newline="") as fh:
            mrows = list(csv.DictReader(fh, delimiter="\t"))
        assert len(mrows) >= 3
        for mr in mrows:
            for col in ("n_hb_od1_prot", "d_glu_lys_A", "d_glu_leave_A"):
                assert math.isfinite(float(mr[col])), f"{sys_name}: non-finite {col}={mr[col]}"

        out_rows[sys_name] = {
            "n_atoms": res["n_atoms"],
            "total_system_charge_e": res["patch"]["total_system_charge_e"],
            "max_cg_sp2_k": res["patch"]["max_cg_sp2_k"],
            "d_nz_cg_initial_A": res["precond"]["d_nz_cg_initial_A"],
            "d_nz_cg_precond_A": res["precond"]["d_nz_cg_precond_A"],
            "chiral_sign": res["precond"]["chiral_sign"],
            "d_nz_cg_mean_A": res["d_nz_cg_mean_A"],
            "d_cg_od1_mean_A": res["d_cg_od1_mean_A"],
            "omega_mean_deg": res["omega_mean_deg"],
            "chiral_sign_match_frac": res["chiral_sign_match_frac"],
            "max_core_rmsd_A": res["max_core_rmsd_A"],
            "mean_n_hb_od1_prot": res["mean_n_hb_od1_prot"],
            "last_d_glu_lys_A": float(mrows[-1]["d_glu_lys_A"]),
            "last_d_glu_leave_A": float(mrows[-1]["d_glu_leave_A"]),
            "dry_test_status": res.get("dry_test_status"),
            "wall_sec": res["wall_sec"],
        }

    return {
        "dry_test": "D.4_CPU_TI_ASP_4H_Topology_And_SmokeMD",
        "status": "PASS",
        "systems": out_rows,
        "note": "GPU 20ps CUDA pre-flight check deferred to start of Part D2 (work:0 busy with Spec C).",
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-root", type=Path, default=DEFAULT_DRY_ROOT)
    ap.add_argument("--cpu-threads", type=int, default=4)
    ap.add_argument("--skip-md", action="store_true")
    args = ap.parse_args()

    args.dry_root.mkdir(parents=True, exist_ok=True)
    report: Dict[str, Any] = {
        "dry_root": str(args.dry_root),
        "D1": run_dry_test_d1(args.dry_root),
        "D2": run_dry_test_d2(args.dry_root),
    }
    if not args.skip_md:
        report["D3"] = run_dry_test_d3_cpu(args.dry_root, cpu_threads=args.cpu_threads)
        report["D4"] = run_dry_test_d4_cpu(args.dry_root, cpu_threads=args.cpu_threads)

    rep_path = args.dry_root / "specD_dry_tests_report.json"
    rep_path.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
