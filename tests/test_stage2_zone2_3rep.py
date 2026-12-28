#!/usr/bin/env python3
"""Regression tests for Zone-2 3-rep b1_p_dnz_lt4p5 propagation into Stage-2 scoring."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from run_depth_first_stage2_orchestrator import (
    _extract_b1_p_dnz,
    evaluate_b1_summary_v311,
    process_candidate,
)
from score_v31_candidate import score_stage2


def _base_s2_raw(b1_p_dnz: float) -> dict:
    return {
        "catcher_id": "test_z2_cand",
        "chemistry": "KD",
        "pI": 5.5,
        "CamSol_min7": -0.2,
        "apo1x_ptm_mean": 0.90,
        "holo_ipsae_mean": 0.85,
        "frac_cat_comp_15": 1.0,
        "apo2x_ipsae_1s": 0.15,
        "scr_ipsae_mean": 0.10,
        "ros_dG": -70.0,
        "ros_sc": 0.78,
        "pka_acid": 7.5,
        "dpka": 1.2,
        "n_charged4_af3": 0,
        "n_pol4_af3": 0,
        "max_shell1_farep": 1.0,
        "d_E_D_postrelax": 2.9,
        "apo310_core_rmsd": 1.5,
        "apo350_lh_rmsd": 2.0,
        "lh_sasa": 16.0,
        "lh_patch": 400.0,
        "b1_p_dnz_lt4p5": b1_p_dnz,
        "b1_tag_int_mean": 1.012,
        "b1_fitcore_b_rmsd": 1.611,
        "ti_wat4_mean": 0.0,
        "ti_dl_mean": 2.8,
        "ti_p_shuttle": 0.95,
    }


def _b1_summary(p_dnz: float) -> dict:
    return {
        "glu_res_name": "GLH",
        "min_img_gate_pass": True,
        "b1_p_dnz_lt4p5": p_dnz,
        "p_tag_retained_lt4A": 1.0,
        "b1_fitcore_b_rmsd_A": 1.611,
        "mean_tag_internal_rmsd_A": 1.012,
        "d_nz_cg_mean_A": 3.5,
        "mean_waters_4A_nz": 0.0,
        "mean_d_glu_leave_A": 2.707,
        "mean_n_hb_od1_triad": 0.9,
        "mean_n_hb_od1_prot": 0.1,
        "frac_dir_he2_od2": 0.8,
        "mean_d_glu_lys_A": 3.1,
    }


def _write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def _write_monomer_apo_dir(apo_dir: Path, stem: str, *, core_rmsd: float, lh_rmsd: float) -> None:
    apo_dir.mkdir(parents=True, exist_ok=True)
    pdb = apo_dir / f"{stem}_solvated.pdb"
    pdb.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    _write_json(
        apo_dir / f"{stem}_summary.json",
        {
            "apo_monomer_verified": True,
            "n_protein_chains_simulated": 1,
            "freesasa_status": "OK",
            "mean_core_rmsd_A": core_rmsd,
            "last_half_core_rmsd_A": lh_rmsd,
            "last_half_hyd_sasa_per_res_A2": 16.0,
            "last_half_max_hyd_patch_A2": 400.0,
        },
    )


def _setup_full_8_leg_work_dir(tmp_path: Path, name: str, b1_reps: list[float]) -> tuple[dict, Path, Path]:
    work_sync = tmp_path / "sync"
    work_cif = tmp_path / f"{name}.cif"
    work_cif.write_text("# dummy cif\n", encoding="utf-8")
    for idx, val in enumerate(b1_reps, start=1):
        d = work_sync / f"b1_holo_neut_{name}_rep{idx}"
        _write_json(d / f"{d.name}_summary.json", _b1_summary(val))
    for idx in (1, 2, 3):
        d = work_sync / f"{name}__ti_2ns_rep{idx}"
        _write_json(
            d / f"{d.name}_summary.json",
            {
                "mean_waters_4A_nz": 0.0,
                "mean_d_glu_leave_A": 2.8,
                "mean_n_hb_od1_triad": 0.85,
                "mean_n_hb_od1_prot": 0.1,
                "mean_p_shuttle": 0.95,
            },
        )
    _write_monomer_apo_dir(
        work_sync / f"{name}_apo_pH74_310K",
        f"{name}_apo_pH74_310K",
        core_rmsd=1.5,
        lh_rmsd=1.5,
    )
    _write_monomer_apo_dir(
        work_sync / f"{name}_apo_pH74_350K",
        f"{name}_apo_pH74_350K",
        core_rmsd=1.8,
        lh_rmsd=2.0,
    )
    cand = {
        "name": name,
        "catcher_id": name,
        "chemistry": "Lys-Asp",
        "is_denovo": True,
        "work_sync_dir": str(work_sync),
        "work_input_cif": str(work_cif),
        "lys": ["B", 10],
        "glu": ["A", 50],
        "asx": ["A", 80],
        "catcher_aa": "A" * 100,
        "tag_aa": "G" * 15,
        "stage1a_metrics": {
            "pI": 5.5,
            "CamSol_min7": -0.2,
            "apo1x_ptm_mean": 0.90,
            "holo_ipsae_mean": 0.85,
            "frac_cat_comp_15": 1.0,
            "apo2x_ipsae_1s": 0.15,
            "scr_ipsae_mean": 0.10,
            "ros_dG": -70.0,
            "ros_sc": 0.78,
            "pka_acid": 7.5,
            "dpka": 1.2,
            "n_charged4_af3": 0,
            "n_pol4_af3": 0,
            "max_shell1_farep": 1.0,
            "d_E_D_postrelax": 2.9,
        },
    }
    return cand, tmp_path / "queue", tmp_path / "finalists"


def test_zone2_3rep_positive_pass_end_to_end(tmp_path: Path) -> None:
    """(a) [0.72, 1.00, 0.98] -> mean3=0.90 >= 0.80 & 2/3 >= 0.75 -> ORDER_LOCK_RECOMMENDED."""
    reps = [0.72, 1.00, 0.98]
    ev = evaluate_b1_summary_v311(_b1_summary(0.72), chemistry="KD", b1_p_dnz_reps=reps)
    assert ev["pass"] is True
    assert ev["status"] == "PASS"
    assert ev["b1_p_dnz_lt4p5_mean3"] == pytest.approx(0.90)
    assert ev["b1_p_dnz_reps_ge075"] == 2
    assert ev["b1_p_dnz_lt4p5_reps"] == reps

    cand, qroot, fdir = _setup_full_8_leg_work_dir(tmp_path, "cand_z2_pass", reps)
    out = process_candidate(cand, queue_root=qroot, finalists_dir=fdir)
    assert out["state"] == "ORDER_LOCK_RECOMMENDED"
    assert out["verdict"] is not None
    assert out["verdict"]["order_lock_recommended"] is True
    assert out["verdict"]["b1_eval"]["b1_p_dnz_lt4p5_reps"] == reps
    assert out["verdict"]["b1_eval"]["b1_p_dnz_lt4p5_mean3"] == pytest.approx(0.90)
    assert out["verdict"]["b1_eval"]["b1_p_dnz_reps_ge075"] == 2
    assert out["verdict"]["stage2_score"]["layer_a_pass"] is True
    assert out["verdict"]["stage2_score"]["layer_a_fails"] == []


def test_zone2_3rep_fail_low_mean(tmp_path: Path) -> None:
    """(b) [0.72, 0.70, 0.74] -> mean3=0.72 < 0.80 -> FAIL."""
    reps = [0.72, 0.70, 0.74]
    ev = evaluate_b1_summary_v311(_b1_summary(0.72), chemistry="KD", b1_p_dnz_reps=reps)
    assert ev["pass"] is False
    assert ev["status"] == "REJECTED_B1_1REP"
    assert ev["b1_p_dnz_lt4p5_mean3"] == pytest.approx(0.72)
    assert ev["b1_p_dnz_reps_ge075"] == 0

    raw = _base_s2_raw(0.72)
    raw["b1_p_dnz_lt4p5_reps"] = reps
    s2 = score_stage2(raw, is_denovo=True)
    assert s2["layer_a_pass"] is False
    assert any("Zone-2 3-rep FAIL" in f for f in s2["layer_a_fails"])

    cand, qroot, fdir = _setup_full_8_leg_work_dir(tmp_path, "cand_z2_low_mean", reps)
    out = process_candidate(cand, queue_root=qroot, finalists_dir=fdir)
    assert out["state"] == "REJECTED_B1_1REP"
    assert out["emitted_jobs"] == []


def test_zone2_3rep_fail_only_one_rep_ge_075(tmp_path: Path) -> None:
    """(c) [0.72, 0.74, 0.99] -> mean3=0.8167 >= 0.80, but only 1/3 >= 0.75 -> FAIL."""
    reps = [0.72, 0.74, 0.99]
    ev = evaluate_b1_summary_v311(_b1_summary(0.72), chemistry="KD", b1_p_dnz_reps=reps)
    assert ev["pass"] is False
    assert ev["status"] == "REJECTED_B1_1REP"
    assert ev["b1_p_dnz_lt4p5_mean3"] == pytest.approx(0.816667, abs=1e-5)
    assert ev["b1_p_dnz_reps_ge075"] == 1

    raw = _base_s2_raw(0.72)
    raw["b1_p_dnz_lt4p5_reps"] = reps
    s2 = score_stage2(raw, is_denovo=True)
    assert s2["layer_a_pass"] is False
    assert any("Zone-2 3-rep FAIL" in f for f in s2["layer_a_fails"])

    cand, qroot, fdir = _setup_full_8_leg_work_dir(tmp_path, "cand_z2_one_ge075", reps)
    out = process_candidate(cand, queue_root=qroot, finalists_dir=fdir)
    assert out["state"] == "REJECTED_B1_1REP"
    assert out["emitted_jobs"] == []


def test_zone2_single_rep_fail_closed_awaiting_3rep(tmp_path: Path) -> None:
    """(d) Single-rep Zone-2 [0.72] -> still 'awaiting 3-rep mean' (fail-closed) & ZONE2 enqueue."""
    ev = evaluate_b1_summary_v311(_b1_summary(0.72), chemistry="KD", b1_p_dnz_reps=None)
    assert ev["pass"] is False
    assert ev["status"] == "ZONE2"

    raw = _base_s2_raw(0.72)
    s2 = score_stage2(raw, is_denovo=True)
    assert s2["layer_a_pass"] is False
    assert any("awaiting 3-rep mean" in f for f in s2["layer_a_fails"])

    cand, qroot, fdir = _setup_full_8_leg_work_dir(tmp_path, "cand_z2_1rep", [0.72])
    out = process_candidate(cand, queue_root=qroot, finalists_dir=fdir)
    assert out["state"] == "ZONE2"
    assert len(out["emitted_jobs"]) == 2
    assert {j["replicate"] for j in out["emitted_jobs"]} == {2, 3}


def test_extract_b1_p_dnz_does_not_mask_explicit_null() -> None:
    assert _extract_b1_p_dnz({"b1_p_dnz_lt4p5": None, "p_tag_retained_lt4A": 1.0}) is None
    assert _extract_b1_p_dnz({"b1_p_dnz_lt4p5": 0.72, "p_tag_retained_lt4A": 1.0}) == 0.72
    assert _extract_b1_p_dnz({"p_tag_retained_lt4A": 0.91}) == 0.91
