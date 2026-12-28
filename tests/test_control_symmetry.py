#!/usr/bin/env python3
"""Control-symmetry & v3.1.1 single-source-of-truth gate tests (config/gates_v3_1_1_locked.yaml)."""
from __future__ import annotations

import statistics
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
for _p in (
    str(REPO_ROOT / "scripts"),
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import run_cloud_colab_overflow as overflow_mod
from run_wave12a_preaf3_v3 import select_diverse_w12a_v3
from score_v31_candidate import (
    check_layer_a,
    compute_qc_warnings,
    resolve_propka_v31_inputs,
    score_stage1a,
    score_stage2,
)
from v3_gates import (
    GATES_V30_YAML,
    GATES_V31_YAML,
    GATES_V311_YAML,
    compute_gates_sha256,
    eval_hard_hygiene_v3,
    eval_pre_af3_harvest_v3,
    eval_stage1a_v3,
    eval_stage2a_b1_holo_neut_v3,
    eval_stage2b_ti_v3,
    eval_stage2c_apo_v3,
    is_fold_kill_1rep,
    is_fold_kill_2sib,
    load_gates_v3,
    stamp_gates_metadata,
)

# Real disk control metrics verified by Carbon High pre-lock audit (2026-12-21)
REAL_CTL_SPY003 = {
    "catcher_id": "ctl_spy003",
    "chemistry": "KD",
    "pI": 3.9862,
    "CamSol_min7": -0.35,
    "apo1x_ptm_mean": 0.7164,
    "holo_ipsae_mean": 0.6453,
    "frac_cat_comp_15": 0.80,
    "apo2x_ipsae_1s": 0.014,
    "p0b_pass_frac_v31": 1.0,
    "ros_dG": -70.0642,
    "ros_sc": 0.783,
    "max_shell1_farep": 1.3628,
    "d_E_D_postrelax": 2.4700,
    "pka_acid": 6.962,
    "dpka": 3.037,
    "n_pol4_af3": 0.0,
    "n_charged4_af3": 0.0,
    "apo310_core_rmsd": 2.117,
    "apo350_lh_rmsd": 2.802,
    "lh_sasa": 16.482,
    "b1_p_dnz_lt4p5": 0.9125,
    "b1_tag_int_mean": 1.5519,
    "b1_fitcore_b_rmsd": 2.210,
    "ti_wat4_mean": 0.14,
    "ti_dl_mean": 3.1703,
    "ti_p_shuttle": 0.22,
}

REAL_CTL_DOG = {
    "catcher_id": "ctl_dog",
    "chemistry": "KN",
    "pI": 5.6772,
    "CamSol_min7": -0.5071,
    "apo1x_ptm_mean": 0.788,
    "holo_ipsae_mean": 0.7874,
    "frac_cat_comp_15": 1.0,
    "apo2x_ipsae_1s": 0.157,
    "p0b_pass_frac_v31": 1.0,
    "ros_dG": -65.3624,
    "ros_sc": 0.7742,
    "max_shell1_farep": 1.8726,
    "d_E_D_postrelax": 2.8634,
    "pka_acid": 6.852,
    "dpka": 0.538,
    "n_pol4_af3": 0.0,
    "n_charged4_af3": 0.0,
    "apo310_core_rmsd": 1.473,
    "apo350_lh_rmsd": 1.580,
    "lh_sasa": 20.739,
    "b1_p_dnz_lt4p5": 1.0,
    "b1_tag_int_mean": 1.1306,
    "b1_fitcore_b_rmsd": 1.515,
    "ti_wat4_mean": 0.0,
    "ti_dl_mean": 3.4267,
    "ti_p_shuttle": 0.1433,
}


def test_gates_metadata_and_sha256_stamp() -> None:
    cfg = load_gates_v3()
    assert cfg["gates_version"] == "3.1.1"
    assert cfg["status"] == "FROZEN_V3_1_1"
    sha = compute_gates_sha256()
    assert len(sha) == 64
    int(sha, 16)
    rec = stamp_gates_metadata({"catcher_id": "test"})
    assert rec["gates_version"] == "3.1.1"
    assert rec["gates_sha256"] == sha

    # Legacy v3.0 and v3.1.0 YAMLs must remain untouched on disk
    assert GATES_V30_YAML.is_file()
    v30_sha = compute_gates_sha256(GATES_V30_YAML)
    assert v30_sha.startswith("139ebe387491")
    v30_cfg = load_gates_v3(GATES_V30_YAML)
    assert v30_cfg["gates_version"] == "3.0.0"

    assert GATES_V31_YAML.is_file()
    v31_sha = compute_gates_sha256(GATES_V31_YAML)
    assert v31_sha.startswith("940975adcb27")
    v31_cfg = load_gates_v3(GATES_V31_YAML)
    assert v31_cfg["gates_version"] == "3.1.0"
    assert GATES_V311_YAML.is_file()


def test_ctl_spy003_and_ctl_dog_real_v31_s1a_and_s2() -> None:
    # Real ctl_spy003 across S1A & S2 (allow_legacy_control_partial=True since scr_ipsae_mean omitted in benchmark table)
    s1a_spy = score_stage1a(REAL_CTL_SPY003, is_denovo=True, allow_legacy_control_partial=True)
    assert s1a_spy["layer_a_pass"] is True
    assert s1a_spy["layer_a_incomplete"] is False
    assert s1a_spy["logit"] >= -0.2533
    assert s1a_spy["route_to_md"] is True
    assert s1a_spy["gates_version"] == "3.1.1"

    s2_spy = score_stage2(REAL_CTL_SPY003, is_denovo=True, allow_legacy_control_partial=True)
    assert s2_spy["layer_a_pass"] is True
    assert s2_spy["layer_a_incomplete"] is False
    assert s2_spy["logit"] >= 0.0618
    assert s2_spy["order_lock_recommended"] is True
    assert s2_spy["p0b_superseded_by_apo_md"] is True

    # All 5 fresh ctl_spy003 b1 reps pass v3.1 bounds (p_dnz 0.865-0.950, fitcore 1.434-3.041)
    for p_dnz, fc in ((0.865, 3.041), (0.950, 1.434), (0.9125, 2.210), (0.890, 2.500), (0.940, 1.850)):
        rep = {**REAL_CTL_SPY003, "b1_p_dnz_lt4p5": p_dnz, "b1_fitcore_b_rmsd": fc}
        ev = score_stage2(rep, is_denovo=True, allow_legacy_control_partial=True)
        assert ev["order_lock_recommended"] is True

    # Real ctl_dog across S1A & S2
    s1a_dog = score_stage1a(REAL_CTL_DOG, is_denovo=True, allow_legacy_control_partial=True)
    assert s1a_dog["layer_a_pass"] is True
    assert s1a_dog["route_to_md"] is True
    s2_dog = score_stage2(REAL_CTL_DOG, is_denovo=True, allow_legacy_control_partial=True)
    assert s2_dog["layer_a_pass"] is True
    assert s2_dog["logit"] >= 0.0618
    assert s2_dog["order_lock_recommended"] is True

    # All 3 fresh ctl_dog b1 fitcore reps pass (1.089-1.926)
    for fc in (1.089, 1.515, 1.926):
        rep = {**REAL_CTL_DOG, "b1_fitcore_b_rmsd": fc}
        assert score_stage2(rep, is_denovo=True, allow_legacy_control_partial=True)["order_lock_recommended"] is True


def test_real_negative_vetoes_and_fail_closed_incomplete() -> None:
    # 1. ctl_spy003_e77q: pka_acid=None must hard-fail even if pKa_dyad_high exists
    e77q = {
        **REAL_CTL_SPY003,
        "catcher_id": "ctl_spy003_e77q",
        "pka_acid": None,
        "pKa_dyad_high": 7.5,
        "dpka": None,
        "ros_sc": 0.7626,
        "max_shell1_farep": 1.2103,
        "d_E_D_postrelax": 2.4306,
    }
    e77q_res = score_stage1a(e77q, is_denovo=True, allow_legacy_control_partial=True)
    assert e77q_res["layer_a_pass"] is False
    assert e77q_res["layer_a_incomplete"] is True
    assert e77q_res["route_to_md"] is False
    assert any("pka_acid=None" in f for f in e77q_res["layer_a_fails"])

    # 2. L98_50_w12a_1: n_charged4_af3=2 Layer A veto despite positive Layer B logit
    l98 = {
        **REAL_CTL_SPY003,
        "catcher_id": "L98_50_w12a_1",
        "frac_cat_comp_15": 1.0,
        "ros_dG": -72.0,
        "ros_sc": 0.7283,
        "pka_acid": 7.2,
        "dpka": 1.5,
        "n_pol4_af3": 0.0,
        "n_charged4_af3": 2.0,
        "p0b_pass_frac_v31": 0.8667,
        "scr_ipsae_mean": 0.05,
    }
    l98_res = score_stage1a(l98, is_denovo=True)
    assert l98_res["logit"] > 0.0
    assert l98_res["layer_a_pass"] is False
    assert l98_res["route_to_md"] is False
    assert any("n_charged4_af3" in f for f in l98_res["layer_a_fails"])

    # 3. ctl_dnipb1_split: p0b=0.0, ros_dG=-40.3 must fail S1A Layer A
    dnipb1 = {
        **REAL_CTL_SPY003,
        "catcher_id": "ctl_dnipb1_split",
        "apo1x_ptm_mean": 0.416,
        "p0b_pass_frac_v31": 0.0,
        "ros_dG": -40.3,
        "ros_sc": 0.7358,
        "max_shell1_farep": 1.0078,
        "d_E_D_postrelax": 3.6961,
        "pka_acid": 4.683,
        "dpka": 5.558,
        "scr_ipsae_mean": 0.05,
    }
    dn_res = score_stage1a(dnipb1, is_denovo=True)
    assert dn_res["layer_a_pass"] is False
    assert dn_res["route_to_md"] is False
    assert any("p0b_pass_frac_v31" in f for f in dn_res["layer_a_fails"])
    assert any("ros_dG" in f for f in dn_res["layer_a_fails"])

    # 4. Missing required field -> layer_a_incomplete=True blocks lock (fail-closed)
    missing_fitcore = {k: v for k, v in REAL_CTL_SPY003.items() if k != "b1_fitcore_b_rmsd"}
    missing_fitcore["scr_ipsae_mean"] = 0.05
    inc_res = score_stage2(missing_fitcore, is_denovo=True)
    assert inc_res["layer_a_incomplete"] is True
    assert inc_res["layer_a_pass"] is False
    assert "b1_fitcore_b_rmsd" in inc_res["missing_required_fields"]
    assert inc_res["order_lock_recommended"] is False

    # 5. Threshold inversion fix: logits in [-0.355, -0.2533) get route_to_md=False AND high_confidence_s1a=False
    s1a_cfg = load_gates_v3()["layer_b_v31"]["thresholds"]
    assert s1a_cfg["tau_s1a_high_conf"] > s1a_cfg["tau_s1a_route"]
    assert s1a_cfg["tau_s1a_route"] == -0.2533
    assert s1a_cfg["tau_s1a_high_conf"] == 0.0
    assert s1a_cfg["tau_s2_lock"] == 0.0618

    # 6. PROPKA3 dyad-root guard: KD must select pka_dyad_high_med (NOT low-root pka_acid)
    guarded = resolve_propka_v31_inputs(
        {"pka_acid": 4.379, "pka_dyad_high_med": 8.131, "dpka_med": 1.95, "protoA_dpka_deghost": -1.2},
        chemistry="KD",
    )
    assert guarded["pka_acid"] == 8.131
    assert guarded["dpka"] == 1.95

    # 7. At S2, static p0b_pass_frac_v31 is superseded by explicit-water apo MD
    s2_low_p0b = {**REAL_CTL_SPY003, "p0b_pass_frac_v31": 0.0, "scr_ipsae_mean": 0.05, "lh_patch": 500.0}
    s2_ev = score_stage2(s2_low_p0b, is_denovo=True)
    assert s2_ev["p0b_superseded_by_apo_md"] is True
    assert s2_ev["order_lock_recommended"] is True
    assert check_layer_a(s2_low_p0b, stage="S1A", is_denovo=True)["layer_a_pass"] is False

    # 8. v3.1.1 fail-closed lh_patch (> 950.0 or missing on de novo S2)
    s2_no_patch = {**REAL_CTL_SPY003, "scr_ipsae_mean": 0.05}
    s2_np_ev = score_stage2(s2_no_patch, is_denovo=True)
    assert s2_np_ev["layer_a_incomplete"] is True
    assert "lh_patch" in s2_np_ev["missing_required_fields"]
    assert s2_np_ev["order_lock_recommended"] is False
    s2_big_patch = {**s2_no_patch, "lh_patch": 960.0}
    assert score_stage2(s2_big_patch, is_denovo=True)["order_lock_recommended"] is False


def test_ctl_spy003_and_ctl_dog_real_stage2a_b1_holo_neut() -> None:
    spy = eval_stage2a_b1_holo_neut_v3(
        chemistry="KD",
        glu_ok=True,
        min_img_gate_pass=True,
        p_tag_retained_lt4A=0.805,
        mean_tag_aligned_rmsd_A=6.762,
        b1_tag_int_mean=1.5519,
        d_nz_cg_mean_A=3.7692,
        wat4=0.0,
        d_glu_leave=3.529,
        hb_tri=0.973,
        hb_prot=0.0,
        d_glu_lys=3.139,
        b1_p_dnz_lt4p5=0.9125,
        b1_fitcore_b_rmsd_A=1.434,
    )
    assert spy["pass"] is True
    assert spy["primary_ok"] is True

    dog = eval_stage2a_b1_holo_neut_v3(
        chemistry="KN",
        glu_ok=True,
        min_img_gate_pass=True,
        p_tag_retained_lt4A=1.0,
        mean_tag_aligned_rmsd_A=1.735,
        b1_tag_int_mean=1.1306,
        d_nz_cg_mean_A=3.6347,
        wat4=0.0,
        d_glu_leave=5.972,
        hb_tri=0.797,
        hb_prot=0.018,
        d_glu_lys=2.744,
        b1_p_dnz_lt4p5=1.0,
        b1_fitcore_b_rmsd_A=1.515,
    )
    assert dog["pass"] is True
    assert dog["bridge_ok"] is True

    # Pivot guard: rigid helix drift > 4.0 A fails even with high p_dnz
    pivot = eval_stage2a_b1_holo_neut_v3(
        chemistry="KD",
        glu_ok=True,
        min_img_gate_pass=True,
        p_tag_retained_lt4A=0.95,
        mean_tag_aligned_rmsd_A=1.5,
        b1_tag_int_mean=1.5,
        d_nz_cg_mean_A=3.6,
        wat4=0.0,
        d_glu_leave=3.4,
        hb_tri=0.9,
        b1_p_dnz_lt4p5=0.95,
        b1_fitcore_b_rmsd_A=4.35,
    )
    assert pivot["pass"] is False
    assert pivot["fitcore_ok"] is False

    # Zone-2 3-rep rescue: rep1=0.755 with mean3 >= 0.80 & 2/3 >= 0.75 passes
    z2_pass = eval_stage2a_b1_holo_neut_v3(
        chemistry="KD",
        glu_ok=True,
        min_img_gate_pass=True,
        mean_tag_aligned_rmsd_A=2.0,
        b1_tag_int_mean=2.0,
        d_nz_cg_mean_A=3.6,
        wat4=0.0,
        d_glu_leave=3.4,
        hb_tri=0.9,
        b1_p_dnz_lt4p5=0.755,
        b1_fitcore_b_rmsd_A=2.0,
        b1_p_dnz_lt4p5_reps=[0.755, 0.84, 0.82],
    )
    assert z2_pass["pass"] is True


def test_ctl_spy003_and_ctl_dog_real_stage2b_ti_3x2ns() -> None:
    spy_reps = [
        {"wat4": 0.0, "dl": 2.824, "hb_tot": 0.15},
        {"wat4": 0.0, "dl": 3.028, "hb_tot": 0.975},
        {"wat4": 0.0, "dl": 3.654, "hb_tot": 0.975},
    ]
    spy_ev = eval_stage2b_ti_v3(
        chemistry="KD",
        ti_wat4_med=statistics.median(r["wat4"] for r in spy_reps),
        ti_d_leave_med=statistics.median(r["dl"] for r in spy_reps),
        ti_hb_tot_med=statistics.median(r["hb_tot"] for r in spy_reps),
    )
    assert spy_ev["pass"] is True

    dog_reps = [
        {"wat4": 0.0, "dl": 3.090, "hb_tot": 1.0},
        {"wat4": 0.0, "dl": 2.950, "hb_tot": 1.0},
        {"wat4": 0.0, "dl": 3.401, "hb_tot": 1.0},
    ]
    dog_ev = eval_stage2b_ti_v3(
        chemistry="KN",
        ti_wat4_med=statistics.median(r["wat4"] for r in dog_reps),
        ti_d_leave_med=statistics.median(r["dl"] for r in dog_reps),
        ti_hb_tot_med=0.0,
    )
    assert dog_ev["pass"] is True

    # v3.1.1: ctl_snoop with ti_hb_tot_med=0.0 passes (hb_tot requirement dropped)
    snoop_ev = eval_stage2b_ti_v3(
        chemistry="KN",
        ti_wat4_med=0.0,
        ti_d_leave_med=3.20,
        ti_hb_tot_med=0.0,
    )
    assert snoop_ev["pass"] is True


def test_ctl_spy003_and_ctl_dog_real_stage2c_apo_and_blowout() -> None:
    spy_apo = eval_stage2c_apo_v3(
        apo310_core_rmsd=statistics.median([2.215, 2.075, 2.214]),
        apo350_last_half_core_rmsd=statistics.median([3.618, 2.422, 2.721]),
        apo350_last_half_hyd_sasa=22.5,
        apo350_last_half_max_patch=750.0,
    )
    assert spy_apo["pass"] is True
    assert "APO350_LH_HYD_SASA_SOFT" in spy_apo["soft_flags"]
    assert "APO350_LH_MAX_PATCH_SOFT" in spy_apo["soft_flags"]

    dog_apo = eval_stage2c_apo_v3(
        apo310_core_rmsd=statistics.median([1.692, 1.686]),
        apo350_last_half_core_rmsd=statistics.median([2.068, 1.719]),
    )
    assert dog_apo["pass"] is True

    blowout = eval_stage2c_apo_v3(
        apo310_core_rmsd=3.10,
        apo350_last_half_core_rmsd=3.60,
        apo350_last_half_hyd_sasa=25.5,
        apo350_last_half_max_patch=960.0,
    )
    assert blowout["pass"] is False
    assert set(blowout["fails"]) == {
        "APO310_CORE_RMSD",
        "APO350_LH_CORE_RMSD_BLOWOUT",
        "APO350_LH_HYD_SASA_BLOWOUT",
        "APO350_LH_MAX_PATCH_BLOWOUT",
    }


def test_stage1a_qc_qt_retired_apo2x_grayzone_and_p0b_nnhb() -> None:
    # ctl_dog real metrics with positive qC*qT and apo2x=0.3826 (<0.40) pass v3.1.1
    ev = eval_stage1a_v3(
        apo1x_ptm_mean=REAL_CTL_DOG["apo1x_ptm_mean"],
        holo_ipsae_mean=REAL_CTL_DOG["holo_ipsae_mean"],
        apo2x_ipsae=0.3826,
        scr_ipsae_mean=0.10,
        p0b_nnHB=5,
        ros_dG=REAL_CTL_DOG["ros_dG"],
        ros_pack=0.585,
        ros_sc=REAL_CTL_DOG["ros_sc"],
        pka_acid=6.35,
        dpka=REAL_CTL_DOG["dpka"],
        cycA=2.8,
        rism_ion=None,
        qC_x_qT=+4.5,
        is_denovo=True,
        chemistry="KN",
    )
    assert ev["stage1a_pass"] is True

    # Grayzone fail: 1s=0.516, 3s=0.493, iptm3=0.77
    ev_gz = eval_stage1a_v3(
        apo1x_ptm_mean=REAL_CTL_SPY003["apo1x_ptm_mean"],
        holo_ipsae_mean=REAL_CTL_SPY003["holo_ipsae_mean"],
        apo2x_ipsae=0.516,
        apo2x_ipsae_3s_mean=0.493,
        apo2x_iptm_3s_mean=0.77,
        is_denovo=True,
        ros_dG=-70.0,
        ros_sc=0.75,
        chemistry="KD",
    )
    assert ev_gz["stage1a_pass"] is False
    assert "APO2X_GRAYZONE_NEEDS_3S" in ev_gz["fails"]

    # Natural control with apo2x=0.5724 (<0.60, is_denovo=False) passes
    ev_nat = eval_stage1a_v3(
        apo1x_ptm_mean=REAL_CTL_SPY003["apo1x_ptm_mean"],
        holo_ipsae_mean=REAL_CTL_SPY003["holo_ipsae_mean"],
        apo2x_ipsae=0.5724,
        is_denovo=False,
        ros_dG=-70.0,
        ros_sc=0.75,
        chemistry="KD",
    )
    assert ev_nat["stage1a_pass"] is True

    # Hard blowout: w10d_out_L108_b29 (1s=0.659) fails
    ev_blow = eval_stage1a_v3(
        apo1x_ptm_mean=REAL_CTL_SPY003["apo1x_ptm_mean"],
        holo_ipsae_mean=REAL_CTL_SPY003["holo_ipsae_mean"],
        apo2x_ipsae=0.659,
        p0b_nnHB=2,
        ros_dG=REAL_CTL_SPY003["ros_dG"],
        ros_sc=REAL_CTL_SPY003["ros_sc"],
        is_denovo=True,
        chemistry="KD",
    )
    assert ev_blow["stage1a_pass"] is False
    assert "APO2X_BLOWOUT" in ev_blow["fails"]

    # SCR_IPSAE fail
    ev_scr = eval_stage1a_v3(
        apo1x_ptm_mean=REAL_CTL_SPY003["apo1x_ptm_mean"],
        holo_ipsae_mean=REAL_CTL_SPY003["holo_ipsae_mean"],
        apo2x_ipsae=0.10,
        scr_ipsae_mean=0.6451,
        ros_dG=-70.0,
        ros_sc=0.75,
        is_denovo=True,
        chemistry="KD",
    )
    assert ev_scr["stage1a_pass"] is False
    assert "SCR_IPSAE" in ev_scr["fails"]

    # Explicit v3.0 RISM enforcement stays active when loaded from legacy YAML
    v30_gates = load_gates_v3(GATES_V30_YAML)
    ev_nnhb = eval_stage1a_v3(
        apo1x_ptm_mean=REAL_CTL_SPY003["apo1x_ptm_mean"],
        holo_ipsae_mean=REAL_CTL_SPY003["holo_ipsae_mean"],
        apo2x_ipsae=0.10,
        p0b_nnHB=5,
        ros_dG=REAL_CTL_SPY003["ros_dG"],
        ros_pack=0.61,
        ros_sc=REAL_CTL_SPY003["ros_sc"],
        pka_acid=REAL_CTL_SPY003["pka_acid"],
        dpka=REAL_CTL_SPY003["dpka"],
        cycA=2.8,
        rism_ion=0.55,
        is_denovo=True,
        chemistry="KD",
        gates=v30_gates,
    )
    assert ev_nnhb["stage1a_pass"] is False
    assert "P0B_NNHB" in ev_nnhb["fails"]


def test_kd_conditional_bridge_and_sequential_triage() -> None:
    kd_br = eval_stage2a_b1_holo_neut_v3(
        chemistry="KD",
        glu_ok=True,
        min_img_gate_pass=True,
        p_tag_retained_lt4A=0.85,
        mean_tag_aligned_rmsd_A=2.5,
        b1_tag_int_mean=2.5,
        d_nz_cg_mean_A=3.8,
        wat4=0.02,
        d_glu_leave=3.75,
        hb_tri=0.80,
        hb_prot=0.0,
        d_glu_lys=3.20,
    )
    assert kd_br["pass"] is True
    assert kd_br["primary_ok"] is False
    assert kd_br["bridge_ok"] is True

    kd_br_wet = eval_stage2a_b1_holo_neut_v3(
        chemistry="KD",
        glu_ok=True,
        min_img_gate_pass=True,
        p_tag_retained_lt4A=0.85,
        mean_tag_aligned_rmsd_A=2.5,
        b1_tag_int_mean=2.5,
        d_nz_cg_mean_A=3.8,
        wat4=0.08,
        d_glu_leave=3.75,
        hb_tri=0.80,
        hb_prot=0.0,
        d_glu_lys=3.20,
    )
    assert kd_br_wet["pass"] is False

    assert is_fold_kill_1rep(p_tag_retained_lt4A=0.55, tag_rmsd_last5ns=4.0, wat4=0.10) is True
    assert is_fold_kill_1rep(p_tag_retained_lt4A=0.70, tag_rmsd_last5ns=4.0, wat4=0.40) is False
    assert is_fold_kill_1rep(p_tag_retained_lt4A=0.90, b1_p_dnz_lt4p5=0.60) is True
    assert is_fold_kill_1rep(p_tag_retained_lt4A=0.90, b1_fitcore_b_rmsd_A=4.8) is True
    assert is_fold_kill_2sib(p_ret_sib2=0.70, tag_core_rmsd_sib2=1.5) is True
    assert is_fold_kill_2sib(p_ret_sib2=0.85, tag_core_rmsd_sib2=2.8) is True
    assert is_fold_kill_2sib(p_ret_sib2=0.85, tag_core_rmsd_sib2=1.8) is False


def test_pre_af3_harvest_and_selector_caps() -> None:
    ok_pre = eval_pre_af3_harvest_v3(
        ros_dG=-62.0, ros_pack=0.60, pka_acid=6.5, dpka=3.5, cycA=3.2, intA=5.0, rism_ion=None, chemistry="KD"
    )
    assert ok_pre["pass"] is True

    overpack = eval_pre_af3_harvest_v3(
        ros_dG=-101.0, ros_pack=0.60, pka_acid=6.5, dpka=3.5, cycA=3.2, intA=5.0, rism_ion=None, chemistry="KD"
    )
    assert overpack["pass"] is False
    assert "ROS_DG_OVERPACK" in overpack["fails"]

    hh_ok, hh_fails = eval_hard_hygiene_v3(isoelectric_point=7.5, camsol_min7=-1.10)
    assert hh_ok is True and hh_fails == []
    hh_bad, hh_bad_fails = eval_hard_hygiene_v3(isoelectric_point=8.1, camsol_min7=-1.50)
    assert hh_bad is False and {"PI_ABOVE_MAX", "CAMSOL_BLOWOUT"} <= set(hh_bad_fails)

    rows = [
        {
            "catcher_id": f"bb1_{i}",
            "uid": "bb1",
            "ss_class": "alpha_beta",
            "ros_dG": -75.0 - i,
            "ros_pack": 0.65,
            "ros_sc": 0.72,
            "pka_high": 7.8,
            "dpka": 2.0,
            "cycA": 2.2,
            "track_c_score": 2.0,
        }
        for i in range(10)
    ]
    assert len(select_diverse_w12a_v3(rows)) == 2

    many = [
        {
            "catcher_id": f"bb_{i}_1",
            "uid": f"bb_{i}",
            "ss_class": "alpha_beta" if i % 2 == 0 else "all_alpha",
            "ros_dG": -72.0,
            "ros_pack": 0.64,
            "ros_sc": 0.71,
            "pka_high": 7.5,
            "dpka": 2.2,
            "cycA": 2.5,
            "track_c_score": 1.8,
        }
        for i in range(300)
    ]
    assert len(select_diverse_w12a_v3(many)) == 240


def test_5gpu_greedy_overflow_policy() -> None:
    assert overflow_mod.FORBIDDEN_GPUS == frozenset()
    assert overflow_mod.ALLOWED_CLOUD_GPUS == frozenset({0, 1, 2, 3})
    assert overflow_mod.validate_cloud_gpus([0, 1, 2, 3], ssh_host="cloud") == [0, 1, 2, 3]


def test_negative_deghost_dpka_alias_no_raw_dpka_fallback() -> None:
    # T5V_tL14Q_sib_3 via dpka_deghost alias emits NEGATIVE_DEGHOST_DPKA
    t5v_qc = compute_qc_warnings({"catcher_id": "T5V_tL14Q_sib_3", "dpka_deghost": -1.265})
    assert t5v_qc == ["NEGATIVE_DEGHOST_DPKA"]

    # L106_100_w12a_1 stays 0-QC ([])
    l106_qc = compute_qc_warnings({"catcher_id": "L106_100_w12a_1", "dpka_deghost": 1.195})
    assert l106_qc == []

    # Primary protoA_dpka_deghost takes precedence when both are present and finite
    assert compute_qc_warnings({"protoA_dpka_deghost": 0.25, "dpka_deghost": -1.265}) == []
    assert compute_qc_warnings({"protoA_dpka_deghost": -0.788, "dpka_deghost": 1.195}) == ["NEGATIVE_DEGHOST_DPKA"]

    # Explicit None in protoA_dpka_deghost falls back to dpka_deghost
    assert compute_qc_warnings({"protoA_dpka_deghost": None, "dpka_deghost": -1.265}) == ["NEGATIVE_DEGHOST_DPKA"]

    # Generic dpka is NOT deghosted and must NOT trigger NEGATIVE_DEGHOST_DPKA
    assert compute_qc_warnings({"dpka": -1.265}) == []
