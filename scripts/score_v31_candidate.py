#!/usr/bin/env python3
"""
Production v3.1.1 Scorer for peptide_tag.
Loads ALL thresholds, required fields, QC rules, and Layer B model coefficients
from config/gates_v3_1_1_locked.yaml via scripts/v3_gates.py (zero numpy/sklearn dependency).
"""
from __future__ import annotations

import json as _json_stdlib
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from v3_gates import (
    DEFAULT_GATES_YAML,
    chem_key,
    get_gates_metadata,
    load_gates_v3,
    stamp_gates_metadata,
)


def _get_v31_gates(gates: Optional[Mapping[str, Any]] = None) -> Mapping[str, Any]:
    cfg = gates if gates is not None else load_gates_v3(DEFAULT_GATES_YAML)
    if "layer_b_v31" not in cfg:
        raise ValueError(
            "Loaded gates YAML lacks 'layer_b_v31' block; ensure config/gates_v3_1_1_locked.yaml is present."
        )
    return cfg


def get_model_spec(gates: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    cfg = _get_v31_gates(gates)
    lb = cfg["layer_b_v31"]
    s1a = cfg["stage1a_post_af3"]
    return {
        "version": str(cfg["gates_version"]),
        "transform_formulas": dict(lb["transform_formulas"]),
        "required_s1a_fields": list(s1a["required_s1a_fields"]),
        "required_s1a_nonlegacy_fields": list(s1a.get("required_s1a_nonlegacy_fields", [])),
        "required_s1a_denovo_only_fields": list(s1a.get("required_s1a_denovo_only_fields", [])),
        "required_s2_extra_fields": list(s1a["required_s2_extra_fields"]),
        "S1A_v31_cls": dict(lb["S1A_v31_cls"]),
        "S1A_v31_reg_activity_barrier_index": dict(lb["S1A_v31_reg_activity_barrier_index"]),
        "S2_v31_cls": dict(lb["S2_v31_cls"]),
        "S2_v31_reg_activity_barrier_index": dict(lb["S2_v31_reg_activity_barrier_index"]),
        "thresholds": dict(lb["thresholds"]),
        "activity_barrier_index_note": str(lb.get("activity_barrier_index_note", "")),
    }


MODEL_SPEC: Dict[str, Any] = get_model_spec()
REQUIRED_S1A_FIELDS: List[str] = list(MODEL_SPEC["required_s1a_fields"])
REQUIRED_S2_EXTRA_FIELDS: List[str] = list(MODEL_SPEC["required_s2_extra_fields"])


def _sigmoid(x: float) -> float:
    if x >= 0.0:
        z = math.exp(-x)
        return 1.0 / (1.0 + z)
    z = math.exp(x)
    return z / (1.0 + z)


def _opt_float(val: Any) -> Optional[float]:
    if val is None or isinstance(val, bool):
        return None
    try:
        fv = float(val)
    except (TypeError, ValueError):
        return None
    return fv if math.isfinite(fv) else None


def resolve_propka_v31_inputs(
    pk: Mapping[str, Any],
    chemistry: str = "KD",
) -> Dict[str, Optional[float]]:
    """Guard against PROPKA3 low-root pKa_acid / protoA_dpka_deghost leakage into Layer B.

    For KD (Lys-Asp): pka_acid MUST be pka_dyad_high_med (never low-root pKa_acid),
    and dpka MUST be run_propka_3seed_v30.dpka_med (0-H relaxed_noh.pdb).
    """
    ck = chem_key(chemistry)
    if ck == "KD":
        pka_acid = _opt_float(pk.get("pka_dyad_high_med"))
    else:
        pka_acid = _opt_float(pk.get("pka_acid_med"))
        if pka_acid is None:
            pka_acid = _opt_float(pk.get("pka_dyad_high_med"))
    dpka = _opt_float(pk.get("dpka_med"))
    if dpka is None and ck != "KD":
        pka_lys = _opt_float(pk.get("pka_lys_med"))
        if pka_lys is not None and pka_acid is not None:
            dpka = pka_lys - pka_acid
    return {"pka_acid": pka_acid, "dpka": dpka}


def transform_features(raw: Mapping[str, Any]) -> Dict[str, Optional[float]]:
    """Apply biophysically bounded v3.1.0 transforms (exact parity with v3.1-rc2 ablation)."""
    def f(k: str) -> Optional[float]:
        return _opt_float(raw.get(k))

    rg = f("ros_dG")
    # Never silently override explicit pka_acid=None with pKa_dyad_high!
    if "pka_acid" in raw:
        pka = f("pka_acid")
    else:
        pka = f("pKa_acid")
    dpk = f("dpka")
    np4 = f("n_pol4_af3")
    tw = f("ti_wat4_mean") if "ti_wat4_mean" in raw else f("ti_wat4")
    tdl = f("ti_dl_mean") if "ti_dl_mean" in raw else f("ti_dl")
    tsh = f("ti_p_shuttle")
    fcc = f("frac_cat_comp_15")

    return {
        "frac_cat_comp_15": fcc,
        "ros_dG_cap": max(rg, -88.0) if rg is not None else None,
        "deficit_pka65": max(0.0, 6.5 - pka) if pka is not None else None,
        "excess_pka90": max(0.0, pka - 9.0) if pka is not None else None,
        "abs_dpka_m12": abs(dpk - 1.2) if dpk is not None else None,
        "n_pol4_af3": np4,
        "n_pol4_cap3": min(np4, 3.0) if np4 is not None else None,
        "ti_wat4_cap": min(tw, 2.0) if tw is not None else None,
        "ti_dl_cap": min(tdl, 6.0) if tdl is not None else None,
        "ti_p_shuttle": tsh,
    }


def _get_with_alias(raw: Mapping[str, Any], primary: str, alias: Optional[str] = None) -> Any:
    if primary in raw:
        return raw.get(primary)
    if alias and alias in raw:
        return raw.get(alias)
    return None


def _eval_b1_retention_v31(
    raw: Mapping[str, Any],
    s2a_cfg: Mapping[str, Any],
) -> tuple[bool, Optional[str]]:
    """Evaluate v3.1 b1_p_dnz_lt4p5 with 3-rep Zone-2 triage."""
    p_dnz = _opt_float(raw.get("b1_p_dnz_lt4p5"))
    if p_dnz is None:
        return True, None
    com = s2a_cfg["common"]
    tri = s2a_cfg["sequential_triage"]
    p_min = float(com["b1_p_dnz_lt4p5_min"])
    z2_lo = float(tri["zone2_p_dnz_lo"])
    if p_dnz >= p_min:
        return True, None
    if p_dnz < z2_lo:
        return False, f"b1_p_dnz_lt4p5={p_dnz:.4f} < {z2_lo}"

    # Zone-2: [0.65, 0.80) -> require 3-rep mean >= 0.80 AND >= 2/3 reps >= 0.75
    mean3 = _opt_float(raw.get("b1_p_dnz_lt4p5_mean3"))
    reps_ge = raw.get("b1_p_dnz_reps_ge075")
    reps_list = raw.get("b1_p_dnz_lt4p5_reps")
    rep_floor = float(tri["zone2_rep3_rep_floor"])
    min_reps = int(tri["zone2_rep3_min_reps"])
    mean3_min = float(tri["zone2_rep3_mean_min"])

    if isinstance(reps_list, (list, tuple)) and len(reps_list) >= 3:
        rvals = [x for x in (_opt_float(v) for v in reps_list) if x is not None]
        if len(rvals) >= 3:
            mean3 = sum(rvals) / len(rvals)
            reps_ge = sum(1 for x in rvals if x >= rep_floor)

    if mean3 is not None and reps_ge is not None:
        if mean3 >= mean3_min and int(reps_ge) >= min_reps:
            return True, None
        return False, (
            f"b1_p_dnz_lt4p5={p_dnz:.4f} Zone-2 3-rep FAIL "
            f"(mean3={mean3:.4f} < {mean3_min} or reps>={rep_floor}={int(reps_ge)} < {min_reps})"
        )
    return False, f"b1_p_dnz_lt4p5={p_dnz:.4f} in Zone-2 [{z2_lo}, {p_min}) awaiting 3-rep mean"


def check_layer_a(
    raw: Mapping[str, Any],
    stage: str = "S1A",
    include_npol4_hard: bool = False,
    *,
    is_denovo: bool = True,
    allow_legacy_control_partial: bool = False,
    gates: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Fail-closed Layer A hard physical / hygiene / de-novo collapse floors (v3.1.0)."""
    cfg = _get_v31_gates(gates)
    hh = cfg["hard_hygiene"]
    s1a = cfg["stage1a_post_af3"]
    s2a = cfg["stage2a_b1_holo_neut_10ns"]
    s2c = cfg["stage2c_apo_5ns"]
    p0b_cfg = cfg["p0b_v31"]

    st = stage.upper()
    req: List[str] = list(s1a["required_s1a_fields"])
    if not allow_legacy_control_partial:
        req.extend(s1a.get("required_s1a_nonlegacy_fields", []))
        if is_denovo:
            for fk in s1a.get("required_s1a_denovo_only_fields", []):
                # At S2, explicit-water apo MD supersedes static p0b_pass_frac_v31
                if st == "S2" and fk == "p0b_pass_frac_v31" and bool(p0b_cfg.get("s2_superseded_by_apo_md", True)):
                    continue
                req.append(fk)
    if st == "S2":
        for fk in s1a["required_s2_extra_fields"]:
            if allow_legacy_control_partial and fk == "lh_patch":
                continue
            req.append(fk)

    def _missing_field(k: str) -> bool:
        if k == "p0b_pass_frac_v31":
            return _opt_float(_get_with_alias(raw, "p0b_pass_frac_v31", "p0b_pass_frac")) is None
        if k == "b1_fitcore_b_rmsd":
            return _opt_float(_get_with_alias(raw, "b1_fitcore_b_rmsd", "b1_fitcore_b_rmsd_A")) is None
        if k == "lh_patch":
            return _opt_float(_get_with_alias(raw, "lh_patch", "last_half_max_hyd_patch_A2")) is None
        return _opt_float(raw.get(k)) is None

    missing = [k for k in req if _missing_field(k)]
    fails: List[str] = []

    def chk_le(k: str, thr: float, alias: Optional[str] = None) -> None:
        v = _opt_float(_get_with_alias(raw, k, alias))
        if v is not None and v > thr:
            fails.append(f"{k}={v:.3f} > {thr}")

    def chk_ge(k: str, thr: float, alias: Optional[str] = None) -> None:
        v = _opt_float(_get_with_alias(raw, k, alias))
        if v is not None and v < thr:
            fails.append(f"{k}={v:.3f} < {thr}")

    def chk_lt(k: str, thr: float, alias: Optional[str] = None) -> None:
        v = _opt_float(_get_with_alias(raw, k, alias))
        if v is not None and v >= thr:
            fails.append(f"{k}={v:.3f} >= {thr}")

    # Hard-fail missing catalytic acid (closes ctl_spy003_e77q median-imputation loophole)
    if _opt_float(raw.get("pka_acid")) is None:
        fails.append("pka_acid=None (missing catalytic acid)")

    # Core S1A checks (always enforced when field is present)
    chk_le("pI", float(hh["max_isoelectric_point"]))
    chk_ge("CamSol_min7", float(hh["camsol_min7_blowout_floor"]))
    chk_ge("apo1x_ptm_mean", float(s1a["apo1x_ptm_mean_min"]))
    chk_ge("holo_ipsae_mean", float(s1a["holo_ipsae_mean_min"]))
    chk_ge("frac_cat_comp_15", float(s1a["frac_cat_comp_15_min"]))
    a2_1s_max = float(s1a.get("apo2x_ipsae_1s_max", s1a.get("apo2x_ipsae_blowout_max", 0.60)))
    chk_lt("apo2x_ipsae_1s", a2_1s_max)
    a2_gz_lo_raw = s1a.get("apo2x_ipsae_grayzone_low")
    a2_val = _opt_float(raw.get("apo2x_ipsae_1s"))
    if a2_gz_lo_raw is not None and is_denovo and a2_val is not None:
        a2_gz_lo = float(a2_gz_lo_raw)
        if a2_gz_lo <= a2_val < a2_1s_max:
            a2_3s = _opt_float(raw.get("apo2x_ipsae_3s_mean"))
            it_3s = _opt_float(raw.get("apo2x_iptm_3s_mean"))
            a2_3s_max = float(s1a.get("apo2x_ipsae_3s_mean_max", 0.40))
            it_3s_max = float(s1a.get("apo2x_iptm_3s_mean_max", 0.50))
            if not (a2_3s is not None and a2_3s < a2_3s_max and it_3s is not None and it_3s < it_3s_max):
                fails.append(
                    f"APO2X_GRAYZONE_NEEDS_3S(1s={a2_val:.4f},3s={a2_3s},iptm3={it_3s})"
                )
    chk_lt("scr_ipsae_mean", float(s1a["scr_ipsae_mean_max"]))
    chk_le("ros_dG", float(s1a["ros_dG_max"]))
    chk_ge("ros_sc", float(s1a["ros_sc_min"]))
    nc4 = _opt_float(raw.get("n_charged4_af3"))
    if nc4 is not None and nc4 > float(s1a["n_charged4_af3_max"]):
        fails.append(f"n_charged4_af3={nc4:g} > {s1a['n_charged4_af3_max']}")
    chk_le("max_shell1_farep", float(s1a["max_shell1_farep_max"]))
    chk_le("d_E_D_postrelax", float(s1a["d_E_D_postrelax_max"]))

    # p0b_pass_frac_v31 applies at S1A for de novo ONLY; at S2 explicit-water apo MD supersedes it
    p0b_superseded_s2 = (st == "S2" and bool(p0b_cfg.get("s2_superseded_by_apo_md", True)))
    if is_denovo and not p0b_superseded_s2:
        chk_ge("p0b_pass_frac_v31", float(s1a["p0b_pass_frac_v31_min"]), alias="p0b_pass_frac")

    if include_npol4_hard:
        np4 = _opt_float(raw.get("n_pol4_af3"))
        if np4 is not None and np4 > 0.0:
            fails.append(f"n_pol4_af3={np4:g} > 0")

    if st == "S2":
        chk_le("apo310_core_rmsd", float(s2c["apo310_core_rmsd_max"]))
        chk_le("apo350_lh_rmsd", float(s2c["apo350_last_half_core_rmsd_blowout_max"]))
        chk_le("lh_sasa", float(s2c["apo350_last_half_hyd_sasa_blowout_max"]))
        chk_le("lh_patch", float(s2c["apo350_last_half_max_patch_blowout_max"]), alias="last_half_max_hyd_patch_A2")
        chk_le("b1_tag_int_mean", float(s2a["common"]["b1_tag_int_mean_max"]))
        chk_le("b1_fitcore_b_rmsd", float(s2a["common"]["b1_fitcore_b_rmsd_A_max"]), alias="b1_fitcore_b_rmsd_A")
        b1_ok, b1_reason = _eval_b1_retention_v31(raw, s2a)
        if not b1_ok and b1_reason:
            fails.append(b1_reason)

    incomplete = len(missing) > 0
    bio_pass = len(fails) == 0
    return {
        "layer_a_pass": (not incomplete) and bio_pass,
        "layer_a_incomplete": incomplete,
        "missing_required_fields": missing,
        "layer_a_fails": fails,
        "biophysical_pass": bio_pass,
        "p0b_superseded_by_apo_md": p0b_superseded_s2,
        "b1_fitcore_b_rmsd_evaluated": (
            st == "S2" and _opt_float(_get_with_alias(raw, "b1_fitcore_b_rmsd", "b1_fitcore_b_rmsd_A")) is not None
        ),
    }


def compute_qc_warnings(
    raw: Mapping[str, Any],
    *,
    gates: Optional[Mapping[str, Any]] = None,
) -> List[str]:
    """Non-blocking biophysical QC warning flags."""
    cfg = _get_v31_gates(gates)
    qc_cfg = cfg["qc_warnings"]
    warnings: List[str] = []
    pka = _opt_float(raw.get("pka_acid"))
    if pka is not None and pka > float(qc_cfg["high_pka_desolvation_gt"]):
        warnings.append("HIGH_PKA_DESOLVATION")
    dpk_dg = _opt_float(raw.get("protoA_dpka_deghost"))
    if dpk_dg is None:
        dpk_dg = _opt_float(raw.get("dpka_deghost"))
    if dpk_dg is not None and dpk_dg < float(qc_cfg["negative_deghost_dpka_lt"]):
        warnings.append("NEGATIVE_DEGHOST_DPKA")
    chem = raw.get("chemistry") if raw.get("chemistry") is not None else raw.get("chem")
    w_ea = _opt_float(raw.get("protoA_W_EA_tot"))
    is_kd = chem is not None and str(chem).strip().upper() in ("KD", "LYS-ASP", "LYSASP")
    if is_kd and w_ea is not None and w_ea < float(qc_cfg["low_kd_acid_coupling_w_ea_lt"]):
        warnings.append("LOW_KD_ACID_COUPLING")
    return warnings


def _eval_linear_model(spec: Mapping[str, Any], tx: Mapping[str, Optional[float]]) -> float:
    total = float(spec["b_std"])
    for f in spec["features"]:
        val = tx.get(f)
        if val is None:
            val = float(spec["medians"][f])
        z = (float(val) - float(spec["mu"][f])) / float(spec["sigma"][f])
        total += float(spec["w_std"][f]) * z
    return total


def score_stage1a(
    raw: Mapping[str, Any],
    include_npol4_hard: bool = False,
    *,
    is_denovo: bool = True,
    allow_legacy_control_partial: bool = False,
    gates: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Score a pre-MD candidate under v3.1.0 Stage-1A (Layer A fail-closed + Layer B + QC warnings)."""
    cfg = _get_v31_gates(gates)
    lb = cfg["layer_b_v31"]
    tx = transform_features(raw)
    la = check_layer_a(
        raw,
        stage="S1A",
        include_npol4_hard=include_npol4_hard,
        is_denovo=is_denovo,
        allow_legacy_control_partial=allow_legacy_control_partial,
        gates=cfg,
    )
    qcs = compute_qc_warnings(raw, gates=cfg)
    logit = _eval_linear_model(lb["S1A_v31_cls"], tx)
    prob = _sigmoid(logit)
    abi = _eval_linear_model(lb["S1A_v31_reg_activity_barrier_index"], tx)
    tau_route = float(lb["thresholds"]["tau_s1a_route"])
    tau_hc = float(lb["thresholds"]["tau_s1a_high_conf"])
    ok = bool(la["layer_a_pass"] and (not la["layer_a_incomplete"]))
    out: Dict[str, Any] = {
        "stage": "S1A",
        "version": str(cfg["gates_version"]),
        "layer_a_pass": la["layer_a_pass"],
        "layer_a_incomplete": la["layer_a_incomplete"],
        "missing_required_fields": la["missing_required_fields"],
        "layer_a_fails": la["layer_a_fails"],
        "biophysical_pass": la["biophysical_pass"],
        "qc_warnings": qcs,
        "logit": logit,
        "prob": prob,
        "activity_barrier_index": abi,
        "route_to_md": bool(ok and logit >= tau_route),
        "high_confidence_s1a": bool(ok and logit >= tau_hc),
        "tau_s1a_route": tau_route,
        "tau_s1a_high_conf": tau_hc,
        "transformed": tx,
    }
    return dict(stamp_gates_metadata(out, DEFAULT_GATES_YAML))


def score_stage2(
    raw: Mapping[str, Any],
    include_npol4_hard: bool = False,
    *,
    is_denovo: bool = True,
    allow_legacy_control_partial: bool = False,
    gates: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Score a post-TI-MD candidate under v3.1.0 Stage-2 (Layer A fail-closed + Layer B + QC warnings)."""
    cfg = _get_v31_gates(gates)
    lb = cfg["layer_b_v31"]
    tx = transform_features(raw)
    la = check_layer_a(
        raw,
        stage="S2",
        include_npol4_hard=include_npol4_hard,
        is_denovo=is_denovo,
        allow_legacy_control_partial=allow_legacy_control_partial,
        gates=cfg,
    )
    qcs = compute_qc_warnings(raw, gates=cfg)
    logit = _eval_linear_model(lb["S2_v31_cls"], tx)
    prob = _sigmoid(logit)
    abi = _eval_linear_model(lb["S2_v31_reg_activity_barrier_index"], tx)
    tau_lock = float(lb["thresholds"]["tau_s2_lock"])
    tau_border = float(lb["thresholds"]["tau_s2_borderline_floor"])
    ok = bool(la["layer_a_pass"] and (not la["layer_a_incomplete"]))
    out: Dict[str, Any] = {
        "stage": "S2",
        "version": str(cfg["gates_version"]),
        "layer_a_pass": la["layer_a_pass"],
        "layer_a_incomplete": la["layer_a_incomplete"],
        "missing_required_fields": la["missing_required_fields"],
        "layer_a_fails": la["layer_a_fails"],
        "biophysical_pass": la["biophysical_pass"],
        "p0b_superseded_by_apo_md": la["p0b_superseded_by_apo_md"],
        "qc_warnings": qcs,
        "logit": logit,
        "prob": prob,
        "activity_barrier_index": abi,
        "order_lock_recommended": bool(ok and logit >= tau_lock),
        "passes_0fn_floor": bool(ok and logit >= tau_lock),
        "borderline_review_band": bool(ok and tau_border <= logit < tau_lock),
        "tau_s2_lock": tau_lock,
        "tau_s2_borderline_floor": tau_border,
        "transformed": tx,
    }
    return dict(stamp_gates_metadata(out, DEFAULT_GATES_YAML))


if __name__ == "__main__":
    meta = get_gates_metadata(DEFAULT_GATES_YAML)
    if len(sys.argv) > 1:
        data = _json_stdlib.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
        print(_json_stdlib.dumps(score_stage2(data), indent=2))
    else:
        print(
            f"score_v31_candidate.py (v{meta['gates_version']} sha={meta['gates_sha256'][:12]}) loaded OK; "
            f"models: {list(MODEL_SPEC.keys())}"
        )
