#!/usr/bin/env python3
"""Run ALREADY-CLEARED Stage-1A v2.1 scoring (score_v21_pipeline.py) on Fill A, Wave-2, Wave-3."""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import gemmi

REPO_ROOT = Path("<DATA_ROOT>/peptide_tag")
LOCAL_SCRIPT_DIR = Path(__file__).resolve().parent
LOCAL_SCRIPTS_DIR = LOCAL_SCRIPT_DIR.parent
for p in reversed((
    str(LOCAL_SCRIPT_DIR),
    str(LOCAL_SCRIPTS_DIR),
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
    str(REPO_ROOT / "scripts" / "r2_calibration"),
    str(REPO_ROOT / "scripts" / "xval_sota"),
)):
    while p in sys.path:
        sys.path.remove(p)
    sys.path.insert(0, p)

from v3_gates import (
    assert_gates_yaml_clean,
    chem_key,
    eval_stage1a_v3,
    load_gates_v3,
    stamp_gates_metadata,
)
from score_v31_candidate import resolve_propka_v31_inputs, score_stage1a

from build_sprint3_diversity import score_exit_cone
from score_sprint1_stage1 import evaluate_af3_dir_metrics
from score_v21_pipeline import (
    check_p0_seq_hygiene_v21,
    check_p0_seq_soft_flags_v21,
    compute_pillar0b_apo1x_deltagap,
    check_cat_comp_v21,
    run_propka_3seed_v30,
    run_rosetta_ia_3seed_v21,
)
from run_p3_solpatch_xval import compute_camsol_min7, get_cleft_resseqs, _score_single_structure
from sprint2_utils import compute_fto_identities, compute_net_charge, compute_pi, load_unified_fto_catchers, max_20aa_window_identity

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


def _chain_seq(cif_path: Path, chain_id: str) -> str:
    st = gemmi.read_structure(str(cif_path))
    ch = st[0].find_chain(chain_id)
    if ch is None:
        return ""
    return "".join(AA3_TO_1.get(r.name, "X") for r in ch)


def _norm_chem(raw: str) -> str:
    return "Lys-Asn" if "asn" in str(raw).lower() or "kn" in str(raw).lower() else "Lys-Asp"


def _neutralize_triad_pdb(
    src_pdb: Path,
    dst_pdb: Path,
    lys: tuple[str, int],
    asx: tuple[str, int],
    glu: tuple[str, int],
    chem: str,
) -> None:
    """Write a copy of src_pdb with catalytic triad renamed to Amber neutral states (LYN/GLH/ASH; keep ASN)."""
    st = gemmi.read_structure(str(src_pdb))
    mdl = st[0]
    targets: dict[tuple[str, int], str] = {
        (str(lys[0]), int(lys[1])): "LYN",
        (str(glu[0]), int(glu[1])): "GLH",
    }
    if chem == "Lys-Asp":
        targets[(str(asx[0]), int(asx[1]))] = "ASH"
    for ch in mdl:
        for res in ch:
            key = (ch.name, int(res.seqid.num))
            if key in targets:
                if key == (str(glu[0]), int(glu[1])) and res.name == "ASP":
                    res.name = "ASH"
                elif key == (str(asx[0]), int(asx[1])) and res.name == "ASN":
                    continue
                else:
                    res.name = targets[key]
    st.write_pdb(str(dst_pdb))


def score_one_catcher(
    item: dict[str, Any],
    preds_dir: Path,
    tmp_dir: Path,
    *,
    strict_toxsyn: bool = False,
    run_aimnet: bool = False,
    min_exit_angle_deg: float = 60.0,
) -> dict[str, Any]:
    cid = item["catcher_id"]
    chem = _norm_chem(item.get("chemistry", "Lys-Asp"))
    l_tag = int(item.get("L_T", 14))
    lys = (str(item["lys"][0]), int(item["lys"][1]))
    asx = (str(item["asx"][0]), int(item["asx"][1]))
    glu = (str(item["glu"][0]), int(item["glu"][1]))

    holo_dir = preds_dir / f"{cid}__holo"
    apo2x_dir = preds_dir / f"{cid}__apo2x"
    scr_dir = preds_dir / f"{cid}__sel_tag_scr_v2"
    apo1x_dir = preds_dir / f"{cid}__apo1x"

    holo_m = evaluate_af3_dir_metrics(holo_dir)
    if not holo_m or not holo_m.get("best_cif"):
        return {"catcher_id": cid, "error": "missing_holo"}

    best_cif = Path(holo_m["best_cif"])
    cseq = _chain_seq(best_cif, "A")
    tseq = _chain_seq(best_cif, "B")
    hyg_ok, hyg_fails = check_p0_seq_hygiene_v21(cseq, tseq, chem, lys, asx)
    hyg_soft_flags = check_p0_seq_soft_flags_v21(cseq, tseq, chem, asx)
    ke_pct = round(100.0 * (cseq.count("K") + cseq.count("E")) / max(1, len(cseq)), 2) if cseq else float("nan")
    arg_pct = round(100.0 * cseq.count("R") / max(1, len(cseq)), 2) if cseq else float("nan")
    qc = round(compute_net_charge(cseq), 2) if cseq else float("nan")
    qt = round(compute_net_charge(tseq), 2) if tseq else float("nan")
    pi_c = round(compute_pi(cseq), 2) if cseq else float("nan")
    toxsyn_flag = bool((math.isfinite(ke_pct) and ke_pct >= 30.0) or (math.isfinite(arg_pct) and arg_pct < 1.5))
    if strict_toxsyn and toxsyn_flag:
        hyg_ok = False
        hyg_fails = list(hyg_fails) + ["TOXSYN_KE_ARG"]

    is_denovo = bool(item.get("is_denovo", True))
    apo1x_m = evaluate_af3_dir_metrics(apo1x_dir) if apo1x_dir.exists() else None
    if apo1x_m and apo1x_m.get("best_cif"):
        sol_cif = Path(apo1x_m["best_cif"])
        sol_source = "apo1x"
    elif is_denovo:
        sol_cif = None
        sol_source = "missing_apo1x"
    else:
        sol_cif = best_cif
        sol_source = "holo_fallback"

    sol_metrics: dict[str, Any] = {}
    sol_error = ""
    if sol_cif is not None:
        try:
            cleft_res = get_cleft_resseqs(best_cif)
            sol_res = _score_single_structure({
                "group": "stage1a",
                "item_id": cid,
                "model_label": "top1",
                "cif_path": str(sol_cif),
                "cleft_res": list(cleft_res),
                "pdb2pqr_bin": "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pdb2pqr",
                "apbs_bin": None,
                "use_apbs": False,
            })
            sol_metrics = {
                "CamSol_min7": sol_res.get("CamSol_min7"),
                "dh_max_neg_patch_A2": sol_res.get("dh_max_neg_patch_A2"),
                "dh_max_pos_patch_A2": sol_res.get("dh_max_pos_patch_A2"),
                "A3D_noncleft_max": sol_res.get("A3D_noncleft_max"),
            }
        except Exception as exc:
            sol_error = str(exc)
            sol_metrics = {"CamSol_min7": float("nan"), "dh_max_neg_patch_A2": float("nan"), "dh_max_pos_patch_A2": float("nan"), "A3D_noncleft_max": float("nan")}
    else:
        sol_error = "missing_apo1x"
        sol_metrics = {"CamSol_min7": float("nan"), "dh_max_neg_patch_A2": float("nan"), "dh_max_pos_patch_A2": float("nan"), "A3D_noncleft_max": float("nan")}
    dh_neg_val = sol_metrics.get("dh_max_neg_patch_A2")
    dh_pos_val = sol_metrics.get("dh_max_pos_patch_A2")
    dh_ok = (sol_source != "missing_apo1x") and bool(dh_neg_val is not None and math.isfinite(float(dh_neg_val)) and float(dh_neg_val) <= 600.0)
    ppc_warn = bool(dh_pos_val is not None and math.isfinite(float(dh_pos_val)) and float(dh_pos_val) > 150.0)
    gates_cfg = load_gates_v3()
    hh_cfg = gates_cfg["hard_hygiene"]
    s1a_cfg = gates_cfg["stage1a_post_af3"]

    camsol_v = sol_metrics.get("CamSol_min7")
    camsol_warn = bool(camsol_v is not None and math.isfinite(float(camsol_v)) and float(camsol_v) < -0.55)
    camsol_blowout_ok = (camsol_v is None) or (math.isfinite(float(camsol_v)) and float(camsol_v) >= float(hh_cfg["camsol_min7_blowout_floor"]))
    pi_ok = bool(math.isfinite(pi_c) and pi_c <= float(hh_cfg["max_isoelectric_point"]))

    # FTO check (min-len NW < 30%/35% + 20-aa sliding window < 70%)
    fto_db = load_unified_fto_catchers()
    max_cat_id, max_tag_id = compute_fto_identities(cseq, tseq)
    max_win20 = max(max_20aa_window_identity(cseq, ref_s) for ref_s in fto_db.values()) if cseq else 0.0
    fto_ok = bool(max_cat_id < 0.30 and max_tag_id < 0.35 and max_win20 < 0.70)

    # Pillar 1 + B1 single-terminus Tag clearance: exit cone (>= 60.0 deg Round-1), n_ok or c_ok with min_term_dist >= 6.0 A, 0 cis-Pro, qC * qT < 0
    exit_cone_error = ""
    try:
        cone_res = score_exit_cone(best_cif, catcher_chain="A", tag_chain="B", min_exit_angle_deg=min_exit_angle_deg)
        exit_cone_ok = bool(cone_res.get("exit_cone_pass", False))
        exit_cone_deg = float(cone_res.get("catcher_exit_angle_deg", float("nan")))
        cone_hits_n = int(cone_res.get("cone_hits_N", 99))
        cone_hits_c = int(cone_res.get("cone_hits_C", 99))
        min_clear_n = float(cone_res.get("min_term_clear_N_A", 0.0))
        min_clear_c = float(cone_res.get("min_term_clear_C_A", 0.0))
        n_ok = (cone_hits_n == 0 and min_clear_n >= 6.0)
        c_ok = (cone_hits_c == 0 and min_clear_c >= 6.0)
        b1_geom_ok = bool(n_ok or c_ok)
    except Exception as exc:
        exit_cone_error = str(exc)
        exit_cone_ok = False
        exit_cone_deg = float("nan")
        cone_hits_n = -1
        cone_hits_c = -1
        min_clear_n = float("nan")
        min_clear_c = float("nan")
        b1_geom_ok = False
    cis_pro_count = 0
    cis_pro_error = ""
    try:
        import numpy as np
        st_mdl = gemmi.read_structure(str(best_cif))[0]
        for ch_id in ("A", "B"):
            st_p = st_mdl.find_chain(ch_id)
            if st_p is None:
                continue
            res_list = [r for r in st_p]
            for ri in range(1, len(res_list)):
                if res_list[ri].name == "PRO":
                    r_prev, r_cur = res_list[ri - 1], res_list[ri]
                    if all(a in r_prev for a in ("CA", "C")) and all(a in r_cur for a in ("N", "CA")):
                        p0 = np.array(r_prev["CA"][0].pos.tolist())
                        p1 = np.array(r_prev["C"][0].pos.tolist())
                        p2 = np.array(r_cur["N"][0].pos.tolist())
                        p3 = np.array(r_cur["CA"][0].pos.tolist())
                        b0, b1, b2 = -(p1 - p0), p2 - p1, p3 - p2
                        b1 /= max(1e-8, float(np.linalg.norm(b1)))
                        v, w = b0 - np.dot(b0, b1) * b1, b2 - np.dot(b2, b1) * b1
                        omega = abs(math.degrees(math.atan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w)))))
                        if omega < 90.0:
                            cis_pro_count += 1
    except Exception as exc:
        cis_pro_count = -1
        cis_pro_error = f"{type(exc).__name__}: {exc}"
    steer_ok = bool(math.isfinite(qc) and math.isfinite(qt) and (qc * qt < 0.0))
    use_qc_qt_hard = bool(s1a_cfg.get("use_qC_x_qT_hard_gate", False))
    p1_ok = bool(exit_cone_ok and b1_geom_ok and cis_pro_count == 0 and (steer_ok if use_qc_qt_hard else True))

    apo2x_m = evaluate_af3_dir_metrics(apo2x_dir) if apo2x_dir.exists() else None
    scr_m = evaluate_af3_dir_metrics(scr_dir) if scr_dir.exists() else None

    apo2x_ip = float(apo2x_m.get("ipsae_max_all", apo2x_m["best_ipsae"])) if apo2x_m else float("nan")
    apo2x_itm = float(apo2x_m.get("iptm_max_all", apo2x_m["best_iptm"])) if apo2x_m else float("nan")
    scr_mean = float(scr_m["ipsae_mean"]) if scr_m else float("nan")
    scr_best = float(scr_m.get("ipsae_max_all", scr_m["best_ipsae"])) if scr_m else float("nan")
    holo_ip = float(holo_m["best_ipsae"])

    p0b = None
    is_legacy = bool(item.get("allow_legacy_control_partial", False))
    if not is_legacy:
        if not apo1x_dir.is_dir():
            raise FileNotFoundError(f"Missing required apo1x prediction dir for non-legacy candidate {cid}: {apo1x_dir}")
        tri_a = [pos for ch, pos in (lys, asx, glu) if ch == "A"]
        p0b = compute_pillar0b_apo1x_deltagap(apo1x_dir, best_cif, tri_a)
        p0b_ok = bool(p0b.get("n_models") and p0b.get("p0b_pass", False))
    elif apo1x_dir.is_dir():
        tri_a = [pos for ch, pos in (lys, asx, glu) if ch == "A"]
        p0b = compute_pillar0b_apo1x_deltagap(apo1x_dir, best_cif, tri_a)
        p0b_ok = bool(p0b.get("n_models") and p0b.get("p0b_pass", False))
    else:
        p0b_ok = False

    try:
        ros = run_rosetta_ia_3seed_v21(holo_dir, tmp_dir, cid, l_tag, triad_refs=(lys, asx, glu))
    except Exception as exc:
        ros = {"tier1_pass": False, "borderline_review": False, "p2_denovo_triage": False, "error": str(exc)}
    rel_pdbs = [Path(p) for p in ros.get("relaxed_pdbs", [])] if ros.get("relaxed_pdbs") else None
    dpka_cap_kd = float(s1a_cfg["dpka_max"]["KD"])
    try:
        pk = run_propka_3seed_v30(
            holo_dir, lys, asx, glu, chem, tmp_dir, cid,
            relaxed_pdbs=rel_pdbs,
            lys_asp_dpka_max=dpka_cap_kd,
        )
    except Exception as exc:
        pk = {"propka_v30_pass": False, "pka_overburied_flag": False, "error": str(exc)}
    best_rel = ros.get("best_relaxed_pdb")
    fastrelax_ok = bool(best_rel and Path(best_rel).exists())
    fastrelax_missing_error = "" if fastrelax_ok else f"Missing FastRelaxed PDB (best_relaxed_pdb={best_rel!r})"
    relaxed_pdb_p = Path(best_rel) if fastrelax_ok else None
    # AIMNet2 retired in v3.1.0 (kept defined in score_v21_pipeline.py for legacy test compatibility only).
    am = {"checkA_pass": None, "nh_ok": None, "skipped": True, "reason": "retired_in_v3.1"}

    holo_c2t2 = float(holo_m.get("ipsae2_C2T_mean", float("nan")))
    p2_ok = bool(ros.get("tier1_pass", False) and fastrelax_ok)
    if relaxed_pdb_p is not None:
        try:
            cc = check_cat_comp_v21(relaxed_pdb_p, lys, asx, glu)
        except Exception as exc:
            cc = {"cat_comp_ok": False, "d_K_CG": float("nan"), "d_E_D": float("nan"), "error": str(exc)}
    else:
        cc = {"cat_comp_ok": False, "d_K_CG": float("nan"), "d_E_D": float("nan"), "error": fastrelax_missing_error}

    # 3D-RISM retired in v3.1.0 (rism_required: false in config/gates_v3_1_locked.yaml).
    rism_nwat = float("nan")
    rism_nwat_neut = float("nan")
    rism_error = "" if fastrelax_ok else fastrelax_missing_error
    rism_ok = True
    rism_neut_ok = True
    rism_yellow_flag = False

    # PROPKA3 dyad-root guard (v3.1.0): KD MUST use pka_dyad_high_med & 0-H dpka_med
    pk_v31 = resolve_propka_v31_inputs(pk, chem)
    pka_lys_med = pk.get("pka_lys_med")
    pka_acid_ref = pk_v31["pka_acid"]
    dpka_raw_val = pk.get("dpka_raw_med")
    w_ke_med = pk.get("W_KE_med")
    dpka_val = round(float(pk_v31["dpka"]), 3) if pk_v31["dpka"] is not None else float("nan")

    # Compute frac_cat_comp_15 and AF3 first-shell non-triad polar/charged counts
    holo_cifs = sorted(holo_dir.glob("seed-*_sample-*/*_model.cif"))
    if not holo_cifs:
        holo_cifs = [best_cif]
    n_cc_ok = 0
    for hc in holo_cifs:
        try:
            if check_cat_comp_v21(hc, lys, asx, glu).get("cat_comp_ok", False):
                n_cc_ok += 1
        except Exception:
            pass
    frac_cat_comp_15 = round(n_cc_ok / max(1, len(holo_cifs)), 4)

    n_pol4_af3: int | None = None
    n_charged4_af3: int | None = None
    try:
        st_b = gemmi.read_structure(str(best_cif))[0]
        rk_b = next(r for r in st_b[lys[0]] if r.seqid.num == lys[1])
        re_b = next(r for r in st_b[glu[0]] if r.seqid.num == glu[1])
        rd_b = next(r for r in st_b[asx[0]] if r.seqid.num == asx[1])
        tri_pts_b = [
            (r[an][0].pos.x, r[an][0].pos.y, r[an][0].pos.z)
            for r, anames in ((rk_b, ("NZ",)), (re_b, ("OE1", "OE2", "OD1", "OD2")), (rd_b, ("OD1", "OD2", "ND2")))
            for an in anames
            if an in r
        ]
        if tri_pts_b:
            import numpy as _np
            tp_arr = _np.asarray(tri_pts_b, dtype=float)
            skip_map = {lys[0]: {lys[1]}, glu[0]: {glu[1]}, asx[0]: {asx[1]}}
            if lys[0] == glu[0]:
                skip_map[lys[0]] = {lys[1], glu[1]}
            bb_atoms = {"N", "CA", "C", "O", "OXT"}
            pol_set = {"SER", "THR", "TYR", "ASN", "GLN", "ASP", "GLU", "LYS", "ARG", "HIS", "TRP"}
            chg_set = {"ASP", "GLU", "LYS", "ARG", "HIS"}
            p_hits = 0
            c_hits = 0
            for ch in st_b:
                sk = skip_map.get(ch.name, set())
                for r in ch:
                    if r.seqid.num in sk or r.name not in pol_set:
                        continue
                    for a in r:
                        if a.name in bb_atoms or a.element.name not in {"N", "O", "S"}:
                            continue
                        pt = _np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                        if float(_np.min(_np.linalg.norm(tp_arr - pt[None, :], axis=-1))) < 4.0:
                            p_hits += 1
                            if r.name in chg_set:
                                c_hits += 1
            n_pol4_af3 = int(p_hits)
            n_charged4_af3 = int(c_hits)
    except Exception:
        n_pol4_af3 = None
        n_charged4_af3 = None

    apo1x_ptm_mean = p0b.get("ptm_med") if p0b else (apo1x_m.get("ptm_mean") if apo1x_m else None)
    p0b_pass_frac_v31 = p0b.get("p0b_pass_frac_v31") if p0b else None
    d_e_d_postrelax = ros.get("d_E_D_postrelax")
    if d_e_d_postrelax is None and cc.get("d_E_D") is not None and math.isfinite(float(cc["d_E_D"])):
        d_e_d_postrelax = float(cc["d_E_D"])

    apo2x_3s_val = float(apo2x_m["ipsae_mean"]) if (apo2x_m and apo2x_m.get("n_models", 0) >= 15) else item.get("apo2x_ipsae_3s_mean")
    apo2x_iptm_3s_val = float(apo2x_m["iptm_mean"]) if (apo2x_m and apo2x_m.get("n_models", 0) >= 15) else item.get("apo2x_iptm_3s_mean")
    v31_input = {
        "catcher_id": cid,
        "chemistry": chem,
        "pI": pi_c if math.isfinite(pi_c) else None,
        "CamSol_min7": camsol_v if (camsol_v is not None and math.isfinite(float(camsol_v))) else None,
        "apo1x_ptm_mean": apo1x_ptm_mean,
        "holo_ipsae_mean": holo_m.get("ipsae_mean"),
        "frac_cat_comp_15": frac_cat_comp_15,
        "apo2x_ipsae_1s": apo2x_ip if math.isfinite(apo2x_ip) else None,
        "apo2x_ipsae_3s_mean": apo2x_3s_val,
        "apo2x_iptm_3s_mean": apo2x_iptm_3s_val,
        "scr_ipsae_mean": scr_mean if math.isfinite(scr_mean) else None,
        "p0b_pass_frac_v31": p0b_pass_frac_v31,
        "ros_dG": ros.get("dG_separated"),
        "ros_sc": ros.get("sc_value"),
        "max_shell1_farep": ros.get("max_shell1_farep"),
        "d_E_D_postrelax": d_e_d_postrelax,
        "pka_acid": pka_acid_ref,
        "dpka": pk_v31["dpka"],
        "n_pol4_af3": n_pol4_af3,
        "n_charged4_af3": n_charged4_af3,
    }
    v31_res = score_stage1a(v31_input, is_denovo=is_denovo, gates=gates_cfg)

    s1a_ev = eval_stage1a_v3(
        apo1x_ptm_mean=apo1x_ptm_mean,
        holo_ipsae_mean=holo_m.get("ipsae_mean"),
        apo2x_ipsae=apo2x_ip,
        apo2x_ipsae_3s_mean=apo2x_3s_val,
        apo2x_iptm_3s_mean=apo2x_iptm_3s_val,
        scr_ipsae_mean=scr_mean if math.isfinite(scr_mean) else None,
        p0b_nnHB=p0b.get("core_nnHB_med") if p0b else None,
        ros_dG=ros.get("dG_separated"),
        ros_pack=ros.get("ia_packstat"),
        ros_sc=ros.get("sc_value"),
        pka_acid=pka_acid_ref,
        dpka=dpka_val,
        cycA=pk.get("cycA_med"),
        rism_ion=None,
        qC_x_qT=(qc * qt) if (math.isfinite(qc) and math.isfinite(qt)) else None,
        is_denovo=is_denovo,
        chemistry=chem,
        gates=gates_cfg,
    )
    scr_max = float(s1a_cfg.get("scr_ipsae_mean_max", 0.35))
    a2_1s_max = float(s1a_cfg.get("apo2x_ipsae_1s_max", s1a_cfg.get("apo2x_ipsae_blowout_max", 0.60)))
    af3_ok = bool(
        (math.isfinite(holo_ip) and holo_ip >= float(s1a_cfg["holo_ipsae_mean_min"]))
        and (math.isfinite(apo2x_ip) and apo2x_ip < a2_1s_max)
        and (math.isfinite(scr_mean) and scr_mean < scr_max)
        and (math.isfinite(scr_best) and scr_best < 0.50)
    )
    p3a_ok = bool(pk.get("propka_v30_pass", False) and cc.get("cat_comp_ok", False) and fastrelax_ok)
    aimnet_soft_flag = False
    # Bug 6A fix: drive stage1a_pass from v31_res["route_to_md"] + hygiene/geometry + v3.1.1 Layer A
    # (NO retired v3.0 binary cliffs on ros_pack / pka_acid / dpka / cycA).
    stage1a_pass = bool(
        hyg_ok
        and pi_ok
        and camsol_blowout_ok
        and fto_ok
        and p1_ok
        and p0b_ok
        and fastrelax_ok
        and cc.get("cat_comp_ok", False)
        and bool(s1a_ev["stage1a_pass"])
        and bool(v31_res["route_to_md"])
        and (math.isfinite(scr_best) and scr_best < 0.50)
    )

    out_row = {
        "catcher_id": cid,
        "chem": chem,
        "L_c": int(item.get("L_c", len(cseq))),
        "L_T": l_tag,
        "holo_ipsae_best": holo_ip,
        "holo_ipsae_mean": holo_m.get("ipsae_mean"),
        "holo_ipsae_min_best": holo_m.get("ipsae_min_best"),
        "holo_ipsae_min_mean": holo_m.get("ipsae_min_mean"),
        "holo_ipsae_C2T_mean": holo_m.get("ipsae_C2T_mean"),
        "holo_ipsae2_C2T_mean": holo_m.get("ipsae2_C2T_mean"),
        "holo_ipsae_T2C_mean": holo_m.get("ipsae_T2C_mean"),
        "holo_seed_sd": holo_m.get("seed_sd"),
        "holo_pinc_mean": holo_m.get("pinc_mean"),
        "ke_pct": ke_pct,
        "arg_pct": arg_pct,
        "q7_4_C": qc,
        "q7_4_T": qt,
        "pI_C": pi_c,
        "exit_cone_deg": exit_cone_deg,
        "exit_cone_ok": exit_cone_ok,
        "exit_cone_error": exit_cone_error,
        "cone_hits_N": cone_hits_n,
        "cone_hits_C": cone_hits_c,
        "min_term_clear_N_A": min_clear_n,
        "min_term_clear_C_A": min_clear_c,
        "b1_geom_ok": b1_geom_ok,
        "cis_pro_count": cis_pro_count,
        "cis_pro_error": cis_pro_error,
        "steer_ok": steer_ok,
        "p1_ok": p1_ok,
        "fto_ok": fto_ok,
        "max_win20_id": round(max_win20, 3),
        "sol_source": sol_source,
        "sol_error": sol_error,
        "dh_ok": dh_ok,
        "ppc_warn": ppc_warn,
        "camsol_warn": camsol_warn,
        "rism_Nwat_4A_nz": round(rism_nwat, 4) if math.isfinite(rism_nwat) else float("nan"),
        "rism_Nwat_4A_nz_neut": round(rism_nwat_neut, 4) if math.isfinite(rism_nwat_neut) else float("nan"),
        "rism_ok": rism_ok,
        "rism_error": rism_error,
        "fastrelax_missing_error": fastrelax_missing_error,
        "rism_neut_ok": rism_neut_ok,
        "rism_yellow_flag": rism_yellow_flag,
        "toxsyn_flag": toxsyn_flag,
        "CamSol_min7": sol_metrics.get("CamSol_min7"),
        "dh_max_neg_patch_A2": sol_metrics.get("dh_max_neg_patch_A2"),
        "dh_max_pos_patch_A2": sol_metrics.get("dh_max_pos_patch_A2"),
        "A3D_noncleft_max": sol_metrics.get("A3D_noncleft_max"),
        "apo2x_ipsae_best": apo2x_ip,
        "apo2x_iptm_best": apo2x_itm,
        "scr_ipsae_mean": scr_mean,
        "scr_ipsae_best": scr_best,
        "hyg_ok": hyg_ok,
        "hyg_fails": ",".join(hyg_fails),
        "reactive_dg": int("REACTIVE_DG" in hyg_fails),
        "total_dg": cseq.count("DG") + tseq.count("DG"),
        "hyg_soft_flags": ",".join(hyg_soft_flags),
        "af3_ok": af3_ok,
        "p0b_ok": p0b_ok,
        "p0b_n_pass": p0b.get("n_pass") if p0b else None,
        "p0b_n_models": p0b.get("n_models") if p0b else None,
        "p0b_dgap_med": p0b.get("dgap_mean_med") if p0b else None,
        "p0b_wHB_med": p0b.get("wHB_core_med") if p0b else None,
        "p0b_core_bbhb_med": p0b.get("preformed_core_bb_hb_med") if p0b else None,
        "ros_dG": ros.get("dG_separated"),
        "ros_pack": ros.get("ia_packstat"),
        "ros_sc": ros.get("sc_value"),
        "ros_dens": ros.get("dG_sep_dSASAx100"),
        "p2_tier1": ros.get("tier1_pass", False),
        "p2_border": False,
        "p2_denovo_triage": ros.get("p2_denovo_triage", False),
        "p2_ok": p2_ok,
        "pk_acid": pk.get("pka_dyad_high_med", pk.get("pka_acid_med")),
        "pka_lys_med": pka_lys_med,
        "W_KE_med": w_ke_med,
        "dpka": dpka_val,
        "dpka_raw": dpka_raw_val,
        "pk_dyad_low": pk.get("pka_dyad_low_med"),
        "pk_acid_span": pk.get("pka_acid_span"),
        "pk_cycA": pk.get("cycA_med"),
        "pk_intA": pk.get("intA_med"),
        "pk_overburied_flag": pk.get("pka_overburied_flag", False),
        "pk_ok": pk.get("propka_v30_pass", False),
        "am_nh_ok": am.get("nh_ok", False),
        "am_d_ek": am.get("d_glu_lys_A"),
        "am_d_ehk": am.get("d_glh_he2_knz_A"),
        "am_dE_PT": am.get("dE_PT_kcal"),
        "aimnet_soft_flag": aimnet_soft_flag,
        "cat_comp_ok": cc.get("cat_comp_ok", False),
        "d_K_CG": cc.get("d_K_CG"),
        "d_E_D": cc.get("d_E_D"),
        "am_ok": am.get("checkA_pass", False),
        "p3a_ok": p3a_ok,
        "pi_ok": pi_ok,
        "camsol_blowout_ok": camsol_blowout_ok,
        "p0b_pass_frac_v31": p0b_pass_frac_v31,
        "frac_cat_comp_15": frac_cat_comp_15,
        "n_pol4_af3": n_pol4_af3,
        "n_charged4_af3": n_charged4_af3,
        "max_shell1_farep": ros.get("max_shell1_farep"),
        "d_E_D_postrelax": d_e_d_postrelax,
        "v31_layer_a_pass": v31_res["layer_a_pass"],
        "v31_layer_a_incomplete": v31_res["layer_a_incomplete"],
        "v31_missing_required_fields": ",".join(v31_res["missing_required_fields"]),
        "v31_layer_a_fails": ",".join(v31_res["layer_a_fails"]),
        "v31_qc_warnings": ",".join(v31_res["qc_warnings"]),
        "v31_s1a_logit": round(float(v31_res["logit"]), 6),
        "v31_s1a_prob": round(float(v31_res["prob"]), 6),
        "v31_s1a_abi": round(float(v31_res["activity_barrier_index"]), 6),
        "v31_route_to_md": v31_res["route_to_md"],
        "v31_high_confidence_s1a": v31_res["high_confidence_s1a"],
        "stage1a_fails": ",".join(s1a_ev["fails"]),
        "stage1a_soft_flags": ",".join(s1a_ev["soft_flags"]),
        "stage1a_pass": stage1a_pass,
    }
    return dict(stamp_gates_metadata(out_row))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--preds-dir", type=Path, required=True)
    ap.add_argument("--out-prefix", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--strict-toxsyn", action="store_true")
    ap.add_argument("--run-aimnet", action="store_true")
    ap.add_argument("--min-exit-angle-deg", type=float, default=60.0, help="Round-1 exit-cone threshold in degrees (default: 60.0).")
    ap.add_argument("--allow-dirty-gates", action="store_true", help="Allow uncommitted edits to config/gates_v3_0_locked.yaml (dev/testing only).")
    args = ap.parse_args()

    assert_gates_yaml_clean(allow_dirty=args.allow_dirty_gates)

    m = json.loads(args.manifest.read_text())
    holos = [x for x in m if x.get("eval_mode") == "holo"]
    tmp_dir = Path("<DATA_ROOT>/tmp") / f"s1a_v21_{args.out_prefix.name}"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    args.out_prefix.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        for r in ex.map(
            lambda it: score_one_catcher(
                it,
                args.preds_dir,
                tmp_dir,
                strict_toxsyn=args.strict_toxsyn,
                run_aimnet=args.run_aimnet,
                min_exit_angle_deg=args.min_exit_angle_deg,
            ),
            holos,
        ):
            rows.append(r)

    json_p = args.out_prefix.with_suffix(".json")
    tsv_p = args.out_prefix.with_suffix(".tsv")
    json_p.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    if rows:
        keys = sorted({k for r in rows for k in r.keys()})
        with open(tsv_p, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    n_pass = sum(1 for r in rows if r.get("stage1a_pass"))
    print(f"[Stage1A-v3.0] {args.out_prefix.name}: {n_pass}/{len(rows)} PASS -> {tsv_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
