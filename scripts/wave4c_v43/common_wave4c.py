#!/usr/bin/env python3
"""Shared utilities, P2 Tag FTO, P3 Backside Exit + Core Pack + BB+CB Host Clearance, and 2-Stage AF3 Funnel for Wave-4C v4.3."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
os.environ.setdefault("XLA_PYTHON_CLIENT_MEM_FRACTION", "0.65")

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"

for p in (
    str(SCRIPT_DIR),
    str(BAKEOFF_DIR),
    str(WAVE2_V30_DIR),
    str(WAVE2B_DIR),
    str(R2_CAL_DIR),
    str(WAVE4_DIR),
    str(WAVE4B_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_wave4_sfgfp_targets import validate_tag_developability  # noqa: E402
from common_wave4b import (  # noqa: E402
    DEFAULT_2B3P_PDB,
    DEFAULT_REF_PDB_DIR,
    REFERENCE_HAIRPINS_16,
    WAVE4B_CANDIDATES,
    WT_HALO,
    WT_SFGFP_238,
    compute_ca_rg,
    count_bad_cn,
    count_bilateral_tag_contacts,
    count_kabsch_sander_beta_e,
    count_nca10_ge14,
    deduplicate_ranked_candidates,
    pair_sha1,
)
from run_af3_controls_r2 import (  # noqa: E402
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    parse_mmcif_chains,
)
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd, parse_design_pdb  # noqa: E402
from run_wave2B_v31_funnel import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    _execute_and_score_af3_jobs,
    _write_tsv,
)
from run_wave4_funnel import (  # noqa: E402
    check_outer_beta_edge_gatekeepers,
    evaluate_apo_cleft_openness,
    make_periodicity_preserving_scramble,
)
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    MAX_ASA,
    THREE_TO_ONE,
    compute_charge_and_pi,
    extract_chain_sequence_and_ca,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    compute_bounded_interface_and_apo,
    compute_fast_atom_sasa,
    compute_secondary_structure_summary,
    count_interchain_hbonds,
    evaluate_two_tier_fto,
)

MTGASE_PREP_PYTHON = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
LIGANDMPNN_RUN = "<DATA_ROOT>/pd/tools/LigandMPNN/run.py"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt"
PACKER_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt"
RFD4_GEN = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
HF_HOME_DEFAULT = "<DATA_ROOT>/hf_cache"

DEFAULT_5UY1_PDB = Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb")
if not DEFAULT_5UY1_PDB.exists():
    local_5uy1 = REPO_ROOT / "reference" / "structures" / "5UY1.pdb"
    if local_5uy1.exists():
        DEFAULT_5UY1_PDB = local_5uy1

H2_TEMPLATE_META: Dict[str, Any] = {
    "template_id": "H2_Ip_EG_v2",
    "seq": "RVSYQVSEGTYRVQVQ",
    "tag_seq": "RVSYQVSEGTYRVQVQ",
    "turn_type": "TypeIp_EG",
    "turn_idx0": [7, 8],
    "face_a_idx0": [1, 3, 5, 10, 12, 14],
    "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
    "turn_prox_thr_idx0": [9],
    "unlocked_mid_arg_idx0": [11],
}


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / max(n, 1e-12)


def _angle_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    u1 = _unit(v1)
    u2 = _unit(v2)
    return float(math.degrees(math.acos(float(np.clip(np.dot(u1, u2), -1.0, 1.0)))))


def check_tag_fto_and_dev(
    tag_seq: str,
    cat_tag_idx0: Optional[int] = None,
    allow_catalytic_lys: bool = False,
    post_triad: bool = True,
    max_hyd: Optional[int] = None,
) -> Tuple[bool, Dict[str, Any]]:
    """Patch 2: Enforce full Two-Tier Tag FTO + REFERENCE_HAIRPINS_16 < 0.25 + developability before AF3."""
    dev_ok = True
    dev_err = ""
    dev_info: Dict[str, Any] = {}
    try:
        dev_info = validate_tag_developability(
            tag_seq,
            linker_l="GS",
            linker_r="SG",
            host_l="RHNVE",
            host_r="DGSVQL",
            allow_catalytic_lys=allow_catalytic_lys,
            max_hyd=max_hyd,
            post_triad=post_triad,
        )
    except AssertionError as exc:
        dev_ok = False
        dev_err = str(exc)

    fto_tag = evaluate_two_tier_fto(
        seq_a="A" * 80,
        ca_a=np.zeros((80, 3), dtype=np.float64),
        seq_b=tag_seq,
        ref_pdb_dir=None,
        tm_cap=0.45,
        cat_tag_idx0=cat_tag_idx0,
    )
    ref_ids = {
        k: round(needleman_wunsch_identity(tag_seq, rseq), 4)
        for k, rseq in REFERENCE_HAIRPINS_16.items()
    }
    max_ref_nw_id = max(ref_ids.values(), default=0.0)
    tag_fto_ok = bool(fto_tag["tag_fto_pass"]) and (max_ref_nw_id < 0.25)
    ok = bool(dev_ok and tag_fto_ok)
    return ok, {
        "tag_dev_ok": dev_ok,
        "tag_dev_err": dev_err,
        "tag_fto_pass": bool(fto_tag["tag_fto_pass"]),
        "tag_anc_blosum": float(fto_tag["tag_anchored_blosum62_sim"]),
        "tag_max_win10_id": float(fto_tag["tag_max_win10_id"]),
        "tag_max_sw_blosum62": int(fto_tag["tag_max_sw_blosum62"]),
        "tag_max_exact_run": int(fto_tag["tag_max_exact_run"]),
        "tag_max_ref_nw_id": float(max_ref_nw_id),
        "tag_ref_nw_ids": ref_ids,
        "tag_fto_and_dev_ok": ok,
        **dev_info,
    }


def compute_backside_exit_metrics(
    atoms_full: List[Dict[str, Any]],
    catcher_chain: str = "A",
    tag_chain: str = "B",
) -> Dict[str, Any]:
    """Patch 3: Universal backside genetic cargo exit cone & half-space clearance (mirrors score_universal_exit_and_cys.py)."""
    c_at = [a for a in atoms_full if a["chain"] == catcher_chain and not a["is_het"]]
    t_at = [a for a in atoms_full if a["chain"] == tag_chain and not a["is_het"]]
    _, ca_c, _ = extract_chain_sequence_and_ca(atoms_full, catcher_chain)
    _, ca_t, _ = extract_chain_sequence_and_ca(atoms_full, tag_chain)
    if len(ca_c) < 5 or len(ca_t) < 5:
        return {
            "theta_N_deg": 0.0,
            "theta_C_deg": 0.0,
            "max_theta_exit_deg": 0.0,
            "d_exit_tag_A": 0.0,
            "host_halfspace_min_A": -99.0,
            "backside_exit_ok": False,
        }

    c_pts = np.asarray([a["xyz"] for a in c_at], dtype=np.float64)
    o_c = ca_c.mean(axis=0)
    r_tag_n = ca_t[0]
    r_tag_c = ca_t[-1]
    p_base = 0.5 * (r_tag_n + r_tag_c)
    n_away = _unit(o_c - p_base)
    h_min = float(np.min((c_pts - p_base[None, :]) @ n_away))

    pts = (r_tag_n, r_tag_c, p_base)
    theta_n = min(_angle_deg(ca_c[0] - o_c, p - o_c) for p in pts)
    theta_c = min(_angle_deg(ca_c[-1] - o_c, p - o_c) for p in pts)
    d_exit_n = min(float(np.linalg.norm(ca_c[0] - p)) for p in pts)
    d_exit_c = min(float(np.linalg.norm(ca_c[-1] - p)) for p in pts)

    if theta_n >= theta_c:
        max_theta = theta_n
        d_exit_tag = d_exit_n
        best_term = "N_term"
    else:
        max_theta = theta_c
        d_exit_tag = d_exit_c
        best_term = "C_term"

    backside_ok = bool((max_theta >= 110.0) and (d_exit_tag >= 18.0) and (h_min >= -1.50))
    return {
        "theta_N_deg": round(theta_n, 2),
        "theta_C_deg": round(theta_c, 2),
        "max_theta_exit_deg": round(max_theta, 2),
        "d_exit_tag_A": round(d_exit_tag, 2),
        "best_exit_term": best_term,
        "host_halfspace_min_A": round(h_min, 2),
        "backside_exit_ok": backside_ok,
    }


def compute_rim_wf_count(
    atoms_ab: List[Dict[str, Any]],
    catcher_chain: str = "A",
    tag_chain: str = "B",
    rasa_apo_map: Optional[Dict[int, float]] = None,
) -> int:
    """Count Catcher Trp/Phe residues within 6.0 A of Tag with rASA_apo >= 0.10."""
    c_at = [a for a in atoms_ab if a["chain"] == catcher_chain and not a["is_het"]]
    t_at = [a for a in atoms_ab if a["chain"] == tag_chain and not a["is_het"]]
    if not c_at or not t_at:
        return 0
    if rasa_apo_map is None:
        sa = compute_fast_atom_sasa(c_at)
        tot_s: Dict[int, float] = defaultdict(float)
        aa_m: Dict[int, str] = {}
        for a, s in zip(c_at, sa):
            rn = int(a["resseq"])
            tot_s[rn] += float(s)
            aa_m[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
        rasa_apo_map = {rn: tot_s[rn] / MAX_ASA.get(aa_m[rn], 180.0) for rn in tot_s}

    t_pts = np.asarray([a["xyz"] for a in t_at], dtype=np.float64)
    by_r: Dict[int, Tuple[str, List[np.ndarray]]] = {}
    for a in c_at:
        rn = int(a["resseq"])
        aa1 = THREE_TO_ONE.get(str(a["resname"]), "A")
        by_r.setdefault(rn, (aa1, []))[1].append(np.asarray(a["xyz"], dtype=np.float64))
    cnt = 0
    for rn, (aa1, pts) in by_r.items():
        if aa1 not in ("W", "F"):
            continue
        if rasa_apo_map.get(rn, 0.0) < 0.10:
            continue
        d = float(np.linalg.norm(np.asarray(pts)[:, None, :] - t_pts[None, :, :], axis=-1).min())
        if d <= 6.0:
            cnt += 1
    return cnt


def score_split_complex_wave4c(
    ab_pdb: Path,
    full_pdb: Optional[Path] = None,
    ref_pdb_dir: Path = DEFAULT_REF_PDB_DIR,
    bb_hbs_min: int = 6,
    bsa_range: Tuple[float, float] = (1450.0, 2400.0),
    check_tag_fto: bool = False,
    cat_tag_idx0: Optional[int] = None,
    allow_catalytic_lys: bool = False,
    post_triad: bool = False,
) -> Dict[str, Any]:
    """Patch 2 + Patch 3 unified pre-AF3 QC, core_np>=15, backside exit>=110 deg, BB+CB host d_min>=3.0 A, & FTO (incl. 1UBQ/9N2X)."""
    target_pdb = full_pdb if (full_pdb is not None and full_pdb.exists()) else ab_pdb
    atoms_full = parse_structure_atoms(target_pdb)
    c_at = [a for a in atoms_full if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms_full if a["chain"] == "B" and not a["is_het"]]
    h_at = [a for a in atoms_full if a["chain"] == "C" and not a["is_het"]]
    l_at = [a for a in atoms_full if a["chain"] == "L" and not a["is_het"]]

    iface = compute_bounded_interface_and_apo(atoms_full, "A", "B")
    core_np_total = int(iface["core_np_total"])
    core_np_perc = int(iface["core_np_percolating"])
    tag_bsa_2sided = float(iface["bsa_total_A2"])
    hyd_bsa_2sided = float(iface["hyd_bsa_A2"])
    tag_burial = float(iface["tag_burial"])
    max_apo_hyd_patch = float(iface["max_apo_hyd_patch_A2"])
    rim_wf = compute_rim_wf_count(c_at + t_at, "A", "B", rasa_apo_map=iface.get("rasa_apo"))

    if h_at:
        sa_h = compute_fast_atom_sasa(h_at)
        sa_ch = compute_fast_atom_sasa(c_at + h_at)
        sfgfp_bsa_1sided = float(np.sum(sa_h) - np.sum(sa_ch[len(c_at) :]))

        c_pts = np.asarray([a["xyz"] for a in c_at], dtype=np.float64)
        h_pts = np.asarray([a["xyz"] for a in h_at], dtype=np.float64)
        d_min_host_heavy = float(np.linalg.norm(c_pts[:, None, :] - h_pts[None, :, :], axis=-1).min())

        bbcb_names = {"N", "CA", "C", "O", "CB"}
        c_bbcb = np.asarray([a["xyz"] for a in c_at if a["atom"] in bbcb_names], dtype=np.float64)
        h_bbcb = np.asarray([a["xyz"] for a in h_at if a["atom"] in bbcb_names], dtype=np.float64)
        d_min_host_bbcb = float(np.linalg.norm(c_bbcb[:, None, :] - h_bbcb[None, :, :], axis=-1).min())
    else:
        sfgfp_bsa_1sided = 0.0
        d_min_host_heavy = 99.0
        d_min_host_bbcb = 99.0

    if l_at:
        sa_l = compute_fast_atom_sasa(l_at)
        sa_cl = compute_fast_atom_sasa(c_at + l_at)
        linker_bsa_1sided = float(np.sum(sa_l) - np.sum(sa_cl[len(c_at) :]))
    else:
        linker_bsa_1sided = 0.0

    seq_a, ca_a, _ = extract_chain_sequence_and_ca(atoms_full, "A")
    seq_b, _, _ = extract_chain_sequence_and_ca(atoms_full, "B")
    ss = compute_secondary_structure_summary(atoms_full, "A")
    hbs = count_interchain_hbonds(atoms_full, "A", "B")
    bad_cn = count_bad_cn(atoms_full, "A")
    bad_cn_tag = count_bad_cn(atoms_full, "B")
    rg = compute_ca_rg(ca_a)
    ge14 = count_nca10_ge14(ca_a)
    n_s1, n_s2 = count_bilateral_tag_contacts(atoms_full, "A", "B", cutoff=4.5)
    exit_m = compute_backside_exit_metrics(atoms_full, "A", "B")

    fto = evaluate_two_tier_fto(
        seq_a, ca_a, seq_b, ref_pdb_dir=ref_pdb_dir, tm_cap=0.45, cat_tag_idx0=cat_tag_idx0
    )
    ubq_seq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    ubq_global_id = needleman_wunsch_identity(seq_a, ubq_seq)
    ubq_win30_id = max_sliding_window_id(seq_a, ubq_seq, 30)
    blk_global_id = max(needleman_wunsch_identity(seq_a, b) for b in BLACKLIST_CATCHERS.values())

    lc = len(seq_a)
    cys_count = seq_a.count("C") + seq_b.count("C")
    catcher_fto_ok = (
        fto["catcher_fto_pass"]
        and ubq_global_id < 0.25
        and ubq_win30_id < 0.25
        and blk_global_id < 0.30
    )

    tag_check_info: Dict[str, Any] = {}
    if check_tag_fto:
        t_ok, tag_check_info = check_tag_fto_and_dev(
            seq_b,
            cat_tag_idx0=cat_tag_idx0,
            allow_catalytic_lys=allow_catalytic_lys,
            post_triad=post_triad,
        )
    else:
        t_ok = True

    fto_strict_ok = bool(catcher_fto_ok and t_ok)

    hard_invariant_ok = bool(
        90 <= lc <= 108
        and cys_count == 0
        and bad_cn == 0
        and bad_cn_tag == 0
        and d_min_host_bbcb >= 3.0
        and sfgfp_bsa_1sided <= 130.0
        and core_np_total >= 15
        and exit_m["backside_exit_ok"]
        and fto_strict_ok
    )
    strict_pass = bool(
        hard_invariant_ok
        and 10.5 <= rg <= 14.0
        and ge14 >= 35
        and bsa_range[0] <= tag_bsa_2sided <= bsa_range[1]
        and int(hbs["bb_hbs"]) >= bb_hbs_min
        and n_s1 >= 3
        and n_s2 >= 3
        and rim_wf == 0
    )

    return {
        "ab_pdb": str(ab_pdb),
        "full_pdb": str(target_pdb),
        "catcher_seq": seq_a,
        "tag_seq": seq_b,
        "pair_sha1": pair_sha1(seq_a, seq_b),
        "catcher_len": lc,
        "cys_count": cys_count,
        "bad_cn": bad_cn,
        "bad_cn_tag": bad_cn_tag,
        "rg_A": round(rg, 3),
        "ge14_count": ge14,
        "core_np_total": core_np_total,
        "core_np_percolating": core_np_perc,
        "max_apo_hyd_patch_A2": round(max_apo_hyd_patch, 2),
        "rim_wf": rim_wf,
        "tag_bsa_2sided": round(tag_bsa_2sided, 1),
        "hyd_bsa_2sided": round(hyd_bsa_2sided, 1),
        "tag_burial": round(tag_burial, 3),
        "sfgfp_bsa_1sided": round(sfgfp_bsa_1sided, 2),
        "linker_bsa_1sided": round(linker_bsa_1sided, 2),
        "d_min_sfgfp_heavy_A": round(d_min_host_heavy, 2),
        "d_min_sfgfp_bbcb_A": round(d_min_host_bbcb, 2),
        "bb_hbs": int(hbs["bb_hbs"]),
        "total_interchain_hbs": int(hbs["total_interchain_hbs"]),
        "n_contacts_S1": n_s1,
        "n_contacts_S2": n_s2,
        "helix_frac": round(float(ss["helix_frac"]), 3),
        "sheet_frac": round(float(ss["sheet_frac"]), 3),
        "max_sym_tm": fto["catcher_max_sym_tm"],
        "max_sym_tm_target": fto["catcher_max_sym_tm_target"],
        "ubq_global_id": round(ubq_global_id, 4),
        "ubq_win30_id": round(ubq_win30_id, 4),
        "blk_global_id": round(blk_global_id, 4),
        "catcher_fto_ok": bool(catcher_fto_ok),
        "fto_strict_ok": bool(fto_strict_ok),
        "hard_invariant_ok": bool(hard_invariant_ok),
        "strict_pass": bool(strict_pass),
        **exit_m,
        **tag_check_info,
    }


def _map_triad_positions(d: Dict[str, Any], parsed: Dict[str, Any]) -> Tuple[Any, Any, Any, Optional[Dict[str, Any]]]:
    """Return (lys_pos, asx_pos, glu_pos, meta_dict) for AF3 scoring if design is catalytic."""
    meta = None
    if d.get("meta_json") and Path(d["meta_json"]).exists():
        meta = json.loads(Path(d["meta_json"]).read_text())
    chem = str(d.get("chemistry") or (meta.get("chemistry") if meta else "NONE") or "NONE")
    if chem == "NONE" or (meta is None and "triad_catcher_res" not in d):
        return None, None, None, meta

    c_map = parsed["catcher_res_to_1based"]
    t_map = parsed["tag_res_to_1based"]
    triad_c = [int(x) for x in (meta["triad_catcher_res"] if meta else d["triad_catcher_res"])]
    cat_tag_r = int(meta["cat_tag_res"] if meta else d["cat_tag_res"])
    if chem == "MC_4H_std":
        lys_pos = ("catcher", c_map[triad_c[0]])
        glu_pos = ("catcher", c_map[triad_c[1]])
        asx_pos = ("tag", t_map[cat_tag_r])
    else:
        asx_pos = ("catcher", c_map[triad_c[0]])
        glu_pos = ("catcher", c_map[triad_c[1]])
        lys_pos = ("tag", t_map[cat_tag_r])
    return lys_pos, asx_pos, glu_pos, meta


def _map_triad_for_mode(pos: Any, catcher_cid: str, tag_cid: str, tag_offset: int) -> Any:
    if pos is None:
        return None
    role, idx1 = pos
    if role == "catcher":
        return (catcher_cid, int(idx1))
    return (tag_cid, int(idx1) + int(tag_offset))


def build_wave4c_af3_jobs(
    designs: List[Dict[str, Any]],
    modes: Sequence[str],
) -> List[Dict[str, Any]]:
    """Build Wave-4C AF3 jobs reusing verified msa_insert_len (sfGFP=20, HaloTag7SS=28, bare_host=0)."""
    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(designs, 1):
        did = str(row["design_id"])
        ab_path = Path(row.get("ab_pdb") or row.get("pdb_path") or row["file"])
        parsed = parse_design_pdb(ab_path)
        c_seq = parsed["catcher_seq"]
        t_seq = parsed["tag_seq"]
        lys_pos, asx_pos, glu_pos, meta = _map_triad_positions(row, parsed)
        chem = str(row.get("chemistry") or (meta.get("chemistry") if meta else "NONE") or "NONE")

        base = {
            "design_idx": idx,
            "design_id": did,
            "arm": row.get("arm", row.get("track", "")),
            "branch": row.get("branch", row.get("variant", "")),
            "generator": row.get("generator", row.get("track", "")),
            "subtrack": row.get("subtrack", row.get("variant", "")),
            "chemistry": chem,
            "mode": "catalytic" if chem != "NONE" else "pre_triad",
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": bool(row.get("strict_pass", False)),
        }

        if "apo1x" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__apo1x",
                "eval_mode": "apo1x",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq)],
                "chain_msa_modes": ["single_seq"],
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "holo" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__holo",
                "eval_mode": "holo",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", t_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": _map_triad_for_mode(lys_pos, "A", "B", 0),
                "asx": _map_triad_for_mode(asx_pos, "A", "B", 0),
                "glu": _map_triad_for_mode(glu_pos, "A", "B", 0),
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "free_2x" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__free_2x",
                "eval_mode": "free_2x",
                "msa_mode": "single_seq",
                "chains": [("A", t_seq), ("B", t_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "apo2x" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__apo2x",
                "eval_mode": "apo2x",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", c_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "loop_gfp" in modes:
            gfp_seq = WT_SFGFP_238[:172] + "GS" + t_seq + "SG" + WT_SFGFP_238[172:]
            jobs.append({
                **base,
                "job_id": f"{did}__loop_gfp",
                "eval_mode": "loop_gfp",
                "msa_mode": "chimeric_msa",
                "chains": [("A", gfp_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_SFGFP_238,
                "prefix_len": 172,
                "msa_insert_len": len(gfp_seq) - len(WT_SFGFP_238),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", 174),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", 174),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", 174),
                "host": "gfp", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (175, 174 + len(t_seq)),
            })
        if "loop_halo" in modes:
            halo_seq = HALOTAG7SS_PREFIX + t_seq + HALOTAG7SS_SUFFIX
            h_start = len(HALOTAG7SS_PREFIX)
            h_wt_prefix_len = h_start - 6
            jobs.append({
                **base,
                "job_id": f"{did}__loop_halo",
                "eval_mode": "loop_halo",
                "msa_mode": "chimeric_msa",
                "chains": [("A", halo_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_HALO,
                "prefix_len": h_wt_prefix_len,
                "msa_insert_len": len(halo_seq) - len(WT_HALO),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", h_start),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", h_start),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", h_start),
                "host": "halo", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (h_start + 1, h_start + len(t_seq)),
            })
        for hname, wt_seq in (("gfp", WT_SFGFP_238), ("halo", WT_HALO)):
            if f"bare_host_{hname}" not in modes:
                continue
            jobs.append({
                **base,
                "job_id": f"{did}__bare_host_{hname}",
                "eval_mode": f"bare_host_{hname}",
                "msa_mode": "chimeric_msa",
                "chains": [("A", wt_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": wt_seq,
                "prefix_len": 0,
                "msa_insert_len": 0,
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "B", "insert_range": None,
            })
        if "tag_scrambled" in modes:
            t_map = parsed["tag_res_to_1based"]
            cat_tag_r = meta.get("cat_tag_res") if meta else row.get("cat_tag_res")
            cat_idx0 = (t_map[int(cat_tag_r)] - 1) if (cat_tag_r is not None and int(cat_tag_r) in t_map) else 5
            tmpl_meta = row.get("tag_template_meta") or H2_TEMPLATE_META
            try:
                t_scr = make_periodicity_preserving_scramble(t_seq, tmpl_meta, cat_idx0, seed=42 + idx)
                jobs.append({
                    **base,
                    "job_id": f"{did}__tag_scrambled",
                    "eval_mode": "tag_scrambled",
                    "msa_mode": "single_seq",
                    "chains": [("A", c_seq), ("B", t_scr)],
                    "chain_msa_modes": ["single_seq", "single_seq"],
                    "lys": None, "asx": None, "glu": None,
                    "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
                })
            except Exception:
                pass
    return jobs


def _measure_tag_d_nc(cif_path: Path, tag_chain: str) -> float:
    atoms = [a for a in parse_structure_atoms(cif_path) if a["chain"] == tag_chain and not a["is_het"]]
    by_r: Dict[int, Dict[str, np.ndarray]] = {}
    for a in atoms:
        if a["atom"] in ("N", "C"):
            by_r.setdefault(int(a["resseq"]), {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
    if not by_r:
        return 99.0
    rnums = sorted(by_r)
    if "N" not in by_r[rnums[0]] or "C" not in by_r[rnums[-1]]:
        return 99.0
    return float(np.linalg.norm(by_r[rnums[0]]["N"] - by_r[rnums[-1]]["C"]))


def run_wave4c_af3_funnel(
    designs: List[Dict[str, Any]],
    out_root: Path,
    arm_label: str,
    msa_root: Path = DEFAULT_MSA_CACHE,
    jax_cache_dir: Path = DEFAULT_JAX_CACHE,
    cal_json: Path = DEFAULT_CAL_JSON,
    gpu_device: int = 0,
    fallback_top_k: int = 0,
    max_stage2: int = 12,
    run_exit_cys: bool = True,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    """Run Gated 2-Stage AF3 Funnel (Stage 1: apo1x+holo+free_2x -> Stage 2: apo2x+loop_gfp+loop_halo+bare_host+tag_scrambled) + Exit/Cys."""
    out_root.mkdir(parents=True, exist_ok=True)
    if not designs:
        return [], [], {}

    # Stage 1: apo1x + holo + free_2x
    s1_jobs = build_wave4c_af3_jobs(designs, modes=("apo1x", "holo", "free_2x"))
    s1_rows = _execute_and_score_af3_jobs(
        s1_jobs,
        af3_root=out_root / "af3_stage1",
        msa_root=msa_root,
        jax_cache_dir=jax_cache_dir,
        cal_json=cal_json,
        gpu_device=gpu_device,
        seeds=[101],
        num_samples=5,
    )
    for r in s1_rows:
        r["tag_d_nc_A"] = round(_measure_tag_d_nc(Path(r["cif_path"]), "B"), 3) if (r["eval_mode"] == "holo" and Path(r["cif_path"]).exists()) else float("nan")

    by_dm1: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s1_rows:
        by_dm1[(r["design_id"], r["eval_mode"])].append(r)

    cleft_qc_map: Dict[str, Dict[str, Any]] = {}
    edge_qc_map: Dict[str, Dict[str, Any]] = {}
    apo1x_rg_ref: Dict[str, float] = {}
    stage1_status: List[Tuple[bool, float, Dict[str, Any]]] = []

    for d in designs:
        did = str(d["design_id"])
        apo1_l = by_dm1.get((did, "apo1x"), [])
        holo_l = by_dm1.get((did, "holo"), [])
        f2_l = by_dm1.get((did, "free_2x"), [])

        apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
        apo1_med_plddt = statistics.median([float(r["catcher_plddt"]) for r in apo1_l]) if apo1_l else 0.0
        holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
        f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)

        best_apo = max(apo1_l, key=lambda r: float(r["ranking_score"])) if apo1_l else None
        best_holo = max(holo_l, key=lambda r: float(r["ranking_score"])) if holo_l else None
        if best_apo and math.isfinite(float(best_apo.get("rg_core_A", float("nan")))):
            apo1x_rg_ref[did] = float(best_apo["rg_core_A"])

        is_cat = str(d.get("chemistry", "NONE")) != "NONE"
        if is_cat:
            cat_samples = [
                r for r in holo_l
                if math.isfinite(float(r["d_lys_asx_A"]))
                and float(r["d_lys_asx_A"]) <= 4.5
                and math.isfinite(float(r["glu_reach_min_A"]))
                and float(r["glu_reach_min_A"]) <= 4.6
            ]
            cat_ok = len(cat_samples) >= 1
        else:
            cat_ok = True

        s1_pass = bool(
            apo1_med_ptm >= 0.75
            and apo1_med_plddt >= 80.0
            and holo_max_ip >= 0.55
            and f2_max_ip < 0.20
            and cat_ok
        )

        # Cleft QC & outer beta-edge check for catalytic / Stage-1 designs
        if best_holo and apo1_l and Path(best_holo["cif_path"]).exists():
            apo_cifs = [Path(r["cif_path"]) for r in apo1_l if Path(r["cif_path"]).exists()]
            if apo_cifs:
                ab_path = Path(d.get("ab_pdb") or d.get("pdb_path") or d["file"])
                parsed = parse_design_pdb(ab_path)
                lys_pos, _, _, meta = _map_triad_positions(d, parsed)
                if lys_pos is not None and lys_pos[0] == "catcher":
                    c_cat_1 = int(lys_pos[1])
                else:
                    c_cat_1 = 1
                try:
                    cleft_qc_map[did] = evaluate_apo_cleft_openness(Path(best_holo["cif_path"]), apo_cifs, c_cat_1)
                except Exception:
                    pass
                if best_apo and Path(best_apo["cif_path"]).exists():
                    try:
                        edge_qc_map[did] = check_outer_beta_edge_gatekeepers(Path(best_apo["cif_path"]), Path(best_holo["cif_path"]))
                    except Exception:
                        pass

        score_s1 = (
            holo_max_ip
            + 0.5 * apo1_med_ptm
            + 0.005 * apo1_med_plddt
            + (0.25 if cat_ok else 0.0)
            - 0.5 * max(0.0, f2_max_ip - 0.15)
        )
        stage1_status.append((s1_pass, score_s1, d))

    stage1_status.sort(key=lambda x: (int(x[0]), x[1]), reverse=True)
    survivors = [x[2] for x in stage1_status if x[0]][:max_stage2]
    s1_pass_ids = {str(x[2]["design_id"]) for x in stage1_status if x[0]}
    if len(survivors) < fallback_top_k:
        seen_s = {str(d["design_id"]) for d in survivors}
        for _, _, d in stage1_status:
            if str(d["design_id"]) not in seen_s:
                survivors.append(d)
                seen_s.add(str(d["design_id"]))
            if len(survivors) >= fallback_top_k:
                break

    (out_root / f"{arm_label}_stage1_survivors.json").write_text(json.dumps(survivors, indent=2) + "\n")
    print(f"[{arm_label} Stage 1] {len(s1_pass_ids)}/{len(designs)} passed Stage-1 gate; advancing {len(survivors)} to Stage 2...", flush=True)

    # Stage 2: apo2x + loop_gfp + loop_halo + bare_host_gfp + bare_host_halo + tag_scrambled
    s2_rows: List[Dict[str, Any]] = []
    if survivors:
        s2_modes = ("apo2x", "loop_gfp", "loop_halo", "bare_host_gfp", "bare_host_halo", "tag_scrambled")
        s2_jobs = build_wave4c_af3_jobs(survivors, modes=s2_modes)
        s2_rows = _execute_and_score_af3_jobs(
            s2_jobs,
            af3_root=out_root / "af3_stage2",
            msa_root=msa_root,
            jax_cache_dir=jax_cache_dir,
            cal_json=cal_json,
            gpu_device=gpu_device,
            seeds=[101],
            num_samples=5,
            apo1x_rg_ref=apo1x_rg_ref,
        )
        for r in s2_rows:
            r["tag_d_nc_A"] = float("nan")

    all_af3_rows = s1_rows + s2_rows
    _write_tsv(out_root / f"summary_{arm_label}_af3.tsv", all_af3_rows)

    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in all_af3_rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    design_rows: List[Dict[str, Any]] = []
    exit_manifest: List[Dict[str, Any]] = []

    for d in designs:
        did = str(d["design_id"])
        holo_l = by_dm.get((did, "holo"), [])
        apo1_l = by_dm.get((did, "apo1x"), [])
        f2_l = by_dm.get((did, "free_2x"), [])
        apo2_l = by_dm.get((did, "apo2x"), [])
        gfp_l = by_dm.get((did, "loop_gfp"), [])
        halo_l = by_dm.get((did, "loop_halo"), [])
        bgfp_l = by_dm.get((did, "bare_host_gfp"), [])
        bhalo_l = by_dm.get((did, "bare_host_halo"), [])
        scr_l = by_dm.get((did, "tag_scrambled"), [])

        holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
        holo_med_ip = statistics.median([float(r["ipsae"]) for r in holo_l]) if holo_l else 0.0
        holo_med_rmsd = statistics.median([float(r["catcher_ca_rmsd_A"]) for r in holo_l]) if holo_l else 99.0
        holo_med_dnc = statistics.median([float(r["tag_d_nc_A"]) for r in holo_l]) if holo_l else 99.0

        apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
        apo1_med_plddt = statistics.median([float(r["catcher_plddt"]) for r in apo1_l]) if apo1_l else 0.0
        apo_holo_rmsd = 99.0
        if apo1_l and holo_l:
            b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"]))
            b_holo = max(holo_l, key=lambda r: float(r["ranking_score"]))
            if Path(b_apo["cif_path"]).exists() and Path(b_holo["cif_path"]).exists():
                ca_a = _extract_chain_ca(parse_mmcif_chains(Path(b_apo["cif_path"])), "A")
                ca_h = _extract_chain_ca(parse_mmcif_chains(Path(b_holo["cif_path"])), "A")
                apo_holo_rmsd = kabsch_ca_rmsd(ca_a, ca_h)

        f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)
        gfp_max_ip = max([float(r["ipsae_tag"]) for r in gfp_l], default=0.0)
        gfp_med_ip = statistics.median([float(r["ipsae_tag"]) for r in gfp_l]) if gfp_l else 0.0
        gfp_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in gfp_l], default=99.0)
        gfp_max_nt_bsa = max([float(r["nontag_bsa_1sided_A2"]) for r in gfp_l], default=999.0)

        apo2_max_ip = max([float(r["ipsae"]) for r in apo2_l], default=99.0)
        apo2_max_iptm = max([float(r["iptm"]) for r in apo2_l], default=99.0)

        halo_max_ip = max([float(r["ipsae_tag"]) for r in halo_l], default=0.0)
        halo_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in halo_l], default=99.0)

        bgfp_max_ip = max([float(r["ipsae"]) for r in bgfp_l], default=0.0)
        bhalo_max_ip = max([float(r["ipsae"]) for r in bhalo_l], default=0.0)
        scr_med_ip = statistics.median([float(r["ipsae"]) for r in scr_l]) if scr_l else float("nan")

        is_cat = str(d.get("chemistry", "NONE")) != "NONE"
        n_holo_cat = sum(
            1 for r in holo_l
            if math.isfinite(float(r["d_lys_asx_A"]))
            and float(r["d_lys_asx_A"]) <= 4.5
            and math.isfinite(float(r["glu_reach_min_A"]))
            and float(r["glu_reach_min_A"]) <= 4.6
        )
        holo_min_dka = min([float(r["d_lys_asx_A"]) for r in holo_l if math.isfinite(float(r["d_lys_asx_A"]))], default=99.0)
        holo_min_de = min([float(r["glu_reach_min_A"]) for r in holo_l if math.isfinite(float(r["glu_reach_min_A"]))], default=99.0)

        pretriad_15_pass = bool(
            holo_max_ip >= 0.55
            and holo_med_ip >= 0.45
            and holo_med_rmsd <= 2.0
            and holo_med_dnc <= 6.5
            and apo1_med_ptm >= 0.75
            and apo1_med_plddt >= 80.0
            and apo_holo_rmsd <= 2.0
            and gfp_max_ip >= 0.50
            and gfp_med_ip >= 0.40
            and gfp_max_nt < 0.15
            and gfp_max_nt_bsa <= 250.0
            and apo2_max_ip < 0.25
            and apo2_max_iptm < 0.30
            and halo_max_ip >= 0.45
            and halo_max_nt < 0.15
            and f2_max_ip < 0.20
        )

        full_cat_pass = bool(
            pretriad_15_pass
            and n_holo_cat >= 1
            and bgfp_max_ip < 0.15
            and bhalo_max_ip < 0.15
        ) if is_cat else pretriad_15_pass

        if is_cat and run_exit_cys and holo_l and apo1_l:
            ab_path = Path(d.get("ab_pdb") or d.get("pdb_path") or d["file"])
            parsed = parse_design_pdb(ab_path)
            lys_pos, asx_pos, glu_pos, _ = _map_triad_positions(d, parsed)
            if lys_pos is not None:
                b_holo = max(holo_l, key=lambda r: float(r["ranking_score"]))
                b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"]))
                triad_obj = {
                    "lys": ["A" if lys_pos[0] == "catcher" else "B", int(lys_pos[1])],
                    "asx": ["A" if asx_pos[0] == "catcher" else "B", int(asx_pos[1])],
                    "acid_base": ["A" if glu_pos[0] == "catcher" else "B", int(glu_pos[1])],
                }
                exit_manifest.append({
                    "id": did,
                    "catcher_chain": "A",
                    "tag_chain": "B",
                    "holo_path": str(Path(b_holo["cif_path"]).parents[1]),
                    "apo_path": str(Path(b_apo["cif_path"]).parents[1]),
                    "af3_chimeric_loop_status": "PASS" if (gfp_max_ip >= 0.45 and halo_max_ip >= 0.45) else "FAIL",
                    "triad": triad_obj,
                })

        cq = cleft_qc_map.get(did, {})
        eq = edge_qc_map.get(did, {})
        design_rows.append({
            "design_id": did,
            "arm": arm_label,
            "track": d.get("track", arm_label),
            "variant": d.get("variant", d.get("subtrack", "")),
            "chemistry": d.get("chemistry", "NONE"),
            "L_c": d.get("L_c", d.get("catcher_len", 0)),
            "stage1_gate_pass": int(did in s1_pass_ids),
            "holo_max_ipsae": round(holo_max_ip, 4),
            "holo_med_ipsae": round(holo_med_ip, 4),
            "holo_med_ca_rmsd_A": round(holo_med_rmsd, 3),
            "holo_med_tag_d_nc_A": round(holo_med_dnc, 3),
            "holo_n_cat_samples": n_holo_cat,
            "holo_min_d_ka_A": round(holo_min_dka, 3),
            "holo_min_d_glu_A": round(holo_min_de, 3),
            "apo1x_med_ptm": round(apo1_med_ptm, 4),
            "apo1x_med_plddt": round(apo1_med_plddt, 2),
            "apo_vs_holo_rmsd_A": round(apo_holo_rmsd, 3),
            "free2x_max_ipsae": round(f2_max_ip, 4),
            "loop_gfp_max_ipsae_tag": round(gfp_max_ip, 4),
            "loop_gfp_med_ipsae_tag": round(gfp_med_ip, 4),
            "loop_gfp_max_nontag": round(gfp_max_nt, 4),
            "loop_gfp_max_nontag_bsa": round(gfp_max_nt_bsa, 1),
            "apo2x_max_ipsae": round(apo2_max_ip, 4),
            "apo2x_max_iptm": round(apo2_max_iptm, 4),
            "loop_halo_max_ipsae_tag": round(halo_max_ip, 4),
            "loop_halo_max_nontag": round(halo_max_nt, 4),
            "bare_gfp_max_ipsae": round(bgfp_max_ip, 4),
            "bare_halo_max_ipsae": round(bhalo_max_ip, 4),
            "tag_scr_med_ipsae": round(scr_med_ip, 4) if math.isfinite(scr_med_ip) else float("nan"),
            "cleft_ok": int(bool(cq.get("cleft_ok", False))) if cq else -1,
            "uncapped_outer_beta_edges": int(eq.get("uncapped_outer_beta_edges", -1)) if eq else -1,
            "pretriad_15_pass": int(pretriad_15_pass),
            "full_pass": int(full_cat_pass),
        })

    exit_cys_map: Dict[str, Any] = {}
    if exit_manifest and MTGASE_PREP_PYTHON.exists():
        ec_manifest_p = out_root / f"{arm_label}_exit_cys_manifest.json"
        ec_tsv_p = out_root / f"{arm_label}_exit_cys.tsv"
        ec_json_p = out_root / f"{arm_label}_exit_cys.json"
        ec_manifest_p.write_text(json.dumps(exit_manifest, indent=2) + "\n")
        subprocess.run(
            [
                str(MTGASE_PREP_PYTHON),
                str(WAVE4_DIR / "score_universal_exit_and_cys.py"),
                "--input-manifest", str(ec_manifest_p),
                "--out-tsv", str(ec_tsv_p),
                "--out-json", str(ec_json_p),
            ],
            check=True,
        )
        if ec_json_p.exists():
            for rec_ec in json.loads(ec_json_p.read_text()):
                exit_cys_map[rec_ec["id"]] = rec_ec
        for row in design_rows:
            ec = exit_cys_map.get(row["design_id"], {})
            row["exit_tier"] = ec.get("exit_tier", "")
            row["cys_top1_res"] = ec.get("cys_top1_res", "")
            row["cys_top1_tier"] = ec.get("cys_top1_tier", "")
            row["catalytic_pose_ok"] = int(bool(ec.get("catalytic_pose_ok", False))) if ec else 0

    _write_tsv(out_root / f"summary_{arm_label}_design_level.tsv", design_rows)
    return all_af3_rows, design_rows, exit_cys_map
