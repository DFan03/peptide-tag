#!/usr/bin/env python3
"""Wave-5 v5.0 shared utilities implementing Round 11B Blocking Patches 1-7."""

from __future__ import annotations

import csv
import json
import math
import re
import statistics
import subprocess
import sys
import time
from collections import defaultdict, deque
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.spatial import cKDTree

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE4C_DIR),
    str(WAVE4B_DIR),
    str(WAVE4_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from Bio.PDB import MMCIFParser, PDBIO, PDBParser  # noqa: E402
from common_wave4b import (  # noqa: E402
    DEFAULT_REF_PDB_DIR,
    compute_ca_rg,
    count_bad_cn,
    count_bilateral_tag_contacts,
    count_nca10_ge14,
    deduplicate_ranked_candidates,
    pair_sha1,
)
from common_wave4c import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    H2_TEMPLATE_META,
    HF_HOME_DEFAULT,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    MTGASE_PREP_PYTHON,
    PACKER_CKPT,
    RFD4_GEN,
    SOLUBLEMPNN_CKPT,
    _angle_deg,
    _map_triad_positions,
    _measure_tag_d_nc,
    _unit,
    build_wave4c_af3_jobs,
    check_tag_fto_and_dev,
    compute_rim_wf_count,
)
from install_triad_on_binder_v43 import _build_apo_bias_for_res, _merge_bias  # noqa: E402
from multistate_mpnn_v31 import compute_apo_soluble_log_probs, write_apo_catcher_pdb  # noqa: E402
from run_af3_controls_r2 import parse_mmcif_chains  # noqa: E402
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd, parse_design_pdb  # noqa: E402
from run_wave2B_v31_funnel import _execute_and_score_af3_jobs, _write_tsv  # noqa: E402
from run_wave4_funnel import check_outer_beta_edge_gatekeepers, evaluate_apo_cleft_openness  # noqa: E402
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    MAX_ASA,
    THREE_TO_ONE,
    compute_charge_and_pi,
    extract_chain_sequence_and_ca,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    HYD_PATCH_RES,
    compute_bounded_interface_and_apo,
    compute_fast_atom_sasa,
    compute_secondary_structure_summary,
    count_interchain_hbonds,
    evaluate_two_tier_fto,
)

# Round 11B Patches 3 & 4: Verified deterministic 2-3-mutation FTO+dev-clean catalytic Tag panel
DETERMINISTIC_TAG_PANEL: Dict[Tuple[str, int], List[str]] = {
    ("MC_4H_std", 13): [
        "RVSYRVSEGTYQDQVQ",  # T_std_1 (Q5R + R12Q + V13D)
        "RVSYRVSEGTYSDQVQ",  # T_std_2 (Q5R + R12S + V13D)
        "RVSYQVREGTYTDQVQ",  # T_std_3 (S7R + R12T + V13D; PATCH 3 GRAVY=-1.194)
    ],
    ("MC_4H_std", 4): [
        "RVSDRVSEGTYQVQVQ",  # T_std4_1 (Y4D + Q5R + R12Q)
        "RVSDQVREGTYRVQVQ",  # T_std4_2 (Y4D + S7R)
    ],
    ("MC_4H_std", 11): [
        "RVSYRVSEGTDQVQVQ",  # T_std11_1 (Q5R + Y11D + R12Q)
    ],
    ("MC_4H_inv", 4): [
        "RVSKQVSEGTYQVQVQ",  # T_inv_1 (Y4K + R12Q)
        "RVSKQVSEGTYSVQVQ",  # T_inv_2 (Y4K + R12S)
    ],
    ("MC_4H_inv", 11): [
        "RVSYQVSEGTKQVQVQ",  # T_inv11_1 (Y11K + R12Q)
        "RVSYQVSEGTKSVQVQ",  # T_inv11_2 (Y11K + R12S)
    ],
}

TAG_PANEL_LABELS: Dict[str, str] = {
    "RVSYRVSEGTYQDQVQ": "T_std_1",
    "RVSYRVSEGTYSDQVQ": "T_std_2",
    "RVSYQVREGTYTDQVQ": "T_std_3",
    "RVSDRVSEGTYQVQVQ": "T_std4_1",
    "RVSDQVREGTYRVQVQ": "T_std4_2",
    "RVSYRVSEGTDQVQVQ": "T_std11_1",
    "RVSKQVSEGTYQVQVQ": "T_inv_1",
    "RVSKQVSEGTYSVQVQ": "T_inv_2",
    "RVSYQVSEGTKQVQVQ": "T_inv11_1",
    "RVSYQVSEGTKSVQVQ": "T_inv11_2",
}


def pick_best_af3_cif(job_dir: Path, fallback_sample: str = "seed-101_sample-0") -> Path:
    rs_csvs = sorted(job_dir.glob("*ranking_scores.csv"))
    if rs_csvs:
        best_s, best_v = None, -1e9
        with rs_csvs[0].open() as fh:
            for row in csv.DictReader(fh):
                v = float(row["ranking_score"])
                if v > best_v:
                    best_v = v
                    best_s = f"seed-{row['seed'].strip()}_sample-{row['sample'].strip()}"
        if best_s:
            cifs = sorted((job_dir / best_s).glob("*model.cif"))
            if cifs:
                return cifs[0]
    cifs = sorted((job_dir / fallback_sample).glob("*model.cif"))
    if not cifs:
        cifs = sorted(job_dir.glob("*model.cif"))
    assert cifs, f"No model.cif found in {job_dir}"
    return cifs[0]


def cif_to_ab_pdb(cif_path: Path, out_pdb: Path, catcher_chain: str = "A", tag_chain: str = "B") -> Path:
    """Convert an AF3 holo CIF to a clean 2-chain A(Catcher)+B(Tag) PDB renumbered 1..L."""
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    st = MMCIFParser(QUIET=True).get_structure("holo", str(cif_path))[0]
    out_st = Structure("ab")
    out_m = Model(0)
    for out_cid, src_cid in (("A", catcher_chain), ("B", tag_chain)):
        ch = Chain(out_cid)
        for i, r in enumerate([res for res in st[src_cid].get_residues() if res.id[0] == " "], 1):
            rc = r.copy()
            rc.id = (" ", i, " ")
            ch.add(rc)
        out_m.add(ch)
    out_st.add(out_m)
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(out_st)
    io.save(str(out_pdb))
    return out_pdb


def compute_backside_exit_metrics_v5(
    atoms_full: List[Dict[str, Any]],
    catcher_chain: str = "A",
    tag_chain: str = "B",
) -> Dict[str, Any]:
    """PATCH 2: Backside exit cone (max_theta >= 110 & d_exit >= 18 A) WITHOUT anti-binding h_min >= -1.50."""
    c_at = [a for a in atoms_full if a["chain"] == catcher_chain and not a["is_het"]]
    _, ca_c, _ = extract_chain_sequence_and_ca(atoms_full, catcher_chain)
    _, ca_t, _ = extract_chain_sequence_and_ca(atoms_full, tag_chain)
    if len(ca_c) < 5 or len(ca_t) < 5:
        return {
            "theta_N_deg": 0.0,
            "theta_C_deg": 0.0,
            "max_theta_exit_deg": 0.0,
            "d_exit_tag_A": 0.0,
            "best_exit_term": "NONE",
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

    backside_ok = bool((max_theta >= 110.0) and (d_exit_tag >= 18.0))
    return {
        "theta_N_deg": round(theta_n, 2),
        "theta_C_deg": round(theta_c, 2),
        "max_theta_exit_deg": round(max_theta, 2),
        "d_exit_tag_A": round(d_exit_tag, 2),
        "best_exit_term": best_term,
        "host_halfspace_min_A": round(h_min, 2),
        "backside_exit_ok": backside_ok,
    }


def compute_holo_exposed_hyd_metrics(
    atoms_ab: List[Dict[str, Any]],
    catcher_chain: str = "A",
    tag_chain: str = "B",
    iface: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """PATCH 1: Compute holo-exposed hydrophobic patch, rim W count, and unlocked rim residue set."""
    if iface is None:
        iface = compute_bounded_interface_and_apo(atoms_ab, catcher_chain, tag_chain)
    c_atoms = iface.get("c_atoms") or [a for a in atoms_ab if a["chain"] == catcher_chain and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    t_atoms = iface.get("t_atoms") or [a for a in atoms_ab if a["chain"] == tag_chain and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    sa_c_apo = iface.get("sa_c_apo")
    sa_c_holo = iface.get("sa_c_holo")
    if sa_c_apo is None:
        sa_c_apo = compute_fast_atom_sasa(c_atoms)
    if sa_c_holo is None:
        sa_ct = compute_fast_atom_sasa(c_atoms + t_atoms) if t_atoms else sa_c_apo
        sa_c_holo = sa_ct[: len(c_atoms)]

    res_sa_apo: Dict[int, float] = defaultdict(float)
    res_sa_holo: Dict[int, float] = defaultdict(float)
    res_aa: Dict[int, str] = {}
    res_pts: Dict[int, List[np.ndarray]] = defaultdict(list)
    for a, sa_a, sa_h in zip(c_atoms, sa_c_apo, sa_c_holo):
        rn = int(a["resseq"])
        res_sa_apo[rn] += float(sa_a)
        res_sa_holo[rn] += float(sa_h)
        res_aa[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
        res_pts[rn].append(np.asarray(a["xyz"], dtype=np.float64))

    rasa_apo = {rn: res_sa_apo[rn] / MAX_ASA.get(res_aa[rn], 180.0) for rn in res_sa_apo}
    rasa_holo = {rn: res_sa_holo[rn] / MAX_ASA.get(res_aa[rn], 180.0) for rn in res_sa_holo}
    dsasa_holo = {rn: res_sa_apo[rn] - res_sa_holo[rn] for rn in res_sa_apo}

    t_pts = np.asarray([a["xyz"] for a in t_atoms], dtype=np.float64) if t_atoms else np.zeros((0, 3))
    holo_rim_unlock_res: List[int] = []
    holo_rim_w = 0
    for rn in sorted(res_aa):
        aa1 = res_aa[rn]
        pts = np.asarray(res_pts[rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min()) if len(t_pts) else 99.0
        ra_h = rasa_holo.get(rn, 0.0)
        ds = dsasa_holo.get(rn, 0.0)
        if aa1 in "AVILMFWY" and ((ds < 15.0 and ra_h >= 0.20) or (aa1 in ("W", "F") and ra_h >= 0.15)):
            if d_tag <= 5.5:
                holo_rim_unlock_res.append(rn)
        if aa1 == "W" and ra_h >= 0.15 and d_tag <= 6.0:
            holo_rim_w += 1

    # Max contiguous HOLO-exposed hydrophobic patch (4.5 A clustering using holo SASA > 2.0 A^2)
    holo_patch_idxs = [
        i for i, (a, sa) in enumerate(zip(c_atoms, sa_c_holo))
        if a["resname"] in HYD_PATCH_RES and sa > 2.0 and str(a["atom"]) not in ("N", "C", "O", "CA")
    ]
    max_holo_patch_A2 = 0.0
    if holo_patch_idxs:
        p_coords = np.asarray([c_atoms[i]["xyz"] for i in holo_patch_idxs], dtype=np.float64)
        p_tree = cKDTree(p_coords)
        visited = set()
        for start in range(len(holo_patch_idxs)):
            if start in visited:
                continue
            q = deque([start])
            visited.add(start)
            area = 0.0
            while q:
                u = q.popleft()
                area += float(sa_c_holo[holo_patch_idxs[u]])
                for v in p_tree.query_ball_point(p_coords[u], 4.5):
                    if v not in visited:
                        visited.add(v)
                        q.append(v)
            if area > max_holo_patch_A2:
                max_holo_patch_A2 = area

    # Check if the largest apo hydrophobic patch is predominantly buried by Tag in holo (rASA_holo < 0.15)
    apo_patch_idxs = [
        i for i, (a, sa) in enumerate(zip(c_atoms, sa_c_apo))
        if a["resname"] in HYD_PATCH_RES and sa > 2.0 and str(a["atom"]) not in ("N", "C", "O", "CA")
    ]
    best_apo_cluster: List[int] = []
    best_apo_area = 0.0
    if apo_patch_idxs:
        p_coords = np.asarray([c_atoms[i]["xyz"] for i in apo_patch_idxs], dtype=np.float64)
        p_tree = cKDTree(p_coords)
        visited = set()
        for start in range(len(apo_patch_idxs)):
            if start in visited:
                continue
            q = deque([start])
            visited.add(start)
            comp: List[int] = []
            area = 0.0
            while q:
                u = q.popleft()
                comp.append(apo_patch_idxs[u])
                area += float(sa_c_apo[apo_patch_idxs[u]])
                for v in p_tree.query_ball_point(p_coords[u], 4.5):
                    if v not in visited:
                        visited.add(v)
                        q.append(v)
            if area > best_apo_area:
                best_apo_area = area
                best_apo_cluster = comp
    apo_patch_rnums = sorted({int(c_atoms[i]["resseq"]) for i in best_apo_cluster})
    apo_patch_tag_buried = bool(apo_patch_rnums) and all(rasa_holo.get(rn, 1.0) < 0.15 for rn in apo_patch_rnums)

    return {
        "rasa_apo": rasa_apo,
        "rasa_holo": rasa_holo,
        "dsasa_holo": dsasa_holo,
        "holo_rim_unlock_inside_5p5": holo_rim_unlock_res,
        "holo_exposed_rim_w": int(holo_rim_w),
        "max_holo_exposed_hyd_patch_A2": round(max_holo_patch_A2, 2),
        "apo_patch_tag_buried": bool(apo_patch_tag_buried),
        "apo_patch_rnums": apo_patch_rnums,
    }


def score_split_complex_wave5(
    ab_pdb: Path,
    full_pdb: Optional[Path] = None,
    ref_pdb_dir: Path = DEFAULT_REF_PDB_DIR,
    bb_hbs_min: int = 6,
    bsa_range: Tuple[float, float] = (1450.0, 2400.0),
    check_tag_fto: bool = False,
    cat_tag_idx0: Optional[int] = None,
    allow_catalytic_lys: bool = False,
    post_triad: bool = False,
    pre_mpnn_raw_only: bool = False,
    min_core_np: int = 15,
) -> Dict[str, Any]:
    """Wave-5 unified pre-AF3 QC + FTO scorer implementing Round 11B Patches 1 & 2."""
    target_pdb = full_pdb if (full_pdb is not None and full_pdb.exists()) else ab_pdb
    atoms_full = parse_structure_atoms(target_pdb)
    c_at = [a for a in atoms_full if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms_full if a["chain"] == "B" and not a["is_het"]]
    h_at = [a for a in atoms_full if a["chain"] == "C" and not a["is_het"]]
    l_at = [a for a in atoms_full if a["chain"] == "L" and not a["is_het"]]

    iface = compute_bounded_interface_and_apo(atoms_full, "A", "B")
    holo_hm = compute_holo_exposed_hyd_metrics(c_at + t_at, "A", "B", iface=iface)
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
    exit_m = compute_backside_exit_metrics_v5(atoms_full, "A", "B")

    fto = evaluate_two_tier_fto(
        seq_a, ca_a, seq_b, ref_pdb_dir=ref_pdb_dir, tm_cap=0.45, cat_tag_idx0=cat_tag_idx0
    )
    ubq_seq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    ubq_global_id = needleman_wunsch_identity(seq_a, ubq_seq)
    ubq_win30_id = max_sliding_window_id(seq_a, ubq_seq, 30)
    blk_global_id = max(needleman_wunsch_identity(seq_a, b) for b in BLACKLIST_CATCHERS.values())

    lc = len(seq_a)
    cys_count = seq_a.count("C") + seq_b.count("C")

    # PATCH 2: pre-MPNN raw backbone uses structural symTM < 0.45 ONLY; post-MPNN enforces ubq_win30_id < 0.35 + full FTO
    if pre_mpnn_raw_only:
        catcher_fto_ok = float(fto["catcher_max_sym_tm"]) < 0.45
    else:
        catcher_fto_ok = (
            bool(fto["catcher_fto_pass"])
            and ubq_global_id < 0.25
            and ubq_win30_id < 0.35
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
        and core_np_total >= min_core_np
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
        "max_holo_exposed_hyd_patch_A2": holo_hm["max_holo_exposed_hyd_patch_A2"],
        "apo_patch_tag_buried": holo_hm["apo_patch_tag_buried"],
        "holo_exposed_rim_w": holo_hm["holo_exposed_rim_w"],
        "holo_rim_unlock_inside_5p5": holo_hm["holo_rim_unlock_inside_5p5"],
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
        "catcher_fto_pass_twotier": bool(fto["catcher_fto_pass"]),
        "catcher_max_exact_run": int(fto["catcher_max_exact_run"]),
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


def run_surfmpnn_v2(
    ab_pdb: Path,
    full_pdb: Path,
    out_dir: Path,
    seed: int,
    orig_c_seq: str,
    num_batches: int = 4,
    batch_size: int = 4,
    temp: float = 0.10,
    apo_weight: float = 0.45,
) -> Dict[str, Any]:
    """PATCH 1: surfMPNN_v2 — freeze core (rASA_apo < 0.15) & d_tag <= 5.5 A EXCEPT holo-exposed hydrophobic rim."""
    out_dir.mkdir(parents=True, exist_ok=True)
    atoms = parse_structure_atoms(ab_pdb)
    c_at = [a for a in atoms if a["chain"] == "A" and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    t_at = [a for a in atoms if a["chain"] == "B" and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    c_rnums = sorted({int(a["resseq"]) for a in c_at})
    t_rnums = sorted({int(a["resseq"]) for a in t_at})
    t_pts = np.asarray([a["xyz"] for a in t_at], dtype=np.float64)

    iface = compute_bounded_interface_and_apo(c_at + t_at, "A", "B")
    holo_hm = compute_holo_exposed_hyd_metrics(c_at + t_at, "A", "B", iface=iface)
    rasa_apo = holo_hm["rasa_apo"]
    rasa_holo = holo_hm["rasa_holo"]
    dsasa_holo = holo_hm["dsasa_holo"]

    apo_pdb = out_dir / "apo_catcher_for_mpnn.pdb"
    write_apo_catcher_pdb(ab_pdb, apo_pdb)
    lp_apo = compute_apo_soluble_log_probs(apo_pdb, out_dir / "apo_soluble_score", seed=seed)

    res_aa: Dict[int, str] = {}
    res_pts: Dict[int, List[np.ndarray]] = defaultdict(list)
    for a in c_at:
        rn = int(a["resseq"])
        res_aa[rn] = THREE_TO_ONE[str(a["resname"])]
        res_pts[rn].append(np.asarray(a["xyz"], dtype=np.float64))

    fixed_pos: List[str] = [f"B{r}" for r in t_rnums]
    unlocked_c: List[int] = []
    unlocked_inside_5p5: List[int] = []
    frozen_inside_5p5: List[int] = []
    omit_per_res: Dict[str, str] = {}
    bias_per_res: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        pts = np.asarray(res_pts[rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        ra_a = rasa_apo.get(rn, 0.0)
        ra_h = rasa_holo.get(rn, 0.0)
        ds = dsasa_holo.get(rn, 0.0)
        aa1 = res_aa[rn]

        holo_exposed_hyd_rim = bool(
            (aa1 in "AVILMFWY") and ((ds < 15.0 and ra_h >= 0.20) or (aa1 in ("W", "F") and ra_h >= 0.15))
        )
        if (ra_a < 0.15) or (d_tag <= 5.5 and not holo_exposed_hyd_rim):
            fixed_pos.append(f"A{rn}")
            if d_tag <= 5.5:
                frozen_inside_5p5.append(rn)
            continue

        unlocked_c.append(rn)
        if d_tag <= 5.5:
            unlocked_inside_5p5.append(rn)

        # PATCH 1(a): omit += "WF" on unlocked rim positions (d_tag <= 6.0 & rASA_apo >= 0.10)
        omit_per_res[f"A{rn}"] = "CWF" if (d_tag <= 6.0 and ra_a >= 0.10) else "C"
        if ra_a >= 0.30 or holo_exposed_hyd_rim:
            b_base = {"D": 0.40, "E": 0.40, "K": -0.30, "R": -0.30, "W": -0.50, "F": -0.50, "N": -0.35}
        else:
            b_base = {"N": -0.35}
        bias_per_res[f"A{rn}"] = _merge_bias(b_base, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))

    omit_p = out_dir / "omit.json"
    bias_p = out_dir / "bias.json"
    omit_p.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_p.write_text(json.dumps(bias_per_res, indent=2) + "\n")

    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(ab_pdb),
        "--chains_to_design", "A",
        "--fixed_residues", " ".join(fixed_pos),
        "--omit_AA", "C",
        "--omit_AA_per_residue", str(omit_p),
        "--bias_AA_per_residue", str(bias_p),
        "--temperature", str(temp),
        "--batch_size", str(batch_size),
        "--number_of_batches", str(num_batches),
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(out_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    candidates: List[Dict[str, Any]] = []
    seen = set()
    for idx_p, p in enumerate(sorted((out_dir / "packed").glob("*.pdb")), 1):
        st_p = PDBParser(QUIET=True).get_structure("mp", str(p))[0]
        c_new = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["A"].get_residues() if r.id[0] == " ")
        t_new = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["B"].get_residues() if r.id[0] == " ")
        if "C" in c_new or "C" in t_new or re.search(r"N[^P][ST]", c_new):
            continue
        if (c_new, t_new) in seen:
            continue
        seen.add((c_new, t_new))

        # Verify zero frozen pocket/core mutations
        frozen_viol = [
            rn for rn in frozen_inside_5p5
            if c_new[rn - 1] != orig_c_seq[rn - 1]
        ]
        if frozen_viol:
            continue

        st_full = PDBParser(QUIET=True).get_structure("f", str(full_pdb))
        m_f = st_full[0]
        m_f.detach_child("A")
        m_f.add(st_p["A"].copy())
        m_f.detach_child("B")
        m_f.add(st_p["B"].copy())
        new_full = out_dir / f"full_{idx_p:02d}.pdb"
        io = PDBIO()
        io.set_structure(st_full)
        io.save(str(new_full))

        sc = score_split_complex_wave5(p, new_full, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
        _, pi_m = compute_charge_and_pi(c_new)
        candidates.append({
            "ab_pdb": str(p),
            "full_pdb": str(new_full),
            "file": str(p),
            "pI": round(pi_m, 2),
            "unlocked_inside_5p5_labels": [f"{res_aa[r]}{r}" for r in unlocked_inside_5p5],
            "unlocked_inside_5p5_resnums": unlocked_inside_5p5,
            "frozen_inside_5p5_resnums": frozen_inside_5p5,
            "frozen_pocket_mutations": len(frozen_viol),
            **sc,
        })

    return {
        "unlocked_inside_5p5": [f"{res_aa[r]}{r}" for r in unlocked_inside_5p5],
        "unlocked_inside_5p5_resnums": unlocked_inside_5p5,
        "frozen_inside_5p5_resnums": frozen_inside_5p5,
        "unlocked_total": len(unlocked_c),
        "candidates": candidates,
    }


def _compute_catalytic_counts(holo_l: List[Dict[str, Any]]) -> Tuple[int, int, float, float, float]:
    """PATCH 6: Unified strict AND (d_ka<=4.50, d_ak<=4.60, d_aa<=4.20) + near (d_ka<=4.50, min(d_ak,d_aa)<=4.60)."""
    n_strict = 0
    n_near = 0
    min_dka = 99.0
    min_dak = 99.0
    min_daa = 99.0
    for r in holo_l:
        d_ka = float(r.get("d_lys_asx_A", float("nan")))
        d_ak = float(r.get("d_glu_lys_A", float("nan")))
        d_aa = float(r.get("d_glu_asx_A", float("nan")))
        d_gmin = float(r.get("glu_reach_min_A", float("nan")))
        if math.isfinite(d_ka):
            min_dka = min(min_dka, d_ka)
        if math.isfinite(d_ak):
            min_dak = min(min_dak, d_ak)
        if math.isfinite(d_aa):
            min_daa = min(min_daa, d_aa)
        if math.isfinite(d_ka) and math.isfinite(d_ak) and math.isfinite(d_aa):
            if d_ka <= 4.50 and d_ak <= 4.60 and d_aa <= 4.20:
                n_strict += 1
        if math.isfinite(d_ka) and math.isfinite(d_gmin):
            if d_ka <= 4.50 and d_gmin <= 4.60:
                n_near += 1
    return n_strict, n_near, min_dka, min_dak, min_daa


def run_wave5_af3_funnel(
    designs: List[Dict[str, Any]],
    out_root: Path,
    arm_label: str,
    msa_root: Path = DEFAULT_MSA_CACHE,
    jax_cache_dir: Path = DEFAULT_JAX_CACHE,
    cal_json: Path = DEFAULT_CAL_JSON,
    gpu_device: int = 0,
    fallback_top_k: int = 4,
    max_stage2: int = 8,
    run_exit_cys: bool = True,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    """Wave-5 Gated 2-Stage AF3 Funnel + PATCH 6 Unified Catalytic & Exit/Cys Gate."""
    out_root.mkdir(parents=True, exist_ok=True)
    if not designs:
        return [], [], {}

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
        r["tag_d_nc_A"] = (
            round(_measure_tag_d_nc(Path(r["cif_path"]), "B"), 3)
            if (r["eval_mode"] == "holo" and Path(r["cif_path"]).exists())
            else float("nan")
        )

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
        holo_med_rmsd = statistics.median([float(r["catcher_ca_rmsd_A"]) for r in holo_l]) if holo_l else 99.0
        f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)

        best_apo = max(apo1_l, key=lambda r: float(r["ranking_score"])) if apo1_l else None
        best_holo = max(holo_l, key=lambda r: float(r["ranking_score"])) if holo_l else None
        if best_apo and math.isfinite(float(best_apo.get("rg_core_A", float("nan")))):
            apo1x_rg_ref[did] = float(best_apo["rg_core_A"])

        is_cat = str(d.get("chemistry", "NONE")) != "NONE"
        n_strict, n_near, _, _, _ = _compute_catalytic_counts(holo_l)
        cat_ok = (n_strict >= 1) if is_cat else True

        # PATCH 6: Stage-1 apo1x aligned at pTM >= 0.73, pLDDT >= 80.0
        s1_pass = bool(
            apo1_med_ptm >= 0.73
            and apo1_med_plddt >= 80.0
            and holo_max_ip >= 0.55
            and holo_med_rmsd <= 2.5
            and f2_max_ip < 0.20
            and cat_ok
        )

        if best_holo and apo1_l and Path(best_holo["cif_path"]).exists():
            apo_cifs = [Path(r["cif_path"]) for r in apo1_l if Path(r["cif_path"]).exists()]
            if apo_cifs:
                ab_path = Path(d.get("ab_pdb") or d.get("pdb_path") or d["file"])
                parsed = parse_design_pdb(ab_path)
                lys_pos, _, _, _ = _map_triad_positions(d, parsed)
                c_cat_1 = int(lys_pos[1]) if (lys_pos is not None and lys_pos[0] == "catcher") else 1
                try:
                    cleft_qc_map[did] = evaluate_apo_cleft_openness(Path(best_holo["cif_path"]), apo_cifs, c_cat_1)
                except Exception:
                    pass
                if best_apo and Path(best_apo["cif_path"]).exists():
                    try:
                        edge_qc_map[did] = check_outer_beta_edge_gatekeepers(
                            Path(best_apo["cif_path"]), Path(best_holo["cif_path"])
                        )
                    except Exception:
                        pass

        near_bonus = 0.25 if (is_cat and n_near >= 1) else 0.0
        strict_bonus = 0.50 if (is_cat and n_strict >= 1) else 0.0
        score_s1 = (
            holo_max_ip
            + 0.5 * apo1_med_ptm
            + 0.005 * apo1_med_plddt
            + strict_bonus
            + near_bonus
            - 0.5 * max(0.0, f2_max_ip - 0.15)
        )
        stage1_status.append((s1_pass, score_s1, d))

    stage1_status.sort(key=lambda x: (int(x[0]), x[1]), reverse=True)
    survivors = [x[2] for x in stage1_status if x[0]][:max_stage2]
    s1_pass_ids = {str(x[2]["design_id"]) for x in stage1_status if x[0]}
    if len(survivors) < min(fallback_top_k, max_stage2):
        seen_s = {str(d["design_id"]) for d in survivors}
        for _, _, d in stage1_status:
            did = str(d["design_id"])
            if did in seen_s:
                continue
            apo1_l = by_dm1.get((did, "apo1x"), [])
            holo_l = by_dm1.get((did, "holo"), [])
            f2_l = by_dm1.get((did, "free_2x"), [])
            apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
            holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
            f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)
            if apo1_med_ptm >= 0.72 and holo_max_ip >= 0.60 and f2_max_ip < 0.20:
                survivors.append(d)
                seen_s.add(did)
            if len(survivors) >= min(fallback_top_k, max_stage2):
                break

    (out_root / f"{arm_label}_stage1_survivors.json").write_text(json.dumps(survivors, indent=2) + "\n")
    print(
        f"[{arm_label} Stage 1] {len(s1_pass_ids)}/{len(designs)} passed Stage-1 gate; "
        f"advancing {len(survivors)} to Stage 2...",
        flush=True,
    )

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
        holo_max_iptm = max([float(r["iptm"]) for r in holo_l], default=0.0)
        holo_med_rmsd = statistics.median([float(r["catcher_ca_rmsd_A"]) for r in holo_l]) if holo_l else 99.0
        holo_med_dnc = statistics.median([float(r["tag_d_nc_A"]) for r in holo_l]) if holo_l else 99.0

        apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
        apo1_med_plddt = statistics.median([float(r["catcher_plddt"]) for r in apo1_l]) if apo1_l else 0.0
        apo_holo_rmsd = 99.0
        best_holo_cif = ""
        if apo1_l and holo_l:
            b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"]))
            b_holo = max(holo_l, key=lambda r: float(r["ranking_score"]))
            best_holo_cif = str(b_holo["cif_path"])
            if Path(b_apo["cif_path"]).exists() and Path(b_holo["cif_path"]).exists():
                ca_a = _extract_chain_ca(parse_mmcif_chains(Path(b_apo["cif_path"])), "A")
                ca_h = _extract_chain_ca(parse_mmcif_chains(Path(b_holo["cif_path"])), "A")
                apo_holo_rmsd = kabsch_ca_rmsd(ca_a, ca_h)

        f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)
        gfp_max_ip = max([float(r["ipsae_tag"]) for r in gfp_l], default=0.0)
        gfp_med_ip = statistics.median([float(r["ipsae_tag"]) for r in gfp_l]) if gfp_l else 0.0
        gfp_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in gfp_l], default=99.0)
        gfp_max_nt_bsa = max([float(r["nontag_bsa_1sided_A2"]) for r in gfp_l], default=999.0)
        gfp_min_clashes = min([int(r["heavy_clashes_lt2p2A"]) for r in gfp_l if int(r.get("heavy_clashes_lt2p2A", -1)) >= 0], default=99)

        apo2_max_ip = max([float(r["ipsae"]) for r in apo2_l], default=99.0)
        apo2_max_iptm = max([float(r["iptm"]) for r in apo2_l], default=99.0)

        halo_max_ip = max([float(r["ipsae_tag"]) for r in halo_l], default=0.0)
        halo_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in halo_l], default=99.0)

        bgfp_max_ip = max([float(r["ipsae"]) for r in bgfp_l], default=0.0)
        bhalo_max_ip = max([float(r["ipsae"]) for r in bhalo_l], default=0.0)
        scr_med_ip = statistics.median([float(r["ipsae"]) for r in scr_l]) if scr_l else float("nan")

        is_cat = str(d.get("chemistry", "NONE")) != "NONE"
        n_cat_strict, n_cat_near, holo_min_dka, holo_min_dak, holo_min_daa = _compute_catalytic_counts(holo_l)

        pretriad_15_pass = bool(
            holo_max_ip >= 0.55
            and holo_med_ip >= 0.45
            and holo_med_rmsd <= 2.0
            and holo_med_dnc <= 6.5
            and apo1_med_ptm >= 0.73
            and apo1_med_plddt >= 80.0
            and gfp_max_ip >= 0.45
            and gfp_max_nt <= 0.10
            and gfp_min_clashes == 0
            and apo2_max_ip <= 0.30
            and apo2_max_iptm <= 0.30
            and halo_max_ip >= 0.65
            and halo_max_nt <= 0.10
            and bgfp_max_ip <= 0.10
            and bhalo_max_ip <= 0.10
            and f2_max_ip < 0.20
        )

        # Spec L110 Track-0 promotion threshold
        track0_promote = bool(
            holo_max_ip >= 0.72
            and apo1_med_ptm >= 0.75
            and apo1_med_plddt >= 80.0
            and apo2_max_ip <= 0.30
            and apo2_max_iptm <= 0.25
            and gfp_max_ip >= 0.45
            and gfp_max_nt <= 0.10
            and gfp_min_clashes == 0
            and halo_max_ip >= 0.65
            and halo_max_nt <= 0.10
            and bgfp_max_ip <= 0.10
            and bhalo_max_ip <= 0.10
            and f2_max_ip < 0.20
        )

        max_theta = float(d.get("max_theta_exit_deg", 0.0))
        d_exit_tag = float(d.get("d_exit_tag_A", 0.0))
        if best_holo_cif and Path(best_holo_cif).exists():
            try:
                holo_atoms = parse_structure_atoms(Path(best_holo_cif))
                ex_h = compute_backside_exit_metrics_v5(holo_atoms, "A", "B")
                max_theta = float(ex_h["max_theta_exit_deg"])
                d_exit_tag = float(ex_h["d_exit_tag_A"])
            except Exception:
                pass
        track0_backside_pass = bool(track0_promote and max_theta >= 110.0 and d_exit_tag >= 18.0)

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
                    "af3_chimeric_loop_status": (
                        "PASS"
                        if (gfp_max_ip >= 0.45 and gfp_max_nt <= 0.10 and gfp_min_clashes == 0 and halo_max_ip >= 0.65 and halo_max_nt <= 0.10)
                        else "FAIL"
                    ),
                    "triad": triad_obj,
                })

        cq = cleft_qc_map.get(did, {})
        eq = edge_qc_map.get(did, {})
        design_rows.append({
            "design_id": did,
            "arm": arm_label,
            "track": d.get("track", arm_label),
            "variant": d.get("variant", d.get("subtrack", "")),
            "scaffold_id": d.get("scaffold_id", d.get("bb_id", "")),
            "chemistry": d.get("chemistry", "NONE"),
            "L_c": d.get("L_c", d.get("catcher_len", 0)),
            "tag_seq": d.get("tag_seq", ""),
            "best_holo_cif": best_holo_cif,
            "stage1_gate_pass": int(did in s1_pass_ids),
            "holo_max_ipsae": round(holo_max_ip, 4),
            "holo_med_ipsae": round(holo_med_ip, 4),
            "holo_max_iptm": round(holo_max_iptm, 4),
            "holo_med_ca_rmsd_A": round(holo_med_rmsd, 3),
            "holo_med_tag_d_nc_A": round(holo_med_dnc, 3),
            "n_cat_strict": n_cat_strict,
            "n_cat_near": n_cat_near,
            "holo_min_d_ka_A": round(holo_min_dka, 3),
            "holo_min_d_ak_A": round(holo_min_dak, 3),
            "holo_min_d_aa_A": round(holo_min_daa, 3),
            "apo1x_med_ptm": round(apo1_med_ptm, 4),
            "apo1x_med_plddt": round(apo1_med_plddt, 2),
            "apo_vs_holo_rmsd_A": round(apo_holo_rmsd, 3),
            "free2x_max_ipsae": round(f2_max_ip, 4),
            "loop_gfp_max_ipsae_tag": round(gfp_max_ip, 4),
            "loop_gfp_med_ipsae_tag": round(gfp_med_ip, 4),
            "loop_gfp_max_nontag": round(gfp_max_nt, 4),
            "loop_gfp_max_nontag_bsa": round(gfp_max_nt_bsa, 1),
            "loop_gfp_min_clashes": gfp_min_clashes,
            "apo2x_max_ipsae": round(apo2_max_ip, 4),
            "apo2x_max_iptm": round(apo2_max_iptm, 4),
            "loop_halo_max_ipsae_tag": round(halo_max_ip, 4),
            "loop_halo_max_nontag": round(halo_max_nt, 4),
            "bare_gfp_max_ipsae": round(bgfp_max_ip, 4),
            "bare_halo_max_ipsae": round(bhalo_max_ip, 4),
            "tag_scr_med_ipsae": round(scr_med_ip, 4) if math.isfinite(scr_med_ip) else float("nan"),
            "max_theta_exit_deg": round(max_theta, 2),
            "d_exit_tag_A": round(d_exit_tag, 2),
            "cleft_ok": int(bool(cq.get("cleft_ok", False))) if cq else -1,
            "uncapped_outer_beta_edges": int(eq.get("uncapped_outer_beta_edges", -1)) if eq else -1,
            "pretriad_15_pass": int(pretriad_15_pass),
            "track0_promote": int(track0_promote),
            "track0_backside_pass": int(track0_backside_pass),
            "universal_loop_pass": 0,
            "full_pass": int(pretriad_15_pass) if not is_cat else 0,
            "cloud_md_ready": 0,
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
            did = row["design_id"]
            ec = exit_cys_map.get(did, {})
            theta_ec = float(ec.get("theta_min_deg", row["max_theta_exit_deg"])) if ec else float(row["max_theta_exit_deg"])
            dmin_ec = float(ec.get("d_min_A", row["d_exit_tag_A"])) if ec else float(row["d_exit_tag_A"])
            cys_tier = str(ec.get("cys_top1_tier", "NONE")) if ec else "NONE"
            dye65_az = int(ec.get("cys_top1_metrics", {}).get("dye65_min_open_az", 0)) if ec else 0
            row["exit_tier"] = ec.get("exit_tier", "")
            row["theta_min_deg_ec"] = round(theta_ec, 2)
            row["d_min_A_ec"] = round(dmin_ec, 2)
            row["cys_top1_res"] = ec.get("cys_top1_res", "")
            row["cys_top1_tier"] = cys_tier
            row["dye65_min_open_az"] = dye65_az
            row["catalytic_pose_ok"] = int(bool(ec.get("catalytic_pose_ok", False))) if ec else 0

            # PATCH 6: Real AF3 chimeric loop_gfp + loop_halo + (theta>=110 & d>=18 OR GOLD_RK Cys>=10/12)
            loop_ok = bool(
                row["loop_gfp_max_ipsae_tag"] >= 0.45
                and row["loop_gfp_max_nontag"] <= 0.10
                and row["loop_gfp_min_clashes"] == 0
                and row["loop_halo_max_ipsae_tag"] >= 0.65
                and row["loop_halo_max_nontag"] <= 0.10
                and ((theta_ec >= 110.0 and dmin_ec >= 18.0) or (cys_tier == "GOLD_RK" and dye65_az >= 10))
            )
            row["universal_loop_pass"] = int(loop_ok)
            if row["chemistry"] != "NONE":
                full_ok = bool(
                    row["holo_max_ipsae"] >= 0.70
                    and row["holo_med_ca_rmsd_A"] <= 2.0
                    and row["apo1x_med_ptm"] >= 0.73
                    and row["apo1x_med_plddt"] >= 80.0
                    and row["apo2x_max_ipsae"] <= 0.30
                    and row["apo2x_max_iptm"] <= 0.30
                    and row["free2x_max_ipsae"] < 0.20
                    and row["bare_gfp_max_ipsae"] <= 0.10
                    and row["bare_halo_max_ipsae"] <= 0.10
                    and row["n_cat_strict"] >= 1
                    and loop_ok
                )
                row["full_pass"] = int(full_ok)
                row["cloud_md_ready"] = int(
                    full_ok
                    and row["holo_max_ipsae"] >= 0.75
                    and row["apo1x_med_ptm"] >= 0.75
                    and row["apo2x_max_ipsae"] <= 0.30
                    and row["apo2x_max_iptm"] <= 0.25
                )

    _write_tsv(out_root / f"summary_{arm_label}_design_level.tsv", design_rows)
    return all_af3_rows, design_rows, exit_cys_map
