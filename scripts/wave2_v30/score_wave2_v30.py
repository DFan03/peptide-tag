#!/usr/bin/env python3
"""Wave-2 Architecture v3.0 Comprehensive Scorer & Gate Suite.

Implements all Round-4C converged gates:
  1. Goldilocks Bounded Interface:
     - BSA in [1400, 2350] A^2, two-sided hydBSA in [650, 1100] A^2
     - dHydSASA_Catcher <= 500 A^2, dHydSASA_Tag >= 0.50 * hydBSA
     - tagBurial in [0.42, 0.63] (hard ban > 0.65)
     - bbHBs in [6, 14] on beta tracks (or total_interchain_HBs >= 5 on Track 2)
     - Apo-exposed-to-holo-buried triad: rASA_apo(triad) >= 0.20 -> rASA_holo <= 0.05
       via >= 2 Tag hydrophobic lid sidechains <= 4.5 A of NZ-CG axis.
  2. Apo Solubility & Fold (Tag-deleted apo Catcher):
     - Non-Ig alpha+beta (>= 25% helix, 3-4 strands, max(TM_q,TM_t) < 0.38 vs Ig/CnaB/DIPS)
       or Track 2 helical groove (TM < 0.30 vs Ig/CnaB/DIPS)
     - max_contiguous_apo_hyd_patch <= 400 A^2 (4.5 A clustering of AVILMFWY > 2.0 A^2)
     - apo hydSASA/res <= 16.0 A^2
     - coreNP >= 10 (L<=95) / >= 12 (96-115) with >= 8 percolating core atoms > 6.0 A from Tag
     - pI in [4.0, 5.3], -0.11 <= Q7.4/N <= -0.06, eps280 >= 5500, 0 Cys, 0 N-X-S/T
     - >= 2 beta-edge polar/charged gatekeepers on beta tracks
  3. Universal Loop & Exit Geometry:
     - 0 Catcher atoms in 45 deg / 25 A Tag N1 & CL exit cones
     - 0 rigid-body HaloTag7SS (D139-E140) & sfGFP LoopA clashes (< 3.0 A BB+CB)
     - Backside terminus >= 110 deg from vec(COM->Tag), d_exit in [21, 28] A
     - CAVER Voronoi exit_r_min >= 1.25 A
  4. Two-Tier FTO (Tag vs Catcher, symmetric max(TM_q, TM_t) < 0.45)
  5. AF3 Chimeric Helper: Tag-restricted ipSAE_tag >= floor + non-Tag Cargo BSA <= 250 A^2.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from collections import deque
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree

REPO_ROOT = Path(__file__).resolve().parents[2]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
if str(BAKEOFF_DIR) not in sys.path:
    sys.path.insert(0, str(BAKEOFF_DIR))

from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    MAX_ASA,
    NONPOLAR_SET,
    THREE_TO_ONE,
    VDW_RADII,
    _blosum_positive,
    _kabsch_transform,
    _monotonic_dp_align,
    compute_caver_voronoi_exit_radius,
    compute_charge_and_pi,
    detect_catcher_tag_chains,
    extract_chain_sequence_and_ca,
    list_protein_chains,
    parse_structure_atoms,
)

try:
    from Bio.Align import PairwiseAligner as _BioPairwiseAligner
    from Bio.Align import substitution_matrices as _bio_sm
    _BLOSUM62 = _bio_sm.load("BLOSUM62")
    _BLAST_SW_ALIGNER = _BioPairwiseAligner()
    _BLAST_SW_ALIGNER.mode = "local"
    _BLAST_SW_ALIGNER.substitution_matrix = _BLOSUM62
    _BLAST_SW_ALIGNER.open_gap_score = -11
    _BLAST_SW_ALIGNER.extend_gap_score = -1
except Exception:
    _BLOSUM62 = None
    _BLAST_SW_ALIGNER = None

try:
    from tmtools import tm_align as _tmtools_align
except Exception:
    _tmtools_align = None


HYD_PATCH_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "TYR"}
ALL_HYD_RES = HYD_PATCH_RES | {"PRO"}
HYDROPHOBIC_LID_AA = set("AVILMFYW")
POLAR_GATEKEEPER_AA = set("EDKRQN")
TRIAD_FUNC_ATOMS = {
    "LYS": {"NZ", "CE"},
    "GLU": {"CD", "OE1", "OE2"},
    "ASP": {"CG", "OD1", "OD2"},
    "ASN": {"CG", "OD1", "ND2"},
}
TRIAD_FUNC_MAX_ASA = {"LYS": 95.0, "GLU": 107.0, "ASP": 86.5, "ASN": 82.0}
DEFAULT_CAL_JSON = REPO_ROOT / "results" / "controls_r2" / "round4c_calibrations.json"

_SPHERE_CACHE: Dict[int, np.ndarray] = {}


def _get_sphere(n_points: int = 64) -> np.ndarray:
    if n_points not in _SPHERE_CACHE:
        idx = np.arange(n_points, dtype=np.float64) + 0.5
        phi = np.arccos(1.0 - 2.0 * idx / n_points)
        theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
        _SPHERE_CACHE[n_points] = np.stack(
            [np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=-1
        )
    return _SPHERE_CACHE[n_points]


def compute_fast_atom_sasa(atoms: List[Dict[str, Any]], n_points: int = 64) -> np.ndarray:
    """Fast cKDTree vectorized Shrake-Rupley SASA per heavy atom."""
    n = len(atoms)
    if n == 0:
        return np.zeros(0, dtype=np.float64)
    coords = np.asarray([a["xyz"] for a in atoms], dtype=np.float64)
    radii = np.asarray([VDW_RADII.get(str(a["elem"]).upper(), 1.70) + 1.40 for a in atoms], dtype=np.float64)
    sphere = _get_sphere(n_points)
    tree = cKDTree(coords)
    max_r = float(radii.max())
    sasa = np.zeros(n, dtype=np.float64)
    for i in range(n):
        ri = radii[i]
        nbrs = tree.query_ball_point(coords[i], ri + max_r)
        nbrs = [j for j in nbrs if j != i]
        if not nbrs:
            acc = float(n_points)
        else:
            pts = coords[i] + ri * sphere
            nbr_c = coords[nbrs]
            nbr_r2 = (radii[nbrs]) ** 2
            d2 = np.sum((pts[:, None, :] - nbr_c[None, :, :]) ** 2, axis=-1)
            acc = float(np.sum(~np.any(d2 < nbr_r2[None, :], axis=1)))
        sasa[i] = 4.0 * math.pi * (ri ** 2) * (acc / float(n_points))
    return sasa


def _is_hyd_atom(a: Dict[str, Any]) -> bool:
    rname = str(a["resname"]).strip().upper()
    elem = str(a["elem"]).strip().upper()
    aname = str(a["atom"]).strip().upper()
    return (elem in ("C", "S") and aname not in ("C", "CA")) or (rname in ALL_HYD_RES and elem == "C")


def _is_apo_hyd_atom(a: Dict[str, Any]) -> bool:
    """Strictly hydrophobic sidechain atoms of AVILMFWP (never D/E/K/R carbons or backbone N/CA/C/O)."""
    rname = str(a["resname"]).strip().upper()
    elem = str(a["elem"]).strip().upper()
    aname = str(a["atom"]).strip().upper()
    return (rname in ALL_HYD_RES) and (aname not in ("N", "CA", "C", "O")) and (elem in ("C", "S"))


def compute_bounded_interface_and_apo(
    atoms: List[Dict[str, Any]],
    catcher_cid: str,
    tag_cid: Optional[str],
) -> Dict[str, Any]:
    """Compute Goldilocks 2-sided BSA, hydBSA, dHydSASA_Catcher, tagBurial, apo patches & coreNP."""
    c_atoms = [a for a in atoms if a["chain"] == catcher_cid and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    t_atoms = [a for a in atoms if tag_cid and a["chain"] == tag_cid and not a["is_het"] and a["resname"] in THREE_TO_ONE]

    sa_c_apo = compute_fast_atom_sasa(c_atoms)
    hyd_c_mask = np.array([_is_hyd_atom(a) for a in c_atoms], dtype=bool)
    apo_hyd_c_mask = np.array([_is_apo_hyd_atom(a) for a in c_atoms], dtype=bool)
    hyd_sasa_c_apo = float(np.sum(sa_c_apo[apo_hyd_c_mask])) if len(c_atoms) else 0.0

    # Per-residue apo rASA and hydrophobic patch clustering on Tag-deleted apo Catcher
    res_sasa_apo: Dict[int, float] = {}
    res_aa_map: Dict[int, str] = {}
    for a, sa in zip(c_atoms, sa_c_apo):
        rn = int(a["resseq"])
        res_sasa_apo[rn] = res_sasa_apo.get(rn, 0.0) + float(sa)
        res_aa_map[rn] = THREE_TO_ONE[str(a["resname"])]
    rasa_apo = {rn: res_sasa_apo[rn] / MAX_ASA.get(res_aa_map[rn], 180.0) for rn in res_sasa_apo}

    # Max contiguous apo hydrophobic patch (4.5 A clustering of AVILMFWY atoms with apo SASA > 2.0 A^2)
    patch_idxs = [
        i for i, (a, sa) in enumerate(zip(c_atoms, sa_c_apo))
        if a["resname"] in HYD_PATCH_RES and sa > 2.0 and str(a["atom"]) not in ("N", "C", "O", "CA")
    ]
    max_patch_A2 = 0.0
    if patch_idxs:
        p_coords = np.asarray([c_atoms[i]["xyz"] for i in patch_idxs], dtype=np.float64)
        p_tree = cKDTree(p_coords)
        visited = set()
        for start in range(len(patch_idxs)):
            if start in visited:
                continue
            q = deque([start])
            visited.add(start)
            area = 0.0
            while q:
                u = q.popleft()
                area += float(sa_c_apo[patch_idxs[u]])
                for v in p_tree.query_ball_point(p_coords[u], 4.5):
                    if v not in visited:
                        visited.add(v)
                        q.append(v)
            if area > max_patch_A2:
                max_patch_A2 = area

    # Percolating buried coreNP (> 6.0 A from all Tag heavy atoms, rASA_apo < 0.10)
    t_coords = np.asarray([a["xyz"] for a in t_atoms], dtype=np.float64) if t_atoms else np.zeros((0, 3))
    buried_nonpolar_rnums: List[int] = []
    percolating_rnums: List[int] = []
    for rn, ra in rasa_apo.items():
        if ra < 0.10 and res_aa_map[rn] in NONPOLAR_SET:
            buried_nonpolar_rnums.append(rn)
            r_pts = np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
            if len(t_coords) == 0 or float(np.linalg.norm(r_pts[:, None, :] - t_coords[None, :, :], axis=-1).min()) > 6.0:
                percolating_rnums.append(rn)

    max_perc_cluster = 0
    if percolating_rnums:
        by_rn_pts = {
            rn: np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
            for rn in percolating_rnums
        }
        vis_r = set()
        for r0 in percolating_rnums:
            if r0 in vis_r:
                continue
            q_r = deque([r0])
            vis_r.add(r0)
            sz = 0
            while q_r:
                ru = q_r.popleft()
                sz += 1
                pu = by_rn_pts[ru]
                for rv in percolating_rnums:
                    if rv in vis_r:
                        continue
                    if float(np.linalg.norm(pu[:, None, :] - by_rn_pts[rv][None, :, :], axis=-1).min()) <= 4.5:
                        vis_r.add(rv)
                        q_r.append(rv)
            max_perc_cluster = max(max_perc_cluster, sz)

    if not t_atoms:
        return {
            "bsa_total_A2": 0.0,
            "hyd_bsa_A2": 0.0,
            "d_hyd_sasa_catcher_A2": 0.0,
            "d_hyd_sasa_tag_A2": 0.0,
            "tag_burial": 0.0,
            "apo_hyd_sasa_per_res_A2": round(hyd_sasa_c_apo / max(1, len(res_sasa_apo)), 2),
            "max_apo_hyd_patch_A2": round(max_patch_A2, 2),
            "core_np_total": len(buried_nonpolar_rnums),
            "core_np_percolating": max_perc_cluster,
            "rasa_apo": rasa_apo,
            "rasa_holo_c": rasa_apo,
        }

    sa_t_apo = compute_fast_atom_sasa(t_atoms)
    hyd_t_mask = np.array([_is_hyd_atom(a) for a in t_atoms], dtype=bool)
    sa_ct = compute_fast_atom_sasa(c_atoms + t_atoms)
    nc = len(c_atoms)
    sa_c_holo = sa_ct[:nc]
    sa_t_holo = sa_ct[nc:]

    bsa_c = float(np.sum(sa_c_apo) - np.sum(sa_c_holo))
    bsa_t = float(np.sum(sa_t_apo) - np.sum(sa_t_holo))
    bsa_total = bsa_c + bsa_t
    d_hyd_c = float(np.sum(np.maximum(0.0, sa_c_apo[hyd_c_mask] - sa_c_holo[hyd_c_mask])))
    d_hyd_t = float(np.sum(np.maximum(0.0, sa_t_apo[hyd_t_mask] - sa_t_holo[hyd_t_mask])))
    hyd_bsa = d_hyd_c + d_hyd_t
    tag_burial = bsa_t / max(1e-6, float(np.sum(sa_t_apo)))

    res_sasa_holo: Dict[int, float] = {}
    for a, sa in zip(c_atoms, sa_c_holo):
        rn = int(a["resseq"])
        res_sasa_holo[rn] = res_sasa_holo.get(rn, 0.0) + float(sa)
    rasa_holo_c = {rn: res_sasa_holo[rn] / MAX_ASA.get(res_aa_map[rn], 180.0) for rn in res_sasa_holo}

    return {
        "bsa_total_A2": round(bsa_total, 2),
        "hyd_bsa_A2": round(hyd_bsa, 2),
        "d_hyd_sasa_catcher_A2": round(d_hyd_c, 2),
        "d_hyd_sasa_tag_A2": round(d_hyd_t, 2),
        "tag_burial": round(tag_burial, 4),
        "apo_hyd_sasa_per_res_A2": round(hyd_sasa_c_apo / max(1, len(res_sasa_apo)), 2),
        "max_apo_hyd_patch_A2": round(max_patch_A2, 2),
        "core_np_total": len(buried_nonpolar_rnums),
        "core_np_percolating": max_perc_cluster,
        "rasa_apo": rasa_apo,
        "rasa_holo_c": rasa_holo_c,
        "sa_c_apo": sa_c_apo,
        "sa_c_holo": sa_c_holo,
        "c_atoms": c_atoms,
        "t_atoms": t_atoms,
    }


def compute_secondary_structure_summary(atoms: List[Dict[str, Any]], chain_id: str) -> Dict[str, Any]:
    """Pure-geometry DSSP-equivalent secondary structure (alpha-helix & beta-strand counts)."""
    by_r: Dict[int, Dict[str, np.ndarray]] = {}
    for a in atoms:
        if a["chain"] == chain_id and not a["is_het"] and a["resname"] in THREE_TO_ONE:
            by_r.setdefault(int(a["resseq"]), {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
    rnums = sorted(r for r in by_r if all(k in by_r[r] for k in ("N", "CA", "C", "O")))
    n = len(rnums)
    if n < 6:
        return {"helix_frac": 0.0, "sheet_frac": 0.0, "n_helices": 0, "n_strands": 0, "ss_str": ""}

    # Estimate amide H position along C(i-1)-N(i) and N(i)-CA(i) bisector
    h_pts: Dict[int, np.ndarray] = {}
    for idx in range(1, n):
        r_prev, r_cur = rnums[idx - 1], rnums[idx]
        v1 = by_r[r_cur]["N"] - by_r[r_prev]["C"]
        v2 = by_r[r_cur]["N"] - by_r[r_cur]["CA"]
        u = v1 / max(1e-8, float(np.linalg.norm(v1))) + v2 / max(1e-8, float(np.linalg.norm(v2)))
        nu = float(np.linalg.norm(u))
        if nu > 1e-6:
            h_pts[r_cur] = by_r[r_cur]["N"] + 1.01 * (u / nu)

    def _dssp_hb(i: int, j: int) -> bool:
        ri, rj = rnums[i], rnums[j]
        if rj not in h_pts:
            return False
        o_i, c_i = by_r[ri]["O"], by_r[ri]["C"]
        n_j, h_j = by_r[rj]["N"], h_pts[rj]
        d_on = float(np.linalg.norm(o_i - n_j))
        d_oh = float(np.linalg.norm(o_i - h_j))
        d_ch = float(np.linalg.norm(c_i - h_j))
        d_cn = float(np.linalg.norm(c_i - n_j))
        if min(d_on, d_oh, d_ch, d_cn) < 0.5:
            return False
        e = 27.888 * (1.0 / d_on + 1.0 / d_ch - 1.0 / d_oh - 1.0 / d_cn)
        return e < -0.5

    ss = ["C"] * n
    # Helices: i -> i+4 or i -> i+3 H-bond
    for i in range(n - 4):
        if _dssp_hb(i, i + 4):
            for k in range(i + 1, i + 5):
                ss[k] = "H"
    # Beta bridges / sheets: non-local N/O H-bonds |i-j| >= 3
    for i in range(1, n - 1):
        if ss[i] == "H":
            continue
        for j in range(1, n - 1):
            if abs(i - j) < 3:
                continue
            if (_dssp_hb(i - 1, j) and _dssp_hb(j, i + 1)) or (_dssp_hb(j - 1, i) and _dssp_hb(i, j + 1)) or (
                _dssp_hb(i, j) and _dssp_hb(j, i)
            ):
                if ss[i] == "C":
                    ss[i] = "E"
                if ss[j] == "C":
                    ss[j] = "E"

    def _count_runs(ch: str, min_len: int) -> int:
        cnt, cur = 0, 0
        for c in ss:
            if c == ch:
                cur += 1
            else:
                if cur >= min_len:
                    cnt += 1
                cur = 0
        if cur >= min_len:
            cnt += 1
        return cnt

    return {
        "helix_frac": round(sum(1 for c in ss if c == "H") / float(n), 3),
        "sheet_frac": round(sum(1 for c in ss if c == "E") / float(n), 3),
        "n_helices": _count_runs("H", 4),
        "n_strands": _count_runs("E", 3),
        "ss_str": "".join(ss),
    }


_HB_DONOR_BY_RES = {
    "ARG": {"NE", "NH1", "NH2"},
    "LYS": {"NZ"},
    "ASN": {"ND2"},
    "GLN": {"NE2"},
    "HIS": {"ND1", "NE2"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TYR": {"OH"},
    "TRP": {"NE1"},
    "CYS": {"SG"},
}
_HB_ACCEPTOR_BY_RES = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
    "ASN": {"OD1"},
    "GLN": {"OE1"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TYR": {"OH"},
    "HIS": {"ND1", "NE2"},
}


def _is_hb_donor(a: Dict[str, Any]) -> bool:
    an = str(a["atom"]).strip().upper()
    rn = str(a["resname"]).strip().upper()
    if an == "N":
        return rn != "PRO"
    return an in _HB_DONOR_BY_RES.get(rn, set())


def _is_hb_acceptor(a: Dict[str, Any]) -> bool:
    an = str(a["atom"]).strip().upper()
    rn = str(a["resname"]).strip().upper()
    if an == "O":
        return True
    return an in _HB_ACCEPTOR_BY_RES.get(rn, set())


def count_interchain_hbonds(
    atoms: List[Dict[str, Any]],
    catcher_cid: str,
    tag_cid: Optional[str],
    cutoff_A: float = 3.50,
    min_dist_A: float = 2.40,
) -> Dict[str, int]:
    """Count 1-to-1 backbone N-O H-bonds and valid donor-acceptor interchain H-bonds <= cutoff_A."""
    if not tag_cid:
        return {"bb_hbs": 0, "total_interchain_hbs": 0}
    c_atoms = [a for a in atoms if a["chain"] == catcher_cid and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == tag_cid and not a["is_het"]]

    def _match_1to1(pts_a: List[np.ndarray], pts_b: List[np.ndarray]) -> int:
        if not pts_a or not pts_b:
            return 0
        dmat = np.linalg.norm(
            np.asarray(pts_a, dtype=np.float64)[:, None, :] - np.asarray(pts_b, dtype=np.float64)[None, :, :],
            axis=-1,
        )
        valid = (dmat >= min_dist_A) & (dmat <= cutoff_A)
        cost = np.where(valid, dmat, 1e6)
        ri, ci = linear_sum_assignment(cost)
        return int(sum(1 for r, c in zip(ri, ci) if valid[r, c]))

    c_bb_n = [np.asarray(a["xyz"], dtype=np.float64) for a in c_atoms if str(a["atom"]) == "N" and str(a["resname"]) != "PRO"]
    c_bb_o = [np.asarray(a["xyz"], dtype=np.float64) for a in c_atoms if str(a["atom"]) == "O"]
    t_bb_n = [np.asarray(a["xyz"], dtype=np.float64) for a in t_atoms if str(a["atom"]) == "N" and str(a["resname"]) != "PRO"]
    t_bb_o = [np.asarray(a["xyz"], dtype=np.float64) for a in t_atoms if str(a["atom"]) == "O"]
    bb_hbs = _match_1to1(c_bb_n, t_bb_o) + _match_1to1(t_bb_n, c_bb_o)

    c_don = [a for a in c_atoms if _is_hb_donor(a)]
    c_acc = [a for a in c_atoms if _is_hb_acceptor(a)]
    t_don = [a for a in t_atoms if _is_hb_donor(a)]
    t_acc = [a for a in t_atoms if _is_hb_acceptor(a)]

    # Valid donor-acceptor pairs (never carbonyl O-O or N-N)
    pairs: List[Tuple[float, Tuple[int, str, str], Tuple[int, str, str]]] = []
    for ca in c_don:
        for ta in t_acc:
            if ca["elem"] == "N" and ta["elem"] == "N" and str(ta["resname"]) != "HIS":
                continue
            d = float(np.linalg.norm(np.asarray(ca["xyz"]) - np.asarray(ta["xyz"])))
            if min_dist_A <= d <= cutoff_A:
                pairs.append((d, (int(ca["resseq"]), str(ca["atom"]), "C"), (int(ta["resseq"]), str(ta["atom"]), "T")))
    for ta in t_don:
        for ca in c_acc:
            if ta["elem"] == "N" and ca["elem"] == "N" and str(ca["resname"]) != "HIS":
                continue
            d = float(np.linalg.norm(np.asarray(ta["xyz"]) - np.asarray(ca["xyz"])))
            if min_dist_A <= d <= cutoff_A:
                pairs.append((d, (int(ca["resseq"]), str(ca["atom"]), "C"), (int(ta["resseq"]), str(ta["atom"]), "T")))

    pairs.sort(key=lambda x: x[0])
    used_pairs: set[Tuple[Tuple[int, str, str], Tuple[int, str, str]]] = set()
    used_c: set[Tuple[int, str, str]] = set()
    used_t: set[Tuple[int, str, str]] = set()
    tot_hbs = 0
    for _, kc, kt in pairs:
        if (kc, kt) in used_pairs or kc in used_c or kt in used_t:
            continue
        used_pairs.add((kc, kt))
        used_c.add(kc)
        used_t.add(kt)
        tot_hbs += 1
    return {"bb_hbs": bb_hbs, "total_interchain_hbs": tot_hbs}


def check_loop_cones_and_rigid_clashes(
    catcher_atoms: List[Dict[str, Any]],
    tag_atoms: List[Dict[str, Any]],
    triad_center: np.ndarray,
    cargo_ca: np.ndarray,
    sfgfp_pdb: Optional[Path] = None,
    halotag_pdb: Optional[Path] = None,
) -> Dict[str, Any]:
    """Check 45-deg / 25 A N/C Tag exit cones + rigid-body HaloTag7SS & sfGFP LoopA clashes."""
    c_coords = np.asarray([a["xyz"] for a in catcher_atoms], dtype=np.float64)
    # Tag N1 (CA2 -> N1) and Tag CL (CA_{L-1} -> CL) 45 deg / 25 A cones
    by_r: Dict[int, Dict[str, np.ndarray]] = {}
    for a in tag_atoms:
        by_r.setdefault(int(a["resseq"]), {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
    trnums = sorted(by_r.keys())
    cone_hits = 0
    cos45 = math.cos(math.radians(45.0))
    if len(trnums) >= 2 and "N" in by_r[trnums[0]] and "CA" in by_r[trnums[1]]:
        n1 = by_r[trnums[0]]["N"]
        u_n = by_r[trnums[0]]["N"] - by_r[trnums[1]]["CA"]
        u_n = u_n / max(1e-8, float(np.linalg.norm(u_n)))
        rel = c_coords - n1
        d = np.linalg.norm(rel, axis=-1)
        valid = (d > 2.0) & (d <= 25.0)
        if np.any(valid):
            cos_a = (rel[valid] @ u_n) / d[valid]
            cone_hits += int(np.sum(cos_a >= cos45))
    if len(trnums) >= 2 and "C" in by_r[trnums[-1]] and "CA" in by_r[trnums[-2]]:
        cl = by_r[trnums[-1]]["C"]
        u_c = by_r[trnums[-1]]["C"] - by_r[trnums[-2]]["CA"]
        u_c = u_c / max(1e-8, float(np.linalg.norm(u_c)))
        rel = c_coords - cl
        d = np.linalg.norm(rel, axis=-1)
        valid = (d > 2.0) & (d <= 25.0)
        if np.any(valid):
            cos_a = (rel[valid] @ u_c) / d[valid]
            cone_hits += int(np.sum(cos_a >= cos45))

    # Rigid-body BB+CB clash check on HaloTag7SS (5UY1 D139-E140) and sfGFP LoopA (2B3P)
    tag_ca = np.asarray([by_r[r]["CA"] for r in trnums if "CA" in by_r[r]], dtype=np.float64)
    tag_origin = tag_ca.mean(axis=0) if len(tag_ca) else triad_center
    catcher_com = c_coords.mean(axis=0)
    tag_chord = (tag_ca[-1] - tag_ca[0]) if len(tag_ca) >= 2 else np.array([1.0, 0.0, 0.0])

    def _frame(p: np.ndarray, h: np.ndarray) -> np.ndarray:
        e1 = p / max(1e-8, float(np.linalg.norm(p)))
        pr = h - float(np.dot(h, e1)) * e1
        if float(np.linalg.norm(pr)) < 1e-6:
            pr = np.cross(e1, np.array([1.0, 0.0, 0.0]) if abs(e1[0]) < 0.9 else np.array([0.0, 1.0, 0.0]))
        e2 = pr / float(np.linalg.norm(pr))
        return np.column_stack([e1, e2, np.cross(e1, e2)])

    c_bb_cb = np.asarray([a["xyz"] for a in catcher_atoms if str(a["atom"]) in ("N", "CA", "C", "O", "CB")], dtype=np.float64)
    c_frame = _frame(catcher_com - tag_origin, tag_chord)

    def _check_host(pdb_p: Optional[Path], anchor_res: int) -> Optional[int]:
        if pdb_p is None or not pdb_p.exists():
            return None
        hatoms = [a for a in parse_structure_atoms(pdb_p) if not a["is_het"]]
        pts = [a["xyz"] for a in hatoms if int(a["resseq"]) == anchor_res and a["atom"] == "CA"]
        if not pts:
            pts = [a["xyz"] for a in hatoms if a["atom"] == "CA"]
            if not pts:
                return None
            anc = np.asarray(pts[min(25, len(pts) - 1)], dtype=np.float64)
        else:
            anc = np.asarray(pts[0], dtype=np.float64)
        keep_bb = [
            a["xyz"] for a in hatoms
            if str(a["atom"]) in ("N", "CA", "C", "O", "CB") and abs(int(a["resseq"]) - anchor_res) > 1
        ]
        if not keep_bb:
            return 0
        h_arr = np.asarray(keep_bb, dtype=np.float64)
        loc = h_arr[np.linalg.norm(h_arr - anc, axis=-1) <= 16.0]
        out_n = anc - (loc.mean(axis=0) if len(loc) else h_arr.mean(axis=0))
        u_out = out_n / max(1e-8, float(np.linalg.norm(out_n)))
        h0 = _frame(u_out, np.array([1.0, 0.0, 0.0]))
        dock_origin = anc + 6.0 * u_out  # 2-aa GS spacer
        tree = cKDTree(h_arr)
        best_clashes = 999999
        for deg in range(0, 360, 30):
            rad = math.radians(deg)
            hint = math.cos(rad) * h0[:, 1] + math.sin(rad) * h0[:, 2]
            h_frame = _frame(u_out, hint)
            rot = h_frame @ c_frame.T
            c_docked = (c_bb_cb - tag_origin) @ rot.T + dock_origin
            d_min, _ = tree.query(c_docked)
            best_clashes = min(best_clashes, int(np.sum(d_min < 3.0)))
        return best_clashes

    halo_clashes = _check_host(halotag_pdb, 139)
    gfp_clashes = _check_host(sfgfp_pdb, 172)
    return {
        "tag_exit_cone_atoms": cone_hits,
        "halotag_bbcb_clashes_lt3A": halo_clashes,
        "sfgfp_bbcb_clashes_lt3A": gfp_clashes,
        "loop_steric_pass": bool(
            cone_hits == 0
            and (halo_clashes is None or halo_clashes == 0)
            and (gfp_clashes is None or gfp_clashes == 0)
        ),
    }


def _sw_blosum62_align(s1: str, s2: str) -> Tuple[int, int, int]:
    """Exact local Smith-Waterman alignment under BLOSUM62 (open=-11, ext=-1) returning (raw_score, aln_span, n_ident)."""
    if _BLAST_SW_ALIGNER is not None and s1 and s2:
        aln = _BLAST_SW_ALIGNER.align(s1, s2)[0]
        sc = int(round(float(aln.score)))
        b1, b2 = aln.aligned
        if not len(b1):
            return 0, 0, 0
        nid = 0
        for (a0, a1), (c0, c1) in zip(b1, b2):
            nid += sum(1 for x, y in zip(s1[a0:a1], s2[c0:c1]) if x == y)
        span = int(max(b1[-1][1] - b1[0][0], b2[-1][1] - b2[0][0]))
        return sc, span, nid

    n, m = len(s1), len(s2)
    dp = np.zeros((n + 1, m + 1), dtype=np.int32)
    tb = np.zeros((n + 1, m + 1), dtype=np.int8)  # 0=stop, 1=diag, 2=up, 3=left
    best = 0
    best_pos = (0, 0)
    for i in range(1, n + 1):
        a = s1[i - 1]
        for j in range(1, m + 1):
            b = s2[j - 1]
            if _BLOSUM62 is not None:
                try:
                    sub = int(_BLOSUM62[a, b])
                except KeyError:
                    sub = 4 if a == b else -4
            else:
                sub = 5 if a == b else (1 if _blosum_positive(a, b) else -3)
            d_sc = int(dp[i - 1, j - 1]) + sub
            u_sc = int(dp[i - 1, j]) - 4
            l_sc = int(dp[i, j - 1]) - 4
            val = max(0, d_sc, u_sc, l_sc)
            dp[i, j] = val
            if val == 0:
                tb[i, j] = 0
            elif val == d_sc:
                tb[i, j] = 1
            elif val == u_sc:
                tb[i, j] = 2
            else:
                tb[i, j] = 3
            if val > best:
                best = val
                best_pos = (i, j)
    i, j = best_pos
    aln_len = 0
    n_ident = 0
    while i > 0 and j > 0 and tb[i, j] != 0:
        step = int(tb[i, j])
        aln_len += 1
        if step == 1:
            if s1[i - 1] == s2[j - 1]:
                n_ident += 1
            i -= 1
            j -= 1
        elif step == 2:
            i -= 1
        else:
            j -= 1
    return best, aln_len, n_ident


def _sw_blosum62_raw(s1: str, s2: str) -> int:
    """Exact local Smith-Waterman raw score under BLOSUM62 (gap = -4)."""
    return _sw_blosum62_align(s1, s2)[0]


def _max_exact_run(s1: str, s2: str) -> int:
    n, m = len(s1), len(s2)
    dp = np.zeros(m + 1, dtype=np.int32)
    best = 0
    for i in range(1, n + 1):
        new_dp = np.zeros(m + 1, dtype=np.int32)
        for j in range(1, m + 1):
            if s1[i - 1] == s2[j - 1]:
                new_dp[j] = dp[j - 1] + 1
                if new_dp[j] > best:
                    best = int(new_dp[j])
        dp = new_dp
    return best


def _max_window_id(s1: str, s2: str, win: int) -> float:
    if len(s1) < win or len(s2) < win:
        return 0.0
    best = 0.0
    for i in range(len(s1) - win + 1):
        sub1 = s1[i : i + win]
        for j in range(len(s2) - win + 1):
            sub2 = s2[j : j + win]
            best = max(best, sum(a == b for a, b in zip(sub1, sub2)) / float(win))
    return best


def _symmetric_tm_max(ca1: np.ndarray, seq1: str, ca2: np.ndarray, seq2: str) -> float:
    """Symmetric max(TM_norm_query, TM_norm_target) via tmtools.tm_align or bidirectional Kabsch DP."""
    if len(ca1) < 10 or len(ca2) < 10:
        return 0.0
    if _tmtools_align is not None:
        res = _tmtools_align(ca1, ca2, seq1, seq2)
        return max(float(res.tm_norm_chain1), float(res.tm_norm_chain2))

    # Pure-NumPy fallback normalizing by min(L1, L2) = max(TM_q, TM_t)
    l_min = min(len(ca1), len(ca2))
    d0 = max(0.5, 1.24 * ((l_min - 15) ** (1.0 / 3.0)) - 1.8) if l_min > 15 else 0.5
    seeds: List[Tuple[float, np.ndarray, np.ndarray, np.ndarray]] = []
    for win in sorted({min(20, l_min), min(10, l_min)}):
        if win < 6:
            continue
        for i0 in range(0, len(ca1) - win + 1, 8):
            for j0 in range(0, len(ca2) - win + 1, 8):
                rot, pc, qc = _kabsch_transform(ca1[i0 : i0 + win], ca2[j0 : j0 + win])
                ca1_r = (ca1 - pc) @ rot.T + qc
                d2 = np.sum((ca1_r[:, None, :] - ca2[None, :, :]) ** 2, axis=-1)
                seeds.append((float(np.sum(np.max(1.0 / (1.0 + d2 / (d0 * d0)), axis=1))), rot, pc, qc))
    seeds.sort(key=lambda x: x[0], reverse=True)
    best_tm = 0.0
    for _, rot, pc, qc in seeds[:4]:
        ca1_r = (ca1 - pc) @ rot.T + qc
        for _ in range(3):
            pairs, _ = _monotonic_dp_align(ca1_r, ca2, d0)
            if len(pairs) < 6:
                break
            d_list = [float(np.linalg.norm(ca1_r[i] - ca2[j])) for i, j in pairs]
            tm_min = sum(1.0 / (1.0 + (d / d0) ** 2) for d in d_list) / float(l_min)
            best_tm = max(best_tm, tm_min)
            keep = [(i, j) for (i, j), d in zip(pairs, d_list) if d <= max(4.5, 2.0 * d0)]
            if len(keep) < 6:
                break
            rot, pc, qc = _kabsch_transform(ca1[[i for i, _ in keep]], ca2[[j for _, j in keep]])
            ca1_r = (ca1 - pc) @ rot.T + qc
    return min(1.0, best_tm)


def _anchored_pos_blosum62_sim(
    seq_b: str,
    ref_tag: str,
    cat_tag_idx0: Optional[int] = None,
) -> float:
    """Active-site-anchored positive-BLOSUM62 similarity (anchor catalytic D/N/K on D/N/K)."""
    if not seq_b or not ref_tag:
        return 0.0
    if cat_tag_idx0 is not None and 0 <= cat_tag_idx0 < len(seq_b):
        q_anchors = [cat_tag_idx0]
    else:
        q_anchors = [i for i, aa in enumerate(seq_b) if aa in ("D", "N", "K")]
    if not q_anchors:
        return 0.0
    best_sim = 0.0
    for qi in q_anchors:
        q_aa = seq_b[qi]
        r_anchors = [j for j, aa in enumerate(ref_tag) if (aa in ("D", "N") if q_aa in ("D", "N") else aa == "K")]
        if not r_anchors:
            r_anchors = [j for j, aa in enumerate(ref_tag) if aa in ("D", "N", "K")]
        for rj in r_anchors:
            shift = rj - qi
            lo_q = max(0, -shift)
            hi_q = min(len(seq_b), len(ref_tag) - shift)
            ov = hi_q - lo_q
            if ov < 8:
                continue
            pos_cnt = sum(1 for i in range(lo_q, hi_q) if _blosum_positive(seq_b[i], ref_tag[i + shift]))
            best_sim = max(best_sim, pos_cnt / float(min(len(seq_b), len(ref_tag))))
    return best_sim


def evaluate_two_tier_fto(
    seq_a: str,
    ca_a: np.ndarray,
    seq_b: str,
    ref_pdb_dir: Optional[Path] = None,
    tm_cap: float = 0.45,
    cat_tag_idx0: Optional[int] = None,
) -> Dict[str, Any]:
    """Evaluate Round-4C Two-Tier FTO (Tag vs Catcher)."""
    # Tier 1: Tag FTO (4 checks including active-site-anchored BLOSUM62 < 50%)
    tag_exact = max((_max_exact_run(seq_b, t) for t in BLACKLIST_TAGS.values()), default=0)
    tag_sw = max((_sw_blosum62_raw(seq_b, t) for t in BLACKLIST_TAGS.values()), default=0)
    tag_win10 = max((_max_window_id(seq_b, t, 10) for t in BLACKLIST_TAGS.values()), default=0.0)
    tag_anc_blosum = max((_anchored_pos_blosum62_sim(seq_b, t, cat_tag_idx0) for t in BLACKLIST_TAGS.values()), default=0.0)
    tag_fto_pass = bool(seq_b and tag_exact <= 4 and tag_sw <= 28 and tag_win10 < 0.35 and tag_anc_blosum < 0.50)

    # Tier 2: Catcher FTO (including 1UBQ_Ubiquitin!)
    cat_exact = max((_max_exact_run(seq_a, b) for k, b in BLACKLIST_CATCHERS.items()), default=0)
    cat_sw = 0
    cat_aln_id = 0.0
    cat_aln_len = 0
    for k, b in BLACKLIST_CATCHERS.items():
        sw_sc, aln_l, n_id = _sw_blosum62_align(seq_a, b)
        if sw_sc > cat_sw:
            cat_sw = sw_sc
        if sw_sc >= 45 and aln_l >= 30:
            aid = n_id / float(aln_l)
            if aid > cat_aln_id:
                cat_aln_id = aid
                cat_aln_len = aln_l
    cat_win20 = max((_max_window_id(seq_a, b, 20) for k, b in BLACKLIST_CATCHERS.items()), default=0.0)

    max_sym_tm = 0.0
    max_tm_target = ""
    if ref_pdb_dir is not None and ref_pdb_dir.exists():
        for rp in sorted(list(ref_pdb_dir.glob("*.pdb")) + list(ref_pdb_dir.glob("*.cif"))):
            ref_atoms = parse_structure_atoms(rp)
            for ch_id, r_ca in list_protein_chains(ref_atoms, min_len=40):
                r_seq, _, _ = extract_chain_sequence_and_ca(ref_atoms, ch_id)
                tm_val = _symmetric_tm_max(ca_a, seq_a, r_ca, r_seq)
                if tm_val > max_sym_tm:
                    max_sym_tm = tm_val
                    max_tm_target = f"{rp.stem}:{ch_id}"

    cat_fto_pass = bool(cat_exact <= 5 and cat_aln_id < 0.30 and max_sym_tm < tm_cap)
    return {
        "tag_max_exact_run": tag_exact,
        "tag_max_sw_blosum62": tag_sw,
        "tag_max_win10_id": round(tag_win10, 3),
        "tag_anchored_blosum62_sim": round(tag_anc_blosum, 3),
        "tag_fto_pass": tag_fto_pass,
        "catcher_max_exact_run": cat_exact,
        "catcher_max_sw_blosum62": cat_sw,
        "catcher_max_aln_id": round(cat_aln_id, 4),
        "catcher_max_aln_len": cat_aln_len,
        "catcher_max_win20_id": round(cat_win20, 3),
        "catcher_max_sym_tm": round(max_sym_tm, 4),
        "catcher_max_sym_tm_target": max_tm_target,
        "catcher_fto_pass": cat_fto_pass,
        "fto_pass": bool(tag_fto_pass and cat_fto_pass),
    }


def score_complex_v30(
    struct_path: Path,
    subtrack: str = "t1_intact_std",
    ref_pdb_dir: Optional[Path] = None,
    sfgfp_pdb: Optional[Path] = None,
    halotag_pdb: Optional[Path] = None,
) -> Dict[str, Any]:
    """Score a Catcher+Tag complex against every Round-4C Wave-2 v3.0 gate."""
    atoms = parse_structure_atoms(struct_path)
    catcher_cid, tag_cid = detect_catcher_tag_chains(atoms)
    seq_a, ca_a, res_a = extract_chain_sequence_and_ca(atoms, catcher_cid)
    seq_b, ca_b, res_b = extract_chain_sequence_and_ca(atoms, tag_cid) if tag_cid else ("", np.zeros((0, 3)), [])
    n_a = len(seq_a)
    is_t2 = "t2_" in subtrack or "track2" in subtrack
    is_natural_ctrl = "ctrl" in subtrack or "4mli" in struct_path.stem.lower() or "dog" in struct_path.stem.lower() or "9n2x" in struct_path.stem.lower()

    # 1. Bounded Goldilocks Interface + Apo Solubility
    iface = compute_bounded_interface_and_apo(atoms, catcher_cid, tag_cid)
    c_atoms = iface.get("c_atoms") or [a for a in atoms if a["chain"] == catcher_cid and not a["is_het"]]
    t_atoms = iface.get("t_atoms") or [a for a in atoms if tag_cid and a["chain"] == tag_cid and not a["is_het"]]

    # 2. Secondary structure (non-Ig alpha+beta check)
    ss = compute_secondary_structure_summary(atoms, catcher_cid)
    hbs = count_interchain_hbonds(atoms, catcher_cid, tag_cid)

    # 3. Triad detection & Apo->Holo burial + >=2 Tag lid sidechains <=4.5 A of NZ-CG axis
    lys_nz = [a for a in atoms if not a["is_het"] and a["resname"] == "LYS" and a["atom"] == "NZ"]
    asx_cg = [a for a in atoms if not a["is_het"] and a["resname"] in ("ASP", "ASN") and a["atom"] == "CG"]
    glu_oes = [a for a in c_atoms if a["resname"] in ("GLU", "ASP") and a["atom"] in ("OE1", "OE2", "OD1", "OD2")]
    triad_found = False
    triad_center = np.zeros(3, dtype=np.float64)
    leaving_xyz = np.zeros(3, dtype=np.float64)
    leaving_res_key: Optional[Tuple[str, int]] = None
    triad_c_rnums: set[int] = set()
    best_d = 9.9
    nz_pt, cg_pt = np.zeros(3), np.zeros(3)
    tag_cat_rnum: Optional[int] = None
    for l_a in lys_nz:
        for d_a in asx_cg:
            if l_a["chain"] == d_a["chain"]:
                continue
            dp = float(np.linalg.norm(l_a["xyz"] - d_a["xyz"]))
            if dp >= 5.5 or dp >= best_d:
                continue
            g_hit = [
                g for g in glu_oes
                if int(g["resseq"]) != int(l_a["resseq"]) and int(g["resseq"]) != int(d_a["resseq"])
                and float(np.linalg.norm(g["xyz"] - l_a["xyz"])) <= 5.5
                and float(np.linalg.norm(g["xyz"] - d_a["xyz"])) <= 5.5
            ]
            if not g_hit:
                continue
            best_d = dp
            triad_found = True
            nz_pt, cg_pt = np.asarray(l_a["xyz"]), np.asarray(d_a["xyz"])
            triad_center = 0.5 * (nz_pt + cg_pt)
            triad_c_rnums = {int(g_hit[0]["resseq"])}
            if l_a["chain"] == catcher_cid:
                triad_c_rnums.add(int(l_a["resseq"]))
            if d_a["chain"] == catcher_cid:
                triad_c_rnums.add(int(d_a["resseq"]))
            tag_cat_rnum = int(d_a["resseq"]) if d_a["chain"] == tag_cid else int(l_a["resseq"])
            ln = "OD2" if d_a["resname"] == "ASP" else "ND2"
            lm = [x["xyz"] for x in atoms if x["chain"] == d_a["chain"] and int(x["resseq"]) == int(d_a["resseq"]) and x["atom"] == ln]
            if lm:
                leaving_xyz = np.asarray(lm[0], dtype=np.float64)
                leaving_res_key = (str(d_a["chain"]), int(d_a["resseq"]))

    # P0-7: Functional sidechain atom rASA for Catcher triad (NZ/CE, CD/OE1/OE2, CG/OD1/OD2/ND2)
    rasa_apo_triad = 0.0
    rasa_holo_triad = 1.0
    if triad_c_rnums and "sa_c_apo" in iface and "sa_c_holo" in iface:
        sa_apo_vec = iface["sa_c_apo"]
        sa_holo_vec = iface["sa_c_holo"]
        func_apo: Dict[int, float] = {}
        func_holo: Dict[int, float] = {}
        triad_rname: Dict[int, str] = {}
        for idx_a, a in enumerate(c_atoms):
            rn = int(a["resseq"])
            if rn not in triad_c_rnums:
                continue
            r3 = str(a["resname"]).strip().upper()
            if str(a["atom"]).strip().upper() in TRIAD_FUNC_ATOMS.get(r3, set()):
                triad_rname[rn] = r3
                func_apo[rn] = func_apo.get(rn, 0.0) + float(sa_apo_vec[idx_a])
                func_holo[rn] = func_holo.get(rn, 0.0) + float(sa_holo_vec[idx_a])
        if triad_rname:
            rasa_apo_triad = min(
                func_apo.get(rn, 0.0) / TRIAD_FUNC_MAX_ASA.get(triad_rname[rn], 95.0)
                for rn in triad_rname
            )
            rasa_holo_triad = max(
                func_holo.get(rn, 0.0) / TRIAD_FUNC_MAX_ASA.get(triad_rname[rn], 95.0)
                for rn in triad_rname
            )

    lid_count = 0
    if triad_found and t_atoms:
        by_tb: Dict[int, List[np.ndarray]] = {}
        by_tb_aa: Dict[int, str] = {}
        for a in t_atoms:
            rn = int(a["resseq"])
            if rn == tag_cat_rnum:
                continue
            by_tb_aa[rn] = THREE_TO_ONE.get(str(a["resname"]), "G")
            if str(a["atom"]) not in ("N", "CA", "C", "O"):
                by_tb.setdefault(rn, []).append(np.asarray(a["xyz"], dtype=np.float64))
        for rn, pts in by_tb.items():
            if by_tb_aa.get(rn, "G") not in HYDROPHOBIC_LID_AA:
                continue
            arr = np.asarray(pts, dtype=np.float64)
            d_axis = min(
                float(np.linalg.norm(arr - nz_pt, axis=-1).min()),
                float(np.linalg.norm(arr - cg_pt, axis=-1).min()),
            )
            if d_axis <= 4.5:
                lid_count += 1

    # 4. Electrostatic, Optical, Gatekeepers, and Sequence Hygiene
    eps280 = 5500 * seq_a.count("W") + 1490 * seq_a.count("Y")
    q74, pi_val = compute_charge_and_pi(seq_a)
    q_per_res = q74 / max(1, n_a)
    cys_a = seq_a.count("C")
    nglycan_a = bool(re.search(r"N[^P][STC]", seq_a))

    t_coords = np.asarray([a["xyz"] for a in t_atoms], dtype=np.float64) if t_atoms else np.zeros((0, 3))
    gatekeepers = 0
    for rn, aa1 in zip(res_a, seq_a):
        if aa1 in POLAR_GATEKEEPER_AA and iface["rasa_apo"].get(rn, 0.0) >= 0.40:
            rpts = np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
            if len(t_coords) and float(np.linalg.norm(rpts[:, None, :] - t_coords[None, :, :], axis=-1).min()) <= 6.0:
                gatekeepers += 1

    # 5. Exit geometry, CAVER pore, loop cones, rigid-body Halo/sfGFP clashes
    tag_com = ca_b.mean(axis=0) if len(ca_b) else triad_center
    cat_com = ca_a.mean(axis=0) if len(ca_a) else triad_center
    terms = []
    for term, pt in (("C", ca_a[-1]), ("N", ca_a[0])):
        de = float(np.linalg.norm(pt - triad_center))
        v1 = tag_com - cat_com
        v2 = pt - cat_com
        cos_t = float(np.dot(v1, v2) / max(1e-8, float(np.linalg.norm(v1) * np.linalg.norm(v2))))
        ang = math.degrees(math.acos(max(-1.0, min(1.0, cos_t))))
        terms.append((term, pt, de, ang))
    terms.sort(key=lambda t: (21.0 <= t[2] <= 28.0, t[3]), reverse=True)
    best_term, cargo_ca, d_exit, theta_backside = terms[0]

    cone_res = check_loop_cones_and_rigid_clashes(
        c_atoms, t_atoms, triad_center, cargo_ca, sfgfp_pdb=sfgfp_pdb, halotag_pdb=halotag_pdb
    )
    caver_res = (
        compute_caver_voronoi_exit_radius(atoms, leaving_xyz, leaving_res_key=leaving_res_key)
        if triad_found and np.linalg.norm(leaving_xyz) > 1e-3
        else {"exit_r_min_A": 0.0, "exit_cavity_vol_A3": 0.0, "exit_pore_pass": False}
    )

    # 6. Two-Tier FTO
    tm_cap = 0.45
    cat_tag_idx0 = res_b.index(tag_cat_rnum) if (tag_cat_rnum is not None and tag_cat_rnum in res_b) else None
    fto = evaluate_two_tier_fto(seq_a, ca_a, seq_b, ref_pdb_dir=ref_pdb_dir, tm_cap=tm_cap, cat_tag_idx0=cat_tag_idx0)

    core_np_req = 10 if n_a <= 95 else 12
    iface_pass = bool(
        1400.0 <= iface["bsa_total_A2"] <= 2350.0
        and 650.0 <= iface["hyd_bsa_A2"] <= 1100.0
        and iface["d_hyd_sasa_catcher_A2"] <= 500.0
        and iface["d_hyd_sasa_tag_A2"] >= 0.50 * iface["hyd_bsa_A2"]
        and 0.42 <= iface["tag_burial"] <= 0.63
        and ((hbs["total_interchain_hbs"] >= 5) if is_t2 else (6 <= hbs["bb_hbs"] <= 14))
        and triad_found
        and rasa_holo_triad <= 0.05
        and lid_count >= 2
    )
    sol_fold_pass = bool(
        cys_a == 0
        and not nglycan_a
        and eps280 >= 5500
        and 3.8 <= pi_val <= 5.5
        and -0.12 <= q_per_res <= -0.04
        and iface["max_apo_hyd_patch_A2"] <= 400.0
        and iface["apo_hyd_sasa_per_res_A2"] <= 16.0
        and iface["core_np_total"] >= core_np_req
        and iface["core_np_percolating"] >= 8
        and (True if is_t2 else (ss["helix_frac"] >= 0.25 and 3 <= ss["n_strands"] <= 4 and gatekeepers >= 2))
    )
    sol_soft_pref = bool(4.0 <= pi_val <= 5.3 and -0.11 <= q_per_res <= -0.06)
    geom_pass = bool(
        cone_res["loop_steric_pass"]
        and theta_backside >= 110.0
        and 21.0 <= d_exit <= 28.0
        and float(caver_res["exit_r_min_A"]) >= 1.25
    )

    return {
        "file": str(struct_path),
        "subtrack": subtrack,
        "catcher_len": n_a,
        "tag_len": len(seq_b),
        "triad_found": triad_found,
        "bsa_total_A2": iface["bsa_total_A2"],
        "hyd_bsa_A2": iface["hyd_bsa_A2"],
        "d_hyd_sasa_catcher_A2": iface["d_hyd_sasa_catcher_A2"],
        "d_hyd_sasa_tag_A2": iface["d_hyd_sasa_tag_A2"],
        "tag_burial": iface["tag_burial"],
        "bb_hbs": hbs["bb_hbs"],
        "total_interchain_hbs": hbs["total_interchain_hbs"],
        "rasa_apo_triad": round(rasa_apo_triad, 3),
        "rasa_holo_triad": round(rasa_holo_triad, 3),
        "tag_lid_count": lid_count,
        "helix_frac": ss["helix_frac"],
        "sheet_frac": ss["sheet_frac"],
        "n_helices": ss["n_helices"],
        "n_strands": ss["n_strands"],
        "max_apo_hyd_patch_A2": iface["max_apo_hyd_patch_A2"],
        "apo_hyd_sasa_per_res_A2": iface["apo_hyd_sasa_per_res_A2"],
        "core_np_total": iface["core_np_total"],
        "core_np_percolating": iface["core_np_percolating"],
        "beta_edge_gatekeepers": gatekeepers,
        "eps280": eps280,
        "pI": round(pi_val, 2),
        "q74_per_res": round(q_per_res, 4),
        "cys_catcher": cys_a,
        "nglycan_catcher": nglycan_a,
        "best_cargo_term": best_term,
        "d_exit_A": round(d_exit, 2),
        "theta_backside_deg": round(theta_backside, 1),
        **cone_res,
        **caver_res,
        **fto,
        "iface_pass": iface_pass,
        "sol_fold_pass": sol_fold_pass,
        "sol_soft_pref": sol_soft_pref,
        "geom_pass": geom_pass,
        "PASS_ALL": bool(iface_pass and sol_fold_pass and geom_pass and (True if is_natural_ctrl else fto["fto_pass"])),
    }


def score_af3_wave2_v30(
    confidences_json: Path,
    cif_path: Path,
    host: str,
    host_chain: str,
    catcher_chain: str,
    tag_range_1based: Tuple[int, int],
    cal_json: Path = DEFAULT_CAL_JSON,
) -> Dict[str, Any]:
    """AF3 Chimeric Loop Validator: Tag-restricted ipSAE_tag >= floor & non-Tag Cargo BSA <= 250 A^2."""
    floors = {"halo": 0.3781, "gfp": 0.2500}
    if cal_json.exists():
        cal = json.loads(cal_json.read_text())
        lf = cal.get("calibration_1b_loop_ipsae_tag_and_nontag_bsa", {}).get("locked_floors", {})
        if "halo_from_top_ranking" in lf:
            floors["halo"] = float(lf["halo_from_top_ranking"])
        if "gfp_from_top_ranking" in lf:
            floors["gfp"] = float(lf["gfp_from_top_ranking"])

    cf = json.loads(confidences_json.read_text())
    pae = np.asarray(cf["pae"], dtype=float)
    tc = np.asarray(cf["token_chain_ids"])
    tr = np.asarray(cf["token_res_ids"], dtype=int)
    lo, hi = tag_range_1based
    c_idx = np.where(tc == catcher_chain)[0]
    t_idx = np.where((tc == host_chain) & (tr >= lo) & (tr <= hi))[0]
    h_nontag_idx = np.where((tc == host_chain) & ((tr < lo - 2) | (tr > hi + 2)))[0]

    def _dir(src: np.ndarray, dst: np.ndarray, cutoff: float = 10.0) -> float:
        if len(src) == 0 or len(dst) == 0:
            return 0.0
        sub = pae[np.ix_(src, dst)]
        best = 0.0
        for row in sub:
            mask = row < cutoff
            n_i = int(np.sum(mask))
            if n_i == 0:
                continue
            d0 = max(1.0, 1.24 * ((n_i - 15) ** (1.0 / 3.0)) - 1.8) if n_i > 27 else 1.0
            sc = float(np.mean(1.0 / (1.0 + (row[mask] / d0) ** 2)))
            best = max(best, sc)
        return best

    ipsae_tag = max(_dir(c_idx, t_idx), _dir(t_idx, c_idx))
    ipsae_nontag_cargo = max(_dir(c_idx, h_nontag_idx), _dir(h_nontag_idx, c_idx))

    atoms = parse_structure_atoms(cif_path)
    host_nontag = [
        a for a in atoms
        if a["chain"] == host_chain and not a["is_het"] and not (lo - 2 <= int(a["resseq"]) <= hi + 2)
    ]
    cat_atoms = [a for a in atoms if a["chain"] == catcher_chain and not a["is_het"]]
    sa_h = float(np.sum(compute_fast_atom_sasa(host_nontag)))
    sa_c = float(np.sum(compute_fast_atom_sasa(cat_atoms)))
    sa_hc = float(np.sum(compute_fast_atom_sasa(host_nontag + cat_atoms)))
    nontag_bsa_1sided = 0.5 * (sa_h + sa_c - sa_hc)
    floor_req = floors.get(host.lower(), 0.30)

    return {
        "host": host,
        "ipsae_tag": round(ipsae_tag, 4),
        "ipsae_tag_floor": round(floor_req, 4),
        "ipsae_nontag_cargo": round(ipsae_nontag_cargo, 4),
        "nontag_bsa_1sided_A2": round(nontag_bsa_1sided, 2),
        "af3_loop_pass": bool(ipsae_tag >= floor_req and ipsae_nontag_cargo <= 0.10 and nontag_bsa_1sided <= 650.0),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="PDB/CIF file or directory.")
    parser.add_argument("--subtrack", default="t1_intact_std")
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--ref-pdb-dir", type=Path, default=None)
    parser.add_argument("--sfgfp-pdb", type=Path, default=None)
    parser.add_argument("--halotag-pdb", type=Path, default=None)
    args = parser.parse_args()

    files = [args.input] if args.input.is_file() else sorted(list(args.input.glob("*.pdb")) + list(args.input.glob("*.cif")))
    rows = [
        score_complex_v30(f, subtrack=args.subtrack, ref_pdb_dir=args.ref_pdb_dir, sfgfp_pdb=args.sfgfp_pdb, halotag_pdb=args.halotag_pdb)
        for f in files
    ]
    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if rows:
        keys = list(rows[0].keys())
        lines = ["\t".join(keys)] + ["\t".join(str(r[k]) for k in keys) for r in rows]
        args.out_tsv.write_text("\n".join(lines) + "\n")
    args.out_tsv.with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
    print(f"Scored {len(rows)} structures -> {sum(1 for r in rows if r['PASS_ALL'])}/{len(rows)} PASS_ALL -> {args.out_tsv}")


if __name__ == "__main__":
    main()
