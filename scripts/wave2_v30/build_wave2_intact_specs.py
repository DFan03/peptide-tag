#!/usr/bin/env python3
"""Wave-2 Architecture v3.0 Specification & Motif Builder.

Builds geometry-verified motifs, RFD4-Proteina condition-spec YAMLs, BoltzGen
YAMLs, post-insertion metadata sidecars, and intact-to-split complex utilities
for all Round-4C converged tracks:
  - 75% Standard Asp-on-Tag MC_4H (Lys+Glu Catcher / Asp Tag)
  - 20% Collapse-Immune Inverted Lys-on-Tag MC_4H (Asp+Glu Catcher / Lys Tag)
  -  5% MC_5H (Lys-Asn exploratory ceiling)

Track architecture:
  - t1_intact_std / t1_intact_inv:
      Intact-Fold-Then-Split single-chain non-Ig alpha+beta rolls/wedges
      (75% at 92-105 aa, 25% at 84-90 aa) containing a 12-aa backing alpha-helix
      (H_back) and an embedded 6-aa scaffold beta-strand (S_adj) hydrogen-bonded
      (>= 6 true 1-to-1 bbHBs) to the 14-aa Tag strand plus a 3-aa split-junction
      turn directly bridging S_adj.C -> Tag.N (<= 8.5 A).
  - t1_uhairpin_std / t1_uhairpin_inv:
      Templated 2-chain surface U-hairpin (>= 40% of beta budget, d_NC <= 15 A,
      co-directional outward exit vectors) paired to a 6-aa beta-edge strand
      (>= 6 true 1-to-1 bbHBs) + 12-aa backing alpha-helix in Chain A.
  - t2_helix_std / t2_helix_inv / t2_mc5h_ctrl:
      Helical-groove MC_4H (and <=5% MC_5H) 2-helix radial cradle (h . n_away >= +0.70,
      min_dist >= 2.8 A) with >= 5 total interchain H-bonds and >= 3 Tag hydrophobic knobs.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import yaml
from scipy.optimize import linear_sum_assignment, minimize

REPO_ROOT = Path(__file__).resolve().parents[2]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
if str(BAKEOFF_DIR) not in sys.path:
    sys.path.insert(0, str(BAKEOFF_DIR))

from build_ti_motifs import (  # noqa: E402
    ONE_TO_THREE,
    THREE_TO_ONE,
    _build_canonical_backbone,
    _norm,
    _rot_between,
    _rodrigues,
    add_sidechain_from_backbone,
    build_peptide_backbone,
    build_peptide_backbone_backward,
    build_sp3_reaction_core,
    compute_angle_deg,
    nerf_place,
    write_pdb_and_cif,
)
from score_bakeoff_filters import compute_caver_voronoi_exit_radius  # noqa: E402


# Round-4C Portfolio Allocation (e.g. 160 total backbones/generator scale)
WAVE2_PORTFOLIO_SPECS: List[Dict[str, Any]] = [
    # 65% Standard Asp-on-Tag beta tracks (75% at 92-105 aa, 25% at 84-90 aa)
    {"subtrack": "t1_intact_std", "chemistry": "MC_4H_std", "fold": "alpha_beta", "mode": "intact_split", "weight": 0.35, "lengths": (88, 96, 102), "len_weights": (0.25, 0.375, 0.375)},
    {"subtrack": "t1_uhairpin_std", "chemistry": "MC_4H_std", "fold": "alpha_beta", "mode": "templated_2chain", "weight": 0.30, "lengths": (88, 96, 102), "len_weights": (0.25, 0.375, 0.375)},
    # 15% Inverted Lys-on-Tag beta tracks (collapse-immune)
    {"subtrack": "t1_intact_inv", "chemistry": "MC_4H_inv", "fold": "alpha_beta", "mode": "intact_split", "weight": 0.075, "lengths": (88, 96, 102), "len_weights": (0.25, 0.375, 0.375)},
    {"subtrack": "t1_uhairpin_inv", "chemistry": "MC_4H_inv", "fold": "alpha_beta", "mode": "templated_2chain", "weight": 0.075, "lengths": (88, 96, 102), "len_weights": (0.25, 0.375, 0.375)},
    # 15% Track 2 Helical-Groove MC_4H (10% standard Asp-Tag + 5% inverted Lys-Tag)
    {"subtrack": "t2_helix_std", "chemistry": "MC_4H_std", "fold": "helical_groove", "mode": "templated_2chain", "weight": 0.10, "lengths": (88, 96, 102), "len_weights": (0.25, 0.375, 0.375)},
    {"subtrack": "t2_helix_inv", "chemistry": "MC_4H_inv", "fold": "helical_groove", "mode": "templated_2chain", "weight": 0.05, "lengths": (88, 96, 102), "len_weights": (0.25, 0.375, 0.375)},
    # 5% Track 2 MC_5H control/exploratory ceiling
    {"subtrack": "t2_mc5h_ctrl", "chemistry": "MC_5H", "fold": "helical_groove", "mode": "templated_2chain", "weight": 0.05, "lengths": (88, 96), "len_weights": (0.25, 0.75)},
]

# Placeholder motif sequences (100% Cys-free; non-catalytic residues redesigned by MPNN)
PLACEHOLDER_TAGS = {
    "MC_4H_std": "GSAAADAAGAAASG",   # 14 aa, Asp B6 (non-catalytic B3..B12 redesigned by MPNN)
    "MC_4H_inv": "GSAAKAAAGAAASG",   # 14 aa, Lys B5 (non-catalytic B3..B12 redesigned by MPNN)
    "MC_5H":     "GSAAKAAAGAAASG",   # 14 aa, Lys B5
}


def _place_sidechain_with_bb(res_bb: Dict[str, np.ndarray], aa1: str, chi1: float = -65.0) -> Dict[str, np.ndarray]:
    """Attach CB (and simple sidechain if ALA/GLY/etc.) onto N,CA,C,O dict."""
    res = dict(res_bb)
    if aa1 == "G":
        return res
    cb = nerf_place(res["C"], res["N"], res["CA"], 1.522, 110.5, -122.7)
    res["CB"] = cb
    if aa1 in ("A",):
        return res
    try:
        placed = add_sidechain_from_backbone(ONE_TO_THREE[aa1], res, chi1=chi1)
        return placed
    except Exception:
        return res


def _tag_cone_hits(
    pts: np.ndarray,
    tag_res: Sequence[Tuple[str, Dict[str, np.ndarray]]],
    cos_half_angle: float = math.cos(math.radians(45.0)),
    max_range_A: float = 25.0,
) -> int:
    """Count points falling inside Tag N1 or CL 45-deg / 25-A exit cones."""
    if len(pts) == 0 or len(tag_res) < 2:
        return 0
    hits = 0
    n1 = tag_res[0][1]["N"]
    u_n = _norm(n1 - tag_res[1][1]["CA"])
    rel_n = pts - n1
    d_n = np.linalg.norm(rel_n, axis=-1)
    mask_n = (d_n > 2.0) & (d_n <= max_range_A)
    if np.any(mask_n):
        hits += int(np.sum(((rel_n[mask_n] @ u_n) / d_n[mask_n]) >= cos_half_angle))

    cl = tag_res[-1][1]["C"]
    u_c = _norm(cl - tag_res[-2][1]["CA"])
    rel_c = pts - cl
    d_c = np.linalg.norm(rel_c, axis=-1)
    mask_c = (d_c > 2.0) & (d_c <= max_range_A)
    if np.any(mask_c):
        hits += int(np.sum(((rel_c[mask_c] @ u_c) / d_c[mask_c]) >= cos_half_angle))
    return hits


def _place_canonical_oxyanion_gly(
    od1: np.ndarray,
    u_od1: np.ndarray,
    avoid_pts: np.ndarray,
    tag_res: Sequence[Tuple[str, Dict[str, np.ndarray]]],
) -> Dict[str, np.ndarray]:
    """Place canonical L-geometry A3(GLY) oxyanion NH donor at 2.90 A from OD1 with zero clashes."""
    u0 = _norm(u_od1)
    ref_perp = np.array([1.0, 0.0, 0.0]) if abs(u0[0]) < 0.85 else np.array([0.0, 1.0, 0.0])
    p1 = _norm(np.cross(u0, ref_perp))
    p2 = _norm(np.cross(u0, p1))

    cand_dirs: List[np.ndarray] = [u0]
    for tilt_deg in (10.0, 20.0):
        t_rad = math.radians(tilt_deg)
        for phi_deg in range(0, 360, 45):
            p_rad = math.radians(phi_deg)
            cand_dirs.append(_norm(math.cos(t_rad) * u0 + math.sin(t_rad) * (math.cos(p_rad) * p1 + math.sin(p_rad) * p2)))

    best_bb: Optional[Dict[str, np.ndarray]] = None
    best_score = (-1, -1.0)
    for oxy_dir in cand_dirs:
        n_pos = od1 + 2.90 * oxy_dir
        q1 = _norm(np.cross(oxy_dir, np.array([0.0, 1.0, 0.0]) if abs(oxy_dir[1]) < 0.85 else np.array([1.0, 0.0, 0.0])))
        for ca_tilt_deg in (50.0, 75.0, 100.0):
            ct_rad = math.radians(ca_tilt_deg)
            ca_base = _norm(math.cos(ct_rad) * oxy_dir + math.sin(ct_rad) * q1)
            for az_deg in range(0, 360, 15):
                rot = _rodrigues(oxy_dir, math.radians(az_deg))
                ca_dir = rot @ ca_base
                hint = rot @ _norm(np.cross(oxy_dir, ca_base))
                bb = _build_canonical_backbone(n_pos, ca_dir, hint, psi=135.0)
                pts = np.array([bb["N"], bb["CA"], bb["C"], bb["O"]], dtype=np.float64)
                d_min = float(np.linalg.norm(pts[:, None, :] - avoid_pts[None, :, :], axis=-1).min())
                if d_min < 2.60:
                    continue
                if _tag_cone_hits(pts, tag_res) > 0:
                    continue
                is_exact_axis = 1 if float(np.dot(oxy_dir, u0)) > 0.999 else 0
                sc = (is_exact_axis, d_min)
                if sc > best_score:
                    best_score = sc
                    best_bb = bb
        if best_bb is not None and best_score[0] == 1 and best_score[1] >= 2.85:
            break
    if best_bb is None:
        raise RuntimeError("Failed to place clash-free canonical A3(GLY) oxyanion donor >= 2.60 A.")
    return best_bb


def _build_ideal_helix_segment(
    n_res: int,
    origin: np.ndarray,
    helix_axis: np.ndarray,
    radial_hint: np.ndarray,
    seq: Optional[str] = None,
) -> List[Tuple[str, Dict[str, np.ndarray]]]:
    """Build an ideal alpha-helix (phi=-57, psi=-47) oriented along helix_axis."""
    phi_psi = [(-57.0, -47.0, 180.0)] * n_res
    a_n = np.array([-1.2, -0.8, -0.5])
    a_ca = np.array([0.0, 0.0, 0.0])
    a_c = np.array([1.2, 0.6, 0.4])
    bbs = build_peptide_backbone(a_n, a_ca, a_c, -47.0, phi_psi)
    cas = np.array([r["CA"] for r in bbs], dtype=np.float64)
    h_cur = _norm(cas[-1] - cas[0])
    rot = _rot_between(h_cur, _norm(helix_axis))
    c0 = cas.mean(axis=0)
    out: List[Tuple[str, Dict[str, np.ndarray]]] = []
    aa_seq = seq or ("A" * n_res)
    for r_bb, aa1 in zip(bbs, aa_seq):
        moved = {k: origin + rot @ (v - c0) for k, v in r_bb.items()}
        sc = _place_sidechain_with_bb(moved, aa1)
        out.append((ONE_TO_THREE[aa1], sc))
    return out


def _count_bb_hbonds_between(
    res_a: Sequence[Tuple[str, Dict[str, np.ndarray]]],
    res_b: Sequence[Tuple[str, Dict[str, np.ndarray]]],
    cutoff: float = 3.25,
    min_dist: float = 2.40,
) -> int:
    """Count strict 1-to-1 inter-group backbone N-O hydrogen bonds in [min_dist, cutoff] A."""
    a_n = [ra["N"] for rname, ra in res_a if rname != "PRO" and "N" in ra]
    a_o = [ra["O"] for _, ra in res_a if "O" in ra]
    b_n = [rb["N"] for rname, rb in res_b if rname != "PRO" and "N" in rb]
    b_o = [rb["O"] for _, rb in res_b if "O" in rb]

    def _match(donors: List[np.ndarray], acceptors: List[np.ndarray]) -> int:
        if not donors or not acceptors:
            return 0
        dmat = np.linalg.norm(
            np.asarray(donors, dtype=np.float64)[:, None, :] - np.asarray(acceptors, dtype=np.float64)[None, :, :],
            axis=-1,
        )
        valid = (dmat >= min_dist) & (dmat <= cutoff)
        cost = np.where(valid, dmat, 1e6)
        ri, ci = linear_sum_assignment(cost)
        return int(sum(1 for r, c in zip(ri, ci) if valid[r, c]))

    return _match(a_n, b_o) + _match(b_n, a_o)


def _build_antiparallel_beta_partner(
    ref_strand_bbs: List[Dict[str, np.ndarray]],
    strand_dir: np.ndarray,
    lateral_dir: np.ndarray,
    strand_offset_A: float = 4.80,
    seq: Optional[str] = None,
) -> Tuple[List[Tuple[str, Dict[str, np.ndarray]]], int, float]:
    """Build antiparallel beta-strand paired to ref_strand_bbs optimizing the 3 paired H-bond rungs."""
    n = len(ref_strand_bbs)
    if n != 6:
        raise ValueError(f"Expected 6-aa ref_strand_bbs, got {n}")
    phi_psi = [(-139.0, 135.0, 180.0)] * n
    a_n = np.array([-1.3, 0.0, 0.0])
    a_ca = np.array([0.0, 0.0, 0.0])
    a_c = np.array([1.2, 0.8, 0.0])
    raw = build_peptide_backbone(a_n, a_ca, a_c, 135.0, phi_psi)
    raw_cas = np.array([r["CA"] for r in raw], dtype=np.float64)
    raw_dir = _norm(raw_cas[-1] - raw_cas[0])
    o_vecs = np.array([r["O"] - r["C"] for r in raw], dtype=np.float64)
    raw_lat = _norm(o_vecs[0] - np.dot(o_vecs[0], raw_dir) * raw_dir)

    target_dir = -_norm(strand_dir)
    target_lat = -_norm(lateral_dir - np.dot(lateral_dir, target_dir) * target_dir)
    target_norm = _norm(np.cross(target_dir, target_lat))
    raw_norm = _norm(np.cross(raw_dir, raw_lat))
    f_raw = np.column_stack([raw_dir, raw_lat, raw_norm])

    ref_cas = np.array([r["CA"] for r in ref_strand_bbs], dtype=np.float64)
    center_ref = ref_cas.mean(axis=0)
    center_raw = raw_cas.mean(axis=0)
    u_lat = _norm(lateral_dir - np.dot(lateral_dir, target_dir) * target_dir)
    target_center = center_ref + strand_offset_A * u_lat

    ref_pts_list = [(i, aname, np.asarray(xyz, dtype=np.float64)) for i, r in enumerate(ref_strand_bbs) for aname, xyz in r.items()]
    rung_parities = (
        [(0, 5), (2, 3), (4, 1)],
        [(1, 4), (3, 2), (5, 0)],
    )

    best_score = (-1, 1e9)
    best_cand: Optional[List[Tuple[str, Dict[str, np.ndarray]]]] = None
    best_hb_count = 0
    best_non_hb_min = 0.0
    aa_seq = seq or ("A" * n)

    for flip in (1.0, -1.0):
        f_tgt_f = np.column_stack([target_dir, flip * target_lat, flip * target_norm])
        rot_base = f_tgt_f @ f_raw.T
        for roll_deg in (-16.0, -8.0, 0.0, 8.0, 16.0):
            rot_r = _rodrigues(target_dir, math.radians(roll_deg)) @ rot_base
            for d_lat in (-0.45, -0.22, 0.0, 0.22, 0.45):
                for d_ax in (-1.6, -1.2, -0.8, -0.4, 0.0, 0.4, 0.8, 1.2, 1.6):
                    cand_c = target_center + d_lat * u_lat + d_ax * target_dir
                    moved_bbs = [{k: cand_c + rot_r @ (v - center_raw) for k, v in r.items()} for r in raw]
                    cand_full = [(ONE_TO_THREE[aa1], _place_sidechain_with_bb(mb, aa1)) for mb, aa1 in zip(moved_bbs, aa_seq)]

                    # Evaluate strictly over the 3 paired antiparallel rungs
                    for rungs in rung_parities:
                        hb_pairs = set()
                        hb_dists: List[float] = []
                        for i_m, j_r in rungs:
                            hb_pairs.add((i_m, "N", j_r, "O"))
                            hb_pairs.add((i_m, "O", j_r, "N"))
                            hb_dists.append(float(np.linalg.norm(moved_bbs[i_m]["N"] - ref_strand_bbs[j_r]["O"])))
                            hb_dists.append(float(np.linalg.norm(moved_bbs[i_m]["O"] - ref_strand_bbs[j_r]["N"])))

                        n_ideal = sum(1 for d in hb_dists if 2.70 <= d <= 3.18)
                        if n_ideal < 6:
                            continue

                        # Non-H-bond clash check (must have 0 clashes < 2.60 A)
                        min_non_hb = 99.0
                        for i_m, (_, rm) in enumerate(cand_full):
                            for an_m, xyz_m in rm.items():
                                for j_r, an_r, xyz_r in ref_pts_list:
                                    if (i_m, an_m, j_r, an_r) in hb_pairs:
                                        continue
                                    d_other = float(np.linalg.norm(xyz_m - xyz_r))
                                    if d_other < min_non_hb:
                                        min_non_hb = d_other
                        if min_non_hb < 2.60:
                            continue

                        err = sum((d - 2.90) ** 2 for d in hb_dists)
                        sc = (n_ideal, err - 0.05 * min(min_non_hb, 3.2))
                        if sc[0] > best_score[0] or (sc[0] == best_score[0] and sc[1] < best_score[1]):
                            best_score = sc
                            best_cand = cand_full
                            best_hb_count = n_ideal
                            best_non_hb_min = min_non_hb

    if best_cand is None:
        return [], 0, 0.0
    return best_cand, best_hb_count, best_non_hb_min


def _build_surface_uhairpin_tag(
    asx_res_dict: Dict[str, np.ndarray],
    tag_seq: str,
    cat_idx_0: int,
) -> List[Tuple[str, Dict[str, np.ndarray]]]:
    """Build a clash-free 14-aa surface U-hairpin Tag with d_NC <= 15 A and 0 intra-Tag clashes < 2.6 A."""
    def _assemble(params: np.ndarray) -> Tuple[List[Dict[str, np.ndarray]], List[Tuple[str, Dict[str, np.ndarray]]]]:
        phi_a1, psi_a1, phi_t1, psi_t1, phi_t2, psi_t2, phi_a2, psi_a2, sw_phi, sw_psi = params
        fwd_specs: List[Tuple[float, float, float]] = []
        for idx in range(cat_idx_0 + 1, len(tag_seq)):
            if idx == 5:
                fwd_specs.append((phi_a1, psi_a1, 180.0))
            elif idx == 6:
                fwd_specs.append((phi_t1, psi_t1, 180.0))
            elif idx == 7:
                fwd_specs.append((phi_t2, psi_t2, 180.0))
            elif idx in (8, 9, 10, 11):
                fwd_specs.append((phi_a2, psi_a2, 180.0))
            else:
                fwd_specs.append((sw_phi, sw_psi, 180.0))

        fwd_bb = build_peptide_backbone(
            asx_res_dict["N"], asx_res_dict["CA"], asx_res_dict["C"], psi_a1, fwd_specs
        )
        anchor_o = nerf_place(
            asx_res_dict["N"], asx_res_dict["CA"], asx_res_dict["C"], 1.231, 120.8, psi_a1 + 180.0
        )
        anchor_bb = {
            "N": asx_res_dict["N"], "CA": asx_res_dict["CA"], "C": asx_res_dict["C"], "O": anchor_o
        }
        bwd_specs: List[Tuple[float, float, float]] = []
        for k in range(cat_idx_0):
            pos = cat_idx_0 - 1 - k
            if pos in (0, 1):
                bwd_specs.append((-135.0, 135.0, 180.0))
            else:
                bwd_specs.append((phi_a1, psi_a1, 180.0))
        bwd_bb = build_peptide_backbone_backward(
            asx_res_dict["N"], asx_res_dict["CA"], asx_res_dict["C"], phi_a1, bwd_specs
        )
        all_bb = bwd_bb + [anchor_bb] + fwd_bb

        tag_out: List[Tuple[str, Dict[str, np.ndarray]]] = []
        for i, aa1 in enumerate(tag_seq):
            if i == cat_idx_0:
                d_anc = dict(asx_res_dict)
                d_anc["O"] = anchor_o
                tag_out.append((ONE_TO_THREE[aa1], d_anc))
            else:
                tag_out.append((ONE_TO_THREE[aa1], _place_sidechain_with_bb(all_bb[i], aa1)))
        return all_bb, tag_out

    def _objective(params: np.ndarray) -> float:
        all_bb, tag_out = _assemble(params)
        d_nc = float(np.linalg.norm(all_bb[0]["N"] - all_bb[-1]["C"]))
        d_stalk = float(np.linalg.norm(all_bb[2]["CA"] - all_bb[11]["CA"]))
        loss = 0.0
        if d_nc < 4.2:
            loss += 20.0 * (4.2 - d_nc) ** 2
        elif d_nc > 11.5:
            loss += 20.0 * (d_nc - 11.5) ** 2
        if d_stalk < 4.6:
            loss += 15.0 * (4.6 - d_stalk) ** 2
        elif d_stalk > 6.5:
            loss += 15.0 * (d_stalk - 6.5) ** 2

        # Keep exit vectors co-directional outward from hairpin turn
        u_n = _norm(all_bb[0]["N"] - all_bb[1]["CA"])
        u_c = _norm(all_bb[-1]["C"] - all_bb[-2]["CA"])
        dot_exit = float(np.dot(u_n, u_c))
        if dot_exit < 0.45:
            loss += 12.0 * (0.45 - dot_exit) ** 2

        # Hard intra-Tag clash penalty (|i-j| >= 2 + adjacent O/N vs anchor SC)
        if cat_idx_0 > 0:
            prev_o = all_bb[cat_idx_0 - 1]["O"]
            for aname, xyz in asx_res_dict.items():
                if aname not in ("N", "CA", "C", "O"):
                    d_po = float(np.linalg.norm(prev_o - xyz))
                    if d_po < 2.65:
                        loss += 400.0 * (2.65 - d_po) ** 2
        if cat_idx_0 + 1 < len(all_bb):
            next_n = all_bb[cat_idx_0 + 1]["N"]
            for aname, xyz in asx_res_dict.items():
                if aname not in ("N", "CA", "C", "O"):
                    d_nn = float(np.linalg.norm(next_n - xyz))
                    if d_nn < 2.65:
                        loss += 400.0 * (2.65 - d_nn) ** 2

        res_pts = [np.array(list(r.values()), dtype=np.float64) for _, r in tag_out]
        for i in range(len(res_pts)):
            for j in range(i + 2, len(res_pts)):
                dmat = np.linalg.norm(res_pts[i][:, None, :] - res_pts[j][None, :, :], axis=-1)
                d_min = float(dmat.min())
                if d_min < 2.75:
                    loss += 50.0 * (2.75 - d_min) ** 2
                viol = dmat[dmat < 2.65]
                if viol.size:
                    loss += float(np.sum((2.65 - viol) ** 2)) * 500.0
        return loss

    seeds = [
        np.array([-139.0, 135.0, 56.0, -132.0, -90.0, 6.0, -135.0, 135.0, -125.0, 135.0]),
        np.array([-135.0, 138.0, 62.0, 32.0, 88.0, 8.0, -135.0, 138.0, -125.0, 135.0]),
    ]
    bounds = [
        (-155.0, -115.0), (115.0, 155.0),
        (-120.0, 120.0), (-150.0, 150.0),
        (-120.0, 120.0), (-60.0, 60.0),
        (-155.0, -115.0), (115.0, 155.0),
        (-155.0, -95.0), (115.0, 155.0),
    ]
    best_x = seeds[0]
    best_val = 1e18
    for s in seeds:
        res = minimize(_objective, s, method="L-BFGS-B", bounds=bounds, options={"maxiter": 120, "ftol": 1e-5})
        if res.fun < best_val:
            best_val = float(res.fun)
            best_x = res.x
        if best_val < 0.05:
            break
    _, tag_res = _assemble(best_x)
    return tag_res


def _build_helix_tag(
    cat_res_dict: Dict[str, np.ndarray],
    tag_seq: str,
    cat_idx_0: int,
) -> List[Tuple[str, Dict[str, np.ndarray]]]:
    """Build a 14-aa amphipathic helical-groove Tag anchored on cat_res_dict."""
    phi_psi = [(-57.0, -47.0, 180.0)] * len(tag_seq)
    a_n = np.array([-1.3, 0.0, 0.0])
    a_ca = np.array([0.0, 0.0, 0.0])
    a_c = np.array([1.2, 0.8, 0.0])
    bbs = build_peptide_backbone(a_n, a_ca, a_c, -47.0, phi_psi)
    ref = bbs[cat_idx_0]
    ref_f = np.column_stack([
        _norm(ref["CA"] - ref["N"]),
        _norm(np.cross(ref["CA"] - ref["N"], ref["C"] - ref["CA"])),
        _norm(np.cross(_norm(ref["CA"] - ref["N"]), np.cross(ref["CA"] - ref["N"], ref["C"] - ref["CA"]))),
    ])
    tgt_f = np.column_stack([
        _norm(cat_res_dict["CA"] - cat_res_dict["N"]),
        _norm(np.cross(cat_res_dict["CA"] - cat_res_dict["N"], cat_res_dict["C"] - cat_res_dict["CA"])),
        _norm(np.cross(_norm(cat_res_dict["CA"] - cat_res_dict["N"]), np.cross(cat_res_dict["CA"] - cat_res_dict["N"], cat_res_dict["C"] - cat_res_dict["CA"]))),
    ])
    rot = tgt_f @ ref_f.T
    out: List[Tuple[str, Dict[str, np.ndarray]]] = []
    for i, (r_bb, aa1) in enumerate(zip(bbs, tag_seq)):
        if i == cat_idx_0:
            d = dict(cat_res_dict)
            d["O"] = cat_res_dict["CA"] + rot @ (r_bb["O"] - ref["CA"])
            out.append((ONE_TO_THREE[aa1], d))
        else:
            moved = {k: cat_res_dict["CA"] + rot @ (v - ref["CA"]) for k, v in r_bb.items()}
            out.append((ONE_TO_THREE[aa1], _place_sidechain_with_bb(moved, aa1)))
    return out


def _write_single_or_multi_pdb_and_cif(
    chains: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]],
    pdb_path: Path,
    cif_path: Path,
    exit_resname: str = "NH3",
) -> None:
    """Write arbitrary chain dictionary (e.g. single-chain intact + W/X/Y) to PDB & mmCIF."""
    pdb_lines: List[str] = []
    atom_serial = 1
    for cid in sorted(chains.keys()):
        is_het_ch = cid in ("W", "X", "Y")
        for ridx, (rname, adict) in enumerate(chains[cid], 1):
            rec = "HETATM" if is_het_ch else "ATOM  "
            for aname, xyz in adict.items():
                aname_out = "N" if rname == "NH3" else aname
                elem = "N" if rname == "NH3" else aname[0]
                name_fmt = f" {aname_out:<3s}" if len(aname_out) < 4 else f"{aname_out:<4s}"
                pdb_lines.append(
                    f"{rec}{atom_serial:5d} {name_fmt} {rname:>3s} {cid}{ridx:4d}    "
                    f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {elem:>2s}  "
                )
                atom_serial += 1
        if not is_het_ch:
            pdb_lines.append("TER")
    pdb_lines.append("END")
    pdb_path.write_text("\n".join(pdb_lines) + "\n")

    cif_lines = [
        "data_wave2_motif",
        "#",
        "loop_",
        "_entity.id",
        "_entity.type",
    ]
    ent_map: Dict[str, int] = {}
    for eid, cid in enumerate(sorted(chains.keys()), 1):
        ent_map[cid] = eid
        etype = "non-polymer" if cid in ("W", "X", "Y") else "polymer"
        cif_lines.append(f"{eid} {etype}")
    cif_lines += [
        "#",
        "loop_",
        "_entity_poly.entity_id",
        "_entity_poly.type",
        "_entity_poly.pdbx_strand_id",
    ]
    for cid in sorted(chains.keys()):
        if cid not in ("W", "X", "Y"):
            cif_lines.append(f"{ent_map[cid]} 'polypeptide(L)' {cid}")
    cif_lines += [
        "#",
        "loop_",
        "_entity_poly_seq.entity_id",
        "_entity_poly_seq.num",
        "_entity_poly_seq.mon_id",
        "_entity_poly_seq.hetero",
    ]
    for cid in sorted(chains.keys()):
        if cid not in ("W", "X", "Y"):
            for ridx, (rname, _) in enumerate(chains[cid], 1):
                cif_lines.append(f"{ent_map[cid]} {ridx} {rname} n")
    cif_lines += [
        "#",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.pdbx_PDB_model_num",
    ]
    aid = 1
    for cid in sorted(chains.keys()):
        is_het_ch = cid in ("W", "X", "Y")
        for ridx, (rname, adict) in enumerate(chains[cid], 1):
            grp = "HETATM" if is_het_ch else "ATOM"
            seq_id = "." if is_het_ch else str(ridx)
            for aname, xyz in adict.items():
                aname_out = "N" if rname == "NH3" else aname
                elem = "N" if rname == "NH3" else aname[0]
                cif_lines.append(
                    f"{grp} {aid} {elem} {aname_out} . {rname} {cid} {ent_map[cid]} {seq_id} ? "
                    f"{xyz[0]:.3f} {xyz[1]:.3f} {xyz[2]:.3f} 1.00 0.00 {ridx} {rname} {cid} 1"
                )
                aid += 1
    cif_path.write_text("\n".join(cif_lines) + "\n")


def validate_wave2_motif(
    chains: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]],
    subtrack: str,
    mode: str,
    motif_meta: Dict[str, Any],
    cat_tag_idx0: int,
) -> Dict[str, Any]:
    """Strict post-build geometry validator (P0-5): 0 violations, 0 clashes, >=6 bbHBs, <=8.5 A bridge, 0 cones, CAVER >=1.25 A."""
    is_t2 = "t2_helix" in subtrack or "t2_mc5h" in subtrack
    m_cat_len = int(motif_meta["motif_catcher_part_len"])
    t_len = int(motif_meta["motif_tag_len"])

    if mode == "intact_split":
        a_res = chains["A"]
        tag_res = a_res[:t_len]
        catcher_res = a_res[t_len:]
        assert len(catcher_res) == m_cat_len
        # Option A order: Tag (0..13), S_adj (14..19), Cat (20), Glu (21), Oxy (22), H_back (23..34)
        bonded_a = (
            {(i, i + 1) for i in range(0, t_len - 1)}
            | {(i, i + 1) for i in range(t_len, t_len + 5)}
            | {(i, i + 1) for i in range(t_len + 9, t_len + m_cat_len - 1)}
        )
        bonded_b: set[Tuple[int, int]] = set()
        d_bridge = float(np.linalg.norm(tag_res[-1][1]["C"] - catcher_res[0][1]["N"]))
        s_adj_res = catcher_res[0:6]
        cat_catcher_entry = catcher_res[6]
        leave_tag_rseq = cat_tag_idx0 + 1
    else:
        catcher_res = chains["A"]
        tag_res = chains["B"]
        if is_t2:
            # H1 (3..12), H2 (13..22)
            bonded_a = {(i, i + 1) for i in range(3, 12)} | {(i, i + 1) for i in range(13, 22)}
            s_adj_res = []
        else:
            # S_adj (3..8), H_back (9..20)
            bonded_a = {(i, i + 1) for i in range(3, 8)} | {(i, i + 1) for i in range(9, 20)}
            s_adj_res = catcher_res[3:9]
        bonded_b = {(i, i + 1) for i in range(t_len - 1)}
        d_bridge = 0.0
        cat_catcher_entry = catcher_res[0]
        leave_tag_rseq = cat_tag_idx0 + 1

    bb_violations: List[str] = []
    chirality_violations: List[str] = []
    poly_cids = [cid for cid in ("A", "B") if cid in chains]
    for cid in poly_cids:
        rlist = chains[cid]
        bset = bonded_a if cid == "A" else bonded_b
        for idx, (rname, adict) in enumerate(rlist):
            n, ca, c, o = adict["N"], adict["CA"], adict["C"], adict["O"]
            d_nca = float(np.linalg.norm(n - ca))
            d_cac = float(np.linalg.norm(ca - c))
            d_co = float(np.linalg.norm(c - o))
            ang = compute_angle_deg(n, ca, c)
            if not (1.43 <= d_nca <= 1.49):
                bb_violations.append(f"{cid}{idx+1}:{rname} d(N,CA)={d_nca:.3f}")
            if not (1.49 <= d_cac <= 1.56):
                bb_violations.append(f"{cid}{idx+1}:{rname} d(CA,C)={d_cac:.3f}")
            if not (1.20 <= d_co <= 1.26):
                bb_violations.append(f"{cid}{idx+1}:{rname} d(C,O)={d_co:.3f}")
            if not (107.0 <= ang <= 115.0):
                bb_violations.append(f"{cid}{idx+1}:{rname} angle(N-CA-C)={ang:.2f}")
            if rname != "GLY":
                cb = adict["CB"]
                sv = float(np.dot(np.cross(n - ca, c - ca), cb - ca))
                if not (2.0 <= sv <= 3.0):
                    chirality_violations.append(f"{cid}{idx+1}:{rname} sv={sv:.3f}")
            if (idx, idx + 1) in bset:
                d_pep = float(np.linalg.norm(c - rlist[idx + 1][1]["N"]))
                if not (1.30 <= d_pep <= 1.36):
                    bb_violations.append(f"{cid}{idx+1}->{idx+2} d(C,N)={d_pep:.3f}")

    # Heavy-atom clash check across all protein residues (< 2.40 A)
    prot_atoms: List[Tuple[str, int, str, np.ndarray]] = []
    for cid in poly_cids:
        for idx, (_, adict) in enumerate(chains[cid], 1):
            for aname, xyz in adict.items():
                prot_atoms.append((cid, idx, aname, np.asarray(xyz, dtype=np.float64)))

    clashes: List[str] = []
    min_nonbonded = 99.0
    for i in range(len(prot_atoms)):
        c1, r1, a1, p1 = prot_atoms[i]
        bset = bonded_a if c1 == "A" else bonded_b
        for j in range(i + 1, len(prot_atoms)):
            c2, r2, a2, p2 = prot_atoms[j]
            if c1 == c2 and r1 == r2:
                continue
            if c1 == c2 and r2 == r1 + 1 and (r1 - 1, r2 - 1) in bset:
                if {a1, a2} <= {"N", "CA", "C", "O", "CB", "CD"}:
                    continue
            d = float(np.linalg.norm(p1 - p2))
            if d < min_nonbonded:
                min_nonbonded = d
            if d < 2.40:
                clashes.append(f"{c1}{r1}.{a1}-{c2}{r2}.{a2}={d:.3f}")

    # Tag exit cones (45 deg / 25 A)
    c_pts = np.array([xyz for _, ad in catcher_res for xyz in ad.values()], dtype=np.float64)
    cone_hits = _tag_cone_hits(c_pts, tag_res)

    # Track-1 true 1-to-1 S_adj <-> Tag H-bonds (<= 3.25 A)
    s_adj_hbs = 0
    if not is_t2:
        s_adj_hbs = _count_bb_hbonds_between(s_adj_res, tag_res, cutoff=3.25)

    # Track-2 radial orientation & clearance
    h1_dot, h2_dot = 1.0, 1.0
    if is_t2:
        tag_com = np.mean([r["CA"] for _, r in tag_res], axis=0)
        cat_pt = catcher_res[0][1].get("CG", catcher_res[0][1]["CA"])
        n_away = _norm(cat_pt - tag_com)
        h1_vec = _norm(catcher_res[12][1]["CA"] - catcher_res[3][1]["CA"])
        h2_vec = _norm(catcher_res[22][1]["CA"] - catcher_res[13][1]["CA"])
        h1_dot = float(np.dot(h1_vec, n_away))
        h2_dot = float(np.dot(h2_vec, n_away))

    # CAVER Voronoi exit_r_min >= 1.25 A
    is_inv = "inv" in subtrack or "mc5h" in subtrack
    if is_inv:
        asx_rname, asx_ad = cat_catcher_entry
        leave_cid = "A"
        leave_rseq = (t_len + 7) if mode == "intact_split" else 1
        leave_an = "ND2" if asx_rname == "ASN" else "OD2"
        leave_xyz = asx_ad[leave_an]
    else:
        _, asx_ad = tag_res[cat_tag_idx0]
        leave_cid = "A" if mode == "intact_split" else "B"
        leave_rseq = leave_tag_rseq
        leave_xyz = asx_ad["OD2"]

    caver_atoms: List[Dict[str, Any]] = []
    for cid in poly_cids:
        for ridx, (rname, adict) in enumerate(chains[cid], 1):
            for aname, xyz in adict.items():
                caver_atoms.append({
                    "chain": cid,
                    "resseq": ridx,
                    "resname": rname,
                    "atom": aname,
                    "elem": aname[0],
                    "xyz": np.asarray(xyz, dtype=np.float64),
                    "is_het": False,
                })
    caver = compute_caver_voronoi_exit_radius(caver_atoms, np.asarray(leave_xyz, dtype=np.float64), leaving_res_key=(leave_cid, leave_rseq))
    exit_r_min = float(caver["exit_r_min_A"])

    # Enforce hard gates
    errs: List[str] = []
    if bb_violations:
        errs.append(f"bb_violations={bb_violations[:3]}")
    if chirality_violations:
        errs.append(f"chirality={chirality_violations[:3]}")
    if clashes:
        errs.append(f"clashes_lt_2p4A={clashes[:5]}")
    if not is_t2 and s_adj_hbs < 6:
        errs.append(f"s_adj_bbhbs={s_adj_hbs} < 6")
    if mode == "intact_split" and d_bridge > 8.5:
        errs.append(f"d_bridge={d_bridge:.2f} > 8.5 A")
    if cone_hits > 0:
        errs.append(f"cone_hits={cone_hits} > 0")
    if exit_r_min < 1.25:
        errs.append(f"exit_r_min={exit_r_min:.3f} < 1.25 A")
    if is_t2 and (h1_dot < 0.70 or h2_dot < 0.70):
        errs.append(f"track2 radial dot h1={h1_dot:.3f}, h2={h2_dot:.3f} < 0.70")
    if errs:
        raise RuntimeError(f"Post-build validation FAILED for {subtrack}: {'; '.join(errs)}")

    return {
        "bb_violations": 0,
        "chirality_violations": 0,
        "clashes_lt_2p4A": 0,
        "min_nonbonded_A": round(min_nonbonded, 3),
        "s_adj_bbhbs_1to1": s_adj_hbs,
        "d_bridge_A": round(d_bridge, 3),
        "cone_hits": cone_hits,
        "exit_r_min_A": exit_r_min,
        "h1_dot_naway": round(h1_dot, 3),
        "h2_dot_naway": round(h2_dot, 3),
    }


def build_wave2_motif(
    subtrack: str,
    chemistry: str,
    mode: str,
    out_dir: Path,
    ts1_fallback: bool = True,
) -> Dict[str, Any]:
    """Construct geometry-verified motif PDB + mmCIF for Wave-2 v3.0."""
    out_dir.mkdir(parents=True, exist_ok=True)
    tag_seq = PLACEHOLDER_TAGS[chemistry]
    is_inv = chemistry == "MC_4H_inv"
    is_mc5h = chemistry == "MC_5H"
    asx_name = "ASN" if is_mc5h else "ASP"
    cat_tag_idx0 = 4 if (is_inv or is_mc5h) else 5  # 1-based B5 for K, B6 for D

    core = build_sp3_reaction_core(
        asx_type=asx_name,
        ts1_fallback=ts1_fallback,
        asx_bb_dihed=150.0,
        asx_cg_cb_dihed=-150.0,
    )
    tag_anchor = core["lys"] if (is_inv or is_mc5h) else core["asx"]

    if "t2_helix" in subtrack or "t2_mc5h" in subtrack:
        tag_res = _build_helix_tag(tag_anchor, tag_seq, cat_tag_idx0)
    else:
        tag_res = _build_surface_uhairpin_tag(tag_anchor, tag_seq, cat_tag_idx0)

    tag_cas = np.array([r["CA"] for _, r in tag_res], dtype=np.float64)
    tag_com = tag_cas.mean(axis=0)
    tag_all_pts = np.array([xyz for _, rd in tag_res for xyz in rd.values()], dtype=np.float64)

    if "t2_helix" in subtrack or "t2_mc5h" in subtrack:
        # Helical groove cradle: triad residue (Asp or Asn on Catcher) + Glu + canonical oxy_gly + 2 radial helices
        cat_catcher_res = core["asx"] if (is_inv or is_mc5h) else core["lys"]
        cat_catcher_3 = asx_name if (is_inv or is_mc5h) else "LYS"

        avoid_base = np.vstack([
            np.array(list(cat_catcher_res.values()), dtype=np.float64),
            np.array(list(core["glu"].values()), dtype=np.float64),
            np.array(list(core["waters"].values()), dtype=np.float64),
            tag_all_pts,
        ])
        oxy_gly = _place_canonical_oxyanion_gly(core["od1"], core["u_od1"], avoid_base, tag_res)
        avoid_for_h = np.vstack([avoid_base, np.array(list(oxy_gly.values()), dtype=np.float64)])

        tag_axis = _norm(tag_cas[-1] - tag_cas[0])
        away = _norm(cat_catcher_res.get("CG", cat_catcher_res["CA"]) - tag_com)
        lat = _norm(np.cross(tag_axis, away))
        ax_perp = _norm(np.cross(away, lat))

        # Build radial candidate directions with dot(h_dir, away) >= 0.72
        cand_h_dirs: List[np.ndarray] = []
        for s_lat in (-0.45, -0.25, 0.0, 0.25, 0.45):
            for s_ax in (-0.45, -0.25, 0.0, 0.25, 0.45):
                d = _norm(away + s_lat * lat + s_ax * ax_perp)
                if float(np.dot(d, away)) >= 0.74:
                    cand_h_dirs.append(d)

        # Sweep h1 (lat > 0) and h2 (lat < 0) individually with min_dist >= 2.80 A & 0 cone hits
        h1_cands: List[Tuple[float, np.ndarray, List[Tuple[str, Dict[str, np.ndarray]]]]] = []
        h2_cands: List[Tuple[float, np.ndarray, List[Tuple[str, Dict[str, np.ndarray]]]]] = []
        for off_away in (12.0, 14.0, 16.0, 18.0, 20.0):
            for off_ax in (-5.0, -2.5, 0.0, 2.5, 5.0):
                for off_lat_mag in (3.5, 5.0, 6.5, 8.0):
                    for side, bucket in ((+1.0, h1_cands), (-1.0, h2_cands)):
                        orig = tag_com + off_away * away + (side * off_lat_mag) * lat + off_ax * ax_perp
                        for hd in cand_h_dirs:
                            h_seg = _build_ideal_helix_segment(10, orig, hd, -away, seq=("SAAAAAAAAA" if side > 0 else "AAAAAAAAAA"))
                            h_pts = np.array([xyz for _, rd in h_seg for xyz in rd.values()], dtype=np.float64)
                            d_min = float(np.linalg.norm(h_pts[:, None, :] - avoid_for_h[None, :, :], axis=-1).min())
                            if d_min < 2.80:
                                continue
                            if _tag_cone_hits(h_pts, tag_res) > 0:
                                continue
                            h_com_d = float(np.linalg.norm(h_pts.mean(axis=0) - tag_com))
                            bucket.append((h_com_d, h_pts, h_seg))
        h1_cands.sort(key=lambda x: x[0])
        h2_cands.sort(key=lambda x: x[0])

        best_pair: Optional[Tuple[List[Tuple[str, Dict[str, np.ndarray]]], List[Tuple[str, Dict[str, np.ndarray]]], float]] = None
        for d1, p1, s1 in h1_cands[:80]:
            for d2, p2, s2 in h2_cands[:80]:
                d_hh = float(np.linalg.norm(p1[:, None, :] - p2[None, :, :], axis=-1).min())
                if d_hh < 2.80:
                    continue
                best_pair = (s1, s2, min(d1, d2, d_hh))
                break
            if best_pair is not None:
                break
        if best_pair is None:
            raise RuntimeError(f"{subtrack}: failed collision-free Track-2 radial helix cradle placement (>= 2.80 A).")
        h1, h2, _ = best_pair

        catcher_motif = [
            (cat_catcher_3, cat_catcher_res),
            ("GLU", core["glu"]),
            ("GLY", oxy_gly),
            *h1,
            *h2,
        ]
        motif_meta: Dict[str, Any] = {
            "motif_cat_idx": 1,
            "motif_glu_idx": 2,
            "motif_oxy_idx": 3,
            "motif_s_adj_idxs": [],
            "motif_helix_idxs": list(range(4, 24)),
            "s_adj_bbhbs": 0,
        }
    else:
        # Track 1: 12-aa backing helix (A4..A15) + 6-aa antiparallel S_adj (A16..A21) paired to Tag
        # Note: On intact_split, S_adj pairs to Tag[:6] so S_adj[-1].C -> Tag[0].N bridges <= 8.5 A!
        cat_catcher_res = core["asx"] if is_inv else core["lys"]
        cat_catcher_3 = "ASP" if is_inv else "LYS"

        avoid_base = np.vstack([
            np.array(list(cat_catcher_res.values()), dtype=np.float64),
            np.array(list(core["glu"].values()), dtype=np.float64),
            np.array(list(core["waters"].values()), dtype=np.float64),
            tag_all_pts,
        ])
        oxy_gly = _place_canonical_oxyanion_gly(core["od1"], core["u_od1"], avoid_base, tag_res)
        core_avoid = np.vstack([avoid_base, np.array(list(oxy_gly.values()), dtype=np.float64)])

        to_catcher = _norm(cat_catcher_res["CA"] - tag_com)
        strand_slices = (tag_res[8:14],) if mode == "intact_split" else (tag_res[8:14], tag_res[:6])

        best_sadj: Optional[List[Tuple[str, Dict[str, np.ndarray]]]] = None
        best_hb = -1
        best_clr = -1.0
        best_s_dir: Optional[np.ndarray] = None

        for strand_slice in strand_slices:
            s_ref = [r for _, r in strand_slice]
            s_cas = np.array([r["CA"] for r in s_ref], dtype=np.float64)
            s_dir = _norm(s_cas[-1] - s_cas[0])
            l_base = _norm(to_catcher - np.dot(to_catcher, s_dir) * s_dir)
            for ang_deg in range(0, 360, 15):
                lat_rot = _rodrigues(s_dir, math.radians(ang_deg)) @ l_base
                for off in (4.65, 4.85, 5.05):
                    cand, n_ideal, _ = _build_antiparallel_beta_partner(s_ref, s_dir, lat_rot, strand_offset_A=off, seq="AAAAAA")
                    if not cand or n_ideal < 6:
                        continue
                    cand_pts = np.array([xyz for _, rd in cand for xyz in rd.values()], dtype=np.float64)
                    non_ref_avoid = np.vstack([
                        np.array(list(cat_catcher_res.values()), dtype=np.float64),
                        np.array(list(core["glu"].values()), dtype=np.float64),
                        np.array(list(core["waters"].values()), dtype=np.float64),
                        np.array(list(oxy_gly.values()), dtype=np.float64),
                    ])
                    d_core = float(np.linalg.norm(cand_pts[:, None, :] - non_ref_avoid[None, :, :], axis=-1).min())
                    if d_core < 2.60:
                        continue
                    other_tag = [rd for idx_t, (_, rd) in enumerate(tag_res) if (idx_t < 8 if strand_slice is tag_res[8:14] else idx_t >= 6)]
                    if other_tag:
                        other_pts = np.array([xyz for rd in other_tag for xyz in rd.values()], dtype=np.float64)
                        d_other = float(np.linalg.norm(cand_pts[:, None, :] - other_pts[None, :, :], axis=-1).min())
                        if d_other < 2.60:
                            continue
                        d_core = min(d_core, d_other)
                    if _tag_cone_hits(cand_pts, tag_res) > 0:
                        continue
                    if mode == "intact_split":
                        # Option A: Tag[-1].C -> S_adj[0].N bridge <= 8.5 A
                        d_br = float(np.linalg.norm(tag_res[-1][1]["C"] - cand[0][1]["N"]))
                        if d_br > 8.50:
                            continue
                    hbs = _count_bb_hbonds_between(cand, tag_res, cutoff=3.25)
                    if hbs < 6:
                        continue
                    if (hbs, d_core) > (best_hb, best_clr):
                        best_hb = hbs
                        best_clr = d_core
                        best_sadj = cand
                        best_s_dir = s_dir

        assert best_sadj is not None and best_hb >= 6 and best_s_dir is not None, (
            f"{subtrack}: failed >=6 true 1-to-1 bbHBs <=3.25 A (got {best_hb}, clr={best_clr:.2f})"
        )

        # Place 12-aa backing alpha-helix behind S_adj (sweeping offset & tilt for >= 2.65 A clearance + 0 cone hits)
        sadj_cas = np.array([rd["CA"] for _, rd in best_sadj], dtype=np.float64)
        sadj_com = sadj_cas.mean(axis=0)
        away_from_tag = _norm(sadj_com - tag_com)
        lat_h = _norm(np.cross(best_s_dir, away_from_tag))
        sadj_pts = np.array([xyz for _, rd in best_sadj for xyz in rd.values()], dtype=np.float64)
        avoid_for_hback = np.vstack([core_avoid, sadj_pts])

        h_back: Optional[List[Tuple[str, Dict[str, np.ndarray]]]] = None
        best_hb_clr = -1.0
        for h_off_away in (9.5, 11.0, 12.5, 14.0):
            for h_off_lat in (0.0, -2.5, 2.5, -4.5, 4.5):
                for h_off_ax in (-3.0, 0.0, 3.0):
                    for h_dir in (best_s_dir, -best_s_dir):
                        h_orig = sadj_com + h_off_away * away_from_tag + h_off_lat * lat_h + h_off_ax * best_s_dir
                        cand_hb = _build_ideal_helix_segment(12, h_orig, h_dir, -away_from_tag, seq="A" * 12)
                        hb_pts = np.array([xyz for _, rd in cand_hb for xyz in rd.values()], dtype=np.float64)
                        d_min = float(np.linalg.norm(hb_pts[:, None, :] - avoid_for_hback[None, :, :], axis=-1).min())
                        if d_min < 2.65:
                            continue
                        if _tag_cone_hits(hb_pts, tag_res) > 0:
                            continue
                        if d_min > best_hb_clr:
                            best_hb_clr = d_min
                            h_back = cand_hb
        if h_back is None:
            raise RuntimeError(f"{subtrack}: failed collision-free H_back placement.")

        if mode == "intact_split":
            # Option A intact order: Tag(1..14) + S_adj(15..20) + Cat(21) + Glu(22) + Oxy(23) + H_back(24..35)
            catcher_motif = [
                *best_sadj,     # post-split 1..6 (motif A15..A20)
                (cat_catcher_3, cat_catcher_res),  # post-split 7 (motif A21)
                ("GLU", core["glu"]),              # post-split 8 (motif A22)
                ("GLY", oxy_gly),                  # post-split 9 (motif A23)
                *h_back,        # post-split 10..21 (motif A24..A35)
            ]
            motif_meta = {
                "motif_cat_idx": 7,
                "motif_glu_idx": 8,
                "motif_oxy_idx": 9,
                "motif_s_adj_idxs": list(range(1, 7)),
                "motif_helix_idxs": list(range(10, 22)),
                "s_adj_bbhbs": best_hb,
            }
        else:
            # Templated 2-chain Catcher order: 1=Cat, 2=Glu, 3=Oxy, 4..9=S_adj, 10..21=H_back
            catcher_motif = [
                (cat_catcher_3, cat_catcher_res),
                ("GLU", core["glu"]),
                ("GLY", oxy_gly),
                *best_sadj,     # indices 4..9
                *h_back,        # indices 10..21
            ]
            motif_meta = {
                "motif_cat_idx": 1,
                "motif_glu_idx": 2,
                "motif_oxy_idx": 3,
                "motif_s_adj_idxs": list(range(4, 10)),
                "motif_helix_idxs": list(range(10, 22)),
                "s_adj_bbhbs": best_hb,
            }

    # Build either 2-chain (templated) OR 1-chain intact (Option A: Tag -> E_cut:3 -> Catcher)
    if mode == "intact_split":
        intact_chain = [*tag_res, *catcher_motif]
        chains: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]] = {
            "A": intact_chain,
            "W": [("NH3", {"O": core["waters"]["W1"]})],
            "X": [("NH3", {"O": core["waters"]["W2"]})],
            "Y": [("NH3", {"O": core["waters"]["W3"]})],
        }
        cat_a_idx = len(tag_res) + motif_meta["motif_cat_idx"]
        tag_cat_in_motif = cat_tag_idx0 + 1
        bond = None if ts1_fallback else (("A", cat_a_idx, "NZ" if not is_inv else "CG"), ("A", tag_cat_in_motif, "CG" if not is_inv else "NZ"))
        motif_meta["n_turn_cut"] = 3
        motif_meta["motif_catcher_part_len"] = len(catcher_motif)
        motif_meta["motif_tag_len"] = len(tag_res)
    else:
        chains = {
            "A": catcher_motif,
            "B": tag_res,
            "W": [("NH3", {"O": core["waters"]["W1"]})],
            "X": [("NH3", {"O": core["waters"]["W2"]})],
            "Y": [("NH3", {"O": core["waters"]["W3"]})],
        }
        bond = None if ts1_fallback else (
            ("B" if (is_inv or is_mc5h) else "A", cat_tag_idx0 + 1 if (is_inv or is_mc5h) else 1, "NZ"),
            ("A" if (is_inv or is_mc5h) else "B", 1 if (is_inv or is_mc5h) else cat_tag_idx0 + 1, "CG"),
        )
        motif_meta["n_turn_cut"] = 0
        motif_meta["motif_catcher_part_len"] = len(catcher_motif)
        motif_meta["motif_tag_len"] = len(tag_res)

    # Mandatory post-build geometry gate (P0-5)
    geom_val = validate_wave2_motif(chains, subtrack, mode, motif_meta, cat_tag_idx0)

    tag_nc = float(np.linalg.norm(tag_res[0][1]["N"] - tag_res[-1][1]["C"]))
    pdb_path = out_dir / f"{subtrack}_motif.pdb"
    cif_path = out_dir / f"{subtrack}_motif.cif"
    if "B" in chains:
        write_pdb_and_cif(chains, bond, pdb_path, cif_path, exit_resname="NH3")
    else:
        _write_single_or_multi_pdb_and_cif(chains, pdb_path, cif_path, exit_resname="NH3")
    if bond is not None and "B" in chains:
        rfd4_cif = out_dir / f"{subtrack}_motif_rfd4.cif"
        write_pdb_and_cif(chains, None, out_dir / f"{subtrack}_motif_rfd4.pdb", rfd4_cif, exit_resname="NH3")
    else:
        rfd4_cif = cif_path

    return {
        "subtrack": subtrack,
        "chemistry": chemistry,
        "mode": mode,
        "pdb_path": str(pdb_path),
        "cif_path": str(cif_path),
        "rfd4_cif_path": str(rfd4_cif),
        "tag_seq": tag_seq,
        "tag_len": len(tag_res),
        "tag_nc_A": round(tag_nc, 2),
        "cat_tag_idx1": cat_tag_idx0 + 1,
        "validation": geom_val,
        **motif_meta,
    }


def _split_5(rem: int) -> Tuple[int, int, int, int, int]:
    a = max(5, int(round(rem * 0.20)))
    b = max(5, int(round(rem * 0.20)))
    c = max(5, int(round(rem * 0.20)))
    d = max(5, int(round(rem * 0.20)))
    e = max(4, rem - a - b - c - d)
    return a, b, c, d, e


def build_rfd4_wave2_spec(motif: Dict[str, Any], target_catcher_len: int) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build RFD4-Proteina v0.0.3 condition-spec YAML + post-insertion metadata."""
    sub = motif["subtrack"]
    chem = motif["chemistry"]
    mode = motif["mode"]
    is_inv = chem == "MC_4H_inv"
    is_mc5h = chem == "MC_5H"
    m_len = int(motif["motif_catcher_part_len"])
    rem = target_catcher_len - m_len
    n1, n2, n3, n4, n5 = _split_5(rem)
    cath_label = "1.10.x" if ("t2_helix" in sub or "t2_mc5h" in sub) else ("3.30.x" if target_catcher_len <= 90 else "3.10.x")

    tag_len = int(motif["tag_len"])
    cat_tag_idx1 = int(motif["cat_tag_idx1"])
    if "t2_helix" in sub or "t2_mc5h" in sub:
        contig_c = f"E1:{n1}, A1, E2:{n2}, A2, E3:{n3}, A3, E4:{n4}, A4-13, E5:{n5}, A14-23"
        cat_post = 1 + n1
        glu_post = 2 + n1 + n2
        oxy_post = 3 + n1 + n2 + n3
        helix_post = list(range(4 + n1 + n2 + n3 + n4, 14 + n1 + n2 + n3 + n4)) + list(range(14 + n1 + n2 + n3 + n4 + n5, 24 + n1 + n2 + n3 + n4 + n5))
        sadj_post: List[int] = []
        crd_sel = [
            {"select": "sel('A/*/[1, 2]')"},
            {"select": "sel('A/*/3/[N,CA,C,O]')"},
            {"select": "sel('A/*/[4-23]/[N,CA,C,O]')"},
        ]
        seq_sel_a = [{"select": "sel('A/*/[1, 2]')"}]
        sec_sheet: List[Dict[str, str]] = []
        sec_helix = [{"select": "sel('A/*/[4-23]')"}]
    elif mode == "intact_split":
        # Option A: A1-14=Tag, E1:3=cut, A15-20=S_adj, E2:n1, A21=Cat, E3:n2, A22=Glu, E4:n3, A23=Oxy, E5:n4, A24-35=H_back, E6:n5
        n_turn = int(motif["n_turn_cut"])
        sadj_post = list(range(1, 7))
        cat_post = 7 + n1
        glu_post = 8 + n1 + n2
        oxy_post = 9 + n1 + n2 + n3
        helix_post = list(range(10 + n1 + n2 + n3 + n4, 22 + n1 + n2 + n3 + n4))
        contig_c = f"A15-20, E2:{n1}, A21, E3:{n2}, A22, E4:{n3}, A23, E5:{n4}, A24-35, E6:{n5}"
        crd_sel = [
            {"select": "sel('A/*/[15-20]/[N,CA,C,O]')"},
            {"select": "sel('A/*/[21, 22]')"},
            {"select": "sel('A/*/23/[N,CA,C,O]')"},
            {"select": "sel('A/*/[24-35]/[N,CA,C,O]')"},
        ]
        seq_sel_a = [{"select": "sel('A/*/[21, 22]')"}]
        sec_sheet = [{"select": "sel('A/*/[15-20]')"}]
        sec_helix = [{"select": "sel('A/*/[24-35]')"}]
    else:
        # Templated 2-chain Track 1: 1=Cat, 2=Glu, 3=Oxy, 4..9=S_adj, 10..21=H_back
        contig_c = f"E1:{n1}, A1, E2:{n2}, A2, E3:{n3}, A3, E4:{n4}, A4-9, E5:{n5}, A10-21"
        cat_post = 1 + n1
        glu_post = 2 + n1 + n2
        oxy_post = 3 + n1 + n2 + n3
        sadj_post = list(range(4 + n1 + n2 + n3 + n4, 10 + n1 + n2 + n3 + n4))
        helix_post = list(range(10 + n1 + n2 + n3 + n4 + n5, 22 + n1 + n2 + n3 + n4 + n5))
        crd_sel = [
            {"select": "sel('A/*/[1, 2]')"},
            {"select": "sel('A/*/3/[N,CA,C,O]')"},
            {"select": "sel('A/*/[4-21]/[N,CA,C,O]')"},
        ]
        seq_sel_a = [{"select": "sel('A/*/[1, 2]')"}]
        sec_sheet = [{"select": "sel('A/*/[4-9]')"}]
        sec_helix = [{"select": "sel('A/*/[10-21]')"}]

    if mode == "intact_split":
        n_turn = int(motif["n_turn_cut"])
        contig = f"A1-{tag_len}, E1:{n_turn}, {contig_c}, /0, W1, /0, X1, /0, Y1"
        crd_sel.insert(0, {"select": f"sel('A/*/[1-{tag_len}]/[N,CA,C,O]')"})
        crd_sel.insert(1, {"select": f"sel('A/*/{cat_tag_idx1}')"})
        seq_sel = [{"select": f"sel('A/*/{cat_tag_idx1}')"}] + seq_sel_a
        sec_sheet.append({"select": "sel('A/*/[2-6, 9-13]')"})
        cys_sel = [{"select": "sel('A')"}]
    else:
        contig = f"{contig_c}, /0, B1-{tag_len}, /0, W1, /0, X1, /0, Y1"
        crd_sel.extend([
            {"select": f"sel('B/*/[1-{tag_len}]/[N,CA,C,O]')"},
            {"select": f"sel('B/*/{cat_tag_idx1}')"},
        ])
        seq_sel = seq_sel_a + [{"select": f"sel('B/*/{cat_tag_idx1}')"}]
        if not ("t2_helix" in sub or "t2_mc5h" in sub):
            sec_sheet.append({"select": "sel('B/*/[2-6, 9-13]')"})
        else:
            sec_helix.append({"select": "sel('B/*/[2-13]')"})
        cys_sel = [{"select": "sel('A')"}, {"select": "sel('B')"}]

    ras_sel = "sel('A/*/[21, 22]')" if mode == "intact_split" else "sel('A/*/[1, 2]')"
    conditions: Dict[str, Any] = {
        "C_CRDGRP": {
            1: crd_sel + [{"select": "sel('W')"}, {"select": "sel('X')"}, {"select": "sel('Y')"}]
        },
        "C_SEQ": {True: seq_sel},
        "C_RAS": {"BURIED": [{"select": ras_sel}]},
        "C_CATH": {cath_label: [{"select": "sel('A')"}]},
        "C_SEQ_PROB_CYS": {0.0: cys_sel},
    }
    if sec_sheet or sec_helix:
        c_sec: Dict[str, Any] = {}
        if sec_sheet:
            c_sec["SHEET"] = sec_sheet
        if sec_helix:
            c_sec["HELIX"] = sec_helix
        conditions["C_SEC"] = c_sec

    spec = {
        f"{sub}_L{target_catcher_len}": {
            "input": str(motif["rfd4_cif_path"]),
            "input_as_annotated_cif": False,
            "contig": contig,
            "conditions": conditions,
        }
    }

    cat_aa = "N" if is_mc5h else ("D" if is_inv else "K")
    tag_cat_aa = "K" if (is_inv or is_mc5h) else "D"
    meta = {
        "subtrack": sub,
        "chemistry": chem,
        "mode": mode,
        "generator": "rfd4",
        "target_catcher_len": target_catcher_len,
        "n_turn_cut": int(motif["n_turn_cut"]),
        "tag_len": tag_len,
        "split_cut_1based": [tag_len + 1, tag_len + int(motif["n_turn_cut"])] if mode == "intact_split" else None,
        "triad_catcher_res": [cat_post, glu_post],
        "oxy_catcher_res": oxy_post,
        "s_adj_catcher_res": sadj_post,
        "helix_catcher_res": helix_post,
        "expected_catcher_aa": {str(cat_post): cat_aa, str(glu_post): "E"},
        "cat_tag_res": cat_tag_idx1,
        "expected_tag_aa": {str(cat_tag_idx1): tag_cat_aa},
        "self_lock_ban_aa": "K" if (is_inv or is_mc5h) else "D",
    }
    return spec, meta


def build_boltzgen_wave2_spec(motif: Dict[str, Any], target_catcher_len: int) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build BoltzGen v0.3.2 YAML spec + post-insertion metadata."""
    sub = motif["subtrack"]
    chem = motif["chemistry"]
    mode = motif["mode"]
    is_inv = chem == "MC_4H_inv"
    is_mc5h = chem == "MC_5H"
    m_len = int(motif["motif_catcher_part_len"])
    rem = target_catcher_len - m_len
    n1, n2, n3, n4, n5 = _split_5(rem)
    tag_len = int(motif["tag_len"])
    cat_tag_idx1 = int(motif["cat_tag_idx1"])

    if "t2_helix" in sub or "t2_mc5h" in sub:
        insertions = [
            {"insertion": {"id": "A", "res_index": 1, "num_residues": f"{n1}..{n1}"}},
            {"insertion": {"id": "A", "res_index": 2, "num_residues": f"{n2}..{n2}"}},
            {"insertion": {"id": "A", "res_index": 3, "num_residues": f"{n3}..{n3}"}},
            {"insertion": {"id": "A", "res_index": 4, "num_residues": f"{n4}..{n4}", "secondary_structure": "HELIX"}},
            {"insertion": {"id": "A", "res_index": 14, "num_residues": f"{n5}..{n5}"}},
        ]
        sadj_post = []
        helix_post = list(range(4 + n1 + n2 + n3 + n4, 14 + n1 + n2 + n3 + n4)) + list(range(14 + n1 + n2 + n3 + n4 + n5, 24 + n1 + n2 + n3 + n4 + n5))
        cat_post = 1 + n1
        glu_post = 2 + n1 + n2
        oxy_post = 3 + n1 + n2 + n3
    elif mode == "intact_split":
        n_turn = int(motif["n_turn_cut"])
        insertions = [
            {"insertion": {"id": "A", "res_index": 15, "num_residues": f"{n_turn}..{n_turn}"}},
            {"insertion": {"id": "A", "res_index": 21, "num_residues": f"{n1}..{n1}"}},
            {"insertion": {"id": "A", "res_index": 22, "num_residues": f"{n2}..{n2}"}},
            {"insertion": {"id": "A", "res_index": 23, "num_residues": f"{n3}..{n3}"}},
            {"insertion": {"id": "A", "res_index": 24, "num_residues": f"{n4}..{n4}", "secondary_structure": "HELIX"}},
            {"insertion": {"id": "A", "res_index": 36, "num_residues": f"{n5}..{n5}"}},
        ]
        sadj_post = list(range(1, 7))
        cat_post = 7 + n1
        glu_post = 8 + n1 + n2
        oxy_post = 9 + n1 + n2 + n3
        helix_post = list(range(10 + n1 + n2 + n3 + n4, 22 + n1 + n2 + n3 + n4))
    else:
        insertions = [
            {"insertion": {"id": "A", "res_index": 1, "num_residues": f"{n1}..{n1}"}},
            {"insertion": {"id": "A", "res_index": 2, "num_residues": f"{n2}..{n2}"}},
            {"insertion": {"id": "A", "res_index": 3, "num_residues": f"{n3}..{n3}"}},
            {"insertion": {"id": "A", "res_index": 4, "num_residues": f"{n4}..{n4}"}},
            {"insertion": {"id": "A", "res_index": 10, "num_residues": f"{n5}..{n5}", "secondary_structure": "HELIX"}},
        ]
        sadj_post = list(range(4 + n1 + n2 + n3 + n4, 10 + n1 + n2 + n3 + n4))
        helix_post = list(range(10 + n1 + n2 + n3 + n4 + n5, 22 + n1 + n2 + n3 + n4 + n5))
        cat_post = 1 + n1
        glu_post = 2 + n1 + n2
        oxy_post = 3 + n1 + n2 + n3

    if mode == "intact_split":
        n_turn = int(motif["n_turn_cut"])
        not_design_list = [
            {"chain": {"id": "A", "res_index": f"{cat_tag_idx1},21,22"}},
            {"chain": {"id": "W"}},
            {"chain": {"id": "X"}},
            {"chain": {"id": "Y"}},
        ]
        struct_groups = [
            {"group": {"id": "A", "visibility": 1}},
            {"group": {"id": "W", "visibility": 1}},
            {"group": {"id": "X", "visibility": 1}},
            {"group": {"id": "Y", "visibility": 1}},
        ]
        binding_types: List[Dict[str, Any]] = []
        total_complex_len = target_catcher_len + n_turn + tag_len + 3
    else:
        not_design_list = [
            {"chain": {"id": "A", "res_index": "1,2"}},
            {"chain": {"id": "B", "res_index": str(cat_tag_idx1)}},
            {"chain": {"id": "W"}},
            {"chain": {"id": "X"}},
            {"chain": {"id": "Y"}},
        ]
        struct_groups = [
            {"group": {"id": "A", "visibility": 1}},
            {"group": {"id": "B", "visibility": 1}},
            {"group": {"id": "W", "visibility": 1}},
            {"group": {"id": "X", "visibility": 1}},
            {"group": {"id": "Y", "visibility": 1}},
        ]
        binding_types = [{"chain": {"id": "B", "binding": "all"}}]
        total_complex_len = target_catcher_len + tag_len + 3

    file_dict: Dict[str, Any] = {
        "path": str(motif["cif_path"]),
        "msa": "empty",
        "include": "all",
        "structure_groups": struct_groups,
        "not_design": not_design_list,
        "design_insertions": insertions,
    }
    if binding_types:
        file_dict["binding_types"] = binding_types

    spec = {
        "entities": [{"file": file_dict}],
        "constraints": [{"total_len": {"min": total_complex_len, "max": total_complex_len}}],
    }

    cat_aa = "N" if is_mc5h else ("D" if is_inv else "K")
    tag_cat_aa = "K" if (is_inv or is_mc5h) else "D"
    meta = {
        "subtrack": sub,
        "chemistry": chem,
        "mode": mode,
        "generator": "boltzgen",
        "target_catcher_len": target_catcher_len,
        "n_turn_cut": int(motif["n_turn_cut"]),
        "tag_len": tag_len,
        "split_cut_1based": [tag_len + 1, tag_len + int(motif["n_turn_cut"])] if mode == "intact_split" else None,
        "triad_catcher_res": [cat_post, glu_post],
        "oxy_catcher_res": oxy_post,
        "s_adj_catcher_res": sadj_post,
        "helix_catcher_res": helix_post,
        "expected_catcher_aa": {str(cat_post): cat_aa, str(glu_post): "E"},
        "cat_tag_res": cat_tag_idx1,
        "expected_tag_aa": {str(cat_tag_idx1): tag_cat_aa},
        "self_lock_ban_aa": "K" if (is_inv or is_mc5h) else "D",
    }
    return spec, meta


def split_intact_to_complex(
    intact_pdb_or_cif: Path,
    meta: Dict[str, Any],
    out_pdb: Path,
) -> Path:
    """Convert an intact-fold-then-split single-chain backbone into 2-chain (A=Catcher, B=Tag) PDB & verify triad."""
    from Bio.PDB import MMCIFParser, PDBIO, PDBParser
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    parser = MMCIFParser(QUIET=True) if intact_pdb_or_cif.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    src = parser.get_structure("intact", str(intact_pdb_or_cif))[0]
    a_res = [r for r in src["A"].get_residues() if r.id[0] == " "]
    c_len = int(meta["target_catcher_len"])
    n_turn = int(meta["n_turn_cut"])
    t_len = int(meta["tag_len"])
    if len(a_res) != c_len + n_turn + t_len:
        raise ValueError(f"Expected {c_len + n_turn + t_len} intact residues, got {len(a_res)} in {intact_pdb_or_cif}")

    new_s = Structure("split")
    new_m = Model(0)
    new_s.add(new_m)

    # Option A intact order: B = a_res[:t_len], turn = a_res[t_len : t_len + n_turn], A = a_res[t_len + n_turn :]
    ch_b = Chain("B")
    for idx, r in enumerate(a_res[:t_len], 1):
        rc = r.copy()
        rc.id = (" ", idx, " ")
        ch_b.add(rc)

    ch_a = Chain("A")
    for idx, r in enumerate(a_res[t_len + n_turn :], 1):
        rc = r.copy()
        rc.id = (" ", idx, " ")
        ch_a.add(rc)

    new_m.add(ch_a)
    new_m.add(ch_b)

    # P0-2 post-split identity verification
    a_by_idx = {int(r.id[1]): THREE_TO_ONE.get(r.resname.strip(), "X") for r in ch_a.get_residues()}
    b_by_idx = {int(r.id[1]): THREE_TO_ONE.get(r.resname.strip(), "X") for r in ch_b.get_residues()}
    for rstr, exp_aa in meta.get("expected_catcher_aa", {}).items():
        rnum = int(rstr)
        got = a_by_idx.get(rnum, "?")
        if got != exp_aa:
            raise ValueError(f"Post-split Catcher residue A{rnum}={got} != expected {exp_aa} in {intact_pdb_or_cif}")
    for rstr, exp_aa in meta.get("expected_tag_aa", {}).items():
        rnum = int(rstr)
        got = b_by_idx.get(rnum, "?")
        if got != exp_aa:
            raise ValueError(f"Post-split Tag residue B{rnum}={got} != expected {exp_aa} in {intact_pdb_or_cif}")

    for dummy_id in ("W", "X", "Y"):
        if dummy_id in src:
            new_m.add(src[dummy_id].copy())

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(new_s)
    io.save(str(out_pdb))
    return out_pdb


def generate_all_wave2_specs(out_dir: Path, total_budget_per_gen: int = 160) -> Dict[str, Any]:
    """Generate all Wave-2 v3.0 motifs, RFD4 YAMLs, BoltzGen YAMLs, and manifest."""
    motif_dir = out_dir / "motifs"
    rfd4_dir = out_dir / "rfd4"
    bg_dir = out_dir / "boltzgen"
    motif_dir.mkdir(parents=True, exist_ok=True)
    rfd4_dir.mkdir(parents=True, exist_ok=True)
    bg_dir.mkdir(parents=True, exist_ok=True)

    motifs: Dict[str, Dict[str, Any]] = {}
    entries: List[Dict[str, Any]] = []
    for spec_cfg in WAVE2_PORTFOLIO_SPECS:
        sub = spec_cfg["subtrack"]
        motif = build_wave2_motif(sub, spec_cfg["chemistry"], spec_cfg["mode"], motif_dir, ts1_fallback=True)
        motifs[sub] = motif
        sub_total = max(1, int(round(total_budget_per_gen * float(spec_cfg["weight"]))))
        for length, lw in zip(spec_cfg["lengths"], spec_cfg["len_weights"]):
            n_bb = max(1, int(round(sub_total * float(lw))))
            rfd4_yaml, rfd4_meta = build_rfd4_wave2_spec(motif, length)
            bg_yaml, bg_meta = build_boltzgen_wave2_spec(motif, length)

            r_yp = rfd4_dir / f"{sub}_L{length}_rfd4.yaml"
            r_mp = rfd4_dir / f"{sub}_L{length}_rfd4_meta.json"
            r_yp.write_text(yaml.safe_dump(rfd4_yaml, sort_keys=False))
            r_mp.write_text(json.dumps(rfd4_meta, indent=2) + "\n")

            b_yp = bg_dir / f"{sub}_L{length}_bg.yaml"
            b_mp = bg_dir / f"{sub}_L{length}_bg_meta.json"
            b_yp.write_text(yaml.safe_dump(bg_yaml, sort_keys=False))
            b_mp.write_text(json.dumps(bg_meta, indent=2) + "\n")

            entries.append({
                "subtrack": sub,
                "chemistry": spec_cfg["chemistry"],
                "fold": spec_cfg["fold"],
                "mode": spec_cfg["mode"],
                "length": length,
                "n_backbones": n_bb,
                "rfd4_yaml": str(r_yp),
                "rfd4_meta": str(r_mp),
                "boltzgen_yaml": str(b_yp),
                "boltzgen_meta": str(b_mp),
            })

    manifest = {
        "version": "wave2_v30",
        "total_budget_per_gen_requested": total_budget_per_gen,
        "total_rfd4_backbones": sum(e["n_backbones"] for e in entries),
        "total_boltzgen_backbones": sum(e["n_backbones"] for e in entries),
        "motifs": motifs,
        "specs": entries,
    }
    manifest_path = out_dir / "wave2_specs_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / "data" / "wave2_v30_specs",
    )
    parser.add_argument("--budget-per-gen", type=int, default=160)
    args = parser.parse_args()
    manifest = generate_all_wave2_specs(args.out_dir, total_budget_per_gen=args.budget_per_gen)
    print(
        f"Built Wave-2 v3.0 specs: {len(manifest['motifs'])} motifs, "
        f"{len(manifest['specs'])} length-bins, "
        f"{manifest['total_rfd4_backbones']} RFD4 + {manifest['total_boltzgen_backbones']} BoltzGen bb -> {args.out_dir}"
    )


if __name__ == "__main__":
    main()
