#!/usr/bin/env python3
"""Wave-2B v3.1 Arms A & C: RFD4-Proteina Minimal-Triad & C1 Schellman U-Bent Helical Latch.

- Arm A (32 RFD4 backbones -> Top 12 designs):
    50% A1 (2-chain minimal 3-res triad, MC_4H_std, tight 5.0-6.5 A U-hairpin)
    50% A2 (intact-split minimal 3-res triad, MC_4H_inv, tight 5.0-6.5 A U-hairpin)
- Arm C (24 RFD4 backbones -> Top 12 designs):
    100% C1 (14-aa N-capped 1.7-turn helix + B9=G Schellman alphaL turn + return arm,
             d_NC = 5.5-7.5 A, minimal Catcher triad with 50% 0-helix / 50% 1-helix)
- BoltzGen v0.3.2 is 100% quarantined per Round 5C.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import yaml
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure
from scipy.optimize import minimize

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for p in (str(SCRIPT_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import (  # noqa: E402
    ONE_TO_THREE,
    THREE_TO_ONE,
    _build_canonical_backbone,
    _norm,
    _rodrigues,
    _rot_between,
    build_peptide_backbone,
    build_peptide_backbone_backward,
    build_sp3_reaction_core,
    compute_angle_deg,
    nerf_place,
    write_pdb_and_cif,
)
from build_wave2_intact_specs import (  # noqa: E402
    _build_ideal_helix_segment,
    _place_canonical_oxyanion_gly,
    _place_sidechain_with_bb,
    _tag_cone_hits,
    _write_single_or_multi_pdb_and_cif,
)
from run_wave2_v30_pipeline import _collect_nh3_chains  # noqa: E402
from multistate_mpnn_v31 import run_multistate_design_for_backbone  # noqa: E402
from score_bakeoff_filters import compute_caver_voronoi_exit_radius  # noqa: E402
from score_wave2_v31 import compute_halfspace_metrics, score_complex_v31  # noqa: E402

RFD4_GEN = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
RFD4_PYTHON = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
RFD4_REPO = "<DATA_ROOT>/pd/tools/rfd4_proteina"
HF_HOME_DEFAULT = "<DATA_ROOT>/hf_cache"


def _build_tight_uhairpin_tag(
    asx_res_dict: Dict[str, np.ndarray],
    tag_seq: str,
    cat_idx_0: int,
) -> List[Tuple[str, Dict[str, np.ndarray]]]:
    """Build a 14-aa tight surface U-hairpin Tag with d(B1.N, B14.C) in [5.0, 6.2] A & Guard 2 co-dir exits."""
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
        anchor_bb = {"N": asx_res_dict["N"], "CA": asx_res_dict["CA"], "C": asx_res_dict["C"], "O": anchor_o}
        bwd_specs: List[Tuple[float, float, float]] = []
        for k in range(cat_idx_0):
            pos = cat_idx_0 - 1 - k
            if pos in (0, 1):
                bwd_specs.append((sw_phi, sw_psi, 180.0))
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
        d_ca_nc = float(np.linalg.norm(all_bb[0]["CA"] - all_bb[-1]["CA"]))
        d_stalk = float(np.linalg.norm(all_bb[2]["CA"] - all_bb[11]["CA"]))
        loss = 0.0
        for d, lo, hi, w in ((d_nc, 5.0, 6.2, 25.0), (d_ca_nc, 5.0, 6.4, 25.0), (d_stalk, 4.4, 6.2, 15.0)):
            if d < lo:
                loss += w * (lo - d) ** 2
            elif d > hi:
                loss += w * (d - hi) ** 2

        # Guard 2 3-res stem chord co-directional exit
        u_n = _norm(all_bb[0]["CA"] - all_bb[3]["CA"])
        u_c = _norm(all_bb[-1]["CA"] - all_bb[-4]["CA"])
        dot_exit = float(np.dot(u_n, u_c))
        if dot_exit < 0.60:
            loss += 20.0 * (0.60 - dot_exit) ** 2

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
                    loss += 60.0 * (2.75 - d_min) ** 2
                viol = dmat[dmat < 2.60]
                if viol.size:
                    loss += float(np.sum((2.60 - viol) ** 2)) * 500.0
        return loss

    seeds = [
        np.array([-139.0, 135.0, 56.0, -132.0, -90.0, 6.0, -135.0, 135.0, -130.0, 135.0]),
        np.array([-135.0, 138.0, 62.0, 32.0, 88.0, 8.0, -135.0, 138.0, -125.0, 135.0]),
    ]
    bounds = [
        (-155.0, -115.0), (115.0, 155.0),
        (-120.0, 120.0), (-150.0, 150.0),
        (-120.0, 120.0), (-60.0, 60.0),
        (-155.0, -115.0), (115.0, 155.0),
        (-155.0, -100.0), (110.0, 155.0),
    ]
    best_x = seeds[0]
    best_val = 1e18
    for s in seeds:
        res = minimize(_objective, s, method="L-BFGS-B", bounds=bounds, options={"maxiter": 160, "ftol": 1e-5})
        if res.fun < best_val:
            best_val = float(res.fun)
            best_x = res.x
        if best_val < 0.05:
            break
    _, tag_res = _assemble(best_x)
    return tag_res


def _build_c1_schellman_ulatch_tag(
    asx_res_dict: Dict[str, np.ndarray],
    cat_res_dict: Dict[str, np.ndarray],
    tag_seq: str = "GSAAADAAVGVPGS",
    cat_idx_0: int = 5,
) -> List[Tuple[str, Dict[str, np.ndarray]]]:
    """Build 14-aa Arm C1 Tag: B1-2 stem -> B3-8 1.7-turn helix (B6=D) -> B9=G alphaL turn -> B10-14 return arm."""
    cat_pt = cat_res_dict.get("NZ", cat_res_dict.get("CA"))

    def _assemble(params: np.ndarray) -> Tuple[List[Dict[str, np.ndarray]], List[Tuple[str, Dict[str, np.ndarray]]]]:
        phi_s, psi_s, phi_h, psi_h, phi_g, psi_g, phi_r1, psi_r1, phi_r2, psi_r2 = params
        # Forward from B6 (idx 5): B7(6)=H, B8(7)=H, B9(8)=alphaL Gly, B10(9)=r1, B11-14(10..13)=r2
        fwd_specs: List[Tuple[float, float, float]] = [
            (phi_h, psi_h, 180.0),   # B7 (idx 6)
            (phi_h, psi_h, 180.0),   # B8 (idx 7)
            (phi_g, psi_g, 180.0),   # B9 = G Schellman alphaL (idx 8)
            (phi_r1, psi_r1, 180.0), # B10 (idx 9)
            (phi_r2, psi_r2, 180.0), # B11 (idx 10)
            (phi_r2, psi_r2, 180.0), # B12 (idx 11)
            (phi_r2, psi_r2, 180.0), # B13 (idx 12)
            (phi_r2, psi_r2, 180.0), # B14 (idx 13)
        ]
        fwd_bb = build_peptide_backbone(
            asx_res_dict["N"], asx_res_dict["CA"], asx_res_dict["C"], psi_h, fwd_specs
        )
        anchor_o = nerf_place(
            asx_res_dict["N"], asx_res_dict["CA"], asx_res_dict["C"], 1.231, 120.8, psi_h + 180.0
        )
        anchor_bb = {"N": asx_res_dict["N"], "CA": asx_res_dict["CA"], "C": asx_res_dict["C"], "O": anchor_o}

        # Backward from B6 (idx 5): B5(4)=H, B4(3)=H, B3(2)=H, B2(1)=stem/cap, B1(0)=stem
        bwd_specs = [
            (phi_h, psi_h, 180.0),  # B5
            (phi_h, psi_h, 180.0),  # B4
            (phi_h, psi_h, 180.0),  # B3
            (phi_s, psi_s, 180.0),  # B2
            (phi_s, psi_s, 180.0),  # B1
        ]
        bwd_bb = build_peptide_backbone_backward(
            asx_res_dict["N"], asx_res_dict["CA"], asx_res_dict["C"], phi_h, bwd_specs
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
        d_ca_nc = float(np.linalg.norm(all_bb[0]["CA"] - all_bb[-1]["CA"]))
        loss = 0.0
        for d, lo, hi, w in ((d_nc, 5.5, 6.8, 30.0), (d_ca_nc, 5.5, 7.2, 25.0)):
            if d < lo:
                loss += w * (lo - d) ** 2
            elif d > hi:
                loss += w * (d - hi) ** 2

        # Guard 2 3-res stem chord co-directional outward exit + apex catalytic orientation
        u_n = _norm(all_bb[0]["CA"] - all_bb[3]["CA"])
        u_c = _norm(all_bb[-1]["CA"] - all_bb[-4]["CA"])
        dot_exit = float(np.dot(u_n, u_c))
        if dot_exit < 0.50:
            loss += 25.0 * (0.50 - dot_exit) ** 2
        u_host = _norm(u_n + u_c)
        tag_com = np.mean([b["CA"] for b in all_bb], axis=0)
        u_cat = _norm(cat_pt - tag_com)
        com_dot = float(np.dot(u_cat, u_host))
        if com_dot > -0.50:
            loss += 30.0 * (com_dot + 0.50) ** 2

        # Intra-Tag clashes
        res_pts = [np.array(list(r.values()), dtype=np.float64) for _, r in tag_out]
        for i in range(len(res_pts)):
            for j in range(i + 2, len(res_pts)):
                dmat = np.linalg.norm(res_pts[i][:, None, :] - res_pts[j][None, :, :], axis=-1)
                d_min = float(dmat.min())
                if d_min < 2.65:
                    loss += 60.0 * (2.65 - d_min) ** 2
                viol = dmat[dmat < 2.50]
                if viol.size:
                    loss += float(np.sum((2.50 - viol) ** 2)) * 500.0
        return loss

    seeds = [
        np.array([-135.0, 145.0, -57.0, -47.0, 85.0, 20.0, -90.0, 145.0, -120.0, 135.0]),
        np.array([-110.0, 140.0, -60.0, -45.0, 95.0, 10.0, -75.0, 140.0, -135.0, 145.0]),
        np.array([-140.0, 130.0, -58.0, -48.0, 75.0, 35.0, -110.0, 130.0, -115.0, 130.0]),
    ]
    bounds = [
        (-155.0, -70.0), (110.0, 165.0),   # B1-B2 stem
        (-68.0, -50.0), (-55.0, -38.0),    # B3-B8 helix
        (60.0, 115.0), (-15.0, 55.0),      # B9 Schellman alphaL-Gly
        (-135.0, -60.0), (110.0, 165.0),   # B10 breaker
        (-150.0, -75.0), (110.0, 165.0),   # B11-B14 return arm
    ]
    best_x = seeds[0]
    best_val = 1e18
    for s in seeds:
        res = minimize(_objective, s, method="L-BFGS-B", bounds=bounds, options={"maxiter": 200, "ftol": 1e-5})
        if res.fun < best_val:
            best_val = float(res.fun)
            best_x = res.x
        if best_val < 0.05:
            break
    _, tag_res = _assemble(best_x)
    return tag_res


def _validate_arm_motif(
    chains: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]],
    subtrack: str,
    mode: str,
    cat_tag_idx0: int,
    is_inv: bool,
) -> Dict[str, Any]:
    """Validate zero clashes, valid peptide/backbone geometry, d_NC, Guard 2 exit, cones, and CAVER pore."""
    if mode == "intact_split":
        a_res = chains["A"]
        tag_res = a_res[:14]
        catcher_res = a_res[14:]
        cat_catcher_entry = catcher_res[0]
        leave_cid, leave_rseq = "A", 15
    else:
        catcher_res = chains["A"]
        tag_res = chains["B"]
        cat_catcher_entry = catcher_res[0]
        leave_cid, leave_rseq = "B", cat_tag_idx0 + 1

    # Check heavy-atom clashes < 2.40 A across all protein chains (skipping sequential peptide links)
    poly_cids = [c for c in ("A", "B") if c in chains]
    prot_atoms: List[Tuple[str, int, str, np.ndarray]] = []
    for cid in poly_cids:
        for ridx, (_, adict) in enumerate(chains[cid], 1):
            for aname, xyz in adict.items():
                prot_atoms.append((cid, ridx, aname, np.asarray(xyz, dtype=np.float64)))

    clashes = []
    for i in range(len(prot_atoms)):
        c1, r1, a1, p1 = prot_atoms[i]
        for j in range(i + 1, len(prot_atoms)):
            c2, r2, a2, p2 = prot_atoms[j]
            if c1 == c2 and r1 == r2:
                continue
            if c1 == c2 and abs(r1 - r2) == 1 and {a1, a2} <= {"N", "CA", "C", "O", "CB", "CD"}:
                # Only allow sequential backbone closeness within the contiguous Tag (or contiguous H_rad)
                if c1 == "B" or (mode == "intact_split" and r1 <= 14 and r2 <= 14) or (c1 == "A" and r1 >= 4 and r2 >= 4):
                    continue
            d = float(np.linalg.norm(p1 - p2))
            if d < 2.40:
                clashes.append(f"{c1}{r1}.{a1}-{c2}{r2}.{a2}={d:.2f}")

    ca_b = np.asarray([rd["CA"] for _, rd in tag_res], dtype=np.float64)
    d_nc_atom = float(np.linalg.norm(tag_res[0][1]["N"] - tag_res[-1][1]["C"]))
    d_nc_ca = float(np.linalg.norm(ca_b[0] - ca_b[-1]))
    u_n = _norm(ca_b[0] - ca_b[3])
    u_c = _norm(ca_b[-1] - ca_b[-4])
    u_dot = float(np.dot(u_n, u_c))

    c_pts = np.array([xyz for _, ad in catcher_res for xyz in ad.values()], dtype=np.float64)
    cone_hits = _tag_cone_hits(c_pts, tag_res)

    if is_inv:
        leave_xyz = cat_catcher_entry[1]["OD2"]
    else:
        leave_xyz = tag_res[cat_tag_idx0][1]["OD2"]
    caver_atoms = [
        {
            "chain": cid,
            "resseq": ridx,
            "resname": rname,
            "atom": aname,
            "elem": aname[0],
            "xyz": np.asarray(xyz, dtype=np.float64),
            "is_het": False,
        }
        for cid in poly_cids
        for ridx, (rname, adict) in enumerate(chains[cid], 1)
        for aname, xyz in adict.items()
    ]
    caver = compute_caver_voronoi_exit_radius(caver_atoms, np.asarray(leave_xyz, dtype=np.float64), leaving_res_key=(leave_cid, leave_rseq))
    exit_r = float(caver["exit_r_min_A"])

    assert not clashes, f"{subtrack} clashes: {clashes[:5]}"
    assert 4.5 <= d_nc_atom <= 7.5, f"{subtrack} d_nc_atom={d_nc_atom:.2f} out of [4.5, 7.5]"
    assert u_dot >= 0.45, f"{subtrack} u_dot={u_dot:.3f} < 0.45"
    assert cone_hits == 0, f"{subtrack} cone_hits={cone_hits}"
    assert exit_r >= 1.25, f"{subtrack} exit_r={exit_r:.2f} < 1.25"

    return {
        "clashes": 0,
        "d_nc_atom_A": round(d_nc_atom, 2),
        "d_nc_ca_A": round(d_nc_ca, 2),
        "u_dot_chord": round(u_dot, 3),
        "cone_hits": cone_hits,
        "exit_r_min_A": round(exit_r, 3),
    }


def build_armAC_motifs_and_specs(
    out_dir: Path,
    tip_pin_mode: str = "tip_with_ca",
) -> Dict[str, Any]:
    """Build all minimal-triad Arm A and C1 Schellman Arm C motifs and RFD4 YAML specs."""
    motif_dir = out_dir / "motifs"
    rfd4_dir = out_dir / "rfd4_yamls"
    motif_dir.mkdir(parents=True, exist_ok=True)
    rfd4_dir.mkdir(parents=True, exist_ok=True)

    # Tip selection helper (Fix 1D + Carbon Guard 3)
    def _cat_crd_sel(chain: str, resid: int, resname_1: str) -> str:
        if resname_1 == "K":
            atoms = "[CA,CB,CG,CD,CE,NZ]" if tip_pin_mode == "tip_with_ca" else "[CG,CD,CE,NZ]"
        elif resname_1 == "E":
            atoms = "[CA,CB,CG,CD,OE1,OE2]" if tip_pin_mode == "tip_with_ca" else "[CB,CG,CD,OE1,OE2]"
        elif resname_1 == "D":
            atoms = "[CA,CB,CG,OD1,OD2]" if tip_pin_mode == "tip_with_ca" else "[CB,CG,OD1,OD2]"
        else:
            atoms = "[N,CA,C,O]"
        return f"sel('{chain}/*/{resid}/{atoms}')"

    # Build 3 base motifs: armA_a1_std, armA_a2_inv, armC_c1_nohelix, armC_c1_1helix
    spec_defs = [
        # Arm A1 (16 bb): 2-chain minimal-triad U-hairpin MC_4H_std
        {"key": "armA_a1_std_cath", "arm": "ArmA", "subtrack": "armA_a1_std", "chemistry": "MC_4H_std", "mode": "templated_2chain", "cath": "3.10.x", "n_bb": 8, "has_rad_helix": False, "c1_latch": False},
        {"key": "armA_a1_std_free", "arm": "ArmA", "subtrack": "armA_a1_std", "chemistry": "MC_4H_std", "mode": "templated_2chain", "cath": None, "n_bb": 8, "has_rad_helix": False, "c1_latch": False},
        # Arm A2 (16 bb): intact-split minimal-triad U-hairpin MC_4H_inv
        {"key": "armA_a2_inv_cath", "arm": "ArmA", "subtrack": "armA_a2_inv", "chemistry": "MC_4H_inv", "mode": "intact_split", "cath": "3.30.x", "n_bb": 8, "has_rad_helix": False, "c1_latch": False},
        {"key": "armA_a2_inv_free", "arm": "ArmA", "subtrack": "armA_a2_inv", "chemistry": "MC_4H_inv", "mode": "intact_split", "cath": None, "n_bb": 8, "has_rad_helix": False, "c1_latch": False},
        # Arm C1 (24 bb): 14-aa Schellman U-Bent Helical Latch MC_4H_std (50% 0-helix, 50% 1-helix)
        {"key": "armC_c1_h0_cath", "arm": "ArmC", "subtrack": "armC_c1_h0", "chemistry": "MC_4H_std", "mode": "templated_2chain", "cath": "1.10.x", "n_bb": 6, "has_rad_helix": False, "c1_latch": True},
        {"key": "armC_c1_h0_free", "arm": "ArmC", "subtrack": "armC_c1_h0", "chemistry": "MC_4H_std", "mode": "templated_2chain", "cath": None, "n_bb": 6, "has_rad_helix": False, "c1_latch": True},
        {"key": "armC_c1_h1_cath", "arm": "ArmC", "subtrack": "armC_c1_h1", "chemistry": "MC_4H_std", "mode": "templated_2chain", "cath": "1.10.x", "n_bb": 6, "has_rad_helix": True, "c1_latch": True},
        {"key": "armC_c1_h1_free", "arm": "ArmC", "subtrack": "armC_c1_h1", "chemistry": "MC_4H_std", "mode": "templated_2chain", "cath": None, "n_bb": 6, "has_rad_helix": True, "c1_latch": True},
    ]

    motif_cache: Dict[str, Dict[str, Any]] = {}
    entries: List[Dict[str, Any]] = []

    for sd in spec_defs:
        m_key = f"{sd['subtrack']}_{sd['mode']}"
        if m_key not in motif_cache:
            chem = sd["chemistry"]
            is_inv = chem == "MC_4H_inv"
            is_c1 = sd["c1_latch"]
            cat_tag_idx0 = 4 if is_inv else 5
            core = build_sp3_reaction_core(asx_type="ASP", ts1_fallback=True, asx_bb_dihed=150.0, asx_cg_cb_dihed=-150.0)
            tag_anchor = core["lys"] if is_inv else core["asx"]
            cat_catcher_res = core["asx"] if is_inv else core["lys"]
            cat_catcher_3 = "ASP" if is_inv else "LYS"

            if is_c1:
                tag_seq = "GSAAADAAVGVPGS"
                tag_res = _build_c1_schellman_ulatch_tag(tag_anchor, cat_catcher_res, tag_seq=tag_seq, cat_idx_0=cat_tag_idx0)
            else:
                tag_seq = "GSAAKAGGGAAASG" if is_inv else "GSAAADAGGAAASG"
                tag_res = _build_tight_uhairpin_tag(tag_anchor, tag_seq, cat_idx_0=cat_tag_idx0)

            tag_all_pts = np.array([xyz for _, rd in tag_res for xyz in rd.values()], dtype=np.float64)
            avoid_base = np.vstack([
                np.array(list(cat_catcher_res.values()), dtype=np.float64),
                np.array(list(core["glu"].values()), dtype=np.float64),
                np.array(list(core["waters"].values()), dtype=np.float64),
                tag_all_pts,
            ])
            oxy_gly = _place_canonical_oxyanion_gly(core["od1"], core["u_od1"], avoid_base, tag_res)

            catcher_motif = [
                (cat_catcher_3, cat_catcher_res),
                ("GLU", core["glu"]),
                ("GLY", oxy_gly),
            ]
            if sd["has_rad_helix"]:
                tag_cas = np.array([r["CA"] for _, r in tag_res], dtype=np.float64)
                tag_com = tag_cas.mean(axis=0)
                away = _norm(cat_catcher_res.get("CG", cat_catcher_res["CA"]) - tag_com)
                lat = _norm(np.cross(_norm(tag_cas[-1] - tag_cas[0]), away))
                ax_perp = _norm(np.cross(away, lat))
                avoid_h = np.vstack([avoid_base, np.array(list(oxy_gly.values()), dtype=np.float64)])
                cand_h_dirs = [
                    _norm(away + s_l * lat + s_a * ax_perp)
                    for s_l in (-0.35, 0.0, 0.35)
                    for s_a in (-0.35, 0.0, 0.35)
                    if float(np.dot(_norm(away + s_l * lat + s_a * ax_perp), away)) >= 0.72
                ]
                best_h, best_clr = None, -1.0
                for off_away in (11.0, 13.0, 15.0, 17.0, 19.0):
                    for off_lat in (-6.0, -3.5, 0.0, 3.5, 6.0):
                        for off_ax in (-4.0, 0.0, 4.0):
                            orig = tag_com + off_away * away + off_lat * lat + off_ax * ax_perp
                            for hd in cand_h_dirs:
                                cand_h = _build_ideal_helix_segment(10, orig, hd, -away, seq="A" * 10)
                                h_pts = np.array([xyz for _, rd in cand_h for xyz in rd.values()], dtype=np.float64)
                                d_m = float(np.linalg.norm(h_pts[:, None, :] - avoid_h[None, :, :], axis=-1).min())
                                if d_m >= 2.80 and _tag_cone_hits(h_pts, tag_res) == 0 and d_m > best_clr:
                                    best_clr = d_m
                                    best_h = cand_h
                if best_h is None:
                    raise RuntimeError(f"Failed radial helix placement for {m_key}")
                catcher_motif.extend(best_h)

            if sd["mode"] == "intact_split":
                chains: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]] = {
                    "A": [*tag_res, *catcher_motif],
                    "W": [("NH3", {"O": core["waters"]["W1"]})],
                    "X": [("NH3", {"O": core["waters"]["W2"]})],
                    "Y": [("NH3", {"O": core["waters"]["W3"]})],
                }
            else:
                chains = {
                    "A": catcher_motif,
                    "B": tag_res,
                    "W": [("NH3", {"O": core["waters"]["W1"]})],
                    "X": [("NH3", {"O": core["waters"]["W2"]})],
                    "Y": [("NH3", {"O": core["waters"]["W3"]})],
                }

            val = _validate_arm_motif(chains, sd["subtrack"], sd["mode"], cat_tag_idx0, is_inv)
            cif_path = motif_dir / f"{m_key}_motif.cif"
            pdb_path = motif_dir / f"{m_key}_motif.pdb"
            if "B" in chains:
                write_pdb_and_cif(chains, None, pdb_path, cif_path, exit_resname="NH3")
            else:
                _write_single_or_multi_pdb_and_cif(chains, pdb_path, cif_path, exit_resname="NH3")

            motif_cache[m_key] = {
                "cif_path": str(cif_path),
                "pdb_path": str(pdb_path),
                "tag_seq": tag_seq,
                "cat_tag_idx1": cat_tag_idx0 + 1,
                "validation": val,
                "cat_aa": "D" if is_inv else "K",
                "tag_cat_aa": "K" if is_inv else "D",
                "has_rad_helix": sd["has_rad_helix"],
            }

        m = motif_cache[m_key]
        is_inv = sd["chemistry"] == "MC_4H_inv"
        is_c1 = sd["c1_latch"]
        cat_aa = m["cat_aa"]
        cat_tag_idx1 = int(m["cat_tag_idx1"])

        if sd["mode"] == "intact_split":
            contig = "A1-14, E1:3, E2:18-25, A15, E3:20-26, A16, E4:18-25, A17, E5:18-25, /0, W1, /0, X1, /0, Y1"
            crd_sel = [
                {"select": "sel('A/*/[1-14]/[N,CA,C,O]')"},
                {"select": _cat_crd_sel("A", cat_tag_idx1, m["tag_cat_aa"])},
                {"select": _cat_crd_sel("A", 15, cat_aa)},
                {"select": _cat_crd_sel("A", 16, "E")},
                {"select": "sel('A/*/17/[N,CA,C,O]')"},
            ]
            # Unfreeze non-catalytic Tag residues!
            seq_sel = [
                {"select": f"sel('A/*/{cat_tag_idx1}')"},
                {"select": "sel('A/*/[15, 16, 17]')"},
            ]
            hb_cond = {
                "BOTH": [{"select": "sel('A/*/16/[OE1,OE2]')"}],
                "DONOR": [{"select": "sel('A/*/17/N')"}],
                "ACCEPTOR": [{"select": "sel('A/*/15/OD1')"}],
            }
            c_ras = {"BURIED": [{"select": "sel('A/*/[15, 16]')"}]}
            c_sec: Dict[str, Any] = {
                "SHEET": [{"select": "sel('A/*/[2-6, 9-13]')"}],
                "LOOP": [{"select": "sel('A/*/[1, 7-8, 14]')"}],
            }
            cys_sel = [{"select": "sel('A')"}]
        else:
            if sd["has_rad_helix"]:
                contig = "E1:14-22, A1, E2:16-24, A2, E3:14-22, A3, E4:14-22, A4-13, E5:14-22, /0, B1-14, /0, W1, /0, X1, /0, Y1"
                crd_sel = [
                    {"select": _cat_crd_sel("A", 1, cat_aa)},
                    {"select": _cat_crd_sel("A", 2, "E")},
                    {"select": "sel('A/*/3/[N,CA,C,O]')"},
                    {"select": "sel('A/*/[4-13]/[N,CA,C,O]')"},
                    {"select": "sel('B/*/[1-14]/[N,CA,C,O]')"},
                    {"select": _cat_crd_sel("B", cat_tag_idx1, m["tag_cat_aa"])},
                ]
            else:
                contig = "E1:15-26, A1, E2:18-28, A2, E3:16-26, A3, E4:15-26, /0, B1-14, /0, W1, /0, X1, /0, Y1"
                crd_sel = [
                    {"select": _cat_crd_sel("A", 1, cat_aa)},
                    {"select": _cat_crd_sel("A", 2, "E")},
                    {"select": "sel('A/*/3/[N,CA,C,O]')"},
                    {"select": "sel('B/*/[1-14]/[N,CA,C,O]')"},
                    {"select": _cat_crd_sel("B", cat_tag_idx1, m["tag_cat_aa"])},
                ]
            # Unfreeze non-catalytic Tag residues (except B9=G in Arm C1)!
            seq_sel = [
                {"select": "sel('A/*/[1, 2, 3]')"},
                {"select": f"sel('B/*/{cat_tag_idx1}')"},
            ]
            if is_c1:
                seq_sel.append({"select": "sel('B/*/9')"})  # B9=G Schellman alphaL hard-locked!
            hb_cond = {
                "BOTH": [{"select": "sel('A/*/2/[OE1,OE2]')"}],
                "DONOR": [{"select": "sel('A/*/3/N')"}],
                "ACCEPTOR": [{"select": "sel('B/*/6/OD1')"}],
            }
            c_ras = {"BURIED": [{"select": "sel('A/*/[1, 2]')"}]}
            if is_c1:
                c_sec = {
                    "HELIX": [{"select": "sel('B/*/[3-8]')"}],
                    "LOOP": [{"select": "sel('B/*/[1-2, 9-14]')"}],
                }
                if sd["has_rad_helix"]:
                    c_sec["HELIX"].append({"select": "sel('A/*/[4-13]')"})
            else:
                c_sec = {
                    "SHEET": [{"select": "sel('B/*/[2-6, 9-13]')"}],
                    "LOOP": [{"select": "sel('B/*/[1, 7-8, 14]')"}],
                }
            cys_sel = [{"select": "sel('A')"}, {"select": "sel('B')"}]

        conditions: Dict[str, Any] = {
            "C_CRDGRP": {1: crd_sel + [{"select": "sel('W')"}, {"select": "sel('X')"}, {"select": "sel('Y')"}]},
            "C_SEQ": {True: seq_sel},
            "C_RAS": c_ras,
            "C_HB": hb_cond,
            "C_SEC": c_sec,
            "C_SEQ_PROB_CYS": {0.0: cys_sel},
        }
        if sd["cath"]:
            conditions["C_CATH"] = {sd["cath"]: [{"select": "sel('A')"}]}

        yaml_dict = {
            sd["key"]: {
                "input": m["cif_path"],
                "input_as_annotated_cif": False,
                "contig": contig,
                "conditions": conditions,
            }
        }
        yp = rfd4_dir / f"{sd['key']}.yaml"
        yp.write_text(yaml.safe_dump(yaml_dict, sort_keys=False))

        meta_base = {
            "key": sd["key"],
            "arm": sd["arm"],
            "subtrack": sd["subtrack"],
            "chemistry": sd["chemistry"],
            "mode": sd["mode"],
            "generator": "rfd4",
            "n_bb": sd["n_bb"],
            "n_turn_cut": 3 if sd["mode"] == "intact_split" else 0,
            "tag_len": 14,
            "cat_tag_res": cat_tag_idx1,
            "cat_aa": cat_aa,
            "tag_cat_aa": m["tag_cat_aa"],
            "self_lock_ban_aa": "K" if is_inv else "D",
            "c1_latch": is_c1,
            "motif_pdb": m["pdb_path"],
            "yaml_path": str(yp),
        }
        mp = rfd4_dir / f"{sd['key']}_meta.json"
        mp.write_text(json.dumps(meta_base, indent=2) + "\n")
        entries.append(meta_base)

    manifest = {"tip_pin_mode": tip_pin_mode, "motifs": motif_cache, "specs": entries}
    (out_dir / "armAC_specs_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def _kabsch_transform_pts(mob: np.ndarray, ref: np.ndarray, pts: np.ndarray) -> np.ndarray:
    cm, cr = mob.mean(axis=0), ref.mean(axis=0)
    u, _, vt = np.linalg.svd((mob - cm).T @ (ref - cr))
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1.0
        r = vt.T @ u.T
    return (pts - cm) @ r.T + cr


def resolve_generated_rfd4_holo(
    cif_path: Path,
    meta_base: Dict[str, Any],
    out_holo_pdb: Path,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Split/extract generated RFD4 CIF & dynamically resolve variable-contig triad indices via Tag Kabsch alignment."""
    src = MMCIFParser(QUIET=True).get_structure("bb", str(cif_path))[0]
    mode = str(meta_base["mode"])
    t_len = int(meta_base["tag_len"])
    n_turn = int(meta_base["n_turn_cut"])

    new_s = Structure("holo")
    new_m = Model(0)
    new_s.add(new_m)

    if mode == "intact_split":
        a_res = [r for r in src["A"].get_residues() if r.id[0] == " "]
        ch_b = Chain("B")
        for i, r in enumerate(a_res[:t_len], 1):
            rc = r.copy()
            rc.id = (" ", i, " ")
            ch_b.add(rc)
        ch_a = Chain("A")
        for i, r in enumerate(a_res[t_len + n_turn :], 1):
            rc = r.copy()
            rc.id = (" ", i, " ")
            ch_a.add(rc)
        nh3_chains = _collect_nh3_chains(src, skip_ids=("A",))
    else:
        a_res = [r for r in src["A"].get_residues() if r.id[0] == " "]
        b_res = [r for r in src["B"].get_residues() if r.id[0] == " "]
        ch_a = Chain("A")
        for i, r in enumerate(a_res, 1):
            rc = r.copy()
            rc.id = (" ", i, " ")
            ch_a.add(rc)
        ch_b = Chain("B")
        for i, r in enumerate(b_res, 1):
            rc = r.copy()
            rc.id = (" ", i, " ")
            ch_b.add(rc)
        nh3_chains = _collect_nh3_chains(src, skip_ids=("A", "B"))

    new_m.add(ch_a)
    new_m.add(ch_b)
    for nc in nh3_chains:
        new_m.add(nc)

    # Align motif Tag onto generated Chain B to pinpoint exact (cat_post, glu_post, oxy_post) in Chain A
    motif_st = PDBParser(QUIET=True).get_structure("m", str(meta_base["motif_pdb"]))[0]
    if mode == "intact_split":
        m_all_a = [r for r in motif_st["A"].get_residues() if r.id[0] == " "]
        m_tag = m_all_a[:t_len]
        m_triad_res = m_all_a[t_len : t_len + 3]
    else:
        m_tag = [r for r in motif_st["B"].get_residues() if r.id[0] == " "]
        m_triad_res = [r for r in motif_st["A"].get_residues() if r.id[0] == " "][:3]

    m_tag_ca = np.asarray([r["CA"].get_coord() for r in m_tag], dtype=np.float64)
    g_tag_ca = np.asarray([r["CA"].get_coord() for r in ch_b.get_residues()], dtype=np.float64)
    m_triad_ca = np.asarray([r["CA"].get_coord() for r in m_triad_res], dtype=np.float64)
    aligned_triad_ca = _kabsch_transform_pts(m_tag_ca, g_tag_ca, m_triad_ca)

    cat_aa3 = ONE_TO_THREE[meta_base["cat_aa"]]
    gen_a_list = list(ch_a.get_residues())

    def _pick_res(target_ca: np.ndarray, exp_res3: str, lo_idx: int) -> int:
        best_r, best_d = -1, 1e9
        for idx0 in range(lo_idx, len(gen_a_list)):
            r = gen_a_list[idx0]
            if r.resname.strip() != exp_res3:
                continue
            d = float(np.linalg.norm(r["CA"].get_coord() - target_ca))
            if d < best_d:
                best_d = d
                best_r = int(r.id[1])
        if best_r < 0:
            raise ValueError(f"Could not find {exp_res3} >= idx {lo_idx} in {cif_path}")
        return best_r

    cat_post = _pick_res(aligned_triad_ca[0], cat_aa3, 0)
    glu_post = _pick_res(aligned_triad_ca[1], "GLU", cat_post + 10)
    oxy_post = _pick_res(aligned_triad_ca[2], "GLY", glu_post + 10)

    out_holo_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(new_s)
    io.save(str(out_holo_pdb))

    per_bb_meta = {
        **meta_base,
        "target_catcher_len": len(gen_a_list),
        "triad_catcher_res": [cat_post, glu_post],
        "oxy_catcher_res": oxy_post,
        "s_adj_catcher_res": [],
        "expected_catcher_aa": {str(cat_post): meta_base["cat_aa"], str(glu_post): "E", str(oxy_post): "G"},
        "expected_tag_aa": {
            str(meta_base["cat_tag_res"]): meta_base["tag_cat_aa"],
            **({"9": "G"} if meta_base["c1_latch"] else {}),
        },
        "tag_locks": {"B2": "STDN", "B9": "G", "B10": "omit_AELMQRP", "B11": "omit_AELMQR"} if meta_base["c1_latch"] else {},
    }
    return per_bb_meta, compute_pre_mpnn_topology_metrics(out_holo_pdb, per_bb_meta)


def compute_pre_mpnn_topology_metrics(holo_pdb: Path, meta: Dict[str, Any]) -> Dict[str, Any]:
    """Compute Round-5B/5C pre-MPNN topology, pocket-cradle, and Guard 2 Half-Space metrics."""
    st = PDBParser(QUIET=True).get_structure("h", str(holo_pdb))[0]
    res_a = [r for r in st["A"].get_residues() if r.id[0] == " "]
    res_b = [r for r in st["B"].get_residues() if r.id[0] == " "]
    ca_a = np.asarray([r["CA"].get_coord() for r in res_a], dtype=np.float64)
    ca_b = np.asarray([r["CA"].get_coord() for r in res_b], dtype=np.float64)

    rg_a = float(np.sqrt(np.mean(np.sum((ca_a - ca_a.mean(axis=0)) ** 2, axis=-1))))

    # Peptide C-N bond lengths & non-bonded CA-CA min distance
    bad_cn = []
    for i in range(len(res_a) - 1):
        d_cn = float(np.linalg.norm(res_a[i]["C"].get_coord() - res_a[i + 1]["N"].get_coord()))
        if not (1.20 <= d_cn <= 1.54):
            bad_cn.append((i + 1, round(d_cn, 3)))

    d_ca_mat = np.linalg.norm(ca_a[:, None, :] - ca_a[None, :, :], axis=-1)
    idx_grid = np.arange(len(res_a))
    nonadj = np.abs(idx_grid[:, None] - idx_grid[None, :]) >= 2
    min_ca_nonbonded = float(np.min(np.where(nonadj, d_ca_mat, 99.0)))

    # Fix 1D: Intra-Catcher nCA10 (excluding |i-j| <= 1)
    n_ca10_intra = [int(np.sum((d_ca_mat[i] <= 10.0) & nonadj[i])) for i in range(len(res_a))]
    max_intra_nca10 = max(n_ca10_intra) if n_ca10_intra else 0
    count_nca10_ge14 = sum(1 for x in n_ca10_intra if x >= 14)

    # Tag proximity & pocket-cradle concavity
    d_ab_ca = np.linalg.norm(ca_a[:, None, :] - ca_b[None, :, :], axis=-1)
    tag_nbr_a = int(np.sum(np.min(d_ab_ca, axis=1) <= 8.0))
    tag_mean_cnbr10 = float(np.mean(np.sum(d_ab_ca <= 10.0, axis=0)))

    # Midpoint of catalytic NZ-CG
    cat_rnum = int(meta["triad_catcher_res"][0])
    tag_cat_rnum = int(meta["cat_tag_res"])
    r_cat_a = st["A"][cat_rnum]
    r_cat_b = st["B"][tag_cat_rnum]
    p1 = r_cat_a["NZ"].get_coord() if "NZ" in r_cat_a else r_cat_a["CG"].get_coord()
    p2 = r_cat_b["CG"].get_coord() if "CG" in r_cat_b else r_cat_b["NZ"].get_coord()
    mid_cat = 0.5 * (np.asarray(p1, dtype=np.float64) + np.asarray(p2, dtype=np.float64))
    n_ca_near_mid = int(np.sum(np.linalg.norm(ca_a - mid_cat[None, :], axis=-1) < 8.0))

    c_heavy = np.asarray([a.get_coord() for r in res_a for a in r.get_atoms() if a.element != "H"], dtype=np.float64)
    n_knobs = 0
    for r in res_b:
        if int(r.id[1]) == tag_cat_rnum or "CB" not in r:
            continue
        cb = np.asarray(r["CB"].get_coord(), dtype=np.float64)
        if int(np.sum(np.linalg.norm(c_heavy - cb[None, :], axis=-1) <= 5.5)) >= 5:
            n_knobs += 1

    # Backbone H-bonds
    from score_wave2_v30 import count_interchain_hbonds
    from score_bakeoff_filters import parse_structure_atoms
    hbs = count_interchain_hbonds(parse_structure_atoms(holo_pdb), "A", "B")

    hs = compute_halfspace_metrics(ca_a, ca_b)

    topo_pass = bool(
        10.8 <= rg_a <= 13.8
        and max_intra_nca10 <= 25
        and count_nca10_ge14 >= 20
        and len(bad_cn) == 0
        and min_ca_nonbonded >= 3.55
        and 12 <= tag_nbr_a <= 23
        and tag_mean_cnbr10 <= 11.5
        and (hbs["bb_hbs"] >= 4 or (n_ca_near_mid >= 7 and n_knobs >= 3))
        and hs["halfspace_pass"]
    )
    return {
        "rg_catcher_A": round(rg_a, 2),
        "max_intra_nCA10": max_intra_nca10,
        "count_nCA10_ge14": count_nca10_ge14,
        "bad_cn_count": len(bad_cn),
        "min_ca_nonbonded_A": round(min_ca_nonbonded, 2),
        "tagNbrA": tag_nbr_a,
        "tag_mean_cNbr10": round(tag_mean_cnbr10, 2),
        "n_ca_near_mid": n_ca_near_mid,
        "n_tag_knobs": n_knobs,
        "pre_bb_hbs": hbs["bb_hbs"],
        **hs,
        "pre_mpnn_topo_pass": topo_pass,
    }


def run_rfd4_preflight_check(out_dir: Path) -> Dict[str, Any]:
    """Guard 3: Verify RFD4 get_dataset_from_cfg on tip-atom pins; fallback cleanly to tip_with_ca if needed."""
    for mode in ("tip_only", "tip_with_ca"):
        sub_dir = out_dir / f"preflight_{mode}"
        manifest = build_armAC_motifs_and_specs(sub_dir, tip_pin_mode=mode)
        yamls = [s["yaml_path"] for s in manifest["specs"]]
        py_check = "\n".join([
            "import sys",
            "sys.path.insert(0, '<DATA_ROOT>/pd/tools/rfd4_proteina/src')",
            "from hydra import initialize_config_dir, compose",
            "from rfproteina.generate import get_dataset_from_cfg",
            "with initialize_config_dir(config_dir='<DATA_ROOT>/pd/tools/rfd4_proteina/configs', version_base=None):",
            f"    for y in {yamls!r}:",
            "        cfg = compose(config_name='inference', overrides=[f'inputs={y}', 'num_replicates=1', 'prevalidate_inputs=true', '~metrics'])",
            "        ds = get_dataset_from_cfg(cfg, 0)",
            "        _ = ds[0]",
            "print('PREFLIGHT_OK')",
        ])
        env = os.environ.copy()
        env["HF_HOME"] = HF_HOME_DEFAULT
        env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
        env["HF_HUB_OFFLINE"] = "1"
        env["ALLOW_BIOTITE_CCD"] = "True"
        proc = subprocess.run([RFD4_PYTHON, "-c", py_check], env=env, capture_output=True, text=True)
        if proc.returncode == 0 and "PREFLIGHT_OK" in proc.stdout:
            return {"tip_pin_mode": mode, "preflight_ok": True, "n_specs": len(yamls), "motifs": manifest["motifs"]}
    raise RuntimeError(f"RFD4 preflight failed for both tip_only and tip_with_ca: {proc.stderr[-800:]}")


def run_rfd4_for_spec(yaml_path: Path, out_dir: Path, n_bb: int, gpu_device: int = 0) -> List[Path]:
    existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
    if len(existing) >= n_bb:
        return existing[:n_bb]
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["HF_HOME"] = HF_HOME_DEFAULT
    env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)
    cmd = [
        RFD4_GEN,
        f"inputs={yaml_path}",
        "recycle_strategy=medium/midpeak",
        f"num_replicates={n_bb}",
        f"batch_size={min(4, n_bb)}",
        "prevalidate_inputs=true",
        f"out_dir={out_dir}",
        "~metrics",
    ]
    subprocess.run(cmd, env=env, check=True)
    cifs = sorted((out_dir / "inference_samples").rglob("*_generated.cif"))
    if len(cifs) < n_bb:
        raise RuntimeError(f"RFD4 produced {len(cifs)} < {n_bb} CIFs in {out_dir}")
    return cifs[:n_bb]


def run_armAC_pipeline(
    out_root: Path,
    ref_pdb_dir: Path,
    sfgfp_pdb: Path,
    halotag_pdb: Path,
    gpu_device: int = 0,
    preflight_only: bool = False,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    if (
        not preflight_only
        and (out_root / "armA_top12.json").exists()
        and (out_root / "armC_top12.json").exists()
        and (out_root / "armAC_all_scored.json").exists()
    ):
        print(f"[Arms A&C] Resume-skip: armA_top12.json, armC_top12.json, and armAC_all_scored.json already exist in {out_root}", flush=True)
        return 0
    pf = run_rfd4_preflight_check(out_root / "preflight")
    tip_mode = pf["tip_pin_mode"]
    print(f"[Arms A&C Preflight] OK with tip_pin_mode={tip_mode}", flush=True)
    if preflight_only:
        print(json.dumps(pf, indent=2))
        return 0

    manifest = build_armAC_motifs_and_specs(out_root / "specs", tip_pin_mode=tip_mode)
    bb_rows: List[Dict[str, Any]] = []

    for spec in manifest["specs"]:
        key = spec["key"]
        n_bb = int(spec["n_bb"])
        gen_dir = out_root / "rfd4_bb" / key
        cifs = run_rfd4_for_spec(Path(spec["yaml_path"]), gen_dir, n_bb, gpu_device=gpu_device)
        for bb_i, cif_p in enumerate(cifs, 1):
            bb_id = f"{key}__bb{bb_i:02d}"
            holo_pdb = out_root / "holo_pdbs" / key / f"{bb_id}.pdb"
            bb_meta_p = out_root / "holo_pdbs" / key / f"{bb_id}_meta.json"
            try:
                per_meta, topo = resolve_generated_rfd4_holo(cif_p, spec, holo_pdb)
                bb_meta_p.write_text(json.dumps(per_meta, indent=2) + "\n")
                bb_rows.append({
                    "backbone_id": bb_id,
                    "arm": spec["arm"],
                    "subtrack": spec["subtrack"],
                    "chemistry": spec["chemistry"],
                    "mode": spec["mode"],
                    "holo_pdb": str(holo_pdb),
                    "meta_json": str(bb_meta_p),
                    **topo,
                })
            except Exception as exc:
                print(f"[WARN] Skipping {bb_id}: {exc}", flush=True)

    (out_root / "armAC_backbones_topo.json").write_text(json.dumps(bb_rows, indent=2) + "\n")

    # Select passing (or top-ranked fallback) backbones per arm for multistate_mpnn_v31
    def _bb_rank(b: Dict[str, Any]) -> Tuple[Any, ...]:
        return (
            int(b["pre_mpnn_topo_pass"]),
            int(b["bad_cn_count"] == 0 and b["min_ca_nonbonded_A"] >= 3.55),
            int(b["halfspace_pass"]),
            -abs(b["rg_catcher_A"] - 12.2) - 0.5 * abs(b["tagNbrA"] - 18.0),
        )

    mpnn_targets: List[Dict[str, Any]] = []
    for arm, limit in (("ArmA", 20), ("ArmC", 16)):
        pool = sorted([b for b in bb_rows if b["arm"] == arm], key=_bb_rank, reverse=True)
        passing = [b for b in pool if b["pre_mpnn_topo_pass"]]
        chosen = passing[:limit] if len(passing) >= 12 else pool[:limit]
        mpnn_targets.extend(chosen)

    scored_designs: List[Dict[str, Any]] = []
    for bb in mpnn_targets:
        bb_id = bb["backbone_id"]
        mpnn_dir = out_root / "mpnn" / bb_id
        mjson = mpnn_dir / "multistate_designs.json"
        if not mjson.exists():
            meta = json.loads(Path(bb["meta_json"]).read_text())
            recs = run_multistate_design_for_backbone(
                Path(bb["holo_pdb"]),
                meta,
                mpnn_dir,
                num_s1_seqs=8,
                num_s2_seqs=2,
                seed=2000 + len(scored_designs),
            )
        else:
            recs = json.loads(mjson.read_text())

        for k, rec in enumerate(recs[:4], 1):
            sc = score_complex_v31(
                Path(rec["pdb_path"]),
                subtrack=bb["subtrack"],
                ref_pdb_dir=ref_pdb_dir,
                sfgfp_pdb=sfgfp_pdb,
                halotag_pdb=halotag_pdb,
            )
            scored_designs.append({
                "design_id": f"{bb_id}__s{k:02d}",
                "arm": bb["arm"],
                "branch": "RFD4-MPNNv31",
                "backbone_id": bb_id,
                "subtrack": bb["subtrack"],
                "chemistry": bb["chemistry"],
                "mode": bb["mode"],
                "generator": "rfd4",
                "meta_json": bb["meta_json"],
                "pdb_path": rec["pdb_path"],
                "catcher_seq": rec["catcher_seq"],
                "tag_seq": rec["tag_seq"],
                "pre_mpnn_topo_pass": bb["pre_mpnn_topo_pass"],
                **sc,
            })

    (out_root / "armAC_all_scored.json").write_text(json.dumps(scored_designs, indent=2) + "\n")

    def _des_rank(r: Dict[str, Any]) -> Tuple[Any, ...]:
        return (
            int(r["PASS_ALL"]),
            int(r["pre_mpnn_topo_pass"]),
            int(r["triad_found"] and float(r["d_ka_design_A"]) <= 3.8),
            int(r["halfspace_pass"]),
            int(r["fto_pass"]),
            int(r["sol_fold_pass"]) + int(r["iface_pass"]) + int(r["geom_pass"]),
            -float(r["catcher_max_sym_tm"]),
        )

    for arm, out_name in (("ArmA", "armA_top12.json"), ("ArmC", "armC_top12.json")):
        pool = sorted(
            [r for r in scored_designs if r["arm"] == arm and r["triad_found"] and int(r["cys_catcher"]) == 0 and r["tag_seq"].count("C") == 0],
            key=_des_rank,
            reverse=True,
        )
        if len(pool) < 12:
            pool = sorted([r for r in scored_designs if r["arm"] == arm], key=_des_rank, reverse=True)

        selected: List[Dict[str, Any]] = []
        used_ids: set[str] = set()
        bb_cnt: Dict[str, int] = defaultdict(int)
        # Ensure balanced subtrack representation (A1 vs A2 for Arm A; h0 vs h1 for Arm C)
        subtracks = sorted({r["subtrack"] for r in pool})
        quota_per_sub = 12 // max(1, len(subtracks))
        for sub in subtracks:
            sub_pool = [r for r in pool if r["subtrack"] == sub]
            added = 0
            for cap_bb in (1, 2, 99):
                for r in sub_pool:
                    if added >= quota_per_sub or len(selected) >= 12:
                        break
                    if r["design_id"] in used_ids or bb_cnt[r["backbone_id"]] >= cap_bb:
                        continue
                    selected.append(r)
                    used_ids.add(r["design_id"])
                    bb_cnt[r["backbone_id"]] += 1
                    added += 1
        for r in pool:
            if len(selected) >= 12:
                break
            if r["design_id"] not in used_ids:
                selected.append(r)
                used_ids.add(r["design_id"])
        (out_root / out_name).write_text(json.dumps(selected[:12], indent=2) + "\n")
        print(f"[{arm}] Selected {len(selected[:12])} -> {out_root / out_name}", flush=True)

    print(f"[Arms A&C] COMPLETE in {time.time() - t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave2B_v31/armAC"))
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--sfgfp-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb"))
    ap.add_argument("--halotag-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--preflight-only", action="store_true")
    args = ap.parse_args()
    return run_armAC_pipeline(
        args.out_root, args.ref_pdb_dir, args.sfgfp_pdb, args.halotag_pdb,
        gpu_device=args.gpu_device, preflight_only=args.preflight_only,
    )


if __name__ == "__main__":
    raise SystemExit(main())
