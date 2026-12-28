#!/usr/bin/env python3
"""
Build exact 1.52 A sp3 tetrahedral intermediate (TI) + exit-cavity NH3/HOH dummy motif
structures (PDB + mmCIF with _struct_conn covalent bonds) for the v2.1 4-arm
de novo peptide-tag/mini-catcher bake-off.

Tracks supported:
  - track1a_beta_ppii    : 6+2+6 beta-PPII trans Lys-Asp (0 aromatic cap, lateral Tag-Tyr)
  - track1b_beta_hairpin : 6+2+6 apical beta-hairpin trans Lys-Asp (4 cross-strand H-bonds)
  - track2_radial_ncap   : Lys-Asn Radial-Spine Helix-N-Cap (actual h . n_away >= +0.70,
                           N0 Ser g- cap to N2/N3, Glu >= 5.0 A from N1..N3, Asn+1=Val, V26F Lys clamp)
  - track3_open_saddle   : Open-saddle trans Lys-Asp + 12-aa linear/bulged Tag

Also supports emitting non-covalent sp3-TS1 + dummy motifs (--ts1-fallback)
where d(NZ, CG) = 2.85 A at a 107 deg Burgi-Dunitz angle and 118 deg pyramidalization.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))


ONE_TO_THREE = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
    "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
    "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
    "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}
THREE_TO_ONE = {v: k for k, v in ONE_TO_THREE.items()}

ELEMENT_MAP = {
    "N": "N", "CA": "C", "C": "C", "O": "O", "CB": "C", "CG": "C",
    "CG1": "C", "CG2": "C", "CD": "C", "CD1": "C", "CD2": "C",
    "CE": "C", "CE1": "C", "CE2": "C", "CZ": "C", "NZ": "N",
    "OD1": "O", "OD2": "O", "ND2": "N", "OE1": "O", "OE2": "O",
    "OG": "O", "OG1": "O", "OH": "O",
}

HYGIENE_CLEAN_TAGS = {
    "track1a_beta_ppii": "GSTEVDTQGYTPSG",     # 14 aa, Asp B6, Tyr B10, Pro B12 (1 Pro)
    "track1b_beta_hairpin": "GSTEVDTQGYTVSG",  # 14 aa, Asp B6, Tyr B10, 0 Pro
    "track2_radial_ncap": "GSVEKTSQGYTPSG",    # 14 aa, Lys B5, Tyr B10, 1 Lys, 0 Arg
    "track3_open_saddle": "GSTEVDTQGYTG",      # 12 aa, Asp B6, Tyr B10, 0 Pro
}


def _norm(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < 1e-12:
        raise ValueError("Zero-length vector encountered in geometry construction.")
    return v / n


def _rodrigues(axis: np.ndarray, angle_rad: float) -> np.ndarray:
    u = _norm(axis)
    k = np.array([
        [0.0, -u[2], u[1]],
        [u[2], 0.0, -u[0]],
        [-u[1], u[0], 0.0],
    ])
    return np.eye(3) + math.sin(angle_rad) * k + (1.0 - math.cos(angle_rad)) * (k @ k)


def _rot_between(v_from: np.ndarray, v_to: np.ndarray) -> np.ndarray:
    a = _norm(v_from)
    b = _norm(v_to)
    c = float(np.dot(a, b))
    if c > 1.0 - 1e-10:
        return np.eye(3)
    if c < -1.0 + 1e-10:
        perp = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        return _rodrigues(np.cross(a, perp), math.pi)
    v = np.cross(a, b)
    s_mat = np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])
    return np.eye(3) + s_mat + (s_mat @ s_mat) / (1.0 + c)


def nerf_place(
    a: np.ndarray,
    b: np.ndarray,
    c: np.ndarray,
    length: float,
    angle_deg: float,
    dihedral_deg: float,
) -> np.ndarray:
    """Place atom D from (A, B, C) using Natural Extension Reference Frame (NeRF)."""
    bc = _norm(c - b)
    ab = _norm(b - a)
    n = np.cross(ab, bc)
    if float(np.linalg.norm(n)) < 1e-8:
        perp = np.array([1.0, 0.0, 0.0]) if abs(bc[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        n = _norm(np.cross(bc, perp))
    else:
        n = _norm(n)
    m = np.cross(n, bc)

    theta = math.radians(180.0 - angle_deg)
    phi = math.radians(dihedral_deg)
    d_local = np.array([
        length * math.cos(theta),
        length * math.sin(theta) * math.cos(phi),
        length * math.sin(theta) * math.sin(phi),
    ])
    return c + d_local[0] * bc + d_local[1] * m + d_local[2] * n


def compute_dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    """Compute signed dihedral angle in degrees [-180, 180]."""
    b0 = -1.0 * (p1 - p0)
    b1 = _norm(p2 - p1)
    b2 = p3 - p2
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1, v), w))
    return math.degrees(math.atan2(y, x))


def compute_angle_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray) -> float:
    """Compute bond angle p0-p1-p2 in degrees."""
    v1 = _norm(p0 - p1)
    v2 = _norm(p2 - p1)
    return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2))))))


def build_peptide_backbone(
    anchor_n: np.ndarray,
    anchor_ca: np.ndarray,
    anchor_c: np.ndarray,
    anchor_psi: float,
    phi_psi_omega: Sequence[Tuple[float, float, float]],
) -> List[Dict[str, np.ndarray]]:
    """
    Build forward backbone atoms (N, CA, C, O) starting after an anchor residue.
    anchor_psi sets the N of the first forward residue relative to anchor (N, CA, C);
    phi_psi_omega[i] applies (phi_i, psi_i, omega_prev_to_i).
    """
    residues: List[Dict[str, np.ndarray]] = []
    prev_n, prev_ca, prev_c = anchor_n, anchor_ca, anchor_c
    prev_psi = anchor_psi
    for phi, psi, omega in phi_psi_omega:
        n_pos = nerf_place(prev_n, prev_ca, prev_c, 1.329, 116.2, prev_psi)
        ca_pos = nerf_place(prev_ca, prev_c, n_pos, 1.458, 121.7, omega)
        c_pos = nerf_place(prev_c, n_pos, ca_pos, 1.525, 111.2, phi)
        o_pos = nerf_place(n_pos, ca_pos, c_pos, 1.231, 120.8, psi + 180.0)
        residues.append({"N": n_pos, "CA": ca_pos, "C": c_pos, "O": o_pos})
        prev_n, prev_ca, prev_c = n_pos, ca_pos, c_pos
        prev_psi = psi
    return residues


def build_peptide_backbone_backward(
    next_n: np.ndarray,
    next_ca: np.ndarray,
    next_c: np.ndarray,
    next_phi: float,
    phi_psi_omega_rev: Sequence[Tuple[float, float, float]],
) -> List[Dict[str, np.ndarray]]:
    """
    Build N-terminal preceding residues backward from an existing anchor (N, CA, C).
    next_phi is the phi angle of the anchor residue;
    phi_psi_omega_rev[k] = (phi_i, psi_i, omega_i_to_curr) ordered closest-to-anchor first.
    Returns residues in N -> C order.
    """
    built: List[Dict[str, np.ndarray]] = []
    curr_n, curr_ca, curr_c = next_n, next_ca, next_c
    curr_phi = next_phi
    for phi_prev, psi_prev, omega_bond in phi_psi_omega_rev:
        prev_c = nerf_place(curr_c, curr_ca, curr_n, 1.329, 121.7, curr_phi)
        prev_ca = nerf_place(curr_ca, curr_n, prev_c, 1.525, 116.2, omega_bond)
        prev_n = nerf_place(curr_n, prev_c, prev_ca, 1.458, 111.2, psi_prev)
        prev_o = nerf_place(prev_n, prev_ca, prev_c, 1.231, 120.8, psi_prev + 180.0)
        built.append({"N": prev_n, "CA": prev_ca, "C": prev_c, "O": prev_o})
        curr_n, curr_ca, curr_c = prev_n, prev_ca, prev_c
        curr_phi = phi_prev
    built.reverse()
    return built


def add_sidechain_from_backbone(
    res_name: str,
    bb: Dict[str, np.ndarray],
    chi1: float = -65.0,
    chi2: float = 180.0,
) -> Dict[str, np.ndarray]:
    """Populate standard heavy-atom sidechain onto an existing (N, CA, C, O) residue."""
    atoms = dict(bb)
    n, ca, c = bb["N"], bb["CA"], bb["C"]
    if res_name == "GLY":
        return atoms
    # L-amino acid CB placement relative to (C, N, CA)
    cb = nerf_place(c, n, ca, 1.525, 110.5, -122.7)
    atoms["CB"] = cb
    if res_name == "ALA":
        return atoms
    if res_name == "SER":
        atoms["OG"] = nerf_place(n, ca, cb, 1.417, 110.8, chi1)
        return atoms
    if res_name == "VAL":
        atoms["CG1"] = nerf_place(n, ca, cb, 1.521, 110.5, chi1)
        atoms["CG2"] = nerf_place(n, ca, cb, 1.521, 110.5, chi1 - 122.0)
        return atoms
    if res_name == "THR":
        atoms["OG1"] = nerf_place(n, ca, cb, 1.433, 109.5, chi1)
        atoms["CG2"] = nerf_place(n, ca, cb, 1.521, 110.5, chi1 - 120.0)
        return atoms
    if res_name == "ILE":
        cg1 = nerf_place(n, ca, cb, 1.527, 110.4, chi1)
        cg2 = nerf_place(n, ca, cb, 1.521, 110.5, chi1 - 122.0)
        cd1 = nerf_place(ca, cb, cg1, 1.513, 113.8, chi2)
        atoms.update({"CG1": cg1, "CG2": cg2, "CD1": cd1})
        return atoms
    if res_name == "LEU":
        cg = nerf_place(n, ca, cb, 1.530, 116.3, chi1)
        cd1 = nerf_place(ca, cb, cg, 1.521, 110.7, chi2)
        cd2 = nerf_place(ca, cb, cg, 1.521, 110.7, chi2 + 122.0)
        atoms.update({"CG": cg, "CD1": cd1, "CD2": cd2})
        return atoms
    if res_name == "PRO":
        # Ideal trans-Pro pyrrolidine ring matching N-CD ~ 1.47 A
        cg = nerf_place(n, ca, cb, 1.503, 104.5, 25.0)
        cd = nerf_place(ca, cb, cg, 1.503, 104.5, -30.0)
        atoms.update({"CG": cg, "CD": cd})
        return atoms
    if res_name in ("PHE", "TYR"):
        cg = nerf_place(n, ca, cb, 1.502, 113.8, chi1)
        cd1 = nerf_place(ca, cb, cg, 1.391, 120.7, chi2)
        cd2 = nerf_place(ca, cb, cg, 1.391, 120.7, chi2 + 180.0)
        ce1 = nerf_place(cb, cg, cd1, 1.387, 120.0, 180.0)
        ce2 = nerf_place(cb, cg, cd2, 1.387, 120.0, 180.0)
        cz = nerf_place(cg, cd1, ce1, 1.384, 120.0, 0.0)
        atoms.update({"CG": cg, "CD1": cd1, "CD2": cd2, "CE1": ce1, "CE2": ce2, "CZ": cz})
        if res_name == "TYR":
            atoms["OH"] = nerf_place(cd1, ce1, cz, 1.376, 120.0, 180.0)
        return atoms
    if res_name == "ASP":
        cg = nerf_place(n, ca, cb, 1.516, 112.6, chi1)
        od1 = nerf_place(ca, cb, cg, 1.252, 118.4, chi2)
        od2 = nerf_place(ca, cb, cg, 1.252, 118.4, chi2 + 180.0)
        atoms.update({"CG": cg, "OD1": od1, "OD2": od2})
        return atoms
    if res_name == "ASN":
        cg = nerf_place(n, ca, cb, 1.516, 112.6, chi1)
        od1 = nerf_place(ca, cb, cg, 1.231, 120.8, chi2)
        nd2 = nerf_place(ca, cb, cg, 1.328, 116.4, chi2 + 180.0)
        atoms.update({"CG": cg, "OD1": od1, "ND2": nd2})
        return atoms
    if res_name == "GLU":
        cg = nerf_place(n, ca, cb, 1.520, 114.1, chi1)
        cd = nerf_place(ca, cb, cg, 1.516, 112.6, chi2)
        oe1 = nerf_place(cb, cg, cd, 1.252, 118.4, -20.0)
        oe2 = nerf_place(cb, cg, cd, 1.252, 118.4, 160.0)
        atoms.update({"CG": cg, "CD": cd, "OE1": oe1, "OE2": oe2})
        return atoms
    if res_name == "GLN":
        cg = nerf_place(n, ca, cb, 1.520, 114.1, chi1)
        cd = nerf_place(ca, cb, cg, 1.516, 112.6, chi2)
        oe1 = nerf_place(cb, cg, cd, 1.231, 120.8, -20.0)
        ne2 = nerf_place(cb, cg, cd, 1.328, 116.4, 160.0)
        atoms.update({"CG": cg, "CD": cd, "OE1": oe1, "NE2": ne2})
        return atoms
    if res_name == "LYS":
        cg = nerf_place(n, ca, cb, 1.521, 114.1, chi1)
        cd = nerf_place(ca, cb, cg, 1.521, 111.5, chi2)
        ce = nerf_place(cb, cg, cd, 1.521, 111.5, 180.0)
        nz = nerf_place(cg, cd, ce, 1.489, 111.9, 180.0)
        atoms.update({"CG": cg, "CD": cd, "CE": ce, "NZ": nz})
        return atoms
    raise ValueError(f"Unsupported residue for sidechain builder: {res_name}")


def _build_canonical_backbone(
    n_pos: np.ndarray,
    ca_dir: np.ndarray,
    c_plane_hint: np.ndarray,
    psi: float = 135.0,
) -> Dict[str, np.ndarray]:
    """Construct an exact ideal L-aa (N, CA, C, O) backbone frame from origin/orientation."""
    u_nca = _norm(ca_dir)
    ca_pos = n_pos + 1.458 * u_nca
    perp = c_plane_hint - np.dot(c_plane_hint, u_nca) * u_nca
    if float(np.linalg.norm(perp)) < 1e-8:
        perp = np.cross(u_nca, np.array([1.0, 0.0, 0.0]) if abs(u_nca[0]) < 0.9 else np.array([0.0, 1.0, 0.0]))
    u_perp = _norm(perp)
    ang = math.radians(180.0 - 111.2)
    c_pos = ca_pos + 1.525 * (math.cos(ang) * u_nca + math.sin(ang) * u_perp)
    o_pos = nerf_place(n_pos, ca_pos, c_pos, 1.231, 120.8, psi + 180.0)
    return {"N": n_pos, "CA": ca_pos, "C": c_pos, "O": o_pos}


def _place_catalytic_backbone_from_cb(
    cb: np.ndarray,
    ca: np.ndarray,
    ca_n_dihedral_ref: np.ndarray,
    dihedral_deg: float,
    psi: float = 135.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Given fixed (CB, CA), build exact L-aa (N, C, O) with d(N,CA)=1.458, d(CA,C)=1.525, angle(N-CA-C)=111.2."""
    n_pos = nerf_place(ca_n_dihedral_ref, cb, ca, 1.458, 110.5, dihedral_deg)
    # Critical M1 fix: 3rd (bonded) argument to nerf_place MUST be `ca`, NOT `cb`!
    c_pos = nerf_place(cb, n_pos, ca, 1.525, 111.2, +122.7)
    o_pos = nerf_place(n_pos, ca, c_pos, 1.231, 120.8, psi + 180.0)
    return n_pos, c_pos, o_pos


def build_sp3_reaction_core(
    asx_type: str,
    ts1_fallback: bool = False,
    lys_bb_dihed: float = -75.0,
    lys_ce_dihed: float = 180.0,
    asx_bb_dihed: float = 175.0,
    asx_cg_cb_dihed: float = 180.0,
    asx_psi: float = 135.0,
    lys_psi: float = 135.0,
) -> Dict[str, object]:
    """
    Construct the exact 1.52 A sp3 tetrahedral intermediate (or 2.85 A TS1 fallback)
    for Asx (ASP/ASN), Lys, Glu shuttle, and leaving-group exit dummy chain (W/X/Y).

    Coordinate convention:
      - Asx CG is at origin (0, 0, 0).
      - Asx CB is along (-1, 0, 0) at (-1.520, 0, 0).
      - In TI (sp3): NZ at (+1/3, +sqrt(8)/3, 0) * 1.520,
                     OD1 at (+1/3, -sqrt(8)/6, +sqrt(2/3)) * 1.380,
                     X_leave at (+1/3, -sqrt(8)/6, -sqrt(2/3)) * 1.410.
      - In TS1: 118 deg slightly pyramidalized CG with d(NZ, CG)=2.85 A at 107 deg BD.
    """
    cg = np.array([0.0, 0.0, 0.0])
    cb = np.array([-1.520, 0.0, 0.0])

    if ts1_fallback:
        # M6: slight pyramidalization (angle(CB-CG-OD1) = angle(CB-CG-X) = angle(OD1-CG-X) = 118.0 deg)
        cos_118 = math.cos(math.radians(118.0))
        ux = -cos_118  # +0.46947 since CB is along -x
        uz = math.sqrt(0.5 * (1.0 - cos_118))  # +0.85717
        uy = -math.sqrt(max(1e-9, 1.0 - ux * ux - uz * uz))  # -0.21177
        u_od1 = _norm(np.array([ux, uy, +uz]))
        u_xleave = _norm(np.array([ux, uy, -uz]))
        # Solve u_nz in (x, y, 0) with BD angle = 107 deg to OD1 & X_leave
        cos_107 = math.cos(math.radians(107.0))
        # ux * nx + uy * ny = cos_107, nx^2 + ny^2 = 1
        a_q = ux * ux + uy * uy
        b_q = -2.0 * ux * cos_107
        c_q = cos_107 * cos_107 - uy * uy
        disc = max(0.0, b_q * b_q - 4.0 * a_q * c_q)
        nx1 = (-b_q - math.sqrt(disc)) / (2.0 * a_q)
        ny1 = (cos_107 - ux * nx1) / uy
        if ny1 < 0:
            nx1 = (-b_q + math.sqrt(disc)) / (2.0 * a_q)
            ny1 = (cos_107 - ux * nx1) / uy
        u_nz = _norm(np.array([nx1, ny1, 0.0]))

        nz = cg + 2.850 * u_nz
        od1 = cg + 1.250 * u_od1
        x_leave = cg + 1.330 * u_xleave
    else:
        u_nz = _norm(np.array([1.0 / 3.0, math.sqrt(8.0) / 3.0, 0.0]))
        u_od1 = _norm(np.array([1.0 / 3.0, -math.sqrt(8.0) / 6.0, math.sqrt(2.0 / 3.0)]))
        u_xleave = _norm(np.array([1.0 / 3.0, -math.sqrt(8.0) / 6.0, -math.sqrt(2.0 / 3.0)]))
        nz = cg + 1.520 * u_nz
        od1 = cg + 1.380 * u_od1
        x_leave = cg + 1.410 * u_xleave

    # Build Lys sidechain back to backbone in trans (dihedral(CB, CG, NZ, CE) = 180 deg)
    ce = nerf_place(cb, cg, nz, 1.480, 111.0, 180.0)
    cd = nerf_place(cg, nz, ce, 1.521, 111.5, lys_ce_dihed)
    l_cg = nerf_place(nz, ce, cd, 1.521, 111.5, 180.0)
    l_cb = nerf_place(ce, cd, l_cg, 1.521, 111.5, 180.0)
    l_ca = nerf_place(cd, l_cg, l_cb, 1.525, 114.1, 180.0)
    l_n, l_c, l_o = _place_catalytic_backbone_from_cb(l_cb, l_ca, l_cg, lys_bb_dihed, psi=lys_psi)

    lys_atoms = {
        "N": l_n, "CA": l_ca, "C": l_c, "O": l_o,
        "CB": l_cb, "CG": l_cg, "CD": cd, "CE": ce, "NZ": nz,
    }

    # Build Asx backbone from (NZ, CG, CB)
    asx_ca = nerf_place(nz, cg, cb, 1.516, 112.6, asx_cg_cb_dihed)
    asx_n, asx_c, asx_o = _place_catalytic_backbone_from_cb(cb, asx_ca, cg, asx_bb_dihed, psi=asx_psi)

    leave_name = "OD2" if asx_type == "ASP" else "ND2"
    asx_atoms = {
        "N": asx_n, "CA": asx_ca, "C": asx_c, "O": asx_o,
        "CB": cb, "CG": cg, "OD1": od1, leave_name: x_leave,
    }

    # M2 fix: Place catalytic Glu bridging Lys NZ and leaving-group X_leave cleanly:
    # d(OE1, NZ) ~ 2.85 A, d(OE2, X_leave) ~ 2.85 A, scanning azimuthal orientation around sep_vec
    # to guarantee zero clashes with Lys, Asx, and W/X/Y.
    mid_nx = 0.5 * (nz + x_leave)
    sep_vec = _norm(nz - x_leave)
    ref_perp = _norm(np.cross(sep_vec, np.array([0.0, 0.0, 1.0]) if abs(sep_vec[2]) < 0.9 else np.array([1.0, 0.0, 0.0])))
    h_off = 2.84 if not ts1_fallback else 2.75

    # Exit-cavity dummy chain (W1, W2, W3) extending cleanly along leaving-group channel
    # Scan slight tilts around u_xleave maximizing distance from Asx(non-leave)/Lys/CG
    core_non_leave = np.vstack([
        np.array(list(lys_atoms.values()), dtype=np.float64),
        np.array([v for k, v in asx_atoms.items() if k != leave_name], dtype=np.float64),
    ])
    best_exit = _norm(x_leave - cg)
    best_w_d = -1.0
    for dx in (-0.25, 0.0, 0.25, 0.45):
        for dy in (-0.45, -0.2, 0.0, 0.2):
            for dz in (-0.45, -0.2, 0.0):
                cand_dir = _norm((x_leave - cg) + np.array([dx, dy, dz]))
                if float(np.dot(cand_dir, _norm(x_leave - cg))) < 0.75:
                    continue
                cand_w = np.array([x_leave + 2.90 * cand_dir, x_leave + 5.70 * cand_dir, x_leave + 8.50 * cand_dir])
                dmin = float(np.linalg.norm(cand_w[:, None, :] - core_non_leave[None, :, :], axis=-1).min())
                if dmin > best_w_d:
                    best_w_d = dmin
                    best_exit = cand_dir
    exit_dir = best_exit
    w1 = x_leave + 2.90 * exit_dir
    w2 = x_leave + 5.70 * exit_dir
    w3 = x_leave + 8.50 * exit_dir
    w_arr = np.array([w1, w2, w3], dtype=np.float64)

    avoid_core = np.vstack([
        np.array([v for k, v in lys_atoms.items() if k != "NZ"], dtype=np.float64),
        np.array([v for k, v in asx_atoms.items() if k != leave_name], dtype=np.float64),
        w_arr,
    ])

    best_glu: Dict[str, np.ndarray] | None = None
    best_glu_min_d = -1.0
    for az_deg in range(0, 360, 10):
        bridge_dir = _rodrigues(sep_vec, math.radians(az_deg)) @ ref_perp
        glu_oe1 = mid_nx + h_off * bridge_dir + 1.103 * sep_vec
        glu_oe2 = mid_nx + h_off * bridge_dir - 1.103 * sep_vec
        glu_cd = mid_nx + (h_off + 0.592) * bridge_dir
        glu_cg = glu_cd + 1.516 * bridge_dir
        for c_chi in (-150.0, -70.0, 70.0, 150.0):
            glu_cb = nerf_place(glu_oe1, glu_cd, glu_cg, 1.520, 112.6, c_chi)
            for c_ca in (-175.0, -70.0, 70.0, 175.0):
                glu_ca = nerf_place(glu_cd, glu_cg, glu_cb, 1.525, 114.1, c_ca)
                glu_n, glu_c, glu_o = _place_catalytic_backbone_from_cb(glu_cb, glu_ca, glu_cg, -70.0, psi=135.0)
                cand = {
                    "N": glu_n, "CA": glu_ca, "C": glu_c, "O": glu_o,
                    "CB": glu_cb, "CG": glu_cg, "CD": glu_cd, "OE1": glu_oe1, "OE2": glu_oe2,
                }
                g_pts = np.array(list(cand.values()), dtype=np.float64)
                d_min = float(np.linalg.norm(g_pts[:, None, :] - avoid_core[None, :, :], axis=-1).min())
                d_oe1_xl = float(np.linalg.norm(glu_oe1 - x_leave))
                d_oe2_nz = float(np.linalg.norm(glu_oe2 - nz))
                d_min = min(d_min, d_oe1_xl, d_oe2_nz)
                if d_min > best_glu_min_d:
                    best_glu_min_d = d_min
                    best_glu = cand
    assert best_glu is not None
    glu_atoms = best_glu

    return {
        "lys": lys_atoms,
        "asx": asx_atoms,
        "glu": glu_atoms,
        "waters": {"W1": w1, "W2": w2, "W3": w3},
        "od1": od1,
        "u_od1": u_od1,
        "x_leave": x_leave,
        "leave_name": leave_name,
        "cg": cg,
    }


def _place_oxyanion_nh_residue(
    od1: np.ndarray,
    u_od1: np.ndarray,
    avoid_pts: np.ndarray,
) -> Dict[str, np.ndarray]:
    """Place a Catcher backbone-NH oxyanion donor H-bonding Asp OD1 at 2.85 A without clashing."""
    base_dir = _norm(u_od1 + np.array([0.20, -0.10, 0.45]))
    n_pos = od1 + 2.86 * base_dir
    best_bb = None
    best_min_d = -1.0
    for az_deg in range(0, 360, 15):
        rot = _rodrigues(base_dir, math.radians(az_deg))
        ca_dir = rot @ _norm(base_dir + np.array([0.75, 0.35, 0.25]))
        hint = rot @ np.array([0.1, 0.8, 0.4])
        bb = _build_canonical_backbone(n_pos, ca_dir, hint, psi=135.0)
        pts = np.array(list(bb.values()))
        d_min = float(np.linalg.norm(pts[:, None, :] - avoid_pts[None, :, :], axis=-1).min())
        if d_min > best_min_d:
            best_min_d = d_min
            best_bb = bb
    assert best_bb is not None
    return best_bb


def _clash_count_and_min(
    pts_a: np.ndarray,
    pts_b: np.ndarray,
    thresh: float = 2.55,
) -> Tuple[int, float]:
    dists = np.linalg.norm(pts_a[:, None, :] - pts_b[None, :, :], axis=-1)
    return int(np.sum(dists < thresh)), float(dists.min())


def _build_6_2_6_tag(
    anchor_res_idx: int,
    anchor_atoms: Dict[str, np.ndarray],
    seq_14: str,
    mode: str,
    avoid_atoms: List[Dict[str, np.ndarray]],
) -> Tuple[List[Tuple[str, Dict[str, np.ndarray]]], Dict[str, float]]:
    """
    Build a clash-free 14-aa 6+2+6 U-latch Tag around a catalytically anchored residue
    at 0-based index `anchor_res_idx` (5 for ASP in Track 1A/1B, 4 for LYS in Track 2)
    using pure Ramachandran dihedrals (zero Rodrigues pivot distortions).

    For mode == 'beta_hairpin' (Track 1B): uses canonical Type I'/II' turn + antiparallel
    beta-strands achieving >= 4 real cross-strand backbone H-bonds (2.75-3.15 A),
    d(CA3, CA12) in [4.5, 5.5] A, d(N, C) in [3.5, 6.5] A, and 0 clashes < 2.5 A.
    """
    avoid_pts = np.array([xyz for r in avoid_atoms for xyz in r.values()], dtype=np.float64)

    def _assemble(params: np.ndarray) -> Tuple[List[Dict[str, np.ndarray]], List[Tuple[str, Dict[str, np.ndarray]]]]:
        phi_a1, psi_a1, phi_t1, psi_t1, phi_t2, psi_t2, phi_a2, psi_a2, sw_phi, sw_psi = params
        # Build anchor_psi + forward residues (anchor_res_idx+1 .. 13)
        # Anchor residue itself uses psi = psi_a1 (or phi_a1 if B5 in Track 2)
        fwd_specs: List[Tuple[float, float, float]] = []
        for idx in range(anchor_res_idx + 1, 14):
            if idx == 5:  # B6 in Track 2 (still Arm 1)
                fwd_specs.append((phi_a1, psi_a1, 180.0))
            elif idx == 6:  # B7 (Turn res 1)
                fwd_specs.append((phi_t1, psi_t1, 180.0))
            elif idx == 7:  # B8 (Turn res 2)
                fwd_specs.append((phi_t2, psi_t2, 180.0))
            elif idx in (8, 9, 10, 11):  # B9..B12 (Arm 2)
                fwd_specs.append((phi_a2, psi_a2, 180.0))
            else:  # B13..B14 (C-term swivel)
                fwd_specs.append((sw_phi, sw_psi, 180.0))

        anchor_psi_val = psi_a1
        fwd_bb = build_peptide_backbone(
            anchor_atoms["N"], anchor_atoms["CA"], anchor_atoms["C"], anchor_psi_val, fwd_specs
        )
        # Update anchor O so it matches anchor_psi_val cleanly
        anchor_o = nerf_place(
            anchor_atoms["N"], anchor_atoms["CA"], anchor_atoms["C"], 1.231, 120.8, anchor_psi_val + 180.0
        )
        anchor_bb = {
            "N": anchor_atoms["N"], "CA": anchor_atoms["CA"], "C": anchor_atoms["C"], "O": anchor_o
        }

        bwd_specs: List[Tuple[float, float, float]] = []
        for k in range(anchor_res_idx):
            pos = anchor_res_idx - 1 - k
            if pos in (0, 1):
                bwd_specs.append((-125.0, 140.0, 180.0))
            else:
                bwd_specs.append((phi_a1, psi_a1, 180.0))
        bwd_bb = build_peptide_backbone_backward(
            anchor_atoms["N"], anchor_atoms["CA"], anchor_atoms["C"], phi_a1, bwd_specs
        )
        all_bb = bwd_bb + [anchor_bb] + fwd_bb

        tag_res: List[Tuple[str, Dict[str, np.ndarray]]] = []
        for idx, ch in enumerate(seq_14):
            res3 = ONE_TO_THREE[ch]
            if idx == anchor_res_idx:
                d_anc = dict(anchor_atoms)
                d_anc["O"] = anchor_o
                tag_res.append((res3, d_anc))
            else:
                chi1 = -65.0 if idx != 9 else -175.0
                chi2 = 180.0 if idx != 9 else 85.0
                tag_res.append((res3, add_sidechain_from_backbone(res3, all_bb[idx], chi1=chi1, chi2=chi2)))
        return all_bb, tag_res

    def _hairpin_hbonds(all_bb: List[Dict[str, np.ndarray]]) -> Tuple[int, float]:
        # Canonical 6+2+6 antiparallel beta-hairpin H-bond pairs: (B6-B9) & (B4-B11)
        pairs = [
            (all_bb[5]["N"], all_bb[8]["O"]),
            (all_bb[8]["N"], all_bb[5]["O"]),
            (all_bb[3]["N"], all_bb[10]["O"]),
            (all_bb[10]["N"], all_bb[3]["O"]),
        ]
        ds = [float(np.linalg.norm(p - q)) for p, q in pairs]
        cnt = sum(1 for d in ds if 2.75 <= d <= 3.15)
        err = sum((d - 2.90) ** 2 + (max(0.0, 2.78 - d) ** 2 + max(0.0, d - 3.08) ** 2) * 4.0 for d in ds)
        return cnt, err

    def _objective(params: np.ndarray) -> float:
        all_bb, tag_res = _assemble(params)
        d_stalk = float(np.linalg.norm(all_bb[2]["CA"] - all_bb[11]["CA"]))
        d_nc = float(np.linalg.norm(all_bb[0]["N"] - all_bb[13]["C"]))
        base_mid = 0.5 * (all_bb[2]["CA"] + all_bb[11]["CA"])
        d_apical = float(np.linalg.norm(base_mid - anchor_atoms.get("CG", anchor_atoms["CA"])))

        loss = 0.0
        if d_stalk < 4.65:
            loss += 25.0 * (4.65 - d_stalk) ** 2
        elif d_stalk > 5.30:
            loss += 25.0 * (d_stalk - 5.30) ** 2
        if d_nc < 3.80:
            loss += 15.0 * (3.80 - d_nc) ** 2
        elif d_nc > 6.10:
            loss += 15.0 * (d_nc - 6.10) ** 2
        if d_apical < 6.8:
            loss += 10.0 * (6.8 - d_apical) ** 2

        if mode == "beta_hairpin":
            _, hb_err = _hairpin_hbonds(all_bb)
            loss += 80.0 * hb_err
        else:
            d_mid = float(np.linalg.norm(all_bb[4]["CA"] - all_bb[9]["CA"]))
            if d_mid < 4.6:
                loss += 15.0 * (4.6 - d_mid) ** 2

        # Intra-Tag heavy-atom non-bonded clashes (|i-j| >= 2, plus adjacent B5.O vs anchor sidechain)
        res_pts = [np.array(list(r[1].values()), dtype=np.float64) for r in tag_res]
        if anchor_res_idx > 0:
            prev_o = all_bb[anchor_res_idx - 1]["O"]
            for aname, xyz in anchor_atoms.items():
                if aname not in ("N", "CA", "C", "O"):
                    d_po = float(np.linalg.norm(prev_o - xyz))
                    if d_po < 2.60:
                        loss += 400.0 * (2.60 - d_po) ** 2
        for i in range(len(res_pts)):
            for j in range(i + 2, len(res_pts)):
                dmat = np.linalg.norm(res_pts[i][:, None, :] - res_pts[j][None, :, :], axis=-1)
                d_min = float(dmat.min())
                if d_min < 2.75:
                    loss += 40.0 * (2.75 - d_min) ** 2
                viol = dmat[dmat < 2.60]
                if viol.size:
                    loss += float(np.sum((2.60 - viol) ** 2)) * 400.0
        return loss

    if mode == "beta_hairpin":
        # Ideal Type II' & Type I' seeds (4 cross-strand H-bonds)
        seeds = [
            np.array([-143.8, 138.5, 55.8, -132.6, -91.1, 6.2, -110.0, 115.8, -110.8, 141.3]),
            np.array([-135.0, 138.0, 60.0, 30.0, 90.0, 0.0, -135.0, 138.0, -110.0, 140.0]),
        ]
        bounds = [
            (-155.0, -110.0), (115.0, 160.0),
            (-120.0, 120.0), (-150.0, 150.0),
            (-120.0, 120.0), (-60.0, 60.0),
            (-155.0, -105.0), (115.0, 160.0),
            (-145.0, -60.0), (110.0, 160.0),
        ]
    else:
        # Track 1A & Track 2: beta Arm 1, smooth turn, PPII Arm 2 (-75, 145)
        seeds = [
            np.array([-130.0, 135.0, 62.0, 32.0, 88.0, 8.0, -75.0, 145.0, -85.0, 135.0]),
            np.array([-130.0, 135.0, 60.0, -120.0, -80.0, 10.0, -75.0, 145.0, -85.0, 135.0]),
            np.array([-125.0, 135.0, -65.0, 130.0, 75.0, -50.0, -75.0, 145.0, -85.0, 135.0]),
        ]
        bounds = [
            (-150.0, -110.0), (115.0, 155.0),
            (-120.0, 120.0), (-150.0, 150.0),
            (-130.0, 130.0), (-80.0, 80.0),
            (-90.0, -60.0), (125.0, 160.0),
            (-130.0, -60.0), (110.0, 160.0),
        ]

    best_x = seeds[0]
    best_val = 1e18
    for s in seeds[:2]:
        res = minimize(_objective, s, method="L-BFGS-B", bounds=bounds, options={"maxiter": 90, "ftol": 1e-4})
        if res.fun < best_val:
            best_val = res.fun
            best_x = res.x
        if best_val < 0.02:
            break

    all_bb, tag_res = _assemble(best_x)
    # Pick clash-free chi1/chi2 rotamers for each non-anchor Tag residue
    avoid_pts_full = np.vstack([
        avoid_pts,
        np.array([xyz for r in all_bb for xyz in r.values()], dtype=np.float64),
    ])
    for idx in range(len(tag_res)):
        if idx == anchor_res_idx or tag_res[idx][0] in ("GLY", "ALA", "PRO"):
            continue
        rname = tag_res[idx][0]
        # Neighbors' backbone + already placed sidechains
        other_pts_list = [xyz for k, (_, r) in enumerate(tag_res) if k != idx for xyz in r.values()]
        other_pts = np.vstack([avoid_pts, np.array(other_pts_list, dtype=np.float64)])
        best_r = tag_res[idx][1]
        best_d = -1.0
        c1_list = (-175.0, -65.0, 65.0) if idx == 9 else tuple(float(x) for x in range(-180, 180, 30))
        c2_list = (85.0, -85.0, 180.0) if idx == 9 else (180.0, -65.0, 65.0)
        for c1 in c1_list:
            for c2 in c2_list:
                cand = add_sidechain_from_backbone(rname, all_bb[idx], chi1=c1, chi2=c2)
                sc_pts = np.array([v for k, v in cand.items() if k not in ("N", "CA", "C", "O")], dtype=np.float64)
                if len(sc_pts) == 0:
                    continue
                dmin = float(np.linalg.norm(sc_pts[:, None, :] - other_pts[None, :, :], axis=-1).min())
                if dmin > best_d:
                    best_d = dmin
                    best_r = cand
        tag_res[idx] = (rname, best_r)

    hb_count, _ = _hairpin_hbonds(all_bb)
    base_mid = 0.5 * (all_bb[2]["CA"] + all_bb[11]["CA"])
    metrics = {
        "d_tag_NC_A": round(float(np.linalg.norm(all_bb[0]["N"] - all_bb[13]["C"])), 3),
        "d_tag_CA3_CA12_A": round(float(np.linalg.norm(all_bb[2]["CA"] - all_bb[11]["CA"])), 3),
        "d_tag_apical_burial_A": round(float(np.linalg.norm(base_mid - anchor_atoms.get("CG", anchor_atoms["CA"]))), 3),
        "hairpin_hbonds": int(hb_count),
    }
    return tag_res, metrics


def _build_track3_open_tag(
    anchor_res_idx: int,
    anchor_atoms: Dict[str, np.ndarray],
    seq_12: str,
) -> List[Tuple[str, Dict[str, np.ndarray]]]:
    """Build a 12-aa linear/slightly bulged Tag for Track 3 Open Saddle."""
    fwd_specs = [(-115.0, 130.0, 180.0)] * (12 - 1 - anchor_res_idx)
    if len(fwd_specs) >= 2:
        fwd_specs[0] = (-75.0, 145.0, 180.0)
    bwd_specs = [(-120.0, 135.0, 180.0)] * anchor_res_idx

    anchor_psi = 135.0
    fwd_bb = build_peptide_backbone(anchor_atoms["N"], anchor_atoms["CA"], anchor_atoms["C"], anchor_psi, fwd_specs)
    anchor_o = nerf_place(anchor_atoms["N"], anchor_atoms["CA"], anchor_atoms["C"], 1.231, 120.8, anchor_psi + 180.0)
    anchor_bb = {"N": anchor_atoms["N"], "CA": anchor_atoms["CA"], "C": anchor_atoms["C"], "O": anchor_o}
    bwd_bb = build_peptide_backbone_backward(anchor_atoms["N"], anchor_atoms["CA"], anchor_atoms["C"], -120.0, bwd_specs)
    all_bb = bwd_bb + [anchor_bb] + fwd_bb

    out: List[Tuple[str, Dict[str, np.ndarray]]] = []
    for idx, ch in enumerate(seq_12):
        res3 = ONE_TO_THREE[ch]
        if idx == anchor_res_idx:
            d_anc = dict(anchor_atoms)
            d_anc["O"] = anchor_o
            out.append((res3, d_anc))
        else:
            out.append((res3, add_sidechain_from_backbone(res3, all_bb[idx])))
    return out


def _build_track2_radial_helix_ncap(
    od1: np.ndarray,
    u_od1: np.ndarray,
    cg: np.ndarray,
    lys_atoms: Dict[str, np.ndarray],
    asn_atoms: Dict[str, np.ndarray],
    glu_atoms: Dict[str, np.ndarray],
    tag_res: List[Tuple[str, Dict[str, np.ndarray]]],
    waters: Dict[str, np.ndarray],
) -> Tuple[List[Tuple[str, Dict[str, np.ndarray]]], Dict[str, float]]:
    """
    Build Track 2 Catcher motif (Chain A):
      A1: ASN (catalytic Asn in extended beta psi=+145 deg)
      A2: VAL (Asn+1 strictly in {V,I,L}, d(A2_N, A1_CG) >= 3.9 A)
      A3: GLU (catalytic Glu, d(OE1/OE2, N1..N3_N) >= 5.0 A)
      A4: SER (N0 g- half-cap H-bonding N2/N3 NH at 2.75-3.05 A, leaving N1 + dipole on Asn OD1)
      A5..A8: ALA x4 (N1..N4 alpha-helix with h . actual_n_away >= +0.70, cos(OD1-N1, h) <= -0.50)
      A9: PHE (V26F-style hydrophobic clamp built with canonical NeRF backbone at ~3.9 A from Tag-Lys CB..CE)
    """
    # Place A2 VAL from A1 ASN using explicit Asn psi = +145.0 deg
    asn_psi = 145.0
    asn_o = nerf_place(asn_atoms["N"], asn_atoms["CA"], asn_atoms["C"], 1.231, 120.8, asn_psi + 180.0)
    asn_atoms = {**asn_atoms, "O": asn_o}
    val_bb = build_peptide_backbone(
        asn_atoms["N"], asn_atoms["CA"], asn_atoms["C"], asn_psi, [(-130.0, 140.0, 180.0)]
    )[0]
    val_atoms = add_sidechain_from_backbone("VAL", val_bb, chi1=-65.0)

    # M4 fix: compute actual_n_away dynamically from REAL Tag COM -> Asn CG!
    tag_pts = np.array([xyz for _, r in tag_res for xyz in r.values()], dtype=np.float64)
    tag_com = tag_pts.mean(axis=0)
    actual_n_away = _norm(asn_atoms["CG"] - tag_com)

    # Build canonical ideal alpha-helix (phi=-64, psi=-45) with N0 SER (phi=-95, psi=+150, chi1=+90)
    h_n1 = np.array([0.0, 0.0, 0.0])
    h_bb1 = _build_canonical_backbone(h_n1, np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), psi=-45.0)
    helix_bb_local = [h_bb1]
    helix_bb_local.extend(
        build_peptide_backbone(h_bb1["N"], h_bb1["CA"], h_bb1["C"], -45.0, [(-64.0, -45.0, 180.0)] * 3)
    )
    ser_bb_local = build_peptide_backbone_backward(
        h_bb1["N"], h_bb1["CA"], h_bb1["C"], -64.0, [(-95.0, 150.0, 180.0)]
    )[0]
    # Scan N0 SER chi1 so OG H-bonds N2/N3 N cleanly (2.75-3.05 A)
    best_ser_local = add_sidechain_from_backbone("SER", ser_bb_local, chi1=90.0)
    best_ser_err = 99.0
    for c1 in range(-180, 180, 15):
        cand_ser = add_sidechain_from_backbone("SER", ser_bb_local, chi1=float(c1))
        d_n2 = float(np.linalg.norm(cand_ser["OG"] - helix_bb_local[1]["N"]))
        d_n3 = float(np.linalg.norm(cand_ser["OG"] - helix_bb_local[2]["N"]))
        err = min(abs(d_n2 - 2.88), abs(d_n3 - 2.88))
        if err < best_ser_err:
            best_ser_err = err
            best_ser_local = cand_ser

    h_axis_local = _norm(helix_bb_local[3]["CA"] - helix_bb_local[0]["CA"])

    # Orient helix radially away along actual_n_away (and away from Glu/Lys/WXY)
    avoid_core_pts = np.vstack([
        tag_pts,
        np.array(list(asn_atoms.values())),
        np.array(list(val_atoms.values())),
        np.array(list(glu_atoms.values())),
        np.array(list(waters.values())),
    ])

    best_helix_res = None
    best_ser_atoms = None
    best_score = -1e9
    # Search candidate axis directions aligned with both actual_n_away (>=0.72) and u_od1 (>=0.55)
    for w_od1 in (0.0, 0.25, 0.50, 0.75):
        base_dir = _norm((1.0 - w_od1) * actual_n_away + w_od1 * u_od1)
        for tx in (-0.25, 0.0, 0.25):
            for ty in (-0.25, 0.0, 0.25):
                for tz in (-0.25, 0.0, 0.25):
                    cand_dir = _norm(base_dir + np.array([tx, ty, tz]))
                    if float(np.dot(cand_dir, actual_n_away)) < 0.72:
                        continue
                    if float(np.dot(cand_dir, u_od1)) < 0.52:
                        continue
                    r_tilt = _rot_between(h_axis_local, cand_dir)
                    # N1 sits at 2.94 A from OD1 along cand_dir (in [2.75, 3.00] A, cos(OD1 - N1, h) <= -0.52)
                    target_n1 = od1 + 2.94 * cand_dir
                    for az_deg in range(0, 360, 20):
                        rot = _rodrigues(cand_dir, math.radians(az_deg)) @ r_tilt
                        ser_w = {k: target_n1 + rot @ (v - h_n1) for k, v in best_ser_local.items()}
                        h_res_w = []
                        for rbb in helix_bb_local:
                            rbb_w = {k: target_n1 + rot @ (v - h_n1) for k, v in rbb.items()}
                            h_res_w.append(("ALA", add_sidechain_from_backbone("ALA", rbb_w)))

                        h_pts = np.array([xyz for r in [ser_w] + [x[1] for x in h_res_w] for xyz in r.values()])
                        d_ext = float(np.linalg.norm(h_pts[:, None, :] - avoid_core_pts[None, :, :], axis=-1).min())
                        d_glu_ncap = min(
                            float(np.linalg.norm(glu_atoms[oe] - h_res_w[i][1]["N"]))
                            for oe in ("OE1", "OE2")
                            for i in (0, 1, 2)
                        )
                        d_lys_n1 = float(np.linalg.norm(lys_atoms["NZ"] - h_res_w[0][1]["N"]))
                        d_od1_n1 = float(np.linalg.norm(od1 - h_res_w[0][1]["N"]))
                        d_cb1_od1 = float(np.linalg.norm(h_res_w[0][1]["CB"] - od1))

                        if d_ext < 2.50 or d_glu_ncap < 5.05 or d_lys_n1 < d_od1_n1 + 1.55 or d_cb1_od1 < 2.60:
                            continue
                        score = d_ext + 0.3 * min(d_glu_ncap, 7.0) + 2.0 * float(np.dot(cand_dir, actual_n_away))
                        if score > best_score:
                            best_score = score
                            best_ser_atoms = ser_w
                            best_helix_res = h_res_w

    if best_helix_res is None or best_ser_atoms is None:
        raise RuntimeError("Failed to place clash-free Track-2 radial helix satisfying all N-cap invariants.")

    helix_residues: List[Tuple[str, Dict[str, np.ndarray]]] = [("SER", best_ser_atoms)] + best_helix_res

    # M1+M4 fix: V26F-style Tag-Lys hydrophobic clamp built via canonical NeRF frame
    lys_pts = np.array([lys_atoms[b] for b in ("CB", "CG", "CD", "CE")], dtype=np.float64)
    lys_mid = 0.5 * (lys_atoms["CD"] + lys_atoms["CE"])
    avoid_for_phe = np.vstack([
        avoid_core_pts,
        np.array([xyz for _, r in helix_residues for xyz in r.values()], dtype=np.float64),
    ])

    best_phe = None
    best_phe_score = -1e9
    for az_deg in range(0, 360, 20):
        clamp_base = _norm(np.cross(lys_atoms["CE"] - lys_atoms["CG"], od1 - cg))
        clamp_dir = _rodrigues(lys_atoms["CE"] - lys_atoms["CG"], math.radians(az_deg)) @ clamp_base
        ca_dir_hint = _rodrigues(clamp_dir, math.radians(45.0)) @ _norm(np.cross(clamp_dir, np.array([0.0, 0.0, 1.0]) if abs(clamp_dir[2]) < 0.9 else np.array([1.0, 0.0, 0.0])))
        phe_n = lys_mid + 6.2 * clamp_dir
        phe_bb = _build_canonical_backbone(phe_n, ca_dir_hint, -clamp_dir, psi=135.0)
        for c1 in (-65.0, -175.0, 65.0):
            for c2 in (90.0, 0.0):
                cand_phe = add_sidechain_from_backbone("PHE", phe_bb, chi1=c1, chi2=c2)
                ring_pts = np.array([cand_phe[a] for a in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")])
                min_ring_lys = float(np.linalg.norm(ring_pts[:, None, :] - lys_pts[None, :, :], axis=-1).min())
                # Shift rigidly along clamp_dir so min_ring_lys == 3.90 A
                shift = (3.90 - min_ring_lys) * _norm(ring_pts.mean(axis=0) - lys_mid)
                shifted_phe = {k: v + shift for k, v in cand_phe.items()}
                phe_pts = np.array(list(shifted_phe.values()), dtype=np.float64)
                d_ext = float(np.linalg.norm(phe_pts[:, None, :] - avoid_for_phe[None, :, :], axis=-1).min())
                if d_ext > best_phe_score:
                    best_phe_score = d_ext
                    best_phe = shifted_phe

    if best_phe is None or best_phe_score < 2.55:
        raise RuntimeError(f"Track-2 V26F Phe placement failed clash gate (min_d={best_phe_score:.3f} A).")

    catcher_residues: List[Tuple[str, Dict[str, np.ndarray]]] = [
        ("ASN", asn_atoms),
        ("VAL", val_atoms),
        ("GLU", glu_atoms),
    ] + helix_residues + [("PHE", best_phe)]

    # Measure Track-2 invariants using REAL Tag COM
    h_vec = _norm(helix_residues[4][1]["CA"] - helix_residues[1][1]["CA"])
    h_dot_naway = float(np.dot(h_vec, actual_n_away))
    cos_od1_h = float(np.dot(_norm(od1 - helix_residues[1][1]["N"]), h_vec))
    d_glu_ncap = min(
        float(np.linalg.norm(glu_atoms[oe] - helix_residues[i][1]["N"]))
        for oe in ("OE1", "OE2")
        for i in (1, 2, 3)
    )
    d_ser_n2 = float(np.linalg.norm(best_ser_atoms["OG"] - helix_residues[2][1]["N"]))
    d_ser_n3 = float(np.linalg.norm(best_ser_atoms["OG"] - helix_residues[3][1]["N"]))
    d_asn_next_n_cg = float(np.linalg.norm(val_atoms["N"] - asn_atoms["CG"]))
    asn_psi_meas = compute_dihedral_deg(asn_atoms["N"], asn_atoms["CA"], asn_atoms["C"], val_atoms["N"])
    d_clamp_lys = min(
        float(np.linalg.norm(best_phe[a] - lys_atoms[b]))
        for a in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")
        for b in ("CB", "CG", "CD", "CE")
    )
    metrics = {
        "h_dot_actual_n_away": round(h_dot_naway, 4),
        "cos_od1_n1_h": round(cos_od1_h, 4),
        "d_glu_ncap_min_A": round(d_glu_ncap, 3),
        "d_n0_ser_og_n2_A": round(d_ser_n2, 3),
        "d_n0_ser_og_n3_A": round(d_ser_n3, 3),
        "d_asn1N_asnCG_A": round(d_asn_next_n_cg, 3),
        "asn_psi_deg": round(asn_psi_meas, 2),
        "d_v26f_clamp_lys_A": round(d_clamp_lys, 3),
        "d_n1N_od1_A": round(float(np.linalg.norm(helix_residues[1][1]["N"] - od1)), 3),
        "d_n1N_lysNZ_A": round(float(np.linalg.norm(helix_residues[1][1]["N"] - lys_atoms["NZ"])), 3),
    }
    return catcher_residues, metrics


def validate_motif_geometry(
    chains: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]],
    bond: Tuple[Tuple[str, int, str], Tuple[str, int, str]] | None,
    track: str,
    ts1_fallback: bool,
) -> Dict[str, object]:
    """Run strict deterministic Phase-A geometry, chirality, H-bond, and clash checks."""
    # Disconnected Catcher motif segments (only bonded steps have peptide bonds)
    if "track2" in track:
        bonded_a_steps = {(0, 1), (3, 4), (4, 5), (5, 6), (6, 7)}
    else:
        bonded_a_steps = set()

    bb_violations: List[str] = []
    chirality_violations: List[str] = []
    for cid in ("A", "B"):
        res_list = chains[cid]
        for idx, (rname, adict) in enumerate(res_list):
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
            if idx + 1 < len(res_list):
                if cid == "B" or (cid == "A" and (idx, idx + 1) in bonded_a_steps):
                    d_pep = float(np.linalg.norm(c - res_list[idx + 1][1]["N"]))
                    if not (1.30 <= d_pep <= 1.36):
                        bb_violations.append(f"{cid}{idx+1}->{idx+2} d(C,N)={d_pep:.3f}")

    # Collect all protein heavy atoms to check non-bonded clashes < 2.4 A
    prot_atoms: List[Tuple[str, int, str, np.ndarray]] = []
    for cid in ("A", "B"):
        for idx, (_, adict) in enumerate(chains[cid], start=1):
            for aname, xyz in adict.items():
                prot_atoms.append((cid, idx, aname, xyz))

    clashes: List[str] = []
    for i in range(len(prot_atoms)):
        c1, r1, a1, p1 = prot_atoms[i]
        for j in range(i + 1, len(prot_atoms)):
            c2, r2, a2, p2 = prot_atoms[j]
            if c1 == c2 and r1 == r2:
                continue  # intra-residue covalent topology
            if c1 == c2 and r2 == r1 + 1:
                if c1 == "B" or (c1 == "A" and (r1 - 1, r2 - 1) in bonded_a_steps):
                    # Skip peptide-bond covalent neighborhood (1-2, 1-3, and Pro CD-C)
                    if {a1, a2} <= {"N", "CA", "C", "O", "CB", "CD"}:
                        continue
            # Skip intentional 1.52 A covalent NZ-CG bond + 1-3 neighbors in TI
            if bond is not None and not ts1_fallback:
                (bc1, br1, ba1), (bc2, br2, ba2) = bond
                if ((c1 == bc1 and r1 == br1 and a1 == ba1 and c2 == bc2 and r2 == br2 and a2 == ba2) or
                        (c2 == bc1 and r2 == br1 and a2 == ba1 and c1 == bc2 and r1 == br2 and a1 == ba2)):
                    continue
                # 1-3 neighbors across NZ-CG (CE/CD-CG or NZ-CB/OD1/OD2/ND2)
                is_13 = (
                    (c1 == bc1 and r1 == br1 and a1 == "NZ" and c2 == bc2 and r2 == br2 and a2 in ("CB", "OD1", "OD2", "ND2"))
                    or (c2 == bc1 and r2 == br1 and a2 == "NZ" and c1 == bc2 and r1 == br2 and a1 in ("CB", "OD1", "OD2", "ND2"))
                    or (c1 == bc1 and r1 == br1 and a1 == "CE" and c2 == bc2 and r2 == br2 and a2 == "CG")
                    or (c2 == bc1 and r2 == br1 and a2 == "CE" and c1 == bc2 and r1 == br2 and a1 == "CG")
                )
                if is_13:
                    continue
            d = float(np.linalg.norm(p1 - p2))
            if d < 2.40:
                clashes.append(f"{c1}{r1}.{a1}-{c2}{r2}.{a2}={d:.3f}")

    # Water / NH3 dummy separation from non-leaving protein atoms >= 3.00 A
    if "track2" in track:
        leave_pt = chains["A"][0][1]["ND2"]
        leave_key = ("A", 1, "ND2")
    else:
        leave_pt = chains["B"][5][1]["OD2"]
        leave_key = ("B", 6, "OD2")

    w_pts = [chains[cid][0][1]["O"] for cid in ("W", "X", "Y")]
    d_w1_leave = float(np.linalg.norm(w_pts[0] - leave_pt))
    min_w_other = min(
        float(np.linalg.norm(wp - p))
        for wp in w_pts
        for (c, r, a, p) in prot_atoms
        if (c, r, a) != leave_key
    )

    return {
        "bb_violations": bb_violations,
        "chirality_violations": chirality_violations,
        "clashes_lt_2p4A": clashes,
        "d_W1_leave_A": round(d_w1_leave, 3),
        "min_WXY_other_A": round(min_w_other, 3),
    }


def write_pdb_and_cif(
    chains: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]],
    covalent_bond: Tuple[Tuple[str, int, str], Tuple[str, int, str]] | None,
    pdb_path: Path,
    cif_path: Path,
    exit_resname: str = "NH3",
) -> None:
    """Write matching PDB (with CONECT) and mmCIF (with _struct_conn) files."""
    pdb_lines: List[str] = ["HEADER    DE NOVO TI MOTIF V2.1"]
    atom_serial = 1
    atom_serial_lookup: Dict[Tuple[str, int, str], int] = {}
    atom_site_lines: List[str] = []

    chain_entity = {"A": 1, "B": 2, "W": 3, "X": 4, "Y": 5}
    cif_lines: List[str] = [
        f"data_{pdb_path.stem}",
        "#",
        "loop_",
        "_entity.id",
        "_entity.type",
        "1 polymer",
        "2 polymer",
        "3 non-polymer",
        "4 non-polymer",
        "5 non-polymer",
        "#",
        "loop_",
        "_struct_asym.id",
        "_struct_asym.entity_id",
        "A 1",
        "B 2",
        "W 3",
        "X 4",
        "Y 5",
        "#",
    ]
    cif_lines.extend([
        "loop_",
        "_entity_poly.entity_id",
        "_entity_poly.type",
        "_entity_poly.pdbx_strand_id",
        "1 polypeptide(L) A",
        "2 polypeptide(L) B",
        "#",
        "loop_",
        "_entity_poly_seq.entity_id",
        "_entity_poly_seq.num",
        "_entity_poly_seq.mon_id",
        "_entity_poly_seq.hetero",
    ])
    for cid in ("A", "B"):
        ent_id = chain_entity[cid]
        for ridx, (rname, _) in enumerate(chains[cid], start=1):
            cif_lines.append(f"{ent_id} {ridx} {rname} n")
    cif_lines.append("#")

    for chain_id, res_list in chains.items():
        ent_id = chain_entity.get(chain_id, 3)
        is_het = chain_id in ("W", "X", "Y")
        rec_type = "HETATM" if is_het else "ATOM  "
        for res_idx, (res_name, atom_dict) in enumerate(res_list, start=1):
            rname = exit_resname if is_het else res_name
            for atom_name, xyz in atom_dict.items():
                aname = "N" if (is_het and exit_resname == "NH3") else ("O" if is_het else atom_name)
                elem = "N" if (is_het and exit_resname == "NH3") else ("O" if is_het else ELEMENT_MAP.get(aname, aname[0]))
                atom_serial_lookup[(chain_id, res_idx, aname)] = atom_serial
                x, y, z = float(xyz[0]), float(xyz[1]), float(xyz[2])
                name_fmt = f" {aname:<3s}" if len(aname) < 4 else f"{aname:<4s}"
                pdb_lines.append(
                    f"{rec_type}{atom_serial:5d} {name_fmt} {rname:>3s} {chain_id:1s}{res_idx:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}  "
                )
                group_pdb = "HETATM" if is_het else "ATOM"
                label_seq = "." if is_het else str(res_idx)
                atom_site_lines.append(
                    f"{group_pdb} {atom_serial} {elem} {aname} . {rname} {chain_id} {ent_id} {label_seq} ? "
                    f"{x:.3f} {y:.3f} {z:.3f} 1.00 0.00 ? {res_idx} {rname} {chain_id} {aname} 1"
                )
                atom_serial += 1
        if not is_het:
            pdb_lines.append(f"TER   {atom_serial:5d}      {res_list[-1][0]:>3s} {chain_id:1s}{len(res_list):4d}")
            atom_serial += 1

    if covalent_bond is not None:
        (c1, r1, a1), (c2, r2, a2) = covalent_bond
        s1 = atom_serial_lookup[(c1, r1, a1)]
        s2 = atom_serial_lookup[(c2, r2, a2)]
        pdb_lines.append(f"CONECT{s1:5d}{s2:5d}")
        pdb_lines.append(f"CONECT{s2:5d}{s1:5d}")
        rname1 = chains[c1][r1 - 1][0]
        rname2 = chains[c2][r2 - 1][0]
        cif_lines.extend([
            "loop_",
            "_struct_conn.id",
            "_struct_conn.conn_type_id",
            "_struct_conn.ptnr1_label_asym_id",
            "_struct_conn.ptnr1_label_comp_id",
            "_struct_conn.ptnr1_label_seq_id",
            "_struct_conn.ptnr1_label_atom_id",
            "_struct_conn.ptnr1_auth_asym_id",
            "_struct_conn.ptnr1_auth_comp_id",
            "_struct_conn.ptnr1_auth_seq_id",
            "_struct_conn.ptnr2_label_asym_id",
            "_struct_conn.ptnr2_label_comp_id",
            "_struct_conn.ptnr2_label_seq_id",
            "_struct_conn.ptnr2_label_atom_id",
            "_struct_conn.ptnr2_auth_asym_id",
            "_struct_conn.ptnr2_auth_comp_id",
            "_struct_conn.ptnr2_auth_seq_id",
            "_struct_conn.pdbx_dist_value",
            f"covale1 covale {c1} {rname1} {r1} {a1} {c1} {rname1} {r1} "
            f"{c2} {rname2} {r2} {a2} {c2} {rname2} {r2} 1.520",
            "#",
        ])

    pdb_lines.append("END")
    cif_lines.extend([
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
        "_atom_site.pdbx_formal_charge",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_atom_id",
        "_atom_site.pdbx_PDB_model_num",
    ])
    cif_lines.extend(atom_site_lines)
    cif_lines.append("#")

    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    pdb_path.write_text("\n".join(pdb_lines) + "\n")
    cif_path.write_text("\n".join(cif_lines) + "\n")


def build_track_motif(
    track: str,
    out_dir: Path,
    ts1_fallback: bool = False,
    exit_ccd: str = "NH3",
) -> Dict[str, object]:
    """Generate PDB, mmCIF, and geometric validation summary for one design track."""
    from score_bakeoff_filters import check_tag_hygiene

    tag_seq_target = HYGIENE_CLEAN_TAGS[track]
    hyg = check_tag_hygiene(tag_seq_target, track)
    if not hyg["tag_hygiene_pass"]:
        raise RuntimeError(f"Motif Tag sequence for {track} failed hygiene: {hyg}")

    if track in ("track1a_beta_ppii", "track1b_beta_hairpin"):
        mode = "beta_ppii" if track == "track1a_beta_ppii" else "beta_hairpin"
        # Build internal Tag fold ONCE at canonical reference core, then rigidly map onto clash-free Asx orientation
        ref_core = build_sp3_reaction_core("ASP", ts1_fallback=ts1_fallback, asx_bb_dihed=175.0, asx_cg_cb_dihed=180.0)
        ref_tag, tag_metrics = _build_6_2_6_tag(
            5,
            ref_core["asx"],
            tag_seq_target,
            mode=mode,
            avoid_atoms=[ref_core["lys"], ref_core["glu"], ref_core["waters"]],
        )
        ref_n, ref_ca, ref_c = ref_core["asx"]["N"], ref_core["asx"]["CA"], ref_core["asx"]["C"]
        ref_frame = np.column_stack([
            _norm(ref_ca - ref_n),
            _norm(np.cross(ref_ca - ref_n, ref_c - ref_ca)),
            _norm(np.cross(_norm(ref_ca - ref_n), np.cross(ref_ca - ref_n, ref_c - ref_ca))),
        ])

        best_pack = None
        best_clearance = -1.0
        for cg_cb_d in (-150.0, -90.0, -30.0, 30.0, 90.0, 150.0, 180.0):
            for a_dihed in (-150.0, -75.0, 0.0, 75.0, 150.0):
                cand_core = build_sp3_reaction_core(
                    "ASP", ts1_fallback=ts1_fallback, asx_bb_dihed=a_dihed, asx_cg_cb_dihed=cg_cb_d
                )
                c_n, c_ca, c_c = cand_core["asx"]["N"], cand_core["asx"]["CA"], cand_core["asx"]["C"]
                c_frame = np.column_stack([
                    _norm(c_ca - c_n),
                    _norm(np.cross(c_ca - c_n, c_c - c_ca)),
                    _norm(np.cross(_norm(c_ca - c_n), np.cross(c_ca - c_n, c_c - c_ca))),
                ])
                rot = c_frame @ ref_frame.T
                cand_tag: List[Tuple[str, Dict[str, np.ndarray]]] = []
                for idx_r, (rn, rdict) in enumerate(ref_tag):
                    if idx_r == 5:
                        d_anc = dict(cand_core["asx"])
                        d_anc["O"] = c_ca + rot @ (rdict["O"] - ref_ca)
                        cand_tag.append((rn, d_anc))
                    else:
                        cand_tag.append((rn, {k: c_ca + rot @ (v - ref_ca) for k, v in rdict.items()}))
                avoid_w = np.array(list(cand_core["waters"].values()), dtype=np.float64)
                tag_pts_all = np.array([xyz for _, r in cand_tag for xyz in r.values()], dtype=np.float64)
                cand_oxy = _place_oxyanion_nh_residue(
                    cand_core["od1"],
                    cand_core["u_od1"],
                    np.vstack([
                        np.array(list(cand_core["lys"].values())),
                        np.array(list(cand_core["glu"].values())),
                        tag_pts_all,
                        avoid_w,
                    ]),
                )
                cand_chains = {
                    "A": [("LYS", cand_core["lys"]), ("GLU", cand_core["glu"]), ("GLY", cand_oxy)],
                    "B": cand_tag,
                    "W": [(exit_ccd, {"O": cand_core["waters"]["W1"]})],
                    "X": [(exit_ccd, {"O": cand_core["waters"]["W2"]})],
                    "Y": [(exit_ccd, {"O": cand_core["waters"]["W3"]})],
                }
                v = validate_motif_geometry(cand_chains, None if ts1_fallback else (("A", 1, "NZ"), ("B", 6, "CG")), track, ts1_fallback)
                if not v["bb_violations"] and not v["chirality_violations"] and not v["clashes_lt_2p4A"] and float(v["min_WXY_other_A"]) >= 3.00:
                    # Measure min clearance between Tag and Catcher/WXY
                    c_pts = np.vstack([
                        np.array(list(cand_core["lys"].values())),
                        np.array(list(cand_core["glu"].values())),
                        np.array(list(cand_oxy.values())),
                        avoid_w,
                    ])
                    non_anc_tag = np.array([xyz for k_r, (_, r) in enumerate(cand_tag) if k_r != 5 for xyz in r.values()], dtype=np.float64)
                    clr = float(np.linalg.norm(non_anc_tag[:, None, :] - c_pts[None, :, :], axis=-1).min())
                    if clr > best_clearance:
                        best_clearance = clr
                        best_pack = (cand_core, cand_oxy, cand_tag, tag_metrics)
        assert best_pack is not None, f"No clash-free Asx orientation found for {track}"
        core, oxy_nh, tag_res, tag_metrics = best_pack
        catcher_res = [
            ("LYS", core["lys"]),
            ("GLU", core["glu"]),
            ("GLY", oxy_nh),
        ]
        bond = None if ts1_fallback else (("A", 1, "NZ"), ("B", 6, "CG"))
        extra_metrics: Dict[str, object] = {
            **tag_metrics,
            "d_glu_oe1_lys_nz_A": round(float(np.linalg.norm(core["glu"]["OE1"] - core["lys"]["NZ"])), 3),
            "d_glu_oe2_xleave_A": round(float(np.linalg.norm(core["glu"]["OE2"] - core["x_leave"])), 3),
            "d_oxyN_od1_A": round(float(np.linalg.norm(oxy_nh["N"] - core["od1"])), 3),
        }

    elif track == "track2_radial_ncap":
        # Build internal 6+2+6 Tag fold ONCE, then rigidly orient (lys_ce_dihed, lys_bb_dihed)
        # so Tag sits cleanly opposite u_od1 (actual_n_away aligned with u_od1) with 0 clashes
        ref_core = build_sp3_reaction_core("ASN", ts1_fallback=ts1_fallback, lys_bb_dihed=-75.0, lys_ce_dihed=180.0, asx_bb_dihed=175.0, asx_psi=145.0)
        ref_tag, tag_metrics = _build_6_2_6_tag(
            4,
            ref_core["lys"],
            tag_seq_target,
            mode="beta_ppii",
            avoid_atoms=[ref_core["asx"], ref_core["glu"], ref_core["waters"]],
        )
        ref_n, ref_ca, ref_c = ref_core["lys"]["N"], ref_core["lys"]["CA"], ref_core["lys"]["C"]
        ref_frame = np.column_stack([
            _norm(ref_ca - ref_n),
            _norm(np.cross(ref_ca - ref_n, ref_c - ref_ca)),
            _norm(np.cross(_norm(ref_ca - ref_n), np.cross(ref_ca - ref_n, ref_c - ref_ca))),
        ])

        best_t2_pack = None
        best_t2_score = -1e9
        for l_ce in (90.0, 150.0, 180.0, -150.0):
            for l_dihed in (75.0, 150.0, -75.0):
                for a_cgcb in (-90.0, 0.0, 90.0):
                    cand_core = build_sp3_reaction_core(
                        "ASN", ts1_fallback=ts1_fallback, lys_bb_dihed=l_dihed, lys_ce_dihed=l_ce,
                        asx_bb_dihed=0.0, asx_cg_cb_dihed=a_cgcb, asx_psi=145.0,
                    )
                    c_n, c_ca, c_c = cand_core["lys"]["N"], cand_core["lys"]["CA"], cand_core["lys"]["C"]
                    c_frame = np.column_stack([
                        _norm(c_ca - c_n),
                        _norm(np.cross(c_ca - c_n, c_c - c_ca)),
                        _norm(np.cross(_norm(c_ca - c_n), np.cross(c_ca - c_n, c_c - c_ca))),
                    ])
                    rot = c_frame @ ref_frame.T
                    cand_tag: List[Tuple[str, Dict[str, np.ndarray]]] = []
                    for idx_r, (rn, rdict) in enumerate(ref_tag):
                        if idx_r == 4:
                            d_anc = dict(cand_core["lys"])
                            d_anc["O"] = c_ca + rot @ (rdict["O"] - ref_ca)
                            cand_tag.append((rn, d_anc))
                        else:
                            cand_tag.append((rn, {k: c_ca + rot @ (v - ref_ca) for k, v in rdict.items()}))
                    tag_pts = np.array([xyz for _, r in cand_tag for xyz in r.values()], dtype=np.float64)
                    core_pts = np.vstack([
                        np.array([v for k, v in cand_core["asx"].items()]),
                        np.array(list(cand_core["glu"].values())),
                        np.array(list(cand_core["waters"].values())),
                    ])
                    non_anc_pts = np.array([xyz for k_r, (_, r) in enumerate(cand_tag) if k_r != 4 for xyz in r.values()], dtype=np.float64)
                    d_clr = float(np.linalg.norm(non_anc_pts[:, None, :] - core_pts[None, :, :], axis=-1).min())
                    if d_clr < 2.60:
                        continue
                    n_away_cand = _norm(cand_core["asx"]["CG"] - tag_pts.mean(axis=0))
                    align = float(np.dot(n_away_cand, cand_core["u_od1"]))
                    if align < 0.25:
                        continue
                    try:
                        cand_catcher, cand_t2m = _build_track2_radial_helix_ncap(
                            cand_core["od1"], cand_core["u_od1"], cand_core["cg"],
                            cand_core["lys"], cand_core["asx"], cand_core["glu"],
                            cand_tag, cand_core["waters"],
                        )
                    except RuntimeError:
                        continue
                    cand_chains = {
                        "A": cand_catcher,
                        "B": cand_tag,
                        "W": [(exit_ccd, {"O": cand_core["waters"]["W1"]})],
                        "X": [(exit_ccd, {"O": cand_core["waters"]["W2"]})],
                        "Y": [(exit_ccd, {"O": cand_core["waters"]["W3"]})],
                    }
                    v = validate_motif_geometry(cand_chains, None if ts1_fallback else (("B", 5, "NZ"), ("A", 1, "CG")), track, ts1_fallback)
                    if v["bb_violations"] or v["chirality_violations"] or v["clashes_lt_2p4A"] or float(v["min_WXY_other_A"]) < 3.00:
                        continue
                    sc = float(cand_t2m["h_dot_actual_n_away"]) + 0.1 * d_clr
                    if sc > best_t2_score:
                        best_t2_score = sc
                        best_t2_pack = (cand_core, cand_tag, cand_catcher, cand_t2m)
                if best_t2_pack is not None:
                    break
            if best_t2_pack is not None:
                break
        assert best_t2_pack is not None, "No clash-free Track-2 orientation found"
        core, tag_res, catcher_res, t2_metrics = best_t2_pack
        bond = None if ts1_fallback else (("B", 5, "NZ"), ("A", 1, "CG"))
        extra_metrics = {
            **tag_metrics,
            **t2_metrics,
            "d_glu_oe1_lys_nz_A": round(float(np.linalg.norm(core["glu"]["OE1"] - core["lys"]["NZ"])), 3),
            "d_glu_oe2_xleave_A": round(float(np.linalg.norm(core["glu"]["OE2"] - core["x_leave"])), 3),
            "d_oxyN_od1_A": t2_metrics["d_n1N_od1_A"],
        }

    elif track == "track3_open_saddle":
        ref_core = build_sp3_reaction_core("ASP", ts1_fallback=ts1_fallback, asx_bb_dihed=175.0, asx_cg_cb_dihed=180.0)
        ref_tag = _build_track3_open_tag(5, ref_core["asx"], tag_seq_target)
        ref_n, ref_ca, ref_c = ref_core["asx"]["N"], ref_core["asx"]["CA"], ref_core["asx"]["C"]
        ref_frame = np.column_stack([
            _norm(ref_ca - ref_n),
            _norm(np.cross(ref_ca - ref_n, ref_c - ref_ca)),
            _norm(np.cross(_norm(ref_ca - ref_n), np.cross(ref_ca - ref_n, ref_c - ref_ca))),
        ])

        best_t3_pack = None
        best_t3_clr = -1.0
        for cg_cb_d in (-150.0, -90.0, -30.0, 30.0, 90.0, 150.0, 180.0):
            for a_dihed in (-150.0, -75.0, 0.0, 75.0, 150.0):
                cand_core = build_sp3_reaction_core(
                    "ASP", ts1_fallback=ts1_fallback, asx_bb_dihed=a_dihed, asx_cg_cb_dihed=cg_cb_d
                )
                c_n, c_ca, c_c = cand_core["asx"]["N"], cand_core["asx"]["CA"], cand_core["asx"]["C"]
                c_frame = np.column_stack([
                    _norm(c_ca - c_n),
                    _norm(np.cross(c_ca - c_n, c_c - c_ca)),
                    _norm(np.cross(_norm(c_ca - c_n), np.cross(c_ca - c_n, c_c - c_ca))),
                ])
                rot = c_frame @ ref_frame.T
                cand_tag: List[Tuple[str, Dict[str, np.ndarray]]] = []
                for idx_r, (rn, rdict) in enumerate(ref_tag):
                    if idx_r == 5:
                        d_anc = dict(cand_core["asx"])
                        d_anc["O"] = c_ca + rot @ (rdict["O"] - ref_ca)
                        cand_tag.append((rn, d_anc))
                    else:
                        cand_tag.append((rn, {k: c_ca + rot @ (v - ref_ca) for k, v in rdict.items()}))
                avoid_w = np.array(list(cand_core["waters"].values()), dtype=np.float64)
                tag_pts_all = np.array([xyz for _, r in cand_tag for xyz in r.values()], dtype=np.float64)
                cand_oxy = _place_oxyanion_nh_residue(
                    cand_core["od1"],
                    cand_core["u_od1"],
                    np.vstack([
                        np.array(list(cand_core["lys"].values())),
                        np.array(list(cand_core["glu"].values())),
                        tag_pts_all,
                        avoid_w,
                    ]),
                )
                cand_chains = {
                    "A": [("LYS", cand_core["lys"]), ("GLU", cand_core["glu"]), ("GLY", cand_oxy)],
                    "B": cand_tag,
                    "W": [(exit_ccd, {"O": cand_core["waters"]["W1"]})],
                    "X": [(exit_ccd, {"O": cand_core["waters"]["W2"]})],
                    "Y": [(exit_ccd, {"O": cand_core["waters"]["W3"]})],
                }
                v = validate_motif_geometry(cand_chains, None if ts1_fallback else (("A", 1, "NZ"), ("B", 6, "CG")), track, ts1_fallback)
                if not v["bb_violations"] and not v["chirality_violations"] and not v["clashes_lt_2p4A"] and float(v["min_WXY_other_A"]) >= 3.00:
                    c_pts = np.vstack([
                        np.array(list(cand_core["lys"].values())),
                        np.array(list(cand_core["glu"].values())),
                        np.array(list(cand_oxy.values())),
                        avoid_w,
                    ])
                    non_anc_tag = np.array([xyz for k_r, (_, r) in enumerate(cand_tag) if k_r != 5 for xyz in r.values()], dtype=np.float64)
                    clr = float(np.linalg.norm(non_anc_tag[:, None, :] - c_pts[None, :, :], axis=-1).min())
                    if clr > best_t3_clr:
                        best_t3_clr = clr
                        best_t3_pack = (cand_core, cand_oxy, cand_tag)
        assert best_t3_pack is not None, "No clash-free Track-3 orientation found"
        core, oxy_nh, tag_res = best_t3_pack
        catcher_res = [
            ("LYS", core["lys"]),
            ("GLU", core["glu"]),
            ("GLY", oxy_nh),
        ]
        bond = None if ts1_fallback else (("A", 1, "NZ"), ("B", 6, "CG"))
        extra_metrics = {
            "d_tag_NC_A": round(float(np.linalg.norm(tag_res[0][1]["N"] - tag_res[-1][1]["C"])), 3),
            "d_glu_oe1_lys_nz_A": round(float(np.linalg.norm(core["glu"]["OE1"] - core["lys"]["NZ"])), 3),
            "d_glu_oe2_xleave_A": round(float(np.linalg.norm(core["glu"]["OE2"] - core["x_leave"])), 3),
            "d_oxyN_od1_A": round(float(np.linalg.norm(oxy_nh["N"] - core["od1"])), 3),
        }
    else:
        raise ValueError(f"Unknown track: {track}")

    chains = {
        "A": catcher_res,
        "B": tag_res,
        "W": [(exit_ccd, {"O": core["waters"]["W1"]})],
        "X": [(exit_ccd, {"O": core["waters"]["W2"]})],
        "Y": [(exit_ccd, {"O": core["waters"]["W3"]})],
    }

    val = validate_motif_geometry(chains, bond, track, ts1_fallback)
    if val["bb_violations"] or val["chirality_violations"] or val["clashes_lt_2p4A"]:
        raise RuntimeError(
            f"Motif validation failed for {track} (ts1={ts1_fallback}): "
            f"bb={val['bb_violations'][:3]}, chir={val['chirality_violations'][:3]}, "
            f"clashes={val['clashes_lt_2p4A'][:5]}"
        )
    if float(val["min_WXY_other_A"]) < 3.00:
        raise RuntimeError(f"Water/NH3 dummy too close to protein for {track}: {val['min_WXY_other_A']} A")

    suffix = "_ts1" if ts1_fallback else "_ti_sp3"
    pdb_path = out_dir / f"{track}{suffix}.pdb"
    cif_path = out_dir / f"{track}{suffix}.cif"
    write_pdb_and_cif(chains, bond, pdb_path, cif_path, exit_resname=exit_ccd)
    if not ts1_fallback:
        rfd4_pdb = out_dir / f"{track}_ti_sp3_rfd4.pdb"
        rfd4_cif = out_dir / f"{track}_ti_sp3_rfd4.cif"
        write_pdb_and_cif(chains, None, rfd4_pdb, rfd4_cif, exit_resname=exit_ccd)

    nz_coord = core["lys"]["NZ"]
    cg_coord = core["asx"]["CG"]
    d_nz_cg = float(np.linalg.norm(nz_coord - cg_coord))
    dihed_trans = compute_dihedral_deg(core["asx"]["CB"], cg_coord, nz_coord, core["lys"]["CE"])

    meta = {
        "track": track,
        "ts1_fallback": ts1_fallback,
        "exit_ccd": exit_ccd,
        "pdb_path": str(pdb_path),
        "cif_path": str(cif_path),
        "d_NZ_CG_A": round(d_nz_cg, 4),
        "trans_dihedral_deg": round(dihed_trans, 2),
        "catcher_motif_len": len(catcher_res),
        "tag_len": len(tag_res),
        "tag_seq": "".join(THREE_TO_ONE[r[0]] for r in tag_res),
        "tag_hygiene_pass": bool(hyg["tag_hygiene_pass"]),
        "covalent_bond": bond,
        **extra_metrics,
        **val,
    }
    return meta


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "data" / "ti_motifs_v21",
        help="Output directory for TI motif PDB/mmCIF files.",
    )
    parser.add_argument(
        "--ts1-fallback",
        action="store_true",
        help="Also generate non-covalent sp3-TS1 + dummy motifs (d_NZ_CG=2.85 A).",
    )
    parser.add_argument(
        "--exit-ccd",
        default="NH3",
        choices=["HOH", "NH3"],
        help="Residue/CCD name for exit-cavity dummy atoms (NH3 default avoids BoltzGen/RFD4 water stripping).",
    )
    args = parser.parse_args()

    tracks = [
        "track1a_beta_ppii",
        "track1b_beta_hairpin",
        "track2_radial_ncap",
        "track3_open_saddle",
    ]
    manifest: List[Dict[str, object]] = []
    for t in tracks:
        manifest.append(build_track_motif(t, args.out_dir, ts1_fallback=False, exit_ccd=args.exit_ccd))
        if args.ts1_fallback:
            manifest.append(build_track_motif(t, args.out_dir, ts1_fallback=True, exit_ccd=args.exit_ccd))

    manifest_path = args.out_dir / "ti_motifs_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Wrote {len(manifest)} TI motif specs -> {manifest_path}")
    for m in manifest:
        print(
            f"  {m['track']} ({'TS1' if m['ts1_fallback'] else 'sp3-TI'}): "
            f"d_NZ_CG={m['d_NZ_CG_A']} A, trans={m['trans_dihedral_deg']} deg, "
            f"tag={m['tag_seq']} (hygiene={m['tag_hygiene_pass']}) "
            f"clashes={len(m['clashes_lt_2p4A'])}"
        )


if __name__ == "__main__":
    main()
