#!/usr/bin/env python3
"""Shared CV definitions, Table D.2 residue maps, OpenMM 8.6.1 CustomCVForce builders,
solvation/minimization setup, and fast CHARMM DCD reader for Option 1 Stage (i)/(ii).
"""

from __future__ import annotations

import math
import os
import struct
import sys
from pathlib import Path
from typing import Any, Iterator

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer

# Exact Table D.2 + Section C.3 1-based residue maps for all 6 systems + variants
SYSTEM_SPECS: dict[str, dict[str, Any]] = {
    "bb08_s1_mpnn3": {
        "L_c": 106,
        "W1": list(range(51, 58)),
        "W2": list(range(82, 88)),
        "H1": list(range(49, 60)),
        "H2": list(range(80, 90)),
        "core_CA": list(range(2, 49)) + list(range(60, 75)) + list(range(89, 106)),
        "cleft_floor": [52, 54, 56, 58, 66, 70, 83, 85, 87, 92, 95],
        "b3": list(range(76, 81)),
        "b4": list(range(81, 87)),
        "a3": list(range(60, 75)),
        "b4_axis": (82, 87),
        "d_holo_A": 13.71,
        "d_closed_A": 5.36,
        "d_open_thresh_A": 12.21,  # d_holo - 1.5 A
        "d_max_corr_nm": 2.0,
        "has_b3b4": True,
    },
    "bb08_s1_res3": {
        "L_c": 106,
        "W1": list(range(51, 58)),
        "W2": list(range(82, 88)),
        "H1": list(range(49, 60)),
        "H2": list(range(80, 90)),
        "core_CA": list(range(2, 49)) + list(range(60, 75)) + list(range(89, 106)),
        "cleft_floor": [52, 54, 56, 58, 66, 70, 83, 85, 87, 92, 95],
        "b3": list(range(76, 81)),
        "b4": list(range(81, 87)),
        "a3": list(range(60, 75)),
        "b4_axis": (82, 87),
        "d_holo_A": 13.76,
        "d_closed_A": 5.59,
        "d_open_thresh_A": 12.26,
        "d_max_corr_nm": 2.0,
        "has_b3b4": True,
    },
    "bb04_v04": {
        "L_c": 102,
        "W1": list(range(43, 47)),
        "W2": list(range(78, 82)),
        "H1": list(range(41, 49)),
        "H2": list(range(76, 84)),
        "core_CA": list(range(3, 41)) + list(range(49, 76)) + list(range(85, 101)),
        "cleft_floor": [20, 44, 46, 69, 71, 79, 81],
        "d_holo_A": 14.26,
        "d_closed_A": 17.07,
        "d_open_thresh_A": 12.76,
        "d_max_corr_nm": 2.0,
        "has_b3b4": False,
    },
    "v43_bb03": {
        "L_c": 102,
        "W1": list(range(3, 8)),
        "W2": list(range(95, 102)),
        "H1": list(range(1, 10)),
        "H2": list(range(93, 103)),
        "core_CA": list(range(12, 92)),
        "cleft_floor": [5, 7, 15, 25, 35, 96, 98, 100],
        "d_holo_A": 14.64,
        "d_closed_A": 6.03,
        "d_open_thresh_A": 13.14,
        "d_max_corr_nm": 2.0,
        "has_b3b4": False,
    },
    "spy003": {
        "L_c": 116,
        "W1": list(range(4, 10)),
        "W2": list(range(31, 38)),
        "H1": list(range(3, 11)),
        "H2": list(range(29, 39)),
        "core_CA": list(range(23, 110)),
        "cleft_floor": [32, 34, 36, 45, 78, 80, 106],
        "d_holo_A": 26.68,
        "d_closed_A": 6.17,
        "d_open_thresh_A": 13.50,  # Section D.4: Spy003 d_wall >= 13.5 A
        "d_max_corr_nm": 2.6,
        "has_b3b4": False,
    },
    "dog": {
        "L_c": 107,
        "W1": list(range(10, 17)),
        "W2": list(range(78, 85)),
        "H1": list(range(8, 18)),
        "H2": list(range(76, 87)),
        "core_CA": list(range(7, 76)) + list(range(87, 103)),
        "cleft_floor": [12, 14, 24, 36, 68, 80, 82],
        "d_holo_A": 12.74,
        "d_closed_A": 12.06,
        "d_open_thresh_A": 11.24,  # 12.74 - 1.5 A
        "d_max_corr_nm": 2.2,
        "has_b3b4": False,
    },
}
# Aliases & promoted anti-zip variants
SYSTEM_SPECS["bb08_s1_antizip"] = dict(SYSTEM_SPECS["bb08_s1_res3"])
SYSTEM_SPECS["bb04_pretriad"] = dict(SYSTEM_SPECS["bb04_v04"])
SYSTEM_SPECS["bb08_s1_az01"] = {
    **{k: (list(v) if isinstance(v, list) else v) for k, v in SYSTEM_SPECS["bb08_s1_res3"].items()},
    "d_holo_A": 13.72,
    "d_closed_A": 4.87,
    "d_open_thresh_A": 12.22,
}
SYSTEM_SPECS["bb08_s1_az18"] = {
    **{k: (list(v) if isinstance(v, list) else v) for k, v in SYSTEM_SPECS["bb08_s1_res3"].items()},
    "d_holo_A": 13.70,
    "d_closed_A": 5.59,
    "d_open_thresh_A": 12.20,
}
SYSTEM_SPECS["bb08_s1_az21"] = {
    **{k: (list(v) if isinstance(v, list) else v) for k, v in SYSTEM_SPECS["bb08_s1_res3"].items()},
    "d_holo_A": 13.60,
    "d_closed_A": 4.84,
    "d_open_thresh_A": 10.50,
}
SYSTEM_SPECS["bb08_s1_az31"] = {
    **{k: (list(v) if isinstance(v, list) else v) for k, v in SYSTEM_SPECS["bb08_s1_res3"].items()},
    "d_holo_A": 13.68,
    "d_closed_A": 5.59,
    "d_open_thresh_A": 10.50,
}

RT_KCAL_310K = 0.00198720425864083 * 310.0  # ~0.616033 kcal/mol
KJ_PER_KCAL = 4.184
R0_HB_NM = 0.33
R0_HB_A = 3.30


def load_structure(path: str | Path) -> tuple[app.Topology, unit.Quantity]:
    """Load a .cif or .pdb structure into OpenMM Topology and Quantity positions."""
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Structure not found: {p}")
    if p.suffix.lower() in (".cif", ".mmcif"):
        obj = app.PDBxFile(str(p))
    else:
        obj = app.PDBFile(str(p))
    return obj.topology, obj.positions


def _chain_a_residues_by_id(topology: app.Topology) -> dict[int, app.Residue]:
    res_map: dict[int, app.Residue] = {}
    for res in topology.residues():
        if res.chain.id == "A" and res.name not in ("HOH", "NA", "CL"):
            res_map[int(res.id)] = res
    if not res_map:
        # Fallback: first non-solvent chain
        for chain in topology.chains():
            cand = {
                int(r.id): r
                for r in chain.residues()
                if r.name not in ("HOH", "NA", "CL")
            }
            if cand:
                return cand
    return res_map


def _pick_atoms(
    res_map: dict[int, app.Residue],
    res_ids: list[int],
    atom_names: tuple[str, ...],
    label: str,
) -> list[int]:
    indices: list[int] = []
    for rid in res_ids:
        if rid not in res_map:
            raise KeyError(f"Missing residue {rid} in Chain A for {label}")
        by_name = {a.name: a.index for a in res_map[rid].atoms()}
        for aname in atom_names:
            if aname not in by_name:
                # Handle OXT terminal oxygen alias for C-terminal residue O if needed
                if aname == "O" and "OXT" in by_name:
                    indices.append(by_name["OXT"])
                else:
                    raise KeyError(f"Missing atom {aname} in residue {rid} ({res_map[rid].name}) for {label}")
            else:
                indices.append(by_name[aname])
    return indices


def resolve_cv_indices(topology: app.Topology, sys_key: str) -> dict[str, Any]:
    """Resolve exact 0-based atom indices for all Table D.2 CVs and §C.3 observables."""
    spec = SYSTEM_SPECS[sys_key]
    res_map = _chain_a_residues_by_id(topology)
    n_chain_a = len(res_map)
    if n_chain_a != spec["L_c"]:
        raise ValueError(f"{sys_key}: expected L_c={spec['L_c']} in chain A, got {n_chain_a}")

    w1_ca = _pick_atoms(res_map, spec["W1"], ("CA",), "W1_CA")
    w2_ca = _pick_atoms(res_map, spec["W2"], ("CA",), "W2_CA")
    h1_n = _pick_atoms(res_map, spec["H1"], ("N",), "H1_N")
    h1_o = _pick_atoms(res_map, spec["H1"], ("O",), "H1_O")
    h2_n = _pick_atoms(res_map, spec["H2"], ("N",), "H2_N")
    h2_o = _pick_atoms(res_map, spec["H2"], ("O",), "H2_O")
    core_ca = _pick_atoms(res_map, spec["core_CA"], ("CA",), "core_CA")

    cleft_set = set(spec["cleft_floor"])
    cleft_floor_heavy = [
        a.index
        for rid in sorted(cleft_set)
        for a in res_map[rid].atoms()
        if a.element is not None and a.element.symbol != "H"
    ]
    catcher_heavy = [
        a.index
        for r in res_map.values()
        for a in r.atoms()
        if a.element is not None and a.element.symbol != "H"
    ]
    water_o = [
        a.index
        for r in topology.residues()
        if r.name == "HOH"
        for a in r.atoms()
        if a.name == "O"
    ]

    out: dict[str, Any] = {
        "w1_ca": np.array(w1_ca, dtype=int),
        "w2_ca": np.array(w2_ca, dtype=int),
        "h1_n": np.array(h1_n, dtype=int),
        "h1_o": np.array(h1_o, dtype=int),
        "h2_n": np.array(h2_n, dtype=int),
        "h2_o": np.array(h2_o, dtype=int),
        "core_ca": np.array(core_ca, dtype=int),
        "cleft_floor_heavy": np.array(cleft_floor_heavy, dtype=int),
        "catcher_heavy": np.array(catcher_heavy, dtype=int),
        "water_o": np.array(water_o, dtype=int),
        "has_b3b4": bool(spec["has_b3b4"]),
    }

    if spec["has_b3b4"]:
        out["b3_n"] = np.array(_pick_atoms(res_map, spec["b3"], ("N",), "b3_N"), dtype=int)
        out["b3_o"] = np.array(_pick_atoms(res_map, spec["b3"], ("O",), "b3_O"), dtype=int)
        out["b4_n"] = np.array(_pick_atoms(res_map, spec["b4"], ("N",), "b4_N"), dtype=int)
        out["b4_o"] = np.array(_pick_atoms(res_map, spec["b4"], ("O",), "b4_O"), dtype=int)
        out["b3_heavy"] = np.array(
            [
                a.index
                for rid in spec["b3"]
                for a in res_map[rid].atoms()
                if a.element is not None and a.element.symbol != "H"
            ],
            dtype=int,
        )
        out["a3_heavy"] = np.array(
            [
                a.index
                for rid in spec["a3"]
                for a in res_map[rid].atoms()
                if a.element is not None and a.element.symbol != "H"
            ],
            dtype=int,
        )
        r_start, r_end = spec["b4_axis"]
        out["b4_axis_ca"] = np.array(
            _pick_atoms(res_map, [r_start, r_end], ("CA",), "b4_axis_CA"), dtype=int
        )
    return out


def extract_holo_reference(holo_path: str | Path, sys_key: str) -> dict[str, Any]:
    """Load holo reference core CA coordinates (nm & A), Tag backbone coords (A), and b4 axis."""
    top, pos = load_structure(holo_path)
    pos_A = np.array(pos.value_in_unit(unit.angstrom), dtype=float)
    pos_nm = np.array(pos.value_in_unit(unit.nanometer), dtype=float)
    spec = SYSTEM_SPECS[sys_key]
    res_map = _chain_a_residues_by_id(top)
    core_ca_holo = _pick_atoms(res_map, spec["core_CA"], ("CA",), "holo_core_CA")

    tag_bb_idx = [
        a.index
        for r in top.residues()
        if r.chain.id == "B" and r.name not in ("HOH", "NA", "CL")
        for a in r.atoms()
        if a.name in ("N", "CA", "C", "O")
    ]
    ref: dict[str, Any] = {
        "core_ca_A": pos_A[core_ca_holo],
        "core_ca_nm": pos_nm[core_ca_holo],
        "tag_bb_A": pos_A[tag_bb_idx] if tag_bb_idx else np.zeros((0, 3), dtype=float),
    }
    if spec["has_b3b4"]:
        r_start, r_end = spec["b4_axis"]
        b4_idx = _pick_atoms(res_map, [r_start, r_end], ("CA",), "holo_b4_axis")
        v = pos_A[b4_idx[1]] - pos_A[b4_idx[0]]
        ref["b4_axis_vec"] = v / np.linalg.norm(v)
    return ref


def kabsch_align(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return (R, t_P, t_Q, rmsd) aligning P onto Q: P_aligned = (P - t_P) @ R.T + t_Q."""
    t_P = P.mean(axis=0)
    t_Q = Q.mean(axis=0)
    Pc = P - t_P
    Qc = Q - t_Q
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = 1.0 if np.linalg.det(Vt.T @ U.T) >= 0.0 else -1.0
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    P_al = Pc @ R.T
    rmsd = float(np.sqrt(np.mean(np.sum((P_al - Qc) ** 2, axis=1))))
    return R, t_P, t_Q, rmsd


def compute_frame_cvs(
    pos_A: np.ndarray,
    idx: dict[str, Any],
    holo_ref: dict[str, Any],
    box_lengths_A: np.ndarray | None = None,
) -> dict[str, float]:
    """Compute exact Stage (i)/(ii) observables for a single frame in Angstrom."""
    c1 = pos_A[idx["w1_ca"]].mean(axis=0)
    c2 = pos_A[idx["w2_ca"]].mean(axis=0)
    d_wall_A = float(np.linalg.norm(c1 - c2))

    # Smooth cross-cleft H-bond switching sum + discrete N-O <= 3.5 A count
    h1_n = pos_A[idx["h1_n"]]
    h1_o = pos_A[idx["h1_o"]]
    h2_n = pos_A[idx["h2_n"]]
    h2_o = pos_A[idx["h2_o"]]
    d_no = np.linalg.norm(h1_n[:, None, :] - h2_o[None, :, :], axis=-1)
    d_on = np.linalg.norm(h1_o[:, None, :] - h2_n[None, :, :], axis=-1)
    n_hb_cross = float(
        np.sum(1.0 / (1.0 + (d_no / R0_HB_A) ** 6))
        + np.sum(1.0 / (1.0 + (d_on / R0_HB_A) ** 6))
    )
    n_no_lt35 = int(np.sum(d_no <= 3.5) + np.sum(d_on <= 3.5))

    # Core RMSD & Kabsch alignment onto holo reference
    cur_core = pos_A[idx["core_ca"]]
    R, t_P, t_Q, core_rmsd_A = kabsch_align(cur_core, holo_ref["core_ca_A"])

    # Rigid Tag backbone clashes (< 2.5 A after core alignment onto holo)
    tag_bb = holo_ref["tag_bb_A"]
    if len(tag_bb) > 0:
        cur_heavy_aligned = (pos_A[idx["catcher_heavy"]] - t_P) @ R.T + t_Q
        d_tag = np.linalg.norm(cur_heavy_aligned[:, None, :] - tag_bb[None, :, :], axis=-1)
        rigid_tag_clashes = int(np.sum(np.min(d_tag, axis=1) < 2.5))
    else:
        rigid_tag_clashes = 0

    # Waters within 4.5 A of cleft floor heavy atoms (orthorhombic or triclinic PBC minimum image if box given)
    def _wrap_pbc(dv: np.ndarray) -> np.ndarray:
        if box_lengths_A is None:
            return dv
        box = np.asarray(box_lengths_A, dtype=float)
        if box.ndim == 1:
            return dv - np.round(dv / box) * box
        inv = np.linalg.inv(box)
        frac = dv @ inv
        frac -= np.round(frac)
        return frac @ box

    water_o = idx["water_o"]
    if len(water_o) > 0 and len(idx["cleft_floor_heavy"]) > 0:
        w_pos = pos_A[water_o]
        f_pos = pos_A[idx["cleft_floor_heavy"]]
        f_center = f_pos.mean(axis=0)
        df_c = _wrap_pbc(f_pos - f_center[None, :])
        r_bound = float(np.sqrt(np.max(np.sum(df_c * df_c, axis=-1)))) + 4.55
        dw_c = _wrap_pbc(w_pos - f_center[None, :])
        near_mask = np.sum(dw_c * dw_c, axis=-1) <= (r_bound * r_bound)
        if np.any(near_mask):
            diff = _wrap_pbc(w_pos[near_mask, None, :] - f_pos[None, :, :])
            d2 = np.sum(diff * diff, axis=-1)
            n_water_cleft = int(np.sum(np.min(d2, axis=1) <= 4.5 * 4.5))
        else:
            n_water_cleft = 0
    else:
        n_water_cleft = 0

    res: dict[str, float] = {
        "d_wall_A": d_wall_A,
        "n_HB_cross": n_hb_cross,
        "n_NO_lt35": float(n_no_lt35),
        "core_rmsd_A": core_rmsd_A,
        "n_water_cleft": float(n_water_cleft),
        "rigid_tag_bb_clashes": float(rigid_tag_clashes),
    }

    if idx["has_b3b4"]:
        d_b_no = np.linalg.norm(pos_A[idx["b3_n"]][:, None, :] - pos_A[idx["b4_o"]][None, :, :], axis=-1)
        d_b_on = np.linalg.norm(pos_A[idx["b3_o"]][:, None, :] - pos_A[idx["b4_n"]][None, :, :], axis=-1)
        res["n_HB_b3b4"] = float(
            np.sum(1.0 / (1.0 + (d_b_no / R0_HB_A) ** 6))
            + np.sum(1.0 / (1.0 + (d_b_on / R0_HB_A) ** 6))
        )
        d_b3_a3 = np.linalg.norm(
            pos_A[idx["b3_heavy"]][:, None, :] - pos_A[idx["a3_heavy"]][None, :, :], axis=-1
        )
        res["n_contacts_b3_a3"] = float(np.sum(d_b3_a3 <= 4.5))
        b4_pts = pos_A[idx["b4_axis_ca"]]
        v_cur = (b4_pts[1] - b4_pts[0]) @ R.T
        v_cur /= max(1e-12, float(np.linalg.norm(v_cur)))
        cos_t = float(np.clip(np.dot(v_cur, holo_ref["b4_axis_vec"]), -1.0, 1.0))
        res["tilt_b4_deg"] = float(math.degrees(math.acos(cos_t)))
    else:
        res["n_HB_b3b4"] = float("nan")
        res["n_contacts_b3_a3"] = float("nan")
        res["tilt_b4_deg"] = float("nan")

    return res


def _make_d_wall_force(idx: dict[str, Any]) -> openmm.CustomCentroidBondForce:
    f = openmm.CustomCentroidBondForce(2, "distance(g1, g2)")
    f.setUsesPeriodicBoundaryConditions(False)
    f.addGroup([int(i) for i in idx["w1_ca"]])
    f.addGroup([int(i) for i in idx["w2_ca"]])
    f.addBond([0, 1])
    return f


def _make_n_hb_force(idx: dict[str, Any]) -> openmm.CustomBondForce:
    f = openmm.CustomBondForce(f"1.0 / (1.0 + (r / {R0_HB_NM})^6)")
    f.setUsesPeriodicBoundaryConditions(False)
    for n_i in idx["h1_n"]:
        for o_j in idx["h2_o"]:
            f.addBond(int(n_i), int(o_j))
    for o_i in idx["h1_o"]:
        for n_j in idx["h2_n"]:
            f.addBond(int(o_i), int(n_j))
    return f


def build_cv_forces(
    system: openmm.System,
    topology: app.Topology,
    sys_key: str,
    holo_ref: dict[str, Any],
    d0_nm: float,
    n0_val: float,
    k_d: float = 1500.0,
    k_n: float = 25.0,
    r_cut_nm: float = 0.30,
    k_core: float = 5000.0,
    k_corr: float = 2000.0,
    d_max_corr_nm: float | None = None,
) -> dict[str, openmm.CustomCVForce]:
    """Attach native OpenMM 8.6.1 CustomCVForce umbrella, core_RMSD, and corridor walls.

    Force groups:
      1: cv_umbrella (d_wall, n_HB)
      2: cv_core_rmsd (core_rmsd flat-bottom wall)
      3: cv_corridor (d_wall upper flat-bottom wall)
    """
    idx = resolve_cv_indices(topology, sys_key)
    spec = SYSTEM_SPECS[sys_key]
    d_max_val = float(d_max_corr_nm if d_max_corr_nm is not None else spec["d_max_corr_nm"])

    # 1. 2D Harmonic Umbrella Force
    cv_umb = openmm.CustomCVForce("0.5 * k_d * (d_wall - d0)^2 + 0.5 * k_n * (n_HB - n0)^2")
    cv_umb.addGlobalParameter("k_d", float(k_d))
    cv_umb.addGlobalParameter("d0", float(d0_nm))
    cv_umb.addGlobalParameter("k_n", float(k_n))
    cv_umb.addGlobalParameter("n0", float(n0_val))
    cv_umb.addCollectiveVariable("d_wall", _make_d_wall_force(idx))
    cv_umb.addCollectiveVariable("n_HB", _make_n_hb_force(idx))
    cv_umb.setForceGroup(1)
    system.addForce(cv_umb)

    # 2. Autonomous Core-RMSD Flat-Bottom Restraint
    n_atoms = topology.getNumAtoms()
    ref_full_nm = np.zeros((n_atoms, 3), dtype=float)
    core_ca_list = [int(i) for i in idx["core_ca"]]
    ref_full_nm[core_ca_list] = holo_ref["core_ca_nm"]
    rmsd_force = openmm.RMSDForce(ref_full_nm, core_ca_list)
    cv_core = openmm.CustomCVForce("0.5 * k_core * max(0.0, core_rmsd - r_cut)^2")
    cv_core.addGlobalParameter("k_core", float(k_core))
    cv_core.addGlobalParameter("r_cut", float(r_cut_nm))
    cv_core.addCollectiveVariable("core_rmsd", rmsd_force)
    cv_core.setForceGroup(2)
    system.addForce(cv_core)

    # 3. Lateral Corridor Upper Flat-Bottom Wall
    cv_corr = openmm.CustomCVForce("0.5 * k_corr * max(0.0, d_wall - d_max)^2")
    cv_corr.addGlobalParameter("k_corr", float(k_corr))
    cv_corr.addGlobalParameter("d_max", d_max_val)
    cv_corr.addCollectiveVariable("d_wall", _make_d_wall_force(idx))
    cv_corr.setForceGroup(3)
    system.addForce(cv_corr)

    return {"umbrella": cv_umb, "core": cv_core, "corridor": cv_corr}


def build_combined_cv_force(
    system: openmm.System,
    topology: app.Topology,
    sys_key: str,
    holo_ref: dict[str, Any],
    d0_nm: float,
    n0_val: float,
    k_d: float = 1200.0,
    k_n: float = 7.0,
    r_cut_nm: float = 0.30,
    k_core: float = 5000.0,
    k_corr: float = 2000.0,
    d_max_corr_nm: float | None = None,
) -> openmm.CustomCVForce:
    """Single-context CustomCVForce combining umbrella, core_RMSD, and corridor walls for fast GPU REUS."""
    idx = resolve_cv_indices(topology, sys_key)
    spec = SYSTEM_SPECS[sys_key]
    d_max_val = float(d_max_corr_nm if d_max_corr_nm is not None else spec["d_max_corr_nm"])

    n_atoms = topology.getNumAtoms()
    ref_full_nm = np.zeros((n_atoms, 3), dtype=float)
    core_ca_list = [int(i) for i in idx["core_ca"]]
    ref_full_nm[core_ca_list] = holo_ref["core_ca_nm"]
    rmsd_force = openmm.RMSDForce(ref_full_nm, core_ca_list)

    cv = openmm.CustomCVForce(
        "0.5 * k_d * (d_wall - d0)^2 + 0.5 * k_n * (n_HB - n0)^2 "
        "+ 0.5 * k_core * max(0.0, core_rmsd - r_cut)^2 "
        "+ 0.5 * k_corr * max(0.0, d_wall - d_max)^2"
    )
    cv.addGlobalParameter("k_d", float(k_d))
    cv.addGlobalParameter("d0", float(d0_nm))
    cv.addGlobalParameter("k_n", float(k_n))
    cv.addGlobalParameter("n0", float(n0_val))
    cv.addGlobalParameter("k_core", float(k_core))
    cv.addGlobalParameter("r_cut", float(r_cut_nm))
    cv.addGlobalParameter("k_corr", float(k_corr))
    cv.addGlobalParameter("d_max", d_max_val)
    cv.addCollectiveVariable("d_wall", _make_d_wall_force(idx))
    cv.addCollectiveVariable("n_HB", _make_n_hb_force(idx))
    cv.addCollectiveVariable("core_rmsd", rmsd_force)
    cv.setForceGroup(1)
    system.addForce(cv)
    return cv


def _parse_protonate_res_spec(
    topology: app.Topology,
    protonate_res: dict[int, str] | dict[str, str] | None,
) -> tuple[list[str | None], list[str]]:
    """Build OpenMM Modeller.addHydrogens variants list and human-readable log for Chain A overrides."""
    variants: list[str | None] = [None] * topology.getNumResidues()
    if not protonate_res:
        return variants, []

    res_by_id = _chain_a_residues_by_id(topology)
    applied: list[str] = []
    for raw_k, var_name in protonate_res.items():
        var_clean = str(var_name).strip().upper()
        key_str = str(raw_k).strip().upper()
        expected_aa1: str | None = None
        if ":" in key_str:
            parts = key_str.split(":")
            key_str = parts[-1]
        if key_str and key_str[0].isalpha():
            expected_aa1 = key_str[0]
            res_id = int(key_str[1:])
        else:
            res_id = int(key_str)
        if res_id not in res_by_id:
            raise KeyError(f"Protonation target residue {raw_k} (res_id={res_id}) not found in Chain A")
        res = res_by_id[res_id]
        if expected_aa1 is not None:
            aa_map = {"E": "GLU", "D": "ASP", "K": "LYS", "H": "HIS", "C": "CYS"}
            exp_res3 = aa_map.get(expected_aa1)
            if exp_res3 and res.name != exp_res3:
                raise ValueError(f"Residue A:{res_id} is {res.name}, expected {exp_res3} from '{raw_k}'")
        variants[res.index] = var_clean
        applied.append(f"A:{res.name}{res_id}->{var_clean}")
    return variants, applied


def prepare_solvated_apo_system(
    struct_path: str | Path,
    out_clean_pdb: Path,
    out_solv_pdb: Path,
    hmr_mass_amu: float | None = None,
    padding_nm: float = 1.0,
    ionic_strength_M: float = 0.15,
    dt_fs: float | None = None,
    ph: float = 7.4,
    protonate_res: dict[int, str] | dict[str, str] | None = None,
    meta_out: dict[str, Any] | None = None,
    box_shape: str = "cube",
    ho_sigma_nm: float = 0.1400,
) -> tuple[app.Topology, unit.Quantity, openmm.System, str]:
    """Prepare Chain-A apo structure with amber19 ff19SB + 4-site OPC + 150 mM NaCl and optional pH/residue protonation."""
    top_in, pos_in = load_structure(struct_path)
    mod_pre = app.Modeller(top_in, pos_in)
    non_a = [c for c in mod_pre.topology.chains() if c.id != "A"]
    if non_a:
        mod_pre.delete(non_a)
    h_atoms = [a for a in mod_pre.topology.atoms() if a.element is not None and a.element.symbol == "H"]
    if h_atoms:
        mod_pre.delete(h_atoms)

    out_clean_pdb.parent.mkdir(parents=True, exist_ok=True)
    with open(out_clean_pdb, "w") as pf:
        app.PDBFile.writeFile(mod_pre.topology, mod_pre.positions, pf, keepIds=True)

    fixer = PDBFixer(filename=str(out_clean_pdb))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    with open(out_clean_pdb, "w") as pf:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, pf, keepIds=True)

    ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
    ff_label = "amber19/ff19SB+OPC"
    modeller = app.Modeller(fixer.topology, fixer.positions)
    h2 = [a for a in modeller.topology.atoms() if a.element is not None and a.element.symbol == "H"]
    if h2:
        modeller.delete(h2)
    variants, applied_prot = _parse_protonate_res_spec(modeller.topology, protonate_res)
    modeller.addHydrogens(ff, pH=float(ph), variants=variants)
    sphere_diam_nm: float | None = None
    box_width_nm: float | None = None
    if box_shape == "dodecahedron":
        r2_dir = Path(__file__).resolve().parents[1] / "r2_calibration"
        if str(r2_dir) not in sys.path:
            sys.path.insert(0, str(r2_dir))
        from run_cloud_md_r2 import compute_min_enclosing_sphere_nm
        solute_nm = np.array(modeller.positions.value_in_unit(unit.nanometer), dtype=float)
        sph_center_nm, sphere_diam_nm = compute_min_enclosing_sphere_nm(solute_nm)
        box_width_nm = max(sphere_diam_nm + 2.4, 4.4)
        bv_dodec = modeller._computeBoxVectors(box_width_nm, "dodecahedron")
        cell_center_nm = np.array([0.5 * box_width_nm, 0.5 * box_width_nm, 0.25 * math.sqrt(2.0) * box_width_nm])
        shifted_nm = solute_nm - sph_center_nm[None, :] + cell_center_nm[None, :]
        modeller.positions = [openmm.Vec3(float(r[0]), float(r[1]), float(r[2])) for r in shifted_nm] * unit.nanometer
        modeller.addSolvent(
            ff,
            model="tip4pew",
            boxVectors=bv_dodec,
            ionicStrength=ionic_strength_M * unit.molar,
            positiveIon="Na+",
            negativeIon="Cl-",
        )
    else:
        modeller.addSolvent(
            ff,
            model="tip4pew",
            padding=padding_nm * unit.nanometer,
            ionicStrength=ionic_strength_M * unit.molar,
            positiveIon="Na+",
            negativeIon="Cl-",
        )
    with open(out_solv_pdb, "w") as pf:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, pf, keepIds=True)

    if hmr_mass_amu is None and dt_fs is not None and dt_fs >= 3.0:
        hmr_mass_amu = 3.0
    hmr_q = (hmr_mass_amu * unit.amu) if hmr_mass_amu is not None else None
    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        hydrogenMass=hmr_q,
    )
    # Guard zero-LJ protein hydroxyl/carboxyl H (ASH.HD2, GLH.HE2, etc.) vs OPC M-site
    ho_sig_val = float(ho_sigma_nm)
    ho_eps_val = 0.0600 if ho_sig_val <= 0.05 else 0.0800
    nb_f = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    net_prot_q = 0.0
    tot_sys_q = 0.0
    for at in modeller.topology.atoms():
        q_p, s_p, e_p = nb_f.getParticleParameters(at.index)
        q_val = float(q_p.value_in_unit(unit.elementary_charge))
        tot_sys_q += q_val
        if at.residue.name not in ("HOH", "NA", "CL"):
            net_prot_q += q_val
            if at.element is not None and at.element.symbol == "H":
                if e_p.value_in_unit(unit.kilojoules_per_mole) == 0.0:
                    nb_f.setParticleParameters(at.index, q_p, ho_sig_val, ho_eps_val)

    if meta_out is not None:
        res_by_id = _chain_a_residues_by_id(modeller.topology)
        prot_atom_checks = {}
        for item in applied_prot:
            rid_str = item.split("->")[0].split(":")[1]
            rid = int("".join(ch for ch in rid_str if ch.isdigit()))
            r_obj = res_by_id[rid]
            atom_names = sorted(a.name for a in r_obj.atoms())
            prot_atom_checks[str(rid)] = {
                "resname": r_obj.name,
                "has_HE2": "HE2" in atom_names,
                "has_HD2": "HD2" in atom_names,
                "atoms": atom_names,
            }
        n_na = sum(1 for r in modeller.topology.residues() if r.name == "NA")
        n_cl = sum(1 for r in modeller.topology.residues() if r.name == "CL")
        n_wat = sum(1 for r in modeller.topology.residues() if r.name == "HOH")
        meta_out.update({
            "ph": float(ph),
            "ho_sigma_nm": ho_sig_val,
            "ho_eps_kj": ho_eps_val,
            "protonated_residues": applied_prot,
            "protonation_atom_checks": prot_atom_checks,
            "net_protein_charge_e": round(net_prot_q, 6),
            "total_system_charge_e": round(tot_sys_q, 6),
            "n_na": n_na,
            "n_cl": n_cl,
            "n_waters": n_wat,
            "n_atoms": modeller.topology.getNumAtoms(),
        })

    return modeller.topology, modeller.positions, system, ff_label


def add_backbone_restraint(topology: app.Topology, pos0_nm: np.ndarray, k_init: float = 0.0) -> openmm.CustomExternalForce:
    """Create periodic-safe positional restraint on protein heavy backbone atoms (N, CA, C, O) using k_bb."""
    restraint = openmm.CustomExternalForce("0.5 * k_bb * periodicdistance(x, y, z, x0, y0, z0)^2")
    restraint.addGlobalParameter("k_bb", k_init)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    for at in topology.atoms():
        if at.residue.name not in ("HOH", "NA", "CL") and at.name in ("N", "CA", "C", "O"):
            p = pos0_nm[at.index]
            restraint.addParticle(at.index, [float(p[0]), float(p[1]), float(p[2])])
    return restraint


def minimize_and_equilibrate(
    sim: app.Simulation,
    topology: app.Topology,
    positions: unit.Quantity,
    bb_restraint: openmm.CustomExternalForce,
    barostat: openmm.MonteCarloBarostat,
    integrator: openmm.LangevinMiddleIntegrator,
    target_temp_K: float,
    eq_step_fs: float,
    nvt_ps: float = 100.0,
    npt_eq_ps: float = 400.0,
    nvt_steps_override: int | None = None,
    npt_steps_override: int | None = None,
    dry_test: bool = False,
) -> float:
    """2-stage minimization (with sidechain jitter retry), NVT ramp, and NPT backbone release."""
    sim.context.setPositions(positions)
    sim.context.applyConstraints(1e-6)
    sim.context.computeVirtualSites()
    if dry_test:
        sim.minimizeEnergy(tolerance=50.0 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=150)
    else:
        sim.minimizeEnergy(tolerance=100.0 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=500)
        sim.minimizeEnergy(tolerance=10.0 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=2000)
    sim.context.applyConstraints(1e-6)
    sim.context.computeVirtualSites()
    st_min = sim.context.getState(getEnergy=True, getPositions=True)
    e_min = st_min.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

    if not (math.isfinite(e_min) and e_min < 0.0):
        rng = np.random.default_rng(42)
        pos_retry = np.array(positions.value_in_unit(unit.angstrom))
        for at in topology.atoms():
            if at.residue.name not in ("HOH", "NA", "CL") and at.name not in ("N", "CA", "C", "O"):
                pos_retry[at.index] += rng.uniform(-0.1, 0.1, size=3)
        sim.context.setPositions((pos_retry / 10.0) * unit.nanometer)
        sim.context.applyConstraints(1e-6)
        sim.context.computeVirtualSites()
        sim.minimizeEnergy(tolerance=100.0 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=1000)
        sim.minimizeEnergy(tolerance=10.0 * unit.kilojoules_per_mole / unit.nanometer, maxIterations=2000)
        sim.context.applyConstraints(1e-6)
        sim.context.computeVirtualSites()
        st_min = sim.context.getState(getEnergy=True, getPositions=True)
        e_min = st_min.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    assert math.isfinite(e_min) and e_min < 0.0, f"Invalid minimized energy E_min={e_min}"

    pos_min_nm = np.array(st_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    p_i = 0
    for at in topology.atoms():
        if at.residue.name not in ("HOH", "NA", "CL") and at.name in ("N", "CA", "C", "O"):
            pm = pos_min_nm[at.index]
            bb_restraint.setParticleParameters(p_i, at.index, [float(pm[0]), float(pm[1]), float(pm[2])])
            p_i += 1
    bb_restraint.updateParametersInContext(sim.context)
    sim.context.setParameter("k_bb", 5.0 * KJ_PER_KCAL * 100.0)

    nvt_steps = nvt_steps_override if nvt_steps_override is not None else int(round((nvt_ps * 1000.0) / eq_step_fs))
    npt_steps = npt_steps_override if npt_steps_override is not None else int(round((npt_eq_ps * 1000.0) / eq_step_fs))

    if dry_test:
        # Fast isothermal equilibration at target_temp_K for short CPU dry tests
        integrator.setTemperature(target_temp_K * unit.kelvin)
        sim.context.setVelocitiesToTemperature(target_temp_K * unit.kelvin)
        sim.step(max(1, nvt_steps // 2))
        sim.context.setVelocitiesToTemperature(target_temp_K * unit.kelvin)
        sim.step(max(1, nvt_steps - nvt_steps // 2))
        barostat.setFrequency(5)
        sim.context.setParameter("k_bb", 0.0)
        sim.step(max(1, npt_steps))
        barostat.setFrequency(25)
    else:
        sim.context.setVelocitiesToTemperature(100.0 * unit.kelvin)
        n_ramp = 10
        for r_i in range(1, n_ramp + 1):
            t_cur = 100.0 + ((target_temp_K - 100.0) * r_i / n_ramp)
            integrator.setTemperature(t_cur * unit.kelvin)
            sim.step(max(1, nvt_steps // n_ramp))

        barostat.setFrequency(25)
        for k_kcal, frac in [(5.0, 0.25), (1.0, 0.50), (0.0, 0.25)]:
            sim.context.setParameter("k_bb", k_kcal * KJ_PER_KCAL * 100.0)
            sim.step(max(1, int(round(npt_steps * frac))))

    return e_min


def make_platform_and_props(platform_name: str, gpu_index: int = 0, cpu_threads: int = 2) -> tuple[openmm.Platform, dict[str, str]]:
    """Select OpenMM Platform & properties cleanly."""
    pname = platform_name.upper()
    if pname == "CPU":
        return openmm.Platform.getPlatformByName("CPU"), {"Threads": str(cpu_threads)}
    platform = openmm.Platform.getPlatformByName("CUDA")
    cvd = os.environ.get("CUDA_VISIBLE_DEVICES", "")
    dev_idx = "0" if (cvd and "," not in cvd) else str(gpu_index)
    return platform, {"Precision": "mixed", "DeviceIndex": dev_idx}


def iter_dcd_frames(dcd_path: str | Path) -> Iterator[tuple[np.ndarray, np.ndarray | None]]:
    """Fast pure-Python reader for OpenMM little-endian CHARMM DCD files.

    Yields (pos_A [N, 3], box_lengths_A [3] or None) per frame.
    """
    with open(dcd_path, "rb") as f:
        def read_rec() -> bytes:
            b = f.read(4)
            if not b:
                return b""
            (sz,) = struct.unpack("<i", b)
            data = f.read(sz)
            (sz2,) = struct.unpack("<i", f.read(4))
            assert sz == sz2, f"DCD record mismatch: {sz} != {sz2}"
            return data

        hdr = read_rec()
        assert hdr[:4] == b"CORD", f"Not a CORD DCD file: {hdr[:4]!r}"
        icntrl = struct.unpack("<20i", hdr[4:84])
        has_box = bool(icntrl[10])  # QCRYS flag
        _title = read_rec()
        n_atoms = struct.unpack("<i", read_rec())[0]

        while True:
            box_A = None
            if has_box:
                rec = read_rec()
                if not rec:
                    break
                # DCD stores [A, cos(gamma), B, cos(beta), cos(alpha), C] as 6 float64
                vals = struct.unpack("<6d", rec)
                box_A = np.array([vals[0], vals[2], vals[5]], dtype=float)
                xr = read_rec()
            else:
                xr = read_rec()
                if not xr:
                    break
            yr = read_rec()
            zr = read_rec()
            x = np.frombuffer(xr, dtype="<f4")
            y = np.frombuffer(yr, dtype="<f4")
            z = np.frombuffer(zr, dtype="<f4")
            pos_A = np.column_stack([x, y, z]).astype(float, copy=False)
            assert pos_A.shape == (n_atoms, 3)
            yield pos_A, box_A


def compute_min_periodic_image_dist_nm(coords_nm: np.ndarray, box_mat_nm: np.ndarray) -> float:
    """Exact minimum non-self periodic image distance (nm) across 26 neighbor lattice cells."""
    pts = np.asarray(coords_nm, dtype=float)
    bv = np.asarray(box_mat_nm, dtype=float)
    if bv.ndim == 1:
        bv = np.diag(bv)
    min_d2 = float("inf")
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                if i == 0 and j == 0 and k == 0:
                    continue
                shift = i * bv[0] + j * bv[1] + k * bv[2]
                diff = (pts[:, None, :] + shift[None, None, :]) - pts[None, :, :]
                d2 = float(np.min(np.sum(diff * diff, axis=2)))
                if d2 < min_d2:
                    min_d2 = d2
    return float(math.sqrt(min_d2)) if math.isfinite(min_d2) else float("nan")


def get_min_img_gates_nm(box_shape: str) -> tuple[float, float]:
    """Return (t0_gate_nm, end_gate_nm) for periodic image distance check by box_shape."""
    if box_shape == "dodecahedron":
        return 2.0, 1.8
    return 1.5, 1.3


def fast_step(sim: app.Simulation, steps: int) -> None:
    """Advance Simulation by `steps` using direct integrator.step(nextSteps) without 10-step Python loop."""
    if steps <= 0:
        return
    end_step = sim.currentStep + int(steps)
    next_report: list[dict[str, Any] | None] = [None] * len(sim.reporters)
    while sim.currentStep < end_step:
        next_steps = end_step - sim.currentStep
        any_report = False
        for i, reporter in enumerate(sim.reporters):
            report = reporter.describeNextReport(sim)
            if isinstance(report, tuple):
                report_dict: dict[str, Any] = {"steps": report[0]}
                if len(report) > 5:
                    report_dict["periodic"] = report[5]
                includes = ["positions", "velocities", "forces", "energy"]
                report_dict["include"] = [includes[j] for j in range(4) if report[j + 1]]
                report = report_dict
            next_report[i] = report
            r_steps = int(report["steps"])
            if 0 < r_steps <= next_steps:
                next_steps = r_steps
                any_report = True

        sim.integrator.step(int(next_steps))

        if any_report:
            wrapped, unwrapped, either = [], [], []
            for reporter, report in zip(sim.reporters, next_report):
                if report is not None and int(report["steps"]) == next_steps:
                    want_wrap = sim._usesPBC if report.get("periodic") is None else report["periodic"]
                    if "positions" not in report["include"]:
                        either.append((reporter, report))
                    elif want_wrap:
                        wrapped.append((reporter, report))
                    else:
                        unwrapped.append((reporter, report))
            if len(wrapped) > len(unwrapped):
                wrapped += either
            else:
                unwrapped += either
            if wrapped:
                sim._generate_reports(wrapped, True)
            if unwrapped:
                sim._generate_reports(unwrapped, False)
