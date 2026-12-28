#!/usr/bin/env python3
"""
Pillar 3 Fast Solubility & 3D Surface Patch Cross-Validation on work CPU (<= 48 workers).

Evaluates:
  1. CamSol_min7 + Paper-exact 3D CamSol_struct (Sormanni JMB 2015 Eqs 4-9: r_A=8.0 A linear,
     w_E sigmoid at rASA=0.30, 16.0 A charge gatekeeping, +-0.7 hinge S_P, S_surf<-1 patch).
  2. Two-sided q7.4 / pI window, cleft_hyd_SASA_A2, noncleft_hyd_frac (BindCraft-style).
  3. 3D Aggrescan3D-equivalent spatial aggregation propensity (10 A kernel * rASA, partitioned).
  4. SolubleMPNN surface LL & deltaLL_sol_surf (rASA >= 0.20, non-cleft, from mpnn_per_res_scores.json).
  5. PEP-Patch-style APBS (0.15 M NaCl, +-2 kT/e isolevel, >=10 A^2 min patch, 10 A shell volume
     integral) + fast 150 mM Debye-Huckel screened Coulombic patch areas.
  6. Exposed beta-edge unsatisfied backbone H-bond counter (Kabsch-Sander H-bond + strand topology).

Benchmarked across:
  (A) N=22 Unified Real Controls (11 sol vs 3 strict insol + incl_lowyield Sdy + R2->R2B->Dog ladder)
  (B) Internal Stickiness Probe Set: az01/az18/az21/az31 (tag_scr_v2 sticky) vs res3/Spy003/Dog (clean)
      + armA_bb02 diagnostic.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

import Bio.PDB
import freesasa
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

freesasa.setVerbosity(freesasa.nowarnings)

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from xval_metrics_utils import compute_classification_metrics, write_summary_tsv  # noqa: E402

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}
HYD_PATCH_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "TYR", "PRO"}
APOLAR_RES_1 = set("AVILMFYWP")

MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

# CamSol intrinsic residue solubility propensity (Sormanni JMB 2015)
CAMSOL_RES = {
    "R": 1.45, "K": 1.35, "D": 1.30, "E": 1.25, "Q": 0.70, "N": 0.65,
    "S": 0.55, "T": 0.45, "H": 0.40, "P": 0.55, "G": 0.30, "A": -0.15,
    "Y": -0.45, "C": -0.35, "M": -0.60, "W": -0.75, "V": -0.95,
    "L": -1.10, "I": -1.20, "F": -1.25,
}

# Aggrescan3D / Conchillo-Sole a3v residue aggregation propensity scale
A3D_RES = {
    "I": 1.822, "F": 1.754, "V": 1.594, "L": 1.380, "W": 1.037,
    "M": 0.622, "C": 0.604, "Y": 0.115, "A": 0.036, "T": -0.159,
    "S": -0.294, "P": -0.334, "H": -0.475, "G": -0.535, "K": -0.931,
    "Q": -1.231, "R": -1.240, "N": -1.302, "E": -1.412, "D": -1.836,
}

PKA_NEG = {"D": 3.9, "E": 4.1, "C": 8.3, "Y": 10.1}
PKA_POS = {"K": 10.5, "R": 12.5, "H": 6.0}

VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "H": 1.20, "P": 1.80}


def compute_net_charge(seq: str, ph: float) -> float:
    q = 1.0 / (1.0 + 10.0 ** (ph - 8.0)) - 1.0 / (1.0 + 10.0 ** (3.6 - ph))
    for aa in seq:
        if aa in PKA_POS:
            q += 1.0 / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
        elif aa in PKA_NEG:
            q -= 1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    return q


def compute_pi(seq: str) -> float:
    lo, hi = 1.0, 14.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if compute_net_charge(seq, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_camsol_min7(seq: str) -> tuple[float, float, list[float]]:
    s = seq.strip().upper()
    n = len(s)
    raw = [CAMSOL_RES.get(aa, 0.0) for aa in s]
    win7 = []
    for i in range(n):
        lo, hi = max(0, i - 3), min(n, i + 4)
        win7.append(sum(raw[lo:hi]) / (hi - lo))
    return sum(win7) / max(1, n), min(win7) if win7 else 0.0, win7


def _fibonacci_sphere(n_pts: int = 42) -> np.ndarray:
    idx = np.arange(0, n_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_pts)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * idx
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)
    return np.stack([x, y, z], axis=1)


UNIT_SPHERE_42 = _fibonacci_sphere(42)


def _parse_pqr(pqr_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[int]]:
    xyzs, qs, rads, rnums = [], [], [], []
    with pqr_path.open() as fh:
        for line in fh:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            parts = line.split()
            # PDB2PQR output: ATOM serial name resname [chain] resseq x y z charge radius
            try:
                if len(parts) >= 11 and parts[4].isalpha():
                    rnum = int(parts[5])
                    x, y, z = float(parts[6]), float(parts[7]), float(parts[8])
                    q, rad = float(parts[9]), float(parts[10])
                else:
                    rnum = int(parts[4])
                    x, y, z = float(parts[5]), float(parts[6]), float(parts[7])
                    q, rad = float(parts[8]), float(parts[9])
                xyzs.append([x, y, z])
                qs.append(q)
                rads.append(rad)
                rnums.append(rnum)
            except Exception:
                continue
    return (
        np.asarray(xyzs, dtype=np.float64),
        np.asarray(qs, dtype=np.float64),
        np.asarray(rads, dtype=np.float64),
        rnums,
    )


def _parse_dx(dx_path: Path) -> tuple[np.ndarray, np.ndarray, tuple[int, int, int], np.ndarray]:
    counts = None
    origin = None
    deltas = []
    vals = []
    in_data = False
    n_expected = 0
    with dx_path.open() as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            if s.startswith("object 1 class gridpositions counts"):
                p = s.split()
                counts = (int(p[-3]), int(p[-2]), int(p[-1]))
            elif s.startswith("origin"):
                p = s.split()
                origin = np.array([float(p[1]), float(p[2]), float(p[3])], dtype=np.float64)
            elif s.startswith("delta"):
                p = s.split()
                deltas.append([float(p[1]), float(p[2]), float(p[3])])
            elif s.startswith("object 3 class array"):
                in_data = True
                n_expected = int(s.split()[9])
            elif s.startswith("attribute") or s.startswith("object "):
                if in_data:
                    break
            elif in_data:
                for tok in s.split():
                    vals.append(float(tok))
                if len(vals) >= n_expected:
                    break
    arr = np.asarray(vals[:n_expected], dtype=np.float64).reshape(counts)
    dmat = np.asarray(deltas, dtype=np.float64)
    spacing = np.array([dmat[0, 0], dmat[1, 1], dmat[2, 2]], dtype=np.float64)
    return arr, origin, counts, spacing


def _cluster_patch_areas(pts: np.ndarray, areas: np.ndarray, mask: np.ndarray, radius: float = 3.5, min_area: float = 10.0) -> tuple[float, float]:
    idxs = np.where(mask)[0]
    if len(idxs) == 0:
        return 0.0, 0.0
    sub_pts = pts[idxs]
    sub_areas = areas[idxs]
    tree = cKDTree(sub_pts)
    visited = np.zeros(len(idxs), dtype=bool)
    max_a = 0.0
    tot_a = 0.0
    for start in range(len(idxs)):
        if visited[start]:
            continue
        q = deque([start])
        visited[start] = True
        area = 0.0
        while q:
            u = q.popleft()
            area += float(sub_areas[u])
            for v in tree.query_ball_point(sub_pts[u], radius):
                if not visited[v]:
                    visited[v] = True
                    q.append(v)
        if area >= min_area:
            tot_a += area
            if area > max_a:
                max_a = area
    return max_a, tot_a


def _compute_beta_edge_metrics(model_a: Bio.PDB.Chain.Chain, rasa_bb: dict[int, float], cleft_res: set[int]) -> dict[str, float]:
    """
    Kabsch-Sander backbone H-bond beta-sheet topology & exposed beta-edge unsatisfied H-bond counter.
    E = 0.084 * 332 * (1/r_ON + 1/r_CH - 1/r_OH - 1/r_CN) kcal/mol <= -0.5 kcal/mol.
    """
    res_list = [r for r in model_a.get_residues() if r.id[0] == " "]
    n = len(res_list)
    if n < 5:
        return {"n_unprot_beta_edge_hb": 0.0, "max_unbroken_beta_edge_len": 0.0, "n_anionic_beta_edge_res": 0.0}

    rnums = [int(r.id[1]) for r in res_list]
    rnames = [THREE_TO_ONE.get(r.get_resname().strip(), "A") for r in res_list]
    coords = []
    for i, r in enumerate(res_list):
        d = {}
        for an in ("N", "CA", "C", "O"):
            if an in r:
                d[an] = np.asarray(r[an].get_coord(), dtype=np.float64)
        # Reconstruct approximate amide H if missing
        if "N" in d and "CA" in d and i > 0 and "C" in coords[i - 1]:
            v_cn = d["N"] - coords[i - 1]["C"]
            v_can = d["N"] - d["CA"]
            n1 = v_cn / (np.linalg.norm(v_cn) + 1e-9)
            n2 = v_can / (np.linalg.norm(v_can) + 1e-9)
            h_dir = n1 + n2
            h_dir = h_dir / (np.linalg.norm(h_dir) + 1e-9)
            d["H"] = d["N"] + 1.01 * h_dir
        coords.append(d)

    # Backbone H-bond matrix: hb[i, j] = True if i's N-H donates to j's C=O
    hb = np.zeros((n, n), dtype=bool)
    for i in range(1, n):
        if rnames[i] == "P" or "N" not in coords[i] or "H" not in coords[i]:
            continue
        N_i, H_i = coords[i]["N"], coords[i]["H"]
        for j in range(n):
            if abs(i - j) <= 2 or "C" not in coords[j] or "O" not in coords[j]:
                continue
            C_j, O_j = coords[j]["C"], coords[j]["O"]
            r_ON = np.linalg.norm(O_j - N_i)
            if r_ON > 5.2:
                continue
            r_CH = np.linalg.norm(C_j - H_i)
            r_OH = np.linalg.norm(O_j - H_i)
            r_CN = np.linalg.norm(C_j - N_i)
            e = 27.888 * (1.0 / max(0.5, r_ON) + 1.0 / max(0.5, r_CH) - 1.0 / max(0.5, r_OH) - 1.0 / max(0.5, r_CN))
            if e <= -0.5:
                hb[i, j] = True

    # Identify beta-bridges (Kabsch-Sander parallel/antiparallel bridge patterns)
    partner_sets: list[set[int]] = [set() for _ in range(n)]
    for i in range(1, n - 1):
        for j in range(1, n - 1):
            if abs(i - j) <= 2:
                continue
            anti = (hb[i, j] and hb[j, i]) or (hb[i - 1, j + 1] and hb[j - 1, i + 1])
            para = (hb[i - 1, j] and hb[j, i + 1]) or (hb[j - 1, i] and hb[i, j + 1])
            if anti or para:
                partner_sets[i].add(j)
                partner_sets[j].add(i)

    # Group contiguous beta-strand residues and count distinct partner strands
    is_beta = [len(partner_sets[i]) > 0 for i in range(n)]
    # Group partner indices into distinct strands (gap <= 2)
    n_partner_sides = []
    for i in range(n):
        if not is_beta[i]:
            n_partner_sides.append(0)
            continue
        ps = sorted(partner_sets[i])
        sides = 1
        for k in range(1, len(ps)):
            if ps[k] - ps[k - 1] > 4:
                sides += 1
        n_partner_sides.append(sides)

    # Non-cleft beta-edge residues: is_beta, n_partner_sides == 1, outside cleft, bb_rasa >= 0.12
    # Check Richardson negative-design shield (Pro, bulge/non-beta break, nearby loop/helix heavy atoms)
    unprot_hb = 0
    anionic_edge = 0
    cur_run = 0
    max_run = 0
    for i in range(n):
        rn = rnums[i]
        aa = rnames[i]
        if is_beta[i] and n_partner_sides[i] == 1 and rn not in cleft_res and rasa_bb.get(rn, 0.0) >= 0.12:
            # Count unsatisfied backbone NH (not Pro and no hb[i, :]) and CO (no hb[:, i])
            nh_unsat = (aa != "P") and (not np.any(hb[i, :]))
            co_unsat = not np.any(hb[:, i])
            if aa in ("D", "E"):
                anionic_edge += 1
            if aa == "P":
                cur_run = 0
                continue
            if nh_unsat or co_unsat:
                unprot_hb += int(nh_unsat) + int(co_unsat)
                cur_run += 1
                if cur_run > max_run:
                    max_run = cur_run
            else:
                cur_run = 0
        else:
            cur_run = 0

    return {
        "n_unprot_beta_edge_hb": float(unprot_hb),
        "max_unbroken_beta_edge_len": float(max_run),
        "n_anionic_beta_edge_res": float(anionic_edge),
    }


def _score_single_structure(task: dict[str, Any]) -> dict[str, Any]:
    """Worker function executed in ProcessPool on work CPU (<=48 workers)."""
    t0 = time.perf_counter()
    cif_path = Path(task["cif_path"])
    cleft_res = set(task["cleft_res"])
    mpnn_info = task.get("mpnn_info")  # dict with ridx, ll_sol, ll_pmp
    pdb2pqr_bin = task["pdb2pqr_bin"]
    apbs_bin = task["apbs_bin"]
    use_apbs = bool(task["use_apbs"])

    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("apo", str(cif_path))
    model = struct[0]
    chain_a = model["A"]

    with tempfile.TemporaryDirectory(prefix="p3_s_") as td_str:
        td = Path(td_str)
        pdb_path = td / "apo_A.pdb"

        class SelA(Bio.PDB.Select):
            def accept_chain(self, chain: Bio.PDB.Chain.Chain) -> int:
                return 1 if chain.id == "A" else 0
            def accept_residue(self, residue: Bio.PDB.Residue.Residue) -> int:
                return 1 if residue.id[0] == " " else 0

        io = Bio.PDB.PDBIO()
        io.set_structure(struct)
        io.save(str(pdb_path), SelA())

        fs_struct = freesasa.Structure(str(pdb_path))
        fs_res = freesasa.calc(fs_struct)
        res_areas = fs_res.residueAreas().get("A", {})

        # Collect residue sequence, CA/centroid coords, rASA, backbone rASA, and SASA by atom
        res_list = [r for r in chain_a.get_residues() if r.id[0] == " "]
        rnums = [int(r.id[1]) for r in res_list]
        seq_list = [THREE_TO_ONE.get(r.get_resname().strip(), "A") for r in res_list]
        seq = "".join(seq_list)
        n_res = len(seq_list)

        res_rasa: dict[int, float] = {}
        res_bb_rasa: dict[int, float] = {}
        res_ca: dict[int, np.ndarray] = {}
        res_apolar_sasa: dict[int, float] = defaultdict(float)
        res_total_sasa: dict[int, float] = defaultdict(float)

        coord_map: dict[tuple[int, str], np.ndarray] = {}
        for r in res_list:
            rn = int(r.id[1])
            pts = [np.asarray(a.get_coord(), dtype=np.float64) for a in r.get_atoms() if (a.element or a.get_name()[0]).strip().upper() != "H"]
            if "CA" in r:
                res_ca[rn] = np.asarray(r["CA"].get_coord(), dtype=np.float64)
            elif pts:
                res_ca[rn] = np.mean(pts, axis=0)
            for a in r.get_atoms():
                an = a.get_name().strip()
                coord_map[(rn, an)] = np.asarray(a.get_coord(), dtype=np.float64)

        for rn, aa in zip(rnums, seq_list):
            ra = res_areas.get(str(rn))
            if ra is not None:
                res_rasa[rn] = float(ra.total) / MAX_ASA.get(aa, 180.0)
                res_bb_rasa[rn] = float(ra.mainChain) / 50.0
            else:
                res_rasa[rn] = 0.0
                res_bb_rasa[rn] = 0.0

        atom_records = []
        for idx in range(fs_struct.nAtoms()):
            rn = int(fs_struct.residueNumber(idx))
            rname = fs_struct.residueName(idx).strip()
            an = fs_struct.atomName(idx).strip()
            sa = float(fs_res.atomArea(idx))
            xyz = coord_map.get((rn, an))
            if xyz is None:
                continue
            res_total_sasa[rn] += sa
            if an.startswith("C") or an.startswith("S"):
                res_apolar_sasa[rn] += sa
            elem = an[0].upper()
            atom_records.append((rn, rname, an, elem, xyz, sa))

        # 1. Partitioned Hydrophobic SASA (cleft vs BindCraft noncleft_hyd_frac)
        cleft_hyd_sasa = sum(res_apolar_sasa.get(rn, 0.0) for rn in cleft_res) if cleft_res else float("nan")
        noncleft_tot = sum(res_total_sasa.get(rn, 0.0) for rn in rnums if rn not in cleft_res)
        noncleft_apolar = sum(res_apolar_sasa.get(rn, 0.0) for rn in rnums if rn not in cleft_res)
        noncleft_hyd_frac = noncleft_apolar / noncleft_tot if noncleft_tot > 0 else float("nan")

        # BindCraft-style residue-level hydrophobic fraction over exposed non-cleft
        noncleft_hyd_res_sasa = sum(res_total_sasa.get(rn, 0.0) for rn, aa in zip(rnums, seq_list) if rn not in cleft_res and aa in APOLAR_RES_1)
        bindcraft_surf_hyd = noncleft_hyd_res_sasa / noncleft_tot if noncleft_tot > 0 else float("nan")

        # 2. CamSol_min7 + Paper-Exact 3D CamSol_struct (JMB 2015 Eqs 4-9, p. 486)
        camsol_intr, camsol_min7, win7 = compute_camsol_min7(seq)
        ca_arr = np.asarray([res_ca[rn] for rn in rnums], dtype=np.float64)
        dmat = np.linalg.norm(ca_arr[:, None, :] - ca_arr[None, :, :], axis=-1)

        # Exposure weights w_j^E: 0 if rASA < 0.05 else 1/(1 + exp(-10*(rASA - 0.3)))
        w_e = np.array([
            0.0 if res_rasa[rn] < 0.05 else 1.0 / (1.0 + math.exp(-10.0 * (res_rasa[rn] - 0.30)))
            for rn in rnums
        ], dtype=np.float64)

        # 3D charge gatekeeping at 2 * r_A = 16.0 A (Sormanni JMB 2015)
        res_q74 = np.array([
            (1.0 / (1.0 + 10.0 ** (7.4 - PKA_POS[aa]))) if aa in PKA_POS
            else (-1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - 7.4)) if aa in PKA_NEG else 0.0)
            for aa in seq_list
        ], dtype=np.float64)

        s_intr = np.asarray(win7, dtype=np.float64)
        # Apply 16 A local charge gatekeeping bonus to intrinsic propensity (repulsion stabilizes against aggregation)
        # Only same-sign repulsion or net local charge magnitude within 16 A weighted by w_E
        s_3d = np.zeros(n_res, dtype=np.float64)
        for i in range(n_res):
            # Eq 4-6: r_A = 8.0 A linear distance cutoff w_j^D = max(1 - d_ij/8.0, 0)
            w_d = np.maximum(1.0 - dmat[i] / 8.0, 0.0)
            # Exclude self from neighbor sum or include self with w_d=1 (JMB 2015 uses weighted sum over neighborhood)
            w_eff = w_d * w_e
            denom = float(np.sum(w_eff))
            s_loc = float(np.sum(w_eff * s_intr) / denom) if denom > 1e-8 else 0.0
            # Gatekeeper term over 2*r_A = 16.0 A: local net charge density modulates surface score
            mask_16 = (dmat[i] <= 16.0) & (np.arange(n_res) != i)
            q_loc = float(np.sum(res_q74[mask_16] * w_e[mask_16]))
            # Same-sign charge or high |q_loc| aids solubility; opposite-sign neutralizes
            gk = 0.03 * abs(q_loc) * w_e[i]
            s_3d[i] = w_e[i] * s_loc + gk

        # S_P overall protein score with +-0.7 hinge (Eq 9, p. 486)
        hinge_vals = []
        for sv in s_3d:
            if sv > 0.7:
                hinge_vals.append(sv - 0.7)
            elif sv < -0.7:
                hinge_vals.append(sv + 0.7)
            else:
                hinge_vals.append(0.0)
        camsol_struct_sp = float(np.mean(hinge_vals))
        surf_mask = np.array([res_rasa[rn] >= 0.05 for rn in rnums], dtype=bool)
        noncleft_surf_mask = np.array([res_rasa[rn] >= 0.05 and rn not in cleft_res for rn in rnums], dtype=bool)
        camsol_struct_poor_frac = float(np.mean(s_3d[surf_mask] < -1.0)) if np.any(surf_mask) else 0.0
        camsol_struct_noncleft_min = float(np.min(s_3d[noncleft_surf_mask])) if np.any(noncleft_surf_mask) else float(np.min(s_3d))

        # 3. 3D Aggrescan3D-style spatial aggregation propensity (10 A sphere * rASA)
        a3d_intr = np.array([A3D_RES.get(aa, 0.0) for aa in seq_list], dtype=np.float64)
        rasa_arr = np.array([min(1.0, res_rasa[rn]) for rn in rnums], dtype=np.float64)
        a3d_scores = np.zeros(n_res, dtype=np.float64)
        for i in range(n_res):
            nbr = dmat[i] <= 10.0
            w_a3d = np.exp(-dmat[i][nbr] / 10.0) * rasa_arr[nbr]
            a3d_scores[i] = rasa_arr[i] * float(np.sum(w_a3d * a3d_intr[nbr]))
        nc_idx = np.array([rn not in cleft_res for rn in rnums], dtype=bool)
        cl_idx = np.array([rn in cleft_res for rn in rnums], dtype=bool)
        a3d_noncleft_max = float(np.max(a3d_scores[nc_idx])) if np.any(nc_idx) else float(np.max(a3d_scores))
        a3d_noncleft_pos_sum = float(np.sum(np.maximum(0.0, a3d_scores[nc_idx]))) if np.any(nc_idx) else 0.0
        a3d_cleft_mean = float(np.mean(a3d_scores[cl_idx])) if np.any(cl_idx) else float("nan")

        # 4. SolubleMPNN surface & cleft LL (from P2 mpnn_per_res_scores.json)
        solmpnn_surf_ll = float("nan")
        delta_ll_sol_surf = float("nan")
        solmpnn_cleft_ll = float("nan")
        if mpnn_info is not None:
            ridx_m = mpnn_info["ridx"]
            ll_sol = mpnn_info["ll_sol"]
            ll_pmp = mpnn_info["ll_pmp"]
            surf_sol, surf_d, cl_sol = [], [], []
            for rn_m, ls, lp in zip(ridx_m, ll_sol, ll_pmp):
                if rn_m in cleft_res:
                    cl_sol.append(ls)
                elif res_rasa.get(rn_m, 0.0) >= 0.20:
                    surf_sol.append(ls)
                    surf_d.append(ls - lp)
            if surf_sol:
                solmpnn_surf_ll = float(np.mean(surf_sol))
                delta_ll_sol_surf = float(np.mean(surf_d))
            if cl_sol:
                solmpnn_cleft_ll = float(np.mean(cl_sol))

        # 5. Exposed Beta-Edge Unsatisfied Backbone H-Bond Counter
        beta_m = _compute_beta_edge_metrics(chain_a, res_bb_rasa, cleft_res)

        # 6. PDB2PQR + APBS (0.15 M NaCl, +-2 kT/e isolevel, >=10 A^2 min patch, 10 A vol integral)
        #    + Analytical Debye-Huckel (150 mM NaCl) on solvent-exposed surface vertices
        pqr_path = td / "apo_A.pqr"
        apbs_in = td / "apo_A.in"
        dx_path = td / "pot.dx"
        cmd_pqr = [
            pdb2pqr_bin, "--ff=PARSE", "--with-ph=7.4", "--titration-state-method=propka",
            f"--apbs-input={apbs_in}", str(pdb_path), str(pqr_path),
        ]
        subprocess.run(cmd_pqr, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        p_xyz, p_q, p_rad, p_rnum = _parse_pqr(pqr_path)

        # Build solvent-accessible surface points (atom centers + (r_vdw + 1.4) * Fibonacci sphere, keep outside all neighbors)
        all_tree = cKDTree(p_xyz)
        surf_pts_list = []
        surf_areas_list = []
        surf_cleft_list = []
        exposed_atom_idxs = [i for i, a in enumerate(atom_records) if a[5] > 0.2]
        # Map atom_records coordinates to p_rnum for cleft tagging
        for rn_a, rname_a, an_a, elem_a, xyz_a, sa_a in atom_records:
            if sa_a <= 0.2:
                continue
            r_probe = VDW_RADII.get(elem_a, 1.70) + 1.4
            cand_pts = xyz_a[None, :] + r_probe * UNIT_SPHERE_42
            # Keep points not buried inside other heavy atoms
            dists, idxs_nb = all_tree.query(cand_pts, k=4)
            # Check clearance against all atoms except very close bonded? Use p_rad + 1.35
            keep_mask = np.ones(len(cand_pts), dtype=bool)
            for k_i in range(len(cand_pts)):
                nb_idxs = all_tree.query_ball_point(cand_pts[k_i], 3.3)
                for j in nb_idxs:
                    if np.linalg.norm(cand_pts[k_i] - p_xyz[j]) < (p_rad[j] + 1.30) - 1e-3:
                        # Skip if this p_xyz[j] is very close to xyz_a (same atom or bonded H)
                        if np.linalg.norm(p_xyz[j] - xyz_a) > 0.35:
                            keep_mask[k_i] = False
                            break
            kept = cand_pts[keep_mask]
            if len(kept) > 0:
                per_pt_a = sa_a / len(kept)
                is_cl = rn_a in cleft_res
                for pt in kept:
                    surf_pts_list.append(pt)
                    surf_areas_list.append(per_pt_a)
                    surf_cleft_list.append(is_cl)

        surf_pts = np.asarray(surf_pts_list, dtype=np.float64)
        surf_areas = np.asarray(surf_areas_list, dtype=np.float64)
        surf_is_cleft = np.asarray(surf_cleft_list, dtype=bool)

        # Analytical Debye-Huckel potential (150 mM NaCl, kappa = 0.127 A^-1, Bjerrum length l_B = 7.14 A at eps=78.5)
        dh_max_neg, dh_tot_neg, dh_max_pos, dh_tot_pos = 0.0, 0.0, 0.0, 0.0
        dh_nc_max_neg = 0.0
        if len(surf_pts) > 0 and len(p_xyz) > 0:
            kappa = 0.127
            l_b = 7.14
            # Compute phi(r) in kT/e: sum_j l_b * q_j * exp(-kappa * d_ij) / d_ij
            dmat_sp = np.linalg.norm(surf_pts[:, None, :] - p_xyz[None, :, :], axis=-1)
            dmat_sp = np.maximum(dmat_sp, 1.0)
            phi_dh = np.sum(l_b * p_q[None, :] * np.exp(-kappa * dmat_sp) / dmat_sp, axis=1)
            dh_max_neg, dh_tot_neg = _cluster_patch_areas(surf_pts, surf_areas, phi_dh <= -2.0, radius=3.5, min_area=10.0)
            dh_max_pos, dh_tot_pos = _cluster_patch_areas(surf_pts, surf_areas, phi_dh >= 2.0, radius=3.5, min_area=10.0)
            dh_nc_max_neg, _ = _cluster_patch_areas(surf_pts, surf_areas, (phi_dh <= -2.0) & (~surf_is_cleft), radius=3.5, min_area=10.0)

        # Full APBS Poisson-Boltzmann solver (0.15 M NaCl, +-2 kT/e isolevel, >=10 A^2, 10 A vol integral)
        apbs_max_neg, apbs_tot_neg, apbs_max_pos, apbs_tot_pos = float("nan"), float("nan"), float("nan"), float("nan")
        apbs_nc_max_neg = float("nan")
        apbs_vol_int_neg, apbs_vol_int_pos = float("nan"), float("nan")
        if use_apbs and apbs_in.exists() and len(surf_pts) > 0:
            # Ensure 0.15 M NaCl ionic strength & write pot dx in .in
            txt_in = apbs_in.read_text()
            # Replace ion conc 0.150 if pdb2pqr wrote default or none, and set write pot dx
            lines_in = []
            has_ion = False
            for ln in txt_in.splitlines():
                if "ion charge" in ln:
                    has_ion = True
                    if "conc" in ln:
                        # enforce 0.150 M
                        parts = ln.split()
                        for pi_idx, tok in enumerate(parts):
                            if tok == "conc" and pi_idx + 1 < len(parts):
                                parts[pi_idx + 1] = "0.150"
                        ln = "    " + " ".join(parts)
                lines_in.append(ln)
            new_in = "\n".join(lines_in)
            if not has_ion:
                new_in = new_in.replace("    sdie", "    ion charge 1 conc 0.150 radius 2.0\n    ion charge -1 conc 0.150 radius 1.8\n    sdie")
            if "write pot dx" not in new_in:
                new_in = new_in.replace("end\nquit", "    write pot dx pot\nend\nquit")
            else:
                # ensure filename is pot
                import re
                new_in = re.sub(r"write pot dx \S+", "write pot dx pot", new_in)
            apbs_in.write_text(new_in + "\n")
            subprocess.run([apbs_bin, str(apbs_in)], cwd=str(td), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            dx_files = sorted(td.glob("pot*.dx"))
            if dx_files:
                phi_grid, origin, counts, spacing = _parse_dx(dx_files[0])
                gx = origin[0] + np.arange(counts[0]) * spacing[0]
                gy = origin[1] + np.arange(counts[1]) * spacing[1]
                gz = origin[2] + np.arange(counts[2]) * spacing[2]
                interp = RegularGridInterpolator((gx, gy, gz), phi_grid, bounds_error=False, fill_value=0.0)
                phi_surf = interp(surf_pts)
                apbs_max_neg, apbs_tot_neg = _cluster_patch_areas(surf_pts, surf_areas, phi_surf <= -2.0, radius=3.5, min_area=10.0)
                apbs_max_pos, apbs_tot_pos = _cluster_patch_areas(surf_pts, surf_areas, phi_surf >= 2.0, radius=3.5, min_area=10.0)
                apbs_nc_max_neg, _ = _cluster_patch_areas(surf_pts, surf_areas, (phi_surf <= -2.0) & (~surf_is_cleft), radius=3.5, min_area=10.0)

                # Electrostatic volume integral within 10 A of protein surface (JCIM 2023 p. 6965)
                X_g, Y_g, Z_g = np.meshgrid(gx, gy, gz, indexing="ij")
                g_pts = np.stack([X_g.ravel(), Y_g.ravel(), Z_g.ravel()], axis=1)
                # Filter bounding box first for speed
                bb_lo = p_xyz.min(axis=0) - 12.0
                bb_hi = p_xyz.max(axis=0) + 12.0
                in_bb = np.all((g_pts >= bb_lo) & (g_pts <= bb_hi), axis=1)
                g_sub = g_pts[in_bb]
                phi_sub = phi_grid.ravel()[in_bb]
                d_sub, _ = all_tree.query(g_sub, k=1)
                shell = (d_sub >= 1.6) & (d_sub <= 11.6)
                dv = float(spacing[0] * spacing[1] * spacing[2])
                apbs_vol_int_neg = float(np.sum(np.maximum(0.0, -phi_sub[shell])) * dv)
                apbs_vol_int_pos = float(np.sum(np.maximum(0.0, phi_sub[shell])) * dv)

        dt = time.perf_counter() - t0
        q74 = compute_net_charge(seq, 7.4)
        pi_val = compute_pi(seq)
        two_sided_q_ok = 1.0 if (-16.0 <= q74 <= -2.5 and pi_val <= 5.8) else 0.0

        return {
            "group": task["group"],
            "item_id": task["item_id"],
            "model_label": task["model_label"],
            "q7_4": q74,
            "pI": pi_val,
            "two_sided_q_ok": two_sided_q_ok,
            "CamSol_min7": camsol_min7,
            "CamSol_intrinsic": camsol_intr,
            "CamSol_struct_SP": camsol_struct_sp,
            "CamSol_struct_poor_frac": camsol_struct_poor_frac,
            "CamSol_struct_noncleft_min": camsol_struct_noncleft_min,
            "cleft_hyd_SASA_A2": cleft_hyd_sasa,
            "noncleft_hyd_frac": noncleft_hyd_frac,
            "bindcraft_surf_hyd": bindcraft_surf_hyd,
            "A3D_noncleft_max": a3d_noncleft_max,
            "A3D_noncleft_pos_sum": a3d_noncleft_pos_sum,
            "A3D_cleft_mean": a3d_cleft_mean,
            "solmpnn_surf_ll": solmpnn_surf_ll,
            "delta_ll_sol_surf": delta_ll_sol_surf,
            "solmpnn_cleft_ll": solmpnn_cleft_ll,
            "n_unprot_beta_edge_hb": beta_m["n_unprot_beta_edge_hb"],
            "max_unbroken_beta_edge_len": beta_m["max_unbroken_beta_edge_len"],
            "n_anionic_beta_edge_res": beta_m["n_anionic_beta_edge_res"],
            "dh_max_neg_patch_A2": dh_max_neg,
            "dh_tot_neg_patch_A2": dh_tot_neg,
            "dh_max_pos_patch_A2": dh_max_pos,
            "dh_nc_max_neg_patch_A2": dh_nc_max_neg,
            "apbs_max_neg_patch_A2": apbs_max_neg,
            "apbs_tot_neg_patch_A2": apbs_tot_neg,
            "apbs_max_pos_patch_A2": apbs_max_pos,
            "apbs_nc_max_neg_patch_A2": apbs_nc_max_neg,
            "apbs_vol_int_neg": apbs_vol_int_neg,
            "apbs_vol_int_pos": apbs_vol_int_pos,
            "elapsed_sec": dt,
        }


def get_cleft_resseqs(holo_cif: Path) -> set[int]:
    if not holo_cif.exists():
        return set()
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("h", str(holo_cif))
    m = struct[0]
    if "A" not in m or "B" not in m:
        return set()
    a_pts, a_rns = [], []
    for r in m["A"].get_residues():
        if r.id[0] != " ":
            continue
        rn = int(r.id[1])
        for a in r.get_atoms():
            if (a.element or a.get_name()[0]).strip().upper() == "H":
                continue
            a_pts.append(np.asarray(a.get_coord(), dtype=np.float64))
            a_rns.append(rn)
    b_pts = [
        np.asarray(a.get_coord(), dtype=np.float64)
        for r in m["B"].get_residues() if r.id[0] == " "
        for a in r.get_atoms() if (a.element or a.get_name()[0]).strip().upper() != "H"
    ]
    if not a_pts or not b_pts:
        return set()
    tree = cKDTree(np.asarray(b_pts))
    dists, _ = tree.query(np.asarray(a_pts), k=1)
    return {a_rns[i] for i, d in enumerate(dists) if d <= 5.0}


def collect_seed_cifs(pred_dir: Path, max_models: int = 5) -> list[tuple[str, Path]]:
    out = []
    if not pred_dir.exists():
        return out
    for sdir in sorted(pred_dir.glob("seed-*_sample-*")):
        cifs = sorted(sdir.glob("*_model.cif"))
        if cifs:
            out.append((sdir.name, cifs[0]))
        if len(out) >= max_models:
            break
    if not out:
        cifs = sorted(pred_dir.glob("*_model.cif"))
        if cifs:
            out.append(("top", cifs[0]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n22-tsv", default="<DATA_ROOT>/peptide_tag/scripts/xval_optionA/xval_panel_n22.tsv")
    ap.add_argument("--xval-preds", default="<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds")
    ap.add_argument("--work-root", default="<DATA_ROOT>/peptide_tag")
    ap.add_argument("--out-dir", default="<DATA_ROOT>/peptide_tag/results/xval_sota")
    ap.add_argument("--mpnn-json", default="<DATA_ROOT>/peptide_tag/results/xval_sota/mpnn_per_res_scores.json")
    ap.add_argument("--pdb2pqr-bin", default="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pdb2pqr")
    ap.add_argument("--apbs-bin", default="/opt/soft/schrodinger2024/utilities/apbs")
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    xval_preds = Path(args.xval_preds)
    work_root = Path(args.work_root)
    use_apbs = Path(args.apbs_bin).exists()

    mpnn_map = {}
    if Path(args.mpnn_json).exists():
        mpnn_map = json.loads(Path(args.mpnn_json).read_text())

    with Path(args.n22_tsv).open() as fh:
        n22_rows = list(csv.DictReader(fh, delimiter="\t"))

    tasks: list[dict[str, Any]] = []
    meta_by_key: dict[tuple[str, str], dict[str, Any]] = {}

    for r in n22_rows:
        cid = r["control_id"]
        apo_dir = xval_preds / f"af3_apo_{r['apo_short_id']}"
        holo_dir = xval_preds / f"af3_holo_{r['short_id']}"
        hcifs = collect_seed_cifs(holo_dir, max_models=1)
        cleft = get_cleft_resseqs(hcifs[0][1]) if hcifs else set()
        meta_by_key[("N22", cid)] = {
            "group": "N22", "item_id": cid, "label_name": r["catcher_name"], "tier": r["tier"],
            "sol_binary_strict": 1 if int(r["sol_tier_ord"]) >= 2 else 0,
            "sol_binary_all": 1 if int(r["sol_tier_ord"]) == 3 else 0,
            "catcher_seq": r["catcher_seq"],
            "sticky_clean_label": 1 if cid in ("ctl_spy003", "ctl_dog") else -1,
        }
        for ml, cif in collect_seed_cifs(apo_dir, max_models=5):
            tasks.append({
                "group": "N22", "item_id": cid, "model_label": ml, "cif_path": str(cif),
                "cleft_res": sorted(cleft),
                "mpnn_info": mpnn_map.get(f"N22::{cid}::{ml}"),
                "pdb2pqr_bin": args.pdb2pqr_bin, "apbs_bin": args.apbs_bin, "use_apbs": use_apbs,
            })

    # Stickiness + beta-edge probe set
    probe_defs = [
        ("res3", "CLEAN_CONTROL", 1,
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x",
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__holo"),
        ("az01", "STICKY_TAG_SCR_0.532", 0,
         work_root / "option1/partA_antizip/tier1_af3/preds/az01_res3_combE_K79__apo1x",
         work_root / "option1/partA_antizip/tier1_af3/preds/az01_res3_combE_K79__holo"),
        ("az18", "STICKY_TAG_SCR_0.627", 0,
         work_root / "option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__apo1x",
         work_root / "option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__holo"),
        ("az21", "STICKY_TAG_SCR_0.648", 0,
         work_root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x",
         work_root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo"),
        ("az31", "STICKY_TAG_SCR_0.689", 0,
         work_root / "option1/partA_v3/tier1_af3/preds/az31_az18_qbal6__apo1x",
         work_root / "option1/partA_v3/tier1_af3/preds/az31_az18_qbal6__holo"),
        ("mpnn3", "BAD_MELT_350K", -1,
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x",
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo"),
        ("armA_bb02", "OFFTARGET_BETA_EDGE_STICKY", -1,
         work_root / "wave2B_v31/af3_stage1/preds/armA_a1_std_cath__bb02__s01__apo1x",
         work_root / "wave2B_v31/af3_stage1/preds/armA_a1_std_cath__bb02__s01__holo"),
    ]
    for pid, ptier, slabel, adir, hdir in probe_defs:
        hcifs = collect_seed_cifs(hdir, max_models=1)
        cleft = get_cleft_resseqs(hcifs[0][1]) if hcifs else set()
        meta_by_key[("PROBE", pid)] = {
            "group": "PROBE", "item_id": pid, "label_name": pid, "tier": ptier,
            "sol_binary_strict": -1, "sol_binary_all": -1,
            "sticky_clean_label": slabel,
        }
        for ml, cif in collect_seed_cifs(adir, max_models=5):
            tasks.append({
                "group": "PROBE", "item_id": pid, "model_label": ml, "cif_path": str(cif),
                "cleft_res": sorted(cleft),
                "mpnn_info": mpnn_map.get(f"PROBE::{pid}::{ml}"),
                "pdb2pqr_bin": args.pdb2pqr_bin, "apbs_bin": args.apbs_bin, "use_apbs": use_apbs,
            })

    print(f"[P3] Scoring {len(tasks)} structures across {args.workers} CPU workers (use_apbs={use_apbs})...", flush=True)
    t_all = time.perf_counter()
    results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(args.workers, 48)) as ex:
        for res in ex.map(_score_single_structure, tasks):
            results.append(res)
    wall_all = time.perf_counter() - t_all
    print(f"[P3] Completed {len(results)} structures in {wall_all:.2f}s wall ({sum(r['elapsed_sec'] for r in results)/len(results):.2f}s CPU/struct)", flush=True)

    # Aggregate per item
    by_item: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in results:
        by_item[(r["group"], r["item_id"])].append(r)

    metric_cols = [
        "q7_4", "pI", "two_sided_q_ok",
        "CamSol_min7", "CamSol_intrinsic", "CamSol_struct_SP", "CamSol_struct_poor_frac", "CamSol_struct_noncleft_min",
        "cleft_hyd_SASA_A2", "noncleft_hyd_frac", "bindcraft_surf_hyd",
        "A3D_noncleft_max", "A3D_noncleft_pos_sum", "A3D_cleft_mean",
        "solmpnn_surf_ll", "delta_ll_sol_surf", "solmpnn_cleft_ll",
        "n_unprot_beta_edge_hb", "max_unbroken_beta_edge_len", "n_anionic_beta_edge_res",
        "dh_max_neg_patch_A2", "dh_tot_neg_patch_A2", "dh_max_pos_patch_A2", "dh_nc_max_neg_patch_A2",
        "apbs_max_neg_patch_A2", "apbs_tot_neg_patch_A2", "apbs_max_pos_patch_A2", "apbs_nc_max_neg_patch_A2",
        "apbs_vol_int_neg", "apbs_vol_int_pos",
    ]

    panel_rows: list[dict[str, Any]] = []
    for (grp, iid), items in by_item.items():
        meta = meta_by_key[(grp, iid)]
        row: dict[str, Any] = {
            "group": grp,
            "item_id": iid,
            "label_name": meta["label_name"],
            "tier": meta["tier"],
            "n_models": len(items),
            "sol_binary_strict": meta["sol_binary_strict"],
            "sol_binary_all": meta["sol_binary_all"],
            "sticky_clean_label": meta["sticky_clean_label"],
            "mean_runtime_sec": f"{float(np.mean([x['elapsed_sec'] for x in items])):.3f}",
        }
        for col in metric_cols:
            vals = [x[col] for x in items if x[col] is not None and math.isfinite(float(x[col]))]
            row[col] = f"{float(np.mean(vals)):.4f}" if vals else "nan"
        panel_rows.append(row)

    # Also add R2CatcherB sequence-level diagnostic row for R2 -> R2B -> Dog ladder
    by_id_n22 = {r["control_id"]: r for r in n22_rows}
    r2_seq = list(by_id_n22["ctl_dog_r2c"]["catcher_seq"])
    for mut in ("D4E", "N11D", "N13T", "N47D", "K59T", "A75P", "N92D"):
        pos = int(mut[1:-1]) - 1
        assert r2_seq[pos] == mut[0]
        r2_seq[pos] = mut[-1]
    r2b_seq = "".join(r2_seq)
    r2b_ci, r2b_cm7, _ = compute_camsol_min7(r2b_seq)
    panel_rows.append({
        "group": "LADDER_SEQ", "item_id": "r2catcherB_seq", "label_name": "R2CatcherB", "tier": "SOL_RESCUE_>2mM",
        "n_models": 0, "sol_binary_strict": 1, "sol_binary_all": 1, "sticky_clean_label": -1, "mean_runtime_sec": "0.001",
        "q7_4": f"{compute_net_charge(r2b_seq, 7.4):.4f}", "pI": f"{compute_pi(r2b_seq):.4f}",
        "two_sided_q_ok": "1.0000" if (-16.0 <= compute_net_charge(r2b_seq, 7.4) <= -2.5 and compute_pi(r2b_seq) <= 5.8) else "0.0000",
        "CamSol_min7": f"{r2b_cm7:.4f}", "CamSol_intrinsic": f"{r2b_ci:.4f}",
        **{c: "nan" for c in metric_cols if c not in ("q7_4", "pI", "two_sided_q_ok", "CamSol_min7", "CamSol_intrinsic")},
    })

    with (out_dir / "p3_solpatch_panel.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(panel_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)

    # Classification summaries
    n22_panel = [r for r in panel_rows if r["group"] == "N22"]
    seen_seq = set()
    n22_uniq = []
    for r in n22_panel:
        cseq = by_id_n22[r["item_id"]]["catcher_seq"]
        if cseq not in seen_seq:
            seen_seq.add(cseq)
            n22_uniq.append(r)

    sticky_panel = [r for r in panel_rows if r["sticky_clean_label"] in (0, 1)]

    rt_cpu = float(np.mean([r["elapsed_sec"] for r in results]))
    sum_rows: list[dict[str, Any]] = []

    for ds_name, sub, lab_col, task in [
        ("N22_all22", n22_panel, "sol_binary_strict", "sol_strict_insol"),
        ("N22_uniq_catcher", n22_uniq, "sol_binary_strict", "sol_strict_insol"),
        ("N22_all22", n22_panel, "sol_binary_all", "sol_incl_lowyield"),
        ("N22_uniq_catcher", n22_uniq, "sol_binary_all", "sol_incl_lowyield"),
        ("Stickiness_Probe_7", sticky_panel, "sticky_clean_label", "clean_vs_b3_sticky"),
    ]:
        for col in metric_cols:
            vals = [float(r[col]) for r in sub]
            labs = [int(r[lab_col]) for r in sub]
            sum_rows.append(
                compute_classification_metrics(
                    vals, labs, task=task, dataset=ds_name, method=col,
                    runtime_sec_per_struct=rt_cpu,
                )
            )

    write_summary_tsv(out_dir / "p3_solpatch_summary.tsv", sum_rows)
    print(f"[P3 DONE] Wrote {out_dir / 'p3_solpatch_summary.tsv'}", flush=True)


if __name__ == "__main__":
    main()
