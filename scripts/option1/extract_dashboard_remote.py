#!/usr/bin/env python3
"""Remote structure & MD trajectory extractor for the peptide_tag dashboard bundle.

Runs exclusively on compute nodes (`work` and `cloud`) using pure Python + NumPy
(no mdtraj required, fast CHARMM DCD reader, exact Kabsch-Sander SS assignment,
PBC chain unwrapping, Kabsch core alignment, and KryptonCartoonViewer serialization).
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import struct
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np


# Exact Table D.2 + Section C.3 1-based residue maps (matching cv_common.py)
SYSTEM_SPECS: dict[str, dict[str, Any]] = {
    "bb08_s1": {
        "W1": list(range(51, 58)),
        "W2": list(range(82, 88)),
        "H1": list(range(49, 60)),
        "H2": list(range(75, 90)),
        "core_CA": list(range(2, 49)) + list(range(60, 75)) + list(range(89, 106)),
        "cleft_floor": [52, 54, 56, 58, 66, 70, 83, 85, 87, 92, 95],
        "triad_holo": [("A", 95, "K95"), ("A", 87, "E87"), ("A", 66, "Y66"), ("B", 13, "T:D13")],
        "wall_apo": [("A", 53, "W1:53"), ("A", 55, "W1:55"), ("A", 82, "W2:82"), ("A", 84, "W2:84"), ("A", 86, "W2:86"), ("A", 95, "K95"), ("A", 87, "E87")],
        "cys_res": [(37, "D37C")],
    },
    "bb04_v04": {
        "W1": list(range(43, 47)),
        "W2": list(range(78, 82)),
        "H1": list(range(41, 49)),
        "H2": list(range(76, 84)),
        "core_CA": list(range(3, 41)) + list(range(49, 76)) + list(range(85, 101)),
        "cleft_floor": [20, 44, 46, 69, 71, 79, 81],
        "triad_holo": [("B", 4, "T:K4"), ("A", 20, "D20"), ("A", 9, "E9")],
        "wall_apo": [("A", 44, "W1:44"), ("A", 79, "W2:79"), ("A", 20, "D20"), ("A", 9, "E9")],
        "cys_res": [(53, "E53C"), (56, "E56C")],
    },
    "v43_bb03": {
        "W1": list(range(3, 8)),
        "W2": list(range(95, 102)),
        "H1": list(range(1, 10)),
        "H2": list(range(93, 103)),
        "core_CA": list(range(12, 92)),
        "cleft_floor": [5, 7, 15, 25, 35, 96, 98, 100],
        "triad_holo": [("A", 48, "A48"), ("B", 13, "T:D13")],
        "wall_apo": [("A", 4, "W1:4"), ("A", 97, "W2:97")],
        "cys_res": [],
    },
    "spy003": {
        "W1": list(range(4, 10)),
        "W2": list(range(31, 38)),
        "H1": list(range(3, 11)),
        "H2": list(range(29, 39)),
        "core_CA": list(range(23, 110)),
        "cleft_floor": [32, 34, 36, 45, 78, 80, 106],
        "triad_holo": [("A", 34, "K34"), ("A", 80, "E80"), ("B", 10, "T:D10")],
        "wall_apo": [("A", 6, "W1:6"), ("A", 34, "K34"), ("A", 80, "E80")],
        "cys_res": [],
    },
    "dog": {
        "W1": list(range(10, 17)),
        "W2": list(range(78, 85)),
        "H1": list(range(8, 18)),
        "H2": list(range(76, 87)),
        "core_CA": list(range(7, 76)) + list(range(87, 103)),
        "cleft_floor": [12, 14, 24, 36, 68, 80, 82],
        "triad_holo": [("A", 12, "K742"), ("A", 73, "E803"), ("B", 17, "T:N854")],
        "wall_apo": [("A", 12, "K742"), ("A", 73, "E803"), ("A", 81, "W2:81")],
        "cys_res": [],
    },
    "t5_r8": {
        "W1": list(range(10, 17)),
        "W2": list(range(80, 88)),
        "H1": list(range(8, 18)),
        "H2": list(range(78, 90)),
        "core_CA": list(range(2, 105)),
        "cleft_floor": [29, 88],
        "triad_holo": [("B", 5, "T:K5"), ("A", 88, "N88"), ("A", 29, "D29")],
        "wall_apo": [("A", 88, "N88"), ("A", 29, "D29")],
        "cys_res": [(50, "S50C"), (60, "E60C")],
    },
}

RESNAME_1TO3 = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
    "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
    "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
    "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}

SIDECHAIN_SHOW_ATOMS = {
    "ALA": ("CA", "CB"),
    "SER": ("CA", "CB", "OG"),
    "THR": ("CA", "CB", "OG1", "CG2"),
    "ASP": ("CA", "CB", "CG", "OD1", "OD2"),
    "ASH": ("CA", "CB", "CG", "OD1", "OD2"),
    "ASN": ("CA", "CB", "CG", "OD1", "ND2"),
    "GLU": ("CA", "CB", "CG", "CD", "OE1", "OE2"),
    "GLH": ("CA", "CB", "CG", "CD", "OE1", "OE2"),
    "GLN": ("CA", "CB", "CG", "CD", "OE1", "NE2"),
    "LYS": ("CA", "CB", "CG", "CD", "CE", "NZ"),
    "LYN": ("CA", "CB", "CG", "CD", "CE", "NZ"),
    "ARG": ("CA", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "TYR": ("CA", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "PHE": ("CA", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TRP": ("CA", "CB", "CG", "CD1", "NE1", "CE2", "CZ2", "CH2", "CZ3", "CE3", "CD2"),
    "HIS": ("CA", "CB", "CG", "ND1", "CE1", "NE2", "CD2"),
    "VAL": ("CA", "CB", "CG1", "CG2"),
    "ILE": ("CA", "CB", "CG1", "CG2", "CD1"),
    "LEU": ("CA", "CB", "CG", "CD1", "CD2"),
}

SIDECHAIN_BOND_PAIRS = [
    ("CA", "CB"), ("CB", "CG"), ("CB", "OG"), ("CB", "OG1"), ("CB", "CG1"), ("CB", "CG2"),
    ("CG", "CD"), ("CG", "CD1"), ("CG", "CD2"), ("CG", "OD1"), ("CG", "OD2"), ("CG", "ND2"), ("CG", "ND1"),
    ("CD", "CE"), ("CD", "OE1"), ("CD", "OE2"), ("CD", "NE2"), ("CD", "NE"), ("CD1", "CE1"), ("CD2", "CE2"),
    ("CE", "NZ"), ("CE1", "CZ"), ("CE2", "CZ"), ("CZ", "OH"), ("CZ", "NH1"), ("CZ", "NH2"),
    ("CG1", "CD1"), ("CD1", "NE1"), ("NE1", "CE2"), ("CE2", "CD2"), ("CE2", "CZ2"), ("CZ2", "CH2"),
    ("CH2", "CZ3"), ("CZ3", "CE3"), ("CE3", "CD2"), ("ND1", "CE1"), ("CE1", "NE2"), ("NE2", "CD2"),
]


def _clean_float(v: Any, ndigits: int = 4) -> float | None:
    if v is None:
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(f):
        return None
    return round(f, ndigits)


def _r2(arr: np.ndarray | list[float]) -> list[float]:
    return [round(float(x), 2) for x in arr]


def _tokenize_cif_line(line: str) -> list[str]:
    tokens: list[str] = []
    i = 0
    n = len(line)
    while i < n:
        while i < n and line[i] in (" ", "\t", "\r", "\n"):
            i += 1
        if i >= n:
            break
        if line[i] in ("'", '"'):
            q = line[i]
            i += 1
            start = i
            while i < n and not (line[i] == q and (i + 1 >= n or line[i + 1] in (" ", "\t", "\r", "\n"))):
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and line[i] not in (" ", "\t", "\r", "\n"):
                i += 1
            tokens.append(line[start:i])
    return tokens


def parse_cif_atoms(path: str | Path) -> list[dict[str, Any]]:
    """Parse heavy + backbone atoms from an mmCIF _atom_site block."""
    lines = Path(path).read_text().splitlines()
    atoms: list[dict[str, Any]] = []
    i = 0
    n = len(lines)
    while i < n:
        s = lines[i].strip()
        if s == "loop_":
            cols: list[str] = []
            j = i + 1
            while j < n and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if cols and cols[0].startswith("_atom_site."):
                col_idx = {c.split(".", 1)[1]: k for k, c in enumerate(cols)}
                idx_group = col_idx.get("group_PDB")
                idx_atom = col_idx.get("label_atom_id", col_idx.get("auth_atom_id"))
                idx_comp = col_idx.get("label_comp_id", col_idx.get("auth_comp_id"))
                idx_asym = col_idx.get("auth_asym_id", col_idx.get("label_asym_id"))
                idx_seq = col_idx.get("auth_seq_id", col_idx.get("label_seq_id"))
                idx_x = col_idx["Cartn_x"]
                idx_y = col_idx["Cartn_y"]
                idx_z = col_idx["Cartn_z"]
                idx_elem = col_idx.get("type_symbol")
                idx_model = col_idx.get("pdbx_PDB_model_num")
                first_model = None
                while j < n:
                    row_s = lines[j].strip()
                    if not row_s or row_s.startswith("#") or row_s == "loop_" or row_s.startswith("_"):
                        break
                    toks = _tokenize_cif_line(lines[j])
                    if len(toks) < len(cols):
                        j += 1
                        continue
                    if idx_model is not None:
                        m = toks[idx_model]
                        if first_model is None:
                            first_model = m
                        elif m != first_model:
                            j += 1
                            continue
                    grp = toks[idx_group] if idx_group is not None else "ATOM"
                    if grp not in ("ATOM", "HETATM"):
                        j += 1
                        continue
                    resname = toks[idx_comp].upper()
                    if resname in ("HOH", "WAT", "NA", "CL", "MG", "ZN", "K"):
                        j += 1
                        continue
                    aname = toks[idx_atom]
                    elem = toks[idx_elem].upper() if idx_elem is not None else aname[0].upper()
                    if elem == "H" or aname.startswith("H"):
                        j += 1
                        continue
                    try:
                        resnum = int(toks[idx_seq])
                    except ValueError:
                        j += 1
                        continue
                    atoms.append({
                        "chain": toks[idx_asym],
                        "resnum": resnum,
                        "resname": resname,
                        "name": aname,
                        "elem": elem,
                        "xyz": np.array([float(toks[idx_x]), float(toks[idx_y]), float(toks[idx_z])], dtype=np.float64),
                    })
                    j += 1
                break
            i = j
        else:
            i += 1
    return atoms


def parse_pdb_atoms(path: str | Path, keep_solvent: bool = False) -> tuple[list[dict[str, Any]], np.ndarray | None]:
    atoms: list[dict[str, Any]] = []
    cryst_box: np.ndarray | None = None
    for line in Path(path).read_text().splitlines():
        if line.startswith("CRYST1"):
            try:
                cryst_box = np.array([float(line[6:15]), float(line[15:24]), float(line[24:33])], dtype=np.float64)
            except Exception:
                pass
            continue
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        resname = line[17:20].strip().upper()
        if not keep_solvent and resname in ("HOH", "WAT", "NA", "CL", "NA+", "CL-", "K", "MG", "ZN"):
            continue
        aname = line[12:16].strip()
        elem = line[76:78].strip().upper() if len(line) >= 78 and line[76:78].strip() else aname[0].upper()
        if not keep_solvent and (elem == "H" or aname.startswith("H") or aname == "M"):
            continue
        chain = line[21].strip() or "A"
        try:
            resnum = int(line[22:26].strip())
        except ValueError:
            continue
        atoms.append({
            "idx": len(atoms),
            "chain": chain,
            "resnum": resnum,
            "resname": resname,
            "name": aname,
            "elem": elem,
            "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64),
        })
    return atoms, cryst_box


def load_structure_atoms(path: str | Path) -> list[dict[str, Any]]:
    p = Path(path)
    if p.suffix.lower() in (".cif", ".mmcif"):
        return parse_cif_atoms(p)
    atoms, _ = parse_pdb_atoms(p, keep_solvent=False)
    return atoms


def assign_secondary_structure_complex(by_chain: dict[str, list[dict[str, Any]]]) -> dict[str, list[str]]:
    """Kabsch-Sander backbone H-bond DSSP-style secondary structure assignment ('H', 'S', 'L') across all chains.

    Supports inter-chain beta-bridges (e.g. bound linear peptide tags) while strictly guarding
    against cross-chain virtual H construction, intra-chain helices, and gap filling across chain breaks.
    """
    chains = list(by_chain.keys())
    flat_res: list[dict[str, Any]] = []
    chain_ranges: dict[str, tuple[int, int]] = {}
    for ch in chains:
        start = len(flat_res)
        for r in by_chain[ch]:
            flat_res.append(r)
        chain_ranges[ch] = (start, len(flat_res))

    n = len(flat_res)
    if n < 3:
        return {ch: ["L"] * len(by_chain[ch]) for ch in chains}

    has_bb = [all(k in r["atoms"] for k in ("N", "CA", "C", "O")) for r in flat_res]

    def _same_contig(i: int, j: int) -> bool:
        if i < 0 or j < 0 or i >= n or j >= n:
            return False
        if flat_res[i]["chain"] != flat_res[j]["chain"]:
            return False
        return abs(flat_res[i]["resnum"] - flat_res[j]["resnum"]) == abs(i - j)

    H_pos: list[np.ndarray | None] = [None] * n
    for i in range(1, n):
        if has_bb[i] and has_bb[i - 1] and _same_contig(i - 1, i):
            c_prev = flat_res[i - 1]["atoms"]["C"]
            o_prev = flat_res[i - 1]["atoms"]["O"]
            n_curr = flat_res[i]["atoms"]["N"]
            ca_curr = flat_res[i]["atoms"]["CA"]
            d_co = c_prev - o_prev
            norm_co = np.linalg.norm(d_co)
            if norm_co > 0.5:
                H_pos[i] = n_curr + (d_co / norm_co) * 1.01
            else:
                v = (n_curr - c_prev) + (n_curr - ca_curr)
                nv = np.linalg.norm(v)
                if nv > 1e-3:
                    H_pos[i] = n_curr + (v / nv) * 1.01

    hb = np.zeros((n, n), dtype=bool)
    for i in range(n):
        if H_pos[i] is None or not has_bb[i]:
            continue
        N_i = flat_res[i]["atoms"]["N"]
        H_i = H_pos[i]
        for j in range(n):
            if flat_res[i]["chain"] == flat_res[j]["chain"] and abs(i - j) <= 2:
                continue
            if not has_bb[j]:
                continue
            C_j = flat_res[j]["atoms"]["C"]
            O_j = flat_res[j]["atoms"]["O"]
            r_on = float(np.linalg.norm(O_j - N_i))
            if r_on > 5.2:
                continue
            r_ch = float(np.linalg.norm(C_j - H_i))
            r_oh = float(np.linalg.norm(O_j - H_i))
            r_cn = float(np.linalg.norm(C_j - N_i))
            if min(r_on, r_ch, r_oh, r_cn) < 0.5:
                continue
            e = 0.084 * 332.0 * (1.0 / r_on + 1.0 / r_ch - 1.0 / r_oh - 1.0 / r_cn)
            if e < -0.5:
                hb[i, j] = True

    ss = ["L"] * n
    # 4-turns -> H (strictly intra-chain contiguous)
    turn4 = np.zeros(n, dtype=bool)
    for i in range(n - 4):
        if _same_contig(i, i + 4) and hb[i + 4, i]:
            turn4[i] = True
    for i in range(1, n - 4):
        if _same_contig(i - 1, i + 4) and turn4[i - 1] and turn4[i]:
            for k in range(i, i + 4):
                ss[k] = "H"
    # 3-turns if adjacent (strictly intra-chain contiguous)
    turn3 = np.zeros(n, dtype=bool)
    for i in range(n - 3):
        if _same_contig(i, i + 3) and hb[i + 3, i]:
            turn3[i] = True
    for i in range(1, n - 3):
        if _same_contig(i - 1, i + 3) and turn3[i - 1] and turn3[i]:
            for k in range(i, i + 3):
                if ss[k] == "L":
                    ss[k] = "H"

    # Beta bridges (intra-chain and inter-chain) -> S
    bridge = np.zeros(n, dtype=bool)
    for i in range(1, n - 1):
        if not _same_contig(i - 1, i + 1):
            continue
        for j in range(1, n - 1):
            if not _same_contig(j - 1, j + 1):
                continue
            if flat_res[i]["chain"] == flat_res[j]["chain"] and abs(i - j) < 3:
                continue
            # Parallel bridge
            if (hb[i, j - 1] and hb[j + 1, i]) or (hb[j, i - 1] and hb[i + 1, j]):
                bridge[i] = True
                bridge[j] = True
            # Antiparallel bridge
            if (hb[i, j] and hb[j, i]) or (hb[i - 1, j + 1] and hb[j - 1, i + 1]):
                bridge[i] = True
                bridge[j] = True
    for i in range(n):
        if bridge[i] and ss[i] != "H":
            ss[i] = "S"

    # Fill 1-residue gaps inside H or S within each chain
    for ch in chains:
        s0, s1 = chain_ranges[ch]
        for i in range(s0 + 1, s1 - 1):
            if ss[i] == "L" and ss[i - 1] == ss[i + 1] and ss[i - 1] in ("H", "S"):
                ss[i] = ss[i - 1]
        for i in range(s0, s1):
            if ss[i] in ("H", "S"):
                left = ss[i - 1] if i > s0 else "L"
                right = ss[i + 1] if i < s1 - 1 else "L"
                if left != ss[i] and right != ss[i]:
                    ss[i] = "L"

    return {ch: ss[chain_ranges[ch][0]:chain_ranges[ch][1]] for ch in chains}


def assign_secondary_structure(residues: list[dict[str, Any]]) -> list[str]:
    """Single-chain wrapper around assign_secondary_structure_complex."""
    if not residues:
        return []
    ch = residues[0]["chain"]
    return assign_secondary_structure_complex({ch: residues})[ch]


def group_residues(atoms: list[dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    by_chain: dict[str, dict[int, dict[str, Any]]] = defaultdict(dict)
    for a in atoms:
        ch = a["chain"]
        rn = a["resnum"]
        if rn not in by_chain[ch]:
            by_chain[ch][rn] = {"chain": ch, "resnum": rn, "resname": a["resname"], "atoms": {}}
        by_chain[ch][rn]["atoms"][a["name"]] = a["xyz"]
    out: dict[str, list[dict[str, Any]]] = {}
    for ch, rmap in by_chain.items():
        out[ch] = [rmap[k] for k in sorted(rmap.keys())]
    return out


def kabsch_transform(mob: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (R, mob_mean, ref_mean) such that (X - mob_mean) @ R + ref_mean aligns mob -> ref."""
    mob_c = mob.mean(axis=0)
    ref_c = ref.mean(axis=0)
    P = mob - mob_c
    Q = ref - ref_c
    H = P.T @ Q
    U, _, Vt = np.linalg.svd(H)
    d = 1.0 if float(np.linalg.det(Vt.T @ U.T)) >= 0.0 else -1.0
    D = np.diag([1.0, 1.0, d])
    R = U @ D @ Vt
    return R, mob_c, ref_c


def apply_transform(atoms: list[dict[str, Any]], R: np.ndarray, mob_c: np.ndarray, ref_c: np.ndarray) -> None:
    for a in atoms:
        a["xyz"] = (a["xyz"] - mob_c) @ R + ref_c


def compute_cross_hbonds_residues(
    res_list_1: list[dict[str, Any]],
    res_list_2: list[dict[str, Any]],
    cutoff: float = 3.5,
    max_hb: int = 18,
) -> list[list[float]]:
    hbs: list[tuple[float, list[float]]] = []
    for r1 in res_list_1:
        for an1 in ("N", "O"):
            if an1 not in r1["atoms"]:
                continue
            p1 = r1["atoms"][an1]
            for r2 in res_list_2:
                if r1["chain"] == r2["chain"] and abs(r1["resnum"] - r2["resnum"]) <= 2:
                    continue
                for an2 in ("N", "O"):
                    if an1 == an2 or an2 not in r2["atoms"]:
                        continue
                    p2 = r2["atoms"][an2]
                    d = float(np.linalg.norm(p1 - p2))
                    if d <= cutoff:
                        hbs.append((d, _r2(p1) + _r2(p2) + [round(d, 2)]))
    hbs.sort(key=lambda x: x[0])
    return [x[1] for x in hbs[:max_hb]]


def build_krypton_struct(
    atoms: list[dict[str, Any]],
    sys_family: str,
    is_holo: bool,
    host_mode: str | None = None,
    host_tag_range: tuple[int, int] | None = None,
    host_link_ranges: list[tuple[int, int]] | None = None,
) -> dict[str, Any]:
    """Convert aligned heavy atoms into a compact KryptonCartoonViewer dictionary."""
    by_chain = group_residues(atoms)
    chains = list(by_chain.keys())
    spec = SYSTEM_SPECS.get(sys_family, SYSTEM_SPECS["bb08_s1"])

    ca_a: list[list[Any]] = []
    ca_b: list[list[Any]] = []
    ss_by_chain = assign_secondary_structure_complex(by_chain)

    if host_mode is not None:
        # Multi-host: Catcher is the last chain -> ca_b; Host (+ Tag/Link) chains -> ca_a
        catcher_ch = chains[-1]
        host_chains = chains[:-1]
        res_offset = 0
        for hch in host_chains:
            for r, ss in zip(by_chain[hch], ss_by_chain[hch]):
                if "CA" not in r["atoms"]:
                    continue
                rn = r["resnum"]
                dom = "HOST"
                if hch == "A":
                    if host_tag_range and host_tag_range[0] <= rn <= host_tag_range[1]:
                        dom = "TAG"
                    elif host_link_ranges and any(lo <= rn <= hi for lo, hi in host_link_ranges):
                        dom = "LINK"
                ca_a.append(_r2(r["atoms"]["CA"]) + [rn + res_offset, r["resname"], dom, ss])
            res_offset += len(by_chain[hch])
        for r, ss in zip(by_chain[catcher_ch], ss_by_chain[catcher_ch]):
            if "CA" not in r["atoms"]:
                continue
            ca_b.append(_r2(r["atoms"]["CA"]) + [r["resnum"], r["resname"], "CATCHER", ss])
        catcher_chain_id = catcher_ch
        tag_chain_id = "A"
    else:
        ch_a = chains[0]
        for r, ss in zip(by_chain[ch_a], ss_by_chain[ch_a]):
            if "CA" not in r["atoms"]:
                continue
            ca_a.append(_r2(r["atoms"]["CA"]) + [r["resnum"], r["resname"], "CATCHER", ss])
        if len(chains) > 1:
            ch_b = chains[1]
            for r, ss in zip(by_chain[ch_b], ss_by_chain[ch_b]):
                if "CA" not in r["atoms"]:
                    continue
                ca_b.append(_r2(r["atoms"]["CA"]) + [r["resnum"], r["resname"], "TAG", ss])
        catcher_chain_id = ch_a
        tag_chain_id = chains[1] if len(chains) > 1 else None

    # Build triad_atoms + triad_bonds
    res_lookup = {(r["chain"], r["resnum"]): r for ch in chains for r in by_chain[ch]}
    spec_key = "triad_holo" if (is_holo and host_mode is None) else ("wall_apo" if host_mode is None else "triad_holo")
    raw_targets = spec.get(spec_key, [])
    triad_atoms: list[list[Any]] = []
    triad_bonds: list[list[int]] = []
    atom_coord_lookup: dict[tuple[str, int, str], np.ndarray] = {}

    for ch_t, rn_t, lbl in raw_targets:
        actual_ch = catcher_chain_id if ch_t == "A" else (tag_chain_id or ch_t)
        if host_mode is not None and ch_t == "B" and host_tag_range is not None:
            # Tag inside host chain A
            actual_rn = host_tag_range[0] + rn_t - 1
            actual_ch = "A"
        else:
            actual_rn = rn_t
        r = res_lookup.get((actual_ch, actual_rn))
        if not r:
            continue
        rname = r["resname"]
        show_names = SIDECHAIN_SHOW_ATOMS.get(rname, ("CA", "CB", "CG", "CD", "CE", "NZ", "OD1", "OD2", "OE1", "OE2", "ND2"))
        local_idx: dict[str, int] = {}
        for an in show_names:
            if an in r["atoms"]:
                idx = len(triad_atoms)
                local_idx[an] = idx
                elem = "N" if an.startswith("N") else ("O" if an.startswith("O") else ("S" if an.startswith("S") else "C"))
                triad_atoms.append(_r2(r["atoms"][an]) + [an, elem, actual_rn, lbl])
                atom_coord_lookup[(ch_t, rn_t, an)] = r["atoms"][an]
        for b1, b2 in SIDECHAIN_BOND_PAIRS:
            if b1 in local_idx and b2 in local_idx:
                triad_bonds.append([local_idx[b1], local_idx[b2]])

    # triad_links
    triad_links: list[list[float]] = []
    if is_holo and sys_family == "bb08_s1":
        pairs = [(("A", 95, "NZ"), ("B", 13, "CG")), (("A", 87, "OE1"), ("A", 95, "NZ")), (("A", 66, "OH"), ("B", 13, "OD1"))]
        for k1, k2 in pairs:
            if k1 in atom_coord_lookup and k2 in atom_coord_lookup:
                triad_links.append(_r2(atom_coord_lookup[k1]) + _r2(atom_coord_lookup[k2]))
    elif is_holo and sys_family == "bb04_v04":
        pairs = [(("B", 4, "NZ"), ("A", 20, "CG")), (("A", 9, "OE1"), ("B", 4, "NZ"))]
        for k1, k2 in pairs:
            if k1 in atom_coord_lookup and k2 in atom_coord_lookup:
                triad_links.append(_r2(atom_coord_lookup[k1]) + _r2(atom_coord_lookup[k2]))
    elif is_holo and sys_family == "t5_r8":
        pairs = [(("B", 5, "NZ"), ("A", 88, "CG")), (("A", 29, "OD1"), ("B", 5, "NZ"))]
        for k1, k2 in pairs:
            if k1 in atom_coord_lookup and k2 in atom_coord_lookup:
                triad_links.append(_r2(atom_coord_lookup[k1]) + _r2(atom_coord_lookup[k2]))
    elif is_holo and sys_family == "spy003":
        pairs = [(("A", 34, "NZ"), ("B", 10, "CG")), (("A", 80, "OE1"), ("A", 34, "NZ"))]
        for k1, k2 in pairs:
            if k1 in atom_coord_lookup and k2 in atom_coord_lookup:
                triad_links.append(_r2(atom_coord_lookup[k1]) + _r2(atom_coord_lookup[k2]))
    elif is_holo and sys_family == "dog":
        pairs = [(("A", 12, "NZ"), ("B", 17, "CG")), (("A", 73, "OE1"), ("A", 12, "NZ"))]
        for k1, k2 in pairs:
            if k1 in atom_coord_lookup and k2 in atom_coord_lookup:
                triad_links.append(_r2(atom_coord_lookup[k1]) + _r2(atom_coord_lookup[k2]))
    elif not is_holo and sys_family == "bb08_s1":
        for p1, p2 in [(("A", 53, "CD"), ("A", 86, "CD")), (("A", 55, "CD"), ("A", 84, "CD"))]:
            if p1 in atom_coord_lookup and p2 in atom_coord_lookup:
                triad_links.append(_r2(atom_coord_lookup[p1]) + _r2(atom_coord_lookup[p2]))

    # H-bonds
    hbonds: list[list[float]] = []
    if host_mode is not None and host_tag_range is not None:
        tag_res = [r for r in by_chain["A"] if host_tag_range[0] <= r["resnum"] <= host_tag_range[1]]
        hbonds = compute_cross_hbonds_residues(by_chain[catcher_chain_id], tag_res, cutoff=3.5, max_hb=16)
    elif is_holo and tag_chain_id and tag_chain_id in by_chain:
        hbonds = compute_cross_hbonds_residues(by_chain[catcher_chain_id], by_chain[tag_chain_id], cutoff=3.5, max_hb=18)
    else:
        h1_set = set(spec.get("H1", []))
        h2_set = set(spec.get("H2", []))
        r_h1 = [r for r in by_chain[catcher_chain_id] if r["resnum"] in h1_set]
        r_h2 = [r for r in by_chain[catcher_chain_id] if r["resnum"] in h2_set]
        hbonds = compute_cross_hbonds_residues(r_h1, r_h2, cutoff=3.5, max_hb=16)

    # Cys markers
    cys_markers = []
    for c_rn, c_lbl in spec.get("cys_res", []):
        r = res_lookup.get((catcher_chain_id, c_rn))
        if r and "CA" in r["atoms"]:
            cys_markers.append({"pos": _r2(r["atoms"]["CA"]), "label": c_lbl})

    # Groove center
    if ca_b and host_mode is None:
        g_pts = np.array([x[:3] for x in ca_b], dtype=np.float64)
        groove_center = _r2(g_pts.mean(axis=0))
    else:
        floor_set = set(spec.get("cleft_floor", []))
        f_pts = [r["atoms"]["CA"] for r in by_chain[catcher_chain_id] if r["resnum"] in floor_set and "CA" in r["atoms"]]
        if not f_pts:
            f_pts = [r["atoms"]["CA"] for r in by_chain[catcher_chain_id] if "CA" in r["atoms"]]
        groove_center = _r2(np.mean(np.array(f_pts), axis=0))

    return {
        "ca_a": ca_a,
        "ca_b": ca_b,
        "triad_atoms": triad_atoms,
        "triad_bonds": triad_bonds,
        "triad_links": triad_links,
        "hbonds": hbonds,
        "cys_markers": cys_markers,
        "groove_center": groove_center,
    }


def verify_krypton_frame_geometry(ks: dict[str, Any], label: str) -> dict[str, float | int]:
    """Assert physical backbone C-alpha spacing, covalent triad bond lengths, and Catcher SS."""
    def _max_ca_step(ca_list: list[list[Any]]) -> float:
        mx = 0.0
        for i in range(1, len(ca_list)):
            if abs(int(ca_list[i][3]) - int(ca_list[i - 1][3])) == 1:
                dx = float(ca_list[i][0]) - float(ca_list[i - 1][0])
                dy = float(ca_list[i][1]) - float(ca_list[i - 1][1])
                dz = float(ca_list[i][2]) - float(ca_list[i - 1][2])
                d = math.sqrt(dx * dx + dy * dy + dz * dz)
                if d > mx:
                    mx = d
        return mx

    ca_a = ks.get("ca_a", [])
    ca_b = ks.get("ca_b", [])
    max_ca_a = _max_ca_step(ca_a)
    max_ca_b = _max_ca_step(ca_b)
    max_ca_step = max(max_ca_a, max_ca_b)

    ta = ks.get("triad_atoms", [])
    max_tb = 0.0
    for i1, i2 in ks.get("triad_bonds", []):
        p1, p2 = ta[i1], ta[i2]
        d = math.sqrt((float(p1[0]) - float(p2[0])) ** 2 + (float(p1[1]) - float(p2[1])) ** 2 + (float(p1[2]) - float(p2[2])) ** 2)
        if d > max_tb:
            max_tb = d

    ss_hs_a = sum(1 for x in ca_a if str(x[6]) in ("H", "S"))
    assert max_ca_step < 4.5, f"{label}: max_ca_step={max_ca_step:.3f} A >= 4.5 A (broken chain or atom-index mismatch)"
    assert max_tb < 2.2, f"{label}: max_triad_bond={max_tb:.3f} A >= 2.2 A (broken sidechain bond or atom-index mismatch)"
    assert ss_hs_a >= 15, f"{label}: Catcher ss_H+ss_S={ss_hs_a} < 15 (secondary structure collapsed)"
    return {"max_ca_step_A": round(max_ca_step, 3), "max_triad_bond_A": round(max_tb, 3), "catcher_ss_hs": ss_hs_a}


def read_dcd_frames_subsampled(
    dcd_path: Path, n_frames_target: int = 22, expected_natoms: int | None = None
) -> tuple[list[int], int, list[np.ndarray], list[np.ndarray | None]]:
    """Read DCD sequentially and keep only `n_frames_target` evenly spaced frames in memory."""
    frames_all_meta: list[tuple[int, int, int]] = []
    with open(dcd_path, "rb") as f:
        def read_rec() -> bytes:
            b = f.read(4)
            if not b:
                return b""
            (sz,) = struct.unpack("<i", b)
            data = f.read(sz)
            (sz2,) = struct.unpack("<i", f.read(4))
            assert sz == sz2
            return data

        hdr = read_rec()
        assert hdr[:4] == b"CORD", f"Not CORD: {hdr[:4]!r}"
        icntrl = struct.unpack("<20i", hdr[4:84])
        has_box = bool(icntrl[10])
        _title = read_rec()
        n_atoms = struct.unpack("<i", read_rec())[0]
        if expected_natoms is not None:
            assert n_atoms == expected_natoms, (
                f"DCD atom count mismatch for {dcd_path}: dcd n_atoms={n_atoms} != pdb n_atoms={expected_natoms}"
            )

        # First pass: count complete frames safely (handles live DCDs being written)
        file_size = os.fstat(f.fileno()).st_size
        frame_offsets: list[int] = []
        n_recs_per_frame = 4 if has_box else 3
        while True:
            pos = f.tell()
            ok = True
            for _ in range(n_recs_per_frame):
                b = f.read(4)
                if len(b) < 4:
                    ok = False
                    break
                sz = struct.unpack("<i", b)[0]
                if sz <= 0 or f.tell() + sz + 4 > file_size:
                    ok = False
                    break
                f.seek(sz, 1)
                b2 = f.read(4)
                if len(b2) < 4 or struct.unpack("<i", b2)[0] != sz:
                    ok = False
                    break
            if not ok:
                break
            frame_offsets.append(pos)

        total_frames = len(frame_offsets)
        if total_frames == 0:
            return [], 0, [], []
        pick_idx = sorted(set(np.linspace(0, total_frames - 1, min(n_frames_target, total_frames), dtype=int).tolist()))

        coords_out: list[np.ndarray] = []
        boxes_out: list[np.ndarray | None] = []
        for idx in pick_idx:
            f.seek(frame_offsets[idx])
            box_A = None
            if has_box:
                rec = read_rec()
                vals = struct.unpack("<6d", rec)
                box_A = np.array([vals[0], vals[2], vals[5]], dtype=np.float64)
            rx = read_rec()
            ry = read_rec()
            rz = read_rec()
            x = np.frombuffer(rx, dtype="<f4")
            y = np.frombuffer(ry, dtype="<f4")
            z = np.frombuffer(rz, dtype="<f4")
            coords_out.append(np.column_stack([x, y, z]).astype(np.float64))
            boxes_out.append(box_A)
    return pick_idx, total_frames, coords_out, boxes_out


def iter_dcd_protein_frames(
    dcd_path: Path, prot_idxs: np.ndarray, expected_natoms: int | None = None
) -> tuple[list[np.ndarray], list[np.ndarray | None]]:
    """Stream all frames keeping only protein heavy atoms (used for fast CV calc on w5c_apo)."""
    coords_out: list[np.ndarray] = []
    boxes_out: list[np.ndarray | None] = []
    with open(dcd_path, "rb") as f:
        def read_rec() -> bytes:
            b = f.read(4)
            if not b:
                return b""
            (sz,) = struct.unpack("<i", b)
            data = f.read(sz)
            (sz2,) = struct.unpack("<i", f.read(4))
            assert sz == sz2
            return data

        hdr = read_rec()
        icntrl = struct.unpack("<20i", hdr[4:84])
        has_box = bool(icntrl[10])
        _title = read_rec()
        n_nat = struct.unpack("<i", read_rec())[0]
        if expected_natoms is not None:
            assert n_nat == expected_natoms, (
                f"DCD atom count mismatch for {dcd_path}: dcd n_atoms={n_nat} != pdb n_atoms={expected_natoms}"
            )
        while True:
            box_A = None
            if has_box:
                rec = read_rec()
                if not rec:
                    break
                vals = struct.unpack("<6d", rec)
                box_A = np.array([vals[0], vals[2], vals[5]], dtype=np.float64)
                rx = read_rec()
            else:
                rx = read_rec()
                if not rx:
                    break
            ry = read_rec()
            rz = read_rec()
            x = np.frombuffer(rx, dtype="<f4")[prot_idxs]
            y = np.frombuffer(ry, dtype="<f4")[prot_idxs]
            z = np.frombuffer(rz, dtype="<f4")[prot_idxs]
            coords_out.append(np.column_stack([x, y, z]).astype(np.float64))
            boxes_out.append(box_A)
    return coords_out, boxes_out


def parse_pdb_all_atoms_fast(pdb_path: Path) -> tuple[list[dict[str, Any]], np.ndarray | None]:
    """Parse all atoms (matching DCD indices) + record protein heavy indices."""
    atoms: list[dict[str, Any]] = []
    cryst_box: np.ndarray | None = None
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith("CRYST1"):
                try:
                    cryst_box = np.array([float(line[6:15]), float(line[15:24]), float(line[24:33])], dtype=np.float64)
                except Exception:
                    pass
                continue
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            aname = line[12:16].strip()
            resname = line[17:20].strip().upper()
            chain = line[21].strip() or "A"
            try:
                resnum = int(line[22:26].strip())
            except ValueError:
                resnum = 0
            elem = line[76:78].strip().upper() if len(line) >= 78 and line[76:78].strip() else aname[0].upper()
            is_solv = resname in ("HOH", "WAT", "NA", "CL", "NA+", "CL-", "K", "MG", "ZN")
            atoms.append({
                "idx": len(atoms),
                "chain": chain,
                "resnum": resnum,
                "resname": resname,
                "name": aname,
                "elem": elem,
                "is_prot_heavy": (not is_solv) and (elem != "H") and (not aname.startswith("H")) and (aname != "M"),
            })
    return atoms, cryst_box


def unwrap_protein_chains(
    prot_atoms_meta: list[dict[str, Any]],
    coords_prot: np.ndarray,
    box_A: np.ndarray | None,
) -> np.ndarray:
    """Unwrap each protein chain sequentially and co-locate non-A chains onto Chain A."""
    coords = coords_prot.copy()
    if box_A is None or np.any(box_A <= 1.0):
        return coords
    # Group local indices by (chain, resnum)
    chain_res: dict[str, list[tuple[int, list[int], int | None]]] = defaultdict(list)
    cur_map: dict[tuple[str, int], list[int]] = defaultdict(list)
    ca_map: dict[tuple[str, int], int] = {}
    for local_i, a in enumerate(prot_atoms_meta):
        key = (a["chain"], a["resnum"])
        cur_map[key].append(local_i)
        if a["name"] == "CA":
            ca_map[key] = local_i
    for ch in sorted({a["chain"] for a in prot_atoms_meta}):
        rnums = sorted({a["resnum"] for a in prot_atoms_meta if a["chain"] == ch})
        for rn in rnums:
            chain_res[ch].append((rn, cur_map[(ch, rn)], ca_map.get((ch, rn))))

    chain_coms: dict[str, np.ndarray] = {}
    for ch, rlist in chain_res.items():
        prev_anchor = None
        all_idx: list[int] = []
        for _rn, idxs, ca_i in rlist:
            all_idx.extend(idxs)
            anc_i = ca_i if ca_i is not None else idxs[0]
            if prev_anchor is not None:
                delta = coords[anc_i] - prev_anchor
                shift = np.round(delta / box_A) * box_A
                if np.any(shift != 0.0):
                    coords[idxs] -= shift
            # Also unwrap atoms within residue relative to anchor
            anc_pos = coords[anc_i]
            d_intra = coords[idxs] - anc_pos
            s_intra = np.round(d_intra / box_A) * box_A
            coords[idxs] -= s_intra
            prev_anchor = coords[anc_i]
        chain_coms[ch] = coords[all_idx].mean(axis=0)

    chains = list(chain_res.keys())
    if len(chains) > 1:
        ref_ch = chains[0]
        ref_com = chain_coms[ref_ch]
        ref_ca_idx = [ca_i if ca_i is not None else idxs[0] for _rn, idxs, ca_i in chain_res[ref_ch]]
        ref_ca = coords[ref_ca_idx]
        for ch in chains[1:]:
            all_idx = [i for _rn, idxs, _ca in chain_res[ch] for i in idxs]
            mob_ca_idx = [ca_i if ca_i is not None else idxs[0] for _rn, idxs, ca_i in chain_res[ch]]
            mob_ca = coords[mob_ca_idx]
            base_shift = np.round((chain_coms[ch] - ref_com) / box_A)
            best_shift = base_shift * box_A
            best_key = (1e18, 1e18)
            for sx in (-1, 0, 1):
                for sy in (-1, 0, 1):
                    for sz in (-1, 0, 1):
                        vec = (base_shift + np.array([sx, sy, sz], dtype=np.float64)) * box_A
                        shifted_ca = mob_ca - vec
                        dmat = np.linalg.norm(shifted_ca[:, None, :] - ref_ca[None, :, :], axis=-1)
                        min_d = float(np.min(dmat))
                        com_d = float(np.linalg.norm((chain_coms[ch] - vec) - ref_com))
                        key = (round(min_d, 3), com_d)
                        if key < best_key:
                            best_key = key
                            best_shift = vec
            if np.any(best_shift != 0.0):
                coords[all_idx] -= best_shift
    return coords


def compute_apo_cvs_fast(
    prot_atoms_meta: list[dict[str, Any]],
    coords_prot: np.ndarray,
    sys_family: str,
    ref_core_coords: np.ndarray | None = None,
) -> dict[str, float]:
    """Compute d_wall_A, n_HB_cross, and core_rmsd_A matching cv_common.py."""
    spec = SYSTEM_SPECS[sys_family]
    ca_map = {(a["chain"], a["resnum"]): i for i, a in enumerate(prot_atoms_meta) if a["name"] == "CA"}
    w1_idx = [ca_map[("A", r)] for r in spec["W1"] if ("A", r) in ca_map]
    w2_idx = [ca_map[("A", r)] for r in spec["W2"] if ("A", r) in ca_map]
    c1 = coords_prot[w1_idx].mean(axis=0)
    c2 = coords_prot[w2_idx].mean(axis=0)
    d_wall = float(np.linalg.norm(c1 - c2))

    h1_set = set(spec["H1"])
    h2_set = set(spec["H2"])
    h1_n = [i for i, a in enumerate(prot_atoms_meta) if a["chain"] == "A" and a["resnum"] in h1_set and a["name"] == "N"]
    h1_o = [i for i, a in enumerate(prot_atoms_meta) if a["chain"] == "A" and a["resnum"] in h1_set and a["name"] == "O"]
    h2_n = [i for i, a in enumerate(prot_atoms_meta) if a["chain"] == "A" and a["resnum"] in h2_set and a["name"] == "N"]
    h2_o = [i for i, a in enumerate(prot_atoms_meta) if a["chain"] == "A" and a["resnum"] in h2_set and a["name"] == "O"]

    def _smooth_hb(idx_a: list[int], idx_b: list[int]) -> float:
        if not idx_a or not idx_b:
            return 0.0
        pa = coords_prot[idx_a][:, None, :]
        pb = coords_prot[idx_b][None, :, :]
        d = np.linalg.norm(pa - pb, axis=-1)
        return float(np.sum(1.0 / (1.0 + (d / 3.30) ** 6)))

    n_hb = _smooth_hb(h1_n, h2_o) + _smooth_hb(h1_o, h2_n)
    out = {"d_wall_A": round(d_wall, 3), "n_HB_cross": round(n_hb, 3)}
    if ref_core_coords is not None:
        core_idx = [ca_map[("A", r)] for r in spec["core_CA"] if ("A", r) in ca_map]
        if len(core_idx) == len(ref_core_coords):
            mob = coords_prot[core_idx]
            R, mc, rc = kabsch_transform(mob, ref_core_coords)
            aligned = (mob - mc) @ R + rc
            rmsd = float(np.sqrt(np.mean(np.sum((aligned - ref_core_coords) ** 2, axis=-1))))
            out["core_rmsd_A"] = round(rmsd, 3)
    return out


def align_atoms_to_ref(
    atoms: list[dict[str, Any]],
    ref_core_coords: np.ndarray,
    core_resnums: list[int],
    catcher_chain: str = "A",
) -> None:
    ca_lookup = {(a["chain"], a["resnum"]): a["xyz"] for a in atoms if a["name"] == "CA"}
    mob_pts = [ca_lookup[(catcher_chain, r)] for r in core_resnums if (catcher_chain, r) in ca_lookup]
    if len(mob_pts) != len(ref_core_coords):
        # Fallback: align on all Chain A CAs of min length
        all_a = [a["xyz"] for a in atoms if a["chain"] == catcher_chain and a["name"] == "CA"]
        n = min(len(all_a), len(ref_core_coords))
        if n < 10:
            return
        R, mc, rc = kabsch_transform(np.array(all_a[:n]), ref_core_coords[:n])
        apply_transform(atoms, R, mc, rc)
        return
    R, mc, rc = kabsch_transform(np.array(mob_pts), ref_core_coords)
    apply_transform(atoms, R, mc, rc)


def get_core_coords(atoms: list[dict[str, Any]], core_resnums: list[int], catcher_chain: str = "A") -> np.ndarray:
    ca_lookup = {(a["chain"], a["resnum"]): a["xyz"] for a in atoms if a["name"] == "CA"}
    pts = [ca_lookup[(catcher_chain, r)] for r in core_resnums if (catcher_chain, r) in ca_lookup]
    arr = np.array(pts, dtype=np.float64)
    return arr - arr.mean(axis=0)


def downsample_tsv(tsv_path: Path, max_pts: int = 160, drop_cols: set[str] | None = None) -> dict[str, Any]:
    with open(tsv_path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return {"n_total": 0, "cols": [], "data": []}
    drop = drop_cols or set()
    cols = [c for c in rows[0].keys() if c not in drop]
    if len(rows) > max_pts:
        idx = np.linspace(0, len(rows) - 1, max_pts, dtype=int)
        picked = [rows[int(i)] for i in idx]
    else:
        picked = rows
    series: dict[str, list[Any]] = {c: [] for c in cols}
    for r in picked:
        for c in cols:
            v = r.get(c, "")
            series[c].append(_clean_float(v, 4))
    return {"n_total": len(rows), "n_pts": len(picked), "series": series}


def extract_md_movie(
    run_id: str,
    run_dir: Path,
    dcd_path: Path,
    pdb_path: Path,
    ts_path: Path,
    ts_kind: str,
    sys_family: str,
    is_holo: bool,
    ref_core_coords: np.ndarray | None,
    n_frames_target: int = 22,
    compute_apo_cvs: bool = False,
) -> dict[str, Any]:
    atoms_meta, cryst_box = parse_pdb_all_atoms_fast(pdb_path)
    prot_meta = [a for a in atoms_meta if a["is_prot_heavy"]]
    prot_idxs = np.array([a["idx"] for a in prot_meta], dtype=int)
    core_resnums = SYSTEM_SPECS[sys_family]["core_CA"]

    # Read subsampled DCD frames (asserting exact atom count parity with solvated PDB)
    pick_idx, total_frames, coords_full, boxes = read_dcd_frames_subsampled(
        dcd_path, n_frames_target=n_frames_target, expected_natoms=len(atoms_meta)
    )

    # Read TSV rows for syncing exact frame metrics
    with open(ts_path) as fh:
        ts_rows = list(csv.DictReader(fh, delimiter="\t"))
    has_t0 = bool(ts_rows and float(ts_rows[0].get("time_ps", 1.0)) == 0.0)

    # Downsampled full timeseries
    ts_drop = {"step", "pe_kj_mol", "temp_K", "density_g_cm3"}
    ts_down = downsample_tsv(ts_path, max_pts=160, drop_cols=ts_drop)

    # Optionally compute d_wall_A & n_HB_cross across all frames (for w5c_res3/mpnn3 APO runs)
    if compute_apo_cvs:
        all_prot_coords, all_boxes = iter_dcd_protein_frames(
            dcd_path, prot_idxs, expected_natoms=len(atoms_meta)
        )
        n_all = len(all_prot_coords)
        all_dwall: list[float] = []
        all_nhb: list[float] = []
        all_t_ns: list[float] = []
        for fi in range(n_all):
            bx = all_boxes[fi] if all_boxes[fi] is not None else cryst_box
            unw = unwrap_protein_chains(prot_meta, all_prot_coords[fi], bx)
            cvs = compute_apo_cvs_fast(prot_meta, unw, sys_family, ref_core_coords=None)
            all_dwall.append(cvs["d_wall_A"])
            all_nhb.append(cvs["n_HB_cross"])
            row_i = fi + (1 if has_t0 else 0)
            t_ps = float(ts_rows[row_i]["time_ps"]) if row_i < len(ts_rows) else (fi + 1) * 50.0
            all_t_ns.append(round(t_ps / 1000.0, 3))
        # Downsample computed d_wall/n_HB to align with ts_down or add directly
        pick_ts = np.linspace(0, n_all - 1, min(160, n_all), dtype=int) if n_all > 0 else []
        ts_down["series"]["computed_time_ns"] = [all_t_ns[int(i)] for i in pick_ts]
        ts_down["series"]["d_wall_A"] = [all_dwall[int(i)] for i in pick_ts]
        ts_down["series"]["n_HB_cross"] = [all_nhb[int(i)] for i in pick_ts]
        ts_down["computed_apo_summary"] = {
            "n_frames": n_all,
            "mean_d_wall_A": round(float(np.mean(all_dwall)), 3) if all_dwall else None,
            "min_d_wall_A": round(float(np.min(all_dwall)), 3) if all_dwall else None,
            "max_d_wall_A": round(float(np.max(all_dwall)), 3) if all_dwall else None,
            "mean_n_HB_cross": round(float(np.mean(all_nhb)), 3) if all_nhb else None,
            "frac_open_ge_12p2": round(float(np.mean(np.array(all_dwall) >= 12.21)), 4) if all_dwall else None,
            "frac_zipped_hb_ge_2": round(float(np.mean(np.array(all_nhb) >= 2.0)), 4) if all_nhb else None,
        }

    # Build aligned Krypton frames
    frames_out: list[dict[str, Any]] = []
    if ref_core_coords is None and coords_full:
        # Use frame 0 core as reference
        bx0 = boxes[0] if boxes[0] is not None else cryst_box
        unw0 = unwrap_protein_chains(prot_meta, coords_full[0][prot_idxs], bx0)
        f0_atoms = [{**m, "xyz": unw0[k].copy()} for k, m in enumerate(prot_meta)]
        ref_core_coords = get_core_coords(f0_atoms, core_resnums, "A")

    for k, fi in enumerate(pick_idx):
        bx = boxes[k] if boxes[k] is not None else cryst_box
        unw = unwrap_protein_chains(prot_meta, coords_full[k][prot_idxs], bx)
        f_atoms = [{**m, "xyz": unw[j].copy()} for j, m in enumerate(prot_meta)]
        if ref_core_coords is not None:
            align_atoms_to_ref(f_atoms, ref_core_coords, core_resnums, "A")
        ks = build_krypton_struct(f_atoms, sys_family=sys_family, is_holo=is_holo)
        verify_krypton_frame_geometry(ks, f"{run_id}_frame_{fi}")

        row_i = fi + (1 if has_t0 else 0)
        row = ts_rows[row_i] if row_i < len(ts_rows) else {}
        t_ps = _clean_float(row.get("time_ps"), 1)
        t_ns = round(t_ps / 1000.0, 3) if t_ps is not None else round((fi + 1) * 0.05, 3)

        frame_metrics: dict[str, Any] = {"time_ns": t_ns, "frame_idx": int(fi)}
        if ts_kind == "apo_cv":
            for col in ("d_wall_A", "n_HB_cross", "n_NO_lt35", "core_rmsd_A", "n_HB_b3b4", "n_water_cleft", "is_open", "is_closed"):
                if col in row:
                    frame_metrics[col] = _clean_float(row[col], 3)
        else:
            for col in ("d_nz_cg_A", "burgi_dunitz_deg", "chiral_omega_deg", "d_glu_lys_A", "d_glu_leave_A", "waters_4A_nz", "p_dual_reach", "p_shuttle", "core_rmsd_A"):
                if col in row:
                    frame_metrics[col] = _clean_float(row[col], 3)
            if not is_holo:
                cvs_now = compute_apo_cvs_fast(prot_meta, unw, sys_family, ref_core_coords=None)
                frame_metrics["d_wall_A"] = cvs_now["d_wall_A"]
                frame_metrics["n_HB_cross"] = cvs_now["n_HB_cross"]

        ks["t_ns"] = t_ns
        ks["m"] = frame_metrics
        frames_out.append(ks)

    summary_json = None
    for sj in sorted(run_dir.glob("*_summary.json")):
        try:
            summary_json = json.loads(sj.read_text())
            break
        except Exception:
            pass

    return {
        "run_id": run_id,
        "sys_family": sys_family,
        "is_holo": is_holo,
        "total_dcd_frames": total_frames,
        "n_movie_frames": len(frames_out),
        "frames": frames_out,
        "timeseries": ts_down,
        "summary": summary_json,
    }


def pick_best_af3_apo_open(pred_dir: Path, sys_family: str) -> Path | None:
    """Pick the most open AF3 apo1x sample CIF (by d_wall_A)."""
    cifs = sorted(pred_dir.glob("seed-*_sample-*/*_model.cif"))
    if not cifs:
        top = sorted(pred_dir.glob("*_model.cif"))
        return top[0] if top else None
    spec = SYSTEM_SPECS[sys_family]
    best_p, best_d = cifs[0], -1.0
    for c in cifs:
        atoms = load_structure_atoms(c)
        ca = {a["resnum"]: a["xyz"] for a in atoms if a["chain"] == "A" and a["name"] == "CA"}
        w1 = [ca[r] for r in spec["W1"] if r in ca]
        w2 = [ca[r] for r in spec["W2"] if r in ca]
        if w1 and w2:
            d = float(np.linalg.norm(np.mean(w1, axis=0) - np.mean(w2, axis=0)))
            if d > best_d:
                best_d = d
                best_p = c
    return best_p


def pick_best_af3_apo_closed(pred_dir: Path, sys_family: str) -> Path | None:
    cifs = sorted(pred_dir.glob("seed-*_sample-*/*_model.cif"))
    if not cifs:
        return None
    spec = SYSTEM_SPECS[sys_family]
    best_p, best_d = None, 999.0
    for c in cifs:
        atoms = load_structure_atoms(c)
        ca = {a["resnum"]: a["xyz"] for a in atoms if a["chain"] == "A" and a["name"] == "CA"}
        w1 = [ca[r] for r in spec["W1"] if r in ca]
        w2 = [ca[r] for r in spec["W2"] if r in ca]
        if w1 and w2:
            d = float(np.linalg.norm(np.mean(w1, axis=0) - np.mean(w2, axis=0)))
            if d < best_d:
                best_d = d
                best_p = c
    return best_p if best_d < 10.5 else None


def pick_chai1_best(pred_dir: Path) -> Path | None:
    cifs = sorted(pred_dir.glob("pred.model_idx_*.cif"))
    return cifs[0] if cifs else None


def extract_work_part() -> dict[str, Any]:
    root = Path("<DATA_ROOT>/peptide_tag")
    structs: dict[str, Any] = {}
    ref_cores: dict[str, np.ndarray] = {}

    def _add_struct(key: str, path: Path | None, sys_family: str, is_holo: bool, set_ref: bool = False, **kw: Any) -> None:
        if path is None or not path.exists():
            print(f"[WARN] Missing structure for {key}: {path}")
            return
        atoms = load_structure_atoms(path)
        if not atoms:
            return
        core_res = SYSTEM_SPECS[sys_family]["core_CA"]
        if set_ref or sys_family not in ref_cores:
            # Align reference onto itself centered at origin
            rc = get_core_coords(atoms, core_res, "A" if kw.get("host_mode") is None else atoms[-1]["chain"])
            ref_cores[sys_family] = rc
        if kw.get("host_mode") is None:
            align_atoms_to_ref(atoms, ref_cores[sys_family], core_res, "A")
        else:
            # Center host complex nicely around Catcher
            c_ch = sorted({a["chain"] for a in atoms})[-1]
            align_atoms_to_ref(atoms, ref_cores[sys_family], core_res, c_ch)
        ks = build_krypton_struct(atoms, sys_family=sys_family, is_holo=is_holo, **kw)
        ks["source_file"] = str(path)
        structs[key] = ks

    # Reference holo first so all states share orientation
    _add_struct("w5c_res3__af3_holo", root / "option1_apo/inputs/res3_holo.cif", "bb08_s1", True, set_ref=True)
    _add_struct("w5c_res3__af3_apo_open", root / "option1_apo/inputs/res3_apo_open.cif", "bb08_s1", False)
    _add_struct("w5c_res3__af3_apo_closed", root / "option1_apo/inputs/res3_apo_closed.cif", "bb08_s1", False)
    _add_struct("w5c_res3__chai1_holo", root / "wave5c_v52/chai1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__holo/pred.model_idx_1.cif", "bb08_s1", True)
    _add_struct("w5c_res3__chai1_apo", pick_chai1_best(root / "wave5c_v52/chai1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x"), "bb08_s1", False)

    _add_struct("w5c_mpnn3__af3_holo", root / "option1_apo/inputs/mpnn3_holo.cif", "bb08_s1", True)
    _add_struct("w5c_mpnn3__af3_apo_open", root / "option1_apo/inputs/mpnn3_apo_open.cif", "bb08_s1", False)
    _add_struct("w5c_mpnn3__af3_apo_closed", root / "option1_apo/inputs/mpnn3_apo_closed.cif", "bb08_s1", False)
    _add_struct("w5c_mpnn3__chai1_holo", root / "wave5c_v52/chai1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo/pred.model_idx_4.cif", "bb08_s1", True)
    _add_struct("w5c_mpnn3__chai1_apo", pick_chai1_best(root / "wave5c_v52/chai1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x"), "bb08_s1", False)

    _add_struct("az01__af3_holo", root / "option1_apo/inputs/az01_holo.cif", "bb08_s1", True)
    _add_struct("az01__af3_apo_open", root / "option1_apo/inputs/az01_apo_open.cif", "bb08_s1", False)
    _add_struct("az01__af3_apo_closed", root / "option1_apo/inputs/az01_apo_closed.cif", "bb08_s1", False)
    _add_struct("az01__chai1_holo", pick_chai1_best(root / "option1/partA_antizip/tier1_chai1/preds/az01_res3_combE_K79__holo"), "bb08_s1", True)
    _add_struct("az01__chai1_apo", pick_chai1_best(root / "option1/partA_antizip/tier1_chai1/preds/az01_res3_combE_K79__apo1x"), "bb08_s1", False)

    _add_struct("az18__af3_holo", root / "option1_apo/inputs/az18_holo.cif", "bb08_s1", True)
    _add_struct("az18__af3_apo_open", root / "option1_apo/inputs/az18_apo_open.cif", "bb08_s1", False)
    _add_struct("az18__chai1_holo", pick_chai1_best(root / "option1/partA_v2/tier1_chai1/preds/az18_res3_combE_I76_K77_E78_N81D__holo"), "bb08_s1", True)
    _add_struct("az18__chai1_apo", pick_chai1_best(root / "option1/partA_v2/tier1_chai1/preds/az18_res3_combE_I76_K77_E78_N81D__apo1x"), "bb08_s1", False)

    az13_holo = root / "option1/partA_v2/tier1_af3/preds/az13_res3_combE_I76_K79__holo/seed-101_sample-1/az13_res3_combE_I76_K79__holo_seed-101_sample-1_model.cif"
    az13_apo_dir = root / "option1/partA_v2/tier1_af3/preds/az13_res3_combE_I76_K79__apo1x"
    _add_struct("az13__af3_holo", az13_holo, "bb08_s1", True)
    _add_struct("az13__af3_apo_open", pick_best_af3_apo_open(az13_apo_dir, "bb08_s1"), "bb08_s1", False)
    _add_struct("az13__af3_apo_closed", pick_best_af3_apo_closed(az13_apo_dir, "bb08_s1"), "bb08_s1", False)
    _add_struct("az13__chai1_holo", pick_chai1_best(root / "option1/partA_v2/tier1_chai1/preds/az13_res3_combE_I76_K79__holo"), "bb08_s1", True)
    _add_struct("az13__chai1_apo", pick_chai1_best(root / "option1/partA_v2/tier1_chai1/preds/az13_res3_combE_I76_K79__apo1x"), "bb08_s1", False)

    # t5_r8
    _add_struct("t5_r8__af3_holo", root / "r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo/t5_r8_A0A016QLI0_478_holo_model.cif", "t5_r8", True, set_ref=True)
    _add_struct("t5_r8__af3_apo", root / "r2_track5_af3/preds/t5_r8_A0A016QLI0_478_apo/t5_r8_A0A016QLI0_478_apo_model.cif", "t5_r8", False)

    # Controls
    _add_struct("Spy003__af3_holo", root / "option1_apo/inputs/spy003_holo.cif", "spy003", True, set_ref=True)
    _add_struct("Spy003__af3_apo_closed", root / "option1_apo/inputs/spy003_apo_closed.cif", "spy003", False)
    _add_struct("Spy003__af3_apo_open", root / "option1_apo/inputs/spy003_apo_open.pdb", "spy003", False)

    _add_struct("Dog__af3_holo", root / "option1_apo/inputs/dog_holo.cif", "dog", True, set_ref=True)
    _add_struct("Dog__af3_apo", root / "option1_apo/inputs/dog_apo.cif", "dog", False)

    _add_struct("v43_bb03__af3_holo", root / "option1_apo/inputs/v43_bb03_holo.cif", "v43_bb03", True, set_ref=True)
    _add_struct("v43_bb03__af3_apo_closed", root / "option1_apo/inputs/v43_bb03_apo_closed.cif", "v43_bb03", False)
    _add_struct("v43_bb03__af3_apo_open", root / "option1_apo/inputs/v43_bb03_apo_open.pdb", "v43_bb03", False)

    _add_struct("bb04_v04__af3_holo", root / "option1_apo/inputs/bb04_v04_holo.cif", "bb04_v04", True, set_ref=True)
    _add_struct("bb04_v04__af3_apo_open", root / "option1_apo/inputs/bb04_v04_apo_open.cif", "bb04_v04", False)
    _add_struct("bb04_v04__chai1_holo", root / "wave5c_v52/chai1/preds/tB_B2_s3_T_inv_2_v04__holo/pred.model_idx_3.cif", "bb04_v04", True)
    _add_struct("bb04_v04__chai1_apo", pick_chai1_best(root / "wave5c_v52/chai1/preds/tB_B2_s3_T_inv_2_v04__apo1x"), "bb04_v04", False)

    # Multi-host compact structures for az01, w5c_res3, w5c_mpnn3
    host_specs = [
        ("az01__gfp172", root / "option1/partA_antizip/tier2_af3/preds/az01_res3_combE_K79__loop_gfp_172_GGGGS/az01_res3_combE_K79__loop_gfp_172_GGGGS_model.cif", (177, 192), [(172, 176), (193, 197)]),
        ("az01__gfp22", root / "option1/partA_antizip/tier2_af3/preds/az01_res3_combE_K79__loop_gfp_22_GGGGS/az01_res3_combE_K79__loop_gfp_22_GGGGS_model.cif", (27, 42), [(22, 26), (43, 47)]),
        ("az01__igg_ch3", root / "option1/partA_antizip/tier2_af3/preds/az01_res3_combE_K79__igg_ch3_s428_GGGGS/az01_res3_combE_K79__igg_ch3_s428_GGGGS_model.cif", (176, 191), [(171, 175), (192, 196)]),
        ("az01__igg_hcc", root / "option1/partA_antizip/tier2_af3/preds/az01_res3_combE_K79__igg_hc_c/az01_res3_combE_K79__igg_hc_c_model.cif", (228, 243), [(218, 227)]),
        ("w5c_mpnn3__gfp172", root / "wave5c_v52/arm1/af3_hosts/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__loop_gfp_172_GGGGS/w5c_arm2B_s1_mpnn3_E86_Q91_T2__loop_gfp_172_GGGGS_model.cif", (177, 192), [(172, 176), (193, 197)]),
        ("w5c_mpnn3__dimer_igg_ch3", root / "final_verification/p2_igg_cys/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__dimer_igg_ch3_s428_GGGGS/w5c_arm2B_s1_mpnn3_E86_Q91_T2__dimer_igg_ch3_s428_GGGGS_model.cif", (176, 191), [(171, 175), (192, 196)]),
        ("w5c_res3__dimer_igg_ch3", root / "final_verification/p2_igg_cys/preds/w5c_arm2B_s1_res3_E86_Q91_T2__dimer_igg_ch3_s428_GGGGS/w5c_arm2B_s1_res3_E86_Q91_T2__dimer_igg_ch3_s428_GGGGS_model.cif", (176, 191), [(171, 175), (192, 196)]),
    ]
    for hkey, hpath, tr, lr in host_specs:
        _add_struct(hkey, hpath, "bb08_s1", True, host_mode=hkey, host_tag_range=tr, host_link_ranges=lr)

    # Extract MD movies on work
    movies: dict[str, Any] = {}
    work_runs = [
        ("az01_apo_open_310K", root / "option1_apo/runs/az01_apo_open_310K", "bb08_s1", False),
        ("az01_apo_closed_310K", root / "option1_apo/runs/az01_apo_closed_310K", "bb08_s1", False),
        ("az18_apo_open_310K", root / "option1_apo/runs/az18_apo_open_310K", "bb08_s1", False),
    ]
    for rid, rdir, sfam, is_holo in work_runs:
        dcd = rdir / f"{rid}.dcd"
        pdb = rdir / f"{rid}_solvated.pdb"
        tsv = rdir / "cv_timeseries.tsv"
        if dcd.exists() and pdb.exists() and tsv.exists():
            movies[rid] = extract_md_movie(
                rid, rdir, dcd, pdb, tsv, "apo_cv", sfam, is_holo,
                ref_core_coords=ref_cores.get(sfam), n_frames_target=22, compute_apo_cvs=False,
            )

    return {
        "host": "work",
        "structures": structs,
        "ref_cores": {k: v.tolist() for k, v in ref_cores.items()},
        "movies": movies,
    }


def extract_cloud_part(ref_cores_path: Path | None) -> dict[str, Any]:
    root = Path("<DATA_ROOT>/peptide_tag")
    ref_cores: dict[str, np.ndarray] = {}
    if ref_cores_path and ref_cores_path.exists():
        raw_rc = json.loads(ref_cores_path.read_text())
        ref_cores = {k: np.array(v, dtype=np.float64) for k, v in raw_rc.items()}

    structs: dict[str, Any] = {}
    # Chai-1 controls on cloud
    for key, p, sfam, is_holo in [
        ("Spy003__chai1_holo", pick_chai1_best(root / "r2_chai1/preds/chai_holo_spy003"), "spy003", True),
        ("Spy003__chai1_apo", pick_chai1_best(root / "r2_chai1/preds/chai_apo_spy003"), "spy003", False),
        ("Dog__chai1_holo", pick_chai1_best(root / "r2_chai1/preds/chai_holo_dog"), "dog", True),
        ("Dog__chai1_apo", pick_chai1_best(root / "r2_chai1/preds/chai_apo_dog"), "dog", False),
    ]:
        if p and p.exists():
            atoms = load_structure_atoms(p)
            if sfam in ref_cores:
                align_atoms_to_ref(atoms, ref_cores[sfam], SYSTEM_SPECS[sfam]["core_CA"], "A")
            ks = build_krypton_struct(atoms, sys_family=sfam, is_holo=is_holo)
            ks["source_file"] = str(p)
            structs[key] = ks

    movies: dict[str, Any] = {}
    cloud_runs = [
        # Option 1C APO MD
        ("res3_apo_closed_310K", root / "option1_apo/runs/res3_apo_closed_310K", "cv_timeseries.tsv", "apo_cv", "bb08_s1", False, False),
        ("res3_apo_closed_350K", root / "option1_apo/runs/res3_apo_closed_350K", "cv_timeseries.tsv", "apo_cv", "bb08_s1", False, False),
        ("mpnn3_apo_closed_310K", root / "option1_apo/runs/mpnn3_apo_closed_310K", "cv_timeseries.tsv", "apo_cv", "bb08_s1", False, False),
        ("mpnn3_apo_open_310K", root / "option1_apo/runs/mpnn3_apo_open_310K", "cv_timeseries.tsv", "apo_cv", "bb08_s1", False, False),
        # Wave 5C APO MD (open-start!)
        ("w5c_res3_apo_310K", root / "r2_md/wave5c_superstar_md/w5c_res3_apo_310K", "w5c_res3_apo_310K_metrics.tsv", "r2_metrics", "bb08_s1", False, True),
        ("w5c_mpnn3_apo_310K", root / "r2_md/wave5c_superstar_md/w5c_mpnn3_apo_310K", "w5c_mpnn3_apo_310K_metrics.tsv", "r2_metrics", "bb08_s1", False, True),
        # Catalytic TI MD
        ("w5c_mpnn3_ti_4h_rep1", root / "r2_md/wave5c_superstar_md/w5c_mpnn3_ti_4h_rep1", "w5c_mpnn3_ti_4h_rep1_metrics.tsv", "r2_metrics", "bb08_s1", True, False),
        ("w5c_res3_ti_4h_rep1", root / "r2_md/wave5c_superstar_md/w5c_res3_ti_4h_rep1", "w5c_res3_ti_4h_rep1_metrics.tsv", "r2_metrics", "bb08_s1", True, False),
        ("w5b_bb04_v04_ti_4h_rep1", root / "r2_md/wave5b_cat_md/w5b_bb04_v04_ti_4h_rep1", "w5b_bb04_v04_ti_4h_rep1_metrics.tsv", "r2_metrics", "bb04_v04", True, False),
        ("t5_r8_A0A016QLI0_478_ti_rep1", root / "r2_md/gpu0_h2_t5/t5_r8_A0A016QLI0_478_ti_rep1", "t5_r8_A0A016QLI0_478_ti_rep1_metrics.tsv", "r2_metrics", "t5_r8", True, False),
    ]
    for rid, rdir, ts_name, ts_kind, sfam, is_holo, comp_cvs in cloud_runs:
        dcd = rdir / f"{rid}.dcd"
        pdb = rdir / f"{rid}_solvated.pdb"
        tsv = rdir / ts_name
        if dcd.exists() and pdb.exists() and tsv.exists():
            movies[rid] = extract_md_movie(
                rid, rdir, dcd, pdb, tsv, ts_kind, sfam, is_holo,
                ref_core_coords=ref_cores.get(sfam), n_frames_target=22, compute_apo_cvs=comp_cvs,
            )
        else:
            print(f"[WARN] Missing MD files for {rid}: dcd={dcd.exists()} pdb={pdb.exists()} tsv={tsv.exists()}")

    return {
        "host": "cloud",
        "structures": structs,
        "movies": movies,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["work", "cloud"], required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--ref-cores", default="")
    args = ap.parse_args()

    if args.mode == "work":
        res = extract_work_part()
    else:
        res = extract_cloud_part(Path(args.ref_cores) if args.ref_cores else None)

    out_p = Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    txt = json.dumps(res, separators=(",", ":"), allow_nan=False)
    out_p.write_text(txt)
    print(f"Wrote {out_p} ({len(txt)/1024:.1f} KB), structs={len(res.get('structures', {}))}, movies={len(res.get('movies', {}))}")
    for mid, m in res.get("movies", {}).items():
        print(f"  movie {mid}: {m['n_movie_frames']}/{m['total_dcd_frames']} frames, ts_pts={m['timeseries']['n_pts']}/{m['timeseries']['n_total']}")


if __name__ == "__main__":
    main()
