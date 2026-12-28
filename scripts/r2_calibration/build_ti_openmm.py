#!/usr/bin/env python3
"""
Workstream B2: Surgical OpenMM Force/Exception Covalent Zwitterionic Tetrahedral Intermediate (TI) Builder.
Supports:
  - Stage B2-0 (--derive-params): Derives AM1-BCC partial charges via xtb 6.5.1 + antechamber (GAFF2)
    on capped neutral models (ACE-LYN-NME + ACE-ASN/ASH-NME, NZ-CG = 1.52 A), locks exact charge
    conservation against amber14/protein.ff14SB.xml, and saves ti_asn_params.json / ti_asp_params.json.
  - Stage B2-1: Oxyanion-hole OD1 vs OD2 disambiguation, attack-face R/S chirality measurement, and
    gentle pre-minimization pyramidalization (d(NZ-CG) = 1.65 A).
  - Stage B2-2: OpenMM System Force/Exception patch (HarmonicBondForce, HarmonicAngleForce,
    PeriodicTorsionForce zeroing sp2 CG/ND2/OD2 planarity, CustomTorsionForce chiral lock, and
    NonbondedForce charges, sp3 LJ, and BFS 1-2/1-3/1-4 exceptions).
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import tempfile
from collections import deque
from pathlib import Path
from typing import Any

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit


XTB_CMD = ["/opt/soft/schrodinger2024/run", "xtb"]
ANTECHAMBER_BIN = "<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/antechamber"
TLEAP_BIN = "<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/tleap"

LYS_MOD_BLOCK = ["CE", "HE2", "HE3", "NZ", "HZ2", "HZ3"]
ASN_MOD_BLOCK = ["CB", "HB2", "HB3", "CG", "OD1", "ND2", "HD21", "HD22"]
ASP_MOD_BLOCK = ["CB", "HB2", "HB3", "CG", "OD1", "OD2", "HD2"]

# Verified GAFF2 sp3 LJ parameters (sigma in nm, epsilon in kJ/mol)
TI_LJ_PARAMS = {
    "CG": (0.33997, 0.45773),
    "OD1": (0.29599, 0.87864),
    "NZ": (0.32500, 0.71128),
}


def compute_dihedral_rad(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    """Signed dihedral angle in radians [-pi, pi] for p0-p1-p2-p3."""
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = np.linalg.norm(b1)
    if b1_norm < 1e-9:
        return 0.0
    b1 = b1 / b1_norm
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1, v), w))
    return float(math.atan2(y, x))


def get_ff19sb_block_charges(variant: str) -> dict[str, dict[str, float]]:
    """Measure exact ff19SB (fallback ff14SB) partial charges for LYN and ASN/ASH modified side-chain blocks."""
    try:
        ff = app.ForceField("amber19/protein.ff19SB.xml")
    except Exception:
        ff = app.ForceField("amber14/protein.ff14SB.xml")
    asx_res = "ASN" if variant == "TI_ASN" else "ASH"

    def _template_charges(tmpl_name: str, keep_atoms: list[str]) -> dict[str, float]:
        tmpl = ff._templates[tmpl_name]
        out = {}
        for atom in tmpl.atoms:
            if atom.name in keep_atoms:
                out[atom.name] = float(atom.parameters["charge"])
        assert set(out.keys()) == set(keep_atoms), f"Missing atoms in {tmpl_name}: {set(keep_atoms) - set(out.keys())}"
        return out

    lys_q = _template_charges("LYN", LYS_MOD_BLOCK)
    asx_block = ASN_MOD_BLOCK if variant == "TI_ASN" else ASP_MOD_BLOCK
    asx_q = _template_charges(asx_res, asx_block)
    return {"lys": lys_q, "asx": asx_q}


get_ff14sb_block_charges = get_ff19sb_block_charges


def _build_capped_model_pdb(variant: str, work_dir: Path) -> tuple[Path, dict[str, int]]:
    """
    Use tleap to generate clean ACE-LYN-NME and ACE-ASN/ASH-NME, then place them in a physical
    sp3 tetrahedral TI geometry (NZ-CG = 1.52 A) and write combined PDB + CONECT.
    """
    asx_res = "ASN" if variant == "TI_ASN" else "ASH"
    lys_pdb = work_dir / "capped_lyn.pdb"
    asx_pdb = work_dir / f"capped_{asx_res.lower()}.pdb"

    leap_in = work_dir / "leap.in"
    leap_in.write_text(
        "source leaprc.protein.ff14SB\n"
        "m1 = sequence { ACE LYN NME }\n"
        f"savepdb m1 {lys_pdb}\n"
        f"m2 = sequence {{ ACE {asx_res} NME }}\n"
        f"savepdb m2 {asx_pdb}\n"
        "quit\n"
    )
    proc = subprocess.run([TLEAP_BIN, "-f", str(leap_in)], cwd=str(work_dir), capture_output=True, text=True)
    if proc.returncode != 0 or not lys_pdb.exists() or not asx_pdb.exists():
        raise RuntimeError(f"tleap failed: {proc.stdout}\n{proc.stderr}")

    pdb_lys = app.PDBFile(str(lys_pdb))
    pdb_asx = app.PDBFile(str(asx_pdb))

    pos_lys = np.array(pdb_lys.positions.value_in_unit(unit.angstrom))
    pos_asx = np.array(pdb_asx.positions.value_in_unit(unit.angstrom))

    # Build atom-name lookup for central residue (index 1)
    lys_atoms = list(list(pdb_lys.topology.residues())[1].atoms())
    asx_atoms = list(list(pdb_asx.topology.residues())[1].atoms())
    l_idx = {a.name: a.index for a in lys_atoms}
    a_idx = {a.name: a.index for a in asx_atoms}

    # Align Asx CG to origin, with CB along (-1, 0, 0), OD1/Xd2 forming tetrahedral cone along +x
    # Place Lys NZ at (+1.52, 0, 0) along +x with CE along (+2.5, +1.0, 0)
    cg_pos = pos_asx[a_idx["CG"]].copy()
    pos_asx -= cg_pos
    cb_vec = pos_asx[a_idx["CB"]]
    cb_dir = cb_vec / np.linalg.norm(cb_vec)

    # Rotate Asx so CB is along (-0.9428, 0, -0.3333)? Simpler: rotate Lys as rigid body so:
    # 1) NZ is at cg + 1.52 * u_attack (opposite to CB/OD1/Xd2 plane normal)
    # 2) CE-NZ points away from Asx
    od1_vec = pos_asx[a_idx["OD1"]]
    x_name = "ND2" if variant == "TI_ASN" else "OD2"
    x_vec = pos_asx[a_idx[x_name]]
    n_plane = np.cross(od1_vec - cb_vec, x_vec - cb_vec)
    n_plane /= np.linalg.norm(n_plane)
    # Choose attack direction opposite to the sp2 center bias -> tetrahedral sp3
    u_attack = n_plane

    # Shift CG by -0.25 A along u_attack? Better: keep Asx intact and push OD1/Xd2 slightly -u_attack
    pos_asx[a_idx["OD1"]] -= 0.25 * u_attack
    pos_asx[a_idx[x_name]] -= 0.25 * u_attack
    if variant == "TI_ASN":
        pos_asx[a_idx["HD21"]] -= 0.25 * u_attack
        pos_asx[a_idx["HD22"]] -= 0.25 * u_attack
    else:
        pos_asx[a_idx["HD2"]] -= 0.25 * u_attack

    # Rotate and translate Lys so NZ = 1.52 * u_attack and NZ->CE = u_attack + perpendicular
    nz_pos = pos_lys[l_idx["NZ"]].copy()
    ce_pos = pos_lys[l_idx["CE"]].copy()
    v_ce_nz = (nz_pos - ce_pos)
    v_ce_nz /= np.linalg.norm(v_ce_nz)
    # Rotation matrix aligning v_ce_nz -> -u_attack (so CE is at +u_attack side)
    target_v = -u_attack
    axis = np.cross(v_ce_nz, target_v)
    if np.linalg.norm(axis) > 1e-6:
        axis /= np.linalg.norm(axis)
        ang = math.acos(np.clip(np.dot(v_ce_nz, target_v), -1.0, 1.0))
        K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
        R = np.eye(3) + math.sin(ang) * K + (1.0 - math.cos(ang)) * (K @ K)
    else:
        R = np.eye(3)
    pos_lys = (pos_lys - nz_pos) @ R.T + (1.52 * u_attack)

    # Combine into one Topology + coordinates
    comb_top = app.Topology()
    atom_map: dict[tuple[str, int], app.topology.Atom] = {}
    comb_pos: list[np.ndarray] = []

    for label, top_src, pos_src, ch_id in [
        ("L", pdb_lys.topology, pos_lys, "A"),
        ("A", pdb_asx.topology, pos_asx, "B"),
    ]:
        ch = comb_top.addChain(ch_id)
        for res in top_src.residues():
            r_new = comb_top.addResidue(res.name, ch, res.id)
            for at in res.atoms():
                a_new = comb_top.addAtom(at.name, at.element, r_new)
                atom_map[(label, at.index)] = a_new
                comb_pos.append(pos_src[at.index])
        for a1, a2 in top_src.bonds():
            comb_top.addBond(atom_map[(label, a1.index)], atom_map[(label, a2.index)])

    nz_atom = atom_map[("L", l_idx["NZ"])]
    cg_atom = atom_map[("A", a_idx["CG"])]
    comb_top.addBond(nz_atom, cg_atom)

    model_pdb = work_dir / f"model_{variant.lower()}_init.pdb"
    with open(model_pdb, "w") as pf:
        app.PDBFile.writeFile(
            comb_top,
            np.asarray(comb_pos) * unit.angstrom,
            pf,
            keepIds=True,
        )
    idx_info = {
        "nz_1based": nz_atom.index + 1,
        "cg_1based": cg_atom.index + 1,
        "od1_1based": atom_map[("A", a_idx["OD1"])].index + 1,
        "x_1based": atom_map[("A", a_idx[x_name])].index + 1,
        "cb_1based": atom_map[("A", a_idx["CB"])].index + 1,
        "ce_1based": atom_map[("L", l_idx["CE"])].index + 1,
        "hz2_1based": atom_map[("L", l_idx["HZ2"])].index + 1,
        "hz3_1based": atom_map[("L", l_idx["HZ3"])].index + 1,
        "n_atoms": comb_top.getNumAtoms(),
    }
    return model_pdb, idx_info


def _write_xyz_from_pdb(pdb_path: Path, xyz_path: Path) -> list[tuple[str, int, str, str]]:
    """Write XYZ from PDB and return per-atom metadata [(atom_name, res_idx, resname, elem)]."""
    pdb = app.PDBFile(str(pdb_path))
    pos = np.array(pdb.positions.value_in_unit(unit.angstrom))
    meta = []
    lines = [str(pdb.topology.getNumAtoms()), f"Generated from {pdb_path.name}"]
    for at in pdb.topology.atoms():
        el = at.element.symbol
        x, y, z = pos[at.index]
        lines.append(f"{el:2s} {x:14.8f} {y:14.8f} {z:14.8f}")
        meta.append((at.name, at.residue.index, at.residue.name, el))
    xyz_path.write_text("\n".join(lines) + "\n")
    return meta


def _write_pdb_with_xyz_coords(template_pdb: Path, xyz_path: Path, out_pdb: Path) -> None:
    pdb = app.PDBFile(str(template_pdb))
    xyz_lines = xyz_path.read_text().strip().splitlines()
    n_at = int(xyz_lines[0].strip())
    assert n_at == pdb.topology.getNumAtoms()
    coords = []
    for line in xyz_lines[2 : 2 + n_at]:
        parts = line.split()
        coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
    with open(out_pdb, "w") as pf:
        app.PDBFile.writeFile(pdb.topology, np.asarray(coords) * unit.angstrom, pf, keepIds=True)


def _write_zwitterion_mol2(pdb_path: Path, mol2_path: Path, variant: str) -> None:
    """
    Write explicit Sybyl MOL2 for antechamber -fi mol2 -c bcc -nc 0 -at gaff2
    so zwitterionic NZ (N.4) and oxyanion OD1 (O.3/O.co2) have unambiguous bond orders.
    """
    pdb = app.PDBFile(str(pdb_path))
    pos = np.array(pdb.positions.value_in_unit(unit.angstrom))
    atoms = list(pdb.topology.atoms())
    bonds = list(pdb.topology.bonds())

    # Map central residue indices (res.index == 1 for LYS, == 4 for ASX)
    sybyl_types = {}
    for at in atoms:
        el = at.element.symbol
        rn = at.residue.name
        an = at.name
        if el == "H":
            sybyl_types[at.index] = "H"
        elif el == "N":
            if rn == "LYN" and an == "NZ":
                sybyl_types[at.index] = "N.4"
            elif rn == "ASN" and an == "ND2":
                sybyl_types[at.index] = "N.3"
            else:
                sybyl_types[at.index] = "N.am"
        elif el == "O":
            if rn in ("ASN", "ASH") and an == "OD1":
                sybyl_types[at.index] = "O.3"
            elif rn == "ASH" and an == "OD2":
                sybyl_types[at.index] = "O.3"
            else:
                sybyl_types[at.index] = "O.2"
        elif el == "C":
            if rn in ("ASN", "ASH") and an == "CG":
                sybyl_types[at.index] = "C.3"
            elif an == "C" or (rn == "ACE" and an == "C"):
                sybyl_types[at.index] = "C.2"
            else:
                sybyl_types[at.index] = "C.3"
        else:
            sybyl_types[at.index] = el

    bond_records = []
    for bi, (a1, a2) in enumerate(bonds, 1):
        t1 = sybyl_types[a1.index]
        t2 = sybyl_types[a2.index]
        if ("C.2" in (t1, t2)) and ("O.2" in (t1, t2)):
            bt = "2"
        elif ("C.2" in (t1, t2)) and ("N.am" in (t1, t2)):
            bt = "am"
        else:
            bt = "1"
        bond_records.append((bi, a1.index + 1, a2.index + 1, bt))

    lines = [
        "@<TRIPOS>MOLECULE",
        f"TI_{variant}",
        f" {len(atoms)} {len(bond_records)} {pdb.topology.getNumResidues()} 0 0",
        "SMALL",
        "NO_CHARGES",
        "",
        "@<TRIPOS>ATOM",
    ]
    for at in atoms:
        x, y, z = pos[at.index]
        lines.append(
            f"{at.index + 1:7d} {at.name:<6s} {x:10.4f} {y:10.4f} {z:10.4f} "
            f"{sybyl_types[at.index]:<6s} {at.residue.index + 1:4d} {at.residue.name:<4s} 0.0000"
        )
    lines.append("@<TRIPOS>BOND")
    for bi, i1, i2, bt in bond_records:
        lines.append(f"{bi:6d} {i1:5d} {i2:5d} {bt}")
    lines.append("@<TRIPOS>SUBSTRUCTURE")
    for res in pdb.topology.residues():
        first_idx = next(a.index + 1 for a in res.atoms())
        lines.append(f"{res.index + 1:5d} {res.name:<4s} {first_idx:6d} RESIDUE 1 A {res.name:<4s} 0 ROOT")
    mol2_path.write_text("\n".join(lines) + "\n")


def _parse_mol2_charges(mol2_path: Path) -> list[tuple[int, str, int, str, float]]:
    lines = mol2_path.read_text().splitlines()
    in_atom = False
    out = []
    for line in lines:
        s = line.strip()
        if s == "@<TRIPOS>ATOM":
            in_atom = True
            continue
        if s.startswith("@<TRIPOS>") and in_atom:
            break
        if in_atom and s:
            parts = s.split()
            out.append((int(parts[0]), parts[1], int(parts[6]), parts[7], float(parts[8])))
    return out


def _write_frag_mol2(
    pos: np.ndarray,
    atoms: list[app.topology.Atom],
    bonds: list[tuple[app.topology.Atom, app.topology.Atom]],
    keep_res_idxs: set[int],
    anchor_atom: app.topology.Atom,
    partner_atom: app.topology.Atom,
    cap_c_name: str,
    nc: int,
    out_mol2: Path,
) -> None:
    """Write single-charge (+1 or -1) capped fragment MOL2 from xtb-optimized dimer coordinates."""
    p_anc = pos[anchor_atom.index]
    p_par = pos[partner_atom.index]
    u = (p_par - p_anc) / max(float(np.linalg.norm(p_par - p_anc)), 1e-8)
    perp = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(u, perp)
    e1 /= max(float(np.linalg.norm(e1)), 1e-8)
    e2 = np.cross(u, e1)
    e2 /= max(float(np.linalg.norm(e2)), 1e-8)
    h_coords = [
        p_par + 1.09 * (0.333 * u + 0.943 * (math.cos(2 * math.pi * k / 3.0) * e1 + math.sin(2 * math.pi * k / 3.0) * e2))
        for k in range(3)
    ]

    sub_atoms = [a for a in atoms if a.residue.index in keep_res_idxs]
    id_map = {a.index: i + 1 for i, a in enumerate(sub_atoms)}
    cap_c_id = len(sub_atoms) + 1

    atom_lines = []
    for a in sub_atoms:
        x, y, z = pos[a.index]
        el = a.element.symbol
        if nc == 1 and a.name == "NZ":
            st = "N.4"
        elif nc == -1 and a.name == "OD1":
            st = "O.3"
        elif a.name == "C":
            st = "C.2"
        elif a.name == "O":
            st = "O.2"
        elif a.name == "N":
            st = "N.am"
        elif a.name == "ND2":
            st = "N.3"
        elif a.name == "OD2":
            st = "O.3"
        elif el == "C":
            st = "C.3"
        else:
            st = "H"
        atom_lines.append(f"{id_map[a.index]:5d} {a.name:<5s} {x:9.4f} {y:9.4f} {z:9.4f} {st:<5s} 1 {a.residue.name:<4s} 0.0")
    atom_lines.append(f"{cap_c_id:5d} {cap_c_name:<5s} {p_par[0]:9.4f} {p_par[1]:9.4f} {p_par[2]:9.4f} C.3   1 CAP  0.0")
    for k, hc in enumerate(h_coords, 1):
        atom_lines.append(f"{cap_c_id + k:5d} HC{k:<3d} {hc[0]:9.4f} {hc[1]:9.4f} {hc[2]:9.4f} H     1 CAP  0.0")

    b_recs = []
    for a1, a2 in bonds:
        if a1.index in id_map and a2.index in id_map:
            if {a1.index, a2.index} == {anchor_atom.index, partner_atom.index}:
                continue
            if "C" in (a1.name, a2.name) and "O" in (a1.name, a2.name):
                bt = "2"
            elif "C" in (a1.name, a2.name) and "N" in (a1.name, a2.name):
                bt = "am"
            else:
                bt = "1"
            b_recs.append((id_map[a1.index], id_map[a2.index], bt))
    b_recs.append((id_map[anchor_atom.index], cap_c_id, "1"))
    for k in range(1, 4):
        b_recs.append((cap_c_id, cap_c_id + k, "1"))

    mol2_lines = [
        "@<TRIPOS>MOLECULE",
        f"FRAG_{nc}",
        f" {len(atom_lines)} {len(b_recs)} 1 0 0",
        "SMALL",
        "NO_CHARGES",
        "",
        "@<TRIPOS>ATOM",
        *atom_lines,
        "@<TRIPOS>BOND",
        *[f"{bi:5d} {i1:4d} {i2:4d} {bt}" for bi, (i1, i2, bt) in enumerate(b_recs, 1)],
    ]
    out_mol2.write_text("\n".join(mol2_lines) + "\n")


def _write_lys_sidechain_pos_mol2(pos: np.ndarray, lys_res: app.topology.Residue, cg_pos: np.ndarray, out_mol2: Path) -> None:
    """Build clean propyl-methyl-ammonium (+1) fragment from xtb-optimized Lys sidechain (CB..HZ3 + CH3 cap)."""
    l_at = {a.name: a for a in lys_res.atoms()}
    keep_names = ["CB", "HB2", "HB3", "CG", "HG2", "HG3", "CD", "HD2", "HD3", "CE", "HE2", "HE3", "NZ", "HZ2", "HZ3"]
    sub_atoms = [l_at[nm] for nm in keep_names]
    p_cb = pos[l_at["CB"].index]
    p_ca = pos[l_at["CA"].index]
    u_ca = (p_ca - p_cb) / max(float(np.linalg.norm(p_ca - p_cb)), 1e-8)
    hb1_coord = p_cb + 1.09 * u_ca

    p_nz = pos[l_at["NZ"].index]
    u_cg = (cg_pos - p_nz) / max(float(np.linalg.norm(cg_pos - p_nz)), 1e-8)
    perp = np.array([1.0, 0.0, 0.0]) if abs(u_cg[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(u_cg, perp); e1 /= np.linalg.norm(e1)
    e2 = np.cross(u_cg, e1); e2 /= np.linalg.norm(e2)
    h_cg = [
        cg_pos + 1.09 * (0.333 * u_cg + 0.943 * (math.cos(2 * math.pi * k / 3.0) * e1 + math.sin(2 * math.pi * k / 3.0) * e2))
        for k in range(3)
    ]

    id_map = {nm: i + 1 for i, nm in enumerate(keep_names)}
    atom_lines = []
    for nm in keep_names:
        a = l_at[nm]
        x, y, z = pos[a.index]
        st = "N.4" if nm == "NZ" else ("C.3" if a.element.symbol == "C" else "H")
        atom_lines.append(f"{id_map[nm]:5d} {nm:<5s} {x:9.4f} {y:9.4f} {z:9.4f} {st:<5s} 1 LYN  0.0")
    hb1_id = len(atom_lines) + 1
    atom_lines.append(f"{hb1_id:5d} HB1   {hb1_coord[0]:9.4f} {hb1_coord[1]:9.4f} {hb1_coord[2]:9.4f} H     1 LYN  0.0")
    cm_id = len(atom_lines) + 1
    atom_lines.append(f"{cm_id:5d} CM    {cg_pos[0]:9.4f} {cg_pos[1]:9.4f} {cg_pos[2]:9.4f} C.3   1 LYN  0.0")
    for k, hc in enumerate(h_cg, 1):
        atom_lines.append(f"{cm_id + k:5d} HC{k:<3d} {hc[0]:9.4f} {hc[1]:9.4f} {hc[2]:9.4f} H     1 LYN  0.0")

    b_pairs = [
        ("CB", "HB2"), ("CB", "HB3"), ("CB", "CG"),
        ("CG", "HG2"), ("CG", "HG3"), ("CG", "CD"),
        ("CD", "HD2"), ("CD", "HD3"), ("CD", "CE"),
        ("CE", "HE2"), ("CE", "HE3"), ("CE", "NZ"),
        ("NZ", "HZ2"), ("NZ", "HZ3"),
    ]
    b_recs = [(id_map[u], id_map[v], "1") for u, v in b_pairs]
    b_recs.append((id_map["CB"], hb1_id, "1"))
    b_recs.append((id_map["NZ"], cm_id, "1"))
    for k in range(1, 4):
        b_recs.append((cm_id, cm_id + k, "1"))

    lines = [
        "@<TRIPOS>MOLECULE",
        "LYS_POS",
        f" {len(atom_lines)} {len(b_recs)} 1 0 0",
        "SMALL",
        "NO_CHARGES",
        "",
        "@<TRIPOS>ATOM",
        *atom_lines,
        "@<TRIPOS>BOND",
        *[f"{bi:5d} {i1:4d} {i2:4d} {bt}" for bi, (i1, i2, bt) in enumerate(b_recs, 1)],
    ]
    out_mol2.write_text("\n".join(lines) + "\n")


def derive_ti_params(variant: str, out_json: Path) -> dict[str, Any]:
    """
    Run Stage B2-0 (xtb 6.5.1 ALPB-water opt + 2-fragment antechamber AM1-BCC) and save charge-locked JSON.
    Using (+1) Lys sidechain and (-1) Asx oxyanion fragments prevents gas-phase AM1 zwitterion collapse.
    """
    assert variant in ("TI_ASN", "TI_ASP")
    with tempfile.TemporaryDirectory(prefix=f"derive_{variant.lower()}_") as tmp_str:
        wdir = Path(tmp_str)
        model_pdb, idx_info = _build_capped_model_pdb(variant, wdir)
        xyz_in = wdir / "model.xyz"
        _write_xyz_from_pdb(model_pdb, xyz_in)

        x_bond_target = 1.46 if variant == "TI_ASN" else 1.43
        xtb_inp = wdir / "xtb_opt.inp"
        xtb_inp.write_text(
            "$constrain\n"
            "  force constant=0.5\n"
            f"  distance: {idx_info['nz_1based']},{idx_info['cg_1based']},1.52\n"
            f"  distance: {idx_info['cg_1based']},{idx_info['od1_1based']},1.30\n"
            f"  distance: {idx_info['cg_1based']},{idx_info['x_1based']},{x_bond_target:.2f}\n"
            f"  distance: {idx_info['nz_1based']},{idx_info['hz2_1based']},1.02\n"
            f"  distance: {idx_info['nz_1based']},{idx_info['hz3_1based']},1.02\n"
            "$end\n"
        )
        cmd_xtb = XTB_CMD + [
            str(xyz_in),
            "--gfn", "2",
            "--alpb", "water",
            "--chrg", "0",
            "--uhf", "0",
            "--opt", "normal",
            "--input", str(xtb_inp),
        ]
        p_xtb = subprocess.run(cmd_xtb, cwd=str(wdir), capture_output=True, text=True)
        xtb_opt_xyz = wdir / "xtbopt.xyz"
        if p_xtb.returncode != 0 or not xtb_opt_xyz.exists():
            raise RuntimeError(f"xtb opt failed for {variant}:\n{p_xtb.stdout}\n{p_xtb.stderr}")

        opt_pdb = wdir / "model_opt.pdb"
        _write_pdb_with_xyz_coords(model_pdb, xtb_opt_xyz, opt_pdb)

        pdb_opt = app.PDBFile(str(opt_pdb))
        pos_opt = np.array(pdb_opt.positions.value_in_unit(unit.angstrom))
        atoms_opt = list(pdb_opt.topology.atoms())
        bonds_opt = list(pdb_opt.topology.bonds())
        l_res = list(pdb_opt.topology.residues())[1]
        a_res = list(pdb_opt.topology.residues())[4]
        l_at = {a.name: a for a in l_res.atoms()}
        a_at = {a.name: a for a in a_res.atoms()}

        lys_mol2 = wdir / "frag_lys.mol2"
        asx_mol2 = wdir / "frag_asx.mol2"
        lys_bcc = wdir / "frag_lys_bcc.mol2"
        asx_bcc = wdir / "frag_asx_bcc.mol2"

        _write_lys_sidechain_pos_mol2(pos_opt, l_res, pos_opt[a_at["CG"].index], lys_mol2)
        _write_frag_mol2(pos_opt, atoms_opt, bonds_opt, {3, 4, 5}, a_at["CG"], l_at["NZ"], "NM", -1, asx_mol2)

        for fin, fout, nc in [(lys_mol2, lys_bcc, 1), (asx_mol2, asx_bcc, -1)]:
            cmd_ac = [
                ANTECHAMBER_BIN,
                "-i", str(fin), "-fi", "mol2",
                "-o", str(fout), "-fo", "mol2",
                "-c", "bcc", "-nc", str(nc), "-at", "gaff2",
                "-ek", "qm_theory='AM1', maxcyc=0",
                "-pf", "y",
            ]
            p_ac = subprocess.run(cmd_ac, cwd=str(wdir), capture_output=True, text=True)
            if p_ac.returncode != 0 or not fout.exists():
                raise RuntimeError(f"antechamber failed for {variant} ({fin.name}):\n{p_ac.stdout}\n{p_ac.stderr}")

        parsed_l = _parse_mol2_charges(lys_bcc)
        parsed_a = _parse_mol2_charges(asx_bcc)
        raw_lys = {name: q for _, name, _, _, q in parsed_l if name in LYS_MOD_BLOCK}
        asx_block = ASN_MOD_BLOCK if variant == "TI_ASN" else ASP_MOD_BLOCK
        raw_asx = {name: q for _, name, _, _, q in parsed_a if name in asx_block}

        assert set(raw_lys.keys()) == set(LYS_MOD_BLOCK), f"Missing Lys BCC atoms: {raw_lys}"
        assert set(raw_asx.keys()) == set(asx_block), f"Missing Asx BCC atoms: {raw_asx}"

        ref_ff = get_ff14sb_block_charges(variant)
        q_ref = sum(ref_ff["lys"].values()) + sum(ref_ff["asx"].values())
        q_bcc_sum = sum(raw_lys.values()) + sum(raw_asx.values())
        delta = (q_ref - q_bcc_sum) / 2.0
        assert abs(delta) < 0.15, f"Charge shift |delta|={abs(delta):.4f} >= 0.15 e for {variant}"

        locked_lys = dict(raw_lys)
        locked_asx = dict(raw_asx)
        locked_lys["CE"] += delta
        locked_asx["CB"] += delta

        q_locked_sum = sum(locked_lys.values()) + sum(locked_asx.values())
        assert abs(q_locked_sum - q_ref) < 1e-6, f"Charge mismatch: {q_locked_sum} vs {q_ref}"
        assert -0.95 <= locked_asx["OD1"] <= -0.70, f"q(OD1)={locked_asx['OD1']} out of [-0.95, -0.70]"
        assert 0.55 <= locked_asx["CG"] <= 0.95, f"q(CG)={locked_asx['CG']} out of [0.55, 0.95]"
        for hz in ("HZ2", "HZ3"):
            assert 0.25 <= locked_lys[hz] <= 0.55, f"q({hz})={locked_lys[hz]} out of [0.25, 0.55]"
        q_lys_grp = sum(locked_lys.values())
        assert q_lys_grp >= 0.40, f"q(Lys_block)={q_lys_grp} < +0.40e"

        payload = {
            "variant": variant,
            "method": "xtb_6.5.1_gfn2_alpb_water + 2frag_antechamber_am1bcc_gaff2",
            "q_ref_ff14SB_block_sum": round(q_ref, 6),
            "q_bcc_raw_sum": round(q_bcc_sum, 6),
            "delta_shift_per_anchor": round(delta, 6),
            "q_locked_sum": round(q_locked_sum, 6),
            "q_lys_block": round(q_lys_grp, 6),
            "lys_charges": {k: round(v, 6) for k, v in locked_lys.items()},
            "asx_charges": {k: round(v, 6) for k, v in locked_asx.items()},
            "ff14sb_ref_lys": {k: round(v, 6) for k, v in ref_ff["lys"].items()},
            "ff14sb_ref_asx": {k: round(v, 6) for k, v in ref_ff["asx"].items()},
        }
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(payload, indent=2) + "\n")
        return payload


def load_ti_params(variant: str, params_dir: Path) -> dict[str, Any]:
    base_var = "TI_ASN" if "ASN" in variant else "TI_ASP"
    # Auto-detect DFT-ESP / IPolQ params if generated by Coder-Work
    dft_bundle = params_dir / "ti_dft_esp_params.json"
    if dft_bundle.exists():
        raw = json.loads(dft_bundle.read_text())
        variants_map = raw.get("variants", raw)
        cand_keys = (
            ("TI_ASN_5H", "TI_ASN") if base_var == "TI_ASN"
            else (("TI_ASP_3H", "TI_ASP_4H", "TI_ASP") if "3H" in variant else ("TI_ASP_4H", "TI_ASP"))
        )
        for key in cand_keys:
            entry = variants_map.get(key)
            if isinstance(entry, dict):
                blk = entry.get("ff19sb_conserved_md_block", entry)
                if "lys_charges" in blk and "asx_charges" in blk:
                    payload = dict(blk)
                    payload["_source_file"] = f"{dft_bundle}#variants.{key}"
                    return payload
        if "lys_charges" in raw and "asx_charges" in raw and raw.get("variant", "").startswith(base_var):
            raw["_source_file"] = str(dft_bundle)
            return raw

    dft_single = params_dir / f"{base_var.lower()}_dft_esp_params.json"
    if dft_single.exists():
        payload = json.loads(dft_single.read_text())
        payload["_source_file"] = str(dft_single)
        return payload

    fname = "ti_asn_params.json" if base_var == "TI_ASN" else "ti_asp_params.json"
    p = params_dir / fname
    if not p.exists():
        raise FileNotFoundError(f"Missing TI parameter JSON {p}. Run --derive-params first.")
    payload = json.loads(p.read_text())
    payload["_source_file"] = str(p)
    return payload


def _find_res_atoms(topology: app.Topology, chain_id: str, res_id: str) -> tuple[app.topology.Residue, dict[str, app.topology.Atom]]:
    for ch in topology.chains():
        if ch.id == chain_id:
            for res in ch.residues():
                if res.id == res_id:
                    return res, {a.name: a for a in res.atoms()}
    raise KeyError(f"Residue {chain_id}:{res_id} not found in topology")


def precondition_ti_geometry(
    modeller: app.Modeller,
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
) -> dict[str, Any]:
    """
    Stage B2-1:
      1) Verify OD1 vs OD2 oxyanion-hole orientation in ASH (TI_ASP); swap OD1/OD2 if OD1 faces Glu.
      2) Record physical attack-face chiral_sign = +1 if dihedral(CB, OD1, Xd2, NZ) >= 0 else -1.
      3) Gentle pre-minimization pyramidalization (CG +0.25 A -> NZ, OD1/Xd2 -0.20 A, NZ -> 1.65 A from CG).
    Returns metadata dict including chiral_sign and od1_swapped.
    """
    top = modeller.topology
    pos = np.array(modeller.positions.value_in_unit(unit.angstrom))

    _, lys_at = _find_res_atoms(top, lys_loc[0], lys_loc[1])
    asx_res, asx_at = _find_res_atoms(top, asx_loc[0], asx_loc[1])
    _, glu_at = _find_res_atoms(top, glu_loc[0], glu_loc[1])

    lys_hz_names = sorted(n for n in lys_at if n.startswith("HZ"))
    assert len(lys_hz_names) == 2, f"Expected 2 HZ atoms on LYN, got {lys_hz_names} in {list(lys_at.keys())}"
    ash_hd_name = next((n for n in asx_at if n.startswith("HD")), "HD2")

    glu_ox_names = [n for n in ("OE1", "OE2", "OD1", "OD2") if n in glu_at]
    glu_ox_coords = [pos[glu_at[n].index] for n in glu_ox_names]

    # Protein heavy H-bond donor N/O atoms (excluding Asx itself and Glu)
    donor_coords = []
    for at in top.atoms():
        if at.residue.index in (asx_at["CG"].residue.index, glu_at["CA"].residue.index):
            continue
        if at.element.symbol in ("N", "O") and at.residue.name != "HOH":
            donor_coords.append(pos[at.index])
    donor_arr = np.asarray(donor_coords) if donor_coords else np.zeros((0, 3))

    od1_swapped = False
    is_asn = "ASN" in variant
    x_name = "ND2" if is_asn else "OD2"
    p_cg = pos[asx_at["CG"].index].copy()
    p_nz = pos[lys_at["NZ"].index].copy()
    d_init = float(np.linalg.norm(p_nz - p_cg))

    od1_swapped = False
    d_xd2_nz = float(np.linalg.norm(pos[asx_at[x_name].index] - p_nz))
    # Only consider OD1/OD2 swap on non-covalent Michaelis starts where OD2 is NOT sitting on NZ
    if (not is_asn) and d_init >= 2.0 and d_xd2_nz >= 1.8:
        p_od1 = pos[asx_at["OD1"].index].copy()
        p_od2 = pos[asx_at["OD2"].index].copy()
        d_od1_glu = min(float(np.linalg.norm(p_od1 - g)) for g in glu_ox_coords)
        d_od2_glu = min(float(np.linalg.norm(p_od2 - g)) for g in glu_ox_coords)
        n_don_od1 = int(np.sum(np.linalg.norm(donor_arr - p_od1, axis=1) < 3.5)) if len(donor_arr) else 0
        n_don_od2 = int(np.sum(np.linalg.norm(donor_arr - p_od2, axis=1) < 3.5)) if len(donor_arr) else 0

        if (d_od1_glu < d_od2_glu - 0.15) or (abs(d_od1_glu - d_od2_glu) <= 0.01 and n_don_od2 > n_don_od1):
            pos[asx_at["OD1"].index] = p_od2
            pos[asx_at["OD2"].index] = p_od1
            if ash_hd_name in asx_at:
                nearest_glu = min(glu_ox_coords, key=lambda g: float(np.linalg.norm(g - p_od1)))
                v_hd = nearest_glu - p_od1
                n_hd = float(np.linalg.norm(v_hd))
                u_hd = (v_hd / n_hd) if n_hd > 1e-6 else np.array([1.0, 0.0, 0.0])
                pos[asx_at[ash_hd_name].index] = p_od1 + 0.98 * u_hd
            od1_swapped = True

    if d_init < 2.0:
        # Crystal isopeptide start (4MLI / 2WW8 / 9MXW): PDBFixer rebuilt XD2 overlapping NZ!
        # Construct exact sp3 tetrahedron around CG preserving CB, crystal OD1 direction, and attack face.
        p_cb = pos[asx_at["CB"].index].copy()
        p_od1_orig = pos[asx_at["OD1"].index].copy()
        u_cb = (p_cb - p_cg); u_cb /= max(float(np.linalg.norm(u_cb)), 1e-8)
        u_nz = (p_nz - p_cg); u_nz /= max(float(np.linalg.norm(u_nz)), 1e-8)
        u_od1 = (p_od1_orig - p_cg); u_od1 /= max(float(np.linalg.norm(u_od1)), 1e-8)

        # Ideal 4th tetrahedral vertex u_xd2 = -(u_cb + u_nz + u_od1), then refine u_od1 orthogonalized if needed
        # First keep u_nz toward NZ at 1.52 A, keep u_od1 in crystal carbonyl hemisphere (109.5 deg from u_cb+u_nz bisector)
        sum_3 = u_cb + u_nz + u_od1
        if float(np.linalg.norm(sum_3)) < 0.2:
            # Degenerate planar: nudge u_od1 slightly out of plane toward Glu-opposite hemisphere
            n_pl = np.cross(u_cb, u_nz); n_pl /= max(float(np.linalg.norm(n_pl)), 1e-8)
            # Pick sign keeping OD1 closer to its original position
            if np.dot(n_pl, p_od1_orig - p_cg) < 0:
                n_pl = -n_pl
            u_od1 = u_od1 + 0.35 * n_pl
            u_od1 /= float(np.linalg.norm(u_od1))
            sum_3 = u_cb + u_nz + u_od1

        u_xd2 = -sum_3 / float(np.linalg.norm(sum_3))
        # Also nudge CG slightly along -u_xd2 if planar, keeping CB fixed, or directly place OD1/XD2/NZ cleanly:
        b_len_xd2 = 1.46 if is_asn else 1.43
        pos[asx_at["OD1"].index] = p_cg + 1.30 * u_od1
        pos[asx_at[x_name].index] = p_cg + b_len_xd2 * u_xd2
        new_nz = p_cg + 1.52 * u_nz
        shift_nz = new_nz - p_nz
        for nm in ["NZ", *lys_hz_names]:
            pos[lys_at[nm].index] += shift_nz

        # Place XD2 hydrogens cleanly at tetrahedral bond angles (109.5 deg from CG-XD2)
        u_back = -u_xd2
        perp = np.array([1.0, 0.0, 0.0]) if abs(u_back[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(u_back, perp); e1 /= float(np.linalg.norm(e1))
        e2 = np.cross(u_back, e1); e2 /= float(np.linalg.norm(e2))
        p_xd2 = pos[asx_at[x_name].index]
        if is_asn:
            for k_i, hnm in enumerate(("HD21", "HD22")):
                ang = k_i * (2.0 * math.pi / 3.0)
                dir_h = (-0.333 * u_xd2) + 0.943 * (math.cos(ang) * e1 + math.sin(ang) * e2)
                pos[asx_at[hnm].index] = p_xd2 + 1.01 * dir_h
        else:
            # Point HD2 toward nearest Glu carboxylate O on the tetrahedral cone
            nearest_glu = min(glu_ox_coords, key=lambda g: float(np.linalg.norm(g - p_xd2)))
            v_g = nearest_glu - p_xd2
            v_perp = v_g - np.dot(v_g, u_xd2) * u_xd2
            if float(np.linalg.norm(v_perp)) < 1e-4:
                v_perp = e1
            else:
                v_perp /= float(np.linalg.norm(v_perp))
            pos[asx_at[ash_hd_name].index] = p_xd2 + 0.98 * ((-0.333 * u_xd2) + 0.943 * v_perp)

        omega_0 = compute_dihedral_rad(
            pos[asx_at["CB"].index],
            pos[asx_at["OD1"].index],
            pos[asx_at[x_name].index],
            pos[asx_at["CG"].index],
        )
        chiral_sign = 1 if omega_0 >= 0.0 else -1
    else:
        # Non-covalent Michaelis start: gentle pyramidalization (tetrahedral lift if NZ approach is shallow/in-plane)
        p_cb = pos[asx_at["CB"].index].copy()
        p_od1 = pos[asx_at["OD1"].index].copy()
        p_xd2 = pos[asx_at[x_name].index].copy()
        n_pl = np.cross(p_od1 - p_cb, p_xd2 - p_od1)
        n_pl_norm = float(np.linalg.norm(n_pl))
        n_pl = (n_pl / n_pl_norm) if n_pl_norm > 1e-8 else np.array([0.0, 0.0, 1.0])
        h_plane = float(np.dot(p_nz - p_cg, n_pl))

        u_raw = (p_nz - p_cg) / max(d_init, 1e-6)
        u_od1 = (p_od1 - p_cg) / max(float(np.linalg.norm(p_od1 - p_cg)), 1e-6)
        u_xd2 = (p_xd2 - p_cg) / max(float(np.linalg.norm(p_xd2 - p_cg)), 1e-6)
        u_cb = (p_cb - p_cg) / max(float(np.linalg.norm(p_cb - p_cg)), 1e-6)
        ang_od1 = math.degrees(math.acos(np.clip(float(np.dot(u_raw, u_od1)), -1.0, 1.0)))
        ang_xd2 = math.degrees(math.acos(np.clip(float(np.dot(u_raw, u_xd2)), -1.0, 1.0)))

        shallow_approach = (abs(h_plane) < 1.0) or (min(ang_od1, ang_xd2) < 50.0)
        if shallow_approach:
            if abs(h_plane) >= 0.3:
                face_sign = 1.0 if h_plane >= 0.0 else -1.0
            else:
                lys_res_idx = lys_at["NZ"].residue.index
                asx_res_idx = asx_at["CG"].residue.index
                other_heavy = np.asarray([
                    pos[at.index] for at in top.atoms()
                    if at.residue.index not in (lys_res_idx, asx_res_idx)
                    and at.residue.name != "HOH"
                    and at.element is not None and at.element.symbol != "H"
                ])
                if len(other_heavy):
                    c_pos = float(np.min(np.linalg.norm(other_heavy - (p_cg + 1.65 * n_pl), axis=1)))
                    c_neg = float(np.min(np.linalg.norm(other_heavy - (p_cg - 1.65 * n_pl), axis=1)))
                    face_sign = 1.0 if c_pos >= c_neg else -1.0
                else:
                    face_sign = 1.0 if h_plane >= 0.0 else -1.0
            n_face = face_sign * n_pl
            u = n_face - 0.15 * u_cb
            u /= max(float(np.linalg.norm(u)), 1e-8)
        else:
            u = u_raw

        pos[asx_at["CG"].index] += 0.25 * u
        pos[asx_at["OD1"].index] -= 0.20 * u
        pos[asx_at[x_name].index] -= 0.20 * u
        if is_asn:
            pos[asx_at["HD21"].index] -= 0.20 * u
            pos[asx_at["HD22"].index] -= 0.20 * u
        else:
            pos[asx_at[ash_hd_name].index] -= 0.20 * u

        new_cg = pos[asx_at["CG"].index]
        new_nz = new_cg + 1.65 * u
        shift_nz = new_nz - pos[lys_at["NZ"].index]
        for nm in ["NZ", *lys_hz_names]:
            pos[lys_at[nm].index] += shift_nz
        if shallow_approach:
            for nm in ["CE", *(n for n in lys_at if n.startswith("HE"))]:
                if nm in lys_at:
                    pos[lys_at[nm].index] += 0.67 * shift_nz
            for nm in ["CD", *(n for n in lys_at if n.startswith("HD"))]:
                if nm in lys_at:
                    pos[lys_at[nm].index] += 0.33 * shift_nz
            d_nz_od1 = float(np.linalg.norm(pos[lys_at["NZ"].index] - pos[asx_at["OD1"].index]))
            d_nz_xd2 = float(np.linalg.norm(pos[lys_at["NZ"].index] - pos[asx_at[x_name].index]))
            assert d_nz_od1 >= 2.2 and d_nz_xd2 >= 2.2, (
                f"Precond shallow TI clash: d(NZ,OD1)={d_nz_od1:.2f}, d(NZ,{x_name})={d_nz_xd2:.2f}"
            )
            omega_0 = compute_dihedral_rad(
                pos[asx_at["CB"].index],
                pos[asx_at["OD1"].index],
                pos[asx_at[x_name].index],
                pos[lys_at["NZ"].index],
            )
        else:
            omega_0 = compute_dihedral_rad(
                pos[asx_at["CB"].index],
                pos[asx_at["OD1"].index],
                pos[asx_at[x_name].index],
                p_nz,
            )
        chiral_sign = 1 if omega_0 >= 0.0 else -1

    pos_nm = pos / 10.0
    modeller.positions = [openmm.Vec3(float(r[0]), float(r[1]), float(r[2])) for r in pos_nm] * unit.nanometer
    return {
        "variant": variant,
        "od1_swapped": od1_swapped,
        "omega0_deg": round(math.degrees(omega_0), 3),
        "chiral_sign": chiral_sign,
        "d_nz_cg_initial_A": round(d_init, 3),
        "d_nz_cg_precond_A": round(float(np.linalg.norm(pos[lys_at["NZ"].index] - pos[asx_at["CG"].index])), 3),
    }


def patch_system_for_ti(
    topology: app.Topology,
    system: openmm.System,
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    chiral_sign: int,
    params_dir: Path,
) -> dict[str, Any]:
    """
    Stage B2-2: Surgical OpenMM System Force/Exception Patch for covalent zwitterionic TI.
    Mutates `system` in-place and returns verification metrics.
    """
    base_var = "TI_ASN" if "ASN" in variant else "TI_ASP"
    ti_params = load_ti_params(variant, params_dir)

    lys_res, lys_at = _find_res_atoms(topology, lys_loc[0], lys_loc[1])
    asx_res, asx_at = _find_res_atoms(topology, asx_loc[0], asx_loc[1])
    x_name = "ND2" if base_var == "TI_ASN" else "OD2"

    lys_hz_names = sorted(n for n in lys_at if n.startswith("HZ"))
    assert len(lys_hz_names) == 2, f"Expected 2 HZ atoms on LYN, got {lys_hz_names}"
    nz = lys_at["NZ"].index
    ce = lys_at["CE"].index
    hz2 = lys_at[lys_hz_names[0]].index
    hz3 = lys_at[lys_hz_names[1]].index
    cg = asx_at["CG"].index
    cb = asx_at["CB"].index
    od1 = asx_at["OD1"].index
    xd2 = asx_at[x_name].index

    # Locate forces
    bond_force = None
    angle_force = None
    torsion_force = None
    nb_force = None
    for f in system.getForces():
        if isinstance(f, openmm.HarmonicBondForce):
            bond_force = f
        elif isinstance(f, openmm.HarmonicAngleForce):
            angle_force = f
        elif isinstance(f, openmm.PeriodicTorsionForce):
            torsion_force = f
        elif isinstance(f, openmm.NonbondedForce):
            nb_force = f
    assert bond_force and angle_force and torsion_force and nb_force

    # 1. HarmonicBondForce
    bond_map = {}
    for bi in range(bond_force.getNumBonds()):
        i1, i2, _, _ = bond_force.getBondParameters(bi)
        bond_map[(min(i1, i2), max(i1, i2))] = bi

    def _set_or_add_bond(i1: int, i2: int, r0_nm: float, k_kj: float) -> None:
        key = (min(i1, i2), max(i1, i2))
        if key in bond_map:
            bond_force.setBondParameters(bond_map[key], i1, i2, r0_nm, k_kj)
        else:
            bond_force.addBond(i1, i2, r0_nm, k_kj)

    _set_or_add_bond(nz, cg, 0.1520, 267776.0)
    _set_or_add_bond(cg, od1, 0.1300, 376560.0)
    if base_var == "TI_ASN":
        _set_or_add_bond(cg, xd2, 0.1460, 284512.0)
    else:
        _set_or_add_bond(cg, xd2, 0.1430, 267776.0)
    _set_or_add_bond(cg, cb, 0.1530, 259408.0)
    _set_or_add_bond(nz, ce, 0.1490, 282002.0)

    # 2. HarmonicAngleForce: zero existing angles centered on CG, NZ, (and ND2 for TI_ASN)
    zero_centers = {cg, nz}
    if base_var == "TI_ASN":
        zero_centers.add(xd2)
    zeroed_angles = 0
    for ai in range(angle_force.getNumAngles()):
        p1, p2, p3, th0, k = angle_force.getAngleParameters(ai)
        if p2 in zero_centers:
            angle_force.setAngleParameters(ai, p1, p2, p3, th0, 0.0)
            zeroed_angles += 1

    deg2rad = math.pi / 180.0
    k_cg = 585.8
    cg_angles = [
        (cb, od1, 110.5, k_cg),
        (cb, xd2, 108.5, k_cg),
        (cb, nz, 108.5, k_cg),
        (od1, xd2, 109.5 if base_var == "TI_ASN" else 112.0, 335.0 if base_var == "TI_ASN" else k_cg),
        (od1, nz, 109.5, k_cg),
        (xd2, nz, 107.5, k_cg),
    ]
    for p1, p3, ang_deg, k_ang in cg_angles:
        angle_force.addAngle(p1, cg, p3, ang_deg * deg2rad, k_ang)

    k_nz = 418.4
    for p1, p3, ang_deg in [
        (ce, cg, 113.5),
        (cg, hz2, 109.5),
        (cg, hz3, 109.5),
        (ce, hz2, 109.5),
        (ce, hz3, 109.5),
        (hz2, hz3, 107.5),
    ]:
        angle_force.addAngle(p1, nz, p3, ang_deg * deg2rad, k_nz)

    if base_var == "TI_ASN":
        hd21 = asx_at["HD21"].index
        hd22 = asx_at["HD22"].index
        k_nd2 = 334.7
        angle_force.addAngle(cg, xd2, hd21, 109.5 * deg2rad, k_nd2)
        angle_force.addAngle(cg, xd2, hd22, 109.5 * deg2rad, k_nd2)
        angle_force.addAngle(hd21, xd2, hd22, 107.0 * deg2rad, k_nd2)

    # 3. PeriodicTorsionForce: zero EVERY existing torsion containing (CG, OD1) or (CG, Xd2)
    zeroed_torsions = 0
    for ti in range(torsion_force.getNumTorsions()):
        p1, p2, p3, p4, per, phase, k = torsion_force.getTorsionParameters(ti)
        aset = {p1, p2, p3, p4}
        if ({cg, od1} <= aset) or ({cg, xd2} <= aset):
            torsion_force.setTorsionParameters(ti, p1, p2, p3, p4, per, phase, 0.0)
            zeroed_torsions += 1

    # Verify zero residual sp2 improper/planarity k on CG
    max_cg_sp2_k = 0.0
    for ti in range(torsion_force.getNumTorsions()):
        p1, p2, p3, p4, _, _, k = torsion_force.getTorsionParameters(ti)
        aset = {p1, p2, p3, p4}
        if ({cg, od1} <= aset) or ({cg, xd2} <= aset):
            max_cg_sp2_k = max(max_cg_sp2_k, abs(k.value_in_unit(unit.kilojoules_per_mole)))
    assert max_cg_sp2_k == 0.0, f"Residual sp2 torsion k={max_cg_sp2_k} != 0.0"

    # Add standard GAFF2 sp3 3-fold proper torsions across NZ-CG
    for a_l in (ce, hz2, hz3):
        for a_a in (cb, od1, xd2):
            torsion_force.addTorsion(a_l, nz, cg, a_a, 3, 0.0, 0.65)

    # For TI_ASP (ASH), preserve tetrahedral sp3 hydroxyl orientation on OD2-HD2 so HD2 cannot collapse toward OD1
    if base_var == "TI_ASP":
        hd_name = next((n for n in asx_at if n.startswith("HD")), "HD2")
        hd_idx = asx_at[hd_name].index
        torsion_force.addTorsion(od1, cg, xd2, hd_idx, 1, math.pi, 15.0)
        torsion_force.addTorsion(nz, cg, xd2, hd_idx, 3, 0.0, 1.5)
    else:
        hd21 = asx_at["HD21"].index
        hd22 = asx_at["HD22"].index
        for a_a in (cb, od1, nz):
            for h_d in (hd21, hd22):
                torsion_force.addTorsion(a_a, cg, xd2, h_d, 3, 0.0, 0.65)

    # 4. Chiral-retention CustomTorsionForce on (CB, OD1, Xd2, CG) where ideal tetrahedral improper = +/-35.26 deg
    theta0 = chiral_sign * 0.6154
    chiral_force = openmm.CustomTorsionForce(
        "0.5*k_chiral*dtheta^2; dtheta = atan2(sin(theta - theta0), cos(theta - theta0))"
    )
    chiral_force.addGlobalParameter("k_chiral", 83.68)
    chiral_force.addGlobalParameter("theta0", theta0)
    chiral_force.addTorsion(cb, od1, xd2, cg, [])
    system.addForce(chiral_force)

    # 5. NonbondedForce: update charges, sp3 LJ, and BFS 1-2/1-3/1-4 exceptions
    lys_name_map = {"HZ2": lys_hz_names[0], "HZ3": lys_hz_names[1]}
    for aname, q_val in ti_params["lys_charges"].items():
        actual_name = lys_name_map.get(aname, aname)
        idx = lys_at[actual_name].index
        _, sig, eps = nb_force.getParticleParameters(idx)
        if aname in TI_LJ_PARAMS:
            sig, eps = TI_LJ_PARAMS[aname]
        nb_force.setParticleParameters(idx, q_val, sig, eps)

    ash_hd_name = next((n for n in asx_at if n.startswith("HD") and base_var == "TI_ASP"), "HD2")
    for aname, q_val in ti_params["asx_charges"].items():
        actual_name = ash_hd_name if (base_var == "TI_ASP" and aname == "HD2") else aname
        idx = asx_at[actual_name].index
        _, sig, eps = nb_force.getParticleParameters(idx)
        if aname in TI_LJ_PARAMS:
            sig, eps = TI_LJ_PARAMS[aname]
        nb_force.setParticleParameters(idx, q_val, sig, eps)

    # Build patched bond graph for BFS shortest-path 1-2/1-3/1-4 across (Lys, Asx)
    adj: dict[int, list[int]] = {}
    for a1, a2 in topology.bonds():
        adj.setdefault(a1.index, []).append(a2.index)
        adj.setdefault(a2.index, []).append(a1.index)
    adj.setdefault(nz, []).append(cg)
    adj.setdefault(cg, []).append(nz)

    lys_indices = [a.index for a in lys_res.atoms()]
    asx_indices = set(a.index for a in asx_res.atoms())

    n_exc_before = nb_force.getNumExceptions()
    n_12 = 0
    n_13 = 0
    n_14 = 0

    for u in lys_indices:
        dist = {u: 0}
        q = deque([u])
        while q:
            cur = q.popleft()
            if dist[cur] >= 3:
                continue
            for nxt in adj.get(cur, []):
                if nxt not in dist:
                    dist[nxt] = dist[cur] + 1
                    q.append(nxt)
        for v in asx_indices:
            d = dist.get(v)
            if d in (1, 2):
                nb_force.addException(u, v, 0.0, 0.1, 0.0, replace=True)
                if d == 1:
                    n_12 += 1
                else:
                    n_13 += 1
            elif d == 3:
                q_u, sig_u, eps_u = nb_force.getParticleParameters(u)
                q_v, sig_v, eps_v = nb_force.getParticleParameters(v)
                # Use attenuated zwitterion junction 1-4 scaling (SCEE=2.5, sig_14>=0.25 nm) so HZ+/HD+ do not collapse OD1-CG-NZ
                q_prod = (q_u.value_in_unit(unit.elementary_charge) * q_v.value_in_unit(unit.elementary_charge)) / 2.5
                sig_uv = max(0.25, 0.5 * (sig_u.value_in_unit(unit.nanometer) + sig_v.value_in_unit(unit.nanometer)))
                eps_uv = max(0.15, 0.5 * math.sqrt(
                    eps_u.value_in_unit(unit.kilojoules_per_mole) * eps_v.value_in_unit(unit.kilojoules_per_mole)
                ))
                nb_force.addException(u, v, q_prod, sig_uv, eps_uv, replace=True)
                n_14 += 1

    n_exc_after = nb_force.getNumExceptions()
    exc_delta = n_exc_after - n_exc_before
    expected_delta = 24 if base_var == "TI_ASN" else 23
    assert exc_delta == expected_delta, f"Exception delta {exc_delta} != {expected_delta} (1-2={n_12}, 1-3={n_13}, 1-4={n_14})"

    # Also attenuate intra-ASN/ASH 1-4 (OD1/CB -- HD21/HD22 or HD2) with SCEE=2.5 & sig>=0.25 nm so H does not collapse onto OD1
    intra_h_atoms = (asx_at["HD21"].index, asx_at["HD22"].index) if base_var == "TI_ASN" else (asx_at["HD2"].index,)
    for u in (od1, cb):
        q_u, sig_u, eps_u = nb_force.getParticleParameters(u)
        for v in intra_h_atoms:
            q_v, sig_v, eps_v = nb_force.getParticleParameters(v)
            q_prod = (q_u.value_in_unit(unit.elementary_charge) * q_v.value_in_unit(unit.elementary_charge)) / 2.5
            sig_uv = max(0.25, 0.5 * (sig_u.value_in_unit(unit.nanometer) + sig_v.value_in_unit(unit.nanometer)))
            eps_uv = max(0.15, 0.5 * math.sqrt(
                eps_u.value_in_unit(unit.kilojoules_per_mole) * eps_v.value_in_unit(unit.kilojoules_per_mole)
            ))
            nb_force.addException(u, v, q_prod, sig_uv, eps_uv, replace=True)

    # Net charge check across entire system
    total_q = sum(
        nb_force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
        for i in range(nb_force.getNumParticles())
    )
    assert abs(total_q - round(total_q)) < 1e-4 and round(total_q) == 0, f"System net charge={total_q}"

    return {
        "variant": variant,
        "params_source": ti_params.get("_source_file", "unknown"),
        "exc_delta": exc_delta,
        "n_12": n_12,
        "n_13": n_13,
        "n_14": n_14,
        "total_system_charge_e": round(total_q, 6),
        "zeroed_angles": zeroed_angles,
        "zeroed_torsions": zeroed_torsions,
        "max_cg_sp2_k": max_cg_sp2_k,
        "theta0_rad": round(theta0, 4),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Stage B2-0 TI Parameter Derivation & Helper")
    ap.add_argument("--derive-params", action="store_true")
    ap.add_argument("--out-dir", type=Path, default=Path(__file__).resolve().parent)
    args = ap.parse_args()

    if args.derive_params:
        for var, fname in [("TI_ASN", "ti_asn_params.json"), ("TI_ASP", "ti_asp_params.json")]:
            p = args.out_dir / fname
            res = derive_ti_params(var, p)
            print(f"[DERIVED] {var} -> {p} | q_locked={res['q_locked_sum']} (delta={res['delta_shift_per_anchor']})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
