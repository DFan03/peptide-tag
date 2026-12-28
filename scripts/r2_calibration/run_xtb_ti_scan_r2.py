#!/usr/bin/env python3
"""
Workstream C (Round 2, MASTER_SPEC v2.1 LOCKED):
xtb 6.5.1 (First-Shell QM + 14 A MM Electrostatic Embedding with M1->M2 Charge Shift) TI-Seeded Scan.

Implements:
  - Deterministic first-shell cluster carver (3.5 A heavy-atom cutoff from S_triad, OPC M-site stripping,
    1.09 A H_link caps, frozen CA/CB + H_link anchors, automated even-electron parity gate).
  - Electrostatic embedding via xtb 6.5.1 $embedding (interface=orca, pcharge file, equivalent to --pcem)
    using a 14.0 A residue-complete ff19SB+OPC (or TIP3P for R1 snapshots) MM point-charge environment
    with standard M1->M2 link-atom charge zeroing & redistribution across C_alpha--C_beta / backbone cuts
    (ZERO --alpb implicit solvent).
  - Anchors semiempirical GFN2-xTB reaction paths on the closed-shell neutral gem-diol (TI_ASP_4H, Q=0)
    or neutral diaminoalkanol (TI_ASN_5H / TI_ASN, Q=0) intermediate so GFN2-xTB never collapses
    zwitterionic geometries.
  - Exports mm_pcem.json + cluster metadata so run_gpu4pyscf_sp_r2.py evaluates wB97X-D3BJ/def2-TZVP
    with pyscf.qmmm.mm_charge using the identical QM zone and M1->M2 MM point-charge embedding.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np


XTB_CMD = ["/opt/soft/schrodinger2024/run", "xtb"]
HARTREE_TO_KCAL = 627.509474
FF19_CHARGES_PATH = Path(__file__).resolve().parent / "ff19sb_opc_charges.json"

ATOMIC_Z = {
    "H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "P": 15, "SE": 34,
}

BACKBONE_HEAVY = {"N", "CA", "C", "O", "OXT"}
BACKBONE_ALL = {"N", "H", "H1", "H2", "H3", "CA", "HA", "HA2", "HA3", "C", "O", "OXT"}

# OPC water virtual-site weights from amber19/opc.xml
OPC_VSITE_W1 = 0.7045587810585758
OPC_VSITE_W2 = 0.1477206094707121


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / max(n, 1e-12)


def load_ff19sb_opc_charges(json_path: Path = FF19_CHARGES_PATH) -> dict[str, Any]:
    if not json_path.exists():
        raise FileNotFoundError(f"Missing Amber ff19SB/OPC charge table: {json_path}")
    return json.loads(json_path.read_text())


def parse_pdb_atoms_full(pdb_path: Path) -> list[dict[str, Any]]:
    """
    Parse ATOM/HETATM records preserving water/ion and OPC virtual sites (M/MW/EPW)
    with explicit flags so QM carving strips virtual sites while MM embedding keeps OPC charges.
    """
    atoms: list[dict[str, Any]] = []
    for line in pdb_path.read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        aname = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21].strip() or "_"
        resseq = line[22:26].strip()
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        elem = line[76:78].strip().upper()
        if not elem:
            alpha = re.sub(r"[^A-Za-z]", "", aname)
            elem = alpha[0].upper() if alpha else "X"
        is_vsite = aname in ("M", "MW", "EPW", "LP") or elem in ("M", "EP", "X")
        is_ion = resname in ("NA", "CL", "K", "MG", "ZN", "NA+", "CL-")
        atoms.append({
            "idx": len(atoms),
            "serial": int(line[6:11]) if line[6:11].strip().isdigit() else len(atoms) + 1,
            "name": aname,
            "resname": resname,
            "chain": chain,
            "resseq": resseq,
            "res_uid": (chain, resseq, resname),
            "coord": np.array([x, y, z], dtype=float),
            "elem": elem,
            "is_vsite": is_vsite,
            "is_ion": is_ion,
        })
    return atoms


def parse_pdb_atoms(pdb_path: Path) -> list[dict[str, Any]]:
    """Parse ATOM/HETATM records from PDB, stripping virtual sites (M / EPW / X) and ions."""
    full = parse_pdb_atoms_full(pdb_path)
    kept: list[dict[str, Any]] = []
    for a in full:
        if a["is_vsite"] or a["is_ion"]:
            continue
        b = dict(a)
        b["orig_full_idx"] = a["idx"]
        b["idx"] = len(kept)
        kept.append(b)
    return kept


def infer_covalent_bonds(atoms: list[dict[str, Any]], extra_pair: tuple[int, int] | None = None) -> dict[int, set[int]]:
    """Build covalent bond adjacency list using element-pair distance cutoffs + peptide bonds."""
    adj: dict[int, set[int]] = defaultdict(set)
    coords = np.array([a["coord"] for a in atoms])

    by_res: dict[tuple[str, str, str], list[int]] = defaultdict(list)
    res_order_by_chain: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    for a in atoms:
        if a.get("is_vsite") or a.get("is_ion"):
            continue
        uid = a["res_uid"]
        if uid not in by_res:
            res_order_by_chain[a["chain"]].append(uid)
        by_res[uid].append(a["idx"])

    def _bonded(i: int, j: int, d: float) -> bool:
        e1, e2 = atoms[i]["elem"], atoms[j]["elem"]
        if "H" in (e1, e2):
            return d <= 1.25 and not (e1 == "H" and e2 == "H")
        if "S" in (e1, e2):
            return d <= 2.15
        return d <= 1.95

    for uid, idxs in by_res.items():
        m = len(idxs)
        for ii in range(m):
            ai = idxs[ii]
            for jj in range(ii + 1, m):
                aj = idxs[jj]
                d = float(np.linalg.norm(coords[ai] - coords[aj]))
                if _bonded(ai, aj, d):
                    adj[ai].add(aj)
                    adj[aj].add(ai)

    for ch, uids in res_order_by_chain.items():
        for k in range(len(uids) - 1):
            r1 = {atoms[i]["name"]: i for i in by_res[uids[k]]}
            r2 = {atoms[i]["name"]: i for i in by_res[uids[k + 1]]}
            if "C" in r1 and "N" in r2:
                d = float(np.linalg.norm(coords[r1["C"]] - coords[r2["N"]]))
                if d <= 1.75:
                    adj[r1["C"]].add(r2["N"])
                    adj[r2["N"]].add(r1["C"])

    if extra_pair is not None:
        u, v = extra_pair
        adj[u].add(v)
        adj[v].add(u)
    return adj


def resolve_amber_resname(resname: str, atom_names: set[str], prot_db: dict[str, dict[str, float]]) -> str:
    """Resolve PDB residue name + hydrogens to exact Amber ff19SB residue template."""
    base = resname.upper()
    if base == "HIS":
        has_hd1 = "HD1" in atom_names
        has_he2 = "HE2" in atom_names
        if has_hd1 and has_he2:
            base = "HIP"
        elif has_hd1:
            base = "HID"
        else:
            base = "HIE"
    elif base == "LYS":
        base = "LYS" if "HZ1" in atom_names else "LYN"
    elif base == "ASP":
        base = "ASH" if ("HD2" in atom_names or "HD1" in atom_names) else "ASP"
    elif base == "GLU":
        base = "GLH" if ("HE2" in atom_names or "HE1" in atom_names) else "GLU"
    elif base == "CYS":
        base = "CYS" if "HG" in atom_names else "CYX"

    is_nterm = ("H2" in atom_names) and (("H1" in atom_names) or ("H3" in atom_names) or ("H" in atom_names))
    if is_nterm:
        if ("N" + base) in prot_db:
            return "N" + base
        fb_n = {"ASH": "NASP", "GLH": "NGLU", "LYN": "NLYS"}.get(base)
        if fb_n and fb_n in prot_db:
            return fb_n
    if "OXT" in atom_names:
        if ("C" + base) in prot_db:
            return "C" + base
        fb_c = {"ASH": "CASP", "GLH": "CGLU", "LYN": "CLYS"}.get(base)
        if fb_c and fb_c in prot_db:
            return fb_c
    if base in prot_db:
        return base
    raise KeyError(f"Cannot resolve Amber ff19SB template for {resname} (base={base}, atoms={sorted(atom_names)})")


def _build_triad_neutral_or_3h(
    atoms: list[dict[str, Any]],
    by_res: dict[tuple[str, str], list[dict[str, Any]]],
    adj: dict[int, set[int]],
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
) -> tuple[list[dict[str, Any]], dict[int, set[int]], dict[str, Any]]:
    """
    Prepare exact triad protonation & geometry:
      - TI_ASP_4H (Q=0): neutral gem-diol anchor R-NH-C(OH)2-R' + Glu-COOH (4 labile H)
      - TI_ASN / TI_ASN_5H (Q=0): neutral diaminoalkanol anchor R-NH-C(OH)(NH2)-R' + Glu-COOH (5 labile H)
      - TI_ASP_3H (Q=-1): anionic triad R-NH2+-C(O-)(OH)-R' + Glu-COO- (3 labile H, diagnostic only)
    Works seamlessly on both TI MD snapshots and resting MC MD snapshots (e.g. 4mli_holo_snap*).
    """
    norm_var = "TI_ASN_5H" if variant in ("TI_ASN", "TI_ASN_5H") else variant

    def _get(loc: tuple[str, str], name: str) -> dict[str, Any]:
        for a in by_res[loc]:
            if a["name"] == name:
                return a
        raise KeyError(f"Atom {loc}.{name} not found")

    lys_nz = _get(lys_loc, "NZ")
    lys_ce = _get(lys_loc, "CE")
    asx_cg = _get(asx_loc, "CG")
    asx_cb = _get(asx_loc, "CB")
    asx_od1 = _get(asx_loc, "OD1")
    x_name = "ND2" if norm_var == "TI_ASN_5H" else "OD2"
    asx_xd2 = _get(asx_loc, x_name)

    glu_resname = by_res[glu_loc][0]["resname"]
    glu_o_names = ("OD1", "OD2") if glu_resname in ("ASP", "ASH") else ("OE1", "OE2")
    glu_o1 = _get(glu_loc, glu_o_names[0])
    glu_o2 = _get(glu_loc, glu_o_names[1])
    glu_c = _get(glu_loc, "CG" if glu_resname in ("ASP", "ASH") else "CD")

    # Find current labile H on Lys NZ, Asx OD1/XD2, Glu OE1/OE2
    lys_hz_atoms = sorted(
        [a for a in by_res[lys_loc] if a["elem"] == "H" and a["idx"] in adj[lys_nz["idx"]]],
        key=lambda x: x["name"],
    )
    od1_h_atoms = [a for a in by_res[asx_loc] if a["elem"] == "H" and a["idx"] in adj[asx_od1["idx"]]]
    xd2_h_atoms = [a for a in by_res[asx_loc] if a["elem"] == "H" and a["idx"] in adj[asx_xd2["idx"]]]
    glu_h_atoms = [
        a for a in by_res[glu_loc]
        if a["elem"] == "H" and (a["idx"] in adj[glu_o1["idx"]] or a["idx"] in adj[glu_o2["idx"]])
    ]

    # Gentle pre-pyramidalization if input is a resting MC snapshot (d(NZ-CG) > 2.2 A)
    d_nz_cg_in = float(np.linalg.norm(lys_nz["coord"] - asx_cg["coord"]))
    if d_nz_cg_in > 2.2:
        u_att = _unit(lys_nz["coord"] - asx_cg["coord"])
        asx_cg["coord"] = asx_cg["coord"] + 0.25 * u_att
        asx_od1["coord"] = asx_od1["coord"] - 0.15 * u_att
        asx_xd2["coord"] = asx_xd2["coord"] - 0.15 * u_att

    # Choose Glu OE closest to Asx XD2 / Lys NZ as shuttle O (glu_oe_near) and the other as glu_oe_far
    d1 = float(np.linalg.norm(glu_o1["coord"] - asx_xd2["coord"])) + float(np.linalg.norm(glu_o1["coord"] - lys_nz["coord"]))
    d2 = float(np.linalg.norm(glu_o2["coord"] - asx_xd2["coord"])) + float(np.linalg.norm(glu_o2["coord"] - lys_nz["coord"]))
    glu_near, glu_far = (glu_o1, glu_o2) if d1 <= d2 else (glu_o2, glu_o1)

    removed_old_idxs: set[int] = set()
    added_h_specs: list[dict[str, Any]] = []

    def _add_h(res_atom: dict[str, Any], name: str, coord: np.ndarray, parent_idx: int) -> dict[str, Any]:
        spec = {
            "idx": len(atoms) + len(added_h_specs),
            "serial": 90000 + len(added_h_specs),
            "name": name,
            "resname": res_atom["resname"],
            "chain": res_atom["chain"],
            "resseq": res_atom["resseq"],
            "res_uid": res_atom["res_uid"],
            "coord": np.asarray(coord, dtype=float),
            "elem": "H",
            "is_vsite": False,
            "is_ion": False,
            "synthetic_triad_h": True,
            "parent_idx": parent_idx,
        }
        added_h_specs.append(spec)
        return spec

    # Sort Lys HZ by distance to Asx CG/OD1 so we keep the HZ pointing furthest from OD1/CG for neutral NH
    lys_hz_sorted = sorted(
        lys_hz_atoms,
        key=lambda a: float(np.linalg.norm(a["coord"] - asx_od1["coord"])),
        reverse=True,
    )

    triad_roles: dict[str, Any] = {
        "norm_variant": norm_var,
        "input_d_nz_cg_A": round(d_nz_cg_in, 3),
        "glu_near_old_idx": glu_near["idx"],
        "glu_far_old_idx": glu_far["idx"],
    }

    if norm_var in ("TI_ASP_4H", "TI_ASN_5H"):
        # 1. Lys NZ: exactly 1 H (neutral amine R-NH-C...)
        assert len(lys_hz_sorted) >= 1, "No HZ atom found on Lys NZ"
        hz_keep = lys_hz_sorted[0]
        for extra_hz in lys_hz_sorted[1:]:
            removed_old_idxs.add(extra_hz["idx"])
        triad_roles["lys_hz_keep_old"] = [hz_keep["idx"]]

        # 2. Asx OD1: 1 H (gem-diol / diaminoalkanol -OH) pointing roughly toward Glu/away from CG-CB
        if len(od1_h_atoms) == 1:
            h_od1 = od1_h_atoms[0]
            triad_roles["asx_hod1_old"] = h_od1["idx"]
        else:
            for extra in od1_h_atoms[1:]:
                removed_old_idxs.add(extra["idx"])
            if len(od1_h_atoms) == 0:
                dir_od1 = _unit(0.7 * _unit(glu_far["coord"] - asx_od1["coord"]) + 0.3 * _unit(asx_od1["coord"] - asx_cg["coord"]))
                h_od1 = _add_h(asx_od1, "HD1", asx_od1["coord"] + 0.98 * dir_od1, asx_od1["idx"])
                triad_roles["asx_hod1_old"] = h_od1["idx"]

        # 3. Asx OD2 (1 H) or ND2 (2 H)
        if norm_var == "TI_ASP_4H":
            if len(xd2_h_atoms) >= 1:
                for extra in xd2_h_atoms[1:]:
                    removed_old_idxs.add(extra["idx"])
                triad_roles["asx_hxd2_old"] = [xd2_h_atoms[0]["idx"]]
            else:
                dir_xd2 = _unit(_unit(glu_near["coord"] - asx_xd2["coord"]) + 0.2 * _unit(asx_xd2["coord"] - asx_cg["coord"]))
                h_xd2 = _add_h(asx_xd2, "HD2", asx_xd2["coord"] + 0.98 * dir_xd2, asx_xd2["idx"])
                triad_roles["asx_hxd2_old"] = [h_xd2["idx"]]
        else:
            assert len(xd2_h_atoms) == 2, f"Expected 2 H on Asn ND2, got {len(xd2_h_atoms)}"
            triad_roles["asx_hxd2_old"] = [a["idx"] for a in xd2_h_atoms]

        # 4. Glu COOH: strictly CONDITIONAL syn-COOH check (Spec v2.1 Fix 1)
        #    Keep MD HE2 untouched if present AND syn (d_syn <= 2.65 A) AND d_reach <= 2.80 A.
        #    Only re-place HE2 onto glu_near (glu_o_donor) in the syn (Z) plane if missing, anti, or unreachable.
        he2_replaced = False
        pre_c0_d_syn = None
        pre_c0_d_reach = None
        if len(glu_h_atoms) >= 1:
            def _h_reach(ha: dict[str, Any]) -> float:
                return min(
                    float(np.linalg.norm(lys_nz["coord"] - ha["coord"])),
                    float(np.linalg.norm(asx_xd2["coord"] - ha["coord"])),
                )
            glu_h_sorted = sorted(glu_h_atoms, key=_h_reach)
            h0 = glu_h_sorted[0]
            for extra in glu_h_sorted[1:]:
                removed_old_idxs.add(extra["idx"])
            d_o1 = float(np.linalg.norm(glu_o1["coord"] - h0["coord"]))
            d_o2 = float(np.linalg.norm(glu_o2["coord"] - h0["coord"]))
            o_host, o_other = (glu_o1, glu_o2) if d_o1 <= d_o2 else (glu_o2, glu_o1)
            pre_c0_d_syn = float(np.linalg.norm(o_other["coord"] - h0["coord"]))
            pre_c0_d_reach = _h_reach(h0)
            if pre_c0_d_syn <= 2.65 and pre_c0_d_reach <= 2.80:
                triad_roles["glu_he2_old"] = h0["idx"]
            else:
                removed_old_idxs.add(h0["idx"])
                he2_replaced = True
        else:
            he2_replaced = True

        if he2_replaced:
            u_co = _unit(glu_near["coord"] - glu_c["coord"])
            v_oo = glu_far["coord"] - glu_near["coord"]
            v_inplane = v_oo - float(np.dot(v_oo, u_co)) * u_co
            if float(np.linalg.norm(v_inplane)) < 1e-6:
                v_inplane = asx_xd2["coord"] - glu_near["coord"]
            u_inplane = _unit(v_inplane)
            u_syn_plane = math.cos(math.radians(72.0)) * u_co + math.sin(math.radians(72.0)) * u_inplane
            mid_target = 0.5 * (lys_nz["coord"] + asx_xd2["coord"])
            u_mid = _unit(mid_target - glu_near["coord"])
            dir_he2 = _unit(0.7 * u_syn_plane + 0.3 * u_mid)
            h_he2 = _add_h(glu_near, "HE2", glu_near["coord"] + 0.98 * dir_he2, glu_near["idx"])
            triad_roles["glu_he2_old"] = h_he2["idx"]
        triad_roles["he2_replaced"] = he2_replaced
        triad_roles["pre_c0_d_syn_A"] = round(pre_c0_d_syn, 3) if pre_c0_d_syn is not None else None
        triad_roles["pre_c0_d_reach_A"] = round(pre_c0_d_reach, 3) if pre_c0_d_reach is not None else None
    else:
        # TI_ASP_3H (Q=-1): 2 H on Lys NZ, 0 H on OD1, 1 H on OD2, 0 H on Glu
        assert len(lys_hz_sorted) >= 2
        for extra_hz in lys_hz_sorted[2:]:
            removed_old_idxs.add(extra_hz["idx"])
        triad_roles["lys_hz_keep_old"] = [a["idx"] for a in lys_hz_sorted[:2]]
        for h in od1_h_atoms:
            removed_old_idxs.add(h["idx"])
        for h in glu_h_atoms:
            removed_old_idxs.add(h["idx"])
        triad_roles["asx_hod1_old"] = None
        triad_roles["glu_he2_old"] = None
        if len(xd2_h_atoms) >= 1:
            for extra in xd2_h_atoms[1:]:
                removed_old_idxs.add(extra["idx"])
            triad_roles["asx_hxd2_old"] = [xd2_h_atoms[0]["idx"]]
        else:
            dir_xd2 = _unit(_unit(glu_near["coord"] - asx_xd2["coord"]) + 0.2 * _unit(asx_xd2["coord"] - asx_cg["coord"]))
            h_xd2 = _add_h(asx_xd2, "HD2", asx_xd2["coord"] + 0.98 * dir_xd2, asx_xd2["idx"])
            triad_roles["asx_hxd2_old"] = [h_xd2["idx"]]

    triad_roles["removed_old_idxs"] = removed_old_idxs
    for spec in added_h_specs:
        p = spec["parent_idx"]
        idx = len(atoms)
        spec["idx"] = idx
        atoms.append(spec)
        adj[p].add(idx)
        adj[idx].add(p)
        by_res[(spec["chain"], spec["resseq"])].append(spec)

    return atoms, adj, triad_roles


def build_mm_pcem_environment(
    pdb_path: Path,
    atoms_qm_space: list[dict[str, Any]],
    kept_qm_old_idxs: set[int],
    removed_qm_old_idxs: set[int],
    adj_qm_space: dict[int, set[int]],
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
    mm_cutoff_A: float = 14.0,
) -> dict[str, Any]:
    """
    Build a 14.0 A residue-complete ff19SB + OPC (or TIP3P for R1 snapshots) MM point-charge
    environment around the QM cluster, applying standard M1->M2 link-atom charge zeroing &
    redistribution across every QM-MM severed bond.
    """
    ff_data = load_ff19sb_opc_charges()
    prot_db = ff_data["protein_residues"]
    water_ions = ff_data["water_ions"]
    tip3p_hoh = ff_data["tip3p_hoh"]

    full_atoms = parse_pdb_atoms_full(pdb_path)
    # Map QM atoms and removed triad protons back to full_atoms indices
    qm_full_idxs = {
        atoms_qm_space[i]["orig_full_idx"]
        for i in kept_qm_old_idxs
        if not atoms_qm_space[i].get("synthetic_triad_h", False)
    }
    removed_full_idxs = {
        atoms_qm_space[i]["orig_full_idx"]
        for i in removed_qm_old_idxs
        if not atoms_qm_space[i].get("synthetic_triad_h", False)
    }
    excluded_qm_old_idxs = kept_qm_old_idxs | removed_qm_old_idxs
    excluded_full_idxs = qm_full_idxs | removed_full_idxs
    qm_heavy_coords = np.array(
        [atoms_qm_space[i]["coord"] for i in sorted(kept_qm_old_idxs) if atoms_qm_space[i]["elem"] != "H"]
    )

    # Group full_atoms by residue uid
    res_atoms_full: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    res_order: list[tuple[str, str, str]] = []
    for a in full_atoms:
        uid = a["res_uid"]
        if uid not in res_atoms_full:
            res_order.append(uid)
        res_atoms_full[uid].append(a)

    # Assign native ff19SB / OPC / TIP3P charge to every atom in full_atoms
    full_charges = np.zeros(len(full_atoms), dtype=float)
    synth_opc_vsites: list[dict[str, Any]] = []
    water_model_used = "NONE"

    # Triad backbone MM template override for neutral 4H/5H states
    norm_var = "TI_ASN_5H" if variant in ("TI_ASN", "TI_ASN_5H") else variant
    glu_is_asp = any(a["resname"].upper() in ("ASP", "ASH") for a in full_atoms if (a["chain"], a["resseq"]) == glu_loc)
    triad_locs = {
        lys_loc: "LYN",
        asx_loc: "ASN" if norm_var == "TI_ASN_5H" else "ASH",
        glu_loc: ("ASH" if glu_is_asp else "GLH") if norm_var in ("TI_ASP_4H", "TI_ASN_5H") else ("ASP" if glu_is_asp else "GLU"),
    }
    triad_assigned_templates: dict[str, str] = {}

    res_min_dist: dict[tuple[str, str, str], float] = {}
    for uid in res_order:
        ratoms = res_atoms_full[uid]
        rname = ratoms[0]["resname"].upper()
        loc = (uid[0], uid[1])

        rcoords = np.array([a["coord"] for a in ratoms if not a["is_vsite"]])
        if len(rcoords) == 0:
            res_min_dist[uid] = 999.0
        else:
            res_min_dist[uid] = float(np.min(np.linalg.norm(rcoords[:, None, :] - qm_heavy_coords[None, :, :], axis=2)))

        if rname == "HOH":
            # Exclude bulk MM waters too close (< 3.8 A) to QM heavy atoms (no MM LJ wall in static pcem)
            if res_min_dist[uid] < 3.8:
                res_min_dist[uid] = 999.0
                continue
            by_nm = {a["name"]: a for a in ratoms}
            has_m = any(a["is_vsite"] for a in ratoms)
            if has_m:
                water_model_used = "OPC"
                opc_q = water_ions["HOH"]["atoms"]
                for a in ratoms:
                    nm = "M" if a["is_vsite"] else a["name"]
                    full_charges[a["idx"]] = float(opc_q[nm])
            elif "O" in by_nm and "H1" in by_nm and "H2" in by_nm:
                d_oh = float(np.linalg.norm(by_nm["O"]["coord"] - by_nm["H1"]["coord"]))
                if d_oh < 0.91:
                    water_model_used = "OPC_reconstructed_M"
                    opc_q = water_ions["HOH"]["atoms"]
                    full_charges[by_nm["O"]["idx"]] = float(opc_q["O"])
                    full_charges[by_nm["H1"]["idx"]] = float(opc_q["H1"])
                    full_charges[by_nm["H2"]["idx"]] = float(opc_q["H2"])
                    m_coord = (
                        OPC_VSITE_W1 * by_nm["O"]["coord"]
                        + OPC_VSITE_W2 * by_nm["H1"]["coord"]
                        + OPC_VSITE_W2 * by_nm["H2"]["coord"]
                    )
                    synth_opc_vsites.append({"uid": uid, "coord": m_coord, "charge": float(opc_q["M"])})
                else:
                    water_model_used = "TIP3P_R1_snapshot"
                    full_charges[by_nm["O"]["idx"]] = float(tip3p_hoh["O"])
                    full_charges[by_nm["H1"]["idx"]] = float(tip3p_hoh["H1"])
                    full_charges[by_nm["H2"]["idx"]] = float(tip3p_hoh["H2"])
            continue

        if rname in ("NA", "NA+", "CL", "CL-", "K", "K+", "MG", "ZN"):
            # Exclude transient bulk counterions from static pcem to prevent bare 1/r Coulomb traps
            res_min_dist[uid] = 999.0
            continue

        at_names = {a["name"] for a in ratoms}
        amber_rn = resolve_amber_resname(rname, at_names, prot_db)
        if loc in triad_locs:
            # Use neutral/TI triad backbone charges for triad residues
            cand = triad_locs[loc]
            if amber_rn.startswith("N") and ("N" + cand) in prot_db:
                amber_rn = "N" + cand
            elif amber_rn.startswith("C") and ("C" + cand) in prot_db:
                amber_rn = "C" + cand
            else:
                amber_rn = cand
            triad_assigned_templates[f"{loc[0]}:{loc[1]}"] = amber_rn
        q_tmpl = prot_db[amber_rn]
        for a in ratoms:
            if a["idx"] in excluded_full_idxs:
                continue
            if loc in triad_locs and a["name"] not in q_tmpl:
                # Extra proton from MC PDB (e.g., LYS.HZ1 on neutral LYN triad) is not in MM shell
                continue
            if a["name"] in q_tmpl:
                full_charges[a["idx"]] = float(q_tmpl[a["name"]])
            elif a["name"] == "H" and "H1" in q_tmpl:
                full_charges[a["idx"]] = float(q_tmpl["H1"])
            elif a["name"] == "H1" and amber_rn == "NPRO" and "H2" in q_tmpl:
                full_charges[a["idx"]] = float(q_tmpl["H2"])
            elif a["name"] in ("H1", "H2", "H3") and "H" in q_tmpl:
                full_charges[a["idx"]] = float(q_tmpl["H"])
            else:
                raise KeyError(f"Atom {a['name']} missing in Amber template {amber_rn} ({uid})")

    # Build adjacency in full_atoms space for M1->M2 neighbor detection
    full_to_qmspace = {
        atoms_qm_space[i]["orig_full_idx"]: i
        for i in range(len(atoms_qm_space))
        if not atoms_qm_space[i].get("synthetic_triad_h", False)
    }
    qmspace_to_full = {v: k for k, v in full_to_qmspace.items()}

    # Select whole residues/waters/ions within mm_cutoff_A
    active_mm_full: set[int] = set()
    active_uids: set[tuple[str, str, str]] = set()
    for uid in res_order:
        if res_min_dist[uid] <= mm_cutoff_A:
            active_uids.add(uid)
            for a in res_atoms_full[uid]:
                if a["idx"] not in excluded_full_idxs:
                    active_mm_full.add(a["idx"])

    # Identify all M1 atoms (MM heavy atoms covalently bonded to any QM atom) and their M2 MM neighbors
    m1_to_m2_full: dict[int, list[int]] = {}
    for q_idx in sorted(kept_qm_old_idxs):
        if atoms_qm_space[q_idx].get("synthetic_triad_h", False):
            continue
        for nbr in sorted(adj_qm_space[q_idx]):
            if nbr not in excluded_qm_old_idxs and not atoms_qm_space[nbr].get("synthetic_triad_h", False):
                m1_f = qmspace_to_full[nbr]
                if m1_f in m1_to_m2_full:
                    continue
                m2_list = []
                for nbr2 in sorted(adj_qm_space[nbr]):
                    if nbr2 not in excluded_qm_old_idxs and not atoms_qm_space[nbr2].get("synthetic_triad_h", False):
                        m2_f = qmspace_to_full[nbr2]
                        if m2_f != m1_f:
                            m2_list.append(m2_f)
                assert len(m2_list) >= 1, f"M1 atom {full_atoms[m1_f]} has 0 MM M2 neighbors!"
                m1_to_m2_full[m1_f] = m2_list
                active_mm_full.add(m1_f)
                for m2_f in m2_list:
                    active_mm_full.add(m2_f)

    # Record before-shift charge sum over active MM atoms + reconstructed OPC M sites
    active_sorted = sorted(active_mm_full)
    shifted_charges = {idx: float(full_charges[idx]) for idx in active_sorted}
    active_vsites = [v for v in synth_opc_vsites if v["uid"] in active_uids]

    q_mm_before = sum(shifted_charges.values()) + sum(v["charge"] for v in active_vsites)

    # Apply standard M1 -> M2 zeroing and equal redistribution
    m1_audit: list[dict[str, Any]] = []
    q_m1_zeroed_total = 0.0
    for m1_f, m2_list in sorted(m1_to_m2_full.items()):
        q_m1 = shifted_charges[m1_f]
        q_m1_zeroed_total += q_m1
        shifted_charges[m1_f] = 0.0
        dq = q_m1 / float(len(m2_list))
        for m2_f in m2_list:
            shifted_charges[m2_f] += dq
        m1_audit.append({
            "m1_atom": f"{full_atoms[m1_f]['chain']}:{full_atoms[m1_f]['resname']}{full_atoms[m1_f]['resseq']}.{full_atoms[m1_f]['name']}",
            "q_orig": round(q_m1, 6),
            "m2_targets": [f"{full_atoms[m2]['name']}({dq:+.6f})" for m2 in m2_list],
        })

    q_mm_after = sum(shifted_charges.values()) + sum(v["charge"] for v in active_vsites)
    charge_cons_err = abs(q_mm_after - q_mm_before)
    assert charge_cons_err < 1e-10, f"M1->M2 charge conservation failed: err={charge_cons_err}"

    # Build final point-charge array (omit zeroed M1 charges from pcharge coordinates)
    # Persist mm_elems, mm_names, and mm_res_uids alongside coords_A and charges (Spec v2.1 Fix 5).
    pcem_coords: list[list[float]] = []
    pcem_charges: list[float] = []
    pcem_elems: list[str] = []
    pcem_names: list[str] = []
    pcem_res_uids: list[str] = []
    for idx in active_sorted:
        q_val = shifted_charges[idx]
        if idx in m1_to_m2_full or abs(q_val) < 1e-12:
            continue
        fa = full_atoms[idx]
        c = fa["coord"]
        pcem_coords.append([float(c[0]), float(c[1]), float(c[2])])
        pcem_charges.append(float(q_val))
        pcem_elems.append(fa["elem"])
        pcem_names.append(fa["name"])
        pcem_res_uids.append(f"{fa['chain']}:{fa['resname']}{fa['resseq']}")
    for v in active_vsites:
        c = v["coord"]
        uid = v["uid"]
        pcem_coords.append([float(c[0]), float(c[1]), float(c[2])])
        pcem_charges.append(float(v["charge"]))
        pcem_elems.append("M")
        pcem_names.append("M")
        pcem_res_uids.append(f"{uid[0]}:{uid[2]}{uid[1]}")

    pcem_coords_arr = np.asarray(pcem_coords, dtype=float)
    min_dist_to_qm = float(np.min(np.linalg.norm(pcem_coords_arr[:, None, :] - qm_heavy_coords[None, :, :], axis=2)))

    return {
        "coords_A": pcem_coords_arr.tolist(),
        "charges": pcem_charges,
        "mm_elems": pcem_elems,
        "mm_names": pcem_names,
        "mm_res_uids": pcem_res_uids,
        "n_pcem_charges": len(pcem_charges),
        "mm_cutoff_A": mm_cutoff_A,
        "water_model_detected": water_model_used,
        "n_m1_zeroed": len(m1_to_m2_full),
        "q_m1_zeroed_sum": round(q_m1_zeroed_total, 6),
        "q_mm_before": round(q_mm_before, 6),
        "q_mm_after": round(q_mm_after, 6),
        "m1_m2_charge_conservation_err": float(charge_cons_err),
        "min_pcem_to_qm_heavy_A": round(min_dist_to_qm, 4),
        "triad_amber_templates": triad_assigned_templates,
        "m1_m2_audit": m1_audit,
    }


def _detect_charged_res_keys(
    pdb_path: Path,
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
    cutoff_A: float = 3.5,
    charged_cutoff_A: float = 4.5,
) -> set[tuple[str, str]]:
    """Return non-triad charged residue keys (chain, resseq) within charged_cutoff_A of triad polar atoms."""
    norm_var = "TI_ASN_5H" if variant in ("TI_ASN", "TI_ASN_5H") else variant
    atoms = parse_pdb_atoms(pdb_path)
    by_res: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for a in atoms:
        by_res[(a["chain"], a["resseq"])].append(a)

    def _get_atom(loc: tuple[str, str], name: str) -> dict[str, Any]:
        for a in by_res[loc]:
            if a["name"] == name:
                return a
        raise KeyError(f"Atom {loc}.{name} not found in {pdb_path}")

    x_name = "ND2" if norm_var == "TI_ASN_5H" else "OD2"
    glu_resname = by_res[glu_loc][0]["resname"]
    glu_c_name = "CG" if glu_resname in ("ASP", "ASH") else "CD"
    glu_o_names = ("OD1", "OD2") if glu_resname in ("ASP", "ASH") else ("OE1", "OE2")
    s_triad_xyz = np.array([
        _get_atom(lys_loc, "CE")["coord"],
        _get_atom(lys_loc, "NZ")["coord"],
        _get_atom(asx_loc, "CG")["coord"],
        _get_atom(asx_loc, "OD1")["coord"],
        _get_atom(asx_loc, x_name)["coord"],
        _get_atom(glu_loc, glu_c_name)["coord"],
        _get_atom(glu_loc, glu_o_names[0])["coord"],
        _get_atom(glu_loc, glu_o_names[1])["coord"],
    ])
    triad_polar_xyz = np.array([
        _get_atom(lys_loc, "NZ")["coord"],
        _get_atom(asx_loc, "OD1")["coord"],
        _get_atom(asx_loc, x_name)["coord"],
        _get_atom(glu_loc, glu_o_names[0])["coord"],
        _get_atom(glu_loc, glu_o_names[1])["coord"],
    ])
    triad_keys = {lys_loc, asx_loc, glu_loc}
    hits: set[tuple[str, str]] = set()
    for rkey, ratoms in by_res.items():
        if rkey in triad_keys:
            continue
        rname = ratoms[0]["resname"]
        if rname == "HOH":
            continue
        sc_heavy = [a for a in ratoms if a["elem"] != "H" and a["name"] not in BACKBONE_HEAVY]
        if not sc_heavy:
            continue
        sc_xyz = np.array([a["coord"] for a in sc_heavy])
        d_sc = float(np.min(np.linalg.norm(sc_xyz[:, None, :] - s_triad_xyz[None, :, :], axis=2)))
        if d_sc > max(cutoff_A, charged_cutoff_A):
            continue
        at_names = {a["name"] for a in ratoms}
        actual_charge = 0
        if rname == "ARG":
            actual_charge = 1
        elif rname == "LYS" and "HZ1" in at_names:
            actual_charge = 1
        elif rname == "ASP" and "HD2" not in at_names:
            actual_charge = -1
        elif rname == "GLU" and "HE2" not in at_names:
            actual_charge = -1
        elif rname == "HIP":
            actual_charge = 1
        if actual_charge != 0:
            polar_sc = [a for a in sc_heavy if a["elem"] in ("N", "O", "S")]
            if polar_sc:
                p_xyz = np.array([a["coord"] for a in polar_sc])
                d_pol = float(np.min(np.linalg.norm(p_xyz[:, None, :] - triad_polar_xyz[None, :, :], axis=2)))
                if d_pol <= charged_cutoff_A:
                    hits.add(rkey)
    return hits


def compute_union_charged_keys(
    pdb_paths: list[Path],
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
    cutoff_A: float = 3.5,
    charged_cutoff_A: float = 4.5,
) -> set[tuple[str, str]]:
    """Compute trajectory-consistent union of charged residues within charged_cutoff_A across all snapshots."""
    union_keys: set[tuple[str, str]] = set()
    for p in pdb_paths:
        union_keys |= _detect_charged_res_keys(
            p, variant, lys_loc, asx_loc, glu_loc, cutoff_A=cutoff_A, charged_cutoff_A=charged_cutoff_A
        )
    return union_keys


def _resolve_oxyanion_dispatch(
    pdb_path: Path,
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
    oxyanion_mode: str = "auto",
) -> tuple[str, dict[str, Any]]:
    """Spec C Hunk 1: Auto-dispatch OXYANION_YOH_3H (TI_ASP_3H) when Glu-OD1 > 3.80 A & Tyr/Ser/Thr OH <= 3.40 A."""
    norm_var = "TI_ASN_5H" if variant in ("TI_ASN", "TI_ASN_5H") else variant
    info: dict[str, Any] = {
        "activated": False,
        "glu_routing_mode": None,
        "oxyanion_donor": None,
        "d_oxy_oh_A": None,
        "d_glu_od1_min_A": None,
    }
    if norm_var != "TI_ASP_4H" or oxyanion_mode == "off":
        return variant, info

    atoms = parse_pdb_atoms(pdb_path)
    by_res: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for a in atoms:
        by_res[(a["chain"], a["resseq"])].append(a)

    def _get(loc: tuple[str, str], name: str) -> dict[str, Any]:
        for a in by_res[loc]:
            if a["name"] == name:
                return a
        raise KeyError(f"Atom {loc}.{name} not found in {pdb_path}")

    od1_xyz = _get(asx_loc, "OD1")["coord"]
    glu_resname = by_res[glu_loc][0]["resname"]
    glu_o_names = ("OD1", "OD2") if glu_resname in ("ASP", "ASH") else ("OE1", "OE2")
    d_glu_od1_min = min(
        float(np.linalg.norm(_get(glu_loc, glu_o_names[0])["coord"] - od1_xyz)),
        float(np.linalg.norm(_get(glu_loc, glu_o_names[1])["coord"] - od1_xyz)),
    )
    info["d_glu_od1_min_A"] = round(d_glu_od1_min, 3)

    triad_keys = {lys_loc, asx_loc, glu_loc}
    oxy_targets = {"TYR": "OH", "SER": "OG", "THR": "OG1"}
    best_d = 999.0
    best_lbl: str | None = None
    for rkey, ratoms in by_res.items():
        if rkey in triad_keys:
            continue
        rname = ratoms[0]["resname"]
        aname = oxy_targets.get(rname)
        if aname is None:
            continue
        for a in ratoms:
            if a["name"] == aname:
                d_oh = float(np.linalg.norm(a["coord"] - od1_xyz))
                if d_oh < best_d:
                    best_d = d_oh
                    best_lbl = f"{rkey[0]}:{rname}{rkey[1]}.{aname}"
                break

    if best_lbl is not None:
        info["oxyanion_donor"] = best_lbl
        info["d_oxy_oh_A"] = round(best_d, 3)

    if oxyanion_mode == "force_3h" or (oxyanion_mode == "auto" and d_glu_od1_min > 3.80 and best_d <= 3.40):
        info["activated"] = True
        info["glu_routing_mode"] = "OXYANION_YOH_3H"
        return "TI_ASP_3H", info
    return variant, info


def carve_first_shell_cluster(
    pdb_path: Path,
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
    cutoff_A: float = 3.5,
    mm_cutoff_A: float = 14.0,
    charged_cutoff_A: float = 4.5,
    force_charged_keys: set[tuple[str, str]] | None = None,
    qm_2nd_shell_polar: bool = True,
) -> dict[str, Any]:
    """
    Deterministic first-shell cluster carver + 14 A MM M1->M2 electrostatic embedding builder.
    """
    norm_var = "TI_ASN_5H" if variant in ("TI_ASN", "TI_ASN_5H") else variant
    atoms = parse_pdb_atoms(pdb_path)
    for a in atoms:
        assert a["name"] not in ("M", "MW", "EPW") and a["elem"] in ATOMIC_Z, f"Bad atom/elem: {a}"

    by_res: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    res_seq_list: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for a in atoms:
        key = (a["chain"], a["resseq"])
        if key not in by_res:
            res_seq_list[a["chain"]].append(key)
        by_res[key].append(a)

    def _get_atom(loc: tuple[str, str], name: str) -> dict[str, Any]:
        for a in by_res[loc]:
            if a["name"] == name:
                return a
        raise KeyError(f"Atom {loc}.{name} not found in {pdb_path}")

    lys_nz = _get_atom(lys_loc, "NZ")["idx"]
    asx_cg = _get_atom(asx_loc, "CG")["idx"]
    adj = infer_covalent_bonds(atoms, extra_pair=(lys_nz, asx_cg))

    # Prepare exact triad protonation (neutral gem-diol / diaminoalkanol Q=0 anchor for 4H/5H)
    atoms, adj, triad_roles = _build_triad_neutral_or_3h(
        atoms, by_res, adj, norm_var, lys_loc, asx_loc, glu_loc
    )
    removed_old_idxs: set[int] = triad_roles["removed_old_idxs"]

    x_name = "ND2" if norm_var == "TI_ASN_5H" else "OD2"
    glu_resname = by_res[glu_loc][0]["resname"]
    glu_c_name = "CG" if glu_resname in ("ASP", "ASH") else "CD"
    glu_o_names = ("OD1", "OD2") if glu_resname in ("ASP", "ASH") else ("OE1", "OE2")

    s_triad_idxs = [
        _get_atom(lys_loc, "CE")["idx"],
        lys_nz,
        asx_cg,
        _get_atom(asx_loc, "OD1")["idx"],
        _get_atom(asx_loc, x_name)["idx"],
        _get_atom(glu_loc, glu_c_name)["idx"],
        _get_atom(glu_loc, glu_o_names[0])["idx"],
        _get_atom(glu_loc, glu_o_names[1])["idx"],
    ]
    triad_polar_idxs = [
        lys_nz,
        _get_atom(asx_loc, "OD1")["idx"],
        _get_atom(asx_loc, x_name)["idx"],
        _get_atom(glu_loc, glu_o_names[0])["idx"],
        _get_atom(glu_loc, glu_o_names[1])["idx"],
    ]

    coords = np.array([a["coord"] for a in atoms])
    s_triad_xyz = coords[s_triad_idxs]
    triad_polar_xyz = coords[triad_polar_idxs]

    kept_heavy: set[int] = set()
    peptide_unit_heavy_old_idxs: set[int] = set()
    triad_keys = {lys_loc, asx_loc, glu_loc}

    # 1. Core triad side chains (CB onward)
    for loc in (lys_loc, asx_loc, glu_loc):
        for a in by_res[loc]:
            if a["elem"] != "H" and a["name"] not in BACKBONE_HEAVY:
                kept_heavy.add(a["idx"])

    def _add_peptide_unit(chain: str, res_idx_in_chain: int) -> None:
        ch_list = res_seq_list[chain]
        if res_idx_in_chain <= 0 or res_idx_in_chain >= len(ch_list):
            return
        prev_key = ch_list[res_idx_in_chain - 1]
        curr_key = ch_list[res_idx_in_chain]
        for a in by_res[prev_key]:
            if a["name"] in ("CA", "C", "O"):
                kept_heavy.add(a["idx"])
                peptide_unit_heavy_old_idxs.add(a["idx"])
        for a in by_res[curr_key]:
            if a["name"] in ("N", "CA"):
                kept_heavy.add(a["idx"])
                peptide_unit_heavy_old_idxs.add(a["idx"])

    extra_charge = 0
    included_charged_env: list[str] = []
    included_waters: list[str] = []
    included_sc: list[str] = []
    included_sc_2nd_shell: list[str] = []
    included_bb: list[str] = []
    sc_rkeys_included: set[tuple[str, str]] = set()

    asx_xd2_coord = coords[_get_atom(asx_loc, x_name)["idx"]]
    asx_cg_coord = coords[asx_cg]
    exit_probe_xyz = asx_xd2_coord + 1.0 * _unit(asx_xd2_coord - asx_cg_coord)

    water_candidates: list[tuple[float, int, str]] = []
    # 2. First-shell environment <= cutoff_A from S_triad (waters capped at <= 3 internal channel waters)
    for ch, ch_list in res_seq_list.items():
        for pos_i, rkey in enumerate(ch_list):
            ratoms = by_res[rkey]
            rname = ratoms[0]["resname"]
            if rname == "HOH":
                o_list = [a for a in ratoms if a["name"] == "O"]
                if o_list:
                    d_polar = float(np.min(np.linalg.norm(triad_polar_xyz - o_list[0]["coord"], axis=1)))
                    if d_polar <= cutoff_A:
                        water_candidates.append((d_polar, o_list[0]["idx"], f"{ch}:{rkey[1]}"))
                continue

            if rkey not in triad_keys:
                sc_heavy = [a for a in ratoms if a["elem"] != "H" and a["name"] not in BACKBONE_HEAVY]
                if sc_heavy:
                    sc_xyz = np.array([a["coord"] for a in sc_heavy])
                    d_sc = float(np.min(np.linalg.norm(sc_xyz[:, None, :] - s_triad_xyz[None, :, :], axis=2)))
                    d_exit_probe = float(np.min(np.linalg.norm(sc_xyz - exit_probe_xyz[None, :], axis=1)))
                    in_union_force = bool(force_charged_keys and rkey in force_charged_keys)
                    if d_sc <= cutoff_A or d_exit_probe <= 3.5 or in_union_force:
                        at_names = {a["name"] for a in ratoms}
                        actual_charge = 0
                        if rname == "ARG":
                            actual_charge = 1
                        elif rname == "LYS" and "HZ1" in at_names:
                            actual_charge = 1
                        elif rname == "ASP" and "HD2" not in at_names:
                            actual_charge = -1
                        elif rname == "GLU" and "HE2" not in at_names:
                            actual_charge = -1
                        elif rname == "HIP":
                            actual_charge = 1

                        if actual_charge != 0:
                            polar_sc = [a for a in sc_heavy if a["elem"] in ("N", "O", "S")]
                            if polar_sc:
                                p_xyz = np.array([a["coord"] for a in polar_sc])
                                d_pol = float(np.min(np.linalg.norm(p_xyz[:, None, :] - triad_polar_xyz[None, :, :], axis=2)))
                                if d_pol <= charged_cutoff_A or in_union_force:
                                    for a in sc_heavy:
                                        kept_heavy.add(a["idx"])
                                    extra_charge += actual_charge
                                    included_charged_env.append(f"{rname}{rkey[1]}({actual_charge:+d})")
                                    sc_rkeys_included.add(rkey)
                        elif d_sc <= cutoff_A or d_exit_probe <= 3.5:
                            if rname == "PRO":
                                for a in ratoms:
                                    if a["elem"] != "H" and a["name"] in ("N", "CA", "CB", "CG", "CD"):
                                        kept_heavy.add(a["idx"])
                            else:
                                for a in sc_heavy:
                                    kept_heavy.add(a["idx"])
                            included_sc.append(f"{rname}{rkey[1]}")
                            sc_rkeys_included.add(rkey)

            bb_n = [a for a in ratoms if a["name"] == "N"]
            if bb_n:
                d_n = float(np.min(np.linalg.norm(s_triad_xyz - bb_n[0]["coord"], axis=1)))
                if d_n <= cutoff_A:
                    _add_peptide_unit(ch, pos_i)
                    included_bb.append(f"{rname}{rkey[1]}.N")
            bb_o = [a for a in ratoms if a["name"] == "O"]
            if bb_o:
                d_o = float(np.min(np.linalg.norm(s_triad_xyz - bb_o[0]["coord"], axis=1)))
                if d_o <= cutoff_A:
                    _add_peptide_unit(ch, pos_i + 1)
                    included_bb.append(f"{rname}{rkey[1]}.O")

    # Spec C Hunk 3a: 2nd-shell polar H-bond partner promotion (active ONLY for TI_ASP_3H / OXYANION_YOH_3H)
    if norm_var == "TI_ASP_3H" and qm_2nd_shell_polar and sc_rkeys_included:
        first_shell_polar = [
            atoms[idx]["coord"]
            for rkey_fs in sc_rkeys_included
            for a in by_res[rkey_fs]
            for idx in (a["idx"],)
            if idx in kept_heavy and a["name"] not in BACKBONE_HEAVY and a["elem"] in ("N", "O", "S")
        ]
        if first_shell_polar:
            fs_polar_xyz = np.asarray(first_shell_polar, dtype=float)
            for ch, ch_list in res_seq_list.items():
                for rkey in ch_list:
                    if rkey in triad_keys or rkey in sc_rkeys_included:
                        continue
                    ratoms = by_res[rkey]
                    rname = ratoms[0]["resname"]
                    if rname == "HOH":
                        continue
                    at_names = {a["name"] for a in ratoms}
                    is_charged = (
                        rname in ("ARG", "HIP")
                        or (rname == "LYS" and "HZ1" in at_names)
                        or (rname == "ASP" and "HD2" not in at_names)
                        or (rname == "GLU" and "HE2" not in at_names)
                    )
                    if is_charged:
                        continue
                    sc_heavy = [a for a in ratoms if a["elem"] != "H" and a["name"] not in BACKBONE_HEAVY]
                    sc_polar = [a for a in sc_heavy if a["elem"] in ("N", "O", "S")]
                    if not sc_polar:
                        continue
                    sp_xyz = np.asarray([a["coord"] for a in sc_polar], dtype=float)
                    d_2nd = float(np.min(np.linalg.norm(sp_xyz[:, None, :] - fs_polar_xyz[None, :, :], axis=2)))
                    if d_2nd <= 3.20:
                        for a in sc_heavy:
                            kept_heavy.add(a["idx"])
                        lbl_2nd = f"{ch}:{rname}{rkey[1]}"
                        included_sc_2nd_shell.append(lbl_2nd)
                        included_sc.append(lbl_2nd)
                        sc_rkeys_included.add(rkey)

    # Keep <= 3 closest internal channel waters (Spec v2.1 Fix 3)
    water_o_old_idxs: list[int] = []
    water_o_labels: dict[int, str] = {}
    for _, o_idx, w_lbl in sorted(water_candidates, key=lambda x: x[0])[:3]:
        kept_heavy.add(o_idx)
        water_o_old_idxs.append(o_idx)
        water_o_labels[o_idx] = w_lbl
        included_waters.append(w_lbl)

    # Identify non-bridging exit-cone QM waters (Spec v2.1 Fix 3) and promote any nearby
    # backbone peptide units (<= 3.5 A from unfrozen water O) into QM so unfrozen water O
    # never collapses onto a bare positive MM amide H (e.g. D:ALA118.H / B:ALA11.H).
    asx_od1_coord = coords[_get_atom(asx_loc, "OD1")["idx"]]
    glu_o1_coord = coords[_get_atom(glu_loc, glu_o_names[0])["idx"]]
    glu_o2_coord = coords[_get_atom(glu_loc, glu_o_names[1])["idx"]]
    glu_near_coord = coords[triad_roles["glu_near_old_idx"]]
    unfrozen_exit_o_idxs: set[int] = set()
    unfrozen_exit_waters: list[str] = []
    frozen_waters: list[str] = []
    for o_idx in water_o_old_idxs:
        w_coord = coords[o_idx]
        d_w_xd2 = float(np.linalg.norm(w_coord - asx_xd2_coord))
        d_w_oen = float(np.linalg.norm(w_coord - glu_near_coord))
        d_w_od1 = float(np.linalg.norm(w_coord - asx_od1_coord))
        d_w_glu_min = min(
            float(np.linalg.norm(w_coord - glu_o1_coord)),
            float(np.linalg.norm(w_coord - glu_o2_coord)),
        )
        is_non_bridging_exit = (
            min(d_w_xd2, d_w_oen) <= 4.5
            and d_w_od1 > 4.0
            and d_w_glu_min > 4.0
        )
        if is_non_bridging_exit:
            unfrozen_exit_o_idxs.add(o_idx)
            unfrozen_exit_waters.append(water_o_labels[o_idx])
        else:
            frozen_waters.append(water_o_labels[o_idx])

    if unfrozen_exit_o_idxs:
        unfrz_w_xyz = np.array([coords[oi] for oi in sorted(unfrozen_exit_o_idxs)])
        for ch, ch_list in res_seq_list.items():
            for pos_i, rkey in enumerate(ch_list):
                ratoms = by_res[rkey]
                if ratoms[0]["resname"] == "HOH":
                    continue
                bb_nh = [a for a in ratoms if a["name"] in ("N", "H", "HN", "H1", "H2", "H3")]
                if bb_nh:
                    nh_xyz = np.array([a["coord"] for a in bb_nh])
                    if float(np.min(np.linalg.norm(nh_xyz[:, None, :] - unfrz_w_xyz[None, :, :], axis=2))) <= 4.5:
                        _add_peptide_unit(ch, pos_i)
                bb_o = [a for a in ratoms if a["name"] in ("C", "O")]
                if bb_o:
                    co_xyz = np.array([a["coord"] for a in bb_o])
                    if float(np.min(np.linalg.norm(co_xyz[:, None, :] - unfrz_w_xyz[None, :, :], axis=2))) <= 4.5:
                        _add_peptide_unit(ch, pos_i + 1)

    # 3. Collect all hydrogens attached to kept_heavy atoms (excluding removed triad protons)
    kept_atoms_list: list[dict[str, Any]] = []
    old_to_new_1based: dict[int, int] = {}
    kept_qm_old_idxs: set[int] = set(kept_heavy)

    for idx in sorted(kept_heavy):
        old_to_new_1based[idx] = len(kept_atoms_list) + 1
        kept_atoms_list.append({
            "elem": atoms[idx]["elem"],
            "coord": atoms[idx]["coord"].copy(),
            "name": atoms[idx]["name"],
            "res_uid": atoms[idx]["res_uid"],
            "old_idx": idx,
            "is_link": False,
        })
    for idx in sorted(kept_heavy):
        for nbr in sorted(adj[idx]):
            if atoms[nbr]["elem"] == "H" and nbr not in removed_old_idxs and nbr not in old_to_new_1based:
                kept_qm_old_idxs.add(nbr)
                old_to_new_1based[nbr] = len(kept_atoms_list) + 1
                kept_atoms_list.append({
                    "elem": "H",
                    "coord": atoms[nbr]["coord"].copy(),
                    "name": atoms[nbr]["name"],
                    "res_uid": atoms[nbr]["res_uid"],
                    "old_idx": nbr,
                    "is_link": False,
                })

    # 4. Place 1.09 A H_link caps on every severed heavy bond and freeze boundary anchors + H_links
    frozen_1based: set[int] = set()
    for idx in sorted(kept_heavy):
        for nbr in sorted(adj[idx]):
            if atoms[nbr]["elem"] != "H" and nbr not in kept_heavy:
                v = atoms[nbr]["coord"] - atoms[idx]["coord"]
                v /= max(float(np.linalg.norm(v)), 1e-8)
                h_coord = atoms[idx]["coord"] + 1.09 * v
                h_1based = len(kept_atoms_list) + 1
                kept_atoms_list.append({
                    "elem": "H",
                    "coord": h_coord,
                    "name": "HL",
                    "res_uid": atoms[idx]["res_uid"],
                    "old_idx": -1,
                    "is_link": True,
                })
                frozen_1based.add(old_to_new_1based[idx])
                frozen_1based.add(h_1based)

    for loc in (lys_loc, asx_loc, glu_loc):
        cb_old = _get_atom(loc, "CB")["idx"]
        if cb_old in old_to_new_1based:
            frozen_1based.add(old_to_new_1based[cb_old])
    # Freeze ALL heavy atoms added by _add_peptide_unit (including triad-flanking peptide units)
    for pu_old in sorted(peptide_unit_heavy_old_idxs):
        if pu_old in old_to_new_1based:
            frozen_1based.add(old_to_new_1based[pu_old])

    # Spec C Hunk 3b: Freeze rigid non-triad aromatic ring carbons in OXYANION_YOH_3H (keep Y66.OH/HH & triad free)
    if norm_var == "TI_ASP_3H":
        arom_ring_c = {
            "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
            "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
            "TRP": {"CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
        }
        for rkey_fs in sc_rkeys_included:
            if rkey_fs in triad_keys:
                continue
            ratoms = by_res[rkey_fs]
            rname = ratoms[0]["resname"]
            freeze_names = arom_ring_c.get(rname)
            if freeze_names:
                for a in ratoms:
                    if a["name"] in freeze_names and a["idx"] in old_to_new_1based:
                        frozen_1based.add(old_to_new_1based[a["idx"]])

    # Spec v2.1 Fix 3: Omit non-bridging exit-cone QM water O from frozen_1based (ZERO water $constrain lines!)
    for o_idx in water_o_old_idxs:
        if o_idx not in unfrozen_exit_o_idxs:
            frozen_1based.add(old_to_new_1based[o_idx])

    # Determine total QM cluster charge
    if norm_var == "TI_ASP_3H":
        q_base = -1
    elif norm_var in ("TI_ASP_4H", "TI_ASN_5H"):
        q_base = 0
    else:
        raise ValueError(f"Unsupported TI variant: {variant}")
    q_total = q_base + extra_charge

    n_atoms = len(kept_atoms_list)
    sum_z = sum(ATOMIC_Z[a["elem"]] for a in kept_atoms_list)
    n_elec = sum_z - q_total
    assert n_elec % 2 == 0, f"Odd electron count {n_elec} (sum_Z={sum_z}, Q={q_total})"
    assert 65 <= n_atoms <= 165, f"Cluster atom count {n_atoms} outside [65, 165]"

    def _new_idx(loc: tuple[str, str], name: str) -> int:
        return old_to_new_1based[_get_atom(loc, name)["idx"]]

    key_idx: dict[str, Any] = {
        "lys_nz": _new_idx(lys_loc, "NZ"),
        "asx_cg": _new_idx(asx_loc, "CG"),
        "asx_od1": _new_idx(asx_loc, "OD1"),
        "asx_x": _new_idx(asx_loc, x_name),
        "glu_oe_near": old_to_new_1based[triad_roles["glu_near_old_idx"]],
        "glu_oe_far": old_to_new_1based[triad_roles["glu_far_old_idx"]],
        "glu_oe1": _new_idx(glu_loc, glu_o_names[0]),
        "glu_oe2": _new_idx(glu_loc, glu_o_names[1]),
        "lys_hz": [old_to_new_1based[i] for i in triad_roles["lys_hz_keep_old"]],
        "asx_hod1": old_to_new_1based[triad_roles["asx_hod1_old"]] if triad_roles["asx_hod1_old"] is not None else None,
        "asx_hxd2": [old_to_new_1based[i] for i in triad_roles["asx_hxd2_old"]],
        "glu_he": old_to_new_1based[triad_roles["glu_he2_old"]] if triad_roles["glu_he2_old"] is not None else None,
    }

    # 5. Build 14 A MM point-charge embedding with M1->M2 shift
    mm_pcem = build_mm_pcem_environment(
        pdb_path=pdb_path,
        atoms_qm_space=atoms,
        kept_qm_old_idxs=kept_qm_old_idxs,
        removed_qm_old_idxs=removed_old_idxs,
        adj_qm_space=adj,
        variant=norm_var,
        lys_loc=lys_loc,
        asx_loc=asx_loc,
        glu_loc=glu_loc,
        mm_cutoff_A=mm_cutoff_A,
    )

    return {
        "variant": norm_var,
        "atoms": kept_atoms_list,
        "frozen_1based": sorted(frozen_1based),
        "q_total": q_total,
        "sum_z": sum_z,
        "n_electrons": n_elec,
        "n_atoms": n_atoms,
        "key_idx": key_idx,
        "included_sc": included_sc,
        "included_sc_2nd_shell": included_sc_2nd_shell,
        "included_bb": included_bb,
        "included_waters": included_waters,
        "unfrozen_exit_waters": unfrozen_exit_waters,
        "frozen_waters": frozen_waters,
        "he2_replaced": triad_roles.get("he2_replaced", False),
        "pre_c0_d_syn_A": triad_roles.get("pre_c0_d_syn_A"),
        "pre_c0_d_reach_A": triad_roles.get("pre_c0_d_reach_A"),
        "included_charged_env": included_charged_env,
        "mm_pcem": mm_pcem,
    }


def write_xyz(atoms: list[dict[str, Any]], coords: np.ndarray, out_xyz: Path, comment: str = "") -> None:
    lines = [str(len(atoms)), comment or "cluster"]
    for a, (x, y, z) in zip(atoms, coords):
        lines.append(f"{a['elem']:2s} {x:14.8f} {y:14.8f} {z:14.8f}")
    out_xyz.write_text("\n".join(lines) + "\n")


def read_xyz_coords(xyz_path: Path) -> np.ndarray:
    lines = xyz_path.read_text().strip().splitlines()
    n = int(lines[0].strip())
    coords = []
    for line in lines[2 : 2 + n]:
        p = line.split()
        coords.append([float(p[1]), float(p[2]), float(p[3])])
    return np.asarray(coords, dtype=float)


def write_pcharge_file(mm_pcem: dict[str, Any], out_path: Path) -> None:
    """Write ORCA/xtb point-charge embedding file (q x y z in Angstrom)."""
    coords = mm_pcem["coords_A"]
    charges = mm_pcem["charges"]
    lines = [str(len(charges))]
    for q, (x, y, z) in zip(charges, coords):
        lines.append(f"{q:14.8f} {x:14.8f} {y:14.8f} {z:14.8f}")
    out_path.write_text("\n".join(lines) + "\n")


def parse_xtb_scan_log(scan_log: Path, n_atoms: int) -> list[tuple[float, np.ndarray]]:
    """Parse multi-frame xtbscan.log XYZ trajectory returning [(energy_Eh, coords_A), ...]."""
    lines = scan_log.read_text().strip().splitlines()
    frames: list[tuple[float, np.ndarray]] = []
    i = 0
    while i < len(lines):
        n = int(lines[i].strip())
        assert n == n_atoms, f"Frame atom mismatch: {n} != {n_atoms}"
        header = lines[i + 1]
        m = re.search(r"energy:\s*([-+]?\d+\.\d+)", header)
        if not m:
            raise ValueError(f"Could not parse energy from xtbscan.log header: {header}")
        e_eh = float(m.group(1))
        coords = []
        for l in lines[i + 2 : i + 2 + n]:
            p = l.split()
            coords.append([float(p[1]), float(p[2]), float(p[3])])
        frames.append((e_eh, np.asarray(coords, dtype=float)))
        i += 2 + n
    return frames


def parse_xtb_single_energy(xtb_stdout: str) -> float:
    m = re.findall(r"TOTAL ENERGY\s+([-+]?\d+\.\d+)\s+Eh", xtb_stdout)
    if not m:
        raise ValueError("TOTAL ENERGY not found in xtb output")
    return float(m[-1])


def parse_xtb_pcem_count(xtb_stdout: str) -> int:
    m = re.findall(r"# point charges\s+(\d+)", xtb_stdout)
    return int(m[-1]) if m else 0


def run_xtb_job(
    xyz_in: Path,
    inp_body: str,
    mm_pcem: dict[str, Any],
    q_total: int,
    work_dir: Path,
    n_cores: int = 4,
    opt: bool = True,
) -> tuple[str, Path]:
    """
    Execute GFN2-xTB with 14 A MM point-charge embedding ($embedding interface=orca input=pcharge)
    and ZERO implicit solvent (--alpb removed per MASTER_SPEC_v2.1_LOCKED).
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    pcharge_path = work_dir / "pcharge"
    write_pcharge_file(mm_pcem, pcharge_path)

    embed_block = "$embedding\n  interface=orca\n  input=pcharge\n$end\n"
    inp_file = work_dir / "xcontrol.inp"
    inp_file.write_text(embed_block + inp_body)

    cmd = XTB_CMD + [
        str(xyz_in),
        "--gfn", "2",
        "--chrg", str(q_total),
        "--uhf", "0",
        "-P", str(n_cores),
        "--input", str(inp_file),
    ]
    if opt:
        cmd.extend(["--opt", "normal"])
    proc = subprocess.run(cmd, cwd=str(work_dir), capture_output=True, text=True)
    log_out = work_dir / "xtb.out"
    log_out.write_text(proc.stdout + "\n---STDERR---\n" + proc.stderr)
    if proc.returncode != 0:
        raise RuntimeError(f"xtb failed in {work_dir} (rc={proc.returncode}); see {log_out}")
    n_pc_obs = parse_xtb_pcem_count(proc.stdout)
    assert n_pc_obs == mm_pcem["n_pcem_charges"], (
        f"xtb point-charge count mismatch in {work_dir}: observed={n_pc_obs} vs expected={mm_pcem['n_pcem_charges']}"
    )
    return proc.stdout, work_dir


def run_snapshot_scan(
    pdb_path: Path,
    variant: str,
    lys_loc: tuple[str, str],
    asx_loc: tuple[str, str],
    glu_loc: tuple[str, str],
    out_dir: Path,
    n_cores: int = 4,
    mm_cutoff_A: float = 14.0,
    charged_cutoff_A: float = 4.5,
    force_charged_keys: set[tuple[str, str]] | None = None,
    oxyanion_mode: str = "auto",
    qm_2nd_shell_polar: bool = True,
) -> dict[str, Any]:
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    eff_variant, oxy_info = _resolve_oxyanion_dispatch(
        pdb_path, variant, lys_loc, asx_loc, glu_loc, oxyanion_mode=oxyanion_mode
    )
    cluster = carve_first_shell_cluster(
        pdb_path, eff_variant, lys_loc, asx_loc, glu_loc,
        mm_cutoff_A=mm_cutoff_A,
        charged_cutoff_A=charged_cutoff_A,
        force_charged_keys=force_charged_keys,
        qm_2nd_shell_polar=qm_2nd_shell_polar,
    )
    norm_var = cluster["variant"]
    atoms = cluster["atoms"]
    mm_pcem = cluster["mm_pcem"]
    frozen_str = ",".join(str(i) for i in cluster["frozen_1based"])
    q_tot = cluster["q_total"]
    k = cluster["key_idx"]
    nz = k["lys_nz"]
    cg = k["asx_cg"]
    od1 = k["asx_od1"]
    xd2 = k["asx_x"]

    # Persist QM metadata + M1->M2 MM point-charge shell for run_gpu4pyscf_sp_r2.py
    (out_dir / "mm_pcem.json").write_text(json.dumps({
        "pdb_path": str(pdb_path),
        "variant": norm_var,
        "q_total": q_tot,
        "n_atoms": cluster["n_atoms"],
        "key_idx": k,
        "frozen_1based": cluster["frozen_1based"],
        "atom_elems": [a["elem"] for a in atoms],
        "atom_names": [a["name"] for a in atoms],
        "mm_pcem": mm_pcem,
    }, indent=2) + "\n")

    init_coords = np.array([a["coord"] for a in atoms])
    init_xyz = out_dir / "cluster_init.xyz"
    write_xyz(atoms, init_coords, init_xyz, f"Q={q_tot} n={len(atoms)} pcem={mm_pcem['n_pcem_charges']}")

    # Step C0: Restrained TI optimization (NZ-CG = 1.52 A) on neutral gem-diol / diaminoalkanol anchor
    c0_dir = out_dir / "c0_ti_opt"
    c0_body = (
        "$fix\n"
        f"  atoms: {frozen_str}\n"
        "$constrain\n"
        "  force constant=0.5\n"
        f"  distance: {nz},{cg},1.52\n"
        "$end\n"
    )
    out_c0, _ = run_xtb_job(init_xyz, c0_body, mm_pcem, q_tot, c0_dir, n_cores=n_cores, opt=True)
    e_ti_rest = parse_xtb_single_energy(out_c0)
    ti_seed_xyz = c0_dir / "xtbopt.xyz"
    ti_seed_coords = read_xyz_coords(ti_seed_xyz)

    # Check unrestrained TI opt (keeping $fix anchors) — neutral Q=0 anchor must NOT collapse, slip, or flip anti
    c0_free_dir = out_dir / "c0_ti_unrestrained"
    c0_free_body = f"$fix\n  atoms: {frozen_str}\n$end\n"
    out_free, _ = run_xtb_job(ti_seed_xyz, c0_free_body, mm_pcem, q_tot, c0_free_dir, n_cores=n_cores, opt=True)
    free_coords = read_xyz_coords(c0_free_dir / "xtbopt.xyz")
    d_nz_cg_free = float(np.linalg.norm(free_coords[nz - 1] - free_coords[cg - 1]))
    e_ti_free = parse_xtb_single_energy(out_free)

    nonlink_h_idxs = [i for i, a in enumerate(atoms) if a["elem"] == "H" and not a.get("is_link", False)]

    def _count_h(coords_arr: np.ndarray, atom_1based: int, cutoff: float = 1.25) -> int:
        c0 = coords_arr[atom_1based - 1]
        return sum(1 for hi in nonlink_h_idxs if float(np.linalg.norm(c0 - coords_arr[hi])) <= cutoff)

    oe1 = k["glu_oe1"]
    oe2 = k["glu_oe2"]
    he2 = k["glu_he"]
    h_od1 = k["asx_hod1"]
    exp_xd2_ti_nh = 2 if norm_var == "TI_ASN_5H" else 1

    def _check_ti_neutral_syn(coords_arr: np.ndarray) -> tuple[bool, bool, str]:
        d_nc = float(np.linalg.norm(coords_arr[nz - 1] - coords_arr[cg - 1]))
        if not (1.40 <= d_nc <= 1.75):
            return False, False, f"d_nz_cg={d_nc:.3f}"
        if norm_var not in ("TI_ASP_4H", "TI_ASN_5H"):
            return True, True, "ok_3h"
        nh_nz = _count_h(coords_arr, nz)
        nh_od1 = _count_h(coords_arr, od1)
        nh_xd2 = _count_h(coords_arr, xd2)
        nh_glu = _count_h(coords_arr, oe1) + _count_h(coords_arr, oe2)
        if nh_nz != 1 or nh_od1 != 1 or nh_xd2 != exp_xd2_ti_nh or nh_glu != 1:
            return False, False, f"proton_slip(nz={nh_nz},od1={nh_od1},xd2={nh_xd2},glu={nh_glu})"
        assert he2 is not None
        d_oe1_h = float(np.linalg.norm(coords_arr[oe1 - 1] - coords_arr[he2 - 1]))
        d_oe2_h = float(np.linalg.norm(coords_arr[oe2 - 1] - coords_arr[he2 - 1]))
        o_other_chk = oe2 if d_oe1_h <= d_oe2_h else oe1
        d_syn_chk = float(np.linalg.norm(coords_arr[o_other_chk - 1] - coords_arr[he2 - 1]))
        d_reach_chk = min(
            float(np.linalg.norm(coords_arr[nz - 1] - coords_arr[he2 - 1])),
            float(np.linalg.norm(coords_arr[xd2 - 1] - coords_arr[he2 - 1])),
        )
        if d_syn_chk > 2.65 or d_reach_chk > 2.80:
            return False, True, f"anti_or_far(d_syn={d_syn_chk:.2f},d_reach={d_reach_chk:.2f})"
        return True, False, "ok"

    ti_ok, ti_anti_or_far, ti_fail_reason = _check_ti_neutral_syn(free_coords)
    ti_guarded_rerun = False
    if ti_ok:
        seed_xyz = c0_free_dir / "xtbopt.xyz"
        seed_coords = free_coords
        e_ti = e_ti_free
        ti_unrestrained_stable = True
    else:
        ti_unrestrained_stable = False
        if norm_var in ("TI_ASP_4H", "TI_ASN_5H") and he2 is not None and h_od1 is not None:
            # Re-run c0 from init_xyz with gentle proton-retention constraints (Spec v2.1 Fix 1)
            ti_guarded_rerun = True
            d_i1 = float(np.linalg.norm(init_coords[oe1 - 1] - init_coords[he2 - 1]))
            d_i2 = float(np.linalg.norm(init_coords[oe2 - 1] - init_coords[he2 - 1]))
            o_host_init = oe1 if d_i1 <= d_i2 else oe2
            d_nz_h_init = float(np.linalg.norm(init_coords[nz - 1] - init_coords[he2 - 1]))
            d_xd2_h_init = float(np.linalg.norm(init_coords[xd2 - 1] - init_coords[he2 - 1]))
            nearest_tgt = nz if d_nz_h_init <= d_xd2_h_init else xd2
            c0_guard_dir = out_dir / "c0_ti_guarded"
            extra_anti_line = f"  distance: {nearest_tgt},{he2},2.15\n" if ti_anti_or_far else ""
            c0_guard_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {nz},{cg},1.50\n"
                f"  distance: {o_host_init},{he2},1.00\n"
                f"  distance: {od1},{h_od1},0.99\n"
                f"{extra_anti_line}"
                "$end\n"
            )
            out_guard, _ = run_xtb_job(init_xyz, c0_guard_body, mm_pcem, q_tot, c0_guard_dir, n_cores=n_cores, opt=True)
            seed_xyz = c0_guard_dir / "xtbopt.xyz"
            seed_coords = read_xyz_coords(seed_xyz)
            e_ti = parse_xtb_single_energy(out_guard)
        else:
            seed_xyz = ti_seed_xyz
            seed_coords = ti_seed_coords
            e_ti = e_ti_rest

    ti_final_ok, _, ti_final_reason = _check_ti_neutral_syn(seed_coords)

    # Detect actual Glu O_donor (holding HE2) vs O_other on seed_coords (Spec v2.1 Fix 2)
    glu_routing_mode = oxy_info["glu_routing_mode"] if oxy_info["activated"] else "N/A"
    o_donor = oe1
    o_other = oe2
    d_other_od1 = float("nan")
    d_donor_od1 = float("nan")
    if norm_var in ("TI_ASP_4H", "TI_ASN_5H") and he2 is not None:
        d_s1 = float(np.linalg.norm(seed_coords[oe1 - 1] - seed_coords[he2 - 1]))
        d_s2 = float(np.linalg.norm(seed_coords[oe2 - 1] - seed_coords[he2 - 1]))
        o_donor, o_other = (oe1, oe2) if d_s1 <= d_s2 else (oe2, oe1)
        d_other_od1 = float(np.linalg.norm(seed_coords[o_other - 1] - seed_coords[od1 - 1]))
        d_donor_od1 = float(np.linalg.norm(seed_coords[o_donor - 1] - seed_coords[od1 - 1]))
        if d_other_od1 <= 3.80:
            glu_routing_mode = "BIDENTATE"
        elif d_donor_od1 <= 3.80:
            glu_routing_mode = "MONODENTATE_SEQ"
        else:
            glu_routing_mode = "MONODENTATE_UNREACHABLE"

    # Segment 1: TI -> MC backward scan
    seg1_dir = out_dir / "seg1_mc"
    d_seed_nz_cg = float(np.linalg.norm(seed_coords[nz - 1] - seed_coords[cg - 1]))
    seg1_frames: list[tuple[float, np.ndarray]] = []
    if norm_var in ("TI_ASP_4H", "TI_ASN_5H"):
        assert h_od1 is not None and he2 is not None
        d_nz_he2_0 = float(np.linalg.norm(seed_coords[nz - 1] - seed_coords[he2 - 1]))
        x_h_seg1 = 0.99 if norm_var == "TI_ASP_4H" else 1.02
        keep_xh_seg1_lines = "\n".join(
            f"  distance: {xd2},{hx},{x_h_seg1:.2f}" for hx in k["asx_hxd2"]
        )
        if glu_routing_mode == "MONODENTATE_SEQ":
            # Case B: Sequential 2-substep relay (a1: HE2 -> NZ vacating O_donor; a2: HD1 -> O_donor; then 1b -> 3.40 A)
            s1a1_dir = out_dir / "seg1a1_pt"
            s1a1_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {nz},{cg},{d_seed_nz_cg:.3f}\n"
                f"  distance: {nz},{he2},{d_nz_he2_0:.3f}\n"
                f"  distance: {od1},{h_od1},0.990\n"
                f"{keep_xh_seg1_lines}\n"
                "$scan\n"
                "  mode=concerted\n"
                f"  1: {d_seed_nz_cg:.3f}, 1.85, 10\n"
                f"  2: {d_nz_he2_0:.3f}, 1.05, 10\n"
                "$end\n"
            )
            run_xtb_job(seed_xyz, s1a1_body, mm_pcem, q_tot, s1a1_dir, n_cores=n_cores, opt=True)
            s1a1_frames = parse_xtb_scan_log(s1a1_dir / "xtbscan.log", len(atoms))
            seg1_frames.extend(s1a1_frames)

            c_1a1 = s1a1_frames[-1][1]
            s1a1_end_xyz = s1a1_dir / "seg1a1_end.xyz"
            write_xyz(atoms, c_1a1, s1a1_end_xyz, "seg1a1_end")
            d_nc_1a1 = float(np.linalg.norm(c_1a1[nz - 1] - c_1a1[cg - 1]))
            d_od_h_1a1 = float(np.linalg.norm(c_1a1[o_donor - 1] - c_1a1[h_od1 - 1]))

            s1a2_dir = out_dir / "seg1a2_pt"
            s1a2_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {nz},{cg},{d_nc_1a1:.3f}\n"
                f"  distance: {o_donor},{h_od1},{d_od_h_1a1:.3f}\n"
                f"  distance: {nz},{he2},1.020\n"
                f"{keep_xh_seg1_lines}\n"
                "$scan\n"
                "  mode=concerted\n"
                f"  1: {d_nc_1a1:.3f}, 2.15, 10\n"
                f"  2: {d_od_h_1a1:.3f}, 1.05, 10\n"
                "$end\n"
            )
            run_xtb_job(s1a1_end_xyz, s1a2_body, mm_pcem, q_tot, s1a2_dir, n_cores=n_cores, opt=True)
            s1a2_frames = parse_xtb_scan_log(s1a2_dir / "xtbscan.log", len(atoms))
            seg1_frames.extend(s1a2_frames[1:])

            c_1a = s1a2_frames[-1][1]
            s1a_end_xyz = s1a2_dir / "seg1a2_end.xyz"
            write_xyz(atoms, c_1a, s1a_end_xyz, "seg1a2_end")
            oe_acceptor_1b = o_donor
        else:
            # Case A (or Case C fallback): Bidentate O_donor (HE2->NZ) != O_other (HD1->O_other)
            oe_acceptor_1b = o_other
            d_oe_hod1_0 = float(np.linalg.norm(seed_coords[o_other - 1] - seed_coords[h_od1 - 1]))
            s1a_dir = out_dir / "seg1a_pt"
            s1a_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {nz},{cg},{d_seed_nz_cg:.3f}\n"
                f"  distance: {nz},{he2},{d_nz_he2_0:.3f}\n"
                f"  distance: {o_other},{h_od1},{d_oe_hod1_0:.3f}\n"
                f"{keep_xh_seg1_lines}\n"
                "$scan\n"
                "  mode=concerted\n"
                f"  1: {d_seed_nz_cg:.3f}, 2.15, 10\n"
                f"  2: {d_nz_he2_0:.3f}, 1.05, 10\n"
                f"  3: {d_oe_hod1_0:.3f}, 1.05, 10\n"
                "$end\n"
            )
            run_xtb_job(seed_xyz, s1a_body, mm_pcem, q_tot, s1a_dir, n_cores=n_cores, opt=True)
            s1a_frames = parse_xtb_scan_log(s1a_dir / "xtbscan.log", len(atoms))
            seg1_frames.extend(s1a_frames)

            c_1a = s1a_frames[-1][1]
            s1a_end_xyz = s1a_dir / "seg1a_end.xyz"
            write_xyz(atoms, c_1a, s1a_end_xyz, "seg1a_end")

        d_nc_1a = float(np.linalg.norm(c_1a[nz - 1] - c_1a[cg - 1]))
        d_nh_1a = float(np.linalg.norm(c_1a[nz - 1] - c_1a[he2 - 1]))
        d_oh_1a = float(np.linalg.norm(c_1a[oe_acceptor_1b - 1] - c_1a[h_od1 - 1]))
        seg1_body = (
            "$fix\n"
            f"  atoms: {frozen_str}\n"
            "$constrain\n"
            "  force constant=0.5\n"
            f"  distance: {nz},{cg},{d_nc_1a:.3f}\n"
            f"  distance: {nz},{he2},{d_nh_1a:.3f}\n"
            f"  distance: {oe_acceptor_1b},{h_od1},{d_oh_1a:.3f}\n"
            f"{keep_xh_seg1_lines}\n"
            "$scan\n"
            "  mode=concerted\n"
            f"  1: {d_nc_1a:.3f}, 3.40, 10\n"
            f"  2: {d_nh_1a:.3f}, 1.02, 10\n"
            f"  3: {d_oh_1a:.3f}, 0.99, 10\n"
            "$end\n"
        )
        run_xtb_job(s1a_end_xyz, seg1_body, mm_pcem, q_tot, seg1_dir, n_cores=n_cores, opt=True)
        seg1_frames.extend(parse_xtb_scan_log(seg1_dir / "xtbscan.log", len(atoms))[1:])
    else:
        keep_xh_3h_seg1 = "\n".join(
            f"  distance: {xd2},{hx},0.99" for hx in k["asx_hxd2"]
        )
        seg1_body = (
            "$fix\n"
            f"  atoms: {frozen_str}\n"
            "$constrain\n"
            "  force constant=0.5\n"
            f"  distance: {nz},{cg},{d_seed_nz_cg:.3f}\n"
            f"{keep_xh_3h_seg1}\n"
            "$scan\n"
            f"  1: {d_seed_nz_cg:.3f}, 3.40, 18\n"
            "$end\n"
        )
        run_xtb_job(seed_xyz, seg1_body, mm_pcem, q_tot, seg1_dir, n_cores=n_cores, opt=True)
        seg1_frames = parse_xtb_scan_log(seg1_dir / "xtbscan.log", len(atoms))

    seg1_d = [float(np.linalg.norm(c[nz - 1] - c[cg - 1])) for _, c in seg1_frames]
    seg1_e = [e for e, _ in seg1_frames]
    if norm_var == "TI_ASP_3H":
        valid_mc_idxs = [
            i for i, (_, c) in enumerate(seg1_frames)
            if seg1_d[i] >= 2.80
            and _count_h(c, nz) == 2
            and _count_h(c, xd2) == 1
            and _count_h(c, od1) == 0
            and (_count_h(c, oe1) + _count_h(c, oe2)) == 0
        ]
    else:
        valid_mc_idxs = [
            i for i, (_, c) in enumerate(seg1_frames)
            if seg1_d[i] >= 2.80 and _count_h(c, nz) == 2 and _count_h(c, xd2) == exp_xd2_ti_nh
        ]
    mc_neutral_found = len(valid_mc_idxs) > 0
    mc_idx = min(valid_mc_idxs, key=lambda i: seg1_e[i]) if mc_neutral_found else (len(seg1_frames) - 1)

    valid_ts1_idxs = [i for i, d in enumerate(seg1_d) if 1.60 <= d <= 2.60]
    ts1_window_found = len(valid_ts1_idxs) > 0
    ts1_idx = max(valid_ts1_idxs, key=lambda i: seg1_e[i]) if ts1_window_found else int(np.argmax(seg1_e))

    e_mc = seg1_e[mc_idx]
    e_ts1 = seg1_e[ts1_idx]
    dE_ts1 = (e_ts1 - e_mc) * HARTREE_TO_KCAL

    # Segment 2: TI -> Product forward scan
    seg2_energies_all: list[float] = []
    seg2_coords_all: list[np.ndarray] = []

    if norm_var == "TI_ASP_3H":
        pairs_2a = [
            (float(np.linalg.norm(seed_coords[oe - 1] - seed_coords[hz - 1])), oe, hz)
            for oe in (k["glu_oe1"], k["glu_oe2"])
            for hz in k["lys_hz"]
        ]
        d0_2a, oe_near, hz_near = min(pairs_2a, key=lambda x: x[0])
        keep_xh_3h_lines = "\n".join(f"  distance: {xd2},{hx},0.99" for hx in k["asx_hxd2"])

        if d0_2a <= 1.15:
            ran_seg2a = False
            s2b_start_xyz = seed_xyz
            c_2a = seed_coords
        else:
            ran_seg2a = True
            s2a_dir = out_dir / "seg2a_pt"
            if d_seed_nz_cg > 1.41:
                s2a_scan_block = (
                    "$scan\n"
                    "  mode=concerted\n"
                    f"  1: {d0_2a:.3f}, 1.02, 8\n"
                    f"  2: {d_seed_nz_cg:.3f}, 1.40, 8\n"
                )
            else:
                s2a_scan_block = (
                    "$scan\n"
                    f"  1: {d0_2a:.3f}, 1.02, 8\n"
                )
            s2a_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {oe_near},{hz_near},{d0_2a:.3f}\n"
                f"  distance: {nz},{cg},{d_seed_nz_cg:.3f}\n"
                f"{keep_xh_3h_lines}\n"
                f"{s2a_scan_block}"
                "$end\n"
            )
            run_xtb_job(seed_xyz, s2a_body, mm_pcem, q_tot, s2a_dir, n_cores=n_cores, opt=True)
            s2a_frames = parse_xtb_scan_log(s2a_dir / "xtbscan.log", len(atoms))
            seg2_energies_all.extend(e for e, _ in s2a_frames)
            seg2_coords_all.extend(c for _, c in s2a_frames)

            s2b_start_xyz = s2a_dir / "seg2a_end.xyz"
            c_2a = s2a_frames[-1][1]
            write_xyz(atoms, c_2a, s2b_start_xyz, "seg2a_end")

        d_cg_x0 = float(np.linalg.norm(c_2a[cg - 1] - c_2a[xd2 - 1]))
        d_x_h0 = float(np.linalg.norm(c_2a[xd2 - 1] - c_2a[hz_near - 1]))
        d_nc_2a = float(np.linalg.norm(c_2a[nz - 1] - c_2a[cg - 1]))
        s2b_dir = out_dir / "seg2b_prod"
        s2b_body = (
            "$fix\n"
            f"  atoms: {frozen_str}\n"
            "$constrain\n"
            "  force constant=0.5\n"
            f"  distance: {cg},{xd2},{d_cg_x0:.3f}\n"
            f"  distance: {xd2},{hz_near},{d_x_h0:.3f}\n"
            f"  distance: {nz},{cg},{d_nc_2a:.3f}\n"
            f"{keep_xh_3h_lines}\n"
            "$scan\n"
            "  mode=concerted\n"
            f"  1: {d_cg_x0:.3f}, 2.85, 14\n"
            f"  2: {d_x_h0:.3f}, 0.99, 14\n"
            f"  3: {d_nc_2a:.3f}, 1.36, 14\n"
            "$end\n"
        )
        run_xtb_job(s2b_start_xyz, s2b_body, mm_pcem, q_tot, s2b_dir, n_cores=n_cores, opt=True)
        s2b_frames = parse_xtb_scan_log(s2b_dir / "xtbscan.log", len(atoms))
        s2b_slice = s2b_frames[1:] if ran_seg2a else s2b_frames
        seg2_energies_all.extend(e for e, _ in s2b_slice)
        seg2_coords_all.extend(c for _, c in s2b_slice)
    else:
        # Neutral TI_ASP_4H / TI_ASN_5H with Fix 2 Case A (Bidentate) or Case B (Guarded Monodentate Sequential)
        # and Fix 3 2.85 A leaving-group departure cap
        assert he2 is not None and h_od1 is not None
        d_cg_x0 = float(np.linalg.norm(seed_coords[cg - 1] - seed_coords[xd2 - 1]))
        d_x_h0 = float(np.linalg.norm(seed_coords[xd2 - 1] - seed_coords[he2 - 1]))
        x_h_target = 0.99 if norm_var == "TI_ASP_4H" else 1.04
        x_cg_target = 2.85
        keep_xh_lines = "\n".join(
            f"  distance: {xd2},{hx},{x_h_target:.2f}" for hx in k["asx_hxd2"]
        )

        if glu_routing_mode == "MONODENTATE_SEQ":
            s2a1_dir = out_dir / "seg2a1_pt"
            s2a1_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {cg},{xd2},{d_cg_x0:.3f}\n"
                f"  distance: {xd2},{he2},{d_x_h0:.3f}\n"
                f"  distance: {od1},{h_od1},0.990\n"
                f"{keep_xh_lines}\n"
                "$scan\n"
                "  mode=concerted\n"
                f"  1: {d_cg_x0:.3f}, 1.65, 10\n"
                f"  2: {d_x_h0:.3f}, {x_h_target + 0.05:.2f}, 10\n"
                "$end\n"
            )
            run_xtb_job(seed_xyz, s2a1_body, mm_pcem, q_tot, s2a1_dir, n_cores=n_cores, opt=True)
            s2a1_frames = parse_xtb_scan_log(s2a1_dir / "xtbscan.log", len(atoms))
            seg2_energies_all.extend(e for e, _ in s2a1_frames)
            seg2_coords_all.extend(c for _, c in s2a1_frames)

            c_2a1 = s2a1_frames[-1][1]
            s2a1_end_xyz = s2a1_dir / "seg2a1_end.xyz"
            write_xyz(atoms, c_2a1, s2a1_end_xyz, "seg2a1_end")
            d_cx_2a1 = float(np.linalg.norm(c_2a1[cg - 1] - c_2a1[xd2 - 1]))
            d_od_h_2a1 = float(np.linalg.norm(c_2a1[o_donor - 1] - c_2a1[h_od1 - 1]))
            xh_lock_2a2 = 1.02 if norm_var == "TI_ASP_4H" else 1.04

            s2a2_dir = out_dir / "seg2a2_pt"
            s2a2_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {cg},{xd2},{d_cx_2a1:.3f}\n"
                f"  distance: {o_donor},{h_od1},{d_od_h_2a1:.3f}\n"
                f"  distance: {xd2},{he2},{xh_lock_2a2:.3f}\n"
                f"{keep_xh_lines}\n"
                "$scan\n"
                "  mode=concerted\n"
                f"  1: {d_cx_2a1:.3f}, 1.85, 10\n"
                f"  2: {d_od_h_2a1:.3f}, 1.05, 10\n"
                "$end\n"
            )
            run_xtb_job(s2a1_end_xyz, s2a2_body, mm_pcem, q_tot, s2a2_dir, n_cores=n_cores, opt=True)
            s2a2_frames = parse_xtb_scan_log(s2a2_dir / "xtbscan.log", len(atoms))
            seg2_energies_all.extend(e for e, _ in s2a2_frames[1:])
            seg2_coords_all.extend(c for _, c in s2a2_frames[1:])

            c_2a = s2a2_frames[-1][1]
            s2a_end_xyz = s2a2_dir / "seg2a2_end.xyz"
            write_xyz(atoms, c_2a, s2a_end_xyz, "seg2a2_end")
            oe_acceptor_2b = o_donor
        else:
            oe_acceptor_2b = o_other
            d_oe_hod1_0 = float(np.linalg.norm(seed_coords[o_other - 1] - seed_coords[h_od1 - 1]))
            s2a_dir = out_dir / "seg2a_pt"
            s2a_body = (
                "$fix\n"
                f"  atoms: {frozen_str}\n"
                "$constrain\n"
                "  force constant=0.5\n"
                f"  distance: {cg},{xd2},{d_cg_x0:.3f}\n"
                f"  distance: {xd2},{he2},{d_x_h0:.3f}\n"
                f"  distance: {o_other},{h_od1},{d_oe_hod1_0:.3f}\n"
                f"  distance: {nz},{cg},{d_seed_nz_cg:.3f}\n"
                f"{keep_xh_lines}\n"
                "$scan\n"
                "  mode=concerted\n"
                f"  1: {d_cg_x0:.3f}, 1.85, 10\n"
                f"  2: {d_x_h0:.3f}, {x_h_target + 0.05:.2f}, 10\n"
                f"  3: {d_oe_hod1_0:.3f}, 1.05, 10\n"
                f"  4: {d_seed_nz_cg:.3f}, 1.38, 10\n"
                "$end\n"
            )
            run_xtb_job(seed_xyz, s2a_body, mm_pcem, q_tot, s2a_dir, n_cores=n_cores, opt=True)
            s2a_frames = parse_xtb_scan_log(s2a_dir / "xtbscan.log", len(atoms))
            seg2_energies_all.extend(e for e, _ in s2a_frames)
            seg2_coords_all.extend(c for _, c in s2a_frames)

            c_2a = s2a_frames[-1][1]
            s2a_end_xyz = s2a_dir / "seg2a_end.xyz"
            write_xyz(atoms, c_2a, s2a_end_xyz, "seg2a_end")

        d_cx_2a = float(np.linalg.norm(c_2a[cg - 1] - c_2a[xd2 - 1]))
        d_xh_2a = float(np.linalg.norm(c_2a[xd2 - 1] - c_2a[he2 - 1]))
        d_oeh_2a = float(np.linalg.norm(c_2a[oe_acceptor_2b - 1] - c_2a[h_od1 - 1]))

        s2_dir = out_dir / "seg2_prod"
        s2_body = (
            "$fix\n"
            f"  atoms: {frozen_str}\n"
            "$constrain\n"
            "  force constant=0.5\n"
            f"  distance: {cg},{xd2},{d_cx_2a:.3f}\n"
            f"  distance: {xd2},{he2},{d_xh_2a:.3f}\n"
            f"  distance: {oe_acceptor_2b},{h_od1},{d_oeh_2a:.3f}\n"
            f"{keep_xh_lines}\n"
            "$scan\n"
            "  mode=concerted\n"
            f"  1: {d_cx_2a:.3f}, {x_cg_target:.2f}, 10\n"
            f"  2: {d_xh_2a:.3f}, {x_h_target:.2f}, 10\n"
            f"  3: {d_oeh_2a:.3f}, 0.99, 10\n"
            "$end\n"
        )
        run_xtb_job(s2a_end_xyz, s2_body, mm_pcem, q_tot, s2_dir, n_cores=n_cores, opt=True)
        s2_frames = parse_xtb_scan_log(s2_dir / "xtbscan.log", len(atoms))
        seg2_energies_all.extend(e for e, _ in s2_frames[1:])
        seg2_coords_all.extend(c for _, c in s2_frames[1:])

    exp_xd2_prod_nh = 3 if norm_var == "TI_ASN_5H" else 2
    exp_glu_prod_nh = 0 if norm_var == "TI_ASP_3H" else 1
    valid_prod_idxs = [
        i for i, c in enumerate(seg2_coords_all)
        if float(np.linalg.norm(c[cg - 1] - c[xd2 - 1])) >= 2.35
        and _count_h(c, xd2) == exp_xd2_prod_nh
        and _count_h(c, od1) == 0
        and (_count_h(c, oe1) + _count_h(c, oe2)) == exp_glu_prod_nh
    ]
    prod_valid_found = len(valid_prod_idxs) > 0
    prod_idx = min(valid_prod_idxs, key=lambda i: seg2_energies_all[i]) if prod_valid_found else (len(seg2_energies_all) - 1)
    ts2_idx = int(np.argmax(seg2_energies_all))

    e_ts2 = seg2_energies_all[ts2_idx]
    e_prod = seg2_energies_all[prod_idx]
    dE_ts2 = (e_ts2 - e_mc) * HARTREE_TO_KCAL
    dE_eff = max(dE_ts1, dE_ts2)
    dE_rxn = (e_prod - e_mc) * HARTREE_TO_KCAL

    f_idx0 = [i - 1 for i in cluster["frozen_1based"]]
    bb_o_idx0 = [i for i, a in enumerate(atoms) if a["name"] == "O" and a["res_uid"][2] != "HOH"]
    all_coords = [c for _, c in seg1_frames] + seg2_coords_all
    max_anchor_disp = max(
        float(np.max(np.linalg.norm(c[f_idx0] - init_coords[f_idx0], axis=1)))
        for c in all_coords
    )
    max_bbO_disp = (
        max(
            float(np.max(np.linalg.norm(c[bb_o_idx0] - init_coords[bb_o_idx0], axis=1)))
            for c in all_coords
        )
        if bb_o_idx0 else 0.0
    )

    step_jumps_seg1 = [abs(seg1_e[i + 1] - seg1_e[i]) * HARTREE_TO_KCAL for i in range(len(seg1_e) - 1)]
    step_jumps_seg2 = [abs(seg2_energies_all[i + 1] - seg2_energies_all[i]) * HARTREE_TO_KCAL for i in range(len(seg2_energies_all) - 1)]
    max_step_jump = max(step_jumps_seg1 + step_jumps_seg2)

    # Exact stationary/TS geometry exports (Spec v2.1 Fix 4)
    mc_end = seg1_frames[mc_idx][1]
    ts1_coords = seg1_frames[ts1_idx][1]
    ts2_coords = seg2_coords_all[ts2_idx]
    prod_end = seg2_coords_all[prod_idx]

    d_mc_nz_cg = float(np.linalg.norm(mc_end[nz - 1] - mc_end[cg - 1]))
    d_mc_cg_od1 = float(np.linalg.norm(mc_end[cg - 1] - mc_end[od1 - 1]))
    d_mc_cg_xd2 = float(np.linalg.norm(mc_end[cg - 1] - mc_end[xd2 - 1]))
    lys_nh_dists_mc = sorted(
        round(float(np.linalg.norm(mc_end[nz - 1] - mc_end[h])), 3)
        for h in nonlink_h_idxs
        if float(np.linalg.norm(mc_end[nz - 1] - mc_end[h])) <= 1.25
    )

    d_prod_nz_cg = float(np.linalg.norm(prod_end[nz - 1] - prod_end[cg - 1]))
    d_prod_cg_xd2 = float(np.linalg.norm(prod_end[cg - 1] - prod_end[xd2 - 1]))
    leave_oh_dists = sorted(
        float(np.linalg.norm(prod_end[xd2 - 1] - prod_end[h]))
        for h in nonlink_h_idxs
        if float(np.linalg.norm(prod_end[xd2 - 1] - prod_end[h])) <= 1.25
    )

    key_geoms_dir = out_dir / "key_geoms"
    key_geoms_dir.mkdir(exist_ok=True)
    write_xyz(atoms, mc_end, key_geoms_dir / "mc.xyz", f"MC E_xtb={e_mc:.6f}")
    write_xyz(atoms, ts1_coords, key_geoms_dir / "ts1.xyz", f"TS1 E_xtb={e_ts1:.6f}")
    write_xyz(atoms, seed_coords, key_geoms_dir / "ti.xyz", f"TI E_xtb={e_ti:.6f}")
    write_xyz(atoms, ts2_coords, key_geoms_dir / "ts2.xyz", f"TS2 E_xtb={e_ts2:.6f}")
    write_xyz(atoms, prod_end, key_geoms_dir / "prod.xyz", f"Prod E_xtb={e_prod:.6f}")

    # Spec v2.1 Fix 5: Dual bare-MM Coulomb clash gate strictly over the 5 exported key_geoms
    frozen_set = set(cluster["frozen_1based"])
    unfrz_heavy_idx0 = [i for i, a in enumerate(atoms) if a["elem"] != "H" and (i + 1) not in frozen_set]
    unfrz_h_idx0 = [i for i, a in enumerate(atoms) if a["elem"] == "H" and (i + 1) not in frozen_set]
    mm_coords_arr = np.asarray(mm_pcem["coords_A"], dtype=float)
    mm_charges_arr = np.asarray(mm_pcem["charges"], dtype=float)
    mm_neg_coords_arr = mm_coords_arr[mm_charges_arr < -0.10]

    key5_coords = [mc_end, ts1_coords, seed_coords, ts2_coords, prod_end]
    min_key5_uHv_any_mm = min(
        float(np.min(np.linalg.norm(c[unfrz_heavy_idx0][:, None, :] - mm_coords_arr[None, :, :], axis=2)))
        for c in key5_coords
    ) if unfrz_heavy_idx0 and len(mm_coords_arr) > 0 else 999.0
    min_key5_uH_mm_neg = min(
        float(np.min(np.linalg.norm(c[unfrz_h_idx0][:, None, :] - mm_neg_coords_arr[None, :, :], axis=2)))
        for c in key5_coords
    ) if unfrz_h_idx0 and len(mm_neg_coords_arr) > 0 else 999.0

    # Spec v2.1 Fix 6: Machine-readable 7-point per-snapshot QC gate (qmmm_snap_valid)
    d_ts1_nz_cg = float(np.linalg.norm(ts1_coords[nz - 1] - ts1_coords[cg - 1]))
    d_ts2_nz_he2 = float(np.linalg.norm(ts2_coords[nz - 1] - ts2_coords[he2 - 1])) if he2 is not None else 999.0
    qc_i = ti_final_ok
    qc_ii = mc_neutral_found and (d_mc_nz_cg >= 2.80)
    qc_iii = ts1_window_found and (1.60 <= d_ts1_nz_cg <= 2.60)
    qc_iv = (glu_routing_mode in ("BIDENTATE", "MONODENTATE_SEQ") and d_ts2_nz_he2 >= 1.80) if norm_var in ("TI_ASP_4H", "TI_ASN_5H") else True
    qc_v = (
        prod_valid_found
        and d_prod_nz_cg <= 1.40
        and d_prod_cg_xd2 >= 2.35
        and _count_h(prod_end, xd2) == exp_xd2_prod_nh
        and _count_h(prod_end, od1) == 0
        and (_count_h(prod_end, oe1) + _count_h(prod_end, oe2)) == exp_glu_prod_nh
    )
    qc_vi = (
        min_key5_uHv_any_mm >= 1.40
        and min_key5_uH_mm_neg >= 1.30
        and max_anchor_disp <= 0.02
        and max_bbO_disp <= 0.15
    )
    qc_vii = max_step_jump <= 18.0
    qmmm_qc_checks = {
        "i_ti_neutral_syn": bool(qc_i),
        "ii_mc_neutral": bool(qc_ii),
        "iii_ts1_window": bool(qc_iii),
        "iv_ts2_clean_relay": bool(qc_iv),
        "v_prod_intact_neutral": bool(qc_v),
        "vi_mm_clearance_and_anchors": bool(qc_vi),
        "vii_smooth_scan": bool(qc_vii),
    }
    qmmm_snap_valid = all(qmmm_qc_checks.values())

    elapsed = time.time() - t0
    res = {
        "variant": norm_var,
        "pdb_path": str(pdb_path),
        "embedding_mode": "xtb_pcem_14A_M1_M2_no_alpb",
        "n_atoms": cluster["n_atoms"],
        "q_total": q_tot,
        "sum_z": cluster["sum_z"],
        "n_electrons": cluster["n_electrons"],
        "even_electron_ok": (cluster["n_electrons"] % 2 == 0),
        "n_pcem_charges": mm_pcem["n_pcem_charges"],
        "water_model_detected": mm_pcem["water_model_detected"],
        "n_m1_zeroed": mm_pcem["n_m1_zeroed"],
        "q_m1_zeroed_sum": mm_pcem["q_m1_zeroed_sum"],
        "q_mm_before": mm_pcem["q_mm_before"],
        "q_mm_after": mm_pcem["q_mm_after"],
        "m1_m2_charge_conservation_err": mm_pcem["m1_m2_charge_conservation_err"],
        "min_pcem_to_qm_heavy_A": mm_pcem["min_pcem_to_qm_heavy_A"],
        "n_frozen_anchors": len(cluster["frozen_1based"]),
        "max_anchor_disp_A": round(max_anchor_disp, 5),
        "max_bbO_disp_A": round(max_bbO_disp, 5),
        "included_sc": cluster["included_sc"],
        "included_sc_2nd_shell": cluster["included_sc_2nd_shell"],
        "included_bb": cluster["included_bb"],
        "included_waters": cluster["included_waters"],
        "unfrozen_exit_waters": cluster["unfrozen_exit_waters"],
        "n_unfrozen_exit_waters": len(cluster["unfrozen_exit_waters"]),
        "frozen_waters": cluster["frozen_waters"],
        "included_charged_env": cluster["included_charged_env"],
        "he2_replaced": cluster["he2_replaced"],
        "pre_c0_d_syn_A": cluster["pre_c0_d_syn_A"],
        "pre_c0_d_reach_A": cluster["pre_c0_d_reach_A"],
        "ti_unrestrained_stable": ti_unrestrained_stable,
        "ti_guarded_rerun": ti_guarded_rerun,
        "ti_final_status": ti_final_reason,
        "d_nz_cg_ti_free_A": round(d_nz_cg_free, 3),
        "glu_routing_mode": glu_routing_mode,
        "oxyanion_donor": oxy_info["oxyanion_donor"],
        "d_oxy_oh_A": oxy_info["d_oxy_oh_A"],
        "ti_d_o_other_od1_A": round(d_other_od1, 3) if not math.isnan(d_other_od1) else None,
        "ti_d_o_donor_od1_A": round(d_donor_od1, 3) if not math.isnan(d_donor_od1) else None,
        "n_seg1_pts": len(seg1_frames),
        "n_seg2_pts": len(seg2_energies_all),
        "mc_frame_idx": mc_idx,
        "ts1_frame_idx": ts1_idx,
        "ts2_frame_idx": ts2_idx,
        "prod_frame_idx": prod_idx,
        "e_ti_Eh": round(e_ti, 6),
        "e_mc_Eh": round(e_mc, 6),
        "e_ts1_Eh": round(e_ts1, 6),
        "e_ts2_Eh": round(e_ts2, 6),
        "e_prod_Eh": round(e_prod, 6),
        "dE_TS1_kcal": round(dE_ts1, 2),
        "dE_TI_kcal": round((e_ti - e_mc) * HARTREE_TO_KCAL, 2),
        "dE_TS2_kcal": round(dE_ts2, 2),
        "dE_dag_eff_kcal": round(dE_eff, 2),
        "dE_rxn_kcal": round(dE_rxn, 2),
        "max_step_jump_kcal": round(max_step_jump, 2),
        "mc_end_d_nz_cg_A": round(d_mc_nz_cg, 3),
        "mc_end_d_cg_od1_A": round(d_mc_cg_od1, 3),
        "mc_end_d_cg_xd2_A": round(d_mc_cg_xd2, 3),
        "mc_end_lys_nh_A": lys_nh_dists_mc,
        "ts1_d_nz_cg_A": round(d_ts1_nz_cg, 3),
        "ts2_d_nz_he2_A": round(d_ts2_nz_he2, 3),
        "prod_end_d_nz_cg_A": round(d_prod_nz_cg, 3),
        "prod_end_d_cg_xd2_A": round(d_prod_cg_xd2, 3),
        "prod_end_leave_xh_A": [round(x, 3) for x in leave_oh_dists],
        "min_key5_uHv_any_mm_A": round(min_key5_uHv_any_mm, 3),
        "min_key5_uH_mm_neg_A": round(min_key5_uH_mm_neg, 3),
        "qmmm_qc_checks": qmmm_qc_checks,
        "qmmm_snap_valid": bool(qmmm_snap_valid),
        "wall_sec": round(elapsed, 2),
    }
    (out_dir / f"xtb_scan_{norm_var.lower()}_summary.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2), flush=True)
    return res


def assert_dry_test_7_points(res: dict[str, Any]) -> None:
    assert 65 <= res["n_atoms"] <= 165, f"n_atoms={res['n_atoms']}"
    assert res["even_electron_ok"], "Odd electrons"
    assert res["n_pcem_charges"] > 100, f"n_pcem_charges={res['n_pcem_charges']}"
    assert res["n_m1_zeroed"] >= 3, f"n_m1_zeroed={res['n_m1_zeroed']}"
    assert res["m1_m2_charge_conservation_err"] < 1e-10, f"M1->M2 err={res['m1_m2_charge_conservation_err']}"
    assert res["max_anchor_disp_A"] <= 0.02, f"max_anchor_disp={res['max_anchor_disp_A']} > 0.02 A"
    assert res["max_bbO_disp_A"] <= 0.15, f"max_bbO_disp={res['max_bbO_disp_A']} > 0.15 A"
    assert res["mc_end_d_nz_cg_A"] >= 2.80, f"MC d(NZ-CG)={res['mc_end_d_nz_cg_A']} < 2.80 A"
    assert res["mc_end_d_cg_od1_A"] <= 1.28, f"MC d(CG-OD1)={res['mc_end_d_cg_od1_A']} > 1.28 A"
    assert res["mc_end_d_cg_xd2_A"] <= 1.40, f"MC d(CG-OD2)={res['mc_end_d_cg_xd2_A']} > 1.40 A"
    assert len(res["mc_end_lys_nh_A"]) == 2 and all(d <= 1.08 for d in res["mc_end_lys_nh_A"]), f"MC Lys NH={res['mc_end_lys_nh_A']}"
    assert 1.60 <= res["ts1_d_nz_cg_A"] <= 2.60, f"TS1 d(NZ-CG)={res['ts1_d_nz_cg_A']}"
    assert res["prod_end_d_nz_cg_A"] <= 1.40, f"Prod d(NZ-CG)={res['prod_end_d_nz_cg_A']} > 1.40 A"
    assert res["prod_end_d_cg_xd2_A"] >= 2.35, f"Prod d(CG-OD2)={res['prod_end_d_cg_xd2_A']} < 2.35 A"
    expected_xh = 3 if res["variant"] == "TI_ASN_5H" else 2
    assert len(res["prod_end_leave_xh_A"]) == expected_xh and all(d <= 1.08 for d in res["prod_end_leave_xh_A"]), f"Prod leave XH={res['prod_end_leave_xh_A']}"
    assert res["min_key5_uHv_any_mm_A"] >= 1.40, f"min_key5_uHv_any_mm={res['min_key5_uHv_any_mm_A']} < 1.40 A"
    assert res["min_key5_uH_mm_neg_A"] >= 1.30, f"min_key5_uH_mm_neg={res['min_key5_uH_mm_neg_A']} < 1.30 A"
    assert 5.0 <= res["dE_dag_eff_kcal"] <= 45.0, f"dE_dag_eff={res['dE_dag_eff_kcal']}"
    assert res["max_step_jump_kcal"] <= 18.0, f"max_step_jump={res['max_step_jump_kcal']} > 18.0 kcal"
    assert res["dE_rxn_kcal"] <= 5.0, f"dE_rxn={res['dE_rxn_kcal']} > +5.0 kcal"
    assert res["qmmm_snap_valid"], f"qmmm_snap_valid=False: {res['qmmm_qc_checks']}"
    assert res["wall_sec"] <= 900.0, f"wall_sec={res['wall_sec']} > 900 s"


def main() -> int:
    ap = argparse.ArgumentParser(description="Round 2 Workstream C xtb 6.5.1 PCEM TI-Seeded Scan")
    ap.add_argument("--pdb", type=Path, required=True)
    ap.add_argument("--variant", required=True, choices=["TI_ASP_4H", "TI_ASP_3H", "TI_ASN", "TI_ASN_5H"])
    ap.add_argument("--lys", required=True, help="e.g. C:31")
    ap.add_argument("--asx", required=True, help="e.g. D:117")
    ap.add_argument("--glu", required=True, help="e.g. C:77")
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--cores", type=int, default=4)
    ap.add_argument("--mm-cutoff", type=float, default=14.0)
    ap.add_argument("--charged-cutoff", type=float, default=4.5)
    ap.add_argument("--batch-pdbs", nargs="+", type=Path, default=None, help="Optional snapshot PDB list for union charged-residue consistency")
    ap.add_argument("--oxyanion-mode", choices=["auto", "off", "force_3h"], default="auto")
    ap.add_argument("--no-qm-2nd-shell-polar", action="store_true", help="Disable 2nd-shell polar H-bond partner promotion in OXYANION_YOH_3H")
    ap.add_argument("--dry-carve-only", action="store_true", help="Carve QM+PCEM cluster, assert invariants, print JSON, and exit without running xtb")
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    lys_loc = tuple(args.lys.split(":"))  # type: ignore[assignment]
    asx_loc = tuple(args.asx.split(":"))  # type: ignore[assignment]
    glu_loc = tuple(args.glu.split(":"))  # type: ignore[assignment]
    qm_2nd_shell_polar = not args.no_qm_2nd_shell_polar

    force_charged_keys = (
        compute_union_charged_keys(
            args.batch_pdbs, args.variant, lys_loc, asx_loc, glu_loc, charged_cutoff_A=args.charged_cutoff
        )
        if args.batch_pdbs
        else None
    )

    if args.dry_carve_only:
        eff_var, oxy_info = _resolve_oxyanion_dispatch(
            args.pdb, args.variant, lys_loc, asx_loc, glu_loc, oxyanion_mode=args.oxyanion_mode
        )
        cluster = carve_first_shell_cluster(
            args.pdb, eff_var, lys_loc, asx_loc, glu_loc,
            mm_cutoff_A=args.mm_cutoff, charged_cutoff_A=args.charged_cutoff,
            force_charged_keys=force_charged_keys,
            qm_2nd_shell_polar=qm_2nd_shell_polar,
        )
        mm = cluster["mm_pcem"]
        assert mm["m1_m2_charge_conservation_err"] < 1e-12, f"M1->M2 err={mm['m1_m2_charge_conservation_err']}"
        out = {
            "pdb": str(args.pdb),
            "variant": cluster["variant"],
            "glu_routing_mode": oxy_info["glu_routing_mode"],
            "oxyanion_donor": oxy_info["oxyanion_donor"],
            "d_oxy_oh_A": oxy_info["d_oxy_oh_A"],
            "d_glu_od1_min_A": oxy_info["d_glu_od1_min_A"],
            "n_atoms": cluster["n_atoms"],
            "q_total": cluster["q_total"],
            "n_electrons": cluster["n_electrons"],
            "even_electron_ok": (cluster["n_electrons"] % 2 == 0),
            "n_pcem_charges": mm["n_pcem_charges"],
            "n_m1_zeroed": mm["n_m1_zeroed"],
            "m1_m2_charge_conservation_err": mm["m1_m2_charge_conservation_err"],
            "triad_amber_templates": mm["triad_amber_templates"],
            "he2_replaced": cluster["he2_replaced"],
            "included_charged_env": cluster["included_charged_env"],
            "included_sc": cluster["included_sc"],
            "included_sc_2nd_shell": cluster["included_sc_2nd_shell"],
            "unfrozen_exit_waters": cluster["unfrozen_exit_waters"],
            "frozen_1based_count": len(cluster["frozen_1based"]),
        }
        print(json.dumps(out, indent=2), flush=True)
        return 0

    res = run_snapshot_scan(
        args.pdb, args.variant, lys_loc, asx_loc, glu_loc, args.outdir,
        n_cores=args.cores, mm_cutoff_A=args.mm_cutoff,
        charged_cutoff_A=args.charged_cutoff, force_charged_keys=force_charged_keys,
        oxyanion_mode=args.oxyanion_mode,
        qm_2nd_shell_polar=qm_2nd_shell_polar,
    )
    if args.dry_test:
        assert_dry_test_7_points(res)
        print("DRY_TEST_7_POINTS: PASS", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
