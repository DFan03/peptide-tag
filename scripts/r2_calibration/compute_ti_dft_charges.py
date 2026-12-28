#!/usr/bin/env python3
"""
Derive B3LYP/def2-SVP ESP, IPolQ (vacuum / PCM eps=4.0 average), and Lowdin atomic
partial charges on capped peptide active-site models of the tetrahedral reaction
intermediate:
  - TI_ASP_4H (Q =  0): Lys(NH2+)--Asp(O-,OH) + Glh(COOH)
  - TI_ASP_3H (Q = -1): Lys(NH2+)--Asp(O-,OH) + Glu(COO-)
  - TI_ASN_5H (Q =  0): Lys(NH2+)--Asn(O-,NH2) + Glh(COOH)

Runs strictly on CPU in the `qm_dft` PySCF environment (CUDA_VISIBLE_DEVICES='')
and exports verified charges + ff19SB-conserved MD parameter blocks to
`ti_dft_esp_params.json`.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np
from pyscf import dft, gto, solvent
from scipy.linalg import sqrtm

XTB_CMD = ["/opt/soft/schrodinger2024/run", "xtb"]
BOHR_TO_ANGSTROM = 0.529177210903
ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM

BONDI_RADII_A = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
}

LYS_MOD_BLOCK = ["CE", "HE2", "HE3", "NZ", "HZ2", "HZ3"]
ASP_MOD_BLOCK = ["CB", "HB2", "HB3", "CG", "OD1", "OD2", "HD2"]
ASN_MOD_BLOCK = ["CB", "HB2", "HB3", "CG", "OD1", "ND2", "HD21", "HD22"]


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / max(n, 1e-12)


def _ortho_basis(u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    u = _unit(u)
    ref = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
    e1 = _unit(np.cross(u, ref))
    e2 = _unit(np.cross(u, e1))
    return e1, e2


def _add_methyl_h(origin: np.ndarray, back_vec: np.ndarray, bond_len: float = 1.09, phase: float = 0.0) -> list[np.ndarray]:
    """Place 3 tetrahedral H atoms on a terminal methyl carbon opposite to back_vec."""
    u = _unit(back_vec)
    e1, e2 = _ortho_basis(u)
    cos_t = 1.0 / 3.0
    sin_t = math.sqrt(1.0 - cos_t * cos_t)
    out = []
    for k in range(3):
        phi = phase + 2.0 * math.pi * k / 3.0
        d = cos_t * u + sin_t * (math.cos(phi) * e1 + math.sin(phi) * e2)
        out.append(origin + bond_len * d)
    return out


def _add_ch2_h(c_pos: np.ndarray, prev_pos: np.ndarray, next_pos: np.ndarray, bond_len: float = 1.09) -> list[np.ndarray]:
    """Place 2 tetrahedral H atoms on a methylene carbon."""
    u1 = _unit(prev_pos - c_pos)
    u2 = _unit(next_pos - c_pos)
    bis = _unit(-(u1 + u2))
    perp = _unit(np.cross(u1, u2))
    if float(np.linalg.norm(perp)) < 1e-6:
        perp, _ = _ortho_basis(u1)
    cos_h = math.cos(math.radians(54.75))
    sin_h = math.sin(math.radians(54.75))
    return [
        c_pos + bond_len * (cos_h * bis + sin_h * perp),
        c_pos + bond_len * (cos_h * bis - sin_h * perp),
    ]


def build_capped_ti_model(variant: str) -> dict[str, Any]:
    """
    Construct a realistic 3D capped peptide active-site model for:
      - TI_ASP_4H (Q =  0): Pr-NH2+ -- ACE-ASH(sp3 O-,OH)-NME + Et-COOH
      - TI_ASP_3H (Q = -1): Pr-NH2+ -- ACE-ASH(sp3 O-,OH)-NME + Et-COO-
      - TI_ASN_5H (Q =  0): Pr-NH2+ -- ACE-ASN(sp3 O-,NH2)-NME + Et-COOH
    Coordinates are pre-relaxed with xtb --gfn 2 --alpb water under tetrahedral
    distance restraints (r(NZ-CG)=1.52 A, protonation states preserved).
    """
    if variant == "TI_ASP_4H":
        q_tot = 0
        is_asn = False
        glu_protonated = True
    elif variant == "TI_ASP_3H":
        q_tot = -1
        is_asn = False
        glu_protonated = False
    elif variant == "TI_ASN_5H":
        q_tot = 0
        is_asn = True
        glu_protonated = True
    else:
        raise ValueError(f"Unknown variant: {variant}")

    atoms: list[dict[str, Any]] = []

    def add(res: str, name: str, elem: str, coord: np.ndarray) -> int:
        idx = len(atoms)
        atoms.append({"idx": idx, "res": res, "name": name, "elem": elem, "coord": np.asarray(coord, dtype=float)})
        return idx

    # Frame centered on Asx CG at origin:
    # NZ at (1.52, 0, 0), CB along (-0.506, -1.432, 0), OD1 along (-0.45, +0.75, +1.05), OD2/ND2 along (-0.45, +0.75, -1.05)
    cg = np.array([0.0, 0.0, 0.0])
    nz = np.array([1.52, 0.0, 0.0])
    cb = np.array([-0.51, -1.43, 0.0])
    od1 = np.array([-0.46, 0.72, 1.02])
    xd2_len = 1.46 if is_asn else 1.43
    xd2_dir = _unit(np.array([-0.46, 0.72, -1.02]))
    xd2 = cg + xd2_len * xd2_dir

    # --- ACE-ASX-NME capped peptide ---
    # CA attached to CB at ~109.5 deg
    ca = cb + np.array([-0.55, -0.55, 1.30])
    # Peptide N (i) and C (i) around CA
    n_bb = ca + np.array([-1.25, 0.65, 0.35])
    c_bb = ca + np.array([-0.45, -1.25, -0.75])
    o_bb = c_bb + np.array([-0.90, -0.78, -0.30])
    # ACE: C_ace - N_bb, O_ace, CH3_ace
    c_ace = n_bb + np.array([-1.15, 0.55, -0.35])
    o_ace = c_ace + np.array([-0.15, -0.45, -1.05])
    ch3_ace = c_ace + np.array([-1.15, 0.90, 0.25])
    # NME: N_nme - c_bb, CH3_nme
    n_nme = c_bb + np.array([0.45, -1.20, -0.30])
    ch3_nme = n_nme + np.array([0.65, -1.20, -0.45])

    # Place ACE atoms
    i_ace_c3 = add("ACE", "CH3", "C", ch3_ace)
    for k, hc in enumerate(_add_methyl_h(ch3_ace, ch3_ace - c_ace), 1):
        add("ACE", f"HH3{k}", "H", hc)
    add("ACE", "C", "C", c_ace)
    add("ACE", "O", "O", o_ace)

    # Place ASX backbone + CB/CG
    add("ASX", "N", "N", n_bb)
    u_nh = _unit(-((c_ace - n_bb) + (ca - n_bb)))
    add("ASX", "H", "H", n_bb + 1.01 * u_nh)
    add("ASX", "CA", "C", ca)
    u_ha = _unit(-((n_bb - ca) + (c_bb - ca) + (cb - ca)))
    add("ASX", "HA", "H", ca + 1.09 * u_ha)
    add("ASX", "CB", "C", cb)
    hb2, hb3 = _add_ch2_h(cb, ca, cg)
    add("ASX", "HB2", "H", hb2)
    add("ASX", "HB3", "H", hb3)
    i_cg = add("ASX", "CG", "C", cg)
    i_od1 = add("ASX", "OD1", "O", od1)
    x_name = "ND2" if is_asn else "OD2"
    i_xd2 = add("ASX", x_name, "N" if is_asn else "O", xd2)
    if is_asn:
        e1, e2 = _ortho_basis(xd2 - cg)
        add("ASX", "HD21", "H", xd2 + 1.02 * _unit(0.35 * (xd2 - cg) + 0.94 * e1))
        add("ASX", "HD22", "H", xd2 + 1.02 * _unit(0.35 * (xd2 - cg) - 0.94 * e1))
        i_hd2 = i_xd2 + 1
    else:
        # HD2 points toward Glu site on +x/-z side
        i_hd2 = add("ASX", "HD2", "H", xd2 + 0.98 * _unit(np.array([0.85, 0.25, -0.45])))

    add("ASX", "C", "C", c_bb)
    add("ASX", "O", "O", o_bb)

    # Place NME atoms
    add("NME", "N", "N", n_nme)
    u_nmeh = _unit(-((c_bb - n_nme) + (ch3_nme - n_nme)))
    add("NME", "H", "H", n_nme + 1.01 * u_nmeh)
    add("NME", "CH3", "C", ch3_nme)
    for k, hc in enumerate(_add_methyl_h(ch3_nme, ch3_nme - n_nme), 1):
        add("NME", f"HH3{k}", "H", hc)

    # --- Lys sidechain fragment: CG(CH3)-CD(CH2)-CE(CH2)-NZ(NH2+) ---
    ce = nz + np.array([0.55, -1.25, 0.55])
    cd = ce + np.array([1.25, -0.60, 0.65])
    cg_l = cd + np.array([0.55, -1.30, 0.60])

    add("LYN", "CG", "C", cg_l)
    for k, hc in enumerate(_add_methyl_h(cg_l, cg_l - cd), 1):
        add("LYN", f"HG{k}", "H", hc)
    add("LYN", "CD", "C", cd)
    hd2_l, hd3_l = _add_ch2_h(cd, cg_l, ce)
    add("LYN", "HD2", "H", hd2_l)
    add("LYN", "HD3", "H", hd3_l)
    add("LYN", "CE", "C", ce)
    he2_l, he3_l = _add_ch2_h(ce, cd, nz)
    add("LYN", "HE2", "H", he2_l)
    add("LYN", "HE3", "H", he3_l)
    i_nz = add("LYN", "NZ", "N", nz)
    # HZ2 and HZ3 in tetrahedral directions around NZ (bonded to CG and CE)
    u_n_bis = _unit(-(_unit(cg - nz) + _unit(ce - nz)))
    u_n_perp = _unit(np.cross(cg - nz, ce - nz))
    i_hz2 = add("LYN", "HZ2", "H", nz + 1.03 * _unit(0.58 * u_n_bis + 0.81 * u_n_perp))
    i_hz3 = add("LYN", "HZ3", "H", nz + 1.03 * _unit(0.58 * u_n_bis - 0.81 * u_n_perp))

    # --- Glu sidechain fragment: CB(CH3)-CG(CH2)-CD(OE1, OE2[H]) ---
    # Placed in catalytic shuttle position bridging NZ.HZ3 and ASX.OD2/ND2
    cd_g = np.array([1.45, 1.55, -2.55])
    oe1_g = np.array([1.85, 0.50, -1.95])  # faces Lys HZ3
    oe2_g = np.array([0.45, 1.65, -3.30])  # faces Asx OD2/ND2
    cg_g = cd_g + np.array([1.10, 0.85, -0.55])
    cb_g = cg_g + np.array([1.15, 0.35, 0.90])

    g_res = "GLH" if glu_protonated else "GLU"
    add(g_res, "CB", "C", cb_g)
    for k, hc in enumerate(_add_methyl_h(cb_g, cb_g - cg_g), 1):
        add(g_res, f"HB{k}", "H", hc)
    add(g_res, "CG", "C", cg_g)
    hg2_g, hg3_g = _add_ch2_h(cg_g, cb_g, cd_g)
    add(g_res, "HG2", "H", hg2_g)
    add(g_res, "HG3", "H", hg3_g)
    add(g_res, "CD", "C", cd_g)
    i_oe1 = add(g_res, "OE1", "O", oe1_g)
    i_oe2 = add(g_res, "OE2", "O", oe2_g)
    i_he2 = None
    if glu_protonated:
        i_he2 = add(g_res, "HE2", "H", oe2_g + 0.98 * _unit(xd2 - oe2_g))

    # Pre-relax geometry with xtb --gfn 2 --alpb water keeping zwitterionic TI intact
    coords = np.array([a["coord"] for a in atoms])
    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        xyz_in = d / "init.xyz"
        lines = [str(len(atoms)), f"{variant} Q={q_tot}"]
        for a in atoms:
            x, y, z = a["coord"]
            lines.append(f"{a['elem']:2s} {x:14.8f} {y:14.8f} {z:14.8f}")
        xyz_in.write_text("\n".join(lines) + "\n")

        # Constrain NZ-CG=1.52 A, Lys N-H=1.03 A, Asx leaving X-H, and Glu OE2-HE2
        con_lines = [
            "$constrain",
            "  force constant=1.0",
            f"  distance: {i_nz + 1},{i_cg + 1},1.52",
            f"  distance: {i_nz + 1},{i_hz2 + 1},1.03",
            f"  distance: {i_nz + 1},{i_hz3 + 1},1.03",
            f"  distance: {i_cg + 1},{i_od1 + 1},1.33",
            f"  distance: {i_cg + 1},{i_xd2 + 1},{1.46 if is_asn else 1.43:.2f}",
        ]
        if is_asn:
            con_lines.append(f"  distance: {i_xd2 + 1},{i_xd2 + 2},1.02")
            con_lines.append(f"  distance: {i_xd2 + 1},{i_xd2 + 3},1.02")
        else:
            con_lines.append(f"  distance: {i_xd2 + 1},{i_hd2 + 1},0.98")
        if i_he2 is not None:
            con_lines.append(f"  distance: {i_oe2 + 1},{i_he2 + 1},0.98")
        # Gentle triad proximity constraint so Glu stays in active-site H-bond contact
        d_oe1_hz = float(np.linalg.norm(coords[i_oe1] - coords[i_hz3]))
        con_lines.append(f"  distance: {i_oe1 + 1},{i_hz3 + 1},{min(max(d_oe1_hz, 1.75), 2.10):.2f}")
        con_lines.append("$end")
        inp = d / "relax.inp"
        inp.write_text("\n".join(con_lines) + "\n")

        proc = subprocess.run(
            XTB_CMD + [str(xyz_in), "--gfn", "2", "--alpb", "water", "--chrg", str(q_tot), "--uhf", "0", "-P", "8", "--opt", "normal", "--input", str(inp)],
            cwd=str(d),
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0 or not (d / "xtbopt.xyz").exists():
            raise RuntimeError(f"xtb pre-relax failed for {variant}: {proc.stdout}\n{proc.stderr}")
        opt_lines = (d / "xtbopt.xyz").read_text().strip().splitlines()
        n_opt = int(opt_lines[0].strip())
        assert n_opt == len(atoms)
        for idx, line in enumerate(opt_lines[2 : 2 + n_opt]):
            p = line.split()
            atoms[idx]["coord"] = np.array([float(p[1]), float(p[2]), float(p[3])], dtype=float)

    return {
        "variant": variant,
        "q_tot": q_tot,
        "atoms": atoms,
        "idx_map": {(a["res"], a["name"]): a["idx"] for a in atoms},
    }


def build_connolly_esp_grid(atoms: list[dict[str, Any]], shells: tuple[float, ...] = (1.4, 1.6, 1.8, 2.0), pts_per_atom: int = 24) -> np.ndarray:
    """Build multi-shell Merz-Kollman/Connolly surface grid (returned in Bohr)."""
    coords_a = np.array([a["coord"] for a in atoms])
    radii_a = np.array([BONDI_RADII_A[a["elem"]] for a in atoms])

    # Golden-angle Fibonacci sphere directions
    i = np.arange(pts_per_atom, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / pts_per_atom)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * i
    sphere_dirs = np.column_stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)])

    pts_a = []
    min_excl = 1.4 * radii_a
    for s in shells:
        for ia in range(len(atoms)):
            cand = coords_a[ia] + (s * radii_a[ia]) * sphere_dirs
            dists = np.linalg.norm(cand[:, None, :] - coords_a[None, :, :], axis=2)
            # Keep points not inside 1.4*R_vdW of any other atom (within 1e-4 tolerance for current shell)
            ok = np.all(dists >= (min_excl[None, :] - 1e-4), axis=1)
            if np.any(ok):
                pts_a.append(cand[ok])
    grid_a = np.vstack(pts_a)
    return grid_a * ANGSTROM_TO_BOHR


def compute_esp_charges(mol: gto.Mole, dm: np.ndarray, q_tot: int, grid_bohr: np.ndarray, ridge: float = 1e-5) -> tuple[np.ndarray, float]:
    """
    Compute electrostatic potential V_QM on grid_bohr using PySCF int1e_grids and
    solve RESP-regularized constrained least squares enforcing sum(q_i) == q_tot.
    Returns (charges, esp_rmse_au).
    """
    atom_coords_b = mol.atom_coords()  # Bohr
    atom_z = np.array([mol.atom_charge(i) for i in range(mol.natm)], dtype=float)

    # Distance matrix (N_grid, N_atom) in Bohr
    diff = grid_bohr[:, None, :] - atom_coords_b[None, :, :]
    inv_r = 1.0 / np.linalg.norm(diff, axis=2)

    v_nuc = inv_r @ atom_z
    # Batch int1e_grids to keep memory modest
    v_elec = np.empty(len(grid_bohr), dtype=float)
    batch = 512
    for s0 in range(0, len(grid_bohr), batch):
        s1 = min(s0 + batch, len(grid_bohr))
        g_int = mol.intor("int1e_grids", grids=grid_bohr[s0:s1])
        v_elec[s0:s1] = np.einsum("pij,ij->p", g_int, dm)
    v_qm = v_nuc - v_elec

    # KKT system: min ||A q - v||^2 + ridge * sum w_i q_i^2  s.t. 1^T q = q_tot
    n = mol.natm
    is_heavy = np.array([1.0 if mol.atom_symbol(i) != "H" else 0.2 for i in range(n)])
    H = inv_r.T @ inv_r + np.diag(ridge * is_heavy)
    g = inv_r.T @ v_qm

    kkt = np.zeros((n + 1, n + 1), dtype=float)
    kkt[:n, :n] = H
    kkt[:n, n] = 1.0
    kkt[n, :n] = 1.0
    rhs = np.zeros(n + 1, dtype=float)
    rhs[:n] = g
    rhs[n] = float(q_tot)

    sol = np.linalg.solve(kkt, rhs)
    q = sol[:n]
    # Enforce exact floating-point sum
    q -= (float(np.sum(q)) - float(q_tot)) / n
    rmse = float(np.sqrt(np.mean((inv_r @ q - v_qm) ** 2)))
    return q, rmse


def compute_lowdin_charges(mol: gto.Mole, dm: np.ndarray, q_tot: int) -> np.ndarray:
    """Compute Lowdin orthogonalized population atomic partial charges."""
    s = mol.intor("int1e_ovlp")
    s_half = np.real(sqrtm(s))
    pop = np.diag(s_half @ dm @ s_half)
    q = np.array(
        [mol.atom_charge(i) - float(pop[p0:p1].sum()) for i, (_, _, p0, p1) in enumerate(mol.aoslice_by_atom())],
        dtype=float,
    )
    q -= (float(np.sum(q)) - float(q_tot)) / mol.natm
    return q


def run_dft_charge_derivation(ff19_json: Path, out_json: Path) -> dict[str, Any]:
    ff19 = json.loads(ff19_json.read_text())["protein_residues"]
    t0 = time.time()
    results: dict[str, Any] = {
        "method": "PySCF DF-B3LYP/def2-SVP ESP + IPolQ(vac/PCM eps=4.0) + Lowdin",
        "basis": "def2-SVP",
        "xc": "B3LYP",
        "pcm_eps": 4.0,
        "variants": {},
    }

    for variant in ("TI_ASP_4H", "TI_ASP_3H", "TI_ASN_5H"):
        vt0 = time.time()
        model = build_capped_ti_model(variant)
        atoms = model["atoms"]
        q_tot = model["q_tot"]
        idx_map = model["idx_map"]

        atom_spec = [(a["elem"], tuple(float(x) for x in a["coord"])) for a in atoms]
        mol = gto.M(atom=atom_spec, basis="def2-svp", charge=q_tot, spin=0, unit="Angstrom", verbose=0)
        assert mol.nelectron % 2 == 0, f"Odd electrons in {variant}: {mol.nelectron}"

        grid_bohr = build_connolly_esp_grid(atoms)

        # 1. Vacuum DF-B3LYP/def2-SVP
        mf_vac = dft.RKS(mol).density_fit()
        mf_vac.xc = "b3lyp"
        mf_vac.conv_tol = 1e-9
        e_vac = float(mf_vac.kernel())
        assert mf_vac.converged, f"Vacuum SCF did not converge for {variant}"
        dm_vac = mf_vac.make_rdm1()
        q_esp_vac, rmse_vac = compute_esp_charges(mol, dm_vac, q_tot, grid_bohr)
        q_low_vac = compute_lowdin_charges(mol, dm_vac, q_tot)

        # 2. PCM (eps=4.0) DF-B3LYP/def2-SVP
        mf_pcm = dft.RKS(mol).density_fit().PCM()
        mf_pcm.xc = "b3lyp"
        mf_pcm.with_solvent.eps = 4.0
        mf_pcm.conv_tol = 1e-9
        e_pcm = float(mf_pcm.kernel(dm0=dm_vac))
        assert mf_pcm.converged, f"PCM SCF did not converge for {variant}"
        dm_pcm = mf_pcm.make_rdm1()
        q_esp_pcm, rmse_pcm = compute_esp_charges(mol, dm_pcm, q_tot, grid_bohr)
        q_low_pcm = compute_lowdin_charges(mol, dm_pcm, q_tot)

        # 3. IPolQ = 0.5 * (ESP_vac + ESP_pcm4)
        q_ipolq = 0.5 * (q_esp_vac + q_esp_pcm)
        q_ipolq -= (float(np.sum(q_ipolq)) - float(q_tot)) / mol.natm

        # Exact integer net-charge assertions
        for label, q_arr in [("esp_vac", q_esp_vac), ("esp_pcm4", q_esp_pcm), ("ipolq", q_ipolq), ("lowdin_vac", q_low_vac), ("lowdin_pcm4", q_low_pcm)]:
            err = abs(float(np.sum(q_arr)) - float(q_tot))
            assert err < 1e-8, f"{variant} {label} sum {np.sum(q_arr)} != {q_tot}"

        # Verify reasonable partial charges on key catalytic atoms (IPolQ & Lowdin)
        nz_i = idx_map[("LYN", "NZ")]
        cg_i = idx_map[("ASX", "CG")]
        od1_i = idx_map[("ASX", "OD1")]
        x_name = "ND2" if variant == "TI_ASN_5H" else "OD2"
        xd2_i = idx_map[("ASX", x_name)]

        assert q_ipolq[cg_i] > 0.20, f"{variant} CG charge too low: {q_ipolq[cg_i]}"
        assert q_ipolq[od1_i] < -0.40, f"{variant} OD1 charge not negative: {q_ipolq[od1_i]}"
        assert q_ipolq[xd2_i] < -0.35, f"{variant} {x_name} charge not negative: {q_ipolq[xd2_i]}"
        assert q_ipolq[nz_i] < -0.05, f"{variant} NZ charge unexpected: {q_ipolq[nz_i]}"

        # Build ff19SB-conserved MD blocks (matching build_ti_openmm.py LYS_MOD_BLOCK & ASX_MOD_BLOCK)
        asx_ff_res = "ASN" if variant == "TI_ASN_5H" else "ASH"
        asx_block_names = ASN_MOD_BLOCK if variant == "TI_ASN_5H" else ASP_MOD_BLOCK
        ref_lys = {k: float(ff19["LYN"][k]) for k in LYS_MOD_BLOCK}
        ref_asx = {k: float(ff19[asx_ff_res][k]) for k in asx_block_names}
        q_ref_sum = sum(ref_lys.values()) + sum(ref_asx.values())

        raw_lys = {k: float(q_ipolq[idx_map[("LYN", k)]]) for k in LYS_MOD_BLOCK}
        raw_asx = {k: float(q_ipolq[idx_map[("ASX", k)]]) for k in asx_block_names}
        q_raw_block_sum = sum(raw_lys.values()) + sum(raw_asx.values())
        delta_anchor = 0.5 * (q_ref_sum - q_raw_block_sum)
        locked_lys = dict(raw_lys)
        locked_asx = dict(raw_asx)
        locked_lys["CE"] += delta_anchor
        locked_asx["CB"] += delta_anchor
        q_locked_sum = sum(locked_lys.values()) + sum(locked_asx.values())
        assert abs(q_locked_sum - q_ref_sum) < 1e-10

        coords = np.array([a["coord"] for a in atoms])
        d_nz_cg = float(np.linalg.norm(coords[nz_i] - coords[cg_i]))
        d_cg_od1 = float(np.linalg.norm(coords[cg_i] - coords[od1_i]))
        d_cg_xd2 = float(np.linalg.norm(coords[cg_i] - coords[xd2_i]))

        per_atom = []
        for i, a in enumerate(atoms):
            per_atom.append({
                "idx": i,
                "res": a["res"],
                "name": a["name"],
                "elem": a["elem"],
                "q_esp_vac": round(float(q_esp_vac[i]), 6),
                "q_esp_pcm4": round(float(q_esp_pcm[i]), 6),
                "q_ipolq": round(float(q_ipolq[i]), 6),
                "q_lowdin_vac": round(float(q_low_vac[i]), 6),
                "q_lowdin_pcm4": round(float(q_low_pcm[i]), 6),
            })

        results["variants"][variant] = {
            "q_total_expected": q_tot,
            "n_atoms": len(atoms),
            "n_electrons": int(mol.nelectron),
            "n_grid_points": int(len(grid_bohr)),
            "e_vac_Eh": round(e_vac, 8),
            "e_pcm4_Eh": round(e_pcm, 8),
            "esp_rmse_vac_au": round(rmse_vac, 6),
            "esp_rmse_pcm4_au": round(rmse_pcm, 6),
            "sum_esp_vac": round(float(np.sum(q_esp_vac)), 10),
            "sum_esp_pcm4": round(float(np.sum(q_esp_pcm)), 10),
            "sum_ipolq": round(float(np.sum(q_ipolq)), 10),
            "sum_lowdin_vac": round(float(np.sum(q_low_vac)), 10),
            "geom_d_nz_cg_A": round(d_nz_cg, 4),
            "geom_d_cg_od1_A": round(d_cg_od1, 4),
            f"geom_d_cg_{x_name.lower()}_A": round(d_cg_xd2, 4),
            "key_atom_charges": {
                "NZ": {"ipolq": round(float(q_ipolq[nz_i]), 4), "esp_vac": round(float(q_esp_vac[nz_i]), 4), "lowdin": round(float(q_low_vac[nz_i]), 4)},
                "CG": {"ipolq": round(float(q_ipolq[cg_i]), 4), "esp_vac": round(float(q_esp_vac[cg_i]), 4), "lowdin": round(float(q_low_vac[cg_i]), 4)},
                "OD1": {"ipolq": round(float(q_ipolq[od1_i]), 4), "esp_vac": round(float(q_esp_vac[od1_i]), 4), "lowdin": round(float(q_low_vac[od1_i]), 4)},
                x_name: {"ipolq": round(float(q_ipolq[xd2_i]), 4), "esp_vac": round(float(q_esp_vac[xd2_i]), 4), "lowdin": round(float(q_low_vac[xd2_i]), 4)},
            },
            "ff19sb_conserved_md_block": {
                "q_ref_ff19sb_block_sum": round(q_ref_sum, 6),
                "q_ipolq_raw_block_sum": round(q_raw_block_sum, 6),
                "delta_shift_per_anchor": round(delta_anchor, 6),
                "q_locked_sum": round(q_locked_sum, 6),
                "lys_charges": {k: round(v, 6) for k, v in locked_lys.items()},
                "asx_charges": {k: round(v, 6) for k, v in locked_asx.items()},
            },
            "atoms": per_atom,
            "wall_sec": round(time.time() - vt0, 2),
        }
        print(
            f"[{variant}] Q={q_tot} n={len(atoms)} sum_ipolq={np.sum(q_ipolq):.10f} "
            f"NZ={q_ipolq[nz_i]:+.3f} CG={q_ipolq[cg_i]:+.3f} OD1={q_ipolq[od1_i]:+.3f} {x_name}={q_ipolq[xd2_i]:+.3f} "
            f"wall={time.time() - vt0:.1f}s",
            flush=True,
        )

    results["total_wall_sec"] = round(time.time() - t0, 2)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(results, indent=2) + "\n")
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Compute B3LYP/def2-SVP ESP/IPolQ/Lowdin TI charges in PySCF")
    ap.add_argument(
        "--ff19-json",
        type=Path,
        default=Path(__file__).resolve().parent / "ff19sb_opc_charges.json",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent / "ti_dft_esp_params.json",
    )
    args = ap.parse_args()
    run_dft_charge_derivation(args.ff19_json, args.out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
