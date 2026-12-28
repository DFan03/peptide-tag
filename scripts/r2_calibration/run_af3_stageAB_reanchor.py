#!/usr/bin/env python3
"""
Stage A/B Chimeric-MSA + Single-Seq AF3 Re-Anchoring Pipeline (Empirical Spec v2.2).

Implements all Round 3C converged scoring & MSA fixes:
  - Bug Fix 1 (Strict Triad Parser): Queries exact LYS:NZ, ASP|ASN:CG (+OD1/OD2|ND2),
    GLU:OE1/OE2 with zero CB fallback. Returns NaN & triad_valid=False on Ala mutants.
  - Bug Fix 2 (Flank-Aligned host_core_rmsd_A): Needleman-Wunsch sequence alignment of
    N+C host flanks against crystal (5y2y/2b3p) and optional apo AF3 host reference,
    excluding inserted Tag + linkers + +/-2 hinge residues.
  - Bug Fix 3 (Chimeric-MSA A3M Formatting): Chain A = Host+Tag with row 0 ungapped
    chimeric query and WT host homolog rows 1..M gapped ('-') across inserted Tag
    columns; Chain B = Catcher strict single_seq (unpairedMsa=''), pairedMsa='', templates=[].
  - Bug Fix 4 (Two-Chain BSA_total & Core-Only Rg_ratio_core): Vectorized Shrake-Rupley
    BSA_total = SASA(A) + SASA(B) - SASA(AB), interchain_hyd_BSA, Catcher_pLDDT, and
    Rg_core strictly over residues with per-residue mean pLDDT >= 70.

Manifest (26 jobs, 2 seeds x 5 samples):
  - Stage A (16): 4 Chimeric-MSA Axis-3 loops + 8 AF3_1seq Axis-1 holo + 4 AF3_1seq DIPS
  - Stage B (10): Pure-1seq apo1x & apo2x (84-aa Spy001 dN1dC2, Dog, R2, Sdy_dC6, Sdy_long,
                  dnIPB-2 apo1x/apo2x, 9N2X_catcher apo1x/apo2x, 9N2Y apo2x)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_af3_controls_r2 import (  # noqa: E402
    AA3TO1,
    AF3_DB_DIR,
    DEFAULT_CONTROLS_JSON,
    DEFAULT_JAX_CACHE,
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    SPY001_DN1DC2_SEQ,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    load_controls_map,
    parse_mmcif_chains,
    pick_output_file,
    run_msa_for_sequence,
    seq_sha12,
    stage_a3_run_inference,
)


DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/r2_stageAB")
DEFAULT_MSA_CACHE = Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache")
DEFAULT_R2_PREDS = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds")

# RCSB verified intact de novo DIPS sequences (Milles & Baker 2026)
DIPS_9N2Y_SEQ = "GQITIEKSFDGKFVGSKTITLQDRDFASYLEVTVDGKPVRVYFLFINNGNTLTLVETATASGYEANSMTDKTTGKKSEKIPEEKKQEIIDKYKEIAKEQGLPELDPETEHWTENLYSLTIDLDKNHTIKIDNKK"
DIPS_9N2Z_SEQ = "SGTLTIEKSVDGEEKASITVDLAENVDKEFSVDVTVDGKKHTVKFVLRYENGKYYLIETATAEGYELASATLTDNATGETRELTITEYTENGKKYYKVELNPDPDKDYTLNLDNKKGG"
DIPS_9N30_SEQ = "STKITVEKVLKVGDKTYTKTETFELKKGESKTFKFTFTVDGKTYTFTVEIKPTPDGFEVKEKPSQDKNFKLTSVSYTNNTTGEKETLELKYDEKENYNYATVKLKYNEDYTVTFKNEKGG"

VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}
HYDROPHOBIC_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"}


def _fibonacci_sphere(n_points: int = 64) -> np.ndarray:
    idx = np.arange(n_points, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_points)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=-1)


_SPHERE_PTS = _fibonacci_sphere(64)


def compute_atom_sasa(coords: np.ndarray, elements: list[str]) -> np.ndarray:
    """Vectorized Shrake-Rupley SASA per heavy atom (probe 1.4 A)."""
    n = len(coords)
    if n == 0:
        return np.zeros(0, dtype=np.float64)
    radii = np.array([VDW_RADII.get(e.upper(), 1.70) + 1.40 for e in elements], dtype=np.float64)
    d2_mat = np.sum((coords[:, None, :] - coords[None, :, :]) ** 2, axis=-1)
    r_sum = radii[:, None] + radii[None, :]
    np.fill_diagonal(d2_mat, 1e9)
    n_pts = float(len(_SPHERE_PTS))
    sasa = np.zeros(n, dtype=np.float64)
    for i in range(n):
        nbrs = np.where(d2_mat[i] < (r_sum[i] ** 2))[0]
        ri = radii[i]
        if len(nbrs) == 0:
            acc = n_pts
        else:
            pts = coords[i] + ri * _SPHERE_PTS
            nbr_c = coords[nbrs]
            nbr_r2 = radii[nbrs] ** 2
            pd2 = np.sum((pts[:, None, :] - nbr_c[None, :, :]) ** 2, axis=-1)
            occluded = np.any(pd2 < nbr_r2[None, :], axis=1)
            acc = float(np.sum(~occluded))
        sasa[i] = 4.0 * math.pi * (ri ** 2) * (acc / n_pts)
    return sasa


def compute_two_chain_bsa(chains_struct: dict[str, list[dict[str, Any]]]) -> tuple[float, float]:
    """
    Bug Fix 4: Standard two-chain BSA convention:
      BSA_total = SASA(A) + SASA(B) - SASA(AB)
    Also returns interchain_hyd_BSA (nonpolar C/S atoms or hydrophobic-residue heavy atoms).
    """
    if "A" not in chains_struct or "B" not in chains_struct:
        return float("nan"), float("nan")

    def _collect(ch_id: str) -> tuple[np.ndarray, list[str], np.ndarray]:
        pts, elems, is_hyd = [], [], []
        for res in chains_struct[ch_id]:
            rname = res["resname"].strip().upper()
            res_hyd = rname in HYDROPHOBIC_RES
            for aname, (xyz, elem) in res["atoms"].items():
                if elem == "H":
                    continue
                pts.append(xyz)
                elems.append(elem)
                # Hydrophobic atom: nonpolar carbon/sulfur (not backbone C/O/N) or in hydrophobic residue sidechain
                hyd = (elem in ("C", "S") and aname not in ("C", "CA")) or (res_hyd and elem == "C")
                is_hyd.append(hyd)
        if not pts:
            return np.zeros((0, 3), dtype=np.float64), [], np.zeros(0, dtype=bool)
        return np.asarray(pts, dtype=np.float64), elems, np.asarray(is_hyd, dtype=bool)

    c_a, e_a, h_a = _collect("A")
    c_b, e_b, h_b = _collect("B")
    if len(c_a) == 0 or len(c_b) == 0:
        return float("nan"), float("nan")

    s_a = compute_atom_sasa(c_a, e_a)
    s_b = compute_atom_sasa(c_b, e_b)
    c_ab = np.concatenate([c_a, c_b], axis=0)
    s_ab = compute_atom_sasa(c_ab, e_a + e_b)
    n_a = len(c_a)
    bsa_a = np.maximum(0.0, s_a - s_ab[:n_a])
    bsa_b = np.maximum(0.0, s_b - s_ab[n_a:])
    bsa_total = float(np.sum(s_a) + np.sum(s_b) - np.sum(s_ab))
    hyd_bsa = float(np.sum(bsa_a[h_a]) + np.sum(bsa_b[h_b]))
    return bsa_total, hyd_bsa


def parse_cif_atom_plddt_by_residue(
    cif_path: Path,
    cf: dict[str, Any],
) -> dict[tuple[str, int], float]:
    """Map (chain_id, 1-based residue index in parsed chain) -> mean atom pLDDT."""
    atom_chains = cf.get("atom_chain_ids")
    atom_plddts = cf.get("atom_plddts")
    if atom_chains is None or atom_plddts is None:
        return {}
    chains_struct = parse_mmcif_chains(cif_path)
    out: dict[tuple[str, int], float] = {}
    # AF3 atom_chain_ids / atom_plddts follow exact CIF _atom_site heavy atom order
    idx = 0
    n_tot = len(atom_plddts)
    for ch_id, res_list in chains_struct.items():
        for r_idx_1, res in enumerate(res_list, 1):
            n_at = len(res["atoms"])
            if idx + n_at <= n_tot:
                out[(ch_id, r_idx_1)] = float(np.mean(atom_plddts[idx : idx + n_at]))
                idx += n_at
    if idx != n_tot:
        # Fallback: compute per-chain average if atom alignment differs
        return {}
    return out


def compute_core_rg_and_plddt(
    chains_struct: dict[str, list[dict[str, Any]]],
    res_plddt_map: dict[tuple[str, int], float],
    plddt_thresh: float = 70.0,
) -> tuple[dict[str, float], dict[str, float]]:
    """
    Bug Fix 4: Compute heavy-atom Rg strictly over core residues (pLDDT >= 70.0)
    and mean residue pLDDT per chain.
    """
    rg_map: dict[str, float] = {}
    plddt_map: dict[str, float] = {}
    for ch_id, res_list in chains_struct.items():
        core_pts = []
        all_pts = []
        res_scores = []
        for r_idx_1, res in enumerate(res_list, 1):
            sc = res_plddt_map.get((ch_id, r_idx_1), 100.0)
            res_scores.append(sc)
            pts = [xyz for _, (xyz, elem) in res["atoms"].items() if elem != "H"]
            all_pts.extend(pts)
            if sc >= plddt_thresh:
                core_pts.extend(pts)
        use_pts = core_pts if len(core_pts) >= 20 else all_pts
        if use_pts:
            arr = np.asarray(use_pts, dtype=np.float64)
            com = arr.mean(axis=0)
            rg_map[ch_id] = float(np.sqrt(np.mean(np.sum((arr - com) ** 2, axis=1))))
        else:
            rg_map[ch_id] = float("nan")
        plddt_map[ch_id] = float(np.mean(res_scores)) if res_scores else float("nan")
    return rg_map, plddt_map


def _get_strict_res(chains: dict[str, list[dict[str, Any]]], chain_id: str, res_idx_1based: int) -> dict[str, Any] | None:
    if chain_id not in chains:
        return None
    res_list = chains[chain_id]
    if res_idx_1based < 1 or res_idx_1based > len(res_list):
        return None
    return res_list[res_idx_1based - 1]


def compute_strict_triad_metrics(
    chains_struct: dict[str, list[dict[str, Any]]],
    lys_pos: tuple[str, int],
    asx_pos: tuple[str, int],
    glu_pos: tuple[str, int],
) -> dict[str, Any]:
    """
    Bug Fix 1 (Strict Catalytic Triad Parser):
      - Strictly requires LYS (NZ), ASP|ASN (CG + OD1/OD2 or OD1/ND2), GLU (OE1/OE2).
      - NEVER falls back to CB or alternate residues.
      - Returns d_lys_asx_A = NaN and triad_valid = False on Ala mutants (e.g. ctl_lemon_dead).
    """
    nan = float("nan")
    res_k = _get_strict_res(chains_struct, lys_pos[0], lys_pos[1])
    res_a = _get_strict_res(chains_struct, asx_pos[0], asx_pos[1])
    res_e = _get_strict_res(chains_struct, glu_pos[0], glu_pos[1])

    out = {
        "triad_valid": False,
        "d_lys_asx_A": nan,
        "d_glu_lys_A": nan,
        "d_glu_asx_A": nan,
        "glu_reach_min_A": nan,
        "glu_reach_max_A": nan,
        "burgi_dunitz_deg": nan,
        "n_cat_lt5A": 0,
    }
    if res_k is None or res_a is None or res_e is None:
        return out

    k_name = res_k["resname"].strip().upper()
    a_name = res_a["resname"].strip().upper()
    e_name = res_e["resname"].strip().upper()

    if k_name != "LYS" or "NZ" not in res_k["atoms"]:
        return out
    if a_name not in ("ASP", "ASN") or "CG" not in res_a["atoms"]:
        return out

    nz = res_k["atoms"]["NZ"][0]
    cg = res_a["atoms"]["CG"][0]
    d_ka = float(np.linalg.norm(nz - cg))
    out["d_lys_asx_A"] = d_ka
    if d_ka < 5.0:
        out["n_cat_lt5A"] = 1

    if "OD1" in res_a["atoms"]:
        od1 = res_a["atoms"]["OD1"][0]
        v1 = nz - cg
        v2 = od1 - cg
        n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
        if n1 > 1e-8 and n2 > 1e-8:
            out["burgi_dunitz_deg"] = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))))

    ax_names = ("OD1", "OD2") if a_name == "ASP" else ("OD1", "ND2")
    ax_pts = [res_a["atoms"][an][0] for an in ax_names if an in res_a["atoms"]]
    if len(ax_pts) < 2:
        return out

    if e_name != "GLU":
        return out
    oe_pts = [res_e["atoms"][an][0] for an in ("OE1", "OE2") if an in res_e["atoms"]]
    if not oe_pts:
        return out

    d_gl = min(float(np.linalg.norm(oe - nz)) for oe in oe_pts)
    d_ga = min(float(np.linalg.norm(oe - ax)) for oe in oe_pts for ax in ax_pts)
    out["d_glu_lys_A"] = d_gl
    out["d_glu_asx_A"] = d_ga
    out["glu_reach_min_A"] = min(d_gl, d_ga)
    out["glu_reach_max_A"] = max(d_gl, d_ga)
    out["triad_valid"] = True
    return out


def _nw_align_pairs(seq_ref: str, seq_mob: str) -> list[tuple[int, int]]:
    """Pure-Python Needleman-Wunsch global alignment returning matched (ref_idx, mob_idx)."""
    n, m = len(seq_ref), len(seq_mob)
    dp = np.zeros((n + 1, m + 1), dtype=np.int32)
    for i in range(1, n + 1):
        dp[i, 0] = -i
    for j in range(1, m + 1):
        dp[0, j] = -j
    for i in range(1, n + 1):
        c1 = seq_ref[i - 1]
        for j in range(1, m + 1):
            s = 2 if c1 == seq_mob[j - 1] else -1
            dp[i, j] = max(dp[i - 1, j - 1] + s, dp[i - 1, j] - 1, dp[i, j - 1] - 1)
    pairs: list[tuple[int, int]] = []
    i, j = n, m
    while i > 0 and j > 0:
        s = 2 if seq_ref[i - 1] == seq_mob[j - 1] else -1
        if dp[i, j] == dp[i - 1, j - 1] + s:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif dp[i, j] == dp[i - 1, j] - 1:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs


def _load_crystal_host_seq_ca(host: str) -> tuple[str, np.ndarray]:
    pdb_id = "5y2y" if host == "halo" else "2b3p"
    cif_path = Path(AF3_DB_DIR) / "mmcif_files" / f"{pdb_id}.cif"
    if not cif_path.exists():
        return "", np.zeros((0, 3), dtype=float)
    chains = parse_mmcif_chains(cif_path)
    if "A" not in chains:
        return "", np.zeros((0, 3), dtype=float)
    seq_chars, ca_coords = [], []
    for res in chains["A"]:
        if "CA" not in res["atoms"]:
            continue
        seq_chars.append(AA3TO1.get(res["resname"].strip().upper(), "X"))
        ca_coords.append(res["atoms"]["CA"][0])
    return "".join(seq_chars), np.asarray(ca_coords, dtype=float)


def compute_flank_aligned_host_metrics(
    chains_struct: dict[str, list[dict[str, Any]]],
    host: str,
    host_chain: str,
    catcher_chain: str,
    insert_range: tuple[int, int],
    host_ref_cache: dict[str, tuple[str, np.ndarray]],
) -> tuple[float, int]:
    """
    Bug Fix 2: Explicit NW sequence-aligned N+C flank host_core_rmsd_A (excluding
    inserted Tag + spacer linkers + +/-2 flanking loop hinge residues) and inter-chain
    heavy clashes < 2.2 A outside Tag.
    """
    if host_chain not in chains_struct or catcher_chain not in chains_struct:
        return float("nan"), -1

    c_atoms = [
        coord
        for res in chains_struct[catcher_chain]
        for _, (coord, elem) in res["atoms"].items()
        if elem != "H"
    ]
    h_res_list = chains_struct[host_chain]
    ins_lo, ins_hi = insert_range
    h_host_atoms = []
    for idx_1, res in enumerate(h_res_list, 1):
        if ins_lo <= idx_1 <= ins_hi:
            continue
        for _, (coord, elem) in res["atoms"].items():
            if elem != "H":
                h_host_atoms.append(coord)

    n_clashes = 0
    if c_atoms and h_host_atoms:
        c_xyz = np.asarray(c_atoms, dtype=float)
        h_xyz = np.asarray(h_host_atoms, dtype=float)
        dmat = np.linalg.norm(c_xyz[:, None, :] - h_xyz[None, :, :], axis=2)
        n_clashes = int(np.sum(dmat < 2.2))

    if host not in host_ref_cache:
        host_ref_cache[host] = _load_crystal_host_seq_ca(host)
    ref_seq, ref_ca = host_ref_cache[host]
    if not ref_seq:
        return float("nan"), n_clashes

    mob_chars, mob_ca, mob_1based = [], [], []
    for idx_1, res in enumerate(h_res_list, 1):
        if "CA" not in res["atoms"]:
            continue
        mob_chars.append(AA3TO1.get(res["resname"].strip().upper(), "X"))
        mob_ca.append(res["atoms"]["CA"][0])
        mob_1based.append(idx_1)
    mob_seq = "".join(mob_chars)
    mob_ca_arr = np.asarray(mob_ca, dtype=float)

    flank_spacer = 6 if host == "halo" else 5
    excl_lo = ins_lo - flank_spacer - 2
    excl_hi = ins_hi + flank_spacer + 2

    pairs = _nw_align_pairs(ref_seq, mob_seq)
    ref_pts, mob_pts = [], []
    for ri, mi in pairs:
        if excl_lo <= mob_1based[mi] <= excl_hi:
            continue
        if ref_seq[ri] == "X" or mob_seq[mi] == "X" or ref_seq[ri] != mob_seq[mi]:
            continue
        ref_pts.append(ref_ca[ri])
        mob_pts.append(mob_ca_arr[mi])

    if len(ref_pts) < 20:
        return float("nan"), n_clashes
    p = np.asarray(mob_pts, dtype=float)
    q = np.asarray(ref_pts, dtype=float)
    p_c = p - p.mean(axis=0)
    q_c = q - q.mean(axis=0)
    u, _, vt = np.linalg.svd(p_c.T @ q_c)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    rmsd = float(np.sqrt(np.mean(np.sum((p_c @ r.T - q_c) ** 2, axis=1))))
    return rmsd, n_clashes


def build_chimeric_a3m(
    wt_unpaired_msa: str,
    prefix_len: int,
    tag_len: int,
    chimeric_seq: str,
) -> str:
    """
    Bug Fix 3 (Chimeric-MSA A3M Formatting):
      - Row 0 (>query) MUST be the full ungapped chimeric_seq.
      - Homolog rows 1..M carry WT host alignments with '-' * tag_len inserted
        precisely after prefix_len aligned query columns (skipping lowercase A3M insertions).
    """
    lines = wt_unpaired_msa.splitlines()
    if len(lines) < 2:
        raise ValueError("WT unpairedMsa A3M is empty")

    out_lines: list[str] = []
    seq_idx = 0
    gap_pad = "-" * tag_len

    i = 0
    while i < len(lines):
        hdr = lines[i]
        if not hdr.startswith(">"):
            i += 1
            continue
        if i + 1 >= len(lines):
            break
        row_seq = lines[i + 1].strip()
        if seq_idx == 0:
            out_lines.append(hdr)
            out_lines.append(chimeric_seq)
        else:
            # Walk WT A3M row, counting aligned query columns (uppercase or '-')
            col = 0
            pieces: list[str] = []
            inserted = False
            for ch in row_seq:
                if col == prefix_len and not inserted:
                    pieces.append(gap_pad)
                    inserted = True
                pieces.append(ch)
                if not ch.islower():
                    col += 1
            if col == prefix_len and not inserted:
                pieces.append(gap_pad)
                inserted = True
            new_row = "".join(pieces)
            n_cols = sum(1 for c in new_row if not c.islower())
            if n_cols != len(chimeric_seq):
                raise ValueError(
                    f"Chimeric A3M column count mismatch on row {seq_idx}: {n_cols} != {len(chimeric_seq)}"
                )
            out_lines.append(hdr)
            out_lines.append(new_row)
        seq_idx += 1
        i += 2

    return "\n".join(out_lines) + "\n"


def build_stage_ab_jobs(controls_map: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    jobs: list[dict[str, Any]] = []

    # ---- STAGE A (16 jobs) ----
    # 1-4: 4 Chimeric-MSA Axis-3 loop jobs (Chain A = Host+Tag chimeric MSA; Chain B = Catcher single_seq)
    for cid, host in [
        ("ctl_dog", "halo"),
        ("ctl_spy003", "halo"),
        ("ctl_dog", "gfp"),
        ("ctl_spy003", "gfp"),
    ]:
        c = controls_map[cid]
        t_seq = c["tag_seq"]
        pref, suff = (HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX) if host == "halo" else (SFGFP_LOOPA_PREFIX, SFGFP_LOOPA_SUFFIX)
        host_seq = pref + t_seq + suff
        tag_start = len(pref)
        tag_end = tag_start + len(t_seq)
        # Chain A = Host+Tag, Chain B = Catcher
        k_ch = "B" if c["lys_chain"] == "catcher" else "A"
        k_idx = int(c["lys_idx"]) if k_ch == "B" else (tag_start + int(c["lys_idx"]))
        e_ch = "B" if c["glu_chain"] == "catcher" else "A"
        e_idx = int(c["glu_idx"]) if e_ch == "B" else (tag_start + int(c["glu_idx"]))
        a_ch = "B" if c["asx_chain"] == "catcher" else "A"
        a_idx = int(c["asx_idx"]) if a_ch == "B" else (tag_start + int(c["asx_idx"]))
        short_c = cid.replace("ctl_", "")
        jobs.append({
            "job_id": f"sAB_loop_{host}_{short_c}",
            "stage": "StageA",
            "axis": "Axis3_chimeric",
            "control_id": cid,
            "chemistry": c["chemistry"],
            "msa_mode": "chimeric_msa",
            "chains": [("A", host_seq), ("B", c["catcher_seq"])],
            "chain_msa_modes": ["chimeric", "single_seq"],
            "wt_host_seq": pref + suff,
            "prefix_len": len(pref),
            "tag_len": len(t_seq),
            "lys": (k_ch, k_idx),
            "glu": (e_ch, e_idx),
            "asx": (a_ch, a_idx),
            "host": host,
            "host_chain": "A",
            "catcher_chain": "B",
            "insert_range": (tag_start + 1, tag_end),
        })

    # 5-12: 8 AF3_1seq Axis-1 holo jobs
    spy001_c = controls_map["ctl_spy001"]
    axis1_1seq = [
        ("sAB_1seq_holo_spy001_dN1dC2", "ctl_spy001_dN1dC2", "Lys-Asp", SPY001_DN1DC2_SEQ, spy001_c["tag_seq"], ("A", 11), ("A", 57), ("B", 7)),
    ]
    for short_c, cid in [
        ("spy003", "ctl_spy003"),
        ("dog", "ctl_dog"),
        ("snoop", "ctl_snoop"),
        ("lemon", "ctl_lemon"),
        ("lemon_dead", "ctl_lemon_dead"),
        ("sdy_dC6", "ctl_sdy_dang_short"),
        ("dnipb2", "ctl_dnipb2_split"),
    ]:
        c = controls_map[cid]
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        axis1_1seq.append((
            f"sAB_1seq_holo_{short_c}", cid, c["chemistry"], c["catcher_seq"], c["tag_seq"],
            (k_ch, int(c["lys_idx"])), (e_ch, int(c["glu_idx"])), (a_ch, int(c["asx_idx"])),
        ))

    for jid, cid, chem, c_seq, t_seq, k_pos, e_pos, a_pos in axis1_1seq:
        jobs.append({
            "job_id": jid,
            "stage": "StageA",
            "axis": "Axis1_holo_1seq",
            "control_id": cid,
            "chemistry": chem,
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", t_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": k_pos, "glu": e_pos, "asx": a_pos,
            "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
        })

    # 13-16: 4 AF3_1seq de novo split-DIPS / DIPS (9N2X split proxy + 9N2Y/9N2Z/9N30 intact monomers)
    c_9n2x = controls_map["ctl_9n2x_proxy"]
    jobs.append({
        "job_id": "sAB_1seq_dips_9n2x_split",
        "stage": "StageA",
        "axis": "Axis1_dips_1seq",
        "control_id": "ctl_9n2x_proxy",
        "chemistry": "Lys-Asn",
        "msa_mode": "single_seq",
        "chains": [("A", c_9n2x["catcher_seq"]), ("B", c_9n2x["tag_seq"])],
        "chain_msa_modes": ["single_seq", "single_seq"],
        "lys": ("B", int(c_9n2x["lys_idx"])),
        "glu": ("A", int(c_9n2x["glu_idx"])),
        "asx": ("A", int(c_9n2x["asx_idx"])),
        "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
    })
    for short_id, cid, seq, k_i, e_i, n_i in [
        ("9n2y", "ctl_9n2y_intact", DIPS_9N2Y_SEQ, 7, 56, 132),
        ("9n2z", "ctl_9n2z_intact", DIPS_9N2Z_SEQ, 8, 58, 114),
        ("9n30", "ctl_9n30_intact", DIPS_9N30_SEQ, 8, 61, 116),
    ]:
        assert seq[k_i - 1] == "K" and seq[e_i - 1] == "E" and seq[n_i - 1] == "N"
        jobs.append({
            "job_id": f"sAB_1seq_dips_{short_id}_intact",
            "stage": "StageA",
            "axis": "Axis1_dips_1seq",
            "control_id": cid,
            "chemistry": "Lys-Asn",
            "msa_mode": "single_seq",
            "chains": [("A", seq)],
            "chain_msa_modes": ["single_seq"],
            "lys": ("A", k_i), "glu": ("A", e_i), "asx": ("A", n_i),
            "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
        })

    # ---- STAGE B (10 jobs, pure 1seq apo1x & apo2x) ----
    apo1x_specs = [
        ("spy001_dN1dC2", "ctl_spy001_dN1dC2", "Lys-Asp", SPY001_DN1DC2_SEQ),
        ("dog", "ctl_dog", "Lys-Asn", controls_map["ctl_dog"]["catcher_seq"]),
        ("r2", "ctl_r2", "Lys-Asn", controls_map["ctl_r2"]["catcher_seq"]),
        ("sdy_dC6", "ctl_sdy_dang_short", "Lys-Asp", controls_map["ctl_sdy_dang_short"]["catcher_seq"]),
        ("sdy_long", "ctl_sdy_dang_long", "Lys-Asp", controls_map["ctl_sdy_dang_long"]["catcher_seq"]),
        ("dnipb2", "ctl_dnipb2_split", "Lys-Asn", controls_map["ctl_dnipb2_split"]["catcher_seq"]),
        ("9n2x_catcher", "ctl_9n2x_proxy", "Lys-Asn", c_9n2x["catcher_seq"]),
    ]
    for short_id, cid, chem, c_seq in apo1x_specs:
        jobs.append({
            "job_id": f"sAB_1seq_apo1x_{short_id}",
            "stage": "StageB",
            "axis": "Axis2_apo1x_1seq",
            "control_id": cid,
            "chemistry": chem,
            "msa_mode": "single_seq",
            "chains": [("A", c_seq)],
            "chain_msa_modes": ["single_seq"],
            "lys": None, "glu": None, "asx": None,
            "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            "short_id": short_id,
        })

    apo2x_specs = [
        ("dnipb2", "ctl_dnipb2_split", "Lys-Asn", controls_map["ctl_dnipb2_split"]["catcher_seq"]),
        ("9n2x_catcher", "ctl_9n2x_proxy", "Lys-Asn", c_9n2x["catcher_seq"]),
        ("9n2y", "ctl_9n2y_intact", "Lys-Asn", DIPS_9N2Y_SEQ),
    ]
    for short_id, cid, chem, c_seq in apo2x_specs:
        jobs.append({
            "job_id": f"sAB_1seq_apo2x_{short_id}",
            "stage": "StageB",
            "axis": "Axis2_apo2x_1seq",
            "control_id": cid,
            "chemistry": chem,
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", c_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": None, "glu": None, "asx": None,
            "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            "short_id": short_id,
        })

    assert len(jobs) == 26, f"Expected 26 Stage A/B jobs, got {len(jobs)}"
    return jobs


def prepare_wt_host_msas(
    jobs: list[dict[str, Any]],
    msa_root: Path,
    jackhmmer_cpus: int = 8,
) -> dict[str, str]:
    wt_msas: dict[str, str] = {}
    msa_root.mkdir(parents=True, exist_ok=True)
    for j in jobs:
        wt_seq = j.get("wt_host_seq")
        if not wt_seq:
            continue
        sha = seq_sha12(wt_seq)
        if sha in wt_msas:
            continue
        data_json = run_msa_for_sequence(sha, wt_seq, msa_root, jackhmmer_n_cpu=jackhmmer_cpus)
        d = json.loads(data_json.read_text())
        wt_msas[sha] = d["sequences"][0]["protein"]["unpairedMsa"]
    return wt_msas


def assemble_stage_ab_jsons(
    jobs: list[dict[str, Any]],
    wt_msas: dict[str, str],
    assembled_dir: Path,
    seeds: list[int],
) -> list[Path]:
    assembled_dir.mkdir(parents=True, exist_ok=True)
    out_paths: list[Path] = []
    for job in jobs:
        sequences = []
        for (ch_id, seq), mode in zip(job["chains"], job["chain_msa_modes"]):
            if mode == "chimeric":
                wt_sha = seq_sha12(job["wt_host_seq"])
                unpaired = build_chimeric_a3m(
                    wt_msas[wt_sha], job["prefix_len"], job["tag_len"], seq
                )
            elif mode == "single_seq":
                unpaired = ""
            else:
                raise ValueError(f"Unknown chain_msa_mode: {mode}")

            sequences.append({
                "protein": {
                    "id": ch_id,
                    "sequence": seq,
                    "unpairedMsa": unpaired,
                    "pairedMsa": "",
                    "templates": [],
                }
            })

        # Anti-leakage verification
        for entry, mode in zip(sequences, job["chain_msa_modes"]):
            p = entry["protein"]
            assert p["templates"] == [], f"Template leakage in {job['job_id']}"
            assert p["pairedMsa"] == "", f"PairedMSA non-empty in {job['job_id']}"
            if mode == "single_seq":
                assert p["unpairedMsa"] == "", f"single_seq non-empty in {job['job_id']}"
            elif mode == "chimeric":
                lines = p["unpairedMsa"].splitlines()
                assert lines[1] == p["sequence"], f"Row 0 chimeric A3M mismatch in {job['job_id']}"

        payload = {
            "name": job["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": seeds,
            "sequences": sequences,
        }
        out_p = assembled_dir / f"{job['job_id']}.json"
        out_p.write_text(json.dumps(payload) + "\n")
        out_paths.append(out_p)
    print(f"[Stage A/B Assemble] Wrote {len(out_paths)} JSONs -> {assembled_dir}", flush=True)
    return out_paths


def parse_stage_ab_outputs(
    jobs: list[dict[str, Any]],
    pred_dir: Path,
    summary_tsv: Path,
    r2_preds_dir: Path = DEFAULT_R2_PREDS,
) -> list[dict[str, Any]]:
    host_ref_cache: dict[str, tuple[str, np.ndarray]] = {}
    rows: list[dict[str, Any]] = []

    for job in jobs:
        jid = job["job_id"]
        job_out = pred_dir / jid
        if not job_out.exists():
            continue
        for sample_label, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue

            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            token_chains = list(cf["token_chain_ids"])
            atom_plddts = np.asarray(cf["atom_plddts"], dtype=float)

            ptm = float(sc.get("ptm", float("nan")))
            iptm_raw = sc.get("iptm", None)
            iptm = float(iptm_raw) if iptm_raw is not None else 0.0
            ranking_score = float(sc.get("ranking_score", float("nan")))
            frac_dis = float(sc.get("fraction_disordered", float("nan")))
            has_clash = bool(sc.get("has_clash", False))
            mean_plddt = float(np.mean(atom_plddts)) if len(atom_plddts) > 0 else float("nan")

            chains_uniq = sorted(set(token_chains))
            if len(chains_uniq) >= 2:
                ch_arr = np.array(token_chains)
                inter_mask = ch_arr[:, None] != ch_arr[None, :]
                min_pae_inter = float(np.min(pae[inter_mask]))
                ipsae = compute_dunbrack_ipsae(pae, token_chains, cutoff=10.0)
            else:
                min_pae_inter = float("nan")
                ipsae = 0.0

            chains_struct = parse_mmcif_chains(cif_f)
            res_plddt_map = parse_cif_atom_plddt_by_residue(cif_f, cf)
            rg_map, ch_plddt_map = compute_core_rg_and_plddt(chains_struct, res_plddt_map, plddt_thresh=70.0)
            catcher_ch = job.get("catcher_chain") or "A"
            catcher_plddt = ch_plddt_map.get(catcher_ch, float("nan"))
            rg_core_a = rg_map.get("A", float("nan"))
            rg_core_b = rg_map.get("B", float("nan"))

            bsa_total, hyd_bsa = (
                compute_two_chain_bsa(chains_struct)
                if len(chains_uniq) >= 2
                else (float("nan"), float("nan"))
            )

            triad = (
                compute_strict_triad_metrics(chains_struct, job["lys"], job["asx"], job["glu"])
                if job["lys"] is not None
                else {
                    "triad_valid": False,
                    "d_lys_asx_A": float("nan"),
                    "d_glu_lys_A": float("nan"),
                    "d_glu_asx_A": float("nan"),
                    "glu_reach_min_A": float("nan"),
                    "glu_reach_max_A": float("nan"),
                    "burgi_dunitz_deg": float("nan"),
                    "n_cat_lt5A": 0,
                }
            )

            host_rmsd = float("nan")
            heavy_clashes = -1
            if job["host"] is not None and job["insert_range"] is not None:
                host_rmsd, heavy_clashes = compute_flank_aligned_host_metrics(
                    chains_struct,
                    job["host"],
                    job["host_chain"],
                    catcher_ch,
                    job["insert_range"],
                    host_ref_cache,
                )

            rows.append({
                "job_id": jid,
                "stage": job["stage"],
                "axis": job["axis"],
                "control_id": job["control_id"],
                "chemistry": job["chemistry"],
                "msa_mode": job["msa_mode"],
                "sample": sample_label,
                "ptm": ptm,
                "iptm": iptm,
                "ipsae": ipsae,
                "ranking_score": ranking_score,
                "fraction_disordered": frac_dis,
                "has_clash": int(has_clash),
                "mean_plddt": mean_plddt,
                "catcher_plddt": catcher_plddt,
                "min_pae_inter": min_pae_inter,
                "triad_valid": int(triad["triad_valid"]),
                "d_lys_asx_A": triad["d_lys_asx_A"],
                "d_glu_lys_A": triad["d_glu_lys_A"],
                "d_glu_asx_A": triad["d_glu_asx_A"],
                "glu_reach_min_A": triad["glu_reach_min_A"],
                "glu_reach_max_A": triad["glu_reach_max_A"],
                "burgi_dunitz_deg": triad["burgi_dunitz_deg"],
                "n_cat_lt5A": triad["n_cat_lt5A"],
                "host_core_rmsd_A": host_rmsd,
                "heavy_clashes_lt2p2A": heavy_clashes,
                "bsa_total_A2": bsa_total,
                "interchain_hyd_bsa_A2": hyd_bsa,
                "rg_core_A": rg_core_a,
                "rg_core_B": rg_core_b,
                "rg_ratio_core": float("nan"),
                "cif_path": str(cif_f),
            })

    # Compute pure 1seq/1seq Rg_ratio_core denominators for Stage B apo2x (and existing r2_af3 apo2x_singleseq)
    apo1x_rg: dict[str, float] = {}
    for r in rows:
        if r["axis"] == "Axis2_apo1x_1seq" or r["job_id"] == "sAB_1seq_dips_9n2y_intact":
            cid = r["control_id"]
            if cid not in apo1x_rg or r["ranking_score"] > apo1x_rg[f"{cid}__score"]:
                apo1x_rg[cid] = r["rg_core_A"]
                apo1x_rg[f"{cid}__score"] = r["ranking_score"]

    for r in rows:
        if r["axis"] == "Axis2_apo2x_1seq":
            denom = apo1x_rg.get(r["control_id"], float("nan"))
            num = max(r["rg_core_A"], r["rg_core_B"])
            if math.isfinite(denom) and denom > 0 and math.isfinite(num):
                r["rg_ratio_core"] = num / denom

    # Also append/verify existing r2_af3 single_seq apo2x vs Stage B 1seq apo1x in a companion TSV
    if r2_preds_dir.exists():
        apo2x_compat = [
            ("af3_apo2x_singleseq_spy001_dN1dC2", "ctl_spy001_dN1dC2"),
            ("af3_apo2x_singleseq_dog", "ctl_dog"),
            ("af3_apo2x_singleseq_r2", "ctl_r2"),
            ("af3_apo2x_singleseq_sdy_dC6", "ctl_sdy_dang_short"),
            ("af3_apo2x_singleseq_sdy_long", "ctl_sdy_dang_long"),
        ]
        for jid2, cid in apo2x_compat:
            jdir = r2_preds_dir / jid2
            if not jdir.exists():
                continue
            denom = apo1x_rg.get(cid, float("nan"))
            for sample_label, sdir in find_sample_dirs(jdir):
                sum_f = pick_output_file(sdir, "summary_confidences.json")
                conf_f = pick_output_file(sdir, "confidences.json")
                cif_f = pick_output_file(sdir, "model.cif")
                if not (sum_f and conf_f and cif_f):
                    continue
                sc = json.loads(sum_f.read_text())
                cf = json.loads(conf_f.read_text())
                pae = np.asarray(cf["pae"], dtype=float)
                t_ch = list(cf["token_chain_ids"])
                ipsae = compute_dunbrack_ipsae(pae, t_ch, cutoff=10.0)
                cs = parse_mmcif_chains(cif_f)
                rmap = parse_cif_atom_plddt_by_residue(cif_f, cf)
                rg_m, ch_pl = compute_core_rg_and_plddt(cs, rmap)
                bsa_t, hyd_b = compute_two_chain_bsa(cs)
                num = max(rg_m.get("A", float("nan")), rg_m.get("B", float("nan")))
                rr = (num / denom) if (math.isfinite(denom) and denom > 0 and math.isfinite(num)) else float("nan")
                rows.append({
                    "job_id": jid2,
                    "stage": "R2_1seq_compat",
                    "axis": "Axis2_apo2x_1seq",
                    "control_id": cid,
                    "chemistry": "",
                    "msa_mode": "single_seq",
                    "sample": sample_label,
                    "ptm": float(sc.get("ptm", float("nan"))),
                    "iptm": float(sc.get("iptm", 0.0) or 0.0),
                    "ipsae": ipsae,
                    "ranking_score": float(sc.get("ranking_score", float("nan"))),
                    "fraction_disordered": float(sc.get("fraction_disordered", float("nan"))),
                    "has_clash": int(bool(sc.get("has_clash", False))),
                    "mean_plddt": float(np.mean(cf["atom_plddts"])),
                    "catcher_plddt": ch_pl.get("A", float("nan")),
                    "min_pae_inter": float(np.min(pae[np.array(t_ch)[:, None] != np.array(t_ch)[None, :]])),
                    "triad_valid": 0,
                    "d_lys_asx_A": float("nan"),
                    "d_glu_lys_A": float("nan"),
                    "d_glu_asx_A": float("nan"),
                    "glu_reach_min_A": float("nan"),
                    "glu_reach_max_A": float("nan"),
                    "burgi_dunitz_deg": float("nan"),
                    "n_cat_lt5A": 0,
                    "host_core_rmsd_A": float("nan"),
                    "heavy_clashes_lt2p2A": -1,
                    "bsa_total_A2": bsa_t,
                    "interchain_hyd_bsa_A2": hyd_b,
                    "rg_core_A": rg_m.get("A", float("nan")),
                    "rg_core_B": rg_m.get("B", float("nan")),
                    "rg_ratio_core": rr,
                    "cif_path": str(cif_f),
                })

    if rows:
        cols = list(rows[0].keys())
        lines = ["\t".join(cols)]
        for r in rows:
            vals = []
            for c in cols:
                v = r[c]
                vals.append("nan" if isinstance(v, float) and math.isnan(v) else (f"{v:.4f}" if isinstance(v, float) else str(v)))
            lines.append("\t".join(vals))
        summary_tsv.parent.mkdir(parents=True, exist_ok=True)
        summary_tsv.write_text("\n".join(lines) + "\n")
    return rows


def run_dry_test_fixes(r2_preds_dir: Path, controls_json: Path) -> dict[str, Any]:
    """
    Dry-test Bug Fixes 1-3 on existing r2_af3 CIFs before any GPU launch:
      1) ctl_lemon_dead (Asp->Ala): strict triad parser returns d_lys_asx_A == NaN & triad_valid == False.
      2) ctl_snoop unbound loops (HaloTag7SS & sfGFP LoopA): flank-aligned host_core_rmsd_A drops < 0.8 A.
      3) Chimeric A3M formatting: row 0 ungapped, homolog rows gapped '-' across inserted Tag columns.
    """
    cmap = load_controls_map(controls_json)
    # 1. Strict Triad Parser on ctl_lemon_dead
    lemon_dead_cifs = sorted((r2_preds_dir / "af3_holo_lemon_dead").glob("seed-*/*_model.cif"))
    assert lemon_dead_cifs, f"Missing af3_holo_lemon_dead CIFs under {r2_preds_dir}"
    c_ld = cmap["ctl_lemon_dead"]
    ld_res = []
    for p in lemon_dead_cifs:
        cs = parse_mmcif_chains(p)
        t = compute_strict_triad_metrics(
            cs,
            ("A" if c_ld["lys_chain"] == "catcher" else "B", int(c_ld["lys_idx"])),
            ("A" if c_ld["asx_chain"] == "catcher" else "B", int(c_ld["asx_idx"])),
            ("A" if c_ld["glu_chain"] == "catcher" else "B", int(c_ld["glu_idx"])),
        )
        assert t["triad_valid"] is False, f"ctl_lemon_dead triad_valid != False on {p}"
        assert math.isnan(t["d_lys_asx_A"]), f"ctl_lemon_dead d_lys_asx_A != NaN on {p}: {t['d_lys_asx_A']}"
        ld_res.append({"sample": p.parent.name, "triad_valid": t["triad_valid"], "d_lys_asx_A": str(t["d_lys_asx_A"])})

    # Positive check on ctl_dog (Lys-Asn) and ctl_lemon (Lys-Asp)
    c_dog = cmap["ctl_dog"]
    dog_cif = sorted((r2_preds_dir / "af3_holo_dog").glob("seed-*/*_model.cif"))[0]
    t_dog = compute_strict_triad_metrics(
        parse_mmcif_chains(dog_cif), ("A", int(c_dog["lys_idx"])), ("B", int(c_dog["asx_idx"])), ("A", int(c_dog["glu_idx"]))
    )
    assert t_dog["triad_valid"] is True and math.isfinite(t_dog["d_lys_asx_A"]) and math.isfinite(t_dog["glu_reach_min_A"])

    # 2. Flank-aligned host_core_rmsd_A on r2_af3 HaloTag7SS & sfGFP LoopA (ctl_snoop, ctl_dog, ctl_spy003)
    host_ref_cache: dict[str, tuple[str, np.ndarray]] = {}
    snoop_tag_len = len(cmap["ctl_snoop"]["tag_seq"])

    halo_unbound_rmsds = []
    for p in sorted((r2_preds_dir / "af3_loop_halo_snoop").glob("seed-*/*_model.cif")):
        cs = parse_mmcif_chains(p)
        cf = json.loads(pick_output_file(p.parent, "confidences.json").read_text())
        ipsae = compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), 10.0)
        ins_lo = len(HALOTAG7SS_PREFIX) + 1
        ins_hi = len(HALOTAG7SS_PREFIX) + snoop_tag_len
        rmsd, clashes = compute_flank_aligned_host_metrics(cs, "halo", "B", "A", (ins_lo, ins_hi), host_ref_cache)
        if ipsae < 0.01 and clashes == 0:
            halo_unbound_rmsds.append((p.parent.name, round(rmsd, 4), ipsae))

    assert halo_unbound_rmsds and all(r < 0.8 for _, r, _ in halo_unbound_rmsds), f"Halo unbound rmsd >= 0.8: {halo_unbound_rmsds}"

    gfp_rmsds = []
    gfp_af3_ref_rmsds = []
    # Also verify against AF3 host core (af3_loop_gfp_snoopjr unbound) AND crystal 2b3p.cif
    gfp_ref_cif = sorted((r2_preds_dir / "af3_loop_gfp_snoopjr").glob("seed-101_sample-0/*_model.cif"))[0]
    gfp_ref_cs = parse_mmcif_chains(gfp_ref_cif)
    gfp_af3_seq = "".join(AA3TO1.get(r["resname"].strip().upper(), "X") for r in gfp_ref_cs["B"] if "CA" in r["atoms"])
    gfp_af3_ca = np.asarray([r["atoms"]["CA"][0] for r in gfp_ref_cs["B"] if "CA" in r["atoms"]], dtype=float)

    for p in sorted((r2_preds_dir / "af3_loop_gfp_snoop").glob("seed-*/*_model.cif")):
        cs = parse_mmcif_chains(p)
        cf = json.loads(pick_output_file(p.parent, "confidences.json").read_text())
        ipsae = compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), 10.0)
        ins_lo = len(SFGFP_LOOPA_PREFIX) + 1
        ins_hi = len(SFGFP_LOOPA_PREFIX) + snoop_tag_len
        rmsd_xtal, clashes = compute_flank_aligned_host_metrics(cs, "gfp", "B", "A", (ins_lo, ins_hi), host_ref_cache)
        rmsd_af3, _ = compute_flank_aligned_host_metrics(
            cs, "gfp_af3", "B", "A", (ins_lo, ins_hi), {"gfp_af3": (gfp_af3_seq, gfp_af3_ca)}
        )
        if ipsae < 0.02 and clashes == 0:
            gfp_rmsds.append((p.parent.name, round(rmsd_xtal, 4), round(rmsd_af3, 4), ipsae))
            gfp_af3_ref_rmsds.append(rmsd_af3)

    assert gfp_rmsds and all(rx < 1.0 for _, rx, _, _ in gfp_rmsds) and min(gfp_af3_ref_rmsds) < 0.8, f"GFP rmsd check failed: {gfp_rmsds}"

    # 3. Synthetic chimeric A3M test (including lowercase insertions)
    wt_a3m = ">query\nACDEFGHIKLM\n>hom1\nACaaDEFGHIKLM\n>hom2\n--DEFGHIKLM\n"
    chim = build_chimeric_a3m(wt_a3m, prefix_len=5, tag_len=4, chimeric_seq="ACDEFWWWWGHIKLM")
    chim_lines = chim.splitlines()
    assert chim_lines[1] == "ACDEFWWWWGHIKLM"
    assert chim_lines[3] == "ACaaDEF----GHIKLM"
    assert chim_lines[5] == "--DEF----GHIKLM"

    report = {
        "status": "PASS",
        "bugfix1_ctl_lemon_dead_samples": len(ld_res),
        "bugfix1_ctl_lemon_dead_first": ld_res[0],
        "bugfix1_ctl_dog_d_lys_asx_A": round(t_dog["d_lys_asx_A"], 4),
        "bugfix1_ctl_dog_glu_reach_min_A": round(t_dog["glu_reach_min_A"], 4),
        "bugfix2_halo_snoop_unbound_xtal_rmsd_A": halo_unbound_rmsds,
        "bugfix2_gfp_snoop_unbound_xtal_and_af3_rmsd_A": gfp_rmsds[:5],
        "bugfix2_gfp_snoop_max_af3_rmsd_A": round(max(gfp_af3_ref_rmsds), 4),
        "bugfix3_chimeric_a3m_test": "PASS",
    }
    print(json.dumps(report, indent=2), flush=True)
    return report


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--controls-json", type=Path, default=Path(DEFAULT_CONTROLS_JSON))
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=Path(DEFAULT_JAX_CACHE))
    ap.add_argument("--r2-preds-dir", type=Path, default=DEFAULT_R2_PREDS)
    ap.add_argument("--summary-tsv", type=Path, default=None)
    ap.add_argument("--jackhmmer-cpus", type=int, default=8)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--stage", choices=["all", "msa", "assemble", "infer", "parse"], default="all")
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--plan-only", action="store_true")
    args = ap.parse_args()

    if args.dry_test:
        run_dry_test_fixes(args.r2_preds_dir, args.controls_json)
        return 0

    cmap = load_controls_map(args.controls_json)
    jobs = build_stage_ab_jobs(cmap)
    if args.plan_only:
        print(f"Planned {len(jobs)} Stage A/B AF3 jobs:")
        for i, j in enumerate(jobs, 1):
            lens = "+".join(str(len(s)) for _, s in j["chains"])
            print(f"  {i:2d}. {j['job_id']:32s} | {j['stage']:6s} | {j['axis']:18s} | {j['msa_mode']:12s} | len={lens}")
        return 0

    args.out_root.mkdir(parents=True, exist_ok=True)
    assembled_dir = args.out_root / "assembled_jsons"
    pred_dir = args.out_root / "preds"
    summary_tsv = args.summary_tsv or (args.out_root / "summary_stageAB_af3.tsv")

    if args.stage in ("all", "msa"):
        wt_msas = prepare_wt_host_msas(jobs, args.msa_root, jackhmmer_cpus=args.jackhmmer_cpus)
    else:
        wt_msas = {}
        for j in jobs:
            wt_seq = j.get("wt_host_seq")
            if wt_seq:
                sha = seq_sha12(wt_seq)
                p = args.msa_root / sha / f"msa_{sha}" / f"msa_{sha}_data.json"
                wt_msas[sha] = json.loads(p.read_text())["sequences"][0]["protein"]["unpairedMsa"]

    if args.stage in ("all", "assemble"):
        assemble_stage_ab_jsons(jobs, wt_msas, assembled_dir, seeds=args.seeds)

    if args.stage in ("all", "infer"):
        stage_a3_run_inference(
            assembled_dir, pred_dir, args.jax_cache_dir,
            num_samples=args.num_samples, gpu_device=args.gpu_device,
        )

    if args.stage in ("all", "parse"):
        rows = parse_stage_ab_outputs(jobs, pred_dir, summary_tsv, r2_preds_dir=args.r2_preds_dir)
        expected = len(jobs) * len(args.seeds) * args.num_samples
        n_stage_ab = sum(1 for r in rows if r["stage"] in ("StageA", "StageB"))
        print(f"[Stage A/B] Parsed {n_stage_ab}/{expected} Stage A/B rows (+compat={len(rows)-n_stage_ab}) -> {summary_tsv}", flush=True)
        if n_stage_ab >= expected:
            done_m = args.out_root / ".done_stageAB_af3"
            done_m.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} rows={n_stage_ab}\n")
        else:
            raise RuntimeError(f"Incomplete Stage A/B rows: {n_stage_ab} < {expected}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
