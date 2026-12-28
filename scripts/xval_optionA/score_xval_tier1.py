#!/usr/bin/env python3
"""
Tier 1 Scorer for Unified Real Catcher/Tag Cross-Validation (N = 22):
  - Full holo / apo1x / apo2x scoring for AF3 and Chai-1
  - All 5 Hard Local Host-Integrity Gates + Dimeric 1HZH Fc (H+K + glycans A+B) extras
  - 10,000x stratified bootstrap AUROC [95% CI], Spearman rho, and Mann-Whitney U p
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from run_af3_controls_r2 import (  # noqa: E402
    AA3TO1,
    AF3_DB_DIR,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
)
from run_af3_stageAB_reanchor import (  # noqa: E402
    _nw_align_pairs,
    compute_core_rg_and_plddt,
    parse_cif_atom_plddt_by_residue,
)

DEFAULT_PANEL_JSON = SCRIPT_DIR / "xval_panel_n22.json"
DEFAULT_REF_DIR = Path("<DATA_ROOT>/peptide_tag/reference/structures")
GLYCAN_RESNAMES = {"NAG", "MAN", "FUC", "GAL", "BMA", "NDG", "SIA"}


def _kabsch_fit(mob: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return (R, mob_mean, ref_mean, rmsd) aligning mob -> ref via mob_aligned = (mob - mob_mean) @ R.T + ref_mean."""
    p_mean = mob.mean(axis=0)
    q_mean = ref.mean(axis=0)
    p_c = mob - p_mean
    q_c = ref - q_mean
    u, _, vt = np.linalg.svd(p_c.T @ q_c)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    p_rot = p_c @ r.T
    rmsd = float(np.sqrt(np.mean(np.sum((p_rot - q_c) ** 2, axis=1))))
    return r, p_mean, q_mean, rmsd


def _compute_ks_h_points(res_list: list[dict[str, Any]]) -> dict[int, np.ndarray]:
    """Place amide H on residue idx (0-based) using C of idx-1 and N, CA of idx."""
    h_pts: dict[int, np.ndarray] = {}
    for idx in range(1, len(res_list)):
        r_prev = res_list[idx - 1]["atoms"]
        r_cur = res_list[idx]["atoms"]
        if "C" not in r_prev or "N" not in r_cur or "CA" not in r_cur:
            continue
        v1 = r_cur["N"][0] - r_prev["C"][0]
        v2 = r_cur["N"][0] - r_cur["CA"][0]
        n1 = float(np.linalg.norm(v1))
        n2 = float(np.linalg.norm(v2))
        if n1 < 1e-8 or n2 < 1e-8:
            continue
        u = v1 / n1 + v2 / n2
        nu = float(np.linalg.norm(u))
        if nu > 1e-6:
            h_pts[idx] = r_cur["N"][0] + 1.01 * (u / nu)
    return h_pts


def _ks_hb_energy(
    res_acc: dict[str, Any],
    res_don: dict[str, Any],
    h_don: np.ndarray,
) -> float:
    """Kabsch-Sander electrostatic H-bond energy (kcal/mol); < -0.5 indicates backbone H-bond."""
    a_at = res_acc["atoms"]
    d_at = res_don["atoms"]
    if "C" not in a_at or "O" not in a_at or "N" not in d_at:
        return 0.0
    o_i = a_at["O"][0]
    c_i = a_at["C"][0]
    n_j = d_at["N"][0]
    d_on = float(np.linalg.norm(o_i - n_j))
    d_oh = float(np.linalg.norm(o_i - h_don))
    d_ch = float(np.linalg.norm(c_i - h_don))
    d_cn = float(np.linalg.norm(c_i - n_j))
    if min(d_on, d_oh, d_ch, d_cn) < 0.5:
        return 0.0
    return 27.888 * (1.0 / d_on + 1.0 / d_ch - 1.0 / d_oh - 1.0 / d_cn)


def _load_crystal_ref(ref_pdb: str, ref_dir: Path = DEFAULT_REF_DIR) -> dict[str, Any]:
    """Load reference crystal residues, CA coordinates, sequence, and 1HZH partner/glycans."""
    if ref_pdb == "1HZH":
        from Bio.PDB import PDBParser
        pdb_path = ref_dir / "1HZH.pdb"
        if not pdb_path.exists():
            pdb_path = REPO_ROOT / "reference" / "structures" / "1HZH.pdb"
        st = PDBParser(QUIET=True).get_structure("1HZH", str(pdb_path))[0]

        def _extract_fc(ch_id: str) -> tuple[str, list[dict[str, Any]], np.ndarray]:
            seq_c, res_l, ca_l = [], [], []
            for res in st[ch_id]:
                het, rnum, _ = res.id
                rn = res.resname.strip()
                if het != " " or rn not in AA3TO1 or not (244 <= int(rnum) <= 478) or "CA" not in res:
                    continue
                atoms = {
                    a.get_name().strip(): (np.asarray(a.get_coord(), dtype=float), (a.element or a.get_name()[0]).strip().upper())
                    for a in res
                }
                seq_c.append(AA3TO1[rn])
                res_l.append({"resname": rn, "seq_id": str(rnum), "atoms": atoms})
                ca_l.append(atoms["CA"][0])
            return "".join(seq_c), res_l, np.asarray(ca_l, dtype=float)

        seq_h, res_h, ca_h = _extract_fc("H")
        seq_k, res_k, ca_k = _extract_fc("K")
        gly_pts = []
        for gch in ("A", "B"):
            if gch in st:
                for res in st[gch]:
                    if res.resname.strip() in GLYCAN_RESNAMES:
                        for a in res:
                            el = (a.element or a.get_name()[0]).strip().upper()
                            if el != "H":
                                gly_pts.append(np.asarray(a.get_coord(), dtype=float))
        return {
            "seq": seq_h,
            "res_list": res_h,
            "ca": ca_h,
            "seq_k": seq_k,
            "res_k": res_k,
            "ca_k": ca_k,
            "glycan_ab_xyz": np.asarray(gly_pts, dtype=float) if gly_pts else np.zeros((0, 3), dtype=float),
        }

    cif_path = Path(AF3_DB_DIR) / "mmcif_files" / f"{ref_pdb.lower()}.cif"
    if not cif_path.exists():
        pdb_fallback = ref_dir / f"{ref_pdb.upper()}.pdb"
        if pdb_fallback.exists():
            from Bio.PDB import PDBParser
            st = PDBParser(QUIET=True).get_structure(ref_pdb, str(pdb_fallback))[0]
            seq_c, res_l, ca_l = [], [], []
            for res in st["A"]:
                het, rnum, _ = res.id
                rn = res.resname.strip()
                if het != " " or rn not in AA3TO1 or "CA" not in res:
                    continue
                atoms = {
                    a.get_name().strip(): (np.asarray(a.get_coord(), dtype=float), (a.element or a.get_name()[0]).strip().upper())
                    for a in res
                }
                seq_c.append(AA3TO1[rn])
                res_l.append({"resname": rn, "seq_id": str(rnum), "atoms": atoms})
                ca_l.append(atoms["CA"][0])
            return {"seq": "".join(seq_c), "res_list": res_l, "ca": np.asarray(ca_l, dtype=float)}
        raise FileNotFoundError(f"Missing reference crystal for {ref_pdb}: {cif_path}")

    chains = parse_mmcif_chains(cif_path)
    seq_c, res_l, ca_l = [], [], []
    for res in chains["A"]:
        if "CA" not in res["atoms"]:
            continue
        aa = AA3TO1.get(res["resname"].strip().upper(), "X")
        seq_c.append(aa)
        res_l.append(res)
        ca_l.append(res["atoms"]["CA"][0])
    return {"seq": "".join(seq_c), "res_list": res_l, "ca": np.asarray(ca_l, dtype=float)}


def _dir_ipsae(pae: np.ndarray, src_idx: np.ndarray, dst_idx: np.ndarray, cutoff: float = 10.0) -> float:
    if len(src_idx) == 0 or len(dst_idx) == 0:
        return 0.0
    sub = pae[np.ix_(src_idx, dst_idx)]
    best = 0.0
    for row in sub:
        mask = row < cutoff
        n_i = int(np.sum(mask))
        if n_i == 0:
            continue
        d0 = max(1.0, 1.24 * ((n_i - 15) ** (1.0 / 3.0)) - 1.8) if n_i > 27 else 1.0
        sc = float(np.mean(1.0 / (1.0 + (row[mask] / d0) ** 2)))
        if sc > best:
            best = sc
    return best


def _extract_res_seq_and_ca(res_list: list[dict[str, Any]]) -> tuple[str, np.ndarray, list[int]]:
    chars, ca_pts, idxs_1 = [], [], []
    for idx_1, res in enumerate(res_list, 1):
        if "CA" not in res["atoms"]:
            continue
        chars.append(AA3TO1.get(res["resname"].strip().upper(), "X"))
        ca_pts.append(res["atoms"]["CA"][0])
        idxs_1.append(idx_1)
    return "".join(chars), np.asarray(ca_pts, dtype=float), idxs_1


def score_host_cif(
    cif_path: Path,
    ref_pdb: str,
    host_chain: str,
    catcher_chain: str,
    tag_range_b: tuple[int, int],
    linker_pad: tuple[int, int],
    is_terminal: bool = False,
    is_fc_dimer: bool = False,
    conf_json: Path | None = None,
    ref_cache: dict[str, dict[str, Any]] | None = None,
    ref_dir: Path = DEFAULT_REF_DIR,
) -> dict[str, Any]:
    """
    Compute all 5 Hard Local Host-Integrity Gates (+ 1HZH dimeric Fc extras) on a single CIF.
    """
    if ref_cache is None:
        ref_cache = {}
    if ref_pdb not in ref_cache:
        ref_cache[ref_pdb] = _load_crystal_ref(ref_pdb, ref_dir=ref_dir)
    ref = ref_cache[ref_pdb]

    cs = parse_mmcif_chains(cif_path)
    h_res = cs[host_chain]
    c_res = cs[catcher_chain]
    tag_lo, tag_hi = tag_range_b
    pad_l, pad_r = linker_pad
    cass_lo = tag_lo - pad_l
    cass_hi = tag_hi + pad_r

    # Exclusion window for core RMSD (+/-2 aa junction)
    excl_lo = cass_lo - 2
    excl_hi = cass_hi + 2

    mob_seq, mob_ca, mob_1based = _extract_res_seq_and_ca(h_res)
    pairs = _nw_align_pairs(ref["seq"], mob_seq)

    core_pairs: list[tuple[int, int]] = []
    all_host_pairs: list[tuple[int, int]] = []
    for ri, mi in pairs:
        m_res1 = mob_1based[mi]
        if cass_lo <= m_res1 <= cass_hi:
            continue
        if ref["seq"][ri] == "X" or mob_seq[mi] == "X" or ref["seq"][ri] != mob_seq[mi]:
            continue
        all_host_pairs.append((ri, mi))
        if excl_lo <= m_res1 <= excl_hi:
            continue
        core_pairs.append((ri, mi))

    if len(core_pairs) < 20:
        raise RuntimeError(f"Too few matched core residues ({len(core_pairs)}) for {cif_path}")

    p_core = np.asarray([mob_ca[mi] for _, mi in core_pairs], dtype=float)
    q_core = np.asarray([ref["ca"][ri] for ri, _ in core_pairs], dtype=float)
    r_mat, p_mean, q_mean, host_core_rmsd = _kabsch_fit(p_core, q_core)

    # Gate 2: max_host_strand_CA_disp_A (8 N-ward + 8 C-ward residues outside +/-2 hinge)
    n_ward = [(ri, mi) for ri, mi in all_host_pairs if mob_1based[mi] < excl_lo][-8:]
    c_ward = [(ri, mi) for ri, mi in all_host_pairs if mob_1based[mi] > excl_hi][:8]
    if is_terminal:
        # Terminal N-fusion has C-ward anchor residues; terminal C-fusion has N-ward anchor residues
        strand_pairs = c_ward if cass_lo == 1 else n_ward
    else:
        strand_pairs = n_ward + c_ward
    if strand_pairs:
        p_st = np.asarray([mob_ca[mi] for _, mi in strand_pairs], dtype=float)
        q_st = np.asarray([ref["ca"][ri] for ri, _ in strand_pairs], dtype=float)
        p_st_aln = (p_st - p_mean[None, :]) @ r_mat.T + q_mean[None, :]
        strand_disps = np.linalg.norm(p_st_aln - q_st, axis=1)
        max_strand_disp = float(np.max(strand_disps))
    else:
        max_strand_disp = float("nan")

    # Gate 3: flanking_CA_gap_A (internal loops only)
    if is_terminal:
        flanking_gap = float("nan")
    else:
        ca_n = h_res[cass_lo - 2]["atoms"].get("CA") if (cass_lo - 2) >= 0 and (cass_lo - 2) < len(h_res) else None
        ca_c = h_res[cass_hi]["atoms"].get("CA") if 0 <= cass_hi < len(h_res) else None
        if ca_n is not None and ca_c is not None:
            flanking_gap = float(np.linalg.norm(ca_n[0] - ca_c[0]))
        else:
            flanking_gap = float("nan")

    # Gate 4: native_HB_retention within 12 A C-alpha shell of insertion anchor(s)
    # Map ref_idx -> mob_res_0based
    ref_to_mob0: dict[int, int] = {ri: mob_1based[mi] - 1 for ri, mi in all_host_pairs}
    anchor_ref_idxs: list[int] = []
    n_side = [ri for ri, mi in all_host_pairs if mob_1based[mi] < cass_lo]
    c_side = [ri for ri, mi in all_host_pairs if mob_1based[mi] > cass_hi]
    if n_side:
        anchor_ref_idxs.append(n_side[-1])
    if c_side:
        anchor_ref_idxs.append(c_side[0])

    shell_ref_idxs: set[int] = set()
    for ari in anchor_ref_idxs:
        dists = np.linalg.norm(ref["ca"] - ref["ca"][ari], axis=1)
        for ri in np.where(dists <= 12.0)[0]:
            if int(ri) in ref_to_mob0:
                shell_ref_idxs.add(int(ri))

    ref_h = _compute_ks_h_points(ref["res_list"])
    mob_h = _compute_ks_h_points(h_res)
    native_hbs: list[tuple[int, int]] = []
    n_ref = len(ref["res_list"])
    for i in range(n_ref):
        for j in range(n_ref):
            if abs(i - j) < 3 or j not in ref_h:
                continue
            if i not in shell_ref_idxs and j not in shell_ref_idxs:
                continue
            if i not in ref_to_mob0 or j not in ref_to_mob0:
                continue
            e = _ks_hb_energy(ref["res_list"][i], ref["res_list"][j], ref_h[j])
            if e < -0.5:
                native_hbs.append((i, j))

    preserved = 0
    for ri, rj in native_hbs:
        mi = ref_to_mob0[ri]
        mj = ref_to_mob0[rj]
        if mj in mob_h and _ks_hb_energy(h_res[mi], h_res[mj], mob_h[mj]) < -0.5:
            preserved += 1
    native_hb_ret = (preserved / len(native_hbs)) if native_hbs else 1.0

    # Gate 5: host_tail_hijack_hbs, host_heavy_clashes_2p2A, nontag_ipSAE
    catcher_h = _compute_ks_h_points(c_res)
    host_non_cass_0 = [idx_0 for idx_0 in range(len(h_res)) if not (cass_lo <= (idx_0 + 1) <= cass_hi)]
    hijack_hbs = 0
    for ci in range(len(c_res)):
        for hi in host_non_cass_0:
            if hi in mob_h and _ks_hb_energy(c_res[ci], h_res[hi], mob_h[hi]) < -0.5:
                hijack_hbs += 1
            if ci in catcher_h and _ks_hb_energy(h_res[hi], c_res[ci], catcher_h[ci]) < -0.5:
                hijack_hbs += 1
    if is_fc_dimer and "C" in cs:
        c_part = cs["C"]
        part_h = _compute_ks_h_points(c_part)
        for ci in range(len(c_res)):
            for pi in range(len(c_part)):
                if pi in part_h and _ks_hb_energy(c_res[ci], c_part[pi], part_h[pi]) < -0.5:
                    hijack_hbs += 1
                if ci in catcher_h and _ks_hb_energy(c_part[pi], c_res[ci], catcher_h[ci]) < -0.5:
                    hijack_hbs += 1

    c_heavy = np.asarray(
        [xyz for res in c_res for _, (xyz, el) in res["atoms"].items() if el != "H"],
        dtype=float,
    )
    h_non_cass_heavy = np.asarray(
        [xyz for idx_0 in host_non_cass_0 for _, (xyz, el) in h_res[idx_0]["atoms"].items() if el != "H"],
        dtype=float,
    )
    host_clashes = 0
    if len(c_heavy) > 0 and len(h_non_cass_heavy) > 0:
        dmat = np.linalg.norm(c_heavy[:, None, :] - h_non_cass_heavy[None, :, :], axis=2)
        host_clashes = int(np.sum(dmat < 2.2))

    # nontag_ipSAE & tag_ipSAE
    nontag_ipsae = float("nan")
    tag_ipsae = float("nan")
    if conf_json is not None and conf_json.exists():
        cf = json.loads(conf_json.read_text())
        pae = np.asarray(cf["pae"], dtype=float)
        tc = np.asarray(cf["token_chain_ids"])
        tr = np.asarray(cf["token_res_ids"], dtype=int)
        c_idx = np.where(tc == catcher_chain)[0]
        t_idx = np.where((tc == host_chain) & (tr >= tag_lo) & (tr <= tag_hi))[0]
        nt_mask = (tc == host_chain) & ((tr < cass_lo) | (tr > cass_hi))
        if is_fc_dimer:
            nt_mask = nt_mask | (tc == "C")
        nt_idx = np.where(nt_mask)[0]
        nontag_ipsae = max(_dir_ipsae(pae, c_idx, nt_idx), _dir_ipsae(pae, nt_idx, c_idx))
        tag_ipsae = max(_dir_ipsae(pae, c_idx, t_idx), _dir_ipsae(pae, t_idx, c_idx))

    # Gate 6: Dimeric 1HZH Fc extras
    fc_dimer_rmsd = float("nan")
    partner_k_clashes = -1
    glycan_ab_clashes = -1
    if is_fc_dimer and "C" in cs:
        c_part = cs["C"]
        k_seq, k_ca, _ = _extract_res_seq_and_ca(c_part)
        k_pairs = _nw_align_pairs(ref["seq_k"], k_seq)
        k_valid = [(ri, mi) for ri, mi in k_pairs if ref["seq_k"][ri] == k_seq[mi]]
        p_dimer = np.vstack([
            np.asarray([mob_ca[mi] for _, mi in core_pairs], dtype=float),
            np.asarray([k_ca[mi] for _, mi in k_valid], dtype=float),
        ])
        q_dimer = np.vstack([
            np.asarray([ref["ca"][ri] for ri, _ in core_pairs], dtype=float),
            np.asarray([ref["ca_k"][ri] for ri, _ in k_valid], dtype=float),
        ])
        r_dim, pm_dim, qm_dim, fc_dimer_rmsd = _kabsch_fit(p_dimer, q_dimer)

        insert_heavy = np.asarray(
            [
                xyz
                for idx_0 in range(cass_lo - 1, min(cass_hi, len(h_res)))
                for _, (xyz, el) in h_res[idx_0]["atoms"].items()
                if el != "H"
            ],
            dtype=float,
        )
        cat_plus_ins = np.vstack([c_heavy, insert_heavy]) if len(insert_heavy) > 0 else c_heavy
        k_heavy = np.asarray(
            [xyz for res in c_part for _, (xyz, el) in res["atoms"].items() if el != "H"],
            dtype=float,
        )
        if len(cat_plus_ins) > 0 and len(k_heavy) > 0:
            partner_k_clashes = int(np.sum(np.linalg.norm(cat_plus_ins[:, None, :] - k_heavy[None, :, :], axis=2) < 2.2))
        else:
            partner_k_clashes = 0

        gly_xyz = ref["glycan_ab_xyz"]
        if len(cat_plus_ins) > 0 and len(gly_xyz) > 0:
            cat_on_1hzh = (cat_plus_ins - pm_dim[None, :]) @ r_dim.T + qm_dim[None, :]
            glycan_ab_clashes = int(np.sum(np.linalg.norm(cat_on_1hzh[:, None, :] - gly_xyz[None, :, :], axis=2) < 2.2))
        else:
            glycan_ab_clashes = 0

    g1_ok = math.isfinite(host_core_rmsd) and host_core_rmsd <= 1.5
    g2_ok = math.isfinite(max_strand_disp) and max_strand_disp <= 2.0
    g3_ok = is_terminal or (math.isfinite(flanking_gap) and flanking_gap <= 7.5)
    g4_ok = native_hb_ret >= 0.90
    g5_ok = (
        hijack_hbs == 0
        and host_clashes == 0
        and (not math.isfinite(nontag_ipsae) or nontag_ipsae <= 0.05)
    )
    g6_ok = (not is_fc_dimer) or (
        math.isfinite(fc_dimer_rmsd)
        and fc_dimer_rmsd <= 2.5
        and partner_k_clashes == 0
        and glycan_ab_clashes == 0
    )

    return {
        "host_core_rmsd_A": round(host_core_rmsd, 4),
        "max_host_strand_CA_disp_A": round(max_strand_disp, 4) if math.isfinite(max_strand_disp) else float("nan"),
        "flanking_CA_gap_A": round(flanking_gap, 4) if math.isfinite(flanking_gap) else float("nan"),
        "native_HB_count": len(native_hbs),
        "native_HB_preserved": preserved,
        "native_HB_retention": round(native_hb_ret, 4),
        "host_tail_hijack_hbs": hijack_hbs,
        "host_heavy_clashes_2p2A": host_clashes,
        "nontag_ipSAE": round(nontag_ipsae, 4) if math.isfinite(nontag_ipsae) else float("nan"),
        "tag_ipSAE": round(tag_ipsae, 4) if math.isfinite(tag_ipsae) else float("nan"),
        "fc_dimer_rmsd_A": round(fc_dimer_rmsd, 4) if math.isfinite(fc_dimer_rmsd) else float("nan"),
        "partner_K_clashes_2p2A": partner_k_clashes,
        "glycan_AB_clashes_2p2A": glycan_ab_clashes,
        "host_gate_all_pass": int(g1_ok and g2_ok and g3_ok and g4_ok and g5_ok and g6_ok),
    }


def _strict_triad_geom(
    cs: dict[str, list[dict[str, Any]]],
    lys_pos: list[Any],
    asx_pos: list[Any],
    glu_pos: list[Any],
) -> dict[str, float]:
    nan = float("nan")
    out = {
        "d_nz_cg_A": nan,
        "d_glu_lys_A": nan,
        "d_glu_asx_A": nan,
        "burgi_dunitz_deg": nan,
        "tag_d_nc_A": nan,
    }
    l_ch, l_idx = str(lys_pos[0]), int(lys_pos[1])
    a_ch, a_idx = str(asx_pos[0]), int(asx_pos[1])
    e_ch, e_idx = str(glu_pos[0]), int(glu_pos[1])

    if "B" in cs and len(cs["B"]) >= 2:
        b0 = cs["B"][0]["atoms"].get("CA")
        b1 = cs["B"][-1]["atoms"].get("CA")
        if b0 is not None and b1 is not None:
            out["tag_d_nc_A"] = float(np.linalg.norm(b0[0] - b1[0]))

    def _get(ch: str, idx: int) -> dict[str, Any] | None:
        rs = cs.get(ch, [])
        return rs[idx - 1] if 1 <= idx <= len(rs) else None

    rk, ra, re = _get(l_ch, l_idx), _get(a_ch, a_idx), _get(e_ch, e_idx)
    if rk is None or ra is None or re is None:
        return out
    if rk["resname"].strip().upper() == "LYS" and "NZ" in rk["atoms"]:
        nz = rk["atoms"]["NZ"][0]
        if ra["resname"].strip().upper() in ("ASP", "ASN") and "CG" in ra["atoms"]:
            cg = ra["atoms"]["CG"][0]
            out["d_nz_cg_A"] = float(np.linalg.norm(nz - cg))
            if "OD1" in ra["atoms"]:
                v1 = nz - cg
                v2 = ra["atoms"]["OD1"][0] - cg
                n1, n2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
                if n1 > 1e-8 and n2 > 1e-8:
                    out["burgi_dunitz_deg"] = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))))
        if re["resname"].strip().upper() in ("GLU", "ASP", "GLN"):
            e_pts = [re["atoms"][an][0] for an in ("OE1", "OE2", "OD1", "OD2") if an in re["atoms"]]
            if e_pts and "NZ" in rk["atoms"]:
                out["d_glu_lys_A"] = min(float(np.linalg.norm(ep - nz)) for ep in e_pts)
            a_pts = [ra["atoms"][an][0] for an in ("OD1", "OD2", "ND2") if an in ra["atoms"]]
            if e_pts and a_pts:
                out["d_glu_asx_A"] = min(float(np.linalg.norm(ep - ap)) for ep in e_pts for ap in a_pts)
    return out


def _ca_rg(cs: dict[str, list[dict[str, Any]]], chain_id: str) -> float:
    if chain_id not in cs:
        return float("nan")
    pts = [r["atoms"]["CA"][0] for r in cs[chain_id] if "CA" in r["atoms"]]
    if len(pts) < 5:
        return float("nan")
    arr = np.asarray(pts, dtype=float)
    return float(np.sqrt(np.mean(np.sum((arr - arr.mean(axis=0)) ** 2, axis=1))))


def _core_ca_coords(cs: dict[str, list[dict[str, Any]]], chain_id: str) -> np.ndarray:
    if chain_id not in cs:
        return np.zeros((0, 3), dtype=float)
    pts = [r["atoms"]["CA"][0] for r in cs[chain_id] if "CA" in r["atoms"]]
    return np.asarray(pts, dtype=float)


def _core_ca_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 10 or len(a) != len(b):
        return float("nan")
    _, _, _, rmsd = _kabsch_fit(a, b)
    return rmsd


def score_af3_tier1(
    af3_jobs: list[dict[str, Any]],
    pred_dir: Path,
    ref_dir: Path = DEFAULT_REF_DIR,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    ref_cache: dict[str, dict[str, Any]] = {}
    all_rows: list[dict[str, Any]] = []
    host_rows: list[dict[str, Any]] = []

    # First pass: collect best holo Catcher CA per apo_short_id for apo_vs_holo_core_rmsd_A
    holo_ca_by_apo: dict[str, np.ndarray] = {}
    for job in af3_jobs:
        if job["category"] != "holo":
            continue
        jdir = pred_dir / job["job_id"]
        if not jdir.exists():
            continue
        best_rank = -1e9
        best_ca = None
        for _, sdir in find_sample_dirs(jdir):
            sf = pick_output_file(sdir, "summary_confidences.json")
            cf_p = pick_output_file(sdir, "model.cif")
            if not (sf and cf_p):
                continue
            rs = float(json.loads(sf.read_text()).get("ranking_score", 0.0))
            if rs > best_rank:
                best_rank = rs
                best_ca = _core_ca_coords(parse_mmcif_chains(cf_p), "A")
        if best_ca is not None and job["apo_short_id"] not in holo_ca_by_apo:
            holo_ca_by_apo[job["apo_short_id"]] = best_ca

    # Score all jobs
    apo1x_rg_by_short: dict[str, list[float]] = {}
    for job in af3_jobs:
        jid = job["job_id"]
        jdir = pred_dir / jid
        if not jdir.exists():
            continue
        for s_lbl, sdir in find_sample_dirs(jdir):
            sf = pick_output_file(sdir, "summary_confidences.json")
            cf_p = pick_output_file(sdir, "confidences.json")
            cif_p = pick_output_file(sdir, "model.cif")
            if not (sf and cf_p and cif_p):
                continue
            sc = json.loads(sf.read_text())
            cf = json.loads(cf_p.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            tc = list(cf["token_chain_ids"])
            cs = parse_mmcif_chains(cif_p)

            ptm = float(sc.get("ptm", float("nan")))
            iptm = float(sc.get("iptm") or 0.0)
            ranking_score = float(sc.get("ranking_score", float("nan")))
            res_plddt = parse_cif_atom_plddt_by_residue(cif_p, cf)
            _, ch_plddt = compute_core_rg_and_plddt(cs, res_plddt, plddt_thresh=70.0)
            mean_plddt = ch_plddt.get("A", float(np.mean(cf["atom_plddts"])))
            core_vals = [v for (ch, _), v in res_plddt.items() if ch == "A" and v >= 70.0]
            core_plddt = float(np.mean(core_vals)) if core_vals else mean_plddt

            if len(set(tc)) >= 2:
                ch_arr = np.array(tc)
                min_pae_inter = float(np.min(pae[ch_arr[:, None] != ch_arr[None, :]]))
                ipsae = compute_dunbrack_ipsae(pae, tc, cutoff=10.0)
            else:
                min_pae_inter = float("nan")
                ipsae = 0.0

            rg_a = _ca_rg(cs, "A")
            if job["category"] == "apo1x":
                apo1x_rg_by_short.setdefault(job["apo_short_id"], []).append(rg_a)

            apo_vs_holo = float("nan")
            if job["category"] == "apo1x" and job["apo_short_id"] in holo_ca_by_apo:
                apo_vs_holo = _core_ca_rmsd(_core_ca_coords(cs, "A"), holo_ca_by_apo[job["apo_short_id"]])

            tri = (
                _strict_triad_geom(cs, job["lys"], job["asx"], job["glu"])
                if job.get("lys") is not None
                else {k: float("nan") for k in ("d_nz_cg_A", "d_glu_lys_A", "d_glu_asx_A", "burgi_dunitz_deg", "tag_d_nc_A")}
            )

            row: dict[str, Any] = {
                "engine": "AF3",
                "job_id": jid,
                "category": job["category"],
                "control_id": job["control_id"],
                "short_id": job["short_id"],
                "apo_short_id": job["apo_short_id"],
                "host_context": job.get("host_context") or "",
                "sample": s_lbl,
                "ptm": round(ptm, 4),
                "iptm": round(iptm, 4),
                "ipsae": round(ipsae, 4),
                "ranking_score": round(ranking_score, 4),
                "mean_pLDDT": round(mean_plddt, 2),
                "core_pLDDT": round(core_plddt, 2),
                "min_pae_inter": round(min_pae_inter, 3) if math.isfinite(min_pae_inter) else float("nan"),
                "rg_CA_A": round(rg_a, 3) if math.isfinite(rg_a) else float("nan"),
                "apo_vs_holo_core_rmsd_A": round(apo_vs_holo, 3) if math.isfinite(apo_vs_holo) else float("nan"),
                **{k: (round(v, 3) if math.isfinite(v) else float("nan")) for k, v in tri.items()},
                "cif_path": str(cif_p),
            }

            if job.get("host_context"):
                hm = score_host_cif(
                    cif_p,
                    ref_pdb=job["ref_pdb"],
                    host_chain="B",
                    catcher_chain="A",
                    tag_range_b=tuple(job["tag_range_b"]),
                    linker_pad=tuple(job["linker_pad"]),
                    is_terminal=bool(job["is_terminal"]),
                    is_fc_dimer=bool(job["is_fc_dimer"]),
                    conf_json=cf_p,
                    ref_cache=ref_cache,
                    ref_dir=ref_dir,
                )
                row.update(hm)
                host_rows.append(dict(row))

            all_rows.append(row)

    # Second pass: apo2x Rg_ratio and conditioned domain_swap_flag
    apo1x_rg_mean = {k: float(np.mean(v)) for k, v in apo1x_rg_by_short.items() if v}
    for row in all_rows:
        if row["category"] == "apo2x":
            ref_rg = apo1x_rg_mean.get(row["apo_short_id"], float("nan"))
            if math.isfinite(ref_rg) and ref_rg > 0 and math.isfinite(row["rg_CA_A"]):
                rg_rat = row["rg_CA_A"] / ref_rg
                row["Rg_ratio"] = round(rg_rat, 4)
                row["domain_swap_flag"] = int(rg_rat > 1.10 and row["ipsae"] >= 0.20)
            else:
                row["Rg_ratio"] = float("nan")
                row["domain_swap_flag"] = 0
        else:
            row["Rg_ratio"] = float("nan")
            row["domain_swap_flag"] = 0

    return all_rows, host_rows


def _bootstrap_auroc(y_true: np.ndarray, y_score: np.ndarray, n_boot: int = 10000, seed: int = 42) -> tuple[float, float, float, float, str]:
    """Compute ROC-AUC (oriented >= 0.5), 10,000x stratified bootstrap 95% CI, and two-sided MW U p."""
    pos = y_score[y_true == 1]
    neg = y_score[y_true == 0]
    if len(pos) < 2 or len(neg) < 2:
        return float("nan"), float("nan"), float("nan"), float("nan"), "NA"

    def _raw_auc(p: np.ndarray, n: np.ndarray) -> float:
        diff = p[:, None] - n[None, :]
        return float((np.sum(diff > 0) + 0.5 * np.sum(diff == 0)) / (len(p) * len(n)))

    auc_hi = _raw_auc(pos, neg)
    flip = auc_hi < 0.5
    auc = (1.0 - auc_hi) if flip else auc_hi
    direction = "lower_is_pos" if flip else "higher_is_pos"

    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot, dtype=float)
    np_len, nn_len = len(pos), len(neg)
    for b in range(n_boot):
        bp = pos[rng.integers(0, np_len, size=np_len)]
        bn = neg[rng.integers(0, nn_len, size=nn_len)]
        val = _raw_auc(bp, bn)
        boots[b] = (1.0 - val) if flip else val
    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    mw_p = float(mannwhitneyu(pos, neg, alternative="two-sided").pvalue)
    return auc, float(ci_lo), float(ci_hi), mw_p, direction


def compute_tier1_stats(
    panel: list[dict[str, Any]],
    model_rows: list[dict[str, Any]],
    engine: str = "AF3",
) -> list[dict[str, Any]]:
    """Evaluate Axis 1A, Axis 1B, and Axis 2 (deduplicated n=14) with 10,000x bootstrap AUROC + Spearman rho."""
    by_cid = {r["control_id"]: r for r in panel}
    # Aggregate per-job means
    by_job_cat: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for r in model_rows:
        if r["engine"] != engine:
            continue
        by_job_cat.setdefault((r["category"], r["control_id"]), []).append(r)

    by_apo_cat: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for r in model_rows:
        if r["engine"] != engine:
            continue
        by_apo_cat.setdefault((r["category"], r["apo_short_id"]), []).append(r)

    per_ctrl: list[dict[str, Any]] = []
    for p in panel:
        cid = p["control_id"]
        apo_s = p["apo_short_id"]
        holo_rs = by_job_cat.get(("holo", cid), [])
        apo1_rs = by_apo_cat.get(("apo1x", apo_s), [])
        apo2_rs = by_apo_cat.get(("apo2x", apo_s), [])
        if not holo_rs:
            continue

        def _m(rs: list[dict[str, Any]], k: str) -> float:
            vs = [float(x[k]) for x in rs if x.get(k) is not None and math.isfinite(float(x[k]))]
            return float(np.mean(vs)) if vs else float("nan")

        holo_ip = _m(holo_rs, "ipsae")
        apo2_ip = _m(apo2_rs, "ipsae")
        per_ctrl.append({
            **p,
            "holo_ipSAE": holo_ip,
            "holo_ipTM": _m(holo_rs, "iptm"),
            "holo_pTM": _m(holo_rs, "ptm"),
            "d_nz_cg_A": _m(holo_rs, "d_nz_cg_A"),
            "d_glu_lys_A": _m(holo_rs, "d_glu_lys_A"),
            "d_glu_asx_A": _m(holo_rs, "d_glu_asx_A"),
            "apo_pTM": _m(apo1_rs, "ptm"),
            "apo_mean_pLDDT": _m(apo1_rs, "mean_pLDDT"),
            "apo_vs_holo_core_rmsd_A": _m(apo1_rs, "apo_vs_holo_core_rmsd_A"),
            "apo2x_ipSAE": apo2_ip,
            "ipsae_margin": (holo_ip - apo2_ip) if (math.isfinite(holo_ip) and math.isfinite(apo2_ip)) else float("nan"),
        })

    stats_rows: list[dict[str, Any]] = []

    def _eval_axis(axis_name: str, subset: list[dict[str, Any]], label_key: str, metrics: list[str], spearman_key: str | None = None) -> None:
        for mk in metrics:
            valid = [r for r in subset if r.get(label_key) is not None and math.isfinite(float(r.get(mk, float("nan"))))]
            if len(valid) < 4:
                continue
            y = np.array([int(r[label_key]) for r in valid], dtype=int)
            x = np.array([float(r[mk]) for r in valid], dtype=float)
            auc, lo, hi, mwp, dirc = _bootstrap_auroc(y, x)
            rho, sp_p = (float("nan"), float("nan"))
            if spearman_key:
                sp_rows = [r for r in subset if r.get(spearman_key) is not None and math.isfinite(float(r.get(mk, float("nan"))))]
                if len(sp_rows) >= 5:
                    rho_r, sp_p_r = spearmanr([float(r[mk]) for r in sp_rows], [float(r[spearman_key]) for r in sp_rows])
                    rho, sp_p = float(rho_r), float(sp_p_r)
            stats_rows.append({
                "engine": engine,
                "axis": axis_name,
                "metric": mk,
                "n": len(valid),
                "n_pos": int(np.sum(y == 1)),
                "n_neg": int(np.sum(y == 0)),
                "AUROC": round(auc, 4) if math.isfinite(auc) else float("nan"),
                "CI95_lo": round(lo, 4) if math.isfinite(lo) else float("nan"),
                "CI95_hi": round(hi, 4) if math.isfinite(hi) else float("nan"),
                "MW_p": mwp,
                "direction": dirc,
                "Spearman_rho": round(rho, 4) if math.isfinite(rho) else float("nan"),
                "Spearman_p": sp_p,
            })

    cat_metrics = ["holo_ipSAE", "holo_ipTM", "d_nz_cg_A", "d_glu_lys_A", "d_glu_asx_A", "ipsae_margin"]
    sol_metrics = ["apo_pTM", "apo_mean_pLDDT", "apo_vs_holo_core_rmsd_A", "apo2x_ipSAE"]
    _eval_axis("Axis1A_StrictCat", per_ctrl, "cat_axis1a", cat_metrics, "log10_k2_all")
    _eval_axis("Axis1B_AllFuncCat", per_ctrl, "cat_axis1b", cat_metrics, "log10_k2_all")
    unique_folds = [r for r in per_ctrl if r["unique_fold_rep"]]
    _eval_axis("Axis2_Sol_n14", unique_folds, "sol_binary_all", sol_metrics, "sol_tier_ord")
    return stats_rows


def write_tsv(rows: list[dict[str, Any]], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        out_path.write_text("")
        return
    cols = list(rows[0].keys())
    with out_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({
                k: ("nan" if isinstance(r.get(k), float) and not math.isfinite(r[k]) else r.get(k, ""))
                for k in cols
            })


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-json", type=Path, default=DEFAULT_PANEL_JSON)
    ap.add_argument("--af3-meta", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_jobs_meta.json"))
    ap.add_argument("--af3-preds", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds"))
    ap.add_argument("--out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/results/xval_2026-12-15"))
    ap.add_argument("--ref-dir", type=Path, default=DEFAULT_REF_DIR)
    args = ap.parse_args()

    panel = json.loads(args.panel_json.read_text())
    af3_jobs = json.loads(args.af3_meta.read_text())
    af3_rows, host_rows = score_af3_tier1(af3_jobs, args.af3_preds, ref_dir=args.ref_dir)
    stats_rows = compute_tier1_stats(panel, af3_rows, engine="AF3")

    write_tsv(af3_rows, args.out_dir / "tier1_af3_models.tsv")
    write_tsv(host_rows, args.out_dir / "tier1_host_integrity.tsv")
    write_tsv(stats_rows, args.out_dir / "tier1_af3_stats.tsv")
    (args.out_dir / "tier1_af3_stats.json").write_text(json.dumps(stats_rows, indent=2) + "\n")
    print(f"[score_xval_tier1] AF3 rows={len(af3_rows)}, host_rows={len(host_rows)}, stats={len(stats_rows)} -> {args.out_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
