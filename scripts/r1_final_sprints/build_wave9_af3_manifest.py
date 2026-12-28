#!/usr/bin/env python3
"""
Wave-9 Sequence Design & Pre-AF3 Funnel (Spec v3.0 Sec 1, Wave-9A linear14 + Wave-9B hp16):
  - Globs */inference_samples/*/*_generated.cif (excluding dry_* unless --include-dry)
  - Supports both linear14 (tag_len=14, Asp8, MOTIF_LINEAR_CIF) and hp16 (tag_len=16, Asp13, fixed B9 Gly, MOTIF_HP16_CIF)
  - Novelty TM < 0.55 vs L98, L106, L104, and bb08 (SRC_HP16_CIF)
  - SolubleMPNN T=0.25 (1x16) + T=0.20 (1x16), taking 6@0.25 + 6@0.20
  - Hard pre-Rosetta ToxSynFilter + Hygiene + FTO (<30% Catcher, <35% Tag)
  - Rosetta FastRelax+IA + PROPKA3 -> <=max_af3_catchers 3-seed AF3 JSONs + Input.from_json validation.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import Bio.PDB
from Bio.PDB.SASA import ShrakeRupley
import gemmi
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_sprint1_denovo import thread_pdb_from_cif  # noqa: E402
from build_sprint3_diversity import (  # noqa: E402
    SOLUBLEMPNN_CKPT_DEFAULT,
    _write_af3_json,
    detect_ligandmpnn_run,
    detect_mpnn_python,
    score_exit_cone,
)
from build_w8_rescue_af3_manifest import _virtual_cb  # noqa: E402
from build_wave7_af3_manifest import (  # noqa: E402
    AF3_PYTHON,
    MAX_ASA,
    _parse_mpnn_seqs,
    approx_tm_score,
    classify_ss_from_chain,
    make_same_comp_scramble,
    run_rosetta_single_relax_ia,
)
from run_track3b_wave9_rfd4 import MOTIF_HP16_CIF, MOTIF_LINEAR_CIF, SRC_HP16_CIF, SRC_LINEAR_CIF  # noqa: E402
from score_sprint1_stage1 import evaluate_af3_dir_metrics  # noqa: E402
from score_v21_pipeline import check_p0_seq_hygiene_v21, run_propka_v21  # noqa: E402
from sprint2_utils import compute_fto_identities, load_unified_fto_catchers, max_20aa_window_identity  # noqa: E402

W9_DIR = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave9")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/wave9_af3_2026-12-17")

CTL_DOG_HOLO_DIR = Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_dog")
REF_HOLO_DIRS = [
    Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__holo"),
    Path("<DATA_ROOT>/peptide_tag/runs/w7_rescue_af3_2026-12-17/af3_preds/w7_L106_H78F_S42V__holo"),
    Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8/pre_af3_funnel/af3_out/w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5__holo"),
]

_RE_NGLY = re.compile(r"N[^P][ST]")
_RE_FURIN = re.compile(r"R.[KR]R")


def _extract_ca_coords(struct_path: Path, chain_id: str = "A") -> np.ndarray:
    st = gemmi.read_structure(str(struct_path))[0]
    pts = [
        [r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z]
        for r in st[chain_id]
        if "CA" in r
    ]
    return np.array(pts, dtype=float)


def build_omit_per_residue_json_w9(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    is_hp16: bool,
    out_json: Path,
) -> dict[str, str]:
    """Ban CHDEKRSNTQYW within 5.5 A heavy or 6.8 A forward CB cone of triad K/E/D + ban reactive DG/DS."""
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    tag_ch = st["B"]
    res_k = cat_ch[idx_k - 1]
    res_e = cat_ch[idx_e - 1]
    res_d = tag_ch[idx_d - 1]
    triad_pts = np.array([
        [a.pos.x, a.pos.y, a.pos.z]
        for r, anames in (
            (res_k, ("CG", "CD", "CE", "NZ")),
            (res_e, ("CG", "CD", "OE1", "OE2")),
            (res_d, ("CG", "OD1", "OD2")),
        )
        for an in anames if an in r
        for a in [r[an][0]]
    ])
    skip_tag = {idx_d, 9} if is_hp16 else {idx_d}
    omit_map: dict[str, str] = {}
    for ch_id, ch, skip_set in (("A", cat_ch, {idx_k, idx_e}), ("B", tag_ch, skip_tag)):
        for i, r in enumerate(ch, 1):
            if i in skip_set:
                continue
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
            d_all = float(np.min(np.linalg.norm(pts[:, None, :] - triad_pts[None, :, :], axis=-1)))
            ban = d_all < 5.5
            if not ban and "CA" in r:
                ca = np.array([r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z], dtype=float)
                cb = _virtual_cb(r)
                if cb is not None:
                    dists_cb = np.linalg.norm(triad_pts - cb[None, :], axis=-1)
                    j_min = int(np.argmin(dists_cb))
                    if float(dists_cb[j_min]) < 6.8:
                        v_cb = cb - ca
                        v_ke = triad_pts[j_min] - ca
                        cos_ang = float(np.dot(v_cb, v_ke) / ((np.linalg.norm(v_cb) * np.linalg.norm(v_ke)) + 1e-12))
                        if cos_ang >= 0.50:
                            ban = True
            if ban:
                omit_map[f"{ch_id}{i}"] = "CHDEKRSNTQYW"
    if idx_d + 1 <= len(tag_ch):
        b_next = f"B{idx_d + 1}"
        prev_ban = omit_map.get(b_next, "")
        omit_map[b_next] = "".join(sorted(set(prev_ban) | {"G", "S"}))
    out_json.write_text(json.dumps(omit_map) + "\n")
    return omit_map


_MAX_ASA_20 = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}


def build_bias_per_residue_json_w9(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    is_hp16: bool,
    omit_map: dict[str, str],
    out_json: Path,
) -> None:
    """Strictly non-cleft Catcher surface bias (R:+0.25, K/E:-0.6) + Tag-flank positive bias."""
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    tag_ch = st["B"]
    tag_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in tag_ch for a in r], dtype=float)
    triad_pts = np.array([
        [a.pos.x, a.pos.y, a.pos.z]
        for r in (cat_ch[idx_k - 1], cat_ch[idx_e - 1], tag_ch[idx_d - 1])
        for a in r
    ], dtype=float)

    bp = Bio.PDB.PDBParser(QUIET=True).get_structure("bias", str(pdb_p))[0]
    sr = ShrakeRupley()
    sr.compute(bp, level="R")

    bias_map: dict[str, dict[str, float]] = {}
    surf_bias = {"K": -0.6, "E": -0.6, "R": 0.25, "Q": 0.25, "N": 0.20, "T": 0.20, "S": 0.15, "D": 0.15}
    for i, r in enumerate(cat_ch, 1):
        key = f"A{i}"
        if i in (idx_k, idx_e) or key in omit_map:
            continue
        pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r], dtype=float)
        d_tag = float(np.min(np.linalg.norm(pts[:, None, :] - tag_pts[None, :, :], axis=-1)))
        d_tri = float(np.min(np.linalg.norm(pts[:, None, :] - triad_pts[None, :, :], axis=-1)))
        max_asa = _MAX_ASA_20.get(r.name, 180.0)
        rasa = float(getattr(bp["A"][i], "sasa", 0.0)) / max_asa
        if d_tag > 8.0 and d_tri > 10.0 and rasa >= 0.30:
            bias_map[key] = dict(surf_bias)

    l_t = len(tag_ch)
    flank_pos = {1, 2, 3, l_t - 2, l_t - 1, l_t}
    flank_bias = {"K": 1.5, "R": 1.5, "D": -2.0, "E": -2.0}
    for i in sorted(flank_pos):
        if i < 1 or i > l_t or i == idx_d or (is_hp16 and i == 9):
            continue
        key = f"B{i}"
        if key not in omit_map:
            bias_map[key] = dict(flank_bias)
    out_json.write_text(json.dumps(bias_map) + "\n")


def evaluate_wave9_backbone(args_tuple: tuple[Any, ...]) -> dict[str, Any] | None:
    if len(args_tuple) == 4:
        cif_p, prep_dir, min_term_dist_min, min_exit_angle_deg = args_tuple
    else:
        cif_p, prep_dir = args_tuple
        min_term_dist_min, min_exit_angle_deg = 6.0, 60.0
    try:
        st = gemmi.read_structure(str(cif_p))
        mdl = st[0]
        chains = [ch for ch in mdl]
        tag_cands = [ch for ch in chains if len(ch) in (14, 16)]
        cat_cands = [ch for ch in chains if len(ch) >= 80]
        if len(tag_cands) != 1 or len(cat_cands) != 1:
            return None
        tag_ch = tag_cands[0]
        cat_ch = cat_cands[0]
        tag_len = len(tag_ch)
        is_hp16 = tag_len == 16
        idx_d = 13 if is_hp16 else 8
        motif_cif = MOTIF_HP16_CIF if is_hp16 else MOTIF_LINEAR_CIF

        ref = gemmi.read_structure(str(motif_cif))[0]
        ref_bb, gen_bb = [], []
        for r_ref, r_gen in zip(ref["A"], tag_ch):
            for an in ("N", "CA", "C"):
                ref_bb.append(r_ref[an][0].pos)
                gen_bb.append(r_gen[an][0].pos)
        sup = gemmi.superpose_positions(ref_bb, gen_bb)

        def _xf(pos: gemmi.Position) -> np.ndarray:
            p = sup.transform.apply(pos)
            return np.array([p.x, p.y, p.z], dtype=float)

        ref_nz = np.array(ref["B"]["1"][0]["NZ"][0].pos.tolist())
        ref_cd = np.array(ref["B"]["2"][0]["CD"][0].pos.tolist())
        ref_asp = ref["A"][str(idx_d)][0]
        ref_cg = np.array(ref_asp["CG"][0].pos.tolist())

        cat_res = [r for r in cat_ch]
        l_c = len(cat_res)
        best_k = min(
            ((np.linalg.norm(_xf(r["NZ"][0].pos) - ref_nz), idx + 1, r) for idx, r in enumerate(cat_res) if r.name == "LYS" and "NZ" in r),
            key=lambda x: x[0],
            default=(99.0, -1, None),
        )
        best_e = min(
            ((np.linalg.norm(_xf(r["CD"][0].pos) - ref_cd), idx + 1, r) for idx, r in enumerate(cat_res) if r.name == "GLU" and "CD" in r),
            key=lambda x: x[0],
            default=(99.0, -1, None),
        )
        if best_k[2] is None or best_e[2] is None:
            return None
        idx_k, res_k = best_k[1], best_k[2]
        idx_e, res_e = best_e[1], best_e[2]
        if not (3 <= idx_k <= l_c - 2 and 3 <= idx_e <= l_c - 2):
            return None

        gen_asp = tag_ch[idx_d - 1]
        sq_dists = [
            np.sum((_xf(gen_asp["CG"][0].pos) - ref_cg) ** 2),
            np.sum((_xf(res_e["CD"][0].pos) - ref_cd) ** 2),
        ]
        for an in ("CE", "NZ"):
            sq_dists.append(np.sum((_xf(res_k[an][0].pos) - np.array(ref["B"]["1"][0][an][0].pos.tolist())) ** 2))
        od_p1 = np.sum((_xf(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2) + np.sum(
            (_xf(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2
        )
        od_p2 = np.sum((_xf(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2) + np.sum(
            (_xf(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2
        )
        oe_p1 = np.sum((_xf(res_e["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2) + np.sum(
            (_xf(res_e["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2
        )
        oe_p2 = np.sum((_xf(res_e["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2) + np.sum(
            (_xf(res_e["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2
        )
        tip_rmsd = float(np.sqrt((sum(sq_dists) + min(od_p1, od_p2) + min(oe_p1, oe_p2)) / 8.0))

        nz = _xf(res_k["NZ"][0].pos)
        cg = _xf(gen_asp["CG"][0].pos)
        od1, od2 = _xf(gen_asp["OD1"][0].pos), _xf(gen_asp["OD2"][0].pos)
        oe1, oe2 = _xf(res_e["OE1"][0].pos), _xf(res_e["OE2"][0].pos)
        d_k_cg = float(np.linalg.norm(nz - cg))
        d_e_d = float(min(np.linalg.norm(oe1 - od1), np.linalg.norm(oe1 - od2), np.linalg.norm(oe2 - od1), np.linalg.norm(oe2 - od2)))
        d_e_k = float(min(np.linalg.norm(oe1 - nz), np.linalg.norm(oe2 - nz)))

        bb_a = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in tag_ch for a in r if a.name in ("N", "CA", "C", "O")])
        bb_c = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cat_ch for a in r if a.name in ("N", "CA", "C", "O")])
        n_clash = int(np.sum(np.linalg.norm(bb_a[:, None, :] - bb_c[None, :, :], axis=-1) < 2.2))

        if not (tip_rmsd <= 0.8 and d_k_cg <= 3.5 and d_e_d <= 3.2 and d_e_k >= 3.2 and n_clash == 0):
            return None

        term_pts = np.array([
            [tag_ch[0]["CA"][0].pos.x, tag_ch[0]["CA"][0].pos.y, tag_ch[0]["CA"][0].pos.z],
            [tag_ch[-1]["CA"][0].pos.x, tag_ch[-1]["CA"][0].pos.y, tag_ch[-1]["CA"][0].pos.z],
            [cat_res[0]["CA"][0].pos.x, cat_res[0]["CA"][0].pos.y, cat_res[0]["CA"][0].pos.z],
            [cat_res[-1]["CA"][0].pos.x, cat_res[-1]["CA"][0].pos.y, cat_res[-1]["CA"][0].pos.z],
        ])
        triad_pts = np.array([
            [a.pos.x, a.pos.y, a.pos.z]
            for r in (gen_asp, res_k, res_e)
            for a in r
            if a.name not in ("N", "CA", "C", "O")
        ])
        min_term_dist = float(np.min(np.linalg.norm(triad_pts[:, None, :] - term_pts[None, :, :], axis=-1)))
        if min_term_dist < float(min_term_dist_min):
            return None

        tag_bb_rmsd = float(sup.rmsd)
        if tag_bb_rmsd > 1.0:
            return None

        # Inter-chain Tag-Catcher BB HBs >= 4 (N..O <= 3.5 A)
        tag_no = np.array([[r[an][0].pos.x, r[an][0].pos.y, r[an][0].pos.z] for r in tag_ch for an in ("N", "O") if an in r])
        cat_no = np.array([[r[an][0].pos.x, r[an][0].pos.y, r[an][0].pos.z] for r in cat_ch for an in ("N", "O") if an in r])
        # Count Tag N/O paired with Catcher O/N
        tag_n = np.array([[r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z] for r in tag_ch if "N" in r])
        tag_o = np.array([[r["O"][0].pos.x, r["O"][0].pos.y, r["O"][0].pos.z] for r in tag_ch if "O" in r])
        cat_n = np.array([[r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z] for r in cat_ch if "N" in r])
        cat_o = np.array([[r["O"][0].pos.x, r["O"][0].pos.y, r["O"][0].pos.z] for r in cat_ch if "O" in r])
        n_zip_hb = int(np.sum(np.min(np.linalg.norm(tag_n[:, None, :] - cat_o[None, :, :], axis=-1), axis=1) <= 3.5))
        n_zip_hb += int(np.sum(np.min(np.linalg.norm(tag_o[:, None, :] - cat_n[None, :, :], axis=-1), axis=1) <= 3.5))
        if n_zip_hb < 4:
            return None

        # Fold-agnostic terminal flap-packing guard: first 15 & last 15 Catcher residues >= 8 non-local CA-CA <= 8.0 A (|i-j|>=10)
        cat_ca_arr = np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in cat_res if "CA" in r], dtype=float)
        if len(cat_ca_arr) >= 40:
            d_ca = np.linalg.norm(cat_ca_arr[:, None, :] - cat_ca_arr[None, :, :], axis=-1)
            idx_grid = np.arange(len(cat_ca_arr))
            nonlocal_mask = np.abs(idx_grid[:, None] - idx_grid[None, :]) >= 10
            nl_contacts = (d_ca <= 8.0) & nonlocal_mask
            n_term_contacts = int(np.sum(nl_contacts[:15]))
            c_term_contacts = int(np.sum(nl_contacts[-15:]))
            if n_term_contacts < 8 or c_term_contacts < 8:
                return None

        if is_hp16:
            if tag_ch[8].name != "GLY":
                return None
            ca_b1 = np.array([tag_ch[0]["CA"][0].pos.x, tag_ch[0]["CA"][0].pos.y, tag_ch[0]["CA"][0].pos.z])
            ca_b16 = np.array([tag_ch[-1]["CA"][0].pos.x, tag_ch[-1]["CA"][0].pos.y, tag_ch[-1]["CA"][0].pos.z])
            if float(np.linalg.norm(ca_b16 - ca_b1)) > 8.0:
                return None
            n_idx_t = np.arange(len(tag_n))[:, None]
            o_idx_t = np.arange(len(tag_o))[None, :]
            sep_mask = np.abs(n_idx_t - o_idx_t) >= 3
            intra_hb = int(np.sum((np.linalg.norm(tag_n[:, None, :] - tag_o[None, :, :], axis=-1) <= 3.5) & sep_mask))
            if intra_hb < 4:
                return None
        else:
            ca_b1 = np.array([tag_ch[0]["CA"][0].pos.x, tag_ch[0]["CA"][0].pos.y, tag_ch[0]["CA"][0].pos.z])
            ca_b14 = np.array([tag_ch[-1]["CA"][0].pos.x, tag_ch[-1]["CA"][0].pos.y, tag_ch[-1]["CA"][0].pos.z])
            if float(np.linalg.norm(ca_b14 - ca_b1)) < 24.0:
                return None

        uid = f"{cif_p.parent.parent.parent.name}__{cif_p.stem.replace('_generated', '')}"
        out_pdb = prep_dir / f"{uid}.pdb"
        if not out_pdb.exists():
            out_st = gemmi.Structure()
            out_mdl = gemmi.Model("1")
            ca_out = gemmi.Chain("A")
            for i, r in enumerate(cat_res, 1):
                rc = r.clone()
                rc.seqid = gemmi.SeqId(i, " ")
                ca_out.add_residue(rc)
            tb_out = gemmi.Chain("B")
            for i, r in enumerate(tag_ch, 1):
                rc = r.clone()
                rc.seqid = gemmi.SeqId(i, " ")
                tb_out.add_residue(rc)
            out_mdl.add_chain(ca_out)
            out_mdl.add_chain(tb_out)
            out_st.add_model(out_mdl)
            out_st.write_pdb(str(out_pdb))

        bp = Bio.PDB.PDBParser(QUIET=True).get_structure("b", str(out_pdb))[0]
        sr = ShrakeRupley()
        sr.compute(bp, level="R")
        rasa_vals = [
            float(getattr(bp["A"][idx_k], "sasa", 0.0)) / MAX_ASA["LYS"],
            float(getattr(bp["A"][idx_e], "sasa", 0.0)) / MAX_ASA["GLU"],
            float(getattr(bp["B"][idx_d], "sasa", 0.0)) / MAX_ASA["ASP"],
        ]
        mean_rasa = sum(rasa_vals) / 3.0
        max_rasa = max(rasa_vals)
        if mean_rasa > 0.25 or max_rasa > 0.40:
            return None

        cone = score_exit_cone(out_pdb, catcher_chain="A", tag_chain="B", min_exit_angle_deg=float(min_exit_angle_deg))
        if not cone.get("exit_cone_pass", False):
            return None

        _, _, ss_class = classify_ss_from_chain(cat_ch)

        cat_ca = [[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in cat_res if "CA" in r]
        return {
            "uid": uid,
            "pdb": str(out_pdb),
            "tag_mode": "hp16" if is_hp16 else "linear14",
            "is_hp16": is_hp16,
            "idx_k": idx_k,
            "idx_e": idx_e,
            "idx_d": idx_d,
            "L_c": l_c,
            "L_T": tag_len,
            "tip_rmsd": round(tip_rmsd, 4),
            "mean_rasa": round(mean_rasa, 4),
            "ss_class": ss_class,
            "cat_ca": cat_ca,
        }
    except Exception:
        return None


def passes_toxsyn_and_hygiene(
    cseq: str,
    tseq: str,
    qc: float,
    qt: float,
    idx_k: int,
    idx_d: int,
) -> tuple[bool, float, float]:
    n = max(1, len(cseq))
    ke_pct = 100.0 * (cseq.count("K") + cseq.count("E")) / n
    arg_pct = 100.0 * cseq.count("R") / n
    if ke_pct >= 30.0 or arg_pct < 1.5:
        return False, ke_pct, arg_pct
    if "C" in cseq or "C" in tseq:
        return False, ke_pct, arg_pct
    if _RE_NGLY.search(cseq) or _RE_NGLY.search(tseq):
        return False, ke_pct, arg_pct
    if _RE_FURIN.search(cseq) or _RE_FURIN.search(tseq):
        return False, ke_pct, arg_pct
    if qc * qt >= 0.0:
        return False, ke_pct, arg_pct
    hyg_ok, _ = check_p0_seq_hygiene_v21(cseq, tseq, "Lys-Asp", ("A", idx_k), ("B", idx_d))
    if not hyg_ok:
        return False, ke_pct, arg_pct
    max_cat, max_tag = compute_fto_identities(cseq, tseq)
    cat_pct = max_cat * 100.0 if max_cat <= 1.0 else max_cat
    tag_pct = max_tag * 100.0 if max_tag <= 1.0 else max_tag
    if cat_pct >= 30.0 or tag_pct >= 35.0:
        return False, ke_pct, arg_pct
    fto_db = load_unified_fto_catchers()
    if any(max_20aa_window_identity(cseq, rseq) >= 0.70 for rseq in fto_db.values()):
        return False, ke_pct, arg_pct
    return True, ke_pct, arg_pct


def _process_wave9_rep(args_tuple: tuple[int, dict[str, Any], Path, str, str]) -> dict[str, Any] | None:
    idx, rep, work_dir, mpnn_py, mpnn_run = args_tuple
    uid = rep["uid"]
    pdb_p = Path(rep["pdb"])
    idx_k = int(rep["idx_k"])
    idx_e = int(rep["idx_e"])
    idx_d = int(rep.get("idx_d", 8))
    is_hp16 = bool(rep.get("is_hp16", False))

    rdir = work_dir / "designs" / uid
    rdir.mkdir(parents=True, exist_ok=True)
    omit_json = rdir / "omit_per_res_yw.json"
    omit_map = build_omit_per_residue_json_w9(pdb_p, idx_k, idx_e, idx_d, is_hp16, omit_json)
    bias_json = rdir / "bias_per_res.json"
    build_bias_per_residue_json_w9(pdb_p, idx_k, idx_e, idx_d, is_hp16, omit_map, bias_json)

    fixed_str = f"A{idx_k} A{idx_e} B{idx_d}" + (" B9" if is_hp16 else "")

    mpnn_env = {
        **os.environ,
        "CUDA_VISIBLE_DEVICES": "",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "TORCH_NUM_THREADS": "1",
    }

    cands_15: list[tuple[int, float, str, str, float, float]] = []
    cands_20: list[tuple[int, float, str, str, float, float]] = []
    for temp_str, n_batches, seed_base, out_name, dest in (
        ("0.15", "1", 9150, "sol_mpnn_t015", cands_15),
        ("0.20", "1", 9200, "sol_mpnn_t020", cands_20),
    ):
        mpnn_out = rdir / out_name
        if not list((mpnn_out / "seqs").glob("*.fa")):
            mpnn_out.mkdir(parents=True, exist_ok=True)
            cmd = [
                mpnn_py, mpnn_run,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT,
                "--pdb_path", str(pdb_p),
                "--out_folder", str(mpnn_out),
                "--fixed_residues", fixed_str,
                "--omit_AA", "C",
                "--omit_AA_per_residue", str(omit_json),
                "--bias_AA_per_residue", str(bias_json),
                "--temperature", temp_str,
                "--batch_size", "32",
                "--number_of_batches", n_batches,
                "--seed", str(seed_base + idx),
            ]
            subprocess.run(cmd, env=mpnn_env, check=True, capture_output=True, text=True)
        dest.extend(_parse_mpnn_seqs(mpnn_out / "seqs", uid, idx_d=idx_d, fixed_gly_pos=9 if is_hp16 else None))

    cands_15.sort(key=lambda x: (x[0], x[1]), reverse=True)
    cands_20.sort(key=lambda x: (x[0], x[1]), reverse=True)

    selected: list[tuple[float, str, str, float, float, float, float]] = []
    seen_seqs: set[tuple[str, str]] = set()
    for pool_cands, cap in ((cands_15, 6), (cands_20, 6)):
        added = 0
        for _, conf, cseq, tseq, qc, qt in pool_cands:
            if (cseq, tseq) in seen_seqs:
                continue
            ok_tox, ke_pct, arg_pct = passes_toxsyn_and_hygiene(cseq, tseq, qc, qt, idx_k, idx_d)
            if not ok_tox:
                continue
            seen_seqs.add((cseq, tseq))
            selected.append((conf, cseq, tseq, qc, qt, ke_pct, arg_pct))
            added += 1
            if added >= cap:
                break

    if not selected:
        return None

    best_hit = None
    for s_idx, (conf, cseq, tseq, qc, qt, ke_pct, arg_pct) in enumerate(selected, 1):
        suid = f"{uid}_w9_{s_idx}"
        thr_pdb = rdir / f"{suid}_threaded.pdb"
        if not thr_pdb.exists():
            st_tmp = gemmi.read_structure(str(pdb_p))
            tmp_cif = rdir / f"{suid}_base.cif"
            st_tmp.make_mmcif_document().write_file(str(tmp_cif))
            thread_pdb_from_cif(tmp_cif, thr_pdb, {"A": cseq, "B": tseq})
        ia = run_rosetta_single_relax_ia(thr_pdb, rdir, suid)
        if not ia or ia["dG_separated"] > -60.0 or ia["packstat"] < 0.55 or ia["sc_value"] < 0.70:
            continue
        post_bp = Bio.PDB.PDBParser(QUIET=True).get_structure("post", str(ia["relaxed_pdb"]))[0]
        post_sr = ShrakeRupley()
        post_sr.compute(post_bp, level="R")
        post_mean_rasa = (
            float(getattr(post_bp["A"][idx_k], "sasa", 0.0)) / MAX_ASA["LYS"]
            + float(getattr(post_bp["A"][idx_e], "sasa", 0.0)) / MAX_ASA["GLU"]
            + float(getattr(post_bp["B"][idx_d], "sasa", 0.0)) / MAX_ASA["ASP"]
        ) / 3.0
        if post_mean_rasa > 0.10:
            continue
        pk = run_propka_v21(
            Path(ia["relaxed_pdb"]),
            lys_ref=("A", idx_k),
            asx_ref=("B", idx_d),
            acid_ref=("A", idx_e),
            chem="Lys-Asp",
            tmp_dir=rdir,
            uid=suid,
        )
        cand = {
            "catcher_id": f"w9_{suid}",
            "backbone_uid": uid,
            "tag_mode": rep.get("tag_mode", "linear14"),
            "ss_class": rep["ss_class"],
            "L_c": rep["L_c"],
            "L_T": len(tseq),
            "chemistry": "Lys-Asp",
            "lys": ["A", idx_k],
            "asx": ["B", idx_d],
            "glu": ["A", idx_e],
            "idx_k": idx_k,
            "idx_e": idx_e,
            "idx_d": idx_d,
            "cseq": cseq,
            "tseq": tseq,
            "qC": qc,
            "qT": qt,
            "ke_pct": round(ke_pct, 2),
            "arg_pct": round(arg_pct, 2),
            "arg_count": cseq.count("R"),
            "mpnn_conf": round(conf, 4),
            "post_mean_rasa": round(post_mean_rasa, 4),
            **{k: v for k, v in ia.items() if k != "relaxed_pdb"},
            **pk,
        }
        cyc = float(cand.get("cycA", float("nan")))
        int_a = float(cand.get("intA", float("nan")))
        pka_rank = float(cand.get("pka_dyad_high", cand.get("pka_acid", 0.0)))
        if not math.isfinite(pka_rank):
            pka_rank = 0.0
        pre_pk_ok = (
            math.isfinite(pka_rank) and pka_rank >= 6.5
            and math.isfinite(cyc) and cyc <= 3.8
            and math.isfinite(int_a) and int_a >= 5.5
        )
        pk_ok = pre_pk_ok if rep.get("defer_dpka", True) else bool(cand.get("propka_v30_pass", cand.get("propka_v21_pass", False)))
        cand["pre_af3_propka_pass"] = bool(pre_pk_ok)
        cand_key = (
            1 if pk_ok else 0,
            1 if (ke_pct <= 26.0 and cand["arg_count"] >= 2) else 0,
            1 if (cand["packstat"] >= 0.60 and cand["sc_value"] >= 0.68) else 0,
            1 if (math.isfinite(cyc) and cyc <= 3.8) else 0,
            1 if cand["dG_separated"] <= -65.0 else 0,
            pka_rank,
            cand["packstat"] + cand["sc_value"],
            -float(cand["dG_separated"]),
        )
        if best_hit is None or cand_key > best_hit[0]:
            best_hit = (cand_key, cand)
    return best_hit[1] if best_hit is not None else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--rfd4-out-dir", type=Path, default=W9_DIR / "rfd4_out")
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--max-af3-catchers", type=int, default=24)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--include-dry", action="store_true")
    ap.add_argument("--skip-tm-filter", action=argparse.BooleanOptionalAction, default=True, help="Drop TM<0.55 de novo novelty filter (default True).")
    ap.add_argument("--defer-dpka", action=argparse.BooleanOptionalAction, default=True, help="Defer strict dpka<=3.5 to post-AF3 Stage-1A (default True).")
    ap.add_argument("--min-term-dist", type=float, default=6.0)
    ap.add_argument("--min-exit-angle-deg", type=float, default=60.0)
    args = ap.parse_args()

    out_root = args.out_root
    work_dir = out_root / "work"
    af3_dir = out_root / "assembled_jsons"
    work_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    ref_cas = []
    if not args.skip_tm_filter:
        ref_cas = [_extract_ca_coords(Path(evaluate_af3_dir_metrics(d)["best_cif"])) for d in REF_HOLO_DIRS if d.is_dir()]
        for ref_p in (SRC_HP16_CIF, SRC_LINEAR_CIF):
            if ref_p.exists():
                ref_cas.append(_extract_ca_coords(ref_p, "A"))
        if CTL_DOG_HOLO_DIR.is_dir():
            ref_cas.append(_extract_ca_coords(Path(evaluate_af3_dir_metrics(CTL_DOG_HOLO_DIR)["best_cif"])))

    prep_dir = work_dir / "prep_pdbs"
    prep_dir.mkdir(parents=True, exist_ok=True)
    cifs = sorted(args.rfd4_out_dir.glob("*/inference_samples/*/*_generated.cif"))
    if not args.include_dry:
        cifs = [c for c in cifs if not c.parent.parent.parent.name.startswith("dry_")]
    geom_hits: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(evaluate_wave9_backbone, (p, prep_dir, args.min_term_dist, args.min_exit_angle_deg)) for p in cifs]
        for fut in as_completed(futs):
            res = fut.result()
            if res is not None:
                geom_hits.append(res)
    geom_hits.sort(key=lambda x: (x["tip_rmsd"], x["mean_rasa"]))

    clusters: list[dict[str, Any]] = []
    for h in geom_hits:
        ca_h = np.array(h["cat_ca"], dtype=float)
        if all(approx_tm_score(ca_h, np.array(c["cat_ca"], dtype=float)) < 0.65 for c in clusters):
            clusters.append(h)

    if args.skip_tm_filter:
        novel_reps = clusters
    else:
        novel_reps = [
            c for c in clusters
            if all(approx_tm_score(np.array(c["cat_ca"], dtype=float), ref_ca) < 0.55 for ref_ca in ref_cas)
        ]
    for r in novel_reps:
        r["defer_dpka"] = bool(args.defer_dpka)
    print(f"[Wave9] {len(cifs)} cifs -> {len(clusters)} clusters -> {len(novel_reps)} reps (skip_tm_filter={args.skip_tm_filter})", flush=True)

    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    all_survivors: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(novel_reps)))) as pool:
        futs = [
            pool.submit(_process_wave9_rep, (idx, rep, work_dir, mpnn_py, mpnn_run))
            for idx, rep in enumerate(novel_reps, 1)
        ]
        for fut in as_completed(futs):
            res = fut.result()
            if res is not None:
                all_survivors.append(res)
                print(
                    f"  [PASS pre-AF3] {res['catcher_id']} ({res['tag_mode']}/{res['ss_class']}): "
                    f"KE={res['ke_pct']:.1f}%, R={res['arg_pct']:.1f}%, "
                    f"dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, sc={res['sc_value']:.3f}, "
                    f"pkA={res['pka_acid']:.2f}, cycA={res['cycA']:.2f}, pk_ok={res['propka_v21_pass']}",
                    flush=True,
                )

    def _rank_key(x: dict[str, Any]) -> tuple[Any, ...]:
        pk_ok = bool(x.get("pre_af3_propka_pass", False)) if args.defer_dpka else bool(x.get("propka_v30_pass", x.get("propka_v21_pass", False)))
        pka_rank = float(x.get("pka_dyad_high", x.get("pka_acid", 0.0)))
        if not math.isfinite(pka_rank):
            pka_rank = 0.0
        return (
            0 if pk_ok else 1,
            0 if (x.get("ke_pct", 99.0) <= 26.0 and x.get("arg_count", 0) >= 2) else 1,
            0 if (x["packstat"] >= 0.60 and x["sc_value"] >= 0.68) else 1,
            0 if (math.isfinite(float(x.get("cycA", float("nan")))) and float(x["cycA"]) <= 3.8) else 1,
            0 if x["dG_separated"] <= -65.0 else 1,
            -pka_rank,
            -(x["packstat"] + x["sc_value"]),
            float(x["dG_separated"]),
        )

    hp16_by_ss: dict[str, list[dict[str, Any]]] = {}
    lin_by_ss: dict[str, list[dict[str, Any]]] = {}
    for s in sorted(all_survivors, key=_rank_key):
        dest_map = hp16_by_ss if s.get("tag_mode") == "hp16" else lin_by_ss
        dest_map.setdefault(s["ss_class"], []).append(s)

    def _pick_rr(by_ss: dict[str, list[dict[str, Any]]], quota: int, chosen: list[dict[str, Any]]) -> None:
        ss_order = ("all_beta", "all_alpha", "alpha_beta", *[k for k in sorted(by_ss) if k not in {"all_beta", "all_alpha", "alpha_beta"}])
        while any(by_ss.values()) and len(chosen) < quota:
            for k in ss_order:
                if k in by_ss and by_ss[k] and len(chosen) < quota:
                    chosen.append(by_ss[k].pop(0))

    hp16_cap = min(8, max(6, args.max_af3_catchers // 3))
    survivors: list[dict[str, Any]] = []
    _pick_rr(hp16_by_ss, hp16_cap, survivors)
    _pick_rr(lin_by_ss, args.max_af3_catchers, survivors)
    if len(survivors) < args.max_af3_catchers:
        _pick_rr(hp16_by_ss, args.max_af3_catchers, survivors)

    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for idx, s in enumerate(survivors, 1):
        cid = s["catcher_id"]
        cseq, tseq = s["cseq"], s["tseq"]
        scr = make_same_comp_scramble(tseq, int(s.get("idx_d", 8)), seed=900 + idx)
        for em, chs in (
            ("holo", [("A", cseq), ("B", tseq)]),
            ("apo1x", [("A", cseq)]),
            ("apo2x", [("A", cseq), ("B", cseq)]),
            ("sel_tag_scr_v2", [("A", cseq), ("B", scr)]),
        ):
            jid = f"{cid}__{em}"
            jp = af3_dir / f"{jid}.json"
            _write_af3_json(jp, jid, chs, seeds)
            written_jsons.append(jp)
            af3_jobs.append({**s, "job_id": jid, "eval_mode": em, "json_path": str(jp)})

    if written_jsons:
        val_code = (
            "from pathlib import Path; import sys; "
            "from alphafold3.common import folding_input; "
            "[folding_input.Input.from_json(Path(p).read_text()) for p in sys.argv[1:]]; "
            "print(f'[Validate] {len(sys.argv)-1}/{len(sys.argv)-1} Input.from_json PASSED')"
        )
        val_env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
        subprocess.run([AF3_PYTHON, "-c", val_code, *[str(p) for p in written_jsons]], env=val_env, check=True)

    man_p = out_root / "wave9_af3_manifest.json"
    man_p.write_text(json.dumps(af3_jobs, indent=2) + "\n")
    print(f"[Wave9] DONE: {len(survivors)} diverse Catchers ({len(af3_jobs)} AF3 JSONs) -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
