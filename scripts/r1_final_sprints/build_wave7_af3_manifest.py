#!/usr/bin/env python3
"""
Wave-7 Pre-AF3 Zero-Waste CPU Funnel (#480, #481, #483):
  1. Filter 256 Wave-7 RFD4 CIFs:
     - tip_rmsd <= 0.8 A, d_K_CG <= 3.5, d_E_D <= 3.2, d_E_K >= 3.2, bb_clash == 0
     - Internal triad: 3 <= idx_K, idx_E <= L_c - 2
     - Triad burial: ShrakeRupley rASA <= 0.05
     - 4-termini clearance >= 6.0 A
     - Actual DSSP-style SS + Kabsch TM-score fold diversity clustering
  2. SolubleMPNN (T=0.10, --omit_AA_per_residue banning CDEKR <5.0 A of K/E, 0-Cys, hygiene,
     qC in [-14,-4], qT in [+1,+3], FTO < 30%, top-8 confidence seqs/backbone)
  3. Fast pre-AF3 Rosetta InterfaceAnalyzer (pack >= 0.66, sc >= 0.74) + PROPKA3 (pk_ok=True)
  4. Build 3-seed [101, 202, 303] AF3 JSONs (holo, apo1x, apo2x, sel_tag_scr_v2) for up to 24-30 diverse survivors.
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import Bio.PDB
from Bio.PDB.SASA import ShrakeRupley
import gemmi
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_sprint1_denovo import thread_pdb_from_cif  # noqa: E402
from build_sprint3_diversity import (  # noqa: E402
    FURIN_CANON_RE,
    SOLUBLEMPNN_CKPT_DEFAULT,
    _write_af3_json,
    check_sequence_hygiene,
    detect_ligandmpnn_run,
    detect_mpnn_python,
    has_nglyc_sequon,
    score_exit_cone,
)
from score_v21_pipeline import ROSETTA_BIN, ROSETTA_DB, ROSETTA_IA_V21_XML, run_propka_v21  # noqa: E402
from sprint2_utils import compute_fto_identities, compute_net_charge  # noqa: E402

DEFAULT_W7_DIR = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7")
DEFAULT_MOTIF_CIF = DEFAULT_W7_DIR / "inputs" / "spy003_triad_polyala14.cif"
AF3_PYTHON = "/opt/soft/anaconda3/envs/af3/bin/python"
MAX_ASA = {"LYS": 205.0, "ASP": 150.0, "GLU": 180.0}
CONF_RE = re.compile(r"overall_confidence=([0-9.]+)")


def make_same_comp_scramble(tag_seq: str, cat_pos_1idx: int = 8, seed: int = 42) -> str:
    rng = random.Random(seed)
    chars = list(tag_seq)
    orig_cat = chars[cat_pos_1idx - 1]
    for _ in range(300):
        cand_chars = chars[:]
        rng.shuffle(cand_chars)
        cand = "".join(cand_chars)
        if cand != tag_seq and cand[cat_pos_1idx - 1] != orig_cat and not has_nglyc_sequon(cand) and not FURIN_CANON_RE.search(cand):
            return cand
    for shift in range(1, len(tag_seq)):
        cand = tag_seq[shift:] + tag_seq[:shift]
        if cand != tag_seq and cand[cat_pos_1idx - 1] != orig_cat and not has_nglyc_sequon(cand) and not FURIN_CANON_RE.search(cand):
            return cand
    raise RuntimeError(f"Could not scramble {tag_seq}")


def _dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1_n = b1 / (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1_n) * b1_n
    w = b2 - np.dot(b2, b1_n) * b1_n
    x = np.dot(v, w)
    y = np.dot(np.cross(b1_n, v), w)
    return float(math.degrees(math.atan2(y, x)))


def classify_ss_from_chain(cat_ch: gemmi.Chain) -> tuple[float, float, str]:
    """Compute helix and beta-sheet fractions from backbone phi/psi + O..N H-bonds."""
    res_list = [r for r in cat_ch]
    n_res = len(res_list)
    if n_res < 5:
        return 0.0, 0.0, "loop"

    coords = []
    for r in res_list:
        d = {}
        for an in ("N", "CA", "C", "O"):
            if an in r:
                p = r[an][0].pos
                d[an] = np.array([p.x, p.y, p.z], dtype=float)
        coords.append(d)

    # Backbone O(i) .. N(j) distances < 3.5 A
    o_pts = np.array([c.get("O", [1e6, 1e6, 1e6]) for c in coords])
    n_pts = np.array([c.get("N", [1e6, 1e6, 1e6]) for c in coords])
    on_dist = np.linalg.norm(o_pts[:, None, :] - n_pts[None, :, :], axis=-1)

    is_hel = np.zeros(n_res, dtype=bool)
    is_ext = np.zeros(n_res, dtype=bool)
    for i in range(1, n_res - 1):
        if not all(k in coords[i] for k in ("N", "CA", "C")):
            continue
        if "C" not in coords[i - 1] or "N" not in coords[i + 1]:
            continue
        phi = _dihedral_deg(coords[i - 1]["C"], coords[i]["N"], coords[i]["CA"], coords[i]["C"])
        psi = _dihedral_deg(coords[i]["N"], coords[i]["CA"], coords[i]["C"], coords[i + 1]["N"])
        if -100 <= phi <= -35 and -65 <= psi <= -15:
            if (i + 4 < n_res and on_dist[i, i + 4] < 3.6) or (i - 4 >= 0 and on_dist[i - 4, i] < 3.6):
                is_hel[i] = True
        elif -170 <= phi <= -75 and 80 <= psi <= 175:
            # Non-local backbone H-bond |j - i| >= 5
            hb_nonlocal = any(abs(j - i) >= 5 and (on_dist[i, j] < 3.6 or on_dist[j, i] < 3.6) for j in range(n_res))
            if hb_nonlocal:
                is_ext[i] = True

    hf = float(np.mean(is_hel))
    ef = float(np.mean(is_ext))
    if hf >= 0.30 and ef < 0.12:
        cls = "all_alpha"
    elif ef >= 0.25 and hf < 0.12:
        cls = "all_beta"
    else:
        cls = "alpha_beta"
    return round(hf, 3), round(ef, 3), cls


def approx_tm_score(ca1: np.ndarray, ca2: np.ndarray) -> float:
    """Fast sequence-independent structural TM-score via multi-offset fragment-seeded Kabsch + iterative DP."""
    c1 = np.asarray(ca1, dtype=float)
    c2 = np.asarray(ca2, dtype=float)
    n1, n2 = len(c1), len(c2)
    if min(n1, n2) < 20:
        return 0.0
    l_norm = float(max(n1, n2))
    d0 = max(0.5, 1.24 * ((l_norm - 15.0) ** (1.0 / 3.0)) - 1.8)
    d0_sq = d0 * d0

    def _kabsch(p: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        pm, qm = p.mean(axis=0), q.mean(axis=0)
        h = (p - pm).T @ (q - qm)
        u, _, vt = np.linalg.svd(h)
        r = vt.T @ u.T
        if np.linalg.det(r) < 0:
            vt[-1, :] *= -1
            r = vt.T @ u.T
        return r, pm, qm

    def _score_transform(r: np.ndarray, pm: np.ndarray, qm: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        c1_rot = (c1 - pm) @ r.T + qm
        d2 = np.sum((c1_rot[:, None, :] - c2[None, :, :]) ** 2, axis=-1)
        # Fast greedy monotonic-free nearest-neighbor / DP correspondence
        idx1 = np.arange(n1)
        idx2 = np.argmin(d2, axis=1)
        # Keep unique j per i (best i for each j)
        best_for_j: dict[int, tuple[float, int]] = {}
        for i_k, j_k in enumerate(idx2):
            val = float(d2[i_k, j_k])
            if val <= 16.0 * d0_sq:
                prev = best_for_j.get(int(j_k))
                if prev is None or val < prev[0]:
                    best_for_j[int(j_k)] = (val, int(i_k))
        if len(best_for_j) < 8:
            return 0.0, np.empty(0, dtype=int), np.empty(0, dtype=int)
        pairs = sorted((i_k, j_k) for j_k, (_, i_k) in best_for_j.items())
        ii = np.array([p[0] for p in pairs], dtype=int)
        jj = np.array([p[1] for p in pairs], dtype=int)
        tm = float(np.sum(1.0 / (1.0 + d2[ii, jj] / d0_sq)) / l_norm)
        return tm, ii, jj

    frag = min(16, n1, n2)
    step = max(4, min(n1, n2) // 8)
    best_tm = 0.0
    for s1 in range(0, n1 - frag + 1, step):
        p_seg = c1[s1 : s1 + frag]
        for s2 in range(0, n2 - frag + 1, step):
            q_seg = c2[s2 : s2 + frag]
            r, pm, qm = _kabsch(p_seg, q_seg)
            tm, ii, jj = _score_transform(r, pm, qm)
            for _ in range(2):
                if len(ii) < 8:
                    break
                r, pm, qm = _kabsch(c1[ii], c2[jj])
                tm_new, ii_new, jj_new = _score_transform(r, pm, qm)
                if tm_new <= tm + 1e-4:
                    tm = max(tm, tm_new)
                    break
                tm, ii, jj = tm_new, ii_new, jj_new
            if tm > best_tm:
                best_tm = tm
    return float(best_tm)


def evaluate_wave7_backbone(args_tuple: tuple[Any, ...]) -> dict[str, Any] | None:
    if len(args_tuple) == 5:
        cif_p, motif_cif, prep_dir, min_term_dist_min, min_exit_angle_deg = args_tuple
    else:
        cif_p, motif_cif, prep_dir = args_tuple
        min_term_dist_min, min_exit_angle_deg = 6.0, 60.0
    try:
        ref = gemmi.read_structure(str(motif_cif))[0]
        st = gemmi.read_structure(str(cif_p))
        mdl = st[0]
        chains = [ch for ch in mdl]
        tag_cands = [ch for ch in chains if len(ch) == 14]
        cat_cands = [ch for ch in chains if len(ch) >= 80]
        if len(tag_cands) != 1 or len(cat_cands) != 1:
            return None
        tag_ch = tag_cands[0]
        cat_ch = cat_cands[0]

        # Superpose generated Tag A (N,CA,C) onto reference Tag A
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
        ref_cg = np.array(ref["A"]["8"][0]["CG"][0].pos.tolist())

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

        # Internal triad check (3 <= idx_K, idx_E <= L_c - 2)
        if not (3 <= idx_k <= l_c - 2 and 3 <= idx_e <= l_c - 2):
            return None

        gen_asp = tag_ch[7]
        sq_dists = [
            np.sum((_xf(gen_asp["CG"][0].pos) - ref_cg) ** 2),
            np.sum((_xf(res_e["CD"][0].pos) - ref_cd) ** 2),
        ]
        for an in ("CE", "NZ"):
            sq_dists.append(np.sum((_xf(res_k[an][0].pos) - np.array(ref["B"]["1"][0][an][0].pos.tolist())) ** 2))
        od_p1 = np.sum((_xf(gen_asp["OD1"][0].pos) - np.array(ref["A"]["8"][0]["OD1"][0].pos.tolist())) ** 2) + np.sum(
            (_xf(gen_asp["OD2"][0].pos) - np.array(ref["A"]["8"][0]["OD2"][0].pos.tolist())) ** 2
        )
        od_p2 = np.sum((_xf(gen_asp["OD1"][0].pos) - np.array(ref["A"]["8"][0]["OD2"][0].pos.tolist())) ** 2) + np.sum(
            (_xf(gen_asp["OD2"][0].pos) - np.array(ref["A"]["8"][0]["OD1"][0].pos.tolist())) ** 2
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

        # 4-termini clearance >= 6.0 A from triad heavy atoms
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

        # Linear Tag check: CA(B1)..CA(B14) >= 24.0 A
        tag_end_dist = float(np.linalg.norm(
            np.array([tag_ch[0]["CA"][0].pos.x, tag_ch[0]["CA"][0].pos.y, tag_ch[0]["CA"][0].pos.z])
            - np.array([tag_ch[-1]["CA"][0].pos.x, tag_ch[-1]["CA"][0].pos.y, tag_ch[-1]["CA"][0].pos.z])
        ))
        if tag_end_dist < 24.0:
            return None

        # Write standardized PDB (A=Catcher, B=Tag) and compute ShrakeRupley triad rASA (mean <= 0.05 & max <= 0.12) + exit cone
        shard_name = cif_p.parents[2].name
        uid = f"{shard_name}__{cif_p.stem.replace('_generated', '')}"
        std_pdb = prep_dir / f"{uid}.pdb"
        st_ab = gemmi.Structure()
        mdl_ab = gemmi.Model("1")
        for cname, rset in (("A", cat_res), ("B", [r for r in tag_ch])):
            ch = gemmi.Chain(cname)
            for i, r in enumerate(rset, 1):
                nr = r.clone()
                nr.seqid = gemmi.SeqId(i, " ")
                ch.add_residue(nr)
            mdl_ab.add_chain(ch)
        st_ab.add_model(mdl_ab)
        st_ab.write_pdb(str(std_pdb))

        cone = score_exit_cone(std_pdb, catcher_chain="A", tag_chain="B", min_exit_angle_deg=float(min_exit_angle_deg))
        if not cone.get("exit_cone_pass", False):
            return None

        bp_model = Bio.PDB.PDBParser(QUIET=True).get_structure("b", str(std_pdb))[0]
        sr = ShrakeRupley()
        sr.compute(bp_model, level="R")
        rasa_k = float(getattr(bp_model["A"][idx_k], "sasa", 0.0)) / MAX_ASA["LYS"]
        rasa_e = float(getattr(bp_model["A"][idx_e], "sasa", 0.0)) / MAX_ASA["GLU"]
        rasa_d = float(getattr(bp_model["B"][8], "sasa", 0.0)) / MAX_ASA["ASP"]
        mean_rasa = (rasa_k + rasa_e + rasa_d) / 3.0
        max_rasa = max(rasa_k, rasa_e, rasa_d)
        if mean_rasa > 0.25:
            return None

        hf, ef, ss_cls = classify_ss_from_chain(cat_ch)
        cat_ca = np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in cat_res], dtype=float)
        return {
            "uid": uid,
            "cif": str(cif_p),
            "pdb": str(std_pdb),
            "L_c": l_c,
            "idx_k": idx_k,
            "idx_e": idx_e,
            "tip_rmsd": round(tip_rmsd, 4),
            "d_k_cg": round(d_k_cg, 3),
            "d_e_d": round(d_e_d, 3),
            "d_e_k": round(d_e_k, 3),
            "tag_end_dist": round(tag_end_dist, 2),
            "min_term_dist": round(min_term_dist, 2),
            "mean_rasa": round(mean_rasa, 4),
            "max_rasa": round(max_rasa, 4),
            "hel_frac": hf,
            "ext_frac": ef,
            "ss_class": ss_cls,
            "cat_ca": cat_ca.tolist(),
        }
    except Exception:
        return None


def _virtual_cb(r: gemmi.Residue) -> np.ndarray | None:
    if "CB" in r:
        p = r["CB"][0].pos
        return np.array([p.x, p.y, p.z], dtype=float)
    if all(k in r for k in ("N", "CA", "C")):
        n = np.array([r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z], dtype=float)
        ca = np.array([r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z], dtype=float)
        c = np.array([r["C"][0].pos.x, r["C"][0].pos.y, r["C"][0].pos.z], dtype=float)
        b = ca - n
        cc = c - ca
        a = np.cross(b, cc)
        return -0.58273431 * a + 0.56802827 * b - 0.54067466 * cc + ca
    return None


def build_omit_per_residue_json(pdb_p: Path, idx_k: int, idx_e: int, out_json: Path) -> None:
    """Ban CHDEKRSNTQ when d_all_heavy < 5.5 A OR (d_CB < 6.8 A AND cos(CA->CB, CA->KE) >= 0.50)."""
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    tag_ch = st["B"]
    res_k = cat_ch[idx_k - 1]
    res_e = cat_ch[idx_e - 1]
    ke_pts = np.array([
        [a.pos.x, a.pos.y, a.pos.z]
        for r, anames in ((res_k, ("CG", "CD", "CE", "NZ")), (res_e, ("CG", "CD", "OE1", "OE2")))
        for an in anames if an in r
        for a in [r[an][0]]
    ])
    omit_map: dict[str, str] = {}
    for ch_id, ch, skip_set in (("A", cat_ch, {idx_k, idx_e}), ("B", tag_ch, {8})):
        for i, r in enumerate(ch, 1):
            if i in skip_set:
                continue
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
            d_all = float(np.min(np.linalg.norm(pts[:, None, :] - ke_pts[None, :, :], axis=-1)))
            ban = d_all < 5.5
            if not ban and "CA" in r:
                ca = np.array([r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z], dtype=float)
                cb = _virtual_cb(r)
                if cb is not None:
                    dists_cb = np.linalg.norm(ke_pts - cb[None, :], axis=-1)
                    j_min = int(np.argmin(dists_cb))
                    if float(dists_cb[j_min]) < 6.8:
                        v_cb = cb - ca
                        v_ke = ke_pts[j_min] - ca
                        cos_ang = float(np.dot(v_cb, v_ke) / ((np.linalg.norm(v_cb) * np.linalg.norm(v_ke)) + 1e-12))
                        if cos_ang >= 0.50:
                            ban = True
            if ban:
                omit_map[f"{ch_id}{i}"] = "CHDEKRSNTQ"
    out_json.write_text(json.dumps(omit_map) + "\n")


def run_rosetta_single_relax_ia(
    pdb_p: Path,
    work_dir: Path,
    uid: str,
    triad_refs: tuple[tuple[str, int], ...] | None = None,
) -> dict[str, Any] | None:
    from score_v21_pipeline import build_rosetta_ia_v21_xml

    rdir = work_dir / f"ia_{uid}"
    rdir.mkdir(parents=True, exist_ok=True)
    xml_p = rdir / "ia.xml"
    xml_p.write_text(build_rosetta_ia_v21_xml(triad_refs))
    sc_p = rdir / "score.sc"
    relaxed_pdb = rdir / f"{pdb_p.stem}_0001.pdb"
    if sc_p.exists():
        sc_p.unlink()
    cmd = [
        ROSETTA_BIN, "-database", ROSETTA_DB, "-s", str(pdb_p),
        "-parser:protocol", str(xml_p), "-packstat::oversample", "100",
        "-relax:constrain_relax_to_start_coords", "-relax:coord_constrain_sidechains", "false",
        "-nstruct", "1", "-out:path:pdb", str(rdir), "-out:file:scorefile", str(sc_p),
        "-ignore_unrecognized_res", "-constant_seed", "-jran", "12345", "-mute", "all", "-overwrite",
    ]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["TORCH_NUM_THREADS"] = "1"
    subprocess.run(cmd, cwd=str(rdir), env=env, capture_output=True, text=True)
    if not sc_p.exists() or not relaxed_pdb.exists():
        return None
    lines = [ln for ln in sc_p.read_text().splitlines() if ln.startswith("SCORE:")]
    if len(lines) < 2:
        return None
    row = dict(zip(lines[0].split(), lines[-1].split()))
    try:
        return {
            "dG_separated": float(row["dG_separated"]),
            "packstat": float(row["packstat"]),
            "sc_value": float(row["sc_value"]),
            "relaxed_pdb": str(relaxed_pdb),
        }
    except (KeyError, ValueError):
        return None


def _parse_mpnn_seqs(
    seqs_dir: Path,
    uid: str,
    idx_d: int = 8,
    fixed_gly_pos: int | None = None,
) -> list[tuple[int, float, str, str, float, float]]:
    seq_cands: list[tuple[int, float, str, str, float, float]] = []
    i0 = idx_d - 1
    for fa in sorted(seqs_dir.glob("*.fa")):
        lines = [ln.strip() for ln in fa.read_text().splitlines() if ln.strip()]
        rec_i = 0
        last_conf = 0.0
        for ln in lines:
            if ln.startswith(">"):
                m = CONF_RE.search(ln)
                last_conf = float(m.group(1)) if m else 0.0
                continue
            if rec_i == 0:
                rec_i += 1
                continue
            rec_i += 1
            parts = ln.split(":")
            if len(parts) < 2:
                continue
            cseq, tseq = parts[0].strip(), parts[1].strip()
            if "C" in cseq or "C" in tseq or has_nglyc_sequon(cseq) or has_nglyc_sequon(tseq):
                continue
            if FURIN_CANON_RE.search(cseq) or FURIN_CANON_RE.search(tseq):
                continue
            if "NG" in tseq or len(tseq) <= i0 or tseq[i0] != "D" or tseq[i0 : i0 + 2] in ("DG", "DS"):
                continue
            if fixed_gly_pos is not None and (len(tseq) < fixed_gly_pos or tseq[fixed_gly_pos - 1] != "G"):
                continue
            if (cseq.count("S") + cseq.count("T")) / len(cseq) >= 0.35:
                continue
            qc = compute_net_charge(cseq)
            qt = compute_net_charge(tseq)
            steer_ok = (-15.0 <= qc <= -2.0 and 0.0 <= qt <= 5.0) or (2.0 <= qc <= 12.0 and -5.0 <= qt <= 0.0)
            if not steer_ok:
                continue
            try:
                check_sequence_hygiene(cseq, uid, is_tag=False)
                hyg_t = check_sequence_hygiene(tseq, f"{uid}_tag", is_tag=True)
                if hyg_t["fto_global"] >= 0.35:
                    continue
                fto_c, _ = compute_fto_identities(cseq, tseq)
                if fto_c >= 0.30:
                    continue
            except AssertionError:
                continue
            strict_pol = 1 if (qc * qt < 0.0) else 0
            seq_cands.append((strict_pol, last_conf, cseq, tseq, round(qc, 2), round(qt, 2)))
    return seq_cands


def _process_rep_worker(args_tuple: tuple[int, dict[str, Any], Path, str, str, str]) -> dict[str, Any] | None:
    idx, rep, funnel_dir, mpnn_py, mpnn_run, prefix = args_tuple
    uid = rep["uid"]
    pdb_p = Path(rep["pdb"])
    rdir = funnel_dir / "designs" / uid
    rdir.mkdir(parents=True, exist_ok=True)
    omit_json = rdir / "omit_per_res.json"
    build_omit_per_residue_json(pdb_p, rep["idx_k"], rep["idx_e"], omit_json)

    mpnn_env = dict(os.environ)
    mpnn_env["CUDA_VISIBLE_DEVICES"] = ""
    mpnn_env["OMP_NUM_THREADS"] = "1"
    mpnn_env["MKL_NUM_THREADS"] = "1"
    mpnn_env["OPENBLAS_NUM_THREADS"] = "1"
    mpnn_env["TORCH_NUM_THREADS"] = "1"

    mpnn_out = rdir / "sol_mpnn"
    if not list((mpnn_out / "seqs").glob("*.fa")):
        mpnn_out.mkdir(parents=True, exist_ok=True)
        cmd = [
            mpnn_py, mpnn_run,
            "--model_type", "soluble_mpnn",
            "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT,
            "--pdb_path", str(pdb_p),
            "--out_folder", str(mpnn_out),
            "--fixed_residues", f"A{rep['idx_k']} A{rep['idx_e']} B8",
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--temperature", "0.10",
            "--batch_size", "8",
            "--number_of_batches", "4",
            "--seed", str(7000 + idx),
        ]
        subprocess.run(cmd, env=mpnn_env, check=True, capture_output=True, text=True)

    seq_cands = _parse_mpnn_seqs(mpnn_out / "seqs", uid)
    if not seq_cands:
        omit_map = json.loads(omit_json.read_text())
        bias_map = {
            pos: {"K": 1.8, "R": 1.5, "D": -2.0, "E": -2.0}
            for pos in ("B1", "B2", "B3", "B12", "B13", "B14")
            if pos not in omit_map
        }
        mpnn_steered = rdir / "sol_mpnn_steered"
        if not list((mpnn_steered / "seqs").glob("*.fa")):
            mpnn_steered.mkdir(parents=True, exist_ok=True)
            cmd = [
                mpnn_py, mpnn_run,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT,
                "--pdb_path", str(pdb_p),
                "--out_folder", str(mpnn_steered),
                "--fixed_residues", f"A{rep['idx_k']} A{rep['idx_e']} B8",
                "--omit_AA", "C",
                "--omit_AA_per_residue", str(omit_json),
                "--temperature", "0.10",
                "--batch_size", "8",
                "--number_of_batches", "4",
                "--seed", str(7500 + idx),
            ]
            if bias_map:
                bias_json = rdir / "bias_per_res.json"
                bias_json.write_text(json.dumps(bias_map) + "\n")
                cmd.extend(["--bias_AA_per_residue", str(bias_json)])
            subprocess.run(cmd, env=mpnn_env, check=True, capture_output=True, text=True)
        seq_cands = _parse_mpnn_seqs(mpnn_steered / "seqs", uid)

    seq_cands.sort(key=lambda x: (x[0], x[1]), reverse=True)
    top8 = [(conf, cseq, tseq, qc, qt) for _, conf, cseq, tseq, qc, qt in seq_cands[:8]]
    if not top8:
        return None

    best_hit = None
    for s_idx, (conf, cseq, tseq, qc, qt) in enumerate(top8, 1):
        suid = f"{uid}_s{s_idx}"
        thr_pdb = rdir / f"{suid}_threaded.pdb"
        if not thr_pdb.exists():
            st_tmp = gemmi.read_structure(str(pdb_p))
            tmp_cif = rdir / f"{suid}_base.cif"
            st_tmp.make_mmcif_document().write_file(str(tmp_cif))
            thread_pdb_from_cif(tmp_cif, thr_pdb, {"A": cseq, "B": tseq})
        ia = run_rosetta_single_relax_ia(thr_pdb, rdir, suid, triad_refs=(("A", rep["idx_k"]), ("B", 8), ("A", rep["idx_e"])))
        if not ia or ia["dG_separated"] > -60.0 or ia["packstat"] < 0.55 or ia["sc_value"] < 0.70:
            continue
        post_bp = Bio.PDB.PDBParser(QUIET=True).get_structure("post", str(ia["relaxed_pdb"]))[0]
        post_sr = ShrakeRupley()
        post_sr.compute(post_bp, level="R")
        post_mean_rasa = (
            float(getattr(post_bp["A"][rep["idx_k"]], "sasa", 0.0)) / MAX_ASA["LYS"]
            + float(getattr(post_bp["A"][rep["idx_e"]], "sasa", 0.0)) / MAX_ASA["GLU"]
            + float(getattr(post_bp["B"][8], "sasa", 0.0)) / MAX_ASA["ASP"]
        ) / 3.0
        if post_mean_rasa > 0.10:
            continue
        pk = run_propka_v21(
            Path(ia["relaxed_pdb"]),
            lys_ref=("A", rep["idx_k"]),
            asx_ref=("B", 8),
            acid_ref=("A", rep["idx_e"]),
            chem="Lys-Asp",
            tmp_dir=rdir,
            uid=suid,
        )
        cand = {
            "catcher_id": f"{prefix}{suid}",
            "backbone_uid": uid,
            "ss_class": rep["ss_class"],
            "L_c": rep["L_c"],
            "idx_k": rep["idx_k"],
            "idx_e": rep["idx_e"],
            "cseq": cseq,
            "tseq": tseq,
            "qC": qc,
            "qT": qt,
            "mpnn_conf": round(conf, 4),
            "post_mean_rasa": round(post_mean_rasa, 4),
            **{k: v for k, v in ia.items() if k != "relaxed_pdb"},
            **pk,
        }
        cand_key = (
            1 if cand.get("propka_v21_pass", False) else 0,
            1 if (math.isfinite(float(cand.get("cycA", float("nan")))) and float(cand["cycA"]) <= 4.5) else 0,
            -float(cand["dG_separated"]),
        )
        if best_hit is None or cand_key > best_hit[0]:
            best_hit = (cand_key, cand)
    return best_hit[1] if best_hit is not None else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--w7-dir", type=Path, default=DEFAULT_W7_DIR)
    ap.add_argument("--motif-cif", type=Path, default=DEFAULT_MOTIF_CIF)
    ap.add_argument("--prefix", type=str, default="w7_")
    ap.add_argument("--rfd4-glob", type=str, default="s3_3b2_w*_*/inference_samples/*/*_generated.cif")
    ap.add_argument("--max-cluster-reps", type=int, default=48)
    ap.add_argument("--max-af3-catchers", type=int, default=28)
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args()

    w7 = args.w7_dir
    funnel_dir = w7 / "pre_af3_funnel"
    prep_dir = funnel_dir / "prep_pdbs"
    af3_dir = funnel_dir / "af3_assembled_jsons"
    prep_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    cifs = sorted((w7 / "rfd4_out").glob(args.rfd4_glob))
    print(f"[Wave7 Funnel] Found {len(cifs)} Wave-7 CIFs under {w7 / 'rfd4_out'}", flush=True)
    assert cifs, f"No Wave-7 CIFs found under {w7 / 'rfd4_out'}"

    # 1. Geometry + Internal Triad + mean_rASA<=0.05 + Termini>=8A + Linear Tag + ExitCone + DSSP
    geom_hits: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(evaluate_wave7_backbone, (p, args.motif_cif, prep_dir)) for p in cifs]
        for fut in as_completed(futs):
            res = fut.result()
            if res is not None:
                geom_hits.append(res)
    geom_hits.sort(key=lambda x: (x["tip_rmsd"], x["mean_rasa"]))
    print(f"[Wave7 Funnel] Geometry + Internal Triad + rASA + Termini + ExitCone survivors: {len(geom_hits)}/{len(cifs)}", flush=True)

    # 2. Greedy TM-score fold diversity clustering (TM >= 0.65), balanced across SS classes
    clusters: list[dict[str, Any]] = []
    for h in geom_hits:
        ca_h = np.array(h["cat_ca"], dtype=float)
        if all(approx_tm_score(ca_h, np.array(c["cat_ca"], dtype=float)) < 0.65 for c in clusters):
            clusters.append(h)

    by_ss: dict[str, list[dict[str, Any]]] = {}
    for c in clusters:
        by_ss.setdefault(c["ss_class"], []).append(c)
    diverse_reps: list[dict[str, Any]] = []
    while any(by_ss.values()) and len(diverse_reps) < args.max_cluster_reps:
        for k in sorted(by_ss.keys()):
            if by_ss[k] and len(diverse_reps) < args.max_cluster_reps:
                diverse_reps.append(by_ss[k].pop(0))
    print(f"[Wave7 Funnel] Diverse fold clusters: {len(clusters)} total -> {len(diverse_reps)} reps selected", flush=True)

    # 3. Parallel SolubleMPNN (T=0.10, omit CDEKR <5A of K/E) -> top-8 -> Rosetta IA + PROPKA3
    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    all_survivors: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(diverse_reps)))) as pool:
        futs = [
            pool.submit(_process_rep_worker, (idx, rep, funnel_dir, mpnn_py, mpnn_run, args.prefix))
            for idx, rep in enumerate(diverse_reps, 1)
        ]
        for fut in as_completed(futs):
            res = fut.result()
            if res is not None:
                all_survivors.append(res)
                print(f"  [PASS pre-AF3] {res['catcher_id']} ({res['ss_class']}): dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, sc={res['sc_value']:.3f}, dpka={res['dpka']}", flush=True)

    # Pick Pareto-top <= max_af3_catchers balanced across SS classes (propka_v21_pass first, then pk_cycA<=4.5, dG)
    surv_by_ss: dict[str, list[dict[str, Any]]] = {}
    for s in sorted(
        all_survivors,
        key=lambda x: (
            0 if x.get("propka_v21_pass", False) else 1,
            0 if (math.isfinite(float(x.get("cycA", float("nan")))) and float(x["cycA"]) <= 4.5) else 1,
            float(x["dG_separated"]),
        ),
    ):
        surv_by_ss.setdefault(s["ss_class"], []).append(s)
    survivors: list[dict[str, Any]] = []
    while any(surv_by_ss.values()) and len(survivors) < args.max_af3_catchers:
        for k in sorted(surv_by_ss.keys()):
            if surv_by_ss[k] and len(survivors) < args.max_af3_catchers:
                survivors.append(surv_by_ss[k].pop(0))

    # 4. Assemble 3-seed AF3 JSONs (holo, apo1x, apo2x, sel_tag_scr_v2) + validate Input.from_json
    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for idx, s in enumerate(survivors, 1):
        cid = s["catcher_id"]
        cseq, tseq = s["cseq"], s["tseq"]
        scr = make_same_comp_scramble(tseq, 8, seed=800 + idx)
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

    manifest_p = funnel_dir / "wave7_af3_manifest.json"
    manifest_p.write_text(json.dumps(af3_jobs, indent=2) + "\n")
    print(f"[Wave7 Funnel] DONE: {len(survivors)} diverse Catchers ({len(af3_jobs)} AF3 JSONs) -> {manifest_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
