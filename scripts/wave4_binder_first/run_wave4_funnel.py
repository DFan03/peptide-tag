#!/usr/bin/env python3
"""Wave-4 Two-Stage Orthogonal AF3 Funnel (Pre-vs-Post Triad + Cross-Host sfGFP & Unseen HaloTag7SS + Bare-Host & Scrambled-Tag Controls).

Implements ALL Round-7B/7C/8D gates:
  - Stage 1 (AF3_1seq):
      * holo on Pre-Triad Parents + apo1x & holo on ALL post-triad candidates
      * R8D Patch #1: Control-calibrated AF3_apo1x cleft openness & contiguous apolar patch gate
        (CA pLDDT strictly from _atom_site.B_iso_or_equiv; non-cleft core Kabsch alignment;
        cleft_rmsd_ord70 med<=2.0 / max<=2.5 A, ord70_bb_clash_2p2A med<=2, 0 new cross-cleft HBs,
        rASA_apo_pred_ord70(cat) >= 0.05, max_contig_hyd_sc_patch_SASA <= 350 A^2)
      -> summary_wave4_stage1_af3.tsv + wave4_stage1_cleft_qc.json + .done_wave4_stage1
  - Stage 2 (auto-chained on Top 16 Stage-1 survivors):
      * apo2x (single_seq): max ipTM < 0.25, max ipSAE < 0.20, Rg_ratio in [0.85, 1.15]
      * loop_gfp_e172 (Chimeric-MSA sfGFP Loop A Glu172-Asp173 + 5-aa GGGGS linkers)
      * loop_halo (UNSEEN Chimeric-MSA HaloTag7SS + 6-aa GSGSGS linkers)
      * R8D Patch #4: Outer non-Tag beta-edge gatekeeper check (uncapped == 0), Top-6 periodicity-preserving
        Tag_scrambled AF3 specificity control (median ipSAE < 0.30 & Delta_ipSAE >= 0.25),
        bare-host negative controls, Tag_2x homodimer, post-MPNN FTO, & score_universal_exit_and_cys.py!
      -> summary_wave4_stage2_af3.tsv + wave4_top6_summary.json + .done_wave4_stage2 + .done_wave4_v40
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import re
import statistics
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(WAVE2B_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_wave4_sfgfp_targets import WAVE4_TEMPLATES  # noqa: E402
from run_af3_controls_r2 import (  # noqa: E402
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    _shlex_cif_line,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
)
from run_af3_pilot40_validation import (  # noqa: E402
    _extract_chain_ca,
    _map_triad_for_mode,
    assemble_pilot40_jsons,
    kabsch_ca_rmsd,
    parse_design_pdb,
    run_pending_inference,
)
from run_af3_stageAB_reanchor import (  # noqa: E402
    compute_core_rg_and_plddt,
    compute_flank_aligned_host_metrics,
    compute_strict_triad_metrics,
    compute_two_chain_bsa,
    parse_cif_atom_plddt_by_residue,
    prepare_wt_host_msas,
)
from run_wave2B_v31_funnel import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    _build_af3_jobs_for_designs,
    _execute_and_score_af3_jobs,
    _write_tsv,
)
from score_bakeoff_filters import (  # noqa: E402
    MAX_ASA,
    THREE_TO_ONE,
    _kabsch_transform,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    compute_fast_atom_sasa,
    compute_secondary_structure_summary,
)
from score_wave2_v30 import evaluate_two_tier_fto  # noqa: E402

_TMPL_BY_ID: Dict[str, Dict[str, Any]] = {t["template_id"]: t for t in WAVE4_TEMPLATES}
HYD_SC_PATCH_SET = set("VILFYMW")
BETA_GATEKEEPER_AA = set("DEKRP")
MTGASE_PREP_PYTHON = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")

# WT sfGFP (238 aa) split at Loop A Glu172-Asp173 (index 172)
_WT_SFGFP_238 = SFGFP_LOOPA_PREFIX[:-5] + SFGFP_LOOPA_SUFFIX[5:]
assert _WT_SFGFP_238[170:175] == "VEDGS", f"Unexpected sfGFP Loop A context: {_WT_SFGFP_238[170:175]}"
SFGFP_E172_PREFIX = _WT_SFGFP_238[:172] + "GGGGS"
SFGFP_E172_SUFFIX = "GGGGS" + _WT_SFGFP_238[172:]
_WT_HALO = HALOTAG7SS_PREFIX[:-6] + HALOTAG7SS_SUFFIX[6:]


def parse_cif_ca_plddt_by_resseq(cif_path: Path, target_chain: str = "A") -> Dict[int, float]:
    """Guardrail A: Read CA pLDDT strictly from _atom_site.B_iso_or_equiv (NOT sidechain mean)."""
    lines = cif_path.read_text().splitlines()
    headers: List[str] = []
    in_atom_loop = False
    first_model: Optional[str] = None
    col_idx: Dict[str, int] = {}
    out: Dict[int, float] = {}

    i = 0
    n = len(lines)
    while i < n:
        s = lines[i].strip()
        if s == "loop_":
            headers = []
            j = i + 1
            while j < n and lines[j].strip().startswith("_atom_site."):
                headers.append(lines[j].strip())
                j += 1
            if headers:
                in_atom_loop = True
                col_idx = {h: idx for idx, h in enumerate(headers)}
                i = j
                continue
        if in_atom_loop:
            if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s.startswith("data_"):
                in_atom_loop = False
                continue
            toks = _shlex_cif_line(lines[i])
            if len(toks) < len(headers):
                i += 1
                continue
            grp_col = col_idx.get("_atom_site.group_PDB")
            if grp_col is not None and toks[grp_col] not in ("ATOM", "HETATM"):
                i += 1
                continue
            model_col = col_idx.get("_atom_site.pdbx_PDB_model_num")
            if model_col is not None:
                m_id = toks[model_col]
                if first_model is None:
                    first_model = m_id
                elif m_id != first_model:
                    i += 1
                    continue
            alt_col = col_idx.get("_atom_site.label_alt_id")
            if alt_col is not None and toks[alt_col] not in (".", "?", "A"):
                i += 1
                continue
            atom_col = col_idx.get("_atom_site.label_atom_id", col_idx.get("_atom_site.auth_atom_id"))
            if atom_col is None or toks[atom_col].strip('"').strip("'") != "CA":
                i += 1
                continue

            l_asym = col_idx.get("_atom_site.label_asym_id")
            l_seq = col_idx.get("_atom_site.label_seq_id")
            a_asym = col_idx.get("_atom_site.auth_asym_id")
            a_seq = col_idx.get("_atom_site.auth_seq_id")
            if l_asym is not None and l_seq is not None and toks[l_asym] not in (".", "?") and toks[l_seq] not in (".", "?"):
                ch = toks[l_asym]
                seq_str = toks[l_seq]
            else:
                ch = toks[a_asym] if a_asym is not None else (toks[l_asym] if l_asym is not None else "A")
                seq_str = toks[a_seq] if a_seq is not None else (toks[l_seq] if l_seq is not None else "1")
            if ch != target_chain:
                i += 1
                continue
            b_col = col_idx.get("_atom_site.B_iso_or_equiv")
            if b_col is None:
                i += 1
                continue
            rnum = int(re.sub(r"[^0-9-]", "", seq_str) or 1)
            if rnum not in out:
                out[rnum] = float(toks[b_col])
        i += 1
    return out


def _atoms_by_resseq(atoms: List[Dict[str, Any]], chain_id: str) -> Tuple[Dict[int, Dict[str, np.ndarray]], Dict[int, str]]:
    by_r: Dict[int, Dict[str, np.ndarray]] = {}
    aa_map: Dict[int, str] = {}
    for a in atoms:
        if a["chain"] != chain_id or a["is_het"]:
            continue
        rn = int(a["resseq"])
        by_r.setdefault(rn, {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
        aa_map[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
    return by_r, aa_map


def evaluate_apo_cleft_openness(
    holo_cif: Path,
    apo_cifs: Sequence[Path],
    catcher_cat_res1: int,
    holo_catcher_chain: str = "A",
    holo_tag_chain: str = "B",
    apo_catcher_chain: str = "A",
) -> Dict[str, Any]:
    """R8D Patch #1: Control-calibrated AF3_apo1x cleft openness & contiguous apolar patch gate."""
    holo_atoms = parse_structure_atoms(holo_cif)
    holo_plddt = parse_cif_ca_plddt_by_resseq(holo_cif, target_chain=holo_catcher_chain)
    holo_c_by_r, _ = _atoms_by_resseq(holo_atoms, holo_catcher_chain)
    holo_t_by_r, _ = _atoms_by_resseq(holo_atoms, holo_tag_chain)
    holo_t_pts = np.asarray([xyz for d in holo_t_by_r.values() for xyz in d.values()], dtype=np.float64)
    assert len(holo_t_pts) > 0, f"No Tag heavy atoms on chain {holo_tag_chain} in {holo_cif}"

    cleft_res: List[int] = []
    core_res: List[int] = []
    for rn in sorted(holo_c_by_r):
        pts = np.asarray(list(holo_c_by_r[rn].values()), dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - holo_t_pts[None, :, :], axis=-1).min())
        pl = holo_plddt.get(rn, 0.0)
        if pl >= 75.0:
            if d_tag <= 6.0:
                cleft_res.append(rn)
            else:
                core_res.append(rn)

    tag_rnums = sorted(holo_t_by_r)
    core_tag_rnums = tag_rnums[1:-1] if len(tag_rnums) > 2 else tag_rnums
    tag_core_bb = np.asarray(
        [holo_t_by_r[r][k] for r in core_tag_rnums for k in ("N", "CA", "C", "O") if k in holo_t_by_r[r]],
        dtype=np.float64,
    )

    cleft_set = set(cleft_res)
    holo_cleft_bb_hbs = set()
    holo_cleft_ca_dist: Dict[Tuple[int, int], float] = {}
    for i, r1 in enumerate(cleft_res):
        for r2 in cleft_res[i + 1 :]:
            if r2 - r1 < 4:
                continue
            d1, d2 = holo_c_by_r[r1], holo_c_by_r[r2]
            if "CA" in d1 and "CA" in d2:
                holo_cleft_ca_dist[(r1, r2)] = float(np.linalg.norm(d1["CA"] - d2["CA"]))
            if {"N", "O"}.issubset(d1) and {"N", "O"}.issubset(d2):
                d_hb = min(float(np.linalg.norm(d1["N"] - d2["O"])), float(np.linalg.norm(d1["O"] - d2["N"])))
                if d_hb <= 3.5:
                    holo_cleft_bb_hbs.add((r1, r2))

    per_sample: List[Dict[str, Any]] = []
    for acif in apo_cifs:
        apo_atoms = parse_structure_atoms(acif)
        apo_c_atoms = [a for a in apo_atoms if a["chain"] == apo_catcher_chain and not a["is_het"]]
        apo_plddt = parse_cif_ca_plddt_by_resseq(acif, target_chain=apo_catcher_chain)
        apo_c_by_r, apo_aa = _atoms_by_resseq(apo_atoms, apo_catcher_chain)

        align_res = [
            r for r in core_res
            if apo_plddt.get(r, 0.0) >= 70.0
            and r in apo_c_by_r and "CA" in apo_c_by_r[r]
            and r in holo_c_by_r and "CA" in holo_c_by_r[r]
        ]
        if len(align_res) < 12:
            align_res = [
                r for r in core_res
                if apo_plddt.get(r, 0.0) >= 60.0
                and r in apo_c_by_r and "CA" in apo_c_by_r[r]
                and r in holo_c_by_r and "CA" in holo_c_by_r[r]
            ]
        if len(align_res) < 3:
            align_res = [
                r for r in sorted(holo_c_by_r)
                if r in apo_c_by_r and "CA" in apo_c_by_r[r] and "CA" in holo_c_by_r[r]
            ]

        p_mat = np.asarray([apo_c_by_r[r]["CA"] for r in align_res], dtype=np.float64)
        q_mat = np.asarray([holo_c_by_r[r]["CA"] for r in align_res], dtype=np.float64)
        rot, pc, qc = _kabsch_transform(p_mat, q_mat)

        apo_aln_by_r: Dict[int, Dict[str, np.ndarray]] = {}
        for rn, ad in apo_c_by_r.items():
            apo_aln_by_r[rn] = {an: (xyz - pc) @ rot.T + qc for an, xyz in ad.items()}

        ord_cleft = [
            r for r in cleft_res
            if apo_plddt.get(r, 0.0) >= 70.0 and r in apo_aln_by_r and "CA" in apo_aln_by_r[r] and "CA" in holo_c_by_r[r]
        ]
        if ord_cleft:
            diffs = np.asarray([apo_aln_by_r[r]["CA"] - holo_c_by_r[r]["CA"] for r in ord_cleft], dtype=np.float64)
            cleft_rmsd = float(np.sqrt(np.mean(np.sum(diffs * diffs, axis=-1))))
        else:
            cleft_rmsd = 99.0

        ord_bb_pts = np.asarray(
            [
                apo_aln_by_r[rn][k]
                for rn in sorted(apo_aln_by_r)
                if apo_plddt.get(rn, 0.0) >= 70.0
                for k in ("N", "CA", "C", "O")
                if k in apo_aln_by_r[rn]
            ],
            dtype=np.float64,
        )
        if len(ord_bb_pts) and len(tag_core_bb):
            d_clash = np.linalg.norm(ord_bb_pts[:, None, :] - tag_core_bb[None, :, :], axis=-1).min(axis=1)
            bb_clash_cnt = int(np.sum(d_clash < 2.2))
        else:
            bb_clash_cnt = 0

        new_hbs = 0
        for i, r1 in enumerate(ord_cleft):
            for r2 in ord_cleft[i + 1 :]:
                if r2 - r1 < 4 or (r1, r2) in holo_cleft_bb_hbs:
                    continue
                if holo_cleft_ca_dist.get((r1, r2), 0.0) < 7.0:
                    continue
                d1, d2 = apo_aln_by_r[r1], apo_aln_by_r[r2]
                if not ({"N", "CA", "O"}.issubset(d1) and {"N", "CA", "O"}.issubset(d2)):
                    continue
                d_hb = min(float(np.linalg.norm(d1["N"] - d2["O"])), float(np.linalg.norm(d1["O"] - d2["N"])))
                d_ca = float(np.linalg.norm(d1["CA"] - d2["CA"]))
                if d_hb <= 3.5 and d_ca <= 5.8:
                    new_hbs += 1

        # rASA_apo_pred_ord70 on ordered atoms only (fixes disordered tail occlusion e.g. spy003 K34)
        ord_atoms = [a for a in apo_c_atoms if apo_plddt.get(int(a["resseq"]), 0.0) >= 70.0]
        if ord_atoms:
            sa_ord = compute_fast_atom_sasa(ord_atoms)
            cat_sa = sum(
                float(s) for a, s in zip(ord_atoms, sa_ord) if int(a["resseq"]) == int(catcher_cat_res1)
            )
            cat_aa1 = apo_aa.get(int(catcher_cat_res1), "K")
            rasa_cat_ord70 = cat_sa / MAX_ASA.get(cat_aa1, 236.0)
        else:
            rasa_cat_ord70 = 0.0

        # max_contig_hyd_sc_patch_SASA across all apo Catcher atoms in cleft_res
        sa_all = compute_fast_atom_sasa(apo_c_atoms) if apo_c_atoms else np.zeros(0)
        sc_sasa_by_r: Dict[int, float] = defaultdict(float)
        sc_pts_by_r: Dict[int, List[np.ndarray]] = defaultdict(list)
        for a, s in zip(apo_c_atoms, sa_all):
            rn = int(a["resseq"])
            if rn not in cleft_set or apo_aa.get(rn, "A") not in HYD_SC_PATCH_SET:
                continue
            if str(a["atom"]) not in ("N", "CA", "C", "O"):
                sc_sasa_by_r[rn] += float(s)
                sc_pts_by_r[rn].append(np.asarray(a["xyz"], dtype=np.float64))

        patch_res = [rn for rn, sv in sc_sasa_by_r.items() if sv >= 5.0 and sc_pts_by_r[rn]]
        visited: set[int] = set()
        max_patch_sasa = 0.0
        for r_start in patch_res:
            if r_start in visited:
                continue
            stack = [r_start]
            visited.add(r_start)
            comp_sum = 0.0
            while stack:
                cur = stack.pop()
                comp_sum += sc_sasa_by_r[cur]
                p_cur = np.asarray(sc_pts_by_r[cur], dtype=np.float64)
                for nxt in patch_res:
                    if nxt in visited:
                        continue
                    p_nxt = np.asarray(sc_pts_by_r[nxt], dtype=np.float64)
                    if float(np.linalg.norm(p_cur[:, None, :] - p_nxt[None, :, :], axis=-1).min()) <= 4.5:
                        visited.add(nxt)
                        stack.append(nxt)
            if comp_sum > max_patch_sasa:
                max_patch_sasa = comp_sum

        per_sample.append({
            "apo_cif": str(acif),
            "n_align_res": len(align_res),
            "n_ord_cleft": len(ord_cleft),
            "cleft_rmsd_ord70": round(cleft_rmsd, 4),
            "ord70_bb_clash_2p2A": bb_clash_cnt,
            "new_apo_cross_cleft_bb_hbs": new_hbs,
            "rasa_apo_pred_cat_ord70": round(rasa_cat_ord70, 4),
            "max_contig_hyd_sc_patch_sasa": round(max_patch_sasa, 2),
        })

    if not per_sample:
        return {
            "n_apo_samples": 0,
            "cleft_rmsd_ord70_med": 99.0,
            "cleft_rmsd_ord70_max": 99.0,
            "ord70_bb_clash_2p2A_med": 99.0,
            "new_apo_cross_cleft_bb_hbs_med": 99.0,
            "rasa_apo_pred_cat_med": 0.0,
            "max_contig_hyd_sc_patch_sasa_med": 999.0,
            "cleft_ok": False,
            "samples": [],
        }

    rmsds = [x["cleft_rmsd_ord70"] for x in per_sample]
    clashes = [x["ord70_bb_clash_2p2A"] for x in per_sample]
    hbs_l = [x["new_apo_cross_cleft_bb_hbs"] for x in per_sample]
    rasas = [x["rasa_apo_pred_cat_ord70"] for x in per_sample]
    patches = [x["max_contig_hyd_sc_patch_sasa"] for x in per_sample]

    med_rmsd = round(float(statistics.median(rmsds)), 4)
    max_rmsd = round(float(max(rmsds)), 4)
    med_clash = round(float(statistics.median(clashes)), 2)
    med_hbs = round(float(statistics.median(hbs_l)), 2)
    med_rasa = round(float(statistics.median(rasas)), 4)
    med_patch = round(float(statistics.median(patches)), 2)

    cleft_ok = (
        med_rmsd <= 2.0
        and max_rmsd <= 2.5
        and med_clash <= 2.0
        and med_hbs == 0.0
        and med_rasa >= 0.05
        and med_patch <= 350.0
    )
    return {
        "n_apo_samples": len(per_sample),
        "cleft_rmsd_ord70_med": med_rmsd,
        "cleft_rmsd_ord70_max": max_rmsd,
        "ord70_bb_clash_2p2A_med": med_clash,
        "new_apo_cross_cleft_bb_hbs_med": med_hbs,
        "rasa_apo_pred_cat_med": med_rasa,
        "max_contig_hyd_sc_patch_sasa_med": med_patch,
        "cleft_ok": bool(cleft_ok),
        "samples": per_sample,
    }


def check_outer_beta_edge_gatekeepers(
    apo_cif: Path,
    holo_cif: Path,
    apo_catcher_chain: str = "A",
    holo_catcher_chain: str = "A",
    holo_tag_chain: str = "B",
) -> Dict[str, Any]:
    """Guardrail C + Patch #4.1: Detect uncapped outer non-Tag beta-edge strands on apo Catcher."""
    apo_atoms = parse_structure_atoms(apo_cif)
    holo_atoms = parse_structure_atoms(holo_cif)
    apo_c_atoms = [a for a in apo_atoms if a["chain"] == apo_catcher_chain and not a["is_het"]]
    apo_by_r, apo_aa = _atoms_by_resseq(apo_atoms, apo_catcher_chain)
    holo_c_by_r, _ = _atoms_by_resseq(holo_atoms, holo_catcher_chain)
    holo_t_by_r, _ = _atoms_by_resseq(holo_atoms, holo_tag_chain)
    holo_t_pts = np.asarray([xyz for d in holo_t_by_r.values() for xyz in d.values()], dtype=np.float64)

    d_holo_tag: Dict[int, float] = {}
    for rn, ad in holo_c_by_r.items():
        pts = np.asarray(list(ad.values()), dtype=np.float64)
        d_holo_tag[rn] = float(np.linalg.norm(pts[:, None, :] - holo_t_pts[None, :, :], axis=-1).min())

    sa_apo = compute_fast_atom_sasa(apo_c_atoms) if apo_c_atoms else np.zeros(0)
    res_sa: Dict[int, float] = defaultdict(float)
    for a, s in zip(apo_c_atoms, sa_apo):
        res_sa[int(a["resseq"])] += float(s)
    rasa_apo = {rn: res_sa[rn] / MAX_ASA.get(apo_aa.get(rn, "A"), 170.0) for rn in apo_by_r}

    ss_info = compute_secondary_structure_summary(apo_atoms, apo_catcher_chain)
    ss_str = str(ss_info.get("ss_str", ""))
    bb_rnums = sorted(rn for rn, d in apo_by_r.items() if {"N", "CA", "C", "O"}.issubset(d))
    if len(ss_str) != len(bb_rnums):
        return {"n_strands": 0, "n_outer_non_tag_edges": 0, "uncapped_outer_beta_edges": 0, "outer_edges": []}

    ss_by_r = {rn: sc for rn, sc in zip(bb_rnums, ss_str)}
    strands: List[List[int]] = []
    cur: List[int] = []
    for rn, sc in zip(bb_rnums, ss_str):
        if sc == "E":
            cur.append(rn)
        else:
            if len(cur) >= 3:
                strands.append(cur)
            cur = []
    if len(cur) >= 3:
        strands.append(cur)

    # Precompute non-local, non-helical backbone H-bond partners for each strand residue
    outer_edges: List[Dict[str, Any]] = []
    for S in strands:
        if min(d_holo_tag.get(s, 99.0) for s in S) <= 6.0:
            continue
        partners_by_s: Dict[int, List[int]] = {}
        all_partners: List[int] = []
        for s in S:
            ds = apo_by_r[s]
            p_list: List[int] = []
            for r in bb_rnums:
                if abs(r - s) < 4 or ss_by_r.get(r) == "H":
                    continue
                dr = apo_by_r[r]
                d_hb = min(float(np.linalg.norm(ds["N"] - dr["O"])), float(np.linalg.norm(ds["O"] - dr["N"])))
                if d_hb <= 3.5:
                    p_list.append(r)
                    all_partners.append(r)
            partners_by_s[s] = p_list

        uniq_partners = sorted(set(all_partners))
        # Group partners into contiguous sheet-neighbor clusters (gap <= 3 residues)
        clusters: List[List[int]] = []
        for r in uniq_partners:
            if not clusters or (r - clusters[-1][-1]) > 3:
                clusters.append([r])
            else:
                clusters[-1].append(r)

        if len(clusters) > 1:
            continue  # Interior beta-strand with partners on 2 sheet sides

        s_ca = np.asarray([apo_by_r[s]["CA"] for s in S], dtype=np.float64)
        s_center = s_ca.mean(axis=0)
        p_set = set(uniq_partners)
        if uniq_partners:
            p_center = np.asarray([apo_by_r[p]["CA"] for p in uniq_partners], dtype=np.float64).mean(axis=0)
            v_exp = s_center - p_center
        else:
            v_exp = None

        # Covered: >= 3 non-strand Catcher CAs (|r-s| >= 5) within <= 8.0 A on exposed side of S
        cover_cnt = 0
        for r in bb_rnums:
            if r in p_set or any(abs(r - s) < 5 for s in S):
                continue
            ca_r = apo_by_r[r]["CA"]
            if float(np.linalg.norm(s_ca - ca_r[None, :], axis=-1).min()) <= 8.0:
                if v_exp is None or float(np.dot(ca_r - s_center, v_exp)) > 0.0:
                    cover_cnt += 1
        covered = cover_cnt >= 3

        # Gatekept: >= 1 interior residue in {D,E,K,R,P} with rASA >= 0.15 OR beta-bulge
        interior = S[1:-1] if len(S) >= 4 else S
        gk_hits = [
            f"{apo_aa[r]}{r}"
            for r in interior
            if apo_aa.get(r, "A") in BETA_GATEKEEPER_AA and rasa_apo.get(r, 0.0) >= 0.15
        ]
        # Beta-bulge check: partner sequence jump > 2 along consecutive partner-bearing residues of S
        p_means = [sum(partners_by_s[s]) / len(partners_by_s[s]) for s in S if partners_by_s[s]]
        has_bulge = any(abs(p_means[k + 1] - p_means[k]) > 2.2 for k in range(len(p_means) - 1))
        gatekept = bool(gk_hits) or has_bulge
        capped = covered or gatekept

        outer_edges.append({
            "strand_res": [S[0], S[-1]],
            "len": len(S),
            "n_partner_clusters": len(clusters),
            "cover_ca_cnt": cover_cnt,
            "covered": covered,
            "gatekeeper_hits": gk_hits,
            "has_bulge": has_bulge,
            "gatekept": gatekept,
            "capped": capped,
        })

    uncapped = sum(1 for e in outer_edges if not e["capped"])
    return {
        "n_strands": len(strands),
        "n_outer_non_tag_edges": len(outer_edges),
        "uncapped_outer_beta_edges": uncapped,
        "outer_edges": outer_edges,
    }


def make_periodicity_preserving_scramble(
    tag_seq: str,
    template_meta: Dict[str, Any],
    cat_tag_idx0: int,
    seed: int = 42,
) -> str:
    """Guardrail C + Patch #4.2: Preserve turn + cat_idx0 + exact AA composition + Face-A/Face-B parity.

    Permutes non-catalytic Face-A positions among themselves and non-catalytic Face-B positions
    among themselves, computing the mathematically maximum achievable Hamming distance per face
    given duplicate AA multiplicities: ``max_possible_diff = n - max(0, 2*max_count - n)``.
    Accepts permutations hitting ``>= min(target, max_possible_diff)`` per face with
    ``total_diff >= 4`` and 0 forbidden motifs (RR/R.R/R..R, N[^P][STC], DG/NG/DS/DN/DP).
    """
    n = len(tag_seq)
    face_a = [i for i in template_meta["face_a_idx0"] if i != cat_tag_idx0 and 0 <= i < n]
    face_b = [i for i in template_meta["face_b_idx0"] if i != cat_tag_idx0 and 0 <= i < n]

    def _max_face_diff(indices: Sequence[int]) -> int:
        nf = len(indices)
        if nf == 0:
            return 0
        max_cnt = max(Counter(tag_seq[i] for i in indices).values())
        return nf - max(0, 2 * max_cnt - nf)

    def _has_forbidden_motif(seq: str) -> bool:
        if re.search(r"RR|R.R|R..R", seq) or re.search(r"N[^P][STC]", seq):
            return True
        return any(dp in seq for dp in ("DG", "NG", "DS", "DN", "DP"))

    req_a = min(math.ceil(0.75 * len(face_a)), _max_face_diff(face_a))
    req_b = min(math.ceil(0.75 * len(face_b)), _max_face_diff(face_b))

    a_aas = [tag_seq[i] for i in face_a]
    b_aas = [tag_seq[i] for i in face_b]
    best_cand: Optional[str] = None
    best_diff = -1

    for attempt in range(5000):
        rng = random.Random(seed + attempt)
        a_shuf = list(a_aas)
        b_shuf = list(b_aas)
        rng.shuffle(a_shuf)
        rng.shuffle(b_shuf)
        out = list(tag_seq)
        for pos, aa in zip(face_a, a_shuf):
            out[pos] = aa
        for pos, aa in zip(face_b, b_shuf):
            out[pos] = aa
        cand = "".join(out)

        diff_a = sum(1 for i in face_a if cand[i] != tag_seq[i])
        diff_b = sum(1 for i in face_b if cand[i] != tag_seq[i])
        total_diff = diff_a + diff_b
        if diff_a >= req_a and diff_b >= req_b and total_diff >= 4 and not _has_forbidden_motif(cand):
            if total_diff > best_diff:
                best_diff = total_diff
                best_cand = cand
            if attempt >= 250 or total_diff >= (_max_face_diff(face_a) + _max_face_diff(face_b)):
                return best_cand  # type: ignore[return-value]
        elif best_cand is not None and attempt >= 250:
            return best_cand

    if best_cand is not None:
        return best_cand

    raise RuntimeError(f"Failed periodicity-preserving scramble for {tag_seq} (cat_idx0={cat_tag_idx0})")


def _build_pre_triad_jobs(pre_list: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    jobs: List[Dict[str, Any]] = []
    for idx, rec in enumerate(pre_list, 1):
        parsed = parse_design_pdb(Path(rec["pdb_path"]))
        did = rec["design_id"]
        jobs.append({
            "design_idx": idx,
            "design_id": did,
            "arm": rec.get("arm", ""),
            "branch": "pre_triad",
            "generator": "pre_triad",
            "subtrack": "pre_triad",
            "chemistry": "NONE",
            "mode": "templated_2chain",
            "catcher_len": len(parsed["catcher_seq"]),
            "tag_len": len(parsed["tag_seq"]),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": True,
            "job_id": f"{did}__holo_pre",
            "eval_mode": "holo_pre_triad",
            "msa_mode": "single_seq",
            "chains": [("A", parsed["catcher_seq"]), ("B", parsed["tag_seq"])],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": None,
            "asx": None,
            "glu": None,
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        })
    return jobs


def _build_loop_gfp_e172_jobs(designs: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Build Chimeric-MSA sfGFP Loop A (Glu172-Asp173 + 5-aa GGGGS linkers) jobs."""
    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(designs, 1):
        did = str(row["design_id"])
        meta = json.loads(Path(row["meta_json"]).read_text())
        parsed = parse_design_pdb(Path(row["file"]))
        c_map = parsed["catcher_res_to_1based"]
        t_map = parsed["tag_res_to_1based"]
        triad_c = [int(x) for x in meta["triad_catcher_res"]]
        cat_tag_r = int(meta["cat_tag_res"])
        chem = str(meta["chemistry"])
        if chem == "MC_4H_std":
            lys_pos = ("catcher", c_map[triad_c[0]])
            glu_pos = ("catcher", c_map[triad_c[1]])
            asx_pos = ("tag", t_map[cat_tag_r])
        else:
            asx_pos = ("catcher", c_map[triad_c[0]])
            glu_pos = ("catcher", c_map[triad_c[1]])
            lys_pos = ("tag", t_map[cat_tag_r])

        c_seq = parsed["catcher_seq"]
        t_seq = parsed["tag_seq"]
        host_seq = SFGFP_E172_PREFIX + t_seq + SFGFP_E172_SUFFIX
        tag_start = len(SFGFP_E172_PREFIX)
        tag_end = tag_start + len(t_seq)
        jobs.append({
            "design_idx": idx,
            "design_id": did,
            "arm": row.get("arm", ""),
            "branch": row.get("branch", ""),
            "generator": row.get("generator", ""),
            "subtrack": row.get("subtrack", ""),
            "chemistry": chem,
            "mode": "templated_2chain",
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": True,
            "job_id": f"{did}__loop_gfp",
            "eval_mode": "loop_gfp",
            "msa_mode": "chimeric_msa",
            "chains": [("A", host_seq), ("B", c_seq)],
            "chain_msa_modes": ["chimeric", "single_seq"],
            "wt_host_seq": _WT_SFGFP_238,
            "prefix_len": 172,
            "msa_insert_len": len(host_seq) - len(_WT_SFGFP_238),
            "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_start),
            "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_start),
            "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_start),
            "host": "gfp",
            "host_chain": "A",
            "catcher_chain": "B",
            "insert_range": (tag_start + 1, tag_end),
        })
    return jobs


def _build_top6_negative_and_tag2x_jobs(top6: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Build bare-host (sfGFP_WT_noTag, HaloTag7SS_WT_noTag) + free Tag_2x + periodicity-preserving Tag_scrambled checks."""
    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(top6, 1):
        did = str(row["design_id"])
        parsed = parse_design_pdb(Path(row["file"]))
        meta = json.loads(Path(row["meta_json"]).read_text()) if row.get("meta_json") else {}
        t_map = parsed["tag_res_to_1based"]
        c_seq = parsed["catcher_seq"]
        t_seq = parsed["tag_seq"]
        tid = str(row.get("template_id") or meta.get("template_id") or "")
        tmpl_meta = _TMPL_BY_ID.get(tid)
        cat_tag_r = meta.get("cat_tag_res")
        cat_idx0 = (t_map[int(cat_tag_r)] - 1) if (cat_tag_r is not None and int(cat_tag_r) in t_map) else 5

        base = {
            "design_idx": idx,
            "design_id": did,
            "arm": row.get("arm", ""),
            "branch": row.get("branch", ""),
            "generator": row.get("generator", ""),
            "subtrack": row.get("subtrack", ""),
            "chemistry": row.get("chemistry", ""),
            "mode": "negative_ctrl",
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": True,
            "lys": None, "asx": None, "glu": None,
            "host": None, "host_chain": None, "insert_range": None,
        }
        for host_name, wt_seq in (("gfp", _WT_SFGFP_238), ("halo", _WT_HALO)):
            jobs.append({
                **base,
                "job_id": f"{did}__bare_host_{host_name}",
                "eval_mode": f"bare_host_{host_name}",
                "msa_mode": "chimeric_msa",
                "chains": [("A", wt_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": wt_seq,
                "prefix_len": 0,
                "msa_insert_len": 0,
                "catcher_chain": "B",
            })
        jobs.append({
            **base,
            "job_id": f"{did}__tag2x",
            "eval_mode": "tag_2x",
            "msa_mode": "single_seq",
            "chains": [("A", t_seq), ("B", t_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "catcher_chain": "A",
        })
        if tmpl_meta is not None:
            t_scr = make_periodicity_preserving_scramble(t_seq, tmpl_meta, cat_idx0, seed=42 + idx)
            jobs.append({
                **base,
                "job_id": f"{did}__tag_scrambled",
                "eval_mode": "tag_scrambled",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", t_scr)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "catcher_chain": "A",
            })
    return jobs


def _select_stage2_survivors(
    designs: List[Dict[str, Any]],
    s1_rows: List[Dict[str, Any]],
    cleft_qc_map: Dict[str, Dict[str, Any]],
    top_k: int = 16,
) -> Tuple[List[Dict[str, Any]], Dict[str, float]]:
    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s1_rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    apo1x_rg_ref: Dict[str, float] = {}
    scored: List[Tuple[bool, float, Dict[str, Any]]] = []
    for d in designs:
        did = d["design_id"]
        apo_l = by_dm.get((did, "apo1x"), [])
        holo_l = by_dm.get((did, "holo"), [])
        best_apo = max(apo_l, key=lambda r: float(r["ranking_score"])) if apo_l else None
        apo_ptm = float(best_apo["ptm"]) if best_apo else 0.0
        if best_apo and math.isfinite(float(best_apo["rg_core_A"])):
            apo1x_rg_ref[did] = float(best_apo["rg_core_A"])
        max_ipsae = max([float(r["ipsae"]) for r in holo_l], default=0.0)
        dkas = [float(r["d_lys_asx_A"]) for r in holo_l if math.isfinite(float(r["d_lys_asx_A"]))]
        min_dka = min(dkas) if dkas else 99.0
        n_cat = sum(1 for r in holo_l if math.isfinite(float(r["d_lys_asx_A"])) and float(r["d_lys_asx_A"]) <= 4.0)

        cleft = cleft_qc_map.get(did, {})
        cleft_ok = bool(cleft.get("cleft_ok", False))
        passed = (apo_ptm >= 0.78) and (max_ipsae >= 0.50) and (n_cat >= 2) and cleft_ok
        rank = (int(passed), max_ipsae + 0.5 * apo_ptm - 0.05 * min(min_dka, 20.0))
        scored.append((passed, rank[1], d))

    scored.sort(key=lambda x: (int(x[0]), x[1]), reverse=True)
    return [x[2] for x in scored[:top_k]], apo1x_rg_ref


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4_v40"))
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=DEFAULT_JAX_CACHE)
    ap.add_argument("--cal-json", type=Path, default=DEFAULT_CAL_JSON)
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()

    t0 = time.time()
    out_root = args.out_root
    out_root.mkdir(parents=True, exist_ok=True)

    arm1 = json.loads((out_root / "arm1_rfd4" / "arm1_top20.json").read_text()) if (out_root / "arm1_rfd4" / "arm1_top20.json").exists() else []
    arm2 = json.loads((out_root / "arm2_colabdesign" / "arm2_top20.json").read_text()) if (out_root / "arm2_colabdesign" / "arm2_top20.json").exists() else []
    pre1 = json.loads((out_root / "arm1_rfd4" / "arm1_pre_triad_top8.json").read_text()) if (out_root / "arm1_rfd4" / "arm1_pre_triad_top8.json").exists() else []
    pre2 = json.loads((out_root / "arm2_colabdesign" / "arm2_pre_triad_top8.json").read_text()) if (out_root / "arm2_colabdesign" / "arm2_pre_triad_top8.json").exists() else []

    all_designs = arm1 + arm2
    pre_parents = pre1[:4] + pre2[:4]
    (out_root / "wave4_manifest.json").write_text(json.dumps({"post_triad": all_designs, "pre_triad": pre_parents}, indent=2) + "\n")
    print(f"[Wave-4 Funnel] Loaded post_triad={len(all_designs)} (Arm1={len(arm1)}, Arm2={len(arm2)}), pre_triad={len(pre_parents)}", flush=True)

    # Stage 1: AF3_1seq [apo1x, holo] on post-triad + [holo_pre_triad] on top 8 pre-triad parents
    s1_tsv = out_root / "summary_wave4_stage1_af3.tsv"
    cleft_json = out_root / "wave4_stage1_cleft_qc.json"
    done_s1 = out_root / ".done_wave4_stage1"
    if done_s1.exists() and s1_tsv.exists() and cleft_json.exists():
        with s1_tsv.open() as fh:
            s1_rows = list(csv.DictReader(fh, delimiter="\t"))
        cleft_qc_map = json.loads(cleft_json.read_text())
        print(f"[Wave-4 Stage 1] Resuming from {done_s1} ({len(s1_rows)} rows)", flush=True)
    else:
        s1_jobs = _build_af3_jobs_for_designs(all_designs, modes=("apo1x", "holo")) + _build_pre_triad_jobs(pre_parents)
        s1_rows = _execute_and_score_af3_jobs(
            s1_jobs,
            af3_root=out_root / "af3_stage1",
            msa_root=args.msa_root,
            jax_cache_dir=args.jax_cache_dir,
            cal_json=args.cal_json,
            gpu_device=args.gpu_device,
            seeds=[101],
            num_samples=5,
        )
        # Annotate Delta_ipSAE_triad
        pre_ipsae_map: Dict[str, float] = {}
        for r in s1_rows:
            if r["eval_mode"] == "holo_pre_triad":
                bb_k = r["design_id"].replace("__pretriad", "")
                pre_ipsae_map[bb_k] = max(pre_ipsae_map.get(bb_k, 0.0), float(r["ipsae"]))
        for r in s1_rows:
            r["ipsae_pre_triad"] = ""
            r["delta_ipsae_triad"] = ""
            if r["eval_mode"] == "holo":
                d_match = next((x for x in all_designs if x["design_id"] == r["design_id"]), None)
                if d_match:
                    m = json.loads(Path(d_match["meta_json"]).read_text())
                    pk = m.get("pre_triad_bb_id", "")
                    if pk in pre_ipsae_map:
                        r["ipsae_pre_triad"] = round(pre_ipsae_map[pk], 4)
                        r["delta_ipsae_triad"] = round(float(r["ipsae"]) - pre_ipsae_map[pk], 4)

        # R8D Patch #1: Evaluate AF3_apo1x cleft openness & contiguous apolar patch per design
        by_dm_s1: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
        for r in s1_rows:
            by_dm_s1[(r["design_id"], r["eval_mode"])].append(r)

        cleft_qc_map = {}
        for d in all_designs:
            did = d["design_id"]
            apo_l = by_dm_s1.get((did, "apo1x"), [])
            holo_l = by_dm_s1.get((did, "holo"), [])
            if not apo_l or not holo_l:
                continue
            best_holo = max(holo_l, key=lambda r: float(r["ranking_score"]))
            meta = json.loads(Path(d["meta_json"]).read_text())
            parsed = parse_design_pdb(Path(d["file"]))
            c_map = parsed["catcher_res_to_1based"]
            c_cat_1 = c_map[int(meta["triad_catcher_res"][0])]
            apo_cifs = [Path(r["cif_path"]) for r in apo_l if Path(r["cif_path"]).exists()]
            holo_cif = Path(best_holo["cif_path"])
            if apo_cifs and holo_cif.exists():
                cleft_qc_map[did] = evaluate_apo_cleft_openness(holo_cif, apo_cifs, c_cat_1)

        cleft_json.write_text(json.dumps(cleft_qc_map, indent=2) + "\n")
        for r in s1_rows:
            cq = cleft_qc_map.get(r["design_id"], {})
            r["cleft_rmsd_ord70_med"] = cq.get("cleft_rmsd_ord70_med", "")
            r["cleft_rmsd_ord70_max"] = cq.get("cleft_rmsd_ord70_max", "")
            r["ord70_bb_clash_2p2A_med"] = cq.get("ord70_bb_clash_2p2A_med", "")
            r["new_apo_cross_cleft_bb_hbs_med"] = cq.get("new_apo_cross_cleft_bb_hbs_med", "")
            r["rasa_apo_pred_cat_med"] = cq.get("rasa_apo_pred_cat_med", "")
            r["max_contig_hyd_sc_patch_sasa_med"] = cq.get("max_contig_hyd_sc_patch_sasa_med", "")
            r["cleft_ok"] = int(bool(cq.get("cleft_ok", False)))

        _write_tsv(s1_tsv, s1_rows)
        done_s1.write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} designs={len(all_designs)} rows={len(s1_rows)}\n"
        )
        print(f"[Wave-4 Stage 1] COMPLETE ({len(s1_rows)} rows) -> {s1_tsv}", flush=True)

    # Stage 2: Top 16 -> apo2x + Chimeric-MSA sfGFP E172 + UNSEEN Chimeric-MSA HaloTag7SS
    survivors, apo1x_rg_ref = _select_stage2_survivors(all_designs, s1_rows, cleft_qc_map, top_k=16)
    (out_root / "wave4_stage2_survivors.json").write_text(json.dumps(survivors, indent=2) + "\n")
    print(f"[Wave-4 Stage 2] Advancing {len(survivors)}/{len(all_designs)} to [apo2x, loop_gfp(E172), loop_halo]...", flush=True)

    s2_jobs = _build_af3_jobs_for_designs(survivors, modes=("apo2x", "loop_halo")) + _build_loop_gfp_e172_jobs(survivors)
    s2_rows = _execute_and_score_af3_jobs(
        s2_jobs,
        af3_root=out_root / "af3_stage2",
        msa_root=args.msa_root,
        jax_cache_dir=args.jax_cache_dir,
        cal_json=args.cal_json,
        gpu_device=args.gpu_device,
        seeds=[101],
        num_samples=5,
        apo1x_rg_ref=apo1x_rg_ref,
    )

    # Evaluate Stage-2 gates + R8D Patch #4.1 outer non-Tag beta-edge gatekeepers per survivor
    by_dm_s1_all: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s1_rows:
        by_dm_s1_all[(r["design_id"], r["eval_mode"])].append(r)

    by_dm2: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s2_rows:
        by_dm2[(r["design_id"], r["eval_mode"])].append(r)

    edge_qc_map: Dict[str, Dict[str, Any]] = {}
    top_rank_list: List[Tuple[bool, float, Dict[str, Any]]] = []
    loop_pass_map: Dict[str, bool] = {}
    for d in survivors:
        did = d["design_id"]
        apo2 = by_dm2.get((did, "apo2x"), [])
        gfp_l = by_dm2.get((did, "loop_gfp"), [])
        halo_l = by_dm2.get((did, "loop_halo"), [])
        apo2_ok = bool(apo2) and max(float(r["iptm"]) for r in apo2) < 0.25 and max(float(r["ipsae"]) for r in apo2) < 0.20

        apo1_l = by_dm_s1_all.get((did, "apo1x"), [])
        holo1_l = by_dm_s1_all.get((did, "holo"), [])
        edge_ok = True
        if apo1_l and holo1_l:
            b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"]))
            b_holo = max(holo1_l, key=lambda r: float(r["ranking_score"]))
            if Path(b_apo["cif_path"]).exists() and Path(b_holo["cif_path"]).exists():
                edge_qc = check_outer_beta_edge_gatekeepers(Path(b_apo["cif_path"]), Path(b_holo["cif_path"]))
                edge_qc_map[did] = edge_qc
                edge_ok = int(edge_qc["uncapped_outer_beta_edges"]) == 0

        def _loop_ok(lst: List[Dict[str, Any]], floor: float) -> Tuple[bool, float]:
            best_ips = max([float(r["ipsae_tag"]) for r in lst], default=0.0)
            ok = any(
                float(r["ipsae_tag"]) >= floor
                and float(r["ipsae_nontag_cargo"]) <= 0.05
                and float(r["nontag_bsa_1sided_A2"]) <= 150.0
                and math.isfinite(float(r["d_lys_asx_A"])) and float(r["d_lys_asx_A"]) <= 4.5
                and math.isfinite(float(r["glu_reach_max_A"])) and float(r["glu_reach_max_A"]) <= 4.2
                and int(r["heavy_clashes_lt2p2A"]) == 0
                for r in lst
            )
            return ok, best_ips

        g_ok, g_ip = _loop_ok(gfp_l, 0.2500)
        h_ok, h_ip = _loop_ok(halo_l, 0.3781)
        loop_pass_map[did] = bool(g_ok and h_ok)
        top_rank_list.append((
            apo2_ok and g_ok and h_ok and edge_ok,
            g_ip + h_ip + (0.2 if apo2_ok else 0.0) + (0.3 if edge_ok else -0.5),
            d,
        ))

    top_rank_list.sort(key=lambda x: (int(x[0]), x[1]), reverse=True)
    top6 = [x[2] for x in top_rank_list[:6]]

    # Top-6 bare-host negative controls + Tag_2x + periodicity-preserving Tag_scrambled
    if top6:
        ctl_jobs = _build_top6_negative_and_tag2x_jobs(top6)
        ctl_rows = _execute_and_score_af3_jobs(
            ctl_jobs,
            af3_root=out_root / "af3_stage2",
            msa_root=args.msa_root,
            jax_cache_dir=args.jax_cache_dir,
            cal_json=args.cal_json,
            gpu_device=args.gpu_device,
            seeds=[101],
            num_samples=5,
        )
        s2_rows.extend(ctl_rows)

    # Recompute by_dm2 including ctl_rows for Tag_scrambled gate
    by_dm2_full: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s2_rows:
        by_dm2_full[(r["design_id"], r["eval_mode"])].append(r)

    # Run score_universal_exit_and_cys.py on Top-6 finalists
    exit_cys_by_id: Dict[str, Dict[str, Any]] = {}
    if top6:
        exit_manifest: List[Dict[str, Any]] = []
        for d in top6:
            did = d["design_id"]
            apo1_l = by_dm_s1_all.get((did, "apo1x"), [])
            holo1_l = by_dm_s1_all.get((did, "holo"), [])
            if not holo1_l:
                continue
            b_holo = max(holo1_l, key=lambda r: float(r["ranking_score"]))
            b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"])) if apo1_l else None
            meta = json.loads(Path(d["meta_json"]).read_text())
            parsed = parse_design_pdb(Path(d["file"]))
            c_map = parsed["catcher_res_to_1based"]
            t_map = parsed["tag_res_to_1based"]
            triad_c = [int(x) for x in meta["triad_catcher_res"]]
            cat_tag_r = int(meta["cat_tag_res"])
            chem = str(meta["chemistry"])
            if chem == "MC_4H_std":
                triad_obj = {
                    "lys": ["A", c_map[triad_c[0]]],
                    "asx": ["B", t_map[cat_tag_r]],
                    "acid_base": ["A", c_map[triad_c[1]]],
                }
            else:
                triad_obj = {
                    "lys": ["B", t_map[cat_tag_r]],
                    "asx": ["A", c_map[triad_c[0]]],
                    "acid_base": ["A", c_map[triad_c[1]]],
                }
            exit_manifest.append({
                "id": did,
                "catcher_chain": "A",
                "tag_chain": "B",
                "holo_path": str(Path(b_holo["cif_path"]).parents[1]),
                "apo_path": str(Path(b_apo["cif_path"]).parents[1]) if b_apo else None,
                "af3_chimeric_loop_status": "PASS" if loop_pass_map.get(did, False) else "FAIL",
                "triad": triad_obj,
            })
        if exit_manifest and MTGASE_PREP_PYTHON.exists():
            ec_manifest_p = out_root / "wave4_top6_exit_cys_manifest.json"
            ec_tsv_p = out_root / "wave4_top6_exit_cys.tsv"
            ec_json_p = out_root / "wave4_top6_exit_cys.json"
            ec_manifest_p.write_text(json.dumps(exit_manifest, indent=2) + "\n")
            subprocess.run(
                [
                    str(MTGASE_PREP_PYTHON),
                    str(SCRIPT_DIR / "score_universal_exit_and_cys.py"),
                    "--input-manifest", str(ec_manifest_p),
                    "--out-tsv", str(ec_tsv_p),
                    "--out-json", str(ec_json_p),
                ],
                check=True,
            )
            if ec_json_p.exists():
                for rec_ec in json.loads(ec_json_p.read_text()):
                    exit_cys_by_id[rec_ec["id"]] = rec_ec

    # Re-verify FTO + compile Top-6 summary (cleft, outer beta-edge, Tag_scrambled specificity, exit & S49C)
    top6_summary: List[Dict[str, Any]] = []
    for d in top6:
        did = d["design_id"]
        apo_l = by_dm_s1_all.get((did, "apo1x"), [])
        holo_l = by_dm_s1_all.get((did, "holo"), [])
        scr_l = by_dm2_full.get((did, "tag_scrambled"), [])
        apo_r = max(apo_l, key=lambda r: float(r["ranking_score"])) if apo_l else None

        fto_res = {}
        if apo_r and Path(apo_r["cif_path"]).exists():
            chains_s = parse_mmcif_chains(Path(apo_r["cif_path"]))
            ca_a = _extract_chain_ca(chains_s, "A")
            fto_res = evaluate_two_tier_fto(
                d["catcher_seq"], ca_a, d["tag_seq"], ref_pdb_dir=args.ref_pdb_dir, tm_cap=0.38
            )

        holo_ips_med = float(statistics.median([float(r["ipsae"]) for r in holo_l])) if holo_l else 0.0
        scr_ips_med = float(statistics.median([float(r["ipsae"]) for r in scr_l])) if scr_l else 99.0
        delta_scr = holo_ips_med - scr_ips_med
        scr_pass = (scr_ips_med < 0.30) and (delta_scr >= 0.25)

        top6_summary.append({
            "design_id": did,
            "arm": d["arm"],
            "cleft_qc": cleft_qc_map.get(did, {}),
            "outer_beta_edge_qc": edge_qc_map.get(did, {}),
            "tag_scrambled_qc": {
                "cognate_holo_ipsae_med": round(holo_ips_med, 4),
                "scrambled_ipsae_med": round(scr_ips_med, 4),
                "delta_ipsae": round(delta_scr, 4),
                "specificity_pass": bool(scr_pass),
            },
            "fto_post_af3": fto_res,
            "universal_exit_and_cys": exit_cys_by_id.get(did, {}),
        })

    s2_tsv = out_root / "summary_wave4_stage2_af3.tsv"
    _write_tsv(s2_tsv, s2_rows)
    (out_root / "wave4_top6_summary.json").write_text(json.dumps(top6_summary, indent=2) + "\n")
    (out_root / ".done_wave4_stage2").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} s2_designs={len(survivors)} s2_rows={len(s2_rows)}\n"
    )
    (out_root / ".done_wave4_v40").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"s1_rows={len(s1_rows)} s2_designs={len(survivors)} s2_rows={len(s2_rows)} wall_s={round(time.time()-t0,1)}\n"
    )
    print(f"[Wave-4 Stage 2] COMPLETE ({len(s2_rows)} rows) in {time.time()-t0:.1f}s -> {s2_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
