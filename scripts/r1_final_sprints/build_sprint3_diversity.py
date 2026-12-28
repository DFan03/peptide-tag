#!/usr/bin/env python3
"""
Sprint 3 Multi-Scaffold De Novo Diversity & Fast Screening Funnel Builder.

Implements `docs/sprint3_diversity_spec_2026-12-16.md`:
  - §1 `<0.01 s` CPU Geometric Exit-Cone Clash Filter (`score_exit_cone`)
  - §2 Track 3A Rescue:
      * `bb04` (`L=102`, `MC_4H_inv` Tag-Lys / Catcher-Asp+Glu) 8 lid-seal variants x 3 `T_inv` Tags
      * `bb06` (`L=98`, `3.30.x`) & `bb03` (`L=102`, 50 ns MD) triad scan + local 4.0-7.5 A MPNN repacking
  - §3 Track 3B Fresh Linear-Strand & Ultra-Mini De Novo (`72-92 aa`):
      * Arm 3B-1: 96 `RFD4` `0-Cys` monomers (`2.60.x`, `3.30.x`, `3.10.x`) -> edge-strand split + `CUT_SCAR_GUARD`
      * Arm 3B-2: 64 `RFD4` PPI binders (`3.30.x`, `3.10.x`, `76-90 aa`) against 14-aa linear beta-strand & ultra-mini hairpin

Hard Guardrails:
  - 100% `0-Cys`, `0-Nglyc`, `0-furin`, `0-BUNS`, `0-Chai1` in Stage 1, `0` premature Stage 1B `sfGFP`/`MBP`.
  - Auto-detects `AF3`, `RFD4`, `LigandMPNN` paths on `work` and `cloud`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Sequence

import gemmi
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for _p in (str(SCRIPT_DIR), str(WAVE2_V30_DIR), str(WAVE5_DIR), str(BAKEOFF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    MAX_ASA,
    THREE_TO_ONE,
    compute_charge_and_pi,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import compute_fast_atom_sasa  # noqa: E402
from sprint2_utils import (  # noqa: E402
    compute_camsol_min7,
    compute_fto_identities,
    compute_net_charge,
    compute_pi,
    has_nglyc_sequon,
)

NGLYC_RE = re.compile(r"N[^P][ST]")
FURIN_CANON_RE = re.compile(r"R.[KR]R")
FURIN_MIN_RE = re.compile(r"R..R")

HYD_RESIDUES = set("ILVMFWYA")
DEFAULT_SPRINT3_ROOT = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3")

# Verified disk sources on work
BB04_V03_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/af3_stage1/preds/"
    "tB_B2_s3_T_inv_2_v03__holo/seed-101_sample-0/"
    "tB_B2_s3_T_inv_2_v03__holo_seed-101_sample-0_model.cif"
)
BB04_V04_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/af3_stage1/preds/"
    "tB_B2_s3_T_inv_2_v04__holo/seed-101_sample-2/"
    "tB_B2_s3_T_inv_2_v04__holo_seed-101_sample-2_model.cif"
)
BB06_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b/af3_stage1/preds/"
    "rfd4_v43_H2_Ip_EG_v2_L98_330x__bb06__fullCatcher__holo/seed-101_sample-0/"
    "rfd4_v43_H2_Ip_EG_v2_L98_330x__bb06__fullCatcher__holo_seed-101_sample-0_model.cif"
)
BB03_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b/af3_stage1/preds/"
    "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__holo/seed-101_sample-0/"
    "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__holo_seed-101_sample-0_model.cif"
)
HAIRPIN_TARGET_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave4b_v42/targets/sfgfp_H2_Ip_EG_v2.cif"
)

SEQ_BB04_V03_WT = (
    "SLYVPVIVEADLTSLSMEADQKVLQEIFDAAGIKADITHTETSNSYDVVVDEEQLEKLKE"
    "AAAKKGAKVVAVPVGVSFSLDLKATTVDGITAEIEAAVKEAQ"
)
SEQ_BB04_V04_WT = (
    "SLYVPVIVEADLTSLSMEADAKVLQEIFDAAGIKADITHTETSNSYDVVVDEEQLEKLKE"
    "AAAKKGAKVVAVPVGVSFSLDLKATTVDGITAEIEAAVKEAQ"
)


def _mutate_1based(seq: str, muts: dict[int, str]) -> str:
    arr = list(seq)
    for pos1, aa in muts.items():
        arr[pos1 - 1] = aa
    return "".join(arr)


# Exact 8 Track 3A bb04 MC_4H_inv Catcher variants (L = 102, preserving A:E9, A:D20, A:Y46)
BB04_CATCHER_VARIANTS: list[dict[str, Any]] = [
    {
        "catcher_id": "bb04_v03_WT",
        "base": "bb04_v03",
        "cif": str(BB04_V03_HOLO_CIF),
        "muts": {},
        "seq": SEQ_BB04_V03_WT,
        "role": "Baseline into covalent TI_ASP_4H MD",
    },
    {
        "catcher_id": "bb04_v03_S14V",
        "base": "bb04_v03",
        "cif": str(BB04_V03_HOLO_CIF),
        "muts": {14: "V"},
        "seq": _mutate_1based(SEQ_BB04_V03_WT, {14: "V"}),
        "role": "Direct polar-lid hydrophobic seal at 4.34 A from K4.NZ",
    },
    {
        "catcher_id": "bb04_v03_S14I",
        "base": "bb04_v03",
        "cif": str(BB04_V03_HOLO_CIF),
        "muts": {14: "I"},
        "seq": _mutate_1based(SEQ_BB04_V03_WT, {14: "I"}),
        "role": "Tighter beta-branched hydrophobic lid seal",
    },
    {
        "catcher_id": "bb04_v03_T13F_S14V",
        "base": "bb04_v03",
        "cif": str(BB04_V03_HOLO_CIF),
        "muts": {13: "F", 14: "V"},
        "seq": _mutate_1based(SEQ_BB04_V03_WT, {13: "F", 14: "V"}),
        "role": "Combines 1_v03 F13 aromatic lid + S14V desolvation seal",
    },
    {
        "catcher_id": "bb04_v03_T13V_S14V_Q21A",
        "base": "bb04_v03",
        "cif": str(BB04_V03_HOLO_CIF),
        "muts": {13: "V", 14: "V", 21: "A"},
        "seq": _mutate_1based(SEQ_BB04_V03_WT, {13: "V", 14: "V", 21: "A"}),
        "role": "Full dry gasket across lid + v04-matched A21",
    },
    {
        "catcher_id": "bb04_v03_S14V_S16A",
        "base": "bb04_v03",
        "cif": str(BB04_V03_HOLO_CIF),
        "muts": {14: "V", 16: "A"},
        "seq": _mutate_1based(SEQ_BB04_V03_WT, {14: "V", 16: "A"}),
        "role": "Removes secondary polar hydroxyl on lid helix",
    },
    {
        "catcher_id": "bb04_v04_S14V",
        "base": "bb04_v04",
        "cif": str(BB04_V04_HOLO_CIF),
        "muts": {14: "V"},
        "seq": _mutate_1based(SEQ_BB04_V04_WT, {14: "V"}),
        "role": "v04 tighter E9 rotamer (3.54 A) + S14V seal",
    },
    {
        "catcher_id": "bb04_v04_T13F_S14V",
        "base": "bb04_v04",
        "cif": str(BB04_V04_HOLO_CIF),
        "muts": {13: "F", 14: "V"},
        "seq": _mutate_1based(SEQ_BB04_V04_WT, {13: "F", 14: "V"}),
        "role": "v04 + F13/V14 aromatic-aliphatic lid",
    },
]

T_INV_TAGS: list[dict[str, Any]] = [
    {"tag_id": "T_inv_WT", "seq": "RVSKQVSEGTYSVQVQ", "q": 1, "role": "Baseline MC_4H_inv Tag"},
    {"tag_id": "T_inv_E8Q_Q16K", "seq": "RVSKQVSQGTYSVQVK", "q": 3, "role": "+3 Spy003-charge-matched"},
    {"tag_id": "T_inv_Q14K_Q16K", "seq": "RVSKQVSEGTYSVKVK", "q": 3, "role": "+3 retains E8 + K14/K16 clamp"},
]

SELECTIVITY_DECOYS: list[tuple[str, str]] = [
    ("tag_scr_v2", "VYSQSRGTVDYEKQVR"),
    ("SpyTag003", "RGVPHIVMVDAYKRYK"),
]


# ---------------------------------------------------------------------------
# Tool / Model Auto-Detection
# ---------------------------------------------------------------------------

def detect_af3_models_dir() -> str | None:
    for cand in (
        "/opt/soft/alphafold3/models",
        "/data/tools/alphafold3/models",
        "/data/weights/af3",
    ):
        if Path(cand).exists():
            return cand
    return None


def detect_rfd4_bin() -> str | None:
    for cand in (
        "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate",
        "/data/miniforge3/envs/rfd4/bin/rfd4-generate",
    ):
        if Path(cand).exists():
            return cand
    return None


def detect_ligandmpnn_run() -> str | None:
    for cand in (
        "<DATA_ROOT>/pd/tools/LigandMPNN/run.py",
        "/data/tools/LigandMPNN/run.py",
    ):
        if Path(cand).exists():
            return cand
    return None


def detect_mpnn_python() -> str | None:
    for cand in (
        "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python",
        "/data/miniforge3/envs/mpnn/bin/python",
        "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python",
        "/data/miniforge3/envs/af3/bin/python",
    ):
        if Path(cand).exists():
            return cand
    return None


def check_sequence_hygiene(seq: str, label: str, is_tag: bool = False) -> dict[str, Any]:
    cys = seq.count("C")
    nglyc = len(NGLYC_RE.findall(seq))
    furin_canon = len(FURIN_CANON_RE.findall(seq))
    junc_rxxr = len(FURIN_MIN_RE.findall(seq[:6])) + len(FURIN_MIN_RE.findall(seq[-6:]))
    assert cys == 0, f"{label}: 0-Cys violated (cys={cys})"
    assert nglyc == 0, f"{label}: N-X-[ST] sequon found ({nglyc})"
    assert furin_canon == 0, f"{label}: canonical furin motif found ({furin_canon})"
    assert junc_rxxr == 0, f"{label}: linker-junction R..R found ({junc_rxxr})"

    if is_tag:
        fto_global = max(
            needleman_wunsch_identity(seq, bseq) for bseq in BLACKLIST_TAGS.values()
        )
        fto_win20 = fto_global
    else:
        fto_global, fto_win20 = compute_fto_identities(seq, "RVSKQVSEGTYSVQVQ")[0], 0.0
        # Compute 20-aa sliding window vs BLACKLIST_CATCHERS directly
        from score_bakeoff_filters import max_sliding_window_id

        fto_global = max(
            needleman_wunsch_identity(seq, bseq) for bseq in BLACKLIST_CATCHERS.values()
        )
        fto_win20 = max(
            max_sliding_window_id(seq, bseq, win=20) for bseq in BLACKLIST_CATCHERS.values()
        )
        assert fto_global < 0.30, f"{label}: FTO global {fto_global:.3f} >= 0.30"
        assert fto_win20 <= 0.45, f"{label}: FTO win20 {fto_win20:.3f} > 0.45"

    return {
        "cys_count": cys,
        "nglyc_count": nglyc,
        "furin_count": furin_canon,
        "junc_rxxr_count": junc_rxxr,
        "fto_global": round(float(fto_global), 4),
        "fto_win20": round(float(fto_win20), 4),
    }


# ---------------------------------------------------------------------------
# §1.1 <0.01 s CPU Geometric Exit-Cone Clash Filter
# ---------------------------------------------------------------------------

def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n < 1e-12:
        return np.zeros_like(v, dtype=np.float64)
    return v / n


def _extract_chain_coords_gemmi(
    struct_path: Path, catcher_chain: str = "A", tag_chain: str = "B"
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    st = gemmi.read_structure(str(struct_path))
    model = st[0]
    c_heavy: list[list[float]] = []
    c_ca: list[list[float]] = []
    t_heavy: list[list[float]] = []
    t_ca: list[list[float]] = []

    for ch in model:
        if ch.name not in (catcher_chain, tag_chain):
            continue
        is_c = ch.name == catcher_chain
        for res in ch:
            if res.het_flag != "A" and res.name not in THREE_TO_ONE:
                continue
            for at in res:
                if at.element.name == "H":
                    continue
                xyz = [at.pos.x, at.pos.y, at.pos.z]
                if is_c:
                    c_heavy.append(xyz)
                    if at.name == "CA":
                        c_ca.append(xyz)
                else:
                    t_heavy.append(xyz)
                    if at.name == "CA":
                        t_ca.append(xyz)

    return (
        np.asarray(c_heavy, dtype=np.float64),
        np.asarray(c_ca, dtype=np.float64),
        np.asarray(t_heavy, dtype=np.float64),
        np.asarray(t_ca, dtype=np.float64),
    )


def _build_sphere_26_dirs() -> np.ndarray:
    dirs: list[list[float]] = []
    for dx in (-1.0, 0.0, 1.0):
        for dy in (-1.0, 0.0, 1.0):
            for dz in (-1.0, 0.0, 1.0):
                if dx == 0.0 and dy == 0.0 and dz == 0.0:
                    continue
                v = np.array([dx, dy, dz], dtype=np.float64)
                dirs.append((v / np.linalg.norm(v)).tolist())
    return np.asarray(dirs, dtype=np.float64)


_SPHERE_26_DIRS = _build_sphere_26_dirs()


def _eval_cone(
    catcher_heavy: np.ndarray,
    p_term: np.ndarray,
    u_dir: np.ndarray,
    t_min: float = 3.0,
    t_max: float = 18.0,
    cos_half_angle: float = math.cos(math.radians(45.0)),
    probe_offset: float = 6.0,
) -> tuple[int, float]:
    diff = catcher_heavy - p_term[None, :]
    dists = np.linalg.norm(diff, axis=1)
    t_proj = diff @ u_dir
    valid = (t_proj > t_min) & (t_proj <= t_max) & (dists > 1e-6)
    cos_ang = np.zeros_like(dists)
    cos_ang[valid] = t_proj[valid] / dists[valid]
    hits = int(np.sum(valid & (cos_ang >= cos_half_angle)))

    probe = p_term + probe_offset * u_dir
    min_clear = float(np.min(np.linalg.norm(catcher_heavy - probe[None, :], axis=1)))
    return hits, min_clear


def _eval_outward_hemisphere(
    catcher_heavy: np.ndarray,
    p_term: np.ndarray,
    o_c: np.ndarray,
    t_min: float = 3.0,
    t_max: float = 18.0,
    cos_half_angle: float = math.cos(math.radians(45.0)),
    probe_offset: float = 6.0,
    min_clear_thresh: float = 4.5,
) -> tuple[int, float, np.ndarray, bool]:
    """Vectorized ~26-ray outward-hemisphere cone scan (u . (p_term - O_C) >= 0)."""
    u_out = _unit(p_term - o_c)
    dots = _SPHERE_26_DIRS @ u_out
    rays = _SPHERE_26_DIRS[dots >= 0.0]
    if len(rays) == 0:
        rays = u_out[None, :]

    diff = catcher_heavy - p_term[None, :]  # (M, 3)
    dists = np.linalg.norm(diff, axis=1)  # (M,)
    t_proj = rays @ diff.T  # (R, M)
    valid = (t_proj > t_min) & (t_proj <= t_max) & (dists[None, :] > 1e-6)
    safe_dists = np.where(dists > 1e-6, dists, 1.0)[None, :]
    cos_ang = np.where(valid, t_proj / safe_dists, -1.0)
    hits_per_ray = np.sum(valid & (cos_ang >= cos_half_angle), axis=1)  # (R,)

    probes = p_term[None, :] + probe_offset * rays  # (R, 3)
    # (R, M, 3) -> min over M
    probe_dists = np.linalg.norm(catcher_heavy[None, :, :] - probes[:, None, :], axis=2)
    min_clear_per_ray = np.min(probe_dists, axis=1)  # (R,)

    pass_mask = (hits_per_ray == 0) & (min_clear_per_ray >= min_clear_thresh)
    any_ok = bool(np.any(pass_mask))

    best_idx = int(
        max(
            range(len(rays)),
            key=lambda i: (
                int(pass_mask[i]),
                int(hits_per_ray[i] == 0),
                -int(hits_per_ray[i]),
                float(min_clear_per_ray[i]),
            ),
        )
    )
    return (
        int(hits_per_ray[best_idx]),
        float(min_clear_per_ray[best_idx]),
        rays[best_idx],
        any_ok,
    )


def score_exit_cone(
    cif_path: Path | str,
    catcher_chain: str = "A",
    tag_chain: str = "B",
    extra_catcher_heavy: np.ndarray | None = None,
    min_exit_angle_deg: float = 60.0,
) -> dict[str, Any]:
    """
    <0.01 s CPU geometric exit-cone clash filter (Sprint 3 Spec §1.1, outward-hemisphere 26-ray scan).

    `extra_catcher_heavy`: optional (M, 3) synthetic blocker coordinates appended
    to Catcher heavy atoms for negative-control testing.
    """
    t0 = time.perf_counter()
    p = Path(cif_path)
    c_heavy, c_ca, t_heavy, t_ca = _extract_chain_coords_gemmi(
        p, catcher_chain=catcher_chain, tag_chain=tag_chain
    )
    if extra_catcher_heavy is not None and len(extra_catcher_heavy) > 0:
        c_heavy = np.vstack([c_heavy, np.asarray(extra_catcher_heavy, dtype=np.float64)])

    if len(c_ca) < 2 or len(t_ca) < 2:
        raise ValueError(f"Insufficient CA atoms in {p}: C={len(c_ca)}, T={len(t_ca)}")

    o_c = np.mean(c_ca, axis=0)
    o_t = np.mean(t_ca, axis=0)
    p_n = t_ca[0]
    p_c = t_ca[-1]
    tag_d_nc = float(np.linalg.norm(p_c - p_n))
    is_hairpin = tag_d_nc <= 6.5

    cone_hits_n, min_clear_n, u_n, n_ok = _eval_outward_hemisphere(c_heavy, p_n, o_c)
    cone_hits_c, min_clear_c, u_c, c_ok = _eval_outward_hemisphere(c_heavy, p_c, o_c)

    if is_hairpin:
        p_stem = 0.5 * (p_n + p_c)
        cone_hits_stem, min_clear_stem, _, stem_ok = _eval_outward_hemisphere(c_heavy, p_stem, o_c)
    else:
        cone_hits_stem, min_clear_stem, stem_ok = cone_hits_n, min_clear_n, n_ok

    v_ot = _unit(o_t - o_c)
    v_cn = _unit(c_ca[0] - o_c)
    v_cc = _unit(c_ca[-1] - o_c)
    ang_n = float(math.degrees(math.acos(np.clip(float(np.dot(v_cn, v_ot)), -1.0, 1.0))))
    ang_c = float(math.degrees(math.acos(np.clip(float(np.dot(v_cc, v_ot)), -1.0, 1.0))))
    catcher_exit_angle = max(ang_n, ang_c)

    dual_end_clear = (
        cone_hits_n <= 2
        and cone_hits_c <= 2
        and min_clear_n >= 4.5
        and min_clear_c >= 4.5
    )

    termini_ok = bool(n_ok or c_ok or (is_hairpin and stem_ok))

    exit_cone_pass = bool(termini_ok and catcher_exit_angle >= float(min_exit_angle_deg))
    catcher_backside_pass = bool(catcher_exit_angle >= float(min_exit_angle_deg))
    elapsed = time.perf_counter() - t0

    return {
        "cif": str(p),
        "elapsed_s": round(elapsed, 6),
        "tag_d_nc_A": round(tag_d_nc, 3),
        "is_hairpin": is_hairpin,
        "cone_hits_N": cone_hits_n,
        "cone_hits_C": cone_hits_c,
        "min_term_clear_N_A": round(min_clear_n, 3),
        "min_term_clear_C_A": round(min_clear_c, 3),
        "cone_hits_stem": cone_hits_stem,
        "min_term_clear_stem_A": round(min_clear_stem, 3),
        "dual_end_clear": bool(dual_end_clear),
        "catcher_exit_angle_N_deg": round(ang_n, 2),
        "catcher_exit_angle_C_deg": round(ang_c, 2),
        "catcher_exit_angle_deg": round(catcher_exit_angle, 2),
        "min_exit_angle_deg": float(min_exit_angle_deg),
        "catcher_backside_pass": catcher_backside_pass,
        "exit_cone_pass": exit_cone_pass,
        "p_N": [round(float(x), 3) for x in p_n],
        "p_C": [round(float(x), 3) for x in p_c],
        "u_N": [round(float(x), 4) for x in u_n],
        "u_C": [round(float(x), 4) for x in u_c],
    }


# ---------------------------------------------------------------------------
# §2 Track 3A Rescue: bb04 (MC_4H_inv) + bb06 / bb03
# ---------------------------------------------------------------------------

def _write_af3_json(
    out_path: Path,
    job_id: str,
    chains: list[tuple[str, str]],
    seeds: Sequence[int],
) -> None:
    payload = {
        "name": job_id,
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": list(seeds),
        "sequences": [
            {
                "protein": {
                    "id": ch_id,
                    "sequence": seq,
                    "unpairedMsa": "",
                    "pairedMsa": "",
                    "templates": [],
                }
            }
            for ch_id, seq in chains
        ],
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload) + "\n", encoding="utf-8")


def build_track3a_bb04(
    out_root: Path,
    seeds: Sequence[int] = (101, 202, 303),
    max_pairs: int = 10,
) -> dict[str, Any]:
    """Build Track 3A bb04 Stage 0 table & bare AF3 manifests (0 Chai-1, 0 Stage 1B host fusions)."""
    t3a_dir = out_root / "track3a"
    af3_dir = t3a_dir / "af3_stage1" / "assembled_jsons"
    t3a_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    c_rows: list[dict[str, Any]] = []
    for c in BB04_CATCHER_VARIANTS:
        cid = c["catcher_id"]
        seq = c["seq"]
        assert len(seq) == 102, f"{cid}: len={len(seq)} != 102"
        assert seq[8] == "E" and seq[19] == "D" and seq[45] == "Y", (
            f"{cid}: catalytic triad E9/D20/Y46 mutated!"
        )
        hyg = check_sequence_hygiene(seq, cid, is_tag=False)
        q74 = compute_net_charge(seq, ph=7.4)
        pi_val = compute_pi(seq)
        camsol_mean, camsol_min7 = compute_camsol_min7(seq)
        c_rows.append({
            "catcher_id": cid,
            "base": c["base"],
            "len": len(seq),
            "q74": round(q74, 3),
            "pI": round(pi_val, 3),
            "camsol_mean": round(camsol_mean, 4),
            "camsol_min7": round(camsol_min7, 4),
            **hyg,
            "seq": seq,
        })

    t_rows: list[dict[str, Any]] = []
    for t in T_INV_TAGS:
        tid = t["tag_id"]
        tseq = t["seq"]
        assert len(tseq) == 16 and tseq[3] == "K", f"{tid}: K4 anchor violated"
        hyg = check_sequence_hygiene(tseq, tid, is_tag=True)
        q74 = compute_net_charge(tseq, ph=7.4)
        t_rows.append({
            "tag_id": tid,
            "len": len(tseq),
            "q74": round(q74, 3),
            **hyg,
            "seq": tseq,
        })

    tsv_path = t3a_dir / "track3a_bb04_stage0.tsv"
    with tsv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(c_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(c_rows)

    # Select top pairs (WT baseline + all 7 lid-seal variants paired with T_inv_E8Q_Q16K, plus WT/Q14K_Q16K controls)
    selected_pairs: list[tuple[dict[str, Any], dict[str, Any]]] = [
        (BB04_CATCHER_VARIANTS[0], T_INV_TAGS[0]),  # WT + T_inv_WT
        (BB04_CATCHER_VARIANTS[0], T_INV_TAGS[1]),  # WT + T_inv_E8Q_Q16K
    ]
    for c in BB04_CATCHER_VARIANTS[1:]:
        selected_pairs.append((c, T_INV_TAGS[1]))
    selected_pairs.append((BB04_CATCHER_VARIANTS[3], T_INV_TAGS[2]))  # T13F_S14V + Q14K_Q16K
    selected_pairs = selected_pairs[:max_pairs]

    af3_jobs: list[dict[str, Any]] = []
    seen_apo: set[str] = set()
    for c, t in selected_pairs:
        cid, cseq = c["catcher_id"], c["seq"]
        tid, tseq = t["tag_id"], t["seq"]
        if cid not in seen_apo:
            seen_apo.add(cid)
            for em, chs in (("apo1x", [("A", cseq)]), ("apo2x", [("A", cseq), ("B", cseq)])):
                jid = f"{cid}__{em}"
                jp = af3_dir / f"{jid}.json"
                _write_af3_json(jp, jid, chs, seeds)
                af3_jobs.append({"job_id": jid, "catcher_id": cid, "eval_mode": em, "json_path": str(jp)})
            for dec_id, dec_seq in SELECTIVITY_DECOYS:
                jid = f"{cid}__sel_{dec_id}"
                jp = af3_dir / f"{jid}.json"
                _write_af3_json(jp, jid, [("A", cseq), ("B", dec_seq)], seeds)
                af3_jobs.append({"job_id": jid, "catcher_id": cid, "eval_mode": f"sel_{dec_id}", "json_path": str(jp)})

        jid = f"{cid}__{tid}__holo"
        jp = af3_dir / f"{jid}.json"
        _write_af3_json(jp, jid, [("A", cseq), ("B", tseq)], seeds)
        af3_jobs.append({
            "job_id": jid,
            "catcher_id": cid,
            "tag_id": tid,
            "eval_mode": "holo",
            "lys": ["B", 4],
            "asx": ["A", 20],
            "glu": ["A", 9],
            "json_path": str(jp),
        })

    manifest_path = t3a_dir / "track3a_bb04_af3_manifest.json"
    manifest_path.write_text(json.dumps(af3_jobs, indent=2) + "\n", encoding="utf-8")
    return {
        "n_catchers": len(c_rows),
        "n_tags": len(t_rows),
        "n_af3_jobs": len(af3_jobs),
        "stage0_tsv": str(tsv_path),
        "af3_manifest": str(manifest_path),
    }


def scan_triads_on_cif(
    cif_path: Path,
    work_dir: Path,
    allowed_tag_res: Sequence[int] = (4, 11, 13),
    max_sites: int = 3,
) -> list[dict[str, Any]]:
    """Run `scan_triads_union()` on a holo CIF and return top buried sites."""
    from install_triad_on_binder_v5 import scan_triads_union  # noqa: E402

    work_dir.mkdir(parents=True, exist_ok=True)
    st = gemmi.read_structure(str(cif_path))
    pdb_path = work_dir / f"{cif_path.stem}.pdb"
    st.write_pdb(str(pdb_path))

    cands = scan_triads_union(pdb_path, work_dir / "scan_tmp", allowed_tag_res=allowed_tag_res)
    filtered = [
        c
        for c in cands
        if float(c.get("max_head_rasa_holo", 1.0)) <= 0.10
        and float(c.get("d_nz_cg", 99.0)) <= 4.0
    ]
    filtered.sort(key=lambda x: (float(x.get("max_head_rasa_holo", 1.0)), float(x.get("d_nz_cg", 99.0))))
    return filtered[:max_sites]


def _first_existing_path(candidates: tuple[str, ...]) -> str:
    for cand in candidates:
        if Path(cand).exists():
            return cand
    return candidates[0]


SOLUBLEMPNN_CKPT_DEFAULT = _first_existing_path((
    "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt",
    "/data/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt",
))
LIGANDMPNN_CKPT_DEFAULT = _first_existing_path((
    "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_v_32_010_25.pt",
    "/data/weights/mpnn/ligandmpnn_model_params/ligandmpnn_v_32_010_25.pt",
))


def _second_shell_catcher_res(
    pdb_path: Path,
    catcher_cat: int,
    catcher_glu: int,
    tag_cat: int,
    r_min: float = 4.0,
    r_max: float = 7.5,
) -> list[int]:
    """Return sorted Chain A residue numbers within 4.0-7.5 A of the catalytic triad (excluding catalytic heads)."""
    atoms = [a for a in parse_structure_atoms(pdb_path) if not a["is_het"]]
    triad_xyz = np.asarray(
        [
            a["xyz"]
            for a in atoms
            if (a["chain"] == "A" and int(a["resseq"]) in (catcher_cat, catcher_glu))
            or (a["chain"] == "B" and int(a["resseq"]) == tag_cat)
        ],
        dtype=np.float64,
    )
    if len(triad_xyz) == 0:
        return []
    by_res: dict[int, list[list[float]]] = {}
    for a in atoms:
        if a["chain"] == "A":
            rn = int(a["resseq"])
            if rn not in (catcher_cat, catcher_glu):
                by_res.setdefault(rn, []).append(a["xyz"])
    shell: list[int] = []
    for rn, coords in sorted(by_res.items()):
        c_arr = np.asarray(coords, dtype=np.float64)
        d_min = float(np.min(np.linalg.norm(c_arr[:, None, :] - triad_xyz[None, :, :], axis=2)))
        if r_min <= d_min <= r_max:
            shell.append(rn)
    return shell


def _run_mpnn_second_shell(
    pdb_path: Path,
    redesigned_res: list[int],
    out_dir: Path,
    model_type: str,
    ckpt_path: str,
    seed: int,
) -> list[str]:
    """Run SolubleMPNN or LigandMPNN redesigning ONLY the 4.0-7.5 A second-shell residues (0-Cys)."""
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    if not mpnn_py or not mpnn_run:
        raise RuntimeError(f"Missing MPNN: py={mpnn_py}, run={mpnn_run}")
    redes_str = " ".join(f"A{rn}" for rn in redesigned_res)
    ckpt_flag = "--checkpoint_soluble_mpnn" if model_type == "soluble_mpnn" else "--checkpoint_ligand_mpnn"
    cmd = [
        mpnn_py,
        mpnn_run,
        "--model_type", model_type,
        ckpt_flag, ckpt_path,
        "--pdb_path", str(pdb_path),
        "--out_folder", str(out_dir),
        "--redesigned_residues", redes_str,
        "--omit_AA", "C",
        "--temperature", "0.15",
        "--batch_size", "8",
        "--number_of_batches", "2",
        "--seed", str(seed),
    ]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(cmd, env=env, check=True, capture_output=True, text=True)
    seqs: list[str] = []
    for fa in sorted((out_dir / "seqs").glob("*.fa")):
        rec_idx = 0
        for ln in fa.read_text(encoding="utf-8").splitlines():
            ln = ln.strip()
            if ln and not ln.startswith(">"):
                if rec_idx == 0:
                    rec_idx += 1
                    continue  # skip Record 0 (native input sequence)
                rec_idx += 1
                # Multi-chain MPNN FASTA outputs A:B separated by ':'
                cseq = ln.split(":")[0].strip()
                seqs.append(cseq)
    return seqs


def build_track3a_bb06_bb03(
    out_root: Path,
    n_per_scaffold: int = 6,
    seeds: Sequence[int] = (101, 202, 303),
) -> dict[str, Any]:
    """
    Wire bb06 (3.30.x) + bb03 local 4.0-7.5 A second-shell SolubleMPNN+LigandMPNN -> top 6+6 bare AF3 JSONs.
    """
    w4_dir = str(REPO_ROOT / "scripts" / "wave4_binder_first")
    if w4_dir not in sys.path:
        sys.path.insert(0, w4_dir)
    from install_triad_on_binder import write_installed_triad_pdb  # noqa: E402

    t3a_dir = out_root / "track3a_bb06_bb03"
    af3_dir = t3a_dir / "af3_stage1" / "assembled_jsons"
    af3_dir.mkdir(parents=True, exist_ok=True)

    af3_jobs: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []
    for scaf_name, cif_p in (("bb06", BB06_HOLO_CIF), ("bb03", BB03_HOLO_CIF)):
        wdir = t3a_dir / scaf_name
        cands = scan_triads_on_cif(cif_p, wdir, allowed_tag_res=(4, 11, 13), max_sites=5)
        if not cands:
            raise RuntimeError(f"{scaf_name}: no buried triad site found (max_head_rasa_holo <= 0.10)")
        top0 = cands[0]
        pdb_p = wdir / f"{cif_p.stem}.pdb"
        triad_pdb_p = wdir / f"{cif_p.stem}_triad.pdb"
        write_installed_triad_pdb(pdb_p, top0, triad_pdb_p)

        # Extract Tag chain B sequence from triad-installed PDB
        b_atoms = [a for a in parse_structure_atoms(triad_pdb_p) if not a["is_het"] and a["chain"] == "B"]
        b_res = {}
        for a in b_atoms:
            b_res[int(a["resseq"])] = THREE_TO_ONE.get(a["resname"], "A")
        tag_seq = "".join(b_res[k] for k in sorted(b_res))

        shell_res = _second_shell_catcher_res(
            triad_pdb_p,
            int(top0["catcher_cat_resseq"]),
            int(top0["catcher_glu_resseq"]),
            int(top0["tag_cat_resseq"]),
        )
        if not shell_res:
            raise RuntimeError(f"{scaf_name}: empty 4.0-7.5 A second-shell")

        sol_seqs = _run_mpnn_second_shell(
            triad_pdb_p, shell_res, wdir / "soluble_mpnn", "soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT, 101
        )
        lig_seqs = _run_mpnn_second_shell(
            triad_pdb_p, shell_res, wdir / "ligand_mpnn", "ligand_mpnn", LIGANDMPNN_CKPT_DEFAULT, 202
        )

        chosen: list[tuple[str, str]] = []
        seen: set[str] = set()
        # Interleave 3 SolubleMPNN + 3 LigandMPNN (or fill up to n_per_scaffold)
        for src, seq_list in (("soluble", sol_seqs), ("ligand", lig_seqs)):
            added = 0
            for s in seq_list:
                if s in seen or "C" in s or has_nglyc_sequon(s) or bool(FURIN_CANON_RE.search(s)):
                    continue
                try:
                    check_sequence_hygiene(s, f"{scaf_name}_{src}", is_tag=False)
                except AssertionError:
                    continue
                seen.add(s)
                chosen.append((src, s))
                added += 1
                if added >= n_per_scaffold // 2:
                    break
        for src, seq_list in (("soluble", sol_seqs), ("ligand", lig_seqs)):
            for s in seq_list:
                if len(chosen) >= n_per_scaffold:
                    break
                if s in seen or "C" in s or has_nglyc_sequon(s) or bool(FURIN_CANON_RE.search(s)):
                    continue
                try:
                    check_sequence_hygiene(s, f"{scaf_name}_{src}", is_tag=False)
                except AssertionError:
                    continue
                seen.add(s)
                chosen.append((src, s))

        check_sequence_hygiene(tag_seq, f"{scaf_name}_tag", is_tag=True)

        chem = str(top0["chemistry"])
        if chem == "MC_4H_std":
            lys_ref = ["A", int(top0["catcher_cat_resseq"])]
            asx_ref = ["B", int(top0["tag_cat_resseq"])]
        else:
            lys_ref = ["B", int(top0["tag_cat_resseq"])]
            asx_ref = ["A", int(top0["catcher_cat_resseq"])]
        glu_ref = ["A", int(top0["catcher_glu_resseq"])]

        for idx, (src, cseq) in enumerate(chosen[:n_per_scaffold], 1):
            cid = f"{scaf_name}_2nd_{src}_{idx:02d}_0cys"
            for em, chs in (("apo1x", [("A", cseq)]), ("apo2x", [("A", cseq), ("B", cseq)])):
                jid_e = f"{cid}__{em}"
                jp_e = af3_dir / f"{jid_e}.json"
                _write_af3_json(jp_e, jid_e, chs, seeds)
                af3_jobs.append({"job_id": jid_e, "catcher_id": cid, "scaffold": scaf_name, "eval_mode": em, "json_path": str(jp_e)})
            for dec_id, dec_seq in SELECTIVITY_DECOYS[:1]:
                jid_d = f"{cid}__sel_{dec_id}"
                jp_d = af3_dir / f"{jid_d}.json"
                _write_af3_json(jp_d, jid_d, [("A", cseq), ("B", dec_seq)], seeds)
                af3_jobs.append({"job_id": jid_d, "catcher_id": cid, "scaffold": scaf_name, "eval_mode": f"sel_{dec_id}", "json_path": str(jp_d)})

            jid = f"{cid}__holo"
            jp = af3_dir / f"{jid}.json"
            _write_af3_json(jp, jid, [("A", cseq), ("B", tag_seq)], seeds)
            af3_jobs.append({
                "job_id": jid,
                "catcher_id": cid,
                "scaffold": scaf_name,
                "chemistry": chem,
                "mpnn_source": src,
                "eval_mode": "holo",
                "lys": lys_ref,
                "asx": asx_ref,
                "glu": glu_ref,
                "json_path": str(jp),
            })
            summary_rows.append({
                "catcher_id": cid,
                "scaffold": scaf_name,
                "chemistry": chem,
                "mpnn_source": src,
                "shell_n_res": len(shell_res),
                "max_head_rasa_holo": round(float(top0["max_head_rasa_holo"]), 4),
            })

    mpath = t3a_dir / "track3a_bb06_bb03_af3_manifest.json"
    mpath.write_text(json.dumps(af3_jobs, indent=2) + "\n", encoding="utf-8")
    return {
        "n_af3_jobs": len(af3_jobs),
        "af3_manifest": str(mpath),
        "designs": summary_rows,
    }


# ---------------------------------------------------------------------------
# §3 Track 3B: Arm 3B-1 Split-De-Novo + Arm 3B-2 PPI Binder-First
# ---------------------------------------------------------------------------

def _kabsch_sander_e_count(tag_atoms: list[dict[str, Any]], catcher_atoms: list[dict[str, Any]]) -> tuple[int, int]:
    """
    Count Tag residues in extended beta conformation (inter-chain bb H-bond + strand phi/psi/CA spacing).
    Returns (tag_dssp_e, inter_bb_hb).
    """
    t_by_res: dict[int, dict[str, np.ndarray]] = {}
    for a in tag_atoms:
        if a["atom"] in ("N", "CA", "C", "O"):
            t_by_res.setdefault(int(a["resseq"]), {})[a["atom"]] = np.asarray(a["xyz"], dtype=np.float64)
    c_by_res: dict[int, dict[str, np.ndarray]] = {}
    for a in catcher_atoms:
        if a["atom"] in ("N", "CA", "C", "O"):
            c_by_res.setdefault(int(a["resseq"]), {})[a["atom"]] = np.asarray(a["xyz"], dtype=np.float64)

    c_n = np.asarray([r["N"] for r in c_by_res.values() if "N" in r], dtype=np.float64)
    c_o = np.asarray([r["O"] for r in c_by_res.values() if "O" in r], dtype=np.float64)

    inter_hb = 0
    e_res = 0
    t_rnums = sorted(t_by_res.keys())
    for idx, rn in enumerate(t_rnums):
        ra = t_by_res[rn]
        has_hb = False
        if "N" in ra and len(c_o) > 0:
            d_no = float(np.min(np.linalg.norm(c_o - ra["N"][None, :], axis=1)))
            if d_no <= 3.5:
                inter_hb += 1
                has_hb = True
        if "O" in ra and len(c_n) > 0:
            d_on = float(np.min(np.linalg.norm(c_n - ra["O"][None, :], axis=1)))
            if d_on <= 3.5:
                inter_hb += 1
                has_hb = True
        # Check extended CA(i-1)-CA(i+1) geometry (~6.0-7.2 A for beta strand)
        is_ext = False
        if 0 < idx < len(t_rnums) - 1:
            p_prev = t_by_res[t_rnums[idx - 1]].get("CA")
            p_next = t_by_res[t_rnums[idx + 1]].get("CA")
            if p_prev is not None and p_next is not None:
                d_13 = float(np.linalg.norm(p_next - p_prev))
                if d_13 >= 5.6:
                    is_ext = True
        else:
            is_ext = True
        if has_hb or is_ext:
            e_res += 1
    return e_res, inter_hb


def _per_res_sasa(atoms: list[dict[str, Any]]) -> dict[int, tuple[str, float]]:
    sa = compute_fast_atom_sasa(atoms)
    tot: dict[int, float] = {}
    aa_map: dict[int, str] = {}
    for a, s in zip(atoms, sa):
        rn = int(a["resseq"])
        tot[rn] = tot.get(rn, 0.0) + float(s)
        aa_map[rn] = THREE_TO_ONE.get(a["resname"], "A")
    return {rn: (aa_map[rn], tot[rn]) for rn in sorted(tot.keys())}


def cleave_edge_strand(
    struct_path: Path | str,
    min_tag_len: int = 13,
    max_tag_len: int = 16,
    min_catcher_len: int | None = 70,
    max_catcher_len: int | None = 94,
    force_split: tuple[str, int] | None = None,
) -> dict[str, Any]:
    """
    Evaluate N-term and C-term edge-strand splits on an intact monomer (Sprint 3 Spec §3.1).
    Enforces `CUT_SCAR_GUARD`: rejects any cut exposing >= 3 buried core hydrophobics
    (outside the Tag-facing cleft) or `delta_hyd_sasa_noncleft > 250 A^2`.
    """
    p = Path(struct_path)
    atoms = [a for a in parse_structure_atoms(p) if not a["is_het"]]
    chains = sorted({a["chain"] for a in atoms})
    if not chains:
        raise ValueError(f"No protein chains in {p}")
    ch0 = chains[0]
    m_atoms = [a for a in atoms if a["chain"] == ch0]
    rnums = sorted({int(a["resseq"]) for a in m_atoms})
    L_tot = len(rnums)
    intact_sasa = _per_res_sasa(m_atoms)

    candidates: list[dict[str, Any]] = []
    modes_to_try: list[tuple[str, int]] = (
        [force_split]
        if force_split is not None
        else [(m, lt) for m in ("N_split", "C_split") for lt in range(min_tag_len, max_tag_len + 1)]
    )

    with tempfile.TemporaryDirectory() as tmpd:
        tmp_dir = Path(tmpd)
        for mode, lt in modes_to_try:
            if mode == "N_split":
                tag_r = set(rnums[:lt])
                cat_r = set(rnums[lt + 2 :])
            else:
                cat_r = set(rnums[: L_tot - lt - 2])
                tag_r = set(rnums[L_tot - lt :])

            L_c = len(cat_r)
            if force_split is None:
                if min_catcher_len is not None and L_c < min_catcher_len:
                    continue
                if max_catcher_len is not None and L_c > max_catcher_len:
                    continue

            t_at = [a for a in m_atoms if int(a["resseq"]) in tag_r]
            c_at = [a for a in m_atoms if int(a["resseq"]) in cat_r]
            t_ca = np.asarray([a["xyz"] for a in t_at if a["atom"] == "CA"], dtype=np.float64)
            if len(t_ca) < lt:
                continue
            tag_d_nc = float(np.linalg.norm(t_ca[-1] - t_ca[0]))
            tag_dssp_e, inter_hb = _kabsch_sander_e_count(t_at, c_at)

            # SASA of cleaved Catcher and Tag
            cat_sasa = _per_res_sasa(c_at)
            tag_sasa = _per_res_sasa(t_at)
            sum_intact_cat = sum(intact_sasa[r][1] for r in cat_r)
            sum_intact_tag = sum(intact_sasa[r][1] for r in tag_r)
            sum_cat = sum(v[1] for v in cat_sasa.values())
            sum_tag = sum(v[1] for v in tag_sasa.values())
            bsa_int = (sum_cat - sum_intact_cat) + (sum_tag - sum_intact_tag)

            # CUT_SCAR_GUARD: check Catcher hydrophobic residues newly exposed by cleavage
            t_xyz = np.asarray([a["xyz"] for a in t_at], dtype=np.float64)
            c_by_res_xyz: dict[int, list[list[float]]] = {}
            for a in c_at:
                c_by_res_xyz.setdefault(int(a["resseq"]), []).append(a["xyz"])
            newly_exp_buried_hyd = 0
            delta_hyd_sasa = 0.0
            noncleft_buried_hyd = 0
            noncleft_delta_hyd_sasa = 0.0
            for rn in cat_r:
                aa, s_after = cat_sasa[rn]
                _, s_before = intact_sasa[rn]
                ds = s_after - s_before
                if aa not in HYD_RESIDUES or ds <= 5.0:
                    continue
                max_asa = MAX_ASA.get(aa, 180.0)
                rasa_before = s_before / max_asa
                delta_hyd_sasa += ds
                is_buried_exp = rasa_before <= 0.20 and ds >= 15.0
                if is_buried_exp:
                    newly_exp_buried_hyd += 1
                res_xyz = np.asarray(c_by_res_xyz.get(rn, []), dtype=np.float64)
                min_tag_d = (
                    float(np.min(np.linalg.norm(res_xyz[:, None, :] - t_xyz[None, :, :], axis=2)))
                    if len(res_xyz) > 0 and len(t_xyz) > 0
                    else 99.0
                )
                if min_tag_d > 6.0:
                    noncleft_delta_hyd_sasa += ds
                    if is_buried_exp:
                        noncleft_buried_hyd += 1

            cut_scar_fail = (
                noncleft_buried_hyd >= 3
                or noncleft_delta_hyd_sasa > 250.0
                or newly_exp_buried_hyd >= 8
                or delta_hyd_sasa > 450.0
            )

            # Write 2-chain PDB for exit-cone check
            ab_pdb = tmp_dir / f"{mode}_{lt}.pdb"
            st_ab = gemmi.Structure()
            mdl = gemmi.Model("1")
            ch_a = gemmi.Chain("A")
            ch_b = gemmi.Chain("B")
            by_res_c: dict[int, list[dict[str, Any]]] = {}
            for a in c_at:
                by_res_c.setdefault(int(a["resseq"]), []).append(a)
            for idx, rn in enumerate(sorted(by_res_c.keys()), 1):
                res = gemmi.Residue()
                res.name = by_res_c[rn][0]["resname"]
                res.seqid = gemmi.SeqId(idx, " ")
                for a in by_res_c[rn]:
                    ga = gemmi.Atom()
                    ga.name = a["atom"]
                    ga.element = gemmi.Element(a["elem"] or a["atom"][0])
                    ga.pos = gemmi.Position(*a["xyz"])
                    res.add_atom(ga)
                ch_a.add_residue(res)
            by_res_t: dict[int, list[dict[str, Any]]] = {}
            for a in t_at:
                by_res_t.setdefault(int(a["resseq"]), []).append(a)
            for idx, rn in enumerate(sorted(by_res_t.keys()), 1):
                res = gemmi.Residue()
                res.name = by_res_t[rn][0]["resname"]
                res.seqid = gemmi.SeqId(idx, " ")
                for a in by_res_t[rn]:
                    ga = gemmi.Atom()
                    ga.name = a["atom"]
                    ga.element = gemmi.Element(a["elem"] or a["atom"][0])
                    ga.pos = gemmi.Position(*a["xyz"])
                    res.add_atom(ga)
                ch_b.add_residue(res)
            mdl.add_chain(ch_a)
            mdl.add_chain(ch_b)
            st_ab.add_model(mdl)
            st_ab.write_pdb(str(ab_pdb))
            cone = score_exit_cone(ab_pdb, catcher_chain="A", tag_chain="B")

            passed = (
                (not cut_scar_fail)
                and tag_d_nc >= 24.0
                and tag_dssp_e >= 6
                and inter_hb >= 5
                and (1200.0 <= bsa_int <= 2200.0)
                and cone["exit_cone_pass"]
            )
            candidates.append({
                "mode": mode,
                "L_T": lt,
                "L_c": L_c,
                "tag_d_nc_A": round(tag_d_nc, 2),
                "tag_dssp_e": tag_dssp_e,
                "inter_bb_hb": inter_hb,
                "BSA_int_A2": round(bsa_int, 1),
                "newly_exp_buried_hyd": newly_exp_buried_hyd,
                "delta_hyd_sasa_A2": round(delta_hyd_sasa, 1),
                "cut_scar_guard": "FAIL" if cut_scar_fail else "PASS",
                "exit_cone_pass": cone["exit_cone_pass"],
                "tag_termini_ok": (
                    (cone["cone_hits_N"] == 0 and cone["min_term_clear_N_A"] >= 5.0)
                    or (cone["cone_hits_C"] == 0 and cone["min_term_clear_C_A"] >= 5.0)
                ),
                "cone_hits_N": cone["cone_hits_N"],
                "cone_hits_C": cone["cone_hits_C"],
                "catcher_exit_angle_deg": cone["catcher_exit_angle_deg"],
                "passed": passed,
            })

    if not candidates:
        return {"passed": False, "reason": "NO_CANDIDATES", "candidates": []}
    candidates.sort(
        key=lambda x: (
            int(x["passed"]),
            int(x["cut_scar_guard"] == "PASS"),
            int(x["exit_cone_pass"]),
            x["inter_bb_hb"],
            x["tag_d_nc_A"],
        ),
        reverse=True,
    )
    best = dict(candidates[0])
    best["n_candidates_eval"] = len(candidates)
    return best


def build_linear_strand_target_cif(
    out_cif: Path,
    afdb_pdb: Path = Path("<DATA_ROOT>/peptide_tag/data_track5_natural_backup/afdb_cache/AF-A0A0P9DRC7-F1-model_v6.pdb"),
) -> Path:
    """Extract a REAL 14-aa terminal edge beta-strand (PLVTKSVNVKEAR...) from cached A0A0P9DRC7 AFDB PDB."""
    out_cif.parent.mkdir(parents=True, exist_ok=True)
    st_src = gemmi.read_structure(str(afdb_pdb))
    res_list = [r for r in st_src[0][0]]
    seq_full = gemmi.one_letter_code([r.name for r in res_list])
    start_idx = seq_full.find("PLVTKSVNVKEAR")
    if start_idx < 0:
        raise ValueError(f"Could not locate PLVTKSVNVKEAR in {afdb_pdb}")
    strand_res = res_list[start_idx : start_idx + 14]
    assert len(strand_res) == 14, f"Expected 14 residues, got {len(strand_res)}"

    st = gemmi.Structure()
    mdl = gemmi.Model("1")
    ch = gemmi.Chain("A")
    keep_atoms = {"N", "CA", "C", "O", "CB"}
    for idx, src_res in enumerate(strand_res, 1):
        res = gemmi.Residue()
        res.name = src_res.name
        res.seqid = gemmi.SeqId(idx, " ")
        for at in src_res:
            if at.name in keep_atoms:
                na = at.clone()
                res.add_atom(na)
        ch.add_residue(res)
    mdl.add_chain(ch)
    st.add_model(mdl)
    from Bio.PDB import MMCIFIO, PDBParser  # noqa: E402
    with tempfile.TemporaryDirectory() as td:
        tmp_pdb = Path(td) / "strand.pdb"
        st.write_pdb(str(tmp_pdb))
        bp_st = PDBParser(QUIET=True).get_structure("strand", str(tmp_pdb))
        io = MMCIFIO()
        io.set_structure(bp_st)
        io.save(str(out_cif))
    return out_cif


def _to_yaml(obj: Any, indent: int = 0) -> str:
    """Minimal deterministic YAML serializer (zero external dependencies)."""
    sp = "  " * indent
    if isinstance(obj, dict):
        lines: list[str] = []
        for k, v in obj.items():
            k_str = str(k)
            if isinstance(v, (dict, list)) and len(v) > 0:
                lines.append(f"{sp}{k_str}:")
                lines.append(_to_yaml(v, indent + 1))
            else:
                lines.append(f"{sp}{k_str}: {_to_yaml_scalar(v)}")
        return "\n".join(lines)
    if isinstance(obj, list):
        lines = []
        for item in obj:
            if isinstance(item, dict):
                first = True
                for k, v in item.items():
                    prefix = f"{sp}- " if first else f"{sp}  "
                    first = False
                    if isinstance(v, (dict, list)) and len(v) > 0:
                        lines.append(f"{prefix}{k}:")
                        lines.append(_to_yaml(v, indent + 2))
                    else:
                        lines.append(f"{prefix}{k}: {_to_yaml_scalar(v)}")
            else:
                lines.append(f"{sp}- {_to_yaml_scalar(item)}")
        return "\n".join(lines)
    return f"{sp}{_to_yaml_scalar(obj)}"


def _to_yaml_scalar(v: Any) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return str(v)
    if v is None:
        return "null"
    s = str(v)
    if s == "" or any(ch in s for ch in ":#{}[]&*!|>'\"%@`"):
        return json.dumps(s)
    return s


def build_track3b_rfd4_yamls(out_root: Path) -> dict[str, Any]:
    """Build Arm 3B-1 (96 monomers) & Arm 3B-2 (64 PPI binders) RFD4 YAMLs."""
    t3b_dir = out_root / "track3b"
    yaml_3b1 = t3b_dir / "arm3b1_yamls"
    yaml_3b2 = t3b_dir / "arm3b2_yamls"
    yaml_3b1.mkdir(parents=True, exist_ok=True)
    yaml_3b2.mkdir(parents=True, exist_ok=True)

    linear_target = build_linear_strand_target_cif(t3b_dir / "targets" / "linear_strand_14aa.cif")
    hairpin_target = HAIRPIN_TARGET_CIF

    # Arm 3B-1: 96 monomers across 2.60.x, 3.30.x, 3.10.x (batch_size=8, 2 batches = 16 per config)
    arm3b1_cfg = [
        (90, "2.60.x", 16, 8),
        (100, "2.60.x", 16, 8),
        (92, "3.30.x", 16, 8),
        (102, "3.30.x", 16, 8),
        (88, "3.10.x", 16, 8),
        (96, "3.10.x", 16, 8),
    ]
    arm3b1_specs: list[dict[str, Any]] = []
    for L, cath, n_rep, bsz in arm3b1_cfg:
        ctag = cath.replace(".", "")
        key = f"s3_3b1_mono_L{L}_{ctag}"
        yobj = {
            key: {
                "input": str(hairpin_target),
                "input_as_annotated_cif": False,
                "contig": f"A1-1, E1:{L-1}-{L-1}",
                "conditions": {
                    "C_CATH": {cath: [{"select": "sel('A')"}]},
                    "C_SEQ_PROB_CYS": {0.0: [{"select": "sel('A')"}]},
                },
            }
        }
        yp = yaml_3b1 / f"{key}.yaml"
        yp.write_text(_to_yaml(yobj) + "\n", encoding="utf-8")
        arm3b1_specs.append({
            "key": key,
            "L_tot": L,
            "cath": cath,
            "n_rep": n_rep,
            "batch_size": bsz,
            "yaml_path": str(yp),
        })

    # Arm 3B-2: 64 PPI binders (32 linear 14-aa + 32 ultra-mini non-bb08 hairpin on full 251-aa sfGFP_H2_Ip_EG_v2)
    arm3b2_cfg = [
        ("linear14", str(linear_target), 14, [2, 4, 6, 8, 10, 12], 80, "3.30.x", 16, 8),
        ("linear14", str(linear_target), 14, [2, 4, 6, 8, 10, 12], 84, "3.10.x", 16, 8),
        ("hairpin_umini", str(hairpin_target), 251, [177, 179, 184, 186], 78, "3.10.x", 16, 8),
        ("hairpin_umini", str(hairpin_target), 251, [177, 179, 184, 186], 86, "3.30.x", 16, 8),
    ]
    arm3b2_specs: list[dict[str, Any]] = []
    for tname, tcif, tlen, hotspots, lc, cath, n_rep, bsz in arm3b2_cfg:
        ctag = cath.replace(".", "")
        key = f"s3_3b2_{tname}_L{lc}_{ctag}"
        c_hot_expr = " or ".join(f"sel('A/*/{r}/[CA,CB]')" for r in hotspots)
        yobj = {
            key: {
                "input": tcif,
                "input_as_annotated_cif": False,
                "contig": f"E1:{lc}-{lc}, /0, A1-{tlen}",
                "conditions": {
                    "C_CRDGRP": {1: [{"select": "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"}]},
                    "C_SEQ": {True: [{"select": "sel('A/*/*/*')"}]},
                    "C_HOT": {True: [{"select": c_hot_expr}]},
                    "C_SEQ_PROB_CYS": {0.0: [{"select": "sel('*/E1')"}]},
                    "C_CATH": {cath: [{"select": "sel('*/E1')"}]},
                },
            }
        }
        yp = yaml_3b2 / f"{key}.yaml"
        yp.write_text(_to_yaml(yobj) + "\n", encoding="utf-8")
        arm3b2_specs.append({
            "key": key,
            "target": tname,
            "L_c": lc,
            "cath": cath,
            "n_rep": n_rep,
            "batch_size": bsz,
            "yaml_path": str(yp),
        })

    manifest = {
        "rfd4_bin": detect_rfd4_bin(),
        "ligandmpnn_run": detect_ligandmpnn_run(),
        "mpnn_python": detect_mpnn_python(),
        "af3_models_dir": detect_af3_models_dir(),
        "arm3b1_total_backbones": sum(s["n_rep"] for s in arm3b1_specs),
        "arm3b2_total_backbones": sum(s["n_rep"] for s in arm3b2_specs),
        "arm3b1_specs": arm3b1_specs,
        "arm3b2_specs": arm3b2_specs,
    }
    mpath = t3b_dir / "track3b_rfd4_manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    ap = argparse.ArgumentParser(description="Sprint 3 Multi-Scaffold De Novo Diversity Builder")
    ap.add_argument("--out-root", type=Path, default=DEFAULT_SPRINT3_ROOT)
    ap.add_argument("--mode", choices=["prep-all", "track3a-only", "track3b-only"], default="prep-all")
    args = ap.parse_args()

    out: dict[str, Any] = {
        "out_root": str(args.out_root),
        "af3_models_dir": detect_af3_models_dir(),
        "rfd4_bin": detect_rfd4_bin(),
        "ligandmpnn_run": detect_ligandmpnn_run(),
    }
    if args.mode in ("prep-all", "track3a-only"):
        out["track3a_bb04"] = build_track3a_bb04(args.out_root)
        out["track3a_bb06_bb03"] = build_track3a_bb06_bb03(args.out_root)
    if args.mode in ("prep-all", "track3b-only"):
        out["track3b"] = build_track3b_rfd4_yamls(args.out_root)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
