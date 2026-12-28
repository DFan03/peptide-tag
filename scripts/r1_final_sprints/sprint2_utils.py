#!/usr/bin/env python3
"""
Shared utilities for Round 1 Sprint 2 (`PF01345` `0 cis-Pro` mining + `t5_r8` maturation).
Reuses repo xval_sota / denovo_bakeoff_v21 scorers and enforces all locked §1 & §3 gates.
"""

from __future__ import annotations

import json
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
XVAL_SOTA_DIR = REPO_ROOT / "scripts" / "xval_sota"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"

for _p in (str(XVAL_SOTA_DIR), str(BAKEOFF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    THREE_TO_ONE,
    compute_shrake_rupley_rasa,
    needleman_wunsch_identity,
    parse_structure_atoms,
)

# Exact work environments
MTGASE_PREP_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
PDB2PQR_BIN = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pdb2pqr"
MPNN_PY = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
THERMOMPNN_PY = "<DATA_ROOT>/miniforge3/envs/thermompnn/bin/python"
TORCH_PY = "<DATA_ROOT>/miniforge3/envs/torch/bin/python"
MTGASE_MD_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/python"
RISM_BIN_DIR = "<DATA_ROOT>/miniforge3/envs/mtgase_md/bin"
RISM_XVV_KH = "<DATA_ROOT>/miniforge3/envs/mtgase_md/dat/rism1d/cSPCE/cSPCE_kh.xvv"
SOTA_PYDEPS_PY311 = "<DATA_ROOT>/peptide_tag/_sota_pydeps_py311"
SOTA_PYDEPS_TORCH = "<DATA_ROOT>/peptide_tag/_sota_pydeps_torch"

EXTRA_BLACKLIST_CATCHERS = {
    **BLACKLIST_CATCHERS,
    "5MKC_JoIn_full": (
        "SDQYPQTGTYPDVQTPYQIIKVDGSEKNGQHKALNPNPYERVIPEGTLSKRIYQVNNLDDNQYGIELTVSGKTVYEQKDMADLTEK"
        "KSIENGTITDPMGELIDLQLGTDGRFDPADYTLTANDGSRLENGQAVGGPQNDGGLLKNAKVLYDTTEKRIRVTGLYLGTDEKVTLT"
        "YNVRLNDEFVSNKFYDTNGRTTLHPKEVEQNTVRDFPIPKIRDVR"
    ),
}

# Locked §1.2 / §3.2 Stage 0 & Stage 1 thresholds (FNR <= 0.10 triage cutoffs)
GATE_CUTOFFS = {
    "L_catcher_min": 88,
    "L_catcher_max": 112,
    "L_tag_min": 12,
    "L_tag_max": 16,
    "fto_catcher_max": 0.30,
    "fto_tag_max": 0.45,
    "afdb_triad_rasa_max": 0.05,
    "apolar_lid_contacts_min": 4,
    "camsol_min7_min": -0.53,
    "camsol_intrinsic_min": 0.218,
    "pi_max": 5.68,
    "q74_min": -12.0,
    "q74_max": -2.5,
    "dh_max_neg_patch_max": 580.0,
    "dh_tot_neg_patch_max": 850.0,
    "gnm_cleft_core_ratio_max": 1.224,
    "pmpnn_nll_min": 1.503,
    "kv_vol_6a_nz_max": 2.42,
    "py_polar_intrusion_max": 2.0,
    "holo_mean_triad_rasa_max": 0.05,
    "propka_pka_acid_asp_min": 5.20,
    "propka_pka_acid_glu_min": 6.34,
    "propka_dg_ph74_max": 5.55,
    "thermompnn_d_epi_max": 1.21,
    "thermompnn_add_max": 2.68,
    "rism_nwat_pf01345_max": 0.140,
}

BANNED_METRICS = frozenset({
    "ros_buns_triad_6A",
    "ros_buns_iface",
    "MC_2ns",
    "MC_5ns",
    "MC_full",
})

APOLAR_RES_3 = frozenset({"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "TYR", "PRO"})
NGLYC_RE = re.compile(r"N[^P][ST]")

PKA_NEG = {"D": 3.9, "E": 4.1, "C": 8.3, "Y": 10.1}
PKA_POS = {"K": 10.5, "R": 12.5, "H": 6.0}
CAMSOL_RES = {
    "R": 1.45, "K": 1.35, "D": 1.30, "E": 1.25, "Q": 0.70, "N": 0.65,
    "S": 0.55, "T": 0.45, "H": 0.40, "P": 0.55, "G": 0.30, "A": -0.15,
    "Y": -0.45, "C": -0.35, "M": -0.60, "W": -0.75, "V": -0.95,
    "L": -1.10, "I": -1.20, "F": -1.25,
}


def compute_net_charge(seq: str, ph: float = 7.4) -> float:
    q = 1.0 / (1.0 + 10.0 ** (ph - 8.0)) - 1.0 / (1.0 + 10.0 ** (3.6 - ph))
    for aa in seq:
        if aa in PKA_POS:
            q += 1.0 / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
        elif aa in PKA_NEG:
            q -= 1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    return float(q)


def compute_pi(seq: str) -> float:
    lo, hi = 1.0, 14.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if compute_net_charge(seq, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_camsol_min7(seq: str) -> tuple[float, float]:
    s = seq.strip().upper()
    n = len(s)
    if n == 0:
        return 0.0, 0.0
    raw = [CAMSOL_RES.get(aa, 0.0) for aa in s]
    win7 = [sum(raw[max(0, i - 3) : min(n, i + 4)]) / (min(n, i + 4) - max(0, i - 3)) for i in range(n)]
    return float(sum(win7) / n), float(min(win7))


def has_nglyc_sequon(seq: str) -> bool:
    return bool(NGLYC_RE.search(seq.strip().upper()))


def compute_dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = -1.0 * (p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    n1 = float(np.linalg.norm(b1))
    if n1 < 1e-8:
        return float("nan")
    b1 = b1 / n1
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return float(math.degrees(math.atan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w)))))


def _nw_identity_minlen(seq1: str, seq2: str, gap: int = -3) -> float:
    """Affine-gap local Smith-Waterman identity normalized by min(len(seq1), len(seq2))."""
    s1, s2 = seq1.strip().upper(), seq2.strip().upper()
    n1, n2 = len(s1), len(s2)
    if n1 == 0 or n2 == 0:
        return 0.0
    try:
        from Bio.Align import PairwiseAligner
        aligner = PairwiseAligner()
        aligner.mode = "local"
        aligner.match_score = 2.0
        aligner.mismatch_score = -1.0
        aligner.open_gap_score = -10.0
        aligner.extend_gap_score = -0.5
        aln = next(iter(aligner.align(s1, s2)), None)
        if aln is None:
            return 0.0
        b1, b2 = aln.aligned
        matches = 0
        for (a0, a1), (c0, c1) in zip(b1, b2):
            for k in range(min(a1 - a0, c1 - c0)):
                if s1[a0 + k] == s2[c0 + k]:
                    matches += 1
        return float(matches) / float(min(n1, n2))
    except Exception:
        pass
    # Pure-NumPy local Smith-Waterman fallback (match=+2, mismatch=-1, gap=-3)
    dp = np.zeros((n1 + 1, n2 + 1), dtype=int)
    best_sc, best_i, best_j = 0, 0, 0
    for i in range(1, n1 + 1):
        c1 = s1[i - 1]
        for j in range(1, n2 + 1):
            m = dp[i - 1, j - 1] + (2 if c1 == s2[j - 1] else -1)
            d = dp[i - 1, j] + gap
            ins = dp[i, j - 1] + gap
            v = max(0, m, d, ins)
            dp[i, j] = v
            if v > best_sc:
                best_sc, best_i, best_j = v, i, j
    i, j = best_i, best_j
    matches = 0
    while i > 0 and j > 0 and dp[i, j] > 0:
        if dp[i, j] == dp[i - 1, j - 1] + (2 if s1[i - 1] == s2[j - 1] else -1):
            if s1[i - 1] == s2[j - 1]:
                matches += 1
            i -= 1
            j -= 1
        elif dp[i, j] == dp[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
    return float(matches) / float(min(n1, n2))


def max_20aa_window_identity(query: str, ref: str, win: int = 20) -> float:
    """Max ungapped/local 20-aa sliding-window identity (EP2534484B1 [0039])."""
    q, r = query.strip().upper(), ref.strip().upper()
    nq, nr = len(q), len(r)
    if nq < win or nr < win:
        return _nw_identity_minlen(q, r)
    if q.isascii() and r.isascii():
        qa = np.frombuffer(q.encode("ascii"), dtype=np.uint8)
        ra = np.frombuffer(r.encode("ascii"), dtype=np.uint8)
    else:
        qa = np.fromiter((ord(c) for c in q), dtype=np.uint32, count=nq)
        ra = np.fromiter((ord(c) for c in r), dtype=np.uint32, count=nr)
    eq = qa[:, None] == ra[None, :]
    hq = nq - win + 1
    hr = nr - win + 1
    dtype = np.uint8 if win <= 255 else np.int32
    acc = np.array(eq[:hq, :hr], dtype=dtype, copy=True)
    for k in range(1, win):
        acc += eq[k : k + hq, k : k + hr]
    return float(int(acc.max())) / float(win)


_FTO_CATCHERS_CACHE: dict[str, str] | None = None
_FTO_TAGS_CACHE: dict[str, str] | None = None
_PURE_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")


def _load_unified_fto_db() -> tuple[dict[str, str], dict[str, str]]:
    """Load pure-AA FTO Catcher (>=40 aa) and Tag (7..39 aa) sequences from blacklist + patent JSONs."""
    global _FTO_CATCHERS_CACHE, _FTO_TAGS_CACHE
    if _FTO_CATCHERS_CACHE is not None and _FTO_TAGS_CACHE is not None:
        return _FTO_CATCHERS_CACHE, _FTO_TAGS_CACHE
    cat_merged: dict[str, str] = dict(EXTRA_BLACKLIST_CATCHERS)
    tag_merged: dict[str, str] = dict(BLACKLIST_TAGS)
    fto_dir = REPO_ROOT / "docs" / "fto_patent_audit_2026-12-17"
    for fn in ("spy_patented_seqs.json", "competitor_patented_seqs.json"):
        jp = fto_dir / fn
        if jp.exists():
            try:
                for idx_f, item in enumerate(json.loads(jp.read_text(encoding="utf-8"))):
                    seq = str(item.get("sequence", "")).strip().upper()
                    if not _PURE_AA_RE.fullmatch(seq):
                        continue
                    base_name = str(
                        item.get("name") or item.get("system_name") or item.get("seq_id_no") or f"{fn}_{idx_f}"
                    ).strip()
                    if len(seq) >= 40:
                        name = base_name if base_name not in cat_merged else f"{base_name}_{idx_f}"
                        cat_merged.setdefault(name, seq)
                    elif 7 <= len(seq) < 40:
                        name = base_name if base_name not in tag_merged else f"{base_name}_{idx_f}"
                        tag_merged.setdefault(name, seq)
            except Exception:
                pass
    _FTO_CATCHERS_CACHE = cat_merged
    _FTO_TAGS_CACHE = tag_merged
    return cat_merged, tag_merged


def load_unified_fto_catchers() -> dict[str, str]:
    """Load unified pure-AA FTO Catcher/scaffold sequences."""
    return _load_unified_fto_db()[0]


def load_unified_fto_tags() -> dict[str, str]:
    """Load unified pure-AA FTO Tag sequences."""
    return _load_unified_fto_db()[1]


def compute_fto_identities(catcher_seq: str, tag_seq: str) -> tuple[float, float]:
    fto_catchers, fto_tags = _load_unified_fto_db()
    max_cat = max(_nw_identity_minlen(catcher_seq, b) for b in fto_catchers.values())
    max_tag = max(_nw_identity_minlen(tag_seq, t) for t in fto_tags.values())
    return float(max_cat), float(max_tag)


def check_stage1_pka_chemistry_gate(
    *,
    acid_type: str,
    cat_competent: int,
    d_nz_cg_A: float,
    propka_pka_acid: float,
    propka_dG_pH74_gated: float,
    pkai_pka_acid: float | None = None,
    pkai_plus_dG_pH74_gated: float | None = None,
) -> tuple[bool, str]:
    """
    Chemistry-calibrated Stage 1 pKa gate (§1.2 & §5 S2.2):
      - Lys-Asn / Asp-acid (PF01345): propka_pka_acid >= 5.20 & propka_dG_pH74_gated <= 5.55
        (NEVER hard-kill on raw pkai_pka_acid < 3.52!).
      - Lys-Asp / Glu-acid: propka_pka_acid >= 6.34 & propka_dG_pH74_gated <= 5.55
        (& pkai_pka_acid >= 3.52 if provided).
    """
    if cat_competent != 1 or not math.isfinite(d_nz_cg_A) or d_nz_cg_A > 3.99:
        return False, "INCOMPETENT_OR_DIST_GT_3.99"
    if not (math.isfinite(propka_pka_acid) and math.isfinite(propka_dG_pH74_gated)):
        return False, "NONFINITE_PROPKA"
    if propka_dG_pH74_gated > GATE_CUTOFFS["propka_dg_ph74_max"]:
        return False, f"PROPKA_DG_GT_{GATE_CUTOFFS['propka_dg_ph74_max']}"
    acid_u = acid_type.strip().upper()
    if acid_u in ("ASP", "ASH"):
        if propka_pka_acid < GATE_CUTOFFS["propka_pka_acid_asp_min"]:
            return False, f"ASP_PROPKA_PKA_LT_{GATE_CUTOFFS['propka_pka_acid_asp_min']}"
        if pkai_plus_dG_pH74_gated is not None and math.isfinite(pkai_plus_dG_pH74_gated):
            if pkai_plus_dG_pH74_gated > 12.5:
                return False, "ASP_PKAI_PLUS_DG_GT_12.5"
        return True, "PASS_ASP_ACID"
    # GLU / GLH
    if propka_pka_acid < GATE_CUTOFFS["propka_pka_acid_glu_min"]:
        return False, f"GLU_PROPKA_PKA_LT_{GATE_CUTOFFS['propka_pka_acid_glu_min']}"
    if pkai_pka_acid is not None and math.isfinite(pkai_pka_acid) and pkai_pka_acid < 3.52:
        return False, "GLU_PKAI_PKA_LT_3.52"
    return True, "PASS_GLU_ACID"


def _run_json_subprocess(
    cmd: list[str],
    payload: dict[str, Any],
    *,
    env_extra: dict[str, str] | None = None,
    cwd: str | None = None,
) -> dict[str, Any]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run(
        cmd,
        input=json.dumps(payload),
        text=True,
        capture_output=True,
        env=env,
        cwd=cwd,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Subprocess failed ({cmd[0]}, rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    for ln in reversed(proc.stdout.splitlines()):
        if ln.startswith("JSON_RESULT:"):
            return json.loads(ln[len("JSON_RESULT:"):])
    raise RuntimeError(f"Missing JSON_RESULT in stdout:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")


def run_p3_and_propka_batch(
    tasks: list[dict[str, Any]],
    *,
    workers: int = 16,
    mtgase_prep_py: str = MTGASE_PREP_PY,
    pdb2pqr_bin: str = PDB2PQR_BIN,
) -> dict[str, dict[str, Any]]:
    """
    Run CamSol_min7, CamSol_struct, q7.4/pI, 150 mM Debye-Huckel patch (on `apo_pdb`),
    and PROPKA3 + triad geometry (on `holo_pdb`, if provided) on work CPUs using `mtgase_prep`.
    """
    helper = r"""
import concurrent.futures, json, math, os, subprocess, sys, tempfile, time
from pathlib import Path
import Bio.PDB
import freesasa
import numpy as np
from scipy.spatial import cKDTree

freesasa.setVerbosity(freesasa.nowarnings)
sys.path.insert(0, %r)
from run_p3_solpatch_xval import (
    compute_net_charge, compute_pi, compute_camsol_min7,
    _cluster_patch_areas, _parse_pqr, UNIT_SPHERE_42, VDW_RADII,
    MAX_ASA, PKA_POS, PKA_NEG, THREE_TO_ONE, APOLAR_RES_1,
)
sys.path.insert(0, %r)
from run_p4_pka_mlip_xval import _run_propka_on_pdb, _coupled_dg

PDB2PQR_BIN = %r

def _score_one_inner(t):
    uid = t["uid"]
    apo_pdb = t["apo_pdb"]
    holo_pdb = t.get("holo_pdb")
    cleft_res = set(int(x) for x in t.get("cleft_res", []))
    out = {"uid": uid}

    with tempfile.TemporaryDirectory(prefix="s2_p3_") as td_s:
        td = Path(td_s)
        parser = Bio.PDB.PDBParser(QUIET=True)
        struct = parser.get_structure("a", apo_pdb)
        chain_a = struct[0]["A"]
        fs_struct = freesasa.Structure(apo_pdb)
        fs_res = freesasa.calc(fs_struct)
        res_areas = fs_res.residueAreas().get("A", {})

        res_list = [r for r in chain_a.get_residues() if r.id[0] == " "]
        rnums = [int(r.id[1]) for r in res_list]
        seq_list = [THREE_TO_ONE.get(r.get_resname().strip(), "A") for r in res_list]
        seq = "".join(seq_list)
        n_res = len(seq_list)

        q74 = compute_net_charge(seq, 7.4)
        pi_val = compute_pi(seq)
        camsol_intr, camsol_min7, win7 = compute_camsol_min7(seq)

        res_rasa = {}
        res_ca = {}
        res_total_sasa = {}
        coord_map = {}
        for r in res_list:
            rn = int(r.id[1])
            pts = [np.asarray(a.get_coord(), dtype=np.float64) for a in r.get_atoms() if (a.element or a.get_name()[0]).strip().upper() != "H"]
            res_ca[rn] = np.asarray(r["CA"].get_coord(), dtype=np.float64) if "CA" in r else (np.mean(pts, axis=0) if pts else np.zeros(3))
            for a in r.get_atoms():
                coord_map[(rn, a.get_name().strip())] = np.asarray(a.get_coord(), dtype=np.float64)

        for rn, aa in zip(rnums, seq_list):
            ra = res_areas.get(str(rn))
            res_rasa[rn] = (float(ra.total) / MAX_ASA.get(aa, 180.0)) if ra is not None else 0.0

        atom_records = []
        for idx in range(fs_struct.nAtoms()):
            rn = int(fs_struct.residueNumber(idx))
            rname = fs_struct.residueName(idx).strip()
            an = fs_struct.atomName(idx).strip()
            sa = float(fs_res.atomArea(idx))
            xyz = coord_map.get((rn, an))
            if xyz is None:
                continue
            res_total_sasa[rn] = res_total_sasa.get(rn, 0.0) + sa
            atom_records.append((rn, rname, an, an[0].upper(), xyz, sa))

        ca_arr = np.asarray([res_ca[rn] for rn in rnums], dtype=np.float64)
        dmat = np.linalg.norm(ca_arr[:, None, :] - ca_arr[None, :, :], axis=-1)
        w_e = np.array([
            0.0 if res_rasa[rn] < 0.05 else 1.0 / (1.0 + math.exp(-10.0 * (res_rasa[rn] - 0.30)))
            for rn in rnums
        ], dtype=np.float64)
        res_q74 = np.array([
            (1.0 / (1.0 + 10.0 ** (7.4 - PKA_POS[aa]))) if aa in PKA_POS
            else (-1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - 7.4)) if aa in PKA_NEG else 0.0)
            for aa in seq_list
        ], dtype=np.float64)
        s_intr = np.asarray(win7, dtype=np.float64)
        s_3d = np.zeros(n_res, dtype=np.float64)
        for i in range(n_res):
            w_d = np.maximum(1.0 - dmat[i] / 8.0, 0.0)
            w_eff = w_d * w_e
            denom = float(np.sum(w_eff))
            s_loc = float(np.sum(w_eff * s_intr) / denom) if denom > 1e-8 else 0.0
            mask_16 = (dmat[i] <= 16.0) & (np.arange(n_res) != i)
            q_loc = float(np.sum(res_q74[mask_16] * w_e[mask_16]))
            s_3d[i] = w_e[i] * s_loc + 0.03 * abs(q_loc) * w_e[i]
        hinge = [sv - 0.7 if sv > 0.7 else (sv + 0.7 if sv < -0.7 else 0.0) for sv in s_3d]
        camsol_struct_sp = float(np.mean(hinge))
        surf_mask = np.array([res_rasa[rn] >= 0.05 for rn in rnums], dtype=bool)
        camsol_poor_frac = float(np.mean(s_3d[surf_mask] < -1.0)) if np.any(surf_mask) else 0.0

        pqr_path = td / "apo.pqr"
        subprocess.run(
            [PDB2PQR_BIN, "--ff=PARSE", "--with-ph=7.4", "--titration-state-method=propka", str(apo_pdb), str(pqr_path)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        p_xyz, p_q, p_rad, _ = _parse_pqr(pqr_path)
        if len(p_xyz) == 0:
            return out
        all_tree = cKDTree(p_xyz)
        surf_pts_list, surf_areas_list, surf_cleft_list = [], [], []
        for rn_a, rname_a, an_a, elem_a, xyz_a, sa_a in atom_records:
            if sa_a <= 0.2:
                continue
            r_probe = VDW_RADII.get(elem_a, 1.70) + 1.4
            cand_pts = xyz_a[None, :] + r_probe * UNIT_SPHERE_42
            keep_mask = np.ones(len(cand_pts), dtype=bool)
            for k_i in range(len(cand_pts)):
                for j in all_tree.query_ball_point(cand_pts[k_i], 3.3):
                    if np.linalg.norm(cand_pts[k_i] - p_xyz[j]) < (p_rad[j] + 1.30) - 1e-3:
                        if np.linalg.norm(p_xyz[j] - xyz_a) > 0.35:
                            keep_mask[k_i] = False
                            break
            kept = cand_pts[keep_mask]
            if len(kept) > 0:
                per_pt_a = sa_a / len(kept)
                is_cl = rn_a in cleft_res
                for pt in kept:
                    surf_pts_list.append(pt)
                    surf_areas_list.append(per_pt_a)
                    surf_cleft_list.append(is_cl)
        surf_pts = np.asarray(surf_pts_list, dtype=np.float64)
        surf_areas = np.asarray(surf_areas_list, dtype=np.float64)
        dh_max_neg = dh_tot_neg = dh_max_pos = dh_tot_pos = 0.0
        if len(surf_pts) > 0 and len(p_xyz) > 0:
            dmat_sp = np.maximum(np.linalg.norm(surf_pts[:, None, :] - p_xyz[None, :, :], axis=-1), 1.0)
            phi_dh = np.sum(7.14 * p_q[None, :] * np.exp(-0.127 * dmat_sp) / dmat_sp, axis=1)
            dh_max_neg, dh_tot_neg = _cluster_patch_areas(surf_pts, surf_areas, phi_dh <= -2.0, radius=3.5, min_area=10.0)
            dh_max_pos, dh_tot_pos = _cluster_patch_areas(surf_pts, surf_areas, phi_dh >= 2.0, radius=3.5, min_area=10.0)

        out.update({
            "q74": float(q74),
            "pI": float(pi_val),
            "camsol_intrinsic": float(camsol_intr),
            "camsol_min7": float(camsol_min7),
            "camsol_struct_sp": float(camsol_struct_sp),
            "camsol_struct_poor_frac": float(camsol_poor_frac),
            "dh_max_neg_patch_A2": float(dh_max_neg),
            "dh_tot_neg_patch_A2": float(dh_tot_neg),
            "dh_max_pos_patch_A2": float(dh_max_pos),
            "dh_tot_pos_patch_A2": float(dh_tot_pos),
        })

        if holo_pdb and t.get("lys_chain") and t.get("asx_chain") and t.get("glu_chain"):
            h_struct = parser.get_structure("h", holo_pdb)[0]
            def _ri(ch, idx):
                if ch not in h_struct or int(idx) not in h_struct[ch]:
                    return "UNK", {}
                r = h_struct[ch][int(idx)]
                return r.get_resname().strip().upper(), {a.get_name().strip(): np.asarray(a.get_coord(), dtype=float) for a in r}
            rn_k, ak = _ri(t["lys_chain"], t["lys_idx"])
            rn_a, aa = _ri(t["asx_chain"], t["asx_idx"])
            rn_e, ae = _ri(t["glu_chain"], t["glu_idx"])
            d_nz_cg = float(np.linalg.norm(ak["NZ"] - aa["CG"])) if ("NZ" in ak and "CG" in aa) else float("nan")
            cat_comp = int(rn_k == "LYS" and rn_a in ("ASP", "ASN") and rn_e in ("GLU", "ASP"))
            pk_map = _run_propka_on_pdb(Path(holo_pdb))
            pk_k = pk_map.get((t["lys_chain"], int(t["lys_idx"])), float("nan"))
            pk_e = pk_map.get((t["glu_chain"], int(t["glu_idx"])), float("nan"))
            pk_a = pk_map.get((t["asx_chain"], int(t["asx_idx"])), float("nan"))
            dg74 = _coupled_dg(pk_k, pk_e, 7.4)
            dg55 = _coupled_dg(pk_k, pk_e, 5.5)
            dg80 = _coupled_dg(pk_k, pk_e, 8.0)
            geom_ok = math.isfinite(d_nz_cg) and d_nz_cg <= 5.5
            dg74_gated = dg74 if (cat_comp == 1 and geom_ok and math.isfinite(dg74)) else 99.0
            out.update({
                "acid_type": rn_a,
                "glu_type": rn_e,
                "cat_competent": cat_comp,
                "d_nz_cg_A": d_nz_cg,
                "propka_pka_lys": pk_k,
                "propka_pka_acid": pk_e,
                "propka_pka_asx": pk_a,
                "propka_dG_pH55": dg55,
                "propka_dG_pH74": dg74,
                "propka_dG_pH80": dg80,
                "propka_dG_pH74_gated": dg74_gated,
            })
    return out


def _score_one(t):
    try:
        return _score_one_inner(t)
    except Exception as exc:
        return {"uid": t["uid"], "p3_error": str(exc)}

payload = json.loads(sys.stdin.read())
tasks = payload["tasks"]
workers = min(int(payload["workers"]), max(1, len(tasks)))
res = {}
if workers == 1:
    for t in tasks:
        r = _score_one(t)
        res[r["uid"]] = r
else:
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
        for r in ex.map(_score_one, tasks):
            res[r["uid"]] = r
print("JSON_RESULT:" + json.dumps({"results": res}))
""" % (str(XVAL_SOTA_DIR), str(XVAL_SOTA_DIR), pdb2pqr_bin)
    raw = _run_json_subprocess([mtgase_prep_py, "-c", helper], {"tasks": tasks, "workers": workers})
    return raw["results"]


def run_mpnn_pykv_prody_batch(
    tasks: list[dict[str, Any]],
    *,
    run_mpnn: bool = True,
    run_pykv: bool = True,
    mpnn_py: str = MPNN_PY,
    sota_pydeps_py311: str = SOTA_PYDEPS_PY311,
) -> dict[str, dict[str, Any]]:
    """
    Run ProDy GNM (on `apo_pdb`), ProteinMPNN & SolubleMPNN NLL (on `apo_pdb`),
    and pyKVFinder + py_polar_intrusion_5p5A + holo_mean_triad_rASA (on `holo_pdb`)
    inside the `mpnn` Python 3.11 env with `_sota_pydeps_py311`.
    """
    helper = r"""
import json, math, os, sys, tempfile, time
from pathlib import Path
import Bio.PDB
from Bio.PDB.SASA import ShrakeRupley
import numpy as np
import prody

prody.confProDy(verbosity="none")

MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
POLAR_SC_RES = {"SER", "THR", "TYR", "ASN", "GLN", "HIS", "ASP", "GLU", "LYS", "ARG"}
BB_ATOMS = {"N", "CA", "C", "O", "OXT"}


def _score_one(t):
    try:
        return _score_one_inner(t)
    except Exception as exc:
        return {"uid": t["uid"], "p3_error": str(exc)}

payload = json.loads(sys.stdin.read())
tasks = payload["tasks"]
do_mpnn = bool(payload["run_mpnn"])
do_pykv = bool(payload["run_pykv"])

if do_pykv:
    import pyKVFinder

m_sol = m_pmp = None
if do_mpnn:
    import torch
    torch.set_num_threads(16)
    sys.path.insert(0, "<DATA_ROOT>/pd/tools/LigandMPNN")
    from data_utils import featurize, parse_PDB
    from model_utils import ProteinMPNN
    def _load_mpnn(ckpt, mtype):
        ck = torch.load(ckpt, map_location="cpu")
        m = ProteinMPNN(
            node_features=128, edge_features=128, hidden_dim=128,
            num_encoder_layers=3, num_decoder_layers=3,
            k_neighbors=ck["num_edges"], device="cpu",
            atom_context_num=1, model_type=mtype,
            ligand_mpnn_use_side_chain_context=False,
        )
        m.load_state_dict(ck["model_state_dict"])
        m.eval()
        return m
    m_pmp = _load_mpnn("<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/proteinmpnn_v_48_020.pt", "protein_mpnn")
    m_sol = _load_mpnn("<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt", "soluble_mpnn")

def _mpnn_nll(model, pdb_path, mtype, n_batches=5):
    pdict, *_ = parse_PDB(pdb_path, device="cpu", chains=["A"], parse_all_atoms=False, parse_atoms_with_zero_occupancy=False)
    pdict["chain_mask"] = torch.ones(len(pdict["R_idx"]), dtype=torch.int32)
    fdict = featurize(pdict, cutoff_for_score=8.0, use_atom_context=0, number_of_ligand_atoms=1, model_type=mtype)
    fdict["batch_size"] = n_batches
    fdict["symmetry_residues"] = [[]]
    torch.manual_seed(42)
    fdict["randn"] = torch.randn([n_batches, fdict["mask"].shape[1]], device="cpu")
    with torch.no_grad():
        sd = model.score(fdict, use_sequence=True)
    lp = sd["log_probs"].mean(dim=0).numpy()
    nat = fdict["S"][0].numpy()
    return float(np.mean([-float(lp[i, nat[i]]) for i in range(len(nat))]))

res = {}
with tempfile.TemporaryDirectory(prefix="s2_kv_") as td_s:
    td = Path(td_s)
    for t in tasks:
        uid = t["uid"]
        apo_pdb = t["apo_pdb"]
        cleft_res = set(int(x) for x in t.get("cleft_res", []))
        rec = {"uid": uid}

        # 1. ProDy GNM on apo_pdb
        calphas = prody.parsePDB(apo_pdb, subset="ca")
        rnums = [int(x) for x in calphas.getResnums()]
        cleft_mask = np.array([rn in cleft_res for rn in rnums], dtype=bool)
        gnm = prody.GNM("gnm")
        gnm.buildKirchhoff(calphas, cutoff=10.0)
        gnm.calcModes(n_modes=min(20, max(3, len(rnums) - 2)))
        sqf = np.asarray(prody.calcSqFlucts(gnm), dtype=np.float64)
        cleft_msf = float(np.mean(sqf[cleft_mask])) if np.any(cleft_mask) else float("nan")
        noncleft_msf = float(np.mean(sqf[~cleft_mask])) if np.any(~cleft_mask) else float(np.mean(sqf))
        rec["gnm_cleft_core_ratio"] = (cleft_msf / max(1e-6, noncleft_msf)) if math.isfinite(cleft_msf) else float("nan")
        rec["gnm_mean_sqf"] = float(np.mean(sqf))

        # 2. ProteinMPNN & SolubleMPNN NLL
        if do_mpnn:
            rec["ProteinMPNN_NLL_res"] = _mpnn_nll(m_pmp, apo_pdb, "protein_mpnn")
            rec["SolubleMPNN_NLL_res"] = _mpnn_nll(m_sol, apo_pdb, "soluble_mpnn")

        # 3. pyKVFinder + PyWick (polar intrusion + ShrakeRupley triad rASA) on holo_pdb
        holo_pdb = t.get("holo_pdb")
        if do_pykv and holo_pdb:
            parser = Bio.PDB.PDBParser(QUIET=True)
            model = parser.get_structure("h", holo_pdb)[0]
            sr = ShrakeRupley()
            sr.compute(model, level="R")
            triad_keys = {
                (t["lys_chain"], int(t["lys_idx"])),
                (t["asx_chain"], int(t["asx_idx"])),
                (t["glu_chain"], int(t["glu_idx"])),
            }
            triad_pts, triad_rasas = [], []
            nz_pt = cg_pt = None
            for ch in model:
                cid = ch.id
                for r in ch:
                    rn_i = int(r.id[1])
                    rn_s = r.get_resname().strip().upper()
                    if (cid, rn_i) in triad_keys:
                        triad_rasas.append(float(getattr(r, "sasa", 0.0)) / MAX_ASA.get(rn_s, 200.0))
                        for an in ("NZ", "CG", "OE1", "OE2", "OD1", "OD2", "ND2", "NE2"):
                            if an in r:
                                triad_pts.append(np.asarray(r[an].get_coord(), dtype=float))
                        if (cid, rn_i) == (t["lys_chain"], int(t["lys_idx"])) and "NZ" in r:
                            nz_pt = np.asarray(r["NZ"].get_coord(), dtype=float)
                        if (cid, rn_i) == (t["asx_chain"], int(t["asx_idx"])) and "CG" in r:
                            cg_pt = np.asarray(r["CG"].get_coord(), dtype=float)
            n_polar_all = 0
            if nz_pt is not None and cg_pt is not None:
                for ch in model:
                    cid = ch.id
                    for r in ch:
                        rn_i = int(r.id[1])
                        if (cid, rn_i) in triad_keys:
                            continue
                        rn_s = r.get_resname().strip().upper()
                        if rn_s not in POLAR_SC_RES:
                            continue
                        for a in r:
                            an = a.get_name().strip()
                            if an in BB_ATOMS:
                                continue
                            el = (a.element or an[0]).strip().upper()
                            if el not in ("N", "O"):
                                continue
                            xyz = np.asarray(a.get_coord(), dtype=float)
                            if min(float(np.linalg.norm(xyz - nz_pt)), float(np.linalg.norm(xyz - cg_pt))) <= 5.5:
                                n_polar_all += 1
            center = np.mean(triad_pts, axis=0) if triad_pts else np.zeros(3)
            box_toml = td / f"{uid}_box.toml"
            box_toml.write_text(
                f"[box]\n"
                f"p1 = [{center[0]-10:.3f}, {center[1]-10:.3f}, {center[2]-10:.3f}]\n"
                f"p2 = [{center[0]+10:.3f}, {center[1]-10:.3f}, {center[2]-10:.3f}]\n"
                f"p3 = [{center[0]-10:.3f}, {center[1]+10:.3f}, {center[2]-10:.3f}]\n"
                f"p4 = [{center[0]-10:.3f}, {center[1]-10:.3f}, {center[2]+10:.3f}]\n"
            )
            step = 0.6
            kv_res = pyKVFinder.run_workflow(
                str(holo_pdb), box=str(box_toml), step=step,
                probe_in=1.4, probe_out=4.0, volume_cutoff=5.0,
                include_depth=True, nthreads=1, verbose=False,
            )
            kv_vol_6a = kv_surf_open = 0.0
            if kv_res is not None and kv_res.ncav > 0 and nz_pt is not None:
                atomic = pyKVFinder.read_pdb(str(holo_pdb))
                verts_raw = pyKVFinder.get_vertices_from_file(str(box_toml), atomic, step=step, probe_out=4.0)
                v = np.asarray(verts_raw[0], dtype=float) if isinstance(verts_raw, tuple) else np.asarray(verts_raw, dtype=float)
                idx = np.argwhere(kv_res.cavities >= 2)
                if len(idx) > 0:
                    vx = (v[1] - v[0]) / np.linalg.norm(v[1] - v[0])
                    vy = (v[2] - v[0]) / np.linalg.norm(v[2] - v[0])
                    vz = (v[3] - v[0]) / np.linalg.norm(v[3] - v[0])
                    pts_w = v[0] + idx[:, 0:1] * step * vx + idx[:, 1:2] * step * vy + idx[:, 2:3] * step * vz
                    mask6 = np.linalg.norm(pts_w - nz_pt, axis=1) <= 6.0
                    kv_vol_6a = float(np.sum(mask6)) * (step ** 3)
                    depths_cav = kv_res.depths[kv_res.cavities >= 2]
                    kv_surf_open = float(np.mean(depths_cav[mask6] <= 1.2)) if np.any(mask6) else 0.0
            rec["holo_mean_triad_rASA"] = float(np.mean(triad_rasas)) if triad_rasas else float("nan")
            rec["py_polar_intrusion_5p5A"] = float(n_polar_all)
            rec["kv_vol_6A_nz"] = float(kv_vol_6a)
            rec["kv_surf_open_6A"] = float(kv_surf_open)

        res[uid] = rec

print("JSON_RESULT:" + json.dumps({"results": res}))
"""
    raw = _run_json_subprocess(
        [mpnn_py, "-c", helper],
        {"tasks": tasks, "run_mpnn": run_mpnn, "run_pykv": run_pykv},
        env_extra={"PYTHONPATH": sota_pydeps_py311},
    )
    return raw["results"]


def run_thermompnn_d_zonec_batch(
    pdb_path: str,
    variants: list[dict[str, Any]],
    zone_c_1based: set[int],
    *,
    thermompnn_py: str = THERMOMPNN_PY,
) -> dict[str, dict[str, float]]:
    """
    Run ThermoMPNN (additive) and ThermoMPNN-D (epistatic) on `pdb_path`,
    explicitly masking out any mutations in `zone_c_1based`.
    """
    helper = r"""
import json, os, sys, time, torch, numpy as np
os.environ["CUDA_VISIBLE_DEVICES"] = ""
torch.set_num_threads(16)
tdir = "<DATA_ROOT>/pd/tools/ThermoMPNN-D"
if tdir not in sys.path:
    sys.path.insert(0, tdir)
from omegaconf import OmegaConf
from thermompnn.train_thermompnn import parse_cfg
from thermompnn.trainer.v2_trainer import TransferModelPLv2, TransferModelPLv2Siamese
from thermompnn.ssm_utils import load_pdb, get_dmat
from thermompnn.datasets.dataset_utils import Mutation
from thermompnn.datasets.v2_datasets import tied_featurize_mut
from thermompnn.model.v2_model import _dist, batched_index_select

ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
AA_IDX = {a: i for i, a in enumerate(ALPHABET)}

cfg_local = OmegaConf.load(os.path.join(tdir, "examples/configs/local.yaml"))
cfg_s = parse_cfg(OmegaConf.merge(cfg_local, OmegaConf.load(os.path.join(tdir, "examples/configs/single.yaml"))))
cfg_d = parse_cfg(OmegaConf.merge(cfg_local, OmegaConf.load(os.path.join(tdir, "examples/configs/epistatic.yaml"))))

s_models = [TransferModelPLv2.load_from_checkpoint(os.path.join(tdir, f"model_weights/ThermoMPNN-ens{k}.ckpt"), cfg=cfg_s, map_location="cpu").model.eval() for k in (1, 2, 3)]
d_models = [TransferModelPLv2Siamese.load_from_checkpoint(os.path.join(tdir, f"model_weights/ThermoMPNN-D-ens{k}.ckpt"), cfg=cfg_d, map_location="cpu").model.eval() for k in (1, 2, 3)]


def _score_one(t):
    try:
        return _score_one_inner(t)
    except Exception as exc:
        return {"uid": t["uid"], "p3_error": str(exc)}

payload = json.loads(sys.stdin.read())
pdb_path = payload["pdb_path"]
variants = payload["variants"]
zone_c = set(int(x) for x in payload["zone_c"])

t0 = time.perf_counter()
pdata = load_pdb(pdb_path, ["A"])
dmat = get_dmat(pdata)
pdata["mutation"] = Mutation([0], ["A"], ["A"], [0.0], "")
X, S, mask, lengths, chain_M, chain_encoding_all, residue_idx, *_ = tied_featurize_mut([pdata])
X = torch.nan_to_num(X, nan=0.0)
S_sq = torch.squeeze(S)
S_np = S_sq.numpy()

ddgs = []
with torch.no_grad():
    for m in s_models:
        all_hid, embed, _, _ = m.prot_mpnn(X, S, mask, chain_M, residue_idx, chain_encoding_all)
        h = torch.cat(all_hid[:cfg_s.model.num_final_layers], -1)
        h = torch.squeeze(torch.cat([h, embed], -1), 0)
        h = m.light_attention(torch.unsqueeze(h, -1))
        out = m.ddg_out(h)
        wt = batched_index_select(out, dim=-1, index=S_sq)
        ddgs.append((out - wt.expand(-1, 21)).numpy())
smat = np.mean(ddgs, axis=0)

def _epi_pairs(pairs):
    pos_t = torch.tensor([[p[0], p[3]] for p in pairs], dtype=torch.long)
    mut_t = torch.tensor([[p[2], p[5]] for p in pairs], dtype=torch.long)
    all_preds = []
    with torch.no_grad():
        for m in d_models:
            all_hid, embed, _, mpnn_edges_raw = m.prot_mpnn(X, S, mask, chain_M, residue_idx, chain_encoding_all)
            _, E_idx_base = _dist(X[:, :, 1, :], mask)
            all_hid_c = torch.cat(all_hid[:cfg_d.model.num_final_layers], -1).expand(len(pairs), -1, -1)
            embed_exp = embed.expand(len(pairs), -1, -1)
            mut_embed = m.prot_mpnn.W_s(mut_t).permute(0, 2, 1)
            E_idx = E_idx_base.expand(len(pairs), -1, -1)
            mpnn_edges_v = mpnn_edges_raw.expand(len(pairs), -1, -1, -1)
            edges = []
            for idx_i, idx_j in ((0, 1), (1, 0)):
                pos_a = pos_t[:, idx_i:idx_i+1]
                pos_b = pos_t[:, idx_j:idx_j+1]
                nb = torch.gather(E_idx, 1, pos_a.unsqueeze(-1).expand(-1, 1, E_idx.size(2))).squeeze(1)
                e_a = torch.gather(mpnn_edges_v, 1, pos_a.unsqueeze(-1).unsqueeze(-1).expand(-1, 1, mpnn_edges_v.size(2), mpnn_edges_v.size(3))).squeeze(1)
                match = (nb == pos_b)
                edge = torch.zeros(len(pairs), e_a.size(-1))
                rows, cols = torch.where(match)
                edge[rows] = e_a[rows, cols]
                edges.append(edge)
            mpnn_edges = torch.stack(edges, dim=-1)
            final_embed = []
            for i in range(2):
                cp = pos_t[:, i:i+1]
                gs = torch.gather(all_hid_c, 1, cp.unsqueeze(-1).expand(-1, 1, all_hid_c.size(2))).squeeze(1)
                gq = torch.gather(embed_exp, 1, cp.unsqueeze(-1).expand(-1, 1, embed_exp.size(2))).squeeze(1)
                if cfg_d.model.mutant_embedding:
                    gq = gq - mut_embed[:, :, i]
                ge = torch.cat([gs, gq], -1)
                if cfg_d.model.edges:
                    ge = torch.cat([ge, mpnn_edges[:, :, i]], -1)
                final_embed.append(ge)
            fe = m.light_attention(torch.stack(final_embed, dim=0))
            embAB = torch.cat((fe[0], fe[1]), dim=-1)
            embBA = torch.cat((fe[1], fe[0]), dim=-1)
            out = 0.5 * (m.ddg_out(embAB) + m.ddg_out(embBA)).squeeze(-1)
            all_preds.append(out.numpy())
    return np.mean(all_preds, axis=0).tolist()

res = {}
for v in variants:
    vid = v["id"]
    muts = v["muts"]
    parsed_non_zc = []
    masked_muts = []
    add_sum = 0.0
    for m in muts:
        wt, ch, pos, mt = m[0], m[1], int(m[2:-1]), m[-1]
        p0 = pos - 1
        assert ALPHABET[S_np[p0]] == wt, f"ThermoMPNN mismatch {m} vs {ALPHABET[S_np[p0]]}"
        if pos in zone_c:
            masked_muts.append(m)
            continue
        add_sum += float(smat[p0, AA_IDX[mt]])
        parsed_non_zc.append((p0, AA_IDX[wt], AA_IDX[mt]))

    if len(parsed_non_zc) == 0:
        epi_ddg = 0.0
    elif len(parsed_non_zc) == 1:
        epi_ddg = add_sum
    else:
        pairs = []
        for i in range(len(parsed_non_zc)):
            for j in range(i + 1, len(parsed_non_zc)):
                p1, w1, m1 = parsed_non_zc[i]
                p2, w2, m2 = parsed_non_zc[j]
                if len(parsed_non_zc) == 2 or dmat[p1, p2] <= 8.0:
                    pairs.append((p1, w1, m1, p2, w2, m2))
        if pairs:
            preds = _epi_pairs(pairs)
            epi_ddg = float(preds[0]) if len(parsed_non_zc) == 2 else float(max(preds))
        else:
            epi_ddg = add_sum

    res[vid] = {
        "thermompnn_add_ddg": float(add_sum),
        "thermompnn_d_epi_ddg": float(epi_ddg),
        "n_muts_eval": len(parsed_non_zc),
        "n_muts_zonec_masked": len(masked_muts),
    }

elapsed = time.perf_counter() - t0
print("JSON_RESULT:" + json.dumps({"results": res, "elapsed_sec": elapsed}))
"""
    raw = _run_json_subprocess(
        [thermompnn_py, "-c", helper],
        {"pdb_path": pdb_path, "variants": variants, "zone_c": sorted(zone_c_1based)},
        cwd="<DATA_ROOT>/pd/tools/ThermoMPNN-D",
    )
    return raw["results"]
