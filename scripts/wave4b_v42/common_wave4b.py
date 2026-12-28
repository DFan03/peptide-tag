#!/usr/bin/env python3
"""Shared utilities, unified Section 2.1 pre-AF3 QC + FTO (incl. 1UBQ), and constants for Wave-4B v4.2."""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"

for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR), str(R2_CAL_DIR), str(WAVE4_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_af3_controls_r2 import (  # noqa: E402
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
)
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    THREE_TO_ONE,
    extract_chain_sequence_and_ca,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    compute_fast_atom_sasa,
    compute_secondary_structure_summary,
    count_interchain_hbonds,
    evaluate_two_tier_fto,
)

DEFAULT_2B3P_PDB = Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb")
if not DEFAULT_2B3P_PDB.exists():
    local_2b3p = REPO_ROOT / "reference" / "structures" / "2B3P.pdb"
    if local_2b3p.exists():
        DEFAULT_2B3P_PDB = local_2b3p

DEFAULT_REF_PDB_DIR = Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs")
if not DEFAULT_REF_PDB_DIR.exists():
    local_ref = REPO_ROOT / "reference" / "blacklist_pdbs"
    if local_ref.exists():
        DEFAULT_REF_PDB_DIR = local_ref

WT_SFGFP_238 = SFGFP_LOOPA_PREFIX[:-5] + SFGFP_LOOPA_SUFFIX[5:]
assert len(WT_SFGFP_238) == 238 and WT_SFGFP_238[170:175] == "VEDGS"
WT_HALO = HALOTAG7SS_PREFIX[:-6] + HALOTAG7SS_SUFFIX[6:]

# Round 9C Override 4: Verified FTO-Clean, Hygiene-Clean, q_int=+1 Step-0 Candidates
WAVE4B_CANDIDATES: List[Dict[str, Any]] = [
    {
        "template_id": "H1_Ip_QG_v2",
        "seq": "RVSYRVSQGTYEVQVQ",
        "backbone_span": (16, 31),
        "turn_type": "TypeIp_QG",
        "turn_idx0": [7, 8],
        "face_a_idx0": [1, 3, 5, 10, 12, 14],
        "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
        "hotspot_rel_idx0": [3, 5, 10, 12],
        "s1_rel_idx0": list(range(0, 7)),
        "s2_rel_idx0": list(range(9, 16)),
    },
    {
        "template_id": "H2_Ip_EG_v2",
        "seq": "RVSYQVSEGTYRVQVQ",
        "backbone_span": (16, 31),
        "turn_type": "TypeIp_EG",
        "turn_idx0": [7, 8],
        "face_a_idx0": [1, 3, 5, 10, 12, 14],
        "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
        "hotspot_rel_idx0": [3, 5, 10, 12],
        "s1_rel_idx0": list(range(0, 7)),
        "s2_rel_idx0": list(range(9, 16)),
    },
    {
        "template_id": "H3_IIp_GT_v2",
        "seq": "RVSYRVSGTSYEVQVQ",
        "backbone_span": (109, 124),
        "turn_type": "TypeIIp_GT",
        "turn_idx0": [7, 8],
        "face_a_idx0": [1, 3, 5, 10, 12, 14],
        "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
        "hotspot_rel_idx0": [3, 5, 10, 12],
        "s1_rel_idx0": list(range(0, 7)),
        "s2_rel_idx0": list(range(9, 16)),
    },
]

REFERENCE_HAIRPINS_16: Dict[str, str] = {
    "2B3P_16_31": "VELDGDVNGHKFSVRG",
    "2B3P_109_124": "RAEVKFEGDTLVNRIE",
    "1UBQ_1_16": "MQIFVKTLTGKTITLE",
    "1PGB_41_56": "GEWTYDDATKTFTVTE",
}


def count_kabsch_sander_beta_e(res_atoms_list: Sequence[Dict[str, np.ndarray]]) -> Tuple[int, str, int]:
    """Exact Kabsch-Sander antiparallel+parallel beta-bridge E assignment and helix H count on a residue slice."""
    n = len(res_atoms_list)
    if n < 6:
        return 0, "C" * n, 0
    h_pts: Dict[int, np.ndarray] = {}
    for idx in range(1, n):
        r_prev, r_cur = res_atoms_list[idx - 1], res_atoms_list[idx]
        if not ({"C"}.issubset(r_prev) and {"N", "CA"}.issubset(r_cur)):
            continue
        v1 = r_cur["N"] - r_prev["C"]
        v2 = r_cur["N"] - r_cur["CA"]
        u = v1 / max(1e-8, float(np.linalg.norm(v1))) + v2 / max(1e-8, float(np.linalg.norm(v2)))
        nu = float(np.linalg.norm(u))
        if nu > 1e-6:
            h_pts[idx] = r_cur["N"] + 1.01 * (u / nu)

    def _hb(i: int, j: int) -> bool:
        if not (0 <= i < n and 0 <= j < n) or j not in h_pts:
            return False
        if not ({"C", "O"}.issubset(res_atoms_list[i]) and "N" in res_atoms_list[j]):
            return False
        o_i, c_i = res_atoms_list[i]["O"], res_atoms_list[i]["C"]
        n_j, h_j = res_atoms_list[j]["N"], h_pts[j]
        d_on = float(np.linalg.norm(o_i - n_j))
        d_oh = float(np.linalg.norm(o_i - h_j))
        d_ch = float(np.linalg.norm(c_i - h_j))
        d_cn = float(np.linalg.norm(c_i - n_j))
        if min(d_on, d_oh, d_ch, d_cn) < 0.5:
            return False
        return (27.888 * (1.0 / d_on + 1.0 / d_ch - 1.0 / d_oh - 1.0 / d_cn)) < -0.5

    ss = ["C"] * n
    for i in range(n - 4):
        if _hb(i, i + 4):
            for k in range(i + 1, i + 5):
                ss[k] = "H"
    for i in range(n):
        if ss[i] == "H":
            continue
        for j in range(n):
            if abs(i - j) < 3:
                continue
            anti = (_hb(i, j) and _hb(j, i)) or (_hb(i - 1, j + 1) and _hb(j - 1, i + 1))
            para = (_hb(i - 1, j) and _hb(j, i + 1)) or (_hb(j - 1, i) and _hb(i, j + 1))
            if anti or para:
                if ss[i] == "C":
                    ss[i] = "E"
                if ss[j] == "C":
                    ss[j] = "E"
    ss_str = "".join(ss)
    return ss_str.count("E"), ss_str, ss_str.count("H")


def pair_sha1(catcher_seq: str, tag_seq: str) -> str:
    return hashlib.sha1(f"{catcher_seq}:{tag_seq}".encode("utf-8")).hexdigest()[:16]


def compute_ca_rg(ca: np.ndarray) -> float:
    if len(ca) == 0:
        return 99.0
    com = ca.mean(axis=0, keepdims=True)
    return float(np.sqrt(np.mean(np.sum((ca - com) ** 2, axis=-1))))


def count_nca10_ge14(ca: np.ndarray) -> int:
    if len(ca) < 15:
        return 0
    dmat = np.linalg.norm(ca[:, None, :] - ca[None, :, :], axis=-1)
    # Exclude self (distance == 0)
    nbrs = np.sum(dmat <= 10.0, axis=1) - 1
    return int(np.sum(nbrs >= 14))


def count_bad_cn(atoms: List[Dict[str, Any]], chain_id: str) -> int:
    by_r: Dict[int, Dict[str, np.ndarray]] = {}
    for a in atoms:
        if a["chain"] == chain_id and not a["is_het"] and a["atom"] in ("N", "C"):
            by_r.setdefault(int(a["resseq"]), {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
    rnums = sorted(by_r)
    bad = 0
    for r1, r2 in zip(rnums[:-1], rnums[1:]):
        if "C" not in by_r[r1] or "N" not in by_r[r2]:
            bad += 1
            continue
        d = float(np.linalg.norm(by_r[r1]["C"] - by_r[r2]["N"]))
        if d > 1.60 or d < 1.00:
            bad += 1
    return bad


def count_bilateral_tag_contacts(
    atoms: List[Dict[str, Any]],
    catcher_chain: str = "A",
    tag_chain: str = "B",
    cutoff: float = 4.5,
) -> Tuple[int, int]:
    """Count distinct Catcher residues contacting S1 (tag res 1..7) and S2 (tag res 10..16) <= cutoff A."""
    c_by_r: Dict[int, List[np.ndarray]] = {}
    t_s1: List[np.ndarray] = []
    t_s2: List[np.ndarray] = []
    for a in atoms:
        if a["is_het"]:
            continue
        rn = int(a["resseq"])
        xyz = np.asarray(a["xyz"], dtype=np.float64)
        if a["chain"] == catcher_chain:
            c_by_r.setdefault(rn, []).append(xyz)
        elif a["chain"] == tag_chain:
            if 1 <= rn <= 7:
                t_s1.append(xyz)
            elif 10 <= rn <= 16:
                t_s2.append(xyz)
    if not c_by_r or not t_s1 or not t_s2:
        return 0, 0
    p1 = np.asarray(t_s1, dtype=np.float64)
    p2 = np.asarray(t_s2, dtype=np.float64)
    n_s1, n_s2 = 0, 0
    for pts in c_by_r.values():
        arr = np.asarray(pts, dtype=np.float64)
        if float(np.linalg.norm(arr[:, None, :] - p1[None, :, :], axis=-1).min()) <= cutoff:
            n_s1 += 1
        if float(np.linalg.norm(arr[:, None, :] - p2[None, :, :], axis=-1).min()) <= cutoff:
            n_s2 += 1
    return n_s1, n_s2


def score_split_complex_wave4b(
    ab_pdb: Path,
    full_pdb: Path,
    ref_pdb_dir: Path = DEFAULT_REF_PDB_DIR,
    bb_hbs_min: int = 6,
) -> Dict[str, Any]:
    """Unified Section 2.1 pre-AF3 geometry, core, bilateral contact, & FTO (incl. 1UBQ) filter."""
    atoms_full = parse_structure_atoms(full_pdb)
    c_at = [a for a in atoms_full if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms_full if a["chain"] == "B" and not a["is_het"]]
    h_at = [a for a in atoms_full if a["chain"] == "C" and not a["is_het"]]
    l_at = [a for a in atoms_full if a["chain"] == "L" and not a["is_het"]]

    sa_c = compute_fast_atom_sasa(c_at)
    sa_t = compute_fast_atom_sasa(t_at)
    sa_ct = compute_fast_atom_sasa(c_at + t_at)
    tag_bsa_2sided = float(np.sum(sa_c) + np.sum(sa_t) - np.sum(sa_ct))

    sa_h = compute_fast_atom_sasa(h_at)
    sa_ch = compute_fast_atom_sasa(c_at + h_at)
    sfgfp_bsa_1sided = float(np.sum(sa_h) - np.sum(sa_ch[len(c_at) :]))

    sa_l = compute_fast_atom_sasa(l_at)
    sa_cl = compute_fast_atom_sasa(c_at + l_at)
    linker_bsa_1sided = float(np.sum(sa_l) - np.sum(sa_cl[len(c_at) :]))

    c_pts = np.asarray([a["xyz"] for a in c_at], dtype=np.float64)
    h_pts = np.asarray([a["xyz"] for a in h_at], dtype=np.float64)
    d_min_host = float(np.linalg.norm(c_pts[:, None, :] - h_pts[None, :, :], axis=-1).min())

    seq_a, ca_a, _ = extract_chain_sequence_and_ca(atoms_full, "A")
    seq_b, _, _ = extract_chain_sequence_and_ca(atoms_full, "B")
    ss = compute_secondary_structure_summary(atoms_full, "A")
    hbs = count_interchain_hbonds(atoms_full, "A", "B")
    bad_cn = count_bad_cn(atoms_full, "A")
    rg = compute_ca_rg(ca_a)
    ge14 = count_nca10_ge14(ca_a)
    n_s1, n_s2 = count_bilateral_tag_contacts(atoms_full, "A", "B", cutoff=4.5)

    # Full Two-Tier FTO INCLUDING 1UBQ.pdb + explicit 1UBQ global/win30 + blacklist global ID
    fto = evaluate_two_tier_fto(seq_a, ca_a, seq_b, ref_pdb_dir=ref_pdb_dir, tm_cap=0.45)
    ubq_seq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    ubq_global_id = needleman_wunsch_identity(seq_a, ubq_seq)
    ubq_win30_id = max_sliding_window_id(seq_a, ubq_seq, 30)
    blk_global_id = max(needleman_wunsch_identity(seq_a, b) for b in BLACKLIST_CATCHERS.values())

    lc = len(seq_a)
    cys_count = seq_a.count("C")
    fto_strict_ok = (
        fto["fto_pass"]
        and ubq_global_id < 0.25
        and ubq_win30_id < 0.25
        and blk_global_id < 0.30
    )
    hard_invariant_ok = (
        94 <= lc <= 104
        and cys_count == 0
        and bad_cn == 0
        and d_min_host >= 5.0
        and fto_strict_ok
    )
    strict_pass = (
        hard_invariant_ok
        and 11.0 <= rg <= 13.5
        and ge14 >= 35
        and abs(sfgfp_bsa_1sided) < 1e-3
        and 1450.0 <= tag_bsa_2sided <= 2600.0
        and int(hbs["bb_hbs"]) >= bb_hbs_min
        and n_s1 >= 3
        and n_s2 >= 3
    )

    return {
        "ab_pdb": str(ab_pdb),
        "full_pdb": str(full_pdb),
        "catcher_seq": seq_a,
        "tag_seq": seq_b,
        "pair_sha1": pair_sha1(seq_a, seq_b),
        "catcher_len": lc,
        "cys_count": cys_count,
        "bad_cn": bad_cn,
        "rg_A": round(rg, 3),
        "ge14_count": ge14,
        "tag_bsa_2sided": round(tag_bsa_2sided, 1),
        "sfgfp_bsa_1sided": round(sfgfp_bsa_1sided, 2),
        "linker_bsa_1sided": round(linker_bsa_1sided, 2),
        "d_min_sfgfp_heavy_A": round(d_min_host, 2),
        "bb_hbs": int(hbs["bb_hbs"]),
        "total_interchain_hbs": int(hbs["total_interchain_hbs"]),
        "n_contacts_S1": n_s1,
        "n_contacts_S2": n_s2,
        "helix_frac": round(float(ss["helix_frac"]), 3),
        "sheet_frac": round(float(ss["sheet_frac"]), 3),
        "max_sym_tm": fto["catcher_max_sym_tm"],
        "max_sym_tm_target": fto["catcher_max_sym_tm_target"],
        "ubq_global_id": round(ubq_global_id, 4),
        "ubq_win30_id": round(ubq_win30_id, 4),
        "blk_global_id": round(blk_global_id, 4),
        "fto_strict_ok": bool(fto_strict_ok),
        "hard_invariant_ok": bool(hard_invariant_ok),
        "strict_pass": bool(strict_pass),
    }


def run_1ubq_fto_positive_control(ref_pdb_dir: Path = DEFAULT_REF_PDB_DIR) -> Dict[str, Any]:
    """Dry-Test #2: Feed 1UBQ.pdb itself into evaluate_two_tier_fto() and assert rejection."""
    ubq_pdb = ref_pdb_dir / "1UBQ.pdb"
    assert ubq_pdb.exists(), f"Missing 1UBQ.pdb at {ubq_pdb}"
    atoms = parse_structure_atoms(ubq_pdb)
    seq_a, ca_a, _ = extract_chain_sequence_and_ca(atoms, "A")
    res = evaluate_two_tier_fto(
        seq_a,
        ca_a,
        WAVE4B_CANDIDATES[0]["seq"],
        ref_pdb_dir=ref_pdb_dir,
        tm_cap=0.45,
    )
    assert float(res["catcher_max_sym_tm"]) >= 0.98, f"1UBQ self TM too low: {res}"
    assert res["fto_pass"] is False, f"1UBQ erroneously passed FTO! {res}"
    return {
        "ubq_pdb": str(ubq_pdb),
        "ubq_len": len(seq_a),
        "catcher_max_sym_tm": res["catcher_max_sym_tm"],
        "catcher_max_sym_tm_target": res["catcher_max_sym_tm_target"],
        "catcher_max_aln_id": res["catcher_max_aln_id"],
        "fto_pass": res["fto_pass"],
    }


def deduplicate_ranked_candidates(
    rows: List[Dict[str, Any]],
    k: int = 5,
    seen_hashes: Optional[set[str]] = None,
) -> List[Dict[str, Any]]:
    """Select top-k deduplicated candidates by (catcher_seq, tag_seq) SHA-1."""
    if seen_hashes is None:
        seen_hashes = set()
    out: List[Dict[str, Any]] = []
    for r in rows:
        h = r.get("pair_sha1") or pair_sha1(r["catcher_seq"], r["tag_seq"])
        if h in seen_hashes:
            continue
        seen_hashes.add(h)
        out.append(r)
        if len(out) >= k:
            break
    return out
