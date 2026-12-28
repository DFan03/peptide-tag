#!/usr/bin/env python3
"""Wave-12A Pre-AF3 Harvest (v3.0, single-source-of-truth config/gates_v3_0_locked.yaml).

Version-controlled successor to run_wave12b2_preaf3.py:
  - Uses config/gates_v3_0_locked.yaml (pre_af3_harvest + hard_hygiene) via scripts/v3_gates.py
  - Refuses to start with uncommitted edits to config/gates_v3_0_locked.yaml unless --allow-dirty-gates
  - Stamps gates_version + gates_sha256 on all outputs and manifests
  - Caps max_seqs_per_parent_backbone (2) and target_af3_batch_cap (240)
  - Ranks candidates by balanced composite feasibility (not raw min(ros_dG))
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import multiprocessing as mp
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from typing import Any

for _env_k in (
    "OMP_NUM_THREADS",
    "OPENMM_CPU_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_env_k, "1")

LOCAL_SCRIPT_DIR = Path(__file__).resolve().parent
LOCAL_SCRIPTS_DIR = LOCAL_SCRIPT_DIR.parent
DATA_SCRIPTS_DIR = Path("<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints")
for _p in reversed((
    str(LOCAL_SCRIPT_DIR),
    str(LOCAL_SCRIPTS_DIR),
    str(DATA_SCRIPTS_DIR),
    "<DATA_ROOT>/peptide_tag/scripts/xval_optionA",
    "<DATA_ROOT>/peptide_tag/scripts/r2_calibration",
)):
    while _p in sys.path:
        sys.path.remove(_p)
    sys.path.insert(0, _p)

import numpy as np

from v3_gates import (
    assert_gates_yaml_clean,
    eval_pre_af3_harvest_v3,
    load_gates_v3,
    stamp_gates_metadata,
)
from apo_backbone_filter import evaluate_apo_backbone_anchor

DEFAULT_OUT = Path("<DATA_ROOT>/peptide_tag/runs/wave12a_preaf3_v3_2026-12-21")
ALLOWED_LC = frozenset(range(92, 109))
ALLOWED_SS = frozenset(("alpha_beta", "all_alpha"))
DISTAL_POLAR_OMIT = "VILFYWMCH"
TINY_CAVITY_AA = frozenset(("A", "G", "S"))
HYD_RUN_AA = frozenset("VILMFYW")
CHARGED_RES = frozenset(("ASP", "GLU", "LYS", "ARG", "HIS"))
BACKBONE_ATOMS = frozenset(("N", "CA", "C", "O", "OXT"))
KD_HYDROPATHY = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


def _net_charge(s: str) -> float:
    return sum(1 for a in s if a in "KR") + 0.1 * sum(1 for a in s if a == "H") - sum(1 for a in s if a in "DE") - 0.2


def has_tiny_cavity_after_asx(tseq: str, idx_d: int) -> bool:
    """True if Tag residues B(idx_d+1) and B(idx_d+2) (e.g. B9, B10) are BOTH in {A,G,S}."""
    seq = str(tseq or "").strip().upper()
    if idx_d < 1 or idx_d + 1 >= len(seq):
        return False
    return (seq[idx_d] in TINY_CAVITY_AA) and (seq[idx_d + 1] in TINY_CAVITY_AA)


def strip_hydrogens_pdb(src_pdb: Path, dst_pdb: Path) -> int:
    """Strip hydrogens with gemmi.remove_hydrogens() and fail closed if any H atoms remain."""
    import gemmi

    if not src_pdb.is_file():
        raise FileNotFoundError(f"Cannot strip hydrogens; missing PDB: {src_pdb}")
    st = gemmi.read_structure(str(src_pdb))
    st.remove_hydrogens()
    st.write_pdb(str(dst_pdb))
    st_chk = gemmi.read_structure(str(dst_pdb))
    h_count = sum(
        1 for m in st_chk for ch in m for res in ch for a in res if a.element.name == "H"
    )
    if h_count != 0:
        raise RuntimeError(f"Hydrogen strip failed closed: {h_count} H atoms remain in {dst_pdb}")
    return h_count


def build_apo_holo_tied_pdb(src_pdb: Path, dst_pdb: Path, shift_x: float = 200.0) -> dict[str, Any]:
    """Create [Holo(A+B) + Apo(C)] PDB with Chain C translated +shift_x A along X."""
    import gemmi

    if not src_pdb.is_file():
        raise FileNotFoundError(f"Missing source PDB for Apo+Holo tying: {src_pdb}")
    st = gemmi.read_structure(str(src_pdb))
    if len(st) == 0:
        raise ValueError(f"Empty structure: {src_pdb}")
    model = st[0]
    chain_names = [c.name for c in model]
    if "A" not in chain_names or "B" not in chain_names:
        raise ValueError(f"Expected chains A and B in {src_pdb}, found {chain_names}")
    if "C" in chain_names:
        model.remove_chain("C")

    ch_c = model["A"].clone()
    ch_c.name = "C"
    for res in ch_c:
        for atom in res:
            atom.pos = gemmi.Position(atom.pos.x + float(shift_x), atom.pos.y, atom.pos.z)
    model.add_chain(ch_c)

    ab_pts = np.asarray(
        [[a.pos.x, a.pos.y, a.pos.z] for cid in ("A", "B") for r in model[cid] for a in r if a.element.name != "H"],
        dtype=float,
    )
    c_pts = np.asarray(
        [[a.pos.x, a.pos.y, a.pos.z] for r in model["C"] for a in r if a.element.name != "H"],
        dtype=float,
    )
    min_cross_dist = float(np.linalg.norm(ab_pts[:, None, :] - c_pts[None, :, :], axis=-1).min())
    if min_cross_dist < 100.0:
        raise RuntimeError(f"Apo chain C too close to Holo A+B: min_dist={min_cross_dist:.2f} A")

    st.write_pdb(str(dst_pdb))
    res_a = [r for r in model["A"] if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
    res_c = [r for r in model["C"] if gemmi.find_tabulated_residue(r.name).is_amino_acid()]
    if len(res_a) != len(res_c):
        raise RuntimeError(f"Apo/Holo chain length mismatch: A={len(res_a)} vs C={len(res_c)}")
    res_nums_a = [int(r.seqid.num) for r in res_a]
    res_nums_c = [int(r.seqid.num) for r in res_c]
    if res_nums_a != res_nums_c:
        raise RuntimeError("Apo/Holo residue numbering mismatch between chains A and C")
    return {"n_chain_a": len(res_a), "res_nums": res_nums_a, "min_cross_dist_A": round(min_cross_dist, 2)}


def build_symmetry_args(res_nums: list[int], weight: float = 0.5) -> tuple[str, str]:
    """Build LigandMPNN --symmetry_residues and --symmetry_weights tying A<r> == C<r>."""
    sym_res = "|".join(f"A{r},C{r}" for r in res_nums)
    sym_w = "|".join(f"{weight},{weight}" for _ in res_nums)
    return sym_res, sym_w


def duplicate_chain_a_to_c_map(in_map: dict[str, Any]) -> dict[str, Any]:
    """Copy every per-residue entry 'A<n>' identically to 'C<n>' for Apo+Holo tied MPNN."""
    out = dict(in_map)
    for k, v in in_map.items():
        if k.startswith("A"):
            ck = "C" + k[1:]
            out[ck] = dict(v) if isinstance(v, dict) else v
    return out


def _parse_mpnn_seqs_v2(
    seqs_dir: Path,
    uid: str,
    idx_d: int = 8,
    fixed_gly_pos: int | None = None,
) -> list[tuple[int, float, str, str, float, float]]:
    """Pilot v2 FASTA parser respecting v3.0 `use_qC_x_qT_hard_gate: false`.

    Preserves all valid sequence hygiene checks (0-Cys, N-glycan, furin, no NG,
    reactive Asp at idx_d, no DG/DS, S+T < 35%, FTO) without the retired legacy
    `qC * qT < 0` steer hard-kill that would wipe out asymmetric-flank Tags.
    """
    from build_wave7_af3_manifest import CONF_RE, FURIN_CANON_RE, check_sequence_hygiene, compute_fto_identities, compute_net_charge, has_nglyc_sequon

    seq_cands: list[tuple[int, float, str, str, float, float]] = []
    i0 = idx_d - 1
    for fa in sorted(seqs_dir.glob("*.fa")):
        lines = [ln.strip() for ln in fa.read_text(encoding="utf-8").splitlines() if ln.strip()]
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


def verify_tied_mpnn_seqs(seqs_dir: Path) -> tuple[int, int]:
    """Assert 100% Chain A == Chain C identity across every designed FASTA record."""
    n_matched = 0
    n_total = 0
    for fa in sorted(seqs_dir.glob("*.fa")):
        lines = [ln.strip() for ln in fa.read_text(encoding="utf-8").splitlines() if ln.strip()]
        rec_i = 0
        for ln in lines:
            if ln.startswith(">"):
                continue
            if rec_i == 0:
                rec_i += 1
                continue
            rec_i += 1
            parts = ln.split(":")
            if len(parts) < 3:
                raise RuntimeError(f"Expected 3 chains (A:B:C) in tied MPNN output {fa}, got {len(parts)}")
            n_total += 1
            c_holo = parts[0].strip()
            c_apo = parts[2].strip()
            if c_holo == c_apo:
                n_matched += 1
            else:
                raise RuntimeError(f"Tied MPNN mismatch A!=C in {fa} rec {rec_i-1}: lenA={len(c_holo)} lenC={len(c_apo)}")
    if n_total == 0:
        raise RuntimeError(f"No designed FASTA records found in {seqs_dir}")
    return n_matched, n_total


def check_tag_hydrophobicity(
    tseq: str,
    *,
    max_contig_hyd_hard: int = 5,
    max_contig_hyd_pos_gravy: int = 4,
    pos_gravy_cutoff: float = 0.0,
    max_gravy: float = 0.50,
) -> tuple[bool, list[str], dict[str, Any]]:
    """Reject Tags with >=5 contiguous VILMFYW residues, (>=4 and GRAVY > 0.0), or Kyte-Doolittle GRAVY > +0.50."""
    seq = str(tseq or "").strip().upper()
    if not seq:
        return False, ["EMPTY_TAG"], {"max_hyd_run": 0, "longest_hyd_motif": "", "gravy": float("nan")}
    cur_run = 0
    max_run = 0
    cur_start = 0
    best_motif = ""
    for i, aa in enumerate(seq):
        if aa in HYD_RUN_AA:
            if cur_run == 0:
                cur_start = i
            cur_run += 1
            if cur_run > max_run:
                max_run = cur_run
                best_motif = seq[cur_start : i + 1]
        else:
            cur_run = 0
    gravy = sum(KD_HYDROPATHY.get(aa, 0.0) for aa in seq) / len(seq)
    fails: list[str] = []
    if max_run >= max_contig_hyd_hard:
        fails.append(f"TAG_CONTIG_HYD:{best_motif}")
    elif max_run >= max_contig_hyd_pos_gravy and gravy > pos_gravy_cutoff:
        fails.append(f"TAG_CONTIG_HYD_POS_GRAVY:{best_motif}:{gravy:.3f}")
    if gravy > max_gravy:
        fails.append(f"TAG_GRAVY:{gravy:.3f}")
    return len(fails) == 0, fails, {
        "max_hyd_run": max_run,
        "longest_hyd_motif": best_motif,
        "gravy": round(gravy, 4),
    }


def count_nontriad_charged_within_4a(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
) -> int:
    """Count non-triad ionizable (D/E/K/R/H) sidechain heavy (N/O/S) atoms within 4.0 A of triad reactive atoms."""
    import gemmi

    st = gemmi.read_structure(str(pdb_p))[0]
    rk = st["A"][idx_k - 1]
    re_res = st["A"][idx_e - 1]
    rd = st["B"][idx_d - 1]
    tri_pts = np.array(
        [
            [r[an][0].pos.x, r[an][0].pos.y, r[an][0].pos.z]
            for r, anames in ((rk, ("NZ",)), (re_res, ("OE1", "OE2", "OD1", "OD2")), (rd, ("OD1", "OD2", "ND2")))
            for an in anames
            if an in r
        ],
        dtype=float,
    )
    if len(tri_pts) == 0:
        return 999
    hits = 0
    for ch_id, skip_set in (("A", {idx_k, idx_e}), ("B", {idx_d})):
        for i, r in enumerate(st[ch_id], 1):
            if i in skip_set or r.name not in CHARGED_RES:
                continue
            for a in r:
                if a.name in BACKBONE_ATOMS or a.element.name not in {"N", "O", "S"}:
                    continue
                pt = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                if float(np.min(np.linalg.norm(tri_pts - pt[None, :], axis=-1))) < 4.0:
                    hits += 1
    return hits


def _collect_previously_resurfaced_uids() -> set[str]:
    """Exclude backbone UIDs already polar-resurfaced in earlier sibling/resurface runs."""
    seen: set[str] = set()
    for pat in (
        "<DATA_ROOT>/peptide_tag/runs/wave11a*/all_scored*.json",
        "<DATA_ROOT>/peptide_tag/runs/wave11c*/all_scored*.json",
        "<DATA_ROOT>/peptide_tag/runs/wave12b1*/all_scored*.json",
    ):
        for jp in Path("/").glob(pat.lstrip("/")):
            data = json.loads(jp.read_text(encoding="utf-8"))
            if isinstance(data, list):
                for r in data:
                    if isinstance(r, dict):
                        for k in ("uid", "fold", "parent_uid"):
                            if r.get(k):
                                seen.add(str(r[k]))
    return seen


def _fast_aa_sheet_hb(pdb_p: Path) -> int:
    """Fast backbone anti-parallel/parallel non-local (|j-i|>=5) Catcher H-bond count."""
    import gemmi

    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    ns = np.array([[r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z] for r in cat_ch if "N" in r and "O" in r], dtype=float)
    os_ = np.array([[r["O"][0].pos.x, r["O"][0].pos.y, r["O"][0].pos.z] for r in cat_ch if "N" in r and "O" in r], dtype=float)
    if len(ns) < 10:
        return 0
    d = np.linalg.norm(ns[:, None, :] - os_[None, :, :], axis=-1)
    idx = np.arange(len(ns))
    mask = (np.abs(idx[:, None] - idx[None, :]) >= 5) & (d <= 3.50)
    return int(np.sum(mask))


def _collect_untapped_prep_pdbs(prep_dirs: tuple[Path, ...]) -> list[Path]:
    prev = _collect_previously_resurfaced_uids()
    seen_stems: set[str] = set()
    pdbs: list[Path] = []
    for d in prep_dirs:
        if not d.is_dir():
            continue
        for p in sorted(d.glob("*.pdb")):
            uid = p.stem
            if uid in seen_stems or uid in prev:
                continue
            seen_stems.add(uid)
            pdbs.append(p)
    return pdbs


def build_two_zone_omit_json(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    is_hp16: bool,
    out_json: Path,
) -> tuple[dict[str, str], dict[str, Any]]:
    """Combine Zone 1 (Wave-10D Triad-Shell Spectator Mask) + Zone 2 (Distal Surface Polar Mask)."""
    import Bio.PDB
    import Bio.SeqUtils
    import freesasa
    import gemmi
    from run_wave10d_reharvest import build_omit_per_residue_json_w10d

    zone1_map = build_omit_per_residue_json_w10d(pdb_p, idx_k, idx_e, idx_d, is_hp16, out_json)

    st_g = gemmi.read_structure(str(pdb_p))[0]
    l_t = len(st_g["B"])
    if idx_d + 1 <= l_t:
        k_dp1 = f"B{idx_d + 1}"
        zone1_map[k_dp1] = "".join(sorted(set(zone1_map.get(k_dp1, "")) | {"G", "S", "P"}))

    model = Bio.PDB.PDBParser(QUIET=True).get_structure("s", str(pdb_p))[0]
    res_a = [r for r in model["A"].get_residues() if Bio.PDB.is_aa(r, standard=True)]
    res_b = [r for r in model["B"].get_residues() if Bio.PDB.is_aa(r, standard=True)]

    tag_arr = np.asarray([a.get_coord() for r in res_b for a in r.get_atoms() if a.element != "H"], dtype=float)
    tri_arr = np.asarray(
        [a.get_coord() for r in res_a if r.get_id()[1] in (idx_k, idx_e) for a in r.get_atoms() if a.element != "H"]
        + [a.get_coord() for r in res_b if r.get_id()[1] == idx_d for a in r.get_atoms() if a.element != "H"],
        dtype=float,
    )
    res_areas = freesasa.calc(freesasa.Structure(str(pdb_p))).residueAreas().get("A", {})

    merged: dict[str, str] = {}
    pocket_masked: list[str] = []
    distal_masked: list[str] = []
    overlap_keys: list[str] = []

    for k, v in zone1_map.items():
        merged[k] = "".join(sorted(set(v) | {"C", "H"}))
        if k.startswith("A"):
            pocket_masked.append(k)

    for r in res_a:
        rnum = r.get_id()[1]
        key = f"A{rnum}"
        if rnum in (idx_k, idx_e):
            continue
        aa = Bio.SeqUtils.seq1(r.get_resname())
        rc = np.asarray([a.get_coord() for a in r.get_atoms() if a.element != "H"], dtype=float)
        if rc.size == 0:
            continue
        d_triad = float(np.linalg.norm(rc[:, None, :] - tri_arr[None, :, :], axis=-1).min())
        d_tag = float(np.linalg.norm(rc[:, None, :] - tag_arr[None, :, :], axis=-1).min())
        ra = res_areas.get(str(rnum))
        rasa = (float(ra.total) if ra is not None else 0.0) / MAX_ASA.get(aa, 200.0)

        if d_triad > 10.0 and d_tag > 8.0 and rasa >= 0.35:
            distal_masked.append(key)
            if key in zone1_map:
                overlap_keys.append(key)
            merged[key] = "".join(sorted(set(merged.get(key, "")) | set(DISTAL_POLAR_OMIT)))
        else:
            extra = {"C", "H"} if aa == "P" else {"C", "H", "P"}
            merged[key] = "".join(sorted(set(merged.get(key, "")) | extra))

    for r in res_b:
        rnum = r.get_id()[1]
        if rnum == idx_d:
            continue
        key = f"B{rnum}"
        merged[key] = "".join(sorted(set(merged.get(key, "")) | {"C", "H"}))

    out_json.write_text(json.dumps(merged) + "\n", encoding="utf-8")
    stats = {
        "n_pocket_masked_zone1": len(pocket_masked),
        "n_distal_masked_zone2": len(distal_masked),
        "overlap_zone1_zone2": overlap_keys,
        "zone1_all_keys": sorted(zone1_map.keys()),
        "distal_keys": sorted(distal_masked),
    }
    return merged, stats


def build_two_zone_bias_json(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    is_hp16: bool,
    zone1_keys: list[str] | set[str],
    distal_keys: list[str] | set[str],
    out_json: Path,
    *,
    asymmetric_tag: bool = False,
) -> dict[str, dict[str, float]]:
    """Electrostatic steering bias compatible with Two-Zone omit masks.

    When `asymmetric_tag=True` (Pilot v2), breaks the symmetric KK...KK palindrome:
      - N-flank {1,2,3} (or {1,2} for hp16): positive polar/basic (K:+1.0, R:+0.8, D:-1.2, E:-1.2)
      - C-flank {L-2,L-1,L} (or {15,16} for hp16): polar-neutral/mild-acidic
        (S:+0.6, T:+0.6, Q:+0.6, N:+0.5, E:+0.4, K:-0.6, R:-0.6)
    """
    import gemmi

    z1 = set(zone1_keys)
    bias_map: dict[str, dict[str, float]] = {}

    surf_bias = {"K": -0.6, "E": -0.6, "R": 0.25, "Q": 0.25, "N": 0.20, "T": 0.20, "S": 0.15}
    for key in sorted(distal_keys):
        if key in z1 or key in (f"A{idx_k}", f"A{idx_e}"):
            continue
        bias_map[key] = dict(surf_bias)

    st = gemmi.read_structure(str(pdb_p))[0]
    l_t = len(st["B"])
    if asymmetric_tag:
        n_flank = {1, 2} if is_hp16 else {1, 2, 3}
        c_flank = {l_t - 1, l_t} if is_hp16 else {l_t - 2, l_t - 1, l_t}
        n_bias = {"K": 1.0, "R": 0.8, "D": -1.2, "E": -1.2}
        c_bias = {"S": 0.6, "T": 0.6, "Q": 0.6, "N": 0.5, "E": 0.4, "K": -0.6, "R": -0.6}
        for i in sorted(n_flank):
            if i < 1 or i > l_t or i == idx_d or (is_hp16 and i == 9):
                continue
            key = f"B{i}"
            if key not in z1:
                bias_map[key] = dict(n_bias)
        for i in sorted(c_flank):
            if i < 1 or i > l_t or i == idx_d or (is_hp16 and i == 9):
                continue
            key = f"B{i}"
            if key not in z1:
                bias_map[key] = dict(c_bias)
    else:
        flank_pos = {1, 2, 7, 8, 16} if is_hp16 else {1, 2, 3, l_t - 2, l_t - 1, l_t}
        flank_bias = {"K": 1.2, "R": 1.0, "D": -1.5, "E": -1.5}
        for i in sorted(flank_pos):
            if i < 1 or i > l_t or i == idx_d or (is_hp16 and i == 9):
                continue
            key = f"B{i}"
            if key not in z1:
                bias_map[key] = dict(flank_bias)

    out_json.write_text(json.dumps(bias_map) + "\n", encoding="utf-8")
    return bias_map


def _scan_one_pdb(pdb_str: str, *, pilot_v2: bool = False) -> dict[str, Any] | None:
    """Scan a single prep PDB (v3.0: ALLOWED_LC = 92..108, NO pre-MPNN pol4_sc == 0 cliff)."""
    from build_wave9_v2_reharvest import extract_prep_pdb_metadata
    from track_c_catalytic_geom import compute_track_c_features, passes_backbone_prefilter, track_c_score

    p = Path(pdb_str)
    meta = extract_prep_pdb_metadata(p)
    if not meta:
        return None
    if meta.get("ss_class") not in ALLOWED_SS:
        return {"uid": meta["uid"], "keep": False, "reason": f"ss={meta.get('ss_class')}"}
    if int(meta.get("L_c", 0)) not in ALLOWED_LC:
        return {"uid": meta["uid"], "keep": False, "reason": f"Lc={meta.get('L_c')}"}
    sheet_hb = _fast_aa_sheet_hb(p)
    if sheet_hb > 20:
        return {"uid": meta["uid"], "keep": False, "reason": f"sheet_hb={sheet_hb}"}
    feats = compute_track_c_features(p, int(meta["idx_k"]), int(meta["idx_e"]), int(meta["idx_d"]))
    ok, fails = passes_backbone_prefilter(feats)
    if not ok:
        return {"uid": meta["uid"], "keep": False, "reason": ",".join(fails)}
    anc: dict[str, Any] | None = None
    if pilot_v2:
        anc = evaluate_apo_backbone_anchor(p, int(meta["idx_k"]), int(meta["idx_d"]))
        if not anc["pass"]:
            return {"uid": meta["uid"], "keep": False, "reason": "ANCHOR:" + ",".join(anc["fails"])}
    row = {
        "uid": meta["uid"],
        "pdb": str(p),
        "keep": True,
        "ss_class": meta["ss_class"],
        "L_c": int(meta["L_c"]),
        "L_T": int(meta["L_T"]),
        "is_hp16": bool(meta.get("is_hp16", False)),
        "idx_k": int(meta["idx_k"]),
        "idx_e": int(meta["idx_e"]),
        "idx_d": int(meta["idx_d"]),
        "aa_sheet_hb": sheet_hb,
        "track_c_score": round(track_c_score(feats), 3),
        "glu_ss": feats["glu_ss"],
        "d_ecb_asp_cg": feats["d_ecb_asp_cg"],
        "d_eca_asp_cg": feats["d_eca_asp_cg"],
        "d_glu_unsat_bbNH_min": feats["d_glu_unsat_bbNH_min"],
        "ca_min8": feats["ca_min8"],
        "ca_glu6": feats["ca_glu6"],
        "cat_ca": meta["cat_ca"],
    }
    if anc is not None:
        row["d_KD_CA"] = anc["d_KD_CA"]
        row["term_seg"] = anc["term_seg"]
        row["min_major_nl_hb"] = anc["min_major_nl_hb"]
        row["min_major_ca_c"] = anc["min_major_ca_c"]
    return row


def _scan_one_pdb_v2(pdb_str: str) -> dict[str, Any] | None:
    return _scan_one_pdb(pdb_str, pilot_v2=True)


def _thread_from_pdb(src_pdb: Path, dst_pdb: Path, seqs: dict[str, str]) -> None:
    import Bio.PDB
    from Bio.SeqUtils import seq3

    st = Bio.PDB.PDBParser(QUIET=True).get_structure("t", str(src_pdb))
    for ch_id, seq in seqs.items():
        res_list = [r for r in st[0][ch_id].get_residues() if Bio.PDB.is_aa(r, standard=True)]
        assert len(res_list) == len(seq), f"Chain {ch_id} len {len(res_list)} != {len(seq)}"
        for r, aa in zip(res_list, seq):
            new_rn = seq3(aa).upper()
            if r.get_resname().strip() != new_rn:
                r.resname = new_rn
                keep = {"N", "CA", "C", "O"} if aa == "G" else {"N", "CA", "C", "O", "CB"}
                for an in [a.get_name() for a in list(r.get_atoms())]:
                    if an not in keep:
                        r.detach_child(an)
    io = Bio.PDB.PDBIO()
    io.set_structure(st)
    io.save(str(dst_pdb))


def _finite_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def _passes_numeric_gates_v3(
    ros_dG: float | None,
    ros_pack: float | None,
    pka_h: float | None,
    cycA: float | None,
    intA: float | None,
    dpka: float | None,
    rism_v: float | None = None,
    chemistry: str = "KD",
) -> bool:
    return bool(
        eval_pre_af3_harvest_v3(
            ros_dG=ros_dG,
            ros_pack=ros_pack,
            pka_acid=pka_h,
            dpka=dpka,
            cycA=cycA,
            intA=intA,
            rism_ion=rism_v,
            chemistry=chemistry,
        )["pass"]
    )


def composite_feasibility_score(row: dict[str, Any], *, pilot_v2: bool = False) -> float:
    """Balanced composite feasibility score across catalytic, packing, solvation & Track-C axes.

    When `pilot_v2=True` (still strictly inside locked v3.0 gates, zero gate edits):
      - Prioritizes `ros_pack >= 0.64`, `ros_dG <= -75.0`, and healthy `dpka in [0.2, 3.0]`
      - Penalizes `dpka <= 0.0` (over-buried Glu-Lys capture) instead of rewarding `dpka <= 0` with 1.0
    """
    tc = _finite_float(row.get("track_c_score")) or 0.0
    rv = _finite_float(row.get("rism_4A_nz"))
    pk = _finite_float(row.get("ros_pack")) or 0.58
    dg = _finite_float(row.get("ros_dG")) or -58.0
    dpka = _finite_float(row.get("dpka"))
    cyca = _finite_float(row.get("cycA"))
    pka_h = _finite_float(row.get("pka_high"))

    if pilot_v2:
        # Strong reward ramp peaking at ros_pack >= 0.64
        if pk >= 0.64:
            s_pack = 0.85 + 0.15 * min(1.0, (pk - 0.64) / 0.08)
        else:
            s_pack = 0.85 * max(0.0, (pk - 0.58) / 0.06)
        # Prioritize ros_dG <= -75.0 while respecting -98.0 overpack bound
        if -92.0 <= dg <= -75.0:
            s_dg = 1.0
        elif dg > -75.0:
            s_dg = max(0.0, (-58.0 - dg) / 17.0)
        else:
            s_dg = max(0.0, (dg - (-98.0)) / 6.0)
        # Healthy dpka in [0.2, 3.0]; penalize dpka <= 0.0 over-buried Glu-Lys capture
        if dpka is None:
            s_dpka = 0.0
        elif 0.2 <= dpka <= 3.0:
            s_dpka = 1.0
        elif dpka < 0.2:
            # Smooth drop from 1.0 at 0.2 -> 0.25 at 0.0 -> 0.0 at <= -0.5
            s_dpka = max(0.0, 0.25 + 3.75 * dpka) if dpka >= 0.0 else max(0.0, 0.25 * (1.0 + dpka / 0.5))
        else:
            s_dpka = max(0.0, (3.8 - dpka) / 0.8)
        s_rism = (1.0 - min(1.0, max(0.0, rv) / 0.80)) if rv is not None else 0.5
        s_pka = max(0.0, min(1.0, (pka_h - 6.2) / 3.3)) if pka_h is not None else 0.0
        s_cyca = (1.0 - min(1.0, max(0.0, cyca) / 3.8)) if cyca is not None else 0.5
        s_tc = max(0.0, min(1.0, tc / 3.0))
        return round(
            0.22 * s_pack
            + 0.20 * s_dg
            + 0.20 * s_dpka
            + 0.14 * s_pka
            + 0.10 * s_rism
            + 0.08 * s_cyca
            + 0.06 * s_tc,
            5,
        )

    # Normalized [0..1]-ish contributions avoiding dominance by raw min(ros_dG)
    s_pack = max(0.0, min(1.0, (pk - 0.58) / 0.14))
    # Prefer -85..-65; gently penalize near-threshold (-58) or overpacked (-98)
    s_dg = 1.0 - min(1.0, abs(dg - (-76.0)) / 22.0)
    s_rism = (1.0 - min(1.0, max(0.0, rv) / 0.80)) if rv is not None else 0.5
    s_pka = max(0.0, min(1.0, (pka_h - 6.2) / 3.3)) if pka_h is not None else 0.0
    s_dpka = (1.0 - min(1.0, max(0.0, dpka) / 3.8)) if dpka is not None else 0.0
    s_cyca = (1.0 - min(1.0, max(0.0, cyca) / 3.8)) if cyca is not None else 0.5
    s_tc = max(0.0, min(1.0, tc / 3.0))

    return round(
        0.22 * s_pka
        + 0.18 * s_dpka
        + 0.15 * s_cyca
        + 0.15 * s_rism
        + 0.12 * s_pack
        + 0.10 * s_dg
        + 0.08 * s_tc,
        5,
    )


def _kabsch_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    ac = a - a.mean(axis=0)
    bc = b - b.mean(axis=0)
    u, _s, vt = np.linalg.svd(ac.T @ bc)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1.0, 1.0, d]) @ vt
    diff = (ac @ r) - bc
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def select_diverse_w12a_v3(
    all_rows: list[dict[str, Any]],
    *,
    max_n: int | None = None,
    max_per_backbone: int | None = None,
    rmsd_dedup_cut: float = 2.0,
    pilot_v2: bool = False,
) -> list[dict[str, Any]]:
    """Select diverse pre-AF3 candidates capped per parent backbone and by target_af3_batch_cap.

    1) Ranks all rows by balanced composite_feasibility_score (descending).
    2) Keeps at most `max_seqs_per_parent_backbone` (default 2 from YAML) per backbone `uid`.
    3) Fold-cluster dedup on parent-backbone representative `cat_ca` (Kabsch RMSD < rmsd_dedup_cut A).
    4) Round-robin across `ss_class` (`alpha_beta`, `all_alpha`, others), up to `target_af3_batch_cap`.
    """
    pre_cfg = load_gates_v3()["pre_af3_harvest"]
    cap_total = int(pre_cfg["target_af3_batch_cap"]) if max_n is None else int(max_n)
    cap_per_bb = int(pre_cfg["max_seqs_per_parent_backbone"]) if max_per_backbone is None else int(max_per_backbone)
    if not all_rows or cap_total <= 0 or cap_per_bb <= 0:
        return []

    scored: list[tuple[float, dict[str, Any]]] = []
    for r in all_rows:
        r_copy = dict(r)
        cs = composite_feasibility_score(r_copy, pilot_v2=pilot_v2)
        r_copy["composite_feasibility"] = cs
        scored.append((cs, r_copy))
    scored.sort(
        key=lambda x: (
            -x[0],
            -(_finite_float(x[1].get("ros_sc")) if _finite_float(x[1].get("ros_sc")) is not None else -1e9),
            -(_finite_float(x[1].get("ros_pack")) or -1e9),
        )
    )

    by_bb: dict[str, list[dict[str, Any]]] = {}
    for _cs, r in scored:
        bb = str(r.get("uid") or r.get("catcher_id") or "")
        if not bb:
            continue
        bucket = by_bb.setdefault(bb, [])
        if len(bucket) < cap_per_bb:
            bucket.append(r)

    # Dedup parent backbones using their top-ranked representative cat_ca
    kept_bbs: list[tuple[str, list[dict[str, Any]]]] = []
    kept_cas: list[np.ndarray] = []
    for bb, rows in by_bb.items():
        raw_ca = rows[0].get("cat_ca")
        arr: np.ndarray | None = None
        if isinstance(raw_ca, (list, tuple)) and len(raw_ca) >= 10:
            try:
                tmp = np.asarray(raw_ca, dtype=float)
                if tmp.ndim == 2 and tmp.shape[1] == 3 and np.all(np.isfinite(tmp)):
                    arr = tmp
            except (TypeError, ValueError):
                arr = None
        is_dup = False
        if arr is not None:
            for prev in kept_cas:
                if prev.shape == arr.shape and _kabsch_rmsd(arr, prev) < rmsd_dedup_cut:
                    is_dup = True
                    break
        if not is_dup:
            kept_bbs.append((bb, rows))
            if arr is not None:
                kept_cas.append(arr)

    # Round-robin across ss_class, picking 1st sibling across folds before 2nd sibling
    by_ss: dict[str, list[list[dict[str, Any]]]] = {}
    for _bb, rows in kept_bbs:
        ss = str(rows[0].get("ss_class") or "unknown")
        by_ss.setdefault(ss, []).append(rows)
    ss_order = ("alpha_beta", "all_alpha", *[k for k in sorted(by_ss) if k not in {"alpha_beta", "all_alpha"}])

    selected: list[dict[str, Any]] = []
    for sib_idx in range(cap_per_bb):
        if len(selected) >= cap_total:
            break
        progressed = True
        round_idx = 0
        max_len = max((len(v) for v in by_ss.values()), default=0)
        while progressed and round_idx < max_len and len(selected) < cap_total:
            progressed = False
            for ss in ss_order:
                buckets = by_ss.get(ss, [])
                if round_idx < len(buckets) and sib_idx < len(buckets[round_idx]):
                    selected.append(buckets[round_idx][sib_idx])
                    progressed = True
                    if len(selected) >= cap_total:
                        break
            round_idx += 1
    return selected


_RE_NGLY = re.compile(r"N[^P][ST]")
_RE_FURIN = re.compile(r"R.[KR]R")


def passes_hygiene_v3(
    cseq: str,
    tseq: str,
    qc: float,
    qt: float,
    idx_k: int,
    idx_d: int,
    *,
    gates_cfg: dict[str, Any] | None = None,
    check_fto: bool = True,
) -> tuple[bool, float, float]:
    """v3.0 expression/sequence hygiene filter driven strictly by config/gates_v3_0_locked.yaml.

    Preserves all valid hygiene checks from legacy build_wave9_af3_manifest.passes_toxsyn_and_hygiene
    (KE%, Arg%, 0-Cys, N-glycan, furin, pI, CamSol_min7, Tag NG / reactive DG, FTO),
    while gating qc * qt >= 0.0 strictly behind stage1a_post_af3.use_qC_x_qT_hard_gate.
    """
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    from score_v21_pipeline import check_p0_seq_hygiene_v21
    from sprint2_utils import (
        compute_camsol_min7,
        compute_fto_identities,
        load_unified_fto_catchers,
        max_20aa_window_identity,
    )

    cfg = load_gates_v3() if gates_cfg is None else gates_cfg
    hh_cfg = cfg["hard_hygiene"]
    s1a_cfg = cfg["stage1a_post_af3"]

    n = max(1, len(cseq))
    ke_pct = 100.0 * (cseq.count("K") + cseq.count("E")) / n
    arg_pct = 100.0 * cseq.count("R") / n
    if ke_pct >= 30.0 or arg_pct < 1.5:
        return False, ke_pct, arg_pct
    if (cseq.count("C") + tseq.count("C")) > int(hh_cfg["max_cys"]):
        return False, ke_pct, arg_pct
    if bool(hh_cfg.get("forbid_nxst_sequon", True)) and (_RE_NGLY.search(cseq) or _RE_NGLY.search(tseq)):
        return False, ke_pct, arg_pct
    if bool(hh_cfg.get("forbid_furin_site", True)) and (_RE_FURIN.search(cseq) or _RE_FURIN.search(tseq)):
        return False, ke_pct, arg_pct
    pi_v = float(ProteinAnalysis(cseq).isoelectric_point())
    if pi_v > float(hh_cfg["max_isoelectric_point"]):
        return False, ke_pct, arg_pct
    _camsol_mean, camsol_min7 = compute_camsol_min7(cseq)
    if camsol_min7 < float(hh_cfg["camsol_min7_blowout_floor"]):
        return False, ke_pct, arg_pct
    if bool(s1a_cfg["use_qC_x_qT_hard_gate"]) and (qc * qt >= 0.0):
        return False, ke_pct, arg_pct
    hyg_ok, _ = check_p0_seq_hygiene_v21(cseq, tseq, "Lys-Asp", ("A", idx_k), ("B", idx_d))
    if not hyg_ok:
        return False, ke_pct, arg_pct
    if check_fto and bool(hh_cfg.get("clean_fto_required", True)):
        max_cat, max_tag = compute_fto_identities(cseq, tseq)
        cat_pct = max_cat * 100.0 if max_cat <= 1.0 else max_cat
        tag_pct = max_tag * 100.0 if max_tag <= 1.0 else max_tag
        if cat_pct >= 30.0 or tag_pct >= 35.0:
            return False, ke_pct, arg_pct
        fto_db = load_unified_fto_catchers()
        if any(max_20aa_window_identity(cseq, rseq) >= 0.70 for rseq in fto_db.values()):
            return False, ke_pct, arg_pct
    return True, ke_pct, arg_pct


def _process_one_backbone_v3(args: tuple) -> list[dict[str, Any]]:
    import gemmi
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    from build_sprint3_diversity import SOLUBLEMPNN_CKPT_DEFAULT, detect_ligandmpnn_run, detect_mpnn_python
    from build_wave7_af3_manifest import _parse_mpnn_seqs, run_rosetta_single_relax_ia
    from build_wave9_v2_reharvest import count_nontriad_polar_within_4a
    import score_v21_pipeline as sv21_mod
    from score_v21_pipeline import run_propka_v21
    from track_c_catalytic_geom import compute_track_c_features, track_c_score

    gates_cfg = load_gates_v3()
    hh_cfg = gates_cfg["hard_hygiene"]

    if len(args) == 8:
        rep, work_dir_str, batch_size, num_batches, max_cands, dry_mode, pilot_v2, mpnn_gpu = args
    elif len(args) == 7:
        rep, work_dir_str, batch_size, num_batches, max_cands, dry_mode, pilot_v2 = args
        mpnn_gpu = ""
    else:
        rep, work_dir_str, batch_size, num_batches, max_cands, dry_mode = args
        pilot_v2 = False
        mpnn_gpu = ""
    mpnn_gpu_str = str(mpnn_gpu).strip()

    work_dir = Path(work_dir_str)
    uid = rep["uid"]
    pdb_p = Path(rep["pdb"])
    ik, ie, id_ = int(rep["idx_k"]), int(rep["idx_e"]), int(rep["idx_d"])
    is_hp16 = bool(rep["is_hp16"])

    rdir = work_dir / "designs" / uid
    rdir.mkdir(parents=True, exist_ok=True)
    omit_json = rdir / ("omit_two_zone_w12a_p2.json" if pilot_v2 else "omit_two_zone_w12a_v3.json")
    omit_map, omit_stats = build_two_zone_omit_json(pdb_p, ik, ie, id_, is_hp16, omit_json)
    bias_json = rdir / ("bias_w12a_p2.json" if pilot_v2 else "bias_w12a_v3.json")
    bias_map = build_two_zone_bias_json(
        pdb_p, ik, ie, id_, is_hp16,
        omit_stats["zone1_all_keys"], omit_stats["distal_keys"], bias_json,
        asymmetric_tag=pilot_v2,
    )

    mpnn_pdb_p = pdb_p
    extra_mpnn_args: list[str] = []
    fixed_str = f"A{ik} A{ie} B{id_}" + (" B9" if is_hp16 else "")
    if pilot_v2:
        mpnn_pdb_p = rdir / f"{uid}_apo_holo_tied.pdb"
        tied_info = build_apo_holo_tied_pdb(pdb_p, mpnn_pdb_p, shift_x=200.0)
        omit_map_tied = duplicate_chain_a_to_c_map(omit_map)
        bias_map_tied = duplicate_chain_a_to_c_map(bias_map)
        omit_json.write_text(json.dumps(omit_map_tied) + "\n", encoding="utf-8")
        bias_json.write_text(json.dumps(bias_map_tied) + "\n", encoding="utf-8")
        fixed_str = f"A{ik} A{ie} C{ik} C{ie} B{id_}" + (" B9" if is_hp16 else "")
        sym_res, sym_w = build_symmetry_args(tied_info["res_nums"], weight=0.5)
        extra_mpnn_args = [
            "--symmetry_residues", sym_res,
            "--symmetry_weights", sym_w,
        ]

    mpnn_py, mpnn_run = detect_mpnn_python(), detect_ligandmpnn_run()
    mpnn_env = {**os.environ, "CUDA_VISIBLE_DEVICES": mpnn_gpu_str, "OMP_NUM_THREADS": "1"}

    def _acquire_mpnn_gpu_slot(gpu_id: str) -> Any:
        import fcntl as _fcntl
        import time as _t
        if not gpu_id:
            return None
        lock_dir = Path("<DATA_ROOT>/tmp") if Path("<DATA_ROOT>/tmp").is_dir() else Path("/tmp")
        lock_dir.mkdir(parents=True, exist_ok=True)
        slots = [lock_dir / f"pt_mpnn_gpu{gpu_id}_s{s}.lock" for s in range(2)]
        while True:
            for sp in slots:
                fh = open(sp, "a+", encoding="utf-8")
                try:
                    _fcntl.flock(fh.fileno(), _fcntl.LOCK_EX | _fcntl.LOCK_NB)
                    return fh
                except BlockingIOError:
                    fh.close()
            _t.sleep(0.25)

    candidates: list[tuple[str, str, float]] = []
    seen_pairs: set[tuple[str, str]] = set()
    mpnn_seed_base = int(rep.get("mpnn_seed_base", 12300))
    cid_tag = str(rep.get("cid_tag") or "w12a").strip() or "w12a"
    n_tied_matched = 0
    n_tied_total = 0
    n_cavity_rejected = 0
    for t_idx, temp in enumerate((0.15, 0.25)):
        mout = rdir / f"mpnn_t{t_idx}"
        mout.mkdir(parents=True, exist_ok=True)
        _slot_fh = _acquire_mpnn_gpu_slot(mpnn_gpu_str)
        try:
            subprocess.run(
                [
                    str(mpnn_py), str(mpnn_run),
                    "--model_type", "soluble_mpnn",
                    "--checkpoint_soluble_mpnn", str(SOLUBLEMPNN_CKPT_DEFAULT),
                    "--pdb_path", str(mpnn_pdb_p),
                    "--out_folder", str(mout),
                    "--batch_size", str(batch_size),
                    "--number_of_batches", str(num_batches),
                    "--temperature", str(temp),
                    "--omit_AA", "CH",
                    "--omit_AA_per_residue", str(omit_json),
                    "--bias_AA_per_residue", str(bias_json),
                    "--fixed_residues", fixed_str,
                    *extra_mpnn_args,
                    "--seed", str(mpnn_seed_base + t_idx),
                ],
                env=mpnn_env,
                check=True,
                stdout=subprocess.DEVNULL,
            )
        finally:
            if _slot_fh is not None:
                _slot_fh.close()
        if pilot_v2:
            m_ok, m_tot = verify_tied_mpnn_seqs(mout / "seqs")
            n_tied_matched += m_ok
            n_tied_total += m_tot
            parsed = _parse_mpnn_seqs_v2(
                mout / "seqs", uid, idx_d=id_, fixed_gly_pos=(9 if is_hp16 else None)
            )
        else:
            parsed = _parse_mpnn_seqs(
                mout / "seqs", uid, idx_d=id_, fixed_gly_pos=(9 if is_hp16 else None)
            )
        for _strict_pol, _conf, cseq, tseq, _qc, _qt in parsed:
            if (cseq, tseq) in seen_pairs:
                continue
            seen_pairs.add((cseq, tseq))
            if "C" in cseq or "C" in tseq or "H" in cseq or "H" in tseq:
                continue
            if pilot_v2 and has_tiny_cavity_after_asx(tseq, id_):
                n_cavity_rejected += 1
                continue
            pi_v = float(ProteinAnalysis(cseq).isoelectric_point())
            if pi_v > float(hh_cfg["max_isoelectric_point"]):
                continue
            ok_h, _ke_pct, _arg_pct = passes_hygiene_v3(
                cseq, tseq, _net_charge(cseq), _net_charge(tseq), ik, id_, gates_cfg=gates_cfg
            )
            if not ok_h:
                continue
            ok_tag_h, _tag_h_fails, _tag_h_info = check_tag_hydrophobicity(tseq)
            if not ok_tag_h:
                continue
            candidates.append((cseq, tseq, temp))
            if len(candidates) >= max_cands:
                break
        if len(candidates) >= max_cands:
            break

    out_rows: list[dict[str, Any]] = []
    for ci, (cseq, tseq, temp) in enumerate(candidates, 1):
        cid = f"{uid}_{cid_tag}_{ci}"
        pdb_thr = rdir / f"{cid}.pdb"
        _thread_from_pdb(pdb_p, pdb_thr, {"A": cseq, "B": tseq})
        ia = run_rosetta_single_relax_ia(pdb_thr, rdir, cid, (("A", ik), ("A", ie), ("B", id_)))
        if not ia:
            continue
        rel_pdb = Path(ia["relaxed_pdb"])
        if not (rel_pdb.is_file() and rel_pdb.stat().st_size > 1000):
            continue
        ros_dG = _finite_float(ia.get("dG_separated"))
        ros_pack = _finite_float(ia.get("packstat"))
        if ros_dG is None or ros_pack is None:
            continue
        n_pol4 = count_nontriad_polar_within_4a(rel_pdb, ik, ie, id_)
        n_charged4 = count_nontriad_charged_within_4a(rel_pdb, ik, ie, id_)
        if not dry_mode and n_charged4 != 0:
            continue
        # Audit Q1 parity fix: ALWAYS strip hydrogens with gemmi.remove_hydrogens() BEFORE PROPKA3
        # (matching Stage-1A score_v21_pipeline.py: 0 H in both stages). 3D-RISM retired in v3.1.0.
        rel_noh = rdir / f"{cid}_relaxed_noh.pdb"
        propka_h_atoms = strip_hydrogens_pdb(rel_pdb, rel_noh)
        pk = run_propka_v21(rel_noh, ("A", ik), ("B", id_), ("A", ie), "Lys-Asp", rdir, cid)
        pka_h = _finite_float(pk.get("pka_dyad_high"))
        cycA = _finite_float(pk.get("cycA"))
        intA = _finite_float(pk.get("intA"))
        dpka = _finite_float(pk.get("dpka"))
        dpka_raw = _finite_float(pk.get("dpka_raw"))
        w_ke = _finite_float(pk.get("W_KE"))
        if any(v is None for v in (pka_h, cycA, intA, dpka)):
            continue
        if not dry_mode and not _passes_numeric_gates_v3(ros_dG, ros_pack, pka_h, cycA, intA, dpka, None, "KD"):
            continue
        rism_required = bool(load_gates_v3()["pre_af3_harvest"].get("rism_required", False))
        rism_v = None
        rism_skipped_v311 = not rism_required
        tc = compute_track_c_features(rel_pdb, ik, ie, id_)
        row = {
            "catcher_id": cid,
            "uid": uid,
            "pilot_v2": bool(pilot_v2),
            "ss_class": rep["ss_class"],
            "L_c": rep["L_c"],
            "L_T": rep["L_T"],
            "idx_k": ik,
            "idx_e": ie,
            "idx_d": id_,
            "cseq": cseq,
            "tseq": tseq,
            "temp": temp,
            "relaxed_pdb": str(rel_pdb),
            "relaxed_noh_pdb": str(rel_noh),
            "propka_input_h_atoms": propka_h_atoms,
            "score_v21_pipeline_file": str(Path(sv21_mod.__file__).resolve()),
            "mpnn_tied_a_eq_c_matched": n_tied_matched if pilot_v2 else None,
            "mpnn_tied_a_eq_c_total": n_tied_total if pilot_v2 else None,
            "mpnn_cavity_rejected": n_cavity_rejected if pilot_v2 else None,
            "ros_dG": ros_dG,
            "ros_pack": ros_pack,
            "ros_sc": float(ia.get("sc_value") or 0.0),
            "pka_high": pka_h,
            "cycA": cycA,
            "intA": intA,
            "dpka": dpka,
            "dpka_raw": dpka_raw,
            "W_KE": w_ke,
            "rism": None if rism_skipped_v311 else rism_v,
            "rism_4A_nz": rism_v,
            "rism_skipped_v311": bool(rism_skipped_v311),
            "n_pol4": n_pol4,
            "n_charged4_non_triad": n_charged4,
            "tag_gravy": check_tag_hydrophobicity(tseq)[2]["gravy"],
            "tag_max_hyd_run": check_tag_hydrophobicity(tseq)[2]["max_hyd_run"],
            "tag_n_flank_q": round(_net_charge(tseq[:3]), 2),
            "tag_c_flank_q": round(_net_charge(tseq[-3:]), 2),
            "ke_pct": round(100.0 * (cseq.count("K") + cseq.count("E")) / len(cseq), 2),
            "arg_pct": round(100.0 * cseq.count("R") / len(cseq), 2),
            "track_c_score": round(track_c_score(tc), 3),
            "cat_ca": rep["cat_ca"],
        }
        row["composite_feasibility"] = composite_feasibility_score(row, pilot_v2=pilot_v2)
        out_rows.append(dict(stamp_gates_metadata(row)))
    return out_rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prep-dirs", type=Path, nargs="+", required=True, help="Directories of flap-free prep PDBs.")
    ap.add_argument("--outdir", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--num-batches", type=int, default=2)
    ap.add_argument("--max-cands-per-bb", type=int, default=12)
    ap.add_argument("--max-af3-catchers", type=int, default=None, help="Defaults to target_af3_batch_cap from YAML (240).")
    ap.add_argument("--pilot-v2", action="store_true", help="Enable Pilot v2: apo-anchored backbone filter, Apo+Holo tied MPNN, asymmetric Tag flank bias, no B9-B10 tiny cavity, and smarter pre-AF3 ranking.")
    ap.add_argument("--mpnn-gpus", type=str, default="", help="Optional comma-separated GPU IDs for SolubleMPNN (e.g. '0,1,2,3,4'); default '' = CPU-only.")
    ap.add_argument("--allow-dirty-gates", action="store_true", help="Allow uncommitted edits to config/gates_v3_0_locked.yaml.")
    args = ap.parse_args()

    mpnn_gpus = [t.strip() for t in str(args.mpnn_gpus).replace(",", " ").split() if t.strip()]

    meta = assert_gates_yaml_clean(allow_dirty=args.allow_dirty_gates)
    pre_cfg = load_gates_v3()["pre_af3_harvest"]
    max_af3 = int(pre_cfg["target_af3_batch_cap"]) if args.max_af3_catchers is None else int(args.max_af3_catchers)

    from build_wave7_af3_manifest import make_same_comp_scramble
    from run_wave10d_reharvest import _write_af3_json

    args.outdir.mkdir(parents=True, exist_ok=True)
    wdir = args.outdir / "work"
    wdir.mkdir(parents=True, exist_ok=True)
    pdbs = _collect_untapped_prep_pdbs(tuple(args.prep_dirs))
    mode_tag = "pilot_v2" if args.pilot_v2 else "v3"
    import time as _time
    t_total_0 = _time.monotonic()
    rism_req = bool(pre_cfg.get("rism_required", False))
    print(f"[Wave-12A-{mode_tag}] gates={meta['gates_version']} sha={meta['gates_sha256'][:12]} rism_required={rism_req} mpnn_gpus={mpnn_gpus or 'CPU'} scanning {len(pdbs)} prep_pdbs", flush=True)

    t_scan_0 = _time.monotonic()
    surv: list[dict[str, Any]] = []
    scan_fn = _scan_one_pdb_v2 if args.pilot_v2 else _scan_one_pdb
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        for res in ex.map(scan_fn, [str(p) for p in pdbs], chunksize=32):
            if res and res.get("keep"):
                surv.append(res)
    surv.sort(key=lambda r: -r["track_c_score"])
    (args.outdir / "surviving_backbones.json").write_text(json.dumps(surv, indent=2) + "\n")
    scan_wall_sec = round(_time.monotonic() - t_scan_0, 3)
    print(f"[Wave-12A-{mode_tag}] scan done: {len(surv)}/{len(pdbs)} survived in {scan_wall_sec:.2f}s", flush=True)

    t_proc_0 = _time.monotonic()
    all_rows: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        futs = {
            ex.submit(
                _process_one_backbone_v3,
                (
                    r,
                    str(wdir),
                    args.batch_size,
                    args.num_batches,
                    args.max_cands_per_bb,
                    False,
                    bool(args.pilot_v2),
                    (mpnn_gpus[i % len(mpnn_gpus)] if mpnn_gpus else ""),
                ),
            ): r["uid"]
            for i, r in enumerate(surv)
        }
        for fut in as_completed(futs):
            uid = futs[fut]
            try:
                all_rows.extend(fut.result())
            except Exception as exc:
                print(f"[WARN] backbone failed: uid={uid} err={exc!r}", flush=True)
    all_rows.sort(key=lambda r: -r.get("composite_feasibility", 0.0))
    (args.outdir / "all_passers_w12a_v3.json").write_text(json.dumps(all_rows, indent=2) + "\n")
    process_wall_sec = round(_time.monotonic() - t_proc_0, 3)
    print(f"[Wave-12A-{mode_tag}] process done: {len(all_rows)} rows in {process_wall_sec:.2f}s (rism_skipped_v311={not rism_req})", flush=True)

    selected = select_diverse_w12a_v3(
        all_rows,
        max_n=max_af3,
        max_per_backbone=int(pre_cfg["max_seqs_per_parent_backbone"]),
        pilot_v2=bool(args.pilot_v2),
    )
    jdir = args.outdir / "assembled_jsons"
    jdir.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    for r in selected:
        cid, cseq, tseq = r["catcher_id"], r["cseq"], r["tseq"]
        scr = make_same_comp_scramble(tseq, int(r["idx_d"]))
        for mode, seqs, mode_seeds in (
            ("holo", [("A", cseq), ("B", tseq)], (101, 202, 303)),
            ("apo1x", [("A", cseq)], (101,)),
            ("apo2x", [("A", cseq), ("B", cseq)], (101,)),
            ("sel_tag_scr_v2", [("A", cseq), ("B", scr)], (101, 202)),
        ):
            jid = f"{cid}__{mode}"
            jp = jdir / f"{jid}.json"
            _write_af3_json(jp, jid, seqs, seeds=mode_seeds)
            entry = {
                "job_id": jid,
                "catcher_id": cid,
                "uid": r["uid"],
                "eval_mode": mode,
                "chemistry": "Lys-Asp",
                "L_T": len(tseq),
                "lys": ["A", r["idx_k"]],
                "glu": ["A", r["idx_e"]],
                "asx": ["B", r["idx_d"]],
                "json_path": str(jp),
                "cseq": cseq,
                "tseq": tseq,
                "scr_v2": scr,
                "track_c_score": r["track_c_score"],
                "composite_feasibility": r["composite_feasibility"],
                "relaxed_pdb": r["relaxed_pdb"],
            }
            manifest.append(dict(stamp_gates_metadata(entry)))
    out_m = args.outdir / "wave12a_v3_af3_manifest.json"
    out_m.write_text(json.dumps(manifest, indent=2) + "\n")
    selected_out: list[dict[str, Any]] = []
    seen_sel: set[str] = set()
    for r in selected:
        cid = r["catcher_id"]
        if cid in seen_sel:
            continue
        seen_sel.add(cid)
        scr = make_same_comp_scramble(r["tseq"], int(r["idx_d"]))
        sel_entry = {
            "catcher_id": cid,
            "uid": r["uid"],
            "chemistry": "Lys-Asp",
            "L_T": len(r["tseq"]),
            "idx_k": r["idx_k"],
            "idx_e": r["idx_e"],
            "idx_d": r["idx_d"],
            "lys": ["A", r["idx_k"]],
            "glu": ["A", r["idx_e"]],
            "asx": ["B", r["idx_d"]],
            "cseq": r["cseq"],
            "tseq": r["tseq"],
            "scr_v2": scr,
            "track_c_score": r["track_c_score"],
            "composite_feasibility": r["composite_feasibility"],
            "relaxed_pdb": r["relaxed_pdb"],
        }
        selected_out.append(dict(stamp_gates_metadata(sel_entry)))
    out_sel = args.outdir / "selected_catchers_w12a_v3.json"
    out_sel.write_text(json.dumps(selected_out, indent=2) + "\n")
    total_wall_sec = round(_time.monotonic() - t_total_0, 3)
    telem = dict(stamp_gates_metadata({
        "mode": mode_tag,
        "n_prep_pdbs": len(pdbs),
        "n_surviving_backbones": len(surv),
        "n_all_passers": len(all_rows),
        "n_selected": len(selected),
        "rism_required": rism_req,
        "rism_skipped_v311": not rism_req,
        "scan_wall_sec": scan_wall_sec,
        "process_wall_sec": process_wall_sec,
        "total_wall_sec": total_wall_sec,
    }))
    (args.outdir / "pipeline_telemetry_v311.json").write_text(json.dumps(telem, indent=2) + "\n")
    print(f"DONE_MANIFEST {out_m} ({len(manifest)} JSONs from {len(selected)} catchers; selected={out_sel}; total={total_wall_sec:.2f}s)", flush=True)
    return 0


if __name__ == "__main__":
    mp.set_start_method("spawn", force=True)
    raise SystemExit(main())
