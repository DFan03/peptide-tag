#!/usr/bin/env python3
"""Wave-4 Step 2: Deterministic Cross-Strand Lys-Asp-Glu Triad Scanner, Installer & Hybrid MPNN Co-Design.

Implements ALL Round-7B/7C Patches #5, #6, and #7:
  - Scans BOTH Class I opposing-wall AND Class II 4MLI-like same-sheet parallel CB pairs
    (d(CA_K, CA_D) in [4.2, 9.2] A, d(CA_E, mid_CA) in [4.5, 10.2] A).
  - Places Dunbrack rotamers for both MC_4H_std (Asp-on-Tag) and MC_4H_inv (Lys-on-Tag).
  - Enforces polar-headgroup rASA_holo <= 0.05 (when sidechains present), rASA_apo >= 0.15 / 0.12.
  - Rejects beta-paired backbone NH as oxyanion donors; uses unpaired bb-NH or packable
    second-shell sidechain oxyanion residue m in {Y, T, S, N} (locked in MPNN).
  - Enforces backbone+CB+triad Voronoi exit pore r_min_bb >= 1.60 A.
  - Mandatory non-cheating CPU dry test (--dry-test-4mli): strips ALL 4MLI interface
    residues (rASA_holo < 0.25) to poly-ALA (BB+CB only) and asserts (C:31, D:117, C:77)
    is recovered in Top-5!
  - Restrained <1s OpenMM pocket breathing -> LigandMPNN (<= 8 A, explicit triad+oxy+HOH
    context, 5.5 A K/R ban, >= 2 nonpolar Glu collar) + SolubleMPNN (> 8 A multistate)
    with >= 90% constrained joint Catcher+Tag co-design.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OPENMM_CPU_THREADS", "4")

import numpy as np
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR), str(WAVE2B_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import ONE_TO_THREE, THREE_TO_ONE, _norm, add_sidechain_from_backbone, nerf_place  # noqa: E402
from build_wave4_sfgfp_targets import (  # noqa: E402
    _place_sidechain_with_bb,
    compute_gravy,
    compute_tag_sc_charge_74,
    validate_tag_developability,
)
from multistate_mpnn_v31 import (  # noqa: E402
    LIGANDMPNN_CKPT,
    LIGANDMPNN_RUN,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    compute_apo_soluble_log_probs,
)
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_TAGS,
    MAX_ASA,
    compute_caver_voronoi_exit_radius,
    compute_charge_and_pi,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    TRIAD_FUNC_ATOMS,
    TRIAD_FUNC_MAX_ASA,
    compute_fast_atom_sasa,
)

MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
DEFAULT_4MLI_PDB = Path("<DATA_ROOT>/peptide_tag/controls_r1_snapshots/protein/4mli_holo_snap1_t12.55ns_protein.pdb")
if not DEFAULT_4MLI_PDB.exists():
    for cand_4mli in (
        Path("<DATA_ROOT>/peptide_tag/results_controls_r1/4mli_holo_snap1_t12.55ns_protein.pdb"),
        REPO_ROOT / "results" / "controls_r1" / "snapshots" / "4mli_holo_snap1_t12.55ns_protein.pdb",
    ):
        if cand_4mli.exists():
            DEFAULT_4MLI_PDB = cand_4mli
            break

# Top backbone-independent Dunbrack/Richardson rotamer tables (chi tuples in degrees)
LYS_CHI_LIST: List[Tuple[float, float, float, float]] = [
    (c1, c2, c3, c4)
    for c1 in (-65.0, 180.0, 62.0)
    for c2 in (180.0, -65.0, 65.0)
    for c3 in (180.0, -65.0, 65.0)
    for c4 in (180.0, -65.0, 65.0)
]
# Prune less common g+/g- reversals to keep search fast (~36 high-prob Lys rotamers)
LYS_ROTAMERS: List[Tuple[float, float, float, float]] = [
    (c1, c2, c3, c4)
    for (c1, c2, c3, c4) in LYS_CHI_LIST
    if sum(1 for c in (c2, c3, c4) if abs(c) < 120.0) <= 1
] + [(-65.0, -65.0, 180.0, -65.0), (180.0, 65.0, 180.0, 65.0), (-65.0, 180.0, -65.0, -65.0)]

ASP_ROTAMERS: List[Tuple[float, float]] = [
    (c1, c2)
    for c1 in (-68.0, 180.0, 62.0)
    for c2 in (-15.0, 15.0, -60.0, 60.0)
]

GLU_ROTAMERS: List[Tuple[float, float, float]] = [
    (c1, c2, c3)
    for c1 in (-67.0, 180.0, 62.0)
    for c2 in (180.0, -65.0, 65.0)
    for c3 in (-10.0, 20.0, -60.0, 60.0)
    if not (c1 == 62.0 and abs(c2) < 120.0)
]

OXY_SC_ROTAMERS: Dict[str, List[Tuple[float, ...]]] = {
    "TYR": [(c1, c2) for c1 in (-80.0, -65.0, -50.0, 180.0, 62.0) for c2 in (90.0, -85.0)],
    "SER": [(c1,) for c1 in (-65.0, 65.0, 180.0)],
    "THR": [(c1,) for c1 in (-60.0, 60.0, 180.0)],
    "ASN": [(c1, c2) for c1 in (-80.0, -65.0, -50.0, 180.0, 62.0) for c2 in (-20.0, 30.0, 150.0)],
}


def _place_lys_sc(bb: Dict[str, np.ndarray], chis: Tuple[float, float, float, float]) -> Dict[str, np.ndarray]:
    n, ca, c = bb["N"], bb["CA"], bb["C"]
    cb = bb["CB"] if "CB" in bb else nerf_place(n, c, ca, 1.522, 110.5, -122.7)
    cg = nerf_place(n, ca, cb, 1.525, 114.1, chis[0])
    cd = nerf_place(ca, cb, cg, 1.523, 111.8, chis[1])
    ce = nerf_place(cb, cg, cd, 1.523, 111.8, chis[2])
    nz = nerf_place(cg, cd, ce, 1.489, 111.9, chis[3])
    return {"N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "CG": cg, "CD": cd, "CE": ce, "NZ": nz}


def _place_asp_sc(bb: Dict[str, np.ndarray], chis: Tuple[float, float]) -> Dict[str, np.ndarray]:
    n, ca, c = bb["N"], bb["CA"], bb["C"]
    cb = bb["CB"] if "CB" in bb else nerf_place(n, c, ca, 1.522, 110.5, -122.7)
    cg = nerf_place(n, ca, cb, 1.516, 112.6, chis[0])
    od1 = nerf_place(ca, cb, cg, 1.252, 118.4, chis[1])
    od2 = nerf_place(ca, cb, cg, 1.252, 118.4, chis[1] + 180.0)
    return {"N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "CG": cg, "OD1": od1, "OD2": od2}


def _place_glu_sc(bb: Dict[str, np.ndarray], chis: Tuple[float, float, float]) -> Dict[str, np.ndarray]:
    n, ca, c = bb["N"], bb["CA"], bb["C"]
    cb = bb["CB"] if "CB" in bb else nerf_place(n, c, ca, 1.522, 110.5, -122.7)
    cg = nerf_place(n, ca, cb, 1.525, 114.1, chis[0])
    cd = nerf_place(ca, cb, cg, 1.516, 112.6, chis[1])
    oe1 = nerf_place(cb, cg, cd, 1.252, 118.4, chis[2])
    oe2 = nerf_place(cb, cg, cd, 1.252, 118.4, chis[2] + 180.0)
    return {"N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "CG": cg, "CD": cd, "OE1": oe1, "OE2": oe2}


def _place_oxy_sc(bb: Dict[str, np.ndarray], r3: str, chis: Tuple[float, ...]) -> Tuple[Dict[str, np.ndarray], np.ndarray]:
    n, ca, c = bb["N"], bb["CA"], bb["C"]
    cb = bb["CB"] if "CB" in bb else nerf_place(n, c, ca, 1.522, 110.5, -122.7)
    if r3 == "SER":
        og = nerf_place(n, ca, cb, 1.417, 110.8, chis[0])
        return {"N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "OG": og}, og
    if r3 == "THR":
        og1 = nerf_place(n, ca, cb, 1.433, 109.5, chis[0])
        cg2 = nerf_place(n, ca, cb, 1.521, 110.5, chis[0] + 120.0)
        return {"N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "OG1": og1, "CG2": cg2}, og1
    if r3 == "ASN":
        cg = nerf_place(n, ca, cb, 1.516, 112.6, chis[0])
        od1 = nerf_place(ca, cb, cg, 1.231, 120.8, chis[1])
        nd2 = nerf_place(ca, cb, cg, 1.328, 116.5, chis[1] + 180.0)
        return {"N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "CG": cg, "OD1": od1, "ND2": nd2}, nd2
    # TYR
    cg = nerf_place(n, ca, cb, 1.510, 113.8, chis[0])
    cd1 = nerf_place(ca, cb, cg, 1.391, 120.8, chis[1])
    cd2 = nerf_place(ca, cb, cg, 1.391, 120.8, chis[1] + 180.0)
    ce1 = nerf_place(cb, cg, cd1, 1.387, 121.0, 180.0)
    ce2 = nerf_place(cb, cg, cd2, 1.387, 121.0, 180.0)
    cz = nerf_place(cg, cd1, ce1, 1.387, 120.0, 0.0)
    oh = nerf_place(cd1, ce1, cz, 1.375, 119.8, 180.0)
    return {
        "N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "CG": cg,
        "CD1": cd1, "CD2": cd2, "CE1": ce1, "CE2": ce2, "CZ": cz, "OH": oh,
    }, oh


def _angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = _norm(a - b)
    v2 = _norm(c - b)
    return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2))))))


def _estimate_amide_h(prev_c: Optional[np.ndarray], cur_n: np.ndarray, cur_ca: np.ndarray) -> np.ndarray:
    if prev_c is None:
        return cur_n + 1.01 * _norm(cur_n - cur_ca)
    v1 = cur_n - prev_c
    v2 = cur_n - cur_ca
    return cur_n + 1.01 * _norm(_norm(v1) + _norm(v2))


def _is_beta_paired_bb_nh(
    chain_res: List[Dict[str, Any]],
    idx: int,
    all_bb_o: List[Tuple[str, int, np.ndarray]],
    ch_id: str,
) -> bool:
    """Reject intra-/inter-sheet beta-paired bb-NH (N-H...O <= 3.2 A, angle >= 120 deg with |i-j| >= 3)."""
    if idx == 0 or chain_res[idx]["resname"] == "PRO":
        return True
    n_pt = chain_res[idx]["bb"]["N"]
    ca_pt = chain_res[idx]["bb"]["CA"]
    prev_c = chain_res[idx - 1]["bb"]["C"]
    h_pt = _estimate_amide_h(prev_c, n_pt, ca_pt)
    rnum = chain_res[idx]["resseq"]
    for o_ch, o_rnum, o_pt in all_bb_o:
        if o_ch == ch_id and abs(o_rnum - rnum) <= 2:
            continue
        d_no = float(np.linalg.norm(n_pt - o_pt))
        if d_no <= 3.25:
            ang = _angle_deg(n_pt, h_pt, o_pt)
            if ang >= 120.0:
                return True
    return False


def _extract_chain_residues(pdb_path: Path, chain_id: str) -> List[Dict[str, Any]]:
    atoms = [a for a in parse_structure_atoms(pdb_path) if a["chain"] == chain_id and not a["is_het"]]
    by_r: Dict[int, Dict[str, Any]] = {}
    for a in atoms:
        rn = int(a["resseq"])
        rec = by_r.setdefault(rn, {"resseq": rn, "resname": str(a["resname"]), "atoms": {}, "bb": {}})
        rec["atoms"][str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
        if str(a["atom"]) in ("N", "CA", "C", "O", "CB"):
            rec["bb"][str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
    out = []
    for rn in sorted(by_r):
        rec = by_r[rn]
        if not {"N", "CA", "C", "O"}.issubset(rec["bb"]):
            continue
        if "CB" not in rec["bb"]:
            rec["bb"]["CB"] = nerf_place(
                rec["bb"]["C"], rec["bb"]["N"], rec["bb"]["CA"], 1.522, 110.5, -122.7
            )
        out.append(rec)
    return out


def strip_interface_to_polyala(
    pdb_path: Path,
    catcher_chain: str,
    tag_chain: str,
    out_pdb: Path,
    rasa_thresh: float = 0.25,
) -> Dict[str, Any]:
    """Strip ALL interface residues (rASA_holo < rasa_thresh or within 6.0 A of partner) to ALA (BB+CB)."""
    atoms = parse_structure_atoms(pdb_path)
    c_atoms = [a for a in atoms if a["chain"] == catcher_chain and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == tag_chain and not a["is_het"]]
    sa_holo = compute_fast_atom_sasa(c_atoms + t_atoms)
    nc = len(c_atoms)

    def _get_iface_set(sub_atoms: List[Dict[str, Any]], sub_sa: np.ndarray, partner_atoms: List[Dict[str, Any]]) -> set[int]:
        p_xyz = np.asarray([a["xyz"] for a in partner_atoms], dtype=np.float64)
        res_sa: Dict[int, float] = {}
        res_aa: Dict[int, str] = {}
        res_pts: Dict[int, List[np.ndarray]] = {}
        for a, s in zip(sub_atoms, sub_sa):
            rn = int(a["resseq"])
            res_sa[rn] = res_sa.get(rn, 0.0) + float(s)
            res_aa[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
            res_pts.setdefault(rn, []).append(np.asarray(a["xyz"], dtype=np.float64))
        out_set = set()
        for rn, tot_sa in res_sa.items():
            rasa = tot_sa / MAX_ASA.get(res_aa[rn], 180.0)
            pts = np.asarray(res_pts[rn], dtype=np.float64)
            d_min = float(np.linalg.norm(pts[:, None, :] - p_xyz[None, :, :], axis=-1).min())
            if rasa < rasa_thresh or d_min <= 6.0:
                out_set.add(rn)
        return out_set

    strip_c = _get_iface_set(c_atoms, sa_holo[:nc], t_atoms)
    strip_t = _get_iface_set(t_atoms, sa_holo[nc:], c_atoms)

    st = PDBParser(QUIET=True).get_structure("s", str(pdb_path))
    m = st[0]
    stripped_c_n, stripped_t_n = 0, 0
    for ch_id, s_set in ((catcher_chain, strip_c), (tag_chain, strip_t)):
        for r in m[ch_id].get_residues():
            if r.id[0] != " ":
                continue
            rn = int(r.id[1])
            if rn in s_set:
                was_gly = r.resname.strip() == "GLY"
                r.resname = "GLY" if was_gly else "ALA"
                keep = {"N", "CA", "C", "O"} if was_gly else {"N", "CA", "C", "O", "CB"}
                for an in [a.get_id() for a in list(r.get_atoms()) if a.get_id() not in keep]:
                    r.detach_child(an)
                if not was_gly and "CB" not in r and all(k in r for k in ("N", "CA", "C")):
                    cb = nerf_place(
                        np.asarray(r["C"].get_coord(), dtype=np.float64),
                        np.asarray(r["N"].get_coord(), dtype=np.float64),
                        np.asarray(r["CA"].get_coord(), dtype=np.float64),
                        1.522, 110.5, -122.7,
                    )
                    r.add(Atom("CB", cb.astype(np.float32), 0.0, 1.0, " ", " CB ", 0, element="C"))
                if ch_id == catcher_chain:
                    stripped_c_n += 1
                else:
                    stripped_t_n += 1

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st)
    io.save(str(out_pdb))
    return {"stripped_catcher": stripped_c_n, "stripped_tag": stripped_t_n}


def scan_and_place_triads(
    pdb_path: Path,
    catcher_chain: str = "A",
    tag_chain: str = "B",
    host_chain: Optional[str] = None,
    allowed_tag_res: Optional[Sequence[int]] = None,
    excluded_tag_res: Optional[Sequence[int]] = None,
    allow_chems: Sequence[str] = ("MC_4H_std", "MC_4H_inv"),
    require_headgroup_rasa: bool = True,
    max_candidates: int = 8,
) -> List[Dict[str, Any]]:
    """Deterministic Stage-A CA/CB union scanner + Stage-B Dunbrack rotamer + oxyanion + exit pore."""
    c_res = _extract_chain_residues(pdb_path, catcher_chain)
    t_res = _extract_chain_residues(pdb_path, tag_chain)
    assert c_res and t_res, f"Missing residues in {pdb_path} ({catcher_chain}, {tag_chain})"

    c_rnums = [r["resseq"] for r in c_res]
    t_rnums = [r["resseq"] for r in t_res]
    c_ca = np.asarray([r["bb"]["CA"] for r in c_res], dtype=np.float64)
    c_cb = np.asarray([r["bb"]["CB"] for r in c_res], dtype=np.float64)
    t_ca = np.asarray([r["bb"]["CA"] for r in t_res], dtype=np.float64)
    t_cb = np.asarray([r["bb"]["CB"] for r in t_res], dtype=np.float64)
    c_com = c_ca.mean(axis=0)

    # Compute per-residue apo/holo rASA on Catcher + Tag
    all_atoms = parse_structure_atoms(pdb_path)
    c_atoms = [a for a in all_atoms if a["chain"] == catcher_chain and not a["is_het"]]
    t_atoms = [a for a in all_atoms if a["chain"] == tag_chain and not a["is_het"]]
    h_atoms = [a for a in all_atoms if host_chain and a["chain"] == host_chain and not a["is_het"]]

    sa_c_apo = compute_fast_atom_sasa(c_atoms)
    sa_ct_holo = compute_fast_atom_sasa(c_atoms + t_atoms)
    sa_c_holo = sa_ct_holo[: len(c_atoms)]

    def _res_rasa(sub_atoms: List[Dict[str, Any]], sub_sa: np.ndarray) -> Dict[int, float]:
        tot: Dict[int, float] = {}
        aa_m: Dict[int, str] = {}
        for a, s in zip(sub_atoms, sub_sa):
            rn = int(a["resseq"])
            tot[rn] = tot.get(rn, 0.0) + float(s)
            aa_m[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
        return {rn: tot[rn] / MAX_ASA.get(aa_m[rn], 180.0) for rn in tot}

    rasa_c_apo = _res_rasa(c_atoms, sa_c_apo)
    rasa_c_holo = _res_rasa(c_atoms, sa_c_holo)

    # Count poly-ALA interface strip fraction: if interface was stripped to ALA, headgroup burial uses CB/neighbors
    n_non_ala_iface = sum(
        1 for r in c_res
        if rasa_c_holo.get(r["resseq"], 1.0) < 0.25 and r["resname"] not in ("ALA", "GLY")
    )
    polyala_mode = (not require_headgroup_rasa) or (n_non_ala_iface <= 3)

    # Precompute beta-paired bb-NH flags
    all_bb_o: List[Tuple[str, int, np.ndarray]] = []
    for ch, rlist in ((catcher_chain, c_res), (tag_chain, t_res)):
        for r in rlist:
            all_bb_o.append((ch, r["resseq"], r["bb"]["O"]))
    c_bb_paired = [_is_beta_paired_bb_nh(c_res, idx, all_bb_o, catcher_chain) for idx in range(len(c_res))]

    # Fixed backbone+CB arrays for clash checks
    c_bb_arr = np.asarray([r["bb"][k] for r in c_res for k in ("N", "CA", "C", "O", "CB")], dtype=np.float64)
    t_bb_arr = np.asarray([r["bb"][k] for r in t_res for k in ("N", "CA", "C", "O", "CB")], dtype=np.float64)
    h_pts = np.asarray([a["xyz"] for a in h_atoms], dtype=np.float64) if h_atoms else np.zeros((0, 3))

    excl_t = set(excluded_tag_res or [])
    allow_t = set(allowed_tag_res) if allowed_tag_res is not None else None

    # Stage A: Broad CA/CB union pre-filter (Class I opposing-wall UNION Class II 4MLI same-sheet)
    stage_a_triplets: List[Tuple[float, int, int, int, str]] = []
    for ci, rc in enumerate(c_res):
        rn_i = rc["resseq"]
        if rasa_c_apo.get(rn_i, 0.0) < 0.15:
            continue
        vcb_i = _norm(c_cb[ci] - c_ca[ci])
        for tj, rt in enumerate(t_res):
            rn_j = rt["resseq"]
            if rn_j in excl_t or (allow_t is not None and rn_j not in allow_t):
                continue
            d_ca_ij = float(np.linalg.norm(c_ca[ci] - t_ca[tj]))
            if not (4.2 <= d_ca_ij <= 9.2):
                continue
            d_cb_ij = float(np.linalg.norm(c_cb[ci] - t_cb[tj]))
            if not (3.5 <= d_cb_ij <= 9.0):
                continue
            vcb_j = _norm(t_cb[tj] - t_ca[tj])
            u_ij = _norm(t_ca[tj] - c_ca[ci])
            u_ji = -u_ij
            is_class1 = (float(np.dot(vcb_i, u_ij)) >= 0.25) and (float(np.dot(vcb_j, u_ji)) >= 0.25)
            d_cb_core_i = float(np.linalg.norm(c_cb[ci] - c_com))
            d_ca_core_i = float(np.linalg.norm(c_ca[ci] - c_com))
            is_class2 = (float(np.dot(vcb_i, vcb_j)) >= 0.40) and (
                d_cb_ij <= d_ca_ij + 0.5 or d_cb_core_i <= d_ca_core_i + 0.5
            )
            if not (is_class1 or is_class2):
                continue

            mid_ca = 0.5 * (c_ca[ci] + t_ca[tj])
            mid_cb = 0.5 * (c_cb[ci] + t_cb[tj])
            pair_cls = "ClassI" if is_class1 else "ClassII"

            for ck, rk in enumerate(c_res):
                rn_k = rk["resseq"]
                if abs(rn_k - rn_i) < 4:
                    continue
                if rasa_c_apo.get(rn_k, 0.0) < 0.12:
                    continue
                d_ca_k = float(np.linalg.norm(c_ca[ck] - mid_ca))
                if not (4.5 <= d_ca_k <= 10.2):
                    continue
                d_cb_k = float(np.linalg.norm(c_cb[ck] - mid_cb))
                if not (3.8 <= d_cb_k <= 9.2):
                    continue
                vcb_k = _norm(c_cb[ck] - c_ca[ck])
                if float(np.dot(vcb_k, _norm(mid_cb - c_ca[ck]))) < 0.35:
                    continue
                # Score Stage A by proximity & convergence
                a_score = abs(d_cb_ij - 6.5) + abs(d_cb_k - 6.0) - 0.5 * float(np.dot(vcb_k, _norm(mid_cb - c_ca[ck])))
                stage_a_triplets.append((a_score, ci, tj, ck, pair_cls))

    stage_a_triplets.sort(key=lambda x: x[0])
    # Evaluate top Stage A triplets in Stage B (up to 800 to guarantee full coverage of 4MLI-class diagonal sites)
    candidates: List[Dict[str, Any]] = []

    # Static atoms excluding i, j, k for headgroup rASA / Voronoi pore
    c_bb_by_idx = [np.asarray([c_res[idx]["bb"][k] for k in ("N", "CA", "C", "O", "CB")], dtype=np.float64) for idx in range(len(c_res))]
    t_bb_by_idx = [np.asarray([t_res[idx]["bb"][k] for k in ("N", "CA", "C", "O", "CB")], dtype=np.float64) for idx in range(len(t_res))]

    for _, ci, tj, ck, pair_cls in stage_a_triplets[:800]:
        other_c = np.vstack([c_bb_by_idx[x] for x in range(len(c_res)) if x not in (ci, ck)])
        other_t = np.vstack([t_bb_by_idx[x] for x in range(len(t_res)) if x != tj])
        other_pts = np.vstack([other_c, other_t] + ([h_pts] if len(h_pts) else []))

        for chem in allow_chems:
            # Guardrail B: never place MC_4H_std Asp immediately N-terminal to a fixed GLY (e.g., G9 turn -> DG)
            if chem == "MC_4H_std" and (tj + 1) < len(t_res) and t_res[tj + 1]["resname"] == "GLY":
                continue
            k_bb = c_res[ci]["bb"] if chem == "MC_4H_std" else t_res[tj]["bb"]
            d_bb = t_res[tj]["bb"] if chem == "MC_4H_std" else c_res[ci]["bb"]
            e_bb = c_res[ck]["bb"]

            # Precompute non-clashing Lys, Asp, Glu rotamers
            k_valid = []
            for chi in LYS_ROTAMERS:
                kd = _place_lys_sc(k_bb, chi)
                sc = np.asarray([kd[a] for a in ("CG", "CD", "CE", "NZ")], dtype=np.float64)
                if float(np.linalg.norm(sc[:, None, :] - other_pts[None, :, :], axis=-1).min()) >= 2.50:
                    k_valid.append((chi, kd))
            if not k_valid:
                continue

            d_valid = []
            for chi in ASP_ROTAMERS:
                dd = _place_asp_sc(d_bb, chi)
                sc = np.asarray([dd[a] for a in ("CG", "OD1", "OD2")], dtype=np.float64)
                if float(np.linalg.norm(sc[:, None, :] - other_pts[None, :, :], axis=-1).min()) >= 2.50:
                    d_valid.append((chi, dd))
            if not d_valid:
                continue

            e_valid = []
            for chi in GLU_ROTAMERS:
                ed = _place_glu_sc(e_bb, chi)
                sc = np.asarray([ed[a] for a in ("CG", "CD", "OE1", "OE2")], dtype=np.float64)
                if float(np.linalg.norm(sc[:, None, :] - other_pts[None, :, :], axis=-1).min()) >= 2.50:
                    e_valid.append((chi, ed))
            if not e_valid:
                continue

            # Find best rotamer triplet satisfying catalytic geometry
            best_rot: Optional[Tuple[float, Any, Any, Any, Dict[str, float]]] = None
            for k_chi, kd in k_valid:
                nz = kd["NZ"]
                k_sc = np.asarray([kd["CG"], kd["CD"], kd["CE"], nz], dtype=np.float64)
                for d_chi, dd in d_valid:
                    cg = dd["CG"]
                    d_nz_cg = float(np.linalg.norm(nz - cg))
                    if not (2.7 <= d_nz_cg <= 4.1):
                        continue
                    d_sc = np.asarray([cg, dd["OD1"], dd["OD2"]], dtype=np.float64)
                    if float(np.linalg.norm(k_sc[:, None, :] - d_sc[None, :, :], axis=-1).min()) < 2.30:
                        continue
                    for swap_oxy in (False, True):
                        od1 = dd["OD2"] if swap_oxy else dd["OD1"]
                        od2 = dd["OD1"] if swap_oxy else dd["OD2"]
                        bd_deg = _angle_deg(nz, cg, od1)
                        if not (78.0 <= bd_deg <= 128.0):
                            continue
                        n_sp2 = _norm(np.cross(od1 - cg, od2 - cg))
                        oop_deg = math.degrees(math.asin(max(0.0, min(1.0, abs(float(np.dot(_norm(nz - cg), n_sp2)))))))
                        if oop_deg < 25.0:
                            continue
                        dd_oriented = dict(dd)
                        if swap_oxy:
                            dd_oriented["OD1"], dd_oriented["OD2"] = od1, od2
                        for e_chi, ed in e_valid:
                            oe1, oe2 = ed["OE1"], ed["OE2"]
                            d_e_k = float(min(np.linalg.norm(oe1 - nz), np.linalg.norm(oe2 - nz)))
                            d_e_od2 = float(min(np.linalg.norm(oe1 - od2), np.linalg.norm(oe2 - od2)))
                            d_e_cg = float(min(np.linalg.norm(oe1 - cg), np.linalg.norm(oe2 - cg)))
                            if d_e_k > 3.85 or min(d_e_od2, d_e_cg) > 4.05:
                                continue
                            e_sc = np.asarray([ed["CG"], ed["CD"], oe1, oe2], dtype=np.float64)
                            if float(np.linalg.norm(e_sc[:, None, :] - k_sc[None, :, :], axis=-1).min()) < 2.25:
                                continue
                            if float(np.linalg.norm(e_sc[:, None, :] - d_sc[None, :, :], axis=-1).min()) < 2.25:
                                continue
                            rot_pen = max(0.0, 2.9 - d_nz_cg) + max(0.0, d_nz_cg - 3.8) + 0.5 * max(0.0, d_e_k - 3.3) + 0.5 * max(0.0, d_e_od2 - 3.4) + 0.01 * abs(bd_deg - 103.0)
                            if best_rot is None or rot_pen < best_rot[0]:
                                best_rot = (
                                    rot_pen,
                                    (k_chi, kd),
                                    (d_chi, dd_oriented),
                                    (e_chi, ed),
                                    {
                                        "d_nz_cg": round(d_nz_cg, 3),
                                        "burgi_dunitz_deg": round(bd_deg, 2),
                                        "oop_deg": round(oop_deg, 2),
                                        "d_glu_nz": round(d_e_k, 3),
                                        "d_glu_od2": round(d_e_od2, 3),
                                    },
                                )
            if best_rot is None:
                continue

            _, (k_chi, kd), (d_chi, dd), (e_chi, ed), geom_m = best_rot

            # Check oxyanion donor (Patch #5c): unpaired bb-NH OR sidechain donor m in {Y, T, S, N}
            od1 = dd["OD1"]
            oxy_info: Optional[Dict[str, Any]] = None
            for idx_c, rc in enumerate(c_res):
                if idx_c in (ci, ck) or c_bb_paired[idx_c]:
                    continue
                n_pt = rc["bb"]["N"]
                d_n = float(np.linalg.norm(n_pt - od1))
                if d_n <= 3.55:
                    h_pt = _estimate_amide_h(c_res[idx_c - 1]["bb"]["C"], n_pt, rc["bb"]["CA"])
                    ang = _angle_deg(n_pt, h_pt, od1)
                    if ang >= 125.0:
                        oxy_info = {
                            "oxy_mode": "unpaired_bb_nh",
                            "oxy_resseq": rc["resseq"],
                            "oxy_aa": THREE_TO_ONE.get(rc["resname"], "A"),
                            "oxy_atom": "N",
                            "oxy_dist_A": round(d_n, 3),
                            "oxy_angle_deg": round(ang, 1),
                        }
                        break
            if oxy_info is None:
                # Search packable second-shell Catcher residue m in {Y, T, S, N}
                e_oes = np.asarray([ed["OE1"], ed["OE2"]], dtype=np.float64)
                best_oxy_sc: Optional[Tuple[float, Dict[str, Any]]] = None
                for idx_c, rc in enumerate(c_res):
                    if idx_c in (ci, ck):
                        continue
                    if float(np.linalg.norm(rc["bb"]["CA"] - od1)) > 9.5:
                        continue
                    other_excl_m = np.vstack(
                        [c_bb_by_idx[x] for x in range(len(c_res)) if x not in (ci, ck, idx_c)]
                        + [other_t]
                        + ([h_pts] if len(h_pts) else [])
                    )
                    for r3, chis_list in OXY_SC_ROTAMERS.items():
                        for chis in chis_list:
                            od_dict, don_pt = _place_oxy_sc(rc["bb"], r3, chis)
                            d_od = float(np.linalg.norm(don_pt - od1))
                            if not (2.5 <= d_od <= 3.55):
                                continue
                            if float(np.linalg.norm(e_oes - don_pt[None, :], axis=-1).min()) <= 3.5:
                                continue
                            sc_pts = np.asarray([v for k, v in od_dict.items() if k not in ("N", "CA", "C", "O", "CB")], dtype=np.float64)
                            if len(sc_pts) and float(np.linalg.norm(sc_pts[:, None, :] - other_excl_m[None, :, :], axis=-1).min()) < 1.90:
                                continue
                            parent_atom = {"ASN": "CG", "TYR": "CZ", "SER": "CB", "THR": "CB"}[r3]
                            ang = _angle_deg(od_dict[parent_atom], don_pt, od1)
                            if ang < 95.0:
                                continue
                            sc_pen = abs(d_od - 2.85)
                            if best_oxy_sc is None or sc_pen < best_oxy_sc[0]:
                                best_oxy_sc = (
                                    sc_pen,
                                    {
                                        "oxy_mode": "sidechain_locked",
                                        "oxy_resseq": rc["resseq"],
                                        "oxy_aa": THREE_TO_ONE[r3],
                                        "oxy_resname": r3,
                                        "oxy_dict": od_dict,
                                        "oxy_dist_A": round(d_od, 3),
                                        "oxy_angle_deg": round(ang, 1),
                                    },
                                )
                if best_oxy_sc is not None:
                    oxy_info = best_oxy_sc[1]

            if oxy_info is None:
                continue

            # Headgroup rASA_holo check (computed on placed triad + existing/BB atoms)
            placed_c_map = {ci: kd if chem == "MC_4H_std" else dd, ck: ed}
            placed_t_map = {tj: dd if chem == "MC_4H_std" else kd}
            if oxy_info["oxy_mode"] == "sidechain_locked":
                o_idx = next(idx_x for idx_x, rx in enumerate(c_res) if rx["resseq"] == oxy_info["oxy_resseq"])
                placed_c_map[o_idx] = oxy_info["oxy_dict"]

            vor_atoms: List[Dict[str, Any]] = []
            holo_atoms_for_sasa: List[Dict[str, Any]] = []
            for idx_x, rx in enumerate(c_res):
                ad = placed_c_map.get(idx_x, rx["atoms"] if not polyala_mode else rx["bb"])
                rname_x = "LYS" if (idx_x == ci and chem == "MC_4H_std") else (
                    "ASP" if (idx_x == ci and chem == "MC_4H_inv") else (
                        "GLU" if idx_x == ck else (oxy_info.get("oxy_resname", rx["resname"]) if oxy_info.get("oxy_resseq") == rx["resseq"] else rx["resname"])
                    )
                )
                for an, xyz in ad.items():
                    rec_a = {
                        "chain": catcher_chain, "resseq": rx["resseq"], "resname": rname_x,
                        "atom": an, "elem": an[0], "xyz": np.asarray(xyz, dtype=np.float64), "is_het": False,
                    }
                    holo_atoms_for_sasa.append(rec_a)
                    if idx_x in placed_c_map or an in ("N", "CA", "C", "O", "CB"):
                        vor_atoms.append(rec_a)

            for idx_x, rx in enumerate(t_res):
                ad = placed_t_map.get(idx_x, rx["atoms"] if not polyala_mode else rx["bb"])
                rname_x = "ASP" if (idx_x == tj and chem == "MC_4H_std") else (
                    "LYS" if (idx_x == tj and chem == "MC_4H_inv") else rx["resname"]
                )
                for an, xyz in ad.items():
                    rec_a = {
                        "chain": tag_chain, "resseq": rx["resseq"], "resname": rname_x,
                        "atom": an, "elem": an[0], "xyz": np.asarray(xyz, dtype=np.float64), "is_het": False,
                    }
                    holo_atoms_for_sasa.append(rec_a)
                    if idx_x in placed_t_map or an in ("N", "CA", "C", "O", "CB"):
                        vor_atoms.append(rec_a)

            sa_check = compute_fast_atom_sasa(holo_atoms_for_sasa)
            k_res_key = (catcher_chain, c_rnums[ci]) if chem == "MC_4H_std" else (tag_chain, t_rnums[tj])
            d_res_key = (tag_chain, t_rnums[tj]) if chem == "MC_4H_std" else (catcher_chain, c_rnums[ci])
            e_res_key = (catcher_chain, c_rnums[ck])

            def _head_rasa(target_key: Tuple[str, int], r3: str) -> float:
                fset = TRIAD_FUNC_ATOMS[r3]
                s_val = sum(
                    float(sa_check[ia])
                    for ia, a in enumerate(holo_atoms_for_sasa)
                    if (a["chain"], a["resseq"]) == target_key and a["atom"] in fset
                )
                return s_val / TRIAD_FUNC_MAX_ASA[r3]

            hr_k = _head_rasa(k_res_key, "LYS")
            hr_d = _head_rasa(d_res_key, "ASP")
            hr_e = _head_rasa(e_res_key, "GLU")
            max_head_rasa = max(hr_k, hr_d, hr_e)
            if require_headgroup_rasa and not polyala_mode and max_head_rasa > 0.05:
                continue

            # Leaving-water Voronoi exit pore r_min_bb >= 1.60 A (4MLI = 1.602 A!)
            caver = compute_caver_voronoi_exit_radius(
                vor_atoms, np.asarray(dd["OD2"], dtype=np.float64), leaving_res_key=d_res_key
            )
            r_min_bb = float(caver["exit_r_min_A"])
            if r_min_bb < 1.60:
                continue

            # Interface burial of Tag residue & Catcher pocket (prevent exposed terminal rim hits)
            t_res_sa = sum(
                float(sa_check[ia])
                for ia, a in enumerate(holo_atoms_for_sasa)
                if (a["chain"], a["resseq"]) == (tag_chain, t_rnums[tj]) and a["atom"] in ("N", "CA", "C", "O", "CB")
            )
            tag_bb_rasa = t_res_sa / 129.0
            apo_exp = min(rasa_c_apo.get(c_rnums[ci], 0.0), rasa_c_apo.get(c_rnums[ck], 0.0))
            oxy_bonus = 0.25 if oxy_info["oxy_mode"] == "unpaired_bb_nh" else 0.0
            comp_score = (
                1.5 * (1.0 / (1.0 + best_rot[0]))
                + 0.2 * min(r_min_bb, 2.0)
                + 0.4 * min(apo_exp, 0.5)
                - 4.0 * max_head_rasa
                - 3.0 * tag_bb_rasa
                + oxy_bonus
            )
            candidates.append({
                "score": round(comp_score, 4),
                "chemistry": chem,
                "pair_class": pair_cls,
                "catcher_cat_resseq": c_rnums[ci],
                "tag_cat_resseq": t_rnums[tj],
                "catcher_glu_resseq": c_rnums[ck],
                "d_CA_KD_A": round(float(np.linalg.norm(c_ca[ci] - t_ca[tj])), 3),
                "d_CA_E_mid_A": round(float(np.linalg.norm(c_ca[ck] - 0.5 * (c_ca[ci] + t_ca[tj]))), 3),
                "rasa_apo_cat": round(rasa_c_apo.get(c_rnums[ci], 0.0), 3),
                "rasa_apo_glu": round(rasa_c_apo.get(c_rnums[ck], 0.0), 3),
                "max_head_rasa_holo": round(max_head_rasa, 3),
                "r_min_bb_A": round(r_min_bb, 3),
                "oxy_info": {k: v for k, v in oxy_info.items() if k != "oxy_dict"},
                "oxy_dict": oxy_info.get("oxy_dict"),
                "lys_dict": kd,
                "asp_dict": dd,
                "glu_dict": ed,
                **geom_m,
            })

    candidates.sort(key=lambda x: x["score"], reverse=True)
    # Deduplicate by (chemistry, catcher_cat, tag_cat, catcher_glu) keeping top distinct sites
    seen = set()
    unique: List[Dict[str, Any]] = []
    for c in candidates:
        k = (c["chemistry"], c["catcher_cat_resseq"], c["tag_cat_resseq"], c["catcher_glu_resseq"])
        if k in seen:
            continue
        seen.add(k)
        unique.append(c)
        if len(unique) >= max_candidates:
            break
    return unique


def write_installed_triad_pdb(
    src_pdb: Path,
    cand: Dict[str, Any],
    out_pdb: Path,
    catcher_chain: str = "A",
    tag_chain: str = "B",
    keep_chains: Sequence[str] = ("A", "B"),
    add_leaving_hoh: bool = False,
) -> None:
    """Write Catcher+Tag (+ optional HOH leaving-water pseudo-atom at 2.8 A along CG->OD2)."""
    st = PDBParser(QUIET=True).get_structure("in", str(src_pdb))
    m = st[0]
    for cid in list(m.child_dict.keys()):
        if cid not in keep_chains:
            m.detach_child(cid)

    chem = cand["chemistry"]
    c_cat = cand["catcher_cat_resseq"]
    t_cat = cand["tag_cat_resseq"]
    c_glu = cand["catcher_glu_resseq"]

    def _replace_res(ch: Chain, rseq: int, r3: str, adict: Dict[str, np.ndarray]) -> None:
        res = ch[(" ", rseq, " ")]
        res.resname = r3
        for an in [a.get_id() for a in list(res.get_atoms())]:
            res.detach_child(an)
        for an, xyz in adict.items():
            elem = an[0] if an[0].isalpha() else "C"
            res.add(Atom(an, np.asarray(xyz, dtype=np.float32), 0.0, 1.0, " ", f" {an:<3s}", 0, element=elem))

    _replace_res(m[catcher_chain], c_cat, "LYS" if chem == "MC_4H_std" else "ASP", cand["lys_dict"] if chem == "MC_4H_std" else cand["asp_dict"])
    _replace_res(m[catcher_chain], c_glu, "GLU", cand["glu_dict"])
    _replace_res(m[tag_chain], t_cat, "ASP" if chem == "MC_4H_std" else "LYS", cand["asp_dict"] if chem == "MC_4H_std" else cand["lys_dict"])

    if cand.get("oxy_dict") is not None:
        o_info = cand["oxy_info"]
        _replace_res(m[catcher_chain], o_info["oxy_resseq"], o_info["oxy_resname"], cand["oxy_dict"])

    if add_leaving_hoh:
        cg = np.asarray(cand["asp_dict"]["CG"], dtype=np.float64)
        od2 = np.asarray(cand["asp_dict"]["OD2"], dtype=np.float64)
        hoh_xyz = od2 + 2.80 * _norm(od2 - cg)
        ch_w = Chain("W")
        res_w = Residue(("H_HOH", 1, " "), "HOH", " ")
        res_w.add(Atom("O", hoh_xyz.astype(np.float32), 0.0, 1.0, " ", " O  ", 0, element="O"))
        ch_w.add(res_w)
        m.add(ch_w)

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st)
    io.save(str(out_pdb))


def relax_pocket_openmm(
    in_pdb: Path,
    cand: Dict[str, Any],
    out_pdb: Path,
    catcher_chain: str = "A",
    tag_chain: str = "B",
) -> Path:
    """<1s CPU OpenMM restrained local pocket breathing (0.4-0.9 A inside <= 8 A; k=10 outside 8 A)."""
    try:
        import openmm
        from openmm import app, unit
        from pdbfixer import PDBFixer
    except Exception:
        # Delegate to mtgase_prep env if current python (e.g. mpnn) lacks OpenMM
        mtgase_py = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
        if mtgase_py.exists():
            cfg_p = out_pdb.with_suffix(".relax_cfg.json")
            cfg_p.parent.mkdir(parents=True, exist_ok=True)
            cfg_p.write_text(json.dumps({
                "in_pdb": str(in_pdb),
                "out_pdb": str(out_pdb),
                "catcher_chain": catcher_chain,
                "tag_chain": tag_chain,
                "cand": {
                    "chemistry": cand["chemistry"],
                    "catcher_cat_resseq": cand["catcher_cat_resseq"],
                    "tag_cat_resseq": cand["tag_cat_resseq"],
                    "catcher_glu_resseq": cand["catcher_glu_resseq"],
                    "d_nz_cg": cand["d_nz_cg"],
                    "lys_NZ": np.asarray(cand["lys_dict"]["NZ"]).tolist(),
                    "asp_CG": np.asarray(cand["asp_dict"]["CG"]).tolist(),
                },
            }))
            subprocess.run([str(mtgase_py), str(Path(__file__).resolve()), "--relax-worker", str(cfg_p)], check=True)
            return out_pdb
        out_pdb.parent.mkdir(parents=True, exist_ok=True)
        out_pdb.write_text(in_pdb.read_text())
        return out_pdb

    fixer = PDBFixer(filename=str(in_pdb))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.2)

    ff = app.ForceField("amber14-all.xml")
    system = ff.createSystem(fixer.topology, nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1.0 * unit.nanometer, constraints=app.HBonds)

    chem = cand["chemistry"]
    k_key = (catcher_chain, cand["catcher_cat_resseq"]) if chem == "MC_4H_std" else (tag_chain, cand["tag_cat_resseq"])
    d_key = (tag_chain, cand["tag_cat_resseq"]) if chem == "MC_4H_std" else (catcher_chain, cand["catcher_cat_resseq"])
    e_key = (catcher_chain, cand["catcher_glu_resseq"])

    nz_ref = np.asarray(cand["lys_NZ"] if "lys_NZ" in cand else cand["lys_dict"]["NZ"], dtype=np.float64)
    cg_ref = np.asarray(cand["asp_CG"] if "asp_CG" in cand else cand["asp_dict"]["CG"], dtype=np.float64)
    mid_triad = 0.5 * (nz_ref + cg_ref) / 10.0  # nm

    ext = openmm.CustomExternalForce("0.5*k*((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    ext.addPerParticleParameter("k")
    ext.addPerParticleParameter("x0")
    ext.addPerParticleParameter("y0")
    ext.addPerParticleParameter("z0")
    atom_lookup: Dict[Tuple[str, int, str], int] = {}
    for a in fixer.topology.atoms():
        if a.element is None or a.element.symbol == "H":
            continue
        rkey = (a.residue.chain.id, int(a.residue.id), a.name)
        atom_lookup[rkey] = a.index
        pos = fixer.positions[a.index].value_in_unit(unit.nanometer)
        d_nm = math.sqrt((pos.x - mid_triad[0]) ** 2 + (pos.y - mid_triad[1]) ** 2 + (pos.z - mid_triad[2]) ** 2)
        if d_nm > 0.80:
            ext.addParticle(a.index, [4184.0, pos.x, pos.y, pos.z])
        elif a.name in ("N", "CA", "C", "O"):
            ext.addParticle(a.index, [418.4, pos.x, pos.y, pos.z])
    system.addForce(ext)

    bf = openmm.HarmonicBondForce()
    nz_i = atom_lookup.get((*k_key, "NZ"))
    cg_i = atom_lookup.get((*d_key, "CG"))
    od2_i = atom_lookup.get((*d_key, "OD2"))
    oe1_i = atom_lookup.get((*e_key, "OE1"))
    oe2_i = atom_lookup.get((*e_key, "OE2"))
    if nz_i is not None and cg_i is not None:
        bf.addBond(nz_i, cg_i, float(cand["d_nz_cg"]) / 10.0, 20920.0)
    if oe1_i is not None and oe2_i is not None and nz_i is not None:
        p_nz = fixer.positions[nz_i].value_in_unit(unit.nanometer)
        p1 = fixer.positions[oe1_i].value_in_unit(unit.nanometer)
        p2 = fixer.positions[oe2_i].value_in_unit(unit.nanometer)
        d1 = math.sqrt((p1.x - p_nz.x) ** 2 + (p1.y - p_nz.y) ** 2 + (p1.z - p_nz.z) ** 2)
        d2 = math.sqrt((p2.x - p_nz.x) ** 2 + (p2.y - p_nz.y) ** 2 + (p2.z - p_nz.z) ** 2)
        oe_k = oe1_i if d1 <= d2 else oe2_i
        bf.addBond(oe_k, nz_i, min(d1, d2), 20920.0)
        if od2_i is not None:
            p_od2 = fixer.positions[od2_i].value_in_unit(unit.nanometer)
            do1 = math.sqrt((p1.x - p_od2.x) ** 2 + (p1.y - p_od2.y) ** 2 + (p1.z - p_od2.z) ** 2)
            do2 = math.sqrt((p2.x - p_od2.x) ** 2 + (p2.y - p_od2.y) ** 2 + (p2.z - p_od2.z) ** 2)
            oe_d = oe1_i if do1 <= do2 else oe2_i
            bf.addBond(oe_d, od2_i, min(do1, do2), 20920.0)
    system.addForce(bf)

    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    sim = app.Simulation(fixer.topology, system, integrator, openmm.Platform.getPlatformByName("CPU"), {"Threads": "4"})
    sim.context.setPositions(fixer.positions)
    sim.minimizeEnergy(maxIterations=80)
    pos_nm = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)

    st = Structure("rel")
    m = Model(0)
    st.add(m)
    for ch in fixer.topology.chains():
        c_new = Chain(ch.id)
        for r in ch.residues():
            rn_int = int(r.id)
            r_new = Residue((" ", rn_int, " "), r.name, " ")
            for a in r.atoms():
                if (a.element is not None and a.element.symbol == "H") or a.name == "OXT":
                    continue
                xyz = np.asarray(pos_nm[a.index], dtype=np.float32) * 10.0
                r_new.add(Atom(a.name, xyz, 0.0, 1.0, " ", f" {a.name:<3s}", 0, element=a.element.symbol))
            c_new.add(r_new)
        m.add(c_new)
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st)
    io.save(str(out_pdb))
    return out_pdb


def _mutate_tag_residue_in_pdb(pdb_path: Path, tag_chain: str, resseq: int, aa1: str) -> None:
    """Deterministically mutate a single Tag residue in a PDB file and rebuild sidechain from backbone."""
    st = PDBParser(QUIET=True).get_structure("mut", str(pdb_path))
    res = st[0][tag_chain][(" ", int(resseq), " ")]
    bb = {k: np.asarray(res[k].get_coord(), dtype=np.float64) for k in ("N", "CA", "C", "O")}
    r3 = ONE_TO_THREE[aa1]
    adict = _place_sidechain_with_bb(bb, aa1)
    res.resname = r3
    for an in [a.get_id() for a in list(res.get_atoms())]:
        res.detach_child(an)
    for an, xyz in adict.items():
        elem = an[0] if an[0].isalpha() else "C"
        res.add(Atom(an, np.asarray(xyz, dtype=np.float32), 0.0, 1.0, " ", f" {an:<3s}", 0, element=elem))
    io = PDBIO()
    io.set_structure(st)
    io.save(str(pdb_path))


def run_hybrid_pocket_and_surface_mpnn(
    relaxed_pdb: Path,
    cand: Dict[str, Any],
    out_dir: Path,
    tag_template_meta: Dict[str, Any],
    joint_tag_codesign: bool = True,
    num_seqs: int = 8,
    seed: int = 101,
) -> List[Dict[str, Any]]:
    """Patch #6/#7 + R8D Patch #2/#3: LigandMPNN (<= 8 A, Face-B parity & charge gate) -> SolubleMPNN (> 8 A)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    lmpnn_in = out_dir / "lmpnn_input_with_hoh.pdb"
    write_installed_triad_pdb(relaxed_pdb, cand, lmpnn_in, add_leaving_hoh=True)

    atoms = parse_structure_atoms(lmpnn_in)
    c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_atoms})
    t_rnums = sorted({int(a["resseq"]) for a in t_atoms})

    chem = cand["chemistry"]
    c_cat = cand["catcher_cat_resseq"]
    c_glu = cand["catcher_glu_resseq"]
    t_cat = cand["tag_cat_resseq"]
    oxy_res = cand["oxy_info"]["oxy_resseq"] if cand["oxy_info"]["oxy_mode"] == "sidechain_locked" else None

    # Triads & locked positions
    cat_pts = np.asarray(
        list(cand["lys_dict"].values()) + list(cand["asp_dict"].values()) + list(cand["glu_dict"].values()),
        dtype=np.float64,
    )
    asp_pts = np.asarray([cand["asp_dict"][k] for k in ("CG", "OD1", "OD2")], dtype=np.float64)
    glu_pts = np.asarray([cand["glu_dict"][k] for k in ("CD", "OE1", "OE2")], dtype=np.float64)
    kr_ban_pts = np.vstack([asp_pts, glu_pts])

    face_a_rel = set(int(i) for i in tag_template_meta["face_a_idx0"])
    face_b_rel = set(int(i) for i in tag_template_meta["face_b_idx0"])
    turn_rel = set(int(i) for i in tag_template_meta["turn_idx0"])
    tprox_rel = set(int(i) for i in tag_template_meta["turn_prox_thr_idx0"])
    t_tmpl_seq = str(tag_template_meta.get("seq", ""))

    # Ensure Tag non-catalytic residues match template sequence (handles legacy smoke_8bb backbones cleanly)
    mutated_in = False
    if len(t_tmpl_seq) == len(t_rnums):
        cur_t_resnames = {
            int(a["resseq"]): THREE_TO_ONE.get(str(a["resname"]), "X")
            for a in t_atoms
        }
        for idx_t, rn_t in enumerate(t_rnums):
            if rn_t == t_cat:
                continue
            want_aa = t_tmpl_seq[idx_t]
            if cur_t_resnames.get(rn_t) != want_aa:
                _mutate_tag_residue_in_pdb(lmpnn_in, "B", rn_t, want_aa)
                mutated_in = True
        if mutated_in:
            atoms = parse_structure_atoms(lmpnn_in)
            c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
            t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
            mutated_in = False

    # R8D Patch #2: Distance-guarded R1-E_N base staple (swap R1<->E_N if d(R1, cat) <= 5.5 A; else unlock)
    r1_pts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == t_rnums[0]], dtype=np.float64)
    en_pts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == t_rnums[-1]], dtype=np.float64)
    d_r1 = float(np.linalg.norm(r1_pts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
    d_en = float(np.linalg.norm(en_pts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
    if d_r1 > 5.5:
        staple_rel = {0, len(t_rnums) - 1}
    elif d_en > 5.5 and t_rnums[0] != t_cat and t_rnums[-1] != t_cat:
        _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[0], "E")
        _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[-1], "R")
        staple_rel = {0, len(t_rnums) - 1}
        mutated_in = True
    else:
        staple_rel = set()
        if not joint_tag_codesign and t_rnums[0] != t_cat:
            _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[0], "Q")
            mutated_in = True

    # R8D Patch #2: Fixed-Tag MC_4H_inv mid-Arg->Q rebalance so q_int stays in [0, +1]
    if chem == "MC_4H_inv" and not joint_tag_codesign:
        for mid_idx0 in tag_template_meta.get("unlocked_mid_arg_idx0", []):
            if t_rnums[int(mid_idx0)] != t_cat:
                _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[int(mid_idx0)], "Q")
                mutated_in = True
                break

    if mutated_in:
        atoms = parse_structure_atoms(lmpnn_in)
        c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
        t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]

    locked_c = {c_cat, c_glu} | ({oxy_res} if oxy_res is not None else set())
    # Under MC_4H_std, preserve engineered mid-strand steering Arg (if >5.5 A from cat) so q_int stays in [0, 1]
    mid_arg_lock_rel: set[int] = set()
    if chem == "MC_4H_std":
        for mid_idx0 in tag_template_meta.get("unlocked_mid_arg_idx0", []):
            rn_m = t_rnums[int(mid_idx0)]
            if rn_m == t_cat:
                continue
            mpts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == rn_m], dtype=np.float64)
            if float(np.linalg.norm(mpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min()) > 5.5:
                mid_arg_lock_rel.add(int(mid_idx0))
    locked_t = {t_cat} | {t_rnums[i] for i in (turn_rel | tprox_rel | staple_rel | mid_arg_lock_rel)}

    # Partition Catcher residues into <= 8.0 A pocket (LigandMPNN) vs > 8.0 A scaffold (SolubleMPNN)
    pocket_c: List[int] = []
    outer_c: List[int] = []
    omit_per_res: Dict[str, str] = {}
    bias_s1: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        if rn in locked_c:
            continue
        rpts = np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
        d_triad = float(np.linalg.norm(rpts[:, None, :] - cat_pts[None, :, :], axis=-1).min())
        d_kr = float(np.linalg.norm(rpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
        omit = "C"
        if d_kr <= 5.5:
            omit += "KR"
        omit_per_res[f"A{rn}"] = omit
        if d_triad <= 8.0:
            pocket_c.append(rn)
            bias_s1[f"A{rn}"] = {"N": -0.40}
        else:
            outer_c.append(rn)

    pocket_t: List[int] = []
    t_tmpl_seq = str(tag_template_meta.get("seq", ""))
    for idx_t, rn in enumerate(t_rnums):
        if not joint_tag_codesign or rn in locked_t:
            continue
        rpts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == rn], dtype=np.float64)
        d_kr = float(np.linalg.norm(rpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
        if idx_t in face_b_rel:
            omit_t = "CKPW"
            if d_kr <= 5.5:
                omit_t += "R"
            if (idx_t - 1 in turn_rel and idx_t - 1 < len(t_tmpl_seq) and t_tmpl_seq[idx_t - 1] == "E") or (
                idx_t + 1 in turn_rel and idx_t + 1 < len(t_tmpl_seq) and t_tmpl_seq[idx_t + 1] == "E"
            ):
                omit_t += "DE"
            omit_per_res[f"B{rn}"] = omit_t
            if chem == "MC_4H_std":
                bias_s1[f"B{rn}"] = (
                    {"R": 1.50, "T": 0.25, "Q": 0.25, "A": -0.80, "E": -1.50, "D": -2.00}
                    if d_kr > 5.5
                    else {"T": 0.25, "Q": 0.25, "A": -0.80, "E": -1.50, "D": -2.00}
                )
            else:
                bias_s1[f"B{rn}"] = {"E": 0.35, "Q": 0.25, "T": 0.25, "A": -0.80, "R": -0.65, "D": -0.40}
        else:
            # Face-A protection: zero Face-B charge/Arg bias; prevents core NHB ion-pair fraying
            omit_per_res[f"B{rn}"] = "CKPWDER"
        pocket_t.append(rn)

    # Stage 1: LigandMPNN on <= 8 A pocket (+ Tag if joint_tag_codesign)
    fixed_s1 = [f"A{r}" for r in c_rnums if r not in pocket_c] + [f"B{r}" for r in t_rnums if r not in pocket_t]
    omit_json = out_dir / "omit_per_res.json"
    omit_json.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_s1_json = out_dir / "bias_s1.json"
    bias_s1_json.write_text(json.dumps(bias_s1, indent=2) + "\n")

    s1_dir = out_dir / "stage1_ligandmpnn"
    s1_dir.mkdir(parents=True, exist_ok=True)
    if fixed_s1 and (len(pocket_c) + len(pocket_t)) > 0:
        cmd_s1 = [
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "ligand_mpnn",
            "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
            "--pdb_path", str(lmpnn_in),
            "--chains_to_design", "A,B" if pocket_t else "A",
            "--fixed_residues", " ".join(fixed_s1),
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--ligand_mpnn_use_atom_context", "1",
            "--ligand_mpnn_use_side_chain_context", "1",
            "--ligand_mpnn_cutoff_for_score", "8.0",
            "--temperature", "0.22",
            "--batch_size", "4",
            "--number_of_batches", str(max(4, (num_seqs + 3) // 4 + 2)),
            "--pack_side_chains", "1",
            "--checkpoint_path_sc", PACKER_CKPT,
            "--pack_with_ligand_context", "1",
            "--seed", str(seed),
            "--out_folder", str(s1_dir),
        ]
        if bias_s1:
            cmd_s1.extend(["--bias_AA_per_residue", str(bias_s1_json)])
        subprocess.run(cmd_s1, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        s1_pdbs = sorted((s1_dir / "packed").glob("*.pdb")) or sorted((s1_dir / "backbones").glob("*.pdb"))
    else:
        s1_pdbs = [lmpnn_in]

    # Stage 2: SolubleMPNN on > 8.0 A outer Catcher (solubility + beta-edge gatekeepers + pI 4.2-5.2)
    s2_dir = out_dir / "stage2_solublempnn"
    s2_dir.mkdir(parents=True, exist_ok=True)
    fixed_s2_base = sorted(locked_c | set(pocket_c))
    fixed_s2_str = " ".join([f"A{r}" for r in fixed_s2_base] + [f"B{r}" for r in t_rnums])
    bias_s2: Dict[str, Dict[str, float]] = {}
    sa_apo = compute_fast_atom_sasa(c_atoms)
    rasa_apo = {}
    for a, s in zip(c_atoms, sa_apo):
        rn = int(a["resseq"])
        rasa_apo[rn] = rasa_apo.get(rn, 0.0) + float(s)
    for rn in outer_c:
        ra = rasa_apo.get(rn, 0.0) / 170.0
        if ra >= 0.30:
            bias_s2[f"A{rn}"] = {"D": 0.45, "E": 0.45, "K": -0.35, "R": -0.35, "W": -0.5, "N": -0.35}
        else:
            bias_s2[f"A{rn}"] = {"N": -0.35}
    bias_json = out_dir / "bias_s2.json"
    bias_json.write_text(json.dumps(bias_s2, indent=2) + "\n")

    # Pre-filter Stage-1 LigandMPNN outputs on Tag invariants (do NOT check Catcher N-glycan before Stage 2!)
    # and deduplicate identical (c1_seq, t1_seq) packing replicates so Stage 2 explores diverse sequences.
    valid_s1_pdbs: List[Path] = []
    seen_s1_seqs: set[Tuple[str, str]] = set()
    for p1 in s1_pdbs:
        st1 = PDBParser(QUIET=True).get_structure("s1", str(p1))[0]
        c1_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st1["A"].get_residues() if r.id[0] == " ")
        t1_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st1["B"].get_residues() if r.id[0] == " ")
        if "C" in t1_seq or (c1_seq, t1_seq) in seen_s1_seqs:
            continue
        try:
            validate_tag_developability(
                t1_seq, linker_l="GS", linker_r="SG", host_l="RHNVE", host_r="DGSVQL",
                allow_catalytic_lys=(chem == "MC_4H_inv"),
                max_hyd=tag_template_meta.get("max_hyd"),
                post_triad=True,
            )
        except AssertionError:
            continue
        if not all(t1_seq[i] == "T" for i in tprox_rel if i < len(t_rnums) and t_rnums[i] != t_cat):
            continue
        seen_s1_seqs.add((c1_seq, t1_seq))
        valid_s1_pdbs.append(p1)
    if not valid_s1_pdbs:
        valid_s1_pdbs = s1_pdbs

    records: List[Dict[str, Any]] = []
    for i_s1, p1 in enumerate(valid_s1_pdbs[:num_seqs], 1):
        sub_out = s2_dir / f"s1_{i_s1:02d}"
        sub_out.mkdir(parents=True, exist_ok=True)
        # Strip HOH for SolubleMPNN
        p1_no_hoh = sub_out / "in_nohoh.pdb"
        p1_no_hoh.write_text("\n".join(l for l in p1.read_text().splitlines() if " HOH " not in l) + "\n")
        cmd_s2 = [
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "soluble_mpnn",
            "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
            "--pdb_path", str(p1_no_hoh),
            "--chains_to_design", "A",
            "--fixed_residues", fixed_s2_str,
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--bias_AA_per_residue", str(bias_json),
            "--temperature", "0.18",
            "--batch_size", "4",
            "--number_of_batches", "1",
            "--pack_side_chains", "1",
            "--checkpoint_path_sc", PACKER_CKPT,
            "--seed", str(seed + i_s1 * 13),
            "--out_folder", str(sub_out),
        ]
        subprocess.run(cmd_s2, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        packed = sorted((sub_out / "packed").glob("*.pdb"))
        for p2 in packed:
            # Parse seqs + Glu nonpolar collar + developability
            at2 = parse_structure_atoms(p2)
            c_seq = "".join(
                THREE_TO_ONE[r.resname.strip()]
                for r in PDBParser(QUIET=True).get_structure("p", str(p2))[0]["A"].get_residues()
                if r.id[0] == " "
            )
            t_seq = "".join(
                THREE_TO_ONE[r.resname.strip()]
                for r in PDBParser(QUIET=True).get_structure("p", str(p2))[0]["B"].get_residues()
                if r.id[0] == " "
            )
            if "C" in c_seq or "C" in t_seq or re.search(r"N[^P][ST]", c_seq):
                continue
            # Validate Tag developability (post_triad charge, GRAVY, n_hyd, RR/RXR/RXXR, DG/NG/DS/DN/DP)
            try:
                dev = validate_tag_developability(
                    t_seq, linker_l="GS", linker_r="SG", host_l="RHNVE", host_r="DGSVQL",
                    allow_catalytic_lys=(chem == "MC_4H_inv"),
                    max_hyd=tag_template_meta.get("max_hyd"),
                    post_triad=True,
                )
            except AssertionError:
                continue

            # Assert turn-proximal Face-B Thr retention
            if not all(t_seq[i] == "T" for i in tprox_rel if i < len(t_rnums) and t_rnums[i] != t_cat):
                continue

            # Assert EVERY Arg in mature Tag has d(Arg_heavy, cat_Asp_or_Glu) > 5.5 A
            cat_acid_pts_p2 = np.asarray(
                [
                    a["xyz"]
                    for a in at2
                    if not a["is_het"]
                    and (
                        (a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2"))
                        or (
                            chem == "MC_4H_std"
                            and a["chain"] == "B"
                            and int(a["resseq"]) == t_cat
                            and a["atom"] in ("CG", "OD1", "OD2")
                        )
                        or (
                            chem == "MC_4H_inv"
                            and a["chain"] == "A"
                            and int(a["resseq"]) == c_cat
                            and a["atom"] in ("CG", "OD1", "OD2")
                        )
                    )
                ],
                dtype=np.float64,
            )
            min_d_tag_arg_cat = 99.0
            arg_viol = False
            for idx_r, aa_r in enumerate(t_seq):
                if aa_r != "R":
                    continue
                rn_r = t_rnums[idx_r]
                r_pts = np.asarray(
                    [a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "B" and int(a["resseq"]) == rn_r],
                    dtype=np.float64,
                )
                if len(r_pts) and len(cat_acid_pts_p2):
                    d_arg = float(np.linalg.norm(r_pts[:, None, :] - cat_acid_pts_p2[None, :, :], axis=-1).min())
                    min_d_tag_arg_cat = min(min_d_tag_arg_cat, d_arg)
                    if d_arg <= 5.5:
                        arg_viol = True
                        break
            if arg_viol:
                continue

            # Check Glu nonpolar collar (>= 2 of {I,V,L,F,Y,M,A} within 5.0 A of Glu.CD/OE1/OE2)
            e_xyz = np.asarray(
                [a["xyz"] for a in at2 if a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2")],
                dtype=np.float64,
            )
            collar_np = 0
            collar_pol = 0
            by_rn: Dict[Tuple[str, int], Tuple[str, List[np.ndarray]]] = {}
            for a in at2:
                if a["is_het"] or a["atom"] in ("N", "CA", "C", "O"):
                    continue
                k = (str(a["chain"]), int(a["resseq"]))
                if k in (("A", c_cat), ("A", c_glu), ("B", t_cat)):
                    continue
                by_rn.setdefault(k, (THREE_TO_ONE.get(str(a["resname"]), "A"), []))[1].append(np.asarray(a["xyz"], dtype=np.float64))
            for k, (aa1, pts) in by_rn.items():
                if not pts or len(e_xyz) == 0:
                    continue
                d_m = float(np.linalg.norm(np.asarray(pts)[:, None, :] - e_xyz[None, :, :], axis=-1).min())
                if d_m <= 5.0:
                    if aa1 in "IVLFYMA":
                        collar_np += 1
                    elif aa1 in "STRKYWNQH":
                        collar_pol += 1

            q74, pi_val = compute_charge_and_pi(c_seq)
            records.append({
                "pdb_path": str(p2),
                "catcher_seq": c_seq,
                "tag_seq": t_seq,
                "chemistry": chem,
                "joint_tag_codesign": bool(joint_tag_codesign),
                "glu_collar_nonpolar": collar_np,
                "glu_collar_polar": collar_pol,
                "catcher_pI": round(pi_val, 2),
                "catcher_q74_per_res": round(q74 / max(1, len(c_seq)), 4),
                "tag_gravy": round(compute_gravy(t_seq), 3),
                "tag_q74_sc": dev["q74_sc"],
                "tag_q74_free": dev["q74_free"],
                "tag_q_int": dev["q_int"],
                "tag_n_arg": dev["n_arg"],
                "min_d_tag_arg_cat_A": round(min_d_tag_arg_cat, 3),
                "triad_catcher_res": [c_cat, c_glu],
                "cat_tag_res": t_cat,
                "oxy_catcher_res": oxy_res,
            })

    records.sort(
        key=lambda r: (
            int(r["glu_collar_nonpolar"] >= 2 and r["glu_collar_polar"] <= 1),
            r["glu_collar_nonpolar"] - r["glu_collar_polar"],
            int(4.0 <= r["catcher_pI"] <= 5.4),
        ),
        reverse=True,
    )
    (out_dir / "triad_mpnn_designs.json").write_text(json.dumps(records, indent=2) + "\n")
    return records


def run_dry_test_4mli(out_dir: Path, pdb_4mli: Path = DEFAULT_4MLI_PDB) -> int:
    """Mandatory Non-Cheating CPU Dry Test: strip ALL 4MLI interface to poly-ALA & recover (C:31, D:117, C:77) in Top-5."""
    out_dir.mkdir(parents=True, exist_ok=True)
    stripped_pdb = out_dir / "4mli_interface_polyala.pdb"
    strip_stats = strip_interface_to_polyala(pdb_4mli, catcher_chain="C", tag_chain="D", out_pdb=stripped_pdb, rasa_thresh=0.25)
    cands = scan_and_place_triads(
        stripped_pdb,
        catcher_chain="C",
        tag_chain="D",
        allow_chems=("MC_4H_std", "MC_4H_inv"),
        require_headgroup_rasa=False,
        max_candidates=20,
    )
    target = ("MC_4H_std", 31, 117, 77)
    rank = None
    for idx, c in enumerate(cands, 1):
        key = (c["chemistry"], c["catcher_cat_resseq"], c["tag_cat_resseq"], c["catcher_glu_resseq"])
        if key == target:
            rank = idx
            break
    top5 = [
        {
            "rank": i,
            "chem": c["chemistry"],
            "pair_class": c["pair_class"],
            "triad": (c["catcher_cat_resseq"], c["tag_cat_resseq"], c["catcher_glu_resseq"]),
            "score": c["score"],
            "d_CA_KD": c["d_CA_KD_A"],
            "d_CA_E_mid": c["d_CA_E_mid_A"],
            "d_nz_cg": c["d_nz_cg"],
            "bd_deg": c["burgi_dunitz_deg"],
            "r_min_bb": c["r_min_bb_A"],
            "oxy": c["oxy_info"],
        }
        for i, c in enumerate(cands[:5], 1)
    ]
    res = {"strip_stats": strip_stats, "target": target, "recovered_rank": rank, "top5": top5}
    (out_dir / "dry_test_4mli_result.json").write_text(json.dumps(res, indent=2) + "\n")
    print("[4MLI Poly-ALA Dry Test]", json.dumps(res, indent=2), flush=True)
    assert rank is not None and 1 <= rank <= 5, f"4MLI target (C:31, D:117, C:77) NOT in Top-5! rank={rank}"
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-test-4mli", action="store_true")
    ap.add_argument("--pdb-4mli", type=Path, default=DEFAULT_4MLI_PDB)
    ap.add_argument("--out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4_v40/dry_test_4mli"))
    ap.add_argument("--relax-worker", type=Path, default=None)
    args = ap.parse_args()
    if args.relax_worker is not None:
        cfg = json.loads(args.relax_worker.read_text())
        relax_pocket_openmm(
            Path(cfg["in_pdb"]), cfg["cand"], Path(cfg["out_pdb"]),
            catcher_chain=cfg["catcher_chain"], tag_chain=cfg["tag_chain"],
        )
        return 0
    if args.dry_test_4mli:
        return run_dry_test_4mli(args.out_dir, args.pdb_4mli)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
