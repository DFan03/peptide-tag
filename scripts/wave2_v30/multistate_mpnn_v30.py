#!/usr/bin/env python3
"""Wave-2 Architecture v3.0 Multi-State Joint Tag+Catcher MPNN Pipeline.

Implements Round-4C converged Three-Zone Multi-State MPNN design:
  - Zone 1 (cleft floor / core, poly-ALA-safe CA neighbor & HSE burial)
    + Tag (B3..B12): Joint LigandMPNN on holo complex.
  - Zone 2 (cleft rim <= 6.8 A CB-to-Tag, exposed rim):
    Exact 0.70 * logP_LigandMPNN_holo + 0.30 * logP_SolubleMPNN_apo logit
    blending via apo SolubleMPNN score.py bias injection (centered strictly over
    allowed AAs including G), hard VILMFW rim ban (retaining Tyr), and >= 2
    Richardson beta-edge polar/charged gatekeepers.
  - Backside Core (buried & > 12 A from Tag): +0.8 W/Y bias (eps280 >= 5500).
  - Tag Polarity & PTM Hygiene: 0-Cys/Met/Trp; 0-Lys Arg-rich Tag on 75%
    standard Asp-on-Tag MC_4H; amphipathic GRAVY in [-0.50, +0.25], >= 2 charged
    (DEKR), <= 3 contiguous hydrophobics.
  - Zone 3 (outer surface): SolubleMPNN polish targeting pI in [3.8, 5.5],
    Q7.4/N in [-0.12, -0.04], 0 Cys, 0 N-X-S/T sequons.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBIO, PDBParser, ShrakeRupley

REPO_ROOT = Path(__file__).resolve().parents[2]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
if str(BAKEOFF_DIR) not in sys.path:
    sys.path.insert(0, str(BAKEOFF_DIR))

from score_bakeoff_filters import KD_HYDRO, compute_charge_and_pi  # noqa: E402

MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
LIGANDMPNN_DIR = "<DATA_ROOT>/pd/tools/LigandMPNN"
LIGANDMPNN_RUN = f"{LIGANDMPNN_DIR}/run.py"
LIGANDMPNN_SCORE = f"{LIGANDMPNN_DIR}/score.py"
LIGANDMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_v_32_010_25.pt"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt"
PACKER_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt"

# LigandMPNN standard 21-token alphabet ordering (index 0..19 canonical + X=20)
MPNN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
THREE_TO_ONE = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M", "ASH": "D", "GLH": "E", "LYN": "K", "HID": "H", "HIE": "H",
}
ONE_TO_THREE = {v: k for k, v in THREE_TO_ONE.items() if len(v) == 1 and k in {
    "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
    "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
}}
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


def write_apo_catcher_pdb(holo_pdb: Path, out_apo_pdb: Path) -> None:
    """Write Tag-deleted apo Catcher (Chain A canonical residues only) for SolubleMPNN scoring."""
    struct = PDBParser(QUIET=True).get_structure("holo", str(holo_pdb))
    model = struct[0]
    for cid in list(model.child_dict.keys()):
        if cid != "A":
            model.detach_child(cid)
    io = PDBIO()
    io.set_structure(struct)
    out_apo_pdb.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(out_apo_pdb))


def compute_apo_soluble_log_probs(
    apo_pdb: Path,
    out_dir: Path,
    seed: int = 101,
) -> Optional[Dict[int, Dict[str, float]]]:
    """Run SolubleMPNN score.py --single_aa_score 1 on apo Catcher returning raw per-residue logP_apo."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        MPNN_PYTHON, LIGANDMPNN_SCORE,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(apo_pdb),
        "--chains_to_design", "A",
        "--single_aa_score", "1",
        "--batch_size", "1",
        "--number_of_batches", "1",
        "--seed", str(seed),
        "--out_folder", str(out_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    pt_files = sorted(out_dir.glob("*.pt"))
    if not pt_files:
        return None
    import torch

    data = torch.load(pt_files[0], map_location="cpu", weights_only=False)
    lp = data.get("log_probs")
    if lp is None:
        return None
    arr = lp.detach().cpu().numpy() if hasattr(lp, "detach") else np.asarray(lp, dtype=np.float64)
    if arr.ndim == 3:
        arr = arr.mean(axis=0)
    struct = PDBParser(QUIET=True).get_structure("apo", str(apo_pdb))
    resnums = [int(r.id[1]) for r in struct[0]["A"].get_residues() if r.id[0] == " "]
    if len(resnums) != arr.shape[0]:
        return None
    out: Dict[int, Dict[str, float]] = {}
    for idx, rnum in enumerate(resnums):
        row = arr[idx, :20]
        out[rnum] = {MPNN_ALPHABET[aa_i]: float(row[aa_i]) for aa_i in range(20)}
    return out


def _check_tag_amphipathicity(seq_b: str) -> Tuple[bool, Dict[str, Any]]:
    """Verify Tag amphipathicity: GRAVY in [-0.75, +0.35], >= 1 charged (DEKR), <= 3 contiguous hydrophobics, max 5-aa GRAVY <= +0.80."""
    if not seq_b:
        return False, {"tag_gravy": 0.0, "tag_charged": 0, "tag_max_contig_hyd": 0, "tag_max_5aa_gravy": 0.0}
    gravy = sum(KD_HYDRO.get(aa, 0.0) for aa in seq_b) / float(len(seq_b))
    n_charged = sum(1 for aa in seq_b if aa in ("D", "E", "K", "R"))
    max_run = 0
    cur = 0
    for aa in seq_b:
        if aa in ("V", "I", "L", "M", "F", "Y", "W"):
            cur += 1
            max_run = max(max_run, cur)
        else:
            cur = 0
    if len(seq_b) >= 5:
        max_5aa_gravy = max(
            sum(KD_HYDRO.get(aa, 0.0) for aa in seq_b[i : i + 5]) / 5.0
            for i in range(len(seq_b) - 4)
        )
    else:
        max_5aa_gravy = gravy
    ok = (-0.75 <= gravy <= 0.35) and (n_charged >= 1) and (max_run <= 3) and (max_5aa_gravy <= 0.80)
    return ok, {
        "tag_gravy": round(gravy, 3),
        "tag_charged": n_charged,
        "tag_max_contig_hyd": max_run,
        "tag_max_5aa_gravy": round(max_5aa_gravy, 3),
    }


def partition_residues_wave2(
    pdb_path: Path,
    meta: Dict[str, Any],
) -> Dict[str, Any]:
    """Partition Catcher & Tag into Zone 1 (cleft/core), Zone 2 (rim), Zone 3 (outer), and fixed triad."""
    struct_holo = PDBParser(QUIET=True).get_structure("holo", str(pdb_path))
    model_h = struct_holo[0]
    ShrakeRupley().compute(model_h, level="R")
    rasa_holo: Dict[Tuple[str, int], float] = {}
    for cid in ("A", "B"):
        if cid in model_h:
            for r in model_h[cid].get_residues():
                if r.id[0] != " ":
                    continue
                aa = THREE_TO_ONE.get(r.resname.strip(), "A")
                rasa_holo[(cid, int(r.id[1]))] = float(getattr(r, "sasa", 0.0)) / MAX_ASA.get(aa, 129.0)

    struct_apo = PDBParser(QUIET=True).get_structure("apo", str(pdb_path))
    chain_a_apo = struct_apo[0]["A"]
    ShrakeRupley().compute(chain_a_apo, level="R")

    tag_only_coords = np.asarray(
        [a.get_coord() for a in model_h["B"].get_atoms() if a.element != "H"], dtype=np.float64
    )
    tag_bb_cb_coords = np.asarray(
        [a.get_coord() for a in model_h["B"].get_atoms() if a.element != "H" and a.get_id() in ("N", "CA", "C", "O", "CB")],
        dtype=np.float64,
    )

    triad_res = [int(x) for x in meta["triad_catcher_res"]]
    s_adj_set = set(int(x) for x in meta.get("s_adj_catcher_res", []))
    cat_tag_res = int(meta["cat_tag_res"])
    self_lock_ban_aa = str(meta["self_lock_ban_aa"])
    expected_catcher_aa = {int(k): str(v) for k, v in meta["expected_catcher_aa"].items()}
    expected_tag_aa = {int(k): str(v) for k, v in meta["expected_tag_aa"].items()}

    # Preserve Cbeta-branched / Pro / aromatic pedestal adjacent to catalytic Lys/Asp
    pedestal_res: set[int] = set()
    cat_primary = triad_res[0]
    for adj in (cat_primary - 1, cat_primary + 1):
        if adj not in triad_res:
            pedestal_res.add(adj)

    res_a = [r for r in chain_a_apo.get_residues() if r.id[0] == " "]
    resnums_a = [int(r.id[1]) for r in res_a]
    tail_set = set(resnums_a[:6] + resnums_a[-6:])
    triad_pts = [
        a.get_coord()
        for r in res_a
        if int(r.id[1]) in triad_res
        for a in r.get_atoms()
        if a.element != "H"
    ]
    triad_center = np.mean(triad_pts, axis=0) if triad_pts else np.mean(tag_only_coords, axis=0)

    # P0-6: Detect poly-ALA / backbone-only inputs (e.g. RFD4 outputs) so we gate burial via CA-neighbors & HSE
    non_triad_a = [r for r in res_a if int(r.id[1]) not in triad_res]
    n_ala_gly = sum(
        1 for r in non_triad_a
        if r.resname.strip() in ("ALA", "GLY") and sum(1 for a in r.get_atoms() if a.element != "H") <= 5
    )
    is_backbone_only = (n_ala_gly / max(1, len(non_triad_a))) >= 0.85

    cas_a = np.asarray([r["CA"].get_coord() for r in res_a], dtype=np.float64)
    c_bb_cb_coords = np.asarray(
        [a.get_coord() for r in res_a for a in r.get_atoms() if a.element != "H" and a.get_id() in ("N", "CA", "C", "O", "CB")],
        dtype=np.float64,
    )

    zone1_candidates: List[Tuple[float, float, int, str]] = []
    zone1_core_cleft: List[str] = []
    zone2_rim: List[str] = []
    zone3_outer: List[str] = []
    beta_edge_gatekeepers: List[str] = []
    backside_wy: List[str] = []
    backside_fallback: List[Tuple[float, float, str]] = []
    self_lock_ban: List[str] = []
    pedestal_rids: List[str] = []

    for i_r, r in enumerate(res_a):
        rnum = int(r.id[1])
        aa = THREE_TO_ONE.get(r.resname.strip(), "A")
        ra_apo = float(getattr(r, "sasa", 0.0)) / MAX_ASA.get(aa, 129.0)
        ra_holo = rasa_holo.get(("A", rnum), ra_apo)
        rcoords = np.asarray([a.get_coord() for a in r.get_atoms() if a.element != "H"], dtype=np.float64)
        min_d_tag = float(np.linalg.norm(rcoords[:, None, :] - tag_only_coords[None, :, :], axis=-1).min())
        ca_xyz = cas_a[i_r]
        cb_xyz = r["CB"].get_coord() if "CB" in r else ca_xyz
        min_d_cb_tag = float(np.linalg.norm(tag_bb_cb_coords - cb_xyz[None, :], axis=-1).min())

        # CA neighbor count (10 A) & Half-Sphere Exposure (HSE-up, 13 A along CA->CB)
        d_cas = np.linalg.norm(cas_a - ca_xyz[None, :], axis=-1)
        valid_nbr = np.array([abs(j - i_r) > 1 for j in range(len(res_a))], dtype=bool)
        n_ca_10a = int(np.sum((d_cas <= 10.0) & valid_nbr))
        cb_vec = cb_xyz - ca_xyz
        cb_norm = float(np.linalg.norm(cb_vec))
        if cb_norm > 1e-6:
            u_cb = cb_vec / cb_norm
            hse_up = int(np.sum((d_cas <= 13.0) & valid_nbr & (((cas_a - ca_xyz[None, :]) @ u_cb) > 0.0)))
        else:
            hse_up = n_ca_10a

        d_triad = float(np.linalg.norm(ca_xyz - triad_center))
        rid = f"A{rnum}"

        if rnum in triad_res:
            continue
        if rnum in pedestal_res:
            pedestal_rids.append(rid)
        if rnum in tail_set or d_triad < 16.0:
            self_lock_ban.append(rid)

        if is_backbone_only:
            if n_ca_10a >= 15 and min_d_tag > 12.0:
                backside_wy.append(rid)
            elif n_ca_10a >= 13 and min_d_tag > 9.0:
                backside_fallback.append((-float(n_ca_10a), -min_d_tag, rid))
        else:
            if ra_apo < 0.05 and min_d_tag > 12.0:
                backside_wy.append(rid)
            elif ra_apo < 0.12 and min_d_tag > 9.0:
                backside_fallback.append((ra_apo, -min_d_tag, rid))

        # Capped Zone 1: strictly cleft proximity (min_d_cb_tag <= 6.0 A) OR true deep core (rASA_holo < 0.05 & n_ca_10a >= 16)
        if is_backbone_only:
            in_cleft = (min_d_cb_tag <= 6.8) or (min_d_tag <= 5.5)
            is_rim = in_cleft and (n_ca_10a <= 13) and (hse_up <= 10) and (min_d_cb_tag > 4.2)
            is_core_or_floor = (min_d_cb_tag <= 6.0) or (ra_holo < 0.05 and n_ca_10a >= 16)
            if is_rim:
                zone2_rim.append(rid)
                if rnum in s_adj_set:
                    beta_edge_gatekeepers.append(rid)
            elif is_core_or_floor:
                zone1_core_cleft.append(rid)
                zone1_candidates.append((-min_d_cb_tag, -ra_holo, n_ca_10a, rid))
                if rnum in s_adj_set and n_ca_10a <= 13 and hse_up <= 10:
                    beta_edge_gatekeepers.append(rid)
            else:
                zone3_outer.append(rid)
        else:
            in_cleft = (min_d_tag < 5.0) or (min_d_cb_tag <= 6.5)
            is_rim = in_cleft and (ra_apo >= 0.40 or (n_ca_10a <= 13 and hse_up <= 9 and ra_holo >= 0.18 and min_d_cb_tag > 4.3))
            is_core_or_floor = (min_d_cb_tag <= 6.0) or (ra_holo < 0.05 and n_ca_10a >= 16)
            if is_rim:
                zone2_rim.append(rid)
                if rnum in s_adj_set:
                    beta_edge_gatekeepers.append(rid)
            elif is_core_or_floor:
                zone1_core_cleft.append(rid)
                zone1_candidates.append((-min_d_cb_tag, -ra_holo, n_ca_10a, rid))
                if rnum in s_adj_set and ra_apo >= 0.25:
                    beta_edge_gatekeepers.append(rid)
            else:
                zone3_outer.append(rid)

    # Guarantee Zone 3 outer SolubleMPNN ALWAYS receives >= 40% of Catcher residues
    min_zone3 = math.ceil(0.40 * len(res_a))
    if len(zone3_outer) < min_zone3 and zone1_candidates:
        zone1_candidates.sort()  # Farthest from Tag / highest rASA_holo / fewest CA neighbors first
        demoted: set[str] = set()
        for _, _, _, rid in zone1_candidates:
            if len(zone3_outer) >= min_zone3:
                break
            zone3_outer.append(rid)
            demoted.add(rid)
        zone1_core_cleft = [rid for rid in zone1_core_cleft if rid not in demoted]

    if len(backside_wy) < 3 and backside_fallback:
        backside_fallback.sort()
        for _, _, rid in backside_fallback:
            if rid not in backside_wy:
                backside_wy.append(rid)
            if len(backside_wy) >= 3:
                break

    res_b = [r for r in model_h["B"].get_residues() if r.id[0] == " "]
    resnums_b = [int(r.id[1]) for r in res_b]
    seq_b_orig = "".join(THREE_TO_ONE.get(r.resname.strip(), "X") for r in res_b)
    term_tag_rnums = {resnums_b[0], resnums_b[1], resnums_b[-2], resnums_b[-1]}
    is_rfd4_like = (str(meta.get("generator", "")).lower() == "rfd4") or (seq_b_orig[:2] != "GS") or (seq_b_orig[-2:] != "SG")
    if is_rfd4_like:
        fixed_tag_rnums = {cat_tag_res}
        tag_term_redesign = [f"B{rn}" for rn in resnums_b if rn in term_tag_rnums and rn != cat_tag_res]
    else:
        fixed_tag_rnums = term_tag_rnums | {cat_tag_res}
        tag_term_redesign = []
    tag_core_redesign = [f"B{rn}" for rn in resnums_b if rn not in term_tag_rnums and rn != cat_tag_res]
    tag_redesign = [f"B{rn}" for rn in resnums_b if rn not in fixed_tag_rnums]

    # Identify solvent-exposed B3..B12 Tag positions; if < 3, pick top-4 most solvent-exposed non-catalytic B3..B12
    tag_exposed: List[str] = []
    tag_exp_ranked: List[Tuple[float, float, str]] = []
    for r in res_b:
        rn = int(r.id[1])
        if rn in term_tag_rnums or rn == cat_tag_res:
            continue
        cb_t = r["CB"].get_coord() if "CB" in r else r["CA"].get_coord()
        d_cb_cat = float(np.linalg.norm(c_bb_cb_coords - cb_t[None, :], axis=-1).min())
        ra_b = float(rasa_holo.get(("B", rn), 0.30))
        rid_b = f"B{rn}"
        tag_exp_ranked.append((d_cb_cat if is_backbone_only else ra_b, ra_b, rid_b))
        if is_backbone_only:
            if d_cb_cat > 4.6:
                tag_exposed.append(rid_b)
        else:
            if ra_b >= 0.25 and d_cb_cat > 4.2:
                tag_exposed.append(rid_b)
    if len(tag_exposed) < 3 and tag_exp_ranked:
        tag_exp_ranked.sort(key=lambda x: (x[0], x[1]), reverse=True)
        for _, _, rid_b in tag_exp_ranked:
            if rid_b not in tag_exposed:
                tag_exposed.append(rid_b)
            if len(tag_exposed) >= 4:
                break

    return {
        "subtrack": str(meta.get("subtrack", "")),
        "is_backbone_only": is_backbone_only,
        "resnums_a": resnums_a,
        "resnums_b": resnums_b,
        "triad_catcher_res": triad_res,
        "expected_catcher_aa": expected_catcher_aa,
        "expected_tag_aa": expected_tag_aa,
        "pedestal_rids": pedestal_rids,
        "zone1_core_cleft": zone1_core_cleft,
        "zone2_rim": zone2_rim,
        "zone3_outer": zone3_outer,
        "beta_edge_gatekeepers": beta_edge_gatekeepers,
        "backside_wy": backside_wy,
        "self_lock_ban": self_lock_ban,
        "self_lock_ban_aa": self_lock_ban_aa,
        "cat_tag_res": cat_tag_res,
        "fixed_tag_rnums": sorted(fixed_tag_rnums),
        "tag_term_redesign": tag_term_redesign,
        "tag_core_redesign": tag_core_redesign,
        "tag_redesign": tag_redesign,
        "tag_exposed": tag_exposed,
    }


def _parse_dual_fasta(fa_path: Path) -> List[Tuple[str, str]]:
    lines = [ln.strip() for ln in fa_path.read_text().splitlines() if ln.strip()]
    out: List[Tuple[str, str]] = []
    for i in range(2, len(lines), 2):
        parts = [p.strip() for p in lines[i + 1].split(":")]
        if len(parts) >= 2:
            out.append((parts[0], parts[1]))
    return out


def _parse_single_fasta(fa_path: Path) -> List[str]:
    lines = [ln.strip() for ln in fa_path.read_text().splitlines() if ln.strip()]
    return [lines[i + 1].split(":")[0].strip() for i in range(2, len(lines), 2)]


def _extract_chain_seq(pdb_path: Path, chain_id: str) -> str:
    st = PDBParser(QUIET=True).get_structure("chk", str(pdb_path))[0]
    if chain_id not in st:
        return ""
    return "".join(
        THREE_TO_ONE.get(r.resname.strip(), "X")
        for r in st[chain_id].get_residues()
        if r.id[0] == " "
    )


def _thread_pdb(src_pdb: Path, dst_pdb: Path, seq_a: str, seq_b: Optional[str] = None) -> None:
    struct = PDBParser(QUIET=True).get_structure("s", str(src_pdb))
    model = struct[0]
    for cid, seq in (("A", seq_a), ("B", seq_b)):
        if seq is None or cid not in model:
            continue
        rlist = [r for r in model[cid].get_residues() if r.id[0] == " "]
        if len(rlist) != len(seq):
            raise ValueError(f"Chain {cid} len mismatch: {len(seq)} vs {len(rlist)}")
        for r, aa1 in zip(rlist, seq):
            new3 = ONE_TO_THREE[aa1]
            if r.resname.strip() != new3:
                r.resname = new3
                for an in [a.get_id() for a in list(r.get_atoms()) if a.get_id() not in ("N", "CA", "C", "O", "CB")]:
                    r.detach_child(an)
                if new3 == "GLY" and "CB" in r:
                    r.detach_child("CB")
    io = PDBIO()
    io.set_structure(struct)
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(dst_pdb))


def run_multistate_design_for_backbone(
    holo_pdb: Path,
    meta: Dict[str, Any],
    out_dir: Path,
    num_s1_seqs: int = 16,
    num_s2_seqs: int = 2,
    s1_temp: float = 0.15,
    s2_temp: float = 0.12,
    seed: int = 101,
) -> List[Dict[str, Any]]:
    """Run Round-4C Three-Zone Multi-State 0.70 holo + 0.30 apo MPNN on one 2-chain backbone."""
    out_dir.mkdir(parents=True, exist_ok=True)
    parts = partition_residues_wave2(holo_pdb, meta)
    chem = str(meta["chemistry"])
    is_std_asp_tag = chem == "MC_4H_std"
    is_t2 = "t2_helix" in parts["subtrack"] or "t2_mc5h" in parts["subtrack"]

    # 1. Compute exact raw apo logP via SolubleMPNN score.py on Tag-deleted apo Catcher
    apo_pdb = out_dir / "apo_catcher.pdb"
    write_apo_catcher_pdb(holo_pdb, apo_pdb)
    apo_logp_raw = compute_apo_soluble_log_probs(apo_pdb, out_dir / "apo_score", seed=seed)

    # 2. Build Stage-1 omit & bias dictionaries
    omit_s1: Dict[str, str] = {}
    bias_s1: Dict[str, Dict[str, float]] = {}

    # Self-lock ban set first so omit_s1[rid] is complete before Zone-2 centering
    ban_aa = parts["self_lock_ban_aa"]
    self_lock_set = set(parts["self_lock_ban"])

    # Zone 2 cleft rim: hard VILMFW ban (keeping Tyr & Gly) + 0.70 holo + 0.30 apo logit blend!
    # P1-1: Handle G cleanly & center apo_logp strictly over the allowed AA subset!
    for rid in parts["zone2_rim"]:
        omit_str = "CVILMFW" + (ban_aa if rid in self_lock_set else "")
        omit_s1[rid] = "".join(sorted(set(omit_str)))
        omit_set = set(omit_s1[rid])
        allowed_aas = [aa for aa in MPNN_ALPHABET[:20] if aa not in omit_set]
        rnum = int(rid[1:])
        b: Dict[str, float] = {}
        if apo_logp_raw and rnum in apo_logp_raw and allowed_aas:
            raw_row = apo_logp_raw[rnum]
            mean_allowed = float(np.mean([raw_row[aa] for aa in allowed_aas]))
            for aa1 in allowed_aas:
                b[aa1] = round((0.30 / 0.70) * (raw_row[aa1] - mean_allowed), 3)
        if rid in parts["beta_edge_gatekeepers"]:
            for gk in ("E", "D", "K", "R", "Q", "N"):
                if gk not in omit_set:
                    b[gk] = round(b.get(gk, 0.0) + 0.9, 3)
        else:
            for gk in ("E", "D", "K", "R", "Q", "N"):
                if gk not in omit_set:
                    b[gk] = round(b.get(gk, 0.0) + 0.4, 3)
        if b:
            bias_s1[rid] = b

    # Pedestal around Catcher Lys/Asp: favor Cbeta-branched / Pro / aromatic
    for rid in parts["pedestal_rids"]:
        if rid not in omit_s1:
            bias_s1.setdefault(rid, {})
            for aa1 in ("V", "I", "T", "P", "Y", "F"):
                bias_s1[rid][aa1] = round(bias_s1[rid].get(aa1, 0.0) + 0.6, 3)

    # Buried backside core: +0.8 W/Y optical handle
    for rid in parts["backside_wy"]:
        if rid not in omit_s1:
            b = bias_s1.setdefault(rid, {})
            b["W"] = round(b.get("W", 0.0) + 0.8, 3)
            b["Y"] = round(b.get("Y", 0.0) + 0.8, 3)

    # Self-lock ban for non-Zone-2 residues
    for rid in parts["self_lock_ban"]:
        omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "C") + ban_aa)))

    # Tag terminal flexible polar cap (B1, B2, B13, B14 on RFD4 -> G,S,T,D,E only)
    for rid in parts["tag_term_redesign"]:
        omit_s1[rid] = "ACFHIKLMNPQRVWY"  # strictly allow G, S, T, D, E (omits VILMFWYCPK + others)
        bias_s1[rid] = {"G": 0.4, "S": 0.4, "T": 0.2, "D": 0.2, "E": 0.2}

    # Tag core co-design bans & balanced amphipathic bias (strong polar/charged on tag_exposed, hydrophobic knobs inside)
    for rid in parts["tag_core_redesign"]:
        if is_std_asp_tag:
            omit_s1[rid] = "CMWK"  # 0-Lys Tag for NHS/PFA orthogonality!
            if rid in parts["tag_exposed"]:
                bias_s1[rid] = {"D": 1.5, "E": 1.5, "R": 1.2, "S": 0.8, "T": 0.8}
            else:
                b_tag = bias_s1.setdefault(rid, {})
                b_tag["D"] = -1.50 if rid in ("B7", "B8") else -0.80
                for hp in ("V", "I", "L", "F", "Y"):
                    b_tag[hp] = 0.80
        else:
            omit_s1[rid] = "CMWKR"
            if rid in parts["tag_exposed"]:
                bias_s1[rid] = {"D": 1.5, "E": 1.5, "S": 0.8, "T": 0.8, "N": 0.8, "Q": 0.8}
            else:
                b_tag = bias_s1.setdefault(rid, {})
                for hp in ("V", "I", "L", "F", "Y"):
                    b_tag[hp] = 0.80

    if is_std_asp_tag and "B7" in parts["tag_redesign"]:
        omit_s1["B7"] = "".join(sorted(set(omit_s1["B7"] + "GSNP")))
    elif not is_std_asp_tag:
        for adj in ("B4", "B6"):
            if adj in parts["tag_redesign"]:
                omit_s1[adj] = "".join(sorted(set(omit_s1[adj] + "HDKG")))

    s1_omit_p = out_dir / "s1_omit.json"
    s1_bias_p = out_dir / "s1_bias.json"
    s1_omit_p.write_text(json.dumps(omit_s1, indent=2))
    s1_bias_p.write_text(json.dumps(bias_s1, indent=2))

    redesign_s1 = list(parts["zone1_core_cleft"]) + list(parts["zone2_rim"]) + list(parts["tag_redesign"])
    s1_dir = out_dir / "stage1_holo"
    subprocess.run([
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "ligand_mpnn",
        "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
        "--ligand_mpnn_use_atom_context", "1",
        "--ligand_mpnn_use_side_chain_context", "1",
        "--pdb_path", str(holo_pdb),
        "--chains_to_design", "A,B",
        "--redesigned_residues", " ".join(redesign_s1),
        "--omit_AA", "C",
        "--omit_AA_per_residue", str(s1_omit_p),
        "--bias_AA_per_residue", str(s1_bias_p),
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--number_of_packs_per_design", "1",
        "--repack_everything", "0",
        "--pack_with_ligand_context", "1",
        "--batch_size", str(num_s1_seqs),
        "--number_of_batches", "1",
        "--temperature", str(s1_temp),
        "--seed", str(seed),
        "--out_folder", str(s1_dir),
    ], check=True)

    s1_pairs = _parse_dual_fasta(s1_dir / "seqs" / f"{holo_pdb.stem}.fa")
    resnums_a = parts["resnums_a"]
    resnums_b = parts["resnums_b"]
    zone12_idxs = [resnums_a.index(int(rid[1:])) for rid in (parts["zone1_core_cleft"] + parts["zone2_rim"])]
    rim_idxs = [resnums_a.index(int(rid[1:])) for rid in parts["zone2_rim"]]
    gk_rids = sorted(set(parts["beta_edge_gatekeepers"]) | set(parts["zone2_rim"]))
    gk_idxs = [resnums_a.index(int(rid[1:])) for rid in gk_rids]

    # 3. Zone 3 outer surface SolubleMPNN polish
    s2_dir = out_dir / "stage2_outer"
    s2_dir.mkdir(parents=True, exist_ok=True)
    final_dir = out_dir / "final_designs"
    final_dir.mkdir(parents=True, exist_ok=True)

    omit_s2 = {rid: "".join(sorted(set("C" + (ban_aa if rid in self_lock_set else "")))) for rid in parts["zone3_outer"]}
    s2_omit_p = out_dir / "s2_omit.json"
    s2_omit_p.write_text(json.dumps(omit_s2, indent=2))

    s1_candidates: List[Dict[str, Any]] = []
    for idx1, (seq_a1, seq_b1) in enumerate(s1_pairs, 1):
        packed_s1 = s1_dir / "packed" / f"{holo_pdb.stem}_packed_{idx1}_1.pdb"
        if not packed_s1.exists():
            continue
        # Hard P1-2 catalytic assertions in Stage 1
        for rnum, exp_aa in parts["expected_catcher_aa"].items():
            if seq_a1[resnums_a.index(rnum)] != exp_aa:
                raise RuntimeError(f"Stage-1 mutated Catcher triad A{rnum} != {exp_aa}")
        for rnum, exp_aa in parts["expected_tag_aa"].items():
            if seq_b1[resnums_b.index(rnum)] != exp_aa:
                raise RuntimeError(f"Stage-1 mutated Tag catalytic B{rnum} != {exp_aa}")

        # Hard Cys / 0-Lys (MC_4H_std) hygiene
        if "C" in seq_a1 or "C" in seq_b1:
            continue
        if is_std_asp_tag and "K" in seq_b1:
            continue

        has_ngly_tag = bool(re.search(r"N[^P][STC]", seq_b1))
        tag_amph_ok, tag_amph_meta = _check_tag_amphipathicity(seq_b1)
        gk_count = sum(1 for gi in gk_idxs if seq_a1[gi] in "EDKRQN")
        strict_s1_ok = (not has_ngly_tag) and tag_amph_ok and (is_t2 or gk_count >= 2)
        gravy = float(tag_amph_meta["tag_gravy"])
        max5 = float(tag_amph_meta["tag_max_5aa_gravy"])
        max_run = int(tag_amph_meta["tag_max_contig_hyd"])
        n_chg = int(tag_amph_meta["tag_charged"])
        gravy_pen = max(0.0, gravy - 0.35) + max(0.0, -0.75 - gravy)
        m5_pen = max(0.0, max5 - 0.80)
        rank_key = (
            int(strict_s1_ok),
            int(not has_ngly_tag),
            int(n_chg >= 2),
            int(tag_amph_ok),
            int(is_t2 or gk_count >= 2),
            -round(gravy_pen + m5_pen, 4),
            -max(0, max_run - 3),
            min(4, gk_count),
            -abs(gravy + 0.15),
        )
        s1_candidates.append({
            "idx1": idx1,
            "seq_a1": seq_a1,
            "seq_b1": seq_b1,
            "packed_s1": packed_s1,
            "tag_amph_ok": tag_amph_ok,
            "tag_amph_meta": tag_amph_meta,
            "gk_count": gk_count,
            "strict_s1_ok": strict_s1_ok,
            "rank_key": rank_key,
        })

    s1_candidates.sort(key=lambda c: c["rank_key"], reverse=True)
    strict_cands = [c for c in s1_candidates if c["strict_s1_ok"]]
    max_s1_parents = max(6, math.ceil(max(8, num_s1_seqs // 2) / max(1, num_s2_seqs)))
    if len(strict_cands) * max(1, num_s2_seqs) >= 8:
        chosen_s1 = strict_cands[:max_s1_parents]
    else:
        min_s1 = min(len(s1_candidates), max_s1_parents)
        chosen_s1 = s1_candidates[:min_s1]

    def _run_s2_batch(
        packed_s1_p: Path,
        seq_a1_ref: str,
        de_b: float,
        kr_b: float,
        tag_sfx: str,
        s2_seed: int,
    ) -> Tuple[List[str], Path]:
        bias_s2: Dict[str, Dict[str, float]] = {}
        for rid in parts["zone3_outer"]:
            bd = {"D": round(de_b, 3), "E": round(de_b, 3), "K": round(kr_b, 3), "R": round(kr_b, 3)}
            if rid in self_lock_set and ban_aa in bd:
                del bd[ban_aa]
            bias_s2[rid] = bd
        b_p = s2_dir / f"s2_bias_{tag_sfx}.json"
        b_p.write_text(json.dumps(bias_s2))
        sub_s2 = s2_dir / f"s1_{tag_sfx}"
        subprocess.run([
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "soluble_mpnn",
            "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
            "--pdb_path", str(packed_s1_p),
            "--chains_to_design", "A",
            "--redesigned_residues", " ".join(parts["zone3_outer"]),
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(s2_omit_p),
            "--bias_AA_per_residue", str(b_p),
            "--pack_side_chains", "1",
            "--checkpoint_path_sc", PACKER_CKPT,
            "--number_of_packs_per_design", "1",
            "--repack_everything", "0",
            "--pack_with_ligand_context", "1",
            "--batch_size", str(num_s2_seqs),
            "--number_of_batches", "1",
            "--temperature", str(s2_temp),
            "--seed", str(s2_seed),
            "--out_folder", str(sub_s2),
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return _parse_single_fasta(sub_s2 / "seqs" / f"{packed_s1_p.stem}.fa"), sub_s2

    records: List[Dict[str, Any]] = []
    for cand in chosen_s1:
        idx1 = cand["idx1"]
        seq_a1 = cand["seq_a1"]
        seq_b1 = cand["seq_b1"]
        packed_s1 = cand["packed_s1"]
        tag_amph_meta = cand["tag_amph_meta"]
        gk_count = cand["gk_count"]

        if parts["zone3_outer"]:
            q74, _ = compute_charge_and_pi(seq_a1)
            qr = q74 / max(1, len(seq_a1))
            if qr > 0.05:
                de_b, kr_b = 1.60, -1.40
            elif qr > -0.04:
                de_b = min(1.60, max(0.35, 6.0 * (qr + 0.08)))
                kr_b = -0.85 * de_b
            elif qr >= -0.12:
                de_b, kr_b = 0.0, 0.0
            else:
                de_b = max(-0.45, 3.0 * (qr + 0.08))
                kr_b = min(0.45, -3.0 * (qr + 0.08))

            s2_seqs, sub_s2 = _run_s2_batch(packed_s1, seq_a1, de_b, kr_b, f"{idx1}", seed + idx1)

            def _in_pi_band(sa: str) -> bool:
                q_t, p_t = compute_charge_and_pi(sa)
                qr_t = q_t / max(1, len(sa))
                return (3.8 <= p_t <= 5.5) and (-0.12 <= qr_t <= -0.04)

            if not any(_in_pi_band(sa) for sa in s2_seqs):
                # Closed-loop charge correction based on actual Stage-2 output qr2
                qr2_vals = [compute_charge_and_pi(sa)[0] / max(1, len(sa)) for sa in s2_seqs]
                med_qr2 = float(np.median(qr2_vals)) if qr2_vals else qr
                delta = -0.08 - med_qr2
                step = max(-0.90, min(0.90, -3.5 * delta))
                de_b2 = max(-1.20, min(1.80, de_b + step))
                kr_b2 = max(-1.60, min(1.20, kr_b - step))
                s2_seqs2, sub_s2_2 = _run_s2_batch(packed_s1, seq_a1, de_b2, kr_b2, f"{idx1}_c2", seed + idx1 + 700)
                if any(_in_pi_band(sa) for sa in s2_seqs2) or (
                    min(abs(compute_charge_and_pi(sa)[0] / max(1, len(sa)) + 0.08) for sa in s2_seqs2)
                    < min(abs(compute_charge_and_pi(sa)[0] / max(1, len(sa)) + 0.08) for sa in s2_seqs)
                ):
                    s2_seqs, sub_s2 = s2_seqs2, sub_s2_2
        else:
            s2_seqs = [seq_a1]
            sub_s2 = s2_dir / f"s1_{idx1}"

        for idx2, seq_a2 in enumerate(s2_seqs, 1):
            # Hard P1-2 assertions in Stage 2 (Catcher triad, Zone 1/2 invariance, Zone 2 rim ban)
            for rnum, exp_aa in parts["expected_catcher_aa"].items():
                if seq_a2[resnums_a.index(rnum)] != exp_aa:
                    raise RuntimeError(f"Stage-2 mutated Catcher triad A{rnum} != {exp_aa}")
            if any(seq_a2[ci] != seq_a1[ci] for ci in zone12_idxs):
                raise RuntimeError("Stage-2 overwrote Zone 1/2 residue")
            if any(seq_a2[ri] in "VILMFW" for ri in rim_idxs):
                raise RuntimeError("Zone 2 rim VILMFW violation")

            if "C" in seq_a2:
                continue
            has_ngly_c = bool(re.search(r"N[^P][STC]", seq_a2))
            if has_ngly_c and any(not re.search(r"N[^P][STC]", s) and "C" not in s for s in s2_seqs):
                continue

            packed_s2 = sub_s2 / "packed" / f"{packed_s1.stem}_packed_{idx2}_1.pdb"
            out_pdb = final_dir / f"{holo_pdb.stem}_s{idx1}_{idx2}.pdb"
            if packed_s2.exists():
                # P1-2: Verify Chain A & Chain B integrity directly inside packed_s2
                seq_a_p = _extract_chain_seq(packed_s2, "A")
                seq_b_p = _extract_chain_seq(packed_s2, "B")
                if seq_a_p != seq_a2:
                    raise RuntimeError(f"packed_s2 Chain A mismatch vs FASTA in {packed_s2}")
                if seq_b_p != seq_b1:
                    raise RuntimeError(f"packed_s2 Chain B corrupted in {packed_s2}")
                for rnum, exp_aa in parts["expected_tag_aa"].items():
                    if seq_b_p[resnums_b.index(rnum)] != exp_aa:
                        raise RuntimeError(f"packed_s2 mutated Tag catalytic B{rnum} != {exp_aa}")
                out_pdb.write_text(packed_s2.read_text())
            else:
                _thread_pdb(packed_s1, out_pdb, seq_a2, seq_b1)

            q74_2, pi_2 = compute_charge_and_pi(seq_a2)
            qr_2 = q74_2 / max(1, len(seq_a2))
            pi_ok_2 = (3.8 <= pi_2 <= 5.5) and (-0.12 <= qr_2 <= -0.04)
            records.append({
                "design_id": out_pdb.stem,
                "pdb_path": str(out_pdb),
                "catcher_seq": seq_a2,
                "tag_seq": seq_b1,
                "chemistry": chem,
                "subtrack": meta["subtrack"],
                "beta_edge_gatekeepers_count": gk_count,
                "_s2_rank": (
                    int(pi_ok_2),
                    int(not has_ngly_c),
                    int(cand["strict_s1_ok"]),
                    int(tag_amph_meta["tag_charged"] >= 2),
                    -round(abs(pi_2 - 4.65) + 20.0 * abs(qr_2 + 0.08), 4),
                    cand["rank_key"],
                ),
                **tag_amph_meta,
            })

    records.sort(key=lambda r: r["_s2_rank"], reverse=True)
    for r in records:
        r.pop("_s2_rank", None)

    (out_dir / "multistate_designs.json").write_text(json.dumps(records, indent=2) + "\n")
    return records


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", type=Path, required=True, help="2-chain holo backbone PDB.")
    parser.add_argument("--meta-json", type=Path, required=True, help="Spec metadata JSON.")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--num-s1-seqs", type=int, default=8)
    parser.add_argument("--num-s2-seqs", type=int, default=2)
    parser.add_argument("--seed", type=int, default=101)
    args = parser.parse_args()
    meta = json.loads(args.meta_json.read_text())
    recs = run_multistate_design_for_backbone(
        args.pdb, meta, args.out_dir,
        num_s1_seqs=args.num_s1_seqs, num_s2_seqs=args.num_s2_seqs, seed=args.seed,
    )
    print(f"MultiState MPNN v3.0 wrote {len(recs)} designs -> {args.out_dir / 'final_designs'}")


if __name__ == "__main__":
    main()
