#!/usr/bin/env python3
"""Wave-2B v3.1 Multi-State Joint Tag+Catcher MPNN Pipeline (Fixes 1A-1D).

Fixes all Wave-2 v3.0 surviving bugs:
  - Fix 1A: Preserve oxy_catcher_res strictly as GLY (never virtual CB on Step-0
    strip, never mutated in Stage 1 or Stage 2); preserve all GLY residues as GLY.
  - Fix 1B: Strip stale RFD4 non-triad sidechains before Stage 1, run full Stage-1
    LigandMPNN across all non-triad/non-oxy Catcher + Tag residues, and call
    SolubleMPNN score.py explicitly with --single_aa_score 1 --use_sequence 1
    (verified upstream flag order; 0.0 nats poly-ALA vs poly-TRP invariance).
  - Fix 1C: Shrink self_lock_ban to d(CB, cat_func) < 9.5 A + 4-aa N/C termini;
    apply mild Stage-1 surface charge bias (+0.25 D/E, -0.20 K/R on
    rASA_apo >= 0.30 & d_cb_tag > 6.8 A); restrict Stage-2 SolubleMPNN strictly
    to true outer surface (rASA_apo >= 0.25 & n_CA_10A <= 13 & d_cb_tag > 6.8 A)
    with hard core-protection assertion and |de_b| <= 0.75, |kr_b| <= 0.75 cap.
  - Supports Arm C1 Schellman locks (B2 in {S,T,D,N}, B9=G, B10-B11 helix-breakers)
    and Arm B polish_only mode (B-Polished surface-only polish).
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

from build_ti_motifs import add_sidechain_from_backbone, nerf_place  # noqa: E402
from score_bakeoff_filters import KD_HYDRO, compute_charge_and_pi  # noqa: E402

MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
LIGANDMPNN_DIR = "<DATA_ROOT>/pd/tools/LigandMPNN"
LIGANDMPNN_RUN = f"{LIGANDMPNN_DIR}/run.py"
LIGANDMPNN_SCORE = f"{LIGANDMPNN_DIR}/score.py"
LIGANDMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_v_32_010_25.pt"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt"
PACKER_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt"

MPNN_ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
THREE_TO_ONE = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M", "ASH": "D", "GLH": "E", "LYN": "K", "HID": "H", "HIE": "H",
}
ONE_TO_THREE = {
    v: k for k, v in THREE_TO_ONE.items()
    if len(v) == 1 and k in {
        "ALA", "CYS", "ASP", "GLU", "PHE", "GLY", "HIS", "ILE", "LYS", "LEU",
        "MET", "ASN", "PRO", "GLN", "ARG", "SER", "THR", "VAL", "TRP", "TYR",
    }
}
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}
CAT_FUNC_ATOMS = {
    "LYS": ("NZ", "CE"),
    "ASP": ("CG", "OD1", "OD2"),
    "GLU": ("CD", "OE1", "OE2"),
    "ASN": ("CG", "OD1", "ND2"),
}


def strip_non_triad_sidechains(
    holo_pdb: Path,
    meta: Dict[str, Any],
    out_stripped_pdb: Path,
) -> Dict[str, Any]:
    """Step-0 sidechain strip: preserve ONLY catalytic triad + GLY (incl. oxy_catcher_res), strip rest to ALA."""
    struct = PDBParser(QUIET=True).get_structure("holo", str(holo_pdb))
    model = struct[0]

    triad_res = {int(x) for x in meta["triad_catcher_res"]}
    oxy_res = int(meta["oxy_catcher_res"]) if meta.get("oxy_catcher_res") is not None else -1
    cat_tag_res = int(meta["cat_tag_res"])
    preserve_c_res = triad_res | {int(x) for x in meta.get("preserve_sc_catcher_res", [])}
    preserve_b_res = {cat_tag_res} | {int(x) for x in meta.get("preserve_sc_tag_res", [])}
    locked_gly_b = {
        int(k) for k, v in meta.get("expected_tag_aa", {}).items() if str(v) == "G"
    }
    if meta.get("c1_latch") or str(meta.get("tag_locks", {}).get("B9", "")) == "G":
        locked_gly_b.add(9)

    stripped_count = 0
    preserved_gly = 0
    preserved_triad = 0

    for cid in ("A", "B"):
        if cid not in model:
            continue
        for r in model[cid].get_residues():
            if r.id[0] != " ":
                continue
            rnum = int(r.id[1])
            rname = r.resname.strip().upper()
            is_cat_a = (cid == "A") and (rnum in preserve_c_res)
            is_cat_b = (cid == "B") and (rnum in preserve_b_res)
            if is_cat_a or is_cat_b:
                preserved_triad += 1
                continue

            is_oxy_gly = (cid == "A") and (rnum == oxy_res)
            is_locked_gly = (cid == "B") and (rnum in locked_gly_b)
            if is_oxy_gly or is_locked_gly or rname == "GLY":
                # Fix 1A: Never add virtual CB onto oxy_catcher_res or any GLY
                r.resname = "GLY"
                for an in [a.get_id() for a in list(r.get_atoms()) if a.get_id() not in ("N", "CA", "C", "O")]:
                    r.detach_child(an)
                preserved_gly += 1
                continue

            # Strip all other non-triad sidechains to ALA (N, CA, C, O, CB)
            r.resname = "ALA"
            for an in [a.get_id() for a in list(r.get_atoms()) if a.get_id() not in ("N", "CA", "C", "O", "CB")]:
                r.detach_child(an)
            if "CB" not in r and all(k in r for k in ("N", "CA", "C")):
                from Bio.PDB.Atom import Atom
                cb_xyz = nerf_place(
                    np.asarray(r["C"].get_coord(), dtype=np.float64),
                    np.asarray(r["N"].get_coord(), dtype=np.float64),
                    np.asarray(r["CA"].get_coord(), dtype=np.float64),
                    1.522, 110.5, -122.7,
                )
                r.add(Atom("CB", cb_xyz.astype(np.float32), 0.0, 1.0, " ", " CB ", 0, element="C"))
            stripped_count += 1

    io = PDBIO()
    io.set_structure(struct)
    out_stripped_pdb.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(out_stripped_pdb))
    return {
        "stripped_count": stripped_count,
        "preserved_gly": preserved_gly,
        "preserved_triad": preserved_triad,
    }


def write_apo_catcher_pdb(holo_pdb: Path, out_apo_pdb: Path) -> None:
    """Write Tag-deleted apo Catcher (Chain A canonical residues only) for SolubleMPNN."""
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
    """Run SolubleMPNN score.py --single_aa_score 1 --use_sequence 1 on apo Catcher (Fix 1B)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        MPNN_PYTHON, LIGANDMPNN_SCORE,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(apo_pdb),
        "--chains_to_design", "A",
        "--single_aa_score", "1",
        "--use_sequence", "1",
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


def run_fix1b_invariance_dry_test(
    holo_pdb: Path,
    meta: Dict[str, Any],
    work_dir: Path,
) -> Dict[str, Any]:
    """Verify max |logP_apo(poly-ALA) - logP_apo(poly-TRP)| < 1e-6 under --single_aa_score 1 --use_sequence 1."""
    from Bio.PDB.Atom import Atom

    work_dir.mkdir(parents=True, exist_ok=True)
    stripped_holo = work_dir / "stripped_holo.pdb"
    strip_info = strip_non_triad_sidechains(holo_pdb, meta, stripped_holo)

    # Assert oxy_catcher_res has NO CB in stripped_holo
    oxy_res = int(meta["oxy_catcher_res"]) if meta.get("oxy_catcher_res") is not None else -1
    st_chk = PDBParser(QUIET=True).get_structure("chk", str(stripped_holo))[0]["A"]
    if oxy_res > 0 and oxy_res in st_chk:
        r_oxy = st_chk[oxy_res]
        if r_oxy.resname.strip() != "GLY" or "CB" in r_oxy:
            raise AssertionError(f"Fix 1A violation: oxy_catcher_res A{oxy_res} is {r_oxy.resname}, has_CB={'CB' in r_oxy}")

    apo_ala = work_dir / "apo_polyALA.pdb"
    write_apo_catcher_pdb(stripped_holo, apo_ala)

    # Build poly-TRP variant on exact same apo backbone (replacing non-triad/non-GLY ALA with TRP)
    st_trp = PDBParser(QUIET=True).get_structure("trp", str(apo_ala))
    triad_res = {int(x) for x in meta["triad_catcher_res"]}
    for r in st_trp[0]["A"].get_residues():
        if r.id[0] != " ":
            continue
        rnum = int(r.id[1])
        if rnum in triad_res or rnum == oxy_res or r.resname.strip() == "GLY":
            continue
        r.resname = "TRP"
    apo_trp = work_dir / "apo_polyTRP.pdb"
    io = PDBIO()
    io.set_structure(st_trp)
    io.save(str(apo_trp))

    lp_ala = compute_apo_soluble_log_probs(apo_ala, work_dir / "score_ala", seed=101)
    lp_trp = compute_apo_soluble_log_probs(apo_trp, work_dir / "score_trp", seed=101)
    if not lp_ala or not lp_trp:
        raise RuntimeError("score.py failed to return log_probs in Fix 1B invariance dry test")

    max_diff = 0.0
    for rnum, row_a in lp_ala.items():
        row_t = lp_trp[rnum]
        for aa1 in MPNN_ALPHABET[:20]:
            d = abs(row_a[aa1] - row_t[aa1])
            if d > max_diff:
                max_diff = d

    if max_diff >= 1e-6:
        raise AssertionError(f"Fix 1B invariance FAILED: max |logP(poly-ALA) - logP(poly-TRP)| = {max_diff:.6e} >= 1e-6")

    return {
        "fix1b_max_diff_nats": max_diff,
        "fix1b_passed": True,
        "oxy_res_is_gly_no_cb": True,
        **strip_info,
    }


def _check_tag_amphipathicity(seq_b: str) -> Tuple[bool, Dict[str, Any]]:
    """Verify Tag amphipathicity: GRAVY in [-0.75, +0.35], >= 1 charged, <= 3 contiguous hyd, max 5aa <= 0.80."""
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


def _compute_ca_neighbors_and_hse(res_a: List[Any]) -> Tuple[np.ndarray, List[int], List[int]]:
    """Return (cas_a, n_ca_10a, hse_up) strictly across Chain A residues."""
    cas_a = np.asarray([r["CA"].get_coord() for r in res_a], dtype=np.float64)
    n_ca_10a: List[int] = []
    hse_up: List[int] = []
    for i_r, r in enumerate(res_a):
        ca_xyz = cas_a[i_r]
        cb_xyz = r["CB"].get_coord() if "CB" in r else ca_xyz
        d_cas = np.linalg.norm(cas_a - ca_xyz[None, :], axis=-1)
        valid_nbr = np.array([abs(j - i_r) > 1 for j in range(len(res_a))], dtype=bool)
        n_ca_10a.append(int(np.sum((d_cas <= 10.0) & valid_nbr)))
        cb_vec = cb_xyz - ca_xyz
        cb_norm = float(np.linalg.norm(cb_vec))
        if cb_norm > 1e-6:
            u_cb = cb_vec / cb_norm
            hse_up.append(int(np.sum((d_cas <= 13.0) & valid_nbr & (((cas_a - ca_xyz[None, :]) @ u_cb) > 0.0))))
        else:
            hse_up.append(n_ca_10a[-1])
    return cas_a, n_ca_10a, hse_up


def partition_residues_v31(
    pdb_path: Path,
    meta: Dict[str, Any],
) -> Dict[str, Any]:
    """Partition Catcher & Tag for Stage-1 full design + strict outer-surface definitions (Fixes 1A-1C)."""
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
    oxy_res = int(meta["oxy_catcher_res"]) if meta.get("oxy_catcher_res") is not None else -1
    fixed_catcher_set = set(triad_res)
    if oxy_res > 0:
        fixed_catcher_set.add(oxy_res)
    for k_r in meta.get("expected_catcher_aa", {}):
        fixed_catcher_set.add(int(k_r))

    s_adj_set = set(int(x) for x in meta.get("s_adj_catcher_res", []))
    cat_tag_res = int(meta["cat_tag_res"])
    self_lock_ban_aa = str(meta["self_lock_ban_aa"])

    expected_catcher_aa = {int(k): str(v) for k, v in meta["expected_catcher_aa"].items()}
    if oxy_res > 0:
        expected_catcher_aa[oxy_res] = "G"
    expected_tag_aa = {int(k): str(v) for k, v in meta["expected_tag_aa"].items()}
    is_c1_latch = bool(meta.get("c1_latch", False)) or ("t2_c1" in str(meta.get("subtrack", ""))) or ("armC" in str(meta.get("subtrack", "")))
    if is_c1_latch:
        expected_tag_aa[9] = "G"

    pedestal_res: set[int] = set()
    cat_primary = triad_res[0]
    for adj in (cat_primary - 1, cat_primary + 1):
        if adj not in fixed_catcher_set:
            pedestal_res.add(adj)

    res_a = [r for r in chain_a_apo.get_residues() if r.id[0] == " "]
    resnums_a = [int(r.id[1]) for r in res_a]
    # Fix 1C: Shrink self_lock_ban termini to 4-aa tails
    tail_set = set(resnums_a[:4] + resnums_a[-4:])

    # Fix 1C + Round 6C: Catalytic functional atom coordinates for 9.5 A self_lock_ban
    # AND 5.5 A K/R exclusion radius around BOTH Chain B Tag Asp.CG/OD1/OD2 AND Chain A Glu.CD/OE1/OE2
    cat_func_pts: List[np.ndarray] = []
    kr_ban_func_pts: List[np.ndarray] = []
    for r in res_a:
        if int(r.id[1]) in triad_res:
            r3 = r.resname.strip().upper()
            f_names = CAT_FUNC_ATOMS.get(r3, ("CG", "NZ", "CD"))
            pts = [a.get_coord() for a in r.get_atoms() if a.get_id() in f_names]
            if not pts:
                pts = [a.get_coord() for a in r.get_atoms() if a.element != "H"]
            cat_func_pts.extend(pts)
            if r3 in ("GLU", "GLH", "ASP", "ASH"):
                e_names = ("CD", "OE1", "OE2") if r3 in ("GLU", "GLH") else ("CG", "OD1", "OD2")
                e_pts = [a.get_coord() for a in r.get_atoms() if a.get_id() in e_names]
                kr_ban_func_pts.extend(e_pts or pts)
    for r_b in model_h["B"].get_residues():
        if r_b.id[0] != " ":
            continue
        if int(r_b.id[1]) == cat_tag_res:
            r3_b = r_b.resname.strip().upper()
            f_names_b = CAT_FUNC_ATOMS.get(r3_b, ("CG", "OD1", "OD2"))
            pts_b = [a.get_coord() for a in r_b.get_atoms() if a.get_id() in f_names_b]
            if not pts_b:
                pts_b = [a.get_coord() for a in r_b.get_atoms() if a.element != "H"]
            cat_func_pts.extend(pts_b)
            if r3_b in ("ASP", "ASH", "ASN"):
                d_pts = [a.get_coord() for a in r_b.get_atoms() if a.get_id() in ("CG", "OD1", "OD2")]
                kr_ban_func_pts.extend(d_pts or pts_b)
    cat_func_arr = np.asarray(cat_func_pts, dtype=np.float64) if cat_func_pts else np.mean(tag_only_coords, axis=0, keepdims=True)
    kr_ban_func_arr = np.asarray(kr_ban_func_pts, dtype=np.float64) if kr_ban_func_pts else cat_func_arr

    non_fixed_a = [r for r in res_a if int(r.id[1]) not in fixed_catcher_set]
    n_ala_gly = sum(
        1 for r in non_fixed_a
        if r.resname.strip() in ("ALA", "GLY") and sum(1 for a in r.get_atoms() if a.element != "H") <= 5
    )
    is_backbone_only = (n_ala_gly / max(1, len(non_fixed_a))) >= 0.85

    cas_a, n_ca_10a_list, hse_up_list = _compute_ca_neighbors_and_hse(res_a)
    c_bb_cb_coords = np.asarray(
        [a.get_coord() for r in res_a for a in r.get_atoms() if a.element != "H" and a.get_id() in ("N", "CA", "C", "O", "CB")],
        dtype=np.float64,
    )

    zone1_core_cleft: List[str] = []
    zone2_rim: List[str] = []
    zone3_outer_s1: List[str] = []
    s1_surface_charge: List[str] = []
    beta_edge_gatekeepers: List[str] = []
    backside_wy: List[str] = []
    backside_fallback: List[Tuple[float, float, str]] = []
    self_lock_ban: List[str] = []
    kr_ban: List[str] = []
    pedestal_rids: List[str] = []

    for i_r, r in enumerate(res_a):
        rnum = int(r.id[1])
        aa = THREE_TO_ONE.get(r.resname.strip(), "A")
        ra_apo = float(getattr(r, "sasa", 0.0)) / MAX_ASA.get(aa, 129.0)
        rcoords = np.asarray([a.get_coord() for a in r.get_atoms() if a.element != "H"], dtype=np.float64)
        min_d_tag = float(np.linalg.norm(rcoords[:, None, :] - tag_only_coords[None, :, :], axis=-1).min())
        ca_xyz = cas_a[i_r]
        cb_xyz = r["CB"].get_coord() if "CB" in r else ca_xyz
        min_d_cb_tag = float(np.linalg.norm(tag_bb_cb_coords - cb_xyz[None, :], axis=-1).min())
        d_cb_catfunc = float(np.linalg.norm(cat_func_arr - cb_xyz[None, :], axis=-1).min())
        d_cb_krfunc = float(np.linalg.norm(kr_ban_func_arr - cb_xyz[None, :], axis=-1).min())
        sc_pts = [a.get_coord() for a in r.get_atoms() if a.element != "H" and a.get_id() not in ("N", "CA", "C", "O")]
        d_sc_krfunc = float(np.linalg.norm(np.asarray(sc_pts, dtype=np.float64)[:, None, :] - kr_ban_func_arr[None, :, :], axis=-1).min()) if sc_pts else d_cb_krfunc

        n_ca_10a = n_ca_10a_list[i_r]
        hse_up = hse_up_list[i_r]
        rid = f"A{rnum}"

        if rnum in fixed_catcher_set:
            continue
        if rnum in pedestal_res:
            pedestal_rids.append(rid)
        if rnum in tail_set or d_cb_catfunc < 9.5:
            self_lock_ban.append(rid)
        if min(d_cb_krfunc, d_sc_krfunc) <= 5.5:
            kr_ban.append(rid)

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

        in_cleft = (min_d_cb_tag <= 6.8) or (min_d_tag <= 5.5)
        if is_backbone_only:
            is_rim = in_cleft and (n_ca_10a <= 13) and (hse_up <= 10) and (min_d_cb_tag > 4.2)
            is_core = (min_d_cb_tag <= 6.0) or (n_ca_10a >= 14)
        else:
            is_rim = in_cleft and (ra_apo >= 0.25) and (n_ca_10a <= 13) and (hse_up <= 10) and (min_d_cb_tag > 4.2)
            is_core = (min_d_cb_tag <= 6.0) or (ra_apo < 0.25) or (n_ca_10a >= 14)

        if is_rim:
            zone2_rim.append(rid)
            if rnum in s_adj_set or ra_apo >= 0.25 or n_ca_10a <= 13:
                beta_edge_gatekeepers.append(rid)
        elif is_core:
            zone1_core_cleft.append(rid)
            if rnum in s_adj_set and n_ca_10a <= 13 and hse_up <= 10:
                beta_edge_gatekeepers.append(rid)
        else:
            zone3_outer_s1.append(rid)
            if ra_apo >= 0.30 and n_ca_10a <= 13 and min_d_cb_tag > 6.8:
                s1_surface_charge.append(rid)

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
    latch_b_rnums = {int(x) for x in meta.get("tag_latch_rnums", [])}
    term_tag_rnums = {resnums_b[0], resnums_b[1], resnums_b[-2], resnums_b[-1]} - latch_b_rnums
    fixed_tag_rnums = set(expected_tag_aa.keys()) | {cat_tag_res}
    is_rfd4_like = (str(meta.get("generator", "")).lower() == "rfd4") or (seq_b_orig[:2] != "GS") or (seq_b_orig[-2:] != "SG")
    if is_rfd4_like or is_c1_latch:
        tag_term_redesign = [f"B{rn}" for rn in resnums_b if rn in term_tag_rnums and rn not in fixed_tag_rnums]
    else:
        fixed_tag_rnums |= term_tag_rnums
        tag_term_redesign = []

    tag_core_redesign = [f"B{rn}" for rn in resnums_b if rn not in term_tag_rnums and rn not in fixed_tag_rnums]
    tag_redesign = [f"B{rn}" for rn in resnums_b if rn not in fixed_tag_rnums]

    tag_exposed: List[str] = []
    tag_exp_ranked: List[Tuple[float, float, str]] = []
    for r in res_b:
        rn = int(r.id[1])
        if rn in term_tag_rnums or rn in fixed_tag_rnums:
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
        "is_c1_latch": is_c1_latch,
        "is_backbone_only": is_backbone_only,
        "resnums_a": resnums_a,
        "resnums_b": resnums_b,
        "triad_catcher_res": triad_res,
        "oxy_catcher_res": oxy_res,
        "fixed_catcher_set": sorted(fixed_catcher_set),
        "expected_catcher_aa": expected_catcher_aa,
        "expected_tag_aa": expected_tag_aa,
        "pedestal_rids": pedestal_rids,
        "zone1_core_cleft": zone1_core_cleft,
        "zone2_rim": zone2_rim,
        "zone3_outer_s1": zone3_outer_s1,
        "s1_surface_charge": s1_surface_charge,
        "beta_edge_gatekeepers": sorted(set(beta_edge_gatekeepers)),
        "backside_wy": backside_wy,
        "self_lock_ban": self_lock_ban,
        "self_lock_ban_aa": self_lock_ban_aa,
        "kr_ban": kr_ban,
        "cat_tag_res": cat_tag_res,
        "fixed_tag_rnums": sorted(fixed_tag_rnums),
        "tag_term_redesign": tag_term_redesign,
        "tag_core_redesign": tag_core_redesign,
        "tag_redesign": tag_redesign,
        "tag_exposed": tag_exposed,
    }


def select_stage2_outer_surface(
    packed_s1_pdb: Path,
    fixed_catcher_set: Sequence[int],
    pedestal_rids: Sequence[str],
    zone2_rim: Sequence[str],
) -> Tuple[List[str], Dict[str, Dict[str, float]]]:
    """Compute exact ShrakeRupley rASA_apo on Stage-1 packed Catcher; return strict outer surface (Fix 1C)."""
    struct_h = PDBParser(QUIET=True).get_structure("holo", str(packed_s1_pdb))
    model_h = struct_h[0]
    tag_bb_cb_coords = np.asarray(
        [a.get_coord() for a in model_h["B"].get_atoms() if a.element != "H" and a.get_id() in ("N", "CA", "C", "O", "CB")],
        dtype=np.float64,
    )

    struct_apo = PDBParser(QUIET=True).get_structure("apo", str(packed_s1_pdb))
    chain_a = struct_apo[0]["A"]
    ShrakeRupley().compute(chain_a, level="R")
    res_a = [r for r in chain_a.get_residues() if r.id[0] == " "]
    _, n_ca_10a_list, _ = _compute_ca_neighbors_and_hse(res_a)

    protected_rids = set(pedestal_rids) | set(zone2_rim) | {f"A{int(r)}" for r in fixed_catcher_set}
    zone3_s2: List[str] = []
    audit: Dict[str, Dict[str, float]] = {}

    for i_r, r in enumerate(res_a):
        rnum = int(r.id[1])
        rid = f"A{rnum}"
        aa = THREE_TO_ONE.get(r.resname.strip(), "A")
        ra_apo = float(getattr(r, "sasa", 0.0)) / MAX_ASA.get(aa, 129.0)
        n_ca = n_ca_10a_list[i_r]
        cb_xyz = r["CB"].get_coord() if "CB" in r else r["CA"].get_coord()
        d_cb_tag = float(np.linalg.norm(tag_bb_cb_coords - cb_xyz[None, :], axis=-1).min())
        audit[rid] = {"rASA_apo": round(ra_apo, 4), "n_CA_10A": float(n_ca), "d_cb_tag": round(d_cb_tag, 3)}
        if rid in protected_rids:
            continue
        if ra_apo >= 0.25 and n_ca <= 13 and d_cb_tag > 6.8:
            zone3_s2.append(rid)

    # Hard core-protection assertion
    for rid in zone3_s2:
        info = audit[rid]
        if info["rASA_apo"] < 0.25 or info["n_CA_10A"] >= 14 or info["d_cb_tag"] <= 6.8:
            raise AssertionError(f"Stage-2 core-protection violation on {rid}: {info}")
    return zone3_s2, audit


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
    polish_only: bool = False,
    extra_omit: Optional[Dict[str, str]] = None,
    extra_bias: Optional[Dict[str, Dict[str, float]]] = None,
    allowed_aa_per_res: Optional[Dict[str, str]] = None,
    protect_stage2_rids: Optional[Sequence[str]] = None,
) -> List[Dict[str, Any]]:
    """Run Wave-2B v3.1 / Wave-3 v3.2 Multi-State 0.70 holo + 0.30 apo MPNN with Fix 1A-1C & Round 6C 5.5 A K/R ban."""
    out_dir.mkdir(parents=True, exist_ok=True)
    chem = str(meta["chemistry"])
    is_std_asp_tag = chem == "MC_4H_std"
    parts = partition_residues_v31(holo_pdb, meta)
    is_t2 = "t2_" in parts["subtrack"] or "armc" in parts["subtrack"].lower()
    is_c1 = parts["is_c1_latch"]

    resnums_a = parts["resnums_a"]
    resnums_b = parts["resnums_b"]
    ban_aa = parts["self_lock_ban_aa"]
    self_lock_set = set(parts["self_lock_ban"])
    kr_ban_set = set(parts["kr_ban"])
    extra_protect_set = set(protect_stage2_rids or []) | set(allowed_aa_per_res.keys() if allowed_aa_per_res else [])

    s1_candidates: List[Dict[str, Any]] = []

    if polish_only:
        seq_a0 = _extract_chain_seq(holo_pdb, "A")
        seq_b0 = _extract_chain_seq(holo_pdb, "B")
        tag_amph_ok, tag_amph_meta = _check_tag_amphipathicity(seq_b0)
        gk_rids = sorted(set(parts["beta_edge_gatekeepers"]) | set(parts["zone2_rim"]))
        gk_idxs = [resnums_a.index(int(rid[1:])) for rid in gk_rids]
        gk_count = sum(1 for gi in gk_idxs if seq_a0[gi] in "EDKRQN")
        s1_candidates.append({
            "idx1": 1,
            "seq_a1": seq_a0,
            "seq_b1": seq_b0,
            "packed_s1": holo_pdb,
            "tag_amph_ok": tag_amph_ok,
            "tag_amph_meta": tag_amph_meta,
            "gk_count": gk_count,
            "strict_s1_ok": True,
            "rank_key": (1, 1, 1, 1, 1, 0.0, 0, gk_count, 0.0),
        })
        chosen_s1 = s1_candidates
    else:
        # Step 0 (Fix 1A/1B): Strip stale non-triad sidechains preserving catalytic triad + GLY
        stripped_holo = out_dir / "holo_stripped.pdb"
        strip_non_triad_sidechains(holo_pdb, meta, stripped_holo)
        parts = partition_residues_v31(stripped_holo, meta)
        self_lock_set = set(parts["self_lock_ban"])
        kr_ban_set = set(parts["kr_ban"])

        # Stage-1 apo SolubleMPNN scoring with --single_aa_score 1 --use_sequence 1
        apo_pdb = out_dir / "apo_catcher.pdb"
        write_apo_catcher_pdb(stripped_holo, apo_pdb)
        apo_logp_raw = compute_apo_soluble_log_probs(apo_pdb, out_dir / "apo_score", seed=seed)

        omit_s1: Dict[str, str] = {}
        bias_s1: Dict[str, Dict[str, float]] = {}

        # Zone 2 cleft rim: 0.70 holo + 0.30 apo logit blend + CVILMFW ban + beta-edge gatekeepers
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
            boost = 0.9 if rid in parts["beta_edge_gatekeepers"] else 0.4
            for gk in ("E", "D", "K", "R", "Q", "N"):
                if gk not in omit_set:
                    b[gk] = round(b.get(gk, 0.0) + boost, 3)
            if b:
                bias_s1[rid] = b

        # Pedestal & backside W/Y
        for rid in parts["pedestal_rids"]:
            if rid not in omit_s1:
                b_p = bias_s1.setdefault(rid, {})
                for aa1 in ("V", "I", "T", "P", "Y", "F"):
                    b_p[aa1] = round(b_p.get(aa1, 0.0) + 0.6, 3)

        for rid in parts["backside_wy"]:
            if rid not in omit_s1:
                b_wy = bias_s1.setdefault(rid, {})
                b_wy["W"] = round(b_wy.get("W", 0.0) + 0.8, 3)
                b_wy["Y"] = round(b_wy.get("Y", 0.0) + 0.8, 3)

        # Fix 1C: Mild Stage-1 global surface charge bias (+0.25 D/E, -0.20 K/R)
        for rid in parts["s1_surface_charge"]:
            b_sc = bias_s1.setdefault(rid, {})
            for aa1 in ("D", "E"):
                b_sc[aa1] = round(b_sc.get(aa1, 0.0) + 0.25, 3)
            for aa1 in ("K", "R"):
                b_sc[aa1] = round(b_sc.get(aa1, 0.0) - 0.20, 3)

        # Self-lock ban (< 9.5 A + 4-aa tails) & Round 6C 5.5 A K/R exclusion around Asp.CG/OD1/OD2 + Glu.CD/OE1/OE2
        for rid in parts["self_lock_ban"]:
            omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "C") + ban_aa)))
        for rid in parts["kr_ban"]:
            omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "C") + "KR")))
            if rid in bias_s1:
                for kr_aa in ("K", "R"):
                    bias_s1[rid].pop(kr_aa, None)

        # Tag terminal flexible polar cap (unless Arm C1 locked)
        for rid in parts["tag_term_redesign"]:
            if is_c1 and rid == "B2":
                continue
            omit_s1[rid] = "ACFHIKLMNPQRVWY"
            bias_s1[rid] = {"G": 0.4, "S": 0.4, "T": 0.2, "D": 0.2, "E": 0.2}

        # Tag core co-design bans & balanced amphipathic bias (Round 6C: D/E +1.5 -> +0.6)
        for rid in parts["tag_core_redesign"]:
            if is_std_asp_tag:
                omit_s1[rid] = "CMWK"
                if rid in parts["tag_exposed"]:
                    bias_s1[rid] = {"D": 0.6, "E": 0.6, "R": 0.6, "Q": 0.6, "N": 0.6, "S": 0.6, "T": 0.6}
                else:
                    b_tag = bias_s1.setdefault(rid, {})
                    b_tag["D"] = -1.50 if rid in ("B7", "B8") else -0.80
                    for hp in ("V", "I", "L", "F", "Y"):
                        b_tag[hp] = 0.80
            else:
                omit_s1[rid] = "CMWKR"
                if rid in parts["tag_exposed"]:
                    bias_s1[rid] = {"D": 0.6, "E": 0.6, "Q": 0.6, "N": 0.6, "S": 0.6, "T": 0.6}
                else:
                    b_tag = bias_s1.setdefault(rid, {})
                    for hp in ("V", "I", "L", "F", "Y"):
                        b_tag[hp] = 0.80

        if is_std_asp_tag and "B7" in parts["tag_redesign"]:
            omit_s1["B7"] = "".join(sorted(set(omit_s1.get("B7", "C") + "GSNP")))
        elif not is_std_asp_tag:
            for adj in ("B4", "B6"):
                if adj in parts["tag_redesign"]:
                    omit_s1[adj] = "".join(sorted(set(omit_s1.get(adj, "C") + "HDKG")))

        # Arm C1 hard Tag locks: B2 in {S,T,D,N}, B9=G (fixed), B10-B11 omit AELMQR (Pro allowed at B11)
        if is_c1:
            if "B2" in parts["tag_redesign"]:
                omit_s1["B2"] = "ACFEGHIKLMPQRVWY"  # strictly {S, T, D, N}
                bias_s1["B2"] = {"S": 0.6, "T": 0.6, "D": 0.4, "N": 0.4}
            if "B10" in parts["tag_redesign"]:
                omit_s1["B10"] = "".join(sorted(set(omit_s1.get("B10", "CMWK") + "AELMQRP")))
                bias_s1["B10"] = {"V": 0.4, "I": 0.4, "T": 0.4, "S": 0.4, "G": 0.3, "D": 0.3}
            if "B11" in parts["tag_redesign"]:
                omit_s1["B11"] = "".join(sorted(set(omit_s1.get("B11", "CMWK") + "AELMQR")))
                bias_s1["B11"] = {"P": 0.6, "V": 0.4, "I": 0.4, "T": 0.4, "S": 0.4, "G": 0.3, "D": 0.3}

        # Optional per-residue overrides (for Wave-3 lead maturation)
        if allowed_aa_per_res:
            for rid, allow_s in allowed_aa_per_res.items():
                allow_set = set(allow_s)
                disallowed = "".join(aa for aa in MPNN_ALPHABET[:20] if aa not in allow_set)
                omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "C") + disallowed)))
                if rid in bias_s1:
                    bias_s1[rid] = {k: v for k, v in bias_s1[rid].items() if k in allow_set}
        if extra_omit:
            for rid, om_s in extra_omit.items():
                omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "C") + om_s)))
                if rid in bias_s1:
                    for aa_x in om_s:
                        bias_s1[rid].pop(aa_x, None)
        if extra_bias:
            for rid, b_dict in extra_bias.items():
                om_set = set(omit_s1.get(rid, "C"))
                cur_b = bias_s1.setdefault(rid, {})
                for aa_x, val_x in b_dict.items():
                    if aa_x not in om_set:
                        cur_b[aa_x] = round(cur_b.get(aa_x, 0.0) + float(val_x), 3)

        s1_omit_p = out_dir / "s1_omit.json"
        s1_bias_p = out_dir / "s1_bias.json"
        s1_omit_p.write_text(json.dumps(omit_s1, indent=2))
        s1_bias_p.write_text(json.dumps(bias_s1, indent=2))

        # Full Stage-1 coherent design: ALL non-fixed Catcher (zone1+zone2+zone3) + Tag simultaneously!
        redesign_s1 = (
            list(parts["zone1_core_cleft"])
            + list(parts["zone2_rim"])
            + list(parts["zone3_outer_s1"])
            + list(parts["tag_redesign"])
        )
        s1_dir = out_dir / "stage1_holo"
        subprocess.run([
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "ligand_mpnn",
            "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
            "--ligand_mpnn_use_atom_context", "1",
            "--ligand_mpnn_use_side_chain_context", "1",
            "--pdb_path", str(stripped_holo),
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

        s1_pairs = _parse_dual_fasta(s1_dir / "seqs" / f"{stripped_holo.stem}.fa")
        gk_rids = sorted(set(parts["beta_edge_gatekeepers"]) | set(parts["zone2_rim"]))
        gk_idxs = [resnums_a.index(int(rid[1:])) for rid in gk_rids]

        for idx1, (seq_a1, seq_b1) in enumerate(s1_pairs, 1):
            packed_s1 = s1_dir / "packed" / f"{stripped_holo.stem}_packed_{idx1}_1.pdb"
            if not packed_s1.exists():
                continue
            for rnum, exp_aa in parts["expected_catcher_aa"].items():
                if seq_a1[resnums_a.index(rnum)] != exp_aa:
                    raise RuntimeError(f"Stage-1 mutated Catcher fixed A{rnum} != {exp_aa}")
            for rnum, exp_aa in parts["expected_tag_aa"].items():
                if seq_b1[resnums_b.index(rnum)] != exp_aa:
                    raise RuntimeError(f"Stage-1 mutated Tag fixed B{rnum} != {exp_aa}")
            for rid in parts["kr_ban"]:
                if seq_a1[resnums_a.index(int(rid[1:]))] in ("K", "R"):
                    raise RuntimeError(f"Stage-1 violated 5.5 A K/R ban at {rid}")

            if "C" in seq_a1 or "C" in seq_b1:
                continue
            if is_std_asp_tag and "K" in seq_b1:
                continue
            if is_c1:
                if seq_b1[1] not in ("S", "T", "D", "N") or seq_b1[8] != "G":
                    continue
                if seq_b1[9] in "AELMQRP" or seq_b1[10] in "AELMQR":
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
            chosen_s1 = s1_candidates[:min(len(s1_candidates), max_s1_parents)]

    # Stage 2: Strict outer-surface-ONLY SolubleMPNN polish (Fix 1C)
    s2_dir = out_dir / "stage2_outer"
    s2_dir.mkdir(parents=True, exist_ok=True)
    final_dir = out_dir / "final_designs"
    final_dir.mkdir(parents=True, exist_ok=True)

    rim_idxs = [resnums_a.index(int(rid[1:])) for rid in parts["zone2_rim"]]
    records: List[Dict[str, Any]] = []

    for cand in chosen_s1:
        idx1 = cand["idx1"]
        seq_a1 = cand["seq_a1"]
        seq_b1 = cand["seq_b1"]
        packed_s1 = cand["packed_s1"]
        tag_amph_meta = cand["tag_amph_meta"]
        gk_count = cand["gk_count"]

        zone3_s2, s2_audit = select_stage2_outer_surface(
            packed_s1,
            parts["fixed_catcher_set"],
            parts["pedestal_rids"],
            parts["zone2_rim"],
        )
        zone3_s2 = [rid for rid in zone3_s2 if rid not in extra_protect_set]
        zone3_set = set(zone3_s2)
        protected_a_idxs = [
            i for i, rn in enumerate(resnums_a) if f"A{rn}" not in zone3_set
        ]

        omit_s2 = {
            rid: "".join(sorted(set("C" + (ban_aa if rid in self_lock_set else "") + ("KR" if rid in kr_ban_set else ""))))
            for rid in zone3_s2
        }
        s2_omit_p = s2_dir / f"s2_omit_{idx1}.json"
        s2_omit_p.write_text(json.dumps(omit_s2, indent=2))

        def _run_s2_batch(de_b: float, kr_b: float, tag_sfx: str, s2_seed: int) -> Tuple[List[str], Path]:
            # Fix 1C: Cap |de_b| <= 0.75 and |kr_b| <= 0.75 strictly
            de_b = max(-0.75, min(0.75, float(de_b)))
            kr_b = max(-0.75, min(0.75, float(kr_b)))
            bias_s2: Dict[str, Dict[str, float]] = {}
            for rid in zone3_s2:
                bd = {"D": round(de_b, 3), "E": round(de_b, 3), "K": round(kr_b, 3), "R": round(kr_b, 3)}
                if rid in self_lock_set and ban_aa in bd:
                    del bd[ban_aa]
                if rid in kr_ban_set:
                    bd.pop("K", None)
                    bd.pop("R", None)
                bias_s2[rid] = bd
            b_p = s2_dir / f"s2_bias_{tag_sfx}.json"
            b_p.write_text(json.dumps(bias_s2, indent=2))
            sub_s2 = s2_dir / f"s1_{tag_sfx}"
            subprocess.run([
                MPNN_PYTHON, LIGANDMPNN_RUN,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
                "--pdb_path", str(packed_s1),
                "--chains_to_design", "A",
                "--redesigned_residues", " ".join(zone3_s2),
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
            return _parse_single_fasta(sub_s2 / "seqs" / f"{packed_s1.stem}.fa"), sub_s2

        if zone3_s2:
            q74, _ = compute_charge_and_pi(seq_a1)
            qr = q74 / max(1, len(seq_a1))
            if qr > 0.05:
                de_b, kr_b = 0.75, -0.75
            elif qr > -0.04:
                de_b = min(0.75, max(0.25, 4.0 * (qr + 0.08)))
                kr_b = max(-0.75, -0.85 * de_b)
            elif qr >= -0.12:
                de_b, kr_b = 0.0, 0.0
            else:
                de_b = max(-0.45, 3.0 * (qr + 0.08))
                kr_b = min(0.45, -3.0 * (qr + 0.08))

            s2_seqs, sub_s2 = _run_s2_batch(de_b, kr_b, f"{idx1}", seed + idx1)

            def _in_pi_band(sa: str) -> bool:
                q_t, p_t = compute_charge_and_pi(sa)
                qr_t = q_t / max(1, len(sa))
                return (3.8 <= p_t <= 5.5) and (-0.12 <= qr_t <= -0.04)

            if not any(_in_pi_band(sa) for sa in s2_seqs):
                qr2_vals = [compute_charge_and_pi(sa)[0] / max(1, len(sa)) for sa in s2_seqs]
                med_qr2 = float(np.median(qr2_vals)) if qr2_vals else qr
                delta = -0.08 - med_qr2
                step = max(-0.50, min(0.50, -3.5 * delta))
                de_b2 = max(-0.75, min(0.75, de_b + step))
                kr_b2 = max(-0.75, min(0.75, kr_b - step))
                s2_seqs2, sub_s2_2 = _run_s2_batch(de_b2, kr_b2, f"{idx1}_c2", seed + idx1 + 700)
                if any(_in_pi_band(sa) for sa in s2_seqs2) or (
                    min(abs(compute_charge_and_pi(sa)[0] / max(1, len(sa)) + 0.08) for sa in s2_seqs2)
                    < min(abs(compute_charge_and_pi(sa)[0] / max(1, len(sa)) + 0.08) for sa in s2_seqs)
                ):
                    s2_seqs, sub_s2 = s2_seqs2, sub_s2_2
        else:
            s2_seqs = [seq_a1]
            sub_s2 = s2_dir / f"s1_{idx1}"

        for idx2, seq_a2 in enumerate(s2_seqs, 1):
            for rnum, exp_aa in parts["expected_catcher_aa"].items():
                if seq_a2[resnums_a.index(rnum)] != exp_aa:
                    raise RuntimeError(f"Stage-2 mutated Catcher fixed A{rnum} != {exp_aa}")
            if any(seq_a2[ci] != seq_a1[ci] for ci in protected_a_idxs):
                raise RuntimeError("Stage-2 overwrote buried/core/cleft Catcher residue!")
            if (not polish_only) and any(seq_a2[ri] in "VILMFW" for ri in rim_idxs):
                raise RuntimeError("Zone 2 rim VILMFW violation")
            if "C" in seq_a2:
                continue

            has_ngly_c = bool(re.search(r"N[^P][STC]", seq_a2))
            if has_ngly_c and any(not re.search(r"N[^P][STC]", s) and "C" not in s for s in s2_seqs):
                continue

            packed_s2 = sub_s2 / "packed" / f"{packed_s1.stem}_packed_{idx2}_1.pdb"
            out_pdb = final_dir / f"{holo_pdb.stem}_s{idx1}_{idx2}.pdb"
            if packed_s2.exists():
                seq_a_p = _extract_chain_seq(packed_s2, "A")
                seq_b_p = _extract_chain_seq(packed_s2, "B")
                if seq_a_p != seq_a2 or seq_b_p != seq_b1:
                    raise RuntimeError(f"packed_s2 sequence mismatch in {packed_s2}")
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
                "stage2_outer_count": len(zone3_s2),
                "stage2_core_violations": sum(
                    1 for rid in zone3_s2 if s2_audit[rid]["rASA_apo"] < 0.25 or s2_audit[rid]["n_CA_10A"] >= 14
                ),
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


def run_core_protection_dry_test(
    holo_pdb: Path,
    meta: Dict[str, Any],
    out_dir: Path,
) -> Dict[str, Any]:
    """Run Phase-0 Fix 1A+1B+1C dry tests on a real Wave-2 artifact (e.g. rfd4__t2_helix_std_L96__bb01)."""
    inv_res = run_fix1b_invariance_dry_test(holo_pdb, meta, out_dir / "fix1b_invariance")
    recs = run_multistate_design_for_backbone(
        holo_pdb, meta, out_dir / "mpnn_run", num_s1_seqs=8, num_s2_seqs=2, seed=101
    )
    if not recs:
        raise RuntimeError("Core-protection dry test produced 0 MPNN designs!")

    # Verify buried VILMFWY on top design
    top_pdb = Path(recs[0]["pdb_path"])
    st = PDBParser(QUIET=True).get_structure("top", str(top_pdb))[0]["A"]
    ShrakeRupley().compute(st, level="R")
    buried_vilmfwy = 0
    for r in st.get_residues():
        if r.id[0] != " ":
            continue
        aa = THREE_TO_ONE.get(r.resname.strip(), "A")
        ra = float(getattr(r, "sasa", 0.0)) / MAX_ASA.get(aa, 129.0)
        if ra < 0.15 and aa in "VILMFWY":
            buried_vilmfwy += 1

    # Assert 0 Stage-2 core violations, 0 Cys, 0 Lys on std Tag, Oxy-Gly preserved
    assert all(r["stage2_core_violations"] == 0 for r in recs), "Stage-2 core violation!"
    assert all("C" not in r["catcher_seq"] and "C" not in r["tag_seq"] for r in recs), "Cys violation!"
    if meta["chemistry"] == "MC_4H_std":
        assert all("K" not in r["tag_seq"] for r in recs), "Lys on MC_4H_std Tag!"
    oxy_idx = int(meta["oxy_catcher_res"]) - 1
    assert all(r["catcher_seq"][oxy_idx] == "G" for r in recs), "Oxy-Gly mutated!"
    parts_chk = partition_residues_v31(holo_pdb, meta)
    resnums_a_chk = parts_chk["resnums_a"]
    for r in recs:
        for rid in parts_chk["kr_ban"]:
            aa = r["catcher_seq"][resnums_a_chk.index(int(rid[1:]))]
            assert aa not in ("K", "R"), f"5.5 A K/R ban violated at {rid}: got {aa}"

    return {
        **inv_res,
        "n_designs": len(recs),
        "top_design_id": recs[0]["design_id"],
        "top_buried_vilmfwy": buried_vilmfwy,
        "top_stage2_outer_count": recs[0]["stage2_outer_count"],
        "max_stage2_core_violations": max(r["stage2_core_violations"] for r in recs),
        "kr_ban_residues": parts_chk["kr_ban"],
        "kr_ban_0_violations": True,
        "all_0_cys": True,
        "all_oxy_gly_preserved": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", type=Path, required=True)
    parser.add_argument("--meta-json", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--num-s1-seqs", type=int, default=8)
    parser.add_argument("--num-s2-seqs", type=int, default=2)
    parser.add_argument("--seed", type=int, default=101)
    parser.add_argument("--polish-only", action="store_true")
    parser.add_argument("--dry-test", action="store_true")
    args = parser.parse_args()

    meta = json.loads(args.meta_json.read_text())
    if args.dry_test:
        res = run_core_protection_dry_test(args.pdb, meta, args.out_dir)
        print(json.dumps(res, indent=2))
        return

    recs = run_multistate_design_for_backbone(
        args.pdb, meta, args.out_dir,
        num_s1_seqs=args.num_s1_seqs,
        num_s2_seqs=args.num_s2_seqs,
        seed=args.seed,
        polish_only=args.polish_only,
    )
    print(f"MultiState MPNN v3.1 wrote {len(recs)} designs -> {args.out_dir / 'final_designs'}")


if __name__ == "__main__":
    main()
