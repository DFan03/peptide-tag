#!/usr/bin/env python3
"""
Pilot-40B Controlled A/B Experiment: Joint Tag + Catcher Co-Design.

Selects the 16 best already-folded Pilot-1280 backbones spanning all 4 tracks
(1A, 1B, 2, 3) and both generators (BoltzGen & RFD4-Proteina), unfreezes
non-catalytic Tag positions (B3..B12 on 14-aa 1A/1B/2; B3..B10 on 12-aa 3),
runs:
  Stage 1: LigandMPNN joint Tag + Catcher core/pocket/twilight co-design
           (T=0.15, 32 seqs/bb = 512 pairs)
  Stage 2: SolubleMPNN outer Catcher surface polish (keeping Tag B and Catcher
           core/pocket/triad 100% FIXED)
  Filter : Tag hygiene + Catcher developability -> Top 40 balanced pairs
  Stage 3: 5-mode AF3 v2.2 validation (holo, apo1x, apo2x, loop_halo, loop_gfp)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from Bio.PDB import PDBIO, PDBParser, ShrakeRupley

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_phaseB_gpu_smoke import measure_triad_bond_geometry  # noqa: E402
from score_bakeoff_filters import check_tag_hygiene, compute_charge_and_pi  # noqa: E402

LIGANDMPNN_PY = "<DATA_ROOT>/pd/tools/LigandMPNN/run.py"
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
AF3_PYTHON = "/opt/soft/anaconda3/envs/af3/bin/python"
LIGANDMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_v_32_010_25.pt"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt"
PACKER_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt"

DEFAULT_AF3_PILOT40_TSV = Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40_af3/summary_pilot40_af3.tsv")
DEFAULT_PILOT1280_TSV = Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot1280/pilot1280_scored.tsv")
DEFAULT_SPECS_DIR = Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot1280/specs")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40B_codesign")

TRACKS = [
    "track1a_beta_ppii",
    "track1b_beta_hairpin",
    "track2_radial_ncap",
    "track3_open_saddle",
]

THREE_TO_ONE = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M", "ASH": "D", "GLH": "E", "LYN": "K", "HID": "H", "HIE": "H",
}
ONE_TO_THREE = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
    "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
    "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
    "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


def _resolve_existing_path(primary: Path, fallback: Path) -> Path:
    return primary if primary.exists() else fallback


def select_16_backbones(
    af3_tsv: Path,
    pilot1280_tsv: Path,
    specs_dir: Path,
    per_track: int = 4,
) -> List[Dict[str, Any]]:
    """Select 16 distinct folded backbones spanning all 4 tracks & both generators."""
    with open(af3_tsv, newline="") as fh:
        af3_rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(pilot1280_tsv, newline="") as fh:
        p1280_map = {r["design_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    by_id: Dict[Tuple[str, str], List[Dict[str, str]]] = defaultdict(list)
    for r in af3_rows:
        by_id[(r["design_id"], r["eval_mode"])].append(r)

    bb_best: Dict[Tuple[str, str, str, str], Dict[str, Any]] = {}
    for did in sorted({r["design_id"] for r in af3_rows}):
        p = p1280_map[did]
        if not (
            p["triad_found"] == "True"
            and p["exit_pore_pass"] == "True"
            and p["tm_pass"] == "True"
        ):
            continue
        apo1x_list = by_id[(did, "apo1x")]
        if not apo1x_list:
            continue
        apo1x = max(apo1x_list, key=lambda x: float(x["ranking_score"]))
        ptm = float(apo1x["ptm"])
        rmsd = float(apo1x["catcher_ca_rmsd_A"])
        plddt = float(apo1x["catcher_plddt"])

        gen = "boltzgen" if did.startswith("arm1_") or did.startswith("arm2_") else "rfd4"
        parts = did.split("__")
        base = parts[1]
        bb_stem = parts[2].rsplit("_seq", 1)[0]
        key = (p["track"], gen, base, bb_stem)
        fold_score = ptm - 0.02 * rmsd

        final_pdb = Path(p["file"])
        bb_pdb = final_pdb.parents[1] / "backbones_pdb" / f"{bb_stem}.pdb"
        meta_json = specs_dir / gen / "yamls" / f"{base}_meta.json"
        if not bb_pdb.exists():
            raise FileNotFoundError(f"Missing raw backbone PDB: {bb_pdb}")
        if not meta_json.exists():
            raise FileNotFoundError(f"Missing meta JSON: {meta_json}")

        cand = {
            "track": p["track"],
            "generator": gen,
            "base": base,
            "bb_stem": bb_stem,
            "source_design_id": did,
            "apo1x_ptm": round(ptm, 4),
            "apo1x_ca_rmsd_A": round(rmsd, 4),
            "apo1x_plddt": round(plddt, 2),
            "fold_score": round(fold_score, 4),
            "backbone_pdb": str(bb_pdb),
            "meta_json": str(meta_json),
        }
        if key not in bb_best or (fold_score, ptm, -rmsd) > (
            bb_best[key]["fold_score"],
            bb_best[key]["apo1x_ptm"],
            -bb_best[key]["apo1x_ca_rmsd_A"],
        ):
            bb_best[key] = cand

    selected: List[Dict[str, Any]] = []
    for track in TRACKS:
        pool = [v for k, v in bb_best.items() if k[0] == track]
        bg = sorted(
            [x for x in pool if x["generator"] == "boltzgen"],
            key=lambda x: (-x["fold_score"], -x["apo1x_ptm"], x["apo1x_ca_rmsd_A"]),
        )
        rf = sorted(
            [x for x in pool if x["generator"] == "rfd4"],
            key=lambda x: (-x["fold_score"], -x["apo1x_ptm"], x["apo1x_ca_rmsd_A"]),
        )
        chosen: List[Dict[str, Any]] = []
        if bg:
            chosen.append(bg[0])
        if rf:
            chosen.append(rf[0])
        chosen_stems = {x["bb_stem"] for x in chosen}
        rest = sorted(
            [x for x in pool if x["bb_stem"] not in chosen_stems],
            key=lambda x: (-x["fold_score"], -x["apo1x_ptm"], x["apo1x_ca_rmsd_A"]),
        )
        for item in rest:
            if len(chosen) >= per_track:
                break
            chosen.append(item)
        chosen.sort(key=lambda x: (-x["apo1x_ptm"], x["apo1x_ca_rmsd_A"]))
        selected.extend(chosen)

    # Order globally so idx 1 is the highest apo1x pTM backbone (best for --dry-test)
    selected.sort(key=lambda x: (-x["apo1x_ptm"], x["apo1x_ca_rmsd_A"], x["track"]))
    for i, item in enumerate(selected, 1):
        item["bb_idx"] = i
    return selected


def extract_chain_seqs(pdb_path: Path) -> Tuple[str, List[int], str, List[int]]:
    """Return (catcher_seq, catcher_resnums, tag_seq, tag_resnums)."""
    model = PDBParser(QUIET=True).get_structure("s", str(pdb_path))[0]

    def _one(cid: str) -> Tuple[str, List[int]]:
        rnums, chars = [], []
        for r in model[cid].get_residues():
            if r.id[0] != " ":
                continue
            rnums.append(int(r.id[1]))
            chars.append(THREE_TO_ONE.get(r.resname.strip(), "G"))
        return "".join(chars), rnums

    seq_a, r_a = _one("A")
    seq_b, r_b = _one("B")
    return seq_a, r_a, seq_b, r_b


def partition_residues_codesign(
    pdb_path: Path,
    track: str,
    meta: Dict[str, Any],
) -> Dict[str, Any]:
    """Compute Catcher & Tag fixed/redesigned masks, rim, backside W/Y, and self-lock bans."""
    struct = PDBParser(QUIET=True).get_structure("bb", str(pdb_path))
    model = struct[0]
    chain_a = model["A"]
    chain_b = model["B"]
    ShrakeRupley().compute(chain_a, level="R")

    ctx_atoms = []
    for cid in ("B", "C", "D", "E", "W", "X", "Y"):
        if cid in model:
            ctx_atoms.extend([a.get_coord() for a in model[cid].get_atoms() if a.element != "H"])
    ctx_coords = np.asarray(ctx_atoms, dtype=np.float64)

    triad_res = [int(x) for x in meta["triad_res"]]
    expected_aa = {int(k): str(v) for k, v in meta["expected_motif_aa"].items()}
    self_lock_ban_aa = str(meta["self_lock_ban_aa"])

    if "track2" in track:
        asn_res = triad_res[0]
        glu_res = triad_res[1]
        ser_candidates = [r for r, aa in expected_aa.items() if aa == "S"]
        if not ser_candidates:
            raise ValueError(f"Track-2 N0 Ser missing in meta expected_motif_aa={expected_aa}")
        ser_res = int(ser_candidates[0])
        asn_plus1 = asn_res + 1
        fixed_catcher_s1 = sorted({asn_res, glu_res, ser_res})
        vil_clamp_res = asn_plus1
        cat_tag_res = 5
    else:
        fixed_catcher_s1 = sorted(triad_res)  # Lys + Glu only
        vil_clamp_res = None
        cat_tag_res = 6

    res_list_a = [r for r in chain_a.get_residues() if r.id[0] == " "]
    resnums_a = [int(r.id[1]) for r in res_list_a]
    tail_set = set(resnums_a[:6] + resnums_a[-6:])

    triad_pts = []
    for r in res_list_a:
        if int(r.id[1]) in triad_res:
            triad_pts.extend([a.get_coord() for a in r.get_atoms() if a.element != "H"])
    triad_center = (
        np.mean(triad_pts, axis=0)
        if triad_pts
        else np.mean([r["CA"].get_coord() for r in res_list_a if "CA" in r], axis=0)
    )

    core_pocket_twilight: List[str] = []
    core_backside_wy: List[str] = []
    core_backside_fallback: List[str] = []
    surface_rim: List[str] = []
    surface_outer: List[str] = []
    rim_all: List[str] = []
    self_lock_ban: List[str] = []

    for res in res_list_a:
        rnum = int(res.id[1])
        aa = THREE_TO_ONE.get(res.resname.strip(), "A")
        rasa = float(getattr(res, "sasa", 0.0)) / MAX_ASA.get(aa, 129.0)
        rcoords = np.asarray([a.get_coord() for a in res.get_atoms() if a.element != "H"])
        min_d_ctx = float(np.linalg.norm(rcoords[:, None, :] - ctx_coords[None, :, :], axis=-1).min())
        ca_xyz = res["CA"].get_coord() if "CA" in res else rcoords.mean(axis=0)
        d_triad = float(np.linalg.norm(ca_xyz - triad_center))
        rid = f"A{rnum}"

        if rnum in fixed_catcher_s1:
            continue
        if vil_clamp_res is not None and rnum == vil_clamp_res:
            core_pocket_twilight.append(rid)
            continue

        if rasa >= 0.10 and min_d_ctx <= 6.0:
            rim_all.append(rid)
        if rasa < 0.05 and min_d_ctx > 12.0:
            core_backside_wy.append(rid)
        elif rasa < 0.12 and min_d_ctx > 9.0:
            core_backside_fallback.append((rasa, -min_d_ctx, rid))
        if rnum in tail_set or d_triad < 16.0:
            self_lock_ban.append(rid)
        if min_d_ctx <= 4.5 or rasa < 0.15:
            core_pocket_twilight.append(rid)
        elif min_d_ctx <= 6.0:
            surface_rim.append(rid)
        else:
            surface_outer.append(rid)

    if len(core_backside_wy) < 3 and core_backside_fallback:
        core_backside_fallback.sort()
        for _, _, rid in core_backside_fallback:
            if rid not in core_backside_wy:
                core_backside_wy.append(rid)
            if len(core_backside_wy) >= 3:
                break

    resnums_b = [int(r.id[1]) for r in chain_b.get_residues() if r.id[0] == " "]
    n_b = len(resnums_b)
    # Fixed Tag B: B1-B2 (GS), last 2 residues (SG / TG), and catalytic residue (B6 D or B5 K)
    fixed_tag_rnums = {resnums_b[0], resnums_b[1], resnums_b[-2], resnums_b[-1], cat_tag_res}
    tag_redesign = [f"B{r}" for r in resnums_b if r not in fixed_tag_rnums]
    expected_tag_len = 12 if "track3" in track else 14
    if n_b != expected_tag_len:
        raise ValueError(f"Expected tag_len={expected_tag_len} for {track}, got {n_b}")

    return {
        "resnums_a": resnums_a,
        "resnums_b": resnums_b,
        "fixed_catcher_s1": fixed_catcher_s1,
        "vil_clamp_res": vil_clamp_res,
        "cat_tag_res": cat_tag_res,
        "fixed_tag_rnums": sorted(fixed_tag_rnums),
        "tag_redesign": tag_redesign,
        "core_pocket_twilight": core_pocket_twilight,
        "core_backside_wy": core_backside_wy,
        "surface_rim": surface_rim,
        "surface_outer": surface_outer,
        "rim_all_ge0p10": rim_all,
        "self_lock_ban": self_lock_ban,
        "self_lock_ban_aa": self_lock_ban_aa,
        "expected_catcher_aa": {r: expected_aa[r] for r in fixed_catcher_s1 if r in expected_aa},
    }


def parse_mpnn_dual_fasta(fasta_path: Path) -> List[Dict[str, Any]]:
    """Parse LigandMPNN dual-chain FASTA entries (skipping native entry 0)."""
    lines = [ln.strip() for ln in fasta_path.read_text().splitlines() if ln.strip()]
    entries: List[Dict[str, Any]] = []
    for i in range(0, len(lines), 2):
        hdr = lines[i]
        seq_raw = lines[i + 1]
        if i == 0:
            continue
        parts = [p.strip() for p in seq_raw.split(":")]
        if len(parts) < 2:
            raise ValueError(f"Expected >=2 colon-separated chains in {fasta_path}, got {seq_raw}")
        meta_kv: Dict[str, float] = {}
        for tok in hdr.split(","):
            if "=" in tok:
                k, v = tok.split("=", 1)
                k = k.strip()
                if k in ("overall_confidence", "ligand_confidence", "seq_rec"):
                    try:
                        meta_kv[k] = float(v.strip())
                    except ValueError:
                        pass
        entries.append({
            "seq_a": parts[0],
            "seq_b": parts[1],
            "overall_confidence": meta_kv.get("overall_confidence", float("nan")),
            "ligand_confidence": meta_kv.get("ligand_confidence", float("nan")),
        })
    return entries


def compute_stage1_log_probs(stats_pt: Path, n_a: int, n_b: int) -> List[Dict[str, float]]:
    """Compute exact per-design mean log-probs (joint and Tag-B) from LigandMPNN stats .pt."""
    import torch

    d = torch.load(stats_pt, map_location="cpu")
    lp = d["log_probs"]      # [B, L, 21]
    seqs = d["generated_sequences"]  # [B, L]
    cmask = d["chain_mask"] * d["mask"]  # [L]
    idx = torch.arange(seqs.shape[1])
    gathered = lp[:, idx, seqs]  # [B, L]
    b_mask = torch.zeros_like(cmask)
    b_mask[n_a : n_a + n_b] = 1.0
    tag_mask = cmask * b_mask

    out: List[Dict[str, float]] = []
    for i in range(seqs.shape[0]):
        j_lp = float((gathered[i] * cmask).sum() / cmask.sum().clamp(min=1.0))
        t_lp = float((gathered[i] * tag_mask).sum() / tag_mask.sum().clamp(min=1.0))
        out.append({"joint_mean_log_prob": round(j_lp, 4), "tag_mean_log_prob": round(t_lp, 4)})
    return out


def compute_interface_contacts(pdb_path: Path, fixed_tag_rnums: set[int]) -> Dict[str, Any]:
    """Count Catcher-Tag heavy-atom contacts <= 4.5 A and nonpolar contacts on redesigned Tag sites."""
    model = PDBParser(QUIET=True).get_structure("c", str(pdb_path))[0]
    a_atoms = [a for a in model["A"].get_atoms() if a.element != "H"]
    b_atoms = [a for a in model["B"].get_atoms() if a.element != "H"]
    if not a_atoms or not b_atoms:
        return {"inter_contacts_4p5A": 0, "hyd_inter_contacts_4p5A": 0, "tag_buried_teeth": 0}

    a_xyz = np.asarray([a.get_coord() for a in a_atoms], dtype=np.float64)
    b_xyz = np.asarray([a.get_coord() for a in b_atoms], dtype=np.float64)
    dmat = np.linalg.norm(a_xyz[:, None, :] - b_xyz[None, :, :], axis=-1)
    pair_mask = dmat <= 4.5
    n_contacts = int(np.sum(pair_mask))

    hyd_contacts = 0
    for ib, ba in enumerate(b_atoms):
        rnum = int(ba.get_parent().id[1])
        if rnum in fixed_tag_rnums:
            continue
        if ba.element == "C":
            for ia in np.where(pair_mask[:, ib])[0]:
                if a_atoms[int(ia)].element == "C":
                    hyd_contacts += 1

    # Count redesigned hydrophobic Tag teeth (A,V,I,L,F,Y,P) with >= 1 Catcher heavy contact <= 4.5 A
    buried_teeth = 0
    for r in model["B"].get_residues():
        if r.id[0] != " ":
            continue
        rnum = int(r.id[1])
        if rnum in fixed_tag_rnums:
            continue
        aa = THREE_TO_ONE.get(r.resname.strip(), "G")
        if aa not in ("A", "V", "I", "L", "F", "Y"):
            continue
        r_xyz = np.asarray([a.get_coord() for a in r.get_atoms() if a.element != "H"], dtype=np.float64)
        if len(r_xyz) and float(np.linalg.norm(r_xyz[:, None, :] - a_xyz[None, :, :], axis=-1).min()) <= 4.5:
            buried_teeth += 1

    return {
        "inter_contacts_4p5A": n_contacts,
        "hyd_inter_contacts_4p5A": hyd_contacts,
        "tag_buried_teeth": buried_teeth,
    }


def thread_catcher_onto_pdb(src_pdb: Path, dst_pdb: Path, chain_a_seq: str) -> None:
    """Thread final Stage-2 Catcher sequence onto Stage-1 packed PDB, preserving Tag B & NH3 HETATMs."""
    struct = PDBParser(QUIET=True).get_structure("s", str(src_pdb))
    res_list = [r for r in struct[0]["A"].get_residues() if r.id[0] == " "]
    if len(res_list) != len(chain_a_seq):
        raise ValueError(f"Catcher len mismatch: {len(chain_a_seq)} vs {len(res_list)} in {src_pdb}")
    for res, aa in zip(res_list, chain_a_seq):
        new3 = ONE_TO_THREE[aa]
        if res.resname.strip() != new3:
            res.resname = new3
            for aname in [a.get_id() for a in list(res.get_atoms()) if a.get_id() not in ("N", "CA", "C", "O", "CB")]:
                res.detach_child(aname)
            if new3 == "GLY" and "CB" in res:
                res.detach_child("CB")
    io = PDBIO()
    io.set_structure(struct)
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(dst_pdb))


def tag_sidechain_q74(seq: str) -> float:
    """Sidechain-only net charge at pH 7.4 (relevant for internal loop fusions)."""
    pka = {"D": 3.9, "E": 4.1, "H": 6.0, "C": 8.3, "Y": 10.1, "K": 10.5, "R": 12.5}
    q = 0.0
    for aa in seq:
        if aa in ("K", "R", "H"):
            q += 1.0 / (1.0 + 10.0 ** (7.4 - pka[aa]))
        elif aa in ("D", "E", "C", "Y"):
            q -= 1.0 / (1.0 + 10.0 ** (pka[aa] - 7.4))
    return round(q, 3)


def run_codesign_stages(
    backbones: List[Dict[str, Any]],
    out_root: Path,
    seqs_per_bb: int = 32,
    stage1_temp: float = 0.15,
    stage2_batch: int = 4,
    stage2_temp: float = 0.15,
    seed_base: int = 101,
) -> Dict[str, Any]:
    """Run Stage 1 (LigandMPNN joint Tag+Catcher), Stage 2 (SolubleMPNN surface), and Hygiene selection."""
    out_root.mkdir(parents=True, exist_ok=True)
    s1_root = out_root / "stage1_ligandmpnn"
    s2_root = out_root / "stage2_solublempnn"
    final_dir = out_root / "final_designs"
    s1_root.mkdir(parents=True, exist_ok=True)
    s2_root.mkdir(parents=True, exist_ok=True)
    final_dir.mkdir(parents=True, exist_ok=True)

    # 1. Stage 1 per-backbone LigandMPNN (joint Tag + Catcher core/pocket/twilight)
    bb_meta_cache: Dict[str, Dict[str, Any]] = {}
    s2_pdb_list: List[str] = []
    s2_redesign_multi: Dict[str, str] = {}
    s2_omit_multi: Dict[str, Dict[str, str]] = {}
    s2_bias_multi: Dict[str, Dict[str, Dict[str, float]]] = {}
    stage1_records: List[Dict[str, Any]] = []

    for bb in backbones:
        bb_stem = bb["bb_stem"]
        track = bb["track"]
        pdb_bb = Path(bb["backbone_pdb"])
        meta = json.loads(Path(bb["meta_json"]).read_text())
        parts = partition_residues_codesign(pdb_bb, track, meta)
        native_a, resnums_a, native_b, resnums_b = extract_chain_seqs(pdb_bb)

        # Verify initial fixed motif residues in raw backbone
        for rnum, exp_aa in parts["expected_catcher_aa"].items():
            idx = resnums_a.index(rnum)
            if native_a[idx] != exp_aa:
                raise RuntimeError(f"Backbone {bb_stem} A{rnum} is {native_a[idx]}, expected {exp_aa}")

        omit_s1: Dict[str, str] = {}
        for rid in parts["rim_all_ge0p10"]:
            omit_s1[rid] = "CWF"
        for rid in parts["self_lock_ban"]:
            omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "") + parts["self_lock_ban_aa"])))
        if parts["vil_clamp_res"] is not None:
            omit_s1[f"A{parts['vil_clamp_res']}"] = "ACDEFGHKMNPQRSTWY"  # allow {V,I,L}
        for rid in parts["tag_redesign"]:
            omit_s1[rid] = "CMWKR" if "track2" in track else "CMW"
        if "track2" in track:
            # Prevent glycation ([HDK]K|K[HDK]|KG|GK) next to fixed B5=K and NG deamidation at B7
            for adj in ("B4", "B6"):
                if adj in parts["tag_redesign"]:
                    omit_s1[adj] = "".join(sorted(set(omit_s1[adj] + "HDKG")))
            if "B7" in parts["tag_redesign"]:
                omit_s1["B7"] = "".join(sorted(set(omit_s1["B7"] + "N")))
        else:
            # Prevent deamidation/cis-Pro (DG/DS/DN/DP) next to fixed B6=D
            if "B7" in parts["tag_redesign"]:
                omit_s1["B7"] = "".join(sorted(set(omit_s1["B7"] + "GSNP")))

        bias_s1 = {rid: {"W": 3.5, "Y": 1.8} for rid in parts["core_backside_wy"]}
        redesign_s1 = list(parts["core_pocket_twilight"]) + list(parts["tag_redesign"])

        bb_s1_dir = s1_root / bb_stem
        bb_s1_dir.mkdir(parents=True, exist_ok=True)
        omit_s1_p = bb_s1_dir / "s1_omit.json"
        bias_s1_p = bb_s1_dir / "s1_bias.json"
        omit_s1_p.write_text(json.dumps(omit_s1))
        bias_s1_p.write_text(json.dumps(bias_s1))

        fa_path = bb_s1_dir / "seqs" / f"{pdb_bb.stem}.fa"
        stats_pt = bb_s1_dir / "stats" / f"{pdb_bb.stem}.pt"
        if not (fa_path.exists() and stats_pt.exists()):
            cmd = [
                MPNN_PYTHON, LIGANDMPNN_PY,
                "--model_type", "ligand_mpnn",
                "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
                "--ligand_mpnn_use_atom_context", "1",
                "--ligand_mpnn_use_side_chain_context", "1",
                "--pdb_path", str(pdb_bb),
                "--chains_to_design", "A,B",
                "--redesigned_residues", " ".join(redesign_s1),
                "--omit_AA", "C",
                "--omit_AA_per_residue", str(omit_s1_p),
                *(["--bias_AA_per_residue", str(bias_s1_p)] if bias_s1 else []),
                "--pack_side_chains", "1",
                "--checkpoint_path_sc", PACKER_CKPT,
                "--number_of_packs_per_design", "1",
                "--repack_everything", "0",
                "--pack_with_ligand_context", "1",
                "--batch_size", str(seqs_per_bb),
                "--number_of_batches", "1",
                "--temperature", str(stage1_temp),
                "--save_stats", "1",
                "--seed", str(seed_base + bb["bb_idx"]),
                "--out_folder", str(bb_s1_dir),
            ]
            subprocess.run(cmd, check=True)

        fa_entries = parse_mpnn_dual_fasta(fa_path)
        lp_stats = compute_stage1_log_probs(stats_pt, len(resnums_a), len(resnums_b))
        if len(fa_entries) != seqs_per_bb:
            raise RuntimeError(f"Expected {seqs_per_bb} Stage-1 seqs for {bb_stem}, got {len(fa_entries)}")

        # Prepare Stage 2 masks (keeping Stage-1 Catcher core/pocket/triad & ALL Tag B FIXED)
        omit_s2: Dict[str, str] = {}
        for rid in parts["rim_all_ge0p10"]:
            omit_s2[rid] = "CWF"
        for rid in parts["self_lock_ban"]:
            omit_s2[rid] = "".join(sorted(set(omit_s2.get(rid, "") + parts["self_lock_ban_aa"])))
        ban_set = set(parts["self_lock_ban"])
        surf_res = list(parts["surface_rim"]) + list(parts["surface_outer"])

        bb_meta_cache[bb_stem] = {
            "bb": bb,
            "meta": meta,
            "parts": parts,
            "native_a": native_a,
            "native_b": native_b,
            "resnums_a": resnums_a,
            "resnums_b": resnums_b,
        }

        for s_idx in range(seqs_per_bb):
            ent = fa_entries[s_idx]
            packed_s1 = bb_s1_dir / "packed" / f"{pdb_bb.stem}_packed_{s_idx + 1}_1.pdb"
            if not packed_s1.exists():
                raise FileNotFoundError(f"Missing Stage-1 packed PDB: {packed_s1}")

            # Verify Stage-1 catalytic & swivel invariants immediately
            s1_a, s1_b = ent["seq_a"], ent["seq_b"]
            assert "C" not in s1_a and "C" not in s1_b, f"Cys in Stage-1 {bb_stem} #{s_idx + 1}"
            assert "M" not in s1_b, f"Met in Stage-1 Tag {bb_stem} #{s_idx + 1}"
            for rnum, exp_aa in parts["expected_catcher_aa"].items():
                assert s1_a[resnums_a.index(rnum)] == exp_aa, f"Stage-1 mutated A{rnum} in {bb_stem}"
            if parts["vil_clamp_res"] is not None:
                assert s1_a[resnums_a.index(parts["vil_clamp_res"])] in ("V", "I", "L")
            for rnum in parts["fixed_tag_rnums"]:
                b_i = resnums_b.index(rnum)
                assert s1_b[b_i] == native_b[b_i], f"Stage-1 mutated fixed B{rnum} in {bb_stem}"

            # Adaptive outer-surface D/E/K/R bias so Stage-2 hits [-0.11, -0.06] & pI [4.0, 5.3]
            q74_s1, _ = compute_charge_and_pi(s1_a)
            q_res_s1 = q74_s1 / len(s1_a)
            if q_res_s1 < -0.105:
                de_d, de_e, kr_p = -0.35, -0.35, 0.50
            elif q_res_s1 < -0.085:
                de_d, de_e, kr_p = 0.0, 0.0, 0.15
            elif q_res_s1 < -0.055:
                de_d, de_e, kr_p = 0.45, 0.55, -0.25
            else:
                de_d, de_e, kr_p = 0.85, 0.95, -0.55
            bias_s2: Dict[str, Dict[str, float]] = {}
            for rid in parts["surface_outer"]:
                b_dict = {"D": de_d, "E": de_e, "K": kr_p, "R": kr_p}
                if rid in ban_set and parts["self_lock_ban_aa"] in b_dict:
                    del b_dict[parts["self_lock_ban_aa"]]
                bias_s2[rid] = b_dict

            p_key = str(packed_s1)
            s2_pdb_list.append(p_key)
            s2_redesign_multi[p_key] = " ".join(surf_res)
            s2_omit_multi[p_key] = omit_s2
            s2_bias_multi[p_key] = bias_s2

            stage1_records.append({
                "bb_stem": bb_stem,
                "s_idx": s_idx + 1,
                "packed_s1": p_key,
                "s1_seq_a": s1_a,
                "s1_seq_b": s1_b,
                "overall_confidence": ent["overall_confidence"],
                "ligand_confidence": ent["ligand_confidence"],
                **lp_stats[s_idx],
            })

    # 2. Stage 2 SolubleMPNN batch across all Stage-1 packed PDBs (1 model load)
    s2_pdb_json = s2_root / "s2_pdbs.json"
    s2_redesign_json = s2_root / "s2_redesign.json"
    s2_omit_json = s2_root / "s2_omit.json"
    s2_bias_json = s2_root / "s2_bias.json"
    s2_pdb_json.write_text(json.dumps(s2_pdb_list))
    s2_redesign_json.write_text(json.dumps(s2_redesign_multi))
    s2_omit_json.write_text(json.dumps(s2_omit_multi))
    s2_bias_json.write_text(json.dumps(s2_bias_multi))

    subprocess.run([
        MPNN_PYTHON, LIGANDMPNN_PY,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path_multi", str(s2_pdb_json),
        "--chains_to_design", "A",
        "--redesigned_residues_multi", str(s2_redesign_json),
        "--omit_AA", "C",
        "--omit_AA_per_residue_multi", str(s2_omit_json),
        "--bias_AA_per_residue_multi", str(s2_bias_json),
        "--pack_side_chains", "0",
        "--batch_size", str(stage2_batch),
        "--number_of_batches", "1",
        "--temperature", str(stage2_temp),
        "--seed", str(seed_base + 500),
        "--out_folder", str(s2_root),
    ], check=True)

    # 3. Merge Stage-1 + Stage-2, score all 512 (or 32 in dry-test) co-designed pairs
    all_rows: List[Dict[str, Any]] = []
    for rec in stage1_records:
        bb_stem = rec["bb_stem"]
        cache = bb_meta_cache[bb_stem]
        bb = cache["bb"]
        meta = cache["meta"]
        parts = cache["parts"]
        resnums_a = cache["resnums_a"]
        resnums_b = cache["resnums_b"]
        track = bb["track"]

        packed_s1 = Path(rec["packed_s1"])
        s2_fa = s2_root / "seqs" / f"{packed_s1.stem}.fa"
        s2_entries = parse_mpnn_dual_fasta(s2_fa)

        # Select best SolubleMPNN outer-surface polish hitting [-0.11, -0.06] & pI [4.0, 5.3]
        best_s2 = None
        best_key = (-1, -999.0)
        for cand in s2_entries:
            seq_a = cand["seq_a"]
            q74, pi_val = compute_charge_and_pi(seq_a)
            q_res = q74 / len(seq_a)
            eps = 5500 * seq_a.count("W") + 1490 * seq_a.count("Y")
            in_win = int((-0.11 <= q_res <= -0.06) and (4.0 <= pi_val <= 5.3) and eps >= 5500)
            dist = -abs(q_res - (-0.085))
            k = (in_win, round(dist, 4), cand["overall_confidence"])
            if best_s2 is None or k > best_key:
                best_key = k
                best_s2 = cand

        assert best_s2 is not None
        final_a = best_s2["seq_a"]
        final_b = best_s2["seq_b"]

        # Programmatic Stage-1 -> Stage-2 retention verification
        assert final_b == rec["s1_seq_b"], f"Stage-2 modified Tag B in {bb_stem} #{rec['s_idx']}"
        rnum_to_idx_a = {r: idx for idx, r in enumerate(resnums_a)}
        for rid in parts["core_pocket_twilight"]:
            idx_a = rnum_to_idx_a[int(rid[1:])]
            assert final_a[idx_a] == rec["s1_seq_a"][idx_a], f"Stage-2 overwrote {rid}"
        for rnum, exp_aa in parts["expected_catcher_aa"].items():
            assert final_a[rnum_to_idx_a[rnum]] == exp_aa
        if parts["vil_clamp_res"] is not None:
            assert final_a[rnum_to_idx_a[parts["vil_clamp_res"]]] in ("V", "I", "L")
        for rid in parts["rim_all_ge0p10"]:
            assert final_a[rnum_to_idx_a[int(rid[1:])]] not in ("W", "F")
        assert "C" not in final_a and "C" not in final_b

        design_id = f"{bb['generator']}__{bb['base']}__{bb_stem}_p40b_{rec['s_idx']}"
        final_pdb = final_dir / f"{design_id}.pdb"
        thread_catcher_onto_pdb(packed_s1, final_pdb, final_a)

        # Compute hygiene & interface metrics
        contacts = compute_interface_contacts(final_pdb, set(parts["fixed_tag_rnums"]))
        geom = measure_triad_bond_geometry(final_pdb, track, meta)
        hyg = check_tag_hygiene(final_b, track)
        q74_a, pi_a = compute_charge_and_pi(final_a)
        q_res_a = round(q74_a / len(final_a), 4)
        eps280 = 5500 * final_a.count("W") + 1490 * final_a.count("Y")
        rim_wf = sum(1 for rid in parts["rim_all_ge0p10"] if final_a[rnum_to_idx_a[int(rid[1:])]] in ("W", "F"))
        q74_tag_sc = tag_sidechain_q74(final_b)
        q74_tag_pep, _ = compute_charge_and_pi(final_b)

        pro_ok = hyg["tag_pro_count"] <= (1 if "track1b" in track else 2)
        tag_common_ok = (
            hyg["tag_max_win5_gravy"] <= 0.60
            and not hyg["tag_contig_hyd_gt2"]
            and not hyg["tag_regex_bans"]
            and "M" not in final_b
            and "C" not in final_b
            and pro_ok
            and (-1.0 <= q74_tag_sc <= 1.0)
            and (final_b != cache["native_b"])
        )
        strict_hyg_ok = bool(hyg["tag_hygiene_pass"] and tag_common_ok)
        gravy_010_ok = bool((hyg["tag_gravy"] <= -0.10) and tag_common_ok)

        catcher_ok = bool(
            final_a.count("C") == 0
            and rim_wf == 0
            and eps280 >= 5500
            and (-0.11 <= q_res_a <= -0.06)
            and (4.0 <= pi_a <= 5.3)
        )
        rank_score = round(rec["joint_mean_log_prob"] + 0.01 * min(contacts["inter_contacts_4p5A"], 50), 4)

        all_rows.append({
            "design_id": design_id,
            "arm": f"p40b_{bb['generator']}",
            "mode": "codesign",
            "track": track,
            "generator": bb["generator"],
            "base": bb["base"],
            "bb_stem": bb_stem,
            "bb_idx": bb["bb_idx"],
            "apo1x_ptm": bb["apo1x_ptm"],
            "apo1x_ca_rmsd_A": bb["apo1x_ca_rmsd_A"],
            "s_idx": rec["s_idx"],
            "file": str(final_pdb),
            "catcher_seq": final_a,
            "tag_seq": final_b,
            "native_tag_seq": cache["native_b"],
            "tag_changed": final_b != cache["native_b"],
            "d_NZ_CG_A": geom["d_NZ_CG_A"],
            "joint_mean_log_prob": rec["joint_mean_log_prob"],
            "tag_mean_log_prob": rec["tag_mean_log_prob"],
            "overall_confidence": rec["overall_confidence"],
            "ligand_confidence": rec["ligand_confidence"],
            **contacts,
            "rank_score": rank_score,
            "cys_catcher": final_a.count("C"),
            "rim_wf_count": rim_wf,
            "eps280": eps280,
            "q74_per_res": q_res_a,
            "pI": round(pi_a, 2),
            "catcher_ok": catcher_ok,
            "tag_q74_sidechain": q74_tag_sc,
            "tag_q74_peptide": round(q74_tag_pep, 2),
            "raw_check_tag_hygiene": bool(hyg["tag_hygiene_pass"]),
            "strict_hyg_catcher_ok": bool(strict_hyg_ok and catcher_ok),
            "gravy010_hyg_catcher_ok": bool(gravy_010_ok and catcher_ok),
            **hyg,
        })

    # Write full 512 scored TSV
    all_tsv = out_root / "codesign_all_scored.tsv"
    if all_rows:
        keys = list(all_rows[0].keys())
        with open(all_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(all_rows)

    # 4. Balanced Top-40 Selection (up to 10/track, both generators, unique tag per backbone)
    n_total = len(all_rows)
    n_raw_hyg = sum(1 for r in all_rows if r["raw_check_tag_hygiene"])
    n_strict_ok = sum(1 for r in all_rows if r["strict_hyg_catcher_ok"])
    n_g010_ok = sum(1 for r in all_rows if r["gravy010_hyg_catcher_ok"])

    selected_top: List[Dict[str, Any]] = []
    seen_bb_tag: set[Tuple[str, str]] = set()
    target_total = min(40, len(backbones) * 10)
    per_track_cap = 10 if len(backbones) > 1 else 1

    for track in TRACKS:
        track_rows = [r for r in all_rows if r["track"] == track]
        if not track_rows:
            continue
        # Tier 1: strict check_tag_hygiene() (GRAVY <= -0.40) + Catcher gates
        t1 = sorted(
            [r for r in track_rows if r["strict_hyg_catcher_ok"]],
            key=lambda r: (-r["rank_score"], -r["hyd_inter_contacts_4p5A"]),
        )
        # Tier 2: GRAVY <= -0.10 + all regex/window/Q7.4/Catcher gates (if Tier 1 < 10)
        t2 = sorted(
            [r for r in track_rows if r["gravy010_hyg_catcher_ok"] and not r["strict_hyg_catcher_ok"]],
            key=lambda r: (-r["rank_score"], -r["hyd_inter_contacts_4p5A"]),
        )
        # Tier 3 fallback only if both Tier 1+2 have 0 for a generator
        t3 = sorted(
            [r for r in track_rows if r["catcher_ok"] and r["tag_changed"] and not r["gravy010_hyg_catcher_ok"]],
            key=lambda r: (
                len(r["tag_regex_bans"]),
                0 if -1.0 <= r["tag_q74_sidechain"] <= 1.0 else 1,
                max(0.0, r["tag_max_win5_gravy"] - 0.60),
                max(0.0, r["tag_gravy"] - (-0.10)),
                -r["rank_score"],
            ),
        )

        track_chosen: List[Dict[str, Any]] = []
        bb_counts: Dict[str, int] = defaultdict(int)

        def _try_add(cand: Dict[str, Any], tier_label: str, max_per_bb: int) -> bool:
            key = (cand["bb_stem"], cand["tag_seq"])
            if key in seen_bb_tag or bb_counts[cand["bb_stem"]] >= max_per_bb:
                return False
            seen_bb_tag.add(key)
            bb_counts[cand["bb_stem"]] += 1
            cand_copy = dict(cand)
            cand_copy["selection_tier"] = tier_label
            track_chosen.append(cand_copy)
            return True

        # Ensure >= 1 from each generator in this track
        for gen in ("rfd4", "boltzgen"):
            added = False
            for pool, lbl in ((t1, "strict_hyg"), (t2, "gravy010_hyg"), (t3, "fallback_hyg")):
                for c in pool:
                    if c["generator"] == gen and _try_add(c, lbl, max_per_bb=4):
                        added = True
                        break
                if added:
                    break

        for pool, lbl in ((t1, "strict_hyg"), (t2, "gravy010_hyg"), (t3, "fallback_hyg")):
            for c in pool:
                if len(track_chosen) >= per_track_cap:
                    break
                _try_add(c, lbl, max_per_bb=4)

        if len(track_chosen) < per_track_cap:
            for pool, lbl in ((t1, "strict_hyg"), (t2, "gravy010_hyg"), (t3, "fallback_hyg")):
                for c in pool:
                    if len(track_chosen) >= per_track_cap:
                        break
                    _try_add(c, lbl, max_per_bb=10)

        selected_top.extend(track_chosen)

    top_tsv = out_root / "pilot40B_top_for_af3.tsv"
    if selected_top:
        keys = list(selected_top[0].keys())
        with open(top_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(selected_top)

    stats = {
        "n_backbones": len(backbones),
        "n_total_pairs": n_total,
        "raw_check_tag_hygiene_pass": n_raw_hyg,
        "raw_check_tag_hygiene_rate": round(n_raw_hyg / max(1, n_total), 4),
        "strict_hyg_and_catcher_pass": n_strict_ok,
        "gravy010_hyg_and_catcher_pass": n_g010_ok,
        "gravy010_hyg_rate": round(n_g010_ok / max(1, n_total), 4),
        "selected_for_af3": len(selected_top),
        "target_total": target_total,
        "by_track": {
            tr: {
                "total": sum(1 for r in all_rows if r["track"] == tr),
                "raw_hyg": sum(1 for r in all_rows if r["track"] == tr and r["raw_check_tag_hygiene"]),
                "gravy010_ok": sum(1 for r in all_rows if r["track"] == tr and r["gravy010_hyg_catcher_ok"]),
                "selected": sum(1 for r in selected_top if r["track"] == tr),
            }
            for tr in TRACKS
        },
        "top_tsv": str(top_tsv),
        "all_tsv": str(all_tsv),
    }
    (out_root / "codesign_stats.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(json.dumps(stats, indent=2), flush=True)
    return stats


def run_af3_stage(
    top_tsv: Path,
    specs_dir: Path,
    out_root: Path,
    dry_test: bool = False,
    gpu_device: int = 0,
) -> None:
    """Run AF3 5-mode validation via run_af3_pilot40_validation.py in the af3 conda env."""
    af3_script = SCRIPT_DIR / "run_af3_pilot40_validation.py"
    af3_out = out_root / "af3_val"
    summary_tsv = out_root / ("summary_drytest_pilot40B_af3.tsv" if dry_test else "summary_pilot40B_af3.tsv")
    cmd = [
        AF3_PYTHON, str(af3_script),
        "--top-tsv", str(top_tsv),
        "--specs-dir", str(specs_dir),
        "--out-root", str(af3_out),
        "--summary-tsv", str(summary_tsv),
        "--gpu-device", str(gpu_device),
        "--seeds", "101",
        "--num-samples", "5",
    ]
    if dry_test:
        cmd.append("--dry-test")
    subprocess.run(cmd, check=True)
    if not dry_test:
        done_src = af3_out / ".done_pilot40_af3"
        done_dst = out_root / ".done_pilot40B_af3"
        if done_src.exists():
            shutil.copy2(done_src, done_dst)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--af3-pilot40-tsv", type=Path, default=_resolve_existing_path(DEFAULT_AF3_PILOT40_TSV, REPO_ROOT / "results" / "denovo_bakeoff_v21" / "summary_pilot40_af3.tsv"))
    ap.add_argument("--pilot1280-tsv", type=Path, default=_resolve_existing_path(DEFAULT_PILOT1280_TSV, REPO_ROOT / "results" / "denovo_bakeoff_v21" / "pilot1280_scored.tsv"))
    ap.add_argument("--specs-dir", type=Path, default=DEFAULT_SPECS_DIR)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--seqs-per-bb", type=int, default=32)
    ap.add_argument("--stage1-temp", type=float, default=0.15)
    ap.add_argument("--stage2-batch", type=int, default=16)
    ap.add_argument("--stage2-temp", type=float, default=0.35)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--stage", choices=["all", "codesign", "af3"], default="all")
    ap.add_argument("--dry-test", action="store_true", help="Run 1-backbone (32 seqs -> 1 design) + 5-mode AF3 dry test.")
    args = ap.parse_args()

    out_root = args.out_root / "dry_test" if args.dry_test else args.out_root
    out_root.mkdir(parents=True, exist_ok=True)

    backbones = select_16_backbones(args.af3_pilot40_tsv, args.pilot1280_tsv, args.specs_dir, per_track=4)
    if args.dry_test:
        backbones = backbones[:1]

    (out_root / "selected_backbones.json").write_text(json.dumps(backbones, indent=2) + "\n")
    bb_tsv = out_root / "selected_backbones.tsv"
    with open(bb_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(backbones[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(backbones)

    top_tsv = out_root / "pilot40B_top_for_af3.tsv"
    if args.stage in ("all", "codesign"):
        stats = run_codesign_stages(
            backbones,
            out_root,
            seqs_per_bb=args.seqs_per_bb,
            stage1_temp=args.stage1_temp,
            stage2_batch=args.stage2_batch,
            stage2_temp=args.stage2_temp,
        )
        top_tsv = Path(stats["top_tsv"])

    if args.stage in ("all", "af3"):
        run_af3_stage(
            top_tsv,
            args.specs_dir,
            out_root,
            dry_test=args.dry_test,
            gpu_device=args.gpu_device,
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
