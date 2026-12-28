#!/usr/bin/env python3
"""Wave-2 Architecture v3.0 End-to-End Pipeline (Smoke & Production).

Supports:
  --mode smoke : 6 representative specs x 2 generators (1 RFD4 + 1 BoltzGen each)
                 = 12 backbones -> split_intact_to_complex() -> multistate_mpnn_v30.py
                 (4 seqs/bb = 48 seqs) -> score_wave2_v30.py -> GO/NO-GO diagnostics.
  --mode prod  : 80 RFD4 + 80 BoltzGen backbones (160 total; 75% std / 20% inv / 5% MC_5H,
                 75% 96/102 aa + 25% 88 aa, >=40% U-hairpin) -> split_intact_to_complex()
                 -> multistate_mpnn_v30.py (8 seqs/bb = 1,280 designs) -> score_wave2_v30.py
                 -> Top 80 balanced designs -> 5-mode v2.2/v3.0 AF3 validation
                 (holo, apo1x, apo2x, loop_halo, loop_gfp = 400 AF3 jobs, 1 seed x 5 samples)
                 -> summary_wave2_af3.tsv + .done_wave2_v30_prod.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import os
import shutil
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_wave2_intact_specs import THREE_TO_ONE, WAVE2_PORTFOLIO_SPECS  # noqa: E402
from multistate_mpnn_v30 import run_multistate_design_for_backbone  # noqa: E402
from score_wave2_v30 import score_af3_wave2_v30, score_complex_v30  # noqa: E402

# Cluster binaries & shared caches on `work`
RFD4_GEN = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
BOLTZGEN_BIN = "<DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen"
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
HF_HOME_DEFAULT = "<DATA_ROOT>/hf_cache"
BG_HUB_CACHE = "<DATA_ROOT>/pd/weights/boltzgen"

DEFAULT_SPECS_DIR = Path("<DATA_ROOT>/peptide_tag/data/wave2_v30_specs")
DEFAULT_REF_PDB_DIR = Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs")
DEFAULT_SFGFP_PDB = Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb")
DEFAULT_HALOTAG_PDB = Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb")
DEFAULT_CAL_JSON = Path("<DATA_ROOT>/peptide_tag/results/controls_r2/round4c_calibrations.json")
DEFAULT_MSA_CACHE = Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache")
DEFAULT_JAX_CACHE = Path("<DATA_ROOT>/peptide_tag/af3_jax_cache")

SMOKE_SPECS: List[Tuple[str, int]] = [
    ("t1_intact_std", 96),
    ("t1_intact_std", 88),
    ("t1_uhairpin_std", 96),
    ("t1_intact_inv", 96),
    ("t2_helix_std", 96),
    ("t2_mc5h_ctrl", 96),
]


def _budget_counts_for_specs(budget_per_gen: int) -> Dict[Tuple[str, int], int]:
    """Compute exact portfolio backbone counts per (subtrack, length) for budget_per_gen."""
    counts: Dict[Tuple[str, int], int] = {}
    for cfg in WAVE2_PORTFOLIO_SPECS:
        sub = str(cfg["subtrack"])
        sub_total = max(1, int(round(budget_per_gen * float(cfg["weight"]))))
        for length, lw in zip(cfg["lengths"], cfg["len_weights"]):
            counts[(sub, int(length))] = max(1, int(round(sub_total * float(lw))))
    return counts


def select_specs_for_mode(
    manifest_path: Path,
    mode: str,
    budget_per_gen: int = 80,
) -> List[Dict[str, Any]]:
    """Return ordered list of spec dicts with target n_backbones per generator."""
    manifest = json.loads(manifest_path.read_text())
    by_key = {(s["subtrack"], int(s["length"])): s for s in manifest["specs"]}

    if mode == "smoke":
        out: List[Dict[str, Any]] = []
        for sub, length in SMOKE_SPECS:
            entry = dict(by_key[(sub, length)])
            entry["n_backbones"] = 1
            out.append(entry)
        return out

    counts = _budget_counts_for_specs(budget_per_gen)
    out = []
    for s in manifest["specs"]:
        key = (s["subtrack"], int(s["length"]))
        entry = dict(s)
        entry["n_backbones"] = int(counts.get(key, s["n_backbones"]))
        out.append(entry)
    return out


def _collect_nh3_chains(model: Model, skip_ids: Sequence[str]) -> List[Chain]:
    """Collect NH3 exit-tunnel chains regardless of whether generator renamed W/X/Y to B/C/D/E."""
    skip = set(skip_ids)
    preferred = [cid for cid in ("W", "X", "Y") if cid in model and cid not in skip]
    others = []
    for ch in model:
        if ch.id in skip or ch.id in preferred:
            continue
        rnames = {r.resname.strip().upper() for r in ch.get_residues()}
        if rnames and rnames <= {"NH3", "HOH"}:
            others.append(ch.id)
    found_ids = preferred + others
    out_chains: List[Chain] = []
    target_names = ("W", "X", "Y")
    for idx, cid in enumerate(found_ids[:3]):
        new_ch = Chain(target_names[idx])
        for r_idx, r in enumerate(model[cid].get_residues(), 1):
            rc = r.copy()
            rc.id = ("H_NH3", r_idx, " ")
            new_ch.add(rc)
        out_chains.append(new_ch)
    return out_chains


def prepare_holo_pdb(
    struct_path: Path,
    meta: Dict[str, Any],
    out_pdb: Path,
) -> Dict[str, Any]:
    """Convert RFD4/BoltzGen CIF/PDB to split 2-chain holo PDB (A=Catcher, B=Tag, W/X/Y=NH3) & verify triad."""
    parser = MMCIFParser(QUIET=True) if struct_path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    src = parser.get_structure("bb", str(struct_path))[0]
    mode = str(meta["mode"])
    c_len = int(meta["target_catcher_len"])
    t_len = int(meta["tag_len"])
    n_turn = int(meta.get("n_turn_cut", 0))

    new_s = Structure("holo")
    new_m = Model(0)
    new_s.add(new_m)

    if mode == "intact_split":
        a_res = [r for r in src["A"].get_residues() if r.id[0] == " "]
        expected_len = c_len + n_turn + t_len
        if len(a_res) != expected_len:
            raise ValueError(f"Expected {expected_len} intact residues, got {len(a_res)} in {struct_path}")
        ch_b = Chain("B")
        for idx, r in enumerate(a_res[:t_len], 1):
            rc = r.copy()
            rc.id = (" ", idx, " ")
            ch_b.add(rc)
        ch_a = Chain("A")
        for idx, r in enumerate(a_res[t_len + n_turn :], 1):
            rc = r.copy()
            rc.id = (" ", idx, " ")
            ch_a.add(rc)
        nh3_chains = _collect_nh3_chains(src, skip_ids=("A",))
    else:
        a_res = [r for r in src["A"].get_residues() if r.id[0] == " "]
        b_res = [r for r in src["B"].get_residues() if r.id[0] == " "]
        if len(a_res) != c_len:
            raise ValueError(f"Expected {c_len} Catcher residues, got {len(a_res)} in {struct_path}")
        if len(b_res) != t_len:
            raise ValueError(f"Expected {t_len} Tag residues, got {len(b_res)} in {struct_path}")
        ch_a = Chain("A")
        for idx, r in enumerate(a_res, 1):
            rc = r.copy()
            rc.id = (" ", idx, " ")
            ch_a.add(rc)
        ch_b = Chain("B")
        for idx, r in enumerate(b_res, 1):
            rc = r.copy()
            rc.id = (" ", idx, " ")
            ch_b.add(rc)
        nh3_chains = _collect_nh3_chains(src, skip_ids=("A", "B"))

    new_m.add(ch_a)
    new_m.add(ch_b)
    for nh3_ch in nh3_chains:
        new_m.add(nh3_ch)

    # Verify post-split / post-generation catalytic identities
    a_by_idx = {int(r.id[1]): THREE_TO_ONE.get(r.resname.strip(), "X") for r in ch_a.get_residues()}
    b_by_idx = {int(r.id[1]): THREE_TO_ONE.get(r.resname.strip(), "X") for r in ch_b.get_residues()}
    for rstr, exp_aa in meta.get("expected_catcher_aa", {}).items():
        rnum = int(rstr)
        got = a_by_idx.get(rnum, "?")
        if got != exp_aa:
            raise ValueError(f"Catcher catalytic residue A{rnum}={got} != expected {exp_aa} in {struct_path}")
    for rstr, exp_aa in meta.get("expected_tag_aa", {}).items():
        rnum = int(rstr)
        got = b_by_idx.get(rnum, "?")
        if got != exp_aa:
            raise ValueError(f"Tag catalytic residue B{rnum}={got} != expected {exp_aa} in {struct_path}")

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(new_s)
    io.save(str(out_pdb))
    return {
        "holo_pdb": str(out_pdb),
        "catcher_len": len(ch_a),
        "tag_len": len(ch_b),
        "nh3_count": len(nh3_chains),
        "split_triad_preserved": True,
    }


def run_rfd4_spec(
    yaml_path: Path,
    out_dir: Path,
    n_bb: int,
    gpu_device: int = 0,
) -> List[Path]:
    """Run RFD4-Proteina backbone generation for one spec (resumable if n_bb CIFs exist)."""
    existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
    if len(existing) >= n_bb:
        print(f"[RFD4] Reusing {len(existing)}/{n_bb} backbones in {out_dir}", flush=True)
        return existing[:n_bb]

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["HF_HOME"] = HF_HOME_DEFAULT
    env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)

    cmd = [
        RFD4_GEN,
        f"inputs={yaml_path}",
        "recycle_strategy=medium/midpeak",
        f"num_replicates={n_bb}",
        f"batch_size={min(4, n_bb)}",
        "prevalidate_inputs=true",
        f"out_dir={out_dir}",
        "~metrics",
    ]
    print(f"[RFD4] Generating {n_bb} backbones for {yaml_path.stem}...", flush=True)
    subprocess.run(cmd, env=env, check=True)
    cifs = sorted((out_dir / "inference_samples").rglob("*_generated.cif"))
    if len(cifs) < n_bb:
        raise RuntimeError(f"RFD4 produced {len(cifs)} < {n_bb} CIFs in {out_dir}")
    return cifs[:n_bb]


def run_boltzgen_spec(
    yaml_path: Path,
    out_dir: Path,
    n_bb: int,
    gpu_device: int = 0,
) -> List[Path]:
    """Run BoltzGen diffusion backbone generation (--steps design) for one spec (resumable)."""
    inter_dir = out_dir / "intermediate_designs"
    existing = sorted(inter_dir.glob("*.cif")) if inter_dir.exists() else []
    if len(existing) >= n_bb:
        print(f"[BoltzGen] Reusing {len(existing)}/{n_bb} backbones in {out_dir}", flush=True)
        return existing[:n_bb]

    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["HF_HUB_CACHE"] = BG_HUB_CACHE
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)

    cmd = [
        BOLTZGEN_BIN,
        "run",
        str(yaml_path),
        "--output",
        str(out_dir),
        "--protocol",
        "peptide-anything",
        "--steps",
        "design",
        "--num_designs",
        str(n_bb),
        "--use_kernels",
        "false",
        "--reuse",
    ]
    print(f"[BoltzGen] Generating {n_bb} backbones for {yaml_path.stem}...", flush=True)
    subprocess.run(cmd, env=env, check=True)
    cifs = sorted(inter_dir.glob("*.cif"))
    if len(cifs) < n_bb:
        raise RuntimeError(f"BoltzGen produced {len(cifs)} < {n_bb} CIFs in {inter_dir}")
    return cifs[:n_bb]


def _score_one_design_task(task: Dict[str, Any]) -> Dict[str, Any]:
    """Score a single MPNN design with score_complex_v30 + MPNN partition/hygiene audits."""
    pdb_p = Path(task["pdb_path"])
    sc = score_complex_v30(
        pdb_p,
        subtrack=task["subtrack"],
        ref_pdb_dir=Path(task["ref_pdb_dir"]),
        sfgfp_pdb=Path(task["sfgfp_pdb"]),
        halotag_pdb=Path(task["halotag_pdb"]),
    )
    tag_seq = str(task["tag_seq"])
    chem = str(task["chemistry"])
    return {
        "design_id": task["design_id"],
        "generator": task["generator"],
        "backbone_id": task["backbone_id"],
        "subtrack": task["subtrack"],
        "chemistry": chem,
        "mode": task["mode"],
        "target_len": task["target_len"],
        "meta_json": task["meta_json"],
        "split_triad_preserved": task["split_triad_preserved"],
        "nh3_count": task["nh3_count"],
        "is_backbone_only_input": task["is_backbone_only_input"],
        "zone1_count": task["zone1_count"],
        "zone2_count": task["zone2_count"],
        "zone3_count": task["zone3_count"],
        "zone1_frac": task["zone1_frac"],
        "rim_vilmfw_count": task["rim_vilmfw_count"],
        "tag_has_lys": int("K" in tag_seq),
        "cys_tag": tag_seq.count("C"),
        "catcher_seq": task["catcher_seq"],
        "tag_seq": tag_seq,
        "beta_edge_gatekeepers_mpnn": task["beta_edge_gatekeepers_count"],
        "tag_gravy": task["tag_gravy"],
        "tag_charged": task["tag_charged"],
        "tag_max_contig_hyd": task["tag_max_contig_hyd"],
        "tag_max_5aa_gravy": task.get("tag_max_5aa_gravy", 0.0),
        **sc,
    }


def _compute_design_rank_score(row: Dict[str, Any]) -> float:
    """Balanced Goldilocks ranking score favoring PASS_ALL, triad burial switch, solubility, and FTO."""
    s = 0.0
    if row["PASS_ALL"]:
        s += 1000.0
    s += 100.0 * sum(
        int(bool(row[k])) for k in ("triad_found", "iface_pass", "sol_fold_pass", "geom_pass", "fto_pass", "sol_soft_pref")
    )
    # Bounded Goldilocks interface quality
    bsa = float(row["bsa_total_A2"])
    if 1400.0 <= bsa <= 2350.0:
        s += 40.0 - 0.02 * abs(bsa - 1800.0)
    else:
        s -= 0.05 * min(abs(bsa - 1400.0), abs(bsa - 2350.0))
    # Triad Apo->Holo burial delta & hydrophobic lid
    s += 50.0 * max(0.0, float(row["rasa_apo_triad"]) - float(row["rasa_holo_triad"]))
    s -= 30.0 * max(0.0, float(row["rasa_holo_triad"]) - 0.05)
    s += 8.0 * min(3, int(row["tag_lid_count"]))
    # Apo solubility & core
    s += max(0.0, 20.0 - 0.04 * float(row["max_apo_hyd_patch_A2"]))
    s += 2.0 * min(16, int(row["core_np_percolating"]))
    # Exit & FTO safety margins
    s += 10.0 * min(2.5, float(row["exit_r_min_A"]))
    s -= 40.0 * float(row["catcher_max_sym_tm"])
    return s


def select_top_n_balanced(
    rows: List[Dict[str, Any]],
    total_n: int = 80,
    max_per_bb: int = 2,
) -> List[Dict[str, Any]]:
    """Select Top N balanced designs across RFD4 & BoltzGen and all portfolio subtracks."""
    eligible = [r for r in rows if r["triad_found"] and int(r["cys_catcher"]) == 0 and int(r["cys_tag"]) == 0]
    if len(eligible) < total_n:
        eligible = list(rows)

    for r in eligible:
        r["_rank_score"] = _compute_design_rank_score(r)
    eligible.sort(key=lambda r: r["_rank_score"], reverse=True)

    # Target quotas per (generator, subtrack) matching portfolio proportions (40 RFD4 + 40 BoltzGen)
    half = total_n // 2
    sub_quotas = {}
    for cfg in WAVE2_PORTFOLIO_SPECS:
        sub_quotas[str(cfg["subtrack"])] = max(1, int(round(half * float(cfg["weight"]))))
    # Adjust t1_intact_std to match exact half
    diff = half - sum(sub_quotas.values())
    sub_quotas["t1_intact_std"] += diff

    selected: List[Dict[str, Any]] = []
    used_ids: set[str] = set()
    bb_counts: Dict[str, int] = defaultdict(int)

    def _pick_from_pool(pool: List[Dict[str, Any]], limit: int, enforce_bb_cap: bool) -> int:
        added = 0
        for r in pool:
            if added >= limit or len(selected) >= total_n:
                break
            if r["design_id"] in used_ids:
                continue
            if enforce_bb_cap and bb_counts[r["backbone_id"]] >= max_per_bb:
                continue
            selected.append(r)
            used_ids.add(r["design_id"])
            bb_counts[r["backbone_id"]] += 1
            added += 1
        return added

    # Pass 1: Fill (generator, subtrack) quotas with <= max_per_bb per backbone
    for gen in ("rfd4", "boltzgen"):
        for sub, q in sub_quotas.items():
            pool = [r for r in eligible if r["generator"] == gen and r["subtrack"] == sub]
            got = _pick_from_pool(pool, q, enforce_bb_cap=True)
            if got < q:
                _pick_from_pool(pool, q - got, enforce_bb_cap=False)

    # Pass 2: Top up each generator to `half` preserving diversity
    for gen in ("rfd4", "boltzgen"):
        cur_g = sum(1 for r in selected if r["generator"] == gen)
        if cur_g < half:
            pool = [r for r in eligible if r["generator"] == gen]
            got = _pick_from_pool(pool, half - cur_g, enforce_bb_cap=True)
            if cur_g + got < half:
                _pick_from_pool(pool, half - cur_g - got, enforce_bb_cap=False)

    # Pass 3: Global top up to total_n if needed
    if len(selected) < total_n:
        _pick_from_pool(eligible, total_n - len(selected), enforce_bb_cap=False)

    for idx, r in enumerate(selected, 1):
        r["rank"] = idx
    return selected


def select_top1_per_backbone(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Select the single best design per backbone_id for 12-BB AF3 smoke validation."""
    by_bb: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for r in rows:
        by_bb[r["backbone_id"]].append(r)
    selected: List[Dict[str, Any]] = []
    for bid in sorted(by_bb.keys()):
        pool = by_bb[bid]
        for r in pool:
            r["_rank_score"] = _compute_design_rank_score(r)
        eligible = [r for r in pool if r["triad_found"] and int(r["cys_catcher"]) == 0 and int(r["cys_tag"]) == 0]
        best = max(eligible or pool, key=lambda r: r["_rank_score"])
        selected.append(best)
    selected.sort(key=lambda r: r["_rank_score"], reverse=True)
    for idx, r in enumerate(selected, 1):
        r["rank"] = idx
    return selected


def run_wave2_af3_validation(
    selected_rows: List[Dict[str, Any]],
    af3_root: Path,
    msa_root: Path,
    jax_cache_dir: Path,
    cal_json: Path,
    gpu_device: int = 0,
    seeds: Optional[List[int]] = None,
    num_samples: int = 5,
) -> List[Dict[str, Any]]:
    """Run full 5-mode v2.2/v3.0 AF3 validation (holo, apo1x, apo2x, loop_halo, loop_gfp) on Top 80."""
    from run_af3_controls_r2 import (  # noqa: E402
        HALOTAG7SS_PREFIX,
        HALOTAG7SS_SUFFIX,
        SFGFP_LOOPA_PREFIX,
        SFGFP_LOOPA_SUFFIX,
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

    if seeds is None:
        seeds = [101]

    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(selected_rows, 1):
        did = str(row["design_id"])
        pdb_path = Path(row["file"])
        meta = json.loads(Path(row["meta_json"]).read_text())
        parsed = parse_design_pdb(pdb_path)
        c_ch = parsed["catcher_chain"]
        t_ch = parsed["tag_chain"]
        c_map = parsed["catcher_res_to_1based"]
        t_map = parsed["tag_res_to_1based"]
        chains_res = parsed["chains_res"]

        triad_c = [int(x) for x in meta["triad_catcher_res"]]
        cat_tag_r = int(meta["cat_tag_res"])
        chem = str(meta["chemistry"])

        if chem == "MC_4H_std":
            lys_raw = (c_ch, triad_c[0])
            glu_raw = (c_ch, triad_c[1])
            asx_raw = (t_ch, cat_tag_r)
            lys_pos = ("catcher", c_map[lys_raw[1]])
            glu_pos = ("catcher", c_map[glu_raw[1]])
            asx_pos = ("tag", t_map[asx_raw[1]])
        else:
            asx_raw = (c_ch, triad_c[0])
            glu_raw = (c_ch, triad_c[1])
            lys_raw = (t_ch, cat_tag_r)
            asx_pos = ("catcher", c_map[asx_raw[1]])
            glu_pos = ("catcher", c_map[glu_raw[1]])
            lys_pos = ("tag", t_map[lys_raw[1]])

        k_res = chains_res[lys_raw[0]][lys_raw[1]]
        a_res = chains_res[asx_raw[0]][asx_raw[1]]
        e_res = chains_res[glu_raw[0]][glu_raw[1]]
        assert k_res["resname"] == "LYS", f"{did}: {lys_raw} is {k_res['resname']}"
        assert a_res["resname"] in ("ASP", "ASN"), f"{did}: {asx_raw} is {a_res['resname']}"
        assert e_res["resname"] == "GLU", f"{did}: {glu_raw} is {e_res['resname']}"

        c_seq = parsed["catcher_seq"]
        t_seq = parsed["tag_seq"]
        base_meta = {
            "design_idx": idx,
            "design_id": did,
            "generator": row["generator"],
            "subtrack": row["subtrack"],
            "chemistry": chem,
            "mode": row["mode"],
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": bool(row["PASS_ALL"]),
        }

        jobs.append({
            **base_meta,
            "job_id": f"{did}__holo",
            "eval_mode": "holo",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", t_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": _map_triad_for_mode(lys_pos, "A", "B", 0),
            "asx": _map_triad_for_mode(asx_pos, "A", "B", 0),
            "glu": _map_triad_for_mode(glu_pos, "A", "B", 0),
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        })
        jobs.append({
            **base_meta,
            "job_id": f"{did}__apo1x",
            "eval_mode": "apo1x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq)],
            "chain_msa_modes": ["single_seq"],
            "lys": None,
            "asx": None,
            "glu": None,
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        })
        jobs.append({
            **base_meta,
            "job_id": f"{did}__apo2x",
            "eval_mode": "apo2x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", c_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": None,
            "asx": None,
            "glu": None,
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        })
        for host, pref, suff in (
            ("halo", HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX),
            ("gfp", SFGFP_LOOPA_PREFIX, SFGFP_LOOPA_SUFFIX),
        ):
            host_seq = pref + t_seq + suff
            tag_start = len(pref)
            tag_end = tag_start + len(t_seq)
            jobs.append({
                **base_meta,
                "job_id": f"{did}__loop_{host}",
                "eval_mode": f"loop_{host}",
                "msa_mode": "chimeric_msa",
                "chains": [("A", host_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": pref + suff,
                "prefix_len": tag_start,
                "tag_len": len(t_seq),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_start),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_start),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_start),
                "host": host,
                "host_chain": "A",
                "catcher_chain": "B",
                "insert_range": (tag_start + 1, tag_end),
            })

    af3_root.mkdir(parents=True, exist_ok=True)
    assembled_dir = af3_root / "assembled_jsons"
    pending_dir = af3_root / "pending_jsons"
    pred_dir = af3_root / "preds"

    wt_msas = prepare_wt_host_msas(jobs, msa_root, jackhmmer_cpus=8)
    assemble_pilot40_jsons(jobs, wt_msas, assembled_dir, seeds=seeds)
    run_pending_inference(
        jobs,
        assembled_dir,
        pending_dir,
        pred_dir,
        jax_cache_dir,
        seeds=seeds,
        num_samples=num_samples,
        gpu_device=gpu_device,
        skip_existing=True,
    )

    host_ref_cache: Dict[str, Tuple[str, np.ndarray]] = {}
    af3_rows: List[Dict[str, Any]] = []
    for job in jobs:
        jid = job["job_id"]
        job_out = pred_dir / jid
        if not job_out.exists():
            continue
        for sample_label, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue

            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            token_chains = list(cf["token_chain_ids"])
            atom_plddts = np.asarray(cf["atom_plddts"], dtype=float)

            ptm = float(sc.get("ptm", float("nan")))
            iptm_raw = sc.get("iptm", None)
            iptm = float(iptm_raw) if iptm_raw is not None else 0.0
            ranking_score = float(sc.get("ranking_score", float("nan")))
            frac_dis = float(sc.get("fraction_disordered", float("nan")))
            has_clash = bool(sc.get("has_clash", False))
            mean_plddt = float(np.mean(atom_plddts)) if len(atom_plddts) > 0 else float("nan")

            chains_uniq = sorted(set(token_chains))
            if len(chains_uniq) >= 2:
                ch_arr = np.array(token_chains)
                inter_mask = ch_arr[:, None] != ch_arr[None, :]
                min_pae_inter = float(np.min(pae[inter_mask]))
                ipsae = compute_dunbrack_ipsae(pae, token_chains, cutoff=10.0)
            else:
                min_pae_inter = float("nan")
                ipsae = 0.0

            chains_struct = parse_mmcif_chains(cif_f)
            res_plddt_map = parse_cif_atom_plddt_by_residue(cif_f, cf)
            rg_map, ch_plddt_map = compute_core_rg_and_plddt(
                chains_struct, res_plddt_map, plddt_thresh=70.0
            )
            catcher_ch = job["catcher_chain"]
            catcher_plddt = ch_plddt_map.get(catcher_ch, float("nan"))
            rg_core_a = rg_map.get("A", float("nan"))
            rg_core_b = rg_map.get("B", float("nan"))
            af3_catcher_ca = _extract_chain_ca(chains_struct, catcher_ch)
            catcher_ca_rmsd = kabsch_ca_rmsd(af3_catcher_ca, job["design_ca"])

            bsa_total, hyd_bsa = (
                compute_two_chain_bsa(chains_struct)
                if len(chains_uniq) >= 2
                else (float("nan"), float("nan"))
            )
            triad = (
                compute_strict_triad_metrics(chains_struct, job["lys"], job["asx"], job["glu"])
                if job["lys"] is not None
                else {
                    "triad_valid": False,
                    "d_lys_asx_A": float("nan"),
                    "d_glu_lys_A": float("nan"),
                    "d_glu_asx_A": float("nan"),
                    "glu_reach_min_A": float("nan"),
                    "glu_reach_max_A": float("nan"),
                    "burgi_dunitz_deg": float("nan"),
                    "n_cat_lt5A": 0,
                }
            )

            host_rmsd = float("nan")
            heavy_clashes = -1
            ipsae_tag = ipsae if job["eval_mode"] == "holo" else float("nan")
            ipsae_tag_floor = float("nan")
            ipsae_nontag_cargo = float("nan")
            nontag_bsa_1sided = float("nan")
            af3_loop_pass: Any = ""

            if job["host"] is not None and job["insert_range"] is not None:
                host_rmsd, heavy_clashes = compute_flank_aligned_host_metrics(
                    chains_struct,
                    job["host"],
                    job["host_chain"],
                    catcher_ch,
                    job["insert_range"],
                    host_ref_cache,
                )
                loop_m = score_af3_wave2_v30(
                    conf_f,
                    cif_f,
                    host=job["host"],
                    host_chain=job["host_chain"],
                    catcher_chain=catcher_ch,
                    tag_range_1based=job["insert_range"],
                    cal_json=cal_json,
                )
                ipsae_tag = float(loop_m["ipsae_tag"])
                ipsae_tag_floor = float(loop_m["ipsae_tag_floor"])
                ipsae_nontag_cargo = float(loop_m["ipsae_nontag_cargo"])
                nontag_bsa_1sided = float(loop_m["nontag_bsa_1sided_A2"])
                af3_loop_pass = int(bool(loop_m["af3_loop_pass"]))

            af3_rows.append({
                "design_idx": job["design_idx"],
                "design_id": job["design_id"],
                "generator": job["generator"],
                "subtrack": job["subtrack"],
                "chemistry": job["chemistry"],
                "mode": job["mode"],
                "pass_all_pre_af3": int(job["pass_all_pre_af3"]),
                "eval_mode": job["eval_mode"],
                "msa_mode": job["msa_mode"],
                "job_id": jid,
                "sample": sample_label,
                "catcher_len": job["catcher_len"],
                "tag_len": job["tag_len"],
                "ptm": ptm,
                "iptm": iptm,
                "ipsae": ipsae,
                "ipsae_tag": ipsae_tag,
                "ipsae_tag_floor": ipsae_tag_floor,
                "ipsae_nontag_cargo": ipsae_nontag_cargo,
                "nontag_bsa_1sided_A2": nontag_bsa_1sided,
                "af3_loop_pass": af3_loop_pass,
                "ranking_score": ranking_score,
                "fraction_disordered": frac_dis,
                "has_clash": int(has_clash),
                "mean_plddt": mean_plddt,
                "catcher_plddt": catcher_plddt,
                "catcher_ca_rmsd_A": catcher_ca_rmsd,
                "min_pae_inter": min_pae_inter,
                "triad_valid": int(triad["triad_valid"]),
                "d_lys_asx_A": triad["d_lys_asx_A"],
                "d_glu_lys_A": triad["d_glu_lys_A"],
                "d_glu_asx_A": triad["d_glu_asx_A"],
                "glu_reach_min_A": triad["glu_reach_min_A"],
                "glu_reach_max_A": triad["glu_reach_max_A"],
                "burgi_dunitz_deg": triad["burgi_dunitz_deg"],
                "n_cat_lt5A": triad["n_cat_lt5A"],
                "host_core_rmsd_A": host_rmsd,
                "heavy_clashes_lt2p2A": heavy_clashes,
                "bsa_total_A2": bsa_total,
                "interchain_hyd_bsa_A2": hyd_bsa,
                "rg_core_A": rg_core_a,
                "rg_core_B": rg_core_b,
                "rg_ratio_core": float("nan"),
                "cif_path": str(cif_f),
            })

    apo1x_rg: Dict[str, Tuple[float, float]] = {}
    for r in af3_rows:
        if r["eval_mode"] == "apo1x":
            did = r["design_id"]
            if did not in apo1x_rg or r["ranking_score"] > apo1x_rg[did][1]:
                apo1x_rg[did] = (r["rg_core_A"], r["ranking_score"])
    for r in af3_rows:
        if r["eval_mode"] == "apo2x":
            denom_pair = apo1x_rg.get(r["design_id"])
            denom = denom_pair[0] if denom_pair is not None else float("nan")
            num = max(r["rg_core_A"], r["rg_core_B"])
            if math.isfinite(denom) and denom > 0 and math.isfinite(num):
                r["rg_ratio_core"] = num / denom

    return af3_rows


def _write_tsv(path: Path, rows: List[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    cols = list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            out_r = {}
            for k in cols:
                v = r[k]
                if isinstance(v, float):
                    out_r[k] = "nan" if math.isnan(v) else f"{v:.4f}"
                else:
                    out_r[k] = v
            w.writerow(out_r)


def run_pipeline(args: argparse.Namespace) -> int:
    t0 = time.time()
    out_root = args.out_root
    out_root.mkdir(parents=True, exist_ok=True)

    manifest_path = args.specs_dir / "wave2_specs_manifest.json"
    specs = select_specs_for_mode(manifest_path, args.mode, budget_per_gen=args.budget_per_gen)
    target_seqs_per_bb = args.seqs_per_bb
    s1_sample = 16

    total_bb_expected = sum(int(s["n_backbones"]) for s in specs) * 2
    print(
        f"[Wave2 v3.0 | mode={args.mode}] {len(specs)} specs x 2 gens = {total_bb_expected} backbones, "
        f"target {target_seqs_per_bb} seqs/bb -> {out_root}",
        flush=True,
    )

    # Stage 1 & 2: Symmetric Backbone Generation + Split + Multi-State MPNN
    score_tasks: List[Dict[str, Any]] = []
    bb_audit_rows: List[Dict[str, Any]] = []

    for spec in specs:
        sub = str(spec["subtrack"])
        length = int(spec["length"])
        n_bb = int(spec["n_backbones"])
        spec_key = f"{sub}_L{length}"

        gen_pairs = [
            ("rfd4", Path(spec["rfd4_yaml"]), Path(spec["rfd4_meta"])),
            ("boltzgen", Path(spec["boltzgen_yaml"]), Path(spec["boltzgen_meta"])),
        ]

        for gen, yaml_p, meta_p in gen_pairs:
            meta = json.loads(meta_p.read_text())
            gen_dir = out_root / "backbones" / gen / spec_key
            if not args.score_only:
                if gen == "rfd4":
                    cifs = run_rfd4_spec(yaml_p, gen_dir, n_bb, gpu_device=args.gpu_device)
                else:
                    cifs = run_boltzgen_spec(yaml_p, gen_dir, n_bb, gpu_device=args.gpu_device)
            else:
                if gen == "rfd4":
                    cifs = sorted((gen_dir / "inference_samples").rglob("*_generated.cif"))[:n_bb]
                else:
                    cifs = sorted((gen_dir / "intermediate_designs").glob("*.cif"))[:n_bb]

            for bb_idx, cif_p in enumerate(cifs, 1):
                bb_id = f"{gen}__{spec_key}__bb{bb_idx:02d}"
                holo_pdb = out_root / "holo_pdbs" / gen / spec_key / f"{bb_id}.pdb"
                mpnn_dir = out_root / "mpnn" / gen / spec_key / f"bb{bb_idx:02d}"
                mpnn_json = mpnn_dir / "multistate_designs.json"
                part_json = mpnn_dir / "partition_audit.json"

                if not args.score_only or not holo_pdb.exists():
                    prep_info = prepare_holo_pdb(cif_p, meta, holo_pdb)
                else:
                    prep_info = {
                        "holo_pdb": str(holo_pdb),
                        "catcher_len": int(meta["target_catcher_len"]),
                        "tag_len": int(meta["tag_len"]),
                        "nh3_count": 3,
                        "split_triad_preserved": True,
                    }

                if mpnn_json.exists() and part_json.exists() and not args.force_mpnn:
                    recs = json.loads(mpnn_json.read_text())
                    p_aud = json.loads(part_json.read_text())
                else:
                    from multistate_mpnn_v30 import partition_residues_wave2  # noqa: E402

                    if args.force_mpnn and mpnn_dir.exists():
                        shutil.rmtree(mpnn_dir)

                    parts = partition_residues_wave2(holo_pdb, meta)
                    n_a = max(1, len(parts["resnums_a"]))
                    p_aud = {
                        "is_backbone_only_input": bool(parts["is_backbone_only"]),
                        "zone1_count": len(parts["zone1_core_cleft"]),
                        "zone2_count": len(parts["zone2_rim"]),
                        "zone3_count": len(parts["zone3_outer"]),
                        "zone1_frac": round(len(parts["zone1_core_cleft"]) / float(n_a), 3),
                        "zone2_rids": parts["zone2_rim"],
                    }
                    part_json.parent.mkdir(parents=True, exist_ok=True)
                    part_json.write_text(json.dumps(p_aud, indent=2) + "\n")

                    seed_val = 101 + bb_idx * 17 + (0 if gen == "rfd4" else 1000)
                    recs = run_multistate_design_for_backbone(
                        holo_pdb,
                        meta,
                        mpnn_dir,
                        num_s1_seqs=s1_sample,
                        num_s2_seqs=2,
                        seed=seed_val,
                    )
                    if len(recs) < target_seqs_per_bb:
                        recs = run_multistate_design_for_backbone(
                            holo_pdb,
                            meta,
                            mpnn_dir,
                            num_s1_seqs=max(24, s1_sample * 2),
                            num_s2_seqs=2,
                            seed=seed_val + 500,
                        )
                    recs = recs[:target_seqs_per_bb]
                    mpnn_json.write_text(json.dumps(recs, indent=2) + "\n")

                # Verify Zone-2 VILMFW = 0 across all MPNN records for this backbone
                z2_idxs = [int(rid[1:]) - 1 for rid in p_aud.get("zone2_rids", [])]
                rim_vilmfw = sum(
                    1
                    for rec in recs
                    for zi in z2_idxs
                    if 0 <= zi < len(rec["catcher_seq"]) and rec["catcher_seq"][zi] in "VILMFW"
                )
                bb_audit_rows.append({
                    "backbone_id": bb_id,
                    "generator": gen,
                    "subtrack": sub,
                    "length": length,
                    "mode": meta["mode"],
                    "n_designs": len(recs),
                    **prep_info,
                    **{k: v for k, v in p_aud.items() if k != "zone2_rids"},
                    "rim_vilmfw_count": rim_vilmfw,
                })

                for seq_i, rec in enumerate(recs[:target_seqs_per_bb], 1):
                    score_tasks.append({
                        "design_id": f"{bb_id}__s{seq_i:02d}",
                        "generator": gen,
                        "backbone_id": bb_id,
                        "subtrack": sub,
                        "chemistry": meta["chemistry"],
                        "mode": meta["mode"],
                        "target_len": length,
                        "meta_json": str(meta_p),
                        "pdb_path": rec["pdb_path"],
                        "catcher_seq": rec["catcher_seq"],
                        "tag_seq": rec["tag_seq"],
                        "beta_edge_gatekeepers_count": rec["beta_edge_gatekeepers_count"],
                        "tag_gravy": rec["tag_gravy"],
                        "tag_charged": rec["tag_charged"],
                        "tag_max_contig_hyd": rec["tag_max_contig_hyd"],
                        "tag_max_5aa_gravy": rec.get("tag_max_5aa_gravy", 0.0),
                        "split_triad_preserved": prep_info["split_triad_preserved"],
                        "nh3_count": prep_info["nh3_count"],
                        "is_backbone_only_input": p_aud["is_backbone_only_input"],
                        "zone1_count": p_aud["zone1_count"],
                        "zone2_count": p_aud["zone2_count"],
                        "zone3_count": p_aud["zone3_count"],
                        "zone1_frac": p_aud["zone1_frac"],
                        "rim_vilmfw_count": rim_vilmfw,
                        "ref_pdb_dir": str(args.ref_pdb_dir),
                        "sfgfp_pdb": str(args.sfgfp_pdb),
                        "halotag_pdb": str(args.halotag_pdb),
                    })

    # Stage 3: Score all MPNN designs with score_complex_v30()
    print(f"[Score] Scoring {len(score_tasks)} designs with score_wave2_v30...", flush=True)
    workers = min(args.workers, max(1, len(score_tasks)))
    if workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            scored_rows = list(ex.map(_score_one_design_task, score_tasks))
    else:
        scored_rows = [_score_one_design_task(t) for t in score_tasks]

    if args.mode == "smoke":
        smoke_tsv = out_root / f"{args.smoke_prefix}.tsv"
        smoke_json = out_root / f"{args.smoke_prefix}.json"
        _write_tsv(smoke_tsv, scored_rows)

        # Compute per-backbone summary & GO/NO-GO checks
        by_bb: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
        for r in scored_rows:
            by_bb[r["backbone_id"]].append(r)

        bb_summary: List[Dict[str, Any]] = []
        for ba in bb_audit_rows:
            bid = ba["backbone_id"]
            brows = by_bb.get(bid, [])
            triad_ok = any(r["triad_found"] for r in brows) and bool(ba["split_triad_preserved"])
            best_row = max(brows, key=_compute_design_rank_score) if brows else {}
            bb_summary.append({
                "backbone_id": bid,
                "generator": ba["generator"],
                "subtrack": ba["subtrack"],
                "length": ba["length"],
                "mode": ba["mode"],
                "n_designs": len(brows),
                "split_triad_preserved": ba["split_triad_preserved"],
                "triad_found_any": triad_ok,
                "zone1_frac": ba["zone1_frac"],
                "rim_vilmfw_count": ba["rim_vilmfw_count"],
                "median_bsa_A2": round(statistics.median([float(r["bsa_total_A2"]) for r in brows]), 2) if brows else 0.0,
                "max_bsa_A2": round(max(float(r["bsa_total_A2"]) for r in brows), 2) if brows else 0.0,
                "median_bb_hbs": round(statistics.median([int(r["bb_hbs"]) for r in brows]), 1) if brows else 0.0,
                "max_bb_hbs": max(int(r["bb_hbs"]) for r in brows) if brows else 0,
                "median_tot_hbs": round(statistics.median([int(r["total_interchain_hbs"]) for r in brows]), 1) if brows else 0.0,
                "best_hyd_bsa_A2": best_row.get("hyd_bsa_A2", 0.0),
                "best_d_hyd_catcher_A2": best_row.get("d_hyd_sasa_catcher_A2", 0.0),
                "best_max_apo_patch_A2": best_row.get("max_apo_hyd_patch_A2", 0.0),
                "best_core_np": best_row.get("core_np_total", 0),
                "best_helix_frac": best_row.get("helix_frac", 0.0),
                "best_cones": best_row.get("tag_exit_cone_atoms", -1),
                "best_exit_r_min_A": best_row.get("exit_r_min_A", 0.0),
                "best_sym_tm": best_row.get("catcher_max_sym_tm", 1.0),
                "pass_all_count": sum(1 for r in brows if r["PASS_ALL"]),
                "iface_pass_count": sum(1 for r in brows if r["iface_pass"]),
                "sol_fold_pass_count": sum(1 for r in brows if r["sol_fold_pass"]),
                "geom_pass_count": sum(1 for r in brows if r["geom_pass"]),
                "fto_pass_count": sum(1 for r in brows if r["fto_pass"]),
            })

        triad_bb_ok = sum(1 for b in bb_summary if b["triad_found_any"])
        med_bsa_all = statistics.median([float(r["bsa_total_A2"]) for r in scored_rows]) if scored_rows else 0.0
        t1_rows = [r for r in scored_rows if r["subtrack"].startswith("t1_")]
        med_t1_bb_hbs = statistics.median([int(r["bb_hbs"]) for r in t1_rows]) if t1_rows else 0.0
        go_prod = (triad_bb_ok >= 8) and (med_bsa_all >= 1250.0) and (med_t1_bb_hbs >= 5.0)

        payload = {
            "mode": "smoke",
            "wall_sec": round(time.time() - t0, 1),
            "n_backbones": len(bb_summary),
            "n_designs": len(scored_rows),
            "gate_summary": {
                "triad_bb_ok": triad_bb_ok,
                "median_bsa_A2": round(med_bsa_all, 2),
                "median_t1_bb_hbs": round(med_t1_bb_hbs, 2),
                "go_prod": go_prod,
                "all_0_cys": all(int(r["cys_catcher"]) == 0 and int(r["cys_tag"]) == 0 for r in scored_rows),
                "all_std_0_lys_tag": all(int(r["tag_has_lys"]) == 0 for r in scored_rows if r["chemistry"] == "MC_4H_std"),
                "all_rim_0_vilmfw": all(int(b["rim_vilmfw_count"]) == 0 for b in bb_summary),
            },
            "backbone_summary": bb_summary,
            "designs": scored_rows,
        }
        smoke_json.write_text(json.dumps(payload, indent=2) + "\n")
        (out_root / ".done_wave2_smoke").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} n_bb={len(bb_summary)} n_des={len(scored_rows)} go_prod={go_prod}\n"
        )
        print(f"[Smoke] COMPLETE in {payload['wall_sec']}s -> {smoke_tsv}", flush=True)
        print(json.dumps(payload["gate_summary"], indent=2), flush=True)
        if args.run_smoke_af3:
            top12 = select_top1_per_backbone(scored_rows)
            top12_tsv = out_root / "wave2_smoke_top12_for_af3.tsv"
            _write_tsv(top12_tsv, top12)
            print(f"[Smoke AF3] Selected {len(top12)} designs (1/bb) -> {top12_tsv}", flush=True)
            af3_rows = run_wave2_af3_validation(
                top12,
                af3_root=out_root / "af3_smoke12",
                msa_root=args.msa_root,
                jax_cache_dir=args.jax_cache_dir,
                cal_json=args.cal_json,
                gpu_device=args.gpu_device,
                seeds=[101],
                num_samples=5,
            )
            smoke_af3_tsv = out_root / "summary_smoke12_af3.tsv"
            _write_tsv(smoke_af3_tsv, af3_rows)
            expected_rows = len(top12) * 5 * 5
            if len(af3_rows) < expected_rows:
                raise RuntimeError(f"Incomplete Smoke-12 AF3 rows: {len(af3_rows)} < {expected_rows}")
            done_smoke_af3 = out_root / ".done_wave2_smoke_af3"
            done_smoke_af3.write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
                f"n_top12={len(top12)} af3_rows={len(af3_rows)}\n"
            )
            print(f"[Smoke AF3] COMPLETE -> {smoke_af3_tsv} + {done_smoke_af3}", flush=True)
        return 0

    # Production Mode: write full 1,280 scored TSV, select Top 80 balanced, run 5-mode AF3
    prod_tsv = out_root / "wave2_prod_scored.tsv"
    prod_json = out_root / "wave2_prod_scored.json"
    _write_tsv(prod_tsv, scored_rows)
    prod_json.write_text(json.dumps({
        "n_backbones": len(bb_audit_rows),
        "n_designs": len(scored_rows),
        "pass_all_count": sum(1 for r in scored_rows if r["PASS_ALL"]),
        "backbone_audit": bb_audit_rows,
        "designs": scored_rows,
    }, indent=2) + "\n")

    top80 = select_top_n_balanced(scored_rows, total_n=args.top_af3, max_per_bb=2)
    top80_tsv = out_root / "wave2_prod_top80_for_af3.tsv"
    _write_tsv(top80_tsv, top80)
    print(
        f"[Prod] Selected Top {len(top80)} balanced designs for 5-mode AF3 "
        f"(PASS_ALL={sum(1 for r in top80 if r['PASS_ALL'])}, "
        f"RFD4={sum(1 for r in top80 if r['generator'] == 'rfd4')}, "
        f"BG={sum(1 for r in top80 if r['generator'] == 'boltzgen')}) -> {top80_tsv}",
        flush=True,
    )

    af3_rows = run_wave2_af3_validation(
        top80,
        af3_root=out_root / "af3",
        msa_root=args.msa_root,
        jax_cache_dir=args.jax_cache_dir,
        cal_json=args.cal_json,
        gpu_device=args.gpu_device,
        seeds=[101],
        num_samples=5,
    )
    summary_tsv = out_root / "summary_wave2_af3.tsv"
    _write_tsv(summary_tsv, af3_rows)

    expected_rows = len(top80) * 5 * 5
    if len(af3_rows) < expected_rows:
        raise RuntimeError(f"Incomplete Wave-2 AF3 rows: {len(af3_rows)} < {expected_rows}")

    done_marker = out_root / ".done_wave2_v30_prod"
    done_marker.write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"bb={len(bb_audit_rows)} designs={len(scored_rows)} af3_rows={len(af3_rows)}\n"
    )
    print(
        f"[Prod] COMPLETE in {round(time.time() - t0, 1)}s -> {summary_tsv} + {done_marker}",
        flush=True,
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["smoke", "prod"], required=True)
    ap.add_argument("--out-root", type=Path, default=None)
    ap.add_argument("--specs-dir", type=Path, default=DEFAULT_SPECS_DIR)
    ap.add_argument("--ref-pdb-dir", type=Path, default=DEFAULT_REF_PDB_DIR)
    ap.add_argument("--sfgfp-pdb", type=Path, default=DEFAULT_SFGFP_PDB)
    ap.add_argument("--halotag-pdb", type=Path, default=DEFAULT_HALOTAG_PDB)
    ap.add_argument("--cal-json", type=Path, default=DEFAULT_CAL_JSON)
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=DEFAULT_JAX_CACHE)
    ap.add_argument("--budget-per-gen", type=int, default=80)
    ap.add_argument("--seqs-per-bb", type=int, default=8)
    ap.add_argument("--top-af3", type=int, default=80)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--score-only", action="store_true")
    ap.add_argument("--force-mpnn", action="store_true")
    ap.add_argument("--smoke-prefix", default="phaseB_wave2_smoke_v2")
    ap.add_argument("--run-smoke-af3", action="store_true")
    args = ap.parse_args()

    if args.out_root is None:
        args.out_root = Path(
            "<DATA_ROOT>/peptide_tag/wave2_v30_smoke"
            if args.mode == "smoke"
            else "<DATA_ROOT>/peptide_tag/wave2_v30_prod"
        )
    return run_pipeline(args)


if __name__ == "__main__":
    raise SystemExit(main())
