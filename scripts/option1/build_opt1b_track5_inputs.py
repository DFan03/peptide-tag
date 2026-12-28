#!/usr/bin/env python3
"""
Option 1 — PART B Input Builder, Dry-Tests #1/#2 & AF3 Runner (14 Track-5 Linear Backups t5_r9..t5_r22).

Reconciles pfam_candidates_v21.tsv (22 rows) vs summary_track5_af3.tsv (8 folded t5_r1..t5_r8),
extracts the exact 14 remaining unfolded N_tag linear backups (t5_r9..t5_r22), validates local triad
indices and 0-Cys invariants, reuses <DATA_ROOT>/peptide_tag/r2_af3/msa_cache, and builds/runs:
  - Tier 1: holo, apo1x, apo2x (2 seeds [101, 202] x 5 samples = 10 models; 42 jobs)
  - Tier 2 (ONLY for Tier-1 passers): sfGFP_Nterm, sfGFP_Cterm, sfGFP_LoopA, HaloTag7SS, 1HZH_HC_C
    (reusing cached WT host MSAs via chimeric A3M + cached Catcher MSA) + top GOLD_RK single-Cys AF3 check.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5C_DIR),
    str(WAVE4C_DIR),
    str(WAVE4B_DIR),
    str(WAVE2B_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import WT_HALO, WT_SFGFP_238  # noqa: E402
from common_wave4c import DEFAULT_JAX_CACHE, DEFAULT_MSA_CACHE, _map_triad_for_mode  # noqa: E402
from common_wave5c import WAVE5C_MSA_CACHE, WT_1HZH_FC_217, prepare_wt_host_msas_v5c  # noqa: E402
from run_af3_controls_r2 import (  # noqa: E402
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    seq_sha12,
    stage_a1_msa_cache,
    stage_a2_assemble_jsons,
)
from run_af3_pilot40_validation import run_pending_inference  # noqa: E402
from run_af3_stageAB_reanchor import build_chimeric_a3m  # noqa: E402

DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/partB_track5")


def _resolve_pfam_tsv() -> Path:
    for cand in (
        REPO_ROOT / "results" / "track5_natural_backup" / "pfam_candidates_v21.tsv",
        Path("<DATA_ROOT>/peptide_tag/results/track5_natural_backup/pfam_candidates_v21.tsv"),
    ):
        if cand.exists():
            return cand
    raise FileNotFoundError("pfam_candidates_v21.tsv not found")


def _resolve_summary_track5_tsv() -> Path:
    for cand in (
        REPO_ROOT / "results" / "track5_natural_backup" / "summary_track5_af3.tsv",
        Path("<DATA_ROOT>/peptide_tag/results/track5_natural_backup/summary_track5_af3.tsv"),
        Path("<DATA_ROOT>/peptide_tag/r2_track5_af3/summary_track5_af3.tsv"),
    ):
        if cand.exists():
            return cand
    raise FileNotFoundError("summary_track5_af3.tsv not found")


EXPECTED_14_PAIRS = {
    ("A0A0D0GDP5", 217),
    ("A0A0C5BIR9", 631),
    ("A0A016QLI0", 204),
    ("A0A016QLQ3", 546),
    ("A0A0C1RIV2", 536),
    ("A0A066WSJ8", 328),
    ("A0A066WSJ8", 592),
    ("A0A0C5BIR9", 763),
    ("A0A066WS34", 44),
    ("A0A066WSJ8", 460),
    ("A0A073K967", 340),
    ("A0A066WSJ8", 830),
    ("A0A073K724", 469),
    ("A0A066WSJ8", 711),
}


def reconcile_remaining_14(
    pfam_tsv: Optional[Path] = None,
    summary_tsv: Optional[Path] = None,
) -> Dict[str, Any]:
    """Reconcile 22 pfam_candidates_v21.tsv rows vs 8 folded summary_track5_af3.tsv -> 14 remaining."""
    pfam_p = pfam_tsv or _resolve_pfam_tsv()
    sum_p = summary_tsv or _resolve_summary_track5_tsv()

    with pfam_p.open(newline="") as fh:
        all_rows = list(csv.DictReader(fh, delimiter="\t"))
    with sum_p.open(newline="") as fh:
        sum_rows = list(csv.DictReader(fh, delimiter="\t"))

    folded_cids = sorted({r["control_id"].strip() for r in sum_rows})
    uniprot_counts = Counter(r["uniprot"].strip() for r in all_rows)

    already_folded: List[Dict[str, Any]] = []
    remaining: List[Dict[str, Any]] = []
    for row_idx, r in enumerate(all_rows, 1):
        u = r["uniprot"].strip()
        ds = int(r["dom_start"])
        is_folded = False
        for cid in folded_cids:
            if cid.endswith(f"_{u}_{ds}") or (uniprot_counts[u] == 1 and cid.endswith(f"_{u}")):
                is_folded = True
                break
        if is_folded:
            already_folded.append({"tsv_row": row_idx, "uniprot": u, "dom_start": ds, **r})
            continue

        eff_start = int(r["eff_start"])
        eff_end = int(r["eff_end"])
        tag_len = int(r["tag_len"])
        catcher_len = int(r["catcher_len"])
        catcher_seq = r["catcher_seq"].strip()
        tag_seq = r["tag_seq"].strip()
        split_mode = r["split_mode"].strip()
        assert split_mode == "N_tag", f"Expected N_tag for {u}_{ds}, got {split_mode}"
        assert len(catcher_seq) == catcher_len and len(tag_seq) == tag_len
        assert len(catcher_seq) + len(tag_seq) == eff_end - eff_start + 1
        assert "C" not in catcher_seq and "C" not in tag_seq

        k_in_tag = int(r["lys_res"]) - eff_start + 1
        e_in_cat = int(r["glu_res"]) - (eff_start + tag_len) + 1
        n_in_cat = int(r["asx_res"]) - (eff_start + tag_len) + 1
        assert tag_seq[k_in_tag - 1] == "K", f"{u}_{ds}: tag[{k_in_tag}]={tag_seq[k_in_tag - 1]}"
        assert catcher_seq[e_in_cat - 1] == "D", f"{u}_{ds}: cat[{e_in_cat}]={catcher_seq[e_in_cat - 1]}"
        assert catcher_seq[n_in_cat - 1] == "N", f"{u}_{ds}: cat[{n_in_cat}]={catcher_seq[n_in_cat - 1]}"

        assigned_idx = 9 + len(remaining)
        short_id = f"t5_r{assigned_idx}_{u}_{ds}"
        remaining.append({
            "short_id": short_id,
            "design_id": short_id,
            "tsv_row": row_idx,
            "pfam": r["pfam"].strip(),
            "uniprot": u,
            "organism": r["organism"].strip(),
            "dom_start": ds,
            "eff_start": eff_start,
            "eff_end": eff_end,
            "split_mode": split_mode,
            "chemistry": f"Lys-{r['asx_type'].strip().capitalize()}/{r['acid_type'].strip().capitalize()}",
            "catcher_len": catcher_len,
            "tag_len": tag_len,
            "catcher_seq": catcher_seq,
            "tag_seq": tag_seq,
            "k_in_tag": k_in_tag,
            "e_in_cat": e_in_cat,
            "n_in_cat": n_in_cat,
            "lys": ("B", k_in_tag),
            "glu": ("A", e_in_cat),
            "asx": ("A", n_in_cat),
            "lys_pos": ("tag", k_in_tag),
            "glu_pos": ("catcher", e_in_cat),
            "asx_pos": ("catcher", n_in_cat),
            "afdb_d_NZ_CG_A": float(r["d_NZ_CG_A"]),
            "afdb_mean_triad_rasa": float(r["mean_triad_rasa"]),
            "pI": float(r["pI"]),
            "max_blacklist_catcher_id": float(r["max_blacklist_catcher_id"]),
            "max_blacklist_tag_id": float(r["max_blacklist_tag_id"]),
            "fto_strict_v21": str(r["fto_strict_v21"]).strip() == "True",
        })

    assert len(all_rows) == 22, f"Expected 22 rows, got {len(all_rows)}"
    assert len(already_folded) == 8, f"Expected 8 folded rows, got {len(already_folded)}"
    assert len(remaining) == 14, f"Expected 14 remaining rows, got {len(remaining)}"
    rem_pairs = {(r["uniprot"], int(r["dom_start"])) for r in remaining}
    assert rem_pairs == EXPECTED_14_PAIRS, f"Pair set mismatch: {rem_pairs ^ EXPECTED_14_PAIRS}"
    folded_pairs = {(r["uniprot"], int(r["dom_start"])) for r in already_folded}
    assert not (rem_pairs & folded_pairs), f"Overlap with folded rows: {rem_pairs & folded_pairs}"

    return {
        "n_all": len(all_rows),
        "n_folded": len(already_folded),
        "n_remaining": len(remaining),
        "folded_cids": folded_cids,
        "remaining": remaining,
    }


def build_tier1_jobs(selected: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    jobs: List[Dict[str, Any]] = []
    for item in selected:
        sid = item["short_id"]
        c_seq = item["catcher_seq"]
        t_seq = item["tag_seq"]
        chem = item["chemistry"]
        base = {
            "control_id": sid,
            "design_id": sid,
            "chemistry": chem,
            "single_seq": False,
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
            "insert_range_b": None,
            "linker_pad": (0, 0),
        }
        jobs.append({
            **base, "job_id": f"{sid}_holo", "axis": "Track5_holo", "eval_mode": "holo",
            "chains": [("A", c_seq), ("B", t_seq)],
            "lys": tuple(item["lys"]), "glu": tuple(item["glu"]), "asx": tuple(item["asx"]),
        })
        jobs.append({
            **base, "job_id": f"{sid}_apo1x", "axis": "Track5_apo", "eval_mode": "apo1x",
            "chains": [("A", c_seq)], "lys": None, "glu": None, "asx": None,
        })
        jobs.append({
            **base, "job_id": f"{sid}_apo2x", "axis": "Axis2_apo2x_track5", "eval_mode": "apo2x",
            "chains": [("A", c_seq), ("B", c_seq)], "lys": None, "glu": None, "asx": None,
        })
    assert len(jobs) == 42, f"Expected 42 Tier-1 Track-5 jobs, got {len(jobs)}"
    return jobs


def build_tier2_jobs(winners: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Build Tier-2 End-Tag + Loop + IgG1 HC_C AF3 jobs ONLY for Tier-1 passers."""
    jobs: List[Dict[str, Any]] = []
    for item in winners:
        sid = item["short_id"]
        c_seq = item["catcher_seq"]
        t_seq = item["tag_seq"]
        chem = item["chemistry"]
        lys_pos = ("tag", int(item["k_in_tag"]))
        glu_pos = ("catcher", int(item["e_in_cat"]))
        asx_pos = ("catcher", int(item["n_in_cat"]))

        constructs = [
            (
                "sfGFP_Nterm", "gfp",
                t_seq + "GGSGG" + WT_SFGFP_238,
                WT_SFGFP_238, 0, len(t_seq) + 5, 0, (1, len(t_seq)), (0, 5),
            ),
            (
                "sfGFP_Cterm", "gfp",
                WT_SFGFP_238 + "GGSGG" + t_seq,
                WT_SFGFP_238, len(WT_SFGFP_238), 5 + len(t_seq), len(WT_SFGFP_238) + 5,
                (len(WT_SFGFP_238) + 6, len(WT_SFGFP_238) + 5 + len(t_seq)), (5, 0),
            ),
            (
                "sfGFP_LoopA", "gfp",
                SFGFP_LOOPA_PREFIX + t_seq + SFGFP_LOOPA_SUFFIX,
                WT_SFGFP_238, 22, 10 + len(t_seq), len(SFGFP_LOOPA_PREFIX),
                (len(SFGFP_LOOPA_PREFIX) + 1, len(SFGFP_LOOPA_PREFIX) + len(t_seq)), (5, 5),
            ),
            (
                "HaloTag7SS", "halo",
                HALOTAG7SS_PREFIX + t_seq + HALOTAG7SS_SUFFIX,
                WT_HALO, len(HALOTAG7SS_PREFIX) - 6, 12 + len(t_seq), len(HALOTAG7SS_PREFIX),
                (len(HALOTAG7SS_PREFIX) + 1, len(HALOTAG7SS_PREFIX) + len(t_seq)), (6, 6),
            ),
            (
                "1HZH_HC_C", "igg_fc",
                WT_1HZH_FC_217 + "GGSGG" + t_seq,
                WT_1HZH_FC_217, 217, 5 + len(t_seq), 222,
                (223, 222 + len(t_seq)), (5, 0),
            ),
        ]
        for eval_mode, host, h_seq, wt_host, p_len, ins_len, tag_off, ins_rng, lpad in constructs:
            jobs.append({
                "job_id": f"{sid}__{eval_mode}",
                "design_id": sid,
                "control_id": sid,
                "eval_mode": eval_mode,
                "chemistry": chem,
                "chains": [("A", h_seq), ("B", c_seq)],
                "wt_host_seq": wt_host,
                "wt_catcher_seq": c_seq,
                "prefix_len": p_len,
                "msa_insert_len": ins_len,
                "host": host,
                "host_chain": "A",
                "catcher_chain": "B",
                "insert_range": ins_rng,
                "linker_pad": lpad,
                "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_off),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_off),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_off),
            })
    return jobs


def assemble_tier2_jsons(
    jobs: Sequence[Dict[str, Any]],
    wt_msas: Dict[str, str],
    catcher_msa_map: Dict[str, Path],
    assembled_dir: Path,
    seeds: Sequence[int],
) -> List[Path]:
    assembled_dir.mkdir(parents=True, exist_ok=True)
    c_msa_text: Dict[str, str] = {}
    for sha, p in catcher_msa_map.items():
        c_msa_text[sha] = json.loads(p.read_text())["sequences"][0]["protein"]["unpairedMsa"]

    out_paths: List[Path] = []
    for job in jobs:
        h_seq = job["chains"][0][1]
        c_seq = job["chains"][1][1]
        wt_sha = seq_sha12(job["wt_host_seq"])
        c_sha = seq_sha12(job["wt_catcher_seq"])
        unpaired_h = build_chimeric_a3m(wt_msas[wt_sha], int(job["prefix_len"]), int(job["msa_insert_len"]), h_seq)
        unpaired_c = c_msa_text[c_sha]
        payload = {
            "name": job["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": list(seeds),
            "sequences": [
                {"protein": {"id": "A", "sequence": h_seq, "unpairedMsa": unpaired_h, "pairedMsa": "", "templates": []}},
                {"protein": {"id": "B", "sequence": c_seq, "unpairedMsa": unpaired_c, "pairedMsa": "", "templates": []}},
            ],
        }
        out_p = assembled_dir / f"{job['job_id']}.json"
        out_p.write_text(json.dumps(payload) + "\n")
        out_paths.append(out_p)
    return out_paths


def build_cys_verification_jobs(
    winners: Sequence[Dict[str, Any]],
    exit_cys_json: Path,
    msa_root: Path,
    assembled_dir: Path,
    seeds: Sequence[int] = (101,),
) -> List[Dict[str, Any]]:
    """Build single-Cys holo/apo1x/apo2x AF3 JSONs for the top GOLD_RK Cys site per Tier-2 survivor."""
    if not exit_cys_json.exists():
        return []
    ec_by_id = {r["id"]: r for r in json.loads(exit_cys_json.read_text())}
    assembled_dir.mkdir(parents=True, exist_ok=True)
    jobs: List[Dict[str, Any]] = []

    for w in winners:
        sid = w["short_id"]
        ec = ec_by_id.get(sid)
        if not ec or not ec.get("cys_top1_res"):
            continue
        top1_str = str(ec["cys_top1_res"])  # e.g. "S50C" or "A:S50C"
        m_str = top1_str.split(":")[-1]
        exp_wt = m_str[0]
        pos1 = int(m_str[1:-1])
        c_wt = w["catcher_seq"]
        t_seq = w["tag_seq"]
        assert c_wt[pos1 - 1] == exp_wt, f"{sid}: {m_str} mismatch against {c_wt[pos1 - 1]}"
        c_mut = c_wt[: pos1 - 1] + "C" + c_wt[pos1:]

        c_sha = seq_sha12(c_wt)
        c_msa_p = msa_root / c_sha / f"msa_{c_sha}" / f"msa_{c_sha}_data.json"
        wt_c_a3m = json.loads(c_msa_p.read_text())["sequences"][0]["protein"]["unpairedMsa"]
        c_mut_a3m = build_chimeric_a3m(wt_c_a3m, 0, 0, c_mut)

        t_sha = seq_sha12(t_seq)
        t_msa_p = msa_root / t_sha / f"msa_{t_sha}" / f"msa_{t_sha}_data.json"
        t_a3m = json.loads(t_msa_p.read_text())["sequences"][0]["protein"]["unpairedMsa"]

        mut_id = f"{sid}__{m_str}"
        for mode, chains, msas in (
            ("holo", [("A", c_mut), ("B", t_seq)], [c_mut_a3m, t_a3m]),
            ("apo1x", [("A", c_mut)], [c_mut_a3m]),
            ("apo2x", [("A", c_mut), ("B", c_mut)], [c_mut_a3m, c_mut_a3m]),
        ):
            jid = f"{mut_id}__{mode}"
            payload = {
                "name": jid,
                "dialect": "alphafold3",
                "version": 2,
                "modelSeeds": list(seeds),
                "sequences": [
                    {"protein": {"id": cid, "sequence": seq, "unpairedMsa": umsa, "pairedMsa": "", "templates": []}}
                    for (cid, seq), umsa in zip(chains, msas)
                ],
            }
            (assembled_dir / f"{jid}.json").write_text(json.dumps(payload) + "\n")
            jobs.append({
                "job_id": jid,
                "wt_design_id": sid,
                "mut_id": mut_id,
                "mut_label": m_str,
                "eval_mode": mode,
                "lys": tuple(w["lys"]) if mode == "holo" else None,
                "glu": tuple(w["glu"]) if mode == "holo" else None,
                "asx": tuple(w["asx"]) if mode == "holo" else None,
            })
    return jobs


def run_dry_tests_1_and_2(out_root: Path) -> Dict[str, Any]:
    """Neon Dry Tests B.3 #1 (Exact 14-Row Reconciliation) and #2 (Exact Local Triad Mapping)."""
    rec = reconcile_remaining_14()
    remaining = rec["remaining"]
    triad_checks = []
    for item in remaining:
        c_seq = item["catcher_seq"]
        t_seq = item["tag_seq"]
        assert t_seq[item["k_in_tag"] - 1] == "K"
        assert c_seq[item["e_in_cat"] - 1] == "D"
        assert c_seq[item["n_in_cat"] - 1] == "N"
        assert "C" not in c_seq and "C" not in t_seq
        assert len(c_seq) + len(t_seq) == item["eff_end"] - item["eff_start"] + 1
        triad_checks.append({
            "short_id": item["short_id"],
            "tsv_row": item["tsv_row"],
            "L_c": item["catcher_len"],
            "L_t": item["tag_len"],
            "triad_local": f"Tag:K{item['k_in_tag']}/Cat:D{item['e_in_cat']},N{item['n_in_cat']}",
            "cys_C_T": f"{c_seq.count('C')}/{t_seq.count('C')}",
            "fto_strict_v21": item["fto_strict_v21"],
        })

    out_root.mkdir(parents=True, exist_ok=True)
    (out_root / "opt1b_manifest.json").write_text(json.dumps(remaining, indent=2) + "\n")
    rep = {
        "status": "PASS",
        "DryTest_1_Reconciliation": {
            "n_all": rec["n_all"],
            "n_already_folded": rec["n_folded"],
            "n_remaining": rec["n_remaining"],
            "zero_overlap_with_top8": True,
            "exact_14_pair_match": True,
        },
        "DryTest_2_Local_Triad_Mapping": {
            "n_verified": len(triad_checks),
            "all_zero_cys": True,
            "all_length_match": True,
            "candidates": triad_checks,
        },
    }
    (out_root / "dry_test_b1_b2.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--msa-root", type=Path, default=Path(DEFAULT_MSA_CACHE))
    ap.add_argument(
        "--stage",
        choices=["tier1_build", "tier1_af3", "tier2_build", "tier2_af3", "tier2_cys_build", "tier2_cys_af3"],
        default="tier1_build",
    )
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--msa-workers", type=int, default=4)
    ap.add_argument("--jackhmmer-cpus", type=int, default=8)
    ap.add_argument("--max-tier2", type=int, default=6)
    ap.add_argument("--only-short-id", type=str, default=None)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    args.out_root.mkdir(parents=True, exist_ok=True)
    if args.dry_test:
        rep = run_dry_tests_1_and_2(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0

    if args.stage == "tier1_build":
        rec = reconcile_remaining_14()
        selected = rec["remaining"]
        if args.only_short_id:
            selected = [r for r in selected if r["short_id"] == args.only_short_id]
            assert len(selected) == 1, f"{args.only_short_id} not found"
        (args.out_root / "opt1b_manifest.json").write_text(json.dumps(selected, indent=2) + "\n")
        jobs = build_tier1_jobs(selected) if not args.only_short_id else [
            j for j in build_tier1_jobs(rec["remaining"]) if j["control_id"] == args.only_short_id
        ]
        msa_map = stage_a1_msa_cache(jobs, args.msa_root, args.msa_workers, args.jackhmmer_cpus)
        t1_root = args.out_root / "tier1_af3"
        stage_a2_assemble_jsons(jobs, msa_map, t1_root / "assembled_jsons", seeds=list(args.seeds))
        (t1_root / "tier1_jobs_meta.json").write_text(json.dumps(jobs, indent=2) + "\n")
        if not args.only_short_id:
            (args.out_root / ".done_opt1b_build").write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
            )
        return 0

    if args.stage == "tier1_af3":
        t1_root = args.out_root / "tier1_af3"
        jobs = json.loads((t1_root / "tier1_jobs_meta.json").read_text())
        if args.only_short_id:
            jobs = [j for j in jobs if j["control_id"] == args.only_short_id]
        run_pending_inference(
            jobs,
            assembled_dir=t1_root / "assembled_jsons",
            pending_dir=t1_root / "pending_jsons",
            pred_dir=t1_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=list(args.seeds),
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        if not args.only_short_id:
            (args.out_root / ".done_opt1b_tier1_af3").write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
            )
        return 0

    if args.stage == "tier2_build":
        winners = json.loads((args.out_root / "tier1_winners.json").read_text())[: args.max_tier2]
        t2_root = args.out_root / "tier2_af3"
        t2_root.mkdir(parents=True, exist_ok=True)
        if not winners:
            (t2_root / "tier2_jobs_meta.json").write_text("[]\n")
            (args.out_root / ".done_opt1b_tier2_build").write_text("DONE empty=0\n")
            return 0
        jobs = build_tier2_jobs(winners)
        wt_msas = prepare_wt_host_msas_v5c(
            jobs, msa_roots=[Path(DEFAULT_MSA_CACHE), WAVE5C_MSA_CACHE],
            write_cache_dir=WAVE5C_MSA_CACHE, jackhmmer_cpus=args.jackhmmer_cpus,
        )
        catcher_msa_map = {
            seq_sha12(j["wt_catcher_seq"]): args.msa_root / seq_sha12(j["wt_catcher_seq"]) / f"msa_{seq_sha12(j['wt_catcher_seq'])}" / f"msa_{seq_sha12(j['wt_catcher_seq'])}_data.json"
            for j in jobs
        }
        assemble_tier2_jsons(jobs, wt_msas, catcher_msa_map, t2_root / "assembled_jsons", seeds=[101])
        (t2_root / "tier2_jobs_meta.json").write_text(json.dumps(jobs, indent=2) + "\n")
        (args.out_root / ".done_opt1b_tier2_build").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} winners={len(winners)} jobs={len(jobs)}\n"
        )
        return 0

    if args.stage == "tier2_af3":
        t2_root = args.out_root / "tier2_af3"
        jobs = json.loads((t2_root / "tier2_jobs_meta.json").read_text())
        if not jobs:
            (args.out_root / ".done_opt1b_tier2_af3").write_text("DONE empty=0\n")
            return 0
        run_pending_inference(
            jobs,
            assembled_dir=t2_root / "assembled_jsons",
            pending_dir=t2_root / "pending_jsons",
            pred_dir=t2_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=[101],
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        (args.out_root / ".done_opt1b_tier2_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
        )
        return 0

    if args.stage == "tier2_cys_build":
        winners = json.loads((args.out_root / "tier1_winners.json").read_text())[: args.max_tier2]
        cys_root = args.out_root / "tier2_cys_af3"
        jobs = build_cys_verification_jobs(
            winners, args.out_root / "tier2_exit_cys.json", args.msa_root, cys_root / "assembled_jsons", seeds=[101]
        )
        cys_root.mkdir(parents=True, exist_ok=True)
        (cys_root / "tier2_cys_jobs_meta.json").write_text(json.dumps(jobs, indent=2) + "\n")
        (args.out_root / ".done_opt1b_tier2_cys_build").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
        )
        return 0

    if args.stage == "tier2_cys_af3":
        cys_root = args.out_root / "tier2_cys_af3"
        jobs = json.loads((cys_root / "tier2_cys_jobs_meta.json").read_text())
        if not jobs:
            (args.out_root / ".done_opt1b_tier2_cys_af3").write_text("DONE empty=0\n")
            return 0
        run_pending_inference(
            jobs,
            assembled_dir=cys_root / "assembled_jsons",
            pending_dir=cys_root / "pending_jsons",
            pred_dir=cys_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=[101],
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        (args.out_root / ".done_opt1b_tier2_cys_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
        )
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
