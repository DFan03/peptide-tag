#!/usr/bin/env python3
"""Consolidate Wave-5B v5.1 Track A (stepA1 + stepA2) and Track B into summary_wave5b_v51.tsv + wave5b_exit_cys.tsv."""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path
from typing import Any, Dict, List


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5b_v51"))
    args = ap.parse_args()

    out_root = args.out_root
    sources = (
        ("stepA1", out_root / "trackA" / "stepA1" / "summary_stepA1_design_level.tsv"),
        ("stepA2", out_root / "trackA" / "stepA2" / "summary_stepA2_design_level.tsv"),
        ("trackB", out_root / "trackB" / "summary_trackB_design_level.tsv"),
    )
    all_rows: List[Dict[str, Any]] = []
    all_cols: List[str] = []

    for _, tsv_p in sources:
        if not tsv_p.exists():
            continue
        with tsv_p.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for c in (reader.fieldnames or []):
                if c not in all_cols:
                    all_cols.append(c)
            for r in reader:
                all_rows.append(dict(r))

    out_tsv = out_root / "summary_wave5b_v51.tsv"
    if all_rows and all_cols:
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=all_cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in all_rows:
                w.writerow({c: r.get(c, "") for c in all_cols})
    else:
        out_tsv.write_text("")

    # Merge exit_cys TSV + JSON from stepA2 and trackB
    ec_rows: List[Dict[str, Any]] = []
    ec_cols: List[str] = []
    for ec_tsv in (
        out_root / "trackA" / "stepA2" / "stepA2_exit_cys.tsv",
        out_root / "trackB" / "trackB_exit_cys.tsv",
    ):
        if not ec_tsv.exists():
            continue
        with ec_tsv.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for c in (reader.fieldnames or []):
                if c not in ec_cols:
                    ec_cols.append(c)
            for r in reader:
                ec_rows.append(dict(r))

    ec_dst_tsv = out_root / "wave5b_exit_cys.tsv"
    if ec_rows and ec_cols:
        with ec_dst_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=ec_cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in ec_rows:
                w.writerow({c: r.get(c, "") for c in ec_cols})
    else:
        ec_dst_tsv.write_text("")

    ec_json_all: List[Dict[str, Any]] = []
    for ec_json in (
        out_root / "trackA" / "stepA2" / "stepA2_exit_cys.json",
        out_root / "trackB" / "trackB_exit_cys.json",
    ):
        if ec_json.exists():
            ec_json_all.extend(json.loads(ec_json.read_text()))
    (out_root / "wave5b_exit_cys.json").write_text(json.dumps(ec_json_all, indent=2) + "\n")

    cat_rows = [r for r in all_rows if r.get("chemistry") not in ("", "NONE")]
    summary = {
        "total_designs": len(all_rows),
        "by_arm": {lbl: sum(1 for r in all_rows if r.get("arm") == lbl) for lbl, _ in sources},
        "n_stepA1_backside_pass": sum(int(float(r.get("track0_backside_pass") or 0)) for r in all_rows if r.get("arm") == "stepA1"),
        "n_pretriad_15_pass": sum(int(float(r.get("pretriad_15_pass") or 0)) for r in all_rows),
        "n_cat_strict": sum(1 for r in cat_rows if int(float(r.get("n_cat_strict") or 0)) >= 1),
        "n_cat_universal_loop_pass": sum(int(float(r.get("universal_loop_pass") or 0)) for r in cat_rows),
        "n_cat_full_pass": sum(int(float(r.get("full_pass") or 0)) for r in cat_rows),
        "n_cat_cloud_md_ready": sum(int(float(r.get("cloud_md_ready") or 0)) for r in cat_rows),
    }
    (out_root / "wave5b_consolidation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out_root / ".done_wave5b_v51").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"total={len(all_rows)} a1_backside={summary['n_stepA1_backside_pass']} "
        f"cat_strict={summary['n_cat_strict']} cat_full={summary['n_cat_full_pass']} "
        f"cat_md_ready={summary['n_cat_cloud_md_ready']}\n"
    )
    print(f"[Wave-5B Consolidation COMPLETE] {json.dumps(summary)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
