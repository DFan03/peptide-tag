#!/usr/bin/env python3
"""Consolidate Wave-5 v5.0 Track 0, Track 2 (if run), and Track 1 into summary_wave5_v50.tsv + wave5_exit_cys.tsv."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import time
from pathlib import Path
from typing import Any, Dict, List


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50"))
    args = ap.parse_args()

    out_root = args.out_root
    tracks = ("track0", "track2", "track1")
    all_rows: List[Dict[str, Any]] = []
    all_cols: List[str] = []

    for tr in tracks:
        tsv_p = out_root / tr / f"summary_{tr}_design_level.tsv"
        if not tsv_p.exists():
            continue
        with tsv_p.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for c in (reader.fieldnames or []):
                if c not in all_cols:
                    all_cols.append(c)
            for r in reader:
                all_rows.append(dict(r))

    out_tsv = out_root / "summary_wave5_v50.tsv"
    if all_rows and all_cols:
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=all_cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in all_rows:
                w.writerow({c: r.get(c, "") for c in all_cols})
    else:
        out_tsv.write_text("")

    ec_src_tsv = out_root / "track1" / "track1_exit_cys.tsv"
    ec_dst_tsv = out_root / "wave5_exit_cys.tsv"
    if ec_src_tsv.exists():
        shutil.copyfile(ec_src_tsv, ec_dst_tsv)
    else:
        ec_dst_tsv.write_text("")

    ec_src_json = out_root / "track1" / "track1_exit_cys.json"
    if ec_src_json.exists():
        shutil.copyfile(ec_src_json, out_root / "wave5_exit_cys.json")

    t1_rows = [r for r in all_rows if r.get("arm") == "track1"]
    n_pre15 = sum(int(float(r.get("pretriad_15_pass") or 0)) for r in all_rows)
    n_promote = sum(int(float(r.get("track0_promote") or 0)) for r in all_rows)
    n_t1_strict_cat = sum(1 for r in t1_rows if int(float(r.get("n_cat_strict") or 0)) >= 1)
    n_t1_loop = sum(int(float(r.get("universal_loop_pass") or 0)) for r in t1_rows)
    n_t1_full = sum(int(float(r.get("full_pass") or 0)) for r in t1_rows)
    n_t1_md = sum(int(float(r.get("cloud_md_ready") or 0)) for r in t1_rows)

    summary = {
        "total_designs": len(all_rows),
        "by_arm": {tr: sum(1 for r in all_rows if r.get("arm") == tr) for tr in tracks},
        "n_pretriad_15_pass": n_pre15,
        "n_track0_or_2_promote": n_promote,
        "n_track1_strict_cat": n_t1_strict_cat,
        "n_track1_universal_loop_pass": n_t1_loop,
        "n_track1_full_pass": n_t1_full,
        "n_track1_cloud_md_ready": n_t1_md,
    }
    (out_root / "wave5_consolidation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out_root / ".done_wave5_v50").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"total={len(all_rows)} promote={n_promote} t1_strict_cat={n_t1_strict_cat} "
        f"t1_full_pass={n_t1_full} t1_md_ready={n_t1_md}\n"
    )
    print(f"[Wave-5 Consolidation COMPLETE] {json.dumps(summary)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
