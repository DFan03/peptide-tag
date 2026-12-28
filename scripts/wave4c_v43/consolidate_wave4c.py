#!/usr/bin/env python3
"""Consolidate Wave-4C v4.3 Arms 1A, 1B, 3, and 2 into summary_wave4c_v43.tsv + .done_wave4c_v43."""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path
from typing import Any, Dict, List


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4c_v43"))
    args = ap.parse_args()

    out_root = args.out_root
    arms = ("arm1a", "arm1b", "arm3", "arm2")
    all_rows: List[Dict[str, Any]] = []
    all_cols: List[str] = []

    for arm in arms:
        tsv_p = out_root / arm / f"summary_{arm}_design_level.tsv"
        if not tsv_p.exists():
            continue
        with tsv_p.open() as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for c in (reader.fieldnames or []):
                if c not in all_cols:
                    all_cols.append(c)
            for r in reader:
                all_rows.append(dict(r))

    out_tsv = out_root / "summary_wave4c_v43.tsv"
    if all_rows and all_cols:
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=all_cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in all_rows:
                w.writerow({c: r.get(c, "") for c in all_cols})
    else:
        out_tsv.write_text("")

    n_pre15 = sum(int(float(r.get("pretriad_15_pass") or 0)) for r in all_rows)
    n_full = sum(int(float(r.get("full_pass") or 0)) for r in all_rows)
    summary = {
        "total_designs": len(all_rows),
        "n_pretriad_15_pass": n_pre15,
        "n_full_pass": n_full,
        "by_arm": {
            arm: sum(1 for r in all_rows if r.get("arm") == arm)
            for arm in arms
        },
    }
    (out_root / "wave4c_consolidation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out_root / ".done_wave4c_v43").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} total={len(all_rows)} pre15={n_pre15} full_pass={n_full}\n"
    )
    print(f"[Consolidation COMPLETE] total={len(all_rows)} pre15={n_pre15} full_pass={n_full} -> {out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
