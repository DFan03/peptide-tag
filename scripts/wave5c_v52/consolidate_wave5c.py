#!/usr/bin/env python3
"""Wave-5C v5.2 Consolidation: Merge Arm 2, Arm 1, and Chai-1 into summary_wave5c_v52.tsv & wave5c_final_portfolio.tsv."""

from __future__ import annotations

import argparse
import csv
import json
import time
from pathlib import Path
from typing import Any, Dict, List


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    with path.open() as fh:
        return [dict(r) for r in csv.DictReader(fh, delimiter="\t")]


def _write_tsv(path: Path, rows: List[Dict[str, Any]]) -> None:
    if not rows:
        path.write_text("")
        return
    cols: List[str] = []
    for r in rows:
        for k in r.keys():
            if k not in cols:
                cols.append(k)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52"))
    args = ap.parse_args()

    out_root = args.out_root
    arm2_rows = _read_tsv(out_root / "arm2" / "summary_arm2_design_level.tsv")
    arm1_rows = _read_tsv(out_root / "arm1" / "summary_arm1_design_level.tsv")
    chai_rows = _read_tsv(out_root / "chai1" / "summary_chai1_design_level.tsv")

    chai_by_id = {r["design_id"]: r for r in chai_rows}
    arm2_by_id = {r["design_id"]: r for r in arm2_rows}
    arm1_by_id = {r["design_id"]: r for r in arm1_rows}

    summary_rows = list(arm2_rows) + list(arm1_rows)
    _write_tsv(out_root / "summary_wave5c_v52.tsv", summary_rows)

    # Build unified final portfolio merging Arm 2 + Arm 1 + Chai-1 by design_id
    all_ids: List[str] = []
    for r in arm2_rows + arm1_rows:
        did = r["design_id"]
        if did not in all_ids:
            all_ids.append(did)

    portfolio: List[Dict[str, Any]] = []
    for did in all_ids:
        a2 = arm2_by_id.get(did, {})
        a1 = arm1_by_id.get(did, {})
        c1 = chai_by_id.get(did, {})
        merged: Dict[str, Any] = {"design_id": did}
        merged.update(a2)
        for k, v in a1.items():
            if k not in merged or merged[k] in ("", "nan"):
                merged[k] = v
            elif k not in ("design_id", "arm", "scaffold_id", "chemistry", "L_c", "catcher_seq", "tag_seq", "ab_pdb", "meta_json"):
                merged[f"arm1_{k}" if k in a2 else k] = v
        merged.update(c1)
        portfolio.append(merged)

    _write_tsv(out_root / "wave5c_final_portfolio.tsv", portfolio)

    summary = {
        "arm2_total": len(arm2_rows),
        "arm2_universal_loop_pass": sum(int(float(r.get("universal_loop_pass") or 0)) for r in arm2_rows),
        "arm2_full_pass": sum(int(float(r.get("full_pass") or 0)) for r in arm2_rows),
        "arm2_cloud_md_ready": sum(int(float(r.get("cloud_md_ready") or 0)) for r in arm2_rows),
        "arm1_total": len(arm1_rows),
        "arm1_gfp_ggggs_pass": sum(int(float(r.get("gfp_ggggs_pass") or 0)) for r in arm1_rows),
        "arm1_igg_ch3_pass": sum(int(float(r.get("igg_ch3_pass") or 0)) for r in arm1_rows),
        "arm1_igg_hcc_pass": sum(int(float(r.get("igg_hcc_pass") or 0)) for r in arm1_rows),
        "chai1_total": len(chai_rows),
        "chai1_orthogonal_agree": sum(int(float(r.get("chai1_orthogonal_agree") or 0)) for r in chai_rows),
    }
    (out_root / "wave5c_consolidation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out_root / ".done_wave5c_v52").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"arm2_full={summary['arm2_full_pass']}/{summary['arm2_total']} "
        f"arm1={summary['arm1_total']} chai1_agree={summary['chai1_orthogonal_agree']}/{summary['chai1_total']}\n"
    )
    print(f"[Wave-5C Consolidation COMPLETE] {json.dumps(summary)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
