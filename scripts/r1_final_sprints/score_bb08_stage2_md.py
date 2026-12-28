#!/usr/bin/env python3
"""Score ALL bb08 Stage-2 MD (TI-MD + apo MD) with locked v2.1 evaluate_md_pillar3b_v21."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path("<DATA_ROOT>/peptide_tag")
sys.path.insert(0, str(REPO_ROOT / "scripts" / "r1_final_sprints"))
from score_v21_pipeline import evaluate_md_pillar3b_v21


def main() -> int:
    md_root = REPO_ROOT / "r1_final_sprints" / "sprint1" / "stage2_micro_md"
    out_dir = REPO_ROOT / "results" / "r1_final_sprints"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Group TI-MD replicates by system (<cid>__<tid>__ti_4h)
    ti_groups: dict[str, list[Path]] = {}
    for sp in sorted(md_root.glob("*__ti_4h_rep*/*_summary.json")):
        rdir = sp.parent
        sys_id = rdir.name.rsplit("_rep", 1)[0]
        ti_groups.setdefault(sys_id, []).append(rdir)

    rows: list[dict[str, Any]] = []
    for sys_id, rdirs in sorted(ti_groups.items()):
        cid = sys_id.split("__")[0]
        rep_sums = [json.loads(next(rd.glob("*_summary.json")).read_text()) for rd in sorted(rdirs)]

        apo310, apo350 = [], []
        for temp_k, target in ((310, apo310), (350, apo350)):
            adir = md_root / f"{cid}_apo_pH74_{temp_k}K"
            asum = adir / f"{cid}_apo_pH74_{temp_k}K_summary.json"
            if asum.exists():
                d = json.loads(asum.read_text())
                d["_traj_dir"] = str(adir)
                target.append(d)

        res = evaluate_md_pillar3b_v21(
            rep_summaries=rep_sums,
            chem="Lys-Asp",
            apo_summaries_310k=apo310 or None,
            apo_summaries_350k=apo350 or None,
            rep_dirs=sorted(rdirs),
            acid_ref=("A", 87),
            asx_ref=("B", 13),
        )
        rows.append({
            "system": sys_id,
            "catcher_id": cid,
            "n_apo_310k": len(apo310),
            "n_apo_350k": len(apo350),
            **res,
        })

    out_json = out_dir / "bb08_stage2_md_v21.json"
    out_tsv = out_dir / "bb08_stage2_md_v21.tsv"
    out_json.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
    if rows:
        keys = list(rows[0].keys())
        with open(out_tsv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    print(f"[bb08-Stage2-MD-v2.1] Scored {len(rows)} systems -> {out_tsv}", flush=True)
    for r in rows:
        print(f"  {r['system']}: {r['n_reps_pass']}/{r['n_reps']} TI={r['ti_md_pass']} apo={r['apo_guard_pass']} (310K={r['n_apo_310k']},350K={r['n_apo_350k']}) -> P3b={r['pillar3b_pass']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
