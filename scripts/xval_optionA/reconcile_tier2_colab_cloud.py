#!/usr/bin/env python3
"""
Reconcile Tier 2 MD completions and pending queue across Colab, cloud, and work:
1. Sync any completed Colab `t2_*` runs to `cloud:<DATA_ROOT>/peptide_tag/xval_tier2/runs/`
   (and `work:<DATA_ROOT>/peptide_tag/xval_tier2/colab_runs/`).
2. Auto-retire any `runs/colab_md_queue/pending/t2_*.json` whose `.done_*` already exists on
   `cloud`, `work`, or local Colab results so `pt-option1-colab-pool.service` never duplicates work.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import time
from pathlib import Path
from typing import Any

REPO_ROOT = Path("<HOME>/protein-design/peptide_tag")
DEFAULT_QUEUE_DIR = REPO_ROOT / "runs" / "colab_md_queue"
DEFAULT_COLAB_DIRS = [
    REPO_ROOT / "results" / "xval_2026-12-15" / "colab_tier2_runs",
    REPO_ROOT / "results" / "option1_apo",
]
SHARED_REBALANCE_APO_IDS = {
    "t2_ctl_sdy_wt_short_apo_350K_rep1",
    "t2_ctl_sdy_wt_short_apo_350K_rep2",
    "t2_ctl_sdy_wt_short_apo_350K_rep3",
    "t2_ctl_spy001_f75v_f92a_i3y_apo_310K_rep3",
    "t2_ctl_spy003_e77q_apo_310K_rep1",
    "t2_ctl_spy003_e77q_apo_310K_rep2",
    "t2_ctl_spy003_e77q_apo_310K_rep3",
}


def _remote_done_run_names(ssh_cmd: list[str], runs_dir: str, timeout_s: float = 15.0) -> set[str]:
    py = (
        "import glob\n"
        "from pathlib import Path\n"
        f"for name in sorted({{Path(p).parent.name for p in glob.glob('{runs_dir}/t2_*/.done_*')}}):\n"
        "    print(name)\n"
    )
    try:
        proc = subprocess.run(
            ssh_cmd + ["python3", "-"],
            input=py,
            text=True,
            capture_output=True,
            timeout=timeout_s,
            check=True,
        )
        return {ln.strip() for ln in proc.stdout.splitlines() if ln.strip()}
    except Exception:
        return set()


def _local_done_dirs(colab_dirs: list[Path]) -> dict[str, Path]:
    found: dict[str, Path] = {}
    for root in colab_dirs:
        if not root.exists():
            continue
        for d in sorted(root.glob("t2_*")):
            if d.is_dir() and list(d.glob(".done_*")) and list(d.glob("*_summary.json")):
                found.setdefault(d.name, d)
    return found


def reconcile_tier2_colab_cloud(
    queue_dir: Path = DEFAULT_QUEUE_DIR,
    colab_dirs: list[Path] | None = None,
    sync_to_cloud: bool = True,
    dry_run: bool = False,
) -> dict[str, Any]:
    cdirs = colab_dirs if colab_dirs is not None else list(DEFAULT_COLAB_DIRS)
    pend_dir = queue_dir / "pending"
    done_dir = queue_dir / "done"
    done_dir.mkdir(parents=True, exist_ok=True)

    cloud_done = _remote_done_run_names(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "work", "ssh", "-o", "BatchMode=yes", "cloud"],
        "<DATA_ROOT>/peptide_tag/xval_tier2/runs",
    )
    work_done = _remote_done_run_names(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8", "work"],
        "<DATA_ROOT>/peptide_tag/xval_tier2/runs",
    )
    local_done = _local_done_dirs(cdirs)
    all_done = cloud_done | work_done | set(local_done.keys())

    synced_to_cloud: list[str] = []
    if sync_to_cloud and not dry_run:
        missing_on_cloud = [
            name for name in sorted(local_done)
            if name in SHARED_REBALANCE_APO_IDS and name not in cloud_done
        ]
        if missing_on_cloud:
            # Stage onto work first, then rsync to cloud (cloud is reachable from work)
            for name in missing_on_cloud:
                src = local_done[name]
                try:
                    subprocess.run(
                        ["rsync", "-az", "--exclude=*.tar.gz", str(src), "work:<DATA_ROOT>/peptide_tag/xval_tier2/colab_runs/"],
                        check=True,
                        timeout=60,
                    )
                    subprocess.run(
                        [
                            "ssh", "-o", "BatchMode=yes", "work",
                            f"rsync -az <DATA_ROOT>/peptide_tag/xval_tier2/colab_runs/{name} cloud:<DATA_ROOT>/peptide_tag/xval_tier2/runs/",
                        ],
                        check=True,
                        timeout=60,
                    )
                    synced_to_cloud.append(name)
                except Exception:
                    continue

    retired: list[str] = []
    remaining: list[str] = []
    if pend_dir.exists():
        for p in sorted(pend_dir.glob("t2_*.json")):
            try:
                job = json.loads(p.read_text(encoding="utf-8"))
            except Exception:
                continue
            jid = str(job.get("job_id") or p.stem)
            run_tag = str(job.get("run_tag") or jid)
            if jid in all_done or run_tag in all_done:
                retired.append(jid)
                if not dry_run:
                    job["status"] = "retired_already_done"
                    job["retired_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
                    tmp = done_dir / f".{p.name}.tmp"
                    tmp.write_text(json.dumps(job, indent=2) + "\n", encoding="utf-8")
                    os.replace(tmp, done_dir / p.name)
                    p.unlink(missing_ok=True)
            else:
                remaining.append(jid)

    return {
        "cloud_done_count": len(cloud_done),
        "work_done_count": len(work_done),
        "local_colab_done_count": len(local_done),
        "synced_to_cloud": synced_to_cloud,
        "retired_pending": retired,
        "remaining_pending": remaining,
        "dry_run": dry_run,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    ap.add_argument("--no-sync-cloud", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    res = reconcile_tier2_colab_cloud(
        queue_dir=args.queue_dir,
        sync_to_cloud=not args.no_sync_cloud,
        dry_run=args.dry_run,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
