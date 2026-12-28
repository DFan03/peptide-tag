#!/usr/bin/env python3
"""Autonomous zero-LLM MD backlog feeder for <CONTROL_HOST> colab_md_queue.

Polls every --poll-sec (default 60s). Whenever colab_md_queue/pending drops below
`min_pending_threshold` (default 4, i.e. >= +2 queue depth per active slot),
atomically enqueues pre-validated v3.1.1 `stage2_3_md` jobs from `runs/gpu_queue.json`
(with Policy Fix 6 `speculative_backfill` enabled by default).

Strict safety guards:
  - Idempotent: never re-enqueues any job_id already seen in pending/, running/,
    done/, failed/, quarantine_evicted/, or cancelled_*/archived_* subdirs.
  - Zero compute on <CONTROL_HOST>: only lightweight JSON checks + optional single-file
    `scp` of missing input_cif from work.
  - Atomic writes via tempfile + fsync + os.replace.
  - Fail-safe per job and per tick: logs concise UTC lines, never crashes loop.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_QUEUE_FILE = REPO_ROOT / "runs" / "gpu_queue.json"
DEFAULT_COLAB_QUEUE_DIR = REPO_ROOT / "runs" / "colab_md_queue"
DEFAULT_MIN_PENDING = 4
DEFAULT_BATCH_LIMIT = 4
EXPECTED_GATES_VERSION = "3.1.1"

TERMINAL_SUBDIRS = (
    "pending",
    "running",
    "done",
    "failed",
    "quarantine_evicted",
    "held_t0_fail",
)


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)


def _load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    return data if isinstance(data, dict) else {}


def _seen_job_ids(colab_queue_dir: Path) -> set[str]:
    seen: set[str] = set()
    subdirs = list(TERMINAL_SUBDIRS)
    for d in colab_queue_dir.iterdir() if colab_queue_dir.is_dir() else ():
        if d.is_dir() and d.name.startswith(("cancelled_", "archived_")):
            subdirs.append(d.name)
    for name in dict.fromkeys(subdirs):
        sub = colab_queue_dir / name
        if not sub.is_dir():
            continue
        for jp in sub.rglob("*.json"):
            seen.add(jp.stem)
            if name in ("pending", "running"):
                try:
                    rec = json.loads(jp.read_text(encoding="utf-8"))
                    if isinstance(rec, dict) and rec.get("job_id"):
                        seen.add(str(rec["job_id"]))
                except (OSError, ValueError):
                    pass
    return seen


def _count_pending(colab_queue_dir: Path) -> int:
    pend = colab_queue_dir / "pending"
    if not pend.is_dir():
        return 0
    return sum(1 for p in pend.iterdir() if p.is_file() and p.suffix == ".json")


def _ensure_input_cif(spec: dict[str, Any], *, dry_run: bool) -> tuple[bool, str]:
    lcif_raw = str(spec.get("input_cif") or "").strip()
    wcif_raw = str(spec.get("work_input_cif") or "").strip()
    if not lcif_raw:
        return False, "missing input_cif"
    lcif = Path(lcif_raw)
    if lcif.is_file() and lcif.stat().st_size > 0:
        return True, "local_ok"
    if not wcif_raw:
        return False, f"local input_cif missing and no work_input_cif: {lcif}"
    if dry_run:
        return True, f"dry_run_would_scp:{wcif_raw}"
    lcif.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(
        ["scp", "-q", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", f"work:{wcif_raw}", str(lcif)],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    if proc.returncode != 0 or not lcif.is_file() or lcif.stat().st_size == 0:
        return False, f"scp_failed rc={proc.returncode} err={proc.stderr.strip()[:200]}"
    return True, "scp_ok"


def _normalize_spec(spec: dict[str, Any], colab_queue_dir: Path) -> dict[str, Any]:
    out = dict(spec)
    jid = str(out["job_id"])
    if not out.get("output_dir"):
        out["output_dir"] = str(colab_queue_dir / "stage" / f"{jid}_out")
    if (
        out.get("md_mode") == "b1_apo"
        and int(out.get("replicate", 0) or 0) == 1
        and str(out.get("claim_run_tag", "")).endswith("_rep1")
    ):
        out["claim_run_tag"] = str(out["claim_run_tag"])[:-5]
    out.setdefault("created_utc", _utc_now())
    out.setdefault("status", "pending")
    return out


def _resolve_job_spec(entry: dict[str, Any]) -> dict[str, Any] | None:
    if isinstance(entry.get("spec"), dict):
        return dict(entry["spec"])
    if entry.get("spec_file"):
        sp = Path(str(entry["spec_file"]))
        if not sp.is_absolute():
            sp = REPO_ROOT / sp
        if sp.is_file():
            loaded = json.loads(sp.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                return loaded
        return None
    if entry.get("job_id") and entry.get("job_type"):
        return dict(entry)
    return None


def feed_once(
    *,
    queue_file: Path = DEFAULT_QUEUE_FILE,
    colab_queue_dir: Path = DEFAULT_COLAB_QUEUE_DIR,
    dry_run: bool = False,
) -> dict[str, Any]:
    ts = _utc_now()
    cfg = _load_json(queue_file)
    min_pending = int(cfg.get("min_pending_threshold", DEFAULT_MIN_PENDING))
    batch_limit = int(cfg.get("batch_enqueue_limit", DEFAULT_BATCH_LIMIT))
    speculative = bool(cfg.get("speculative_backfill", True))
    pending_before = _count_pending(colab_queue_dir)
    jobs = cfg.get("jobs") or []
    if not isinstance(jobs, list):
        return {
            "ts": ts,
            "ok": False,
            "error": f"invalid jobs list in {queue_file}",
            "pending_before": pending_before,
        }

    result: dict[str, Any] = {
        "ts": ts,
        "ok": True,
        "dry_run": dry_run,
        "speculative_backfill": speculative,
        "min_pending_threshold": min_pending,
        "pending_before": pending_before,
        "backlog_total": len(jobs),
        "enqueued": [],
        "skipped": [],
        "warnings": [],
    }

    if pending_before >= min_pending:
        result["action"] = "noop_queue_healthy"
        result["pending_after"] = pending_before
        return result

    need = max(0, min_pending - pending_before)
    cap = min(max(need, batch_limit), max(batch_limit, min_pending))
    seen = _seen_job_ids(colab_queue_dir)

    candidates: list[tuple[int, int, dict[str, Any], dict[str, Any]]] = []
    for idx, entry in enumerate(jobs):
        if not isinstance(entry, dict):
            continue
        if entry.get("enabled", True) is False:
            continue
        if entry.get("status") in ("enqueued", "done", "skipped_seen", "disabled"):
            continue
        if bool(entry.get("speculative", False)) and not speculative:
            continue
        spec = _resolve_job_spec(entry)
        if spec is None:
            result["warnings"].append(f"idx={idx}: unresolvable spec")
            continue
        jid = str(spec.get("job_id") or "").strip()
        jtype = str(spec.get("job_type") or "").strip()
        if not jid or jtype != "stage2_3_md":
            result["warnings"].append(f"idx={idx}: skipped invalid job_id={jid!r} job_type={jtype!r}")
            continue
        if jid in seen:
            result["skipped"].append(jid)
            if not dry_run:
                entry["status"] = "skipped_seen"
            continue
        prio = int(spec.get("priority_score", entry.get("priority_score", 200)) or 200)
        candidates.append((prio, idx, entry, spec))

    candidates.sort(key=lambda t: (-t[0], t[1]))
    pend_dir = colab_queue_dir / "pending"
    state_dirty = bool(result["skipped"]) and not dry_run

    for _prio, _idx, entry, raw_spec in candidates[:cap]:
        jid = str(raw_spec["job_id"])
        spec = _normalize_spec(raw_spec, colab_queue_dir)
        ok_cif, reason = _ensure_input_cif(spec, dry_run=dry_run)
        if not ok_cif:
            result["warnings"].append(f"{jid}: {reason}")
            continue
        if dry_run:
            result["enqueued"].append(jid)
        else:
            _atomic_write_json(pend_dir / f"{jid}.json", spec)
            entry["status"] = "enqueued"
            entry["enqueued_utc"] = ts
            result["enqueued"].append(jid)
            state_dirty = True
        seen.add(jid)

    if state_dirty and queue_file.is_file():
        cfg["updated_utc"] = ts
        _atomic_write_json(queue_file, cfg)

    result["pending_after"] = (
        pending_before + len(result["enqueued"]) if dry_run else _count_pending(colab_queue_dir)
    )
    if result["enqueued"]:
        result["action"] = "dry_run_would_enqueue" if dry_run else "enqueued"
    elif pending_before < min_pending:
        result["action"] = "backlog_empty_low_pending"
    else:
        result["action"] = "noop"
    return result


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--queue-file", type=Path, default=DEFAULT_QUEUE_FILE)
    ap.add_argument("--colab-queue-dir", type=Path, default=DEFAULT_COLAB_QUEUE_DIR)
    ap.add_argument("--poll-sec", type=float, default=60.0)
    ap.add_argument("--once", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    if args.once or args.dry_run:
        out = feed_once(
            queue_file=args.queue_file,
            colab_queue_dir=args.colab_queue_dir,
            dry_run=bool(args.dry_run),
        )
        print(json.dumps(out), flush=True)
        return 0 if out.get("ok") else 1

    while True:
        try:
            out = feed_once(
                queue_file=args.queue_file,
                colab_queue_dir=args.colab_queue_dir,
                dry_run=False,
            )
        except Exception as exc:
            out = {"ts": _utc_now(), "ok": False, "error": f"{type(exc).__name__}: {exc}"}
        print(json.dumps(out), flush=True)
        time.sleep(max(10.0, float(args.poll_sec)))


if __name__ == "__main__":
    raise SystemExit(main())
