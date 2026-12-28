#!/usr/bin/env python3
"""Main-owned zero-token blocking event listener across work, cloud (all GPUs), and Colab."""
from __future__ import annotations

import argparse
import json
import shlex
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

DEFAULT_POOL_STATUS = Path("<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/pool_status.json")
DEFAULT_ERROR_TOKENS = (
    "CUDA out of memory",
    "XlaRuntimeError",
    "RESOURCE_EXHAUSTED",
    "Traceback (most recent call last):",
)
BENIGN_POOL_ERRORS = ("pool_shortage", "503", "account_cap")

REMOTE_HOST_PROBE_PY = r"""
import glob, json, os, subprocess, time
from pathlib import Path

jobs = json.loads(os.environ["WATCH_JOBS_JSON"])
error_tokens = json.loads(os.environ["WATCH_ERROR_TOKENS_JSON"])

gpus = {}
try:
    out = subprocess.check_output(
        ["nvidia-smi", "--query-gpu=index,utilization.gpu,memory.used", "--format=csv,noheader,nounits"],
        text=True,
        stderr=subprocess.DEVNULL,
    )
    for line in out.splitlines():
        parts = [p.strip() for p in line.split(",")]
        if len(parts) == 3 and parts[0].isdigit():
            gpus[int(parts[0])] = {
                "util_pct": int(parts[1]) if parts[1].isdigit() else None,
                "mem_mib": int(parts[2]) if parts[2].isdigit() else None,
            }
except Exception:
    pass

job_states = []
now = time.time()
for j in jobs:
    pid = j["pid"]
    pid_alive = None
    if pid not in ("", "-"):
        rc = subprocess.run(["ps", "-p", str(pid)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
        pid_alive = (rc == 0)

    done_n = None
    if j["done_glob"] not in ("", "-"):
        done_n = len(glob.glob(j["done_glob"]))

    log_age_s = None
    matched_error = None
    log_path = j["log"]
    if log_path not in ("", "-"):
        p = Path(log_path)
        if p.exists():
            log_age_s = max(0.0, now - p.stat().st_mtime)
            try:
                lines = p.read_text(errors="ignore").splitlines()[-120:]
                tail = "\n".join(lines)
                for tok in error_tokens:
                    if tok in tail:
                        matched_error = tok
                        break
            except Exception:
                pass

    job_states.append({
        "name": j["name"],
        "host": j["host"],
        "gpu_sel": j["gpu_sel"],
        "pid": pid,
        "pid_alive": pid_alive,
        "done_n": done_n,
        "target_n": j["target_n"],
        "log_age_s": round(log_age_s, 1) if log_age_s is not None else None,
        "matched_error": matched_error,
    })

print(json.dumps({"gpus": gpus, "jobs": job_states}))
"""


@dataclass(frozen=True)
class WatchJob:
    name: str
    host: str
    gpu_sel: str | None
    pid: str
    log: str
    done_glob: str
    target_n: int


def parse_watch_job(spec: str) -> WatchJob:
    """Parse `name:host[@gpu_sel]:pid:log:done_glob:target_n`."""
    parts = spec.split(":", 5)
    if len(parts) != 6:
        raise ValueError(f"Invalid --watch-job spec {spec!r}; expected name:host[@gpu]:pid:log:done_glob:target_n")
    name, host_raw, pid, log, done_glob, target_raw = parts
    if "@" in host_raw:
        host, gpu_sel = host_raw.split("@", 1)
        if gpu_sel != "cpu" and not all(p.isdigit() for p in gpu_sel.split(",") if p):
            raise ValueError(f"Invalid gpu selector {gpu_sel!r} in {spec!r}")
    else:
        host, gpu_sel = host_raw, None
    if host not in ("work", "cloud", "<WORKSTATION>"):
        raise ValueError(f"Unsupported host {host!r} in --watch-job {spec!r}")
    return WatchJob(
        name=name,
        host=host,
        gpu_sel=gpu_sel,
        pid=pid or "-",
        log=log or "-",
        done_glob=done_glob or "-",
        target_n=int(target_raw),
    )


def _run_host_probe(host: str, jobs: list[WatchJob], error_tokens: tuple[str, ...]) -> dict[str, Any]:
    env_prefix = (
        f"WATCH_JOBS_JSON={shlex.quote(json.dumps([j.__dict__ for j in jobs]))} "
        f"WATCH_ERROR_TOKENS_JSON={shlex.quote(json.dumps(list(error_tokens)))}"
    )
    py_cmd = f"{env_prefix} python3 -c {shlex.quote(REMOTE_HOST_PROBE_PY)}"
    if host == "<WORKSTATION>":
        cmd = ["bash", "-lc", py_cmd]
    elif host == "work":
        cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", "work", py_cmd]
    elif host == "cloud":
        cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", "work", f"ssh -o BatchMode=yes cloud {shlex.quote(py_cmd)}"]
    else:
        raise ValueError(f"Unsupported host: {host}")

    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=35)
    except subprocess.TimeoutExpired:
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=35)
        except subprocess.TimeoutExpired as exc:
            return {"probe_error": f"timeout after retry ({exc.timeout}s)", "gpus": {}, "jobs": []}
    if res.returncode != 0:
        return {"probe_error": res.stderr.strip() or f"rc={res.returncode}", "gpus": {}, "jobs": []}
    return json.loads(res.stdout.strip().splitlines()[-1])


def _probe_colab(pool_status_path: Path, systemd_unit: str) -> dict[str, Any]:
    out: dict[str, Any] = {"unit": systemd_unit, "unit_active": None, "pool_status": None}
    rc = subprocess.run(
        ["systemctl", "--user", "is-active", systemd_unit],
        capture_output=True,
        text=True,
        timeout=10,
    )
    out["unit_active"] = rc.stdout.strip() == "active"
    if pool_status_path.exists():
        try:
            out["pool_status"] = json.loads(pool_status_path.read_text(encoding="utf-8"))
        except Exception as exc:
            out["pool_status_error"] = str(exc)
    return out


def _selected_gpus_idle(gpus: dict[Any, dict[str, Any]], gpu_sel: str | None) -> bool:
    if gpu_sel == "cpu":
        return True
    if not gpus:
        return False
    norm = {str(k): v for k, v in gpus.items()}
    if gpu_sel is None:
        return all((g.get("util_pct") or 0) < 10 for g in norm.values())
    sel_ids = [s.strip() for s in gpu_sel.split(",") if s.strip()]
    return bool(sel_ids) and all((norm.get(gid, {}).get("util_pct") or 0) < 10 for gid in sel_ids)


def evaluate_events(
    host_probes: dict[str, dict[str, Any]],
    colab_state: dict[str, Any] | None,
    stall_s: float,
) -> list[dict[str, Any]]:
    """Evaluate deterministic fleet events from host GPU/job probes and Colab pool state."""
    events: list[dict[str, Any]] = []
    for host, data in host_probes.items():
        if data.get("probe_error"):
            events.append({"type": "PROBE_ERROR", "host": host, "detail": data["probe_error"]})
            continue
        gpus = data.get("gpus", {})

        for j in data.get("jobs", []):
            name = j["name"]
            done_n = j.get("done_n")
            target_n = j.get("target_n", 0)
            pid_alive = j.get("pid_alive")
            log_age_s = j.get("log_age_s")
            matched_error = j.get("matched_error")
            gpu_sel = j.get("gpu_sel")

            if matched_error:
                events.append({"type": "JOB_ERROR", "host": host, "job": name, "token": matched_error})
            if target_n > 0 and done_n is not None and done_n >= target_n:
                events.append({"type": "JOB_DONE", "host": host, "job": name, "done_n": done_n, "target_n": target_n})
            elif pid_alive is False:
                if target_n > 0 and done_n is not None and done_n < target_n:
                    events.append({"type": "JOB_FAIL", "host": host, "job": name, "done_n": done_n, "target_n": target_n})
                elif target_n == 0 and not matched_error:
                    events.append({"type": "JOB_DONE", "host": host, "job": name, "pid": j.get("pid")})
            if pid_alive is True and log_age_s is not None and log_age_s > stall_s and _selected_gpus_idle(gpus, gpu_sel):
                events.append({"type": "JOB_STUCK", "host": host, "job": name, "log_age_s": log_age_s, "gpu_sel": gpu_sel})

    if colab_state is not None:
        ps = colab_state.get("pool_status") or {}
        qc = ps.get("queue_counts") or {}
        pending = int(qc.get("pending", 0) or 0)
        running = int(qc.get("running", 0) or 0)
        failed = int(qc.get("failed", 0) or 0)
        active_slots = ps.get("active_slots") or []
        last_err = str(ps.get("last_alloc_error") or "")

        if failed > 0:
            events.append({"type": "COLAB_FAILED", "failed": failed})
        if not colab_state.get("unit_active", True) and (pending + running) > 0:
            events.append({"type": "COLAB_DOWN", "unit": colab_state.get("unit"), "pending": pending, "running": running})
        elif pending > 0 and len(active_slots) == 0 and last_err and not any(tok in last_err for tok in BENIGN_POOL_ERRORS):
            events.append({"type": "COLAB_ALLOC_ERROR", "pending": pending, "last_alloc_error": last_err})
    return events


def _event_key(ev: dict[str, Any]) -> str:
    return "|".join(str(ev.get(k, "")) for k in ("type", "host", "job", "unit", "token"))


def dedup_events(events: list[dict[str, Any]], state_file: Path | None) -> list[dict[str, Any]]:
    if state_file is None:
        return events
    seen: set[str] = set()
    if state_file.exists():
        try:
            seen = set(json.loads(state_file.read_text(encoding="utf-8")).get("emitted", []))
        except Exception:
            seen = set()
    fresh = [ev for ev in events if _event_key(ev) not in seen]
    if fresh:
        seen.update(_event_key(ev) for ev in fresh)
        state_file.parent.mkdir(parents=True, exist_ok=True)
        state_file.write_text(json.dumps({"emitted": sorted(seen)}, indent=2) + "\n", encoding="utf-8")
    return fresh


def poll_once(
    jobs: list[WatchJob],
    hosts: tuple[str, ...],
    error_tokens: tuple[str, ...],
    stall_s: float,
    pool_status_path: Path,
    systemd_unit: str,
    check_colab: bool,
    state_file: Path | None = None,
) -> dict[str, Any]:
    host_probes: dict[str, dict[str, Any]] = {}
    for h in hosts:
        h_jobs = [j for j in jobs if j.host == h]
        host_probes[h] = _run_host_probe(h, h_jobs, error_tokens)
    colab_state = _probe_colab(pool_status_path, systemd_unit) if check_colab else None
    events = evaluate_events(host_probes, colab_state, stall_s=stall_s)
    if state_file is not None:
        events = dedup_events(events, state_file)
    return {"timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "hosts": host_probes, "colab": colab_state, "events": events}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--poll-s", type=int, default=60)
    ap.add_argument("--stall-s", type=float, default=900.0)
    ap.add_argument("--once", action="store_true", help="Run a single probe and exit 0")
    ap.add_argument("--hosts", nargs="+", default=["work", "cloud"])
    ap.add_argument("--watch-job", action="append", default=[], help="name:host[@gpu_sel]:pid:log:done_glob:target_n")
    ap.add_argument("--error-tokens", default=",".join(DEFAULT_ERROR_TOKENS))
    ap.add_argument("--pool-status", type=Path, default=DEFAULT_POOL_STATUS)
    ap.add_argument("--systemd-unit", default="pt-option1-colab-pool.service")
    ap.add_argument("--check-colab", action="store_true")
    ap.add_argument("--state-file", type=Path, default=None, help="Optional JSON state file for one-time event deduplication")
    args = ap.parse_args()

    jobs = [parse_watch_job(s) for s in args.watch_job]
    hosts = tuple(dict.fromkeys([*args.hosts, *(j.host for j in jobs)]))
    error_tokens = tuple(t.strip() for t in args.error_tokens.split(",") if t.strip())

    while True:
        snap = poll_once(
            jobs=jobs,
            hosts=hosts,
            error_tokens=error_tokens,
            stall_s=args.stall_s,
            pool_status_path=args.pool_status,
            systemd_unit=args.systemd_unit,
            check_colab=args.check_colab,
            state_file=args.state_file,
        )
        if args.once or snap["events"]:
            print(json.dumps(snap, indent=2), flush=True)
            return 0
        time.sleep(args.poll_s)


if __name__ == "__main__":
    raise SystemExit(main())
