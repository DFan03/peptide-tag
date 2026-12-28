#!/usr/bin/env python3
"""Zero-token passive GPU event-listener for Round-2 calibration jobs.

Polls work:0 (A100 80GB), cloud:0 (RTX 4090), and cloud:1 (RTX 4090) every 90s
via lightweight SSH commands (never touching cloud:2,3). Stays completely silent
while healthy/running and exits with a JSON event summary ONLY when a milestone
completes or a failure/crash/stall occurs.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

POLL_INTERVAL_S = 90
IDLE_LIMIT_S = 600  # > 10 min
SSH_TIMEOUT_S = 20
MAX_CONSECUTIVE_SSH_ERR = 3
DEFAULT_STATE_FILE = Path("/tmp/r2_watcher_state.json")

WORK_WRAPPER_PID = 569774
CLOUD0_WRAPPER_PID = 1394402
CLOUD1_WRAPPER_PID = 1550441

WORK_LOG = "<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40B_codesign/pilot40B.log"
CLOUD0_LOG = "<DATA_ROOT>/peptide_tag/r2_md/gpu0_v21.log"
CLOUD1_LOG = "<DATA_ROOT>/peptide_tag/r2_md/gpu1_v21_resume.log"

ERROR_REGEX = r"Traceback|RuntimeError|CUDA out of memory"

WORK_REMOTE_SCRIPT = r"""
python3 - <<'PY'
import glob, json, os, re, subprocess

def run(cmd):
    return subprocess.run(cmd, shell=True, text=True, capture_output=True)

pid_alive = run("ps -p 569774 -o pid= >/dev/null 2>&1").returncode == 0
children = run("pgrep -P 569774").stdout.split()
pt_pids = run("pgrep -f '<DATA_ROOT>/peptide_tag/.*\\.py'").stdout.split()
gpu_out = run("nvidia-smi --id=0 --query-gpu=utilization.gpu,memory.used --format=csv,noheader,nounits").stdout.strip()
gpu_util = None
gpu_mem = None
if gpu_out:
    parts = [p.strip() for p in gpu_out.split(",")]
    if len(parts) >= 2 and parts[0].isdigit():
        gpu_util = int(parts[0])
        gpu_mem = parts[1]

done_pilot40B_af3 = os.path.exists("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40B_codesign/.done_pilot40B_af3")

log_path = "<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40B_codesign/pilot40B.log"
tail_lines = []
err_hits = []
if os.path.exists(log_path):
    with open(log_path, "rb") as f:
        f.seek(0, os.SEEK_END)
        sz = f.tell()
        f.seek(max(0, sz - 8192))
        raw = f.read().decode("utf-8", errors="replace")
    lines = [ln.strip() for chunk in raw.splitlines() for ln in chunk.split("\r") if ln.strip()]
    tail_lines = lines[-10:]
    g = run(f"grep -nE 'Traceback|RuntimeError|CUDA out of memory' {log_path} | tail -n 5")
    err_hits = [ln for ln in g.stdout.splitlines() if ln.strip()]

print(json.dumps({
    "pid_alive": pid_alive,
    "child_count": len(children),
    "pt_py_count": len(pt_pids),
    "gpu_util": gpu_util,
    "gpu_mem_mib": gpu_mem,
    "done_pilot40B_af3": done_pilot40B_af3,
    "err_hits": err_hits,
    "tail": tail_lines,
}))
PY
"""

CLOUD_REMOTE_SCRIPT = r"""
python3 - <<'PY'
import glob, json, os, subprocess

def run(cmd):
    return subprocess.run(cmd, shell=True, text=True, capture_output=True)

def check_pid(pid):
    alive = run(f"ps -p {pid} -o pid= >/dev/null 2>&1").returncode == 0
    children = run(f"pgrep -P {pid}").stdout.split()
    return alive, len(children)

p0_alive, p0_children = check_pid(1394402)
p1_alive, p1_children = check_pid(1550441)

gpu_out = run("nvidia-smi --id=0,1 --query-gpu=index,utilization.gpu,memory.used --format=csv,noheader,nounits").stdout.strip()
gpus = {}
for line in gpu_out.splitlines():
    parts = [p.strip() for p in line.split(",")]
    if len(parts) >= 3 and parts[0].isdigit():
        gpus[parts[0]] = {
            "util": int(parts[1]) if parts[1].isdigit() else None,
            "mem_mib": parts[2],
        }

pt_cmd = run("ps -eo pid,args | grep -E 'peptide_tag/.*\\.py' | grep -v grep").stdout.strip()
pt_procs = [ln.strip() for ln in pt_cmd.splitlines() if ln.strip()]

done_chai1 = os.path.exists("<DATA_ROOT>/peptide_tag/r2_chai1/.done_chai1_r2")
done_gpu0 = (
    os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo/.done_gpu0_v21")
    or os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/.done_gpu0_v21")
)
done_gpu1 = (
    os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/.done_gpu1_v21")
    or os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/.done_gpu1_v21")
)

ti_done = sorted(
    glob.glob("<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/*/.done_ti_*")
    + glob.glob("<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/.done_ti_*")
    + glob.glob("<DATA_ROOT>/peptide_tag/r2_md/*/.done_ti_*")
    + glob.glob("<DATA_ROOT>/peptide_tag/r2_md/.done_ti_*")
)
mc4h_done = sorted(
    glob.glob("<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/*mc_4h*/.done*")
    + glob.glob("<DATA_ROOT>/peptide_tag/r2_md/*mc_4h*/.done*")
)

def read_log(log_path):
    tail_lines = []
    err_hits = []
    if os.path.exists(log_path):
        with open(log_path, "rb") as f:
            f.seek(0, os.SEEK_END)
            sz = f.tell()
            f.seek(max(0, sz - 8192))
            raw = f.read().decode("utf-8", errors="replace")
        lines = [ln.strip() for chunk in raw.splitlines() for ln in chunk.split("\r") if ln.strip()]
        tail_lines = lines[-10:]
        g = run(f"grep -nE 'Traceback|RuntimeError|CUDA out of memory' {log_path} | tail -n 5")
        err_hits = [ln for ln in g.stdout.splitlines() if ln.strip()]
    return tail_lines, err_hits

t0, e0 = read_log("<DATA_ROOT>/peptide_tag/r2_md/gpu0_v21.log")
t1, e1 = read_log("<DATA_ROOT>/peptide_tag/r2_md/gpu1_v21_resume.log")

print(json.dumps({
    "gpu0_pid_alive": p0_alive,
    "gpu0_child_count": p0_children,
    "gpu1_pid_alive": p1_alive,
    "gpu1_child_count": p1_children,
    "gpus": gpus,
    "pt_procs": pt_procs,
    "done_chai1": done_chai1,
    "done_gpu0": done_gpu0,
    "done_gpu1": done_gpu1,
    "ti_4mli_4h_done": ti_done,
    "mc_4h_done": mc4h_done,
    "gpu0_err_hits": e0,
    "gpu1_err_hits": e1,
    "gpu0_tail": t0,
    "gpu1_tail": t1,
}))
PY
"""


def run_ssh_json(cmd: list[str], script: str) -> dict[str, Any]:
    proc = subprocess.run(
        cmd,
        input=script,
        text=True,
        capture_output=True,
        timeout=SSH_TIMEOUT_S + 10,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"ssh rc={proc.returncode}: {proc.stderr.strip() or proc.stdout.strip()}")
    out = proc.stdout.strip().splitlines()
    if not out:
        raise RuntimeError("empty ssh output")
    return json.loads(out[-1])


def load_state(path: Path) -> dict[str, Any]:
    if path.exists():
        try:
            return json.loads(path.read_text())
        except Exception:
            pass
    return {"reported_milestones": []}


def save_state(path: Path, state: dict[str, Any]) -> None:
    path.write_text(json.dumps(state, indent=2) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description="Zero-token Round-2 GPU event listener")
    parser.add_argument("--interval", type=int, default=POLL_INTERVAL_S)
    parser.add_argument("--idle-limit", type=int, default=IDLE_LIMIT_S)
    parser.add_argument("--state-file", type=Path, default=DEFAULT_STATE_FILE)
    parser.add_argument("--reset-state", action="store_true")
    parser.add_argument("--once", action="store_true", help="Run a single poll cycle (for dry verification)")
    args = parser.parse_args()

    if args.reset_state and args.state_file.exists():
        args.state_file.unlink()

    state = load_state(args.state_file)
    reported: set[str] = set(state.get("reported_milestones", []))

    idle_since: dict[str, float | None] = {"work:0": None, "cloud:0": None, "cloud:1": None}
    ssh_errs: dict[str, int] = {"work": 0, "cloud": 0}

    while True:
        now = time.time()
        ts_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now))

        work_data: dict[str, Any] | None = None
        cloud_data: dict[str, Any] | None = None
        failures: list[dict[str, Any]] = []
        milestones: list[dict[str, Any]] = []

        try:
            work_data = run_ssh_json(
                ["ssh", "-o", f"ConnectTimeout={SSH_TIMEOUT_S}", "-o", "BatchMode=yes", "work", "bash -s"],
                WORK_REMOTE_SCRIPT,
            )
            ssh_errs["work"] = 0
        except Exception as exc:
            ssh_errs["work"] += 1
            if ssh_errs["work"] >= MAX_CONSECUTIVE_SSH_ERR:
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "work:0",
                    "reason": f"ssh_work_failed_{ssh_errs['work']}x: {exc}",
                })

        try:
            cloud_data = run_ssh_json(
                [
                    "ssh", "-o", f"ConnectTimeout={SSH_TIMEOUT_S}", "-o", "BatchMode=yes", "work",
                    f"ssh -o ConnectTimeout={SSH_TIMEOUT_S} -o BatchMode=yes cloud 'bash -s'",
                ],
                CLOUD_REMOTE_SCRIPT,
            )
            ssh_errs["cloud"] = 0
        except Exception as exc:
            ssh_errs["cloud"] += 1
            if ssh_errs["cloud"] >= MAX_CONSECUTIVE_SSH_ERR:
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "cloud:0,1",
                    "reason": f"ssh_cloud_failed_{ssh_errs['cloud']}x: {exc}",
                })

        # Evaluate work:0 (Pilot-40B Joint Tag+Catcher Co-Design AF3 Validation)
        if work_data is not None:
            if work_data.get("done_pilot40B_af3") and "MILESTONE_PILOT40B_AF3_DONE" not in reported:
                milestones.append({
                    "event": "MILESTONE_PILOT40B_AF3_DONE",
                    "target": "work:0",
                    "marker": "<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40B_codesign/.done_pilot40B_af3",
                    "tail": work_data.get("tail", []),
                })
            if work_data.get("err_hits"):
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "work:0",
                    "reason": "error_pattern_in_log",
                    "err_hits": work_data["err_hits"],
                    "tail": work_data.get("tail", []),
                })
            if not work_data.get("done_pilot40B_af3") and not work_data.get("pid_alive"):
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "work:0",
                    "reason": f"wrapper_pid_{WORK_WRAPPER_PID}_disappeared_before_done",
                    "tail": work_data.get("tail", []),
                })
            is_work_idle = (
                not work_data.get("done_pilot40B_af3")
                and work_data.get("gpu_util") == 0
                and (work_data.get("pt_py_count", 0) == 0 or work_data.get("child_count", 0) == 0)
            )
            if is_work_idle:
                if idle_since["work:0"] is None:
                    idle_since["work:0"] = now
                elif now - idle_since["work:0"] > args.idle_limit:
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "work:0",
                        "reason": f"gpu_0_idle_{int(now - idle_since['work:0'])}s_with_zero_active_jobs",
                        "tail": work_data.get("tail", []),
                    })
            else:
                idle_since["work:0"] = None

        # Evaluate cloud:0 and cloud:1
        if cloud_data is not None:
            if cloud_data.get("done_chai1") and "MILESTONE_CHAI1_DONE" not in reported:
                milestones.append({
                    "event": "MILESTONE_CHAI1_DONE",
                    "target": "cloud:0",
                    "marker": "<DATA_ROOT>/peptide_tag/r2_chai1/.done_chai1_r2",
                    "tail": cloud_data.get("gpu0_tail", []),
                })
            if cloud_data.get("done_gpu0") and "MILESTONE_CLOUD_MD_DONE:gpu0" not in reported:
                milestones.append({
                    "event": "MILESTONE_CLOUD_MD_DONE",
                    "state_key": "MILESTONE_CLOUD_MD_DONE:gpu0",
                    "target": "cloud:0",
                    "marker": "<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo/.done_gpu0_v21",
                    "tail": cloud_data.get("gpu0_tail", []),
                })
            if cloud_data.get("ti_4mli_4h_done") and "MILESTONE_CLOUD_MD_DONE:ti_4mli_4h" not in reported:
                milestones.append({
                    "event": "MILESTONE_CLOUD_MD_DONE",
                    "state_key": "MILESTONE_CLOUD_MD_DONE:ti_4mli_4h",
                    "target": "cloud:1",
                    "marker": cloud_data["ti_4mli_4h_done"][0],
                    "tail": cloud_data.get("gpu1_tail", []),
                })
            if cloud_data.get("mc_4h_done") and "MILESTONE_CLOUD_MD_DONE:mc_4h" not in reported:
                milestones.append({
                    "event": "MILESTONE_CLOUD_MD_DONE",
                    "state_key": "MILESTONE_CLOUD_MD_DONE:mc_4h",
                    "target": "cloud:1",
                    "marker": cloud_data["mc_4h_done"][0],
                    "tail": cloud_data.get("gpu1_tail", []),
                })
            if cloud_data.get("done_gpu1") and "MILESTONE_CLOUD_MD_DONE:gpu1" not in reported:
                milestones.append({
                    "event": "MILESTONE_CLOUD_MD_DONE",
                    "state_key": "MILESTONE_CLOUD_MD_DONE:gpu1",
                    "target": "cloud:1",
                    "marker": "<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/.done_gpu1_v21",
                    "tail": cloud_data.get("gpu1_tail", []),
                })

            if cloud_data.get("gpu0_err_hits"):
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "cloud:0",
                    "reason": "error_pattern_in_log",
                    "err_hits": cloud_data["gpu0_err_hits"],
                    "tail": cloud_data.get("gpu0_tail", []),
                })
            if cloud_data.get("gpu1_err_hits"):
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "cloud:1",
                    "reason": "error_pattern_in_log",
                    "err_hits": cloud_data["gpu1_err_hits"],
                    "tail": cloud_data.get("gpu1_tail", []),
                })

            if not cloud_data.get("done_gpu0") and not cloud_data.get("gpu0_pid_alive"):
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "cloud:0",
                    "reason": f"wrapper_pid_{CLOUD0_WRAPPER_PID}_disappeared_before_done",
                    "tail": cloud_data.get("gpu0_tail", []),
                })
            if not cloud_data.get("done_gpu1") and not cloud_data.get("gpu1_pid_alive"):
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "cloud:1",
                    "reason": f"wrapper_pid_{CLOUD1_WRAPPER_PID}_disappeared_before_done",
                    "tail": cloud_data.get("gpu1_tail", []),
                })

            gpus = cloud_data.get("gpus", {})
            g0_util = gpus.get("0", {}).get("util")
            g1_util = gpus.get("1", {}).get("util")
            pt_procs = cloud_data.get("pt_procs", [])
            has_g0_proc = any(("run_chai1_controls_r2.py" in p or "--gpu-index 0" in p) for p in pt_procs)
            has_g1_proc = any("--gpu-index 1" in p for p in pt_procs)

            if not cloud_data.get("done_gpu0") and g0_util == 0 and (not has_g0_proc or cloud_data.get("gpu0_child_count", 0) == 0):
                if idle_since["cloud:0"] is None:
                    idle_since["cloud:0"] = now
                elif now - idle_since["cloud:0"] > args.idle_limit:
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:0",
                        "reason": f"gpu_0_idle_{int(now - idle_since['cloud:0'])}s_with_zero_active_jobs",
                        "tail": cloud_data.get("gpu0_tail", []),
                    })
            else:
                idle_since["cloud:0"] = None

            if not cloud_data.get("done_gpu1") and g1_util == 0 and (not has_g1_proc or cloud_data.get("gpu1_child_count", 0) == 0):
                if idle_since["cloud:1"] is None:
                    idle_since["cloud:1"] = now
                elif now - idle_since["cloud:1"] > args.idle_limit:
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:1",
                        "reason": f"gpu_1_idle_{int(now - idle_since['cloud:1'])}s_with_zero_active_jobs",
                        "tail": cloud_data.get("gpu1_tail", []),
                    })
            else:
                idle_since["cloud:1"] = None

        if failures or milestones:
            for m in milestones:
                reported.add(m.get("state_key", m["event"]))
            save_state(args.state_file, {"reported_milestones": sorted(reported), "last_event_utc": ts_utc})

            primary_event = "FAIL_OR_CRASH" if failures else milestones[0]["event"]
            payload = {
                "timestamp_utc": ts_utc,
                "event": primary_event,
                "failures": failures,
                "milestones": milestones,
                "snapshot": {
                    "work_0": None if work_data is None else {
                        "pid_alive": work_data["pid_alive"],
                        "gpu_util": work_data["gpu_util"],
                        "gpu_mem_mib": work_data["gpu_mem_mib"],
                        "done_pilot40B_af3": work_data["done_pilot40B_af3"],
                    },
                    "cloud_0": None if cloud_data is None else {
                        "pid_alive": cloud_data["gpu0_pid_alive"],
                        "gpu": cloud_data["gpus"].get("0"),
                        "done_chai1": cloud_data["done_chai1"],
                        "done_gpu0": cloud_data["done_gpu0"],
                    },
                    "cloud_1": None if cloud_data is None else {
                        "pid_alive": cloud_data["gpu1_pid_alive"],
                        "gpu": cloud_data["gpus"].get("1"),
                        "ti_4mli_4h_done": cloud_data["ti_4mli_4h_done"],
                        "mc_4h_done": cloud_data["mc_4h_done"],
                        "done_gpu1": cloud_data["done_gpu1"],
                    },
                },
            }
            print(json.dumps(payload, indent=2), flush=True)
            return 1 if failures else 0

        if args.once:
            print(json.dumps({
                "timestamp_utc": ts_utc,
                "event": "HEALTHY_NO_EVENT",
                "work_0": work_data,
                "cloud_01": cloud_data,
            }, indent=2), flush=True)
            return 0

        time.sleep(args.interval)


if __name__ == "__main__":
    sys.exit(main())
