#!/usr/bin/env python3
"""Zero-token passive GPU event-listener for Wave-4 + Cloud GPUs (cloud:0, cloud:1).

Polls work:0 (A100 80GB), cloud:0 (RTX 4090), and cloud:1 (RTX 4090) every 60s
via lightweight SSH commands (never touching cloud:2,3). Stays completely silent
while healthy/running and exits with a JSON event summary ONLY when a milestone
completes or a failure/crash/stall occurs.
"""

from __future__ import annotations

import argparse
import glob
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

POLL_INTERVAL_S = 60
IDLE_LIMIT_S = 900  # > 15 min
SSH_TIMEOUT_S = 20
MAX_CONSECUTIVE_SSH_ERR = 3
DEFAULT_STATE_FILE = Path("/tmp/wave4_watcher_state.json")

WORK_WRAPPER_PID = 42953
CLOUD0_WRAPPER_PID = 2352948
CLOUD0_CHAIN_WRAPPER_PID = 2393589
CLOUD1_WRAPPER_PID = 2359994

WORK_LOG = "<DATA_ROOT>/peptide_tag/final_verification/final_verification_p1b.log"
CLOUD0_LOG = "<DATA_ROOT>/peptide_tag/r2_md/gpu0_wave5b_cat.log"
CLOUD0_CHAIN_LOG = "<DATA_ROOT>/peptide_tag/r2_md/gpu0_wave5c_chain.log"
CLOUD1_LOG = "<DATA_ROOT>/peptide_tag/r2_md/gpu1_wave5_cat_r2.log"

WORK_REMOTE_SCRIPT = r"""
python3 - <<'PY'
import json, os, subprocess

def run(cmd):
    return subprocess.run(cmd, shell=True, text=True, capture_output=True)

pid_alive = run("ps -p 42953 -o pid= >/dev/null 2>&1").returncode == 0
children = run("pgrep -P 42953").stdout.split()
pt_pids = run("pgrep -f '<DATA_ROOT>/peptide_tag/.*\\.py'").stdout.split()
gpu_out = run("nvidia-smi --id=0 --query-gpu=utilization.gpu,memory.used --format=csv,noheader,nounits").stdout.strip()
gpu_util = None
gpu_mem = None
if gpu_out:
    parts = [p.strip() for p in gpu_out.split(",")]
    if len(parts) >= 2 and parts[0].isdigit():
        gpu_util = int(parts[0])
        gpu_mem = parts[1]

done_p2_igg_cys = os.path.exists("<DATA_ROOT>/peptide_tag/final_verification/p2_igg_cys/.done_p2_igg_cys")
done_final_verification = os.path.exists("<DATA_ROOT>/peptide_tag/final_verification/.done_final_verification")

log_path = "<DATA_ROOT>/peptide_tag/final_verification/final_verification_p1b.log"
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
    g = run(f"grep -nE 'Traceback|AssertionError|CUDA out of memory' {log_path} | tail -n 5")
    err_hits = [ln for ln in g.stdout.splitlines() if ln.strip()]

print(json.dumps({
    "pid_alive": pid_alive,
    "child_count": len(children),
    "pt_py_count": len(pt_pids),
    "gpu_util": gpu_util,
    "gpu_mem_mib": gpu_mem,
    "done_p2_igg_cys": done_p2_igg_cys,
    "done_final_verification": done_final_verification,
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

p0_alive, p0_children = check_pid(2352948)
p0_chain_alive, p0_chain_children = check_pid(2393589)
p1_alive, p1_children = check_pid(2359994)

gpu_out = run("nvidia-smi --id=0,1 --query-gpu=index,utilization.gpu,memory.used --format=csv,noheader,nounits").stdout.strip()
gpus = {}
for line in gpu_out.splitlines():
    parts = [p.strip() for p in line.split(",")]
    if len(parts) >= 3 and parts[0].isdigit():
        gpus[parts[0]] = {
            "util": int(parts[1]) if parts[1].isdigit() else None,
            "mem_mib": parts[2],
        }

done_gpu0_wave5b_cat = (
    os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_md/.done_gpu0_wave5b_cat")
    or os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/.done_gpu0_wave5b_cat")
)
done_gpu0_wave5c_chain = (
    os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/wave5c_chain_md/.done_gpu0_wave5c_chain")
    or os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/.done_gpu0_wave5c_chain")
)
done_gpu1_wave5_cat = (
    os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_md/.done_gpu1_wave5_cat")
    or os.path.exists("<DATA_ROOT>/peptide_tag/r2_md/.done_gpu1_wave5_cat")
)

ti_spy003_hits = sorted(
    glob.glob("<DATA_ROOT>/peptide_tag/r2_md/gpu0_wave2/.done_ti_spy003_4h_r1")
    + glob.glob("<DATA_ROOT>/peptide_tag/r2_md/.done_ti_spy003_4h_r1")
)

def read_log(log_path, min_err_line=0):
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
        g = run(f"grep -nE 'Traceback|AssertionError|CUDA out of memory' {log_path} | tail -n 10")
        for ln in g.stdout.splitlines():
            ln = ln.strip()
            if not ln:
                continue
            try:
                lnum = int(ln.split(":", 1)[0])
            except ValueError:
                lnum = min_err_line + 1
            if lnum > min_err_line:
                err_hits.append(ln)
    return tail_lines, err_hits

t0, e0 = read_log("<DATA_ROOT>/peptide_tag/r2_md/gpu0_wave5b_cat.log", min_err_line=0)
t0_chain, e0_chain = read_log("<DATA_ROOT>/peptide_tag/r2_md/gpu0_wave5c_chain.log", min_err_line=0)
t1, e1 = read_log("<DATA_ROOT>/peptide_tag/r2_md/gpu1_wave5_cat_r2.log", min_err_line=0)

print(json.dumps({
    "gpu0_pid_alive": p0_alive,
    "gpu0_child_count": p0_children,
    "gpu0_chain_pid_alive": p0_chain_alive,
    "gpu0_chain_child_count": p0_chain_children,
    "gpu1_pid_alive": p1_alive,
    "gpu1_child_count": p1_children,
    "gpus": gpus,
    "done_gpu0_wave5b_cat": done_gpu0_wave5b_cat,
    "done_gpu0_wave5c_chain": done_gpu0_wave5c_chain,
    "done_gpu1_wave5_cat": done_gpu1_wave5_cat,
    "ti_spy003_hits": ti_spy003_hits,
    "gpu0_err_hits": e0,
    "gpu0_chain_err_hits": e0_chain,
    "gpu1_err_hits": e1,
    "gpu0_tail": t0,
    "gpu0_chain_tail": t0_chain,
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
    parser = argparse.ArgumentParser(description="Zero-token Wave-4 + Cloud GPU event listener")
    parser.add_argument("--interval", type=int, default=POLL_INTERVAL_S)
    parser.add_argument("--idle-limit", type=int, default=IDLE_LIMIT_S)
    parser.add_argument("--state-file", type=Path, default=DEFAULT_STATE_FILE)
    parser.add_argument("--reset-state", action="store_true")
    parser.add_argument("--skip-work", action="store_true", help="Pause work:0 monitoring (monitor cloud:0,1 only)")
    parser.add_argument("--skip-cloud0", action="store_true", help="Pause cloud:0 monitoring while reloading")
    parser.add_argument("--skip-cloud1", action="store_true", help="Pause cloud:1 monitoring while reloading")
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

        if not args.skip_work:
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

        # Evaluate work:0 (Final Verification: p2_igg_cys + full DFT QM/MM)
        if work_data is not None:
            if work_data.get("done_p2_igg_cys") and "MILESTONE_P2_IGG_CYS_DONE" not in reported:
                milestones.append({
                    "event": "MILESTONE_P2_IGG_CYS_DONE",
                    "target": "work:0",
                    "marker": "<DATA_ROOT>/peptide_tag/final_verification/p2_igg_cys/.done_p2_igg_cys",
                    "tail": work_data.get("tail", []),
                })
            if work_data.get("done_final_verification") and "MILESTONE_FINAL_VERIFICATION_DONE" not in reported:
                milestones.append({
                    "event": "MILESTONE_FINAL_VERIFICATION_DONE",
                    "target": "work:0",
                    "marker": "<DATA_ROOT>/peptide_tag/final_verification/.done_final_verification",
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
            if not work_data.get("done_final_verification") and not work_data.get("pid_alive"):
                failures.append({
                    "type": "FAIL_OR_CRASH",
                    "target": "work:0",
                    "reason": f"wrapper_pid_{WORK_WRAPPER_PID}_disappeared_before_done",
                    "tail": work_data.get("tail", []),
                })
            # Stage 1a runs CPU xtb for ~15 min before GPU4PySCF hits GPU 0:
            # NEVER flag GPU-0 idle while wrapper PID 3975370 is alive.
            is_work_idle = (
                not work_data.get("done_final_verification")
                and not work_data.get("pid_alive")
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
            if not args.skip_cloud0:
                if cloud_data.get("done_gpu0_wave5b_cat") and "MILESTONE_CLOUD_GPU0_WAVE5B_CAT_DONE" not in reported:
                    milestones.append({
                        "event": "MILESTONE_CLOUD_GPU0_WAVE5B_CAT_DONE",
                        "target": "cloud:0",
                        "marker": "<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_md/.done_gpu0_wave5b_cat",
                        "tail": cloud_data.get("gpu0_tail", []),
                    })
                if cloud_data.get("done_gpu0_wave5c_chain") and "MILESTONE_CLOUD_GPU0_WAVE5C_CHAIN_DONE" not in reported:
                    milestones.append({
                        "event": "MILESTONE_CLOUD_GPU0_WAVE5C_CHAIN_DONE",
                        "target": "cloud:0",
                        "marker": "<DATA_ROOT>/peptide_tag/r2_md/.done_gpu0_wave5c_chain",
                        "tail": cloud_data.get("gpu0_chain_tail", []) or cloud_data.get("gpu0_tail", []),
                    })
                if cloud_data.get("gpu0_err_hits"):
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:0",
                        "reason": "error_pattern_in_log",
                        "err_hits": cloud_data["gpu0_err_hits"],
                        "tail": cloud_data.get("gpu0_tail", []),
                    })
                if cloud_data.get("gpu0_chain_err_hits"):
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:0",
                        "reason": "error_pattern_in_chain_log",
                        "err_hits": cloud_data["gpu0_chain_err_hits"],
                        "tail": cloud_data.get("gpu0_chain_tail", []),
                    })
                if not cloud_data.get("done_gpu0_wave5b_cat") and not cloud_data.get("gpu0_pid_alive"):
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:0",
                        "reason": f"wrapper_pid_{CLOUD0_WRAPPER_PID}_disappeared_before_done",
                        "tail": cloud_data.get("gpu0_tail", []),
                    })
                if not cloud_data.get("done_gpu0_wave5c_chain") and not cloud_data.get("gpu0_chain_pid_alive"):
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:0",
                        "reason": f"chain_wrapper_pid_{CLOUD0_CHAIN_WRAPPER_PID}_disappeared_before_done",
                        "tail": cloud_data.get("gpu0_chain_tail", []) or cloud_data.get("gpu0_tail", []),
                    })
            if not args.skip_cloud1:
                if cloud_data.get("done_gpu1_wave5_cat") and "MILESTONE_CLOUD_GPU1_WAVE5_CAT_DONE" not in reported:
                    milestones.append({
                        "event": "MILESTONE_CLOUD_GPU1_WAVE5_CAT_DONE",
                        "target": "cloud:1",
                        "marker": "<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_md/.done_gpu1_wave5_cat",
                        "tail": cloud_data.get("gpu1_tail", []),
                    })

                if cloud_data.get("gpu1_err_hits"):
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:1",
                        "reason": "error_pattern_in_log",
                        "err_hits": cloud_data["gpu1_err_hits"],
                        "tail": cloud_data.get("gpu1_tail", []),
                    })

                if not cloud_data.get("done_gpu1_wave5_cat") and not cloud_data.get("gpu1_pid_alive"):
                    failures.append({
                        "type": "FAIL_OR_CRASH",
                        "target": "cloud:1",
                        "reason": f"wrapper_pid_{CLOUD1_WRAPPER_PID}_disappeared_before_done",
                        "tail": cloud_data.get("gpu1_tail", []),
                    })

            gpus = cloud_data.get("gpus", {})
            g0_util = gpus.get("0", {}).get("util")
            g1_util = gpus.get("1", {}).get("util")

            if (
                not args.skip_cloud0
                and not cloud_data.get("done_gpu0_wave5c_chain")
                and g0_util == 0
                and cloud_data.get("gpu0_child_count", 0) == 0
                and cloud_data.get("gpu0_chain_child_count", 0) == 0
            ):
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

            if not args.skip_cloud1 and not cloud_data.get("done_gpu1_wave5_cat") and g1_util == 0 and cloud_data.get("gpu1_child_count", 0) == 0:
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
                        "done_p2_igg_cys": work_data["done_p2_igg_cys"],
                        "done_final_verification": work_data["done_final_verification"],
                    },
                    "cloud_0": None if cloud_data is None else {
                        "pid_alive": cloud_data["gpu0_pid_alive"],
                        "chain_pid_alive": cloud_data["gpu0_chain_pid_alive"],
                        "gpu": cloud_data["gpus"].get("0"),
                        "done_gpu0_wave5b_cat": cloud_data["done_gpu0_wave5b_cat"],
                        "done_gpu0_wave5c_chain": cloud_data["done_gpu0_wave5c_chain"],
                    },
                    "cloud_1": None if cloud_data is None else {
                        "pid_alive": cloud_data["gpu1_pid_alive"],
                        "gpu": cloud_data["gpus"].get("1"),
                        "done_gpu1_wave5_cat": cloud_data["done_gpu1_wave5_cat"],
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
