#!/usr/bin/env python3
"""Zero-token passive event-listener for peptide_tag overnight Option 1 targets."""
import json, shlex, subprocess, sys, time
from pathlib import Path

STATE_PATH = Path("<CONTROL_ROOT>/peptide_tag/runs/watch_opt1_state.json")
POOL_STATUS = Path("<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/pool_status.json")
POLL_S = 60
IDLE_LIMIT_S = 15 * 60

WORK_CMD = r"""
pa=$(ps -p 476954 -o pid= >/dev/null 2>&1 && echo 1 || echo 0)
pc=$(ps -p 480484 -o pid= >/dev/null 2>&1 && echo 1 || echo 0)
gpu0=$(nvidia-smi --query-gpu=index,utilization.gpu --format=csv,noheader,nounits 2>/dev/null | awk -F',' '$1+0==0{gsub(/ /,"",$2);print $2;exit}')
da=$([ -e <DATA_ROOT>/peptide_tag/option1/partA_v3/.done_opt1a_v3 ] && echo 1 || echo 0)
dc=$([ -e <DATA_ROOT>/peptide_tag/final_verification/spec_c_qmmm/.done_spec_c_qmmm ] && echo 1 || echo 0)
echo "PA=${pa} PC=${pc} GPU0=${gpu0:-NA} DA=${da} DC=${dc}"
"""

CLOUD_CMD = r"""
pp=$(ps -p 2735705 -o pid= >/dev/null 2>&1 && echo 1 || echo 0)
g0=$(nvidia-smi --query-gpu=index,utilization.gpu --format=csv,noheader,nounits 2>/dev/null | awk -F',' '$1+0==0{gsub(/ /,"",$2);print $2;exit}')
g1=$(nvidia-smi --query-gpu=index,utilization.gpu --format=csv,noheader,nounits 2>/dev/null | awk -F',' '$1+0==1{gsub(/ /,"",$2);print $2;exit}')
pmfs=$(ls <DATA_ROOT>/peptide_tag/option1_pmf/.done_*_pmf 2>/dev/null | xargs -r -n1 basename | paste -sd, -)
echo "PP=${pp} G0=${g0:-NA} G1=${g1:-NA} PMFS=${pmfs:-NONE}"
"""

def load_state():
    if STATE_PATH.exists():
        try:
            return json.loads(STATE_PATH.read_text())
        except Exception:
            pass
    return {"reported": [], "idle_since": {}}

def save_state(state):
    STATE_PATH.parent.mkdir(parents=True, exist_ok=True)
    STATE_PATH.write_text(json.dumps(state, indent=2) + "\n")

def ssh_kv(remote_cmd, via_cloud=False):
    cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "work",
           ("ssh -o BatchMode=yes -o ConnectTimeout=10 cloud " + shlex.quote(remote_cmd)) if via_cloud else remote_cmd]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=25)
    except Exception:
        return None
    if res.returncode != 0:
        return None
    return dict(tok.split("=", 1) for tok in res.stdout.strip().split() if "=" in tok) or None

def check_both_idle(state, key, is_idle, done_flag, now):
    if done_flag or not is_idle:
        state["idle_since"].pop(key, None)
        return None
    if now - state["idle_since"].setdefault(key, now) > IDLE_LIMIT_S:
        return f"{key}_gpu_idle_gt15m"
    return None

def collect_events(state, now):
    events = []
    w = ssh_kv(WORK_CMD, via_cloud=False)
    if w:
        da, dc = w.get("DA") == "1", w.get("DC") == "1"
        if da:
            events.append(("spec_a_opt1a_v3_done", "work:0 Spec A (.done_opt1a_v3) DONE"))
        elif w.get("PA") == "0":
            events.append(("work0_spec_a_pid_gone", "work:0 Spec A PID 476954 disappeared before .done_opt1a_v3"))
        if dc:
            events.append(("spec_c_qmmm_done", "work:0 Spec C (.done_spec_c_qmmm) DONE"))
        elif w.get("PC") == "0":
            events.append(("work0_spec_c_pid_gone", "work:0 Spec C PID 480484 disappeared before .done_spec_c_qmmm"))
        try:
            w_idle = int(w.get("GPU0", "")) == 0
        except ValueError:
            w_idle = False
        ev = check_both_idle(state, "work0_overnight", w_idle, dc, now)
        if ev:
            events.append((ev, "work:0 GPU 0 util==0 for >15 min before Spec C done"))

    c = ssh_kv(CLOUD_CMD, via_cloud=True)
    if c:
        pmfs = c.get("PMFS", "NONE")
        if pmfs and pmfs != "NONE":
            for b in pmfs.split(","):
                if b:
                    events.append((f"cloud_pmf_{b}", f"cloud:0,1 Spec B PMF milestone {b} DONE"))
        pp_alive = c.get("PP") == "1"
        if not pp_alive:
            events.append(("cloud_pmf_pid_gone", "cloud:0,1 PID 2735705 (opt1d_pmf_cloud_queue) exited/finished"))
        try:
            c_idle = int(c.get("G0", "")) == 0 and int(c.get("G1", "")) == 0
        except ValueError:
            c_idle = False
        ev = check_both_idle(state, "cloud01_pmf", c_idle, not pp_alive, now)
        if ev:
            events.append((ev, "cloud:0 & cloud:1 BOTH util==0 for >15 min while PID 2735705 alive"))

    svc_res = subprocess.run(["ps", "-p", "476802", "-o", "pid="], capture_output=True, text=True)
    if svc_res.returncode != 0 or not svc_res.stdout.strip():
        events.append(("colab_pool_pid_476802_down", "Colab pt-option1-colab-pool.service PID 476802 down/restarted"))
    if POOL_STATUS.exists():
        try:
            ps = json.loads(POOL_STATUS.read_text())
            qc = ps.get("queue_counts", {})
            p, r, d, f = qc.get("pending", 0), qc.get("running", 0), qc.get("done", 0), qc.get("failed", 0)
            err = str(ps.get("last_alloc_error") or "")
            if f > 0:
                events.append((f"colab_failed_{f}", f"Colab queue failed={f} (pending={p}, running={r}, done={d})"))
            elif p == 0 and r == 0 and d > 0:
                events.append((f"colab_done_{d}", f"Colab queue complete: done={d}, pending=0, running=0"))
            elif err and "pool_shortage" not in err and "503" not in err:
                events.append((f"colab_err_{err}", f"Colab pool_status error: {err}"))
        except Exception:
            pass
    return events

def main():
    state = load_state()
    reported = set(state.get("reported", []))
    while True:
        now = time.time()
        events = collect_events(state, now)
        fresh = [(k, msg) for k, msg in events if k not in reported]
        if fresh:
            for k, _ in fresh:
                reported.add(k)
            state["reported"] = sorted(reported)
            save_state(state)
            print(json.dumps({"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)), "events": [{"key": k, "msg": m} for k, m in fresh]}, indent=2))
            sys.exit(0)
        save_state(state)
        time.sleep(POLL_S)

if __name__ == "__main__":
    main()
