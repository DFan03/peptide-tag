#!/usr/bin/env python3
"""Zero-token passive event-listener for Tier 2 control MD across work:0, cloud:0, cloud:1, and optional Colab."""
from __future__ import annotations

import argparse
import json
import shlex
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

STATE_PATH = Path("<CONTROL_ROOT>/peptide_tag/runs/watch_tier2_state.json")
POOL_STATUS = Path("<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/pool_status.json")
POLL_S = 60
IDLE_LIMIT_S = 15 * 60
IMBALANCE_RATIO = 2.0
IMBALANCE_DIFF_S = 2.0 * 3600.0

DEFAULT_WORK_STAGE1_LOG = "<DATA_ROOT>/peptide_tag/logs/work_s1_s2_stage1_20261216.log"
DEFAULT_WORK_STAGE1_STALL_S = 1500
SPRINT1_STAGE1_MARKER = "<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/.done_sprint1_gpu-work-stage1"
SPRINT2_STAGE1_MARKER = "<DATA_ROOT>/peptide_tag/runs/sprint2_pf01345_t5r8/.done_stage1b_af3_termini"
WORK_STAGE1_ERROR_TOKENS = (
    "CUDA out of memory",
    "XlaRuntimeError",
    "RESOURCE_EXHAUSTED",
    "Traceback (most recent call last):",
)

REMOTE_PROBE_PY = r'''
import glob, json, os, re, subprocess, time
from pathlib import Path

def cmd_out(cmd):
    try:
        return subprocess.check_output(cmd, shell=True, text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return ""

gpus = {}
for line in cmd_out("nvidia-smi --query-gpu=index,utilization.gpu --format=csv,noheader,nounits").splitlines():
    parts = [x.strip() for x in line.split(",")]
    if len(parts) == 2 and parts[0].isdigit():
        gpus[int(parts[0])] = int(parts[1]) if parts[1].isdigit() else None

procs = []
for line in cmd_out("ps -eo pid,args").splitlines():
    if "run_tier2_md.py" in line and "--run-shard" in line:
        procs.append(line.strip())

def parse_log_stats(log_path):
    p = Path(log_path)
    if not p.exists():
        return {"n_done": 0, "cur_idx": 0, "cur_total": 0, "mean_cat_s": None, "mean_apo_s": None, "mean_wall_s": None, "failed": 0}
    txt = p.read_text(errors="ignore")
    cat_walls, apo_walls, all_walls = [], [], []
    cur_kind = None
    cur_wall = None
    cur_total_wall = None
    cur_idx, cur_total = 0, 0
    for line in txt.splitlines():
        m_sh = re.match(r'^\[SHARD\s+\S+\s+(\d+)/(\d+)\]\s+\S+\s+(cat|apo)\b', line)
        if m_sh:
            if cur_kind is not None and (cur_total_wall or cur_wall):
                w = cur_total_wall or cur_wall
                all_walls.append(w)
                (cat_walls if cur_kind == "cat" else apo_walls).append(w)
            cur_idx, cur_total = int(m_sh.group(1)), int(m_sh.group(2))
            cur_kind = m_sh.group(3)
            cur_wall = None
            cur_total_wall = None
            continue
        m_w = re.search(r'"wall_sec"\s*:\s*([0-9]+(?:\.[0-9]+)?)', line)
        if m_w:
            cur_wall = float(m_w.group(1))
        m_tw = re.search(r'"total_wall_sec"\s*:\s*([0-9]+(?:\.[0-9]+)?)', line)
        if m_tw:
            cur_total_wall = float(m_tw.group(1))
    if cur_kind is not None and (cur_total_wall or cur_wall):
        w = cur_total_wall or cur_wall
        all_walls.append(w)
        (cat_walls if cur_kind == "cat" else apo_walls).append(w)
    def _mean_last(arr):
        sub = arr[-5:]
        return (sum(sub) / len(sub)) if sub else None
    failed = len(re.findall(r'\[TASK_FAILED_SKIP\]', txt))
    return {
        "n_done": len(all_walls),
        "cur_idx": cur_idx,
        "cur_total": cur_total,
        "mean_cat_s": _mean_last(cat_walls),
        "mean_apo_s": _mean_last(apo_walls),
        "mean_wall_s": _mean_last(all_walls),
        "failed": failed,
    }

active_shards = []
for line in procs:
    m_sh = re.search(r'--run-shard\s+(\S+)', line)
    if not m_sh:
        continue
    sh_path = Path(m_sh.group(1))
    m_dt = re.search(r'--dt-fs\s+(\S+)', line)
    m_box = re.search(r'--box-shape\s+(\S+)', line)
    cli_dt = float(m_dt.group(1)) if m_dt else None
    cli_box = m_box.group(1) if m_box else "cube"
    tasks = []
    sh_name = sh_path.stem
    if sh_path.exists():
        try:
            sd = json.loads(sh_path.read_text())
            sh_name = sd.get("shard", sh_name)
            tasks = sd.get("tasks", [])
        except Exception:
            pass
    active_shards.append({
        "shard": sh_name,
        "shard_path": str(sh_path),
        "cli_dt_fs": cli_dt,
        "cli_box_shape": cli_box,
        "n_tasks": len(tasks),
        "tasks": tasks,
    })

sentinels = [Path(p).name for p in glob.glob("<DATA_ROOT>/peptide_tag/xval_tier2/.done_*")]
rebalance_guarded = os.path.exists("<DATA_ROOT>/peptide_tag/xval_tier2/.rebalance_guarded_cloud1_backfill")
claim_rep3_c0 = os.path.exists("<DATA_ROOT>/peptide_tag/xval_tier2/.claim_rep3_cloud0") or any("run_xval_tier2_cloud0_rebalance.sh" in l for l in cmd_out("ps -eo args").splitlines())
done_runs = len(glob.glob("<DATA_ROOT>/peptide_tag/xval_tier2/runs/*/.done_*"))
logs = {}
for name in ("work_a100", "cloud_gpu0", "cloud_gpu1_backfill", "cloud_gpu0_rebalance", "cloud_gpu1_rebalance"):
    lp = f"<DATA_ROOT>/peptide_tag/xval_tier2/logs/{name}.log"
    if os.path.exists(lp):
        logs[name] = parse_log_stats(lp)

work_stage1 = None
ws1_cfg_raw = os.environ.get("WATCH_WORK_STAGE1_JSON", "")
if ws1_cfg_raw:
    try:
        ws1_cfg = json.loads(ws1_cfg_raw)
        ws1_pid = ws1_cfg.get("pid")
        ws1_log = ws1_cfg.get("log") or ""
        s1_marker = ws1_cfg.get("s1_marker") or ""
        s2_marker = ws1_cfg.get("s2_marker") or ""
        pid_alive = False
        if ws1_pid is not None:
            pid_alive = os.path.exists(f"/proc/{int(ws1_pid)}")
        log_exists = bool(ws1_log and os.path.exists(ws1_log))
        log_age_s = None
        log_tail_lines = []
        last_progress = None
        if log_exists:
            st = os.stat(ws1_log)
            log_age_s = max(0.0, time.time() - st.st_mtime)
            with open(ws1_log, "rb") as fh:
                fh.seek(0, os.SEEK_END)
                sz = fh.tell()
                fh.seek(max(0, sz - 32768), os.SEEK_SET)
                raw_tail = fh.read().decode("utf-8", errors="ignore")
            norm_lines = [ln.strip() for ln in raw_tail.replace("\r", "\n").splitlines() if ln.strip()]
            log_tail_lines = norm_lines[-120:]
            for ln in reversed(norm_lines):
                if re.search(r'\[Sprint[12]\b|AF3|Chai-1', ln):
                    last_progress = ln
                    break
        work_stage1 = {
            "pid": ws1_pid,
            "pid_alive": pid_alive,
            "s1_done": bool(s1_marker and os.path.exists(s1_marker)),
            "s2_done": bool(s2_marker and os.path.exists(s2_marker)),
            "log_exists": log_exists,
            "log_age_s": log_age_s,
            "log_tail_lines": log_tail_lines,
            "last_progress": last_progress,
        }
    except Exception as exc:
        work_stage1 = {"probe_error": str(exc)}

print(json.dumps({
    "gpus": gpus,
    "active_shards": active_shards,
    "sentinels": sorted(sentinels),
    "rebalance_guarded": rebalance_guarded,
    "claim_rep3_c0": claim_rep3_c0,
    "done_runs": done_runs,
    "logs": logs,
    "work_stage1": work_stage1,
}))
'''


def load_state() -> dict[str, Any]:
    if STATE_PATH.exists():
        try:
            return json.loads(STATE_PATH.read_text())
        except Exception:
            pass
    return {"reported": [], "idle_since": {}}


def save_state(state: dict[str, Any]) -> None:
    STATE_PATH.parent.mkdir(parents=True, exist_ok=True)
    STATE_PATH.write_text(json.dumps(state, indent=2) + "\n")


def ssh_probe(
    via_cloud: bool = False,
    *,
    work_stage1_cfg: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    env_prefix = ""
    if not via_cloud and work_stage1_cfg is not None:
        env_prefix = f"WATCH_WORK_STAGE1_JSON={shlex.quote(json.dumps(work_stage1_cfg))} "
    py_cmd = env_prefix + "python3 -c " + shlex.quote(REMOTE_PROBE_PY)
    remote = f"ssh -o BatchMode=yes -o ConnectTimeout=10 cloud {shlex.quote(py_cmd)}" if via_cloud else py_cmd
    cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "work", remote]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    except Exception:
        return None
    if res.returncode != 0 or not res.stdout.strip():
        return None
    try:
        return json.loads(res.stdout.strip().splitlines()[-1])
    except Exception:
        return None


def check_idle(state: dict[str, Any], key: str, is_idle: bool, done_flag: bool, now: float) -> str | None:
    if done_flag or not is_idle:
        state["idle_since"].pop(key, None)
        return None
    if now - state["idle_since"].setdefault(key, now) > IDLE_LIMIT_S:
        return f"{key}_gpu_idle_gt15m"
    return None


def check_protocol_violations(
    host: str,
    probe: dict[str, Any],
) -> list[tuple[str, str]]:
    """Detect any active shard applying non-standard dt_fs < 4.0 or non-cube box to apo tasks."""
    events: list[tuple[str, str]] = []
    guarded_backfill = bool(probe.get("rebalance_guarded"))
    for sh in probe.get("active_shards", []):
        sh_name = str(sh.get("shard", "unknown"))
        if host == "cloud" and sh_name == "shard_cloud1_backfill" and guarded_backfill:
            continue
        cli_dt = sh.get("cli_dt_fs")
        cli_box = str(sh.get("cli_box_shape", "cube"))
        tasks = sh.get("tasks", [])
        kinds = {str(t.get("kind", "")) for t in tasks}
        if "cat" in kinds and "apo" in kinds and ((cli_dt is not None and float(cli_dt) < 4.0) or cli_box != "cube"):
            events.append((
                f"protocol_error_{host}_{sh_name}_mixed",
                f"PROTOCOL_ERROR: {host} active shard {sh_name} mixes cat+apo under dt_fs={cli_dt} box_shape={cli_box}",
            ))
            continue
        for idx, t in enumerate(tasks, 1):
            if t.get("kind") != "apo":
                continue
            eff_dt = float(t["dt_fs"]) if t.get("dt_fs") is not None else (float(cli_dt) if cli_dt is not None else 4.0)
            eff_box = str(t.get("box_shape") or cli_box)
            if eff_dt < 4.0 or eff_box != "cube":
                events.append((
                    f"protocol_error_{host}_{sh_name}_apo",
                    f"PROTOCOL_ERROR: {host} {sh_name} task {idx}/{len(tasks)} ({t.get('control_id')} apo) has dt_fs={eff_dt} box_shape={eff_box}",
                ))
                break
    return events


def estimate_shard_eta_s(
    sh: dict[str, Any],
    log_stats: dict[str, Any] | None,
    *,
    effective_total: int | None = None,
) -> float | None:
    n_tasks = effective_total if effective_total is not None else int(sh.get("n_tasks", 0))
    if n_tasks <= 0:
        return None
    done_n = int(log_stats.get("n_done", 0)) if log_stats else 0
    cur_idx = int(log_stats.get("cur_idx", 0)) if log_stats else 0
    done_est = max(done_n, max(0, cur_idx - 1))
    rem = max(0, n_tasks - done_est)
    if rem == 0:
        return 0.0
    tasks = sh.get("tasks", [])
    rem_tasks = tasks[done_est:n_tasks] if tasks else []
    mean_cat = (log_stats or {}).get("mean_cat_s") or 4800.0
    mean_apo = (log_stats or {}).get("mean_apo_s") or 700.0
    if rem_tasks:
        total = 0.0
        for i, t in enumerate(rem_tasks):
            w = float(mean_cat if t.get("kind") == "cat" else mean_apo)
            total += 0.5 * w if i == 0 else w
        return total
    mean_w = (log_stats or {}).get("mean_wall_s")
    return float(max(0.5, rem - 0.5)) * float(mean_w) if mean_w is not None else None


def _parse_iso_utc(ts_str: str | None) -> float | None:
    if not ts_str:
        return None
    try:
        import datetime as _dt
        s = str(ts_str).strip()
        if s.endswith("Z"):
            s = s[:-1] + "+00:00"
        return _dt.datetime.fromisoformat(s).timestamp()
    except Exception:
        return None


def evaluate_work_stage1_events(
    ws1: dict[str, Any] | None,
    *,
    stall_sec: int = DEFAULT_WORK_STAGE1_STALL_S,
    gpu0_util: int | None = None,
) -> list[tuple[str, str]]:
    if not ws1:
        return []
    if ws1.get("probe_error"):
        return [("WORK_STAGE1_ERROR", f"work Stage 1 probe error: {ws1['probe_error']}")]
    pid = ws1.get("pid")
    pid_alive = bool(ws1.get("pid_alive"))
    s1_done = bool(ws1.get("s1_done"))
    s2_done = bool(ws1.get("s2_done"))
    log_age_s = ws1.get("log_age_s")
    tail_lines = ws1.get("log_tail_lines") or []

    events: list[tuple[str, str]] = []
    for ln in tail_lines:
        s_ln = str(ln).strip()
        if s_ln.startswith(("UserWarning", "DeprecationWarning", "FutureWarning", "WARNING:")):
            continue
        matched = next((tok for tok in WORK_STAGE1_ERROR_TOKENS if tok in s_ln), None)
        if matched:
            events.append((
                "WORK_STAGE1_ERROR",
                f"work Stage 1 (PID {pid}) log matched {matched!r}: {s_ln[:180]}",
            ))
            break

    if not pid_alive:
        if s1_done and s2_done:
            events.append((
                "WORK_STAGE1_DONE",
                f"work Stage 1 (PID {pid}) exited cleanly and both Sprint 1 & Sprint 2 markers exist",
            ))
        else:
            events.append((
                "WORK_STAGE1_FAIL",
                f"work Stage 1 (PID {pid}) not running and markers incomplete (s1_done={s1_done}, s2_done={s2_done})",
            ))
    elif log_age_s is not None and float(log_age_s) > float(stall_sec) and (gpu0_util is None or int(gpu0_util) < 10):
        events.append((
            "WORK_STAGE1_STUCK",
            f"work Stage 1 (PID {pid}) alive with gpu0_util={gpu0_util} and log mtime unchanged for {int(log_age_s)}s (> {stall_sec}s)",
        ))
    return events


def collect_events(
    state: dict[str, Any],
    reported: set[str],
    now: float,
    *,
    watch_colab: bool = False,
    skip_work: bool = False,
    watch_work_stage1: bool = False,
    work_stage1_pid: int | None = None,
    work_stage1_log: str = DEFAULT_WORK_STAGE1_LOG,
    work_stage1_stall_sec: int = DEFAULT_WORK_STAGE1_STALL_S,
    summary_out: dict[str, Any] | None = None,
) -> list[tuple[str, str]]:
    events: list[tuple[str, str]] = []
    gpu_etas: dict[str, float] = {}

    ws1_cfg = None
    if watch_work_stage1:
        ws1_cfg = {
            "pid": work_stage1_pid,
            "log": work_stage1_log,
            "s1_marker": SPRINT1_STAGE1_MARKER,
            "s2_marker": SPRINT2_STAGE1_MARKER,
        }

    w = None
    if not skip_work or watch_work_stage1:
        w = ssh_probe(via_cloud=False, work_stage1_cfg=ws1_cfg)

    if w and watch_work_stage1:
        ws1 = w.get("work_stage1")
        if isinstance(ws1, dict) and ws1.get("pid_alive"):
            reported.discard("WORK_STAGE1_FAIL")
        g0_u = w.get("gpus", {}).get("0") if "0" in w.get("gpus", {}) else w.get("gpus", {}).get(0)
        g0_util_val = int(g0_u) if g0_u is not None else None
        events.extend(evaluate_work_stage1_events(ws1, stall_sec=work_stage1_stall_sec, gpu0_util=g0_util_val))
        if summary_out is not None and isinstance(ws1, dict):
            summary_out["work_stage1"] = {
                "pid": ws1.get("pid"),
                "pid_alive": ws1.get("pid_alive"),
                "s1_done": ws1.get("s1_done"),
                "s2_done": ws1.get("s2_done"),
                "log_age_s": round(float(ws1["log_age_s"]), 1) if ws1.get("log_age_s") is not None else None,
                "last_progress": ws1.get("last_progress"),
                "gpu0_util": w.get("gpus", {}).get("0") if "0" in w.get("gpus", {}) else w.get("gpus", {}).get(0),
            }

    if w and not skip_work:
        events.extend(check_protocol_violations("work", w))
        sent = set(w.get("sentinels", []))
        d0 = (".done_xval_tier2_work0" in sent) or (".done_xval_tier2_work_a100" in sent)
        sh_w0 = next((s for s in w.get("active_shards", []) if s.get("shard") == "shard_work0"), None)
        p0 = sh_w0 is not None
        g0 = w.get("gpus", {}).get("0") or w.get("gpus", {}).get(0)
        l0 = w.get("logs", {}).get("work_a100", {})
        done_w0 = max(int(l0.get("n_done", 0)), max(0, int(l0.get("cur_idx", 0)) - 1))
        if d0:
            events.append(("work0_tier2_done", f"work:0 Tier 2 Shard C DONE ({done_w0}/38)"))
        elif not p0:
            events.append(("work0_tier2_down", f"work:0 Tier 2 Shard C (shard_work0) stopped at {done_w0}/38 before sentinel"))
        else:
            reported.discard("work0_tier2_down")
            if g0 not in (None, 0):
                reported.discard("work0_gpu_idle_gt15m")
            eta = estimate_shard_eta_s(sh_w0, l0)
            if eta is not None and eta > 0:
                gpu_etas["work:0"] = eta
        ev = check_idle(state, "work0", g0 == 0, d0, now)
        if ev:
            events.append((ev, f"work:0 A100 GPU 0 util==0 for >15 min ({done_w0}/38)"))

    c = ssh_probe(via_cloud=True)
    if c:
        events.extend(check_protocol_violations("cloud", c))
        sent = set(c.get("sentinels", []))
        logs = c.get("logs", {})
        gpus = c.get("gpus", {})
        g0 = gpus.get("0") if "0" in gpus else gpus.get(0)
        g1 = gpus.get("1") if "1" in gpus else gpus.get(1)

        # cloud:0 (shard_cloud0 -> chained cloud0_rebalance)
        d0 = ".done_xval_tier2_cloud_gpu0" in sent
        d0_reb = ".done_xval_tier2_cloud_gpu0_rebalance" in sent
        sh_c0 = next((s for s in c.get("active_shards", []) if "cloud0" in str(s.get("shard", ""))), None)
        l0 = logs.get("cloud_gpu0", {})
        done_c0 = max(int(l0.get("n_done", 0)), max(0, int(l0.get("cur_idx", 0)) - 1))
        if d0_reb:
            events.append(("cloud0_rebalance_done", "cloud:0 Tier 2 Shard A + Rebalance COMPLETE"))
        elif d0 and sh_c0 is None:
            events.append(("cloud0_tier2_done", f"cloud:0 Tier 2 Shard A (.done_xval_tier2_cloud_gpu0) DONE ({done_c0}/41)"))
        elif sh_c0 is None and not d0:
            events.append(("cloud0_tier2_down", f"cloud:0 Tier 2 Shard A stopped at {done_c0}/41 before sentinel"))
        else:
            reported.discard("cloud0_tier2_down")
            if g0 not in (None, 0):
                reported.discard("cloud0_gpu_idle_gt15m")
            if sh_c0 is not None:
                l_cur = logs.get("cloud_gpu0_rebalance") if "rebalance" in str(sh_c0.get("shard")) else l0
                eta = estimate_shard_eta_s(sh_c0, l_cur)
                if eta is not None and eta > 0:
                    gpu_etas["cloud:0"] = eta
        ev0 = check_idle(state, "cloud0", g0 == 0, d0_reb, now)
        if ev0:
            events.append((ev0, f"cloud:0 RTX 4090 util==0 for >15 min ({done_c0}/41)"))

        # cloud:1 (shard_cloud1_backfill -> guarded cloud1_rebalance)
        d1 = ".done_xval_tier2_cloud_gpu1_backfill" in sent
        d1_reb = ".done_xval_tier2_cloud_gpu1_rebalance" in sent
        sh_c1 = next(
            (s for s in c.get("active_shards", []) if any(k in str(s.get("shard", "")) for k in ("cloud1_backfill", "cloud1_apo"))),
            None,
        )
        l1 = logs.get("cloud_gpu1_backfill", {})
        done_c1b = max(int(l1.get("n_done", 0)), max(0, int(l1.get("cur_idx", 0)) - 1))
        f1b = int(l1.get("failed", 0))
        if d1_reb:
            events.append(("cloud1_rebalance_done", "cloud:1 Tier 2 Backfill + Rebalance COMPLETE"))
        elif d1 and sh_c1 is None:
            events.append(("cloud1_backfill_tier2_done", f"cloud:1_backfill Tier 2 (.done_xval_tier2_cloud_gpu1_backfill) DONE ({done_c1b})"))
        elif sh_c1 is None and not d1:
            events.append(("cloud1_backfill_tier2_down", f"cloud:1_backfill stopped at {done_c1b} before sentinel"))
        else:
            reported.discard("cloud1_backfill_tier2_down")
            if g1 not in (None, 0):
                reported.discard("cloud1_backfill_gpu_idle_gt15m")
            if sh_c1 is not None:
                is_bf = sh_c1.get("shard") == "shard_cloud1_backfill"
                eff_tot = (5 if c.get("claim_rep3_c0") else 6) if (is_bf and c.get("rebalance_guarded")) else None
                l_cur = logs.get("cloud_gpu1_rebalance") if not is_bf else l1
                eta = estimate_shard_eta_s(sh_c1, l_cur, effective_total=eff_tot)
                if eta is not None and eta > 0:
                    gpu_etas["cloud:1"] = eta
        if f1b > 0:
            events.append((f"cloud1_backfill_task_failed_{f1b}", f"cloud:1_backfill logged {f1b} task failure(s)"))
        if sh_c1 is not None and "shard_rebalance_cloud1_apo" in str(sh_c1.get("shard", "")):
            events.append((
                "CLOUD1_REBALANCE_HANDOFF",
                "cloud:1 transitioned past ctl_dnipb2_split_cat_rep3 into shard_rebalance_cloud1_apo",
            ))
        ev1 = check_idle(state, "cloud1_backfill", g1 == 0, d1_reb, now)
        if ev1:
            events.append((ev1, f"cloud:1 RTX 4090 util==0 for >15 min ({done_c1b})"))

        if summary_out is not None:
            summary_out["cloud"] = {
                "gpus": gpus,
                "done_runs": c.get("done_runs"),
                "cloud0_shard": sh_c0.get("shard") if sh_c0 else None,
                "cloud0_done": done_c0,
                "cloud1_shard": sh_c1.get("shard") if sh_c1 else None,
                "cloud1_backfill_done": done_c1b,
            }

    # Imbalance guard across active GPUs
    if len(gpu_etas) >= 2:
        slow_name, slow_s = max(gpu_etas.items(), key=lambda kv: kv[1])
        fast_name, fast_s = min(gpu_etas.items(), key=lambda kv: kv[1])
        if fast_s > 0 and slow_s > IMBALANCE_RATIO * fast_s and (slow_s - fast_s) > IMBALANCE_DIFF_S:
            events.append((
                f"imbalance_{slow_name}_vs_{fast_name}",
                f"IMBALANCE: slowest GPU {slow_name} ETA={slow_s/3600:.2f}h > 2x fastest {fast_name} ETA={fast_s/3600:.2f}h (diff={(slow_s-fast_s)/3600:.2f}h > 2h)",
            ))

    if watch_colab:
        svc = subprocess.run(
            ["systemctl", "--user", "is-active", "pt-option1-colab-pool.service"],
            capture_output=True,
            text=True,
        )
        if svc.returncode != 0 or svc.stdout.strip() != "active":
            events.append(("colab_pool_service_down", f"Colab pt-option1-colab-pool.service state={svc.stdout.strip() or 'inactive'}"))
        else:
            reported.discard("colab_pool_service_down")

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
                elif err and all(tok not in err for tok in ("pool_shortage", "503", "account_cap")):
                    events.append((f"colab_err_{err}", f"Colab pool_status error: {err}"))
                for slot in ps.get("active_slots", []):
                    sname = slot.get("slot_name", "slot")
                    idle_ts = slot.get("idle_since_ts")
                    if idle_ts is not None and (now - float(idle_ts)) > IDLE_LIMIT_S:
                        events.append((f"colab_{sname}_idle_gt15m", f"Colab {sname} idle >15 min (pending={p}, running={r})"))

                if int(r or 0) >= 1:
                    events.append((
                        "COLAB_VM_ALIVE",
                        f"Colab VM alive (running={r}, pending={p}, done={d}, active_slots={len(ps.get('active_slots', []))})",
                    ))
                    slot_uptimes: list[float] = []
                    for slot in ps.get("active_slots", []):
                        ts_val = _parse_iso_utc(slot.get("created_utc")) or (
                            float(slot["current_job_started_ts"]) if slot.get("current_job_started_ts") is not None else None
                        )
                        if ts_val is not None:
                            slot_uptimes.append(max(0.0, now - ts_val))
                    if slot_uptimes:
                        uptime_s = max(slot_uptimes)
                    else:
                        first_ts = state.setdefault("colab_first_running_ts", now)
                        uptime_s = max(0.0, now - float(first_ts))
                    if uptime_s >= 180.0:
                        events.append((
                            "COLAB_SURVIVED_3MIN",
                            f"Colab VM survived >= 180s (uptime={int(uptime_s)}s, running={r}, pending={p}, done={d})",
                        ))
                else:
                    state.pop("colab_first_running_ts", None)

                if summary_out is not None:
                    summary_out["colab"] = {
                        "service": svc.stdout.strip() or "inactive",
                        "queue_counts": qc,
                        "last_alloc_error": err or None,
                        "active_slots": len(ps.get("active_slots", [])),
                    }
            except Exception:
                pass

    return events


def main() -> int:
    ap = argparse.ArgumentParser(description="Tier 2 MD Event Watcher")
    ap.add_argument("--watch-colab", action="store_true", help="Also monitor pt-option1-colab-pool.service and pool_status.json (disabled by default)")
    ap.add_argument("--skip-work", action="store_true", help="Skip probing work:0 Tier 2 MD (when work GPU is intentionally freed)")
    ap.add_argument("--watch-work-stage1", action="store_true", help="Monitor Sprint 1 -> Sprint 2 Stage 1 on work A100 GPU 0")
    ap.add_argument("--work-stage1-pid", type=int, default=None, help="Remote PID of work Stage 1 job")
    ap.add_argument("--work-stage1-log", type=str, default=DEFAULT_WORK_STAGE1_LOG, help="Remote log path of work Stage 1 job")
    ap.add_argument("--work-stage1-stall-sec", type=int, default=DEFAULT_WORK_STAGE1_STALL_S, help="Stall threshold in seconds for work Stage 1 log mtime")
    ap.add_argument("--once", action="store_true", help="Run one poll cycle, print status/events JSON, and exit")
    args = ap.parse_args()

    state = load_state()
    reported = set(state.get("reported", []))
    while True:
        now = time.time()
        try:
            from reconcile_tier2_colab_cloud import reconcile_tier2_colab_cloud
            reconcile_tier2_colab_cloud(sync_to_cloud=True, dry_run=False)
        except Exception:
            pass
        summary: dict[str, Any] | None = {} if args.once else None
        events = collect_events(
            state,
            reported,
            now,
            watch_colab=args.watch_colab,
            skip_work=args.skip_work,
            watch_work_stage1=args.watch_work_stage1,
            work_stage1_pid=args.work_stage1_pid,
            work_stage1_log=args.work_stage1_log,
            work_stage1_stall_sec=args.work_stage1_stall_sec,
            summary_out=summary,
        )
        fresh = [(k, msg) for k, msg in events if k not in reported]
        if args.once:
            print(
                json.dumps(
                    {
                        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)),
                        "status": "HEALTHY" if not fresh else "ALERT",
                        "watch_colab": bool(args.watch_colab),
                        "watch_work_stage1": bool(args.watch_work_stage1),
                        "summary": summary,
                        "fresh_events": [{"key": k, "msg": m} for k, m in fresh],
                        "all_events": [{"key": k, "msg": m} for k, m in events],
                    },
                    indent=2,
                ),
                flush=True,
            )
            return 0
        if fresh:
            for k, _ in fresh:
                reported.add(k)
            state["reported"] = sorted(reported)
            save_state(state)
            print(
                json.dumps(
                    {
                        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(now)),
                        "events": [{"key": k, "msg": m} for k, m in fresh],
                    },
                    indent=2,
                ),
                flush=True,
            )
            return 0
        state["reported"] = sorted(reported)
        save_state(state)
        time.sleep(POLL_S)


if __name__ == "__main__":
    raise SystemExit(main())
