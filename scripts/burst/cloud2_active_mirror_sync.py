#!/usr/bin/env python3
"""Active cloud2 -> work incremental mirror sync + credit burn guard.

Zero heavy payload traffic passes through <CONTROL_HOST>:
  - Runs `rsync` ON `work` (via SSH), pulling directly from `cloud2` (`root@<BURST_HOST>:<SSH_PORT>`).
  - Mirrors only irreplaceable compute outputs (`*_protein.dcd`, `*_protein.pdb`, `*.cif`,
    `*_summary*.json`, `*confidences*.json`, `stage1a_v3/**`, `stage1a/**`, `handoff/**`,
    `*.tsv`, `*.log`, `*.done*`, etc.) and strictly excludes raw solvated `*.dcd`,
    `*jax_cache*`, `cloud2_af3_inbox/**`, MSAs, checkpoints, and intermediate PDBs.
  - Tracks conservative credit burn from `runs/cloud2_budget.json`, writes
    `runs/cloud2_budget_status.json` atomically on BOTH `<CONTROL_HOST>` and `work`, and fires
    idempotent once-only alarms/actions at 15 cr (warn), 10 cr (drain + `.drain_mode`),
    and 6 cr (final verified sync + loud release-ready alarm).
"""
from __future__ import annotations

import argparse
from datetime import datetime, timedelta, timezone
import json
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import sys
import tempfile
import time
from typing import Any, Callable

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BUDGET_PATH = REPO_ROOT / "runs" / "cloud2_budget.json"
DEFAULT_STATUS_PATH = REPO_ROOT / "runs" / "cloud2_budget_status.json"
DEFAULT_WORK_STATUS_PATH = "<DATA_ROOT>/peptide_tag/runs/cloud2_budget_status.json"
DEFAULT_WORK_HOST = "work"
DEFAULT_CLOUD2_ALIAS = "cloud2"
DEFAULT_ALARM_HOST = "<WORKSTATION>"
DEFAULT_DRAIN_SENTINEL = "<DATA_ROOT>/peptide_tag/runs/cloud2_queue/.drain_mode"

# Exact PI-verified PipeWire double-chime command on <WORKSTATION> (2026-12-21):
ALARM_SOUND_CMD_DOUBLE = (
    'export XDG_RUNTIME_DIR="/run/user/$(id -u)" && '
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga && "
    "sleep 0.25 && "
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga"
)
ALARM_SOUND_CMD_TRIPLE = (
    'export XDG_RUNTIME_DIR="/run/user/$(id -u)" && '
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga && "
    "sleep 0.2 && "
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga && "
    "sleep 0.2 && "
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga"
)

# First-match-wins rsync filter rules:
# 1) Exclude heavy/redundant directories before any include.
# 2) Exclude unwanted extensions/patterns before broad directory/glob includes.
# 3) Include `*_protein.dcd` strictly BEFORE excluding `*.dcd`.
# 4) Whitelist valuable compute artifacts.
# 5) Descend into remaining directories, then drop everything else.
RSYNC_EXCLUDE_DIRS = (
    "af3_jax_cache*/",
    "*jax_cache*/",
    "cloud2_af3_inbox/",
    "cloud2_af3_inbox/**",
)
RSYNC_EXCLUDE_PATTERNS = (
    "af3_jax_cache*",
    "*jax_cache*",
    "*msa*",
    "*.a3m",
    "*.hhr",
    "*.tar*",
    "*.npz",
    "*.pkl",
    "*.pt",
    "*.ckpt",
    "*_solvated.pdb",
    "*_minimized.pdb",
    "*.xml",
    "*.chk",
)
RSYNC_INCLUDE_BEFORE_DCD_EXCLUDE = (
    "*_protein.dcd",
)
RSYNC_EXCLUDE_DCD = (
    "*.dcd",
)
RSYNC_INCLUDE_PATTERNS = (
    "*_protein.pdb",
    "*_summary*.json",
    "*confidences*.json",
    "*ranking_scores*.csv",
    "*.cif",
    "s1_survivors*.json",
    "s2_survivors*.json",
    "selected_catchers*.json",
    "stage1a_v3/***",
    "stage1a/***",
    "handoff/***",
    "cloud2_queue/*.json",
    "*.tsv",
    "*.log",
    "*.done*",
    "*.meta.json",
    "*_meta.json",
    "manifest*.json",
    "verdict*.json",
    "s1a_metrics*.json",
    "s1a_passers*.json",
    "s2_*audit*.json",
)

STOP_REQUESTED = False


def _utc_now_dt() -> datetime:
    return datetime.now(timezone.utc)


def _fmt_utc(dt: datetime) -> str:
    return dt.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _parse_utc(ts: str) -> datetime:
    s = ts.strip()
    if s.endswith("Z"):
        s = s[:-1] + "+00:00"
    dt = datetime.fromisoformat(s)
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


def _handle_stop(signum: int, _frame: Any) -> None:
    global STOP_REQUESTED
    STOP_REQUESTED = True
    _log(f"signal {signum} received — stopping cleanly after current cycle")


def _log(msg: str) -> None:
    print(f"[{_fmt_utc(_utc_now_dt())}] [cloud2-sync] {msg}", flush=True)


def _atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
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


def _load_json(path: Path, default: dict[str, Any]) -> dict[str, Any]:
    if not path.is_file():
        return dict(default)
    return json.loads(path.read_text(encoding="utf-8"))


def _run_subprocess_pg(cmd: list[str], *, timeout_sec: float, input_text: str | None = None) -> tuple[int, str, str]:
    """Run subprocess in its own session and kill the entire process group on timeout."""
    proc = subprocess.Popen(
        cmd,
        stdin=subprocess.PIPE if input_text is not None else subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=True,
    )
    try:
        out, err = proc.communicate(input=input_text, timeout=timeout_sec)
        return int(proc.returncode), out or "", err or ""
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
        try:
            out, err = proc.communicate(timeout=5.0)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            out, err = proc.communicate()
        return 124, out or "", f"TIMEOUT after {timeout_sec}s: {err or ''}".strip()


def build_rsync_filter_args() -> list[str]:
    """Return ordered rsync filter arguments honoring first-match-wins semantics."""
    args: list[str] = []
    for pat in RSYNC_EXCLUDE_DIRS:
        args.append(f"--exclude={pat}")
    for pat in RSYNC_EXCLUDE_PATTERNS:
        args.append(f"--exclude={pat}")
    for pat in RSYNC_INCLUDE_BEFORE_DCD_EXCLUDE:
        args.append(f"--include={pat}")
    for pat in RSYNC_EXCLUDE_DCD:
        args.append(f"--exclude={pat}")
    for pat in RSYNC_INCLUDE_PATTERNS:
        args.append(f"--include={pat}")
    args.append("--include=*/")
    args.append("--exclude=*")
    return args


def _ensure_trailing_slash(p: str) -> str:
    return p if p.endswith("/") else p + "/"


def parse_rsync_stats(output: str) -> dict[str, int]:
    """Parse key metrics from `rsync --stats` output."""
    def _extract_int(pattern: str) -> int:
        m = re.search(pattern, output)
        if not m:
            return 0
        return int(m.group(1).replace(",", ""))

    return {
        "total_files": _extract_int(r"Number of files:\s*([0-9,]+)"),
        "regular_files": _extract_int(r"Number of regular files:\s*([0-9,]+)"),
        "files_transferred": _extract_int(r"Number of regular files transferred:\s*([0-9,]+)"),
        "total_file_size_bytes": _extract_int(r"Total file size:\s*([0-9,]+)"),
        "transferred_file_size_bytes": _extract_int(r"Total transferred file size:\s*([0-9,]+)"),
        "bytes_sent": _extract_int(r"Total bytes sent:\s*([0-9,]+)"),
        "bytes_received": _extract_int(r"Total bytes received:\s*([0-9,]+)"),
    }


def compute_budget_status(budget: dict[str, Any], now_utc: datetime | None = None) -> dict[str, Any]:
    """Compute elapsed hours, burned/remaining credits, ETA-zero, and threshold phase."""
    now = now_utc or _utc_now_dt()
    start_dt = _parse_utc(str(budget["start_utc"]))
    start_credits = float(budget["start_credits"])
    burn_rate = float(budget["burn_rate_cr_per_hr"])
    if burn_rate <= 0.0:
        raise ValueError(f"burn_rate_cr_per_hr must be > 0, got {burn_rate}")

    warn_cr = float(budget["warn_credits"])
    drain_cr = float(budget["drain_credits"])
    cutoff_cr = float(budget["cutoff_alert_credits"])

    elapsed_hr = max(0.0, (now - start_dt).total_seconds() / 3600.0)
    burned_cr = elapsed_hr * burn_rate
    remaining_raw = start_credits - burned_cr
    remaining_cr = max(0.0, remaining_raw)
    hours_remaining = remaining_cr / burn_rate
    eta_zero_dt = start_dt + timedelta(hours=start_credits / burn_rate)

    if remaining_raw <= cutoff_cr:
        phase = "cutoff_alert"
    elif remaining_raw <= drain_cr:
        phase = "drain"
    elif remaining_raw <= warn_cr:
        phase = "warn"
    else:
        phase = "healthy"

    return {
        "updated_utc": _fmt_utc(now),
        "start_utc": _fmt_utc(start_dt),
        "start_credits": start_credits,
        "burn_rate_cr_per_hr": burn_rate,
        "warn_credits": warn_cr,
        "drain_credits": drain_cr,
        "cutoff_alert_credits": cutoff_cr,
        "elapsed_hr": round(elapsed_hr, 4),
        "burned_cr": round(burned_cr, 3),
        "remaining_cr": round(remaining_cr, 3),
        "remaining_cr_raw": round(remaining_raw, 3),
        "hours_remaining": round(hours_remaining, 4),
        "eta_zero_utc": _fmt_utc(eta_zero_dt),
        "phase": phase,
    }


def run_work_pull_sync(
    *,
    work_host: str,
    cloud2_alias: str,
    remote_root: str,
    work_mirror_root: str,
    timeout_sec: float = 300.0,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Execute rsync directly ON `work` pulling from `cloud2`, plus mirror invariant audit."""
    src_root = _ensure_trailing_slash(remote_root)
    dst_root = _ensure_trailing_slash(work_mirror_root)
    filter_str = " ".join(shlex.quote(a) for a in build_rsync_filter_args())
    dry_flag = "--dry-run " if dry_run else ""
    rsync_cmd = (
        f"mkdir -p {shlex.quote(dst_root)} && "
        f"rsync -azm --stats --timeout=60 --partial {dry_flag}"
        f"-e 'ssh -o BatchMode=yes -o ConnectTimeout=15' "
        f"{filter_str} "
        f"{shlex.quote(f'{cloud2_alias}:{src_root}')} {shlex.quote(dst_root)}"
    )
    t0 = time.monotonic()
    rc, out, err = _run_subprocess_pg(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", work_host, rsync_cmd],
        timeout_sec=timeout_sec,
    )
    elapsed_s = round(time.monotonic() - t0, 2)
    stats = parse_rsync_stats(out)
    result: dict[str, Any] = {
        "utc": _fmt_utc(_utc_now_dt()),
        "rc": rc,
        "elapsed_s": elapsed_s,
        "dry_run": dry_run,
        "remote_root": src_root,
        "work_mirror_root": dst_root,
        "rsync_stats": stats,
        "stderr": err.strip()[:1000],
    }
    if rc != 0:
        return result

    if not dry_run:
        verify = verify_work_mirror(work_host=work_host, work_mirror_root=dst_root, timeout_sec=60.0)
        result["verify"] = verify
    return result


def verify_work_mirror(*, work_host: str, work_mirror_root: str, timeout_sec: float = 60.0) -> dict[str, Any]:
    """Verify mirror invariants on `work`: count files/MB, and enforce 0 raw solvated .dcd files."""
    dst = shlex.quote(_ensure_trailing_slash(work_mirror_root))
    check_cmd = (
        f"test -d {dst} && "
        f"echo TOTAL_FILES=$(find {dst} -type f | wc -l) && "
        f"echo TOTAL_MB=$(du -sm {dst} | awk '{{print $1}}') && "
        f"echo RAW_DCD=$(find {dst} -type f -name '*.dcd' ! -name '*_protein.dcd' | wc -l) && "
        f"echo PROTEIN_DCD=$(find {dst} -type f -name '*_protein.dcd' | wc -l) && "
        f"echo CIF_COUNT=$(find {dst} -type f -name '*.cif' | wc -l) && "
        f"echo STAGE1A_FILES=$(find {dst} -type f \\( -path '*/stage1a/*' -o -path '*/stage1a_v3/*' \\) | wc -l) && "
        f"echo HANDOFF_FILES=$(find {dst} -type f -path '*/handoff/*' | wc -l) && "
        f"echo JAX_CACHE_FILES=$(find {dst} -type f -path '*jax_cache*' | wc -l)"
    )
    rc, out, err = _run_subprocess_pg(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", work_host, check_cmd],
        timeout_sec=timeout_sec,
    )
    parsed: dict[str, Any] = {"rc": rc, "stderr": err.strip()[:500]}
    for line in out.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            k = k.strip().lower()
            try:
                parsed[k] = int(v.strip())
            except ValueError:
                parsed[k] = v.strip()
    return parsed


def write_cloud2_drain_sentinel(
    *,
    work_host: str,
    cloud2_alias: str,
    sentinel_path: str,
    budget_status: dict[str, Any],
    timeout_sec: float = 45.0,
) -> tuple[int, str]:
    """Atomically write `.drain_mode` on `cloud2` via `work` SSH hop."""
    payload = json.dumps(
        {
            "drain_mode": True,
            "written_utc": budget_status["updated_utc"],
            "remaining_cr": budget_status["remaining_cr"],
            "eta_zero_utc": budget_status["eta_zero_utc"],
            "source": "cloud2_active_mirror_sync.py",
        },
        indent=2,
    )
    sentinel_dir = os.path.dirname(sentinel_path)
    tmp_path = f"{sentinel_path}.tmp"
    inner = (
        f"mkdir -p {shlex.quote(sentinel_dir)} && "
        f"printf '%s\\n' {shlex.quote(payload)} > {shlex.quote(tmp_path)} && "
        f"mv -f {shlex.quote(tmp_path)} {shlex.quote(sentinel_path)} && "
        f"test -f {shlex.quote(sentinel_path)}"
    )
    outer = f"ssh -o BatchMode=yes -o ConnectTimeout=15 {shlex.quote(cloud2_alias)} {shlex.quote(inner)}"
    rc, _out, err = _run_subprocess_pg(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", work_host, outer],
        timeout_sec=timeout_sec,
    )
    return rc, err.strip()[:500]


def ring_vmlinux_alarm(
    *,
    alarm_host: str,
    title: str,
    body: str,
    loud: bool = False,
    timeout_sec: float = 30.0,
) -> tuple[int, str]:
    """Ring verified PipeWire chime on `<WORKSTATION>` + best-effort desktop notify-send."""
    sound_cmd = ALARM_SOUND_CMD_TRIPLE if loud else ALARM_SOUND_CMD_DOUBLE
    remote_cmd = (
        f"{sound_cmd} && "
        f'(export DBUS_SESSION_BUS_ADDRESS="unix:path=/run/user/$(id -u)/bus"; '
        f"command -v notify-send >/dev/null 2>&1 && "
        f"notify-send -u critical {shlex.quote(title)} {shlex.quote(body)} >/dev/null 2>&1 || true)"
    )
    rc, _out, err = _run_subprocess_pg(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", alarm_host, remote_cmd],
        timeout_sec=timeout_sec,
    )
    return rc, err.strip()[:500]


def upload_status_to_work(
    *,
    work_host: str,
    work_status_path: str,
    payload: dict[str, Any],
    timeout_sec: float = 30.0,
) -> tuple[int, str]:
    """Atomically write tiny `cloud2_budget_status.json` onto `work`."""
    parent = os.path.dirname(work_status_path)
    tmp_path = f"{work_status_path}.tmp"
    text = json.dumps(payload, indent=2) + "\n"
    remote_cmd = (
        f"mkdir -p {shlex.quote(parent)} && "
        f"cat > {shlex.quote(tmp_path)} && "
        f"mv -f {shlex.quote(tmp_path)} {shlex.quote(work_status_path)}"
    )
    rc, _out, err = _run_subprocess_pg(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", work_host, remote_cmd],
        timeout_sec=timeout_sec,
        input_text=text,
    )
    return rc, err.strip()[:500]


def evaluate_and_trigger_alerts(
    *,
    budget_status: dict[str, Any],
    alerts_fired: dict[str, Any],
    alarm_fn: Callable[..., tuple[int, str]],
    drain_fn: Callable[..., tuple[int, str]],
    final_sync_fn: Callable[[], dict[str, Any]],
    dry_run: bool = False,
) -> list[str]:
    """Fire idempotent once-only threshold alarms/actions. Returns list of newly triggered keys."""
    rem = float(budget_status["remaining_cr_raw"])
    warn_cr = float(budget_status["warn_credits"])
    drain_cr = float(budget_status["drain_credits"])
    cutoff_cr = float(budget_status["cutoff_alert_credits"])
    hrs = float(budget_status["hours_remaining"])
    eta = str(budget_status["eta_zero_utc"])
    now_s = str(budget_status["updated_utc"])
    triggered: list[str] = []

    def _already_ok(key: str) -> bool:
        rec = alerts_fired.get(key)
        return isinstance(rec, dict) and rec.get("ok") is True

    # 1. Warn threshold (<= 15.0 cr)
    if rem <= warn_cr and not _already_ok("warn_15"):
        title = "cloud2 ~15 cr (~1.5h) left — active sync healthy"
        body = f"Remaining ~{max(0.0, rem):.1f} cr (~{hrs:.2f}h, ETA zero {eta}). Active mirror sync healthy."
        if dry_run:
            _log(f"[DRY-RUN] would trigger warn_15 alarm: {title} | {body}")
        else:
            rc, err = alarm_fn(title=title, body=body, loud=False)
            alerts_fired["warn_15"] = {
                "attempted_utc": now_s,
                "remaining_cr": round(max(0.0, rem), 3),
                "ok": rc == 0,
                "rc": rc,
                "detail": err,
            }
            if rc == 0:
                triggered.append("warn_15")
                _log(f"ALERT fired warn_15: {body}")
            else:
                _log(f"ALERT failed warn_15 (rc={rc}): {err}")

    # 2. Drain threshold (<= 10.0 cr)
    if rem <= drain_cr and not _already_ok("drain_10"):
        title = "cloud2 ~10 cr (~1h) left — entering drain window"
        body = f"Remaining ~{max(0.0, rem):.1f} cr (~{hrs:.2f}h, ETA zero {eta}). .drain_mode written on cloud2."
        if dry_run:
            _log(f"[DRY-RUN] would write .drain_mode and trigger drain_10 alarm: {title}")
        else:
            d_rc, d_err = drain_fn(budget_status=budget_status)
            a_rc, a_err = alarm_fn(title=title, body=body, loud=False)
            ok = d_rc == 0 and a_rc == 0
            alerts_fired["drain_10"] = {
                "attempted_utc": now_s,
                "remaining_cr": round(max(0.0, rem), 3),
                "ok": ok,
                "drain_rc": d_rc,
                "drain_err": d_err,
                "alarm_rc": a_rc,
                "alarm_err": a_err,
            }
            if ok:
                triggered.append("drain_10")
                _log(f"ALERT fired drain_10 (.drain_mode + alarm OK): {body}")
            else:
                _log(f"ALERT partial/failed drain_10 (drain_rc={d_rc} {d_err}; alarm_rc={a_rc} {a_err})")

    # 3. Cutoff alert threshold (<= 6.0 cr) — MUST complete verified final sync BEFORE sounding alarm
    if rem <= cutoff_cr and not _already_ok("cutoff_6"):
        if dry_run:
            _log("[DRY-RUN] would run final verified sync and trigger cutoff_6 loud alarm")
        else:
            final_res = final_sync_fn()
            verify = final_res.get("verify") or {}
            raw_dcd = verify.get("raw_dcd", -1)
            sync_ok = final_res.get("rc") == 0 and verify.get("rc") == 0 and raw_dcd == 0
            if not sync_ok:
                alerts_fired["cutoff_6"] = {
                    "attempted_utc": now_s,
                    "remaining_cr": round(max(0.0, rem), 3),
                    "ok": False,
                    "final_sync_ok": False,
                    "final_sync_rc": final_res.get("rc"),
                    "raw_dcd": raw_dcd,
                    "detail": final_res.get("stderr", ""),
                }
                _log(
                    f"ALERT cutoff_6 final sync NOT clean (rc={final_res.get('rc')}, "
                    f"verify_rc={verify.get('rc')}, raw_dcd={raw_dcd}) — will retry next cycle"
                )
            else:
                title = "cloud2 ~6 cr (~35m) left — FINAL SYNC DONE, SAFE TO RELEASE BEFORE CUTOFF"
                body = (
                    f"Remaining ~{max(0.0, rem):.1f} cr (~{hrs:.2f}h, ETA zero {eta}). "
                    f"Final verified mirror: {verify.get('total_files', 0)} files / "
                    f"{verify.get('total_mb', 0)} MB, raw_dcd=0."
                )
                a_rc, a_err = alarm_fn(title=title, body=body, loud=True)
                alerts_fired["cutoff_6"] = {
                    "attempted_utc": now_s,
                    "remaining_cr": round(max(0.0, rem), 3),
                    "ok": a_rc == 0,
                    "final_sync_ok": True,
                    "final_sync_verify": verify,
                    "alarm_rc": a_rc,
                    "alarm_err": a_err,
                }
                if a_rc == 0:
                    triggered.append("cutoff_6")
                    _log(f"ALERT fired cutoff_6 (FINAL SYNC + LOUD ALARM OK): {body}")
                else:
                    _log(f"ALERT cutoff_6 final sync OK but alarm failed (rc={a_rc}): {a_err}")

    return triggered


def run_cycle(args: argparse.Namespace) -> tuple[int, dict[str, Any]]:
    budget = json.loads(Path(args.budget_json).read_text(encoding="utf-8"))
    prev = _load_json(Path(args.status_json), {"alerts_fired": {}})
    alerts_fired = prev.get("alerts_fired") if isinstance(prev.get("alerts_fired"), dict) else {}

    budget_status = compute_budget_status(budget)
    sync_res = run_work_pull_sync(
        work_host=args.work_host,
        cloud2_alias=args.cloud2_alias,
        remote_root=str(budget["remote_root"]),
        work_mirror_root=str(budget["work_mirror_root"]),
        timeout_sec=float(args.sync_timeout_sec),
        dry_run=args.dry_run,
    )

    triggered: list[str] = []
    if not args.skip_alerts:
        triggered = evaluate_and_trigger_alerts(
            budget_status=budget_status,
            alerts_fired=alerts_fired,
            alarm_fn=lambda *, title, body, loud=False: ring_vmlinux_alarm(
                alarm_host=args.alarm_host, title=title, body=body, loud=loud
            ),
            drain_fn=lambda *, budget_status: write_cloud2_drain_sentinel(
                work_host=args.work_host,
                cloud2_alias=args.cloud2_alias,
                sentinel_path=args.drain_sentinel,
                budget_status=budget_status,
            ),
            final_sync_fn=lambda: run_work_pull_sync(
                work_host=args.work_host,
                cloud2_alias=args.cloud2_alias,
                remote_root=str(budget["remote_root"]),
                work_mirror_root=str(budget["work_mirror_root"]),
                timeout_sec=float(args.sync_timeout_sec),
                dry_run=False,
            ),
            dry_run=args.dry_run,
        )

    verify = sync_res.get("verify") or {}
    verify_ok = args.dry_run or (verify.get("rc") == 0 and verify.get("raw_dcd") == 0)
    cycle_ok = sync_res.get("rc") == 0 and verify_ok

    status_payload: dict[str, Any] = {
        **budget_status,
        "remote_root": str(budget["remote_root"]),
        "work_mirror_root": str(budget["work_mirror_root"]),
        "sync_interval_s": int(budget["sync_interval_s"]),
        "last_sync": sync_res,
        "last_sync_ok": cycle_ok,
        "alerts_fired": alerts_fired,
        "alerts_triggered_this_cycle": triggered,
        "total_sync_cycles": int(prev.get("total_sync_cycles", 0)) + 1,
        "total_sync_failures": int(prev.get("total_sync_failures", 0)) + (0 if cycle_ok else 1),
    }
    if not cycle_ok:
        status_payload["last_error"] = (
            f"sync_rc={sync_res.get('rc')} verify_rc={verify.get('rc')} "
            f"raw_dcd={verify.get('raw_dcd')} stderr={sync_res.get('stderr', '')}"
        )

    if not args.dry_run:
        _atomic_write_json(Path(args.status_json), status_payload)
        up_rc, up_err = upload_status_to_work(
            work_host=args.work_host,
            work_status_path=args.work_status_json,
            payload=status_payload,
        )
        if up_rc != 0:
            _log(f"WARN: failed to mirror status JSON to work (rc={up_rc}): {up_err}")

    stats = sync_res.get("rsync_stats") or {}
    _log(
        f"phase={budget_status['phase']} rem={budget_status['remaining_cr']:.2f}cr "
        f"({budget_status['hours_remaining']:.2f}h, eta0={budget_status['eta_zero_utc']}) | "
        f"sync_rc={sync_res['rc']} t={sync_res['elapsed_s']}s "
        f"xfer_files={stats.get('files_transferred', 0)} "
        f"total_files={verify.get('total_files', 'n/a')} "
        f"total_mb={verify.get('total_mb', 'n/a')} "
        f"raw_dcd={verify.get('raw_dcd', 'n/a')}"
    )
    return (0 if cycle_ok else 1), status_payload


def main() -> int:
    ap = argparse.ArgumentParser(description="Active cloud2 -> work mirror sync + credit burn guard.")
    ap.add_argument("--budget-json", default=str(DEFAULT_BUDGET_PATH))
    ap.add_argument("--status-json", default=str(DEFAULT_STATUS_PATH))
    ap.add_argument("--work-status-json", default=DEFAULT_WORK_STATUS_PATH)
    ap.add_argument("--work-host", default=DEFAULT_WORK_HOST)
    ap.add_argument("--cloud2-alias", default=DEFAULT_CLOUD2_ALIAS)
    ap.add_argument("--alarm-host", default=DEFAULT_ALARM_HOST)
    ap.add_argument("--drain-sentinel", default=DEFAULT_DRAIN_SENTINEL)
    ap.add_argument("--poll-sec", type=float, default=None, help="Override sync_interval_s from budget JSON.")
    ap.add_argument("--sync-timeout-sec", type=float, default=300.0)
    ap.add_argument("--once", action="store_true", help="Run a single sync + budget tick and exit.")
    ap.add_argument("--dry-run", action="store_true", help="Run rsync --dry-run without modifying mirror or firing alarms.")
    ap.add_argument("--skip-alerts", action="store_true", help="Skip threshold alarm evaluation.")
    args = ap.parse_args()

    signal.signal(signal.SIGTERM, _handle_stop)
    signal.signal(signal.SIGINT, _handle_stop)

    if args.once:
        rc, _payload = run_cycle(args)
        return rc

    budget = json.loads(Path(args.budget_json).read_text(encoding="utf-8"))
    interval = float(args.poll_sec if args.poll_sec is not None else budget["sync_interval_s"])
    _log(
        f"STARTED cloud2 active mirror sync interval={interval}s "
        f"start_credits={budget['start_credits']} burn_rate={budget['burn_rate_cr_per_hr']}/hr "
        f"work_host={args.work_host} cloud2_alias={args.cloud2_alias}"
    )
    while not STOP_REQUESTED:
        try:
            run_cycle(args)
        except Exception as exc:
            _log(f"CYCLE ERROR: {type(exc).__name__}: {exc}")
        deadline = time.monotonic() + max(5.0, interval)
        while not STOP_REQUESTED and time.monotonic() < deadline:
            time.sleep(min(2.0, max(0.1, deadline - time.monotonic())))
    _log("EXITING cleanly.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
