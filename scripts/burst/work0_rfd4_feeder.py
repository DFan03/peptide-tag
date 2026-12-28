#!/usr/bin/env python3
"""Rotating-seed RFD4-Proteina Tier-3 refill feeder on FREE `work:0` A100.

Runs `wave12a_rfd4_hmid` Arm-B YAMLs (`L in {94, 98, 102, 106}`, `thinking_high`,
K-D-E, 14 aa tag) in 150-CIF subbatches (~12-16 min each), rotating seeds on
every subbatch and atomically dropping finished `*_generated.cif` files into
`<DATA_ROOT>/peptide_tag/runs/rfd4_10h_refill/incoming_cifs/` for Tier-3
ingestion by `work_10h_streamer.py`.

Safety & priority guards:
  - Auto-stops cleanly once `cloud2_budget_status.json` reports
    `remaining_cr <= --stop-credits` (default 30.0 cr, ~2h before .drain_mode).
  - Between EVERY subbatch, invokes `dll4_c3_auto_queue.py --sync-and-run`
    with priority (via non-blocking check / lockfile).
  - Before EVERY subbatch, verifies free VRAM >= `--min-free-vram-mib`
    (default 24576 MiB = 24 GiB) AND no active AF3/DLL4 process on GPU 0.
  - Uses `start_new_session=True` + `os.killpg` cleanup on child timeout/signal.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from typing import Any

DEFAULT_RFD4_BIN = Path("<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate")
DEFAULT_PREP_PY = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
DEFAULT_REPO_ROOT = Path("<DATA_ROOT>/protein-design/peptide_tag")
DEFAULT_RFD4_BASE = Path("<DATA_ROOT>/peptide_tag/runs/wave12a_rfd4_hmid_2026-12-20")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/rfd4_10h_refill")
DEFAULT_INCOMING_CIFS = DEFAULT_OUT_ROOT / "incoming_cifs"
DEFAULT_BUDGET_JSON = Path("<DATA_ROOT>/peptide_tag/runs/cloud2_budget_status.json")
DEFAULT_AF3_INBOX = Path("<DATA_ROOT>/peptide_tag/runs/work_a100_af3_inbox")
DEFAULT_DLL4_SCRIPT = DEFAULT_REPO_ROOT / "scripts" / "burst" / "dll4_c3_auto_queue.py"

LENGTHS = (94, 98, 102, 106)
DEFAULT_STOP_CREDITS = 30.0
DEFAULT_MIN_FREE_VRAM_MIB = 24576
DEFAULT_START_SEED = 25001

_STOP_REQUESTED = False
_ACTIVE_PROC: subprocess.Popen[Any] | None = None


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(msg: str) -> None:
    print(f"[{_utc_now()}] [rfd4-feeder] {msg}", flush=True)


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


def _terminate_pg(proc: subprocess.Popen[Any], grace_s: float = 15.0) -> None:
    if proc.poll() is not None:
        return
    try:
        pgid = os.getpgid(proc.pid)
        os.killpg(pgid, signal.SIGTERM)
        proc.wait(timeout=grace_s)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
        except ProcessLookupError:
            return
        proc.wait(timeout=grace_s)
    except ProcessLookupError:
        return


def _handle_signal(signum: int, _frame: Any) -> None:
    global _STOP_REQUESTED
    _STOP_REQUESTED = True
    _log(f"SIGNAL {signum} received — terminating active child cleanly")
    if _ACTIVE_PROC is not None:
        _terminate_pg(_ACTIVE_PROC)


def should_stop_rfd4_for_budget(
    budget_json: Path | None,
    *,
    stop_credits: float = DEFAULT_STOP_CREDITS,
) -> tuple[bool, float | None]:
    """Return (should_stop, remaining_cr). Stops cleanly when remaining_cr <= stop_credits."""
    if budget_json is None or not budget_json.is_file():
        return False, None
    try:
        data = json.loads(budget_json.read_text(encoding="utf-8"))
        rem = data.get("remaining_cr")
        if rem is None:
            return False, None
        rem_f = float(rem)
        return rem_f <= float(stop_credits), rem_f
    except Exception as exc:
        _log(f"[WARN] Could not parse budget JSON {budget_json}: {exc!r}")
        return False, None


def query_gpu_free_vram_mib(gpu_index: int = 0) -> int:
    proc = subprocess.run(
        [
            "nvidia-smi",
            "-i", str(int(gpu_index)),
            "--query-gpu=memory.free",
            "--format=csv,noheader,nounits",
        ],
        capture_output=True,
        text=True,
        check=True,
        timeout=15,
    )
    return int(proc.stdout.strip().splitlines()[0].strip())


def has_active_af3_or_dll4_on_gpu() -> bool:
    proc = subprocess.run(
        ["ps", "-eo", "args"],
        capture_output=True,
        text=True,
        check=False,
        timeout=10,
    )
    for line in proc.stdout.splitlines():
        if "dll4_c3_auto_queue.py" in line:
            return True
        if "run_alphafold.py" in line:
            # Ignore CPU-only MSA data pipeline runs (do not touch GPU VRAM/compute).
            if "--run_inference=false" in line or "--norun_inference" in line:
                continue
            return True
    return False


def has_ready_af3_inbox_wave(inbox_dir: Path) -> bool:
    if not inbox_dir.is_dir():
        return False
    return any(inbox_dir.glob("*/.ready"))


def _run_cmd_pg(cmd: list[str], *, env: dict[str, str], timeout_s: float, label: str) -> int:
    global _ACTIVE_PROC
    _log(f"RUN {label}: {' '.join(cmd)}")
    proc = subprocess.Popen(cmd, start_new_session=True, env=env)
    _ACTIVE_PROC = proc
    try:
        rc = proc.wait(timeout=timeout_s)
    except BaseException:
        _terminate_pg(proc)
        raise
    finally:
        _ACTIVE_PROC = None
    _log(f"DONE {label} rc={rc}")
    return rc


def stage_subbatch_cifs_to_incoming(sub_out_dir: Path, incoming_dir: Path, tag_prefix: str) -> int:
    """Atomically symlink/copy finished `*_generated.cif` files into incoming_cifs/."""
    incoming_dir.mkdir(parents=True, exist_ok=True)
    n_staged = 0
    for cp in sorted(sub_out_dir.rglob("*_generated.cif")):
        if not cp.is_file() or cp.stat().st_size < 1000:
            continue
        dst_name = f"{tag_prefix}__{cp.stem}.cif"
        dst = incoming_dir / dst_name
        if dst.exists():
            continue
        tmp = incoming_dir / f".{dst_name}.tmp"
        shutil.copy2(cp, tmp)
        os.replace(tmp, dst)
        n_staged += 1
    return n_staged


def main() -> int:
    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gpu", type=int, default=0)
    ap.add_argument("--rfd4-bin", type=Path, default=DEFAULT_RFD4_BIN)
    ap.add_argument("--rfd4-base", type=Path, default=DEFAULT_RFD4_BASE)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--incoming-cifs", type=Path, default=DEFAULT_INCOMING_CIFS)
    ap.add_argument("--budget-json", type=Path, default=DEFAULT_BUDGET_JSON)
    ap.add_argument("--af3-inbox", type=Path, default=DEFAULT_AF3_INBOX)
    ap.add_argument("--dll4-script", type=Path, default=DEFAULT_DLL4_SCRIPT)
    ap.add_argument("--stop-credits", type=float, default=DEFAULT_STOP_CREDITS)
    ap.add_argument("--min-free-vram-mib", type=int, default=DEFAULT_MIN_FREE_VRAM_MIB)
    ap.add_argument("--start-seed", type=int, default=DEFAULT_START_SEED)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--num-replicates", type=int, default=150)
    ap.add_argument("--max-subbatches", type=int, default=0, help="0 = run until budget stop_credits.")
    args = ap.parse_args()

    if not args.rfd4_bin.is_file():
        raise FileNotFoundError(f"Missing rfd4-generate binary: {args.rfd4_bin}")

    args.out_root.mkdir(parents=True, exist_ok=True)
    args.incoming_cifs.mkdir(parents=True, exist_ok=True)
    state_path = args.out_root / "feeder_state.json"
    if state_path.is_file():
        state = json.loads(state_path.read_text(encoding="utf-8"))
    else:
        state = {
            "created_utc": _utc_now(),
            "next_idx": 0,
            "completed_subbatches": [],
            "total_cifs_staged": 0,
        }

    base_env = dict(os.environ)
    base_env["CUDA_VISIBLE_DEVICES"] = str(int(args.gpu))
    base_env["HF_HOME"] = "<DATA_ROOT>/hf_cache"
    base_env["HF_HUB_CACHE"] = "<DATA_ROOT>/hf_cache/hub"
    base_env["HF_HUB_OFFLINE"] = "1"
    base_env["TMPDIR"] = "<DATA_ROOT>/tmp"

    ran_this_session = 0
    while not _STOP_REQUESTED:
        stop, rem_cr = should_stop_rfd4_for_budget(args.budget_json, stop_credits=args.stop_credits)
        if stop:
            _log(f"AUTO-STOP: remaining_cr={rem_cr} <= stop_credits={args.stop_credits}")
            state["stop_reason"] = f"budget_remaining_cr={rem_cr}"
            state["updated_utc"] = _utc_now()
            _atomic_write_json(state_path, state)
            return 0

        if args.max_subbatches > 0 and ran_this_session >= args.max_subbatches:
            _log(f"AUTO-STOP: reached max_subbatches={args.max_subbatches}")
            return 0

        # Priority 1: DLL4-C3 auto queue check between subbatches
        if args.dll4_script.is_file() and not has_active_af3_or_dll4_on_gpu():
            try:
                _run_cmd_pg(
                    [str(DEFAULT_PREP_PY), str(args.dll4_script), "--sync-and-run", "--gpu-device", str(int(args.gpu))],
                    env=base_env,
                    timeout_s=3600.0,
                    label="dll4_c3_priority_check",
                )
            except Exception as exc:
                _log(f"[WARN] dll4_c3 check error (continuing): {exc!r}")

        # Wait if AF3/DLL4 busy or VRAM < 24 GiB
        while not _STOP_REQUESTED:
            if has_active_af3_or_dll4_on_gpu() or has_ready_af3_inbox_wave(args.af3_inbox):
                _log("WAIT: AF3/DLL4 active or inbox wave ready on work:0; sleeping 30s")
                time.sleep(30.0)
                continue
            try:
                free_mib = query_gpu_free_vram_mib(args.gpu)
            except Exception as exc:
                _log(f"[WARN] nvidia-smi query failed: {exc!r}; sleeping 30s")
                time.sleep(30.0)
                continue
            if free_mib < args.min_free_vram_mib:
                _log(f"WAIT: GPU {args.gpu} free VRAM {free_mib} MiB < {args.min_free_vram_mib} MiB; sleeping 30s")
                time.sleep(30.0)
                continue
            break

        if _STOP_REQUESTED:
            break

        idx = int(state["next_idx"])
        length = LENGTHS[idx % len(LENGTHS)]
        seed = int(args.start_seed) + idx
        sub_tag = f"sb{idx:04d}_L{length}_s{seed}"
        yaml_path = args.rfd4_base / "yamls" / f"w12a_armB_spy003_csec_helix_L{length}.yaml"
        if not yaml_path.is_file():
            raise FileNotFoundError(f"Missing RFD4 YAML: {yaml_path}")
        sub_out = args.out_root / "raw_subbatches" / sub_tag
        sub_out.mkdir(parents=True, exist_ok=True)

        t0 = time.monotonic()
        cmd = [
            str(args.rfd4_bin),
            f"inputs={yaml_path}",
            "recycle_strategy=thinking_high",
            f"num_replicates={int(args.num_replicates)}",
            f"batch_size={int(args.batch_size)}",
            f"seed={seed}",
            "prevalidate_inputs=true",
            "compile_lengths=null",
            f"out_dir={sub_out}",
        ]
        rc = _run_cmd_pg(cmd, env=base_env, timeout_s=3600.0, label=sub_tag)
        wall = round(time.monotonic() - t0, 2)
        if rc != 0:
            raise RuntimeError(f"RFD4 subbatch {sub_tag} failed rc={rc} after {wall:.1f}s")

        n_staged = stage_subbatch_cifs_to_incoming(sub_out, args.incoming_cifs, sub_tag)
        state["next_idx"] = idx + 1
        state["total_cifs_staged"] = int(state.get("total_cifs_staged", 0)) + n_staged
        state["completed_subbatches"].append({
            "sub_tag": sub_tag,
            "length": length,
            "seed": seed,
            "n_replicates": int(args.num_replicates),
            "n_staged": n_staged,
            "wall_sec": wall,
            "remaining_cr": rem_cr,
            "completed_utc": _utc_now(),
        })
        state["updated_utc"] = _utc_now()
        _atomic_write_json(state_path, state)
        _log(f"STAGED {sub_tag}: n_staged={n_staged} wall={wall:.1f}s total_staged={state['total_cifs_staged']} rem_cr={rem_cr}")
        ran_this_session += 1

    return 130 if _STOP_REQUESTED else 0


if __name__ == "__main__":
    raise SystemExit(main())
