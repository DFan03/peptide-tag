#!/usr/bin/env python3
"""Zero-gap continuous GPU queue & AF3-inbox daemon for cloud2 (5x RTX 4090).

Architecture (work-CPU + cloud2-GPU split):
  - `queue.json` (default: ONLY express batch A1, 30 anchor BBs with
    --mpnn-gpus 0,1,2,3,4 to light up all 5 GPUs immediately).
  - `cloud2_af3_inbox/<wave_id>/` (primary steady-state feed): `work` runs
    heavy CPU Step-1 (Rosetta FastRelax + PROPKA3) across 128+ cores, pushes
    compact (<5 MB) bundles with `selected_catchers_w12a_v3.json` (at root or
    under `preaf3/`) and touches `.ready`. This daemon IMMEDIATELY launches
    pure 5-GPU AF3 (`--skip-step1`) + Stage-1A + handoff into
    `<DATA_ROOT>/peptide_tag/runs/cloud2_batch_<wave_id>/`.
  - Attaches cleanly to any already-alive `<out_root>/launcher.pid` without
    double-launching.
  - Optional zero-bubble overlap: if an explicit `queue.json` batch opts in with
    `"allow_cpu_overlap": true`, pre-starts its `--step1-only --mpnn-gpus ""`
    while active batch `k` is in Step-2 AF3.
  - When idle, polls both `queue.json` and `cloud2_af3_inbox/` every
    `--idle-poll-sec` seconds while `pt-cloud2-greedy-slot{1,2}` keep GPUs
    saturated on Stage-2 MD.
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

DEFAULT_REPO_ROOT = Path("<DATA_ROOT>/protein-design/peptide_tag")
DEFAULT_PREP_PY = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
DEFAULT_RUNS_ROOT = Path("<DATA_ROOT>/peptide_tag/runs")
DEFAULT_QUEUE_DIR = DEFAULT_RUNS_ROOT / "cloud2_queue"
DEFAULT_INBOX_DIR = DEFAULT_RUNS_ROOT / "cloud2_af3_inbox"
DEFAULT_AF3_ACTIVE_MARKER = DEFAULT_RUNS_ROOT / ".af3_active_all"
DEFAULT_MANIFEST_W10O = DEFAULT_RUNS_ROOT / "wave10o_unused_v311" / "w10o_unused_manifest.json"
DEFAULT_PDB_DIR_W10O = DEFAULT_RUNS_ROOT / "wave10o_unused_v311" / "pdbs"

_STOP_REQUESTED = False


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(msg: str) -> None:
    print(f"[{_utc_now()}] [c2-queue] {msg}", flush=True)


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


def _read_json(path: Path, default: Any = None) -> Any:
    if not path.is_file():
        return default
    return json.loads(path.read_text(encoding="utf-8"))


def _handle_signal(signum: int, _frame: Any) -> None:
    global _STOP_REQUESTED
    _log(f"SIGNAL {signum} received — stopping daemon loop cleanly (leaving active child running)")
    _STOP_REQUESTED = True


def is_pid_alive(pid: int, *, expected_token: str = "run_cloud2_sharded_v311") -> bool:
    """Return True if pid is alive and (when /proc is readable) matches expected_token."""
    if pid <= 0:
        return False
    try:
        os.kill(pid, 0)
    except (ProcessLookupError, PermissionError, OSError):
        return False
    cmdline_p = Path(f"/proc/{pid}/cmdline")
    if cmdline_p.is_file():
        try:
            cmdline = cmdline_p.read_bytes().decode("utf-8", errors="ignore")
            if cmdline and expected_token and expected_token not in cmdline:
                return False
        except OSError:
            pass
    return True


def read_live_launcher_pid(out_root: Path) -> int | None:
    pid_file = out_root / "launcher.pid"
    if not pid_file.is_file():
        return None
    try:
        pid = int(pid_file.read_text(encoding="utf-8").strip())
    except (ValueError, OSError):
        return None
    return pid if is_pid_alive(pid) else None


def is_in_step2_or_later(out_root: Path, af3_active_marker: Path = DEFAULT_AF3_ACTIVE_MARKER) -> bool:
    """Detect when active batch has finished Step 1 or entered AF3 Step 2."""
    if (out_root / ".done_step1").is_file():
        return True
    if (out_root / "preaf3" / "selected_catchers_w12a_v3.json").is_file():
        return True
    if (out_root / "af3_shards").is_dir():
        return True
    candidates: list[Path] = []
    if af3_active_marker.is_file():
        candidates.append(af3_active_marker)
    parent = af3_active_marker.parent
    if parent.is_dir():
        candidates.extend(sorted(parent.glob(".af3_active_gpu*")))
    for mpath in candidates:
        try:
            txt = mpath.read_text(encoding="utf-8", errors="ignore")
            if str(out_root) in txt and "step1_gpu_mpnn" not in txt:
                return True
        except OSError:
            pass
    return False


def is_step1_ready(out_root: Path) -> bool:
    return (out_root / ".done_step1").is_file() and (
        out_root / "preaf3" / "selected_catchers_w12a_v3.json"
    ).is_file()


def is_merge_done(out_root: Path) -> bool:
    return (out_root / ".done_merge").is_file()


def is_batch_done(out_root: Path) -> bool:
    return (out_root / ".done_handoff").is_file()


def build_express_a1_queue(
    *,
    runs_root: Path = DEFAULT_RUNS_ROOT,
    manifest_w10o: Path = DEFAULT_MANIFEST_W10O,
    pdb_dir_w10o: Path = DEFAULT_PDB_DIR_W10O,
    gpus: str = "0,1,2,3,4",
    slice_end: int = 30,
) -> dict[str, Any]:
    """Build default cloud2 queue.json: ONLY tiny express A1 (30 anchor BBs, GPU MPNN).

    Heavy CPU Step-1 batches (B1..B6, C1..C23) run on `work`'s 128+ free CPU cores
    and stream `.ready` wave bundles into `cloud2_af3_inbox/`.
    """
    out_root = runs_root / "cloud2_batchA1_express"
    return {
        "version": "2.0-hybrid-work-cpu-cloud2-gpu",
        "created_utc": _utc_now(),
        "notes": (
            "Express A1 lights up all 5x RTX 4090s immediately with --mpnn-gpus 0,1,2,3,4. "
            "Steady-state waves arrive in cloud2_af3_inbox/<wave_id>/ from work (128+ CPUs) "
            "and execute pure 5-GPU AF3 (--skip-step1) + Stage-1A + handoff."
        ),
        "batches": [
            {
                "batch_id": "cloud2_batchA1_express",
                "out_root": str(out_root),
                "mode": "express_full",
                "allow_cpu_overlap": False,
                "mpnn_gpus": gpus,
                "gpus": gpus,
                "args": [
                    "--manifest", str(manifest_w10o),
                    "--pdb-dir", str(pdb_dir_w10o),
                    "--tier", "anchor",
                    "--tier-slice-start", "0",
                    "--tier-slice-end", str(slice_end),
                    "--gpus", gpus,
                    "--num-batches", "6",
                    "--max-cands-per-bb", "24",
                    "--workers-preaf3", "48",
                    "--workers-s1a", "32",
                ],
            }
        ],
    }


def discover_inbox_waves(
    inbox_dir: Path,
    runs_root: Path,
    *,
    gpus: str = "0,1,2,3,4",
    workers_s1a: int = 24,
) -> list[dict[str, Any]]:
    """Discover unconsumed `.ready` pre-computed Step-1 wave bundles pushed from `work`."""
    if not inbox_dir.is_dir():
        return []
    waves: list[dict[str, Any]] = []
    for child in sorted(inbox_dir.iterdir()):
        if not child.is_dir():
            continue
        if any(child.glob(".claimed_by_*")):
            continue
        ready_flag = child / ".ready"
        if not ready_flag.is_file():
            continue
        sel_a = child / "preaf3" / "selected_catchers_w12a_v3.json"
        sel_b = child / "selected_catchers_w12a_v3.json"
        sel_src = sel_a if sel_a.is_file() else (sel_b if sel_b.is_file() else None)
        if sel_src is None:
            continue
        wave_id = child.name
        batch_id = wave_id if wave_id.startswith("cloud2_batch") else f"cloud2_batch_{wave_id}"
        meta = _read_json(child / "wave_meta.json", {}) or {}
        tier = str(meta.get("tier", "all"))
        if tier not in ("anchor", "trackc", "all"):
            tier = "all"
        out_root = runs_root / batch_id
        waves.append({
            "batch_id": batch_id,
            "wave_id": wave_id,
            "tier": tier,
            "inbox_wave_dir": str(child),
            "inbox_sel_json": str(sel_src),
            "out_root": str(out_root),
            "mode": "inbox_skip_step1",
            "allow_cpu_overlap": False,
            "gpus": str(meta.get("gpus", gpus)),
            "args": [
                "--tier", tier,
                "--gpus", str(meta.get("gpus", gpus)),
                "--workers-s1a", str(int(meta.get("workers_s1a", workers_s1a))),
            ],
        })
    return waves


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)


def coalesce_ready_inbox_waves(
    candidates: list[dict[str, Any]],
    runs_root: Path,
    *,
    max_coalesce_cands: int = 100,
    default_gpus: str = "0,1,2,3,4",
    workers_s1a: int = 24,
    dry_run: bool = False,
) -> dict[str, Any] | None:
    """Coalesce >= 2 compatible ready inbox waves into one GPU batch (up to max_coalesce_cands).

    Deduplicates catcher_id across waves (first-seen wins) and marks every consumed
    source wave directory with `.claimed_by_<merged_id>`.
    Returns the coalesced batch dict if >= 2 waves were merged, else None.
    """
    if max_coalesce_cands <= 0 or len(candidates) < 2:
        return None
    target_tier = str(candidates[0].get("tier", "all"))
    target_gpus = str(candidates[0].get("gpus", default_gpus))
    chosen: list[tuple[dict[str, Any], list[dict[str, Any]], int]] = []
    merged_cands: list[dict[str, Any]] = []
    seen_cids: set[str] = set()
    n_raw = 0
    n_dups = 0
    merged_ss_by_uid: dict[str, Any] = {}

    for wave in candidates:
        if str(wave.get("tier", "all")) != target_tier:
            continue
        if str(wave.get("gpus", default_gpus)) != target_gpus:
            continue
        sel_p = Path(wave["inbox_sel_json"])
        if not sel_p.is_file():
            continue
        try:
            items = _read_json(sel_p, [])
        except Exception as exc:
            _log(f"COALESCE SKIP corrupt JSON {sel_p}: {exc}")
            continue
        if not isinstance(items, list) or not items:
            continue
        new_items: list[dict[str, Any]] = []
        wave_dups = 0
        for row in items:
            if not isinstance(row, dict) or not row.get("catcher_id"):
                continue
            cid = str(row["catcher_id"])
            if cid in seen_cids or any(str(x["catcher_id"]) == cid for x in new_items):
                wave_dups += 1
                continue
            new_items.append(row)
        if chosen and (len(merged_cands) + len(new_items) > max_coalesce_cands):
            break
        if (not chosen) and len(new_items) > max_coalesce_cands:
            return None
        chosen.append((wave, new_items, len(items)))
        for row in new_items:
            seen_cids.add(str(row["catcher_id"]))
            merged_cands.append(row)
        n_raw += len(items)
        n_dups += wave_dups

    if len(chosen) < 2:
        return None

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    merged_id = f"coalesced_{stamp}_{len(chosen)}w_{len(merged_cands)}c"
    batch_id = f"cloud2_batch_{merged_id}"
    out_root = runs_root / batch_id
    suffix = 1
    while out_root.exists():
        suffix += 1
        merged_id = f"coalesced_{stamp}_{len(chosen)}w_{len(merged_cands)}c_{suffix}"
        batch_id = f"cloud2_batch_{merged_id}"
        out_root = runs_root / batch_id

    source_wave_ids = [str(w["wave_id"]) for w, _, _ in chosen]
    meta = {
        "batch_id": batch_id,
        "merged_id": merged_id,
        "tier": target_tier,
        "gpus": target_gpus,
        "source_wave_ids": source_wave_ids,
        "n_waves": len(chosen),
        "n_raw": n_raw,
        "n_deduped": len(merged_cands),
        "n_dups_dropped": n_dups,
        "max_coalesce_cands": max_coalesce_cands,
        "created_utc": _utc_now(),
    }
    if not dry_run:
        preaf3_dir = out_root / "preaf3"
        preaf3_dir.mkdir(parents=True, exist_ok=True)
        _atomic_write_json(preaf3_dir / "selected_catchers_w12a_v3.json", merged_cands)
        for wave, _, _ in chosen:
            step0_src = Path(wave["inbox_wave_dir"]) / "step0_classification.json"
            if step0_src.is_file():
                try:
                    s0 = _read_json(step0_src, {}) or {}
                    merged_ss_by_uid.update(dict(s0.get("ss_by_uid") or {}))
                except Exception:
                    pass
        if merged_ss_by_uid:
            _atomic_write_json(
                out_root / "step0_classification.json",
                {"tier": target_tier, "ss_by_uid": merged_ss_by_uid},
            )
        _atomic_write_json(out_root / "coalesced_meta.json", meta)
        _atomic_write_text(
            out_root / ".done_step1",
            f"rc=0\nsource=cloud2_af3_inbox_coalesced\nmerged_id={merged_id}\n"
            f"n_waves={len(chosen)}\nn_selected={len(merged_cands)}\n",
        )
        for wave, new_items, orig_n in chosen:
            claim_path = Path(wave["inbox_wave_dir"]) / f".claimed_by_{merged_id}"
            _atomic_write_text(
                claim_path,
                json.dumps(
                    {
                        "merged_id": merged_id,
                        "batch_id": batch_id,
                        "out_root": str(out_root),
                        "wave_id": wave["wave_id"],
                        "n_orig": orig_n,
                        "n_kept": len(new_items),
                        "claimed_utc": _utc_now(),
                    },
                    indent=2,
                )
                + "\n",
            )
    _log(
        f"COALESCED {len(chosen)} waves -> {batch_id} "
        f"(raw={n_raw} deduped={len(merged_cands)} dups={n_dups} tier={target_tier} sources={source_wave_ids})"
    )
    return {
        "batch_id": batch_id,
        "wave_id": merged_id,
        "tier": target_tier,
        "out_root": str(out_root),
        "mode": "coalesced_skip_step1",
        "is_coalesced": True,
        "source_wave_ids": source_wave_ids,
        "allow_cpu_overlap": False,
        "gpus": target_gpus,
        "args": [
            "--tier", target_tier,
            "--gpus", target_gpus,
            "--workers-s1a", str(int(workers_s1a)),
        ],
    }


def stage_inbox_wave_into_out_root(batch: dict[str, Any]) -> Path:
    """Copy/link inbox Step-1 bundle into out_root so --skip-step1 runs fail-closed."""
    out_root = Path(batch["out_root"])
    preaf3_dir = out_root / "preaf3"
    preaf3_dir.mkdir(parents=True, exist_ok=True)
    sel_src = Path(batch["inbox_sel_json"])
    if not sel_src.is_file():
        raise FileNotFoundError(f"Missing inbox selected_catchers JSON: {sel_src}")
    dst_sel = preaf3_dir / "selected_catchers_w12a_v3.json"
    if not dst_sel.is_file():
        shutil.copy2(sel_src, dst_sel)

    inbox_dir = Path(batch["inbox_wave_dir"])
    # Preserve optional step0_classification.json (for fold_class/ss_class enrichment)
    step0_src = inbox_dir / "step0_classification.json"
    if step0_src.is_file() and not (out_root / "step0_classification.json").is_file():
        shutil.copy2(step0_src, out_root / "step0_classification.json")

    # Preserve optional relaxed_pdbs/ directory via symlink if present
    rel_src = inbox_dir / "relaxed_pdbs"
    rel_dst = out_root / "relaxed_pdbs"
    if rel_src.is_dir() and not rel_dst.exists():
        rel_dst.symlink_to(rel_src.resolve())

    # Copy or create .done_step1 sentinel atomically
    done_s1 = out_root / ".done_step1"
    if not done_s1.is_file():
        src_done = inbox_dir / ".done_step1"
        if src_done.is_file():
            shutil.copy2(src_done, done_s1)
        else:
            sel_items = _read_json(dst_sel, [])
            fd, tmp = tempfile.mkstemp(prefix=".done_step1.", suffix=".tmp", dir=str(out_root))
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write(f"rc=0\nsource=cloud2_af3_inbox\nwave_id={batch.get('wave_id')}\nn_selected={len(sel_items)}\n")
                fh.flush()
                os.fsync(fh.fileno())
            os.replace(tmp, done_s1)
    return out_root


def _strip_arg_flag(args: list[str], flag: str, *, takes_value: bool) -> list[str]:
    out: list[str] = []
    i = 0
    while i < len(args):
        if args[i] == flag:
            i += 2 if takes_value else 1
            continue
        out.append(args[i])
        i += 1
    return out


def build_runner_cmd(
    batch: dict[str, Any],
    *,
    prep_py: Path,
    runner_script: Path,
    mode: str,
) -> list[str]:
    """Build exact subprocess CLI for run_cloud2_sharded_v311.py.

    mode in {'full', 'full_af3_only', 'step1_only', 'skip_step1', 'skip_step1_af3_only', 'stage1a_only'}.
    """
    out_root = str(batch["out_root"])
    base_args = [str(x) for x in batch.get("args", [])]
    base_args = _strip_arg_flag(base_args, "--out-root", takes_value=True)
    base_args = _strip_arg_flag(base_args, "--step1-only", takes_value=False)
    base_args = _strip_arg_flag(base_args, "--skip-step1", takes_value=False)
    base_args = _strip_arg_flag(base_args, "--af3-only", takes_value=False)
    base_args = _strip_arg_flag(base_args, "--stage1a-only", takes_value=False)
    base_args = _strip_arg_flag(base_args, "--mpnn-gpus", takes_value=True)

    cmd = [str(prep_py), str(runner_script), *base_args, "--out-root", out_root]
    if mode == "step1_only":
        ov_w = batch.get("overlap_workers_preaf3")
        if ov_w:
            cmd = _strip_arg_flag(cmd, "--workers-preaf3", takes_value=True)
            cmd.extend(["--workers-preaf3", str(int(ov_w))])
        cmd.extend(["--step1-only", "--mpnn-gpus", ""])
    elif mode == "skip_step1":
        cmd.append("--skip-step1")
    elif mode == "skip_step1_af3_only":
        cmd.extend(["--skip-step1", "--af3-only"])
    elif mode == "stage1a_only":
        cmd.append("--stage1a-only")
    elif mode in ("full", "full_af3_only"):
        mg = str(batch.get("mpnn_gpus", "")).strip()
        if mg:
            cmd.extend(["--mpnn-gpus", mg])
        if mode == "full_af3_only":
            cmd.append("--af3-only")
    else:
        raise ValueError(f"Unsupported launch mode: {mode!r}")
    return cmd


class Cloud2ContinuousQueue:
    """Stateful scheduler managing active GPU batch + optional CPU Step-1 prewarm."""

    def __init__(
        self,
        *,
        queue_dir: Path,
        inbox_dir: Path,
        runs_root: Path,
        prep_py: Path,
        runner_script: Path,
        default_gpus: str = "0,1,2,3,4",
        workers_s1a: int = 24,
        max_coalesce_cands: int = 100,
        af3_active_marker: Path = DEFAULT_AF3_ACTIVE_MARKER,
        async_stage1a: bool = True,
        dry_run: bool = False,
    ) -> None:
        self.queue_dir = queue_dir
        self.queue_json = queue_dir / "queue.json"
        self.state_json = queue_dir / "state.json"
        self.status_json = queue_dir / "status.json"
        self.inbox_dir = inbox_dir
        self.runs_root = runs_root
        self.prep_py = prep_py
        self.runner_script = runner_script
        self.default_gpus = default_gpus
        self.workers_s1a = workers_s1a
        self.max_coalesce_cands = max_coalesce_cands
        self.af3_active_marker = af3_active_marker
        self.async_stage1a = async_stage1a
        self.dry_run = dry_run

        self.active_gpu: dict[str, Any] | None = None
        self.active_gpu_proc: subprocess.Popen[Any] | None = None
        self.prewarm_cpu: dict[str, Any] | None = None
        self.prewarm_cpu_proc: subprocess.Popen[Any] | None = None
        self.post_cpu_jobs: dict[str, dict[str, Any]] = {}
        self.post_cpu_procs: dict[str, subprocess.Popen[Any]] = {}
        self.state: dict[str, Any] = _read_json(self.state_json, None) or {
            "completed": {},
            "failed": {},
            "attached_history": [],
            "coalesced_batches": {},
        }
        self.state.setdefault("coalesced_batches", {})

    def _save_state(self) -> None:
        if not self.dry_run:
            _atomic_write_json(self.state_json, self.state)

    def _load_all_batches(self) -> list[dict[str, Any]]:
        q_data = _read_json(self.queue_json, {}) or {}
        explicit = list(q_data.get("batches", []))
        persisted_coalesced = list((self.state.get("coalesced_batches") or {}).values())
        inbox = discover_inbox_waves(
            self.inbox_dir,
            self.runs_root,
            gpus=self.default_gpus,
            workers_s1a=self.workers_s1a,
        )
        seen_ids: set[str] = set()
        merged: list[dict[str, Any]] = []
        for b in (*explicit, *persisted_coalesced, *inbox):
            bid = str(b["batch_id"])
            if bid in seen_ids:
                continue
            seen_ids.add(bid)
            merged.append(b)
        return merged

    def _launch_batch(self, batch: dict[str, Any], *, mode: str) -> subprocess.Popen[Any] | None:
        out_root = Path(batch["out_root"])
        out_root.mkdir(parents=True, exist_ok=True)
        if batch.get("mode") == "inbox_skip_step1" and mode in ("skip_step1", "skip_step1_af3_only"):
            stage_inbox_wave_into_out_root(batch)
        cmd = build_runner_cmd(
            batch,
            prep_py=self.prep_py,
            runner_script=self.runner_script,
            mode=mode,
        )
        _log(f"LAUNCH [{mode}] {batch['batch_id']}: {' '.join(cmd)}")
        if self.dry_run:
            return None
        if mode == "step1_only":
            log_path = out_root / "step1_overlap.log"
            pid_file = out_root / "step1_overlap.pid"
        elif mode == "stage1a_only":
            log_path = out_root / "stage1a_async.log"
            pid_file = out_root / "stage1a_async.pid"
        else:
            log_path = out_root / "launcher.log"
            pid_file = out_root / "launcher.pid"
        env = dict(os.environ)
        env["PYTHONUNBUFFERED"] = "1"
        env["TMPDIR"] = "<DATA_ROOT>/tmp" if Path("<DATA_ROOT>/tmp").is_dir() else env.get("TMPDIR", "/tmp")
        if mode in ("step1_only", "stage1a_only"):
            env["CUDA_VISIBLE_DEVICES"] = ""
        with open(log_path, "a", encoding="utf-8") as log_fh:
            proc = subprocess.Popen(
                cmd,
                start_new_session=True,
                env=env,
                stdout=log_fh,
                stderr=subprocess.STDOUT,
            )
        pid_file.write_text(f"{proc.pid}\n", encoding="utf-8")
        return proc

    def _spawn_async_stage1a(self, batch: dict[str, Any]) -> None:
        bid = str(batch["batch_id"])
        out_root = Path(batch["out_root"])
        if bid in self.post_cpu_jobs:
            return
        # Cap async Stage-1A CPU workers at self.workers_s1a (default 24) so AF3 featurization isn't starved
        capped_batch = dict(batch)
        b_args = list(capped_batch.get("args", []))
        cur_w = self.workers_s1a
        if "--workers-s1a" in b_args:
            idx = b_args.index("--workers-s1a")
            if idx + 1 < len(b_args):
                try:
                    cur_w = min(int(b_args[idx + 1]), int(self.workers_s1a))
                except ValueError:
                    cur_w = int(self.workers_s1a)
            b_args = _strip_arg_flag(b_args, "--workers-s1a", takes_value=True)
        b_args.extend(["--workers-s1a", str(cur_w)])
        capped_batch["args"] = b_args
        proc = self._launch_batch(capped_batch, mode="stage1a_only")
        self.post_cpu_jobs[bid] = {
            "batch_id": bid,
            "out_root": str(out_root),
            "pid": proc.pid if proc is not None else -1,
            "workers_s1a": cur_w,
            "started_utc": _utc_now(),
        }
        if proc is not None:
            self.post_cpu_procs[bid] = proc
        _log(f"ASYNC STAGE-1A SPAWNED for {bid} workers_s1a={cur_w} (GPUs immediately free for next wave)")

    def _poll_active(self) -> None:
        # 1. Poll any background async Stage-1A CPU jobs
        for bid in list(self.post_cpu_jobs.keys()):
            job = self.post_cpu_jobs[bid]
            out_root = Path(job["out_root"])
            proc = self.post_cpu_procs.get(bid)
            rc: int | None = None
            if proc is not None:
                rc = proc.poll()
                alive = rc is None
            else:
                alive = is_pid_alive(int(job["pid"]))
            if not alive:
                done = is_batch_done(out_root) or (rc == 0)
                if done:
                    self.state["completed"][bid] = {
                        "completed_utc": _utc_now(),
                        "out_root": str(out_root),
                        "rc": rc if rc is not None else 0,
                        "handoff_sentinel": (out_root / ".done_handoff").is_file(),
                        "async_stage1a": True,
                    }
                    _log(f"COMPLETED (async S1A) {bid} (rc={rc}, sentinel={(out_root / '.done_handoff').is_file()})")
                else:
                    self.state["failed"][bid] = {
                        "failed_utc": _utc_now(),
                        "out_root": str(out_root),
                        "rc": rc,
                        "stage": "stage1a_async",
                    }
                    _log(f"FAILED (async S1A) {bid} (rc={rc})")
                self._save_state()
                self.post_cpu_jobs.pop(bid, None)
                self.post_cpu_procs.pop(bid, None)

        # 2. Poll active GPU job
        if self.active_gpu is not None:
            bid = self.active_gpu["batch_id"]
            out_root = Path(self.active_gpu["out_root"])
            pid = int(self.active_gpu["pid"])
            batch_cfg = self.active_gpu.get("batch_cfg")
            rc = None
            alive = False
            if self.active_gpu_proc is not None:
                rc = self.active_gpu_proc.poll()
                alive = rc is None
            else:
                alive = is_pid_alive(pid)
            if not alive:
                if is_batch_done(out_root):
                    self.state["completed"][bid] = {
                        "completed_utc": _utc_now(),
                        "out_root": str(out_root),
                        "rc": rc if rc is not None else 0,
                        "handoff_sentinel": True,
                    }
                    _log(f"COMPLETED {bid} (rc={rc}, sentinel=True)")
                    self._save_state()
                elif is_merge_done(out_root) and (rc in (0, None)) and batch_cfg is not None:
                    self._spawn_async_stage1a(batch_cfg)
                elif rc == 0:
                    self.state["completed"][bid] = {
                        "completed_utc": _utc_now(),
                        "out_root": str(out_root),
                        "rc": 0,
                        "handoff_sentinel": (out_root / ".done_handoff").is_file(),
                    }
                    _log(f"COMPLETED {bid} (rc=0, sentinel={(out_root / '.done_handoff').is_file()})")
                    self._save_state()
                else:
                    self.state["failed"][bid] = {
                        "failed_utc": _utc_now(),
                        "out_root": str(out_root),
                        "rc": rc,
                    }
                    _log(f"FAILED {bid} (rc={rc}, sentinel=False)")
                    self._save_state()
                self.active_gpu = None
                self.active_gpu_proc = None

        # 3. Poll optional CPU Step-1 prewarm
        if self.prewarm_cpu is not None:
            bid = self.prewarm_cpu["batch_id"]
            out_root = Path(self.prewarm_cpu["out_root"])
            pid = int(self.prewarm_cpu["pid"])
            rc = None
            alive = False
            if self.prewarm_cpu_proc is not None:
                rc = self.prewarm_cpu_proc.poll()
                alive = rc is None
            else:
                alive = is_pid_alive(pid)
            if not alive:
                _log(f"PREWARM_STEP1 EXITED {bid} (rc={rc}, step1_ready={is_step1_ready(out_root)})")
                self.prewarm_cpu = None
                self.prewarm_cpu_proc = None

    def step(self) -> dict[str, Any]:
        """Execute one scheduling tick and return status summary."""
        batches = self._load_all_batches()
        self._poll_active()

        # 1. Mark any externally completed batches
        for b in batches:
            bid = str(b["batch_id"])
            out_root = Path(b["out_root"])
            if bid not in self.state["completed"] and is_batch_done(out_root):
                self.state["completed"][bid] = {
                    "completed_utc": _utc_now(),
                    "out_root": str(out_root),
                    "rc": 0,
                    "handoff_sentinel": True,
                }
                self._save_state()

        # 2. Attach to already-running launcher.pid WITHOUT double-launching!
        #    If .done_merge already exists, AF3 is DONE and only CPU Stage-1A is running:
        #    attach to post_cpu_jobs so GPUs are immediately freed for the next wave!
        if self.active_gpu is None:
            for b in batches:
                bid = str(b["batch_id"])
                if bid in self.state["completed"] or bid in self.state["failed"] or bid in self.post_cpu_jobs:
                    continue
                out_root = Path(b["out_root"])
                live_pid = read_live_launcher_pid(out_root)
                if live_pid is not None:
                    if is_merge_done(out_root) and (not is_batch_done(out_root)):
                        self.post_cpu_jobs[bid] = {
                            "batch_id": bid,
                            "out_root": str(out_root),
                            "pid": live_pid,
                            "attached": True,
                            "attached_from_launcher": True,
                            "started_utc": _utc_now(),
                        }
                        self.state["attached_history"].append(
                            {"batch_id": bid, "pid": live_pid, "role": "post_cpu_stage1a", "utc": _utc_now()}
                        )
                        self._save_state()
                        _log(
                            f"ATTACHED live Stage-1A-phase launcher {bid} PID={live_pid} "
                            "as post_cpu_job (GPUs immediately free!)"
                        )
                        continue
                    self.active_gpu = {
                        "batch_id": bid,
                        "out_root": str(out_root),
                        "pid": live_pid,
                        "attached": True,
                        "started_utc": _utc_now(),
                        "batch_cfg": b,
                    }
                    self.active_gpu_proc = None
                    self.state["attached_history"].append({"batch_id": bid, "pid": live_pid, "utc": _utc_now()})
                    self._save_state()
                    _log(f"ATTACHED cleanly to live {bid} PID={live_pid} (no double-launch)")
                    break

        pending = [
            b for b in batches
            if str(b["batch_id"]) not in self.state["completed"]
            and str(b["batch_id"]) not in self.state["failed"]
            and str(b["batch_id"]) not in self.post_cpu_jobs
        ]

        # 2b. If any pending batch already finished merge (.done_merge) without .done_handoff
        #     (e.g., daemon restarted right after --af3-only), kick off its async Stage-1A!
        still_pending: list[dict[str, Any]] = []
        for b in pending:
            bid = str(b["batch_id"])
            out_root = Path(b["out_root"])
            is_active = self.active_gpu is not None and self.active_gpu["batch_id"] == bid
            if (not is_active) and is_merge_done(out_root) and (not is_batch_done(out_root)):
                s1a_pid_f = out_root / "stage1a_async.pid"
                live_s1a = None
                if s1a_pid_f.is_file():
                    try:
                        cand_pid = int(s1a_pid_f.read_text(encoding="utf-8").strip())
                        if is_pid_alive(cand_pid):
                            live_s1a = cand_pid
                    except (ValueError, OSError):
                        pass
                if live_s1a is not None:
                    self.post_cpu_jobs[bid] = {
                        "batch_id": bid,
                        "out_root": str(out_root),
                        "pid": live_s1a,
                        "attached": True,
                        "started_utc": _utc_now(),
                    }
                    _log(f"ATTACHED cleanly to live async Stage-1A {bid} PID={live_s1a}")
                else:
                    self._spawn_async_stage1a(b)
                continue
            still_pending.append(b)
        pending = still_pending

        # 3. If GPU is free, auto-coalesce ready inbox waves (up to max_coalesce_cands) & launch!
        drain_sentinel = self.queue_dir / ".drain_mode"
        if self.active_gpu is None and pending and drain_sentinel.exists():
            _log(f"DRAIN MODE ({drain_sentinel}) active — skipping launch of {len(pending)} pending batch(es)")
        elif self.active_gpu is None and pending:
            nxt = pending[0]
            if (
                self.max_coalesce_cands > 0
                and nxt.get("mode") == "inbox_skip_step1"
                and (not is_merge_done(Path(nxt["out_root"])))
                and read_live_launcher_pid(Path(nxt["out_root"])) is None
            ):
                inbox_ready = [
                    b for b in pending
                    if b.get("mode") == "inbox_skip_step1"
                    and (not is_merge_done(Path(b["out_root"])))
                    and read_live_launcher_pid(Path(b["out_root"])) is None
                ]
                coalesced = coalesce_ready_inbox_waves(
                    inbox_ready,
                    self.runs_root,
                    max_coalesce_cands=self.max_coalesce_cands,
                    default_gpus=self.default_gpus,
                    workers_s1a=self.workers_s1a,
                    dry_run=self.dry_run,
                )
                if coalesced is not None:
                    if not self.dry_run:
                        self.state.setdefault("coalesced_batches", {})[coalesced["batch_id"]] = coalesced
                        self._save_state()
                    consumed_ids = set(coalesced.get("source_wave_ids", []))
                    pending = [
                        coalesced,
                        *[b for b in pending if str(b.get("wave_id", "")) not in consumed_ids],
                    ]
                    batches.append(coalesced)
                    nxt = coalesced

            nxt_id = str(nxt["batch_id"])
            nxt_out = Path(nxt["out_root"])
            if self.prewarm_cpu is not None and self.prewarm_cpu["batch_id"] == nxt_id:
                _log(f"WAIT prewarm_cpu {nxt_id} PID={self.prewarm_cpu['pid']} before --skip-step1")
            else:
                if nxt.get("mode") in ("inbox_skip_step1", "coalesced_skip_step1") or is_step1_ready(nxt_out):
                    launch_mode = "skip_step1_af3_only" if self.async_stage1a else "skip_step1"
                else:
                    launch_mode = "full_af3_only" if self.async_stage1a else "full"
                proc = self._launch_batch(nxt, mode=launch_mode)
                self.active_gpu = {
                    "batch_id": nxt_id,
                    "out_root": str(nxt_out),
                    "pid": proc.pid if proc is not None else -1,
                    "attached": False,
                    "launch_mode": launch_mode,
                    "started_utc": _utc_now(),
                    "batch_cfg": nxt,
                }
                self.active_gpu_proc = proc

        # 4. Optional zero-bubble overlap ONLY for explicit batches with allow_cpu_overlap=true
        if (
            self.active_gpu is not None
            and self.prewarm_cpu is None
            and is_in_step2_or_later(Path(self.active_gpu["out_root"]), self.af3_active_marker)
        ):
            for b in pending:
                bid = str(b["batch_id"])
                if bid == self.active_gpu["batch_id"]:
                    continue
                if not bool(b.get("allow_cpu_overlap", False)):
                    continue
                out_root = Path(b["out_root"])
                if is_step1_ready(out_root):
                    continue
                proc = self._launch_batch(b, mode="step1_only")
                self.prewarm_cpu = {
                    "batch_id": bid,
                    "out_root": str(out_root),
                    "pid": proc.pid if proc is not None else -1,
                    "started_utc": _utc_now(),
                }
                self.prewarm_cpu_proc = proc
                break

        active_gpu_pub = (
            {k: v for k, v in self.active_gpu.items() if k != "batch_cfg"}
            if self.active_gpu is not None
            else None
        )
        status = {
            "updated_utc": _utc_now(),
            "queue_json": str(self.queue_json),
            "inbox_dir": str(self.inbox_dir),
            "n_total_known": len(batches),
            "n_completed": len(self.state["completed"]),
            "n_failed": len(self.state["failed"]),
            "n_pending": len(pending),
            "n_post_cpu_stage1a": len(self.post_cpu_jobs),
            "async_stage1a": self.async_stage1a,
            "active_gpu": active_gpu_pub,
            "prewarm_cpu": self.prewarm_cpu,
            "post_cpu_stage1a": list(self.post_cpu_jobs.values()),
            "pending_ids": [str(b["batch_id"]) for b in pending],
            "completed_ids": sorted(self.state["completed"].keys()),
            "failed_ids": sorted(self.state["failed"].keys()),
            "dry_run": self.dry_run,
        }
        if not self.dry_run:
            _atomic_write_json(self.status_json, status)
        return status


def main() -> int:
    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    ap.add_argument("--inbox-dir", type=Path, default=DEFAULT_INBOX_DIR)
    ap.add_argument("--runs-root", type=Path, default=DEFAULT_RUNS_ROOT)
    ap.add_argument("--prep-py", type=Path, default=DEFAULT_PREP_PY)
    ap.add_argument("--runner-script", type=Path, default=DEFAULT_REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py")
    ap.add_argument("--gpus", type=str, default="0,1,2,3,4")
    ap.add_argument("--workers-s1a", type=int, default=24, help="Cap CPU workers for Stage-1A scoring (default: 24 to avoid starving AF3 featurization).")
    ap.add_argument("--max-coalesce-cands", type=int, default=100, help="Auto-coalesce multiple ready inbox waves up to this many deduped candidates (default: 100; 0 disables).")
    ap.add_argument("--poll-sec", type=float, default=15.0)
    ap.add_argument("--idle-poll-sec", type=float, default=30.0)
    ap.add_argument("--init-express-queue", action="store_true", help="Write default express A1 queue.json (30 anchor BBs, GPU MPNN) and exit.")
    ap.add_argument("--express-slice-end", type=int, default=30, help="Number of anchor BBs for express A1 (default: 30).")
    ap.add_argument("--sync-stage1a", action="store_true", help="Run Stage-1A synchronously after AF3 (default: async background CPU overlap so GPUs start next wave immediately).")
    ap.add_argument("--once", action="store_true", help="Run a single scheduling tick and exit.")
    ap.add_argument("--dry-run", action="store_true", help="Do not spawn subprocesses or modify state/status files.")
    args = ap.parse_args()

    if args.init_express_queue:
        args.queue_dir.mkdir(parents=True, exist_ok=True)
        args.inbox_dir.mkdir(parents=True, exist_ok=True)
        q = build_express_a1_queue(
            runs_root=args.runs_root,
            gpus=args.gpus,
            slice_end=args.express_slice_end,
        )
        _atomic_write_json(args.queue_dir / "queue.json", q)
        print(json.dumps(q, indent=2), flush=True)
        return 0

    daemon = Cloud2ContinuousQueue(
        queue_dir=args.queue_dir,
        inbox_dir=args.inbox_dir,
        runs_root=args.runs_root,
        prep_py=args.prep_py,
        runner_script=args.runner_script,
        default_gpus=args.gpus,
        workers_s1a=args.workers_s1a,
        max_coalesce_cands=args.max_coalesce_cands,
        async_stage1a=not args.sync_stage1a,
        dry_run=args.dry_run,
    )
    if args.once:
        print(json.dumps(daemon.step(), indent=2), flush=True)
        return 0

    _log(f"STARTED queue_dir={args.queue_dir} inbox_dir={args.inbox_dir} gpus={args.gpus}")
    while not _STOP_REQUESTED:
        try:
            st = daemon.step()
            sleep_s = args.idle_poll_sec if (st["active_gpu"] is None and st["n_pending"] == 0) else args.poll_sec
        except Exception as exc:
            _log(f"TICK ERROR: {type(exc).__name__}: {exc}")
            sleep_s = args.poll_sec
        time.sleep(max(1.0, float(sleep_s)))
    _log("EXITING cleanly.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
