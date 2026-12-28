#!/usr/bin/env python3
"""8-GPU sharded v3.1.1 production runner for cloud2 burst node.

Stage-resumable, fail-closed pipeline driver:
  - Step 0: Load w10o_unused_manifest.json and strictly exclude prior_wave_hits +
            locked_token_hits (4,197 strictly fresh PDBs). Classify into:
              * --tier anchor : Track-C + anchor_pass (uses --pilot-v2 in Step 1)
              * --tier trackc : Track-C passers excluding anchor_pass (standard v3)
              * --tier all    : All Track-C passers (anchor + trackc)
            Symlink selected tier PDBs into <out-root>/tier_prep_pdbs/.
  - Step 1: Run CPU Step-1 (run_wave12a_preaf3_v3.py, CUDA_VISIBLE_DEVICES="")
            locally on cloud2.
  - Step 2: Dynamic stage-synced work-stealing 2-Stage AF3 across --gpus
            (default 0,1,2,3,4,5,6,7; never touches omitted GPUs running MD).
            Runs Stage 1 (--stage 1) -> redistribute survivors -> Stage 2
            (--stage 2) -> redistribute survivors -> Stage 3 (--stage 3) via a
            thread-safe queue.Queue so no GPU sits idle when another shard gets
            all rejects. Uses auto-balanced chunk sizing (<= 1 run_alphafold.py
            compile per GPU per stage by default; override with --chunk-size).
            Isolates one JAX compilation cache copy per GPU to avoid cache
            write races, with process-group cleanup on signal/failure.
  - Merge : Verify candidate conservation (zero drops/duplicates) and merge
            per-task s1/s2 audits, survivors, & merged_preds/ symlinks.
  - Step 3: Run CPU Stage-1A (run_stage1a_v21_batch.py) locally (v3.1.1, 183776b2fa0c).
  - Step 4: Export compact (< 2 MB/passer target) handoff manifest + s1_holo_top1.cif
            copies under <out-root>/handoff/ ready for WAN sync to work and
            <CONTROL_HOST>:runs/colab_md_queue/.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
import multiprocessing as mp
import os
from pathlib import Path
import queue
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any, Callable

EXPECTED_GATES_VERSION = "3.1.1"
EXPECTED_GATES_SHA_PREFIX = "183776b2fa0c"
MAX_HANDOFF_CIF_BYTES = 2 * 1024 * 1024  # 2 MB/passer compact WAN handoff target
ALLOWED_GPU_IDS = frozenset(range(8))

DEFAULT_REPO_ROOT = Path("<DATA_ROOT>/protein-design/peptide_tag")
DEFAULT_PREP_PY = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
DEFAULT_MANIFEST = Path("<DATA_ROOT>/peptide_tag/runs/wave10o_unused_v311/w10o_unused_manifest.json")
DEFAULT_PDB_DIR = Path("<DATA_ROOT>/peptide_tag/runs/wave10o_unused_v311/pdbs")
DEFAULT_JAX_CACHE = Path("<DATA_ROOT>/peptide_tag/af3_jax_cache")
DEFAULT_PERSISTENT_JAX_CACHE_PREFIX = "<DATA_ROOT>/peptide_tag/af3_jax_cache_c2_gpu"
DEFAULT_AF3_MARKER_DIR = Path("<DATA_ROOT>/peptide_tag/runs")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/cloud2_sharded_v311")


def _af3_gpu_marker_path(gpu: int, marker_dir: Path = DEFAULT_AF3_MARKER_DIR) -> Path:
    return marker_dir / f".af3_active_gpu{int(gpu)}"

_ACTIVE_LOCK = threading.Lock()
_ACTIVE_PROCS: list[subprocess.Popen[Any]] = []


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(msg: str) -> None:
    print(f"[{_utc_now()}] {msg}", flush=True)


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


def _atomic_write_json(path: Path, payload: Any) -> None:
    _atomic_write_text(path, json.dumps(payload, indent=2) + "\n")


def _read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _terminate_pg(proc: subprocess.Popen[Any], grace_s: float = 15.0) -> None:
    if proc.poll() is not None:
        return
    try:
        pgid = os.getpgid(proc.pid)
    except ProcessLookupError:
        return
    try:
        os.killpg(pgid, signal.SIGTERM)
    except ProcessLookupError:
        return
    try:
        proc.wait(timeout=grace_s)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(pgid, signal.SIGKILL)
        except ProcessLookupError:
            return
        proc.wait(timeout=grace_s)


def _handle_signal(signum: int, _frame: Any) -> None:
    _log(f"SIGNAL {signum} received — terminating all active child process groups")
    with _ACTIVE_LOCK:
        procs = list(_ACTIVE_PROCS)
    for proc in procs:
        _terminate_pg(proc)
    raise SystemExit(128 + signum)


def _run_cmd_pg(
    cmd: list[str],
    *,
    label: str,
    env_extra: dict[str, str] | None = None,
    log_path: Path | None = None,
) -> float:
    env = dict(os.environ)
    env["TMPDIR"] = "<DATA_ROOT>/tmp" if Path("<DATA_ROOT>/tmp").is_dir() else env.get("TMPDIR", "/tmp")
    env["PYTHONUNBUFFERED"] = "1"
    if env_extra:
        env.update(env_extra)
    _log(f"START {label}: {' '.join(cmd)}")
    t0 = time.monotonic()
    log_fh = None
    try:
        if log_path is not None:
            log_path.parent.mkdir(parents=True, exist_ok=True)
            log_fh = open(log_path, "a", encoding="utf-8")
            stdout_dst: Any = log_fh
            stderr_dst: Any = subprocess.STDOUT
        else:
            stdout_dst = None
            stderr_dst = None
        proc = subprocess.Popen(cmd, start_new_session=True, env=env, stdout=stdout_dst, stderr=stderr_dst)
        with _ACTIVE_LOCK:
            _ACTIVE_PROCS.append(proc)
        try:
            rc = proc.wait()
        except BaseException:
            _terminate_pg(proc)
            raise
        finally:
            with _ACTIVE_LOCK:
                if proc in _ACTIVE_PROCS:
                    _ACTIVE_PROCS.remove(proc)
    finally:
        if log_fh is not None:
            log_fh.close()
    elapsed = round(time.monotonic() - t0, 3)
    if rc != 0:
        raise RuntimeError(f"{label} failed with rc={rc} after {elapsed:.2f}s (log={log_path})")
    _log(f"DONE  {label} rc=0 wall_sec={elapsed:.3f}")
    return elapsed


def parse_gpu_list(raw: str) -> list[int]:
    tokens = [t.strip() for t in raw.replace(",", " ").split() if t.strip()]
    if not tokens:
        raise ValueError("--gpus must specify at least one GPU index in 0..7.")
    out: list[int] = []
    seen: set[int] = set()
    for tok in tokens:
        gi = int(tok)
        if gi not in ALLOWED_GPU_IDS:
            raise ValueError(f"Refusing GPU {gi}: cloud2 supports GPUs {sorted(ALLOWED_GPU_IDS)}.")
        if gi not in seen:
            seen.add(gi)
            out.append(gi)
    return out


def _extract_stem_set(items: Any) -> set[str]:
    out: set[str] = set()
    if not items:
        return out
    for x in items:
        if isinstance(x, dict):
            stem = x.get("stem") or x.get("uid") or x.get("pdb")
            if stem:
                out.add(Path(str(stem)).stem)
        else:
            out.add(Path(str(x)).stem)
    return out


def filter_strictly_fresh_pdbs(
    manifest_path: Path,
    pdb_dir: Path,
    *,
    slice_start: int | None = None,
    slice_end: int | None = None,
) -> tuple[list[Path], dict[str, Any]]:
    """Filter w10o_unused_manifest.json or w10cn_extra_manifest.json into strictly fresh PDBs.

    Supports both schemas:
      - Schema A (w10o_unused_manifest.json): pdbs + prior_wave_hits + locked_token_hits
        (basenames resolved directly inside pdb_dir).
      - Schema B (w10cn_extra_manifest.json): pdbs + excluded_batch_exact + excluded_locked_token
        (relative paths resolved against pdb_dir; e.g. pdb_dir=<DATA_ROOT>).
    Optionally slices the deterministic sorted fresh list using [slice_start:slice_end].
    """
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing manifest: {manifest_path}")
    data = _read_json(manifest_path)
    if not isinstance(data, dict):
        raise ValueError(f"Manifest must be a JSON object: {manifest_path}")
    if "pdbs" not in data:
        raise KeyError(f"Manifest missing required key 'pdbs': {manifest_path}")

    pdbs_raw = [str(x) for x in data["pdbs"]]
    if "prior_wave_hits" in data and "locked_token_hits" in data:
        schema = "w10o_unused"
        prior_hits = _extract_stem_set(data["prior_wave_hits"])
        locked_hits = _extract_stem_set(data["locked_token_hits"])
        excl_all = prior_hits | locked_hits
        expected_fresh = data.get("n_strictly_fresh_excl_prior_and_locked")
        rel_mode = False
    elif "excluded_batch_exact" in data or "excluded_locked_token" in data:
        schema = "w10cn_extra"
        prior_hits = _extract_stem_set(data.get("excluded_batch_exact", []))
        locked_hits = _extract_stem_set(data.get("excluded_locked_token", []))
        excl_all = prior_hits | locked_hits
        expected_fresh = data.get("n_pdbs")
        rel_mode = True
    else:
        raise KeyError(
            f"Manifest {manifest_path} does not match w10o_unused or w10cn_extra schema "
            f"(keys={sorted(data.keys())})"
        )

    fresh_entries: list[str] = []
    n_excluded = 0
    for entry in pdbs_raw:
        stem = Path(entry).stem
        if stem in excl_all:
            n_excluded += 1
            continue
        fresh_entries.append(entry if rel_mode else Path(entry).name)

    if expected_fresh is not None and len(fresh_entries) != int(expected_fresh):
        raise RuntimeError(
            f"Fresh PDB count mismatch ({schema}): got {len(fresh_entries)}, "
            f"manifest expected={expected_fresh}"
        )

    # Deterministic sorted order before optional slicing
    fresh_entries = sorted(fresh_entries)
    total_fresh = len(fresh_entries)

    if slice_start is not None or slice_end is not None:
        s0 = 0 if slice_start is None else int(slice_start)
        s1 = total_fresh if slice_end is None else int(slice_end)
        if s0 < 0 or s1 < s0 or s1 > total_fresh:
            raise ValueError(
                f"Invalid slice [{s0}:{s1}] for {total_fresh} strictly fresh PDBs."
            )
        selected_entries = fresh_entries[s0:s1]
    else:
        s0, s1 = 0, total_fresh
        selected_entries = fresh_entries

    fresh_paths: list[Path] = []
    missing: list[str] = []
    if pdb_dir.is_dir():
        for rel in selected_entries:
            fp = pdb_dir / rel
            if not fp.is_file() and rel_mode:
                # Fallback if user passed an unpacked flat dir or archive_root_prefix
                fp_flat = pdb_dir / Path(rel).name
                if fp_flat.is_file():
                    fp = fp_flat
            if fp.is_file():
                fresh_paths.append(fp)
            else:
                missing.append(rel)
    else:
        missing = list(selected_entries)

    stats = {
        "manifest_path": str(manifest_path),
        "manifest_schema": schema,
        "pdb_dir": str(pdb_dir),
        "n_manifest_pdbs": len(pdbs_raw),
        "n_prior_wave_hits": len(prior_hits),
        "n_locked_token_hits": len(locked_hits),
        "n_excluded_union": n_excluded,
        "n_strictly_fresh": total_fresh,
        "slice_start": s0,
        "slice_end": s1,
        "n_selected_slice": len(selected_entries),
        "n_present_on_disk": len(fresh_paths),
        "n_missing_on_disk": len(missing),
    }
    return fresh_paths, stats


def shard_round_robin(items: list[dict[str, Any]], gpus: list[int]) -> dict[int, list[dict[str, Any]]]:
    shards: dict[int, list[dict[str, Any]]] = {g: [] for g in gpus}
    for idx, item in enumerate(items):
        shards[gpus[idx % len(gpus)]].append(item)
    return shards


def plan_stage_work_chunks(
    items: list[dict[str, Any]],
    gpus: list[int],
    *,
    chunk_size: int = 0,
) -> list[list[dict[str, Any]]]:
    """Partition stage items into work-stealing chunks.

    When ``chunk_size == 0`` (default, auto-optimal for cloud2's ~165s XLA
    compile vs ~8s marginal inference per candidate), balances items evenly
    into at most ``len(gpus)`` chunks so each GPU pays at most one
    ``run_alphafold.py`` startup/compile per stage with zero imbalance across
    stages (e.g. 13 items on 5 GPUs -> [3, 3, 3, 2, 2]).

    When ``chunk_size >= 1``, slices sequentially into chunks of ``chunk_size``
    for fine-grained dynamic stealing from ``queue.Queue``.
    """
    if not gpus:
        raise ValueError("gpus must be non-empty.")
    if chunk_size < 0:
        raise ValueError(f"chunk_size must be >= 0, got {chunk_size}")
    n = len(items)
    if n == 0:
        return []
    if chunk_size > 0:
        return [list(items[i : i + chunk_size]) for i in range(0, n, chunk_size)]
    k = min(len(gpus), n)
    base, rem = divmod(n, k)
    chunks: list[list[dict[str, Any]]] = []
    pos = 0
    for idx in range(k):
        sz = base + (1 if idx < rem else 0)
        chunks.append(list(items[pos : pos + sz]))
        pos += sz
    return chunks


def _prepare_gpu_jax_cache(
    src_cache: Path,
    shards_root: Path,
    gpu: int,
    *,
    persistent_cache_prefix: str | None = None,
) -> Path:
    """Prepare one isolated JAX compilation cache directory per GPU.

    When ``persistent_cache_prefix`` is set (cloud2 production default:
    ``<DATA_ROOT>/peptide_tag/af3_jax_cache_c2_gpu``), ALWAYS reuses
    ``Path(f"{persistent_cache_prefix}{gpu}")`` across waves — creating it empty
    once if absent and NEVER re-copying cloud1's mismatched cache over it.
    """
    if persistent_cache_prefix:
        dst_cache = Path(f"{persistent_cache_prefix}{gpu}")
        if dst_cache.is_dir() and (
            (dst_cache / ".copied_ok").is_file()
            or (dst_cache / ".initialized_c2").is_file()
            or any(dst_cache.glob("*-cache"))
        ):
            return dst_cache
        dst_cache.mkdir(parents=True, exist_ok=True)
        sentinel = dst_cache / ".initialized_c2"
        if not sentinel.is_file():
            sentinel.write_text(
                f"gpu={gpu}\ncreated_utc={_utc_now()}\nmode=persistent_native_c2\n",
                encoding="utf-8",
            )
        return dst_cache

    dst_cache = shards_root / f"gpu{gpu}_jax_cache"
    sentinel = dst_cache / ".copied_ok"
    if sentinel.is_file():
        return dst_cache
    if dst_cache.exists():
        shutil.rmtree(dst_cache)
    shutil.copytree(src_cache, dst_cache)
    sentinel.write_text(f"src={src_cache}\ncopied_utc={_utc_now()}\n", encoding="utf-8")
    return dst_cache


def _resolve_af3_subdir_local(preds_dir: Path, name: str) -> Path | None:
    for cand in (preds_dir / name, preds_dir / name.lower()):
        if cand.is_dir():
            return cand
    return None


def _symlink_merged_candidate(
    rec: dict[str, Any],
    s1_preds: Path,
    s2_preds: Path,
    s3_preds: Path,
    merged_preds: Path,
) -> None:
    """Assemble exact 7-seed symlink tree matching run_2stage_af3_v3.merge_preds_for_stage1a."""
    cid = str(rec["catcher_id"])
    for mode in ("apo2x", "sel_tag_scr_v2"):
        src = _resolve_af3_subdir_local(s3_preds, f"{cid}__{mode}")
        if src is None:
            raise FileNotFoundError(f"Missing Stage-3 {mode} pred dir for {cid} under {s3_preds}")
        dst = merged_preds / f"{cid}__{mode}"
        if not dst.exists():
            dst.symlink_to(src.resolve())

    for mode, first_dir, suf_first, suf_rest in (
        ("holo", s1_preds, "holo_s101", "holo_s202_303"),
        ("apo1x", s2_preds, "apo1x_s101", "apo1x_s202_303"),
    ):
        dst = merged_preds / f"{cid}__{mode}"
        dst.mkdir(parents=True, exist_ok=True)
        src_a = _resolve_af3_subdir_local(first_dir, f"{cid}__{suf_first}")
        if src_a is None:
            raise FileNotFoundError(f"Missing {suf_first} pred dir for {cid} under {first_dir}")
        src_b = _resolve_af3_subdir_local(s3_preds, f"{cid}__{suf_rest}")
        for p in sorted(src_a.glob("seed-*_sample-*")):
            tgt = dst / p.name
            if not tgt.exists():
                tgt.symlink_to(p.resolve())
        for top in sorted(src_a.glob("*_model.cif")):
            tgt = dst / f"{cid}__{mode}_model.cif"
            if not tgt.exists():
                tgt.symlink_to(top.resolve())
        for top in sorted(src_a.glob("*_summary_confidences.json")):
            tgt = dst / f"{cid}__{mode}_summary_confidences.json"
            if not tgt.exists():
                tgt.symlink_to(top.resolve())
        if src_b is not None:
            for p in sorted(src_b.glob("seed-*_sample-*")):
                tgt = dst / p.name
                if not tgt.exists():
                    tgt.symlink_to(p.resolve())


def _assert_unique_and_exact_ids(
    rows: list[dict[str, Any]],
    expected_ids: list[str],
    label: str,
) -> None:
    ids = [str(r["catcher_id"]) for r in rows]
    if len(ids) != len(set(ids)):
        dups = sorted({x for x in ids if ids.count(x) > 1})
        raise RuntimeError(f"Duplicate catcher_id(s) in {label}: {dups}")
    got_set = set(ids)
    exp_set = set(expected_ids)
    if got_set != exp_set:
        missing = sorted(exp_set - got_set)
        extra = sorted(got_set - exp_set)
        raise RuntimeError(
            f"Candidate conservation mismatch in {label}: "
            f"got={len(ids)} expected={len(expected_ids)} missing={missing} extra={extra}"
        )


def merge_stage_outputs(
    *,
    selected: list[dict[str, Any]],
    s1_audit: list[dict[str, Any]],
    s1_survivors: list[dict[str, Any]],
    s2_audit: list[dict[str, Any]],
    s2_survivors: list[dict[str, Any]],
    s1_dir_by_cid: dict[str, Path],
    s2_dir_by_cid: dict[str, Path],
    s3_dir_by_cid: dict[str, Path],
    merged_root: Path,
    stage_stats: dict[str, Any],
) -> dict[str, Any]:
    """Validate candidate conservation across all 3 stages and assemble af3_merged/."""
    order_idx = {str(r["catcher_id"]): i for i, r in enumerate(selected)}
    selected_ids = list(order_idx.keys())
    if len(selected_ids) != len(selected):
        raise RuntimeError("Input selected list contains duplicate catcher_id entries.")

    _assert_unique_and_exact_ids(s1_audit, selected_ids, "stage1_audit")
    s1_surv_ids = [str(r["catcher_id"]) for r in s1_survivors]
    if len(s1_surv_ids) != len(set(s1_surv_ids)):
        raise RuntimeError("Duplicate catcher_id(s) in stage1_survivors.")
    if not set(s1_surv_ids).issubset(order_idx):
        raise RuntimeError("stage1_survivors contains unknown catcher_id.")

    _assert_unique_and_exact_ids(s2_audit, s1_surv_ids, "stage2_audit")
    s2_surv_ids = [str(r["catcher_id"]) for r in s2_survivors]
    if len(s2_surv_ids) != len(set(s2_surv_ids)):
        raise RuntimeError("Duplicate catcher_id(s) in stage2_survivors.")
    if not set(s2_surv_ids).issubset(set(s1_surv_ids)):
        raise RuntimeError("stage2_survivors contains catcher_id not in stage1_survivors.")

    s1_audit_ord = sorted(s1_audit, key=lambda r: order_idx[str(r["catcher_id"])])
    s1_surv_ord = sorted(s1_survivors, key=lambda r: order_idx[str(r["catcher_id"])])
    s2_audit_ord = sorted(s2_audit, key=lambda r: order_idx[str(r["catcher_id"])])
    s2_surv_ord = sorted(s2_survivors, key=lambda r: order_idx[str(r["catcher_id"])])

    merged_preds = merged_root / "merged_preds"
    merged_preds.mkdir(parents=True, exist_ok=True)
    merged_ids: list[str] = []
    for rec in s2_surv_ord:
        cid = str(rec["catcher_id"])
        for label, dmap in (
            ("stage1", s1_dir_by_cid),
            ("stage2", s2_dir_by_cid),
            ("stage3", s3_dir_by_cid),
        ):
            if cid not in dmap:
                raise RuntimeError(f"Missing {label} task directory mapping for survivor {cid}")
        _symlink_merged_candidate(
            rec,
            s1_dir_by_cid[cid] / "s1_holo_preds",
            s2_dir_by_cid[cid] / "s2_apo1x_preds",
            s3_dir_by_cid[cid] / "s3_rest_preds",
            merged_preds,
        )
        merged_ids.append(cid)

    if set(merged_ids) != set(s2_surv_ids):
        raise RuntimeError(f"Merged count mismatch: {len(merged_ids)} vs {len(s2_surv_ids)}")

    _atomic_write_json(merged_root / "s1_holo_audit.json", s1_audit_ord)
    _atomic_write_json(merged_root / "s1_survivors.json", s1_surv_ord)
    _atomic_write_json(merged_root / "s2_apo1x_audit.json", s2_audit_ord)
    _atomic_write_json(merged_root / "s2_survivors.json", s2_surv_ord)
    summary = {
        "completed_utc": _utc_now(),
        "mode": "stage_synced_queue",
        "n_in": len(selected),
        "n_s1_audit": len(s1_audit_ord),
        "n_s1_survivors": len(s1_surv_ord),
        "n_s2_audit": len(s2_audit_ord),
        "n_s2_survivors": len(s2_surv_ord),
        "n_merged": len(merged_ids),
        "stage_stats": stage_stats,
    }
    _atomic_write_json(merged_root / "work_stealing_summary.json", summary)
    return {
        "s1_audit": s1_audit_ord,
        "s1_survivors": s1_surv_ord,
        "s2_audit": s2_audit_ord,
        "s2_survivors": s2_surv_ord,
        "merged_preds": merged_preds,
        "summary": summary,
    }


def _run_queue_stage(
    *,
    stage: str,
    items: list[dict[str, Any]],
    gpus: list[int],
    stage_root: Path,
    chunk_size: int,
    gpu_caches: dict[int, Path],
    run_task_fn: Callable[[str, int, Path, list[dict[str, Any]], Path], float],
    af3_marker_dir: Path | None = None,
    af3_marker_out_root: Path | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Path]]:
    """Run one AF3 stage using a dynamic queue.Queue across active GPUs."""
    stage_root.mkdir(parents=True, exist_ok=True)
    if not items:
        return [], {}

    plan_path = stage_root / "plan.json"
    if plan_path.is_file():
        plan = _read_json(plan_path)
        item_by_id = {str(r["catcher_id"]): r for r in items}
        planned_ids = [cid for task in plan["tasks"] for cid in task["catcher_ids"]]
        if set(planned_ids) == set(item_by_id) and len(planned_ids) == len(item_by_id):
            chunks = [[item_by_id[cid] for cid in task["catcher_ids"]] for task in plan["tasks"]]
        else:
            chunks = plan_stage_work_chunks(items, gpus, chunk_size=chunk_size)
    else:
        chunks = plan_stage_work_chunks(items, gpus, chunk_size=chunk_size)
        _atomic_write_json(
            plan_path,
            {
                "stage": stage,
                "chunk_size_arg": chunk_size,
                "n_items": len(items),
                "n_tasks": len(chunks),
                "tasks": [
                    {"task_idx": i, "catcher_ids": [str(r["catcher_id"]) for r in ch]}
                    for i, ch in enumerate(chunks)
                ],
            },
        )

    task_q: queue.Queue[tuple[int, list[dict[str, Any]]]] = queue.Queue()
    for idx, ch in enumerate(chunks):
        task_q.put((idx, ch))

    errors: list[str] = []
    err_lock = threading.Lock()
    stop_event = threading.Event()
    res_lock = threading.Lock()
    task_dirs: list[tuple[int, Path, list[dict[str, Any]]]] = []
    dir_by_cid: dict[str, Path] = {}
    gpu_wall: dict[str, float] = {f"gpu{g}": 0.0 for g in gpus}
    gpu_tasks: dict[str, int] = {f"gpu{g}": 0 for g in gpus}

    def _worker(gpu: int) -> None:
        gkey = f"gpu{gpu}"
        gpu_marker = _af3_gpu_marker_path(gpu, af3_marker_dir) if af3_marker_dir is not None else None
        while not stop_event.is_set():
            try:
                task_idx, task_items = task_q.get_nowait()
            except queue.Empty:
                return
            tdir = stage_root / f"task_{task_idx:03d}"
            tdir.mkdir(parents=True, exist_ok=True)
            done_flag = tdir / ".done_task"
            try:
                if done_flag.is_file():
                    _log(f"[SKIP] stage={stage} task={task_idx:03d} sentinel exists: {done_flag}")
                    wall = 0.0
                else:
                    _atomic_write_json(tdir / "candidates.json", task_items)
                    if stage == "2":
                        _atomic_write_json(tdir / "s1_survivors.json", task_items)
                    elif stage == "3":
                        _atomic_write_json(tdir / "s2_survivors.json", task_items)
                    if gpu_marker is not None:
                        gpu_marker.parent.mkdir(parents=True, exist_ok=True)
                        _atomic_write_text(
                            gpu_marker,
                            f"pid={os.getpid()}\nstage=af3_s{stage}\ntask={task_idx:03d}\n"
                            f"gpu={gpu}\nout_root={af3_marker_out_root or stage_root}\n"
                            f"mode=stage_synced_queue\nchunk_size={chunk_size}\nstarted_utc={_utc_now()}\n",
                        )
                    try:
                        wall = float(run_task_fn(stage, gpu, tdir, task_items, gpu_caches[gpu]))
                    finally:
                        if gpu_marker is not None:
                            gpu_marker.unlink(missing_ok=True)
                    _atomic_write_text(
                        done_flag,
                        f"rc=0\nstage={stage}\ntask={task_idx:03d}\ngpu={gpu}\n"
                        f"wall_sec={wall}\nn_in={len(task_items)}\n",
                    )
                with res_lock:
                    task_dirs.append((task_idx, tdir, task_items))
                    for r in task_items:
                        dir_by_cid[str(r["catcher_id"])] = tdir
                    gpu_wall[gkey] = round(gpu_wall[gkey] + wall, 3)
                    gpu_tasks[gkey] += 1
            except Exception as exc:
                with err_lock:
                    errors.append(f"stage{stage}/task_{task_idx:03d}/gpu{gpu}: {exc}")
                stop_event.set()
            finally:
                task_q.task_done()

    n_workers = min(len(gpus), len(chunks))
    _log(
        f"STAGE {stage} START: n_items={len(items)} n_tasks={len(chunks)} "
        f"chunk_sizes={[len(c) for c in chunks]} workers={n_workers} gpus={gpus[:n_workers]}"
    )
    threads = [threading.Thread(target=_worker, args=(g,), daemon=False) for g in gpus[:n_workers]]
    for th in threads:
        th.start()
    for th in threads:
        th.join()
    if errors:
        raise RuntimeError(f"AF3 stage {stage} failures: {errors}")

    task_dirs.sort(key=lambda x: x[0])
    stats = {
        "n_items": len(items),
        "n_tasks": len(chunks),
        "chunk_sizes": [len(c) for c in chunks],
        "gpu_tasks": gpu_tasks,
        "gpu_wall_sec": gpu_wall,
    }
    _atomic_write_json(stage_root / "stage_stats.json", stats)
    _log(f"STAGE {stage} DONE: {json.dumps(stats)}")
    return [(tdir, t_items) for _, tdir, t_items in task_dirs], dir_by_cid


def run_stage_synced_work_stealing(
    *,
    selected: list[dict[str, Any]],
    gpus: list[int],
    shards_root: Path,
    merged_root: Path,
    jax_cache: Path,
    chunk_size: int,
    run_task_fn: Callable[[str, int, Path, list[dict[str, Any]], Path], float],
    prepare_cache_fn: Callable[[Path, Path, int], Path] | None = None,
    persistent_cache_prefix: str | None = None,
    af3_marker_dir: Path | None = None,
    af3_marker_out_root: Path | None = None,
) -> dict[str, Any]:
    """Execute Stage 1 -> Stage 2 -> Stage 3 with dynamic work-stealing & exact merge."""
    shards_root.mkdir(parents=True, exist_ok=True)
    if prepare_cache_fn is not None:
        gpu_caches = {g: prepare_cache_fn(jax_cache, shards_root, g) for g in gpus}
    else:
        gpu_caches = {
            g: _prepare_gpu_jax_cache(
                jax_cache,
                shards_root,
                g,
                persistent_cache_prefix=persistent_cache_prefix,
            )
            for g in gpus
        }
    all_stats: dict[str, Any] = {}

    # Stage 1: 1-seed holo
    s1_tasks, s1_dir_by_cid = _run_queue_stage(
        stage="1",
        items=selected,
        gpus=gpus,
        stage_root=shards_root / "stage1",
        chunk_size=chunk_size,
        gpu_caches=gpu_caches,
        run_task_fn=run_task_fn,
        af3_marker_dir=af3_marker_dir,
        af3_marker_out_root=af3_marker_out_root,
    )
    all_stats["stage1"] = _read_json(shards_root / "stage1" / "stage_stats.json")
    s1_audit: list[dict[str, Any]] = []
    s1_survivors: list[dict[str, Any]] = []
    for tdir, _ in s1_tasks:
        s1_audit.extend(_read_json(tdir / "s1_holo_audit.json"))
        s1_survivors.extend(_read_json(tdir / "s1_survivors.json"))

    if not s1_survivors:
        return merge_stage_outputs(
            selected=selected,
            s1_audit=s1_audit,
            s1_survivors=[],
            s2_audit=[],
            s2_survivors=[],
            s1_dir_by_cid=s1_dir_by_cid,
            s2_dir_by_cid={},
            s3_dir_by_cid={},
            merged_root=merged_root,
            stage_stats=all_stats,
        )

    # Stage 2: 1-seed apo1x (redistributed evenly across all GPUs!)
    s2_tasks, s2_dir_by_cid = _run_queue_stage(
        stage="2",
        items=s1_survivors,
        gpus=gpus,
        stage_root=shards_root / "stage2",
        chunk_size=chunk_size,
        gpu_caches=gpu_caches,
        run_task_fn=run_task_fn,
        af3_marker_dir=af3_marker_dir,
        af3_marker_out_root=af3_marker_out_root,
    )
    all_stats["stage2"] = _read_json(shards_root / "stage2" / "stage_stats.json")
    s2_audit: list[dict[str, Any]] = []
    s2_survivors: list[dict[str, Any]] = []
    for tdir, _ in s2_tasks:
        s2_audit.extend(_read_json(tdir / "s2_apo1x_audit.json"))
        s2_survivors.extend(_read_json(tdir / "s2_survivors.json"))

    if not s2_survivors:
        return merge_stage_outputs(
            selected=selected,
            s1_audit=s1_audit,
            s1_survivors=s1_survivors,
            s2_audit=s2_audit,
            s2_survivors=[],
            s1_dir_by_cid=s1_dir_by_cid,
            s2_dir_by_cid=s2_dir_by_cid,
            s3_dir_by_cid={},
            merged_root=merged_root,
            stage_stats=all_stats,
        )

    # Stage 3: remaining 5 seeds (redistributed evenly across all GPUs!)
    _s3_tasks, s3_dir_by_cid = _run_queue_stage(
        stage="3",
        items=s2_survivors,
        gpus=gpus,
        stage_root=shards_root / "stage3",
        chunk_size=chunk_size,
        gpu_caches=gpu_caches,
        run_task_fn=run_task_fn,
        af3_marker_dir=af3_marker_dir,
        af3_marker_out_root=af3_marker_out_root,
    )
    all_stats["stage3"] = _read_json(shards_root / "stage3" / "stage_stats.json")

    return merge_stage_outputs(
        selected=selected,
        s1_audit=s1_audit,
        s1_survivors=s1_survivors,
        s2_audit=s2_audit,
        s2_survivors=s2_survivors,
        s1_dir_by_cid=s1_dir_by_cid,
        s2_dir_by_cid=s2_dir_by_cid,
        s3_dir_by_cid=s3_dir_by_cid,
        merged_root=merged_root,
        stage_stats=all_stats,
    )


def _verify_gates(repo_root: Path) -> dict[str, str]:
    scripts_dir = str(repo_root / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    from v3_gates import assert_gates_yaml_clean, load_gates_v3

    meta = assert_gates_yaml_clean(allow_dirty=False)
    if meta["gates_version"] != EXPECTED_GATES_VERSION:
        raise RuntimeError(f"Expected gates_version={EXPECTED_GATES_VERSION}, got {meta['gates_version']}")
    if not meta["gates_sha256"].startswith(EXPECTED_GATES_SHA_PREFIX):
        raise RuntimeError(
            f"Expected gates_sha256 prefix {EXPECTED_GATES_SHA_PREFIX}, got {meta['gates_sha256'][:12]}"
        )
    rism_req = bool(load_gates_v3()["pre_af3_harvest"].get("rism_required", False))
    if rism_req:
        raise RuntimeError("rism_required must be False for v3.1.1 cloud2 production runner.")
    return meta


def _classify_one_pdb(pdb_str: str) -> dict[str, Any]:
    """Classify one prep PDB into Track-C pass and Anchor pass (fail-safe per PDB)."""
    from run_wave12a_preaf3_v3 import _scan_one_pdb

    stem = Path(pdb_str).stem
    try:
        r_tc = _scan_one_pdb(pdb_str, pilot_v2=False)
        if not r_tc or not r_tc.get("keep"):
            return {"uid": stem, "pdb": pdb_str, "trackc_pass": False, "anchor_pass": False}
        r_anc = _scan_one_pdb(pdb_str, pilot_v2=True)
        anc_ok = bool(
            r_anc
            and r_anc.get("keep")
            and (not bool(r_anc.get("term_seg", True)))
            and float(r_anc.get("d_KD_CA", 99.0)) <= 8.50
            and int(r_anc.get("min_major_nl_hb", 0)) >= 2
        )
        return {
            "uid": str(r_tc["uid"]),
            "pdb": pdb_str,
            "trackc_pass": True,
            "anchor_pass": anc_ok,
            "ss_class": r_tc.get("ss_class"),
            "L_c": r_tc.get("L_c"),
            "track_c_score": r_tc.get("track_c_score"),
        }
    except Exception as exc:
        return {"uid": stem, "pdb": pdb_str, "trackc_pass": False, "anchor_pass": False, "error": repr(exc)}


def _run_step0_classify(
    *,
    fresh_pdbs: list[Path],
    tier: str,
    out_root: Path,
    repo_root: Path,
    workers: int,
    tier_slice_start: int | None = None,
    tier_slice_end: int | None = None,
) -> tuple[Path, dict[str, Any]]:
    tier_dir = out_root / "tier_prep_pdbs"
    step0_json = out_root / "step0_classification.json"
    done_s0 = out_root / ".done_step0"
    if done_s0.is_file() and step0_json.is_file() and tier_dir.is_dir():
        summary = _read_json(step0_json)
        if (
            summary.get("tier") == tier
            and summary.get("tier_slice_start") == tier_slice_start
            and summary.get("tier_slice_end") == tier_slice_end
        ):
            _log(f"[SKIP] Step 0 sentinel exists for tier={tier}: {done_s0}")
            return tier_dir, summary

    for p in (str(repo_root / "scripts"), str(repo_root / "scripts/r1_final_sprints")):
        if p not in sys.path:
            sys.path.insert(0, p)

    t0 = time.monotonic()
    ctx = mp.get_context("spawn")
    classified: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        for row in ex.map(_classify_one_pdb, [str(p) for p in fresh_pdbs], chunksize=32):
            classified.append(row)

    anchor_rows = sorted((r for r in classified if r["trackc_pass"] and r["anchor_pass"]), key=lambda r: r["uid"])
    trackc_only_rows = sorted((r for r in classified if r["trackc_pass"] and not r["anchor_pass"]), key=lambda r: r["uid"])
    all_tc_rows = sorted((r for r in classified if r["trackc_pass"]), key=lambda r: r["uid"])

    if tier == "anchor":
        tier_pool = anchor_rows
    elif tier == "trackc":
        tier_pool = trackc_only_rows
    elif tier == "all":
        tier_pool = all_tc_rows
    else:
        raise ValueError(f"Unsupported tier: {tier!r}")

    if tier_slice_start is not None or tier_slice_end is not None:
        ts0 = 0 if tier_slice_start is None else int(tier_slice_start)
        ts1 = len(tier_pool) if tier_slice_end is None else int(tier_slice_end)
        if ts0 < 0 or ts1 < ts0 or ts1 > len(tier_pool):
            raise ValueError(
                f"Invalid tier slice [{ts0}:{ts1}] for tier={tier} pool size {len(tier_pool)}."
            )
        selected_rows = tier_pool[ts0:ts1]
    else:
        selected_rows = tier_pool

    if tier_dir.exists():
        shutil.rmtree(tier_dir)
    tier_dir.mkdir(parents=True, exist_ok=True)
    for row in selected_rows:
        src = Path(row["pdb"])
        (tier_dir / src.name).symlink_to(src.resolve())

    summary = {
        "completed_utc": _utc_now(),
        "tier": tier,
        "tier_slice_start": tier_slice_start,
        "tier_slice_end": tier_slice_end,
        "n_fresh_scanned": len(classified),
        "n_anchor_pass": len(anchor_rows),
        "n_trackc_only_pass": len(trackc_only_rows),
        "n_all_trackc_pass": len(all_tc_rows),
        "n_tier_pool": len(tier_pool),
        "n_selected_tier": len(selected_rows),
        "wall_sec": round(time.monotonic() - t0, 3),
        "tier_prep_dir": str(tier_dir),
        "ss_by_uid": {str(r["uid"]): r.get("ss_class") for r in selected_rows},
    }
    _atomic_write_json(step0_json, summary)
    _atomic_write_text(
        done_s0,
        f"rc=0\ntier={tier}\ntier_slice={tier_slice_start}:{tier_slice_end}\nn_selected={len(selected_rows)}\n",
    )
    _log(
        f"STEP0 DONE tier={tier} slice={tier_slice_start}:{tier_slice_end}: "
        f"anchor={len(anchor_rows)} trackc_only={len(trackc_only_rows)} "
        f"all_trackc={len(all_tc_rows)} selected={len(selected_rows)} wall_sec={summary['wall_sec']}"
    )
    return tier_dir, summary


def _prepare_shard_jax_cache(src_cache: Path, shard_dir: Path) -> Path:
    dst_cache = shard_dir / "jax_cache"
    sentinel = dst_cache / ".copied_ok"
    if sentinel.is_file():
        return dst_cache
    if dst_cache.exists():
        shutil.rmtree(dst_cache)
    shutil.copytree(src_cache, dst_cache)
    sentinel.write_text(f"src={src_cache}\ncopied_utc={_utc_now()}\n", encoding="utf-8")
    return dst_cache


def _resolve_holo_cif_s101(cid: str, s2_r: dict[str, Any], merged_dir: Path) -> Path:
    cand_paths: list[Path] = []
    if s2_r.get("s1_holo_top1_cif"):
        cand_paths.append(Path(str(s2_r["s1_holo_top1_cif"])))
    holo_dir = merged_dir / f"{cid}__holo"
    if holo_dir.is_dir():
        cand_paths.extend(sorted(holo_dir.rglob("seed-101_sample-0/model.cif")))
        cand_paths.extend(sorted(holo_dir.glob("*_model.cif")))
        cand_paths.extend(sorted(holo_dir.rglob("*.cif")))
    for p in cand_paths:
        if p.is_file():
            return p
    raise FileNotFoundError(f"Missing s1_holo_top1.cif for passer {cid} under {merged_dir}")


def _build_stage1a_manifest(s2_survivors: list[dict[str, Any]], out_path: Path, gates_meta: dict[str, str]) -> int:
    rows: list[dict[str, Any]] = []
    for r in s2_survivors:
        cid = str(r["catcher_id"])
        cseq = str(r["cseq"])
        tseq = str(r["tseq"])
        lys = [str(r["lys"][0]), int(r["lys"][1])] if "lys" in r else ["A", int(r["idx_k"])]
        glu = [str(r["glu"][0]), int(r["glu"][1])] if "glu" in r else ["A", int(r["idx_e"])]
        asx = [str(r["asx"][0]), int(r["asx"][1])] if "asx" in r else ["B", int(r["idx_d"])]
        rows.append({
            "job_id": f"{cid}__holo",
            "catcher_id": cid,
            "uid": str(r.get("uid", "")),
            "eval_mode": "holo",
            "chemistry": str(r.get("chemistry", "Lys-Asp")),
            "L_c": int(r.get("L_c", len(cseq))),
            "L_T": int(r.get("L_T", len(tseq))),
            "lys": lys,
            "glu": glu,
            "asx": asx,
            "cseq": cseq,
            "tseq": tseq,
            "scr_v2": r.get("scr_v2"),
            "is_denovo": True,
            "s1_holo_top1_cif": r.get("s1_holo_top1_cif"),
            **gates_meta,
        })
    _atomic_write_json(out_path, rows)
    return len(rows)


def _export_handoff(
    *,
    s1a_json: Path,
    s2_surv: list[dict[str, Any]],
    merged_dir: Path,
    out_root: Path,
    gates_meta: dict[str, str],
    tier: str,
) -> dict[str, Any]:
    handoff_dir = out_root / "handoff"
    cifs_dir = handoff_dir / "cifs"
    cifs_dir.mkdir(parents=True, exist_ok=True)
    s1a_rows = _read_json(s1a_json) if s1a_json.is_file() else []
    s2_by_id = {str(r["catcher_id"]): r for r in s2_surv}
    ss_by_uid: dict[str, Any] = {}
    step0_json = out_root / "step0_classification.json"
    if step0_json.is_file():
        try:
            ss_by_uid = dict(_read_json(step0_json).get("ss_by_uid") or {})
        except Exception:
            ss_by_uid = {}

    passers: list[dict[str, Any]] = []
    metrics_by_id: dict[str, Any] = {}
    oversize_warnings: list[str] = []

    for r in s1a_rows:
        cid = str(r["catcher_id"])
        metrics_by_id[cid] = r
        if not r.get("stage1a_pass"):
            continue
        s2_r = s2_by_id[cid]
        uid = str(s2_r.get("uid", ""))
        src_cif = _resolve_holo_cif_s101(cid, s2_r, merged_dir)
        dst_cif = cifs_dir / f"{cid}__s1_holo_top1.cif"
        shutil.copy2(src_cif, dst_cif)
        n_bytes = dst_cif.stat().st_size
        if n_bytes > MAX_HANDOFF_CIF_BYTES:
            oversize_warnings.append(f"{cid}: {n_bytes} bytes > {MAX_HANDOFF_CIF_BYTES}")
        passers.append({
            "catcher_id": cid,
            "uid": uid,
            "tier": tier,
            "fold_class": str(s2_r.get("fold_class") or ss_by_uid.get(uid) or "unknown"),
            "chemistry": str(s2_r.get("chemistry", "Lys-Asp")),
            "lys": s2_r.get("lys", ["A", s2_r.get("idx_k")]),
            "glu": s2_r.get("glu", ["A", s2_r.get("idx_e")]),
            "asx": s2_r.get("asx", ["B", s2_r.get("idx_d")]),
            "cseq": str(s2_r["cseq"]),
            "tseq": str(s2_r["tseq"]),
            "scr_v2": s2_r.get("scr_v2"),
            "s2_p0b_ptm_med": s2_r.get("s2_p0b_ptm_med"),
            "s1_holo_top1_cif": f"cifs/{dst_cif.name}",
            "s1_holo_top1_cif_bytes": n_bytes,
            "v31_s1a_logit": r.get("v31_s1a_logit"),
            "v31_route_to_md": r.get("v31_route_to_md"),
            **gates_meta,
        })

    _atomic_write_json(handoff_dir / "s1a_metrics.json", metrics_by_id)
    _atomic_write_json(handoff_dir / "s1a_passers.json", passers)
    manifest = {
        "generated_utc": _utc_now(),
        "tier": tier,
        "n_s1a_scored": len(s1a_rows),
        "n_s1a_passers": len(passers),
        "passer_ids": [p["catcher_id"] for p in passers],
        "oversize_warnings": oversize_warnings,
        "files": {
            "s1a_passers": "s1a_passers.json",
            "s1a_metrics": "s1a_metrics.json",
            "cifs_dir": "cifs",
        },
        "sync_hint": (
            f"rsync -az {handoff_dir}/ work:<DATA_ROOT>/peptide_tag/runs/cloud2_handoff_{tier}/"
        ),
        **gates_meta,
    }
    _atomic_write_json(handoff_dir / "handoff_manifest.json", manifest)
    _atomic_write_text(out_root / ".done_handoff", json.dumps(manifest, indent=2) + "\n")
    _log(f"HANDOFF DONE: {len(passers)}/{len(s1a_rows)} passers -> {handoff_dir}")
    return manifest


def main() -> int:
    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST, help="Path to w10o_unused_manifest.json.")
    ap.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR, help="Directory holding unpacked w10o_unused PDBs.")
    ap.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT, help="Repository root containing scripts/ and config/.")
    ap.add_argument("--prep-py", type=Path, default=DEFAULT_PREP_PY, help="mtgase_prep Python executable.")
    ap.add_argument("--jax-cache", type=Path, default=DEFAULT_JAX_CACHE, help="Source AF3 JAX compilation cache (used only if --persistent-jax-cache-prefix is empty).")
    ap.add_argument("--persistent-jax-cache-prefix", type=str, default=DEFAULT_PERSISTENT_JAX_CACHE_PREFIX, help="Persistent per-GPU cloud2-native JAX cache prefix (e.g. <DATA_ROOT>/peptide_tag/af3_jax_cache_c2_gpu -> gpu0..gpu7; '' falls back to per-run copy of --jax-cache).")
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT, help="Output run directory.")
    ap.add_argument("--tier", choices=("anchor", "trackc", "all"), default="anchor", help="Backbone tier: anchor (127 pilot-v2), trackc (298 non-anchor Track-C), or all (425).")
    ap.add_argument("--gpus", default="0,1,2,3,4,5,6,7", help="Comma-separated GPU IDs to shard AF3 across (default: 0,1,2,3,4,5,6,7). Omitted GPUs are never touched.")
    ap.add_argument("--chunk-size", type=int, default=0, help="Candidates per dynamic work-stealing task (0 = auto-balanced ceil(N/n_gpus) per stage to minimize XLA recompilation).")
    ap.add_argument("--batch-size", type=int, default=32, help="MPNN batch size for Step 1 (default: 32).")
    ap.add_argument("--num-batches", type=int, default=4, help="MPNN num batches for Step 1 (default: 4).")
    ap.add_argument("--max-cands-per-bb", type=int, default=16, help="Max candidates per backbone in Step 1 (default: 16).")
    ap.add_argument("--max-af3-catchers", type=int, default=0, help="Max catchers forwarded to AF3 (0 = high cap matching tier size).")
    ap.add_argument("--workers-preaf3", type=int, default=32, help="CPU workers for Step 0 & Step 1 (default: 32).")
    ap.add_argument("--workers-s1a", type=int, default=16, help="CPU workers for Stage-1A scoring (default: 16).")
    ap.add_argument("--mpnn-gpus", type=str, default="", help="Optional comma-separated GPU IDs for SolubleMPNN in Step 1 (default: '' = CPU-only).")
    ap.add_argument("--slice-start", type=int, default=None, help="Optional deterministic start index into sorted strictly fresh manifest PDBs.")
    ap.add_argument("--slice-end", type=int, default=None, help="Optional deterministic exclusive end index into sorted strictly fresh manifest PDBs.")
    ap.add_argument("--tier-slice-start", type=int, default=None, help="Optional deterministic start index into sorted Step-0 tier passers (by uid).")
    ap.add_argument("--tier-slice-end", type=int, default=None, help="Optional deterministic exclusive end index into sorted Step-0 tier passers (by uid).")
    mode_grp = ap.add_mutually_exclusive_group()
    mode_grp.add_argument("--step1-only", action="store_true", help="Run Step 0 + Step 1 only, write .done_step1, and exit 0 without touching GPUs.")
    mode_grp.add_argument("--skip-step1", action="store_true", help="Verify existing .done_step1 + selected_catchers_w12a_v3.json and start directly at Step 2 AF3.")
    mode_grp.add_argument("--stage1a-only", action="store_true", help="Verify existing .done_merge + af3_merged/ and run ONLY CPU Step 3 (Stage-1A) + Step 4 (handoff).")
    ap.add_argument("--af3-only", action="store_true", help="Stop cleanly after Step 2 AF3 + Merge (.done_merge), letting the queue run --stage1a-only asynchronously on CPUs.")
    ap.add_argument("--dry-run", action="store_true", help="Validate manifest exclusions, counts, and shard plan without running GPU/CPU stages.")
    args = ap.parse_args()

    if args.af3_only and (args.step1_only or args.stage1a_only):
        ap.error("--af3-only cannot be combined with --step1-only or --stage1a-only.")

    gpus = parse_gpu_list(args.gpus)
    mpnn_gpus_list = parse_gpu_list(args.mpnn_gpus) if str(args.mpnn_gpus).strip() else []
    if args.skip_step1 or args.stage1a_only:
        fresh_pdbs: list[Path] = []
        fresh_stats: dict[str, Any] = {
            "manifest_path": str(args.manifest),
            "pdb_dir": str(args.pdb_dir),
            "skipped_for_skip_step1": bool(args.skip_step1),
            "skipped_for_stage1a_only": bool(args.stage1a_only),
        }
        _log(
            "[STAGE1A-ONLY] Skipping manifest PDB filtering (using merged AF3 output)."
            if args.stage1a_only
            else "[SKIP-STEP1] Skipping manifest PDB filtering (using pre-computed Step-1 output)."
        )
    else:
        fresh_pdbs, fresh_stats = filter_strictly_fresh_pdbs(
            args.manifest,
            args.pdb_dir,
            slice_start=args.slice_start,
            slice_end=args.slice_end,
        )
        _log(f"MANIFEST FILTER: {json.dumps(fresh_stats)}")

    if args.dry_run:
        plan = {
            "dry_run": True,
            "tier": args.tier,
            "pilot_v2_step1": args.tier == "anchor",
            "step1_only": bool(args.step1_only),
            "skip_step1": bool(args.skip_step1),
            "af3_only": bool(args.af3_only),
            "stage1a_only": bool(args.stage1a_only),
            "gpus": gpus,
            "n_gpus": len(gpus),
            "work_stealing_mode": "stage_synced_queue",
            "chunk_size": args.chunk_size,
            "mpnn_gpus": mpnn_gpus_list,
            "slice_start": args.slice_start,
            "slice_end": args.slice_end,
            "tier_slice_start": args.tier_slice_start,
            "tier_slice_end": args.tier_slice_end,
            "batch_size": args.batch_size,
            "num_batches": args.num_batches,
            "max_cands_per_bb": args.max_cands_per_bb,
            "max_af3_catchers": args.max_af3_catchers,
            "repo_root": str(args.repo_root),
            "prep_py": str(args.prep_py),
            "jax_cache": str(args.jax_cache),
            "persistent_jax_cache_prefix": str(args.persistent_jax_cache_prefix),
            "out_root": str(args.out_root),
            "fresh_stats": fresh_stats,
        }
        print(json.dumps(plan, indent=2), flush=True)
        return 0

    if not args.skip_step1 and not args.stage1a_only and fresh_stats["n_present_on_disk"] == 0:
        raise FileNotFoundError(
            f"No strictly fresh PDBs found on disk in {args.pdb_dir} (stats={fresh_stats})."
        )
    if not args.prep_py.is_file():
        raise FileNotFoundError(f"Missing prep python: {args.prep_py}")
    persistent_prefix = str(args.persistent_jax_cache_prefix).strip() or None
    if not args.step1_only and not args.stage1a_only and (persistent_prefix is None) and not args.jax_cache.is_dir():
        raise FileNotFoundError(f"Missing source JAX cache dir: {args.jax_cache}")

    gates_meta = _verify_gates(args.repo_root)
    _log(
        f"GATES OK: version={gates_meta['gates_version']} sha={gates_meta['gates_sha256'][:12]} "
        f"gpus={gpus} mpnn_gpus={mpnn_gpus_list or 'CPU'} tier={args.tier} "
        f"step1_only={args.step1_only} skip_step1={args.skip_step1} "
        f"af3_only={args.af3_only} stage1a_only={args.stage1a_only}"
    )

    sprint_dir = args.repo_root / "scripts" / "r1_final_sprints"
    preaf3_script = sprint_dir / "run_wave12a_preaf3_v3.py"
    af3_script = sprint_dir / "run_2stage_af3_v3.py"
    s1a_script = sprint_dir / "run_stage1a_v21_batch.py"
    for p in (preaf3_script, af3_script, s1a_script):
        if not p.is_file():
            raise FileNotFoundError(f"Missing pipeline script: {p}")

    args.out_root.mkdir(parents=True, exist_ok=True)
    if not args.stage1a_only:
        _atomic_write_json(args.out_root / "fresh_filter_stats.json", fresh_stats)

    preaf3_dir = args.out_root / "preaf3"
    sel_json = preaf3_dir / "selected_catchers_w12a_v3.json"
    done_s1 = args.out_root / ".done_step1"
    done_merge = args.out_root / ".done_merge"
    merged_root = args.out_root / "af3_merged"
    merged_preds = merged_root / "merged_preds"
    af3_marker_dir = DEFAULT_AF3_MARKER_DIR

    if args.stage1a_only:
        if not done_merge.is_file():
            raise FileNotFoundError(f"--stage1a-only requires sentinel {done_merge}")
        s2_path = merged_root / "s2_survivors.json"
        if not s2_path.is_file():
            raise FileNotFoundError(f"--stage1a-only requires {s2_path}")
        all_s2 = _read_json(s2_path)
        _log(f"[STAGE1A-ONLY] Verified merge output: n_s2={len(all_s2)} ({s2_path})")
        if not all_s2:
            _log("0 Stage-2 survivors — writing empty handoff and exiting cleanly.")
            _export_handoff(
                s1a_json=args.out_root / "stage1a" / "cloud2_stage1a.json",
                s2_surv=[],
                merged_dir=merged_preds,
                out_root=args.out_root,
                gates_meta=gates_meta,
                tier=args.tier,
            )
            return 0
    elif args.skip_step1:
        if not done_s1.is_file():
            raise FileNotFoundError(f"--skip-step1 requires sentinel {done_s1}")
        if not sel_json.is_file():
            raise FileNotFoundError(f"--skip-step1 requires {sel_json}")
        _log(f"[SKIP-STEP1] Verified existing Step-1 output: {sel_json}")
    else:
        # ---------- STEP 0: Classify & build tier_prep_pdbs/ ----------
        tier_dir, step0_sum = _run_step0_classify(
            fresh_pdbs=fresh_pdbs,
            tier=args.tier,
            out_root=args.out_root,
            repo_root=args.repo_root,
            workers=args.workers_preaf3,
            tier_slice_start=args.tier_slice_start,
            tier_slice_end=args.tier_slice_end,
        )
        if step0_sum["n_selected_tier"] == 0:
            _log(f"Tier {args.tier} selected 0 backbones — exiting cleanly.")
            _atomic_write_json(sel_json, [])
            _atomic_write_text(done_s1, "rc=0\nwall_sec=0.0\nn_selected=0\n")
            if not args.step1_only:
                _export_handoff(
                    s1a_json=args.out_root / "stage1a" / "cloud2_stage1a.json",
                    s2_surv=[],
                    merged_dir=args.out_root / "af3_merged" / "merged_preds",
                    out_root=args.out_root,
                    gates_meta=gates_meta,
                    tier=args.tier,
                )
            return 0

        # ---------- STEP 1: Pre-AF3 Harvest (CPU default, or GPU SolubleMPNN if --mpnn-gpus set) ----------
        max_af3 = args.max_af3_catchers if args.max_af3_catchers > 0 else max(step0_sum["n_selected_tier"] * 2, 256)
        if done_s1.is_file() and sel_json.is_file():
            _log(f"[SKIP] Step 1 sentinel exists: {done_s1}")
        else:
            cmd1 = [
                str(args.prep_py), str(preaf3_script),
                "--prep-dirs", str(tier_dir),
                "--outdir", str(preaf3_dir),
                "--workers", str(args.workers_preaf3),
                "--batch-size", str(args.batch_size),
                "--num-batches", str(args.num_batches),
                "--max-cands-per-bb", str(args.max_cands_per_bb),
                "--max-af3-catchers", str(max_af3),
            ]
            if args.tier == "anchor":
                cmd1.append("--pilot-v2")
            if mpnn_gpus_list:
                cmd1.extend(["--mpnn-gpus", ",".join(str(g) for g in mpnn_gpus_list)])
                env1 = {}
                # Hold per-GPU AF3 yield markers ONLY for GPUs running SolubleMPNN
                af3_marker_dir.mkdir(parents=True, exist_ok=True)
                for mg in mpnn_gpus_list:
                    _atomic_write_text(
                        _af3_gpu_marker_path(mg, af3_marker_dir),
                        f"pid={os.getpid()}\nstage=step1_gpu_mpnn\nout_root={args.out_root}\ngpu={mg}\nstarted_utc={_utc_now()}\n",
                    )
            else:
                env1 = {"CUDA_VISIBLE_DEVICES": ""}
            try:
                wall1 = _run_cmd_pg(cmd1, label="step1_preaf3", env_extra=env1)
            finally:
                if mpnn_gpus_list:
                    for mg in mpnn_gpus_list:
                        _af3_gpu_marker_path(mg, af3_marker_dir).unlink(missing_ok=True)
            selected = _read_json(sel_json)
            _atomic_write_text(done_s1, f"rc=0\nwall_sec={wall1}\nn_selected={len(selected)}\n")

    if not args.stage1a_only:
        if args.step1_only:
            selected = _read_json(sel_json)
            _log(f"STEP1-ONLY COMPLETE: n_selected={len(selected)} sentinel={done_s1}")
            return 0

        selected = _read_json(sel_json)
        if not selected:
            _log("Step 1 produced 0 selected catchers — writing empty merge/handoff and exiting cleanly.")
            if mpnn_gpus_list:
                for mg in mpnn_gpus_list:
                    _af3_gpu_marker_path(mg, af3_marker_dir).unlink(missing_ok=True)
            merged_root.mkdir(parents=True, exist_ok=True)
            _atomic_write_json(merged_root / "s1_survivors.json", [])
            _atomic_write_json(merged_root / "s2_survivors.json", [])
            _atomic_write_text(done_merge, "n_s1=0\nn_s2=0\n")
            if args.af3_only:
                _log(f"AF3-ONLY COMPLETE (0 selected): sentinel={done_merge}")
                return 0
            _export_handoff(
                s1a_json=args.out_root / "stage1a" / "cloud2_stage1a.json",
                s2_surv=[],
                merged_dir=merged_preds,
                out_root=args.out_root,
                gates_meta=gates_meta,
                tier=args.tier,
            )
            return 0

        # ---------- STEP 2: Stage-Synced Dynamic Work-Stealing AF3 Across --gpus ----------
        shards_root = args.out_root / "af3_shards"
        shards_root.mkdir(parents=True, exist_ok=True)
        merged_root.mkdir(parents=True, exist_ok=True)

        def _exec_af3_task(
            stage: str,
            gpu: int,
            task_dir: Path,
            _task_items: list[dict[str, Any]],
            gpu_jax_cache: Path,
        ) -> float:
            cmd2 = [
                str(args.prep_py), str(af3_script),
                "--candidates-json", str(task_dir / "candidates.json"),
                "--out-root", str(task_dir),
                "--gpu-device", str(gpu),
                "--af3-jax-cache", str(gpu_jax_cache),
                "--stage", str(stage),
            ]
            return _run_cmd_pg(
                cmd2,
                label=f"step2_s{stage}_{task_dir.name}_gpu{gpu}",
                log_path=task_dir / "af3.log",
            )

        _log(f"AF3 PER-GPU YIELD MARKERS ENABLED: {af3_marker_dir}/.af3_active_gpu<g> (gpus={gpus})")
        try:
            merge_res = run_stage_synced_work_stealing(
                selected=selected,
                gpus=gpus,
                shards_root=shards_root,
                merged_root=merged_root,
                jax_cache=args.jax_cache,
                chunk_size=args.chunk_size,
                run_task_fn=_exec_af3_task,
                persistent_cache_prefix=persistent_prefix,
                af3_marker_dir=af3_marker_dir,
                af3_marker_out_root=args.out_root,
            )
        finally:
            for g in gpus:
                _af3_gpu_marker_path(g, af3_marker_dir).unlink(missing_ok=True)
            _log(f"AF3 PER-GPU YIELD MARKERS CLEARED: {af3_marker_dir}/.af3_active_gpu<g> (gpus={gpus})")

        # ---------- MERGE COMPLETE ----------
        all_s1: list[dict[str, Any]] = merge_res["s1_survivors"]
        all_s2 = merge_res["s2_survivors"]
        merged_preds = merge_res["merged_preds"]
        _atomic_write_text(done_merge, f"n_s1={len(all_s1)}\nn_s2={len(all_s2)}\n")
        _log(f"MERGE DONE: n_s1={len(all_s1)} n_s2={len(all_s2)} -> {merged_preds}")

        if args.af3_only:
            _log(f"AF3-ONLY COMPLETE: n_s1={len(all_s1)} n_s2={len(all_s2)} sentinel={done_merge}")
            return 0

        if not all_s2:
            _log("0 Stage-2 survivors after merge — writing empty handoff and exiting cleanly.")
            _export_handoff(
                s1a_json=args.out_root / "stage1a" / "cloud2_stage1a.json",
                s2_surv=[],
                merged_dir=merged_preds,
                out_root=args.out_root,
                gates_meta=gates_meta,
                tier=args.tier,
            )
            return 0

    # ---------- STEP 3: CPU Stage-1A v3.1.1 ----------
    s1a_dir = args.out_root / "stage1a"
    s1a_dir.mkdir(parents=True, exist_ok=True)
    s1a_manifest = s1a_dir / "stage1a_manifest.json"
    s1a_prefix = s1a_dir / "cloud2_stage1a"
    s1a_json = s1a_prefix.with_suffix(".json")
    done_s3 = args.out_root / ".done_step3"
    if done_s3.is_file() and s1a_json.is_file():
        _log(f"[SKIP] Step 3 sentinel exists: {done_s3}")
    else:
        n_m = _build_stage1a_manifest(all_s2, s1a_manifest, gates_meta)
        cmd3 = [
            str(args.prep_py), str(s1a_script),
            "--manifest", str(s1a_manifest),
            "--preds-dir", str(merged_preds),
            "--out-prefix", str(s1a_prefix),
            "--workers", str(args.workers_s1a),
        ]
        wall3 = _run_cmd_pg(cmd3, label="step3_stage1a_v311", env_extra={"CUDA_VISIBLE_DEVICES": ""})
        s1a_rows = _read_json(s1a_json)
        n_pass = sum(1 for r in s1a_rows if r.get("stage1a_pass"))
        _atomic_write_text(done_s3, f"rc=0\nwall_sec={wall3}\nn_in={n_m}\nn_pass={n_pass}\n")

    # ---------- STEP 4: Compact WAN Handoff Bundle ----------
    _export_handoff(
        s1a_json=s1a_json,
        s2_surv=all_s2,
        merged_dir=merged_preds,
        out_root=args.out_root,
        gates_meta=gates_meta,
        tier=args.tier,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
