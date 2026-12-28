#!/usr/bin/env python3
"""CPU-only streaming Step-1 factory on `work` -> auto-push AF3-ready waves to `cloud2`.

Strictly CPU-only (CUDA_VISIBLE_DEVICES="" everywhere; never touches work:0 A100 GPU).
Uses work's verified:
  - w10o_unused_manifest.json (4,197 strictly fresh PDBs; anchor slice [30:77], [77:124],
    then all trackc_only [0:269] in ~40-BB waves)
  - w10cn_extra_manifest.json (2,264 strictly fresh flap-free PDBs; pre-classified once
    into anchor (--pilot-v2) and trackc_only (standard v3) streams, ~40-60 BBs/wave)

For each wave that finishes Step-1 with n_selected > 0:
  - Bundles ONLY selected_catchers_w12a_v3.json + selected relaxed PDBs (~2-4 MB total)
  - Rewrites relaxed_pdb paths to portable cloud2 inbox paths
  - Matches run_cloud2_sharded_v311.py --skip-step1 contract:
      <wave_id>/preaf3/selected_catchers_w12a_v3.json
      <wave_id>/step1_preaf3 -> preaf3 (relative symlink)
      <wave_id>/preaf3/relaxed_pdbs/*.pdb
      <wave_id>/wave_meta.json
      <wave_id>/.done_step1
      <wave_id>/.ready   (atomically finalized LAST after rsync succeeds)
  - Decouples Step-1 compute from rsync retries (network glitch never re-runs Step-1).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any

EXPECTED_GATES_VERSION = "3.1.1"
EXPECTED_GATES_SHA256 = "183776b2fa0c3bf1aca2b308f7a77ad50ec0a3de5a396938e616433be5bdecfb"
EXPECTED_GATES_SHA_PREFIX = EXPECTED_GATES_SHA256[:12]

DEFAULT_REPO_ROOT = Path("<DATA_ROOT>/protein-design/peptide_tag")
DEFAULT_PREP_PY = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
DEFAULT_W10O_MANIFEST = Path("<DATA_ROOT>/peptide_tag/runs/wave10o_unused_v311/w10o_unused_manifest.json")
DEFAULT_W10CN_MANIFEST = Path("<DATA_ROOT>/peptide_tag/runs/wave10cn_extra_flapfree_v311/w10cn_extra_manifest.json")
DEFAULT_WORK_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/work_to_cloud2_waves")
DEFAULT_CLOUD2_HOST = "cloud2"
DEFAULT_CLOUD2_INBOX = "<DATA_ROOT>/peptide_tag/runs/cloud2_af3_inbox"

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


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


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
    timeout_s: float | None = None,
    omp_threads: int = 1,
) -> float:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""  # HARD SAFETY: never touch work:0 A100 GPU
    env["TMPDIR"] = "<DATA_ROOT>/tmp" if Path("<DATA_ROOT>/tmp").is_dir() else env.get("TMPDIR", "/tmp")
    env["PYTHONUNBUFFERED"] = "1"
    nt = str(max(1, int(omp_threads)))
    env["OMP_NUM_THREADS"] = nt
    env["MKL_NUM_THREADS"] = nt
    env["OPENBLAS_NUM_THREADS"] = nt
    env["NUMEXPR_NUM_THREADS"] = nt
    if env_extra:
        env.update(env_extra)
        env["CUDA_VISIBLE_DEVICES"] = ""  # unconditional re-lock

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
            rc = proc.wait(timeout=timeout_s)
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


def verify_gates_on_work(repo_root: Path) -> tuple[dict[str, str], bool]:
    """Verify exact locked v3.1.1 YAML SHA256.

    Returns (gates_meta, allow_dirty_flag). Fails closed on SHA mismatch or git 'M' modification;
    permits --allow-dirty-gates ONLY when the file is untracked ('??') with exact matching SHA256.
    """
    yaml_path = repo_root / "config" / "gates_v3_1_1_locked.yaml"
    if not yaml_path.is_file():
        raise FileNotFoundError(f"Missing locked gates file: {yaml_path}")
    actual_sha = _sha256_file(yaml_path)
    if actual_sha != EXPECTED_GATES_SHA256:
        raise RuntimeError(
            f"Locked gates SHA256 mismatch on {yaml_path}: "
            f"got {actual_sha}, expected {EXPECTED_GATES_SHA256}"
        )

    git_proc = subprocess.run(
        ["git", "-C", str(repo_root), "status", "--porcelain", "config/gates_v3_1_1_locked.yaml"],
        capture_output=True,
        text=True,
        check=False,
        timeout=15,
    )
    status_line = git_proc.stdout.strip()
    if status_line == "":
        allow_dirty = False
    elif status_line.startswith("??"):
        allow_dirty = True
        _log(
            f"GATES NOTE: {yaml_path.name} is untracked in work git index but SHA256 matches "
            f"{EXPECTED_GATES_SHA_PREFIX} verbatim; enabling --allow-dirty-gates."
        )
    else:
        raise RuntimeError(f"Refusing to run with modified gates file in git: {status_line!r}")

    scripts_dir = str(repo_root / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    from v3_gates import assert_gates_yaml_clean, load_gates_v3

    meta = assert_gates_yaml_clean(allow_dirty=allow_dirty)
    if meta["gates_version"] != EXPECTED_GATES_VERSION:
        raise RuntimeError(f"Expected gates_version={EXPECTED_GATES_VERSION}, got {meta['gates_version']}")
    if meta["gates_sha256"] != EXPECTED_GATES_SHA256:
        raise RuntimeError(f"Expected gates_sha256={EXPECTED_GATES_SHA256}, got {meta['gates_sha256']}")
    if bool(load_gates_v3()["pre_af3_harvest"].get("rism_required", False)):
        raise RuntimeError("rism_required must be False for v3.1.1 streamer.")
    return meta, allow_dirty


def load_strictly_fresh_pdbs(manifest_path: Path) -> tuple[list[Path], dict[str, Any]]:
    """Support both w10o_unused_manifest.json and w10cn_extra_manifest.json schemas."""
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing manifest: {manifest_path}")
    data = _read_json(manifest_path)
    if not isinstance(data, dict):
        raise ValueError(f"Manifest must be a dict: {manifest_path}")

    if "prior_wave_hits" in data and "locked_token_hits" in data and "source_dir" in data:
        schema = "w10o_unused"
        base_dir = Path(str(data["source_dir"]))
        excl = {Path(str(x)).stem for x in data["prior_wave_hits"]} | {
            Path(str(x)).stem for x in data["locked_token_hits"]
        }
        fresh_rels = sorted(
            Path(str(x)).name for x in data["pdbs"] if Path(str(x)).stem not in excl
        )
        expected = data.get("n_strictly_fresh_excl_prior_and_locked")
        if expected is not None and len(fresh_rels) != int(expected):
            raise RuntimeError(f"w10o fresh count mismatch: got {len(fresh_rels)}, expected {expected}")
    elif "archive_root_prefix" in data and "excluded_locked_token" in data:
        schema = "w10cn_extra"
        base_dir = Path(str(data["archive_root_prefix"]))
        fresh_rels = sorted(str(x) for x in data["pdbs"])
        expected = data.get("n_pdbs")
        if expected is not None and len(fresh_rels) != int(expected):
            raise RuntimeError(f"w10cn count mismatch: got {len(fresh_rels)}, expected {expected}")
    else:
        raise ValueError(f"Unsupported manifest schema keys={list(data.keys())} in {manifest_path}")

    paths: list[Path] = []
    missing: list[str] = []
    for rel in fresh_rels:
        fp = base_dir / rel
        if fp.is_file():
            paths.append(fp)
        else:
            missing.append(rel)
    if missing:
        raise FileNotFoundError(
            f"{len(missing)} PDBs missing under {base_dir} for {manifest_path} (first={missing[:3]})"
        )
    return paths, {
        "manifest_path": str(manifest_path),
        "schema": schema,
        "base_dir": str(base_dir),
        "n_strictly_fresh": len(paths),
    }


def _classify_one_pdb(pdb_str: str) -> dict[str, Any]:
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


def classify_pool_cached(
    *,
    tag: str,
    fresh_pdbs: list[Path],
    cache_dir: Path,
    repo_root: Path,
    workers: int,
) -> dict[str, list[dict[str, Any]]]:
    cache_json = cache_dir / f"step0_class_{tag}.json"
    if cache_json.is_file():
        cached = _read_json(cache_json)
        if int(cached.get("n_fresh_scanned", -1)) == len(fresh_pdbs):
            _log(
                f"[CACHE] Step-0 {tag}: anchor={len(cached['anchor'])} "
                f"trackc_only={len(cached['trackc_only'])} from {cache_json}"
            )
            return cached

    for p in (str(repo_root / "scripts"), str(repo_root / "scripts/r1_final_sprints")):
        if p not in sys.path:
            sys.path.insert(0, p)

    _log(f"START Step-0 classify {tag}: {len(fresh_pdbs)} PDBs on {workers} CPU workers")
    t0 = time.monotonic()
    ctx = mp.get_context("spawn")
    classified: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        for row in ex.map(_classify_one_pdb, [str(p) for p in fresh_pdbs], chunksize=32):
            classified.append(row)

    anchor = sorted((r for r in classified if r["trackc_pass"] and r["anchor_pass"]), key=lambda r: r["uid"])
    trackc_only = sorted((r for r in classified if r["trackc_pass"] and not r["anchor_pass"]), key=lambda r: r["uid"])
    wall = round(time.monotonic() - t0, 3)
    payload = {
        "tag": tag,
        "completed_utc": _utc_now(),
        "n_fresh_scanned": len(classified),
        "n_anchor": len(anchor),
        "n_trackc_only": len(trackc_only),
        "wall_sec": wall,
        "anchor": anchor,
        "trackc_only": trackc_only,
    }
    _atomic_write_json(cache_json, payload)
    _log(f"DONE  Step-0 classify {tag}: anchor={len(anchor)} trackc_only={len(trackc_only)} wall_sec={wall:.2f}s")
    return payload


def _chunk_slices(total: int, chunk_size: int, start: int = 0) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    pos = max(0, start)
    while pos < total:
        end = min(total, pos + chunk_size)
        out.append((pos, end))
        pos = end
    return out


def build_wave_plan(
    w10o_cls: dict[str, Any],
    w10cn_cls: dict[str, Any],
    *,
    anchor_skip: int = 30,
    anchor_wave_size: int = 47,
    trackc_wave_size: int = 40,
    w10cn_anchor_wave_size: int = 40,
    w10cn_trackc_wave_size: int = 60,
) -> list[dict[str, Any]]:
    waves: list[dict[str, Any]] = []

    # 1) w10o anchor remaining [30:77], [77:124]
    o_anc = w10o_cls["anchor"]
    for s0, s1 in _chunk_slices(len(o_anc), anchor_wave_size, start=anchor_skip):
        waves.append({
            "wave_id": f"work_w10o_anchor_{s0}_{s1}",
            "source_tag": "w10o_unused",
            "tier": "anchor",
            "pilot_v2": True,
            "slice_start": s0,
            "slice_end": s1,
            "rows": o_anc[s0:s1],
        })

    # 2) w10o trackc_only [0:269] in ~40-BB waves (7 waves)
    o_tc = w10o_cls["trackc_only"]
    for s0, s1 in _chunk_slices(len(o_tc), trackc_wave_size, start=0):
        waves.append({
            "wave_id": f"work_w10o_trackc_{s0}_{s1}",
            "source_tag": "w10o_unused",
            "tier": "trackc",
            "pilot_v2": False,
            "slice_start": s0,
            "slice_end": s1,
            "rows": o_tc[s0:s1],
        })

    # 3) w10cn anchor (--pilot-v2) first, then w10cn trackc_only (standard v3)
    cn_anc = w10cn_cls["anchor"]
    for s0, s1 in _chunk_slices(len(cn_anc), w10cn_anchor_wave_size, start=0):
        waves.append({
            "wave_id": f"work_w10cn_anchor_{s0}_{s1}",
            "source_tag": "w10cn_extra",
            "tier": "anchor",
            "pilot_v2": True,
            "slice_start": s0,
            "slice_end": s1,
            "rows": cn_anc[s0:s1],
        })

    cn_tc = w10cn_cls["trackc_only"]
    for s0, s1 in _chunk_slices(len(cn_tc), w10cn_trackc_wave_size, start=0):
        waves.append({
            "wave_id": f"work_w10cn_trackc_{s0}_{s1}",
            "source_tag": "w10cn_extra",
            "tier": "trackc",
            "pilot_v2": False,
            "slice_start": s0,
            "slice_end": s1,
            "rows": cn_tc[s0:s1],
        })

    return waves


def bundle_wave_for_cloud2(
    *,
    wave: dict[str, Any],
    wave_dir: Path,
    sel_json: Path,
    step1_wall_sec: float,
    gates_meta: dict[str, str],
    cloud2_inbox: str,
) -> tuple[Path, dict[str, Any]]:
    """Build compact (<5 MB typical) self-contained cloud2_af3_inbox/<wave_id>/ bundle."""
    wave_id = str(wave["wave_id"])
    selected = _read_json(sel_json)
    if not isinstance(selected, list):
        raise ValueError(f"Expected list in {sel_json}")
    if len(selected) == 0:
        raise ValueError(f"Refusing to bundle empty wave {wave_id}")

    bundle_dir = wave_dir / "bundle"
    if bundle_dir.exists():
        shutil.rmtree(bundle_dir)
    preaf3_bundle = bundle_dir / "preaf3"
    rel_dir = preaf3_bundle / "relaxed_pdbs"
    rel_dir.mkdir(parents=True, exist_ok=True)

    remote_wave_root = f"{cloud2_inbox.rstrip('/')}/{wave_id}"
    rewritten: list[dict[str, Any]] = []
    n_relaxed = 0
    for row in selected:
        r_copy = dict(row)
        # Validate mandatory AF3 keys exist (fail closed)
        for req_k in ("catcher_id", "cseq", "tseq"):
            if not r_copy.get(req_k):
                raise ValueError(f"Candidate missing required key {req_k!r} in {sel_json}: {r_copy}")
        has_refs = ("lys" in r_copy and "glu" in r_copy and "asx" in r_copy) or (
            "idx_k" in r_copy and "idx_e" in r_copy and "idx_d" in r_copy
        )
        if not has_refs:
            raise ValueError(f"Candidate missing triad refs in {sel_json}: {r_copy.get('catcher_id')}")

        src_rel_raw = r_copy.get("relaxed_pdb")
        if src_rel_raw:
            src_rel = Path(str(src_rel_raw))
            if not src_rel.is_file():
                raise FileNotFoundError(
                    f"Missing Step-1 relaxed_pdb for {r_copy['catcher_id']}: {src_rel}"
                )
            dst_name = f"{r_copy['catcher_id']}.pdb" if src_rel.suffix.lower() != ".pdb" else src_rel.name
            dst_rel = rel_dir / dst_name
            shutil.copy2(src_rel, dst_rel)
            r_copy["relaxed_pdb"] = f"{remote_wave_root}/preaf3/relaxed_pdbs/{dst_name}"
            r_copy["relaxed_pdb_work_orig"] = str(src_rel)
            n_relaxed += 1
        rewritten.append(r_copy)

    _atomic_write_json(preaf3_bundle / "selected_catchers_w12a_v3.json", rewritten)
    # Relative symlink so both <wave_id>/preaf3/... and <wave_id>/step1_preaf3/... work identically
    (bundle_dir / "step1_preaf3").symlink_to("preaf3")

    bundle_bytes = sum(
        p.stat().st_size for p in bundle_dir.rglob("*") if p.is_file() and not p.is_symlink()
    )
    meta = {
        "wave_id": wave_id,
        "source_tag": wave["source_tag"],
        "tier": wave["tier"],
        "pilot_v2": bool(wave["pilot_v2"]),
        "slice_start": wave["slice_start"],
        "slice_end": wave["slice_end"],
        "n_bbs": len(wave["rows"]),
        "n_selected": len(rewritten),
        "n_relaxed_pdbs": n_relaxed,
        "bundle_bytes": bundle_bytes,
        "bundle_mb": round(bundle_bytes / (1024 * 1024), 3),
        "step1_wall_sec": step1_wall_sec,
        "gates_version": gates_meta["gates_version"],
        "gates_sha256": gates_meta["gates_sha256"],
        "cloud2_inbox_dir": remote_wave_root,
        "created_utc": _utc_now(),
        "uids": [str(r["uid"]) for r in wave["rows"]],
    }
    _atomic_write_json(bundle_dir / "wave_meta.json", meta)
    _atomic_write_text(
        bundle_dir / ".done_step1",
        (
            f"rc=0\n"
            f"wave_id={wave_id}\n"
            f"tier={wave['tier']}\n"
            f"wall_sec={step1_wall_sec}\n"
            f"n_selected={len(rewritten)}\n"
            f"gates_version={gates_meta['gates_version']}\n"
            f"gates_sha256={gates_meta['gates_sha256']}\n"
        ),
    )
    return bundle_dir, meta


def push_bundle_to_cloud2(
    *,
    bundle_dir: Path,
    wave_id: str,
    cloud2_host: str,
    cloud2_inbox: str,
    meta: dict[str, Any],
    max_retries: int = 3,
) -> None:
    """Push bundle to cloud2 and atomically touch .ready LAST (decoupled retry loop)."""
    remote_root = f"{cloud2_inbox.rstrip('/')}/{wave_id}"
    last_exc: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            _run_cmd_pg(
                [
                    "ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15",
                    cloud2_host, f"mkdir -p {remote_root}",
                ],
                label=f"mkdir_{wave_id}_a{attempt}",
                timeout_s=60.0,
            )
            _run_cmd_pg(
                [
                    "rsync", "-az", "--links", "--exclude=.ready",
                    f"{bundle_dir}/", f"{cloud2_host}:{remote_root}/",
                ],
                label=f"rsync_{wave_id}_a{attempt}",
                timeout_s=180.0,
            )
            ready_line = (
                f"ready_utc={_utc_now()} wave_id={wave_id} n_selected={meta['n_selected']} "
                f"bundle_bytes={meta['bundle_bytes']} gates_sha256={meta['gates_sha256'][:12]}"
            )
            # Atomic verify + .ready flip on remote side
            remote_cmd = (
                f"test -s {remote_root}/preaf3/selected_catchers_w12a_v3.json && "
                f"test -s {remote_root}/.done_step1 && "
                f"printf '%s\\n' '{ready_line}' > {remote_root}/.ready.tmp && "
                f"mv -f {remote_root}/.ready.tmp {remote_root}/.ready"
            )
            _run_cmd_pg(
                ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", cloud2_host, remote_cmd],
                label=f"ready_{wave_id}_a{attempt}",
                timeout_s=60.0,
            )
            _log(
                f"PUSHED {wave_id} -> {cloud2_host}:{remote_root}/ "
                f"(n_selected={meta['n_selected']}, {meta['bundle_mb']:.3f} MB, .ready set)"
            )
            return
        except Exception as exc:
            last_exc = exc
            _log(f"[WARN] push attempt {attempt}/{max_retries} failed for {wave_id}: {exc!r}")
            if attempt < max_retries:
                time.sleep(5.0 * attempt)
    raise RuntimeError(f"Failed to push {wave_id} to {cloud2_host}:{remote_root} after {max_retries} attempts: {last_exc}")


def run_one_wave(
    *,
    wave: dict[str, Any],
    args: argparse.Namespace,
    gates_meta: dict[str, str],
    allow_dirty: bool,
) -> dict[str, Any]:
    wave_id = str(wave["wave_id"])
    wave_dir = args.out_root / wave_id
    done_push = wave_dir / ".done_push"
    done_empty = wave_dir / ".done_empty"
    if done_push.is_file():
        _log(f"[SKIP] Wave already pushed: {wave_id}")
        return {"wave_id": wave_id, "status": "skipped_pushed", **_read_json(wave_dir / "bundle" / "wave_meta.json")}
    if done_empty.is_file():
        _log(f"[SKIP] Wave already completed empty: {wave_id}")
        return {"wave_id": wave_id, "status": "skipped_empty", "n_bbs": len(wave["rows"]), "n_selected": 0}

    tier_dir = wave_dir / "tier_prep_pdbs"
    preaf3_dir = wave_dir / "preaf3"
    sel_json = preaf3_dir / "selected_catchers_w12a_v3.json"
    done_s1 = wave_dir / ".done_step1_work"
    preaf3_script = args.repo_root / "scripts" / "r1_final_sprints" / "run_wave12a_preaf3_v3.py"

    wave_dir.mkdir(parents=True, exist_ok=True)
    if not (done_s1.is_file() and sel_json.is_file()):
        if tier_dir.exists():
            shutil.rmtree(tier_dir)
        tier_dir.mkdir(parents=True, exist_ok=True)
        for row in wave["rows"]:
            src = Path(str(row["pdb"]))
            (tier_dir / src.name).symlink_to(src.resolve())

        max_af3 = max(len(wave["rows"]) * 2, 128)
        cmd = [
            str(args.prep_py), str(preaf3_script),
            "--prep-dirs", str(tier_dir),
            "--outdir", str(preaf3_dir),
            "--workers", str(args.workers),
            "--batch-size", str(args.batch_size),
            "--num-batches", str(args.num_batches),
            "--max-cands-per-bb", str(args.max_cands_per_bb),
            "--max-af3-catchers", str(max_af3),
        ]
        if wave["pilot_v2"]:
            cmd.append("--pilot-v2")
        if allow_dirty:
            cmd.append("--allow-dirty-gates")
        wall_s1 = _run_cmd_pg(
            cmd,
            label=f"step1_{wave_id}",
            log_path=wave_dir / "step1.log",
            omp_threads=args.omp_threads,
        )
        selected_raw = _read_json(sel_json)
        _atomic_write_text(
            done_s1,
            f"rc=0\nwall_sec={wall_s1}\nn_selected={len(selected_raw)}\n",
        )
    else:
        _log(f"[RESUME] Using existing Step-1 output for {wave_id}: {sel_json}")
        wall_s1 = 0.0
        for line in done_s1.read_text(encoding="utf-8").splitlines():
            if line.startswith("wall_sec="):
                wall_s1 = float(line.split("=", 1)[1])
        selected_raw = _read_json(sel_json)

    if len(selected_raw) == 0:
        _atomic_write_text(done_empty, f"completed_utc={_utc_now()}\nn_bbs={len(wave['rows'])}\nn_selected=0\n")
        _log(f"EMPTY WAVE {wave_id}: 0 selected catchers from {len(wave['rows'])} BBs — skipping cloud2 push")
        return {"wave_id": wave_id, "status": "empty", "n_bbs": len(wave["rows"]), "n_selected": 0, "step1_wall_sec": wall_s1}

    bundle_dir, meta = bundle_wave_for_cloud2(
        wave=wave,
        wave_dir=wave_dir,
        sel_json=sel_json,
        step1_wall_sec=wall_s1,
        gates_meta=gates_meta,
        cloud2_inbox=args.cloud2_inbox,
    )
    if args.no_push:
        _log(f"[NO-PUSH] Bundled {wave_id} at {bundle_dir} ({meta['bundle_mb']:.3f} MB)")
        return {"wave_id": wave_id, "status": "bundled_no_push", **meta}

    push_bundle_to_cloud2(
        bundle_dir=bundle_dir,
        wave_id=wave_id,
        cloud2_host=args.cloud2_host,
        cloud2_inbox=args.cloud2_inbox,
        meta=meta,
    )
    _atomic_write_json(done_push, {"pushed_utc": _utc_now(), **meta})
    return {"wave_id": wave_id, "status": "pushed", **meta}


def main() -> int:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT)
    ap.add_argument("--prep-py", type=Path, default=DEFAULT_PREP_PY)
    ap.add_argument("--w10o-manifest", type=Path, default=DEFAULT_W10O_MANIFEST)
    ap.add_argument("--w10cn-manifest", type=Path, default=DEFAULT_W10CN_MANIFEST)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_WORK_OUT_ROOT)
    ap.add_argument("--cloud2-host", default=DEFAULT_CLOUD2_HOST)
    ap.add_argument("--cloud2-inbox", default=DEFAULT_CLOUD2_INBOX)
    ap.add_argument("--workers", type=int, default=96)
    ap.add_argument("--omp-threads", type=int, default=1)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--num-batches", type=int, default=6)
    ap.add_argument("--max-cands-per-bb", type=int, default=24)
    ap.add_argument("--anchor-skip", type=int, default=30)
    ap.add_argument("--anchor-wave-size", type=int, default=47)
    ap.add_argument("--trackc-wave-size", type=int, default=40)
    ap.add_argument("--w10cn-anchor-wave-size", type=int, default=40)
    ap.add_argument("--w10cn-trackc-wave-size", type=int, default=60)
    ap.add_argument("--max-waves", type=int, default=0, help="0 = run all waves continuously.")
    ap.add_argument("--no-push", action="store_true", help="Bundle locally without rsyncing to cloud2.")
    ap.add_argument("--dry-run", action="store_true", help="Verify manifests, gates, Step-0 plan, and exit.")
    args = ap.parse_args()

    gates_meta, allow_dirty = verify_gates_on_work(args.repo_root)
    _log(
        f"GATES OK: version={gates_meta['gates_version']} sha={gates_meta['gates_sha256'][:12]} "
        f"allow_dirty={allow_dirty} workers={args.workers} CUDA_VISIBLE_DEVICES=''"
    )
    if not args.prep_py.is_file():
        raise FileNotFoundError(f"Missing prep python: {args.prep_py}")

    w10o_pdbs, w10o_stats = load_strictly_fresh_pdbs(args.w10o_manifest)
    w10cn_pdbs, w10cn_stats = load_strictly_fresh_pdbs(args.w10cn_manifest)
    _log(f"MANIFESTS OK: w10o={w10o_stats['n_strictly_fresh']} w10cn={w10cn_stats['n_strictly_fresh']}")

    args.out_root.mkdir(parents=True, exist_ok=True)
    cache_dir = args.out_root / "step0_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)

    w10o_cls = classify_pool_cached(
        tag="w10o_unused",
        fresh_pdbs=w10o_pdbs,
        cache_dir=cache_dir,
        repo_root=args.repo_root,
        workers=args.workers,
    )
    w10cn_cls = classify_pool_cached(
        tag="w10cn_extra",
        fresh_pdbs=w10cn_pdbs,
        cache_dir=cache_dir,
        repo_root=args.repo_root,
        workers=args.workers,
    )

    waves = build_wave_plan(
        w10o_cls,
        w10cn_cls,
        anchor_skip=args.anchor_skip,
        anchor_wave_size=args.anchor_wave_size,
        trackc_wave_size=args.trackc_wave_size,
        w10cn_anchor_wave_size=args.w10cn_anchor_wave_size,
        w10cn_trackc_wave_size=args.w10cn_trackc_wave_size,
    )
    plan_summary = [
        {
            "idx": i + 1,
            "wave_id": w["wave_id"],
            "source_tag": w["source_tag"],
            "tier": w["tier"],
            "pilot_v2": w["pilot_v2"],
            "n_bbs": len(w["rows"]),
        }
        for i, w in enumerate(waves)
    ]
    _atomic_write_json(args.out_root / "wave_plan.json", {
        "generated_utc": _utc_now(),
        "gates_version": gates_meta["gates_version"],
        "gates_sha256": gates_meta["gates_sha256"],
        "w10o_stats": w10o_stats,
        "w10cn_stats": w10cn_stats,
        "n_waves": len(plan_summary),
        "waves": plan_summary,
    })
    _log(f"WAVE PLAN: {len(waves)} waves total")
    for row in plan_summary[:15]:
        _log(f"  [{row['idx']:02d}] {row['wave_id']} tier={row['tier']} pilot_v2={row['pilot_v2']} n_bbs={row['n_bbs']}")
    if len(plan_summary) > 15:
        _log(f"  ... ({len(plan_summary) - 15} more waves in {args.out_root / 'wave_plan.json'})")

    if args.dry_run:
        print(json.dumps({"dry_run": True, "n_waves": len(plan_summary), "waves": plan_summary}, indent=2), flush=True)
        return 0

    limit = args.max_waves if args.max_waves > 0 else len(waves)
    results: list[dict[str, Any]] = []
    status_path = args.out_root / "stream_status.json"
    for idx, wave in enumerate(waves[:limit], 1):
        _log(f"=== WAVE {idx}/{limit}: {wave['wave_id']} (n_bbs={len(wave['rows'])}, pilot_v2={wave['pilot_v2']}) ===")
        res = run_one_wave(wave=wave, args=args, gates_meta=gates_meta, allow_dirty=allow_dirty)
        results.append(res)
        _atomic_write_json(status_path, {
            "updated_utc": _utc_now(),
            "pid": os.getpid(),
            "completed_waves": idx,
            "total_planned_waves": len(waves),
            "pushed_waves": sum(1 for r in results if r["status"] in ("pushed", "skipped_pushed")),
            "total_selected_pushed": sum(int(r.get("n_selected", 0)) for r in results if r["status"] in ("pushed", "skipped_pushed")),
            "last_wave": res,
            "results": results,
        })
    _log(f"ALL DONE: {len(results)} waves processed. status={status_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
