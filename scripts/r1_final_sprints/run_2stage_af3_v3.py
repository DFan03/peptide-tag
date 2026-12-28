#!/usr/bin/env python3
"""Inverted 2-Stage AF3 Accelerated Funnel Runner (v3.0).

Replaces legacy work-only run_wave11b_2stage_af3.py (eliminates fake b_iso=90 proxy PDBs):
  Stage 1: 1-seed holo  (seed=101) -> gate iptm >= min_iptm (default 0.60)
           AND top-1 AF3 holo check_cat_comp_v21 (d_K_CG <= 4.5 A, d_E_D <= 4.5 A)
  Stage 2: 1-seed apo1x (seed=101) -> score compute_pillar0b_apo1x_deltagap(...,
           check_core_nnhb=True) against the REAL Stage-1 AF3 holo top-1 CIF
           (real pLDDT b_iso, ZERO proxy PDBs; require n_pass >= 3/5)
  Stage 3: remaining 7 seeds (holo s202/303, apo1x s202/303, apo2x s101,
           sel_tag_scr_v2 s101/202) + merge_preds_for_stage1a()

Hardware & process safety:
  - 5-GPU greedy policy (work:0 allowed ONLY when free VRAM >= 32 GiB).
  - GPU child worker runs with start_new_session=True + os.killpg cleanup.
  - GPU exit (rc == 0) is decoupled from post-run staging/summary via .done_stage<N> sentinels.
  - All survivor/manifest JSONs stamp gates_version + gates_sha256 from config/gates_v3_0_locked.yaml.
"""
from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import time
from typing import Any, Callable

LOCAL_SCRIPT_DIR = Path(__file__).resolve().parent
LOCAL_SCRIPTS_DIR = LOCAL_SCRIPT_DIR.parent
DATA_SCRIPTS_DIR = Path("<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints")
for _p in reversed((
    str(LOCAL_SCRIPT_DIR),
    str(LOCAL_SCRIPTS_DIR),
    str(DATA_SCRIPTS_DIR),
    "<DATA_ROOT>/peptide_tag/scripts/r2_calibration",
    "<DATA_ROOT>/peptide_tag/scripts/xval_sota",
)):
    while _p in sys.path:
        sys.path.remove(_p)
    sys.path.insert(0, _p)

from score_v21_pipeline import check_cat_comp_v21, compute_pillar0b_apo1x_deltagap
from v3_gates import (
    assert_gates_yaml_clean,
    load_gates_v3,
    stamp_gates_metadata,
)

AF3_PY_CANDIDATES: tuple[str, ...] = (
    "/opt/soft/anaconda3/envs/af3/bin/python",
    "/data/miniforge3/envs/af3/bin/python",
)
AF3_SCRIPT_CANDIDATES: tuple[str, ...] = (
    "/opt/soft/alphafold3/run_alphafold.py",
    "/data/tools/alphafold3/run_alphafold.py",
)
AF3_MODEL_DIR_CANDIDATES: tuple[str, ...] = (
    "/opt/soft/alphafold3/models",
    "/data/tools/alphafold3/models",
    "/data/weights/af3",
)
AF3_JAX_CACHE_CANDIDATES: tuple[str, ...] = (
    "<DATA_ROOT>/peptide_tag/af3_jax_cache",
)
WORK_MIN_FREE_VRAM_MIB = 32768  # >= 32 GiB free VRAM guard on shared work:0 A100
WORK_VRAM_POLL_SEC = 60.0
WORK_VRAM_WAIT_TIMEOUT_SEC = 1800.0  # 30 min polite wait before failing closed


def _pick_first_existing(candidates: tuple[str, ...]) -> str:
    for c in candidates:
        if Path(c).exists():
            return c
    return candidates[0]


def resolve_af3_paths(
    *,
    af3_py: str | None = None,
    af3_script: str | None = None,
    af3_model_dir: str | None = None,
    af3_jax_cache: str | None = None,
) -> dict[str, str]:
    """Resolve AF3 runtime paths from explicit CLI overrides or existing host paths (work vs cloud)."""
    return {
        "af3_py": str(af3_py) if af3_py else _pick_first_existing(AF3_PY_CANDIDATES),
        "af3_script": str(af3_script) if af3_script else _pick_first_existing(AF3_SCRIPT_CANDIDATES),
        "af3_model_dir": str(af3_model_dir) if af3_model_dir else _pick_first_existing(AF3_MODEL_DIR_CANDIDATES),
        "af3_jax_cache": str(af3_jax_cache) if af3_jax_cache else _pick_first_existing(AF3_JAX_CACHE_CANDIDATES),
    }


_DEFAULT_AF3_PATHS = resolve_af3_paths()
AF3_PY = _DEFAULT_AF3_PATHS["af3_py"]
AF3_SCRIPT = _DEFAULT_AF3_PATHS["af3_script"]
AF3_MODEL_DIR = _DEFAULT_AF3_PATHS["af3_model_dir"]
AF3_JAX_CACHE = _DEFAULT_AF3_PATHS["af3_jax_cache"]


def deduplicate_manifest_rows(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Normalize multi-mode AF3 manifests to 1 entry per unique catcher_id (fail closed on conflicts)."""
    if not isinstance(rows, list):
        raise ValueError(f"Expected list of candidate dicts, got {type(rows).__name__}")
    has_eval_mode = any(isinstance(r, dict) and ("eval_mode" in r) and (r.get("eval_mode") is not None) for r in rows)
    filtered = [r for r in rows if r.get("eval_mode") == "holo"] if has_eval_mode else list(rows)
    if has_eval_mode and rows and not filtered:
        raise ValueError("Multi-mode manifest contains eval_mode entries, but zero rows have eval_mode == 'holo'.")

    out: list[dict[str, Any]] = []
    seen: dict[str, tuple[str, str]] = {}
    for idx, r in enumerate(filtered):
        if not isinstance(r, dict) or not r.get("catcher_id"):
            raise ValueError(f"Manifest row {idx} is missing required 'catcher_id'.")
        cid = str(r["catcher_id"])
        cseq = str(r.get("cseq") if "cseq" in r else r.get("catcher_seq") or "")
        tseq = str(r.get("tseq") if "tseq" in r else r.get("tag_seq") or "")
        if cid in seen:
            prev_c, prev_t = seen[cid]
            if prev_c != cseq or prev_t != tseq:
                raise ValueError(
                    f"Conflicting duplicate catcher_id={cid!r} in manifest: "
                    f"prev_lens=({len(prev_c)},{len(prev_t)}) vs new_lens=({len(cseq)},{len(tseq)})"
                )
            continue
        seen[cid] = (cseq, tseq)
        out.append(r)
    return out


def _resolve_af3_subdir(preds_dir: Path, name: str) -> Path | None:
    """Resolve AF3 output subdir matching exact case or lowercased name."""
    for cand in (preds_dir / name, preds_dir / name.lower()):
        if cand.is_dir():
            return cand
    return None


def _resolve_seed_model_and_summary(
    pred_subdir: Path,
    seed: int | None = 101,
) -> tuple[Path | None, Path | None, float]:
    """Select the highest ranking_score CIF + summary JSON for a seed (or top-level fallback)."""
    best_cif: Path | None = None
    best_sum: Path | None = None
    best_rank = -1e9
    glob_pat = f"seed-{seed}_sample-*/*_summary_confidences.json" if seed is not None else "seed-*_sample-*/*_summary_confidences.json"
    for sum_p in sorted(pred_subdir.glob(glob_pat)):
        cif_p = sum_p.parent / sum_p.name.replace("_summary_confidences.json", "_model.cif")
        if not cif_p.is_file():
            continue
        data = json.loads(sum_p.read_text(encoding="utf-8"))
        rk = float(data.get("ranking_score", -1.0))
        if rk > best_rank:
            best_rank = rk
            best_cif = cif_p
            best_sum = sum_p
    if best_cif is not None and best_sum is not None:
        return best_cif, best_sum, best_rank
    # Top-level fallback (only when seed matches or seed is None)
    top_sums = sorted(pred_subdir.glob("*_summary_confidences.json"))
    for sum_p in top_sums:
        cif_p = sum_p.parent / sum_p.name.replace("_summary_confidences.json", "_model.cif")
        if cif_p.is_file():
            data = json.loads(sum_p.read_text(encoding="utf-8"))
            rk = float(data.get("ranking_score", -1.0))
            return cif_p, sum_p, rk
    return None, None, float("nan")


def query_gpu_free_vram_mib(gpu_device: int) -> int:
    """Query free GPU memory in MiB via nvidia-smi (fail closed)."""
    proc = subprocess.run(
        [
            "nvidia-smi",
            f"--id={int(gpu_device)}",
            "--query-gpu=memory.free",
            "--format=csv,noheader,nounits",
        ],
        capture_output=True,
        text=True,
        check=True,
        timeout=15,
    )
    line = proc.stdout.strip().splitlines()[0].strip()
    return int(float(line))


def _check_hw_guard(
    gpu_device: int,
    *,
    min_work_free_mib: int = WORK_MIN_FREE_VRAM_MIB,
    poll_s: float = WORK_VRAM_POLL_SEC,
    max_wait_s: float = WORK_VRAM_WAIT_TIMEOUT_SEC,
    sleep_fn: Callable[[float], None] = time.sleep,
    now_fn: Callable[[], float] = time.monotonic,
    af3_paths: dict[str, str] | None = None,
) -> None:
    host = socket.gethostname().lower()
    if (host in ("user", "work") or "work" in host) and int(gpu_device) == 0:
        t_start = now_fn()
        deadline = t_start + max(0.0, float(max_wait_s))
        attempt = 0
        while True:
            free_mib = query_gpu_free_vram_mib(gpu_device)
            if free_mib >= min_work_free_mib:
                if attempt > 0:
                    elapsed = now_fn() - t_start
                    print(
                        f"[VRAM-GUARD] work:{gpu_device} recovered to {free_mib} MiB "
                        f"(>= {min_work_free_mib} MiB) after {elapsed:.0f}s wait.",
                        flush=True,
                    )
                break
            now = now_fn()
            remaining = deadline - now
            if remaining <= 0.0:
                waited = now - t_start
                raise RuntimeError(
                    f"BLOCKED: work:0 free VRAM {free_mib} MiB < required {min_work_free_mib} MiB "
                    f"(32 GiB guard) after waiting {waited:.0f}s (timeout {max_wait_s:.0f}s)."
                )
            attempt += 1
            sleep_for = min(max(1.0, float(poll_s)), remaining)
            print(
                f"[VRAM-GUARD] work:{gpu_device} free VRAM {free_mib} MiB < {min_work_free_mib} MiB; "
                f"polite wait poll #{attempt} sleeping {sleep_for:.0f}s "
                f"({remaining:.0f}s left until timeout).",
                flush=True,
            )
            sleep_fn(sleep_for)
    paths = af3_paths or {
        "af3_py": AF3_PY,
        "af3_script": AF3_SCRIPT,
        "af3_model_dir": AF3_MODEL_DIR,
        "af3_jax_cache": AF3_JAX_CACHE,
    }
    for key in ("af3_py", "af3_script", "af3_model_dir", "af3_jax_cache"):
        req = paths[key]
        if not Path(req).exists():
            raise FileNotFoundError(f"BLOCKED: missing AF3 runtime path on this host ({key}): {req}")


def _terminate_process_group(proc: subprocess.Popen[Any], grace_s: float = 10.0) -> None:
    """Kill entire child process group cleanly (never orphan GPU workers)."""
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


def _run_af3_dir(
    in_dir: Path,
    out_dir: Path,
    gpu_device: int,
    *,
    stage_sentinel: Path | None = None,
    timeout_s: float | None = None,
    af3_paths: dict[str, str] | None = None,
) -> None:
    if stage_sentinel is not None and stage_sentinel.is_file():
        print(f"[SKIP] stage sentinel exists: {stage_sentinel}", flush=True)
        return
    paths = af3_paths or {
        "af3_py": AF3_PY,
        "af3_script": AF3_SCRIPT,
        "af3_model_dir": AF3_MODEL_DIR,
        "af3_jax_cache": AF3_JAX_CACHE,
    }
    _check_hw_guard(gpu_device, af3_paths=paths)
    out_dir.mkdir(parents=True, exist_ok=True)
    af3_bin_dir = str(Path(paths["af3_py"]).parent)
    tmpdir = "<DATA_ROOT>/tmp" if Path("<DATA_ROOT>/tmp").is_dir() else os.environ.get("TMPDIR", "/tmp")
    env = {
        **os.environ,
        "PATH": f"{af3_bin_dir}:{os.environ.get('PATH', '')}",
        "CUDA_VISIBLE_DEVICES": str(int(gpu_device)),
        "TMPDIR": tmpdir,
        "JAX_COMPILATION_CACHE_DIR": str(paths["af3_jax_cache"]),
        "JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS": "0",
        "XLA_PYTHON_CLIENT_PREALLOCATE": "false",
        "XLA_PYTHON_CLIENT_MEM_FRACTION": "0.65",
    }
    cmd = [
        paths["af3_py"],
        paths["af3_script"],
        f"--input_dir={in_dir}",
        f"--output_dir={out_dir}",
        f"--model_dir={paths['af3_model_dir']}",
        f"--jax_compilation_cache_dir={paths['af3_jax_cache']}",
        "--norun_data_pipeline",
        "--run_inference",
        "--num_diffusion_samples=5",
        "--force_output_dir=true",
        "--gpu_device=0",
        "--buckets=128,256,384,512",
    ]
    proc = subprocess.Popen(cmd, env=env, start_new_session=True)
    try:
        rc = proc.wait(timeout=timeout_s)
    except BaseException:
        _terminate_process_group(proc)
        raise
    if rc != 0:
        raise RuntimeError(f"AF3 failed with exit code {rc} for input_dir={in_dir}")
    if stage_sentinel is not None:
        stage_sentinel.parent.mkdir(parents=True, exist_ok=True)
        stage_sentinel.write_text(f"rc=0\nin_dir={in_dir}\nout_dir={out_dir}\n", encoding="utf-8")


def _write_stage1_holo_jsons(candidates: list[dict[str, Any]], out_dir: Path) -> None:
    from build_sprint3_diversity import _write_af3_json

    out_dir.mkdir(parents=True, exist_ok=True)
    for r in candidates:
        cid = r["catcher_id"]
        _write_af3_json(
            out_dir / f"{cid}__holo_s101.json",
            f"{cid}__holo_s101",
            [("A", r["cseq"]), ("B", r["tseq"])],
            seeds=(101,),
        )


def _write_stage2_apo1x_jsons(s1_survivors: list[dict[str, Any]], out_dir: Path) -> None:
    from build_sprint3_diversity import _write_af3_json

    out_dir.mkdir(parents=True, exist_ok=True)
    for r in s1_survivors:
        cid = r["catcher_id"]
        _write_af3_json(
            out_dir / f"{cid}__apo1x_s101.json",
            f"{cid}__apo1x_s101",
            [("A", r["cseq"])],
            seeds=(101,),
        )


def _write_stage3_rest_jsons(s2_survivors: list[dict[str, Any]], out_dir: Path) -> None:
    """Write Stage-3 AF3 JSONs completing the locked v3.1 7-seed budget (holo 3s + apo1x 1s + apo2x 1s + scr_v2 2s)."""
    from build_sprint3_diversity import _write_af3_json
    from build_wave7_af3_manifest import make_same_comp_scramble

    out_dir.mkdir(parents=True, exist_ok=True)
    for r in s2_survivors:
        cid = r["catcher_id"]
        cseq, tseq = r["cseq"], r["tseq"]
        idx_d = int(r["idx_d"])
        scr = r.get("scr_v2") or make_same_comp_scramble(tseq, idx_d)
        r["scr_v2"] = scr
        _write_af3_json(out_dir / f"{cid}__holo_s202_303.json", f"{cid}__holo_s202_303", [("A", cseq), ("B", tseq)], seeds=(202, 303))
        _write_af3_json(out_dir / f"{cid}__apo2x.json", f"{cid}__apo2x", [("A", cseq), ("B", cseq)], seeds=(101,))
        _write_af3_json(out_dir / f"{cid}__sel_tag_scr_v2.json", f"{cid}__sel_tag_scr_v2", [("A", cseq), ("B", scr)], seeds=(101, 202))


def _resolve_triad_refs(r: dict[str, Any]) -> tuple[tuple[str, int], tuple[str, int], tuple[str, int]]:
    if "lys" in r and "asx" in r and "glu" in r:
        return (
            (str(r["lys"][0]), int(r["lys"][1])),
            (str(r["asx"][0]), int(r["asx"][1])),
            (str(r["glu"][0]), int(r["glu"][1])),
        )
    return (
        ("A", int(r["idx_k"])),
        ("B", int(r["idx_d"])),
        ("A", int(r["idx_e"])),
    )


def _score_stage1_holo(
    candidates: list[dict[str, Any]],
    s1_holo_preds_dir: Path,
    *,
    min_iptm: float = 0.60,
    max_d_k_cg: float = 4.5,
    max_d_e_d: float = 4.5,
    holo_suffixes: tuple[str, ...] = ("holo_s101", "holo"),
    seed: int | None = 101,
    audit_out: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Stage 1 (1s holo): gate ipTM >= min_iptm AND check_cat_comp_v21 on real AF3 holo top-1 CIF."""
    keep: list[dict[str, Any]] = []
    for r in candidates:
        cid = r["catcher_id"]
        pdir = None
        for suf in holo_suffixes:
            pdir = _resolve_af3_subdir(s1_holo_preds_dir, f"{cid}__{suf}")
            if pdir is not None:
                break
        if pdir is None:
            rec = {**r, "s1_holo_pass": False, "s1_holo_reason": "missing_pred_dir"}
            if audit_out is not None:
                audit_out.append(dict(stamp_gates_metadata(rec)))
            continue
        top_cif, sum_p, rk = _resolve_seed_model_and_summary(pdir, seed=seed)
        if top_cif is None or sum_p is None:
            rec = {**r, "s1_holo_pass": False, "s1_holo_reason": "missing_cif_or_summary"}
            if audit_out is not None:
                audit_out.append(dict(stamp_gates_metadata(rec)))
            continue
        sum_data = json.loads(sum_p.read_text(encoding="utf-8"))
        iptm = float(sum_data.get("iptm", float("nan")))
        lys_ref, asx_ref, glu_ref = _resolve_triad_refs(r)
        cc = check_cat_comp_v21(top_cif, lys_ref, asx_ref, glu_ref, max_d_k_cg=max_d_k_cg, max_d_e_d=max_d_e_d)
        iptm_ok = math.isfinite(iptm) and (iptm >= float(min_iptm))
        cc_ok = bool(cc.get("cat_comp_ok", False))
        ok = iptm_ok and cc_ok
        reason = "PASS" if ok else ",".join(
            [x for x in ("IPTM_LOW" if not iptm_ok else "", "CAT_COMP_FAIL" if not cc_ok else "") if x]
        )
        rec = {
            **r,
            "s1_holo_iptm": round(iptm, 4) if math.isfinite(iptm) else None,
            "s1_holo_ranking_score": round(rk, 4) if math.isfinite(rk) else None,
            "s1_holo_top1_cif": str(top_cif.resolve()),
            "s1_holo_d_K_CG": cc.get("d_K_CG"),
            "s1_holo_d_E_D": cc.get("d_E_D"),
            "s1_holo_cat_comp_ok": cc_ok,
            "s1_holo_pass": ok,
            "s1_holo_reason": reason,
        }
        stamped = dict(stamp_gates_metadata(rec))
        if audit_out is not None:
            audit_out.append(stamped)
        if ok:
            keep.append(stamped)
    return keep


def _score_stage2_p0b(
    s1_survivors: list[dict[str, Any]],
    s2_apo1x_preds_dir: Path,
    *,
    min_n_pass: int | None = None,
    apo_suffixes: tuple[str, ...] = ("apo1x_s101", "apo1x"),
    seed_filter: int | None = 101,
    audit_out: list[dict[str, Any]] | None = None,
) -> list[dict[str, Any]]:
    """Stage 2 (1s apo1x): Pillar 0b vs REAL Stage-1 AF3 holo top-1 CIF (check_core_nnhb=True, ZERO proxy PDBs)."""
    p0b_cfg = load_gates_v3().get("p0b_v31", {})
    s1a_frac_min = float(p0b_cfg.get("s1a_pass_frac_min", 0.40))
    keep: list[dict[str, Any]] = []
    for r in s1_survivors:
        cid = r["catcher_id"]
        holo_cif_raw = r.get("s1_holo_top1_cif")
        if not holo_cif_raw:
            raise FileNotFoundError(f"Missing s1_holo_top1_cif for {cid} (refusing proxy b_iso=90 PDB)")
        holo_cif = Path(holo_cif_raw)
        if not holo_cif.is_file():
            raise FileNotFoundError(f"Real Stage-1 holo CIF not found for {cid}: {holo_cif}")

        pdir = None
        for suf in apo_suffixes:
            pdir = _resolve_af3_subdir(s2_apo1x_preds_dir, f"{cid}__{suf}")
            if pdir is not None:
                break
        if pdir is None:
            rec = {**r, "s2_p0b_pass": False, "s2_p0b_reason": "missing_apo1x_dir"}
            if audit_out is not None:
                audit_out.append(dict(stamp_gates_metadata(rec)))
            continue

        lys_ref, asx_ref, glu_ref = _resolve_triad_refs(r)
        triad_a = [pos for ch, pos in (lys_ref, asx_ref, glu_ref) if ch == "A"]

        all_seed_dirs = sorted(pdir.glob("seed-*_sample-*"))
        if seed_filter is not None and all_seed_dirs:
            filtered = sorted(pdir.glob(f"seed-{int(seed_filter)}_sample-*"))
            if not filtered:
                raise FileNotFoundError(f"No seed-{seed_filter}_sample-* dirs in {pdir}")
            if len(filtered) != len(all_seed_dirs):
                with tempfile.TemporaryDirectory(prefix=f"p0b_s{seed_filter}_") as tdir:
                    td = Path(tdir)
                    for sd in filtered:
                        (td / sd.name).symlink_to(sd.resolve())
                    p0b = compute_pillar0b_apo1x_deltagap(td, holo_cif, triad_a, check_core_nnhb=True)
            else:
                p0b = compute_pillar0b_apo1x_deltagap(pdir, holo_cif, triad_a, check_core_nnhb=True)
        else:
            p0b = compute_pillar0b_apo1x_deltagap(pdir, holo_cif, triad_a, check_core_nnhb=True)

        n_pass = int(p0b.get("n_pass", 0))
        n_models = int(p0b.get("n_models", 0))
        req_n = (
            int(min_n_pass)
            if min_n_pass is not None
            else math.ceil(s1a_frac_min * n_models)
        )
        ok = (n_models > 0) and (n_pass >= req_n)
        rec = {
            **r,
            "s2_p0b_n_pass": n_pass,
            "s2_p0b_n_models": n_models,
            "s2_p0b_min_required": req_n,
            "s2_p0b_dgap_med": p0b.get("dgap_mean_med"),
            "s2_p0b_wHB_med": p0b.get("wHB_core_med"),
            "s2_p0b_core_nnHB_med": p0b.get("core_nnHB_med"),
            "s2_p0b_ptm_med": p0b.get("ptm_med"),
            "s2_p0b_check_core_nnhb": True,
            "s2_p0b_proxy_used": False,
            "s2_p0b_pass": ok,
            "s2_p0b_reason": "PASS" if ok else f"P0B_{n_pass}_OF_{n_models}",
        }
        stamped = dict(stamp_gates_metadata(rec))
        if audit_out is not None:
            audit_out.append(stamped)
        if ok:
            keep.append(stamped)
    return keep


def merge_preds_for_stage1a(
    s2_survivors: list[dict[str, Any]],
    s1_holo_out: Path,
    s2_apo1x_out: Path,
    s3_rest_out: Path,
    merged_dir: Path,
) -> int:
    """Assemble merged holo (3s) / apo1x (1s) / apo2x (1s) / sel_tag_scr_v2 (2s) = 7s symlink tree for run_stage1a_v21_batch.py."""
    merged_dir.mkdir(parents=True, exist_ok=True)
    n_merged = 0
    for r in s2_survivors:
        cid = r["catcher_id"]
        for mode in ("apo2x", "sel_tag_scr_v2"):
            src = _resolve_af3_subdir(s3_rest_out, f"{cid}__{mode}")
            dst = merged_dir / f"{cid}__{mode}"
            if src is not None and not dst.exists():
                dst.symlink_to(src.resolve())
        for mode, s_first, suf_first, suf_rest in (
            ("holo", s1_holo_out, "holo_s101", "holo_s202_303"),
            ("apo1x", s2_apo1x_out, "apo1x_s101", "apo1x_s202_303"),
        ):
            dst = merged_dir / f"{cid}__{mode}"
            dst.mkdir(parents=True, exist_ok=True)
            src_a = _resolve_af3_subdir(s_first, f"{cid}__{suf_first}")
            src_b = _resolve_af3_subdir(s3_rest_out, f"{cid}__{suf_rest}")
            if src_a is not None:
                for p in src_a.glob("seed-*_sample-*"):
                    tgt = dst / p.name
                    if not tgt.exists():
                        tgt.symlink_to(p.resolve())
                for top in src_a.glob("*_model.cif"):
                    tgt = dst / f"{cid}__{mode}_model.cif"
                    if not tgt.exists():
                        tgt.symlink_to(top.resolve())
                for top in src_a.glob("*_summary_confidences.json"):
                    tgt = dst / f"{cid}__{mode}_summary_confidences.json"
                    if not tgt.exists():
                        tgt.symlink_to(top.resolve())
            if src_b is not None:
                for p in src_b.glob("seed-*_sample-*"):
                    tgt = dst / p.name
                    if not tgt.exists():
                        tgt.symlink_to(p.resolve())
        n_merged += 1
    return n_merged


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates-json", type=Path, required=True, help="List of candidate dicts (catcher_id, cseq, tseq, idx_k/e/d or lys/glu/asx).")
    ap.add_argument("--out-root", type=Path, required=True)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--stage", choices=("1", "2", "3", "merge", "all"), default="all")
    ap.add_argument("--min-iptm", type=float, default=None, help="Defaults to stage1a_post_af3.holo_ipsae_mean_min (0.60).")
    ap.add_argument("--min-p0b-pass", type=int, default=None, help="Defaults to ceil(p0b_v31.s1a_pass_frac_min * n_models) (2/5 or 6/15).")
    ap.add_argument("--timeout-s", type=float, default=None)
    ap.add_argument("--af3-py", type=str, default=None, help="Override AF3 python executable path.")
    ap.add_argument("--af3-script", type=str, default=None, help="Override run_alphafold.py path.")
    ap.add_argument("--af3-model-dir", type=str, default=None, help="Override AF3 weights directory path.")
    ap.add_argument("--af3-jax-cache", type=str, default=None, help="Override JAX compilation cache directory path (for isolated per-GPU shards).")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--allow-dirty-gates", action="store_true")
    args = ap.parse_args()

    meta = assert_gates_yaml_clean(allow_dirty=args.allow_dirty_gates)
    s1a_cfg = load_gates_v3()["stage1a_post_af3"]
    min_iptm = float(s1a_cfg["holo_ipsae_mean_min"]) if args.min_iptm is None else float(args.min_iptm)

    af3_paths = resolve_af3_paths(
        af3_py=args.af3_py,
        af3_script=args.af3_script,
        af3_model_dir=args.af3_model_dir,
        af3_jax_cache=args.af3_jax_cache,
    )
    raw_candidates = json.loads(args.candidates_json.read_text(encoding="utf-8"))
    candidates = deduplicate_manifest_rows(raw_candidates)
    s1_in, s1_out = args.out_root / "s1_holo_jsons", args.out_root / "s1_holo_preds"
    s2_in, s2_out = args.out_root / "s2_apo1x_jsons", args.out_root / "s2_apo1x_preds"
    s3_in, s3_out = args.out_root / "s3_rest_jsons", args.out_root / "s3_rest_preds"
    merged_dir = args.out_root / "merged_preds"

    p0b_frac = float(load_gates_v3().get("p0b_v31", {}).get("s1a_pass_frac_min", 0.40))
    p0b_lbl = f">={args.min_p0b_pass}/5" if args.min_p0b_pass is not None else f">=ceil({p0b_frac}*n_models)"
    if args.dry_run:
        print(
            f"[2-Stage AF3 v3.1.1 DRY-RUN] gates={meta['gates_version']} sha={meta['gates_sha256'][:12]} "
            f"raw={len(raw_candidates)} unique={len(candidates)} "
            f"s1=1s_holo(ipTM>={min_iptm},cat_comp<=4.5A) "
            f"s2=1s_apo1x(real_holo_cif,check_core_nnhb=True,n_pass{p0b_lbl}) "
            f"s3=5s_rest(total_7s:holo3+apo1x1+apo2x1+scr2) gpu={args.gpu_device} "
            f"af3_py={af3_paths['af3_py']} af3_script={af3_paths['af3_script']} "
            f"af3_model_dir={af3_paths['af3_model_dir']}"
        )
        return 0

    args.out_root.mkdir(parents=True, exist_ok=True)
    if args.stage in ("1", "all"):
        _write_stage1_holo_jsons(candidates, s1_in)
        _run_af3_dir(s1_in, s1_out, args.gpu_device, stage_sentinel=args.out_root / ".done_stage1_holo", timeout_s=args.timeout_s, af3_paths=af3_paths)
        s1_audit: list[dict[str, Any]] = []
        s1_keep = _score_stage1_holo(candidates, s1_out, min_iptm=min_iptm, audit_out=s1_audit)
        (args.out_root / "s1_holo_audit.json").write_text(json.dumps(s1_audit, indent=2) + "\n", encoding="utf-8")
        (args.out_root / "s1_survivors.json").write_text(json.dumps(s1_keep, indent=2) + "\n", encoding="utf-8")
        print(f"[Stage 1 holo] {len(s1_keep)}/{len(candidates)} passed (ipTM>={min_iptm}, d_K_CG/d_E_D<=4.5A)", flush=True)
        if args.stage == "1":
            return 0
    elif args.stage == "2":
        s1_keep = json.loads((args.out_root / "s1_survivors.json").read_text(encoding="utf-8"))
        if not s1_keep:
            print("[Stage 2] 0 Stage-1 survivors — short-circuiting Stage 2/3/merge cleanly.", flush=True)
            (args.out_root / "s2_survivors.json").write_text("[]\n", encoding="utf-8")
            return 0
    else:
        s1_keep = []

    if args.stage == "all" and not s1_keep:
        print("[Stage 2] 0 Stage-1 survivors — short-circuiting Stage 2/3/merge cleanly.", flush=True)
        (args.out_root / "s2_survivors.json").write_text("[]\n", encoding="utf-8")
        return 0

    if args.stage in ("2", "all"):
        _write_stage2_apo1x_jsons(s1_keep, s2_in)
        _run_af3_dir(s2_in, s2_out, args.gpu_device, stage_sentinel=args.out_root / ".done_stage2_apo1x", timeout_s=args.timeout_s, af3_paths=af3_paths)
        s2_audit: list[dict[str, Any]] = []
        s2_keep = _score_stage2_p0b(s1_keep, s2_out, min_n_pass=args.min_p0b_pass, audit_out=s2_audit)
        (args.out_root / "s2_apo1x_audit.json").write_text(json.dumps(s2_audit, indent=2) + "\n", encoding="utf-8")
        (args.out_root / "s2_survivors.json").write_text(json.dumps(s2_keep, indent=2) + "\n", encoding="utf-8")
        print(f"[Stage 2 apo1x] {len(s2_keep)}/{len(s1_keep)} passed real-holo P0b ({p0b_lbl}, check_core_nnhb=True)", flush=True)
        if args.stage == "2":
            return 0
    else:
        s2_keep = json.loads((args.out_root / "s2_survivors.json").read_text(encoding="utf-8"))

    if not s2_keep:
        print("[Stage 3] 0 Stage-2 survivors — short-circuiting Stage 3/merge cleanly.", flush=True)
        return 0

    if args.stage in ("3", "all"):
        _write_stage3_rest_jsons(s2_keep, s3_in)
        _run_af3_dir(s3_in, s3_out, args.gpu_device, stage_sentinel=args.out_root / ".done_stage3_rest", timeout_s=args.timeout_s, af3_paths=af3_paths)
        print(f"[Stage 3 rest] COMPLETED 5s rest (7s total) for {len(s2_keep)} survivors", flush=True)
        if args.stage == "3":
            return 0

    if args.stage in ("merge", "all"):
        n_m = merge_preds_for_stage1a(s2_keep, s1_out, s2_out, s3_out, merged_dir)
        manifest_meta = stamp_gates_metadata({
            "n_merged": n_m,
            "merged_dir": str(merged_dir),
            "catcher_ids": [r["catcher_id"] for r in s2_keep],
        })
        (args.out_root / "merge_manifest.json").write_text(json.dumps(manifest_meta, indent=2) + "\n", encoding="utf-8")
        print(f"[Merge] Assembled {n_m} Catchers -> {merged_dir}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
