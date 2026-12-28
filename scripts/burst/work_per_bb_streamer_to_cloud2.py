#!/usr/bin/env python3
"""True per-backbone CPU-only Step-1 streamer on `work` -> `cloud2_af3_inbox`.

Eliminates batch barriers: runs up to `--workers` (default 100) individual
backbones concurrently via `ProcessPoolExecutor(mp_context="spawn")`, using
`concurrent.futures.wait(..., timeout=15.0, return_when=FIRST_COMPLETED)` so
completed passers flush IMMEDIATELY the instant:
  - buffered passers >= `--flush-min` (default 10), OR
  - buffered passers >= `--flush-timeout-min` (default 5) AND elapsed >= `--flush-timeout-sec` (default 180s), OR
  - all submitted backbones have drained and buffered passers >= 1.

Strict safety & parity guarantees:
  - `CUDA_VISIBLE_DEVICES=""` unconditionally enforced in main, workers, and child processes (never touches work:0 A100 GPU).
  - Single-thread BLAS/OMP/MKL/OpenBLAS/NumExpr/Torch/OpenMM inside every worker.
  - Verifies locked `config/gates_v3_1_1_locked.yaml` SHA256 (`183776b2fa0c...`).
  - Produces exact 18-key `selected_catchers_w12a_v3.json` schema parity with `batch4/preaf3/selected_catchers_w12a_v3.json`.
  - Matches `cloud2_af3_inbox/<wave_id>/` contract:
      preaf3/selected_catchers_w12a_v3.json
      step1_preaf3 -> preaf3 (relative symlink)
      preaf3/relaxed_pdbs/*.pdb
      step0_classification.json (compact ss_by_uid enrichment)
      wave_meta.json
      .done_step1
      .ready   (atomically finalized LAST after rsync succeeds)
  - Per-backbone checkpointing (`per_bb_results/<uid>.json`) + decoupled push retry queue
    so restarts resume seamlessly and network glitches never re-run Step-1 compute.

Priority stream (695 unique Track-C backbones total; default skips w10o anchor 10:25 running in PID 3535916 = 680 queued):
  1. Remaining `w10o` `anchor_pass` (`0:10` + `25:124` = 109 BBs, `--pilot-v2`)
  2. All `145` `w10cn` `anchor_pass` BBs (`--pilot-v2`)
  3. All `269` `w10o` `trackc_only` BBs (standard v3)
  4. All `157` `w10cn` `trackc_only` BBs (standard v3)
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from datetime import datetime, timezone
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import shlex
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any

# Unconditional login/GPU & thread safety before importing scientific stacks
os.environ["CUDA_VISIBLE_DEVICES"] = ""
for _tk in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "TORCH_NUM_THREADS",
    "OPENMM_CPU_THREADS",
):
    os.environ[_tk] = "1"

EXPECTED_GATES_VERSION = "3.1.1"
EXPECTED_GATES_SHA256 = "183776b2fa0c3bf1aca2b308f7a77ad50ec0a3de5a396938e616433be5bdecfb"
EXPECTED_GATES_SHA_PREFIX = EXPECTED_GATES_SHA256[:12]

DEFAULT_REPO_ROOT = Path("<DATA_ROOT>/protein-design/peptide_tag")
DEFAULT_PREP_PY = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
DEFAULT_STEP0_CACHE_DIR = Path("<DATA_ROOT>/peptide_tag/runs/work_to_cloud2_waves/step0_cache")
DEFAULT_W10O_MANIFEST = Path("<DATA_ROOT>/peptide_tag/runs/wave10o_unused_v311/w10o_unused_manifest.json")
DEFAULT_W10CN_MANIFEST = Path("<DATA_ROOT>/peptide_tag/runs/wave10cn_extra_flapfree_v311/w10cn_extra_manifest.json")
DEFAULT_SKIP_ACTIVE_SURV = Path(
    "<DATA_ROOT>/peptide_tag/runs/work_to_cloud2_waves/work_w10o_anchor_10_25/preaf3/surviving_backbones.json"
)
DEFAULT_SCHEMA_REF_JSON = Path(
    "<DATA_ROOT>/peptide_tag/runs/wave13_w10o_prod_2026-12-22/batch4/preaf3/selected_catchers_w12a_v3.json"
)
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/work_per_bb_stream_to_cloud2")
DEFAULT_CLOUD2_HOST = "cloud2"
DEFAULT_CLOUD2_INBOX = "<DATA_ROOT>/peptide_tag/runs/cloud2_af3_inbox"

REQUIRED_SELECTED_KEYS = frozenset((
    "L_T",
    "asx",
    "catcher_id",
    "chemistry",
    "composite_feasibility",
    "cseq",
    "gates_sha256",
    "gates_version",
    "glu",
    "idx_d",
    "idx_e",
    "idx_k",
    "lys",
    "relaxed_pdb",
    "scr_v2",
    "track_c_score",
    "tseq",
    "uid",
))

_ACTIVE_LOCK = threading.Lock()
_ACTIVE_PROCS: list[subprocess.Popen[Any]] = []
_STOP_REQUESTED = False


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(msg: str) -> None:
    print(f"[{_utc_now()}] [per-bb] {msg}", flush=True)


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
    global _STOP_REQUESTED
    _STOP_REQUESTED = True
    _log(f"SIGNAL {signum} received — stopping new submissions & terminating active push children")
    with _ACTIVE_LOCK:
        procs = list(_ACTIVE_PROCS)
    for proc in procs:
        _terminate_pg(proc)


def _run_cmd_pg(
    cmd: list[str],
    *,
    label: str,
    timeout_s: float = 180.0,
) -> float:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONUNBUFFERED"] = "1"
    for tk in (
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "TORCH_NUM_THREADS",
        "OPENMM_CPU_THREADS",
    ):
        env[tk] = "1"
    t0 = time.monotonic()
    proc = subprocess.Popen(
        cmd,
        start_new_session=True,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    with _ACTIVE_LOCK:
        _ACTIVE_PROCS.append(proc)
    try:
        out, err = proc.communicate(timeout=timeout_s)
    except BaseException:
        _terminate_pg(proc)
        raise
    finally:
        with _ACTIVE_LOCK:
            if proc in _ACTIVE_PROCS:
                _ACTIVE_PROCS.remove(proc)
    elapsed = round(time.monotonic() - t0, 3)
    if proc.returncode != 0:
        raise RuntimeError(
            f"{label} failed rc={proc.returncode} after {elapsed:.2f}s "
            f"stderr={err.strip()[:400]!r} stdout={out.strip()[:200]!r}"
        )
    return elapsed


def _parse_slice(spec: str) -> tuple[int, int] | None:
    s = str(spec or "").strip()
    if not s or s.lower() in ("none", "off"):
        return None
    if ":" not in s:
        raise ValueError(f"Invalid slice spec {spec!r}; expected 'start:end' or 'none'")
    a, b = s.split(":", 1)
    s0, s1 = int(a.strip()), int(b.strip())
    if s0 < 0 or s1 < s0:
        raise ValueError(f"Invalid slice bounds {spec!r}")
    return s0, s1


def verify_gates_on_work(repo_root: Path) -> tuple[dict[str, str], bool]:
    """Verify exact locked v3.1.1 YAML SHA256 (fails closed on hash mismatch or git 'M')."""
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
            f"GATES NOTE: {yaml_path.name} untracked in work git but SHA256 exact match "
            f"{EXPECTED_GATES_SHA_PREFIX}; enabling allow_dirty=True."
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
    gates_cfg = load_gates_v3()
    if bool(gates_cfg["pre_af3_harvest"].get("rism_required", False)):
        raise RuntimeError("rism_required must be False for v3.1.1 streamer.")
    return {
        "gates_version": str(meta["gates_version"]),
        "gates_sha256": str(meta["gates_sha256"]),
        "max_seqs_per_parent_backbone": str(int(gates_cfg["pre_af3_harvest"]["max_seqs_per_parent_backbone"])),
    }, allow_dirty


def _load_manifest_exclusions(w10o_manifest: Path, w10cn_manifest: Path) -> set[str]:
    """Load locked & prior-wave excluded stems to double-verify 0 locked overlaps."""
    excl: set[str] = set()
    if w10o_manifest.is_file():
        d = _read_json(w10o_manifest)
        for k in ("prior_wave_hits", "locked_token_hits"):
            for item in d.get(k, []) or []:
                excl.add(Path(str(item)).stem)
    if w10cn_manifest.is_file():
        d = _read_json(w10cn_manifest)
        for k in ("excluded_locked_token", "prior_wave_hits", "locked_token_hits"):
            val = d.get(k, [])
            if isinstance(val, list):
                for item in val:
                    excl.add(Path(str(item)).stem)
    return excl


def build_priority_queue(
    *,
    cache_dir: Path,
    w10o_manifest: Path,
    w10cn_manifest: Path,
    skip_o_anchor_slice: tuple[int, int] | None,
    skip_uids_json: Path | None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Build exact priority-ordered backbone list with 0 duplicates and 0 locked overlaps."""
    o_cache_p = cache_dir / "step0_class_w10o_unused.json"
    cn_cache_p = cache_dir / "step0_class_w10cn_extra.json"
    if not o_cache_p.is_file():
        raise FileNotFoundError(f"Missing Step-0 cache: {o_cache_p}")
    if not cn_cache_p.is_file():
        raise FileNotFoundError(f"Missing Step-0 cache: {cn_cache_p}")

    o_cls = _read_json(o_cache_p)
    cn_cls = _read_json(cn_cache_p)
    o_anc = list(o_cls["anchor"])
    o_tc = list(o_cls["trackc_only"])
    cn_anc = list(cn_cls["anchor"])
    cn_tc = list(cn_cls["trackc_only"])

    skip_uids: set[str] = set()
    skipped_by_slice = 0
    if skip_o_anchor_slice is not None:
        s0, s1 = skip_o_anchor_slice
        for r in o_anc[s0:s1]:
            skip_uids.add(str(r["uid"]))
        skipped_by_slice = len(o_anc[s0:s1])
        o_anc_kept = o_anc[:s0] + o_anc[s1:]
    else:
        o_anc_kept = o_anc

    active_json_uids: set[str] = set()
    if skip_uids_json is not None and skip_uids_json.is_file():
        surv_rows = _read_json(skip_uids_json)
        if isinstance(surv_rows, list):
            for r in surv_rows:
                if isinstance(r, dict) and r.get("uid"):
                    active_json_uids.add(str(r["uid"]))
        skip_uids |= active_json_uids

    # Exact priority order:
    #   1. w10o anchor remaining (pilot_v2=True)
    #   2. w10cn anchor all (pilot_v2=True)
    #   3. w10o trackc_only all (pilot_v2=False)
    #   4. w10cn trackc_only all (pilot_v2=False)
    ordered_groups = (
        ("w10o_anchor", "w10o_unused", "anchor", True, o_anc_kept),
        ("w10cn_anchor", "w10cn_extra", "anchor", True, cn_anc),
        ("w10o_trackc", "w10o_unused", "trackc", False, o_tc),
        ("w10cn_trackc", "w10cn_extra", "trackc", False, cn_tc),
    )

    excl_stems = _load_manifest_exclusions(w10o_manifest, w10cn_manifest)
    seen_uids: set[str] = set()
    queue: list[dict[str, Any]] = []
    missing_pdbs: list[str] = []
    dup_uids: list[str] = []
    locked_hits: list[str] = []
    group_counts: dict[str, int] = {}

    for group_name, source_tag, tier, pilot_v2, rows in ordered_groups:
        kept_here = 0
        for row in rows:
            uid = str(row["uid"])
            pdb_str = str(row["pdb"])
            if uid in skip_uids:
                continue
            if uid in excl_stems or Path(pdb_str).stem in excl_stems:
                locked_hits.append(uid)
                continue
            if uid in seen_uids:
                dup_uids.append(uid)
                continue
            seen_uids.add(uid)
            if not Path(pdb_str).is_file():
                missing_pdbs.append(pdb_str)
                continue
            queue.append({
                "priority_idx": len(queue),
                "group": group_name,
                "source_tag": source_tag,
                "tier": tier,
                "pilot_v2": bool(pilot_v2),
                "uid": uid,
                "pdb": pdb_str,
                "ss_class": str(row.get("ss_class") or "unknown"),
                "L_c": int(row.get("L_c") or 0),
                "track_c_score_step0": row.get("track_c_score"),
            })
            kept_here += 1
        group_counts[group_name] = kept_here

    if dup_uids:
        raise RuntimeError(f"Duplicate UIDs detected in priority queue (n={len(dup_uids)}): {dup_uids[:5]}")
    if locked_hits:
        raise RuntimeError(f"Locked/prior-wave UIDs leaked into priority queue (n={len(locked_hits)}): {locked_hits[:5]}")
    if missing_pdbs:
        raise FileNotFoundError(f"Missing PDBs referenced by Step-0 cache (n={len(missing_pdbs)}): {missing_pdbs[:3]}")

    stats = {
        "n_total_source_pool": len(o_anc) + len(cn_anc) + len(o_tc) + len(cn_tc),
        "n_w10o_anchor_total": len(o_anc),
        "n_w10cn_anchor_total": len(cn_anc),
        "n_w10o_trackc_total": len(o_tc),
        "n_w10cn_trackc_total": len(cn_tc),
        "skip_o_anchor_slice": list(skip_o_anchor_slice) if skip_o_anchor_slice else None,
        "n_skipped_by_slice": skipped_by_slice,
        "n_skip_uids_union": len(skip_uids),
        "n_active_json_uids": len(active_json_uids),
        "group_counts": group_counts,
        "n_queued": len(queue),
        "n_duplicates": 0,
        "n_locked_overlaps": 0,
        "n_missing_pdbs": 0,
    }
    return queue, stats


def _finite_float_sort(val: Any) -> float:
    if val is None or isinstance(val, bool):
        return -1e9
    try:
        f = float(val)
    except (TypeError, ValueError):
        return -1e9
    return f if f == f else -1e9


def seq_pair_key(cseq: str, tseq: str) -> str:
    """Canonical key for deduplicating (catcher_aa, tag_aa) candidate pairs."""
    return f"{str(cseq).strip()}|{str(tseq).strip()}"


def _is_mmcif_file(path: Path) -> bool:
    suf = path.suffix.lower()
    if suf in (".cif", ".mmcif"):
        return True
    if suf in (".pdb", ".ent"):
        return False
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for raw in fh:
            s = raw.strip()
            if not s or s.startswith("#"):
                continue
            return s.startswith("data_") or s == "loop_" or s.startswith("_")
    return False


def ca_coord_hash(pdb_or_cif_path: str | Path) -> str:
    """Deterministic SHA256 over ATOM CA (chain, resseq, x, y, z) rounded to 0.01 A.

    Ignores mmCIF/PDB headers, timestamps, author tags, B-factors, and occupancies.
    Uses only the first model and primary altLoc (blank/'A'/'.'/'?').
    """
    path = Path(pdb_or_cif_path)
    if not path.is_file():
        raise FileNotFoundError(f"Structure file not found for CA hash: {path}")

    h = hashlib.sha256()
    n_ca = 0

    if _is_mmcif_file(path):
        cols: list[str] = []
        in_atom_loop = False
        reading_rows = False
        idx_grp = idx_atom = idx_ch = idx_seq = idx_x = idx_y = idx_z = -1
        idx_alt = idx_model = -1
        first_model: str | None = None
        ncols = 0

        def _bind_cols() -> None:
            nonlocal idx_grp, idx_atom, idx_ch, idx_seq, idx_x, idx_y, idx_z
            nonlocal idx_alt, idx_model, ncols
            if "group_PDB" not in cols:
                raise ValueError(f"mmCIF _atom_site missing group_PDB: {path}")
            idx_grp = cols.index("group_PDB")
            if "label_atom_id" in cols:
                idx_atom = cols.index("label_atom_id")
            elif "auth_atom_id" in cols:
                idx_atom = cols.index("auth_atom_id")
            else:
                raise ValueError(f"mmCIF _atom_site missing atom_id column: {path}")
            if "auth_asym_id" in cols:
                idx_ch = cols.index("auth_asym_id")
            elif "label_asym_id" in cols:
                idx_ch = cols.index("label_asym_id")
            else:
                raise ValueError(f"mmCIF _atom_site missing asym_id column: {path}")
            if "auth_seq_id" in cols:
                idx_seq = cols.index("auth_seq_id")
            elif "label_seq_id" in cols:
                idx_seq = cols.index("label_seq_id")
            else:
                raise ValueError(f"mmCIF _atom_site missing seq_id column: {path}")
            idx_x = cols.index("Cartn_x")
            idx_y = cols.index("Cartn_y")
            idx_z = cols.index("Cartn_z")
            idx_alt = cols.index("label_alt_id") if "label_alt_id" in cols else -1
            idx_model = cols.index("pdbx_PDB_model_num") if "pdbx_PDB_model_num" in cols else -1
            ncols = len(cols)

        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for raw in fh:
                line = raw.strip()
                if not line or line.startswith("#"):
                    if reading_rows:
                        break
                    continue
                if line == "loop_":
                    if reading_rows:
                        break
                    cols = []
                    in_atom_loop = False
                    continue
                if line.startswith("data_"):
                    if reading_rows:
                        break
                    continue
                if line.startswith("_atom_site."):
                    if reading_rows:
                        break
                    in_atom_loop = True
                    cols.append(line.split(".", 1)[1].split()[0])
                    continue
                if in_atom_loop:
                    if line.startswith("_"):
                        if reading_rows:
                            break
                        continue
                    if not reading_rows:
                        _bind_cols()
                        reading_rows = True
                    if not line.startswith("ATOM"):
                        continue
                    toks = line.split()
                    if len(toks) != ncols:
                        toks = shlex.split(line)
                    if len(toks) < ncols:
                        raise ValueError(
                            f"Malformed mmCIF _atom_site row in {path}: got {len(toks)} cols, expected {ncols}"
                        )
                    if toks[idx_grp] != "ATOM" or toks[idx_atom] != "CA":
                        continue
                    if idx_alt >= 0 and toks[idx_alt] not in (".", "?", "A"):
                        continue
                    if idx_model >= 0:
                        mval = toks[idx_model]
                        if first_model is None:
                            first_model = mval
                        elif mval != first_model:
                            continue
                    ch = "" if toks[idx_ch] in (".", "?") else toks[idx_ch]
                    resseq = toks[idx_seq]
                    x = round(float(toks[idx_x]), 2) + 0.0
                    y = round(float(toks[idx_y]), 2) + 0.0
                    z = round(float(toks[idx_z]), 2) + 0.0
                    h.update(f"{ch}:{resseq}:{x:.2f}:{y:.2f}:{z:.2f}\n".encode("ascii"))
                    n_ca += 1
        if not cols:
            raise ValueError(f"No _atom_site loop found in mmCIF: {path}")
    else:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("ENDMDL") and n_ca > 0:
                    break
                if not line.startswith("ATOM  "):
                    continue
                if line[12:16].strip() != "CA":
                    continue
                if len(line) > 16 and line[16:17] not in (" ", "A"):
                    continue
                ch = line[21:22].strip()
                resseq = line[22:26].strip()
                x = round(float(line[30:38]), 2) + 0.0
                y = round(float(line[38:46]), 2) + 0.0
                z = round(float(line[46:54]), 2) + 0.0
                h.update(f"{ch}:{resseq}:{x:.2f}:{y:.2f}:{z:.2f}\n".encode("ascii"))
                n_ca += 1

    if n_ca == 0:
        raise ValueError(f"No ATOM CA records found in structure: {path}")
    return h.hexdigest()


def deduplicate_queue_by_ca_hash(
    queue: list[dict[str, Any]],
    *,
    done_uids: set[str] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Deduplicate backbone queue by exact CA-coordinate hash.

    Keeps one canonical backbone per `ca_coord_hash`, preferring any backbone
    already completed in `done_uids` so existing checkpoints suppress remaining
    duplicates cleanly. Preserves relative queue priority ordering.
    """
    done_set = set(done_uids or ())
    groups: dict[str, list[tuple[int, dict[str, Any]]]] = defaultdict(list)
    for idx, item in enumerate(queue):
        hx = ca_coord_hash(item["pdb"])
        groups[hx].append((idx, item))

    keep_by_idx: dict[int, dict[str, Any]] = {}
    skipped: list[dict[str, str]] = []
    n_dup_groups = 0
    max_group_size = 0
    n_done_preferred = 0

    for hx, members in groups.items():
        gsize = len(members)
        if gsize > max_group_size:
            max_group_size = gsize
        if gsize > 1:
            n_dup_groups += 1
        done_members = [m for m in members if str(m[1]["uid"]) in done_set]
        if done_members:
            canon_idx, canon_item = done_members[0]
            if canon_idx != members[0][0]:
                n_done_preferred += 1
        else:
            canon_idx, canon_item = members[0]
        keep_by_idx[canon_idx] = {**canon_item, "ca_hash": hx}
        canon_uid = str(canon_item["uid"])
        for m_idx, m_item in members:
            if m_idx != canon_idx:
                skipped.append({
                    "uid": str(m_item["uid"]),
                    "canonical_uid": canon_uid,
                    "ca_hash": hx,
                })

    deduped = [keep_by_idx[i] for i in sorted(keep_by_idx)]
    stats = {
        "n_input": len(queue),
        "n_unique_ca_hashes": len(deduped),
        "dedup_skipped_n": len(skipped),
        "n_dup_groups": n_dup_groups,
        "max_group_size": max_group_size,
        "n_done_preferred": n_done_preferred,
        "skipped_sample": skipped[:20],
    }
    return deduped, stats


def _run_one_backbone_e2e(payload: dict[str, Any]) -> dict[str, Any]:
    """Run one backbone end-to-end (scan -> SolubleMPNN -> Rosetta FastRelax/IA -> PROPKA3 -> v3.1.1 gate)."""
    # Unconditional GPU & thread lock inside spawned worker
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    for tk in (
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "TORCH_NUM_THREADS",
        "OPENMM_CPU_THREADS",
    ):
        os.environ[tk] = "1"
    if Path("<DATA_ROOT>/tmp").is_dir():
        os.environ["TMPDIR"] = "<DATA_ROOT>/tmp"

    repo_root = Path(payload["repo_root"])
    for p in reversed((
        str(repo_root / "scripts" / "r1_final_sprints"),
        str(repo_root / "scripts"),
        "<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints",
        "<DATA_ROOT>/peptide_tag/scripts/xval_optionA",
        "<DATA_ROOT>/peptide_tag/scripts/r2_calibration",
    )):
        while p in sys.path:
            sys.path.remove(p)
        sys.path.insert(0, p)

    t0 = time.monotonic()
    uid = str(payload["uid"])
    pdb_str = str(payload["pdb"])
    pilot_v2 = bool(payload["pilot_v2"])
    bb_work_dir = Path(payload["bb_work_dir"])
    result_json = Path(payload["result_json"])
    max_per_bb = int(payload["max_per_bb"])

    try:
        from build_wave7_af3_manifest import make_same_comp_scramble
        from run_wave12a_preaf3_v3 import _process_one_backbone_v3, _scan_one_pdb
        from v3_gates import stamp_gates_metadata

        rep = _scan_one_pdb(pdb_str, pilot_v2=pilot_v2)
        if not rep or not rep.get("keep"):
            wall = round(time.monotonic() - t0, 3)
            out = {
                "uid": uid,
                "group": payload["group"],
                "source_tag": payload["source_tag"],
                "tier": payload["tier"],
                "pilot_v2": pilot_v2,
                "ss_class": payload["ss_class"],
                "status": "scan_rejected",
                "reason": (rep or {}).get("reason", "scan_none"),
                "wall_sec": wall,
                "n_raw_passers": 0,
                "selected_entries": [],
                "passer_metrics": [],
                "completed_utc": _utc_now(),
            }
            _atomic_write_json(result_json, out)
            return out

        bb_work_dir.mkdir(parents=True, exist_ok=True)
        raw_rows = _process_one_backbone_v3((
            rep,
            str(bb_work_dir),
            int(payload["batch_size"]),
            int(payload["num_batches"]),
            int(payload["max_cands_per_bb"]),
            False,
            pilot_v2,
            "",  # HARD CPU-ONLY: never pass GPU ID
        ))

        raw_rows.sort(
            key=lambda r: (
                -_finite_float_sort(r.get("composite_feasibility")),
                -_finite_float_sort(r.get("ros_sc")),
                -_finite_float_sort(r.get("ros_pack")),
            )
        )

        selected_entries: list[dict[str, Any]] = []
        passer_metrics: list[dict[str, Any]] = []
        seen_cids: set[str] = set()
        for r in raw_rows:
            cid = str(r["catcher_id"])
            if cid in seen_cids:
                continue
            seen_cids.add(cid)
            rel_pdb = Path(str(r["relaxed_pdb"]))
            if not (rel_pdb.is_file() and rel_pdb.stat().st_size > 1000):
                raise FileNotFoundError(f"Missing/empty relaxed_pdb for {cid}: {rel_pdb}")
            scr = make_same_comp_scramble(str(r["tseq"]), int(r["idx_d"]))
            sel_entry = dict(stamp_gates_metadata({
                "catcher_id": cid,
                "uid": str(r["uid"]),
                "chemistry": "Lys-Asp",
                "L_T": len(str(r["tseq"])),
                "idx_k": int(r["idx_k"]),
                "idx_e": int(r["idx_e"]),
                "idx_d": int(r["idx_d"]),
                "lys": ["A", int(r["idx_k"])],
                "glu": ["A", int(r["idx_e"])],
                "asx": ["B", int(r["idx_d"])],
                "cseq": str(r["cseq"]),
                "tseq": str(r["tseq"]),
                "scr_v2": scr,
                "track_c_score": r["track_c_score"],
                "composite_feasibility": r["composite_feasibility"],
                "relaxed_pdb": str(rel_pdb),
            }))
            selected_entries.append(sel_entry)
            passer_metrics.append({
                "catcher_id": cid,
                "uid": uid,
                "tier": payload["tier"],
                "source_tag": payload["source_tag"],
                "pilot_v2": pilot_v2,
                "ss_class": str(rep.get("ss_class") or payload["ss_class"]),
                "ros_dG": r.get("ros_dG"),
                "ros_pack": r.get("ros_pack"),
                "ros_sc": r.get("ros_sc"),
                "pka_high": r.get("pka_high"),
                "dpka": r.get("dpka"),
                "cycA": r.get("cycA"),
                "intA": r.get("intA"),
                "n_charged4_non_triad": r.get("n_charged4_non_triad"),
                "composite_feasibility": r.get("composite_feasibility"),
                "track_c_score": r.get("track_c_score"),
            })
            if len(selected_entries) >= max_per_bb:
                break

        wall = round(time.monotonic() - t0, 3)
        out = {
            "uid": uid,
            "group": payload["group"],
            "source_tag": payload["source_tag"],
            "tier": payload["tier"],
            "pilot_v2": pilot_v2,
            "ss_class": str(rep.get("ss_class") or payload["ss_class"]),
            "status": "ok" if selected_entries else "zero_passers",
            "wall_sec": wall,
            "n_raw_passers": len(raw_rows),
            "selected_entries": selected_entries,
            "passer_metrics": passer_metrics,
            "completed_utc": _utc_now(),
        }
        _atomic_write_json(result_json, out)
        return out
    except Exception as exc:
        wall = round(time.monotonic() - t0, 3)
        out = {
            "uid": uid,
            "group": payload["group"],
            "source_tag": payload["source_tag"],
            "tier": payload["tier"],
            "pilot_v2": pilot_v2,
            "ss_class": payload["ss_class"],
            "status": "error",
            "error": repr(exc),
            "wall_sec": wall,
            "n_raw_passers": 0,
            "selected_entries": [],
            "passer_metrics": [],
            "completed_utc": _utc_now(),
        }
        _atomic_write_json(result_json, out)
        return out


def validate_selected_schema_parity(
    selected_rows: list[dict[str, Any]],
    *,
    schema_ref_json: Path | None,
    expected_gates_version: str,
    expected_gates_sha256: str,
) -> dict[str, Any]:
    """Fail-closed schema parity check against batch4/preaf3/selected_catchers_w12a_v3.json."""
    if not selected_rows:
        raise ValueError("Cannot validate schema of empty selected_rows list")
    ref_keys: set[str] | None = None
    if schema_ref_json is not None and schema_ref_json.is_file():
        ref_data = _read_json(schema_ref_json)
        if not isinstance(ref_data, list) or not ref_data:
            raise ValueError(f"Invalid reference schema JSON: {schema_ref_json}")
        ref_keys = set(ref_data[0].keys())
        missing_req = REQUIRED_SELECTED_KEYS - ref_keys
        if missing_req:
            raise RuntimeError(f"Reference schema missing expected keys: {sorted(missing_req)}")
    target_keys = ref_keys if ref_keys is not None else set(REQUIRED_SELECTED_KEYS)

    for i, row in enumerate(selected_rows):
        row_keys = set(row.keys())
        missing = target_keys - row_keys
        extra = row_keys - target_keys
        if missing or extra:
            raise RuntimeError(
                f"Schema parity mismatch at row {i} ({row.get('catcher_id')}): "
                f"missing={sorted(missing)} extra={sorted(extra)}"
            )
        for req_k in ("catcher_id", "uid", "cseq", "tseq", "scr_v2", "relaxed_pdb"):
            if not row.get(req_k):
                raise RuntimeError(f"Empty required field {req_k!r} at row {i} ({row.get('catcher_id')})")
        if str(row["gates_version"]) != expected_gates_version:
            raise RuntimeError(
                f"gates_version mismatch at row {i}: {row['gates_version']!r} != {expected_gates_version!r}"
            )
        if str(row["gates_sha256"]) != expected_gates_sha256:
            raise RuntimeError(
                f"gates_sha256 mismatch at row {i}: {row['gates_sha256']!r} != {expected_gates_sha256!r}"
            )
        for ref_k in ("lys", "glu", "asx"):
            val = row.get(ref_k)
            if not (isinstance(val, list) and len(val) == 2 and isinstance(val[0], str) and isinstance(val[1], int)):
                raise RuntimeError(f"Invalid triad ref {ref_k}={val!r} at row {i}")
    return {
        "n_rows_checked": len(selected_rows),
        "n_keys": len(target_keys),
        "keys": sorted(target_keys),
        "schema_ref_json": str(schema_ref_json) if (schema_ref_json and schema_ref_json.is_file()) else None,
        "exact_match": True,
    }


def bundle_stream_wave(
    *,
    wave_id: str,
    entries_with_meta: list[dict[str, Any]],
    waves_root: Path,
    gates_meta: dict[str, str],
    cloud2_inbox: str,
    schema_ref_json: Path | None,
) -> tuple[Path, dict[str, Any]]:
    """Build compact self-contained cloud2_af3_inbox/<wave_id>/ bundle."""
    if not entries_with_meta:
        raise ValueError(f"Refusing to bundle empty wave {wave_id}")

    wave_dir = waves_root / wave_id
    bundle_dir = wave_dir / "bundle"
    if bundle_dir.exists():
        shutil.rmtree(bundle_dir)
    preaf3_dir = bundle_dir / "preaf3"
    rel_dir = preaf3_dir / "relaxed_pdbs"
    rel_dir.mkdir(parents=True, exist_ok=True)

    remote_wave_root = f"{cloud2_inbox.rstrip('/')}/{wave_id}"
    rewritten: list[dict[str, Any]] = []
    orig_pdb_map: dict[str, str] = {}
    tier_counter: Counter[str] = Counter()
    source_counter: Counter[str] = Counter()
    ss_by_uid: dict[str, str] = {}
    uids: list[str] = []
    cids: list[str] = []
    seen_seq_keys: set[str] = set()
    n_seq_dups_dropped = 0

    for item in entries_with_meta:
        row = dict(item["entry"])
        cid = str(row["catcher_id"])
        uid = str(row["uid"])
        skey = seq_pair_key(str(row["cseq"]), str(row["tseq"]))
        if skey in seen_seq_keys:
            n_seq_dups_dropped += 1
            continue
        seen_seq_keys.add(skey)
        src_rel = Path(str(row["relaxed_pdb"]))
        if not (src_rel.is_file() and src_rel.stat().st_size > 1000):
            raise FileNotFoundError(f"Missing/empty relaxed_pdb for {cid}: {src_rel}")
        dst_name = f"{cid}.pdb" if src_rel.suffix.lower() != ".pdb" else src_rel.name
        dst_rel = rel_dir / dst_name
        shutil.copy2(src_rel, dst_rel)
        orig_pdb_map[cid] = str(src_rel)
        row["relaxed_pdb"] = f"{remote_wave_root}/preaf3/relaxed_pdbs/{dst_name}"
        rewritten.append(row)
        cids.append(cid)
        if uid not in uids:
            uids.append(uid)
        tier_counter[str(item["tier"])] += 1
        source_counter[str(item["source_tag"])] += 1
        ss_by_uid[uid] = str(item.get("ss_class") or "unknown")

    schema_check = validate_selected_schema_parity(
        rewritten,
        schema_ref_json=schema_ref_json,
        expected_gates_version=gates_meta["gates_version"],
        expected_gates_sha256=gates_meta["gates_sha256"],
    )

    _atomic_write_json(preaf3_dir / "selected_catchers_w12a_v3.json", rewritten)
    (bundle_dir / "step1_preaf3").symlink_to("preaf3")
    _atomic_write_json(
        bundle_dir / "step0_classification.json",
        {
            "source": "work_per_bb_streamer_to_cloud2",
            "wave_id": wave_id,
            "n_selected_catchers": len(rewritten),
            "n_unique_uids": len(uids),
            "ss_by_uid": ss_by_uid,
        },
    )

    wave_tier = next(iter(tier_counter.keys())) if len(tier_counter) == 1 else "all"
    bundle_bytes = sum(
        p.stat().st_size for p in bundle_dir.rglob("*") if p.is_file() and not p.is_symlink()
    )
    meta = {
        "wave_id": wave_id,
        "source": "work_per_bb_streamer",
        "tier": wave_tier,
        "tiers_breakdown": dict(tier_counter),
        "sources_breakdown": dict(source_counter),
        "n_unique_bbs": len(uids),
        "n_selected": len(rewritten),
        "n_relaxed_pdbs": len(rewritten),
        "n_seq_dups_dropped": n_seq_dups_dropped,
        "bundle_bytes": bundle_bytes,
        "bundle_mb": round(bundle_bytes / (1024 * 1024), 3),
        "gates_version": gates_meta["gates_version"],
        "gates_sha256": gates_meta["gates_sha256"],
        "cloud2_inbox_dir": remote_wave_root,
        "schema_check": schema_check,
        "uids": uids,
        "catcher_ids": cids,
        "relaxed_pdb_work_orig_by_cid": orig_pdb_map,
        "created_utc": _utc_now(),
    }
    _atomic_write_json(bundle_dir / "wave_meta.json", meta)
    _atomic_write_text(
        bundle_dir / ".done_step1",
        (
            f"rc=0\n"
            f"source=work_per_bb_streamer\n"
            f"wave_id={wave_id}\n"
            f"tier={wave_tier}\n"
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
    """Push bundle to cloud2 inbox and atomically touch .ready LAST."""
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
            remote_cmd = (
                f"test -s {remote_root}/preaf3/selected_catchers_w12a_v3.json && "
                f"test -s {remote_root}/.done_step1 && "
                f"test -L {remote_root}/step1_preaf3 && "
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
                f"(n_selected={meta['n_selected']}, bbs={meta['n_unique_bbs']}, "
                f"tier={meta['tier']}, {meta['bundle_mb']:.3f} MB, .ready set)"
            )
            return
        except Exception as exc:
            last_exc = exc
            _log(f"[WARN] push attempt {attempt}/{max_retries} failed for {wave_id}: {exc!r}")
            if attempt < max_retries:
                time.sleep(5.0 * attempt)
    raise RuntimeError(f"Failed to push {wave_id} after {max_retries} attempts: {last_exc}")


def main() -> int:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT)
    ap.add_argument("--step0-cache-dir", type=Path, default=DEFAULT_STEP0_CACHE_DIR)
    ap.add_argument("--w10o-manifest", type=Path, default=DEFAULT_W10O_MANIFEST)
    ap.add_argument("--w10cn-manifest", type=Path, default=DEFAULT_W10CN_MANIFEST)
    ap.add_argument("--skip-o-anchor-slice", default="10:25", help="Slice of w10o anchor running elsewhere (e.g. '10:25' or 'none').")
    ap.add_argument("--skip-uids-json", type=Path, default=DEFAULT_SKIP_ACTIVE_SURV, help="Optional surviving_backbones.json of active run to exclude.")
    ap.add_argument("--schema-ref-json", type=Path, default=DEFAULT_SCHEMA_REF_JSON)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--cloud2-host", default=DEFAULT_CLOUD2_HOST)
    ap.add_argument("--cloud2-inbox", default=DEFAULT_CLOUD2_INBOX)
    ap.add_argument("--wave-prefix", default="work_stream")
    ap.add_argument("--workers", type=int, default=100)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--num-batches", type=int, default=4)
    ap.add_argument("--max-cands-per-bb", type=int, default=16)
    ap.add_argument("--max-per-bb", type=int, default=None, help="Override max passers per parent backbone (default: locked YAML value = 2).")
    ap.add_argument("--flush-min", type=int, default=10, help="Flush immediately when buffered passers >= N.")
    ap.add_argument("--flush-timeout-sec", type=float, default=180.0, help="Flush timer threshold (seconds).")
    ap.add_argument("--flush-timeout-min", type=int, default=5, help="Minimum passers required for timer flush.")
    ap.add_argument("--poll-sec", type=float, default=15.0, help="Wait timeout so flush timer fires promptly.")
    ap.add_argument("--limit", type=int, default=0, help="Process only first N priority backbones (0 = all).")
    ap.add_argument("--dry-run-push", action="store_true", help="Bundle locally and verify schema parity without rsyncing to cloud2.")
    ap.add_argument("--dry-run-plan", action="store_true", help="Verify gates & priority queue counts and exit without compute.")
    args = ap.parse_args()

    t_start = time.monotonic()
    gates_meta, _allow_dirty = verify_gates_on_work(args.repo_root)
    max_per_bb = int(gates_meta["max_seqs_per_parent_backbone"]) if args.max_per_bb is None else int(args.max_per_bb)
    if max_per_bb <= 0:
        raise ValueError(f"max_per_bb must be > 0, got {max_per_bb}")

    skip_slice = _parse_slice(args.skip_o_anchor_slice)
    queue, q_stats = build_priority_queue(
        cache_dir=args.step0_cache_dir,
        w10o_manifest=args.w10o_manifest,
        w10cn_manifest=args.w10cn_manifest,
        skip_o_anchor_slice=skip_slice,
        skip_uids_json=args.skip_uids_json,
    )

    per_bb_results_dir = args.out_root / "per_bb_results"
    done_checkpoint_uids: set[str] = set()
    if per_bb_results_dir.is_dir():
        for res_p in per_bb_results_dir.glob("*.json"):
            try:
                cached_res = _read_json(res_p)
                if cached_res.get("status") in ("ok", "zero_passers", "scan_rejected"):
                    done_checkpoint_uids.add(str(cached_res.get("uid") or res_p.stem))
            except Exception as exc:
                _log(f"[WARN] Ignoring corrupt checkpoint during dedup scan {res_p}: {exc!r}")

    queue, dedup_stats = deduplicate_queue_by_ca_hash(queue, done_uids=done_checkpoint_uids)
    dedup_skipped_n = int(dedup_stats["dedup_skipped_n"])
    q_stats["n_queued_pre_dedup"] = q_stats["n_queued"]
    q_stats["n_queued"] = len(queue)
    q_stats["dedup_skipped_n"] = dedup_skipped_n
    q_stats["ca_dedup"] = dedup_stats

    if args.limit > 0:
        queue = queue[: args.limit]

    _log(
        f"GATES OK: v{gates_meta['gates_version']} sha={gates_meta['gates_sha256'][:12]} "
        f"CUDA_VISIBLE_DEVICES='' workers={args.workers} max_per_bb={max_per_bb} "
        f"flush=({args.flush_min} or {args.flush_timeout_min}@{args.flush_timeout_sec:.0f}s) "
        f"dry_run_push={args.dry_run_push}"
    )
    _log(
        f"QUEUE OK: total_pool={q_stats['n_total_source_pool']} skipped={q_stats['n_skip_uids_union']} "
        f"pre_dedup={q_stats['n_queued_pre_dedup']} queued={len(queue)} "
        f"dedup_skipped_n={dedup_skipped_n} groups={q_stats['group_counts']} "
        f"dups=0 locked_overlaps=0"
    )
    _log(
        f"CA-DEDUP OK: input={dedup_stats['n_input']} unique={dedup_stats['n_unique_ca_hashes']} "
        f"dedup_skipped_n={dedup_skipped_n} dup_groups={dedup_stats['n_dup_groups']} "
        f"max_group={dedup_stats['max_group_size']} done_preferred={dedup_stats['n_done_preferred']}"
    )

    args.out_root.mkdir(parents=True, exist_ok=True)
    _atomic_write_json(args.out_root / "queue_stats.json", {
        "generated_utc": _utc_now(),
        "gates_version": gates_meta["gates_version"],
        "gates_sha256": gates_meta["gates_sha256"],
        "limit": args.limit,
        **q_stats,
    })

    if args.dry_run_plan:
        print(json.dumps({"dry_run_plan": True, "gates": gates_meta, **q_stats, "n_selected_limit": len(queue)}, indent=2), flush=True)
        return 0

    per_bb_work_dir = args.out_root / "per_bb_work"
    waves_root = args.out_root / "waves"
    per_bb_results_dir.mkdir(parents=True, exist_ok=True)
    per_bb_work_dir.mkdir(parents=True, exist_ok=True)
    waves_root.mkdir(parents=True, exist_ok=True)

    state_path = args.out_root / "streamer_state.json"
    status_path = args.out_root / "stream_status.json"
    if state_path.is_file():
        state = _read_json(state_path)
    else:
        state = {
            "created_utc": _utc_now(),
            "next_wave_seq": 1,
            "flushed_catcher_ids": [],
            "flushed_seq_keys": [],
            "dedup_skipped_n": dedup_skipped_n,
            "dedup_seq_skipped_n": 0,
            "pushed_waves": [],
            "pending_push_waves": [],
            "bundled_no_push_waves": [],
        }

    flushed_cids: set[str] = set(state.get("flushed_catcher_ids", []))
    flushed_seq_keys: set[str] = set(state.get("flushed_seq_keys", []))
    # Backfill flushed_seq_keys from already-bundled local waves on first restart
    for wave_sel_p in sorted(waves_root.glob(f"{args.wave_prefix}_*/bundle/preaf3/selected_catchers_w12a_v3.json")):
        try:
            for wrow in _read_json(wave_sel_p):
                if isinstance(wrow, dict) and str(wrow.get("catcher_id", "")) in flushed_cids:
                    if wrow.get("cseq") and wrow.get("tseq"):
                        flushed_seq_keys.add(seq_pair_key(str(wrow["cseq"]), str(wrow["tseq"])))
        except Exception as exc:
            _log(f"[WARN] Could not seed flushed_seq_keys from {wave_sel_p}: {exc!r}")

    state["dedup_skipped_n"] = dedup_skipped_n
    state["ca_dedup"] = dedup_stats
    buffered: list[dict[str, Any]] = []
    buffered_cids: set[str] = set()
    buffered_seq_keys: set[str] = set()
    dedup_seq_skipped_n = int(state.get("dedup_seq_skipped_n", 0))
    buffer_first_ts: float | None = None
    done_bbs = 0
    ok_bbs = 0
    zero_bbs = 0
    err_bbs = 0
    scan_rej_bbs = 0
    total_passers_seen = 0
    total_passers_flushed = 0
    resumed_bbs = 0

    def _save_state() -> None:
        state["updated_utc"] = _utc_now()
        state["flushed_catcher_ids"] = sorted(flushed_cids)
        state["flushed_seq_keys"] = sorted(flushed_seq_keys)
        state["dedup_skipped_n"] = dedup_skipped_n
        state["dedup_seq_skipped_n"] = dedup_seq_skipped_n
        _atomic_write_json(state_path, state)

    _save_state()
    _log(f"SEQ-DEDUP SEED: flushed_cids={len(flushed_cids)} flushed_seq_keys={len(flushed_seq_keys)}")

    def _write_status(n_pending_futs: int, state_label: str) -> None:
        _atomic_write_json(status_path, {
            "updated_utc": _utc_now(),
            "pid": os.getpid(),
            "state": state_label,
            "elapsed_sec": round(time.monotonic() - t_start, 2),
            "workers": args.workers,
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
            "gates_version": gates_meta["gates_version"],
            "gates_sha256": gates_meta["gates_sha256"],
            "n_queued": len(queue),
            "dedup_skipped_n": dedup_skipped_n,
            "dedup_seq_skipped_n": dedup_seq_skipped_n,
            "n_done_bbs": done_bbs,
            "n_resumed_bbs": resumed_bbs,
            "n_pending_bbs": n_pending_futs,
            "n_ok_bbs": ok_bbs,
            "n_zero_passers_bbs": zero_bbs,
            "n_scan_rejected_bbs": scan_rej_bbs,
            "n_error_bbs": err_bbs,
            "n_buffered_passers": len(buffered),
            "n_total_passers_seen": total_passers_seen,
            "n_total_passers_flushed": total_passers_flushed,
            "n_pushed_waves": len(state.get("pushed_waves", [])),
            "n_pending_push_waves": len(state.get("pending_push_waves", [])),
            "n_bundled_no_push_waves": len(state.get("bundled_no_push_waves", [])),
            "next_wave_seq": int(state["next_wave_seq"]),
        })

    def _ingest_bb_result(res: dict[str, Any]) -> None:
        nonlocal done_bbs, ok_bbs, zero_bbs, err_bbs, scan_rej_bbs
        nonlocal total_passers_seen, buffer_first_ts, dedup_seq_skipped_n
        done_bbs += 1
        st = str(res.get("status"))
        if st == "ok":
            ok_bbs += 1
        elif st == "zero_passers":
            zero_bbs += 1
        elif st == "scan_rejected":
            scan_rej_bbs += 1
        else:
            err_bbs += 1
        entries = list(res.get("selected_entries") or [])
        added = 0
        seq_skipped_here = 0
        for entry in entries:
            cid = str(entry["catcher_id"])
            if cid in flushed_cids or cid in buffered_cids:
                continue
            skey = seq_pair_key(str(entry["cseq"]), str(entry["tseq"]))
            if skey in flushed_seq_keys or skey in buffered_seq_keys:
                dedup_seq_skipped_n += 1
                seq_skipped_here += 1
                continue
            buffered.append({
                "entry": entry,
                "tier": str(res["tier"]),
                "source_tag": str(res["source_tag"]),
                "ss_class": str(res.get("ss_class") or "unknown"),
            })
            buffered_cids.add(cid)
            buffered_seq_keys.add(skey)
            added += 1
            total_passers_seen += 1
        if added > 0 and buffer_first_ts is None:
            buffer_first_ts = time.monotonic()
        _log(
            f"BB {done_bbs}/{len(queue)} uid={res['uid']} grp={res['group']} status={st} "
            f"passers={len(entries)} (+{added} buf"
            + (f", -{seq_skipped_here} seqdup" if seq_skipped_here else "")
            + f") wall={res.get('wall_sec', 0):.1f}s "
            f"buf={len(buffered)} flushed={total_passers_flushed}"
            + (f" err={res['error']}" if st == "error" else "")
        )

    def _retry_pending_pushes() -> None:
        if args.dry_run_push or not state.get("pending_push_waves"):
            return
        still_pending: list[dict[str, Any]] = []
        for item in list(state["pending_push_waves"]):
            wid = str(item["wave_id"])
            bdir = Path(str(item["bundle_dir"]))
            meta = item["meta"]
            try:
                push_bundle_to_cloud2(
                    bundle_dir=bdir,
                    wave_id=wid,
                    cloud2_host=args.cloud2_host,
                    cloud2_inbox=args.cloud2_inbox,
                    meta=meta,
                    max_retries=2,
                )
                state["pushed_waves"].append({
                    "wave_id": wid,
                    "pushed_utc": _utc_now(),
                    "n_selected": meta["n_selected"],
                    "n_unique_bbs": meta["n_unique_bbs"],
                    "bundle_mb": meta["bundle_mb"],
                    "tier": meta["tier"],
                })
            except Exception as exc:
                _log(f"[WARN] deferred retry push failed for {wid}: {exc!r}")
                still_pending.append(item)
        state["pending_push_waves"] = still_pending
        _save_state()

    def _flush_buffer(reason: str) -> None:
        nonlocal buffered, buffered_cids, buffered_seq_keys, buffer_first_ts, total_passers_flushed
        if not buffered:
            return
        batch = list(buffered)
        buffered = []
        buffered_cids = set()
        buffered_seq_keys = set()
        buffer_first_ts = None

        seq = int(state["next_wave_seq"])
        wave_id = f"{args.wave_prefix}_{seq:04d}"
        state["next_wave_seq"] = seq + 1

        bundle_dir, meta = bundle_stream_wave(
            wave_id=wave_id,
            entries_with_meta=batch,
            waves_root=waves_root,
            gates_meta=gates_meta,
            cloud2_inbox=args.cloud2_inbox,
            schema_ref_json=args.schema_ref_json,
        )
        for item in batch:
            flushed_cids.add(str(item["entry"]["catcher_id"]))
            flushed_seq_keys.add(seq_pair_key(str(item["entry"]["cseq"]), str(item["entry"]["tseq"])))
        total_passers_flushed += int(meta["n_selected"])

        if args.dry_run_push:
            _log(
                f"[DRY-RUN-PUSH] {wave_id} reason={reason} n_selected={meta['n_selected']} "
                f"bbs={meta['n_unique_bbs']} {meta['bundle_mb']:.3f} MB "
                f"schema_exact_match={meta['schema_check']['exact_match']} "
                f"bundle={bundle_dir}"
            )
            state["bundled_no_push_waves"].append({
                "wave_id": wave_id,
                "reason": reason,
                "created_utc": _utc_now(),
                "n_selected": meta["n_selected"],
                "n_unique_bbs": meta["n_unique_bbs"],
                "bundle_mb": meta["bundle_mb"],
                "bundle_dir": str(bundle_dir),
                "schema_check": meta["schema_check"],
            })
            _save_state()
            return

        try:
            push_bundle_to_cloud2(
                bundle_dir=bundle_dir,
                wave_id=wave_id,
                cloud2_host=args.cloud2_host,
                cloud2_inbox=args.cloud2_inbox,
                meta=meta,
                max_retries=3,
            )
            state["pushed_waves"].append({
                "wave_id": wave_id,
                "reason": reason,
                "pushed_utc": _utc_now(),
                "n_selected": meta["n_selected"],
                "n_unique_bbs": meta["n_unique_bbs"],
                "bundle_mb": meta["bundle_mb"],
                "tier": meta["tier"],
            })
        except Exception as exc:
            _log(f"[WARN] push failed for {wave_id}; queued for retry without rerunning Step-1: {exc!r}")
            state["pending_push_waves"].append({
                "wave_id": wave_id,
                "bundle_dir": str(bundle_dir),
                "meta": meta,
                "queued_utc": _utc_now(),
            })
        _save_state()

    def _maybe_flush(force_drain: bool = False) -> None:
        if not buffered:
            return
        if len(buffered) >= args.flush_min:
            _flush_buffer(reason=f"count>={args.flush_min}")
            return
        if (
            len(buffered) >= args.flush_timeout_min
            and buffer_first_ts is not None
            and (time.monotonic() - buffer_first_ts) >= args.flush_timeout_sec
        ):
            _flush_buffer(reason=f"timer>={args.flush_timeout_sec:.0f}s_n>={args.flush_timeout_min}")
            return
        if force_drain and len(buffered) >= 1:
            _flush_buffer(reason="drain")

    # Resume any already-completed per-BB checkpoints first
    to_submit: list[dict[str, Any]] = []
    for item in queue:
        res_p = per_bb_results_dir / f"{item['uid']}.json"
        if res_p.is_file():
            try:
                cached_res = _read_json(res_p)
                if cached_res.get("status") in ("ok", "zero_passers", "scan_rejected"):
                    resumed_bbs += 1
                    _ingest_bb_result(cached_res)
                    _maybe_flush(force_drain=False)
                    continue
            except Exception as exc:
                _log(f"[WARN] Ignoring corrupt checkpoint {res_p}: {exc!r}")
        to_submit.append(
            {
                **item,
                "repo_root": str(args.repo_root),
                "bb_work_dir": str(per_bb_work_dir / item["uid"]),
                "result_json": str(res_p),
                "batch_size": int(args.batch_size),
                "num_batches": int(args.num_batches),
                "max_cands_per_bb": int(args.max_cands_per_bb),
                "max_per_bb": max_per_bb,
            }
        )

    _log(f"SUBMITTING {len(to_submit)} backbones ({resumed_bbs} resumed) across {args.workers} CPU workers")
    _write_status(len(to_submit), "running")

    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        pending_futs = {ex.submit(_run_one_backbone_e2e, payload): payload["uid"] for payload in to_submit}
        last_retry_ts = time.monotonic()
        while pending_futs:
            if _STOP_REQUESTED:
                _log("STOP requested — cancelling unstarted futures and exiting loop cleanly")
                for f in list(pending_futs):
                    f.cancel()
                break
            done_set, _not_done = wait(
                set(pending_futs.keys()),
                timeout=max(1.0, float(args.poll_sec)),
                return_when=FIRST_COMPLETED,
            )
            for fut in done_set:
                uid = pending_futs.pop(fut)
                try:
                    res = fut.result()
                except Exception as exc:
                    res = {
                        "uid": uid,
                        "group": "unknown",
                        "source_tag": "unknown",
                        "tier": "unknown",
                        "ss_class": "unknown",
                        "status": "error",
                        "error": f"future_exc:{exc!r}",
                        "wall_sec": 0.0,
                        "selected_entries": [],
                    }
                _ingest_bb_result(res)
                _maybe_flush(force_drain=False)

            _maybe_flush(force_drain=False)
            if (time.monotonic() - last_retry_ts) >= 60.0:
                _retry_pending_pushes()
                last_retry_ts = time.monotonic()
            _write_status(len(pending_futs), "running")

    _maybe_flush(force_drain=True)
    _retry_pending_pushes()
    final_state = "stopped" if _STOP_REQUESTED else "done"
    _write_status(0, final_state)
    _log(
        f"EXIT state={final_state} done_bbs={done_bbs}/{len(queue)} ok={ok_bbs} "
        f"zero={zero_bbs} scan_rej={scan_rej_bbs} err={err_bbs} "
        f"dedup_skipped_n={dedup_skipped_n} dedup_seq_skipped_n={dedup_seq_skipped_n} "
        f"passers_flushed={total_passers_flushed} "
        f"pushed_waves={len(state.get('pushed_waves', []))} "
        f"dry_waves={len(state.get('bundled_no_push_waves', []))} "
        f"elapsed={time.monotonic() - t_start:.1f}s"
    )
    return 0 if final_state == "done" else 130


if __name__ == "__main__":
    raise SystemExit(main())
