#!/usr/bin/env python3
"""10-hour Tiered CPU-only Step-1 streamer on `work` -> `cloud2_af3_inbox`.

Executes the Carbon-High ACCEPTED priority order while keeping locked
`config/gates_v3_1_1_locked.yaml` (sha256 `183776b2fa0c`) 100% frozen:
  - Tier 1a: Instant push of any strictly unpushed v3.1.1 passers with
             `seq_pair_key not in seen` AND global `parent_count < 2`.
  - Tier 1b: Rotating-seed SolubleMPNN `w12b` (`mpnn_seed_base=22300`,
             `cid_tag="w12b"`, `max_per_bb=1`) strictly on proven `sel1`
             `ok_bbs` whose global `parent_count == 1`.
  - Tier 2a: Strictly unseen prepped Track-C PDBs from
             `wave12a_pilot48_2026-12-21/all_pass_prep_pdbs/`
             (`anchor_pass` first, then `trackc_only`).
  - Tier 2b: Strictly unseen prepped `wave9`/`wave10` Track-C PDBs
             (`anchor_pass` first, then `trackc_only`).
  - Tier 2c: Strictly unseen raw CIFs from `wave10e_backfill` +
             `wave10c_backfill` (`export_standardized_prep_pdb` -> Step-0
             Track-C classifier, `anchor_pass` first, then `trackc_only`).
  - Tier 3:  Continuous ingestion watch loop on
             `<DATA_ROOT>/peptide_tag/runs/rfd4_10h_refill/incoming_cifs/`.

Global invariants enforced fail-closed:
  - `CUDA_VISIBLE_DEVICES=""` and single-thread BLAS/OMP/MKL/OpenBLAS/Torch/OpenMM.
  - Global `seq_pair_key` dedup seeded across ALL prior waves/manifests/AF3 runs.
  - Global `parent_count <= max_seqs_per_parent_backbone (2)` keyed by BOTH
    `uid` AND `ca_coord_hash` so renamed duplicates never bypass the cap.
  - Global `ca_coord_hash` dedup seeded across ALL prior v3/v3.1.1 processed BBs.
  - Decoupled push retry queue (network glitches never re-run Step-1 compute).
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from datetime import datetime, timezone
import json
import multiprocessing as mp
import os
from pathlib import Path
import signal
import sys
import tempfile
import time
from typing import Any

# Unconditional GPU & thread safety before importing scientific stacks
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

SCRIPT_DIR = Path(__file__).resolve().parent
SCRIPTS_ROOT = SCRIPT_DIR.parent
for _p in (str(SCRIPT_DIR), str(SCRIPTS_ROOT / "r1_final_sprints"), str(SCRIPTS_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from work_per_bb_streamer_to_cloud2 import (  # noqa: E402
    DEFAULT_CLOUD2_HOST,
    DEFAULT_CLOUD2_INBOX,
    DEFAULT_REPO_ROOT,
    DEFAULT_SCHEMA_REF_JSON,
    EXPECTED_GATES_SHA256,
    EXPECTED_GATES_VERSION,
    _atomic_write_json,
    _atomic_write_text,
    _read_json,
    _run_one_backbone_e2e,
    _utc_now,
    bundle_stream_wave,
    ca_coord_hash,
    push_bundle_to_cloud2,
    seq_pair_key,
    verify_gates_on_work,
)

DEFAULT_RUNS_ROOT = Path("<DATA_ROOT>/peptide_tag/runs")
DEFAULT_OUT_ROOT = DEFAULT_RUNS_ROOT / "work_10h_streamer"
DEFAULT_INCOMING_CIFS = DEFAULT_RUNS_ROOT / "rfd4_10h_refill" / "incoming_cifs"
DEFAULT_BUDGET_JSON = DEFAULT_RUNS_ROOT / "cloud2_budget_status.json"
DEFAULT_BASE_CIF = Path("<DATA_ROOT>/tmp/w10_backfill_theozymes/spy003_triad_polyala14.cif")
DEFAULT_ARM_B_BASE_CIF = DEFAULT_RUNS_ROOT / "wave12a_rfd4_hmid_2026-12-20" / "template" / "spy003_triad_polyala14.cif"
DEFAULT_PILOT48_PREP_DIR = DEFAULT_RUNS_ROOT / "wave12a_pilot48_2026-12-21" / "all_pass_prep_pdbs"
DEFAULT_W9_PREP_DIR = DEFAULT_RUNS_ROOT / "wave9_af3_2026-12-17" / "work" / "prep_pdbs"
DEFAULT_W10_S1_PREP_DIR = DEFAULT_RUNS_ROOT / "wave10_stream1_2026-12-18" / "prep_pdbs_all"
DEFAULT_W10E_RAW_CIFS = DEFAULT_RUNS_ROOT / "wave10e_backfill_2026-12-18" / "raw_cifs"
DEFAULT_W10C_RAW_CIFS = DEFAULT_RUNS_ROOT / "wave10c_backfill_2026-12-18" / "raw_cifs"
DEFAULT_PID49301_STATUS = DEFAULT_RUNS_ROOT / "work_per_bb_stream_to_cloud2" / "stream_status.json"

W12B_SEED_BASE = 22300
TAG_LEN = 14
ASP_IDX1 = 8
MAX_PARENTS_DEFAULT = 2
DRAIN_CREDITS_STOP = 10.0

_STOP_REQUESTED = False


def _log(msg: str) -> None:
    print(f"[{_utc_now()}] [10h-stream] {msg}", flush=True)


def _handle_signal(signum: int, _frame: Any) -> None:
    global _STOP_REQUESTED
    _STOP_REQUESTED = True
    _log(f"SIGNAL {signum} received — finishing active items and exiting cleanly")


def should_stop_for_budget(
    budget_json: Path | None,
    *,
    stop_credits: float = DRAIN_CREDITS_STOP,
) -> tuple[bool, float | None]:
    """Return (should_stop, remaining_cr) from cloud2_budget_status.json."""
    if budget_json is None or not budget_json.is_file():
        return False, None
    try:
        data = _read_json(budget_json)
        rem = data.get("remaining_cr")
        if rem is None:
            return False, None
        rem_f = float(rem)
        return rem_f <= float(stop_credits), rem_f
    except Exception as exc:
        _log(f"[WARN] Could not parse budget JSON {budget_json}: {exc!r}")
        return False, None


class ParentLedger:
    """Global deduplication & per-parent-backbone cap ledger (keyed by UID and CA hash)."""

    def __init__(self, max_per_parent: int = MAX_PARENTS_DEFAULT) -> None:
        if max_per_parent <= 0:
            raise ValueError(f"max_per_parent must be > 0, got {max_per_parent}")
        self.max_per_parent = int(max_per_parent)
        self.seen_seq_keys: set[str] = set()
        self.seen_cids: set[str] = set()
        self.uid_to_seqs: dict[str, set[str]] = defaultdict(set)
        self.hash_to_seqs: dict[str, set[str]] = defaultdict(set)
        self.uid_to_hash: dict[str, str] = {}
        self.seen_ca_hashes: set[str] = set()

    def register_backbone_hash(self, uid: str, ca_hash: str) -> None:
        if uid and ca_hash:
            self.uid_to_hash[uid] = ca_hash
            self.seen_ca_hashes.add(ca_hash)

    def parent_count(self, uid: str, ca_hash: str | None = None) -> int:
        cnt_u = len(self.uid_to_seqs.get(uid, ())) if uid else 0
        h = ca_hash or self.uid_to_hash.get(uid)
        cnt_h = len(self.hash_to_seqs.get(h, ())) if h else 0
        return max(cnt_u, cnt_h)

    def record_candidate(
        self,
        *,
        uid: str,
        catcher_id: str,
        cseq: str,
        tseq: str,
        ca_hash: str | None = None,
    ) -> None:
        sk = seq_pair_key(cseq, tseq)
        self.seen_seq_keys.add(sk)
        if catcher_id:
            self.seen_cids.add(catcher_id)
        if uid:
            self.uid_to_seqs[uid].add(sk)
        h = ca_hash or self.uid_to_hash.get(uid)
        if h:
            self.uid_to_hash[uid] = h
            self.seen_ca_hashes.add(h)
            self.hash_to_seqs[h].add(sk)

    def can_accept_candidate(
        self,
        *,
        uid: str,
        cseq: str,
        tseq: str,
        ca_hash: str | None = None,
        allow_cap_check: bool = True,
    ) -> tuple[bool, str]:
        sk = seq_pair_key(cseq, tseq)
        if sk in self.seen_seq_keys:
            return False, "seq_dup"
        if allow_cap_check and self.parent_count(uid, ca_hash) >= self.max_per_parent:
            return False, "parent_cap_reached"
        return True, "ok"

    def remaining_slots(self, uid: str, ca_hash: str | None = None) -> int:
        return max(0, self.max_per_parent - self.parent_count(uid, ca_hash))


def _iter_rows_from_json(path: Path) -> list[dict[str, Any]]:
    try:
        data = _read_json(path)
    except Exception:
        return []
    if isinstance(data, list):
        return [r for r in data if isinstance(r, dict)]
    if isinstance(data, dict):
        rows = data.get("candidates") or data.get("rows") or []
        if isinstance(rows, list):
            return [r for r in rows if isinstance(r, dict)]
    return []


def _safe_ca_hash(path_str: str | None) -> str | None:
    if not path_str:
        return None
    p = Path(path_str)
    if not p.is_file():
        return None
    try:
        return ca_coord_hash(p)
    except Exception:
        return None


def _hash_one_pdb(pdb_str: str) -> tuple[str, str | None]:
    return pdb_str, _safe_ca_hash(pdb_str)


def seed_global_ledger(
    runs_root: Path,
    *,
    max_per_parent: int = MAX_PARENTS_DEFAULT,
    hash_workers: int = 16,
) -> tuple[ParentLedger, dict[str, str], dict[str, bool], dict[str, Any]]:
    """Seed global seen `ca_coord_hash`, `seq_pair_key`, and `parent_count` across ALL prior v3/v3.1.1 runs."""
    ledger = ParentLedger(max_per_parent=max_per_parent)
    uid_to_pdb: dict[str, str] = {}
    uid_to_pilot_v2: dict[str, bool] = {}

    # 1. Map known UIDs -> prep PDBs from step0 caches & prep dirs
    step0_cache_files = [
        runs_root / "work_to_cloud2_waves" / "step0_cache" / "step0_class_w10o_unused.json",
        runs_root / "work_to_cloud2_waves" / "step0_cache" / "step0_class_w10cn_extra.json",
    ]
    for cf in step0_cache_files:
        if cf.is_file():
            d = _read_json(cf)
            for grp in ("anchor", "trackc_only"):
                for r in d.get(grp, []) or []:
                    u = str(r.get("uid") or "")
                    p = str(r.get("pdb") or "")
                    if u and p and Path(p).is_file():
                        uid_to_pdb.setdefault(u, p)
                        uid_to_pilot_v2.setdefault(u, grp == "anchor")

    prep_dirs = [
        runs_root / "wave12a_pilot48_2026-12-21" / "prep_pdbs",
        runs_root / "wave12a_e2e_v311_2026-12-21" / "batch1_24_prep_pdbs",
        runs_root / "wave12a_e2e_v311_2026-12-21" / "batch2_24_prep_pdbs",
        runs_root / "wave12a_e2e_v311_2026-12-21" / "batch3" / "batch3_72_prep_pdbs",
        runs_root / "wave13_w10o_prod_2026-12-22" / "batch4_100_prep_pdbs",
        runs_root / "wave13_w10o_prod_2026-12-22" / "batch5_100_prep_pdbs",
        runs_root / "wave10o_backfill_2026-12-19" / "prep_pdbs_w10o_flapfree",
    ]
    for pd in prep_dirs:
        if pd.is_dir():
            for fp in pd.glob("*.pdb"):
                uid_to_pdb.setdefault(fp.stem, str(fp))
    for pd in sorted((runs_root / "work_to_cloud2_waves").glob("work_w10o_anchor_*/tier_prep_pdbs")):
        for fp in pd.glob("*.pdb"):
            uid_to_pdb.setdefault(fp.stem, str(fp))

    # 2. Collect all prior processed v3/v3.1.1 PDB paths (for ca_coord_hash dedup)
    processed_pdbs: list[tuple[str, str]] = []
    prior_processed_uids: set[str] = set()
    pbr_dirs = [
        runs_root / "work_per_bb_stream_to_cloud2" / "per_bb_results",
        runs_root / "work_10h_streamer" / "per_bb_results",
    ]
    for pbrd in pbr_dirs:
        if pbrd.is_dir():
            for rp in pbrd.glob("*.json"):
                try:
                    d = _read_json(rp)
                except Exception:
                    continue
                if d.get("status") in ("ok", "zero_passers", "scan_rejected"):
                    u = str(d.get("uid") or rp.stem)
                    prior_processed_uids.add(u)
                    if "pilot_v2" in d:
                        uid_to_pilot_v2[u] = bool(d["pilot_v2"])
                    if u in uid_to_pdb:
                        processed_pdbs.append((u, uid_to_pdb[u]))

    for pd in [
        runs_root / "wave12a_pilot48_2026-12-21" / "prep_pdbs",
        runs_root / "wave12a_e2e_v311_2026-12-21" / "batch1_24_prep_pdbs",
        runs_root / "wave12a_e2e_v311_2026-12-21" / "batch2_24_prep_pdbs",
        runs_root / "wave12a_e2e_v311_2026-12-21" / "batch3" / "batch3_72_prep_pdbs",
        runs_root / "wave13_w10o_prod_2026-12-22" / "batch4_100_prep_pdbs",
        runs_root / "wave13_w10o_prod_2026-12-22" / "batch5_100_prep_pdbs",
    ]:
        if pd.is_dir():
            for fp in pd.glob("*.pdb"):
                prior_processed_uids.add(fp.stem)
                processed_pdbs.append((fp.stem, str(fp)))
    for pd in sorted((runs_root / "work_to_cloud2_waves").glob("work_w10o_anchor_*/tier_prep_pdbs")):
        for fp in pd.glob("*.pdb"):
            prior_processed_uids.add(fp.stem)
            processed_pdbs.append((fp.stem, str(fp)))

    # 3. Also seed all selected/pushed/AF3'd candidates across ALL prior sources
    cand_files = [
        *sorted((runs_root / "work_per_bb_stream_to_cloud2" / "waves").glob("*/bundle/preaf3/selected_catchers_w12a_v3.json")),
        *sorted((runs_root / "work_10h_streamer" / "waves").glob("*/bundle/preaf3/selected_catchers_w12a_v3.json")),
        *sorted((runs_root / "work_to_cloud2_waves").glob("work_w10o_anchor_*/preaf3/selected_catchers_w12a_v3.json")),
        *sorted((runs_root / "work_instant_overflow_staging").rglob("selected_catchers_w12a_v3.json")),
        *sorted((runs_root / "work_a100_prod_2026-12-22").glob("wave*/candidates.json")),
        *sorted((runs_root / "wave12a_pilot48_2026-12-21" / "preaf3_v3").glob("selected*.json")),
        *sorted((runs_root / "wave12a_e2e_v311_2026-12-21").rglob("selected_catchers*.json")),
        *sorted((runs_root / "wave13_w10o_prod_2026-12-22").rglob("selected_catchers*.json")),
    ]
    cand_rows_raw: list[dict[str, Any]] = []
    for cf in cand_files:
        if any(x in cf.name for x in ("stage1a", "summary", "metrics")):
            continue
        for r in _iter_rows_from_json(cf):
            if r.get("cseq") and r.get("tseq"):
                cand_rows_raw.append(r)
                u = str(r.get("uid") or "")
                rp = str(r.get("relaxed_pdb") or "")
                if u and rp and Path(rp).is_file() and u not in uid_to_pdb:
                    # Prefer unrelaxed prep PDB if present; relaxed PDB still has valid CA hash for fallback
                    pass

    # Parallel CA-hashing for speed
    unique_pdbs = sorted({p for _, p in processed_pdbs})
    pdb_hash_map: dict[str, str] = {}
    if unique_pdbs:
        if hash_workers > 1 and len(unique_pdbs) > 32:
            with ProcessPoolExecutor(max_workers=min(hash_workers, 32)) as ex:
                for ps, hx in ex.map(_hash_one_pdb, unique_pdbs, chunksize=16):
                    if hx:
                        pdb_hash_map[ps] = hx
        else:
            for ps in unique_pdbs:
                hx = _safe_ca_hash(ps)
                if hx:
                    pdb_hash_map[ps] = hx

    for u, ps in processed_pdbs:
        hx = pdb_hash_map.get(ps)
        if hx:
            ledger.register_backbone_hash(u, hx)

    n_cand_rows = 0
    for r in cand_rows_raw:
        u = str(r.get("uid") or "")
        cid = str(r.get("catcher_id") or "")
        h = ledger.uid_to_hash.get(u)
        ledger.record_candidate(
            uid=u,
            catcher_id=cid,
            cseq=str(r["cseq"]),
            tseq=str(r["tseq"]),
            ca_hash=h,
        )
        n_cand_rows += 1

    # Seed any already-flushed sel1 candidate records from w12b checkpoints too
    stats = {
        "n_prior_processed_uids": len(prior_processed_uids),
        "n_prior_ca_hashes": len(ledger.seen_ca_hashes),
        "n_prior_seq_keys": len(ledger.seen_seq_keys),
        "n_prior_cids": len(ledger.seen_cids),
        "n_prior_unique_parents": len(set(ledger.uid_to_seqs.keys())),
        "n_cand_files_scanned": len(cand_files),
        "n_cand_rows_loaded": n_cand_rows,
        "parent_count_eq1": sum(1 for u in ledger.uid_to_seqs if ledger.parent_count(u) == 1),
        "parent_count_eq2": sum(1 for u in ledger.uid_to_seqs if ledger.parent_count(u) == 2),
        "parent_count_gt2": sum(1 for u in ledger.uid_to_seqs if ledger.parent_count(u) > 2),
    }
    return ledger, uid_to_pdb, uid_to_pilot_v2, stats


def find_tier1a_unpushed_v311(
    runs_root: Path,
    ledger: ParentLedger,
    *,
    expected_gates_version: str = EXPECTED_GATES_VERSION,
    expected_gates_sha256: str = EXPECTED_GATES_SHA256,
) -> list[dict[str, Any]]:
    """Find any strictly unpushed v3.1.1 passers with global `parent_count < max_per_parent`."""
    all_passer_files = sorted([
        *runs_root.glob("wave12a_pilot48_2026-12-21/preaf3_v3/all_passers*.json"),
        *runs_root.glob("work_to_cloud2_waves/work_w10o_anchor_*/preaf3/all_passers*.json"),
        *runs_root.glob("wave12a_e2e_v311_2026-12-21/batch*/preaf3/all_passers*.json"),
        *runs_root.glob("wave13_w10o_prod_2026-12-22/batch*/preaf3/all_passers*.json"),
    ])
    accepted: list[dict[str, Any]] = []
    seen_local_sk: set[str] = set()
    local_pc: Counter[str] = Counter()

    for fp in all_passer_files:
        for r in _iter_rows_from_json(fp):
            if not (r.get("cseq") and r.get("tseq") and r.get("uid") and r.get("catcher_id")):
                continue
            if str(r.get("gates_version") or "") != expected_gates_version:
                continue
            if str(r.get("gates_sha256") or "") != expected_gates_sha256:
                continue
            rel_pdb = Path(str(r.get("relaxed_pdb") or ""))
            if not (rel_pdb.is_file() and rel_pdb.stat().st_size > 1000):
                continue
            uid = str(r["uid"])
            sk = seq_pair_key(str(r["cseq"]), str(r["tseq"]))
            if sk in seen_local_sk or sk in ledger.seen_seq_keys:
                continue
            if ledger.parent_count(uid) + local_pc[uid] >= ledger.max_per_parent:
                continue
            seen_local_sk.add(sk)
            local_pc[uid] += 1
            accepted.append(r)
    return accepted


def find_tier1b_sel1_backbones(
    ledger: ParentLedger,
    uid_to_pdb: dict[str, str],
    uid_to_pilot_v2: dict[str, bool] | None = None,
) -> list[dict[str, Any]]:
    """Return proven `ok_bbs` whose global `parent_count == 1` (eligible for 1 `w12b` seq)."""
    p2_map = uid_to_pilot_v2 or {}
    items: list[dict[str, Any]] = []
    for uid in sorted(ledger.uid_to_seqs.keys()):
        if ledger.parent_count(uid) != 1:
            continue
        pdb_s = uid_to_pdb.get(uid)
        if not pdb_s or not Path(pdb_s).is_file():
            continue
        is_p2 = bool(p2_map.get(uid, True))
        items.append({
            "priority_idx": len(items),
            "group": "tier1b_w12b_sel1",
            "source_tag": "sel1_rotating_w12b",
            "tier": "anchor" if is_p2 else "trackc",
            "pilot_v2": is_p2,
            "uid": uid,
            "pdb": pdb_s,
            "ss_class": "unknown",
            "L_c": 0,
            "track_c_score_step0": None,
            "mpnn_seed_base": W12B_SEED_BASE,
            "cid_tag": "w12b",
            "max_per_bb": 1,
            "allow_seen_ca_hash": True,
            "ca_hash": ledger.uid_to_hash.get(uid),
        })
    return items


def _prep_and_classify_one_cif(args: tuple[str, str, int]) -> dict[str, Any]:
    """Convert one raw RFD4 CIF -> standardized prep PDB (A=Catcher, B=Tag) + Step-0 Track-C classify."""
    cif_str, out_pdb_str, tag_len = args
    cif_p = Path(cif_str)
    out_p = Path(out_pdb_str)
    try:
        from filter_wave10_buried import export_standardized_prep_pdb
        from work_step1_streamer_to_cloud2 import _classify_one_pdb

        if not out_p.is_file() or out_p.stat().st_size < 1000:
            out_p.parent.mkdir(parents=True, exist_ok=True)
            export_standardized_prep_pdb(cif_p, out_p, tag_len)

        cls = _classify_one_pdb(str(out_p))
        if not cls.get("trackc_pass"):
            return {
                "uid": out_p.stem,
                "cif": cif_str,
                "pdb": str(out_p),
                "trackc_pass": False,
                "anchor_pass": False,
                "reason": cls.get("error", "trackc_fail"),
            }
        hx = _safe_ca_hash(str(out_p))
        return {
            **cls,
            "cif": cif_str,
            "pdb": str(out_p),
            "ca_hash": hx,
        }
    except Exception as exc:
        return {
            "uid": out_p.stem,
            "cif": cif_str,
            "pdb": str(out_p),
            "trackc_pass": False,
            "anchor_pass": False,
            "error": repr(exc),
        }


def _classify_and_hash_one_pdb(pdb_str: str) -> dict[str, Any]:
    from work_step1_streamer_to_cloud2 import _classify_one_pdb

    cls = _classify_one_pdb(pdb_str)
    if cls.get("trackc_pass"):
        cls["ca_hash"] = _safe_ca_hash(pdb_str)
    return cls


def classify_and_dedup_prep_dir(
    *,
    group_prefix: str,
    source_tag: str,
    prep_dir: Path,
    seen_hashes: set[str],
    workers: int = 64,
    cache_json: Path | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Classify all PDBs in a prepped dir into anchor_pass then trackc_only, excluding seen CA hashes."""
    if not prep_dir.is_dir():
        return [], {"prep_dir": str(prep_dir), "n_total_pdbs": 0, "n_kept": 0, "missing": True}
    pdbs = sorted(str(p) for p in prep_dir.glob("*.pdb"))
    if cache_json is not None and cache_json.is_file():
        classified = _read_json(cache_json)
    else:
        with ProcessPoolExecutor(max_workers=min(workers, max(1, len(pdbs)))) as ex:
            classified = list(ex.map(_classify_and_hash_one_pdb, pdbs, chunksize=8))
        if cache_json is not None:
            _atomic_write_json(cache_json, classified)

    anchor: list[dict[str, Any]] = []
    tc_only: list[dict[str, Any]] = []
    n_dup = 0
    for r in classified:
        if not r.get("trackc_pass"):
            continue
        hx = r.get("ca_hash")
        if not hx or hx in seen_hashes:
            n_dup += 1
            continue
        seen_hashes.add(hx)
        item = {
            "group": f"{group_prefix}_{'anchor' if r.get('anchor_pass') else 'trackc'}",
            "source_tag": source_tag,
            "tier": "anchor" if r.get("anchor_pass") else "trackc",
            "pilot_v2": bool(r.get("anchor_pass")),
            "uid": str(r["uid"]),
            "pdb": str(r["pdb"]),
            "ss_class": str(r.get("ss_class") or "unknown"),
            "L_c": int(r.get("L_c") or 0),
            "track_c_score_step0": r.get("track_c_score"),
            "ca_hash": hx,
            "mpnn_seed_base": 12300,
            "cid_tag": "w12a",
        }
        if r.get("anchor_pass"):
            anchor.append(item)
        else:
            tc_only.append(item)

    anchor.sort(key=lambda x: x["uid"])
    tc_only.sort(key=lambda x: x["uid"])
    kept = anchor + tc_only
    stats = {
        "prep_dir": str(prep_dir),
        "n_total_pdbs": len(pdbs),
        "n_trackc_pass": len(anchor) + len(tc_only) + n_dup,
        "n_dup_skipped": n_dup,
        "n_anchor": len(anchor),
        "n_trackc_only": len(tc_only),
        "n_kept": len(kept),
    }
    return kept, stats


def _collect_cif_uid(cif_p: Path) -> str:
    """Stable unique stem for raw RFD4 CIFs."""
    parts = cif_p.parts
    if len(parts) >= 4 and "inference_samples" in parts:
        idx = parts.index("inference_samples")
        tag = "_".join(parts[max(0, idx - 2):idx]) + "_" + cif_p.stem
    else:
        tag = cif_p.parent.name + "_" + cif_p.stem
    return "".join(ch if (ch.isalnum() or ch in ("_", "-")) else "_" for ch in tag)


def prep_and_classify_cif_dirs(
    *,
    group_prefix: str,
    source_tag: str,
    raw_cif_dirs: list[Path],
    out_prep_dir: Path,
    seen_hashes: set[str],
    existing_prep_names: set[str] | None = None,
    workers: int = 64,
    cache_json: Path | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Prep unseen raw CIFs -> standardized PDBs -> Step-0 Track-C -> CA dedup."""
    out_prep_dir.mkdir(parents=True, exist_ok=True)
    excl = set(existing_prep_names or ())
    tasks: list[tuple[str, str, int]] = []
    n_raw_total = 0
    for rdir in raw_cif_dirs:
        if not rdir.is_dir():
            continue
        for cp in sorted(rdir.rglob("*_generated.cif")):
            n_raw_total += 1
            uid = _collect_cif_uid(cp)
            if uid in excl or f"out_{uid}" in excl or f"{uid}_prep" in excl:
                continue
            out_p = out_prep_dir / f"{uid}_prep.pdb"
            tasks.append((str(cp), str(out_p), TAG_LEN))

    if cache_json is not None and cache_json.is_file():
        classified = _read_json(cache_json)
    else:
        classified = []
        if tasks:
            with ProcessPoolExecutor(max_workers=min(workers, max(1, len(tasks)))) as ex:
                classified = list(ex.map(_prep_and_classify_one_cif, tasks, chunksize=8))
        if cache_json is not None:
            _atomic_write_json(cache_json, classified)

    anchor: list[dict[str, Any]] = []
    tc_only: list[dict[str, Any]] = []
    n_dup = 0
    n_err = 0
    for r in classified:
        if r.get("error"):
            n_err += 1
            continue
        if not r.get("trackc_pass"):
            continue
        hx = r.get("ca_hash")
        if not hx or hx in seen_hashes:
            n_dup += 1
            continue
        seen_hashes.add(hx)
        item = {
            "group": f"{group_prefix}_{'anchor' if r.get('anchor_pass') else 'trackc'}",
            "source_tag": source_tag,
            "tier": "anchor" if r.get("anchor_pass") else "trackc",
            "pilot_v2": bool(r.get("anchor_pass")),
            "uid": str(r["uid"]),
            "pdb": str(r["pdb"]),
            "ss_class": str(r.get("ss_class") or "unknown"),
            "L_c": int(r.get("L_c") or 0),
            "track_c_score_step0": r.get("track_c_score"),
            "ca_hash": hx,
            "mpnn_seed_base": 12300,
            "cid_tag": "w12a",
        }
        if r.get("anchor_pass"):
            anchor.append(item)
        else:
            tc_only.append(item)

    anchor.sort(key=lambda x: x["uid"])
    tc_only.sort(key=lambda x: x["uid"])
    kept = anchor + tc_only
    stats = {
        "raw_cif_dirs": [str(d) for d in raw_cif_dirs],
        "n_raw_total": n_raw_total,
        "n_unseen_prepped": len(tasks),
        "n_errors": n_err,
        "n_trackc_pass": len(anchor) + len(tc_only) + n_dup,
        "n_dup_skipped": n_dup,
        "n_anchor": len(anchor),
        "n_trackc_only": len(tc_only),
        "n_kept": len(kept),
    }
    return kept, stats


def wait_for_pid_exit(status_json: Path, *, poll_sec: float = 15.0, max_wait_sec: float = 1800.0) -> None:
    t0 = time.monotonic()
    while not _STOP_REQUESTED and (time.monotonic() - t0) < max_wait_sec:
        if not status_json.is_file():
            return
        try:
            st = _read_json(status_json)
        except Exception:
            time.sleep(poll_sec)
            continue
        state = str(st.get("state") or "")
        pid = int(st.get("pid") or 0)
        alive = False
        if pid > 0:
            try:
                os.kill(pid, 0)
                alive = True
            except OSError:
                alive = False
        if state in ("done", "stopped") or not alive:
            _log(f"PID {pid} finished (state={state}, done={st.get('n_done_bbs')}/{st.get('n_queued')}, flushed={st.get('n_total_passers_flushed')})")
            return
        _log(f"Waiting for PID {pid} ({st.get('n_done_bbs')}/{st.get('n_queued')} done, pending={st.get('n_pending_bbs')}, flushed={st.get('n_total_passers_flushed')})...")
        time.sleep(poll_sec)


def _build_existing_wave_names(runs_root: Path) -> set[str]:
    names: set[str] = set()
    for p in runs_root.rglob("*.pdb"):
        if "prep_pdbs" in str(p) or "all_pass_prep" in str(p):
            names.add(p.stem)
            names.add(p.stem.removeprefix("out_"))
    return names


def _build_known_w10ec_names(runs_root: Path) -> set[str]:
    names: set[str] = set()
    for d in (
        runs_root / "wave10e_backfill_2026-12-18" / "prep_pdbs_w10e_flapfree",
        runs_root / "wave10c_backfill_2026-12-18" / "prep_pdbs_flapfree",
        runs_root / "wave10c_backfill_2026-12-18" / "prep_pdbs_top128",
        runs_root / "wave10o_backfill_2026-12-19" / "prep_pdbs_w10o_flapfree",
        runs_root / "wave10_stream1_2026-12-18" / "prep_pdbs_all",
        runs_root / "wave9_af3_2026-12-17" / "work" / "prep_pdbs",
    ):
        if d.is_dir():
            for p in d.glob("*.pdb"):
                names.add(p.stem)
                names.add(p.stem.removeprefix("out_"))
    return names


def main() -> int:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo-root", type=Path, default=DEFAULT_REPO_ROOT)
    ap.add_argument("--runs-root", type=Path, default=DEFAULT_RUNS_ROOT)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--incoming-cifs", type=Path, default=DEFAULT_INCOMING_CIFS)
    ap.add_argument("--budget-json", type=Path, default=DEFAULT_BUDGET_JSON)
    ap.add_argument("--stop-credits", type=float, default=DRAIN_CREDITS_STOP)
    ap.add_argument("--schema-ref-json", type=Path, default=DEFAULT_SCHEMA_REF_JSON)
    ap.add_argument("--cloud2-host", default=DEFAULT_CLOUD2_HOST)
    ap.add_argument("--cloud2-inbox", default=DEFAULT_CLOUD2_INBOX)
    ap.add_argument("--wave-prefix", default="work_stream10h")
    ap.add_argument("--workers", type=int, default=128)
    ap.add_argument("--prep-workers", type=int, default=64)
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--num-batches", type=int, default=4)
    ap.add_argument("--max-cands-per-bb", type=int, default=16)
    ap.add_argument("--flush-min", type=int, default=10)
    ap.add_argument("--flush-timeout-sec", type=float, default=180.0)
    ap.add_argument("--flush-timeout-min", type=int, default=5)
    ap.add_argument("--poll-sec", type=float, default=15.0)
    ap.add_argument("--watch-poll-sec", type=float, default=20.0)
    ap.add_argument("--wait-pid49301", action="store_true")
    ap.add_argument("--pid49301-status", type=Path, default=DEFAULT_PID49301_STATUS)
    ap.add_argument("--no-watch", action="store_true", help="Exit once Tier 1b + 2a + 2b + 2c drain.")
    ap.add_argument("--dry-run-plan", action="store_true", help="Audit all tiers & print counts without Step-1 compute.")
    ap.add_argument("--dry-run-push", action="store_true", help="Bundle locally without rsyncing to cloud2.")
    args = ap.parse_args()

    t_start = time.monotonic()
    gates_meta, _allow_dirty = verify_gates_on_work(args.repo_root)
    max_per_bb = int(gates_meta["max_seqs_per_parent_backbone"])
    args.out_root.mkdir(parents=True, exist_ok=True)
    args.incoming_cifs.mkdir(parents=True, exist_ok=True)
    cache_dir = args.out_root / "step0_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    waves_root = args.out_root / "waves"
    per_bb_results_dir = args.out_root / "per_bb_results"
    per_bb_work_dir = args.out_root / "per_bb_work"
    tier2c_prep_dir = args.out_root / "tier2c_prep_pdbs"
    tier3_prep_dir = args.out_root / "tier3_prep_pdbs"
    for d in (waves_root, per_bb_results_dir, per_bb_work_dir, tier2c_prep_dir, tier3_prep_dir):
        d.mkdir(parents=True, exist_ok=True)

    if args.wait_pid49301 and not args.dry_run_plan:
        wait_for_pid_exit(args.pid49301_status)

    ledger, uid_to_pdb, uid_to_pilot_v2, seed_stats = seed_global_ledger(args.runs_root, max_per_parent=max_per_bb)
    _log(
        f"LEDGER OK: v{gates_meta['gates_version']} sha={gates_meta['gates_sha256'][:12]} "
        f"prior_ca_hashes={seed_stats['n_prior_ca_hashes']} "
        f"prior_seq_keys={seed_stats['n_prior_seq_keys']} "
        f"pc1={seed_stats['parent_count_eq1']} pc2={seed_stats['parent_count_eq2']} pc>2={seed_stats['parent_count_gt2']}"
    )

    # Tier 1a: Instant push of any unpushed v3.1.1 passers with parent_count < 2
    tier1a_rows = find_tier1a_unpushed_v311(args.runs_root, ledger)
    _log(f"TIER-1A: unpushed strict v3.1.1 passers with parent_count<{max_per_bb} = {len(tier1a_rows)}")

    # Tier 1b: sel1 proven ok_bbs -> rotating seed w12b (max_per_bb=1)
    tier1b_queue = find_tier1b_sel1_backbones(ledger, uid_to_pdb, uid_to_pilot_v2)
    _log(f"TIER-1B: sel1 proven ok_bbs eligible for w12b (seed={W12B_SEED_BASE}/{W12B_SEED_BASE+1}) = {len(tier1b_queue)}")

    # Track hashes across Tier 2a -> 2b -> 2c -> 3 to guarantee 0 collisions globally
    seen_hashes_global = set(ledger.seen_ca_hashes)

    # Tier 2a: wave12a_pilot48_2026-12-21/all_pass_prep_pdbs
    t2a_queue, t2a_stats = classify_and_dedup_prep_dir(
        group_prefix="tier2a_pilot48",
        source_tag="pilot48_all_pass",
        prep_dir=DEFAULT_PILOT48_PREP_DIR,
        seen_hashes=seen_hashes_global,
        workers=args.prep_workers,
        cache_json=cache_dir / "tier2a_pilot48_class.json",
    )
    _log(f"TIER-2A: {t2a_stats}")

    # Tier 2b: wave9 + wave10_stream1 prepped PDBs
    t2b_w9, t2b_w9_stats = classify_and_dedup_prep_dir(
        group_prefix="tier2b_w9",
        source_tag="wave9_prep",
        prep_dir=DEFAULT_W9_PREP_DIR,
        seen_hashes=seen_hashes_global,
        workers=args.prep_workers,
        cache_json=cache_dir / "tier2b_w9_class.json",
    )
    t2b_w10, t2b_w10_stats = classify_and_dedup_prep_dir(
        group_prefix="tier2b_w10s1",
        source_tag="wave10_s1_prep",
        prep_dir=DEFAULT_W10_S1_PREP_DIR,
        seen_hashes=seen_hashes_global,
        workers=args.prep_workers,
        cache_json=cache_dir / "tier2b_w10s1_class.json",
    )
    t2b_queue = [r for r in (t2b_w9 + t2b_w10) if r["tier"] == "anchor"] + [
        r for r in (t2b_w9 + t2b_w10) if r["tier"] != "anchor"
    ]
    _log(f"TIER-2B: w9={t2b_w9_stats} w10s1={t2b_w10_stats} total={len(t2b_queue)}")

    # Tier 2c: wave10e + wave10c unseen raw CIFs
    known_names = _build_known_w10ec_names(args.runs_root)
    t2c_queue, t2c_stats = prep_and_classify_cif_dirs(
        group_prefix="tier2c_w10ec",
        source_tag="wave10ec_raw_cifs",
        raw_cif_dirs=[DEFAULT_W10E_RAW_CIFS, DEFAULT_W10C_RAW_CIFS],
        out_prep_dir=tier2c_prep_dir,
        seen_hashes=seen_hashes_global,
        existing_prep_names=known_names,
        workers=args.prep_workers,
        cache_json=cache_dir / "tier2c_w10ec_class.json",
    )
    _log(f"TIER-2C: {t2c_stats}")

    plan_summary = {
        "generated_utc": _utc_now(),
        "gates_version": gates_meta["gates_version"],
        "gates_sha256": gates_meta["gates_sha256"],
        "seed_stats": seed_stats,
        "tier1a_unpushed_pc_lt2": len(tier1a_rows),
        "tier1b_sel1_w12b": len(tier1b_queue),
        "tier2a_pilot48": t2a_stats,
        "tier2b_w9": t2b_w9_stats,
        "tier2b_w10s1": t2b_w10_stats,
        "tier2c_w10ec": t2c_stats,
        "total_queued_bbs": len(tier1b_queue) + len(t2a_queue) + len(t2b_queue) + len(t2c_queue),
    }
    _atomic_write_json(args.out_root / "plan_summary.json", plan_summary)

    if args.dry_run_plan:
        print(json.dumps(plan_summary, indent=2), flush=True)
        return 0

    state_path = args.out_root / "streamer_state.json"
    status_path = args.out_root / "stream_status.json"
    if state_path.is_file():
        state = _read_json(state_path)
    else:
        state = {
            "created_utc": _utc_now(),
            "next_wave_seq": 1,
            "pushed_waves": [],
            "pending_push_waves": [],
            "seen_incoming_cifs": [],
        }
    seen_incoming_cifs: set[str] = set(state.get("seen_incoming_cifs", []))
    buffered: list[dict[str, Any]] = []
    buffer_first_ts: float | None = None
    total_flushed = 0
    done_bbs = 0
    ok_bbs = 0
    zero_bbs = 0
    err_bbs = 0
    scan_rej_bbs = 0

    def _save_state() -> None:
        state["updated_utc"] = _utc_now()
        state["seen_incoming_cifs"] = sorted(seen_incoming_cifs)
        _atomic_write_json(state_path, state)

    def _write_status(n_pending: int, state_label: str, rem_cr: float | None = None) -> None:
        _atomic_write_json(status_path, {
            "updated_utc": _utc_now(),
            "pid": os.getpid(),
            "state": state_label,
            "elapsed_sec": round(time.monotonic() - t_start, 2),
            "workers": args.workers,
            "gates_version": gates_meta["gates_version"],
            "gates_sha256": gates_meta["gates_sha256"],
            "done_bbs": done_bbs,
            "pending_bbs": n_pending,
            "ok_bbs": ok_bbs,
            "zero_bbs": zero_bbs,
            "scan_rej_bbs": scan_rej_bbs,
            "err_bbs": err_bbs,
            "buffered_passers": len(buffered),
            "total_flushed": total_flushed,
            "n_pushed_waves": len(state.get("pushed_waves", [])),
            "n_pending_push_waves": len(state.get("pending_push_waves", [])),
            "remaining_cr": rem_cr,
            "next_wave_seq": int(state["next_wave_seq"]),
        })

    def _flush_buffer(reason: str, wave_id_override: str | None = None) -> None:
        nonlocal buffered, buffer_first_ts, total_flushed
        if not buffered:
            return
        batch = list(buffered)
        buffered = []
        buffer_first_ts = None
        if wave_id_override:
            wave_id = wave_id_override
        else:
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
        total_flushed += int(meta["n_selected"])
        if args.dry_run_push:
            _log(f"[DRY-RUN-PUSH] {wave_id} reason={reason} n_selected={meta['n_selected']} bbs={meta['n_unique_bbs']}")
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
                "tier": meta["tier"],
            })
        except Exception as exc:
            _log(f"[WARN] push failed for {wave_id}: {exc!r} (queued for retry)")
            state["pending_push_waves"].append({
                "wave_id": wave_id,
                "bundle_dir": str(bundle_dir),
                "meta": meta,
            })
        _save_state()

    def _retry_pending_pushes() -> None:
        if args.dry_run_push or not state.get("pending_push_waves"):
            return
        keep = []
        for item in list(state["pending_push_waves"]):
            try:
                push_bundle_to_cloud2(
                    bundle_dir=Path(item["bundle_dir"]),
                    wave_id=item["wave_id"],
                    cloud2_host=args.cloud2_host,
                    cloud2_inbox=args.cloud2_inbox,
                    meta=item["meta"],
                    max_retries=2,
                )
                state["pushed_waves"].append({
                    "wave_id": item["wave_id"],
                    "reason": "retry",
                    "pushed_utc": _utc_now(),
                    "n_selected": item["meta"]["n_selected"],
                })
            except Exception as exc:
                _log(f"[WARN] retry push failed for {item['wave_id']}: {exc!r}")
                keep.append(item)
        state["pending_push_waves"] = keep
        _save_state()

    def _maybe_flush(force: bool = False) -> None:
        if not buffered:
            return
        if len(buffered) >= args.flush_min:
            _flush_buffer(f"count>={args.flush_min}")
        elif (
            len(buffered) >= args.flush_timeout_min
            and buffer_first_ts is not None
            and (time.monotonic() - buffer_first_ts) >= args.flush_timeout_sec
        ):
            _flush_buffer(f"timer>={args.flush_timeout_sec:.0f}s")
        elif force:
            _flush_buffer("drain")

    def _ingest_res(res: dict[str, Any], ca_hash: str | None) -> None:
        nonlocal done_bbs, ok_bbs, zero_bbs, scan_rej_bbs, err_bbs, buffer_first_ts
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
        added = 0
        for entry in list(res.get("selected_entries") or []):
            uid = str(entry["uid"])
            cid = str(entry["catcher_id"])
            cseq = str(entry["cseq"])
            tseq = str(entry["tseq"])
            ok, reason = ledger.can_accept_candidate(uid=uid, cseq=cseq, tseq=tseq, ca_hash=ca_hash)
            if not ok:
                _log(f"SKIP {cid} ({reason})")
                continue
            ledger.record_candidate(uid=uid, catcher_id=cid, cseq=cseq, tseq=tseq, ca_hash=ca_hash)
            buffered.append({
                "entry": entry,
                "tier": str(res["tier"]),
                "source_tag": str(res["source_tag"]),
                "ss_class": str(res.get("ss_class") or "unknown"),
            })
            added += 1
        if added > 0 and buffer_first_ts is None:
            buffer_first_ts = time.monotonic()
        _log(
            f"BB {done_bbs} uid={res['uid']} grp={res['group']} status={st} "
            f"(+{added} buf={len(buffered)} flushed={total_flushed}) wall={res.get('wall_sec', 0):.1f}s"
            + (f" err={res.get('error')}" if st == "error" else "")
        )

    # Flush Tier 1a immediately if any exist
    if tier1a_rows:
        for r in tier1a_rows:
            uid = str(r["uid"])
            cid = str(r["catcher_id"])
            ok, _ = ledger.can_accept_candidate(uid=uid, cseq=str(r["cseq"]), tseq=str(r["tseq"]))
            if ok:
                ledger.record_candidate(uid=uid, catcher_id=cid, cseq=str(r["cseq"]), tseq=str(r["tseq"]))
                buffered.append({
                    "entry": r,
                    "tier": "anchor",
                    "source_tag": "tier1a_unpushed",
                    "ss_class": str(r.get("ss_class") or "unknown"),
                })
        _flush_buffer("tier1a_instant", wave_id_override="work_tier1_unpushed_0001")

    initial_queue = tier1b_queue + t2a_queue + t2b_queue + t2c_queue
    _log(f"SUBMITTING initial_queue={len(initial_queue)} (1b={len(tier1b_queue)}, 2a={len(t2a_queue)}, 2b={len(t2b_queue)}, 2c={len(t2c_queue)}) across {args.workers} CPU workers")

    def _to_payload(item: dict[str, Any]) -> dict[str, Any]:
        cid_tag = str(item.get("cid_tag") or "w12a")
        seed_base = int(item.get("mpnn_seed_base") or 12300)
        res_name = f"{item['uid']}_{cid_tag}.json"
        item_max = int(item.get("max_per_bb") or ledger.remaining_slots(item["uid"], item.get("ca_hash")))
        item_max = max(1, min(item_max, ledger.remaining_slots(item["uid"], item.get("ca_hash")) or max_per_bb))
        return {
            **item,
            "repo_root": str(args.repo_root),
            "bb_work_dir": str(per_bb_work_dir / f"{item['uid']}_{cid_tag}"),
            "result_json": str(per_bb_results_dir / res_name),
            "batch_size": int(args.batch_size),
            "num_batches": int(args.num_batches),
            "max_cands_per_bb": int(args.max_cands_per_bb),
            "max_per_bb": item_max,
            "mpnn_seed_base": seed_base,
            "cid_tag": cid_tag,
        }

    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        pending: dict[Any, tuple[str, str | None]] = {}
        for item in initial_queue:
            cid_tag = str(item.get("cid_tag") or "w12a")
            res_p = per_bb_results_dir / f"{item['uid']}_{cid_tag}.json"
            if res_p.is_file():
                try:
                    cached = _read_json(res_p)
                    if cached.get("status") in ("ok", "zero_passers", "scan_rejected"):
                        _ingest_res(cached, item.get("ca_hash"))
                        _maybe_flush(False)
                        continue
                except Exception:
                    pass
            fut = ex.submit(_run_one_backbone_e2e, _to_payload(item))
            pending[fut] = (item["uid"], item.get("ca_hash"))

        last_retry_ts = time.monotonic()
        last_watch_ts = 0.0

        while not _STOP_REQUESTED:
            stop_budget, rem_cr = should_stop_for_budget(args.budget_json, stop_credits=args.stop_credits)
            if pending:
                done_set, _ = wait(set(pending.keys()), timeout=max(1.0, float(args.poll_sec)), return_when=FIRST_COMPLETED)
                for fut in done_set:
                    uid, hx = pending.pop(fut)
                    try:
                        res = fut.result()
                    except Exception as exc:
                        res = {
                            "uid": uid, "group": "unknown", "source_tag": "unknown",
                            "tier": "trackc", "ss_class": "unknown", "status": "error",
                            "error": repr(exc), "wall_sec": 0.0, "selected_entries": [],
                        }
                    _ingest_res(res, hx)
                    _maybe_flush(False)
                _maybe_flush(False)

            if (time.monotonic() - last_retry_ts) >= 60.0:
                _retry_pending_pushes()
                last_retry_ts = time.monotonic()

            # Tier 3: Watch incoming_cifs/ continuously
            now = time.monotonic()
            if (not args.no_watch) and (not stop_budget) and (now - last_watch_ts) >= args.watch_poll_sec:
                last_watch_ts = now
                new_cifs = [
                    cp for cp in sorted(args.incoming_cifs.glob("*.cif"))
                    if cp.name not in seen_incoming_cifs and cp.stat().st_size > 1000
                ]
                if new_cifs:
                    for cp in new_cifs:
                        seen_incoming_cifs.add(cp.name)
                    tasks = [
                        (str(cp), str(tier3_prep_dir / f"{cp.stem}_prep.pdb"), TAG_LEN)
                        for cp in new_cifs
                    ]
                    n_new_sub = 0
                    with ProcessPoolExecutor(max_workers=min(args.prep_workers, max(1, len(tasks)))) as pex:
                        cls_rows = list(pex.map(_prep_and_classify_one_cif, tasks, chunksize=4))
                    cls_rows.sort(key=lambda r: (0 if r.get("anchor_pass") else 1, str(r.get("uid"))))
                    for r in cls_rows:
                        if not r.get("trackc_pass"):
                            continue
                        hx = r.get("ca_hash")
                        if not hx or hx in seen_hashes_global:
                            continue
                        seen_hashes_global.add(hx)
                        item = {
                            "group": f"tier3_rfd4_{'anchor' if r.get('anchor_pass') else 'trackc'}",
                            "source_tag": "tier3_rfd4_incoming",
                            "tier": "anchor" if r.get("anchor_pass") else "trackc",
                            "pilot_v2": bool(r.get("anchor_pass")),
                            "uid": str(r["uid"]),
                            "pdb": str(r["pdb"]),
                            "ss_class": str(r.get("ss_class") or "unknown"),
                            "L_c": int(r.get("L_c") or 0),
                            "track_c_score_step0": r.get("track_c_score"),
                            "ca_hash": hx,
                            "mpnn_seed_base": 12300,
                            "cid_tag": "w12a",
                        }
                        fut = ex.submit(_run_one_backbone_e2e, _to_payload(item))
                        pending[fut] = (item["uid"], hx)
                        n_new_sub += 1
                    _log(f"TIER-3 INGEST: new_cifs={len(new_cifs)} submitted_trackc={n_new_sub} pending={len(pending)}")
                    _save_state()

            _write_status(len(pending), "running" if pending else "watching", rem_cr=rem_cr)

            if not pending and (args.no_watch or stop_budget):
                _log(f"EXITING loop (no_watch={args.no_watch}, stop_budget={stop_budget}, remaining_cr={rem_cr})")
                break
            if not pending:
                time.sleep(min(args.watch_poll_sec, 10.0))

    _maybe_flush(force=True)
    _retry_pending_pushes()
    final_state = "stopped" if _STOP_REQUESTED else "done"
    _write_status(0, final_state)
    _log(f"DONE state={final_state} done_bbs={done_bbs} ok={ok_bbs} flushed={total_flushed} waves={len(state.get('pushed_waves', []))}")
    return 0 if final_state == "done" else 130


if __name__ == "__main__":
    raise SystemExit(main())
