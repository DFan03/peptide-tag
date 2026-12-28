#!/usr/bin/env python3
"""<CONTROL_HOST> lightweight SSH/rsync relay for cloud2 Stage-1A passers -> work + colab_md_queue.

Zero compute runs on <CONTROL_HOST>:
  1. Polls `cloud2:<DATA_ROOT>/peptide_tag/runs/cloud2_batch*/` every --poll-sec (60 s).
  2. For any completed batch not yet in `runs/cloud2_handoffs/enqueued_batches.json`:
     - Batch is considered complete when `handoff/s1a_passers.json` exists AND
       (`.done_handoff` exists OR `launcher.pid` is no longer running and
        `stage1a/cloud2_stage1a.json` exists).
  3. Pulls compact `<batch>/handoff/` (<2 MB/passer) + optional `af3_merged/s2_survivors.json`
     directly from `cloud2` to `work:<DATA_ROOT>/peptide_tag/runs/cloud2_handoffs/<batch>/`.
  4. Atomically upserts each passer (with `fcntl.flock`) into
     `work:<DATA_ROOT>/peptide_tag/runs/finalists_v311/stage2_orchestrator_manifest.json`
     so the live `stage2_orchestrator_relay.py` AUTOMATICALLY chains:
       `b1_rep1 -> 3x ti + 2x apo -> FreeSASA -> score_stage2 -> order_ready_candidates_v311.json`.
  5. Copies `<cid>__s1_holo_top1.cif` to `<CONTROL_HOST>:runs/colab_md_queue/inputs/<cid>/` and
     atomically writes `b1_holo_neut_10ns_rep1` (`priority_score=915`) to
     `<CONTROL_HOST>:runs/colab_md_queue/pending/` (idempotent against pending/running/done).
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import time
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
for _p in (str(REPO_ROOT / "scripts"), str(REPO_ROOT / "scripts" / "r2_calibration")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from run_depth_first_stage2_orchestrator import normalize_s1a_metrics  # noqa: E402
from v3_gates import chem_key, get_gates_metadata  # noqa: E402

DEFAULT_PRD_QUEUE = REPO_ROOT / "runs" / "colab_md_queue"
DEFAULT_STATE_FILE = REPO_ROOT / "runs" / "cloud2_handoffs" / "enqueued_batches.json"
DEFAULT_CLOUD2_RUNS_ROOT = "<DATA_ROOT>/peptide_tag/runs"
DEFAULT_WORK_HANDOFF_ROOT = "<DATA_ROOT>/peptide_tag/runs/cloud2_handoffs"
DEFAULT_WORK_STAGE2_MD_DIR = "<DATA_ROOT>/peptide_tag/runs/cloud2_stage2_md"
DEFAULT_WORK_ORCH_MANIFEST = "<DATA_ROOT>/peptide_tag/runs/finalists_v311/stage2_orchestrator_manifest.json"
DEFAULT_B1_PRIORITY = 915
DEFAULT_FIN_PRIORITY = 910


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(msg: str) -> None:
    print(f"[{_utc_now()}] [c2-relay] {msg}", flush=True)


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


def short_batch_prefix(batch_name: str) -> str:
    """Create a deterministic compact job_id prefix for a cloud2 batch."""
    slug = re.sub(r"^cloud2_batch_?", "", batch_name)
    slug = re.sub(r"[^A-Za-z0-9]+", "", slug).lower()[:10] or "b"
    return f"03_c2_{slug}_"


def existing_queue_job_ids(queue_root: Path) -> set[str]:
    seen: set[str] = set()
    for sub in ("pending", "running", "done"):
        d = queue_root / sub
        if not d.is_dir():
            continue
        for jp in d.glob("*.json"):
            seen.add(jp.stem)
            try:
                rec = json.loads(jp.read_text(encoding="utf-8"))
                if rec.get("job_id"):
                    seen.add(str(rec["job_id"]))
            except Exception:
                pass
    return seen


def build_canonical_s1a_export(
    s1a_r: dict[str, Any],
    passer: dict[str, Any],
    s2_r: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Merge Stage-1A + optional s2_survivors metrics and normalize canonical v3.1.1 keys."""
    ck = chem_key(str(passer.get("chemistry") or s1a_r.get("chem") or "Lys-Asp"))
    merged = dict(s1a_r)
    sources = [s1a_r, passer]
    if s2_r:
        sources.append(s2_r)
    canon_map: dict[str, tuple[str, ...]] = {
        "pI": ("pI", "pI_C", "pi"),
        "CamSol_min7": ("CamSol_min7", "camsol_min7"),
        "apo1x_ptm_mean": ("apo1x_ptm_mean", "apo1x_ptm_med", "s2_p0b_ptm_med", "p0b_ptm_med"),
        "holo_ipsae_mean": ("holo_ipsae_mean", "holo_ipsae"),
        "frac_cat_comp_15": ("frac_cat_comp_15",),
        "apo2x_ipsae_1s": ("apo2x_ipsae_1s", "apo2x_ipsae_best"),
        "ros_dG": ("ros_dG",),
        "ros_sc": ("ros_sc",),
        "pka_acid": ("pka_acid", "pk_acid", "pKa_dyad_high_med", "pKa_dyad_high"),
        "dpka": ("dpka", "dpka_deghost", "protoA_dpka_deghost", "dpka_deghost_med"),
        "protoA_dpka_deghost": ("protoA_dpka_deghost", "dpka_deghost", "dpka", "dpka_deghost_med"),
        "n_charged4_af3": ("n_charged4_af3",),
        "scr_ipsae_mean": ("scr_ipsae_mean", "scr_mean"),
        "max_shell1_farep": ("max_shell1_farep", "max_shell1_farep_mean", "max_shell1_farep_med"),
        "d_E_D_postrelax": ("d_E_D_postrelax", "d_E_D_postrelax_mean"),
        "p0b_pass_frac_v31": ("p0b_pass_frac_v31", "p0b_v31_frac", "p0b_pass_frac"),
        "exit_cone_deg": ("exit_cone_deg",),
        "fto_ok": ("fto_ok",),
    }
    for k, aliases in canon_map.items():
        if merged.get(k) is None:
            for src in sources:
                for ak in aliases:
                    if src.get(ak) is not None:
                        merged[k] = src[ak]
                        break
                if merged.get(k) is not None:
                    break
    return normalize_s1a_metrics({"stage1a_metrics": merged}, chemistry=ck)


def make_b1_rep1_job_spec(
    *,
    batch_name: str,
    passer: dict[str, Any],
    work_cif: str,
    queue_input_cif: str,
    work_sync_dir: str,
    job_prefix: str,
    b1_priority: int,
    queue_root: Path,
    gates_meta: dict[str, str],
) -> dict[str, Any]:
    cid = str(passer["catcher_id"])
    chem_raw = str(passer.get("chemistry", "Lys-Asp"))
    ck = chem_key(chem_raw)
    chemistry = "Lys-Asn" if ck == "KN" else "Lys-Asp"
    variant = "HOLO_NEUT_ASN_5H" if ck == "KN" else "HOLO_NEUT_ASP_4H"
    lys = [str(passer["lys"][0]), str(passer["lys"][1])]
    glu = [str(passer["glu"][0]), str(passer["glu"][1])]
    asx = [str(passer["asx"][0]), str(passer["asx"][1])]
    jid = f"{job_prefix}{cid}__b1_holo_neut_10ns_rep1"
    return {
        "job_id": jid,
        "block": f"cloud2_{batch_name}_v311",
        "track": "cloud2_v311",
        "candidate": cid,
        "job_type": "stage2_3_md",
        "md_mode": "b1_holo_neut",
        "priority": "high",
        "priority_score": int(b1_priority),
        "sys_name": f"b1_holo_neut_{cid}",
        "work_input_cif": work_cif,
        "input_cif": queue_input_cif,
        "output_dir": str(queue_root / "stage" / f"{jid}_out"),
        "gpu_waterfall": ["G4", "A100", "L4"],
        "spec_override": {
            "mode": "b1_holo_neut",
            "chemistry": chemistry,
            "variant": variant,
            "default_ns": 10.0,
            "default_temp_K": 310.0,
            "lys": lys,
            "asx": asx,
            "glu": glu,
            "oxyanion_donor": None,
            "glu_var": "GLH",
            "max_t0_d_nz_cg_A": 4.5,
        },
        "replicate": 1,
        "temp_k": 310.0,
        "duration_ns": 10.0,
        "dt_fs": 2.0,
        "eq_dt_fs": 1.0,
        "hmr_amu": None,
        "box_shape": "dodecahedron",
        "eq_preset": "standard",
        "direct_step": True,
        "ho_sigma_nm": 0.04,
        "max_retries": 3,
        "max_infra_attempts": 10,
        "work_sync_dir": work_sync_dir,
        "work_sync_host": "work",
        "claim_ssh_host": "work",
        "claim_dir": work_sync_dir,
        "claim_run_tag": f"b1_holo_neut_{cid}_rep1",
        "attempts": 0,
        "infra_attempts": 0,
        "status": "pending",
        "created_utc": _utc_now(),
        "history": [],
        **gates_meta,
    }


def make_orchestrator_manifest_entry(
    *,
    batch_name: str,
    passer: dict[str, Any],
    s1a_export: dict[str, Any],
    work_cif: str,
    queue_input_cif: str,
    work_sync_dir: str,
    job_prefix: str,
    b1_priority: int,
    fin_priority: int,
    gates_meta: dict[str, str],
) -> dict[str, Any]:
    cid = str(passer["catcher_id"])
    ck = chem_key(str(passer.get("chemistry", "Lys-Asp")))
    chemistry = "Lys-Asn" if ck == "KN" else "Lys-Asp"
    return {
        "name": cid,
        "catcher_id": cid,
        "uid": str(passer.get("uid", "")),
        "fold_class": str(passer.get("fold_class", "unknown")),
        "chemistry": chemistry,
        "lys": [str(passer["lys"][0]), str(passer["lys"][1])],
        "asx": [str(passer["asx"][0]), str(passer["asx"][1])],
        "glu": [str(passer["glu"][0]), str(passer["glu"][1])],
        "cseq": str(passer["cseq"]),
        "tseq": str(passer["tseq"]),
        "scr_v2": passer.get("scr_v2"),
        "holo_cif_s101": work_cif,
        "work_input_cif": work_cif,
        "queue_input_cif": queue_input_cif,
        "work_sync_dir": work_sync_dir,
        "b1_priority": int(b1_priority),
        "fin_priority": int(fin_priority),
        "priority_score": int(fin_priority),
        "job_prefix": job_prefix,
        "track": "cloud2_v311",
        "batch": batch_name,
        "is_denovo": True,
        "stage1a_metrics": s1a_export,
        **gates_meta,
    }


def _ssh_run(host: str, cmd: str, *, timeout: int = 60, stdin_text: str | None = None) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", host, cmd],
        input=stdin_text,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def discover_completed_cloud2_batches(cloud2_host: str, runs_root: str) -> list[str]:
    """List completed cloud2_batch* dirs on cloud2 (supports legacy Batch A w/o .done_handoff)."""
    py_probe = f"""
import json, os
from pathlib import Path
root = Path({runs_root!r})
done = []
if root.is_dir():
    for d in sorted(root.glob("cloud2_batch*")):
        if not d.is_dir():
            continue
        p_json = d / "handoff" / "s1a_passers.json"
        if not p_json.is_file():
            continue
        if (d / ".done_handoff").is_file():
            done.append(d.name)
            continue
        if (d / "stage1a" / "cloud2_stage1a.json").is_file():
            pid_f = d / "launcher.pid"
            alive = False
            if pid_f.is_file():
                try:
                    pid = int(pid_f.read_text().strip())
                    os.kill(pid, 0)
                    alive = True
                except Exception:
                    alive = False
            if not alive:
                done.append(d.name)
print(json.dumps(done))
"""
    res = _ssh_run(cloud2_host, "python3 -", timeout=30, stdin_text=py_probe)
    if res.returncode != 0:
        raise RuntimeError(f"cloud2 discovery failed rc={res.returncode}: {res.stderr.strip()[:300]}")
    return [str(x) for x in json.loads(res.stdout or "[]")]


def _upsert_work_manifest(work_host: str, manifest_path: str, entries: list[dict[str, Any]], gates_version: str) -> list[str]:
    if not entries:
        return []
    payload = json.dumps({"manifest_path": manifest_path, "entries": entries, "gates_version": gates_version})
    remote_py = """
import fcntl, json, os, sys, tempfile
from datetime import datetime, timezone
from pathlib import Path

req = json.loads(sys.stdin.read())
mp = Path(req["manifest_path"])
mp.parent.mkdir(parents=True, exist_ok=True)
lock_p = mp.with_suffix(".lock")
with open(lock_p, "a+", encoding="utf-8") as lfh:
    fcntl.flock(lfh.fileno(), fcntl.LOCK_EX)
    if mp.is_file():
        doc = json.loads(mp.read_text(encoding="utf-8"))
    else:
        doc = {"version": req["gates_version"], "candidates": []}
    cands = doc.get("candidates", [])
    by_cid = {str(c.get("catcher_id") or c.get("name")): i for i, c in enumerate(cands)}
    upserted = []
    for e in req["entries"]:
        cid = str(e["catcher_id"])
        if cid in by_cid:
            cands[by_cid[cid]] = e
        else:
            by_cid[cid] = len(cands)
            cands.append(e)
        upserted.append(cid)
    doc["candidates"] = cands
    doc["version"] = req["gates_version"]
    doc["updated_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fd, tmp = tempfile.mkstemp(prefix=f".{mp.name}.", suffix=".tmp", dir=str(mp.parent))
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=2)
        fh.write("\\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, mp)
    print(json.dumps(upserted))
"""
    res = _ssh_run(work_host, "python3 -", timeout=60, stdin_text=remote_py.replace("sys.stdin.read()", repr(payload)))
    if res.returncode != 0:
        raise RuntimeError(f"work manifest upsert failed rc={res.returncode}: {res.stderr.strip()[:400]}")
    return [str(x) for x in json.loads(res.stdout or "[]")]


def process_batch_local_fixture(
    *,
    batch_name: str,
    handoff_dir: Path,
    s2_survivors_path: Path | None,
    queue_root: Path,
    state_file: Path,
    work_handoff_root: str = DEFAULT_WORK_HANDOFF_ROOT,
    work_stage2_md_dir: str = DEFAULT_WORK_STAGE2_MD_DIR,
    b1_priority: int = DEFAULT_B1_PRIORITY,
    fin_priority: int = DEFAULT_FIN_PRIORITY,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Local/fixture processor used by pytest and --dry-run verification."""
    state = _read_json(state_file, None) or {"batches": {}}
    if batch_name in state["batches"]:
        return {"batch": batch_name, "status": "ALREADY_ENQUEUED", "emitted_jobs": [], "manifest_entries": []}

    passers = _read_json(handoff_dir / "s1a_passers.json", [])
    metrics_by_id = _read_json(handoff_dir / "s1a_metrics.json", {})
    s2_by_id: dict[str, dict[str, Any]] = {}
    if s2_survivors_path and s2_survivors_path.is_file():
        s2_by_id = {str(r["catcher_id"]): r for r in _read_json(s2_survivors_path, [])}

    gates_meta = get_gates_metadata()
    job_prefix = short_batch_prefix(batch_name)
    seen_jids = existing_queue_job_ids(queue_root)
    emitted: list[dict[str, Any]] = []
    manifest_entries: list[dict[str, Any]] = []
    skipped: list[str] = []

    for passer in passers:
        cid = str(passer["catcher_id"])
        s1a_r = dict(metrics_by_id.get(cid) or {})
        s1a_export = build_canonical_s1a_export(s1a_r, passer, s2_by_id.get(cid))
        cif_rel = str(passer.get("s1_holo_top1_cif") or f"cifs/{cid}__s1_holo_top1.cif")
        cif_name = Path(cif_rel).name
        work_cif = f"{work_handoff_root}/{batch_name}/{cif_rel}"
        queue_input_cif = str(queue_root / "inputs" / cid / cif_name)
        m_entry = make_orchestrator_manifest_entry(
            batch_name=batch_name,
            passer=passer,
            s1a_export=s1a_export,
            work_cif=work_cif,
            queue_input_cif=queue_input_cif,
            work_sync_dir=work_stage2_md_dir,
            job_prefix=job_prefix,
            b1_priority=b1_priority,
            fin_priority=fin_priority,
            gates_meta=gates_meta,
        )
        manifest_entries.append(m_entry)
        spec = make_b1_rep1_job_spec(
            batch_name=batch_name,
            passer=passer,
            work_cif=work_cif,
            queue_input_cif=queue_input_cif,
            work_sync_dir=work_stage2_md_dir,
            job_prefix=job_prefix,
            b1_priority=b1_priority,
            queue_root=queue_root,
            gates_meta=gates_meta,
        )
        if spec["job_id"] in seen_jids:
            skipped.append(spec["job_id"])
            continue
        if not dry_run:
            src_cif = handoff_dir / cif_rel
            if src_cif.is_file():
                dst_cif = Path(queue_input_cif)
                dst_cif.parent.mkdir(parents=True, exist_ok=True)
                if not dst_cif.is_file():
                    dst_cif.write_bytes(src_cif.read_bytes())
            _atomic_write_json(queue_root / "pending" / f"{spec['job_id']}.json", spec)
            seen_jids.add(spec["job_id"])
        emitted.append(spec)

    if not dry_run:
        state["batches"][batch_name] = {
            "enqueued_utc": _utc_now(),
            "n_passers": len(passers),
            "emitted_jobs": [s["job_id"] for s in emitted],
            "skipped_jobs": skipped,
        }
        _atomic_write_json(state_file, state)

    return {
        "batch": batch_name,
        "status": "DRY_RUN_READY" if dry_run else "ENQUEUED",
        "n_passers": len(passers),
        "emitted_jobs": emitted,
        "skipped_jobs": skipped,
        "manifest_entries": manifest_entries,
    }


def relay_batch_remote(
    *,
    batch_name: str,
    cloud2_host: str,
    work_host: str,
    cloud2_runs_root: str,
    work_handoff_root: str,
    work_stage2_md_dir: str,
    work_orch_manifest: str,
    queue_root: Path,
    state_file: Path,
    b1_priority: int = DEFAULT_B1_PRIORITY,
    fin_priority: int = DEFAULT_FIN_PRIORITY,
    dry_run: bool = False,
) -> dict[str, Any]:
    state = _read_json(state_file, None) or {"batches": {}}
    if batch_name in state["batches"]:
        return {"batch": batch_name, "status": "ALREADY_ENQUEUED"}

    remote_batch = f"{cloud2_runs_root}/{batch_name}"
    work_dst = f"{work_handoff_root}/{batch_name}"
    if dry_run:
        return {"batch": batch_name, "status": "DRY_RUN_WOULD_SYNC", "remote": remote_batch, "work_dst": work_dst}

    # 1. Sync compact handoff/ (+ optional s2_survivors.json) from cloud2 -> work
    sync_cmd = (
        f"mkdir -p {shlex.quote(work_dst)} {shlex.quote(work_stage2_md_dir)} && "
        f"rsync -az {shlex.quote(cloud2_host + ':' + remote_batch + '/handoff/')} {shlex.quote(work_dst + '/')} && "
        f"(rsync -az {shlex.quote(cloud2_host + ':' + remote_batch + '/af3_merged/s2_survivors.json')} "
        f"{shlex.quote(work_dst + '/s2_survivors.json')} || true)"
    )
    res_sync = _ssh_run(work_host, sync_cmd, timeout=300)
    if res_sync.returncode != 0:
        raise RuntimeError(f"work<-cloud2 rsync failed for {batch_name}: {res_sync.stderr.strip()[:400]}")

    # 2. Read passers/metrics/s2_survivors from work
    read_py = f"""
import json
from pathlib import Path
d = Path({work_dst!r})
out = {{
    "passers": json.loads((d / "s1a_passers.json").read_text(encoding="utf-8")),
    "metrics": json.loads((d / "s1a_metrics.json").read_text(encoding="utf-8")) if (d / "s1a_metrics.json").is_file() else {{}},
    "s2": json.loads((d / "s2_survivors.json").read_text(encoding="utf-8")) if (d / "s2_survivors.json").is_file() else [],
}}
print(json.dumps(out))
"""
    res_rd = _ssh_run(work_host, "python3 -", timeout=60, stdin_text=read_py)
    if res_rd.returncode != 0:
        raise RuntimeError(f"Failed reading synced handoff on work for {batch_name}: {res_rd.stderr.strip()[:300]}")
    bundle = json.loads(res_rd.stdout)
    passers = list(bundle["passers"])
    metrics_by_id = dict(bundle["metrics"])
    s2_by_id = {str(r["catcher_id"]): r for r in bundle["s2"]}

    gates_meta = get_gates_metadata()
    job_prefix = short_batch_prefix(batch_name)
    seen_jids = existing_queue_job_ids(queue_root)
    manifest_entries: list[dict[str, Any]] = []
    emitted_jids: list[str] = []
    skipped_jids: list[str] = []

    for passer in passers:
        cid = str(passer["catcher_id"])
        s1a_export = build_canonical_s1a_export(dict(metrics_by_id.get(cid) or {}), passer, s2_by_id.get(cid))
        cif_rel = str(passer.get("s1_holo_top1_cif") or f"cifs/{cid}__s1_holo_top1.cif")
        cif_name = Path(cif_rel).name
        work_cif = f"{work_dst}/{cif_rel}"
        queue_input_cif = str(queue_root / "inputs" / cid / cif_name)

        manifest_entries.append(
            make_orchestrator_manifest_entry(
                batch_name=batch_name,
                passer=passer,
                s1a_export=s1a_export,
                work_cif=work_cif,
                queue_input_cif=queue_input_cif,
                work_sync_dir=work_stage2_md_dir,
                job_prefix=job_prefix,
                b1_priority=b1_priority,
                fin_priority=fin_priority,
                gates_meta=gates_meta,
            )
        )

        # Stage CIF on <CONTROL_HOST> for colab_md_queue
        lcif = Path(queue_input_cif)
        if not (lcif.is_file() and lcif.stat().st_size > 0):
            lcif.parent.mkdir(parents=True, exist_ok=True)
            subprocess.run(["scp", "-q", f"{work_host}:{work_cif}", str(lcif)], check=True, timeout=120)

        spec = make_b1_rep1_job_spec(
            batch_name=batch_name,
            passer=passer,
            work_cif=work_cif,
            queue_input_cif=queue_input_cif,
            work_sync_dir=work_stage2_md_dir,
            job_prefix=job_prefix,
            b1_priority=b1_priority,
            queue_root=queue_root,
            gates_meta=gates_meta,
        )
        jid = spec["job_id"]
        if jid in seen_jids:
            skipped_jids.append(jid)
        else:
            _atomic_write_json(queue_root / "pending" / f"{jid}.json", spec)
            seen_jids.add(jid)
            emitted_jids.append(jid)

    # 3. Upsert into work stage2_orchestrator_manifest.json BEFORE marking enqueued
    upserted = _upsert_work_manifest(work_host, work_orch_manifest, manifest_entries, gates_meta["gates_version"])

    state["batches"][batch_name] = {
        "enqueued_utc": _utc_now(),
        "n_passers": len(passers),
        "upserted_manifest": upserted,
        "emitted_jobs": emitted_jids,
        "skipped_jobs": skipped_jids,
    }
    _atomic_write_json(state_file, state)
    _log(f"HANDOFF RELAYED {batch_name}: passers={len(passers)} upserted={len(upserted)} emitted_b1={len(emitted_jids)} skipped={len(skipped_jids)}")
    return {
        "batch": batch_name,
        "status": "ENQUEUED",
        "n_passers": len(passers),
        "upserted_manifest": upserted,
        "emitted_jobs": emitted_jids,
        "skipped_jobs": skipped_jids,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cloud2-host", default="cloud2")
    ap.add_argument("--work-host", default="work")
    ap.add_argument("--cloud2-runs-root", default=DEFAULT_CLOUD2_RUNS_ROOT)
    ap.add_argument("--work-handoff-root", default=DEFAULT_WORK_HANDOFF_ROOT)
    ap.add_argument("--work-stage2-md-dir", default=DEFAULT_WORK_STAGE2_MD_DIR)
    ap.add_argument("--work-orch-manifest", default=DEFAULT_WORK_ORCH_MANIFEST)
    ap.add_argument("--queue-root", type=Path, default=DEFAULT_PRD_QUEUE)
    ap.add_argument("--state-file", type=Path, default=DEFAULT_STATE_FILE)
    ap.add_argument("--b1-priority", type=int, default=DEFAULT_B1_PRIORITY)
    ap.add_argument("--fin-priority", type=int, default=DEFAULT_FIN_PRIORITY)
    ap.add_argument("--poll-sec", type=float, default=60.0)
    ap.add_argument("--fixture-batch-dir", type=Path, default=None, help="Run against a local handoff fixture dir (no SSH).")
    ap.add_argument("--fixture-batch-name", type=str, default="cloud2_batch_fixture")
    ap.add_argument("--once", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    if args.fixture_batch_dir is not None:
        hdir = args.fixture_batch_dir / "handoff" if (args.fixture_batch_dir / "handoff").is_dir() else args.fixture_batch_dir
        s2_p = args.fixture_batch_dir / "af3_merged" / "s2_survivors.json"
        if not s2_p.is_file():
            s2_p = args.fixture_batch_dir / "s2_survivors.json"
        out = process_batch_local_fixture(
            batch_name=args.fixture_batch_name,
            handoff_dir=hdir,
            s2_survivors_path=(s2_p if s2_p.is_file() else None),
            queue_root=args.queue_root,
            state_file=args.state_file,
            work_handoff_root=args.work_handoff_root,
            work_stage2_md_dir=args.work_stage2_md_dir,
            b1_priority=args.b1_priority,
            fin_priority=args.fin_priority,
            dry_run=args.dry_run,
        )
        print(json.dumps(out, indent=2), flush=True)
        return 0

    def _tick() -> list[dict[str, Any]]:
        batches = discover_completed_cloud2_batches(args.cloud2_host, args.cloud2_runs_root)
        results: list[dict[str, Any]] = []
        for bname in batches:
            try:
                results.append(
                    relay_batch_remote(
                        batch_name=bname,
                        cloud2_host=args.cloud2_host,
                        work_host=args.work_host,
                        cloud2_runs_root=args.cloud2_runs_root,
                        work_handoff_root=args.work_handoff_root,
                        work_stage2_md_dir=args.work_stage2_md_dir,
                        work_orch_manifest=args.work_orch_manifest,
                        queue_root=args.queue_root,
                        state_file=args.state_file,
                        b1_priority=args.b1_priority,
                        fin_priority=args.fin_priority,
                        dry_run=args.dry_run,
                    )
                )
            except Exception as exc:
                _log(f"ERROR relaying {bname}: {type(exc).__name__}: {exc}")
                results.append({"batch": bname, "status": "ERROR", "error": f"{type(exc).__name__}: {exc}"})
        return results

    if args.once:
        print(json.dumps({"ts": _utc_now(), "results": _tick()}, indent=2), flush=True)
        return 0

    _log(f"STARTED polling {args.cloud2_host}:{args.cloud2_runs_root}/cloud2_batch* every {args.poll_sec}s")
    while True:
        try:
            res = _tick()
            active = [r for r in res if r.get("status") != "ALREADY_ENQUEUED"]
            if active:
                _log(f"TICK: {json.dumps(active)}")
        except Exception as exc:
            _log(f"TICK ERROR: {type(exc).__name__}: {exc}")
        time.sleep(max(10.0, float(args.poll_sec)))


if __name__ == "__main__":
    raise SystemExit(main())
