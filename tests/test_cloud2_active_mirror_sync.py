"""Unit tests for cloud2 active mirror sync, credit burn thresholds, and rsync filters."""
from __future__ import annotations

from datetime import datetime, timedelta, timezone
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
BURST_DIR = REPO_ROOT / "scripts" / "burst"
if str(BURST_DIR) not in sys.path:
    sys.path.insert(0, str(BURST_DIR))

import cloud2_active_mirror_sync as c2sync  # noqa: E402
import run_cloud2_continuous_queue as c2q  # noqa: E402


def _make_budget() -> dict:
    return {
        "start_utc": "2026-12-22T08:52:00Z",
        "start_credits": 117.0,
        "burn_rate_cr_per_hr": 10.0,
        "warn_credits": 15.0,
        "drain_credits": 10.0,
        "cutoff_alert_credits": 6.0,
        "sync_interval_s": 300,
        "remote_root": "<DATA_ROOT>/peptide_tag/runs/",
        "work_mirror_root": "<DATA_ROOT>/peptide_tag/runs/cloud2_live_mirror/",
    }


def _time_for_remaining(budget: dict, target_rem: float) -> datetime:
    start = c2sync._parse_utc(budget["start_utc"])
    burned = float(budget["start_credits"]) - target_rem
    return start + timedelta(hours=burned / float(budget["burn_rate_cr_per_hr"]))


def test_budget_threshold_transitions_and_eta_zero() -> None:
    budget = _make_budget()

    s_start = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 117.0))
    assert s_start["remaining_cr"] == pytest.approx(117.0, abs=1e-3)
    assert s_start["phase"] == "healthy"
    assert s_start["eta_zero_utc"] == "2026-12-22T20:34:00Z"

    s_warn = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 14.9))
    assert s_warn["remaining_cr"] == pytest.approx(14.9, abs=1e-3)
    assert s_warn["phase"] == "warn"

    s_drain = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 9.9))
    assert s_drain["remaining_cr"] == pytest.approx(9.9, abs=1e-3)
    assert s_drain["phase"] == "drain"

    s_cutoff = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 5.9))
    assert s_cutoff["remaining_cr"] == pytest.approx(5.9, abs=1e-3)
    assert s_cutoff["phase"] == "cutoff_alert"


def test_once_only_idempotent_alarms_and_final_sync_ordering() -> None:
    budget = _make_budget()
    alerts_fired: dict = {}
    events: list[str] = []

    def alarm_fn(*, title: str, body: str, loud: bool = False) -> tuple[int, str]:
        events.append(f"alarm:{'loud' if loud else 'std'}:{title}")
        return 0, ""

    def drain_fn(*, budget_status: dict) -> tuple[int, str]:
        events.append(f"drain:{budget_status['remaining_cr']}")
        return 0, ""

    def final_sync_ok() -> dict:
        events.append("final_sync")
        return {"rc": 0, "verify": {"rc": 0, "raw_dcd": 0, "total_files": 42, "total_mb": 120}}

    # Healthy (117.0 cr) -> nothing fires
    st = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 117.0))
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st, alerts_fired=alerts_fired, alarm_fn=alarm_fn, drain_fn=drain_fn, final_sync_fn=final_sync_ok
    ) == []
    assert events == []

    # 14.9 cr -> warn fires once, repeating does NOT re-fire
    st = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 14.9))
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st, alerts_fired=alerts_fired, alarm_fn=alarm_fn, drain_fn=drain_fn, final_sync_fn=final_sync_ok
    ) == ["warn_15"]
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st, alerts_fired=alerts_fired, alarm_fn=alarm_fn, drain_fn=drain_fn, final_sync_fn=final_sync_ok
    ) == []
    assert len(events) == 1

    # 9.9 cr -> drain writes .drain_mode and rings once
    st = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 9.9))
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st, alerts_fired=alerts_fired, alarm_fn=alarm_fn, drain_fn=drain_fn, final_sync_fn=final_sync_ok
    ) == ["drain_10"]
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st, alerts_fired=alerts_fired, alarm_fn=alarm_fn, drain_fn=drain_fn, final_sync_fn=final_sync_ok
    ) == []
    assert any(e.startswith("drain:") for e in events)
    assert len(events) == 3

    # 5.9 cr with failing final sync -> MUST NOT fire loud release alarm yet
    def final_sync_raw_dcd_leak() -> dict:
        events.append("final_sync_bad")
        return {"rc": 0, "verify": {"rc": 0, "raw_dcd": 2, "total_files": 42, "total_mb": 120}}

    st = c2sync.compute_budget_status(budget, _time_for_remaining(budget, 5.9))
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st,
        alerts_fired=alerts_fired,
        alarm_fn=alarm_fn,
        drain_fn=drain_fn,
        final_sync_fn=final_sync_raw_dcd_leak,
    ) == []
    assert alerts_fired["cutoff_6"]["ok"] is False

    # Retry 5.9 cr with clean final sync -> runs final_sync BEFORE loud alarm, then idempotent
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st, alerts_fired=alerts_fired, alarm_fn=alarm_fn, drain_fn=drain_fn, final_sync_fn=final_sync_ok
    ) == ["cutoff_6"]
    assert events[-2] == "final_sync"
    assert events[-1].startswith("alarm:loud:")
    assert "SAFE TO RELEASE BEFORE CUTOFF" in events[-1]
    assert c2sync.evaluate_and_trigger_alerts(
        budget_status=st, alerts_fired=alerts_fired, alarm_fn=alarm_fn, drain_fn=drain_fn, final_sync_fn=final_sync_ok
    ) == []


def test_real_rsync_filters_keep_protein_dcd_and_drop_bloat(tmp_path: Path) -> None:
    if shutil.which("rsync") is None:
        pytest.skip("rsync not installed")

    src = tmp_path / "src_runs"
    dst = tmp_path / "dst_mirror"
    keep_rel = [
        "colab_overflow/job1/out/run1_protein.dcd",
        "colab_overflow/job1/out/run1_protein.pdb",
        "batch1/af3/cand_summary_confidences.json",
        "batch1/af3/cand_confidences.json",
        "batch1/af3/ranking_scores.csv",
        "batch1/af3/cand_model.cif",
        "batch1/af3_shards/stage1/s1_survivors.json",
        "batch1/af3_shards/stage2/s2_survivors.json",
        "batch1/preaf3/selected_catchers_w12a_v3.json",
        "batch1/stage1a_v3/summary.tsv",
        "batch1/stage1a_v3/verdict.json",
        "batch1/stage1a_v3/nested/extra.json",
        "batch1/stage1a/cloud2_stage1a.json",
        "batch1/handoff/s1a_passers.json",
        "batch1/launcher.log",
        "batch1/.done_handoff",
        "batch1/batch.meta.json",
        "batch1/manifest_v311.json",
        "batch1/verdict_final.json",
        "cloud2_queue/status.json",
    ]
    drop_rel = [
        "colab_overflow/job1/out/run1.dcd",
        "colab_overflow/job1/out/run1_solvated.pdb",
        "colab_overflow/job1/out/run1_minimized.pdb",
        "colab_overflow/job1/out/system.xml",
        "colab_overflow/job1/out/checkpoint.chk",
        "batch1/af3_jax_cache_v1/jit_fn-cache",
        "batch1/af3_shards/gpu0_jax_cache/jit_apply-cache",
        "batch1/af3_shards/gpu0/jax_cache/jit_apply-cache",
        "cloud2_af3_inbox/wave1/inputs.cif",
        "batch1/msa_dir/seq.a3m",
        "batch1/seq_msa.json",
        "batch1/search.hhr",
        "batch1/archive.tar.gz",
        "batch1/features.npz",
        "batch1/state.pkl",
        "batch1/model.pt",
        "batch1/weights.ckpt",
        "batch1/preaf3/backbones/intermediate_bb.pdb",
        "batch1/stage1a_v3/should_drop.dcd",
        "batch1/stage1a_v3/should_drop.a3m",
    ]
    for rel in keep_rel + drop_rel:
        p = src / rel
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(f"payload:{rel}\n", encoding="utf-8")

    cmd = ["rsync", "-azm", *c2sync.build_rsync_filter_args(), f"{src}/", f"{dst}/"]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    assert res.returncode == 0

    mirrored = sorted(str(p.relative_to(dst)) for p in dst.rglob("*") if p.is_file())
    assert mirrored == sorted(keep_rel)
    raw_dcds = [p for p in mirrored if p.endswith(".dcd") and not p.endswith("_protein.dcd")]
    assert raw_dcds == []


def test_run_cloud2_continuous_queue_respects_drain_mode_sentinel(tmp_path: Path) -> None:
    qdir = tmp_path / "cloud2_queue"
    idir = tmp_path / "cloud2_inbox"
    rroot = tmp_path / "runs"
    qdir.mkdir(parents=True)
    idir.mkdir(parents=True)
    rroot.mkdir(parents=True)
    (qdir / ".drain_mode").write_text(json.dumps({"drain_mode": True}), encoding="utf-8")

    batch_out = rroot / "cloud2_batch_test"
    (batch_out / "preaf3").mkdir(parents=True)
    (batch_out / "preaf3" / "selected_catchers_w12a_v3.json").write_text("{}\n", encoding="utf-8")
    (qdir / "queue.json").write_text(
        json.dumps(
            {
                "batches": [
                    {
                        "batch_id": "test_drain_batch",
                        "out_root": str(batch_out),
                        "mode": "skip_step1",
                    }
                ]
            }
        ),
        encoding="utf-8",
    )

    daemon = c2q.Cloud2ContinuousQueue(
        queue_dir=qdir,
        inbox_dir=idir,
        runs_root=rroot,
        prep_py=Path("/usr/bin/python3"),
        runner_script=REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py",
        default_gpus="0,1,2,3,4",
        workers_s1a=4,
        max_coalesce_cands=0,
        af3_active_marker=tmp_path / ".af3_active",
        async_stage1a=True,
        dry_run=True,
    )
    st = daemon.step()
    assert st["active_gpu"] is None
    assert st["n_pending"] == 1
