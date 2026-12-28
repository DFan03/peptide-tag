"""Unit tests for scripts/xval_optionA/watch_tier2_events.py (100% mocked)."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
XVAL_DIR = REPO_ROOT / "scripts" / "xval_optionA"
if str(XVAL_DIR) not in sys.path:
    sys.path.insert(0, str(XVAL_DIR))

import watch_tier2_events as wte  # noqa: E402


def _cloud_probe_base(c1_shard: str = "shard_cloud1_backfill") -> dict:
    return {
        "gpus": {"0": 60, "1": 70},
        "active_shards": [
            {"shard": "shard_cloud0", "n_tasks": 41, "tasks": []},
            {"shard": c1_shard, "n_tasks": 18, "tasks": []},
        ],
        "sentinels": [],
        "rebalance_guarded": True,
        "claim_rep3_c0": True,
        "done_runs": 84,
        "logs": {
            "cloud_gpu0": {"n_done": 37, "cur_idx": 38, "cur_total": 41, "failed": 0},
            "cloud_gpu1_backfill": {"n_done": 5, "cur_idx": 6, "cur_total": 18, "failed": 0},
        },
    }


def test_work_stage1_done_fail_error_stuck() -> None:
    # 1. WORK_STAGE1_DONE
    ev_done = wte.evaluate_work_stage1_events({
        "pid": 3783927,
        "pid_alive": False,
        "s1_done": True,
        "s2_done": True,
        "log_age_s": 5.0,
        "log_tail_lines": ["[Sprint2] complete"],
    })
    assert [k for k, _ in ev_done] == ["WORK_STAGE1_DONE"]

    # 2. WORK_STAGE1_FAIL
    ev_fail = wte.evaluate_work_stage1_events({
        "pid": 3783927,
        "pid_alive": False,
        "s1_done": True,
        "s2_done": False,
        "log_age_s": 5.0,
        "log_tail_lines": ["exited early"],
    })
    assert [k for k, _ in ev_fail] == ["WORK_STAGE1_FAIL"]

    # 3. WORK_STAGE1_ERROR (all 4 error tokens, while ignoring benign warnings)
    ev_benign = wte.evaluate_work_stage1_events({
        "pid": 3783927,
        "pid_alive": True,
        "s1_done": False,
        "s2_done": False,
        "log_age_s": 5.0,
        "log_tail_lines": [
            "UserWarning: CUDA out of memory check skipped",
            "WARNING: XlaRuntimeError fallback disabled",
        ],
    })
    assert ev_benign == []

    for tok in (
        "RuntimeError: CUDA out of memory. Tried to allocate 2.00 GiB",
        "jaxlib.xla_extension.XlaRuntimeError: RESOURCE_EXHAUSTED: Out of memory",
        "RESOURCE_EXHAUSTED: failed to allocate",
        "Traceback (most recent call last):",
    ):
        ev_err = wte.evaluate_work_stage1_events({
            "pid": 3783927,
            "pid_alive": True,
            "s1_done": False,
            "s2_done": False,
            "log_age_s": 5.0,
            "log_tail_lines": [tok],
        })
        assert [k for k, _ in ev_err] == ["WORK_STAGE1_ERROR"]

    # 4. WORK_STAGE1_STUCK (gated on gpu0_util is None or < 10)
    ev_stuck_busy = wte.evaluate_work_stage1_events(
        {
            "pid": 3783927,
            "pid_alive": True,
            "s1_done": False,
            "s2_done": False,
            "log_age_s": 1600.0,
            "log_tail_lines": ["Diffusion steps: 50%"],
        },
        stall_sec=1500,
        gpu0_util=100,
    )
    assert ev_stuck_busy == []

    ev_stuck = wte.evaluate_work_stage1_events(
        {
            "pid": 3783927,
            "pid_alive": True,
            "s1_done": False,
            "s2_done": False,
            "log_age_s": 1600.0,
            "log_tail_lines": ["Diffusion steps: 50%"],
        },
        stall_sec=1500,
        gpu0_util=0,
    )
    assert [k for k, _ in ev_stuck] == ["WORK_STAGE1_STUCK"]


def test_colab_alive_survived_and_cloud1_rebalance_dedup(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    pool_json = tmp_path / "pool_status.json"
    state_json = tmp_path / "watch_state.json"
    monkeypatch.setattr(wte, "POOL_STATUS", pool_json)
    monkeypatch.setattr(wte, "STATE_PATH", state_json)
    monkeypatch.setattr(
        wte.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(returncode=0, stdout="active\n", stderr=""),
    )

    def _fake_probe(via_cloud: bool = False, *, work_stage1_cfg=None):
        if via_cloud:
            return _cloud_probe_base(c1_shard="shard_rebalance_cloud1_apo")
        return {
            "gpus": {"0": 100},
            "work_stage1": {
                "pid": 3783927,
                "pid_alive": True,
                "s1_done": False,
                "s2_done": False,
                "log_age_s": 12.0,
                "log_tail_lines": ["[Sprint1 Chai-1 12/77]"],
                "last_progress": "[Sprint1 Chai-1 12/77]",
            },
        }

    monkeypatch.setattr(wte, "ssh_probe", _fake_probe)

    # Poll 1: running=1, uptime=30s -> COLAB_VM_ALIVE + CLOUD1_REBALANCE_HANDOFF (NOT COLAB_SURVIVED_3MIN yet)
    import datetime as _dt
    t0 = _dt.datetime(2026, 12, 16, 6, 0, 0, tzinfo=_dt.timezone.utc).timestamp()
    pool_json.write_text(json.dumps({
        "queue_counts": {"pending": 6, "running": 1, "done": 24, "failed": 0},
        "last_alloc_error": None,
        "active_slots": [{"slot_name": "pt-md-1", "created_utc": "2026-12-16T05:59:30Z"}],
    }))
    state = wte.load_state()
    reported = set(state.get("reported", []))
    ev1 = wte.collect_events(
        state, reported, t0,
        watch_colab=True, skip_work=True, watch_work_stage1=True, work_stage1_pid=3783927,
    )
    fresh1 = [k for k, _ in ev1 if k not in reported]
    assert fresh1 == ["CLOUD1_REBALANCE_HANDOFF", "COLAB_VM_ALIVE"]

    # Persist reported events in state JSON
    reported.update(fresh1)
    state["reported"] = sorted(reported)
    wte.save_state(state)

    # Poll 2: uptime=200s -> ONLY COLAB_SURVIVED_3MIN is fresh; CLOUD1_REBALANCE_HANDOFF & COLAB_VM_ALIVE are deduped
    state2 = wte.load_state()
    reported2 = set(state2.get("reported", []))
    ev2 = wte.collect_events(
        state2, reported2, t0 + 170.0,
        watch_colab=True, skip_work=True, watch_work_stage1=True, work_stage1_pid=3783927,
    )
    fresh2 = [k for k, _ in ev2 if k not in reported2]
    assert fresh2 == ["COLAB_SURVIVED_3MIN"]

    reported2.update(fresh2)
    state2["reported"] = sorted(reported2)
    wte.save_state(state2)

    # Poll 3: reload state -> 0 fresh events
    state3 = wte.load_state()
    reported3 = set(state3.get("reported", []))
    ev3 = wte.collect_events(
        state3, reported3, t0 + 250.0,
        watch_colab=True, skip_work=True, watch_work_stage1=True, work_stage1_pid=3783927,
    )
    fresh3 = [k for k, _ in ev3 if k not in reported3]
    assert fresh3 == []


def test_existing_watch_colab_and_reconcile_preserved(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    pool_json = tmp_path / "pool_status.json"
    state_json = tmp_path / "watch_state.json"
    monkeypatch.setattr(wte, "POOL_STATUS", pool_json)
    monkeypatch.setattr(wte, "STATE_PATH", state_json)
    pool_json.write_text(json.dumps({
        "queue_counts": {"pending": 0, "running": 0, "done": 31, "failed": 0},
        "last_alloc_error": None,
        "active_slots": [],
    }))
    monkeypatch.setattr(
        wte.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(returncode=0, stdout="active\n", stderr=""),
    )
    monkeypatch.setattr(wte, "ssh_probe", lambda via_cloud=False, *, work_stage1_cfg=None: _cloud_probe_base() if via_cloud else None)

    reconcile_calls: list[tuple[bool, bool]] = []
    fake_mod = SimpleNamespace(
        reconcile_tier2_colab_cloud=lambda sync_to_cloud=True, dry_run=False: reconcile_calls.append((sync_to_cloud, dry_run)) or {}
    )
    monkeypatch.setitem(sys.modules, "reconcile_tier2_colab_cloud", fake_mod)
    monkeypatch.setattr(sys, "argv", ["watch_tier2_events.py", "--watch-colab", "--skip-work", "--once"])

    rc = wte.main()
    assert rc == 0
    assert reconcile_calls == [(True, False)]
    out = json.loads(capsys.readouterr().out)
    assert out["status"] == "ALERT"
    assert [e["key"] for e in out["fresh_events"]] == ["colab_done_31"]


def test_work_stage1_fail_cleared_when_alive_and_refires_on_death(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    pool_json = tmp_path / "pool_status.json"
    state_json = tmp_path / "watch_state.json"
    monkeypatch.setattr(wte, "POOL_STATUS", pool_json)
    monkeypatch.setattr(wte, "STATE_PATH", state_json)

    ws1_state = {"pid": 3897796, "pid_alive": True, "s1_done": False, "s2_done": False, "log_age_s": 5.0, "log_tail_lines": []}
    monkeypatch.setattr(
        wte,
        "ssh_probe",
        lambda via_cloud=False, *, work_stage1_cfg=None: (
            _cloud_probe_base() if via_cloud else {"gpus": {"0": 99}, "work_stage1": dict(ws1_state)}
        ),
    )

    state = {"reported": ["WORK_STAGE1_FAIL"], "idle_since": {}}
    reported = set(state["reported"])
    ev_alive = wte.collect_events(
        state, reported, 1000.0,
        watch_colab=False, skip_work=True, watch_work_stage1=True, work_stage1_pid=3897796,
    )
    assert "WORK_STAGE1_FAIL" not in reported
    assert [k for k, _ in ev_alive if k == "WORK_STAGE1_FAIL"] == []

    # Now process dies -> WORK_STAGE1_FAIL must re-fire as fresh
    ws1_state["pid_alive"] = False
    ev_dead = wte.collect_events(
        state, reported, 1060.0,
        watch_colab=False, skip_work=True, watch_work_stage1=True, work_stage1_pid=3897796,
    )
    fresh = [k for k, _ in ev_dead if k not in reported]
    assert "WORK_STAGE1_FAIL" in fresh
