from __future__ import annotations

import sys
from pathlib import Path

import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from watch_fleet_events import dedup_events, evaluate_events, parse_watch_job


def test_parse_watch_job_with_gpu_sel() -> None:
    j = parse_watch_job("track3b:cloud@0,1:1234:/tmp/a.log:/tmp/*.cif:40")
    assert j.name == "track3b"
    assert j.host == "cloud"
    assert j.gpu_sel == "0,1"
    assert j.pid == "1234"
    assert j.target_n == 40

    j_cpu = parse_watch_job("mine:work@cpu:2557767:-:-:0")
    assert j_cpu.host == "work"
    assert j_cpu.gpu_sel == "cpu"


def test_parse_watch_job_invalid_host_or_sel() -> None:
    with pytest.raises(ValueError):
        parse_watch_job("x:mars:1:-:-:0")
    with pytest.raises(ValueError):
        parse_watch_job("x:cloud@gpu0:1:-:-:0")


def test_evaluate_events_gpu_selector_and_colab_schema() -> None:
    probes = {
        "cloud": {
            "gpus": {
                "0": {"util_pct": 0, "mem_mib": 4},
                "1": {"util_pct": 0, "mem_mib": 4},
                "2": {"util_pct": 98, "mem_mib": 1306},
                "3": {"util_pct": 97, "mem_mib": 1308},
            },
            "jobs": [
                {
                    "name": "t3b_c01",
                    "host": "cloud",
                    "gpu_sel": "0,1",
                    "pid": "999",
                    "pid_alive": True,
                    "done_n": 10,
                    "target_n": 40,
                    "log_age_s": 1200.0,
                    "matched_error": None,
                },
            ],
        },
        "work": {
            "gpus": {"0": {"util_pct": 95, "mem_mib": 10000}},
            "jobs": [
                {
                    "name": "cpu_miner",
                    "host": "work",
                    "gpu_sel": "cpu",
                    "pid": "222",
                    "pid_alive": True,
                    "done_n": None,
                    "target_n": 0,
                    "log_age_s": 1200.0,
                    "matched_error": None,
                }
            ],
        },
    }
    colab = {
        "unit": "pt-option1-colab-pool.service",
        "unit_active": False,
        "pool_status": {
            "queue_counts": {"pending": 3, "running": 0, "done": 15, "failed": 1},
            "active_slots": [],
            "last_alloc_error": "pool_shortage",
        },
    }
    ev = evaluate_events(probes, colab, stall_s=900.0)
    types = {(e["type"], e.get("job") or e.get("unit")) for e in ev}
    assert ("JOB_STUCK", "t3b_c01") in types
    assert ("JOB_STUCK", "cpu_miner") in types
    assert ("COLAB_FAILED", None) in types
    assert ("COLAB_DOWN", "pt-option1-colab-pool.service") in types


def test_benign_pool_shortage_ignored_and_dedup(tmp_path: Path) -> None:
    colab_benign = {
        "unit": "pt-option1-colab-pool.service",
        "unit_active": True,
        "pool_status": {
            "queue_counts": {"pending": 2, "running": 0, "done": 15, "failed": 0},
            "active_slots": [],
            "last_alloc_error": "pool_shortage",
        },
    }
    assert evaluate_events({}, colab_benign, stall_s=900.0) == []

    sf = tmp_path / "state.json"
    evs = [{"type": "COLAB_FAILED", "failed": 1}]
    assert len(dedup_events(evs, sf)) == 1
    assert dedup_events(evs, sf) == []
