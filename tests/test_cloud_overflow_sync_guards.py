#!/usr/bin/env python3
"""Unit tests for run_cloud_colab_overflow.py sync/summary decoupling and fail-closed finish guards."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
from typing import Any

import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts" / "r1_final_sprints"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from run_cloud_colab_overflow import CloudColabOverflowDispatcher, atomic_write_json


def _make_proc(rc: int = 0, stdout: bytes = b"", stderr: bytes = b"") -> subprocess.CompletedProcess[bytes]:
    return subprocess.CompletedProcess(args=["ssh"], returncode=rc, stdout=stdout, stderr=stderr)


def _setup_drain(tmp_path: Path, runner: Any) -> tuple[CloudColabOverflowDispatcher, Path, Path]:
    qdir = tmp_path / "queue"
    cif = tmp_path / "in.cif"
    cif.write_text("data_test\n", encoding="utf-8")
    runner_py = tmp_path / "run_colab_stage_md.py"
    runner_py.write_text("# stub\n", encoding="utf-8")
    drain = CloudColabOverflowDispatcher(
        queue_dir=qdir,
        ssh_host="cloud",
        gpus=[0],
        runner=runner,
        local_runner_script=runner_py,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 1700000000.0,
    )
    return drain, qdir, cif


def _enqueue_job(qdir: Path, cif: Path, *, jid: str, rtag: str, rep: int = 1, work_sync_dir: str = "<DATA_ROOT>/tmp/sync") -> dict[str, Any]:
    job = {
        "job_id": jid,
        "job_type": "stage2_3_md",
        "claim_ssh_host": "work",
        "claim_dir": "<DATA_ROOT>/tmp/claims",
        "claim_run_tag": rtag,
        "work_sync_host": "work",
        "work_sync_dir": work_sync_dir,
        "input_cif": str(cif),
        "replicate": rep,
        "temp_k": 310.0,
        "max_retries": 3,
        "attempts": 0,
        "status": "pending",
    }
    atomic_write_json(qdir / "pending" / f"{jid}.json", job)
    return job


@pytest.mark.parametrize(
    "rtag,rep,expected_rel",
    [
        (
            "colab_s2_Y66F_tox5_cN13Q_w11av2_31__ti_2ns_rep2_s101",
            2,
            "Y66F_tox5_cN13Q_w11av2_31__ti_2ns_rep2/Y66F_tox5_cN13Q_w11av2_31__ti_2ns_rep2_summary.json",
        ),
        (
            "colab_s3_Y66F_cN13Q_tS9A__b1_holo_neut_10ns",
            1,
            "Y66F_cN13Q_tS9A__b1_holo_neut_10ns_rep1/Y66F_cN13Q_tS9A__b1_holo_neut_10ns_rep1_summary.json",
        ),
    ],
)
def test_sync_summary_resolution_for_historical_tags(
    tmp_path: Path, rtag: str, rep: int, expected_rel: str
) -> None:
    seen_cmds: list[str] = []

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        seen_cmds.append(cmd[-1])
        return _make_proc(0)

    drain, qdir, cif = _setup_drain(tmp_path, fake_runner)
    work_dir = "<DATA_ROOT>/peptide_tag/runs/wave11a_v2_stage2_md_2026-12-20"
    job = _enqueue_job(qdir, cif, jid=rtag, rtag=rtag, rep=rep, work_sync_dir=work_dir)
    assert drain._sync_cloud_to_work(job, gpu_id=0) is True
    assert len(seen_cmds) == 1
    assert f"{work_dir}/{expected_rel}" in seen_cmds[0]
    assert "synced_to_work" not in seen_cmds[0]


def test_transient_sync_failure_retries_sync_only_runs_gpu_once(tmp_path: Path) -> None:
    gpu_runs = 0
    sync_calls = 0
    finish_cmds: list[str] = []

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        nonlocal gpu_runs, sync_calls
        rcmd = cmd[-1]
        if "nvidia-smi" in rcmd:
            return _make_proc(0, stdout=b"0\n---APPS---\n")
        if "run_colab_stage_md.py" in rcmd:
            gpu_runs += 1
            return _make_proc(0, stdout=b"MD_OK\n")
        if "rsync -az" in rcmd:
            sync_calls += 1
            return _make_proc(1 if sync_calls == 1 else 0)
        if ".done_" in rcmd and "mkdir -p" in rcmd and "touch " in rcmd:
            finish_cmds.append(rcmd)
            return _make_proc(0)
        return _make_proc(0)

    drain, qdir, cif = _setup_drain(tmp_path, fake_runner)
    jid = "colab_s2_Y66F_tox5_cN13Q_w11av2_31__ti_2ns_rep2_s101"
    _enqueue_job(qdir, cif, jid=jid, rtag=jid, rep=2)
    res = drain.run_one_job(0)
    assert res == "done"
    assert gpu_runs == 1
    assert sync_calls == 2
    assert (qdir / "done" / f"{jid}.json").exists()
    assert not (qdir / "pending" / f"{jid}.json").exists()
    assert len(finish_cmds) == 1
    assert "synced_to_work" not in finish_cmds[0]


def test_persistent_sync_failure_quarantines_without_gpu_rerun(tmp_path: Path) -> None:
    gpu_runs = 0
    sync_calls = 0

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        nonlocal gpu_runs, sync_calls
        rcmd = cmd[-1]
        if "nvidia-smi" in rcmd:
            return _make_proc(0, stdout=b"0\n---APPS---\n")
        if "run_colab_stage_md.py" in rcmd:
            gpu_runs += 1
            return _make_proc(0, stdout=b"MD_OK\n")
        if "rsync -az" in rcmd:
            sync_calls += 1
            return _make_proc(1)
        return _make_proc(0)

    drain, qdir, cif = _setup_drain(tmp_path, fake_runner)
    jid = "colab_s3_Y66F_cN13Q_tS9A__b1_holo_neut_10ns"
    _enqueue_job(qdir, cif, jid=jid, rtag=jid, rep=1)
    res = drain.run_one_job(0)
    assert res == "failed"
    assert gpu_runs == 1
    assert sync_calls == 3
    assert not (qdir / "pending" / f"{jid}.json").exists()
    failed_p = qdir / "failed" / f"{jid}.json"
    assert failed_p.exists()
    rec = json.loads(failed_p.read_text(encoding="utf-8"))
    assert rec["sync_verify_failed"] is True
    assert rec["exit_code"] == 0
    assert rec["status"] == "failed"


def test_claim_remote_finish_never_synthesizes_synced_to_work(tmp_path: Path) -> None:
    seen_cmds: list[str] = []

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        seen_cmds.append(cmd[-1])
        return _make_proc(0)

    drain, qdir, cif = _setup_drain(tmp_path, fake_runner)
    job = _enqueue_job(qdir, cif, jid="j1", rtag="j1", rep=1)
    job["claim_ssh_host"] = "cloud"
    job["work_sync_host"] = "work"
    assert drain._claim_remote(job, "finish") == "finished"
    assert len(seen_cmds) == 1
    assert "synced_to_work" not in seen_cmds[0]


@pytest.mark.parametrize(
    "probe_stdout,expected_idle",
    [
        (b"AF3_ACTIVE\n", False),
        (b"24000\n---APPS---\n12345:root|/data/miniforge3/envs/af3/bin/python /data/tools/alphafold3/run_alphafold.py --gpu=0\n", False),
        (b"7999\n---APPS---\n", False),
        (b"8000\n---APPS---\n", True),
        (b"16000\n---APPS---\n22222:root|/data/miniforge3/envs/mtgase_md/bin/python run_colab_stage_md.py --job-json j1\n", True),
        (
            b"16000\n---APPS---\n"
            b"22222:root|/data/miniforge3/envs/mtgase_md/bin/python run_colab_stage_md.py --job-json j1\n"
            b"33333:root|/data/miniforge3/envs/mtgase_md/bin/python run_colab_stage_md.py --job-json j2\n",
            False,
        ),
    ],
)
def test_cloud2_greedy_af3_yield_and_root_slot_guards(
    tmp_path: Path, probe_stdout: bytes, expected_idle: bool
) -> None:
    seen_cmds: list[str] = []

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        seen_cmds.append(cmd[-1])
        return _make_proc(0, stdout=probe_stdout)

    qdir = tmp_path / "queue"
    runner_py = tmp_path / "run_colab_stage_md.py"
    runner_py.write_text("# stub\n", encoding="utf-8")
    drain = CloudColabOverflowDispatcher(
        queue_dir=qdir,
        ssh_host="cloud2",
        gpus=[0, 1, 2, 3, 4],
        greedy=True,
        slots_per_gpu=2,
        min_free_mem_mib=8000,
        runner=fake_runner,
        local_runner_script=runner_py,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 1700000000.0,
    )
    assert drain._is_cloud_gpu_idle(2) is expected_idle
    assert len(seen_cmds) == 1
    assert "<DATA_ROOT>/peptide_tag/runs/.af3_active_all" not in seen_cmds[0]
    assert "<DATA_ROOT>/peptide_tag/runs/.af3_active_gpu2" in seen_cmds[0]


def test_non_greedy_yields_on_af3_marker(tmp_path: Path) -> None:
    seen_cmds: list[str] = []

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        seen_cmds.append(cmd[-1])
        return _make_proc(0, stdout=b"AF3_ACTIVE\n")

    drain, _qdir, _cif = _setup_drain(tmp_path, fake_runner)
    assert drain._is_cloud_gpu_idle(0) is False
    assert ".af3_active_all" not in seen_cmds[0]
    assert ".af3_active_gpu0" in seen_cmds[0]


def test_cloud2_yield_returns_busy_without_claiming_or_requeue(tmp_path: Path) -> None:
    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        return _make_proc(0, stdout=b"AF3_ACTIVE\n")

    qdir = tmp_path / "queue"
    cif = tmp_path / "in.cif"
    cif.write_text("data_test\n", encoding="utf-8")
    runner_py = tmp_path / "run_colab_stage_md.py"
    runner_py.write_text("# stub\n", encoding="utf-8")
    drain = CloudColabOverflowDispatcher(
        queue_dir=qdir,
        ssh_host="cloud2",
        gpus=[0],
        greedy=True,
        slots_per_gpu=2,
        min_free_mem_mib=8000,
        runner=fake_runner,
        local_runner_script=runner_py,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 1700000000.0,
    )
    job = _enqueue_job(qdir, cif, jid="j_af3_yield", rtag="j_af3_yield", rep=1)
    assert drain.run_one_job(0, slot_idx=0) == "busy"
    pend_rec = json.loads((qdir / "pending" / "j_af3_yield.json").read_text(encoding="utf-8"))
    assert pend_rec["attempts"] == 0
    assert pend_rec["status"] == "pending"
    assert not (qdir / "running" / "j_af3_yield.json").exists()
    assert not (qdir / "failed" / "j_af3_yield.json").exists()
