"""Unit tests for run_cloud_colab_overflow.py (100% mocked, no SSH/GPU)."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys

import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[2] / "scripts" / "r1_final_sprints"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from run_cloud_colab_overflow import (  # noqa: E402
    CloudColabOverflowDispatcher,
    default_runner,
    remote_ssh_cmd,
    resolve_remote_paths,
    validate_cloud_gpus,
)


def _write_job(queue_dir: Path, jid: str, *, priority_score: int = 350, ho_sigma_nm: float = 0.04, attempts: int = 0) -> Path:
    cif = queue_dir / "inputs" / f"{jid}.cif"
    cif.parent.mkdir(parents=True, exist_ok=True)
    cif.write_text("data_test\n", encoding="utf-8")
    job = {
        "job_id": jid,
        "job_type": "stage2_3_md",
        "priority_score": priority_score,
        "sys_name": "c1_parity_test__ti_2ns",
        "replicate": 1,
        "duration_ns": 2.0,
        "temp_k": 300.0,
        "dt_fs": 1.0,
        "input_cif": str(cif),
        "spec_override": {"mode": "b2_ti"},
        "work_sync_dir": "<DATA_ROOT>/peptide_tag/runs/compact_parity_sprint_2026-12-17/c1_ti_md",
        "work_sync_host": "work",
        "claim_ssh_host": "work",
        "claim_dir": "<DATA_ROOT>/peptide_tag/runs/compact_parity_sprint_2026-12-17/c1_ti_md",
        "claim_run_tag": jid,
        "ho_sigma_nm": ho_sigma_nm,
        "attempts": attempts,
        "max_retries": 2,
        "created_utc": "2026-12-17T09:00:00Z",
        "status": "pending",
    }
    p = queue_dir / "pending" / f"{jid}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(job), encoding="utf-8")
    return p


def test_validate_cloud_gpus_accepts_2_and_rejects_3() -> None:
    assert validate_cloud_gpus([0, 1, 2]) == [0, 1, 2]
    assert validate_cloud_gpus([2, 2]) == [2]
    with pytest.raises(ValueError, match="strictly restricted to GPUs 0, 1, and 2"):
        validate_cloud_gpus([3])
    with pytest.raises(ValueError, match="strictly restricted to GPUs 0, 1, and 2"):
        validate_cloud_gpus([0, 3])


def test_claim_next_job_handles_cross_process_filenotfounderror(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _write_job(tmp_path, "job_raced", priority_score=400, ho_sigma_nm=0.04)
    cmds: list[str] = []

    def runner(cmd: list[str], *, timeout_s: float = 30.0) -> subprocess.CompletedProcess[str]:
        cmds.append(" ".join(cmd))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    disp = CloudColabOverflowDispatcher(queue_dir=tmp_path, runner=runner, sleep_fn=lambda _: None)

    def fake_replace(src: Path, dst: Path) -> None:
        raise FileNotFoundError(f"vanished: {src}")

    monkeypatch.setattr("run_cloud_colab_overflow.os.replace", fake_replace)
    assert disp._claim_next_job(2) is None
    assert cmds == []


def test_claim_next_job_rc11_restores_pending_without_fake_done(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_contended", priority_score=400, ho_sigma_nm=0.04)

    def runner(cmd: list[str], *, timeout_s: float = 30.0) -> subprocess.CompletedProcess[str]:
        return subprocess.CompletedProcess(cmd, 11, stdout="", stderr="")

    disp = CloudColabOverflowDispatcher(queue_dir=tmp_path, runner=runner, sleep_fn=lambda _: None)
    assert disp._claim_next_job(2) is None
    assert (tmp_path / "pending" / "job_contended.json").exists()
    assert not (tmp_path / "running" / "job_contended.json").exists()
    assert not (tmp_path / "done" / "job_contended.json").exists()


def test_skips_already_claimed_and_runs_next_by_priority(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_high_claimed", priority_score=500)
    _write_job(tmp_path, "job_next", priority_score=400, ho_sigma_nm=0.04)
    _write_job(tmp_path, "job_low", priority_score=200)

    cmds: list[list[str]] = []

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        cmds.append(list(cmd))
        joined = " ".join(cmd)
        if "nvidia-smi" in joined:
            return subprocess.CompletedProcess(cmd, 0, b"100\n---APPS---\n", b"")
        if "mkdir" in joined and "job_high_claimed" in joined:
            return subprocess.CompletedProcess(cmd, 10, b"", b"")
        return subprocess.CompletedProcess(cmd, 0, b"ok", b"")

    disp = CloudColabOverflowDispatcher(queue_dir=tmp_path, gpus=[1], runner=fake_runner)
    res = disp.run(once=True)
    assert res == {1: 1}

    assert (tmp_path / "done" / "job_high_claimed.json").exists()
    assert json.loads((tmp_path / "done" / "job_high_claimed.json").read_text())["status"] == "skipped_claimed_or_done"
    assert (tmp_path / "done" / "job_next.json").exists()
    done_next = json.loads((tmp_path / "done" / "job_next.json").read_text())
    assert done_next["status"] == "done"
    assert done_next["ho_sigma_nm"] == 0.04
    assert done_next["assigned_slot"] == "cloud_gpu1"
    assert (tmp_path / "pending" / "job_low.json").exists()
    assert any("CUDA_VISIBLE_DEVICES=1" in " ".join(c) and "--gpu-index 0" in " ".join(c) for c in cmds)


def test_requeues_and_releases_claim_on_failure(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_fail_once", attempts=0)
    cmds: list[list[str]] = []

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        cmds.append(list(cmd))
        joined = " ".join(cmd)
        if "nvidia-smi" in joined:
            return subprocess.CompletedProcess(cmd, 0, b"100\n---APPS---\n", b"")
        if "run_colab_stage_md.py" in joined:
            return subprocess.CompletedProcess(cmd, 2, b"", b"boom")
        return subprocess.CompletedProcess(cmd, 0, b"", b"")

    disp = CloudColabOverflowDispatcher(queue_dir=tmp_path, gpus=[0], runner=fake_runner)
    res = disp.run_one_job(0)
    assert res == "requeued"
    requeued = json.loads((tmp_path / "pending" / "job_fail_once.json").read_text())
    assert requeued["attempts"] == 1
    assert requeued["status"] == "pending"
    assert any("rmdir" in " ".join(c) for c in cmds)


def test_moves_to_failed_when_max_retries_exhausted(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_fail_max", attempts=1)

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        joined = " ".join(cmd)
        if "nvidia-smi" in joined:
            return subprocess.CompletedProcess(cmd, 0, b"100\n---APPS---\n", b"")
        if "run_colab_stage_md.py" in joined:
            return subprocess.CompletedProcess(cmd, 1, b"", b"err")
        return subprocess.CompletedProcess(cmd, 0, b"", b"")

    disp = CloudColabOverflowDispatcher(queue_dir=tmp_path, gpus=[1], runner=fake_runner)
    res = disp.run_one_job(1)
    assert res == "failed"
    assert (tmp_path / "failed" / "job_fail_max.json").exists()
    assert not (tmp_path / "pending" / "job_fail_max.json").exists()


def test_skips_claim_when_cloud_gpu_busy(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_wait")

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        if "nvidia-smi" in " ".join(cmd):
            return subprocess.CompletedProcess(cmd, 0, b"1500\n---APPS---\n12345\n", b"")
        raise AssertionError(f"Should not run {cmd} when GPU is busy")

    disp = CloudColabOverflowDispatcher(queue_dir=tmp_path, gpus=[1], runner=fake_runner)
    assert disp.run_one_job(1) == "busy"
    assert (tmp_path / "pending" / "job_wait.json").exists()


def test_b1_holo_neut_run_tag_matches_claim_run_tag() -> None:
    from enqueue_b1_holo_neut import build_b1_holo_neut_jobs
    jobs = build_b1_holo_neut_jobs()
    assert len(jobs) == 9
    for j in jobs:
        assert j["claim_run_tag"] == f"{j['sys_name']}_rep{j['replicate']}"
        assert j["ho_sigma_nm"] == 0.04
        assert j["hmr_amu"] is None
        assert j["dt_fs"] == 2.0


def test_exception_at_max_retries_writes_only_failed(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_exc_max", attempts=1)

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        joined = " ".join(cmd)
        if "nvidia-smi" in joined:
            return subprocess.CompletedProcess(cmd, 0, b"100\n---APPS---\n", b"")
        if "tar -xzf" in joined:
            raise RuntimeError("boom")
        return subprocess.CompletedProcess(cmd, 0, b"", b"")

    disp = CloudColabOverflowDispatcher(queue_dir=tmp_path, gpus=[1], runner=fake_runner)
    assert disp.run_one_job(1) == "failed"
    assert (tmp_path / "failed" / "job_exc_max.json").exists()
    assert not (tmp_path / "pending" / "job_exc_max.json").exists()


def test_remote_ssh_cmd_splits_connect_timeout() -> None:
    cmd = remote_ssh_cmd("work", "echo ok")
    assert cmd == ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", "work", "echo ok"]


def test_default_runner_catches_timeout_and_oserror(monkeypatch: pytest.MonkeyPatch) -> None:
    def raise_timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(cmd=args[0], timeout=5.0, output=b"out", stderr=b"err")

    monkeypatch.setattr(subprocess, "run", raise_timeout)
    cp = default_runner(["echo", "x"], timeout_s=5.0)
    assert cp.returncode == 124
    assert cp.stdout == b"out"
    assert b"TimeoutExpired" in cp.stderr

    def raise_oserror(*args, **kwargs):
        raise OSError("no such binary")

    monkeypatch.setattr(subprocess, "run", raise_oserror)
    cp2 = default_runner(["missing"], timeout_s=5.0)
    assert cp2.returncode == 124
    assert b"OSError" in cp2.stderr


def test_sync_timeout_retries_3x_with_partial_and_succeeds(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_sync_retry", attempts=0)
    sync_calls: list[tuple[list[str], float]] = []
    sleeps: list[float] = []

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        joined = " ".join(cmd)
        if "nvidia-smi" in joined:
            return subprocess.CompletedProcess(cmd, 0, b"100\n---APPS---\n", b"")
        if "rsync " in joined:
            sync_calls.append((list(cmd), timeout_s))
            if len(sync_calls) < 3:
                return subprocess.CompletedProcess(cmd, 124, b"", b"TimeoutExpired")
            return subprocess.CompletedProcess(cmd, 0, b"", b"")
        return subprocess.CompletedProcess(cmd, 0, b"", b"")

    disp = CloudColabOverflowDispatcher(
        queue_dir=tmp_path,
        gpus=[0],
        runner=fake_runner,
        sleep_fn=sleeps.append,
    )
    assert disp.run_one_job(0) == "done"
    assert len(sync_calls) == 3
    assert all(t == 3600.0 for _, t in sync_calls)
    assert all("rsync -az --partial " in " ".join(c) for c, _ in sync_calls)
    assert sleeps == [10.0, 20.0]
    assert not (tmp_path / "running" / "job_sync_retry.json").exists()
    assert (tmp_path / "done" / "job_sync_retry.json").exists()


def test_sync_timeout_exhausted_requeues_without_stranding(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_sync_fail", attempts=0)
    cmds: list[list[str]] = []
    sync_attempts = 0

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        nonlocal sync_attempts
        cmds.append(list(cmd))
        joined = " ".join(cmd)
        if "nvidia-smi" in joined:
            return subprocess.CompletedProcess(cmd, 0, b"100\n---APPS---\n", b"")
        if "rsync " in joined:
            sync_attempts += 1
            raise subprocess.TimeoutExpired(cmd=cmd, timeout=timeout_s)
        return subprocess.CompletedProcess(cmd, 0, b"", b"")

    disp = CloudColabOverflowDispatcher(
        queue_dir=tmp_path,
        gpus=[0],
        runner=fake_runner,
        sleep_fn=lambda _: None,
    )
    assert disp.run_one_job(0) == "requeued"
    assert sync_attempts == 3
    assert not (tmp_path / "running" / "job_sync_fail.json").exists()
    assert (tmp_path / "pending" / "job_sync_fail.json").exists()
    assert any("rmdir" in " ".join(c) for c in cmds)


def test_validate_cloud2_gpus_and_host_isolation() -> None:
    assert validate_cloud_gpus([0, 1, 2, 3, 4], ssh_host="cloud2") == [0, 1, 2, 3, 4]
    with pytest.raises(ValueError, match="restricted to GPUs"):
        validate_cloud_gpus([5], ssh_host="cloud2")
    with pytest.raises(ValueError, match="strictly restricted to GPUs 0, 1, and 2"):
        validate_cloud_gpus([3], ssh_host="cloud")
    with pytest.raises(ValueError, match="Unsupported ssh_host"):
        validate_cloud_gpus([0], ssh_host="cloud99")


def test_cloud2_ssh_host_routing_and_sync(tmp_path: Path) -> None:
    _write_job(tmp_path, "job_c2", attempts=0)
    cmds: list[list[str]] = []

    def fake_runner(cmd, *, input_bytes=None, timeout_s=120.0):
        cmds.append(list(cmd))
        joined = " ".join(cmd)
        if "nvidia-smi" in joined:
            return subprocess.CompletedProcess(cmd, 0, b"100\n---APPS---\n", b"")
        return subprocess.CompletedProcess(cmd, 0, b"", b"")

    disp = CloudColabOverflowDispatcher(
        queue_dir=tmp_path,
        gpus=[3, 4],
        ssh_host="cloud2",
        runner=fake_runner,
        sleep_fn=lambda _: None,
    )
    assert disp.run_one_job(3) == "done"
    assert any(c[0] == "ssh" and "cloud2" in c for c in cmds)
    assert any("rsync -az --partial cloud2:" in " ".join(c) for c in cmds)
    done_job = json.loads((tmp_path / "done" / "job_c2.json").read_text())
    assert done_job["assigned_slot"] == "cloud2_gpu3"
    assert (tmp_path / "logs" / "job_c2_cloud2_gpu3.log").exists()


def test_resolve_remote_paths_replaces_data_root_and_python() -> None:
    rp = resolve_remote_paths(remote_root="/workspace/data/", remote_python="/opt/conda/bin/python")
    assert rp["cloud_stage_root"].startswith("/workspace<DATA_ROOT>/")
    assert rp["cloud_params_dir"].startswith("/workspace<DATA_ROOT>/")
    assert rp["cloud_pdb_cache"].startswith("/workspace<DATA_ROOT>/")
    assert "/workspace<DATA_ROOT>/" in rp["cloud_pythonpath"]
    assert rp["cloud_python"] == "/opt/conda/bin/python"
