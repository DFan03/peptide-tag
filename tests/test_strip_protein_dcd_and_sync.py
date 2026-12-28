#!/usr/bin/env python3
"""Unit tests for strip_protein_dcd.py and run_cloud_colab_overflow.py protein-DCD integration."""
from __future__ import annotations

import logging
from pathlib import Path
import subprocess
import sys
from typing import Any

import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts" / "r1_final_sprints"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from run_cloud_colab_overflow import (  # noqa: E402
    CloudColabOverflowDispatcher,
    atomic_write_json,
    resolve_remote_paths,
)
from strip_protein_dcd import _match_solvated_pdb, _read_dcd_header  # noqa: E402


def _make_proc(rc: int = 0, stdout: bytes = b"", stderr: bytes = b"") -> subprocess.CompletedProcess[bytes]:
    return subprocess.CompletedProcess(args=["ssh"], returncode=rc, stdout=stdout, stderr=stderr)


def _setup_disp(tmp_path: Path, runner: Any) -> tuple[CloudColabOverflowDispatcher, Path, Path]:
    qdir = tmp_path / "queue"
    cif = tmp_path / "in.cif"
    cif.write_text("data_test\n", encoding="utf-8")
    runner_py = tmp_path / "run_colab_stage_md.py"
    runner_py.write_text("# stub\n", encoding="utf-8")
    stripper_py = tmp_path / "strip_protein_dcd.py"
    stripper_py.write_text("# stub\n", encoding="utf-8")
    disp = CloudColabOverflowDispatcher(
        queue_dir=qdir,
        ssh_host="cloud",
        gpus=[0],
        runner=runner,
        local_runner_script=runner_py,
        local_stripper_script=stripper_py,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 1700000000.0,
    )
    return disp, qdir, cif


def _enqueue(qdir: Path, cif: Path, *, jid: str, md_mode: str = "b1_holo_neut") -> dict[str, Any]:
    job = {
        "job_id": jid,
        "job_type": "stage2_3_md",
        "md_mode": md_mode,
        "claim_ssh_host": "work",
        "claim_dir": "<DATA_ROOT>/tmp/claims",
        "claim_run_tag": jid,
        "work_sync_host": "work",
        "work_sync_dir": "<DATA_ROOT>/tmp/sync",
        "input_cif": str(cif),
        "replicate": 1,
        "temp_k": 310.0,
        "max_retries": 3,
        "attempts": 0,
        "status": "pending",
    }
    atomic_write_json(qdir / "pending" / f"{jid}.json", job)
    return job


def test_sync_rsync_filter_order_includes_protein_dcd_before_excluding_dcd(tmp_path: Path) -> None:
    seen: list[str] = []

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        seen.append(cmd[-1])
        return _make_proc(0)

    disp, qdir, cif = _setup_disp(tmp_path, fake_runner)
    job = _enqueue(qdir, cif, jid="j_filter")
    assert disp._sync_cloud_to_work(job, gpu_id=0) is True
    assert len(seen) == 1
    cmd = seen[0]
    inc_pos = cmd.find("--include='*_protein.dcd'")
    exc_dcd_pos = cmd.find("--exclude='*.dcd'")
    exc_chk_pos = cmd.find("--exclude='*.chk'")
    assert inc_pos != -1 and exc_dcd_pos != -1 and exc_chk_pos != -1
    assert inc_pos < exc_dcd_pos


def test_strip_failure_does_not_flip_md_rc_or_block_sync(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    gpu_runs = 0
    strip_cmds: list[str] = []
    sync_calls = 0

    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        nonlocal gpu_runs, sync_calls
        rcmd = cmd[-1]
        if "nvidia-smi" in rcmd:
            return _make_proc(0, stdout=b"0\n---APPS---\n")
        if "run_colab_stage_md.py" in rcmd:
            gpu_runs += 1
            return _make_proc(0, stdout=b"MD_OK\n")
        if "strip_protein_dcd.py" in rcmd:
            strip_cmds.append(rcmd)
            return _make_proc(1, stderr=b"WARN [PROTEIN_DCD_STRIP_FAIL] simulated error\n")
        if "rsync -az" in rcmd:
            sync_calls += 1
            return _make_proc(0)
        return _make_proc(0)

    disp, qdir, cif = _setup_disp(tmp_path, fake_runner)
    jid = "j_strip_warn"
    _enqueue(qdir, cif, jid=jid, md_mode="b1_apo")
    with caplog.at_level(logging.WARNING, logger="cloud_colab_overflow"):
        res = disp.run_one_job(0)
    assert res == "done"
    assert gpu_runs == 1
    assert len(strip_cmds) == 1
    assert "--scan-out-dir" in strip_cmds[0]
    assert "--md-mode b1_apo" in strip_cmds[0]
    assert "/envs/openmm/bin/python" in strip_cmds[0]
    assert sync_calls >= 1
    assert any("WARN [PROTEIN_DCD_STRIP_FAIL]" in r.message for r in caplog.records)
    done = (qdir / "done" / f"{jid}.json").read_text(encoding="utf-8")
    assert '"exit_code": 0' in done


def test_strip_exception_is_logged_and_decoupled(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    def fake_runner(cmd: list[str], input_bytes: bytes | None = None, timeout_s: float = 0.0) -> subprocess.CompletedProcess[bytes]:
        if "strip_protein_dcd.py" in cmd[-1]:
            raise OSError("ssh flap")
        return _make_proc(0)

    disp, qdir, cif = _setup_disp(tmp_path, fake_runner)
    job = _enqueue(qdir, cif, jid="j_exc")
    with caplog.at_level(logging.WARNING, logger="cloud_colab_overflow"):
        assert disp._strip_cloud_protein_dcd(job, gpu_id=0) is False
    assert any("WARN [PROTEIN_DCD_STRIP_FAIL]" in r.message and "OSError" in r.message for r in caplog.records)


def test_resolve_remote_paths_rebases_strip_python_and_script() -> None:
    rp = resolve_remote_paths(remote_root="/mnt/data/", remote_python="/opt/py", remote_strip_python="/opt/strip_py")
    assert rp["cloud_strip_python"] == "/opt/strip_py"
    assert rp["cloud_stripper_script"].startswith("/mnt<DATA_ROOT>/")
    rp2 = resolve_remote_paths(remote_root="/mnt/data")
    assert rp2["cloud_strip_python"] == "/mnt/data/miniforge3/envs/openmm/bin/python"


def test_read_dcd_header_rejects_truncated_and_bad_magic(tmp_path: Path) -> None:
    tiny = tmp_path / "tiny.dcd"
    tiny.write_bytes(b"x" * 100)
    with pytest.raises(ValueError, match="truncated"):
        _read_dcd_header(tiny)

    bad = tmp_path / "bad.dcd"
    bad.write_bytes(b"\x00" * 300)
    with pytest.raises(ValueError, match="invalid header block size"):
        _read_dcd_header(bad)


def test_match_solvated_pdb_fails_closed(tmp_path: Path) -> None:
    prot = tmp_path / "foo_protein.dcd"
    prot.write_bytes(b"")
    with pytest.raises(ValueError, match="already stripped"):
        _match_solvated_pdb(prot)

    raw = tmp_path / "bar.dcd"
    raw.write_bytes(b"")
    with pytest.raises(FileNotFoundError, match="bar_solvated.pdb"):
        _match_solvated_pdb(raw)
