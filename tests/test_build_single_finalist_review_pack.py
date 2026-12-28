#!/usr/bin/env python3
"""Unit tests for uniform frame subsampling, trajectory_audit flagging, and remote DCD recovery."""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys

import pytest

BURST_DIR = Path(__file__).resolve().parents[1] / "scripts" / "burst"
if str(BURST_DIR) not in sys.path:
    sys.path.insert(0, str(BURST_DIR))

from build_single_finalist_review_pack import (  # noqa: E402
    STANDARD_FRAMES_BY_GROUP,
    assign_consensus_ss,
    build_trajectory_audit,
    compute_uniform_frame_indices,
    majority_vote_ss,
    recover_missing_dcd_from_hosts,
    select_consensus_ss_states,
)


def _proc(rc: int = 0, stdout: str = "", stderr: str = "") -> subprocess.CompletedProcess:
    return subprocess.CompletedProcess(args=["cmd"], returncode=rc, stdout=stdout, stderr=stderr)


@pytest.mark.parametrize(
    "raw_n,target_n",
    [
        (50, 50),
        (100, 50),
        (200, 50),
        (250, 50),
        (500, 50),
        (40, 40),
        (40, 20),
        (123, 50),
    ],
)
def test_compute_uniform_frame_indices_exact_and_endpoints(raw_n: int, target_n: int) -> None:
    idx = compute_uniform_frame_indices(raw_n, target_n)
    assert len(idx) == target_n
    assert idx == sorted(set(idx))
    assert idx[0] == 0
    assert idx[-1] == raw_n - 1


def test_compute_uniform_frame_indices_short_and_invalid() -> None:
    assert compute_uniform_frame_indices(2, 50) == [0, 1]
    assert compute_uniform_frame_indices(1, 50) == [0]
    with pytest.raises(ValueError):
        compute_uniform_frame_indices(0, 50)
    with pytest.raises(ValueError):
        compute_uniform_frame_indices(10, 0)


def test_build_trajectory_audit_pass_uniform() -> None:
    legs = [
        {"leg": "b1_rep1", "group": "b1_holo_neut", "mode": "dcd", "raw_n_frames": 200, "saved_n_frames": 50, "source_host": "cloud_recovered"},
        {"leg": "ti_rep1", "group": "ti_2ns", "mode": "dcd", "raw_n_frames": 40, "saved_n_frames": 40, "source_host": "work_or_colab_raw_dcd"},
        {"leg": "apo_310K", "group": "apo_310K", "mode": "dcd", "raw_n_frames": 100, "saved_n_frames": 50, "source_host": "cloud_recovered"},
        {"leg": "apo_350K", "group": "apo_350K", "mode": "dcd", "raw_n_frames": 100, "saved_n_frames": 50, "source_host": "cloud_recovered"},
    ]
    audit = build_trajectory_audit(legs)
    assert audit["all_full_traj"] is True
    assert audit["frame_consistency_pass"] is True
    assert audit["n_2state_legs"] == 0
    assert audit["n_inconsistent_legs"] == 0
    assert audit["standard_frames_by_group"] == STANDARD_FRAMES_BY_GROUP
    assert all(x["status"] == "OK" and x["is_full_traj"] is True for x in audit["legs"])


def test_build_trajectory_audit_flags_2state_and_mismatch() -> None:
    legs = [
        {"leg": "b1_rep1", "group": "b1_holo_neut", "mode": "start_end_2state", "raw_n_frames": 2, "saved_n_frames": 2, "source_host": "work_missing_dcd_2state"},
        {"leg": "ti_rep1", "group": "ti_2ns", "mode": "dcd", "raw_n_frames": 25, "saved_n_frames": 25, "source_host": "cloud_recovered"},
    ]
    audit = build_trajectory_audit(legs)
    assert audit["all_full_traj"] is False
    assert audit["frame_consistency_pass"] is False
    assert audit["n_2state_legs"] == 1
    assert audit["n_inconsistent_legs"] == 2
    by_leg = {x["leg"]: x for x in audit["legs"]}
    assert by_leg["b1_rep1"]["is_full_traj"] is False
    assert by_leg["b1_rep1"]["status"] == "DEGRADED_2STATE_NO_DCD"
    assert by_leg["ti_rep1"]["is_full_traj"] is True
    assert by_leg["ti_rep1"]["status"] == "FRAME_COUNT_MISMATCH_25_VS_40"


def test_recover_missing_dcd_strips_remotely_and_skips_atom_mismatch(tmp_path: Path) -> None:
    src_dir = tmp_path / "cand_apo_pH74_310K"
    src_dir.mkdir()
    calls: list[list[str]] = []

    cands = [
        {
            "job_dir": "00_fin_mono_good",
            "leg_dir": "<DATA_ROOT>/peptide_tag/runs/colab_overflow/00_fin_mono_good/out/cand_apo_pH74_310K",
            "stem": "cand_apo_pH74_310K",
            "raw_dcd": "/remote/good.dcd",
            "solv_pdb": "/remote/good_solvated.pdb",
            "prot_dcd": "/remote/good_protein.dcd",
            "prot_pdb": "/remote/good_protein.pdb",
            "n_frames": 100,
            "n_atoms": 25000,
            "mtime": 200.0,
            "has_prot": False,
        },
        {
            "job_dir": "00_old_2chain_bad",
            "leg_dir": "<DATA_ROOT>/peptide_tag/runs/colab_overflow/00_old_2chain_bad/out/cand_apo_pH74_310K",
            "stem": "cand_apo_pH74_310K",
            "raw_dcd": "/remote/bad.dcd",
            "solv_pdb": "/remote/bad_solvated.pdb",
            "prot_dcd": "/remote/bad_protein.dcd",
            "prot_pdb": "/remote/bad_protein.pdb",
            "n_frames": 100,
            "n_atoms": 31000,
            "mtime": 300.0,
            "has_prot": False,
        },
    ]
    # Put stale mismatched candidate first to ensure atom-count guard skips it.
    cands_sorted = [cands[1], cands[0]]

    def fake_runner(cmd: list[str], timeout_s: int = 180) -> subprocess.CompletedProcess:
        calls.append(list(cmd))
        joined = " ".join(cmd)
        if cmd[0] == "ssh" and "python3 -c" in joined:
            return _proc(0, stdout=json.dumps(cands_sorted))
        if cmd[0] == "ssh" and "strip_protein_dcd.py" in joined:
            assert "--md-mode b1_apo" in joined
            assert "--expected-chains 1" in joined
            assert "/remote/good.dcd" in joined
            return _proc(0, stdout='{"status": "OK"}')
        if cmd[0] == "rsync":
            assert "--include=cand_apo_pH74_310K_protein.dcd" in joined
            assert "--include=cand_apo_pH74_310K_protein.pdb" in joined
            assert "--exclude=*" in joined
            assert "/remote/good.dcd" not in joined
            return _proc(0)
        raise AssertionError(f"Unexpected command: {cmd}")

    res = recover_missing_dcd_from_hosts(
        str(src_dir),
        "apo_310K",
        hosts=("cloud",),
        expected_n_atoms=25000,
        ssh_runner=fake_runner,
    )
    assert res["recovered"] is True
    assert res["host"] == "cloud"
    assert res["n_atoms"] == 25000
    assert any("atom mismatch" in e for e in res["errors"])
    assert len(calls) == 3


def test_recover_missing_dcd_reports_failure_loudly(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    src_dir = tmp_path / "missing_leg"
    src_dir.mkdir()

    def fake_runner(cmd: list[str], timeout_s: int = 180) -> subprocess.CompletedProcess:
        return _proc(0, stdout="[]")

    res = recover_missing_dcd_from_hosts(
        str(src_dir),
        "b1_holo_neut",
        hosts=("cloud", "cloud2"),
        ssh_runner=fake_runner,
    )
    assert res["recovered"] is False
    assert res["host"] is None
    err = capsys.readouterr().err
    assert "WARN [MISSING_DCD_UNRECOVERABLE]" in err


def test_select_consensus_ss_states() -> None:
    assert select_consensus_ss_states(1, max_samples=5) == [1]
    assert select_consensus_ss_states(3, max_samples=5) == [1, 2, 3]
    assert select_consensus_ss_states(5, max_samples=5) == [1, 2, 3, 4, 5]
    assert select_consensus_ss_states(50, max_samples=5) == [1, 13, 26, 38, 50]
    assert select_consensus_ss_states(40, max_samples=5) == [1, 11, 20, 30, 40]
    with pytest.raises(ValueError):
        select_consensus_ss_states(0, max_samples=5)
    with pytest.raises(ValueError):
        select_consensus_ss_states(10, max_samples=0)


def test_majority_vote_ss_and_tiebreak() -> None:
    votes = {
        ("A", 51): ["L", "S", "S", "S", "S"],  # frame 1 coil, frames 2..5 strand -> S
        ("A", 10): ["H", "H", "H", "L", "H"],
        ("A", 25): ["", "L", "C", "L", "S"],   # non-H/S normalized to L -> L
        ("A", 55): ["S", "S", "L", "L", "H"],  # tie S vs L -> mid-state breaks tie
        ("B", 51): ["L", "L", "L", "L", "L"],  # separate chain key from ("A", 51)
    }
    cons = majority_vote_ss(votes, fallback_mid={("A", 55): "S"})
    assert cons[("A", 51)] == "S"
    assert cons[("A", 10)] == "H"
    assert cons[("A", 25)] == "L"
    assert cons[("A", 55)] == "S"
    assert cons[("B", 51)] == "L"


def test_assign_consensus_ss_calls_alter_and_rebuild() -> None:
    class FakeCmd:
        def __init__(self) -> None:
            self.dss_states: list[int] = []
            self.rebuilt: list[str] = []
            self.altered_ss: dict[tuple[str, int], str] = {}
            self._cur_state = 1
            self._table = {
                1: {("A", 51): "L", ("A", 52): "L", ("A", 10): "H", ("B", 51): "L"},
                13: {("A", 51): "S", ("A", 52): "S", ("A", 10): "H", ("B", 51): "L"},
                26: {("A", 51): "S", ("A", 52): "S", ("A", 10): "H", ("B", 51): "S"},
                38: {("A", 51): "S", ("A", 52): "S", ("A", 10): "H", ("B", 51): "L"},
                50: {("A", 51): "S", ("A", 52): "S", ("A", 10): "H", ("B", 51): "L"},
            }

        def dss(self, obj: str, state: int = 0) -> None:
            self.dss_states.append(state)
            self._cur_state = state

        def iterate(self, selection: str, expr: str, space: dict) -> None:
            assert "int(" not in expr
            target_name = expr.split("[", 1)[0].strip()
            target = space[target_name]
            for k, v in self._table[self._cur_state].items():
                target[k] = v

        def alter(self, selection: str, expr: str, space: dict) -> None:
            assert "int(" not in expr
            assert "ss_map" in space
            self.altered_ss = dict(space["ss_map"])

        def rebuild(self, obj: str) -> None:
            self.rebuilt.append(obj)

    fake = FakeCmd()
    info = assign_consensus_ss(fake, "apo_350K_md", n_states=50, max_samples=5)
    assert fake.dss_states == [1, 13, 26, 38, 50]
    assert fake.altered_ss == {("A", 51): "S", ("A", 52): "S", ("A", 10): "H", ("B", 51): "L"}
    assert fake.rebuilt == ["apo_350K_md"]
    assert info["ss_method"] == "consensus_dss"
    assert info["ss_S_count"] == 2
    assert info["ss_H_count"] == 1
    assert info["ss_L_count"] == 1
