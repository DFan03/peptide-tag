#!/usr/bin/env python3
"""Mocked unit tests for Tier 2 shard resilience and pgrep self-match guard."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import run_tier2_md  # noqa: E402
import watch_tier2_events  # noqa: E402


def test_nan_retry_and_continue_on_error_logs_tsv(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    outdir = tmp_path / "runs"
    outdir.mkdir()

    # Preserve completed task 1 (.done_*) and create partial dir for task 2
    done_dir = outdir / "t2_ctl_a_cat_rep1"
    done_dir.mkdir()
    done_marker = done_dir / ".done_t2_ctl_a_cat_rep1"
    done_marker.write_text("DONE\n", encoding="utf-8")

    partial_dir = outdir / "t2_ctl_b_cat_rep3"
    partial_dir.mkdir()
    (partial_dir / "partial.pdb").write_text("ATOM\n", encoding="utf-8")

    shard_path = tmp_path / "shard.json"
    shard_path.write_text(
        json.dumps(
            {
                "shard": "shard_test",
                "tasks": [
                    {"control_id": "ctl_a", "kind": "cat", "replicate": 1, "temp_k": 300.0},
                    {"control_id": "ctl_b", "kind": "cat", "replicate": 3, "temp_k": 300.0},
                    {"control_id": "ctl_c", "kind": "cat", "replicate": 1, "temp_k": 300.0, "dt_fs": 1.0, "eq_dt_fs": 0.5},
                    {"control_id": "ctl_d", "kind": "cat", "replicate": 1, "temp_k": 300.0},
                ],
            }
        ),
        encoding="utf-8",
    )

    calls: list[tuple[str, float | None, float | None]] = []

    def fake_run_single_tier2_task(
        *,
        control_id: str,
        kind: str,
        replicate: int,
        temp_k: float,
        outdir: Path,
        pdb_cache: Path,
        params_dir: Path,
        controls_json: Path,
        af3_roots: list[Path],
        inputs_dir: Path | None,
        gpu_index: int,
        duration_ns: float,
        dt_fs: float | None = None,
        eq_dt_fs: float | None = None,
        dry_test: bool = False,
        dry_steps: int | None = None,
        platform_name: str = "CUDA",
        cpu_threads: int = 2,
        box_shape: str = "cube",
        hmr_amu: float | None = None,
        eq_preset: str = "standard",
        direct_step: bool = False,
    ) -> dict[str, str]:
        calls.append((control_id, dt_fs, eq_dt_fs))
        if control_id == "ctl_b":
            # Partial dir must be cleaned before dt=1.0/eq=0.5 retry
            if dt_fs == 1.0 and eq_dt_fs == 0.5:
                assert not partial_dir.exists()
            raise RuntimeError("openmm.OpenMMException: Particle coordinate is NaN.")
        if control_id == "ctl_c":
            raise RuntimeError("openmm.OpenMMException: Particle coordinate is NaN.")
        return {"status": "ok", "control_id": control_id}

    monkeypatch.setattr(run_tier2_md, "run_single_tier2_task", fake_run_single_tier2_task)
    monkeypatch.setattr(
        sys,
        "argv",
        ["run_tier2_md.py", "--run-shard", str(shard_path), "--outdir", str(outdir), "--gpu-index", "0"],
    )

    rc = run_tier2_md.main()
    assert rc == 0
    assert done_marker.exists()
    assert calls == [
        ("ctl_a", None, None),
        ("ctl_b", None, None),
        ("ctl_b", 1.0, 0.5),
        ("ctl_c", 1.0, 0.5),
        ("ctl_d", None, None),
    ]

    failed_tsv = outdir / "failed_tasks.tsv"
    assert failed_tsv.exists()
    with open(failed_tsv, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 2
    assert rows[0]["control_id"] == "ctl_b"
    assert rows[0]["dt_fs"] == "1.0"
    assert rows[0]["eq_dt_fs"] == "0.5"
    assert rows[1]["control_id"] == "ctl_c"
    assert rows[1]["dt_fs"] == "1.0"
    assert rows[1]["eq_dt_fs"] == "0.5"


def test_watch_tier2_pgrep_no_self_match() -> None:
    assert "ps -eo pid,args" in watch_tier2_events.REMOTE_PROBE_PY
    assert "run_tier2_md.py" in watch_tier2_events.REMOTE_PROBE_PY
    assert "shard_" in watch_tier2_events.REMOTE_PROBE_PY
