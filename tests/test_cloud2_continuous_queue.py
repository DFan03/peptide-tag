"""Unit tests for cloud2 continuous queue, sharded manifest slicing, and S1A handoff relay."""
from __future__ import annotations

import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
for _p in (str(REPO_ROOT / "scripts"), str(REPO_ROOT / "scripts" / "burst")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import cloud2_s1a_handoff_relay as relay  # noqa: E402
import run_cloud2_continuous_queue as c2q  # noqa: E402
import run_cloud2_sharded_v311 as c2s  # noqa: E402


def _write_json(path: Path, data: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def test_filter_strictly_fresh_w10o_and_w10cn_schemas_with_slicing(tmp_path: Path) -> None:
    # Schema A: w10o_unused_manifest.json
    pdb_dir_a = tmp_path / "w10o_pdbs"
    pdb_dir_a.mkdir()
    for name in ("a1.pdb", "a2.pdb", "a3.pdb", "a4.pdb", "prior.pdb", "locked.pdb"):
        (pdb_dir_a / name).write_text("ATOM\n", encoding="utf-8")
    m_a = tmp_path / "w10o.json"
    _write_json(
        m_a,
        {
            "pdbs": ["a4.pdb", "prior.pdb", "a2.pdb", "locked.pdb", "a1.pdb", "a3.pdb"],
            "prior_wave_hits": ["prior"],
            "locked_token_hits": ["locked"],
            "n_strictly_fresh_excl_prior_and_locked": 4,
        },
    )
    paths_a, stats_a = c2s.filter_strictly_fresh_pdbs(m_a, pdb_dir_a, slice_start=1, slice_end=3)
    assert stats_a["manifest_schema"] == "w10o_unused"
    assert stats_a["n_strictly_fresh"] == 4
    assert [p.name for p in paths_a] == ["a2.pdb", "a3.pdb"]

    # Schema B: w10cn_extra_manifest.json (relative paths + dict excluded_locked_token)
    root_b = tmp_path / "<USER>"
    (root_b / "wave10c" / "prep").mkdir(parents=True)
    for rel in ("wave10c/prep/c1.pdb", "wave10c/prep/c2.pdb", "wave10c/prep/c3.pdb"):
        (root_b / rel).write_text("ATOM\n", encoding="utf-8")
    m_b = tmp_path / "w10cn.json"
    _write_json(
        m_b,
        {
            "pdbs": ["wave10c/prep/c3.pdb", "wave10c/prep/c1.pdb", "wave10c/prep/c2.pdb"],
            "excluded_batch_exact": [],
            "excluded_locked_token": [{"stem": "locked_already_removed", "tokens": ["L104_61"]}],
            "n_pdbs": 3,
        },
    )
    paths_b, stats_b = c2s.filter_strictly_fresh_pdbs(m_b, root_b, slice_start=0, slice_end=2)
    assert stats_b["manifest_schema"] == "w10cn_extra"
    assert stats_b["n_missing_on_disk"] == 0
    assert [p.name for p in paths_b] == ["c1.pdb", "c2.pdb"]

    with pytest.raises(ValueError):
        c2s.filter_strictly_fresh_pdbs(m_b, root_b, slice_start=2, slice_end=5)


def test_express_queue_schema_and_no_heavy_cpu_monoliths(tmp_path: Path) -> None:
    q = c2q.build_express_a1_queue(runs_root=tmp_path, gpus="0,1,2,3,4", slice_end=30)
    assert len(q["batches"]) == 1
    b = q["batches"][0]
    assert b["batch_id"] == "cloud2_batchA1_express"
    assert b["mpnn_gpus"] == "0,1,2,3,4"
    assert "--tier-slice-start" in b["args"]
    assert "30" in b["args"]
    assert b["allow_cpu_overlap"] is False


def test_pid_attach_no_double_launch_and_inbox_skip_step1(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    inbox = tmp_path / "inbox"
    runs = tmp_path / "runs"
    qdir.mkdir()
    inbox.mkdir()
    runs.mkdir()

    active_out = runs / "cloud2_batchA1_express"
    active_out.mkdir()
    (active_out / "launcher.pid").write_text(f"{os.getpid()}\n", encoding="utf-8")
    _write_json(
        qdir / "queue.json",
        c2q.build_express_a1_queue(runs_root=runs, gpus="0,1,2,3,4", slice_end=30),
    )

    daemon = c2q.Cloud2ContinuousQueue(
        queue_dir=qdir,
        inbox_dir=inbox,
        runs_root=runs,
        prep_py=Path("/usr/bin/python3"),
        runner_script=REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py",
        max_coalesce_cands=0,
    )

    with (
        patch.object(c2q, "is_pid_alive", return_value=True),
        patch.object(c2q.subprocess, "Popen") as mock_popen,
    ):
        st = daemon.step()
        mock_popen.assert_not_called()
        assert st["active_gpu"]["batch_id"] == "cloud2_batchA1_express"
        assert st["active_gpu"]["attached"] is True

    # Now simulate A1 completion + a .ready wave pushed from work into cloud2_af3_inbox/
    (active_out / ".done_handoff").write_text("{}\n", encoding="utf-8")
    wave_dir = inbox / "w10o_b1_40bb"
    wave_dir.mkdir()
    _write_json(wave_dir / "selected_catchers_w12a_v3.json", [{"catcher_id": "c1"}])
    (wave_dir / ".ready").write_text("ok\n", encoding="utf-8")

    fake_proc = SimpleNamespace(pid=424242, poll=lambda: None)
    with (
        patch.object(c2q, "is_pid_alive", return_value=False),
        patch.object(c2q.subprocess, "Popen", return_value=fake_proc) as mock_popen,
    ):
        st2 = daemon.step()
        assert "cloud2_batchA1_express" in st2["completed_ids"]
        assert st2["active_gpu"]["batch_id"] == "cloud2_batch_w10o_b1_40bb"
        assert st2["active_gpu"]["launch_mode"] == "skip_step1_af3_only"
        launched_cmd = mock_popen.call_args.args[0]
        assert "--skip-step1" in launched_cmd
        assert "--af3-only" in launched_cmd
        assert "--step1-only" not in launched_cmd
        staged_out = runs / "cloud2_batch_w10o_b1_40bb"
        assert (staged_out / ".done_step1").is_file()
        assert (staged_out / "preaf3" / "selected_catchers_w12a_v3.json").is_file()


def test_zero_bubble_overlap_trigger_and_skip_step1_transition(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    inbox = tmp_path / "inbox"
    runs = tmp_path / "runs"
    qdir.mkdir()
    inbox.mkdir()
    runs.mkdir()

    b1_out = runs / "cloud2_batch_k1"
    b2_out = runs / "cloud2_batch_k2"
    b1_out.mkdir()
    (b1_out / ".done_step1").write_text("rc=0\n", encoding="utf-8")
    _write_json(
        qdir / "queue.json",
        {
            "batches": [
                {"batch_id": "cloud2_batch_k1", "out_root": str(b1_out), "args": ["--tier", "anchor", "--gpus", "0,1"]},
                {
                    "batch_id": "cloud2_batch_k2",
                    "out_root": str(b2_out),
                    "allow_cpu_overlap": True,
                    "overlap_workers_preaf3": 36,
                    "args": ["--tier", "trackc", "--gpus", "0,1", "--workers-preaf3", "48"],
                },
            ]
        },
    )

    daemon = c2q.Cloud2ContinuousQueue(
        queue_dir=qdir,
        inbox_dir=inbox,
        runs_root=runs,
        prep_py=Path("/usr/bin/python3"),
        runner_script=REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py",
        max_coalesce_cands=0,
    )

    p1 = SimpleNamespace(pid=1001, poll=lambda: None)
    p2 = SimpleNamespace(pid=1002, poll=lambda: None)
    with patch.object(c2q.subprocess, "Popen", side_effect=[p1, p2]) as mock_popen:
        st = daemon.step()
        assert st["active_gpu"]["batch_id"] == "cloud2_batch_k1"
        assert st["prewarm_cpu"]["batch_id"] == "cloud2_batch_k2"
        cmd_overlap = mock_popen.call_args_list[1].args[0]
        assert "--step1-only" in cmd_overlap
        assert "--mpnn-gpus" in cmd_overlap
        assert cmd_overlap[cmd_overlap.index("--mpnn-gpus") + 1] == ""
        assert cmd_overlap[cmd_overlap.index("--workers-preaf3") + 1] == "36"

    # Both k1 (GPU) and k2 (CPU prewarm) exit rc=0, k2 wrote .done_step1 + selected_catchers
    p1.poll = lambda: 0
    p2.poll = lambda: 0
    (b1_out / ".done_handoff").write_text("{}\n", encoding="utf-8")
    (b2_out / ".done_step1").write_text("rc=0\n", encoding="utf-8")
    _write_json(b2_out / "preaf3" / "selected_catchers_w12a_v3.json", [{"catcher_id": "x1"}])

    p3 = SimpleNamespace(pid=1003, poll=lambda: None)
    with patch.object(c2q.subprocess, "Popen", return_value=p3) as mock_popen:
        st2 = daemon.step()
        assert st2["active_gpu"]["batch_id"] == "cloud2_batch_k2"
        assert st2["active_gpu"]["launch_mode"] == "skip_step1_af3_only"
        assert "--skip-step1" in mock_popen.call_args.args[0]
        assert "--af3-only" in mock_popen.call_args.args[0]


def test_handoff_relay_fixture_schema_and_idempotency(tmp_path: Path) -> None:
    handoff_dir = tmp_path / "batch_a" / "handoff"
    (handoff_dir / "cifs").mkdir(parents=True)
    cid = "out_L104_test_w12a_1"
    (handoff_dir / "cifs" / f"{cid}__s1_holo_top1.cif").write_text("data_test\n", encoding="utf-8")
    _write_json(
        handoff_dir / "s1a_passers.json",
        [
            {
                "catcher_id": cid,
                "uid": "out_L104_test",
                "tier": "anchor",
                "fold_class": "alpha_beta",
                "chemistry": "Lys-Asp",
                "lys": ["A", "66"],
                "glu": ["A", "10"],
                "asx": ["B", "8"],
                "cseq": "ACDE",
                "tseq": "MKRV",
                "scr_v2": "VRKM",
                "s2_p0b_ptm_med": 0.88,
                "s1_holo_top1_cif": f"cifs/{cid}__s1_holo_top1.cif",
                "v31_s1a_logit": 1.25,
                "v31_route_to_md": True,
            }
        ],
    )
    _write_json(
        handoff_dir / "s1a_metrics.json",
        {
            cid: {
                "catcher_id": cid,
                "pI_C": 4.5,
                "CamSol_min7": -0.4,
                "holo_ipsae_mean": 0.78,
                "frac_cat_comp_15": 1.0,
                "apo2x_ipsae_best": 0.02,
                "ros_dG": -85.0,
                "ros_sc": 0.71,
                "pk_acid": 8.1,
                "dpka": 1.4,
                "n_charged4_af3": 0,
                "scr_ipsae_mean": 0.15,
                "max_shell1_farep": 1.1,
                "d_E_D_postrelax": 3.2,
                "p0b_pass_frac_v31": 1.0,
                "exit_cone_deg": 95.0,
                "fto_ok": True,
            }
        },
    )

    qroot = tmp_path / "colab_md_queue"
    state_p = tmp_path / "enqueued_batches.json"

    # Dry run creates no pending files
    dry = relay.process_batch_local_fixture(
        batch_name="cloud2_batchA1_express",
        handoff_dir=handoff_dir,
        s2_survivors_path=None,
        queue_root=qroot,
        state_file=state_p,
        dry_run=True,
    )
    assert dry["status"] == "DRY_RUN_READY"
    assert len(dry["emitted_jobs"]) == 1
    assert dry["emitted_jobs"][0]["priority_score"] == 915
    assert dry["emitted_jobs"][0]["md_mode"] == "b1_holo_neut"
    assert dry["manifest_entries"][0]["stage1a_metrics"]["apo1x_ptm_mean"] == 0.88
    assert not (qroot / "pending").exists()

    # Live run writes 1 pending job + CIF, 2nd run is 100% idempotent
    r1 = relay.process_batch_local_fixture(
        batch_name="cloud2_batchA1_express",
        handoff_dir=handoff_dir,
        s2_survivors_path=None,
        queue_root=qroot,
        state_file=state_p,
        dry_run=False,
    )
    assert r1["status"] == "ENQUEUED"
    pending_files = list((qroot / "pending").glob("*.json"))
    assert len(pending_files) == 1
    assert (qroot / "inputs" / cid / f"{cid}__s1_holo_top1.cif").is_file()

    r2 = relay.process_batch_local_fixture(
        batch_name="cloud2_batchA1_express",
        handoff_dir=handoff_dir,
        s2_survivors_path=None,
        queue_root=qroot,
        state_file=state_p,
        dry_run=False,
    )
    assert r2["status"] == "ALREADY_ENQUEUED"
    assert len(list((qroot / "pending").glob("*.json"))) == 1


def test_plan_stage_work_chunks_balanced_and_explicit() -> None:
    gpus = [0, 1, 2, 3, 4]
    mk = lambda n: [{"catcher_id": f"c{i:02d}"} for i in range(n)]

    assert c2s.plan_stage_work_chunks(mk(0), gpus, chunk_size=0) == []
    assert [len(c) for c in c2s.plan_stage_work_chunks(mk(25), gpus, chunk_size=0)] == [5, 5, 5, 5, 5]
    assert [len(c) for c in c2s.plan_stage_work_chunks(mk(13), gpus, chunk_size=0)] == [3, 3, 3, 2, 2]
    assert [len(c) for c in c2s.plan_stage_work_chunks(mk(5), gpus, chunk_size=0)] == [1, 1, 1, 1, 1]
    assert [len(c) for c in c2s.plan_stage_work_chunks(mk(2), gpus, chunk_size=0)] == [1, 1]
    assert [len(c) for c in c2s.plan_stage_work_chunks(mk(5), gpus, chunk_size=2)] == [2, 2, 1]

    with pytest.raises(ValueError):
        c2s.plan_stage_work_chunks(mk(5), [], chunk_size=0)
    with pytest.raises(ValueError):
        c2s.plan_stage_work_chunks(mk(5), gpus, chunk_size=-1)


def _mk_fake_af3_sample(base: Path, name: str, seeds: tuple[int, ...], *, include_top: bool = False) -> Path:
    d = base / name
    d.mkdir(parents=True, exist_ok=True)
    for sd in seeds:
        sdir = d / f"seed-{sd}_sample-0"
        sdir.mkdir(parents=True, exist_ok=True)
        (sdir / "model.cif").write_text(f"data_{name}_s{sd}\n", encoding="utf-8")
        (sdir / "summary_confidences.json").write_text('{"ranking_score": 0.9}\n', encoding="utf-8")
    if include_top:
        (d / f"{name}_model.cif").write_text(f"data_{name}_top\n", encoding="utf-8")
        (d / f"{name}_summary_confidences.json").write_text('{"iptm": 0.85}\n', encoding="utf-8")
    return d


def test_stage_synced_work_stealing_zero_drops_dups_and_exact_merge_parity(tmp_path: Path) -> None:
    # Worst-case skew for static sharding: ALL 5 Stage-1 passers are in indices 0..4!
    selected = [{"catcher_id": f"c{i:02d}", "cseq": "ACDE", "tseq": "MKRV"} for i in range(25)]
    s1_pass_ids = {f"c{i:02d}" for i in range(5)}
    s2_pass_ids = {"c00", "c02", "c04"}
    gpus = [0, 1, 2, 3, 4]

    def fake_cache(_src: Path, shards_root: Path, gpu: int) -> Path:
        p = shards_root / f"gpu{gpu}_jax_cache"
        p.mkdir(parents=True, exist_ok=True)
        return p

    def fake_run_task(stage: str, gpu: int, task_dir: Path, task_items: list[dict[str, object]], _cache: Path) -> float:
        if stage == "1":
            audit, surv = [], []
            for r in task_items:
                cid = str(r["catcher_id"])
                d = _mk_fake_af3_sample(task_dir / "s1_holo_preds", f"{cid}__holo_s101", (101,), include_top=True)
                ok = cid in s1_pass_ids
                rec = {**r, "s1_holo_pass": ok, "s1_holo_top1_cif": str(d / f"{cid}__holo_s101_model.cif")}
                audit.append(rec)
                if ok:
                    surv.append(rec)
            _write_json(task_dir / "s1_holo_audit.json", audit)
            _write_json(task_dir / "s1_survivors.json", surv)
        elif stage == "2":
            audit, surv = [], []
            for r in task_items:
                cid = str(r["catcher_id"])
                _mk_fake_af3_sample(task_dir / "s2_apo1x_preds", f"{cid}__apo1x_s101", (101,), include_top=True)
                ok = cid in s2_pass_ids
                rec = {**r, "s2_p0b_pass": ok}
                audit.append(rec)
                if ok:
                    surv.append(rec)
            _write_json(task_dir / "s2_apo1x_audit.json", audit)
            _write_json(task_dir / "s2_survivors.json", surv)
        elif stage == "3":
            for r in task_items:
                cid = str(r["catcher_id"])
                _mk_fake_af3_sample(task_dir / "s3_rest_preds", f"{cid}__holo_s202_303", (202, 303))
                _mk_fake_af3_sample(task_dir / "s3_rest_preds", f"{cid}__apo2x", (101,))
                _mk_fake_af3_sample(task_dir / "s3_rest_preds", f"{cid}__sel_tag_scr_v2", (101, 202))
        else:
            raise AssertionError(f"Unexpected stage {stage}")
        return 1.25

    res = c2s.run_stage_synced_work_stealing(
        selected=selected,
        gpus=gpus,
        shards_root=tmp_path / "shards",
        merged_root=tmp_path / "merged",
        jax_cache=tmp_path / "src_cache",
        chunk_size=0,
        run_task_fn=fake_run_task,
        prepare_cache_fn=fake_cache,
    )
    summary = res["summary"]
    assert summary["n_in"] == 25
    assert summary["n_s1_audit"] == 25
    assert summary["n_s1_survivors"] == 5
    assert summary["n_s2_audit"] == 5
    assert summary["n_s2_survivors"] == 3
    assert summary["n_merged"] == 3
    # Skewed S1 survivors were redistributed across ALL 5 GPUs (chunk_sizes=[1,1,1,1,1])!
    assert summary["stage_stats"]["stage1"]["chunk_sizes"] == [5, 5, 5, 5, 5]
    assert summary["stage_stats"]["stage2"]["chunk_sizes"] == [1, 1, 1, 1, 1]
    assert summary["stage_stats"]["stage3"]["chunk_sizes"] == [1, 1, 1]
    assert [r["catcher_id"] for r in res["s1_audit"]] == [r["catcher_id"] for r in selected]
    assert [r["catcher_id"] for r in res["s2_survivors"]] == ["c00", "c02", "c04"]

    mp = tmp_path / "merged" / "merged_preds"
    for cid in ("c00", "c02", "c04"):
        assert (mp / f"{cid}__apo2x").is_symlink()
        assert (mp / f"{cid}__sel_tag_scr_v2").is_symlink()
        assert sorted(p.name for p in (mp / f"{cid}__holo").glob("seed-*_sample-*")) == [
            "seed-101_sample-0",
            "seed-202_sample-0",
            "seed-303_sample-0",
        ]
        assert (mp / f"{cid}__holo" / f"{cid}__holo_model.cif").is_symlink()
        assert (mp / f"{cid}__holo" / f"{cid}__holo_summary_confidences.json").is_symlink()
        assert sorted(p.name for p in (mp / f"{cid}__apo1x").glob("seed-*_sample-*")) == [
            "seed-101_sample-0",
        ]
        assert (mp / f"{cid}__apo1x" / f"{cid}__apo1x_model.cif").is_symlink()

    # Re-run on completed sentinels: zero re-executions and identical merged outputs
    calls = 0

    def fail_if_called(*_a: object, **_kw: object) -> float:
        nonlocal calls
        calls += 1
        raise AssertionError("Should skip completed .done_task sentinels!")

    res_resume = c2s.run_stage_synced_work_stealing(
        selected=selected,
        gpus=gpus,
        shards_root=tmp_path / "shards",
        merged_root=tmp_path / "merged",
        jax_cache=tmp_path / "src_cache",
        chunk_size=0,
        run_task_fn=fail_if_called,
        prepare_cache_fn=fake_cache,
    )
    assert calls == 0
    assert res_resume["summary"]["n_merged"] == 3


def test_stage_synced_dynamic_queue_stealing_and_conservation_guard(tmp_path: Path) -> None:
    import time as _t

    selected = [{"catcher_id": f"d{i:02d}"} for i in range(6)]

    def fake_cache(_src: Path, shards_root: Path, gpu: int) -> Path:
        p = shards_root / f"gpu{gpu}_jax_cache"
        p.mkdir(parents=True, exist_ok=True)
        return p

    def fast_slow_task(stage: str, gpu: int, task_dir: Path, task_items: list[dict[str, object]], _cache: Path) -> float:
        if gpu == 1:
            _t.sleep(0.15)  # slow GPU
        _write_json(task_dir / "s1_holo_audit.json", [{**r, "s1_holo_pass": False} for r in task_items])
        _write_json(task_dir / "s1_survivors.json", [])
        return 0.15 if gpu == 1 else 0.01

    res = c2s.run_stage_synced_work_stealing(
        selected=selected,
        gpus=[0, 1],
        shards_root=tmp_path / "steal_shards",
        merged_root=tmp_path / "steal_merged",
        jax_cache=tmp_path / "src_cache",
        chunk_size=1,
        run_task_fn=fast_slow_task,
        prepare_cache_fn=fake_cache,
    )
    s1_stats = res["summary"]["stage_stats"]["stage1"]
    assert res["summary"]["n_in"] == 6
    assert res["summary"]["n_s1_audit"] == 6
    assert res["summary"]["n_s1_survivors"] == 0
    assert res["summary"]["n_merged"] == 0
    assert s1_stats["gpu_tasks"]["gpu0"] > s1_stats["gpu_tasks"]["gpu1"]
    assert sum(s1_stats["gpu_tasks"].values()) == 6

    # Fail-closed conservation guard: duplicate or dropped candidate raises RuntimeError
    with pytest.raises(RuntimeError, match="Duplicate"):
        c2s.merge_stage_outputs(
            selected=selected[:2],
            s1_audit=[{"catcher_id": "d00"}, {"catcher_id": "d00"}],
            s1_survivors=[],
            s2_audit=[],
            s2_survivors=[],
            s1_dir_by_cid={},
            s2_dir_by_cid={},
            s3_dir_by_cid={},
            merged_root=tmp_path / "bad_dup",
            stage_stats={},
        )
    with pytest.raises(RuntimeError, match="conservation mismatch"):
        c2s.merge_stage_outputs(
            selected=selected[:2],
            s1_audit=[{"catcher_id": "d00"}],
            s1_survivors=[],
            s2_audit=[],
            s2_survivors=[],
            s1_dir_by_cid={},
            s2_dir_by_cid={},
            s3_dir_by_cid={},
            merged_root=tmp_path / "bad_drop",
            stage_stats={},
        )


def test_async_stage1a_zero_gpu_gap_overlap(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    inbox = tmp_path / "inbox"
    runs = tmp_path / "runs"
    qdir.mkdir()
    inbox.mkdir()
    runs.mkdir()

    for wid in ("wave_001", "wave_002"):
        wdir = inbox / wid
        wdir.mkdir()
        _write_json(wdir / "selected_catchers_w12a_v3.json", [{"catcher_id": f"{wid}_c1"}])
        (wdir / ".ready").write_text("ok\n", encoding="utf-8")

    daemon = c2q.Cloud2ContinuousQueue(
        queue_dir=qdir,
        inbox_dir=inbox,
        runs_root=runs,
        prep_py=Path("/usr/bin/python3"),
        runner_script=REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py",
        max_coalesce_cands=0,
    )

    p_w1_gpu = SimpleNamespace(pid=2001, poll=lambda: None)
    with patch.object(c2q.subprocess, "Popen", return_value=p_w1_gpu) as mock_popen:
        st1 = daemon.step()
        assert st1["active_gpu"]["batch_id"] == "cloud2_batch_wave_001"
        cmd1 = mock_popen.call_args.args[0]
        assert "--skip-step1" in cmd1 and "--af3-only" in cmd1

    # Wave 1 AF3 finishes (.done_merge written, NO .done_handoff yet) ->
    # SAME tick spawns wave_001 --stage1a-only on CPU AND starts wave_002 on GPUs!
    w1_out = runs / "cloud2_batch_wave_001"
    (w1_out / ".done_merge").write_text("n_s1=1\nn_s2=1\n", encoding="utf-8")
    p_w1_gpu.poll = lambda: 0

    p_w1_s1a = SimpleNamespace(pid=2002, poll=lambda: None)
    p_w2_gpu = SimpleNamespace(pid=2003, poll=lambda: None)
    with patch.object(c2q.subprocess, "Popen", side_effect=[p_w1_s1a, p_w2_gpu]) as mock_popen:
        st2 = daemon.step()
        assert st2["active_gpu"]["batch_id"] == "cloud2_batch_wave_002"
        assert st2["active_gpu"]["launch_mode"] == "skip_step1_af3_only"
        assert st2["n_post_cpu_stage1a"] == 1
        assert st2["post_cpu_stage1a"][0]["batch_id"] == "cloud2_batch_wave_001"
        s1a_call = mock_popen.call_args_list[0]
        assert "--stage1a-only" in s1a_call.args[0]
        assert "--af3-only" not in s1a_call.args[0]
        assert "--skip-step1" not in s1a_call.args[0]
        assert s1a_call.kwargs["env"]["CUDA_VISIBLE_DEVICES"] == ""
        w2_call = mock_popen.call_args_list[1]
        assert "--skip-step1" in w2_call.args[0] and "--af3-only" in w2_call.args[0]

    # Wave 1 Stage-1A finishes while Wave 2 is STILL running on GPUs
    (w1_out / ".done_handoff").write_text("{}\n", encoding="utf-8")
    p_w1_s1a.poll = lambda: 0
    with patch.object(c2q.subprocess, "Popen") as mock_popen:
        st3 = daemon.step()
        mock_popen.assert_not_called()
        assert "cloud2_batch_wave_001" in st3["completed_ids"]
        assert st3["n_post_cpu_stage1a"] == 0
        assert st3["active_gpu"]["batch_id"] == "cloud2_batch_wave_002"

    # Restart safety: wave_002 has .done_merge but no .done_handoff -> resumes --stage1a-only, NOT AF3
    w2_out = runs / "cloud2_batch_wave_002"
    (w2_out / ".done_merge").write_text("n_s1=1\nn_s2=1\n", encoding="utf-8")
    p_w2_gpu.poll = lambda: 0
    daemon2 = c2q.Cloud2ContinuousQueue(
        queue_dir=qdir,
        inbox_dir=inbox,
        runs_root=runs,
        prep_py=Path("/usr/bin/python3"),
        runner_script=REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py",
    )
    p_w2_s1a = SimpleNamespace(pid=2004, poll=lambda: None)
    with patch.object(c2q.subprocess, "Popen", return_value=p_w2_s1a) as mock_popen:
        st4 = daemon2.step()
        assert st4["active_gpu"] is None
        assert st4["n_post_cpu_stage1a"] == 1
        assert st4["post_cpu_stage1a"][0]["batch_id"] == "cloud2_batch_wave_002"
        assert "--stage1a-only" in mock_popen.call_args.args[0]


def test_persistent_per_gpu_jax_cache_reused_without_recopy(tmp_path: Path) -> None:
    cloud1_src = tmp_path / "cloud1_cache"
    cloud1_src.mkdir()
    (cloud1_src / "jit_apply_fn-old-cache").write_bytes(b"cloud1_old")
    prefix = str(tmp_path / "af3_jax_cache_c2_gpu")
    shards = tmp_path / "run1" / "af3_shards"
    shards.mkdir(parents=True)

    c0 = c2s._prepare_gpu_jax_cache(cloud1_src, shards, 0, persistent_cache_prefix=prefix)
    assert c0 == Path(f"{prefix}0")
    assert c0.is_dir()
    assert not (c0 / "jit_apply_fn-old-cache").exists()
    assert (c0 / ".initialized_c2").is_file()

    native_f = c0 / "jit_apply_fn-native-cache"
    native_f.write_bytes(b"cloud2_native_4090")
    shards2 = tmp_path / "run2" / "af3_shards"
    shards2.mkdir(parents=True)
    c0_again = c2s._prepare_gpu_jax_cache(cloud1_src, shards2, 0, persistent_cache_prefix=prefix)
    assert c0_again == c0
    assert native_f.read_bytes() == b"cloud2_native_4090"
    assert not (c0_again / "jit_apply_fn-old-cache").exists()


def test_auto_coalesce_ready_inbox_waves_dedupe_and_claim(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    inbox = tmp_path / "inbox"
    runs = tmp_path / "runs"
    for d in (qdir, inbox, runs):
        d.mkdir()
    _write_json(qdir / "queue.json", {"batches": []})

    specs = [
        ("overflow_002", [f"c{i:03d}" for i in range(25)]),
        ("overflow_003", ["c000", *[f"c{i:03d}" for i in range(25, 49)]]),
        ("pilot48_001", [f"c{i:03d}" for i in range(49, 74)]),
        ("overflow_004", [f"c{i:03d}" for i in range(74, 110)]),
    ]
    for wid, cids in specs:
        wd = inbox / wid
        wd.mkdir()
        _write_json(wd / "selected_catchers_w12a_v3.json", [{"catcher_id": c} for c in cids])
        _write_json(wd / "wave_meta.json", {"tier": "anchor"})
        (wd / ".ready").write_text("ok\n", encoding="utf-8")

    # Hot-rollover attach: overflow_001 already has .done_merge & live launcher.pid
    ov1 = runs / "cloud2_batch_overflow_001"
    ov1.mkdir()
    (ov1 / ".done_merge").write_text("n_s1=13\nn_s2=5\n", encoding="utf-8")
    (ov1 / "launcher.pid").write_text("99999\n", encoding="utf-8")
    ov1_in = inbox / "overflow_001"
    ov1_in.mkdir()
    _write_json(ov1_in / "selected_catchers_w12a_v3.json", [{"catcher_id": "old1"}])
    _write_json(ov1_in / "wave_meta.json", {"tier": "anchor"})
    (ov1_in / ".ready").write_text("ok\n", encoding="utf-8")

    daemon = c2q.Cloud2ContinuousQueue(
        queue_dir=qdir,
        inbox_dir=inbox,
        runs_root=runs,
        prep_py=Path("/usr/bin/python3"),
        runner_script=REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py",
        workers_s1a=24,
        max_coalesce_cands=100,
    )
    fake_proc = SimpleNamespace(pid=3001, poll=lambda: None)
    with (
        patch.object(c2q, "is_pid_alive", side_effect=lambda p: p == 99999),
        patch.object(c2q.subprocess, "Popen", return_value=fake_proc) as mock_popen,
    ):
        st = daemon.step()
        assert [j["batch_id"] for j in st["post_cpu_stage1a"]] == ["cloud2_batch_overflow_001"]
        bid = st["active_gpu"]["batch_id"]
        assert bid.startswith("cloud2_batch_coalesced_")
        # Sorted order: overflow_002 (25) + overflow_003 (24 unique, 1 dup) + overflow_004 (36) = 85 <= 100;
        # pilot48_001 (25) would push total to 110 > 100 so stays pending!
        assert "_3w_85c" in bid
        assert st["pending_ids"] == [bid, "cloud2_batch_pilot48_001"]
        assert "--af3-only" in mock_popen.call_args.args[0]

        merged_sel = json.loads((runs / bid / "preaf3" / "selected_catchers_w12a_v3.json").read_text())
        assert len(merged_sel) == 85
        for wid in ("overflow_002", "overflow_003", "overflow_004"):
            assert any((inbox / wid).glob(".claimed_by_coalesced_*"))
        assert not any((inbox / "pilot48_001").glob(".claimed_by_*"))

        remaining = c2q.discover_inbox_waves(inbox, runs, gpus="0,1,2,3,4", workers_s1a=24)
        assert [w["wave_id"] for w in remaining] == ["overflow_001", "pilot48_001"]


def test_async_stage1a_workers_capped_at_24(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    inbox = tmp_path / "inbox"
    runs = tmp_path / "runs"
    for d in (qdir, inbox, runs):
        d.mkdir()
    _write_json(qdir / "queue.json", {"batches": []})
    wdir = inbox / "w1"
    wdir.mkdir()
    _write_json(wdir / "selected_catchers_w12a_v3.json", [{"catcher_id": "c1"}])
    _write_json(wdir / "wave_meta.json", {"tier": "anchor", "workers_s1a": 32})
    (wdir / ".ready").write_text("ok\n", encoding="utf-8")
    out = runs / "cloud2_batch_w1"
    out.mkdir()
    (out / ".done_merge").write_text("n_s1=1\nn_s2=1\n", encoding="utf-8")

    daemon = c2q.Cloud2ContinuousQueue(
        queue_dir=qdir,
        inbox_dir=inbox,
        runs_root=runs,
        prep_py=Path("/usr/bin/python3"),
        runner_script=REPO_ROOT / "scripts" / "burst" / "run_cloud2_sharded_v311.py",
        workers_s1a=24,
    )
    fake_proc = SimpleNamespace(pid=4001, poll=lambda: None)
    with patch.object(c2q.subprocess, "Popen", return_value=fake_proc) as mock_popen:
        st = daemon.step()
        assert st["post_cpu_stage1a"][0]["workers_s1a"] == 24
        cmd = mock_popen.call_args.args[0]
        assert cmd[cmd.index("--workers-s1a") + 1] == "24"


def test_stage_synced_per_gpu_af3_markers_no_global_lock(tmp_path: Path) -> None:
    """Verify per-GPU .af3_active_gpu<g> markers are set/cleared per worker and .af3_active_all is never created."""
    import threading
    import time

    selected = [{"catcher_id": f"cand_{i}", "cseq": "AAAA", "tseq": "DDDD"} for i in range(2)]
    marker_dir = tmp_path / "markers"
    seen_during: dict[int, tuple[bool, bool, bool]] = {}
    gpu0_started = threading.Event()
    gpu0_done = threading.Event()

    def fake_run(stage: str, gpu: int, task_dir: Path, items: list[dict], _cache: Path) -> float:
        g_flag = marker_dir / f".af3_active_gpu{gpu}"
        other_g = 1 if gpu == 0 else 0
        other_flag = marker_dir / f".af3_active_gpu{other_g}"
        all_flag = marker_dir / ".af3_active_all"
        if stage == "1" and gpu == 0:
            seen_during[gpu] = (g_flag.exists(), other_flag.exists(), all_flag.exists())
            gpu0_started.set()
            (task_dir / "s1_holo_preds").mkdir(parents=True, exist_ok=True)
            _write_json(task_dir / "s1_holo_audit.json", items)
            _write_json(task_dir / "s1_survivors.json", [])
            threading.Timer(0.05, gpu0_done.set).start()
            return 0.1
        if stage == "1" and gpu == 1:
            assert gpu0_started.wait(timeout=5.0)
            assert gpu0_done.wait(timeout=5.0)
            # Wait briefly for gpu0's finally block to unlink its marker
            deadline = time.monotonic() + 2.0
            while other_flag.exists() and time.monotonic() < deadline:
                time.sleep(0.01)
            seen_during[gpu] = (g_flag.exists(), other_flag.exists(), all_flag.exists())
            (task_dir / "s1_holo_preds").mkdir(parents=True, exist_ok=True)
            _write_json(task_dir / "s1_holo_audit.json", items)
            _write_json(task_dir / "s1_survivors.json", [])
        return 0.1

    def fake_cache(_src: Path, shards_root: Path, gpu: int) -> Path:
        p = shards_root / f"c{gpu}"
        p.mkdir(parents=True, exist_ok=True)
        return p

    res = c2s.run_stage_synced_work_stealing(
        selected=selected,
        gpus=[0, 1],
        shards_root=tmp_path / "shards",
        merged_root=tmp_path / "merged",
        jax_cache=tmp_path / "unused_cache",
        chunk_size=1,
        run_task_fn=fake_run,
        prepare_cache_fn=fake_cache,
        af3_marker_dir=marker_dir,
        af3_marker_out_root=tmp_path,
    )
    assert res["summary"]["n_s1_audit"] == 2
    assert seen_during[0][0] is True  # gpu0 marker active while gpu0 runs
    assert seen_during[0][2] is False  # global marker NEVER created
    assert seen_during[1][0] is True  # gpu1 marker active while gpu1 runs
    assert seen_during[1][1] is False  # gpu0 marker ALREADY cleared while gpu1 still runs
    assert seen_during[1][2] is False  # global marker NEVER created
    assert not (marker_dir / ".af3_active_gpu0").exists()
    assert not (marker_dir / ".af3_active_gpu1").exists()
    assert not (marker_dir / ".af3_active_all").exists()


def test_run_2stage_af3_v3_stage1_does_not_require_s2_survivors(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Regression for line-654 bug: --stage 1 must return rc=0 without reading s2_survivors.json even when s1_survivors > 0."""
    import importlib.util

    script_path = REPO_ROOT / "scripts" / "r1_final_sprints" / "run_2stage_af3_v3.py"
    spec = importlib.util.spec_from_file_location("run_2stage_af3_v3_mod", script_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    cands = [
        {
            "catcher_id": "cand_s1_pass",
            "cseq": "AAAA",
            "tseq": "DDDD",
            "idx_k": 1,
            "idx_e": 2,
            "idx_d": 1,
        }
    ]
    cand_json = tmp_path / "candidates.json"
    _write_json(cand_json, cands)
    out_root = tmp_path / "out_stage1"

    monkeypatch.setattr(
        mod,
        "assert_gates_yaml_clean",
        lambda allow_dirty=False: {"gates_version": "v3.1.1", "gates_sha256": "0" * 64},
    )
    monkeypatch.setattr(
        mod,
        "resolve_af3_paths",
        lambda af3_py=None, af3_script=None, af3_model_dir=None, af3_jax_cache=None: {
            "af3_py": "python3",
            "af3_script": "run_alphafold.py",
            "af3_model_dir": str(tmp_path),
            "af3_jax_cache": str(tmp_path / "jax"),
        },
    )
    monkeypatch.setattr(mod, "_write_stage1_holo_jsons", lambda cs, d: d.mkdir(parents=True, exist_ok=True))
    monkeypatch.setattr(
        mod,
        "_run_af3_dir",
        lambda in_d, out_d, gpu, stage_sentinel=None, timeout_s=None, af3_paths=None: out_d.mkdir(parents=True, exist_ok=True),
    )

    def fake_score_s1(cs, out_d, min_iptm, audit_out=None):
        rec = {**cs[0], "s1_holo_pass": True, "s1_holo_iptm": 0.85}
        if audit_out is not None:
            audit_out.append(rec)
        return [rec]

    monkeypatch.setattr(mod, "_score_stage1_holo", fake_score_s1)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            str(script_path),
            "--candidates-json",
            str(cand_json),
            "--out-root",
            str(out_root),
            "--stage",
            "1",
            "--allow-dirty-gates",
        ],
    )

    rc = mod.main()
    assert rc == 0
    assert (out_root / "s1_holo_audit.json").is_file()
    s1_surv = json.loads((out_root / "s1_survivors.json").read_text(encoding="utf-8"))
    assert len(s1_surv) == 1
    assert s1_surv[0]["catcher_id"] == "cand_s1_pass"
    assert not (out_root / "s2_survivors.json").exists()

