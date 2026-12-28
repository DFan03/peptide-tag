#!/usr/bin/env python3
"""100%-mocked pytest unit tests for `colab_option1_pool.py` (never calls real `colab` CLI)."""
from __future__ import annotations

import io
import json
import subprocess
import sys
import tarfile
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPTS_OPT1 = Path(__file__).resolve().parents[1] / "scripts" / "option1"
if str(SCRIPTS_OPT1) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_OPT1))

import colab_option1_pool as cop  # noqa: E402


def test_strict_g4_a100_waterfall_rejects_banned_tiers() -> None:
    assert cop.validate_tier_waterfall(None) == ["G4", "A100", "L4"]
    assert cop.validate_tier_waterfall("G4,A100") == ["G4", "A100"]
    assert cop.validate_tier_waterfall("G4,A100,L4") == ["G4", "A100", "L4"]
    for bad in ("H100", "T4", "G4,A100,T4"):
        with pytest.raises(ValueError, match="violates policy"):
            cop.validate_tier_waterfall(bad)


def test_pool_lifecycle_mocked(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    out_dir = tmp_path / "out_smoke"
    rclone_bin = tmp_path / "rclone"
    rclone_conf = tmp_path / "rclone.conf"
    rclone_bin.write_text("bin")
    rclone_conf.write_text("[gdrive]\n")

    calls: list[list[str]] = []
    state = {
        "sessions": [],
        "warm_polls": 0,
        "job_polls": 0,
    }

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        calls.append(list(cmd))
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        if sub == "sessions":
            if not state["sessions"]:
                return SimpleNamespace(returncode=0, stdout="[colab] No active sessions found on server.\n", stderr="")
            lines = [f"[{s}] https://ep | Hardware: G4 | Shape: Standard | Variant: GPU | Status: active" for s in state["sessions"]]
            return SimpleNamespace(returncode=0, stdout="\n".join(lines) + "\n", stderr="")
        if sub == "usage":
            return SimpleNamespace(
                returncode=0,
                stdout="Current balance: 1500.00 compute units\nUsage rate: 11.20/hr\nActive assignments: 1\n",
                stderr="",
            )
        if sub == "new":
            sname = cmd[cmd.index("-s") + 1]
            tier = cmd[cmd.index("--gpu") + 1]
            assert tier in ("G4", "A100")
            state["sessions"].append(sname)
            return SimpleNamespace(returncode=0, stdout=f"Created {sname} ({tier})\n", stderr="")
        if sub == "upload":
            return SimpleNamespace(returncode=0, stdout="UPLOAD_OK\n", stderr="")
        if sub == "download":
            rpath = cmd[-2]
            lpath = Path(cmd[-1])
            lpath.parent.mkdir(parents=True, exist_ok=True)
            if rpath.endswith("results_manifest.json"):
                return SimpleNamespace(returncode=1, stdout="", stderr="no manifest")
            buf = io.BytesIO()
            with tarfile.open(fileobj=buf, mode="w:gz") as tf:
                payload = json.dumps({"smoke_job_id": "s1", "openmm_version": "8.6.1"}).encode("utf-8")
                ti = tarfile.TarInfo("smoke_summary.json")
                ti.size = len(payload)
                tf.addfile(ti, io.BytesIO(payload))
            lpath.write_bytes(buf.getvalue())
            return SimpleNamespace(returncode=0, stdout="DL_OK\n", stderr="")
        if sub == "exec":
            code = input or ""
            if "__PT_PROBE__=" in code:
                warm = state["warm_polls"] >= 1
                return SimpleNamespace(
                    returncode=0,
                    stdout="__PT_PROBE__=" + json.dumps({
                        "gpu_name": "NVIDIA RTX PRO 6000",
                        "vram_gb": 95.59,
                        "warm_pt_md": warm,
                        "warm_meta": {"openmm_version": "8.6.1", "pymbar_version": "4.0.3"} if warm else {},
                    }) + "\n",
                    stderr="",
                )
            if "RCLONE_PRESENT" in code:
                return SimpleNamespace(returncode=0, stdout="RCLONE_PRESENT bin=1 conf=1\n", stderr="")
            if "__LAUNCHED_PID__" in code:
                return SimpleNamespace(returncode=0, stdout="__LAUNCHED_PID__=12345\n", stderr="")
            if "__POLL__=" in code:
                if "pt_warm_md" in code:
                    state["warm_polls"] += 1
                    return SimpleNamespace(
                        returncode=0,
                        stdout="__POLL__=" + json.dumps({"rc": 0, "alive": False, "new_off": 10, "chunk": "WARM_OK\n"}) + "\n",
                        stderr="",
                    )
                state["job_polls"] += 1
                return SimpleNamespace(
                    returncode=0,
                    stdout="__POLL__=" + json.dumps({"rc": 0, "alive": False, "new_off": 10, "chunk": "SMOKE_OK\n"}) + "\n",
                    stderr="",
                )
            return SimpleNamespace(returncode=0, stdout="OK\n", stderr="")
        raise AssertionError(f"Unexpected cmd: {cmd}")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=1,
        tiers=("G4", "A100"),
        proactive_alloc=True,
        rclone_bin=rclone_bin,
        rclone_conf=rclone_conf,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 1000.0,
    )
    assert pool.auto_stop_on_idle is False

    spec = cop.build_smoke_job_spec(job_id="s1", output_dir=out_dir)
    cop.enqueue_job(qdir, spec)

    # Tick 1: allocates G4 and starts warmup
    snap1 = pool.step_once(1000.0)
    assert snap1["active_slots"][0]["gpu_tier"] == "G4"
    assert snap1["active_slots"][0]["state"] == "WARMING"

    # Tick 2: warmup finishes -> dispatches s1 -> RUNNING
    snap2 = pool.step_once(1020.0)
    assert snap2["active_slots"][0]["state"] == "RUNNING"
    assert snap2["active_slots"][0]["current_job_id"] == "s1"

    # Tick 3: s1 finishes -> downloaded & extracted, VM stays warm & IDLE
    snap3 = pool.step_once(1040.0)
    assert snap3["active_slots"][0]["state"] == "IDLE"
    assert snap3["active_slots"][0]["warm_pt_md"] is True
    assert snap3["queue_counts"]["done"] == 1
    assert (out_dir / "smoke_summary.json").exists()
    assert not any("stop" in c for c in calls)


def test_warmup_body_order_pdbfixer_hydrogens_before_extra_particles() -> None:
    import ast
    import base64

    body = cop.build_remote_pt_warmup_body(gdrive_cache_remote="gdrive:af3_colab_cache")
    b64_part = body.split("base64.b64decode('", 1)[1].split("')", 1)[0]
    py_code = base64.b64decode(b64_part).decode("utf-8")
    ast.parse(py_code)

    # Extract verify_code inside py_code and verify syntax + call order
    ns: dict[str, object] = {}
    tree = ast.parse(py_code)
    import builtins
    assigned_or_imported = set(dir(builtins))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for al in node.names:
                assigned_or_imported.add(al.asname or al.name.split(".")[0])
        elif isinstance(node, ast.ImportFrom):
            for al in node.names:
                assigned_or_imported.add(al.asname or al.name)
        elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            assigned_or_imported.add(node.id)
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load):
            assert node.id in assigned_or_imported, f"Undefined global in warmup script: {node.id}"
    verify_str = ""
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "verify_code" for t in node.targets):
            verify_str = ast.literal_eval(node.value)
            break
    assert verify_str, "verify_code not found in warmup body"
    ast.parse(verify_str)
    idx_fix = verify_str.index("PDBFixer(")
    idx_h = verify_str.index("mod.addHydrogens(ff, pH=7.4)")
    idx_ep = verify_str.index("mod.addExtraParticles(ff)")
    idx_sol = verify_str.index("mod.addSolvent(")
    assert idx_fix < idx_h < idx_ep < idx_sol


def test_warmup_failure_keeps_live_vm_and_adopts_on_restart(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    rclone_bin = tmp_path / "rclone"
    rclone_conf = tmp_path / "rclone.conf"
    rclone_bin.write_text("bin")
    rclone_conf.write_text("[gdrive]\n")

    # Pre-seed stale WARMING state from before service restart
    cop.init_queue_dirs(qdir)
    (qdir / "pool_state.json").write_text(
        json.dumps(
            {
                "updated_utc": "2026-12-14T16:49:18Z",
                "slots": {
                    "pt-md-1": {
                        "slot_name": "pt-md-1",
                        "session_name": "pt-md-1",
                        "state": "WARMING",
                        "gpu_tier": "A100",
                        "vram_gb": 40.0,
                        "gpu_name": "NVIDIA A100-SXM4-40GB",
                        "warm_pt_md": False,
                        "tools_uploaded": True,
                        "warm_remote_dir": "/content/pt_warm_md",
                        "warm_log_offset": 100,
                    },
                    "pt-md-2": {"slot_name": "pt-md-2", "session_name": None, "state": "EMPTY"},
                },
            }
        ),
        encoding="utf-8",
    )

    new_calls: list[str] = []
    warm_state = {"poll_n": 0, "warm_done": False}

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        if sub == "sessions":
            return SimpleNamespace(
                returncode=0,
                stdout="[pt-md-1] gpu-a100-s-usc1f0-vb8b701m4sqm | Hardware: A100 | Shape: Standard | Variant: GPU\n",
                stderr="",
            )
        if sub == "usage":
            return SimpleNamespace(
                returncode=0,
                stdout="Current balance: 1500.00 compute units\nUsage rate: 9.59/hr\nActive assignments: 1\n",
                stderr="",
            )
        if sub == "new":
            sname = cmd[cmd.index("-s") + 1]
            new_calls.append(sname)
            return SimpleNamespace(returncode=1, stdout="", stderr="account cap reached")
        if sub == "upload":
            return SimpleNamespace(returncode=0, stdout="UPLOAD_OK\n", stderr="")
        if sub == "exec":
            code = input or ""
            if "__PT_PROBE__=" in code:
                return SimpleNamespace(
                    returncode=0,
                    stdout="__PT_PROBE__=" + json.dumps({
                        "gpu_name": "NVIDIA A100-SXM4-40GB",
                        "vram_gb": 40.0,
                        "warm_pt_md": warm_state["warm_done"],
                        "warm_meta": {"openmm_version": "8.6.1"} if warm_state["warm_done"] else {},
                    }) + "\n",
                    stderr="",
                )
            if "RCLONE_PRESENT" in code:
                return SimpleNamespace(returncode=0, stdout="RCLONE_PRESENT bin=1 conf=1\n", stderr="")
            if "__LAUNCHED_PID__" in code:
                return SimpleNamespace(returncode=0, stdout="__LAUNCHED_PID__=222\n", stderr="")
            if "__POLL__=" in code:
                warm_state["poll_n"] += 1
                if warm_state["poll_n"] == 1:
                    # Stale pre-restart warmup failure (rc=1)
                    return SimpleNamespace(
                        returncode=0,
                        stdout="__POLL__=" + json.dumps({"rc": 1, "alive": False, "new_off": 110, "chunk": "OLD_ERR\n"}) + "\n",
                        stderr="",
                    )
                warm_state["warm_done"] = True
                return SimpleNamespace(
                    returncode=0,
                    stdout="__POLL__=" + json.dumps({"rc": 0, "alive": False, "new_off": 10, "chunk": "WARM_OK\n"}) + "\n",
                    stderr="",
                )
            return SimpleNamespace(returncode=0, stdout="OK\n", stderr="")
        raise AssertionError(f"Unexpected cmd: {cmd}")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=2,
        tiers=("G4", "A100"),
        proactive_alloc=True,
        rclone_bin=rclone_bin,
        rclone_conf=rclone_conf,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 2000.0,
    )

    # Tick 1: sees old rc=1 on live pt-md-1, keeps VM (never calls `colab new -s pt-md-1`), immediately relaunches warmup!
    snap1 = pool.step_once(2000.0)
    assert "pt-md-1" not in new_calls
    s1 = next(s for s in snap1["active_slots"] if s["slot_name"] == "pt-md-1")
    assert s1["state"] == "WARMING"
    assert s1["session_name"] == "pt-md-1"

    # Tick 2: new warmup finishes rc=0 -> slot becomes IDLE & warm
    snap2 = pool.step_once(2020.0)
    s1b = next(s for s in snap2["active_slots"] if s["slot_name"] == "pt-md-1")
    assert s1b["state"] == "IDLE"
    assert s1b["warm_pt_md"] is True


def test_tier2_md_dt_fs_propagates_to_remote_cmd(tmp_path: Path) -> None:
    cif = tmp_path / "test.cif"
    cif.write_text("data_test\n", encoding="utf-8")
    spec = cop.build_tier2_md_job_spec(
        job_id="t2_test_dt1",
        control_id="ctl_sdy_dang_long",
        kind="cat",
        replicate=2,
        input_cif=cif,
        dt_fs=1.0,
    )
    assert spec["dt_fs"] == 1.0
    body = cop.build_remote_job_body(spec)
    assert "--dt-fs 1.0" in body


def test_tier2_md_apo_4fs_cube_propagates_and_bundles(tmp_path: Path) -> None:
    cif = tmp_path / "af3_apo_spy003_e77q_best.cif"
    cif.write_text("data_test\n", encoding="utf-8")
    spec = cop.build_tier2_md_job_spec(
        job_id="t2_ctl_spy003_e77q_apo_310K_rep1",
        control_id="ctl_spy003_e77q",
        kind="apo",
        replicate=1,
        input_cif=cif,
        temp_k=310.0,
        duration_ns=5.0,
        dt_fs=4.0,
        eq_dt_fs=4.0,
        box_shape="cube",
    )
    assert spec["dt_fs"] == 4.0
    assert spec["eq_dt_fs"] == 4.0
    assert spec["box_shape"] == "cube"
    body = cop.build_remote_job_body(spec)
    assert "--kind apo" in body
    assert "--dt-fs 4.0" in body
    assert "--eq-dt-fs 4.0" in body
    assert "--box-shape cube" in body
    bundle = cop.prepare_job_bundle(spec, tmp_path / "stage")
    assert bundle.exists()
    with tarfile.open(bundle, "r:gz") as tf:
        names = set(tf.getnames())
    assert "run_tier2_md.py" in names
    assert "run_cloud_md_r2.py" in names
    assert "controls_v3_unified.json" in names
    assert f"inputs/{cif.name}" in names


def test_l4_and_foreign_vm_isolation_and_g4_first(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    rclone_bin = tmp_path / "rclone"
    rclone_conf = tmp_path / "rclone.conf"
    rclone_bin.write_text("bin")
    rclone_conf.write_text("[gdrive]\n")

    with pytest.raises(ValueError, match="must start with 'pt-'"):
        cop.Option1ColabPool(queue_dir=qdir, slot_prefix="sumo-")

    exec_targets: list[str] = []
    stop_targets: list[str] = []
    alloc_tiers_tried: list[tuple[str, str]] = []

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        if sub == "sessions":
            return SimpleNamespace(
                returncode=0,
                stdout="\n".join([
                    "[sumo-md-1] https://ep1 | Hardware: L4 | Shape: Standard | Variant: GPU | Status: active",
                    "[w15-slot1] https://ep2 | Hardware: A100 | Shape: Standard | Variant: GPU | Status: active",
                    "[pt-md-9] https://ep3 | Hardware: L4 | Shape: Standard | Variant: GPU | Status: active",
                ]) + "\n",
                stderr="",
            )
        if sub == "usage":
            return SimpleNamespace(returncode=0, stdout="Current balance: 1300.00 compute units\n", stderr="")
        if sub == "new":
            sname = cmd[cmd.index("-s") + 1]
            tier = cmd[cmd.index("--gpu") + 1]
            alloc_tiers_tried.append((sname, tier))
            return SimpleNamespace(returncode=1, stdout="", stderr="no backend available")
        if sub == "exec":
            exec_targets.append(cmd[cmd.index("-s") + 1])
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if sub == "stop":
            stop_targets.append(cmd[cmd.index("-s") + 1])
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        raise AssertionError(f"Unexpected cmd: {cmd}")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=2,
        tiers=("G4", "A100"),
        proactive_alloc=True,
        rclone_bin=rclone_bin,
        rclone_conf=rclone_conf,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 1000.0,
    )
    snap = pool.step_once(1000.0)
    assert snap["active_slots"] == []
    assert exec_targets == []
    assert alloc_tiers_tried == [
        ("pt-md-1", "G4"), ("pt-md-1", "A100"), ("pt-md-1", "A100"),
        ("pt-md-2", "G4"), ("pt-md-2", "A100"), ("pt-md-2", "A100"),
    ]
    assert all(tier in ("G4", "A100") for _, tier in alloc_tiers_tried)

    stopped = pool.stop_all()
    assert stopped == []
    assert stop_targets == []
    assert exec_targets == []


def test_g4_cap_no_freeze_a100_highmem_keepalive_and_colab_config(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    cfg_p = tmp_path / "colab_sessions.json"
    rclone_bin = tmp_path / "rclone"
    rclone_conf = tmp_path / "rclone.conf"
    rclone_bin.write_text("bin")
    rclone_conf.write_text("[gdrive]\n")

    seen_cmds: list[list[str]] = []

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        seen_cmds.append(list(cmd))
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        if sub == "sessions":
            return SimpleNamespace(
                returncode=0,
                stdout="[pt-md-1] https://ep1 | Hardware: G4 | Shape: Standard | Variant: GPU | Status: active\n",
                stderr="",
            )
        if sub == "usage":
            return SimpleNamespace(returncode=0, stdout="Current balance: 1300.00 compute units\n", stderr="")
        if sub == "new":
            # Simulate A100 --high-mem unavailable (503) and standard A100 available (or 503);
            # crucially G4 is NOT tried because pt-md-1 already holds 1 G4 (max_g4=1).
            if "--high-mem" in cmd:
                return SimpleNamespace(returncode=1, stdout="", stderr="HTTP 503 backend unavailable")
            return SimpleNamespace(returncode=1, stdout="", stderr="HTTP 503 backend unavailable")
        if sub == "exec":
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        colab_config=cfg_p,
        max_vms=2,
        tiers=("G4", "A100"),
        proactive_alloc=True,
        rclone_bin=rclone_bin,
        rclone_conf=rclone_conf,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 2000.0,
    )
    pool.slots["pt-md-1"].state = "IDLE"
    pool.slots["pt-md-1"].session_name = "pt-md-1"
    pool.slots["pt-md-1"].gpu_tier = "G4"
    pool.slots["pt-md-1"].warm_pt_md = True

    pool.step_once(2000.0)
    assert pool.at_account_cap is False
    new_cmds = [c for c in seen_cmds if "new" in c]
    assert len(new_cmds) == 2
    assert all(c[c.index("--gpu") + 1] == "A100" for c in new_cmds)
    assert "--high-mem" in new_cmds[0] and "--high-mem" not in new_cmds[1]
    assert all(c[c.index("--config") + 1] == str(cfg_p) for c in seen_cmds)
    exec_cmds = [c for c in seen_cmds if "exec" in c]
    assert any("pt-md-1" in c for c in exec_cmds), "IDLE slot must receive kernel keepalive exec"

    ap = cop.build_arg_parser()
    parsed = ap.parse_args(["daemon", "--colab-config", str(cfg_p), "--once"])
    assert parsed.colab_config == cfg_p


def test_async_alloc_single_g4_reservation_no_double_warmup_and_no_rclone_bin_upload(tmp_path: Path) -> None:
    import threading
    import time as _time

    qdir = tmp_path / "queue"
    rclone_bin = tmp_path / "rclone"
    rclone_conf = tmp_path / "rclone.conf"
    rclone_bin.write_bytes(b"0" * 1024)
    rclone_conf.write_text("[gdrive]\n")

    gate = threading.Event()
    alloc_cmds: list[tuple[str, str, bool]] = []
    upload_srcs: list[str] = []
    warmup_execs: list[str] = []

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        if sub == "sessions":
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if sub == "usage":
            return SimpleNamespace(returncode=0, stdout="Current balance: 1300.00 compute units\n", stderr="")
        if sub == "new":
            sname = cmd[cmd.index("-s") + 1]
            tier = cmd[cmd.index("--gpu") + 1]
            hm = "--high-mem" in cmd
            alloc_cmds.append((sname, tier, hm))
            if sname == "pt-md-1" and tier == "G4":
                gate.wait(timeout=2.0)
                return SimpleNamespace(returncode=0, stdout="", stderr="")
            return SimpleNamespace(returncode=1, stdout="", stderr="HTTP 503 backend unavailable")
        if sub == "upload":
            upload_srcs.append(" ".join(cmd))
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if sub == "exec":
            sname = cmd[cmd.index("-s") + 1]
            if input and "pt_warm_md" in input:
                warmup_execs.append(sname)
            if input and "__PT_PROBE__=" in input:
                return SimpleNamespace(returncode=0, stdout='__PT_PROBE__={"gpu_name":"G4","vram_gb":96,"warm_pt_md":false}\n', stderr="")
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=2,
        tiers=("G4", "A100"),
        proactive_alloc=True,
        rclone_bin=rclone_bin,
        rclone_conf=rclone_conf,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: 3000.0,
        async_alloc=True,
    )
    # Tick 1: both pt-md-1 and pt-md-2 submit async futures; ONLY pt-md-1 reserves G4!
    pool.step_once(3000.0)
    _time.sleep(0.05)
    assert pool._in_flight_g4_slot == "pt-md-1"
    assert pool.slots["pt-md-1"].state == "EMPTY"
    assert warmup_execs == []

    # Release pt-md-1 G4 future and wait for futures to complete
    gate.set()
    for fut in list(pool._alloc_futures.values()):
        fut.result(timeout=2.0)

    # Tick 2: main thread applies pt-md-1 G4 result & starts warmup ONCE; no 60MB rclone binary uploaded
    pool.step_once(3010.0)
    assert pool.slots["pt-md-1"].state == "WARMING"
    assert pool.slots["pt-md-1"].gpu_tier == "G4"
    assert warmup_execs == ["pt-md-1"]
    assert all(f"{rclone_bin} " not in s for s in upload_srcs)
    assert upload_srcs == []
    assert ("pt-md-2", "G4", False) not in alloc_cmds
    pool._alloc_executor.shutdown(wait=True)


def test_ensure_tools_and_rclone_zero_colab_upload(tmp_path: Path) -> None:
    qdir = tmp_path / "queue"
    rclone_bin = tmp_path / "rclone"
    rclone_conf = tmp_path / "rclone.conf"
    rclone_bin.write_text("bin")
    rclone_conf.write_text("[gdrive]\ntype = drive\n")
    cop.init_queue_dirs(qdir)

    seen_subs: list[str] = []
    exec_inputs: list[str] = []

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        seen_subs.append(sub)
        if sub == "exec" and input:
            exec_inputs.append(input)
            return SimpleNamespace(returncode=0, stdout="PT_TOOLS_READY\nPT_GD_TOKEN_READY\n", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=1,
        rclone_bin=rclone_bin,
        rclone_conf=rclone_conf,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        async_alloc=False,
    )
    slot = cop.SlotState(slot_name="pt-md-1", session_name="pt-md-1", state="WARMING", tools_uploaded=False)
    pool._ensure_tools_and_rclone(slot)
    assert "upload" not in seen_subs
    assert "exec" in seen_subs
    assert slot.tools_uploaded is True
    assert "PT_TOOLS_READY" in exec_inputs[0] and "PT_GD_TOKEN_READY" in exec_inputs[0]
    assert ".rclone" not in exec_inputs[0]


def test_owned_sessions_isolation(tmp_path: Path) -> None:
    qdir = tmp_path / "q"
    colab_cfg = qdir / "colab_sessions.json"
    qdir.mkdir(parents=True, exist_ok=True)
    colab_cfg.write_text("{}\n", encoding="utf-8")

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        if sub == "sessions":
            return SimpleNamespace(
                returncode=0,
                stdout="[pt-md-99] gpu-l4-foreign | Hardware: L4 | Shape: Standard | Variant: GPU\n",
                stderr="",
            )
        if sub == "usage":
            return SimpleNamespace(returncode=0, stdout="Current balance: 1299.85 compute units\nUsage rate: 2.17/hr\nActive assignments: 1\n", stderr="")
        if sub == "new":
            return SimpleNamespace(returncode=1, stdout="", stderr="pool_shortage")
        raise AssertionError(f"Must never exec/touch foreign session: {cmd}")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        colab_config=colab_cfg,
        max_vms=2,
        proactive_alloc=False,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        async_alloc=False,
    )
    pool.step_once(now_ts=100.0)
    assert all(s.state == "EMPTY" for s in pool.slots.values())
    assert pool.owned_sessions == set()


def test_stage2_3_md_bundle(tmp_path: Path) -> None:
    import tarfile
    cif = tmp_path / "cand.cif"
    cif.write_text("data_test\n", encoding="utf-8")
    spec = cop.build_stage2_3_md_job_spec(
        job_id="s2_test_rep1",
        sys_name="E6MHV8_500__ti_2ns",
        input_cif=cif,
        spec_override={
            "mode": "b2_ti",
            "chemistry": "Lys-Asn",
            "variant": "TI_ASN",
            "lys": ["A", 31],
            "asx": ["B", 7],
            "glu": ["A", 76],
            "glu_var": "GLH",
        },
        replicate=1,
        temp_k=300.0,
        duration_ns=2.0,
        dt_fs=1.0,
        hmr_amu=None,
    )
    assert f"stage/{spec['job_id']}_out" in spec["output_dir"]
    bundle = cop.prepare_job_bundle(spec, tmp_path / "stage")
    with tarfile.open(bundle, "r:gz") as tf:
        names = set(tf.getnames())
        st_job = json.loads(tf.extractfile("stage_job.json").read().decode("utf-8"))
    assert "run_colab_stage_md.py" in names
    assert "run_cloud_md_r2.py" in names
    assert "build_ti_openmm.py" in names
    assert "stage_job.json" in names
    assert "inputs/cand.cif" in names
    assert st_job["spec_override"]["chemistry"] == "Lys-Asn"
    body = cop.build_remote_job_body(spec)
    assert "run_colab_stage_md.py --job-json" in body
    # Verify run_colab_stage_md.py sets spec_override["source"] = "CIF_..." (required by run_cloud_md_r2)
    wrapper_src = (Path(__file__).resolve().parents[1] / "scripts" / "r1_final_sprints" / "run_colab_stage_md.py").read_text(encoding="utf-8")
    assert 'spec_override["source"] = f"CIF_' in wrapper_src


def test_claim_remote_codes_and_cloud_proxy(tmp_path: Path) -> None:
    qdir = tmp_path / "q"
    cmds: list[list[str]] = []

    def fake_runner(cmd: list[str], **_kw: Any) -> SimpleNamespace:
        cmds.append(list(cmd))
        if "already" in str(cmd):
            return SimpleNamespace(returncode=10, stdout="", stderr="")
        if "err" in str(cmd):
            return SimpleNamespace(returncode=255, stdout="", stderr="ssh timeout")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=4,
        proactive_alloc=False,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        async_alloc=False,
    )
    assert pool._claim_remote({"claim_ssh_host": "cloud", "claim_dir": "/d", "claim_run_tag": "ok"}, "acquire") == "acquired"
    assert cmds[-1][:6] == ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "work"]
    assert "ssh -o BatchMode=yes -o ConnectTimeout=10 cloud" in cmds[-1][6]
    assert "/d/ok/.done_ok" in cmds[-1][6]
    assert pool._claim_remote({"claim_ssh_host": "work", "claim_dir": "/d", "claim_run_tag": "already"}, "acquire") == "already_done_or_claimed"
    assert pool._claim_remote({"claim_ssh_host": "work", "claim_dir": "/d", "claim_run_tag": "err"}, "acquire") == "ssh_error"


def test_keepalive_2nd_kernel_and_cap_reset(tmp_path: Path) -> None:
    qdir = tmp_path / "q"
    colab_cfg = qdir / "colab_sessions.json"
    qdir.mkdir(parents=True, exist_ok=True)
    colab_cfg.write_text(
        json.dumps({
            "sessions": {
                "pt-md-1": {
                    "url": "https://colab.example/ep1",
                    "token": "tok1",
                    "kernel_id": "primary-k1",
                    "session_id": "primary-s1",
                }
            }
        }),
        encoding="utf-8",
    )

    spawned: list[list[str]] = []

    class FakeProc:
        def __init__(self, pid: int) -> None:
            self.pid = pid
            self.terminated = False

        def poll(self) -> int | None:
            return 0 if self.terminated else None

        def terminate(self) -> None:
            self.terminated = True

        def wait(self, timeout: float | None = None) -> int:
            return 0

        def kill(self) -> None:
            self.terminated = True

    procs: list[FakeProc] = []

    def fake_popen(cmd: list[str], **_kw: Any) -> FakeProc:
        spawned.append(list(cmd))
        p = FakeProc(1000 + len(procs))
        procs.append(p)
        return p

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        colab_config=colab_cfg,
        max_vms=2,
        proactive_alloc=False,
        runner=lambda *_a, **_kw: SimpleNamespace(returncode=0, stdout="", stderr=""),
        popen_fn=fake_popen,
        sleep_fn=lambda _s: None,
        async_alloc=False,
    )
    slot = pool.slots["pt-md-1"]
    slot.state = "WARMING"
    slot.session_name = "pt-md-1"
    pool._ensure_keepalive(slot, 100.0)
    assert len(spawned) == 1
    assert "--timeout" in spawned[0] and "0" in spawned[0]
    ka_cfg = json.loads((qdir / "keepalive_pt-md-1.json").read_text(encoding="utf-8"))
    assert ka_cfg["sessions"]["pt-md-1"]["kernel_id"] is None
    assert ka_cfg["sessions"]["pt-md-1"]["session_id"] is None

    # No respawn before 2700s
    pool._ensure_keepalive(slot, 2000.0)
    assert len(spawned) == 1

    # Rotate at >= 2700s
    pool._ensure_keepalive(slot, 2801.0)
    assert procs[0].terminated is True
    assert len(spawned) == 2

    # Dead slot stops keepalive & clears at_account_cap
    pool.at_account_cap = True
    pool.account_cap_reprobe_at = 9999.0
    pool._handle_dead_slot(slot, "session_missing", 2900.0)
    assert procs[1].terminated is True
    assert pool.at_account_cap is False
    assert pool.account_cap_reprobe_at == 0.0


def test_warmup_body_zero_rclone_uses_drive_rest() -> None:
    import base64
    body = cop.build_remote_pt_warmup_body(gdrive_cache_remote="gdrive:af3_colab_cache")
    b64_part = body.split("base64.b64decode(", 1)[1].split(")", 1)[0]
    decoded = base64.b64decode(eval(b64_part)).decode("utf-8")
    assert "googleapis.com/drive/v3/files" in decoded
    assert "/tmp/.gd_cache_token.json" in decoded
    assert "'-C', '/'" in decoded
    assert "rclone" not in decoded


def test_maybe_pop_window_dedupe_and_zero_colab_ssh(tmp_path: Path) -> None:
    qdir = tmp_path / "q"
    popped: list[list[str]] = []

    def fake_popen(cmd: list[str], **_kw: Any) -> SimpleNamespace:
        popped.append(list(cmd))
        return SimpleNamespace(pid=999, poll=lambda: None, terminate=lambda: None, wait=lambda **_k: 0)

    # Default pop_windows=False never pops gnome-terminal on <WORKSTATION>
    pool_no_pop = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=2,
        proactive_alloc=False,
        runner=lambda *_a, **_kw: SimpleNamespace(returncode=0, stdout="", stderr=""),
        popen_fn=fake_popen,
        sleep_fn=lambda _s: None,
        async_alloc=False,
    )
    assert pool_no_pop.pop_windows is False
    s0 = pool_no_pop.slots["pt-md-1"]
    s0.state = "RUNNING"
    s0.session_name = "pt-md-1"
    s0.gpu_tier = "L4"
    pool_no_pop._maybe_pop_window(s0)
    assert popped == []
    assert s0.window_popped is False

    # Opt-in pop_windows=True dedupes & never uses colab ssh
    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=2,
        proactive_alloc=False,
        runner=lambda *_a, **_kw: SimpleNamespace(returncode=0, stdout="", stderr=""),
        popen_fn=fake_popen,
        sleep_fn=lambda _s: None,
        async_alloc=False,
        pop_windows=True,
    )
    slot = pool.slots["pt-md-1"]
    slot.state = "RUNNING"
    slot.session_name = "pt-md-1"
    slot.gpu_tier = "L4"
    pool._maybe_pop_window(slot)
    pool._maybe_pop_window(slot)
    assert len(popped) == 1
    assert "<WORKSTATION>" in popped[0]
    assert "colab ssh" not in " ".join(popped[0])
    assert "pgrep -f" in popped[0][-1]
    import base64
    (qdir / "pool_status.json").write_text(json.dumps({"active_slots": [{"slot_name": "pt-md-1", "current_job_id": "j1"}]}))
    (qdir / "logs" / "j1.log").write_text("STEP_OK_LINE\n")
    b64_raw = popped[0][-1].split("base64.b64decode(", 1)[1].split(")", 1)[0]
    b64 = "".join(c for c in b64_raw if c.isalnum() or c in "+/=")
    src = base64.b64decode(b64).decode("utf-8").split("while True:", 1)[0] + "\ntick()\n"
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(src, {})
    assert "STEP_OK_LINE" in buf.getvalue()
    pool._handle_dead_slot(slot, "lost", 100.0)
    assert slot.window_popped is False


def test_account_cap_60s_reprobe_anchored_to_reap_clock_and_usage_drop_clears(tmp_path: Path) -> None:
    from concurrent.futures import Future

    qdir = tmp_path / "q"
    now = [1000.0]
    usage_assignments = [3]
    new_calls: list[str] = []

    def fake_runner(
        cmd: list[str],
        *,
        input: str | None = None,
        text: bool = True,
        capture_output: bool = True,
        timeout: float | None = None,
        env: dict[str, str] | None = None,
    ) -> SimpleNamespace:
        sub = next((tok for tok in cmd[1:] if tok in ("sessions", "usage", "new", "upload", "download", "exec", "stop")), cmd[1])
        if sub == "sessions":
            # Advance clock during step_once to simulate slow remote calls before reap
            now[0] += 12.0
            return SimpleNamespace(
                returncode=0,
                stdout="[pt-md-1] https://ep1 | Hardware: L4 | Shape: Standard | Variant: GPU | Status: active\n",
                stderr="",
            )
        if sub == "usage":
            return SimpleNamespace(
                returncode=0,
                stdout=f"Current balance: 1296.66 compute units\nUsage rate: 3.25/hr\nActive assignments: {usage_assignments[0]}\n",
                stderr="",
            )
        if sub == "new":
            new_calls.append(cmd[cmd.index("-s") + 1])
            return SimpleNamespace(
                returncode=1,
                stdout="",
                stderr="[colab] Allocation refused (precondition failed). Too many active sessions.",
            )
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    pool = cop.Option1ColabPool(
        queue_dir=qdir,
        max_vms=3,
        tiers=("L4",),
        proactive_alloc=True,
        runner=fake_runner,
        sleep_fn=lambda _s: None,
        clock_fn=lambda: now[0],
        async_alloc=True,
    )
    pool.slots["pt-md-1"].state = "RUNNING"
    pool.slots["pt-md-1"].session_name = "pt-md-1"
    pool.slots["pt-md-1"].gpu_tier = "L4"
    pool.slots["pt-md-1"].warm_pt_md = True
    pool.slots["pt-md-1"].current_job_id = "j1"
    pool.slots["pt-md-1"].current_job_remote_dir = "/content/pt_jobs/j1"

    # Simulate an async alloc failure future ready to reap at clock=1012.0 (tick started at 1000.0)
    fut: Future[dict[str, Any]] = Future()
    fut.set_result({"ok": False, "tier": None, "high_mem": False, "err_kinds": [("L4", "account_cap")]})
    pool._alloc_futures["pt-md-2"] = fut

    pool.step_once()
    assert pool.at_account_cap is True
    # Cooldown must be 60.0s anchored to reap-time clock (1012.0), NOT 1000.0 and NOT 300.0s
    assert pool.account_cap_reprobe_at == 1072.0
    assert pool.slots["pt-md-2"].next_alloc_retry_ts == 1072.0
    assert pool.last_usage["active_assignments"] == 3
    assert new_calls == []

    # Before 1072.0 (with active_assignments still 3), no reprobe happens
    now[0] = 1040.0
    pool.step_once()
    assert len(pool._alloc_futures) == 0

    # When active_assignments drops 3 -> 2, account_cap and retry timers clear immediately on the same tick
    usage_assignments[0] = 2
    now[0] = 1055.0
    pool.step_once()
    assert pool.at_account_cap is False
    assert pool.account_cap_reprobe_at == 0.0
    assert pool.slots["pt-md-2"].next_alloc_retry_ts == 0.0
    assert "pt-md-2" in pool._alloc_futures
    if pool._alloc_executor is not None:
        pool._alloc_executor.shutdown(wait=True)
