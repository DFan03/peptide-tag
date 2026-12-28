from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

AGENT_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / ".agents" / "scripts"
if str(AGENT_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(AGENT_SCRIPTS_DIR))

import post_compact_guard as guard  # noqa: E402

MAIN_ID = "main-conv-0001"
WORKER_ID = "worker-conv-0002"
WATCHER_CMD = (
    "python3 scripts/watch_fleet_events.py --poll-s 60 --stall-s 300 "
    "--hosts work cloud --check-colab --state-file runs/watch_fleet_state.json"
)


def _setup_env(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    *,
    active_campaign: bool = True,
    peak_used: int = 200_000,
    used: int = 200_000,
    window: int = 1_000_000,
    watcher_running: bool = False,
) -> Path:
    resume_path = tmp_path / "resume_state.json"
    resume_path.write_text(
        json.dumps(
            {
                "active_campaign": active_campaign,
                "main_conversation_id": MAIN_ID,
                "watcher_cmd": WATCHER_CMD,
                "required_swarm_roles": ["scientist", "auditor", "coder-gpu", "researcher"],
            }
        ),
        encoding="utf-8",
    )
    state_dir = tmp_path / "cache"
    state_dir.mkdir(parents=True, exist_ok=True)
    if peak_used > 0:
        (state_dir / f"{MAIN_ID}.json").write_text(
            json.dumps({"peak_used": peak_used}),
            encoding="utf-8",
        )

    monkeypatch.setattr(guard, "RESUME_PATH", resume_path)
    monkeypatch.setattr(guard, "STATE_DIR", state_dir)
    monkeypatch.setattr(guard, "context_usage", lambda _conv: (used, window))

    def fake_run(cmd, *args, **kwargs):
        if cmd[:2] == ["pgrep", "-af"]:
            if watcher_running:
                return SimpleNamespace(
                    returncode=0,
                    stdout=f"99999 {WATCHER_CMD}\n",
                )
            return SimpleNamespace(returncode=1, stdout="")
        raise AssertionError(f"Unexpected subprocess.run call: {cmd}")

    monkeypatch.setattr(guard.subprocess, "run", fake_run)
    return state_dir


def _pre_tool(conv: str, name: str, args: dict, *, step_idx: int = 10, last_user_input: str = "") -> dict:
    return {
        "hookEventName": "PreToolUse",
        "conversationId": conv,
        "stepIdx": step_idx,
        "lastUserInput": last_user_input,
        "toolCall": {"id": "tool_1", "name": name, "args": args},
    }


def test_1_main_post_compact_denies_write_naming_all_3_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup_env(
        tmp_path,
        monkeypatch,
        active_campaign=True,
        peak_used=200_000,
        used=50_000,  # sharp drop -> triggers /compact detection
        watcher_running=False,
    )
    res = guard.handle(_pre_tool(MAIN_ID, "write_file", {"Path": "/tmp/random.txt", "Content": "x"}))
    assert res["decision"] == "deny"
    reason = res["reason"]
    assert "watch_fleet_events.py" in reason
    assert "swarm status" in reason
    assert "GPU status" in reason
    assert WATCHER_CMD in reason

    # Also verify PreInvocation at invocationNum == 0 injects unignorable systemMessage
    pre_inv = guard.handle(
        {
            "hookEventName": "PreInvocation",
            "conversationId": MAIN_ID,
            "invocationNum": 0,
            "initialNumSteps": 10,
        }
    )
    assert "injectSteps" in pre_inv
    msg = pre_inv["injectSteps"][0]["systemMessage"]["systemMessage"]
    assert "watch_fleet_events.py" in msg
    assert "swarm status" in msg
    assert "GPU status" in msg


def test_2_swarm_worker_never_bricked_in_same_state(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup_env(
        tmp_path,
        monkeypatch,
        active_campaign=True,
        peak_used=200_000,
        used=50_000,
        watcher_running=False,
    )
    res = guard.handle(_pre_tool(WORKER_ID, "write_file", {"Path": "/tmp/worker.txt", "Content": "ok"}))
    assert res == {"decision": "allow"}

    # Even if main_conversation_id weren't matched, /subagents/ transcriptPath must allow
    res_sub = guard.handle(
        {
            "hookEventName": "PreToolUse",
            "conversationId": MAIN_ID,
            "transcriptPath": "<HOME>/.gemini/antigravity-cli/brain/x/subagents/y/transcript.jsonl",
            "toolCall": {"id": "t2", "name": "write_file", "args": {"Path": "/tmp/sub.txt"}},
        }
    )
    assert res_sub == {"decision": "allow"}


def test_3_main_restores_swarm_gpu_and_watcher_unlocks_write_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    alive = {"flag": False}
    state_dir = _setup_env(
        tmp_path,
        monkeypatch,
        active_campaign=True,
        peak_used=200_000,
        used=50_000,  # compact detected on first call
        watcher_running=False,
    )
    monkeypatch.setattr(
        guard.subprocess,
        "run",
        lambda cmd, *a, **kw: SimpleNamespace(
            returncode=0 if alive["flag"] else 1,
            stdout=f"99999 {WATCHER_CMD}\n" if alive["flag"] else "",
        ),
    )

    # First call after compact denies arbitrary write_file
    r0 = guard.handle(
        _pre_tool(MAIN_ID, "write_file", {"Path": "/tmp/random.txt"}, last_user_input="continue")
    )
    assert r0["decision"] == "deny"

    # Recovery calls: swarm(action="status") and run_command("nvidia-smi") are allowed
    r1 = guard.handle(_pre_tool(MAIN_ID, "swarm", {"action": "status"}, last_user_input="continue"))
    assert r1 == {"decision": "allow"}

    r2 = guard.handle(
        _pre_tool(MAIN_ID, "run_command", {"CommandLine": "nvidia-smi"}, last_user_input="continue")
    )
    assert r2 == {"decision": "allow"}

    # Watcher becomes alive
    alive["flag"] = True
    r3 = guard.handle(
        _pre_tool(MAIN_ID, "write_file", {"Path": "/tmp/random.txt"}, last_user_input="continue")
    )
    assert r3 == {"decision": "allow"}

    persisted = json.loads((state_dir / f"{MAIN_ID}.json").read_text(encoding="utf-8"))
    assert persisted["restore_pending"] is False
    assert persisted["swarm_ok"] is True
    assert persisted["gpu_ok"] is True


def test_4_dead_watcher_without_compact_denies_invoke_subagent_until_rearmed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    alive = {"flag": False}
    _setup_env(
        tmp_path,
        monkeypatch,
        active_campaign=True,
        peak_used=100_000,
        used=110_000,  # growing normally, NO compact
        watcher_running=False,
    )
    monkeypatch.setattr(
        guard.subprocess,
        "run",
        lambda cmd, *a, **kw: SimpleNamespace(
            returncode=0 if alive["flag"] else 1,
            stdout=f"99999 {WATCHER_CMD}\n" if alive["flag"] else "",
        ),
    )

    r_deny = guard.handle(_pre_tool(MAIN_ID, "invoke_subagent", {"TypeName": "coder"}))
    assert r_deny["decision"] == "deny"
    assert "watch_fleet_events.py" in r_deny["reason"]
    assert "swarm status" not in r_deny["reason"]

    # Re-arming watcher command itself is allowed
    r_arm = guard.handle(_pre_tool(MAIN_ID, "run_command", {"CommandLine": WATCHER_CMD}))
    assert r_arm == {"decision": "allow"}

    # Once watcher is alive, invoke_subagent is allowed
    alive["flag"] = True
    r_ok = guard.handle(_pre_tool(MAIN_ID, "invoke_subagent", {"TypeName": "coder"}))
    assert r_ok == {"decision": "allow"}


def test_5_inactive_campaign_allows_everything(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup_env(
        tmp_path,
        monkeypatch,
        active_campaign=False,
        peak_used=200_000,
        used=50_000,
        watcher_running=False,
    )
    assert guard.handle(_pre_tool(MAIN_ID, "write_file", {"Path": "/tmp/a.txt"})) == {"decision": "allow"}
    assert guard.handle(_pre_tool(MAIN_ID, "invoke_subagent", {"TypeName": "coder"})) == {"decision": "allow"}
    assert guard.handle({"hookEventName": "PreInvocation", "conversationId": MAIN_ID, "invocationNum": 0}) == {}


def test_6_invalid_json_stdin_fails_open_with_exit_0() -> None:
    script = AGENT_SCRIPTS_DIR / "post_compact_guard.py"
    proc = subprocess.run(
        [sys.executable, str(script)],
        input="{corrupt json!!!",
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )
    assert proc.returncode == 0
    out = json.loads(proc.stdout.strip())
    assert out in ({}, {"decision": "allow"})


def test_7_hardening_manage_task_empty_pgrep_and_session_start_preserve(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _setup_env(
        tmp_path,
        monkeypatch,
        active_campaign=True,
        peak_used=200_000,
        used=50_000,
        watcher_running=False,
    )
    # Empty pgrep stdout even with returncode=0 must return False
    monkeypatch.setattr(
        guard.subprocess,
        "run",
        lambda cmd, *a, **kw: SimpleNamespace(returncode=0, stdout=""),
    )
    assert guard.watcher_alive() is False

    # manage_task and swarm(action="model") are allowed during recovery
    assert guard.handle(_pre_tool(MAIN_ID, "manage_task", {"Action": "list"})) == {"decision": "allow"}
    assert guard.handle(_pre_tool(MAIN_ID, "swarm", {"action": "model", "name": "coder"})) == {"decision": "allow"}

    # SessionStart must NEVER overwrite an existing non-empty main_conversation_id
    guard.handle({"hookEventName": "SessionStart", "conversationId": WORKER_ID})
    resume = json.loads(guard.RESUME_PATH.read_text(encoding="utf-8"))
    assert resume["main_conversation_id"] == MAIN_ID
