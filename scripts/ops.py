#!/usr/bin/env python3
"""One-call mechanical ops, so no model turn is spent on plumbing.

    python3 scripts/ops.py checkpoint -m "init: scaffold"
    python3 scripts/ops.py sync-git
    python3 scripts/ops.py deliver docs/report.html
    python3 scripts/ops.py sync-server
    python3 scripts/ops.py fetch <run_name> [--summaries]
    python3 scripts/ops.py status

Every subcommand prints exactly what it runs, is safe to re-run, and never
force-pushes. --dry-run shows the plan without doing anything.
"""

from __future__ import annotations

import argparse
import shlex
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
PROJECT_NAME = REPO.name
MAC_HOST = "mac"
MAC_PATH = f"<HOME>/Desktop/{PROJECT_NAME}"
MAC_DEST = f"{MAC_HOST}:{MAC_PATH}"
SERVER_RUNS = f"<DATA_ROOT>/{PROJECT_NAME}/runs"
SSH = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10"]


def run(cmd: list[str], dry: bool, check: bool = True, capture: bool = False) -> subprocess.CompletedProcess:
    print(f"  $ {' '.join(shlex.quote(c) for c in cmd)}", flush=True)
    if dry:
        return subprocess.CompletedProcess(cmd, 0, "", "")
    r = subprocess.run(cmd, cwd=REPO, text=True,
                       capture_output=capture, check=False)
    if capture and r.stdout:
        print(r.stdout.rstrip())
    if check and r.returncode != 0:
        if capture and r.stderr:
            print(r.stderr.rstrip(), file=sys.stderr)
        raise SystemExit(f"FAILED ({r.returncode}): {' '.join(cmd)}")
    return r


def cmd_checkpoint(a) -> int:
    """git add -A + commit, with the handoff budget reported (never blocking)."""
    if not a.message:
        raise SystemExit("checkpoint needs -m/--message")
    budget = REPO / "agents/hydrogen-docs/tools/check_handoff_budget.py"
    if budget.exists():
        run([sys.executable, str(budget), "docs/HANDOFF.md"], a.dry_run, check=False, capture=True)
    st = run(["git", "status", "--porcelain"], a.dry_run, capture=True)
    if not a.dry_run and not (st.stdout or "").strip():
        print("nothing to commit")
        return 0
    run(["git", "add", "-A"], a.dry_run)
    run(["git", "commit", "-m", a.message], a.dry_run)
    if a.push:
        br = run(["git", "rev-parse", "--abbrev-ref", "HEAD"], a.dry_run, capture=True)
        run(["git", "push", "origin", (br.stdout or "main").strip() or "main"], a.dry_run)
    else:
        print("  (not pushed; pass --push, which the project asks you to do only on request)")
    return 0


def cmd_deliver(a) -> int:
    """rsync the given paths to the Mac Desktop copy (ONLY when PI explicitly asks)."""
    missing = [p for p in a.paths if not (REPO / p).exists()]
    if missing:
        raise SystemExit(f"not found: {missing}")
    dest = f"{MAC_DEST}/{a.subdir.strip('/')}/" if a.subdir else f"{MAC_DEST}/"
    if a.subdir:
        run(SSH + [MAC_HOST, f"mkdir -p {shlex.quote(MAC_PATH + '/' + a.subdir.strip('/'))}"],
            a.dry_run, check=False)
    run(["rsync", "-a", "--stats", *a.paths, dest], a.dry_run)
    if a.notify:
        run(SSH + [MAC_HOST, "python3 ~/.gemini/skills/imessage-notify/scripts/imessage.py "
                          + shlex.quote(f"[<WORKSTATION>] delivered ({PROJECT_NAME}): {', '.join(a.paths)}")],
            a.dry_run, check=False)
    return 0


def cmd_sync_server(a) -> int:
    script = REPO / "scripts/sync_to_server.sh"
    if not script.exists():
        raise SystemExit("scripts/sync_to_server.sh missing")
    run(["bash", str(script)], a.dry_run)
    return 0


def cmd_sync_git(a) -> int:
    """Run binary-guarded fast-forward git push via scripts/git_sync.sh."""
    script = REPO / "scripts/git_sync.sh"
    if not script.exists():
        raise SystemExit("scripts/git_sync.sh missing")
    cmd = ["bash", str(script)]
    if a.dry_run:
        cmd.append("--dry-run")
    run(cmd, False)
    return 0


def cmd_fetch(a) -> int:
    """Pull a run directory back from `work` into results/<name>/."""
    local = REPO / "results" / a.run
    run(["mkdir", "-p", str(local)], a.dry_run)
    src = f"work:{SERVER_RUNS}/{a.run}/"
    args = ["rsync", "-a", "--info=stats1"]
    if a.summaries:
        args += ["--include=*/", "--include=*.tsv", "--include=*.json", "--include=*.md",
                 "--include=*.log", "--exclude=*"]
    args += [src, f"{local}/"]
    run(args, a.dry_run)
    return 0


def cmd_status(a) -> int:
    run(["git", "status", "--short", "--branch"], a.dry_run, capture=True, check=False)
    run(["git", "log", "--oneline", "-3"], a.dry_run, capture=True, check=False)
    run(SSH + ["work", f"nvidia-smi --query-gpu=utilization.gpu,memory.used "
                       f"--format=csv,noheader; ls -1 {shlex.quote(SERVER_RUNS)} 2>/dev/null | tail -5"],
        a.dry_run, capture=True, check=False)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="print the plan, change nothing")
    sub = ap.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("checkpoint", help="git add -A + commit (+ --push)")
    c.add_argument("-m", "--message")
    c.add_argument("--push", action="store_true")
    c.set_defaults(fn=cmd_checkpoint)

    d = sub.add_parser("deliver", help="rsync paths to Mac Desktop (only when PI explicitly requests)")
    d.add_argument("paths", nargs="+")
    d.add_argument("--subdir", default="docs")
    d.add_argument("--notify", action="store_true", help="also send an iMessage")
    d.set_defaults(fn=cmd_deliver)

    s = sub.add_parser("sync-server", help="push the repo to work")
    s.set_defaults(fn=cmd_sync_server)

    sg = sub.add_parser("sync-git", aliases=["push"], help="binary-guarded fast-forward push to origin")
    sg.set_defaults(fn=cmd_sync_git)

    f = sub.add_parser("fetch", help="pull a run dir from work into results/")
    f.add_argument("run")
    f.add_argument("--summaries", action="store_true", help="only tsv/json/md/log")
    f.set_defaults(fn=cmd_fetch)

    t = sub.add_parser("status", help="repo + server + GPU in one call")
    t.set_defaults(fn=cmd_status)

    a = ap.parse_args()
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
