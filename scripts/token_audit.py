#!/usr/bin/env python3
"""Token-burn audit for Antigravity (agy) sessions.

Reads the CLI's own per-session trajectory databases and reports what the
project actually spends: model steps, input tokens (new + cache-read), output
tokens, and the peak context each session reached.

Usage:
    python3 scripts/token_audit.py                 # per-day summary
    python3 scripts/token_audit.py --sessions 15   # worst sessions too
    python3 scripts/token_audit.py --json          # machine-readable
"""

from __future__ import annotations

import argparse
import collections
import datetime as dt
import glob
import json
import os
import sqlite3
import sys
from pathlib import Path

DEFAULT_CONV_DIR = Path.home() / ".gemini" / "antigravity-cli" / "conversations"


def _varint(buf: bytes, i: int) -> tuple[int, int]:
    result = 0
    shift = 0
    while True:
        if i >= len(buf):
            raise IndexError("truncated varint")
        byte = buf[i]
        i += 1
        result |= (byte & 0x7F) << shift
        shift += 7
        if not byte & 0x80:
            return result, i


def walk(buf: bytes, depth: int = 0, out: list | None = None, path: tuple = ()) -> list:
    """Yield (field_path, kind, value) for every scalar in a protobuf message."""
    out = [] if out is None else out
    i, n = 0, len(buf)
    while i < n:
        try:
            key, i = _varint(buf, i)
        except IndexError:
            return out
        field, wire = key >> 3, key & 7
        if wire == 0:
            try:
                val, i = _varint(buf, i)
            except IndexError:
                return out
            out.append((path + (field,), "v", val))
        elif wire == 2:
            try:
                length, i = _varint(buf, i)
            except IndexError:
                return out
            if i + length > n:
                return out
            sub, i = buf[i : i + length], i + length
            if depth < 6:
                walk(sub, depth + 1, out, path + (field,))
        elif wire == 5:
            i += 4
        elif wire == 1:
            i += 8
        else:
            return out
    return out


F_PREAMBLE, F_NEW, F_OUT, F_CACHE = 1, 2, 3, 5
CACHE_READ_WEIGHT = float(os.environ.get("AGY_CACHE_WEIGHT", 0.10))
OUTPUT_WEIGHT = float(os.environ.get("AGY_OUTPUT_WEIGHT", 4.0))


def read_session(db_path: Path) -> dict | None:
    """Return token totals for one session database, or None if unreadable."""
    try:
        con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        blobs = [row[0] for row in con.execute("select data from gen_metadata order by idx")]
        con.close()
    except sqlite3.Error:
        return None

    steps = new = cache = out = 0
    peak_ctx = window = 0
    for blob in blobs:
        usage: dict[int, int] = {}
        for path, kind, val in walk(blob):
            if kind != "v":
                continue
            if len(path) == 3 and path[:2] == (1, 4):
                usage[path[2]] = val
            elif path == (1, 9, 10, 1):
                peak_ctx = max(peak_ctx, val)
            elif path == (1, 9, 10, 4):
                window = max(window, val)
        if not usage:
            continue
        steps += 1
        new += usage.get(F_NEW, 0)
        cache += usage.get(F_CACHE, 0)
        out += usage.get(F_OUT, 0)

    if not steps:
        return None
    return {
        "session": db_path.stem,
        "date": dt.date.fromtimestamp(db_path.stat().st_mtime).isoformat(),
        "steps": steps,
        "in_new": new,
        "in_cached": cache,
        "out": out,
        "total": new + cache + out,
        "effective": int(new + cache * CACHE_READ_WEIGHT + out * OUTPUT_WEIGHT),
        "peak_ctx": peak_ctx,
        "window": window,
    }


def collect(conv_dir: Path) -> list[dict]:
    sessions = []
    for path in sorted(glob.glob(str(conv_dir / "*.db"))):
        rec = read_session(Path(path))
        if rec:
            sessions.append(rec)
    return sessions


M = 1_000_000


def report(sessions: list[dict], top: int, as_json: bool) -> int:
    if not sessions:
        print("No readable sessions found. Field offsets may have changed.", file=sys.stderr)
        return 1

    per_day: dict[str, dict] = collections.defaultdict(
        lambda: {"sessions": 0, "steps": 0, "in_new": 0, "in_cached": 0, "out": 0,
                 "effective": 0, "peak_sum": 0, "peak_max": 0}
    )
    for s in sessions:
        d = per_day[s["date"]]
        d["sessions"] += 1
        for k in ("steps", "in_new", "in_cached", "out", "effective"):
            d[k] += s[k]
        d["peak_sum"] += s["peak_ctx"]
        d["peak_max"] = max(d["peak_max"], s["peak_ctx"])

    for d in per_day.values():
        d["total"] = d["in_new"] + d["in_cached"] + d["out"]
        d["avg_peak_ctx"] = d["peak_sum"] // max(d["sessions"], 1)
        d["tokens_per_step"] = d["total"] // max(d["steps"], 1)

    if as_json:
        print(json.dumps({"per_day": per_day, "sessions": sessions}, indent=2, sort_keys=True))
        return 0

    print(f"{'date':12}{'sess':>5}{'steps':>7}{'new_M':>8}{'cached_M':>10}{'out_M':>7}"
          f"{'raw_M':>8}{'EFFECT_M':>10}{'tok/step_k':>12}{'avg_peak_k':>12}")
    for day in sorted(per_day):
        d = per_day[day]
        print(f"{day:12}{d['sessions']:>5}{d['steps']:>7}{d['in_new']/M:>8.2f}{d['in_cached']/M:>10.2f}"
              f"{d['out']/M:>7.2f}{d['total']/M:>8.2f}{d['effective']/M:>10.2f}"
              f"{d['tokens_per_step']/1000:>12.0f}{d['avg_peak_ctx']/1000:>12.0f}")

    grand = sum(d["total"] for d in per_day.values())
    grand_eff = sum(d["effective"] for d in per_day.values())
    out_share = sum(d["out"] for d in per_day.values()) / max(grand, 1)
    print(f"\nTOTAL {grand/M:,.0f}M raw tokens across {len(sessions)} sessions "
          f"= {grand_eff/M:,.0f}M input-equivalent at cache={CACHE_READ_WEIGHT}x, "
          f"output={OUTPUT_WEIGHT}x.")
    print(f"Output is {out_share:.1%} of raw tokens: the spend is context re-fed per step, "
          f"not text produced.")

    heavy = [s for s in sessions if s["steps"] >= 400]
    if heavy:
        share = sum(s["total"] for s in heavy) / max(grand, 1)
        print(f"WARNING: {len(heavy)} session(s) with >=400 steps consumed {share:.0%} of all tokens.")

    if top:
        print(f"\nWorst {top} sessions by total tokens:")
        for s in sorted(sessions, key=lambda r: -r["total"])[:top]:
            cached_share = s["in_cached"] / max(s["in_new"] + s["in_cached"], 1)
            print(f"  {s['date']}  steps={s['steps']:<5} total={s['total']/M:7.2f}M  "
                  f"cache_read={cached_share:4.0%}  peak_ctx={s['peak_ctx']/1000:4.0f}k  {s['session'][:8]}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--conv-dir", type=Path, default=DEFAULT_CONV_DIR, help="agy conversations directory")
    ap.add_argument("--sessions", type=int, default=0, metavar="N", help="also list the N heaviest sessions")
    ap.add_argument("--json", action="store_true", help="emit JSON instead of a table")
    ap.add_argument("--selftest", action="store_true", help="fail if no plausible token data is found")
    args = ap.parse_args()

    if not args.conv_dir.is_dir():
        print(f"conversations directory not found: {args.conv_dir}", file=sys.stderr)
        return 2

    sessions = collect(args.conv_dir)
    if args.selftest:
        total = sum(s["total"] for s in sessions)
        ok = bool(sessions) and total > 0 and all(s["window"] in (0, 512_000) or s["window"] > 1000 for s in sessions)
        print(f"selftest: {len(sessions)} sessions, {total/M:.1f}M tokens -> {'PASS' if ok else 'FAIL'}")
        return 0 if ok else 1

    return report(sessions, args.sessions, args.json)


if __name__ == "__main__":
    sys.exit(main())
