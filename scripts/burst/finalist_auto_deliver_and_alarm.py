#!/usr/bin/env python3
"""Zero-token daemon on `<CONTROL_HOST>` that watches for new ORDER-LOCKED v3.1.1 finalists,
builds verified `.pse` + `md_trajs/` review packs on `work`, and rings the verified
`<WORKSTATION>` sound alarm ONLY after reload verification passes.
"""

import argparse
import json
import os
import re
import shlex
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from typing import Dict, List, Optional, Tuple

_SCRIPTS_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, _SCRIPTS_DIR)

from finalist_aa_dedup import annotate_aa_duplicates, canonical_aa_pair


DEFAULT_ORDER_JSON_REMOTE = (
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/order_ready_candidates_v311.json"
)
DEFAULT_REMOTE_BUILDER = (
    "<DATA_ROOT>/protein-design/peptide_tag/scripts/burst/"
    "build_single_finalist_review_pack.py"
)
DEFAULT_REMOTE_OUT_BASE = (
    "<DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/finalists_live_review"
)
DEFAULT_STATE_PATH = (
    "<CONTROL_ROOT>/peptide_tag/runs/finalist_alarm_state.json"
)
DEFAULT_LOG_PATH = (
    "<CONTROL_ROOT>/peptide_tag/runs/finalist_deliveries.log"
)

ALARM_HOST = "<WORKSTATION>"
# Exact PI-verified PipeWire double-chime command on <WORKSTATION> (2026-12-21):
ALARM_SOUND_CMD = (
    'export XDG_RUNTIME_DIR="/run/user/$(id -u)" && '
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga && "
    "sleep 0.25 && "
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga"
)

STOP_REQUESTED = False


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _handle_stop(signum, _frame) -> None:
    global STOP_REQUESTED
    STOP_REQUESTED = True
    print(f"[{_utc_now()}] signal {signum} received, exiting cleanly after current step", flush=True)


def _atomic_write_json(path: str, payload: dict) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    os.replace(tmp, path)


def _append_log(log_path: str, line: str) -> None:
    os.makedirs(os.path.dirname(log_path), exist_ok=True)
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write(f"[{_utc_now()}] {line}\n")


def _run_subprocess_pg(cmd: List[str], timeout_sec: int) -> Tuple[int, str, str]:
    """Run subprocess in its own process group and kill entire group on timeout."""
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        start_new_session=True,
    )
    try:
        stdout, stderr = proc.communicate(timeout=timeout_sec)
        return proc.returncode, stdout, stderr
    except subprocess.TimeoutExpired:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        stdout, stderr = proc.communicate()
        return -9, stdout, f"TIMEOUT after {timeout_sec}s\n{stderr}"


def load_state(state_path: str) -> dict:
    if not os.path.exists(state_path):
        return {
            "version": "1.0",
            "updated_utc": _utc_now(),
            "delivered_cids": {},
            "aa_duplicates": {},
            "built_pending_alarm": {},
            "attempts": {},
        }
    with open(state_path, "r", encoding="utf-8") as fh:
        st = json.load(fh)
    st.setdefault("delivered_cids", {})
    st.setdefault("aa_duplicates", {})
    st.setdefault("built_pending_alarm", {})
    st.setdefault("attempts", {})
    return st


def fetch_order_ready(work_host: str, remote_json: str) -> dict:
    cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", work_host, f"cat {shlex.quote(remote_json)}"]
    rc, out, err = _run_subprocess_pg(cmd, timeout_sec=45)
    if rc != 0:
        raise RuntimeError(f"SSH fetch order_ready failed rc={rc}: {err.strip()}")
    data = json.loads(out)
    if "candidates" not in data or not isinstance(data["candidates"], list):
        raise RuntimeError("Malformed order_ready_candidates_v311.json: missing candidates list")
    return data


def build_review_pack_remote(
    work_host: str,
    remote_builder: str,
    remote_out_base: str,
    cid: str,
    timeout_sec: int,
) -> dict:
    remote_cmd = (
        f"python3 {shlex.quote(remote_builder)} "
        f"--mode all --cid {shlex.quote(cid)} --out-base {shlex.quote(remote_out_base)}"
    )
    cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", work_host, remote_cmd]
    rc, out, err = _run_subprocess_pg(cmd, timeout_sec=timeout_sec)
    if rc != 0:
        tail = (out + "\n" + err).strip()[-1500:]
        raise RuntimeError(f"Remote build failed for {cid} (rc={rc}): {tail}")

    result_line = None
    for line in out.splitlines():
        if line.startswith("RESULT_JSON:"):
            result_line = line[len("RESULT_JSON:") :]
    if result_line is None:
        tail = (out + "\n" + err).strip()[-1000:]
        raise RuntimeError(f"Missing RESULT_JSON marker for {cid}: {tail}")
    res = json.loads(result_line)

    # Fail-closed validation of reload gates
    checks = {
        "cid_match": res.get("cid") == cid,
        "af3_verify_pass": res.get("af3_verify_pass") is True,
        "md_verify_pass": res.get("md_verify_pass") is True,
        "af3_mbp_sfgfp_hits_zero": res.get("af3_mbp_sfgfp_hits") == 0,
        "apo_all_1chain": res.get("apo_all_1chain") is True,
        "md_trajs_present": int(res.get("md_trajs_file_count", 0)) >= 2,
    }
    failed = [k for k, ok in checks.items() if not ok]
    if failed:
        raise RuntimeError(f"Fail-closed gate failure for {cid}: {failed} | res={res}")
    traj_audit = res.get("trajectory_audit") or {}
    if traj_audit and not traj_audit.get("frame_consistency_pass", False):
        print(
            f"[{_utc_now()}] WARN [TRAJECTORY_AUDIT_FAIL] {cid}: "
            f"n_2state={traj_audit.get('n_2state_legs')} "
            f"n_inconsistent={traj_audit.get('n_inconsistent_legs')} "
            f"by_group={traj_audit.get('by_group_saved_frames')}",
            flush=True,
        )
    return res


def _make_short_cid(cid: str) -> str:
    """Strip verbose wave/inference boilerplate from catcher_id for short symlinks."""
    s = re.sub(r"^out_L\d+_gpu\d+_b\d+_inference_samples_w\d+_backfill_", "", cid)
    s = s.replace("_generated_prep_", "_")
    return s


def create_fin_symlink_remote(
    work_host: str,
    remote_out_base: str,
    cid: str,
    rank: int,
) -> str:
    """Create a short relative symlink in deliverables/pymol/fin/<NN>_<short_cid> on work."""
    pymol_dir = os.path.dirname(remote_out_base.rstrip("/"))
    fin_dir = os.path.join(pymol_dir, "fin")
    base_name = os.path.basename(remote_out_base.rstrip("/"))
    link_name = f"{rank:02d}_{_make_short_cid(cid)}"
    target = f"../{base_name}/{cid}"
    remote_cmd = (
        f"mkdir -p {shlex.quote(fin_dir)} && "
        f"ln -sfn {shlex.quote(target)} {shlex.quote(os.path.join(fin_dir, link_name))} && "
        f"ls -L -d {shlex.quote(os.path.join(fin_dir, link_name))}"
    )
    cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", work_host, remote_cmd]
    rc, _out, err = _run_subprocess_pg(cmd, timeout_sec=30)
    if rc != 0:
        raise RuntimeError(f"Failed to create fin symlink {link_name} for {cid}: {err.strip()}")
    return f"deliverables/pymol/fin/{link_name}"


def ring_vmlinux_alarm(res: dict, total_order_ready: int) -> Tuple[int, str]:
    short = res.get("short_name") or res["cid"]
    logit = res.get("stage2_logit")
    logit_s = f"{logit:.2f}" if isinstance(logit, (int, float)) else "n/a"
    vdir = res.get("out_dir_df_vmlinux", "")
    fin_link = res.get("fin_symlink", "")
    loc = f"{fin_link} ({vdir})" if fin_link else vdir
    traj_ok = res.get("md_frame_consistency_pass")
    traj_tag = "traj=OK" if traj_ok is True else ("traj=DEGRADED" if traj_ok is False else "traj=n/a")
    title = f"New ORDER-LOCKED Finalist #{total_order_ready}: {short}"
    body = f"logit={logit_s} | {traj_tag} | AF3+MD .pse & md_trajs READY at {loc}"
    # Verified PipeWire double-chime MUST succeed; desktop notify-send is best-effort.
    remote_cmd = (
        f"{ALARM_SOUND_CMD} && "
        f'(export DBUS_SESSION_BUS_ADDRESS="unix:path=/run/user/$(id -u)/bus"; '
        f"command -v notify-send >/dev/null 2>&1 && "
        f"notify-send -u critical {shlex.quote(title)} {shlex.quote(body)} >/dev/null 2>&1 || true)"
    )
    cmd = [
        "ssh",
        "-o",
        "BatchMode=yes",
        "-o",
        "ConnectTimeout=10",
        ALARM_HOST,
        remote_cmd,
    ]
    rc, _out, err = _run_subprocess_pg(cmd, timeout_sec=30)
    return rc, err.strip()


def process_once(args, state: dict) -> Tuple[int, int]:
    """Process any new unique ORDER-LOCKED finalists once. Returns (acted, failed).

    Canonical (catcher_aa, tag_aa) duplicates are recorded in state['aa_duplicates']
    without building duplicate fin/ packs or ringing the <WORKSTATION> alarm.
    `exit_cone` / `exit_cone_deg` is strictly informational (never blocks delivery).
    """
    data = fetch_order_ready(args.work_host, args.order_json_remote)
    raw_cands = [c for c in data["candidates"] if c.get("order_lock_recommended") is True]
    dedup = annotate_aa_duplicates(raw_cands, allow_cif_parse=False)
    cands = dedup["candidates"]

    # Seed seen canonical AA pairs from already-delivered state entries too,
    # defending against out-of-band reordering of order_ready_candidates_v311.json.
    first_delivered_by_aa: Dict[Tuple[str, str], str] = {}
    for d_cid, d_info in state["delivered_cids"].items():
        if isinstance(d_info, dict) and not d_info.get("aa_duplicate_of"):
            pair = canonical_aa_pair(d_info.get("catcher_aa"), d_info.get("tag_aa"))
            if pair is not None and pair not in first_delivered_by_aa:
                first_delivered_by_aa[pair] = d_cid

    unique_rank = 0
    total_unique_locked = 0
    for c in cands:
        cid_c = c.get("catcher_id")
        if not cid_c:
            continue
        raw_dup = c.get("is_aa_duplicate_of")
        pair_c = canonical_aa_pair(c.get("catcher_aa"), c.get("tag_aa"))
        if not raw_dup and pair_c is not None and pair_c in first_delivered_by_aa and first_delivered_by_aa[pair_c] != cid_c:
            c["is_aa_duplicate_of"] = first_delivered_by_aa[pair_c]
        if not c.get("is_aa_duplicate_of"):
            total_unique_locked += 1

    acted = 0
    failed = 0

    for cand in cands:
        if STOP_REQUESTED:
            break
        cid = cand.get("catcher_id")
        if not cid:
            continue
        dup_of = cand.get("is_aa_duplicate_of")
        if dup_of:
            if not args.only_cid and cid not in state["aa_duplicates"]:
                state["aa_duplicates"][cid] = {
                    "aa_duplicate_of": dup_of,
                    "short_name": cand.get("name") or cid,
                    "recorded_utc": _utc_now(),
                }
                state["updated_utc"] = _utc_now()
                _atomic_write_json(args.state_path, state)
                msg = f"SKIP_AA_DUPLICATE {cid} == {dup_of} (no fin/ build, no alarm)"
                print(f"[{_utc_now()}] {msg}", flush=True)
                _append_log(args.log_path, msg)
            continue

        unique_rank += 1
        idx = unique_rank
        pair = canonical_aa_pair(cand.get("catcher_aa"), cand.get("tag_aa"))
        if pair is not None and pair not in first_delivered_by_aa:
            first_delivered_by_aa[pair] = cid

        if args.only_cid and cid != args.only_cid:
            continue
        if not args.only_cid and cid in state["delivered_cids"]:
            continue

        now_ts = time.time()
        att = state["attempts"].get(cid, {"count": 0, "last_ts": 0.0, "last_error": ""})
        if not args.only_cid:
            if att["count"] >= args.max_attempts:
                continue
            if att["count"] > 0 and (now_ts - float(att["last_ts"])) < args.retry_backoff_sec:
                continue

        acted += 1
        pending = state["built_pending_alarm"].get(cid)
        if pending is None or args.only_cid:
            print(f"[{_utc_now()}] New unique finalist #{idx}/{total_unique_locked}: {cid} -> building on {args.work_host}", flush=True)
            try:
                res = build_review_pack_remote(
                    args.work_host,
                    args.remote_builder,
                    args.remote_out_base,
                    cid,
                    args.build_timeout_sec,
                )
                res["fin_symlink"] = create_fin_symlink_remote(
                    args.work_host,
                    args.remote_out_base,
                    cid,
                    idx,
                )
            except Exception as exc:
                msg = f"BUILD_FAIL {cid} (attempt {att['count']+1}/{args.max_attempts}): {exc}"
                print(f"[{_utc_now()}] {msg}", flush=True)
                _append_log(args.log_path, msg)
                failed += 1
                if not args.only_cid:
                    state["attempts"][cid] = {
                        "count": att["count"] + 1,
                        "last_ts": now_ts,
                        "last_error": str(exc)[:600],
                    }
                    state["updated_utc"] = _utc_now()
                    _atomic_write_json(args.state_path, state)
                continue

            if args.no_alarm:
                msg = (
                    f"DRY_TEST_OK {cid} | af3={res['af3_size_mb']:.2f}MB "
                    f"md={res['md_size_mb']:.2f}MB trajs={res['md_trajs_file_count']} "
                    f"apo_1chain={res['apo_all_1chain']} | dir={res['out_dir_df_vmlinux']}"
                )
                print(f"[{_utc_now()}] {msg}", flush=True)
                print("RESULT_JSON:" + json.dumps(res), flush=True)
                _append_log(args.log_path, msg)
                continue

            state["built_pending_alarm"][cid] = res
            state["updated_utc"] = _utc_now()
            _atomic_write_json(args.state_path, state)
        else:
            res = pending

        if args.no_alarm:
            continue

        rc, err = ring_vmlinux_alarm(res, total_unique_locked)
        if rc != 0:
            msg = (
                f"ALARM_FAIL {cid} (built_ok=True, attempt {att['count']+1}/{args.max_attempts}): "
                f"rc={rc} err={err}"
            )
            print(f"[{_utc_now()}] {msg}", flush=True)
            _append_log(args.log_path, msg)
            failed += 1
            state["attempts"][cid] = {
                "count": att["count"] + 1,
                "last_ts": now_ts,
                "last_error": msg[:600],
            }
            state["updated_utc"] = _utc_now()
            _atomic_write_json(args.state_path, state)
            continue

        state["built_pending_alarm"].pop(cid, None)
        state["attempts"].pop(cid, None)
        delivered_entry = {
            "delivered_utc": _utc_now(),
            "short_name": res.get("short_name", cid),
            "order_rank_seen": idx,
            "out_dir_work": res["out_dir_work"],
            "out_dir_df_vmlinux": res["out_dir_df_vmlinux"],
            "fin_symlink": res.get("fin_symlink", ""),
            "af3_size_mb": res["af3_size_mb"],
            "md_size_mb": res["md_size_mb"],
            "md_trajs_file_count": res["md_trajs_file_count"],
            "md_frame_consistency_pass": res.get("md_frame_consistency_pass"),
            "stage2_logit": res.get("stage2_logit"),
            "alarm_sent": True,
            "alarm_host": ALARM_HOST,
        }
        if pair is not None:
            delivered_entry["catcher_aa"] = pair[0]
            delivered_entry["tag_aa"] = pair[1]
        state["delivered_cids"][cid] = delivered_entry
        state["updated_utc"] = _utc_now()
        _atomic_write_json(args.state_path, state)

        fin_link = res.get("fin_symlink", "")
        msg = (
            f"DELIVERED+ALARMED #{idx} {res.get('short_name', cid)} ({cid}) | "
            f"af3={res['af3_size_mb']:.2f}MB md={res['md_size_mb']:.2f}MB "
            f"trajs={res['md_trajs_file_count']} logit={res.get('stage2_logit')} | "
            f"{fin_link} | {res['out_dir_df_vmlinux']}"
        )
        print(f"[{_utc_now()}] {msg}", flush=True)
        _append_log(args.log_path, msg)

    return acted, failed


def parse_args():
    p = argparse.ArgumentParser(
        description="Auto-build .pse + md_trajs on work and ring <WORKSTATION> alarm for new finalists."
    )
    p.add_argument("--work-host", default="work")
    p.add_argument("--order-json-remote", default=DEFAULT_ORDER_JSON_REMOTE)
    p.add_argument("--remote-builder", default=DEFAULT_REMOTE_BUILDER)
    p.add_argument("--remote-out-base", default=DEFAULT_REMOTE_OUT_BASE)
    p.add_argument("--state-path", default=DEFAULT_STATE_PATH)
    p.add_argument("--log-path", default=DEFAULT_LOG_PATH)
    p.add_argument("--poll-sec", type=int, default=60)
    p.add_argument("--build-timeout-sec", type=int, default=600)
    p.add_argument("--max-attempts", type=int, default=3)
    p.add_argument("--retry-backoff-sec", type=int, default=300)
    p.add_argument("--once", action="store_true")
    p.add_argument("--only-cid", default=None)
    p.add_argument("--no-alarm", action="store_true")
    return p.parse_args()


def main() -> int:
    signal.signal(signal.SIGTERM, _handle_stop)
    signal.signal(signal.SIGINT, _handle_stop)
    args = parse_args()

    state = load_state(args.state_path)
    print(
        f"[{_utc_now()}] finalist_auto_deliver_and_alarm starting "
        f"(poll={args.poll_sec}s once={args.once} no_alarm={args.no_alarm} "
        f"only_cid={args.only_cid} already_delivered={len(state['delivered_cids'])})",
        flush=True,
    )

    if args.once:
        _acted, failed = process_once(args, state)
        return 1 if failed > 0 else 0

    while not STOP_REQUESTED:
        try:
            process_once(args, state)
        except Exception as exc:
            msg = f"POLL_ERROR: {exc}"
            print(f"[{_utc_now()}] {msg}", flush=True)
            _append_log(args.log_path, msg)
        for _ in range(args.poll_sec):
            if STOP_REQUESTED:
                break
            time.sleep(1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
