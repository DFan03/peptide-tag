#!/usr/bin/env python3
"""Unit tests for canonical (catcher_aa, tag_aa) finalist deduplication and no-exit-cone-block."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
from unittest.mock import patch

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
BURST_DIR = SCRIPTS_DIR / "burst"
for _p in (str(SCRIPTS_DIR), str(BURST_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import finalist_aa_dedup as dedup_mod  # noqa: E402
import finalist_auto_deliver_and_alarm as alarm_mod  # noqa: E402


def _make_unique_pair(idx: int) -> tuple[str, str]:
    aa_alphabet = "ACDEFGHIKLMNPQRSTVWY".replace("C", "")
    # Distinct deterministic 104-aa catcher and 14-aa tag per index
    base_c = (aa_alphabet * 6)[:104]
    base_t = (aa_alphabet * 2)[:14]
    mut_c = aa_alphabet[(idx + 1) % len(aa_alphabet)]
    mut_t = aa_alphabet[(idx + 3) % len(aa_alphabet)]
    return f"{base_c[:idx]}{mut_c}{base_c[idx+1:]}", f"{base_t[:idx % 14]}{mut_t}{base_t[(idx % 14)+1:]}"


def _build_11_fixture() -> list[dict]:
    c1, t1 = _make_unique_pair(1)
    c2, t2 = _make_unique_pair(2)
    c3, t3 = _make_unique_pair(3)
    c4, t4 = _make_unique_pair(4)
    c5, t5 = _make_unique_pair(5)
    c6, t6 = _make_unique_pair(6)
    c7, t7 = _make_unique_pair(7)
    c8, t8 = _make_unique_pair(8)
    c11, t11 = _make_unique_pair(11)
    return [
        {"catcher_id": "B0__w12a_armB_spy003_csec_helix_L106_100_w12a_1", "name": "L106_100_w12a_1", "order_lock_recommended": True, "catcher_aa": c1, "tag_aa": t1, "exit_cone_deg": 72.1},
        {"catcher_id": "L104_216_M23L_T5V_tL14Q_sib_3", "name": "T5V_tL14Q_sib_3", "order_lock_recommended": True, "catcher_aa": c2, "tag_aa": t2, "exit_cone_deg": 54.6},
        {"catcher_id": "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_195_generated_prep_w12a_12", "name": "L104_195_w12a_12", "order_lock_recommended": True, "catcher_aa": c3, "tag_aa": t3, "exit_cone_deg": 58.2},
        {"catcher_id": "L104_283_w11d_18", "name": "L104_283_w11d_18", "order_lock_recommended": True, "catcher_aa": c4, "tag_aa": t4, "exit_cone_deg": 66.0},
        {"catcher_id": "B1__w12a_armB_spy003_csec_helix_L98_60_w12a_2", "name": "L98_60_w12a_2", "order_lock_recommended": True, "catcher_aa": c5, "tag_aa": t5, "exit_cone_deg": 61.5},
        {"catcher_id": "w10c_L104_61_sib_15", "name": "w10c_L104_61_sib_15", "order_lock_recommended": True, "catcher_aa": c6, "tag_aa": t6, "exit_cone_deg": 69.0},
        {"catcher_id": "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_195_generated_prep_w12a_9", "name": "L104_195_w12a_9", "order_lock_recommended": True, "catcher_aa": c7, "tag_aa": t7, "exit_cone_deg": 63.4},
        {"catcher_id": "out_L108_gpu2_b24_inference_samples_w10_backfill_L108_428_generated_prep_w12a_5", "name": "L108_428_w12a_5", "order_lock_recommended": True, "catcher_aa": c8, "tag_aa": t8, "exit_cone_deg": 54.6},
        # #09 == #07 (different cid, whitespace/case variation)
        {"catcher_id": "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_51_generated_prep_w12a_9", "name": "L104_51_w12a_9", "order_lock_recommended": True, "catcher_aa": f"  {c7.lower()}\n", "tag_aa": f"\t{t7.lower()}  ", "exit_cone_deg": 70.0},
        # #10 == #03 (different cid)
        {"catcher_id": "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_51_generated_prep_w12a_12", "name": "L104_51_w12a_12", "order_lock_recommended": True, "catcher_aa": c3, "tag_aa": t3, "exit_cone_deg": 70.0},
        # #11 unique, low exit cone must NOT be blocked
        {"catcher_id": "out_L104_gpu0_b5_inference_samples_w10_backfill_L104_65_generated_prep_w12a_2", "name": "L104_65_w12a_2", "order_lock_recommended": True, "catcher_aa": c11, "tag_aa": t11, "exit_cone_deg": 54.6},
    ]


def test_dedup_catches_09_eq_07_and_10_eq_03_and_preserves_raw_rows() -> None:
    rows = _build_11_fixture()
    res = dedup_mod.annotate_aa_duplicates(rows, allow_cif_parse=False)
    assert res["n_total"] == 11
    assert res["n_unique"] == 9
    assert res["n_duplicates"] == 2
    assert len(res["candidates"]) == 11

    by_cid = {r["catcher_id"]: r for r in res["candidates"]}
    cid_03 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_195_generated_prep_w12a_12"
    cid_07 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_195_generated_prep_w12a_9"
    cid_09 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_51_generated_prep_w12a_9"
    cid_10 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_51_generated_prep_w12a_12"

    assert by_cid[cid_09]["is_aa_duplicate_of"] == cid_07
    assert by_cid[cid_10]["is_aa_duplicate_of"] == cid_03
    assert res["duplicate_map"] == {cid_09: cid_07, cid_10: cid_03}

    # Verify all 9 unique finalists (#01..#08, #11) are NOT suppressed
    for cid in res["unique_cids"]:
        assert by_cid[cid]["is_aa_duplicate_of"] is None
    assert "L104_216_M23L_T5V_tL14Q_sib_3" in res["unique_cids"]
    assert "out_L104_gpu0_b5_inference_samples_w10_backfill_L104_65_generated_prep_w12a_2" in res["unique_cids"]


def test_missing_sequences_never_collapse_as_duplicates() -> None:
    rows = [
        {"catcher_id": "missing_a", "name": "missing_a"},
        {"catcher_id": "missing_b", "name": "missing_b"},
    ]
    res = dedup_mod.annotate_aa_duplicates(rows, allow_cif_parse=False)
    assert res["n_unique"] == 2
    assert res["n_duplicates"] == 0
    assert res["missing_seq_cids"] == ["missing_a", "missing_b"]
    assert all(r["is_aa_duplicate_of"] is None for r in res["candidates"])


def test_low_exit_cone_is_not_blocked_in_dedup() -> None:
    c1, t1 = _make_unique_pair(1)
    rows = [
        {"catcher_id": "low_cone_fin", "name": "low_cone_fin", "catcher_aa": c1, "tag_aa": t1, "exit_cone_deg": 54.6},
    ]
    res = dedup_mod.annotate_aa_duplicates(rows, allow_cif_parse=False)
    assert res["n_unique"] == 1
    assert res["candidates"][0]["is_aa_duplicate_of"] is None
    assert res["candidates"][0]["exit_cone_deg"] == pytest.approx(54.6)


def test_alarm_daemon_skips_aa_dups_and_allows_low_exit_cone(tmp_path: Path) -> None:
    rows = _build_11_fixture()
    # Pre-seed #01..#08 as already delivered; leave #09 (dup of #07), #10 (dup of #03), and #11 (unique, exit_cone=54.6)
    delivered = {
        r["catcher_id"]: {
            "short_name": r["name"],
            "catcher_aa": r["catcher_aa"],
            "tag_aa": r["tag_aa"],
            "alarm_sent": True,
        }
        for r in rows[:8]
    }
    state = {
        "version": "1.0",
        "updated_utc": "2026-12-22T00:00:00Z",
        "delivered_cids": delivered,
        "aa_duplicates": {},
        "built_pending_alarm": {},
        "attempts": {},
    }
    args = argparse.Namespace(
        work_host="work",
        order_json_remote="/fake/order_ready.json",
        remote_builder="/fake/builder.py",
        remote_out_base="/fake/out",
        state_path=str(tmp_path / "state.json"),
        log_path=str(tmp_path / "deliver.log"),
        build_timeout_sec=60,
        max_attempts=3,
        retry_backoff_sec=60,
        only_cid=None,
        no_alarm=False,
    )

    built_cids: list[str] = []
    symlink_calls: list[tuple[str, int]] = []
    alarm_calls: list[tuple[str, int]] = []

    def fake_build(_host, _builder, _out_base, cid, _timeout):
        built_cids.append(cid)
        return {
            "cid": cid,
            "short_name": "L104_65_w12a_2",
            "out_dir_work": f"/work/{cid}",
            "out_dir_df_vmlinux": f"/df/{cid}/",
            "af3_size_mb": 9.9,
            "md_size_mb": 5.8,
            "md_trajs_file_count": 12,
            "md_frame_consistency_pass": True,
            "stage2_logit": 0.78,
            "af3_verify_pass": True,
            "md_verify_pass": True,
            "af3_mbp_sfgfp_hits": 0,
            "apo_all_1chain": True,
        }

    def fake_symlink(_host, _out_base, cid, rank):
        symlink_calls.append((cid, rank))
        return f"deliverables/pymol/fin/{rank:02d}_L104_65_w12a_2"

    def fake_alarm(res, total_unique):
        alarm_calls.append((res["cid"], total_unique))
        return 0, ""

    with (
        patch.object(alarm_mod, "fetch_order_ready", return_value={"candidates": rows}),
        patch.object(alarm_mod, "build_review_pack_remote", side_effect=fake_build),
        patch.object(alarm_mod, "create_fin_symlink_remote", side_effect=fake_symlink),
        patch.object(alarm_mod, "ring_vmlinux_alarm", side_effect=fake_alarm),
    ):
        acted, failed = alarm_mod.process_once(args, state)

    assert failed == 0
    assert acted == 1
    cid_11 = "out_L104_gpu0_b5_inference_samples_w10_backfill_L104_65_generated_prep_w12a_2"
    cid_09 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_51_generated_prep_w12a_9"
    cid_10 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_51_generated_prep_w12a_12"
    cid_07 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_195_generated_prep_w12a_9"
    cid_03 = "out_L104_gpu4_b1_inference_samples_w10_backfill_L104_195_generated_prep_w12a_12"

    # Only unique #11 (even with exit_cone=54.6) is built and alarmed, as unique rank #9/9
    assert built_cids == [cid_11]
    assert symlink_calls == [(cid_11, 9)]
    assert alarm_calls == [(cid_11, 9)]
    # #09 and #10 are recorded as aa_duplicate_of without touching built/alarm lists
    assert state["aa_duplicates"][cid_09]["aa_duplicate_of"] == cid_07
    assert state["aa_duplicates"][cid_10]["aa_duplicate_of"] == cid_03
