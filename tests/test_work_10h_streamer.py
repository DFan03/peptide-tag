#!/usr/bin/env python3
"""Unit tests for work_10h_streamer.py and work0_rfd4_feeder.py."""
from __future__ import annotations

import json
from pathlib import Path
import sys

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_BURST = REPO_ROOT / "scripts" / "burst"
if str(SCRIPTS_BURST) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_BURST))

from work0_rfd4_feeder import should_stop_rfd4_for_budget
from work_10h_streamer import ParentLedger, find_tier1b_sel1_backbones, should_stop_for_budget
from work_per_bb_streamer_to_cloud2 import ca_coord_hash, deduplicate_queue_by_ca_hash


def _write_min_pdb(path: Path, shift_x: float = 0.0) -> None:
    lines = [
        f"ATOM      1  CA  LYS A   1    {1.0 + shift_x:8.3f}   2.000   3.000  1.00 20.00           C",
        f"ATOM      2  CA  GLU A   2    {4.0 + shift_x:8.3f}   5.000   6.000  1.00 20.00           C",
        f"ATOM      3  CA  ASP B   8    {7.0 + shift_x:8.3f}   8.000   9.000  1.00 20.00           C",
        "END",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_global_ca_coord_hash_dedup(tmp_path: Path) -> None:
    p1 = tmp_path / "uid_alpha.pdb"
    p2 = tmp_path / "uid_beta_renamed.pdb"
    p3 = tmp_path / "uid_gamma_distinct.pdb"
    _write_min_pdb(p1, shift_x=0.0)
    _write_min_pdb(p2, shift_x=0.0)
    _write_min_pdb(p3, shift_x=5.0)

    assert ca_coord_hash(p1) == ca_coord_hash(p2)
    assert ca_coord_hash(p1) != ca_coord_hash(p3)

    queue = [
        {"uid": "uid_alpha", "pdb": str(p1)},
        {"uid": "uid_beta_renamed", "pdb": str(p2)},
        {"uid": "uid_gamma_distinct", "pdb": str(p3)},
    ]
    deduped, stats = deduplicate_queue_by_ca_hash(queue)
    assert [x["uid"] for x in deduped] == ["uid_alpha", "uid_gamma_distinct"]
    assert stats["dedup_skipped_n"] == 1


def test_global_parent_count_cap_blocks_sel2_allows_sel1_and_renamed_dup(tmp_path: Path) -> None:
    p1 = tmp_path / "parent_sel1.pdb"
    p1_alias = tmp_path / "parent_sel1_alias.pdb"
    p2 = tmp_path / "parent_sel2.pdb"
    _write_min_pdb(p1, shift_x=0.0)
    _write_min_pdb(p1_alias, shift_x=0.0)
    _write_min_pdb(p2, shift_x=10.0)

    h1 = ca_coord_hash(p1)
    h2 = ca_coord_hash(p2)
    assert h1 == ca_coord_hash(p1_alias)

    ledger = ParentLedger(max_per_parent=2)
    ledger.register_backbone_hash("parent_sel1", h1)
    ledger.register_backbone_hash("parent_sel2", h2)

    # Seed 1 seq on parent_sel1, 2 seqs on parent_sel2
    ledger.record_candidate(uid="parent_sel1", catcher_id="p1_c1", cseq="AAAA", tseq="TTTT", ca_hash=h1)
    ledger.record_candidate(uid="parent_sel2", catcher_id="p2_c1", cseq="CCCC", tseq="GGGG", ca_hash=h2)
    ledger.record_candidate(uid="parent_sel2", catcher_id="p2_c2", cseq="DDDD", tseq="EEEE", ca_hash=h2)

    # Duplicate sequence blocked
    ok, reason = ledger.can_accept_candidate(uid="parent_sel1", cseq="AAAA", tseq="TTTT", ca_hash=h1)
    assert not ok and reason == "seq_dup"

    # 3rd seq on sel2 parent blocked
    ok, reason = ledger.can_accept_candidate(uid="parent_sel2", cseq="FFFF", tseq="KKKK", ca_hash=h2)
    assert not ok and reason == "parent_cap_reached"

    # Renamed sel1 parent still eligible for 1 more seq (Tier-1b w12b)
    sel1_items = find_tier1b_sel1_backbones(ledger, {"parent_sel1": str(p1), "parent_sel2": str(p2)})
    assert [x["uid"] for x in sel1_items] == ["parent_sel1"]
    assert sel1_items[0]["mpnn_seed_base"] == 22300
    assert sel1_items[0]["cid_tag"] == "w12b"
    assert sel1_items[0]["max_per_bb"] == 1

    ok, reason = ledger.can_accept_candidate(uid="parent_sel1_alias", cseq="MMMM", tseq="NNNN", ca_hash=h1)
    assert ok and reason == "ok"
    ledger.record_candidate(uid="parent_sel1_alias", catcher_id="p1_w12b_1", cseq="MMMM", tseq="NNNN", ca_hash=h1)

    # Now even original UID is capped at 2 via shared CA hash!
    ok, reason = ledger.can_accept_candidate(uid="parent_sel1", cseq="QQQQ", tseq="RRRR", ca_hash=h1)
    assert not ok and reason == "parent_cap_reached"


def test_rfd4_budget_auto_stop_guard(tmp_path: Path) -> None:
    bpath = tmp_path / "cloud2_budget_status.json"

    bpath.write_text(json.dumps({"remaining_cr": 112.5}), encoding="utf-8")
    stop, rem = should_stop_rfd4_for_budget(bpath, stop_credits=30.0)
    assert not stop and rem == 112.5

    bpath.write_text(json.dumps({"remaining_cr": 30.0}), encoding="utf-8")
    stop, rem = should_stop_rfd4_for_budget(bpath, stop_credits=30.0)
    assert stop and rem == 30.0

    bpath.write_text(json.dumps({"remaining_cr": 24.8}), encoding="utf-8")
    stop, rem = should_stop_rfd4_for_budget(bpath, stop_credits=30.0)
    assert stop and rem == 24.8

    # Streamer drain guard uses 10.0 cr
    stop_s, _ = should_stop_for_budget(bpath, stop_credits=10.0)
    assert not stop_s
    bpath.write_text(json.dumps({"remaining_cr": 9.9}), encoding="utf-8")
    stop_s, _ = should_stop_for_budget(bpath, stop_credits=10.0)
    assert stop_s
