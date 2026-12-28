"""Tests for scripts/burst/dll4_c3_auto_queue.py (sequence parity, AA dedup, spacers, idempotency)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "burst"))

import dll4_c3_auto_queue as dq  # noqa: E402

WORK_OPT2_META = Path(
    "<DATA_ROOT>/peptide_tag/runs/dll4_c3_spacer_polish_2026-12-22/opt2_gs_rescues/construct_meta.json"
)
WORK_OPT2_INPUTS = Path(
    "<DATA_ROOT>/peptide_tag/runs/dll4_c3_spacer_polish_2026-12-22/opt2_gs_rescues/inputs"
)


def _synth_catcher(length: int, k_pos: int, e_pos: int) -> str:
    seq = ["A"] * length
    seq[k_pos - 1] = "K"
    seq[e_pos - 1] = "E"
    return "".join(seq)


def _synth_tag(length: int, d_pos: int) -> str:
    seq = ["L"] * length
    seq[0] = "M"
    seq[d_pos - 1] = "D"
    return "".join(seq)


def test_spy_matched_spacer_bounds_and_zero_cys() -> None:
    tag = _synth_tag(14, 8)
    # Tightly bound [1..14] -> +1 N ("G"), +3 C ("GGS") -> 18 aa
    sp_n, sp_c, info = dq.compute_spy_matched_spacers(tag, list(range(1, 15)))
    assert sp_n == "G"
    assert sp_c == "GGS"
    assert info["padded_tag_len"] == 18
    assert info["padded_tag_len"] <= 20
    assert "C" not in info["padded_tag"]

    # #11-like [2..14] -> n_free=1 -> "" N, c_free=0 -> "GGS" C -> 17 aa
    sp_n2, sp_c2, info2 = dq.compute_spy_matched_spacers(tag, [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14])
    assert sp_n2 == ""
    assert sp_c2 == "GGS"
    assert info2["padded_tag_len"] == 17

    # Already padded [2..11] -> n_free=1, c_free=3 -> "", ""
    sp_n3, sp_c3, info3 = dq.compute_spy_matched_spacers(tag, [2, 5, 8, 11])
    assert sp_n3 == "" and sp_c3 == ""
    assert info3["padded_tag_len"] == 14

    # Cap at 20 aa for an 18-aa tag
    tag18 = _synth_tag(18, 9)
    sp_n4, sp_c4, info4 = dq.compute_spy_matched_spacers(tag18, list(range(1, 19)))
    assert info4["padded_tag_len"] <= 20
    assert info4["trimmed_for_cap"] is True
    assert "C" not in info4["padded_tag"]

    # Reject Cys in raw tag
    with pytest.raises(ValueError, match="0-Cys"):
        dq.compute_spy_matched_spacers("MC" + "A" * 12, [3, 8])


def test_build_opt2_construct_invariants() -> None:
    cat = _synth_catcher(104, 66, 10)
    tag = _synth_tag(14, 8)
    built = dq.build_opt2_construct(cat, tag, "", "GGS", 66, 10, 8)
    assert built["c3_seq"].startswith("MHHHHHHSGS" + cat + "GGSGGSGG")
    assert built["c3_seq"].endswith("GSLEHHHHHH")
    assert built["c3_len"] == 10 + 104 + 8 + 204 + 10
    assert built["dll4_seq"].startswith(dq.DLL4_MATURE_CORE + "GS" + tag + "GGS")
    assert built["dll4_seq"].endswith("GSGHHHHHH")
    assert built["dll4_len"] == 376 + 2 + 17 + 9
    assert built["catcher_tag_cys_count"] == 0
    assert built["triad_full_1b"] == {"K_A": 76, "E_A": 20, "D_B": 386}


def test_aa_dedup_idempotent_resync_and_exit_cone_non_blocking(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    cat_a = _synth_catcher(104, 39, 87)
    tag_a = _synth_tag(14, 8)
    cat_b = _synth_catcher(104, 66, 10)
    tag_b = _synth_tag(14, 8)

    # Mock H-bond lookup (no CIF/MD files needed)
    monkeypatch.setattr(
        dq,
        "_resolve_tag_hbonds_for_candidate",
        lambda resolved, fin_dir: ([2, 3, 8, 12, 14], "af3_holo_cif:mock.cif", None),
    )

    order_p = tmp_path / "order_ready.json"
    manifest_p = tmp_path / "manifest.json"
    p1_root = tmp_path / "p1"
    opt2_root = tmp_path / "opt2"
    q_root = tmp_path / "queue"
    fin_dir = tmp_path / "fin"
    p1_root.mkdir()
    opt2_root.mkdir()
    fin_dir.mkdir()

    # Mark cand_1 as already tested in p1
    built_a = dq.build_opt2_construct(cat_a, tag_a, "", "GS", 39, 87, 8)
    (p1_root / "construct_meta.json").write_text(json.dumps({
        "constructs": {
            "cand_1": {
                "c3_seq": built_a["c3_seq"],
                "raw_tag": tag_a,
                "ranges_1b": built_a["ranges_1b"],
                "triad_full_1b": built_a["triad_full_1b"],
            }
        }
    }))
    (p1_root / "analysis.json").write_text(json.dumps({
        "constructs": {
            "cand_1": {
                "samples": [{"d_nz_cg_A": 3.0}] * 5,
                "best_sample": {"ipsae_catcher_tag": 0.65, "clashes_lt2p2_total": 0},
                "verdict": "PASS",
            }
        }
    }))

    order_p.write_text(json.dumps({
        "gates_version": "3.1.1",
        "gates_sha256": "183776b2fa0c",
        "candidates": [
            {"catcher_id": "cand_1", "name": "cand_1", "order_lock_recommended": True, "exit_cone_deg": 20.0},
            {"catcher_id": "cand_1_alias", "name": "cand_1_alias", "order_lock_recommended": True, "exit_cone_deg": 10.0},
            # Low exit_cone MUST NOT block queueing (PI directive)!
            {"catcher_id": "cand_new", "name": "cand_new", "order_lock_recommended": True, "exit_cone_deg": 5.0},
            {"catcher_id": "cand_new_dup", "name": "cand_new_dup", "order_lock_recommended": True, "exit_cone_deg": 90.0},
        ],
    }))
    manifest_p.write_text(json.dumps({
        "candidates": [
            {"catcher_id": "cand_1", "cseq": cat_a, "tseq": tag_a, "lys": ["A", "39"], "glu": ["A", "87"], "asx": ["B", "8"]},
            {"catcher_id": "cand_1_alias", "cseq": cat_a, "tseq": tag_a, "lys": ["A", "39"], "glu": ["A", "87"], "asx": ["B", "8"]},
            {"catcher_id": "cand_new", "cseq": cat_b, "tseq": tag_b, "lys": ["A", "66"], "glu": ["A", "10"], "asx": ["B", "8"]},
            {"catcher_id": "cand_new_dup", "cseq": cat_b, "tseq": tag_b, "lys": ["A", "66"], "glu": ["A", "10"], "asx": ["B", "8"]},
        ]
    }))

    s1 = dq.sync_queue(
        order_json=order_p,
        manifest_json=manifest_p,
        phase1_root=p1_root,
        opt2_root=opt2_root,
        queue_root=q_root,
        fin_dir=fin_dir,
        write_af3_json=False,
    )
    st = [d["status"] for d in s1["dispositions"]]
    assert st == ["already_tested", "skipped_aa_duplicate", "enqueued", "skipped_aa_duplicate"]
    assert s1["n_enqueued"] == 1
    assert s1["dispositions"][1]["duplicate_of_cid"] == "cand_1"
    assert s1["dispositions"][3]["duplicate_of_cid"] == "cand_new"

    # Re-sync must be 100% idempotent
    s2 = dq.sync_queue(
        order_json=order_p,
        manifest_json=manifest_p,
        phase1_root=p1_root,
        opt2_root=opt2_root,
        queue_root=q_root,
        fin_dir=fin_dir,
        write_af3_json=False,
    )
    st2 = [d["status"] for d in s2["dispositions"]]
    assert st2 == ["already_tested", "skipped_aa_duplicate", "already_queued", "skipped_aa_duplicate"]
    assert s2["n_enqueued"] == 0


@pytest.mark.skipif(not WORK_OPT2_META.is_file(), reason="work opt2_gs_rescues artifacts not mounted on this host")
def test_real_artifact_opt2_sequence_parity() -> None:
    """Assert 100% character-for-character equality vs verified opt2_gs_rescues AF3 input JSONs on work."""
    opt2_meta = json.loads(WORK_OPT2_META.read_text(encoding="utf-8"))["constructs"]
    for key in ("L108_428_w12a_5_nGS", "T5V_tL14Q_sib_3_nGS"):
        cm = opt2_meta[key]
        json_p = WORK_OPT2_INPUTS / f"{cm['job_name']}.json"
        verified = json.loads(json_p.read_text(encoding="utf-8"))
        exp_c3 = verified["sequences"][0]["protein"]["sequence"]
        exp_dll4 = verified["sequences"][1]["protein"]["sequence"]

        cat_aa = dq._extract_catcher_from_cmeta(cm)
        k_loc, e_loc, d_loc = dq._extract_triad_local_from_cmeta(cm)
        built = dq.build_opt2_construct(
            cat_aa,
            cm["raw_tag"],
            cm["spacer_n"],
            cm["spacer_c"],
            k_loc,
            e_loc,
            d_loc,
        )
        assert built["c3_seq"] == exp_c3, f"C3-SC mismatch for {key}"
        assert built["dll4_seq"] == exp_dll4, f"DLL4-ST mismatch for {key}"
        assert built["triad_full_1b"] == cm["triad_full_1b"], f"Triad mismatch for {key}"
        assert built["ranges_1b"] == cm["ranges_1b"], f"Ranges mismatch for {key}"


def test_temp_pse_path_ends_with_pse(tmp_path: Path) -> None:
    pse_p = tmp_path / "cand_dll4_c3_nGS.pse"
    tmp_p = dq._build_temp_pse_path(pse_p)
    assert tmp_p.suffix == ".pse"
    assert tmp_p != pse_p
    assert tmp_p.parent == pse_p.parent


def test_render_pymol_pse_reads_verify_json_and_uses_pse_tmp(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    captured: dict[str, list[str]] = {}

    def fake_run(cmd: list[str], *, env=None, timeout_s=None, capture=False):
        captured["cmd"] = list(cmd)
        hp, _mp, _ap, pse_s, tmp_pse_s, vp_s = cmd[1:7]
        assert Path(hp).suffix == ".py"
        assert tmp_pse_s.endswith(".pse")
        code = Path(hp).read_text(encoding="utf-8")
        assert 'if not str(tmp_pse).endswith(".pse"):' in code
        assert "flush=True" in code
        Path(vp_s).write_text(
            json.dumps({"ok": True, "objs": 5, "atoms": 12000, "bytes": 250000}),
            encoding="utf-8",
        )
        return 0, "", ""

    monkeypatch.setattr(dq, "_run_subprocess_pg", fake_run)
    pse_p = tmp_path / "auto" / "cand_dll4_c3_nGS.pse"
    v = dq._render_pymol_pse({"ranges_1b": {}, "triad_full_1b": {}, "short_name": "cand"}, {"samples": [], "best_sample": {"cif_path": ""}}, pse_p)
    assert v["ok"] is True
    assert v["objs"] == 5
    assert captured["cmd"][0] == str(dq.PY_PYMOL)


def test_disabled_sentinel_skips_sync_and_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    q_root = tmp_path / "queue"
    q_root.mkdir()
    reason = "Disabled by PI directive 2026-12-22T12:18Z: skip final DLL4-C3 AF3."
    (q_root / "DISABLED").write_text(reason + "\n", encoding="utf-8")

    af3_calls: list[object] = []

    def fail_if_called(*args, **kwargs):
        af3_calls.append((args, kwargs))
        raise AssertionError("AF3 or subprocess must not be invoked when DISABLED sentinel exists")

    monkeypatch.setattr(dq, "_run_af3_single", fail_if_called)
    monkeypatch.setattr(dq, "_run_subprocess_pg", fail_if_called)

    # Direct sync_and_run call must short-circuit with zero enqueues/runs
    res = dq.sync_and_run(
        order_json=tmp_path / "nonexistent_order.json",
        manifest_json=tmp_path / "nonexistent_manifest.json",
        phase1_root=tmp_path / "nonexistent_p1",
        opt2_root=tmp_path / "nonexistent_opt2",
        queue_root=q_root,
        pymol_out_dir=tmp_path / "pymol",
        fin_dir=tmp_path / "fin",
    )
    assert res["status"] == "disabled_by_pi_policy"
    assert res["n_enqueued"] == 0
    assert res["n_ran"] == 0
    assert res["reason"] == reason
    assert af3_calls == []
    assert not (q_root / "pending").exists()

    # CLI main() --sync-and-run must print JSON and return 0 immediately
    monkeypatch.setattr(
        sys,
        "argv",
        ["dll4_c3_auto_queue.py", "--sync-and-run", "--queue-root", str(q_root)],
    )
    rc = dq.main()
    assert rc == 0
    out = json.loads(capsys.readouterr().out.strip())
    assert out["status"] == "disabled_by_pi_policy"
    assert out["n_enqueued"] == 0
    assert out["n_ran"] == 0
    assert out["reason"] == reason
    assert af3_calls == []
