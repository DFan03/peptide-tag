"""Unit tests for build_a0a9x2_resurf_af3.py."""
from __future__ import annotations

import json
from pathlib import Path
import sys

SCRIPTS_DIR = Path(__file__).resolve().parents[2] / "scripts" / "r1_final_sprints"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from build_a0a9x2_resurf_af3 import (  # noqa: E402
    A0A9X2_WT_CATCHER,
    TSTEER2_TAG,
    build_a0a9x2_resurf_manifest,
)


def _mock_precursor_a3m() -> str:
    wt = A0A9X2_WT_CATCHER + TSTEER2_TAG
    hom = "F" + wt[1:]
    return f">query\n{wt}\n>tr|A0A001|A0A001_9BACI\n{hom}\n"


def test_build_a0a9x2_resurf_manifest_24_msa_jobs(tmp_path: Path) -> None:
    out_dir = tmp_path / "inputs"
    m = build_a0a9x2_resurf_manifest(out_dir=out_dir, precursor_a3m=_mock_precursor_a3m())
    assert m["msa_enabled"] is True
    assert m["paired_msa_mode"] == "precursor_sliced"
    assert m["n_variants"] == 4
    assert m["n_jobs"] == 24
    assert len(list(out_dir.glob("*.json"))) == 24

    scr_jobs = [j for j in m["jobs"] if j["kind"].startswith("scr_v2_")]
    assert len(scr_jobs) == 12
    scrs = {j["scr_seq"] for j in scr_jobs}
    assert len(scrs) == 3

    for j in m["jobs"]:
        assert j["n_paired_msa"] == 2
        assert j["n_catcher_msa"] == 2
        d = json.loads(Path(j["json_path"]).read_text(encoding="utf-8"))
        assert d["modelSeeds"] == [101, 202, 303]
        seqs = d["sequences"]
        for s in seqs:
            p = s["protein"]
            assert "unpairedMsa" in p and "pairedMsa" in p and p["templates"] == []
        a_prot = seqs[0]["protein"]
        assert a_prot["unpairedMsa"].splitlines()[1] == a_prot["sequence"]
        if j["kind"] == "holo":
            b_prot = seqs[1]["protein"]
            assert a_prot["pairedMsa"] != ""
            assert a_prot["pairedMsa"].splitlines()[1] == a_prot["sequence"]
            assert b_prot["unpairedMsa"] == b_prot["pairedMsa"]
            assert b_prot["pairedMsa"].splitlines()[1] == TSTEER2_TAG
        elif j["kind"] in ("apo1x", "apo2x"):
            for s in seqs:
                assert s["protein"]["unpairedMsa"] != ""
                assert s["protein"]["pairedMsa"] == ""
        else:
            b_prot = seqs[1]["protein"]
            assert a_prot["pairedMsa"] == ""
            assert b_prot["unpairedMsa"] == ""
            assert b_prot["pairedMsa"] == ""

    for sj in scr_jobs:
        vid = sj["variant"]
        holo_cseq = json.loads((out_dir / f"{vid}_holo.json").read_text())["sequences"][0]["protein"]["sequence"]
        scr_data = json.loads(Path(sj["json_path"]).read_text())
        assert scr_data["sequences"][0]["protein"]["sequence"] == holo_cseq
        scr = scr_data["sequences"][1]["protein"]["sequence"]
        assert scr[9] != "D"
        assert sum(a == b for a, b in zip(scr, TSTEER2_TAG)) <= 3
