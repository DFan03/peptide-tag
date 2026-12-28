"""Mocked unit tests for scripts/r1_final_sprints/enqueue_y66f_polish_stage2.py."""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "r1_final_sprints"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "option1"))

import colab_option1_pool as cop
import enqueue_y66f_polish_stage2 as mod


def test_build_jobs_y66f_polish_stage2(tmp_path: Path) -> None:
    resolved = {}
    cif_count = 0
    for t in mod.TARGETS:
        name = t["name"]
        holo = {}
        for rep in (1, 2, 3):
            p = tmp_path / f"{name}_seed{rep}_holo.cif"
            p.write_text("data_test\n", encoding="utf-8")
            holo[rep] = p
            cif_count += 1
        apo_p = None
        if t["include_apo"]:
            apo_p = tmp_path / f"{name}_apo1x.cif"
            apo_p.write_text("data_test\n", encoding="utf-8")
            cif_count += 1
        resolved[name] = {
            "local_holo": holo,
            "local_apo": apo_p,
            "triad": "A:53 LYS / A:34 GLU / B:8 ASP",
        }
    assert cif_count == 11

    jobs = mod.build_jobs(mod.TARGETS, resolved)
    assert len(jobs) == 13

    ti_jobs = [j for j in jobs if j["spec_override"]["mode"] == "b2_ti"]
    apo_jobs = [j for j in jobs if j["spec_override"]["mode"] == "b1_apo"]
    assert len(ti_jobs) == 9
    assert len(apo_jobs) == 4

    for j in jobs:
        assert j["priority_score"] == 305
        assert j["ho_sigma_nm"] == 0.04
        assert j["hmr_amu"] is None
        assert j["spec_override"]["lys"] == ["A", "53"]
        assert j["spec_override"]["glu"] == ["A", "34"]

    for j in ti_jobs:
        assert j["duration_ns"] == 2.0
        assert j["dt_fs"] == 1.0
        assert j["eq_dt_fs"] == 1.0
        assert j["spec_override"]["asx"] == ["B", "8"]
        assert j["spec_override"]["variant"] == "TI_ASP_4H"

    for j in apo_jobs:
        assert j["duration_ns"] == 5.0
        assert j["dt_fs"] == 2.0
        assert j["temp_k"] in (310.0, 350.0)
        assert "Y66F_tS9A" not in j["job_id"]

    # Verify atomic enqueue into temp queue dir
    qdir = tmp_path / "queue"
    for j in jobs:
        j_clean = {k: v for k, v in j.items() if not k.startswith("_")}
        cop.enqueue_job(qdir, j_clean, overwrite=False)
    pending = sorted((qdir / "pending").glob("*.json"))
    assert len(pending) == 13
    loaded = json.loads(pending[0].read_text(encoding="utf-8"))
    assert loaded["ho_sigma_nm"] == 0.04
