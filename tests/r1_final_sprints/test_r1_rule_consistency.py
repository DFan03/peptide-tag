"""Mocked unit tests for the 2026-12-18 Round-1 rule consistency across active scripts."""
from __future__ import annotations

import inspect
import sys
from pathlib import Path

import gemmi

REPO_ROOT = Path(__file__).resolve().parents[2]
R1_DIR = REPO_ROOT / "scripts" / "r1_final_sprints"
OPT1_DIR = REPO_ROOT / "scripts" / "option1"
for p in (str(R1_DIR), str(OPT1_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)


def _write_exit_cone_cif(path: Path, cat_n_pos: tuple[float, float, float], cat_mid_pos: tuple[float, float, float], cat_c_pos: tuple[float, float, float]) -> None:
    st = gemmi.Structure()
    mdl = gemmi.Model("1")
    ch_a = gemmi.Chain("A")
    for idx, pos in enumerate([cat_n_pos, cat_mid_pos, cat_c_pos], start=1):
        r = gemmi.Residue()
        r.name = "ALA"
        r.seqid = gemmi.SeqId(idx, " ")
        a = gemmi.Atom()
        a.name = "CA"
        a.element = gemmi.Element("C")
        a.pos = gemmi.Position(*pos)
        r.add_atom(a)
        ch_a.add_residue(r)
    ch_b = gemmi.Chain("B")
    # Linear Tag along +X so o_t - o_c = +X and both termini have unobstructed outward cones
    for idx, pos in enumerate([(20.0, -4.0, 0.0), (20.0, 4.0, 0.0)], start=1):
        r = gemmi.Residue()
        r.name = "ALA"
        r.seqid = gemmi.SeqId(idx, " ")
        a = gemmi.Atom()
        a.name = "CA"
        a.element = gemmi.Element("C")
        a.pos = gemmi.Position(*pos)
        r.add_atom(a)
        ch_b.add_residue(r)
    mdl.add_chain(ch_a)
    mdl.add_chain(ch_b)
    st.add_model(mdl)
    st.make_mmcif_document().write_file(str(path))


def test_rule1_exit_cone_60_deg_default_and_90_override(tmp_path: Path) -> None:
    from build_sprint3_diversity import score_exit_cone

    # Both Catcher N/C termini at ~75.4 deg from Tag vector (o_c=(0,0,0)): passes 60 deg default, fails 90 deg override
    cif_75 = tmp_path / "cone75.cif"
    _write_exit_cone_cif(cif_75, (2.6, 10.0, 0.0), (-5.2, 0.0, 0.0), (2.6, -10.0, 0.0))
    res60 = score_exit_cone(cif_75)
    assert 60.0 <= res60["catcher_exit_angle_deg"] < 90.0
    assert res60["min_exit_angle_deg"] == 60.0
    assert res60["exit_cone_pass"] is True

    res90 = score_exit_cone(cif_75, min_exit_angle_deg=90.0)
    assert res90["exit_cone_pass"] is False

    # Both Catcher N/C termini at ~26.6 deg from Tag vector (o_c=(0,0,0)): fails 60 deg default
    cif_27 = tmp_path / "cone27.cif"
    _write_exit_cone_cif(cif_27, (10.0, 5.0, 0.0), (-20.0, 0.0, 0.0), (10.0, -5.0, 0.0))
    res_low = score_exit_cone(cif_27)
    assert res_low["catcher_exit_angle_deg"] < 60.0
    assert res_low["exit_cone_pass"] is False


def test_rule1_and_rule2_filter_wave10_and_stage1a_defaults() -> None:
    from filter_wave10_buried import evaluate_cif_geometry_and_burial
    from run_stage1a_v21_batch import score_one_catcher

    sig_w10 = inspect.signature(evaluate_cif_geometry_and_burial)
    assert sig_w10.parameters["min_term_dist_min"].default == 6.0

    sig_s1a = inspect.signature(score_one_catcher)
    assert sig_s1a.parameters["min_exit_angle_deg"].default == 60.0

    w10_src = (R1_DIR / "filter_wave10_buried.py").read_text(encoding="utf-8")
    assert "min_term_dist >= float(min_term_dist_min)" in w10_src
    assert 'default=True, help="Keep convergent de novo folds' in w10_src


def test_rule2_and_rule3_wave9_v2_defaults() -> None:
    from build_wave9_v2_reharvest import select_diverse_clusters

    sig = inspect.signature(select_diverse_clusters)
    assert sig.parameters["novel_tm_cap"].default is None

    src = (R1_DIR / "build_wave9_v2_reharvest.py").read_text(encoding="utf-8")
    assert 'defer_dpka = bool(rep.get("defer_dpka", True))' in src
    assert 'dest="skip_tm_filter", action="store_true", default=True' in src
    assert 'dest="defer_dpka", action="store_true", default=True' in src


def test_rule4_lean_md_protocol_in_enqueue_colab_and_b1(tmp_path: Path) -> None:
    import enqueue_colab_stage_md as ecs
    from enqueue_b1_holo_neut import build_b1_holo_neut_jobs

    holo1 = tmp_path / "h1.cif"
    holo2 = tmp_path / "h2.cif"
    holo3 = tmp_path / "h3.cif"
    apo = tmp_path / "a.cif"
    for p in (holo1, holo2, holo3, apo):
        p.write_text("data_x\n", encoding="utf-8")

    targets = [
        {
            "name": "cand_lock",
            "stage": 3,
            "priority": "normal",
            "priority_score": 300,
            "chemistry": "Lys-Asp",
            "ti_variant": "TI_ASP_4H",
            "lys": ("A", "48"),
            "asx": ("B", "8"),
            "glu": ("A", "87"),
            "work_md_root": "/tmp/md",
            "claim_ssh_host": "work",
        }
    ]
    resolved = {
        "cand_lock": {
            "local_holo": {1: holo1, 2: holo2, 3: holo3},
            "local_apo": apo,
            "asx_resname": "ASP",
        }
    }

    lean_jobs = ecs.build_jobs(targets, resolved)
    assert len(lean_jobs) == 2
    assert [j["spec_override"]["mode"] for j in lean_jobs] == ["b1_holo_neut", "b1_apo"]
    assert lean_jobs[0]["duration_ns"] == 20.0
    assert lean_jobs[1]["duration_ns"] == 50.0
    assert lean_jobs[1]["spec_override"]["ph"] == 7.4

    legacy_jobs = ecs.build_jobs(targets, resolved, lean_md=False)
    assert len(legacy_jobs) == 5
    assert sum(1 for j in legacy_jobs if j["spec_override"]["mode"] == "b2_ti") == 3

    b1_10 = build_b1_holo_neut_jobs(queue_dir=tmp_path, duration_ns=10.0)
    assert all(j["duration_ns"] == 10.0 for j in b1_10)
