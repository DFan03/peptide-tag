#!/usr/bin/env python3
"""Unit tests for Bundle A (surgical AF3) and Bundle B (Wave-9 v2 re-harvest)."""
from __future__ import annotations

import json
from pathlib import Path
import sys

import gemmi

REPO_ROOT = Path(__file__).resolve().parents[1]
R1_DIR = REPO_ROOT / "scripts" / "r1_final_sprints"
if str(R1_DIR) not in sys.path:
    sys.path.insert(0, str(R1_DIR))

from build_bundle_a_surgical_af3 import build_bundle_a_manifest  # noqa: E402
from build_wave9_v2_reharvest import (  # noqa: E402
    build_omit_per_residue_json_w9_v2,
    count_nontriad_polar_within_4a,
    extract_prep_pdb_metadata,
    select_diverse_af3_catchers,
    select_diverse_clusters,
)


def _make_atom(name: str, elem: str, x: float, y: float, z: float) -> gemmi.Atom:
    a = gemmi.Atom()
    a.name = name
    a.element = gemmi.Element(elem)
    a.pos = gemmi.Position(x, y, z)
    return a


def _make_res(resname: str, seqid: int, atoms: list[tuple[str, str, float, float, float]]) -> gemmi.Residue:
    r = gemmi.Residue()
    r.name = resname
    r.seqid = gemmi.SeqId(seqid, " ")
    for an, el, x, y, z in atoms:
        r.add_atom(_make_atom(an, el, x, y, z))
    return r


def _build_synthetic_triad_pdb(tmp_path: Path, *, include_roof_arg: bool = False) -> Path:
    st = gemmi.Structure()
    mdl = gemmi.Model("1")
    ch_a = gemmi.Chain("A")
    # 1: LYS (triad K at origin)
    ch_a.add_residue(
        _make_res(
            "LYS",
            1,
            [
                ("N", "N", -1.0, -3.0, 0.0),
                ("CA", "C", 0.0, -3.0, 0.0),
                ("C", "C", 1.0, -3.0, 0.0),
                ("O", "O", 1.0, -4.0, 0.0),
                ("CG", "C", 0.0, -1.5, 0.0),
                ("CD", "C", 0.0, -1.0, 0.0),
                ("CE", "C", 0.0, -0.5, 0.0),
                ("NZ", "N", 0.0, 0.0, 0.0),
            ],
        )
    )
    # 2: GLU (triad E)
    ch_a.add_residue(
        _make_res(
            "GLU",
            2,
            [
                ("N", "N", 3.0, -2.0, 0.0),
                ("CA", "C", 4.0, -2.0, 0.0),
                ("C", "C", 5.0, -2.0, 0.0),
                ("O", "O", 5.0, -3.0, 0.0),
                ("CG", "C", 4.0, -1.0, 0.0),
                ("CD", "C", 3.5, 0.0, 0.0),
                ("OE1", "O", 3.0, 0.5, 0.0),
                ("OE2", "O", 4.0, 0.5, 0.0),
            ],
        )
    )
    # 3: ALA with CB pointing forward toward triad at d_cb = 7.16 A (between 6.8 and 8.0 A)
    ch_a.add_residue(
        _make_res(
            "ALA",
            3,
            [
                ("N", "N", -1.0, 11.0, 0.0),
                ("CA", "C", 0.0, 11.0, 0.0),
                ("C", "C", 1.0, 11.0, 0.0),
                ("O", "O", 1.0, 12.0, 0.0),
                ("CB", "C", 0.0, 9.5, 0.0),
            ],
        )
    )
    # 4: ALA with CB pointing AWAY from triad at d_cb = 7.16 A
    ch_a.add_residue(
        _make_res(
            "ALA",
            4,
            [
                ("N", "N", -1.0, 8.0, 0.0),
                ("CA", "C", 0.0, 8.0, 0.0),
                ("C", "C", 1.0, 8.0, 0.0),
                ("O", "O", 1.0, 9.0, 0.0),
                ("CB", "C", 0.0, 9.5, 0.0),
            ],
        )
    )
    if include_roof_arg:
        ch_a.add_residue(
            _make_res(
                "ARG",
                5,
                [
                    ("N", "N", 0.0, 6.0, 0.0),
                    ("CA", "C", 0.0, 5.0, 0.0),
                    ("C", "C", 1.0, 5.0, 0.0),
                    ("O", "O", 1.0, 6.0, 0.0),
                    ("NH1", "N", 0.0, 3.0, 0.0),
                ],
            )
        )
    ch_b = gemmi.Chain("B")
    for idx in range(1, 15):
        if idx == 8:
            ch_b.add_residue(
                _make_res(
                    "ASP",
                    8,
                    [
                        ("N", "N", -2.0, 2.0, 0.0),
                        ("CA", "C", -1.0, 2.0, 0.0),
                        ("C", "C", -1.0, 3.0, 0.0),
                        ("O", "O", -2.0, 3.0, 0.0),
                        ("CG", "C", 0.5, 2.0, 0.0),
                        ("OD1", "O", 1.5, 1.5, 0.0),
                        ("OD2", "O", 1.5, 2.5, 0.0),
                    ],
                )
            )
        else:
            ch_b.add_residue(
                _make_res(
                    "ALA",
                    idx,
                    [
                        ("N", "N", -10.0 - idx, 10.0, 0.0),
                        ("CA", "C", -10.0 - idx, 11.0, 0.0),
                        ("C", "C", -10.0 - idx, 12.0, 0.0),
                        ("O", "O", -11.0 - idx, 12.0, 0.0),
                    ],
                )
            )
    mdl.add_chain(ch_a)
    mdl.add_chain(ch_b)
    st.add_model(mdl)
    out = tmp_path / "syn.pdb"
    st.write_pdb(str(out))
    return out


def test_bundle_a_manifest_22_jsons(tmp_path: Path) -> None:
    man_p = build_bundle_a_manifest(tmp_path, validate_af3=False)
    data = json.loads(man_p.read_text(encoding="utf-8"))
    assert data["n_jobs"] == 22
    assert data["seeds"] == [101, 202, 303]
    jobs = data["jobs"]
    assert len(jobs) == 22

    y_jobs = [j for j in jobs if j["catcher_id"] == "Y66F_cN13Q_tS9A"]
    assert len(y_jobs) == 6
    assert y_jobs[0]["lys"] == ["A", 53]
    assert y_jobs[0]["glu"] == ["A", 34]
    assert y_jobs[0]["asx"] == ["B", 8]
    assert y_jobs[0]["cseq"][12] == "Q"
    assert y_jobs[0]["tseq"] == "MKKITAIDAVIKEA"
    y_scrs = [json.loads(Path(j["json_path"]).read_text())["sequences"][1]["protein"]["sequence"] for j in y_jobs if "scr_v2" in j["eval_mode"]]
    assert len(set(y_scrs)) == 3

    l108_jobs = [j for j in jobs if j["catcher_id"].startswith("w9_L108_R87")]
    assert len(l108_jobs) == 16
    for j in l108_jobs:
        assert j["cseq"][23] == "R"
        assert j["cseq"][86] in {"L", "M", "F", "V"}
        assert j["tseq"] == "MPRVTVADAATTRA"
        payload = json.loads(Path(j["json_path"]).read_text())
        assert payload["modelSeeds"] == [101, 202, 303]
        for s in payload["sequences"]:
            assert s["protein"]["unpairedMsa"] == ""
            assert s["protein"]["pairedMsa"] == ""
            assert s["protein"]["templates"] == []


def test_wave9_v2_8a_roof_mask_and_polar_count(tmp_path: Path) -> None:
    pdb_clean = _build_synthetic_triad_pdb(tmp_path, include_roof_arg=False)
    meta = extract_prep_pdb_metadata(pdb_clean)
    assert meta["idx_k"] == 1
    assert meta["idx_e"] == 2
    assert meta["idx_d"] == 8
    assert meta["tag_mode"] == "linear14"

    omit = build_omit_per_residue_json_w9_v2(pdb_clean, 1, 2, 8, False, tmp_path / "omit.json")
    # A3 is at d_cb = 7.4 A pointing forward -> must ban RKQEHWY
    assert omit.get("A3") == "EHKQRWY"
    # A4 is at d_cb = 7.4 A pointing backward -> must NOT be banned
    assert "A4" not in omit
    # B9 must ban DG/DS
    assert "G" in omit.get("B9", "") and "S" in omit.get("B9", "")
    assert count_nontriad_polar_within_4a(pdb_clean, 1, 2, 8) == 0

    pdb_dirty = _build_synthetic_triad_pdb(tmp_path, include_roof_arg=True)
    assert count_nontriad_polar_within_4a(pdb_dirty, 1, 2, 8) == 1


def test_wave9_v2_cluster_and_quota_selection() -> None:
    # 2 hp16 + 24 linear14 survivors across 3 ss classes
    survivors = []
    for i in range(10):
        survivors.append(
            {
                "catcher_id": f"hp_{i}",
                "backbone_uid": f"hp_bb_{i}",
                "tag_mode": "hp16",
                "ss_class": ["all_beta", "alpha_beta", "all_alpha"][i % 3],
                "rism_4A_nz": 0.20 + 0.05 * i,
                "pka_acid": 7.5,
                "pka_asx": 5.0,
                "packstat": 0.65,
                "sc_value": 0.75,
                "dG_separated": -70.0,
            }
        )
    for i in range(24):
        survivors.append(
            {
                "catcher_id": f"lin_{i}",
                "backbone_uid": f"lin_bb_{i}",
                "tag_mode": "linear14",
                "ss_class": ["all_beta", "alpha_beta", "all_alpha"][i % 3],
                "rism_4A_nz": 0.15 + 0.02 * i,
                "pka_acid": 7.5,
                "pka_asx": 5.0,
                "packstat": 0.65,
                "sc_value": 0.75,
                "dG_separated": -70.0,
            }
        )
    chosen = select_diverse_af3_catchers(survivors, max_af3_catchers=24, hp16_quota=8)
    assert len(chosen) == 24
    assert sum(1 for c in chosen if c["tag_mode"] == "hp16") == 8
    assert sum(1 for c in chosen if c["tag_mode"] == "linear14") == 16
    assert all(c["rism_4A_nz"] <= 0.65 for c in chosen)


if __name__ == "__main__":
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        tp = Path(td)
        (tp / "a").mkdir()
        (tp / "b").mkdir()
        test_bundle_a_manifest_22_jsons(tp / "a")
        test_wave9_v2_8a_roof_mask_and_polar_count(tp / "b")
        test_wave9_v2_cluster_and_quota_selection()
    print("3/3 tests PASSED")
