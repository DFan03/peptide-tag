"""Unit tests for build_y66f_polish_and_stage3.py."""
from __future__ import annotations

import json
from pathlib import Path
import sys

SCRIPTS_DIR = Path(__file__).resolve().parents[2] / "scripts" / "r1_final_sprints"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from build_y66f_polish_and_stage3 import (  # noqa: E402
    DEFAULT_BASE_CIF,
    DEFAULT_INPUTS_DIR,
    Y66F_WT_CATCHER,
    Y66F_WT_TAG,
    build_y66f_af3_manifest,
    build_y66f_stage3_md_jobs,
    enqueue_stage3_jobs,
    verify_base_cif_anchor,
)


def test_real_base_cif_anchor_matches_wt() -> None:
    if not DEFAULT_BASE_CIF.exists():
        return
    cseq, tseq = verify_base_cif_anchor(DEFAULT_BASE_CIF)
    assert cseq == Y66F_WT_CATCHER
    assert tseq == Y66F_WT_TAG


def _make_mock_inputs(tmp_path: Path) -> tuple[Path, Path]:
    if DEFAULT_BASE_CIF.exists() and DEFAULT_INPUTS_DIR.exists():
        return DEFAULT_BASE_CIF, DEFAULT_INPUTS_DIR
    aa1to3 = {
        "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
        "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
        "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
        "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
    }
    lines = []
    idx = 1
    for ch, seq in (("A", Y66F_WT_CATCHER), ("B", Y66F_WT_TAG)):
        for pos, aa in enumerate(seq, 1):
            lines.append(f"ATOM {idx} C CA . {aa1to3[aa]} {ch} 1 {pos} ? 0.0 0.0 0.0 1.0 0.0 ? {pos} {aa1to3[aa]} {ch} CA 1")
            idx += 1
    inp_dir = tmp_path / "inputs_w8"
    inp_dir.mkdir(parents=True, exist_ok=True)
    text = "\n".join(lines) + "\n"
    for rep in (1, 2, 3):
        (inp_dir / f"w8_L104_48_s5_Y66F_seed{rep}_holo.cif").write_text(text, encoding="utf-8")
    (inp_dir / "w8_L104_48_s5_Y66F_apo1x.cif").write_text(text, encoding="utf-8")
    return inp_dir / "w8_L104_48_s5_Y66F_seed1_holo.cif", inp_dir


def test_build_y66f_af3_manifest_48_jobs_and_hygiene(tmp_path: Path) -> None:
    base_cif, _ = _make_mock_inputs(tmp_path)
    out_dir = tmp_path / "inputs"
    manifest = build_y66f_af3_manifest(out_dir=out_dir, base_cif=base_cif)
    assert manifest["n_variants"] == 8
    assert manifest["n_unique_tags"] == 3
    assert manifest["n_jobs"] == 48
    assert manifest["seeds"] == [101, 202, 303]

    json_files = sorted(out_dir.glob("*.json"))
    assert len(json_files) == 48

    # Check combo AF3 JSONs have 0 NG/DS/DG/Cys/Furin and 0-MSA
    for combo in ("Y66F_cN13Q_tS9T_holo", "Y66F_tox5_cN13Q_tS9T_holo", "Y66F_tox5_cN13Q_tS9A_holo"):
        data = json.loads((out_dir / f"{combo}.json").read_text(encoding="utf-8"))
        assert data["modelSeeds"] == [101, 202, 303]
        seqs = [s["protein"] for s in data["sequences"]]
        assert all(p["unpairedMsa"] == "" and p["pairedMsa"] == "" for p in seqs)
        cseq, tseq = seqs[0]["sequence"], seqs[1]["sequence"]
        assert "NG" not in cseq and "DG" not in cseq and "C" not in cseq
        assert "DS" not in tseq and "DG" not in tseq and "NG" not in tseq and "C" not in tseq

    # Check scr_v2 decoys: 24 total (8x3), cseq matches variant's own holo cseq, distinct per tag, <=3 pos matches
    scr_jobs = [j for j in manifest["jobs"] if j["kind"].startswith("scr_v2_")]
    assert len(scr_jobs) == 24
    by_tag: dict[str, set[str]] = {}
    for sj in scr_jobs:
        vid = sj["variant"]
        holo_data = json.loads((out_dir / f"{vid}_holo.json").read_text(encoding="utf-8"))
        scr_data = json.loads(Path(sj["json_path"]).read_text(encoding="utf-8"))
        holo_cseq = holo_data["sequences"][0]["protein"]["sequence"]
        holo_tseq = holo_data["sequences"][1]["protein"]["sequence"]
        scr_cseq = scr_data["sequences"][0]["protein"]["sequence"]
        scr_tseq = scr_data["sequences"][1]["protein"]["sequence"]
        assert scr_cseq == holo_cseq
        assert scr_tseq == sj["scr_seq"]
        assert scr_tseq[7] != "D"
        assert len(scr_tseq) == len(Y66F_WT_TAG)
        assert sum(a == b for a, b in zip(scr_tseq, holo_tseq)) <= 3
        by_tag.setdefault(sj["tag_group"], set()).add(scr_tseq)
    assert all(len(s) == 3 for s in by_tag.values())


def test_build_y66f_stage3_md_jobs_and_enqueue(tmp_path: Path) -> None:
    _, inputs_dir = _make_mock_inputs(tmp_path)
    # Default Lean Finalist Lock: 1x 20 ns untethered b1_holo_neut + 1x 50 ns apo pH 7.4
    lean_jobs = build_y66f_stage3_md_jobs(queue_dir=tmp_path / "q_lean", inputs_dir=inputs_dir)
    assert len(lean_jobs) == 2
    neut_jobs = [j for j in lean_jobs if j["spec_override"]["mode"] == "b1_holo_neut"]
    lean_apo = [j for j in lean_jobs if j["spec_override"]["mode"] == "b1_apo"]
    assert len(neut_jobs) == 1 and neut_jobs[0]["duration_ns"] == 20.0
    assert len(lean_apo) == 1 and lean_apo[0]["duration_ns"] == 50.0

    # Legacy opt-in: 3x 20 ns TI + 1x 50 ns apo
    jobs = build_y66f_stage3_md_jobs(queue_dir=tmp_path, inputs_dir=inputs_dir, lean_md=False)
    assert len(jobs) == 4

    ti_jobs = [j for j in jobs if j["spec_override"]["mode"] == "b2_ti"]
    apo_jobs = [j for j in jobs if j["spec_override"]["mode"] == "b1_apo"]
    assert len(ti_jobs) == 3
    assert len(apo_jobs) == 1

    for rep, tj in enumerate(ti_jobs, 1):
        assert tj["priority_score"] == 310
        assert tj["duration_ns"] == 20.0
        assert tj["dt_fs"] == 1.0
        assert tj["hmr_amu"] is None
        assert tj["ho_sigma_nm"] == 0.04
        assert tj["claim_run_tag"] == f"w8_L104_48_s5_Y66F__ti_20ns_rep{rep}"
        assert Path(tj["input_cif"]).exists()

    aj = apo_jobs[0]
    assert aj["priority_score"] == 310
    assert aj["duration_ns"] == 50.0
    assert aj["dt_fs"] == 2.0
    assert aj["hmr_amu"] == 0.0
    assert aj["ho_sigma_nm"] == 0.04
    assert aj["claim_run_tag"] == "w8_L104_48_s5_Y66F_apo_pH74_310K"
    assert Path(aj["input_cif"]).exists()

    assert enqueue_stage3_jobs(jobs, queue_dir=tmp_path) == 4
    assert enqueue_stage3_jobs(jobs, queue_dir=tmp_path) == 0
