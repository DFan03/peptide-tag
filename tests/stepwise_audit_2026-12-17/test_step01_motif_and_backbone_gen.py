#!/usr/bin/env python3
"""
Step 1 Hostile-Forensic Verification Suite (2026-12-17)
Scope: Catalytic Motif Geometry, RFD4 Backbone Generation (Wave-7/8/9 linear14 & hp16),
       Backbone Filtering (build_wave9_af3_manifest.py), and Natural Split / bb08 Boundaries.

Run on `work` (read-only, zero GPU, zero production edits):
  <DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pytest -v -s tests/stepwise_audit_2026-12-17/test_step01_motif_and_backbone_gen.py
"""
from __future__ import annotations

import csv
import math
import shutil
import sys
import tempfile
from pathlib import Path

import Bio.PDB
from Bio.PDB.SASA import ShrakeRupley
import gemmi
import numpy as np

try:
    import pytest
except ImportError:  # pragma: no cover - allow direct execution in mtgase_prep env
    pytest = None  # type: ignore[assignment]

SCRIPTS_DIR = Path("<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints")
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from build_sprint3_diversity import score_exit_cone
from build_wave7_af3_manifest import approx_tm_score, classify_ss_from_chain
from build_wave9_af3_manifest import REF_HOLO_DIRS, _extract_ca_coords, evaluate_wave9_backbone
from mine_isopeptide_exhaustive import evaluate_exhaustive_candidate
from run_track3b_wave9_rfd4 import MOTIF_HP16_CIF, MOTIF_LINEAR_CIF, SRC_HP16_CIF, SRC_LINEAR_CIF, W9_DIR
from score_sprint1_stage1 import evaluate_af3_dir_metrics


def _pt(res: gemmi.Residue, an: str) -> np.ndarray:
    p = res[an][0].pos
    return np.array([p.x, p.y, p.z], dtype=float)


def _norm(v: np.ndarray) -> float:
    return float(np.linalg.norm(v))


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    u = a - b
    v = c - b
    return float(math.degrees(math.acos(np.clip(np.dot(u, v) / (_norm(u) * _norm(v) + 1e-12), -1.0, 1.0))))


def _dihedral(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = -(p1 - p0)
    b1 = p2 - p1
    b2 = p3 - p2
    b1n = b1 / (_norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    return float(math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w))))


def _sliding_tm_score(ca1: np.ndarray, ca2: np.ndarray) -> float:
    """Ungapped multi-offset Kabsch TM-score (strict lower bound on true TM-align)."""
    l1, l2 = len(ca1), len(ca2)
    lnorm = max(l1, l2)
    d0 = max(0.5, 1.24 * ((lnorm - 15) ** (1.0 / 3.0)) - 1.8)
    best = 0.0
    for off in range(-l1 + 30, l2 - 29):
        i0 = max(0, -off)
        j0 = max(0, off)
        n = min(l1 - i0, l2 - j0)
        if n < 30:
            continue
        p = ca1[i0 : i0 + n] - ca1[i0 : i0 + n].mean(axis=0)
        q = ca2[j0 : j0 + n] - ca2[j0 : j0 + n].mean(axis=0)
        u, _, vt = np.linalg.svd(p.T @ q)
        r = vt.T @ u.T
        if np.linalg.det(r) < 0:
            vt[-1, :] *= -1
            r = vt.T @ u.T
        d = np.linalg.norm(p @ r.T - q, axis=-1)
        tm = float(np.sum(1.0 / (1.0 + (d / d0) ** 2)) / lnorm)
        if tm > best:
            best = tm
    return best


def _interchain_bb_hbs(model: gemmi.Model, ch_a: str = "A", ch_b: str = "B", cutoff: float = 3.5) -> int:
    o_a = np.array([_pt(r, "O") for r in model[ch_a] if "O" in r])
    n_a = np.array([_pt(r, "N") for r in model[ch_a] if "N" in r])
    o_b = np.array([_pt(r, "O") for r in model[ch_b] if "O" in r])
    n_b = np.array([_pt(r, "N") for r in model[ch_b] if "N" in r])
    return int(
        np.sum(np.linalg.norm(o_a[:, None, :] - n_b[None, :, :], axis=-1) <= cutoff)
        + np.sum(np.linalg.norm(n_a[:, None, :] - o_b[None, :, :], axis=-1) <= cutoff)
    )


def _catcher_nonlocal_bb_hbs(model: gemmi.Model, ch_a: str = "A", min_sep: int = 5, cutoff: float = 3.5) -> int:
    o_a = np.array([_pt(r, "O") for r in model[ch_a] if "O" in r])
    n_a = np.array([_pt(r, "N") for r in model[ch_a] if "N" in r])
    dmat = np.linalg.norm(o_a[:, None, :] - n_a[None, :, :], axis=-1)
    ii, jj = np.where(dmat <= cutoff)
    return sum(1 for i, j in zip(ii, jj) if abs(int(i) - int(j)) >= min_sep)


def _collect_w8_eval_results(prep_dir: Path) -> list[dict]:
    w8_cifs = sorted(
        Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8/rfd4_out").glob(
            "*/inference_samples/*/*_generated.cif"
        )
    )
    assert len(w8_cifs) == 512, f"Expected 512 Wave-8 CIFs, got {len(w8_cifs)}"
    hits = []
    for cp in w8_cifs:
        res = evaluate_wave9_backbone((cp, prep_dir))
        if res is not None:
            hits.append(res)
    return hits


if pytest is not None:
    @pytest.fixture(scope="module")
    def w8_eval_results(tmp_path_factory: pytest.TempPathFactory) -> list[dict]:
        """Evaluate all 512 real Wave-8 RFD4 CIFs through evaluate_wave9_backbone once."""
        return _collect_w8_eval_results(tmp_path_factory.mktemp("step01_w8_prep"))


def test_01_motif_linear14_and_hp16_catalytic_authenticity() -> None:
    """Confirm catalytic authenticity of MOTIF_LINEAR_CIF and MOTIF_HP16_CIF vs SRC_LINEAR_CIF / SRC_HP16_CIF."""
    for name, cif_p, asp_i, expected_len in (
        ("MOTIF_LINEAR_CIF", MOTIF_LINEAR_CIF, 8, 14),
        ("MOTIF_HP16_CIF", MOTIF_HP16_CIF, 13, 16),
    ):
        assert cif_p.exists(), f"Missing {cif_p}"
        m = gemmi.read_structure(str(cif_p))[0]
        assert len(m["A"]) == expected_len and len(m["B"]) == 2
        # L-chirality & CA-CB bond lengths on all non-GLY residues
        for ch in (m["A"], m["B"]):
            for r in ch:
                if all(a in r for a in ("N", "CA", "C", "CB")):
                    imp = _dihedral(_pt(r, "N"), _pt(r, "CA"), _pt(r, "C"), _pt(r, "CB"))
                    assert -135.0 <= imp <= -105.0, f"{name} bad L-chirality {r.name}: {imp}"
                    assert 1.48 <= _norm(_pt(r, "CB") - _pt(r, "CA")) <= 1.58

        rD, rK, rE = m["A"][asp_i - 1], m["B"][0], m["B"][1]
        ca, cb, cg, od1, od2 = _pt(rD, "CA"), _pt(rD, "CB"), _pt(rD, "CG"), _pt(rD, "OD1"), _pt(rD, "OD2")
        nz, oe1, oe2 = _pt(rK, "NZ"), _pt(rE, "OE1"), _pt(rE, "OE2")
        assert 1.48 <= _norm(cg - cb) <= 1.55
        assert 110.0 <= _angle(ca, cb, cg) <= 116.0
        assert abs(_dihedral(cg, cb, od1, od2)) < 1.0  # planar carboxylate
        d_k_cg = _norm(nz - cg)
        d_e_d = min(_norm(p - q) for p in (oe1, oe2) for q in (od1, od2))
        d_e_k = min(_norm(p - nz) for p in (oe1, oe2))
        n_pl = np.cross(od1 - cg, od2 - cg)
        n_pl /= _norm(n_pl)
        oop = float(math.degrees(math.asin(np.clip(abs(np.dot((nz - cg) / d_k_cg, n_pl)), 0.0, 1.0))))
        assert 2.50 <= d_k_cg <= 2.70
        assert 2.40 <= d_e_d <= 2.60
        assert d_e_k >= 3.55  # 3.591 A (avoids Lys-Glu salt bridge)
        assert oop >= 70.0   # 73.0 deg Burgi-Dunitz pi* attack

    # Confirm hp16 B9 GLY Type II beta-turn (alpha-L), 8 intra-tag HBs, cleft-face graft & zero clash
    m_hp = gemmi.read_structure(str(MOTIF_HP16_CIF))[0]
    assert m_hp["A"][8].name == "GLY"
    phi_g9 = _dihedral(_pt(m_hp["A"][7], "C"), _pt(m_hp["A"][8], "N"), _pt(m_hp["A"][8], "CA"), _pt(m_hp["A"][8], "C"))
    psi_g9 = _dihedral(_pt(m_hp["A"][8], "N"), _pt(m_hp["A"][8], "CA"), _pt(m_hp["A"][8], "C"), _pt(m_hp["A"][9], "N"))
    assert 50.0 <= phi_g9 <= 80.0 and 0.0 <= psi_g9 <= 35.0  # +65.3, +15.5 deg
    span_hp = _norm(_pt(m_hp["A"][0], "CA") - _pt(m_hp["A"][-1], "CA"))
    assert 4.5 <= span_hp <= 6.5  # 5.39 A

    # Confirm SRC_HP16_CIF native triad was non-catalytic (proving Spy003 graft was necessary)
    m_src_hp = gemmi.read_structure(str(SRC_HP16_CIF))[0]
    nz_s = _pt(m_src_hp["A"]["95"][0], "NZ")
    oe_s = [_pt(m_src_hp["A"]["87"][0], a) for a in ("OE1", "OE2")]
    d_ek_native = min(_norm(p - nz_s) for p in oe_s)
    assert d_ek_native < 3.0  # 2.807 A native Lys-Glu salt bridge


def test_02_annotated_theozyme_cifs_lc_sizing_and_hp16_cysprob_quirk() -> None:
    """Verify RFD4 L_c absorption (L_c == lc), clean _struct_conn, C_CATH, and hp16 A9 cys_prob quirk."""
    # 1. Verify actual generated L_c == lc across Wave-7 & Wave-8 (unindexed B1/B2 absorbed into lc)
    for sub in sorted(Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8/rfd4_out").iterdir()):
        expected_lc = int([tok[1:] for tok in sub.name.split("_") if tok.startswith("L") and tok[1:].isdigit()][0])
        cif = sorted((sub / "inference_samples").rglob("*_generated.cif"))[0]
        m = gemmi.read_structure(str(cif))[0]
        lens = sorted(len(c) for c in m)
        assert lens == [14, expected_lc], f"{sub.name}: expected [14, {expected_lc}], got {lens}"

    # 2. Verify _struct_conn is solely expandable segment B/0 -> B/1 LYS N (0 spurious triad bonds)
    for cname in ("w9a_polyala14_L108_260x_theozyme.cif", "w9b_hp16_L108_uncond_theozyme.cif"):
        blk = gemmi.cif.read_file(str(W9_DIR / "inputs" / cname)).sole_block()
        sc = blk.get_mmcif_category("_struct_conn.")
        assert len(sc["id"]) == 1
        assert sc["ptnr1_label_asym_id"][0] == "B" and sc["ptnr2_label_asym_id"][0] == "B"
        assert sc["ptnr1_label_seq_id"][0] == "0" and sc["ptnr2_label_seq_id"][0] == "1"

    # 3. Confirm minor quirk at run_track3b_wave9_rfd4.py:314: hp16 fixed A/9 GLY has cys_prob=0.0 instead of nan
    blk_hp = gemmi.cif.read_file(str(W9_DIR / "inputs" / "w9b_hp16_L108_uncond_theozyme.cif")).sole_block()
    asite = blk_hp.get_mmcif_category("_atom_site.")
    g9_rows = [
        i for i in range(len(asite["id"]))
        if asite["auth_asym_id"][i] == "A" and asite["auth_seq_id"][i] == "9"
    ]
    assert g9_rows
    assert asite["condition_sequence_1_residue"][g9_rows[0]] == "GLY"
    assert asite["condition_sequence-probability-CYS_1_residue"][g9_rows[0]] == "0.0"


def test_03_wave9_mkdssp_silent_crash_destroys_ss_diversity(w8_eval_results: list[dict]) -> None:
    """Confirm P0 CRITICAL: mkdssp is absent on work -> 100% of Wave-9 backbones misclassified as alpha_beta."""
    assert shutil.which("mkdssp") is None
    assert len(w8_eval_results) == 91
    w9_ss = {}
    true_ss = {}
    for h in w8_eval_results:
        w9_ss[h["ss_class"]] = w9_ss.get(h["ss_class"], 0) + 1
        m = gemmi.read_structure(h["pdb"])[0]
        _, _, cls_t = classify_ss_from_chain(m["A"])
        true_ss[cls_t] = true_ss.get(cls_t, 0) + 1

    print(f"\n[TEST-03] Wave-9 mkdssp ss_class={w9_ss} vs true phi/psi ss_class={true_ss}")
    assert w9_ss == {"alpha_beta": 91}
    assert true_ss["all_alpha"] >= 35 and true_ss["all_beta"] >= 5 and true_ss["alpha_beta"] >= 35


def test_04_wave9_missing_exit_cone_and_rasa_gates(w8_eval_results: list[dict]) -> None:
    """Confirm P0 CRITICAL: evaluate_wave9_backbone leaks exit-cone failures (17.6%) and exposed triads (28.6% >0.25)."""
    n_exit_fail = 0
    min_exit_ang = 999.0
    n_rasa_gt025 = 0
    n_rasa_gt010 = 0
    for h in w8_eval_results:
        cone = score_exit_cone(h["pdb"], catcher_chain="A", tag_chain="B")
        if not cone["exit_cone_pass"]:
            n_exit_fail += 1
            min_exit_ang = min(min_exit_ang, cone["catcher_exit_angle_deg"])
        if h["mean_rasa"] > 0.25:
            n_rasa_gt025 += 1
        if h["mean_rasa"] > 0.10:
            n_rasa_gt010 += 1

    print(f"\n[TEST-04] Leaked exit_cone_pass==False: {n_exit_fail}/{len(w8_eval_results)} (min_ang={min_exit_ang:.2f} deg); mean_rasa>0.25: {n_rasa_gt025}/{len(w8_eval_results)}; >0.10: {n_rasa_gt010}/{len(w8_eval_results)}")
    assert n_exit_fail == 16 and min_exit_ang < 60.0
    assert n_rasa_gt025 == 26 and n_rasa_gt010 == 72


def test_05_wave9_missing_zipping_core_bbhb_and_hp16_guards(w8_eval_results: list[dict]) -> None:
    """Confirm P1 HIGH: evaluate_wave9_backbone leaks 0-HB non-zipping tags, <7 non-local core HBs, and lacks hp16 checks."""
    inter_hbs = []
    nonlocal_by_ss: dict[str, list[int]] = {}
    for h in w8_eval_results:
        m = gemmi.read_structure(h["pdb"])[0]
        inter_hbs.append(_interchain_bb_hbs(m))
        _, _, cls_t = classify_ss_from_chain(m["A"])
        nonlocal_by_ss.setdefault(cls_t, []).append(_catcher_nonlocal_bb_hbs(m))

    n_zero_hb = sum(x == 0 for x in inter_hbs)
    n_le4_hb = sum(x <= 4 for x in inter_hbs)
    n_lt7_core = sum(x < 7 for vals in nonlocal_by_ss.values() for x in vals)
    n_lt7_beta = sum(x < 7 for cls, vals in nonlocal_by_ss.items() if cls != "all_alpha" for x in vals)
    print(f"\n[TEST-05] Inter-chain BB HBs: ==0: {n_zero_hb}/91, <=4: {n_le4_hb}/91 | Catcher non-local HBs <7: total={n_lt7_core}/91, non-alpha={n_lt7_beta}/49")
    assert n_zero_hb == 12 and n_le4_hb == 35 and n_lt7_core == 28

    # Confirm hp16 branch in build_wave9_af3_manifest.py:230-235 skips span/hairpin/B9 checks entirely
    src = (SCRIPTS_DIR / "build_wave9_af3_manifest.py").read_text()
    assert 'if not is_hp16:' in src
    assert 'is_hp16 = "hp16" in cif_p.as_posix().lower()' in src


def test_06_approx_tm_score_index_shift_failure() -> None:
    """Confirm P0 CRITICAL: 1-aa index shift of identical fold drops approx_tm_score below 0.55 novelty threshold."""
    w8_ref_dir = REF_HOLO_DIRS[2]
    ca_ref = _extract_ca_coords(Path(evaluate_af3_dir_metrics(w8_ref_dir)["best_cif"]), "A")
    tm_s0 = approx_tm_score(ca_ref, ca_ref)
    tm_s1 = approx_tm_score(ca_ref, ca_ref[1:])
    tm_s2 = approx_tm_score(ca_ref, ca_ref[2:])
    tm_s5 = approx_tm_score(ca_ref, ca_ref[5:])
    slide_s1 = _sliding_tm_score(ca_ref, ca_ref[1:])
    slide_s5 = _sliding_tm_score(ca_ref, ca_ref[5:])
    print(f"\n[TEST-06] approx_tm_score shift=0/1/2/5: {tm_s0:.4f}/{tm_s1:.4f}/{tm_s2:.4f}/{tm_s5:.4f} vs sliding_TM shift=1/5: {slide_s1:.4f}/{slide_s5:.4f}")
    assert tm_s0 > 0.999
    assert tm_s1 < 0.55 and slide_s1 > 0.98
    assert tm_s5 < 0.25 and slide_s5 > 0.94


def test_07_wave9_preaf3_coupled_dyad_and_tagmode_quota() -> None:
    """Confirm P1 HIGH: Wave-9 pre-AF3 ranking uses unpatched propka_v21_pass (no coupled dyad) and no tag_mode quota."""
    src = (SCRIPTS_DIR / "build_wave9_af3_manifest.py").read_text()
    assert 'cand.get("propka_v21_pass", False)' in src
    assert "pka_dyad_high" not in src
    assert "surv_by_ss" in src and "tag_mode" not in src.split("surv_by_ss")[1].split("seeds =")[0]


def test_08_natural_splits_and_bb08_boundaries_cutscar_and_exit_cone() -> None:
    """Confirm natural split (A0A9X2H4H0_402, E6MHV8_500) cut-scars, exit-cone failures, TSV bug, and bb08 cleft metrics."""
    afdb_cache = Path("<DATA_ROOT>/peptide_tag/data_track5_natural_backup/afdb_cache")
    # 1. AFDB boundary & cut-scar checks
    r_a0 = evaluate_exhaustive_candidate(afdb_cache / "AF-A0A9X2H4H0-F1-model_v6.pdb", uniprot="A0A9X2H4H0", dom_start=402, dom_end=509, pfam="PF19407")
    r_e6 = evaluate_exhaustive_candidate(afdb_cache / "AF-E6MHV8-F1-model_v6.pdb", uniprot="E6MHV8", dom_start=500, dom_end=604, pfam="PF05738")
    assert r_a0 is not None and r_e6 is not None
    assert r_a0["pass_cut_scar"] and r_a0["n_cut_scar_hydro"] == 1 and r_a0["delta_hydro_sasa"] < 100.0
    assert not r_a0["pass_all"] and r_a0["reject_reason"] == "RASA_GT_0.05" and r_a0["mean_triad_rasa"] > 0.06
    assert r_e6["pass_all"] and r_e6["pass_cut_scar"] and r_e6["n_cut_scar_hydro"] == 1 and r_e6["delta_hydro_sasa"] < 200.0

    # 2. Confirm catalog TSV acid_type corruption for E6MHV8_500
    tsv_p = Path("<DATA_ROOT>/protein-design/peptide_tag/results/r1_final_sprints/natural_isopeptide_catalog_2026-12-16/exhaustive_full_summary.tsv")
    with tsv_p.open() as fh:
        e6_row = next(r for r in csv.DictReader(fh, delimiter="\t") if r["uniprot"] == "E6MHV8" and r["dom_start"] == "500")
    assert e6_row["asx_type"] == "ASN" and e6_row["acid_type"] == "ASN" and e6_row["glu_type"] == "GLU"

    # 3. Confirm AF3 holo exit_cone failures on all 3 natural split leads vs PASS on Spy003 & bb08
    cone_a0 = score_exit_cone("<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/af3_preds/A0A9X2H4H0_402__holo_paired/A0A9X2H4H0_402__holo_paired_model.cif", "A", "B")
    cone_ts = score_exit_cone("<DATA_ROOT>/peptide_tag/runs/exh_miner_batch2_af3_2026-12-17/af3_preds/A0A9X2H4H0_402_Tsteer2__holo_paired/A0A9X2H4H0_402_Tsteer2__holo_paired_model.cif", "A", "B")
    cone_e6 = score_exit_cone("<DATA_ROOT>/peptide_tag/runs/exh_miner_batch2_af3_2026-12-17/af3_preds/E6MHV8_500__holo_paired/E6MHV8_500__holo_paired_model.cif", "A", "B")
    assert not cone_a0["exit_cone_pass"] and 85.0 < cone_a0["catcher_exit_angle_deg"] < 90.0
    assert not cone_ts["exit_cone_pass"] and 80.0 < cone_ts["catcher_exit_angle_deg"] < 85.0
    assert not cone_e6["exit_cone_pass"] and 85.0 < cone_e6["catcher_exit_angle_deg"] < 90.0

    # 4. Confirm bb08 AF3 holo passes exit_cone & hairpin geometry, with elevated apo cleft hydro exposure & tight az21 clrN
    res3_cif = sorted(f for f in Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1").rglob("*res3_D41S_K43E*holo*_model.cif") if "seed-" not in f.name)[0]
    az21_cif = sorted(f for f in Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1").rglob("*az21_dc3_E78Q*holo*_model.cif") if "seed-" not in f.name)[0]
    cone_r3 = score_exit_cone(res3_cif, "A", "B")
    cone_az = score_exit_cone(az21_cif, "A", "B")
    assert cone_r3["exit_cone_pass"] and cone_r3["is_hairpin"] and cone_r3["catcher_exit_angle_deg"] > 150.0
    assert cone_az["exit_cone_pass"] and cone_az["is_hairpin"] and cone_az["min_term_clear_N_A"] < 4.5
    print(f"\n[TEST-08] Natural exits: A0={cone_a0['catcher_exit_angle_deg']}deg, Tsteer2={cone_ts['catcher_exit_angle_deg']}deg, E6={cone_e6['catcher_exit_angle_deg']}deg (ALL <90deg FAIL) | bb08 res3/az21: {cone_r3['catcher_exit_angle_deg']}/{cone_az['catcher_exit_angle_deg']}deg PASS (az21 clrN={cone_az['min_term_clear_N_A']}A)")


def main() -> int:
    tmp_dir = Path(tempfile.mkdtemp(prefix="step01_audit_"))
    try:
        w8_hits = _collect_w8_eval_results(tmp_dir)
        tests = [
            ("test_01_motif_linear14_and_hp16_catalytic_authenticity", lambda: test_01_motif_linear14_and_hp16_catalytic_authenticity()),
            ("test_02_annotated_theozyme_cifs_lc_sizing_and_hp16_cysprob_quirk", lambda: test_02_annotated_theozyme_cifs_lc_sizing_and_hp16_cysprob_quirk()),
            ("test_03_wave9_mkdssp_silent_crash_destroys_ss_diversity", lambda: test_03_wave9_mkdssp_silent_crash_destroys_ss_diversity(w8_hits)),
            ("test_04_wave9_missing_exit_cone_and_rasa_gates", lambda: test_04_wave9_missing_exit_cone_and_rasa_gates(w8_hits)),
            ("test_05_wave9_missing_zipping_core_bbhb_and_hp16_guards", lambda: test_05_wave9_missing_zipping_core_bbhb_and_hp16_guards(w8_hits)),
            ("test_06_approx_tm_score_index_shift_failure", lambda: test_06_approx_tm_score_index_shift_failure()),
            ("test_07_wave9_preaf3_coupled_dyad_and_tagmode_quota", lambda: test_07_wave9_preaf3_coupled_dyad_and_tagmode_quota()),
            ("test_08_natural_splits_and_bb08_boundaries_cutscar_and_exit_cone", lambda: test_08_natural_splits_and_bb08_boundaries_cutscar_and_exit_cone()),
        ]
        passed = 0
        for name, fn in tests:
            fn()
            passed += 1
            print(f"PASS {name}", flush=True)
        print(f"\nALL {passed}/{len(tests)} STEP-1 REAL-ARTIFACT VERIFICATION TESTS PASSED.", flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
