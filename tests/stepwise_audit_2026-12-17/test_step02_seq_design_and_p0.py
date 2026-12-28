"""Reproducible Step-2 Hostile-Forensic Verification Suite (2026-12-17).

Non-destructive read-only tests against real on-disk artifacts on `work`
confirming Step 2 (SolubleMPNN T=0.25/0.20, ToxSynFilter, Pillar 0 Hygiene,
Solubility/Aggregation Proxies, and FTO EP 2 534 484 B1 [0039]) findings.
"""
from __future__ import annotations

import csv
import json
import sys
import tempfile
from pathlib import Path

import pytest

WORK_ROOT = Path("<DATA_ROOT>/peptide_tag")
for _p in (
    WORK_ROOT / "scripts" / "r1_final_sprints",
    WORK_ROOT / "scripts" / "xval_sota",
    WORK_ROOT / "scripts" / "denovo_bakeoff_v21",
):
    if _p.exists() and str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

pytestmark = pytest.mark.skipif(
    not WORK_ROOT.exists(),
    reason="Real-artifact tests must be executed on compute node `work` (<DATA_ROOT>/peptide_tag).",
)


def test_bug1_wave9_hp16_parser_100pct_deadlock():
    """Confirm build_wave7_af3_manifest._parse_mpnn_seqs drops 100% of valid hp16 (B13=D, B9=G) sequences."""
    from build_wave7_af3_manifest import _parse_mpnn_seqs

    # Valid FTO-clean, 0-Cys, ToxSyn-clean Catcher (qC = -6) + valid hp16 Tag (B9=G fixed, B13=D reactive, qT = +2)
    cseq = (
        "AVTLQVRGTYSDQVNELAKILRQAVQDLGVTIQVRGTYSDQVNELAKILRQAVQDLGV"
        "TIQVRGTYSDQVNELAKILRQAVQDLGVTIQVRGTYSDQVNELAKILR"
    )
    # Case A: B8 != 'D' (typical hp16) -> rejected by tseq[7] != 'D'
    tseq_a = "RVSYRVSEGTYSDQVQ"  # 1-idx B8='E', B9='G', B13='D'
    # Case B: B8 == 'D' -> since B9 is fixed 'G', tseq[7:9]=='DG' -> rejected by tseq[7:9] == 'DG'
    tseq_b = "RVSYRVSDGTYSDQVQ"  # 1-idx B8='D', B9='G', B13='D'
    assert len(tseq_a) == 16 and tseq_a[8] == "G" and tseq_a[12] == "D"
    assert len(tseq_b) == 16 and tseq_b[8] == "G" and tseq_b[12] == "D"

    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "hp16.fa"
        fa.write_text(
            f">native, score=1.0, overall_confidence=0.50\n{cseq}:{tseq_a}\n"
            f">T=0.25, sample=1, overall_confidence=0.45\n{cseq}:{tseq_a}\n"
            f">T=0.25, sample=2, overall_confidence=0.45\n{cseq}:{tseq_b}\n"
        )
        parsed = _parse_mpnn_seqs(Path(td), "hp16_deadlock_test")
        assert parsed == [], f"Expected 0% deadlock on hp16, got {len(parsed)}"


def test_bug2_wave9_omit_map_misses_asp_triad_neighbors():
    """Confirm build_omit_per_residue_json_w9 leaves residues <3.5 A from Asp B8 unmasked."""
    import gemmi
    import numpy as np
    from build_wave9_af3_manifest import build_omit_per_residue_json_w9

    prep_dir = WORK_ROOT / "runs/w8_unmined_af3_2026-12-17/work/prep_pdbs"
    pdbs = sorted(prep_dir.glob("*.pdb"))[:3]
    assert len(pdbs) == 3

    total_unmasked_lt35 = 0
    with tempfile.TemporaryDirectory() as td:
        for idx, pdb_p in enumerate(pdbs):
            st = gemmi.read_structure(str(pdb_p))[0]
            ik = next(i + 1 for i, r in enumerate(st["A"]) if r.name == "LYS")
            ie = next(i + 1 for i, r in enumerate(st["A"]) if r.name == "GLU")
            om_p = Path(td) / f"om_{idx}.json"
            build_omit_per_residue_json_w9(pdb_p, ik, ie, 8, False, om_p)
            om = json.loads(om_p.read_text())
            rd = st["B"][7]
            d_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in rd if a.name in ("CG", "OD1", "OD2")])
            for i, r in enumerate(st["A"], 1):
                if i in (ik, ie) or f"A{i}" in om:
                    continue
                pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
                if float(np.linalg.norm(pts[:, None, :] - d_pts[None, :, :], axis=-1).min()) < 3.5:
                    total_unmasked_lt35 += 1
    assert total_unmasked_lt35 >= 5, f"Expected >=5 unmasked Catcher residues <3.5 A from Asp B8, got {total_unmasked_lt35}"


def test_bug3_check_p0_hygiene_misses_nglyc_furin_ds_and_upstream_ng():
    """Confirm check_p0_seq_hygiene_v21 fails to catch N-glycan, furin, reactive DS, and i0-2 NGN."""
    from score_v21_pipeline import check_p0_seq_hygiene_v21

    # 1) Canonical N-glycan (NLT) + canonical furin (RKKR) on Catcher & Tag
    ok_nf, fails_nf = check_p0_seq_hygiene_v21("AAAAANLTAAAARKKRAAAA", "AAANLTADAAAARKKR", "Lys-Asp", ("A", 14), ("B", 8))
    assert ok_nf is True and fails_nf == []

    # 2) Reactive DS on w8_L104 Tag (D8-S9) is neither flagged nor logged
    ok_ds, fails_ds = check_p0_seq_hygiene_v21("AAAAAKAAAAEAAAA", "MKKITAIDSVIKEA", "Lys-Asp", ("A", 6), ("B", 8))
    assert ok_ds is True and fails_ds == []

    # 3) Upstream NG directly adjacent to reactive Asn (i0-2..i0 = 'NGN' at pos 8..10, reactive Asn=10)
    ok_ngn, fails_ngn = check_p0_seq_hygiene_v21("AAAAAKAAAAEAAAA", "AAAAAAANGNAAAA", "Lys-Asn", ("A", 6), ("B", 10))
    # Caught ONLY by global `"NG" in tag_seq`, NOT by REACTIVE_ASN_NG_NS; on Catcher-Asn it would slip through!
    assert "REACTIVE_ASN_NG_NS" not in fails_ngn
    ok_c_ngn, fails_c_ngn = check_p0_seq_hygiene_v21("AAAAANGNAAAEAAA", "AAAAAAAKAAAAAA", "Lys-Asn", ("B", 8), ("A", 8))
    assert ok_c_ngn is True and fails_c_ngn == []


def test_bug4_stage1a_holo_vs_apo_dh_ppc_divergence():
    """Confirm scoring holo Chain A instead of apo1x flips res3 DH_neg across 600 A^2 and underestimates az21 PPC."""
    from run_p3_solpatch_xval import _score_single_structure, get_cleft_resseqs

    p = WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds"
    res3_h = next((p / "res3_D41S_K43E_0cys__T2_WT__holo").glob("*_model.cif"))
    res3_a = next((p / "res3_D41S_K43E_0cys__apo1x").glob("*_model.cif"))
    az21_h = next((p / "az21_dc3_E78Q_0cys__T2_WT__holo").glob("*_model.cif"))
    az21_a = next((p / "az21_dc3_E78Q_0cys__apo1x").glob("*_model.cif"))

    def _run(cif, cleft):
        return _score_single_structure({
            "group": "t", "item_id": cif.stem, "model_label": "top1", "cif_path": str(cif),
            "cleft_res": list(cleft), "pdb2pqr_bin": "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pdb2pqr",
            "apbs_bin": None, "use_apbs": False,
        })

    r3_cl = get_cleft_resseqs(res3_h)
    r3_h_res = _run(res3_h, r3_cl)
    r3_a_res = _run(res3_a, r3_cl)
    assert r3_h_res["dh_max_neg_patch_A2"] < 600.0
    assert r3_a_res["dh_max_neg_patch_A2"] > 600.0

    a21_cl = get_cleft_resseqs(az21_h)
    a21_h_res = _run(az21_h, a21_cl)
    a21_a_res = _run(az21_a, a21_cl)
    assert a21_a_res["dh_max_pos_patch_A2"] - a21_h_res["dh_max_pos_patch_A2"] > 150.0


def test_bug5_a3d_and_camsol_dead_thresholds_on_n29_xval_panel():
    """Confirm spec_v30 A3D>1.5, CamSol_min7<-1.0, and CamSol_struct_poor_frac trigger on 0/29 panel proteins."""
    panel_p = WORK_ROOT / "results/xval_sota/p3_solpatch_panel.tsv"
    with panel_p.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    struct_rows = [r for r in rows if int(r["n_models"]) > 0]
    assert len(struct_rows) == 29

    max_a3d = max(float(r["A3D_noncleft_max"]) for r in struct_rows)
    min_camsol7 = min(float(r["CamSol_min7"]) for r in struct_rows)
    max_poor = max(float(r["CamSol_struct_poor_frac"]) for r in struct_rows)
    assert max_a3d < 0.35, f"max A3D_noncleft_max={max_a3d}"
    assert min_camsol7 > -0.75, f"min CamSol_min7={min_camsol7}"
    assert max_poor == 0.0, f"max CamSol_struct_poor_frac={max_poor}"


def test_bug6_fto_nw_length_dilution_and_finalists_win20():
    """Confirm compute_fto_identities passes 100%-identical fragments of long blacklist proteins (<30%)."""
    from score_bakeoff_filters import BLACKLIST_CATCHERS, max_sliding_window_id
    from sprint2_utils import EXTRA_BLACKLIST_CATCHERS, compute_fto_identities

    frag_cpe = EXTRA_BLACKLIST_CATCHERS["4MKM_Cpe0147"][:100]
    frag_spy0128 = EXTRA_BLACKLIST_CATCHERS["3B2M_Spy0128"][:85]
    id_cpe, _ = compute_fto_identities(frag_cpe, "AAAAAAAAAAAAAA")
    id_spy, _ = compute_fto_identities(frag_spy0128, "AAAAAAAAAAAAAA")
    assert id_cpe < 0.30, f"Expected dilution <0.30, got {id_cpe}"
    assert id_spy < 0.30, f"Expected dilution <0.30, got {id_spy}"

    # Verify all 5 de novo + 2 natural finalists are <70% on 20-aa ungapped window vs BLACKLIST_CATCHERS
    finalist_seqs = {
        "bb08_res3": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES",
        "bb08_az21": "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKQQGDTVSAEESKEQFIEKIKKFVEILKQS",
        "w7_L98": "IKYEELPEGIPDSGILEFENKEEAYEFLKKHGLEILDELELDGVTYIKAANLEGLDEKEKELYYEAAKYWFKLIKEGKSPEKAHEEELKYLEKLFKEL",
        "w8_L104_Y66F": "MTYKITLKIYDENGNLIDEKELSASSLEELLELEFEYLKPYLESMKPGEIFVKVINYDDSEINKKFLELVKEKLPEYLKSLGFELLSEEENKEKGEYTMTYKKL",
        "A0A9X2": "FSVAKELSGVDAADLADGTAFQVRYVALEPGGTVATGVLALNPDGTPASPADDFPFGTRVTLVEIAPSDDVLPPELAWTDVTWSGDTTFVIDAT",
        "E6MHV8_500": "ITVEKKWEGDSESNRPANIRFRLYRIKNGDTEHKEPYRDAQGNTIFTLNAGNWRKTFEGLIAKSGTDSYTYEVEEISVPNGYVVSYSESTG",
    }
    for name, seq in finalist_seqs.items():
        w20 = max(max_sliding_window_id(seq, b, win=20) for b in BLACKLIST_CATCHERS.values())
        assert w20 <= 0.50, f"{name} win20={w20}"


def test_bug7_finalists_toxsyn_and_w8_unmined_yield():
    """Confirm 4/4 active de novo finalists violate ToxSyn (K+E>=30% & R=0%) and w8_unmined parse yield <4%."""
    from build_wave7_af3_manifest import _parse_mpnn_seqs

    denovo = {
        "bb08_res3": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES",
        "bb08_az21": "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKQQGDTVSAEESKEQFIEKIKKFVEILKQS",
        "w7_L98": "IKYEELPEGIPDSGILEFENKEEAYEFLKKHGLEILDELELDGVTYIKAANLEGLDEKEKELYYEAAKYWFKLIKEGKSPEKAHEEELKYLEKLFKEL",
        "w8_L104_Y66F": "MTYKITLKIYDENGNLIDEKELSASSLEELLELEFEYLKPYLESMKPGEIFVKVINYDDSEINKKFLELVKEKLPEYLKSLGFELLSEEENKEKGEYTMTYKKL",
    }
    for name, seq in denovo.items():
        ke = 100.0 * (seq.count("K") + seq.count("E")) / len(seq)
        arg = 100.0 * seq.count("R") / len(seq)
        assert ke >= 30.0 and arg == 0.0, f"{name}: KE={ke:.1f}%, R={arg:.1f}%"

    w8u_des = WORK_ROOT / "runs/w8_unmined_af3_2026-12-17/work/designs"
    tot = parsed = 0
    for fa in sorted(w8u_des.glob("*/sol_mpnn_t010/seqs/*.fa")):
        lines = [l.strip() for l in fa.read_text().splitlines() if l.strip() and not l.startswith(">")]
        tot += max(0, len(lines) - 1)
        parsed += len(_parse_mpnn_seqs(fa.parent, fa.parent.parent.parent.name))
    assert tot > 0 and (parsed / tot) < 0.05
