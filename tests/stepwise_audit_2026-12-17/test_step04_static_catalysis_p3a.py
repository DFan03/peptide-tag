"""
Step 4 (Static Catalytic Pre-Screening — Pillar 3A) Hostile-Forensic Verification Suite.

Non-destructive, real-artifact deterministic verification tests covering:
  1. PROPKA3 3-seed coupled dyad (`run_propka_3seed_v30`), `ctl_spy001_e77d` false pass,
     uncoupled `max(pKa_E, pKa_D)` edge case, and unvalidated residue identity bugs.
  2. 100%-burial over-burial double-charge artifact (`w7_L98`, `w8_L104_Y66F`),
     `w8_L104_WT` Y66 swap, `pka_acid_span` unswapped bug, and `Lys-Asn` (`E6MHV8_500`).
  3. `AIMNet2` missing `nh_ok` schema bug (`run_stage1a_v21_batch.py:208`), vacuum
     false veto on `A0A9X2H4H0_402`, and `HIS 84` stripping in `w7_L98`.
  4. `3D-RISM <= 0.65` & `pKAI` unwired gap in Stage-1A + exact N=23 dynamic-flood FNR.

Run on `work` CPU (zero GPU touch):
  <DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pytest -v -s tests/stepwise_audit_2026-12-17/test_step04_static_catalysis_p3a.py
"""
from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
from pathlib import Path

import gemmi

WORK_REPO = Path("<DATA_ROOT>/peptide_tag")
if str(WORK_REPO / "scripts" / "r1_final_sprints") not in sys.path:
    sys.path.insert(0, str(WORK_REPO / "scripts" / "r1_final_sprints"))

import score_v21_pipeline as sv  # noqa: E402

TMP_DIR = Path("<DATA_ROOT>/tmp/step4_pytest_audit")
TMP_DIR.mkdir(parents=True, exist_ok=True)


def test_01_ctl_spy001_e77d_false_pass_in_propka_v30():
    """[BUG-1a] Verified DEAD/FAIL mutant ctl_spy001_e77d falsely passes run_propka_3seed_v30."""
    hdir = WORK_REPO / "xval_tier1" / "af3_preds" / "af3_holo_spy001_e77d"
    assert hdir.exists(), f"Missing {hdir}"
    res = sv.run_propka_3seed_v30(
        hdir, ("A", 34), ("B", 7), ("A", 80), "Lys-Asp", TMP_DIR, "t01_e77d"
    )
    print("\n[T01 ctl_spy001_e77d]", res)
    assert res["n_seeds"] == 3
    assert res["pka_dyad_high_med"] >= 5.8
    assert res["pka_dyad_low_med"] <= 5.5
    assert res["pka_lys_med"] - res["pka_dyad_high_med"] <= 3.5
    # Confirmed bug: DEAD/FAIL catalytic mutant returns propka_v30_pass == True!
    assert res["propka_v30_pass"] is True


def test_02_unvalidated_resname_in_propka_and_cat_comp():
    """[BUG-1c] Neither _PROPKA_SUBPROC_CODE nor check_cat_comp_v21 validates triad residue identities."""
    # Real control ctl_snoopjr_dogc_nonreactive has LYS at A:12 (passed as asx_ref in manifest)
    hdir = WORK_REPO / "xval_tier1" / "af3_preds" / "af3_holo_snoopjr_dogc_bad"
    assert hdir.exists(), f"Missing {hdir}"
    c0 = next(hdir.glob("seed-101_sample-0/*_model.cif"))
    st = gemmi.read_structure(str(c0))[0]
    r_a12 = [r for r in st["A"] if r.seqid.num == 12][0]
    assert r_a12.name == "LYS", f"Expected LYS at A:12, got {r_a12.name}"

    pk = sv.run_propka_v21(c0, ("B", 9), ("A", 12), ("A", 73), "Lys-Asn", TMP_DIR, "t02_badres")
    print("\n[T02 ctl_snoopjr_dogc_bad A:12=LYS as asx_ref]", pk)
    # Confirmed bug: find_grp matched LYS as asx_ref and returned pka_asx ~ 10.8!
    assert math.isfinite(pk["pka_asx"]) and pk["pka_asx"] > 9.0

    # Also prove check_cat_comp_v21 accepts a LYS as asx_ref (because LYS has atom CG!)
    cc = sv.check_cat_comp_v21(c0, ("B", 9), ("A", 12), ("A", 73), max_d_k_cg=99.0, max_d_e_d=99.0)
    print("[T02 check_cat_comp_v21 on LYS-as-asx]", cc)
    assert cc["cat_comp_ok"] is True


def test_03_uncoupled_max_dyad_and_w8_wt_spectator_bypass():
    """[BUG-1b] Unconditional max(pKa_E, pKa_D) passes even uncoupled Glu & passes Y66-poisoned w8_L104 WT."""
    # (a) Synthetic uncoupled-Glu test built from real ctl_spy003 top-1 CIF:
    # Shift Glu80 sidechain (OE1, OE2, CD, CG) +12 A into bulk solvent while leaving Lys34 + Asp10 intact.
    spy_cif = next((WORK_REPO / "xval_tier1" / "af3_preds" / "af3_holo_spy003").glob("seed-202_sample-0/*_model.cif"))
    st = gemmi.read_structure(str(spy_cif))
    for r in st[0]["A"]:
        if r.seqid.num == 80:
            for a in r:
                if a.name in ("CG", "CD", "OE1", "OE2"):
                    a.pos = gemmi.Position(a.pos.x + 12.0, a.pos.y + 12.0, a.pos.z + 12.0)
    unc_dir = TMP_DIR / "uncoupled_spy003"
    (unc_dir / "seed-101_sample-0").mkdir(parents=True, exist_ok=True)
    unc_cif = unc_dir / "seed-101_sample-0" / "unc_model.cif"
    st.make_mmcif_document().write_file(str(unc_cif))
    # Run PROPKA3 on uncoupled spy003: Glu80 drops to ~4.5 (bulk), while Asp10 stays buried (~6.8)!
    pk_unc = sv.run_propka_v21(unc_cif, ("A", 34), ("B", 10), ("A", 80), "Lys-Asp", TMP_DIR, "t03_unc")
    v30_unc = sv.run_propka_3seed_v30(unc_dir, ("A", 34), ("B", 10), ("A", 80), "Lys-Asp", TMP_DIR, "t03_unc30", seeds=(101,))
    print("\n[T03a Uncoupled Glu80 (+12A solvent) on ctl_spy003]", pk_unc, "->", v30_unc)
    assert pk_unc["pka_acid"] < 5.0, "Solvent-shifted Glu80 should have bulk pKa < 5.0"
    assert pk_unc["propka_v21_pass"] is False
    # Check whether max(pKa_E, pKa_D) inflates dyad_high above Glu80
    assert v30_unc["pka_dyad_high_med"] > pk_unc["pka_acid"]

    # (b) Real w8_L104_310x_48_s5_WT (contains Y66 spectator depressing Glu34 to 4.11 in s101 & 3.40 in s303)
    w8_wt = next((WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave8").glob("**/*L104_310x_48_s5__holo"))
    v30_wt = sv.run_propka_3seed_v30(w8_wt, ("A", 53), ("B", 8), ("A", 34), "Lys-Asp", TMP_DIR, "t03_w8wt")
    print("[T03b w8_L104_310x_48_s5_WT v30]", v30_wt)
    assert v30_wt["pka_acid_med"] < 4.5  # raw Glu34 is 4.11
    assert v30_wt["pka_dyad_high_med"] > 9.0
    assert v30_wt["propka_v30_pass"] is True
    # Also confirm fake span bug: pka_acid_span uses unswapped pka_acid (~5.93) instead of dyad_high span (~0.50)!
    assert v30_wt["pka_acid_span"] > 5.0


def test_04_overburial_double_charge_and_lys_asn_e6mhv8():
    """[BUG-3 & Q2] Verify 100%-buried double-charge artifact (w7_L98/w8_Y66F) and E6MHV8_500 Lys-Asn <6.5."""
    w7_dir = next((WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave7").glob("**/*L98_310x_1_s4__holo"))
    y66f_dir = WORK_REPO / "runs" / "w8_rescue_af3_2026-12-17" / "af3_preds" / "w8_L104_48_s5_Y66F__holo"
    e6_dir = WORK_REPO / "runs" / "exh_miner_batch2_af3_2026-12-17" / "af3_preds" / "E6MHV8_500__holo_paired"
    if not e6_dir.exists():
        e6_dir = WORK_REPO / "runs" / "exh_miner_batch2_af3_2026-12-17" / "af3_preds" / "E6MHV8_500__holo"

    r_w7 = sv.run_propka_3seed_v30(w7_dir, ("A", 48), ("B", 8), ("A", 87), "Lys-Asp", TMP_DIR, "t04_w7")
    r_y66f = sv.run_propka_3seed_v30(y66f_dir, ("A", 53), ("B", 8), ("A", 34), "Lys-Asp", TMP_DIR, "t04_y66f")
    r_e6 = sv.run_propka_3seed_v30(e6_dir, ("A", 5), ("B", 10), ("A", 75), "Lys-Asn", TMP_DIR, "t04_e6")
    print("\n[T04 w7_L98]", r_w7)
    print("[T04 w8_Y66F]", r_y66f)
    print("[T04 E6MHV8_500]", r_e6)

    assert r_w7["pka_dyad_high_med"] > 9.0 and r_w7["cycA_med"] < 0.5 and r_w7["pka_overburied_flag"] is True
    assert r_y66f["pka_dyad_high_med"] > 8.5 and r_y66f["cycA_med"] < 1.0 and r_y66f["pka_overburied_flag"] is True
    # E6MHV8_500 Lys-Asn: non-ionizable Asn -> dyad_low & cycA are NaN, acid=5.907 < 6.5 (FAIL), tight span
    assert math.isnan(r_e6["pka_dyad_low_med"]) and math.isnan(r_e6["cycA_med"])
    assert 5.8 <= r_e6["pka_acid_med"] <= 6.0 and r_e6["pka_acid_span"] < 0.15
    assert r_e6["propka_v30_pass"] is False

    # Verify dry-test bug in score_v21_pipeline.py:1045 (dnipb2 hardcoded as Lys-Asp B:13 instead of Lys-Asn B:20)
    src = Path(sv.__file__).read_text()
    assert '"id": "ctl_dnipb2_split", "chem": "Lys-Asp"' in src
    assert '"asx": ("B", 13)' in src


def test_05_aimnet2_missing_nh_ok_key_and_vacuum_false_veto_and_his_strip():
    """[BUG-2a & Q3] Confirm nh_ok missing from AIMNet2 output, A0A9X2 vacuum false veto, and HIS stripping."""
    a0_dir = WORK_REPO / "runs" / "exh_miner_af3_2026-12-16" / "af3_preds" / "A0A9X2H4H0_402__holo"
    a0_cif = next(a0_dir.glob("seed-202_sample-0/*_model.cif"))
    am = sv.run_aimnet2_v21(a0_cif, ("A", 5), ("B", 10), ("A", 64), TMP_DIR, "t05_a0a9x2")
    print("\n[T05 run_aimnet2_v21 on A0A9X2H4H0_402]", am)
    # Confirmed schema bug: nh_ok is NOT in returned dict, yet run_stage1a_v21_batch.py:208 reads am.get('nh_ok', False)!
    assert "nh_ok" not in am
    batch_src = (WORK_REPO / "scripts" / "r1_final_sprints" / "run_stage1a_v21_batch.py").read_text()
    assert 'am.get("nh_ok", False)' in batch_src
    # Confirmed vacuum false veto on MD-passing A0A9X2H4H0_402:
    assert am["checkA_pass"] is False
    assert am["d_glu_lys_A"] < 3.1 and am["d_glh_he2_knz_A"] < 3.0
    # Confirm _AIMNET_POCKET_PREP_CODE skips ARG/HIS/PRO/GLY
    assert 'if r.name in ("ARG", "HIS", "PRO", "GLY"):' in Path(sv.__file__).read_text()


def test_06_rism_and_pkai_unwired_and_n23_dynamic_flood_fnr():
    """[BUG-2b & Q3] Confirm 3D-RISM & pKAI unwired in Stage-1A + quantify exact N=23 3D-RISM FNR/FPR."""
    sv_src = Path(sv.__file__).read_text()
    batch_src = (WORK_REPO / "scripts" / "r1_final_sprints" / "run_stage1a_v21_batch.py").read_text()
    assert "rism" not in sv_src.lower() and "rism" not in batch_src.lower()
    assert "pkai" not in sv_src.lower() and "pkai" not in batch_src.lower()

    # Verify run_p1_water_xval.py uses default charged ff14SB and unchecked rism3d returncode
    rism_src = (WORK_REPO / "scripts" / "xval_sota" / "run_p1_water_xval.py").read_text()
    assert "source leaprc.protein.ff14SB" in rism_src
    assert "LYN" not in rism_src and "GLH" not in rism_src

    # Exact N=23 numbers from v21_net_reliability_k2.tsv
    net_rows = list(csv.DictReader(
        (WORK_REPO / "results" / "xval_optionA" / "tier2" / "v21_net_reliability_k2.tsv").open(),
        delimiter="\t",
    ))
    work8 = [r for r in net_rows if int(r["exp_tier_rank"]) >= 2]
    flooded_md = [r for r in net_rows if r.get("ti_wat4_med") and float(r["ti_wat4_med"]) > 0.20]
    w8_rism = [float(r["rism"]) for r in work8]
    fl_rism = [(r["control_id"], float(r["rism"]), float(r["ti_wat4_med"])) for r in flooded_md]
    fn_065 = [x for x in fl_rism if x[1] <= 0.65]
    fn_035 = [x for x in fl_rism if x[1] <= 0.35]
    print(f"\n[T06 N=23 3D-RISM] Work8 N={len(work8)} max={max(w8_rism):.4f} (0/8 > 0.65, 0/8 > 0.35)")
    print(f"[T06 Flooded MD (wat4>0.20) N={len(fl_rism)}]: missed at <=0.65 = {len(fn_065)}/{len(fl_rism)} ({[x[0] for x in fn_065]})")
    print(f"[T06 Flooded MD missed at <=0.35 = {len(fn_035)}/{len(fl_rism)} ({[x[0] for x in fn_035]})]")
    assert len(work8) == 8 and abs(max(w8_rism) - 0.2163) < 1e-3
    assert len(flooded_md) == 11 and len(fn_065) == 8 and len(fn_035) == 5


def test_07_aimnet2_omp_thrash_and_propka_wka_zero_drop():
    """[BUG-4 & BUG-3b] Confirm run_aimnet2_v21 omits OMP_NUM_THREADS=1 and PROPKA3 W_KA drops to 0 when pKa(Asp) > pKa(Lys)."""
    sv_src = Path(sv.__file__).read_text()
    aimnet_block = sv_src[sv_src.index("def run_aimnet2_v21"):sv_src.index("# (e) MD Pillar 3b")]
    assert "OMP_NUM_THREADS" not in aimnet_block and "MKL_NUM_THREADS" not in aimnet_block

    # Confirm PROPKA3 iterative.py condition: add_term = True ONLY when pKa(acid) < pKa(base); else W_KA = 0.0
    it_src = Path("<DATA_ROOT>/miniforge3/envs/qm_dft/lib/python3.11/site-packages/propka/iterative.py").read_text()
    assert "if q1 == -1.0 and comp1 < comp2:" in it_src
    assert "add_term = False" in it_src

    # Verify on real w8_L104_48_s5_Y66F s101 that BOTH W_KA (+2.735) AND W_KE (+2.686) are added to Lys (double-charge inflation!)
    y66f_s101 = WORK_REPO / "runs" / "w8_rescue_af3_2026-12-17" / "af3_preds" / "w8_L104_48_s5_Y66F__holo" / "seed-101_sample-0" / "w8_l104_48_s5_y66f__holo_model.cif"
    if not y66f_s101.exists():
        y66f_s101 = next((WORK_REPO / "runs" / "w8_rescue_af3_2026-12-17" / "af3_preds" / "w8_L104_48_s5_Y66F__holo").glob("seed-101_sample-0/*_model.cif"))
    pdb_p = TMP_DIR / "t07_y66f_s101.pdb"
    gemmi.read_structure(str(y66f_s101)).write_pdb(str(pdb_p))
    code = r"""
import json, sys, propka.run
mol = propka.run.single(sys.argv[1], optargs=['--quiet'], write_pka=False)
conf = mol.conformations['AVR']
def fg(ch, rn):
    return [g for g in conf.groups if str(g.atom.chain_id)==ch and int(g.atom.res_num)==rn and g.type not in ('N+','C-')][0]
gK, gA, gE = fg('A', 53), fg('B', 8), fg('A', 34)
gK.calculate_intrinsic_pka()
wka = sum(float(d.value) for k in ('coulomb','sidechain','backbone') for d in gK.determinants.get(k, []) if d.label == gA.label)
wke = sum(float(d.value) for k in ('coulomb','sidechain','backbone') for d in gK.determinants.get(k, []) if d.label == gE.label)
print(json.dumps({"pK": round(gK.pka_value,3), "intK": round(gK.intrinsic_pka,3), "pA": round(gA.pka_value,3), "pE": round(gE.pka_value,3), "W_KA": round(wka,3), "W_KE": round(wke,3)}))
"""
    out = subprocess.run([sv.QM_DFT_PY, "-c", code, str(pdb_p)], check=True, capture_output=True, text=True)
    d = json.loads(out.stdout.strip().splitlines()[-1])
    print("\n[T07 w8_Y66F s101 PROPKA3 double-charge inflation on Lys]", d)
    # Both W_KA (~2.74) and W_KE (~2.69) are added simultaneously (+5.42 pKa inflation!) even though pA=9.14 is neutral at pH 7.4!
    assert d["W_KA"] > 2.5 and d["W_KE"] > 2.5 and d["pK"] - d["intK"] > 5.0


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for fn in fns:
        print(f"=== RUNNING {fn.__name__} ===", flush=True)
        fn()
        print(f"=== PASSED {fn.__name__} ===", flush=True)
    print(f"\nALL {len(fns)}/{len(fns)} STEP 4 REAL-ARTIFACT TESTS PASSED!")
