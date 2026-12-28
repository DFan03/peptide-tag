#!/usr/bin/env python3
"""
Step 6 Hostile-Forensic Verification Suite (2026-12-17):
  - Final Pre-Order Gate (5-Point Multi-Host Terminal Cargo Gate)
  - FTO / IP Posture & EP2534484B1 20-aa Sliding-Window Hygiene
  - Finalist Biochemical / Kinetic Failure Modes & Round-1 <= 20-Gene Portfolio
  - DLL4-C3 Blind Firewall & Host MSA Cache Readiness

Run on `work` (read-only against real on-disk artifacts, zero GPU calls):
  <DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pytest -v -s /tmp/test_step06_cargo_gate_and_portfolio.py
"""

from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path

import pytest

# Resolve repo roots on either <CONTROL_HOST> or work
PRD_ROOT = Path("<CONTROL_ROOT>/peptide_tag")
WORK_DATA = Path("<DATA_ROOT>/peptide_tag")
WORK_REPO = Path("<DATA_ROOT>/protein-design/peptide_tag")
REPO_ROOT = WORK_REPO if WORK_REPO.exists() else PRD_ROOT

for p in (
    REPO_ROOT / "scripts" / "r1_final_sprints",
    REPO_ROOT / "scripts" / "xval_optionA",
    REPO_ROOT / "scripts" / "r2_calibration",
    WORK_DATA / "scripts" / "r1_final_sprints",
    WORK_DATA / "scripts" / "xval_optionA",
    WORK_DATA / "scripts" / "r2_calibration",
):
    if p.exists() and str(p) not in sys.path:
        sys.path.insert(0, str(p))


def _is_work() -> bool:
    return WORK_DATA.exists()


@pytest.mark.skipif(not _is_work(), reason="Requires work filesystem")
def test_01_zero_finalists_completed_5pt_cargo_gate():
    """Confirm 0 active Round-1 finalists have completed Stage-1B 5-Point Terminal Cargo AF3."""
    s1 = WORK_DATA / "r1_final_sprints" / "sprint1"
    done_sentinel = s1 / ".done_sprint1_stage1b_af3"
    preds_dir = s1 / "stage1b_af3" / "preds"
    summary_tsv = s1 / "sprint1_stage1b_host_summary.tsv"
    jobs_json = s1 / "stage1b_af3" / "stage1b_af3_jobs.json"

    assert done_sentinel.exists() and done_sentinel.stat().st_size == 0, "Expected 0-byte sentinel"
    n_preds = len(list(preds_dir.iterdir())) if preds_dir.exists() else 0
    assert n_preds == 0, f"Unexpected Stage 1B preds: {n_preds}"
    assert not summary_tsv.exists(), "Unexpected sprint1_stage1b_host_summary.tsv"

    jobs = json.loads(jobs_json.read_text())
    tag_ids = sorted({j["tag_id"] for j in jobs})
    fc_jobs = [j for j in jobs if j.get("is_fc_dimer")]
    print(f"\n[T01] sprint1/.done_sprint1_stage1b_af3=0B preds={n_preds} summary_exists={summary_tsv.exists()}")
    print(f"[T01] stage1b_af3_jobs={len(jobs)} tag_ids={tag_ids} fc_dimer_jobs={len(fc_jobs)}")

    assert tag_ids == ["T2_E8Q_Q14K_Q16K"], f"Expected only eliminated tag, got {tag_ids}"
    assert len(fc_jobs) == 0, "Expected 0 1HZH Fc dimer jobs in Sprint 1 Stage 1B"

    # Confirm no Stage-1B / terminal-host AF3 predictions exist for Wave-7/8 or Natural Splits
    other_roots = [
        WORK_DATA / "r1_final_sprints" / "sprint3" / "track3b_wave7",
        WORK_DATA / "r1_final_sprints" / "sprint3" / "track3b_wave8",
        WORK_DATA / "runs" / "w8_rescue_af3_2026-12-17",
        WORK_DATA / "runs" / "exh_miner_af3_2026-12-16",
        WORK_DATA / "runs" / "exh_miner_batch2_af3_2026-12-17",
    ]
    host_hits = []
    for r in other_roots:
        for p in r.rglob("*model.cif"):
            if any(tok in p.name.lower() for tok in ("sfgfp", "mbp", "1hzh", "fc_dimer")):
                host_hits.append(str(p))
    print(f"[T01] Other finalist terminal-host AF3 CIFs on work: {len(host_hits)}")
    assert len(host_hits) == 0


@pytest.mark.skipif(not _is_work(), reason="Requires work filesystem")
def test_02_score_host_cif_nan_bypass_and_97pct_fn_bug():
    """Empirically confirm BOTH (a) silent NaN nontag_ipSAE bypass bug at score_xval_tier1.py:445 AND
    (b) 96.7% (58/60) terminal-host false-negative rate on gold-standard SpyCatcher003 in tier1_host_integrity.tsv."""
    from score_xval_tier1 import score_host_cif

    # (a) Silent NaN nontag_ipSAE bypass on a passing terminal host CIF (seed-202_sample-0)
    cif = WORK_DATA / "xval_tier1/af3_preds/af3_host_sfGFP_C_spy003/seed-202_sample-0/af3_host_sfGFP_C_spy003_seed-202_sample-0_model.cif"
    conf = WORK_DATA / "xval_tier1/af3_preds/af3_host_sfGFP_C_spy003/seed-202_sample-0/af3_host_sfGFP_C_spy003_seed-202_sample-0_confidences.json"
    assert cif.exists() and conf.exists()

    res_with_conf = score_host_cif(
        cif, ref_pdb="2B3P", host_chain="B", catcher_chain="A",
        tag_range_b=(244, 259), linker_pad=(5, 0), is_terminal=True,
        is_fc_dimer=False, conf_json=conf,
    )
    res_no_conf = score_host_cif(
        cif, ref_pdb="2B3P", host_chain="B", catcher_chain="A",
        tag_range_b=(244, 259), linker_pad=(5, 0), is_terminal=True,
        is_fc_dimer=False, conf_json=None,
    )
    print(f"\n[T02a] with_conf: rmsd={res_with_conf['host_core_rmsd_A']} strand={res_with_conf['max_host_strand_CA_disp_A']} "
          f"hb={res_with_conf['native_HB_retention']} hijack={res_with_conf['host_tail_hijack_hbs']} "
          f"clashes={res_with_conf['host_heavy_clashes_2p2A']} nontag_ipSAE={res_with_conf['nontag_ipSAE']} "
          f"pass={res_with_conf['host_gate_all_pass']}")
    print(f"[T02a] no_conf:   nontag_ipSAE={res_no_conf['nontag_ipSAE']} pass={res_no_conf['host_gate_all_pass']} (SILENT NaN BYPASS!)")

    assert math.isfinite(res_with_conf["nontag_ipSAE"]) and res_with_conf["host_gate_all_pass"] == 1
    assert math.isnan(res_no_conf["nontag_ipSAE"])
    assert res_no_conf["host_gate_all_pass"] == 1  # BUG CONFIRMED at score_xval_tier1.py:445

    # (b) 96.7% terminal-host false-negative catastrophe on gold-standard SpyCatcher003 controls
    tsv = WORK_DATA / "results/xval_2026-12-15/tier1_host_integrity.tsv"
    assert tsv.exists()
    spy_term = [
        r for r in csv.DictReader(tsv.open(), delimiter="\t")
        if r["control_id"] == "ctl_spy003"
        and r["host_context"] in ("sfGFP_N", "sfGFP_C", "MBP_N", "1HZH_Fc_dimer_HC_C")
    ]
    n_tot = len(spy_term)
    n_pass = sum(int(r["host_gate_all_pass"]) for r in spy_term)
    n_ntip_zero = sum(float(r["nontag_ipSAE"]) == 0.0 for r in spy_term)
    mbp_rows = [r for r in spy_term if r["host_context"] == "MBP_N"]
    mbp_rmsds = [float(r["host_core_rmsd_A"]) for r in mbp_rows]
    print(f"[T02b] SpyCatcher003 terminal contexts: host_gate_all_pass={n_pass}/{n_tot} ({100*n_pass/n_tot:.1f}%!), "
          f"nontag_ipSAE==0.0: {n_ntip_zero}/{n_tot}, MBP_N rmsd vs closed 1ANF={min(mbp_rmsds):.2f}-{max(mbp_rmsds):.2f} A")
    assert n_tot == 60 and n_pass == 2 and n_ntip_zero == 60
    assert min(mbp_rmsds) > 2.5  # Closed 1ANF crystal vs apo-AF3 open MBP clamshell artifact!


def test_03_boltz2_c4_cargo_msa_starvation_and_missing_5pt_gate(tmp_path):
    """Empirically confirm run_boltz2_c4.py starves sfGFP Chain B of MSA, uses wrong linker/sfGFP seq, and skips 5-pt gate."""
    import inspect
    import run_boltz2_c4 as b2
    from build_xval_tier1_inputs import WT_SFGFP_238

    target = [{
        "catcher_id": "bb08_res3",
        "cseq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES",
        "tseq": "RVSYRVSEGTYSDQVQ",
        "zero_msa": True,
        "asx_pos": 13,
    }]
    jobs, dir_map = b2.build_target_jobs(target, tmp_path)
    modes = [j["mode"] for j in jobs]
    sfgfp_n_yaml = (dir_map["zero_msa"] / "bb08_res3__cargo_sfgfp_n.yaml").read_text()
    empty_count = sfgfp_n_yaml.count("msa: empty")

    # Compare sfGFP sequences
    mismatches = [(i + 1, a, b) for i, (a, b) in enumerate(zip(WT_SFGFP_238, b2.SFGFP_SEQ)) if a != b]
    parse_src = inspect.getsource(b2.parse_boltz_outputs)

    print(f"\n[T03] modes={modes}")
    print(f"[T03] cargo_sfgfp_n msa:empty count={empty_count} (BOTH Catcher A AND natural sfGFP B starved!)")
    print(f"[T03] linker='GGGSGGGS' in yaml: {'GGGSGGGS' in sfgfp_n_yaml}")
    print(f"[T03] sfGFP seq mismatches vs WT_SFGFP_238 (2B3P): {mismatches}")
    print(f"[T03] score_host_cif called in parse_boltz_outputs: {'score_host_cif' in parse_src}")

    assert empty_count == 2, "Expected both Catcher A and natural sfGFP B to get msa: empty"
    assert "GGGSGGGS" in sfgfp_n_yaml
    assert len(mismatches) > 0, "Expected sfGFP sequence mismatch vs canonical WT_SFGFP_238"
    assert "cargo_mbp_n" not in modes and "cargo_1hzh_fc" not in modes
    assert "score_host_cif" not in parse_src and "host_core_rmsd" not in parse_src


@pytest.mark.skipif(not _is_work(), reason="Requires work filesystem")
def test_04_exit_cone_unwired_and_natural_equatorial_failures():
    """Confirm score_exit_cone is unwired in Stage-1A/Wave-9 and empirically measure all finalists."""
    from build_sprint3_diversity import score_exit_cone

    for rel in (
        "scripts/r1_final_sprints/score_v21_pipeline.py",
        "scripts/r1_final_sprints/run_stage1a_v21_batch.py",
        "scripts/r1_final_sprints/build_wave9_af3_manifest.py",
        "scripts/r1_final_sprints/build_w8_unmined_af3_manifest.py",
    ):
        p = WORK_DATA / rel
        if not p.exists():
            p = REPO_ROOT / rel
        txt = p.read_text()
        assert "score_exit_cone" not in txt, f"Unexpected score_exit_cone in {rel}"

    targets = {
        "bb08_res3": WORK_DATA / "r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__T2_WT__holo/res3_D41S_K43E_0cys__T2_WT__holo_model.cif",
        "bb08_az21": WORK_DATA / "r1_final_sprints/sprint1/stage1a_af3/preds/az21_dc3_E78Q_0cys__T2_WT__holo/az21_dc3_E78Q_0cys__T2_WT__holo_model.cif",
        "w7_L98": WORK_DATA / "r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__holo/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__holo_model.cif",
        "w8_L104": WORK_DATA / "r1_final_sprints/sprint3/track3b_wave8/pre_af3_funnel/af3_out/w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5__holo/w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5__holo_model.cif",
        "w8_L104_Y66F": WORK_DATA / "runs/w8_rescue_af3_2026-12-17/af3_preds/w8_L104_48_s5_Y66F__holo/w8_L104_48_s5_Y66F__holo_model.cif",
        "A0A9X2H4H0_402": WORK_DATA / "runs/exh_miner_af3_2026-12-16/af3_preds/A0A9X2H4H0_402__holo_paired/A0A9X2H4H0_402__holo_paired_model.cif",
        "E6MHV8_500": WORK_DATA / "runs/exh_miner_batch2_af3_2026-12-17/af3_preds/E6MHV8_500__holo_paired/E6MHV8_500__holo_paired_model.cif",
        "ctl_spy003": WORK_DATA / "xval_tier1/af3_preds/af3_holo_spy003/af3_holo_spy003_model.cif",
        "ctl_dog": WORK_DATA / "xval_tier1/af3_preds/af3_holo_dog/af3_holo_dog_model.cif",
    }
    results = {}
    print()
    for name, cif in targets.items():
        r = score_exit_cone(cif, catcher_chain="A", tag_chain="B")
        results[name] = r
        print(f"[T04] {name:15s} pass={str(r['exit_cone_pass']):5s} angle={r['catcher_exit_angle_deg']:5.1f} "
              f"dNC={r['tag_d_nc_A']:4.1f} hN={r.get('cone_hits_N')} hC={r.get('cone_hits_C')} "
              f"hStem={r.get('cone_hits_stem')} clrC={r.get('min_term_clear_C_A')}")

    assert results["A0A9X2H4H0_402"]["exit_cone_pass"] is False and results["A0A9X2H4H0_402"]["catcher_exit_angle_deg"] < 90.0
    assert results["E6MHV8_500"]["exit_cone_pass"] is False and results["E6MHV8_500"]["catcher_exit_angle_deg"] < 90.0
    assert results["bb08_az21"]["cone_hits_C"] == 3 and results["bb08_az21"]["min_term_clear_C_A"] < 3.5
    assert results["bb08_res3"]["exit_cone_pass"] is True and results["w8_L104_Y66F"]["exit_cone_pass"] is True


def test_05_fto_missing_wave8_and_ep2534484b1_20aa_sliding_window():
    """Confirm Wave-8 leads are missing from FTO summary AND run live 20-aa sliding-window scan vs all 57 patented seqs."""
    import os
    fto_dir = Path(os.environ.get("STEP06_FTO_DIR", "")) if os.environ.get("STEP06_FTO_DIR") else (REPO_ROOT / "docs" / "fto_patent_audit_2026-12-17")
    if not fto_dir.exists():
        fto_dir = PRD_ROOT / "docs" / "fto_patent_audit_2026-12-17"
    rows = list(csv.DictReader((fto_dir / "fto_alignment_summary.tsv").open(), delimiter="\t"))
    audited_ids = {r["entry_id"] for r in rows}

    # Confirm Wave-8 leads are missing from the Dec-17 FTO audit
    for missing_tok in ("w8_L104", "Y66F", "w8u"):
        assert not any(missing_tok.lower() in x.lower() for x in audited_ids), f"Unexpected {missing_tok} in FTO TSV"

    # Load all patented + prior-art sequences
    pat_seqs = {}
    for fn in ("spy_patented_seqs.json", "competitor_patented_seqs.json"):
        raw = json.loads((fto_dir / fn).read_text())
        entries = raw.get("sequences", raw.get("entries", raw)) if isinstance(raw, dict) else raw
        if isinstance(entries, dict):
            entries = list(entries.values())
        for item in entries:
            if not isinstance(item, dict):
                continue
            seq = str(item.get("sequence") or item.get("aa_seq") or "").strip().upper()
            if len(seq) >= 10 and set(seq).issubset(set("ACDEFGHIKLMNPQRSTVWY")):
                nm = str(item.get("name") or item.get("id") or item.get("entry_id") or f"seq_{len(pat_seqs)}")
                pat_seqs[nm] = seq

    assert len(pat_seqs) >= 40, f"Expected >=40 patented seqs, loaded {len(pat_seqs)}"

    c4_path = REPO_ROOT / "scripts" / "r1_final_sprints" / "c4_extracted_targets.json"
    if not c4_path.exists():
        c4_path = WORK_DATA / "scripts" / "r1_final_sprints" / "c4_extracted_targets.json"
    c4 = json.loads(c4_path.read_text())
    finalists = {k: v for k, v in c4.items() if not k.startswith("ctl_")}
    finalists["w8u_L106_260x_21_u4"] = {
        "cseq": "SYSLEVTELSKEEFEKLVAEIELKLYENPKFREAYKNKEKNLEEYLRNGGFITKSTEIENVDKETVKEAIEKLLEEVLKKYPDLEVELAKAKTEDGHYYFAKITYT",
        "tseq": "MKLTVVFDFKIKEK",
    }

    def max_20aa_window_id(q: str, t: str) -> tuple[float, int]:
        if len(q) < 20 or len(t) < 20:
            return 0.0, 0
        best = 0
        for i in range(len(q) - 19):
            w = q[i:i + 20]
            for j in range(len(t) - 19):
                m = sum(1 for a, b in zip(w, t[j:j + 20]) if a == b)
                if m > best:
                    best = m
        return 100.0 * best / 20.0, best

    print(f"\n[T05] Loaded {len(pat_seqs)} verified patented/prior-art sequences; scanning 20-aa windows:")
    for fname, fd in finalists.items():
        best_pct, best_m, best_pat = 0.0, 0, ""
        for pname, pseq in pat_seqs.items():
            pct, m = max_20aa_window_id(fd["cseq"], pseq)
            if pct > best_pct:
                best_pct, best_m, best_pat = pct, m, pname
        print(f"[T05] {fname:20s} max_20aa_win={best_pct:5.1f}% ({best_m}/20) vs {best_pat}")
        assert best_pct < 70.0, f"EP2534484B1 Claim 2(b)(i) >=70% 20-aa hit on {fname} vs {best_pat}"


@pytest.mark.skipif(not _is_work(), reason="Requires work filesystem")
def test_06_finalist_biochemical_and_kinetic_failure_modes():
    """Empirically verify Top 3 wet-lab failure modes directly from finalist sequences & on-disk metrics."""
    c4 = json.loads((WORK_DATA / "scripts/r1_final_sprints/c4_extracted_targets.json").read_text())
    finalists = {k: v for k, v in c4.items() if not k.startswith("ctl_")}
    finalists["A0A9X2_Tsteer2"] = {"cseq": c4["A0A9X2H4H0_402"]["cseq"], "tseq": "HPSFKLKVTDTAQR"}
    finalists["w8u_L106_260x_21_u4"] = {
        "cseq": "SYSLEVTELSKEEFEKLVAEIELKLYENPKFREAYKNKEKNLEEYLRNGGFITKSTEIENVDKETVKEAIEKLLEEVLKKYPDLEVELAKAKTEDGHYYFAKITYT",
        "tseq": "MKLTVVFDFKIKEK",
    }

    def q74(s: str) -> float:
        return s.count("K") + s.count("R") + 0.1 * s.count("H") - s.count("D") - s.count("E")

    # 1. ToxSynFilter violation on 100% (6/6) de novo Catchers
    denovo_ids = ("bb08_res3", "bb08_az21", "w7_L98", "w8_L104", "w8_L104_Y66F", "w8u_L106_260x_21_u4")
    print()
    for cid in denovo_ids:
        c = finalists[cid]["cseq"]
        ke = 100.0 * (c.count("K") + c.count("E")) / len(c)
        arg = 100.0 * c.count("R") / len(c)
        print(f"[T06-ToxSyn] {cid:20s} K+E={ke:5.1f}% Arg={arg:4.1f}% qC={q74(c):+5.1f}")
        assert ke >= 30.0 and arg < 2.0, f"Expected ToxSynFilter violation on {cid}"

    # 2. Pillar 1 electrostatic steering failure on A0A9X2 WT & neutral T2_WT
    qc_a0 = q74(finalists["A0A9X2H4H0_402"]["cseq"])
    qt_a0 = q74(finalists["A0A9X2H4H0_402"]["tseq"])
    qt_t2 = q74(finalists["bb08_res3"]["tseq"])
    print(f"[T06-Steer] A0A9X2 WT qC*qT={qc_a0*qt_a0:+.2f} (>0 REPULSION); bb08 T2_WT qT={qt_t2:+.2f} (0 steering)")
    assert qc_a0 * qt_a0 > 0.0
    assert abs(qt_t2) < 1e-6

    # 3. w8_L104 / Y66F reactive Asp8 DS isomerization motif + scr_v2 FAIL on valid 1/14-match scramble
    assert finalists["w8_L104_Y66F"]["tseq"][7:9] == "DS", "Expected DS@8 at reactive Asp8"
    w8r_rows = {r["catcher_id"]: r for r in csv.DictReader((WORK_DATA / "results/r1_final_sprints/stage1a_v21_w8_rescue.tsv").open(), delimiter="\t")}
    y66f = w8r_rows["w8_L104_48_s5_Y66F"]
    scr_json = json.loads((WORK_DATA / "runs/w8_rescue_af3_2026-12-17/assembled_jsons/w8_L104_48_s5_Y66F__sel_tag_scr_v2.json").read_text())
    scr_seq = scr_json["sequences"][1]["protein"]["sequence"]
    wt_seq = finalists["w8_L104_Y66F"]["tseq"]
    pos_matches = sum(1 for a, b in zip(wt_seq, scr_seq) if a == b)
    print(f"[T06-Y66F] Tag={wt_seq} (DS@8!) scr_v2={scr_seq} (pos_matches={pos_matches}/14) "
          f"scr_mean={y66f['scr_ipsae_mean']} scr_best={y66f['scr_ipsae_best']}")
    assert pos_matches <= 2
    assert float(y66f["scr_ipsae_mean"]) >= 0.30 and float(y66f["scr_ipsae_best"]) >= 0.50

    # 4. E6MHV8_500 pKa_Glu floor violation & w7_L98 350 K apo blowout
    eb2_rows = {r["catcher_id"]: r for r in csv.DictReader((WORK_DATA / "results/r1_final_sprints/stage1a_v21_exh_batch2.tsv").open(), delimiter="\t")}
    assert float(eb2_rows["E6MHV8_500"]["pk_acid"]) < 6.5
    w7_apo350 = json.loads((WORK_DATA / "r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/w7_L98_310x_1_s4_apo_pH74_350K/w7_L98_310x_1_s4_apo_pH74_350K_summary.json").read_text())
    assert float(w7_apo350["mean_core_rmsd_A"]) > 3.5

    # 5. A0A9X2H4H0_402 hydrophobic GRAVY > 0 & HMR=4.0 apo MD
    ce = json.loads((WORK_DATA / "runs/contenders_extra_metrics_2026-12-17.json").read_text())["rism_and_seq"]
    assert float(ce["A0A9X2H4H0_402"]["gravy"]) > 0.20
    a0_apo = json.loads((WORK_DATA / "runs/exh_miner_af3_2026-12-16/stage2_micro_md/A0A9X2H4H0_402_apo_pH74_310K/A0A9X2H4H0_402_apo_pH74_310K_summary.json").read_text())
    assert float(a0_apo["hmr_amu"]) == 4.0
    print(f"[T06-Others] E6MHV8 pKa={eb2_rows['E6MHV8_500']['pk_acid']} (<6.5); w7_L98 apo350={w7_apo350['mean_core_rmsd_A']} (>3.5); "
          f"A0A9X2 GRAVY={ce['A0A9X2H4H0_402']['gravy']} (+0.211) apo_hmr={a0_apo['hmr_amu']}")


@pytest.mark.skipif(not _is_work(), reason="Requires work filesystem")
def test_07_dll4_firewall_and_host_msa_cache_readiness():
    """Confirm 0 DLL4 leakage in active design/scoring scripts AND all 3 host MSA caches + crystals exist on work."""
    r1_dir = WORK_DATA / "scripts" / "r1_final_sprints"
    leaks = []
    for py in sorted(r1_dir.glob("*.py")):
        if "dry_test" in py.name:
            continue
        if re.search(r"DLL4", py.read_text(), flags=re.IGNORECASE):
            leaks.append(py.name)
    print(f"\n[T07] DLL4 leaks in active scripts/r1_final_sprints/*.py: {leaks}")
    assert leaks == []

    # Verify host MSA caches and crystal references exist on work
    required = [
        WORK_DATA / "r2_af3/msa_cache/0731bc3a3850/msa_0731bc3a3850/msa_0731bc3a3850_data.json",  # WT_SFGFP_238
        WORK_DATA / "xval_tier1/msa_cache/feb621d3b9bc/msa_feb621d3b9bc/msa_feb621d3b9bc_data.json",  # WT_MBP_370
        WORK_DATA / "wave5c_v52/msa_cache/daa5d68ca6cf/msa_daa5d68ca6cf/msa_daa5d68ca6cf_data.json",  # WT_1HZH_FC_217
        WORK_DATA / "reference/structures/2B3P.pdb",
        WORK_DATA / "reference/structures/1ANF.pdb",
        WORK_DATA / "reference/structures/1HZH.pdb",
    ]
    for p in required:
        assert p.exists(), f"Missing host asset: {p}"
    print(f"[T07] All {len(required)}/6 host MSA caches & crystal refs verified present on work.")
