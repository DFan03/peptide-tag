#!/usr/bin/env python3
"""Mandatory Neon Dry Tests W5-1, W5-2, W5-3 on work CPU before launching Wave-5 GPU production."""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE4C_DIR),
    str(WAVE4B_DIR),
    str(WAVE4_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave5 import (  # noqa: E402
    DEFAULT_MSA_CACHE,
    DEFAULT_REF_PDB_DIR,
    DETERMINISTIC_TAG_PANEL,
    H2_TEMPLATE_META,
    TAG_PANEL_LABELS,
    _compute_catalytic_counts,
    build_wave4c_af3_jobs,
    check_tag_fto_and_dev,
    cif_to_ab_pdb,
    pick_best_af3_cif,
    run_surfmpnn_v2,
    score_split_complex_wave5,
)
from install_triad_on_binder_v5 import run_minimal_perturbation_triad_mpnn_v5  # noqa: E402
from run_af3_pilot40_validation import assemble_pilot40_jsons  # noqa: E402
from run_af3_stageAB_reanchor import prepare_wt_host_msas  # noqa: E402
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    extract_chain_sequence_and_ca,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import evaluate_two_tier_fto  # noqa: E402
from track1_catalytic import BB04_HOLO_DIR, select_bb04_verified_slots  # noqa: E402

WAVE4C_PDBS = Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b/pdbs")
S4183_MPNN_DIR = Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm3/trajs/cd_v43_H2_Ip_EG_v2_L96_s4183/solublempnn")
ARM1A_AF3_TSV = Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm1a/summary_arm1a_af3.tsv")


def run_w5_1(out_dir: Path) -> Dict[str, Any]:
    """Dry Test W5-1: Deterministic catalytic tags + s4183 siblings + 1UBQ/9N2X rejections + bb07 rescue."""
    out_dir.mkdir(parents=True, exist_ok=True)
    tag_results: List[Dict[str, Any]] = []
    for (chem, t_cat_r), seqs in DETERMINISTIC_TAG_PANEL.items():
        cat_idx0 = t_cat_r - 1
        allow_k = chem == "MC_4H_inv"
        for seq in seqs:
            ok, info = check_tag_fto_and_dev(
                seq, cat_tag_idx0=cat_idx0, allow_catalytic_lys=allow_k, post_triad=True
            )
            assert ok, f"Tag {TAG_PANEL_LABELS.get(seq)} ({seq}) failed: {info}"
            assert info["tag_fto_pass"] is True
            assert info["tag_max_ref_nw_id"] < 0.25
            assert "C" not in seq
            for dp in ("DS", "DG", "NG"):
                assert dp not in ("GS" + seq + "SG")
            noncat_k = [i for i, aa in enumerate(seq) if aa == "K" and i != cat_idx0]
            assert not noncat_k, f"Non-catalytic Lys in {seq}: {noncat_k}"
            tag_results.append({
                "label": TAG_PANEL_LABELS.get(seq, seq),
                "chem": chem,
                "t_cat": t_cat_r,
                "seq": seq,
                "tag_fto_and_dev_ok": ok,
                "tag_anc_blosum": info["tag_anc_blosum"],
                "tag_max_ref_nw_id": info["tag_max_ref_nw_id"],
                "gravy": info["gravy"],
                "q_int": info["q_int"],
            })

    # Raw V13D must fail
    ok_raw_v13d, info_raw_v13d = check_tag_fto_and_dev(
        "RVSYQVSEGTYRDQVQ", cat_tag_idx0=12, allow_catalytic_lys=False, post_triad=True
    )
    assert ok_raw_v13d is False, f"Raw V13D unexpectedly passed: {info_raw_v13d}"

    # 1UBQ.pdb and 9N2X.pdb must FAIL
    neg_controls: Dict[str, Any] = {}
    ubq_seq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    for pdb_name in ("1UBQ.pdb", "9N2X.pdb"):
        pdb_p = DEFAULT_REF_PDB_DIR / pdb_name
        atoms = parse_structure_atoms(pdb_p)
        seq_a, ca_a, _ = extract_chain_sequence_and_ca(atoms, "A")
        fto = evaluate_two_tier_fto(seq_a, ca_a, "RVSYRVSEGTYQDQVQ", ref_pdb_dir=DEFAULT_REF_PDB_DIR, tm_cap=0.45)
        ubq_gid = needleman_wunsch_identity(seq_a, ubq_seq)
        ubq_w30 = max_sliding_window_id(seq_a, ubq_seq, 30)
        blk_gid = max(needleman_wunsch_identity(seq_a, b) for b in BLACKLIST_CATCHERS.values())
        c_ok = bool(fto["catcher_fto_pass"] and ubq_gid < 0.25 and ubq_w30 < 0.35 and blk_gid < 0.30)
        assert c_ok is False, f"Control {pdb_name} unexpectedly passed catcher_fto_ok!"
        assert fto["catcher_max_sym_tm"] >= 0.95, f"Expected symTM>=0.95 for {pdb_name}, got {fto['catcher_max_sym_tm']}"
        neg_controls[pdb_name] = {
            "catcher_fto_ok": c_ok,
            "max_sym_tm": fto["catcher_max_sym_tm"],
            "ubq_win30_id": round(ubq_w30, 4),
            "blk_global_id": round(blk_gid, 4),
        }

    # s4183 ab_packed_4_1 + full_13 & ab_packed_5_1 + full_17 must PASS
    s4183_results: Dict[str, Any] = {}
    for label, ab_name, full_name, expect_pass in (
        ("ab_packed_1_1", "ab_packed_1_1.pdb", "full_01.pdb", False),
        ("ab_packed_4_1", "ab_packed_4_1.pdb", "full_13.pdb", True),
        ("ab_packed_5_1", "ab_packed_5_1.pdb", "full_17.pdb", True),
    ):
        sc = score_split_complex_wave5(
            S4183_MPNN_DIR / "packed" / ab_name,
            S4183_MPNN_DIR / full_name,
            ref_pdb_dir=DEFAULT_REF_PDB_DIR,
            bb_hbs_min=5,
            min_core_np=0,
        )
        assert sc["catcher_fto_ok"] is expect_pass, (
            f"s4183 {label}: expected catcher_fto_ok={expect_pass}, got {sc['catcher_fto_ok']} (exact={sc['catcher_max_exact_run']})"
        )
        s4183_results[label] = {
            "catcher_fto_ok": sc["catcher_fto_ok"],
            "catcher_max_exact_run": sc["catcher_max_exact_run"],
            "ubq_win30_id": sc["ubq_win30_id"],
            "max_sym_tm": sc["max_sym_tm"],
            "max_theta_exit_deg": sc["max_theta_exit_deg"],
            "backside_exit_ok": sc["backside_exit_ok"],
        }

    # bb07 raw check (max_sym_tm < 0.45 and backside_exit_ok == True)
    sc_bb07 = score_split_complex_wave5(
        WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb07_ab.pdb",
        WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb07_full.pdb",
        ref_pdb_dir=DEFAULT_REF_PDB_DIR,
        pre_mpnn_raw_only=True,
    )
    assert sc_bb07["max_sym_tm"] < 0.45 and sc_bb07["backside_exit_ok"] is True

    rep = {
        "dry_test": "W5-1",
        "n_panel_tags_verified": len(tag_results),
        "tag_results": tag_results,
        "raw_v13d_rejected": not ok_raw_v13d,
        "raw_v13d_anc_blosum": info_raw_v13d["tag_anc_blosum"],
        "negative_controls": neg_controls,
        "s4183_siblings": s4183_results,
        "bb07_raw": {
            "max_sym_tm": sc_bb07["max_sym_tm"],
            "ubq_win30_id": sc_bb07["ubq_win30_id"],
            "max_theta_exit_deg": sc_bb07["max_theta_exit_deg"],
            "host_halfspace_min_A": sc_bb07["host_halfspace_min_A"],
            "backside_exit_ok": sc_bb07["backside_exit_ok"],
        },
    }
    (out_dir / "dry_test_w5_1.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_w5_2(out_dir: Path) -> Dict[str, Any]:
    """Dry Test W5-2: surfMPNN_v2 on v43_L102_bb03 -> ONLY {W7, F25, V29} unlocked inside 5.5 A, rim_wf==0, patch<=200 A^2."""
    out_dir.mkdir(parents=True, exist_ok=True)
    ab_pdb = WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03_ab.pdb"
    full_pdb = WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03_full.pdb"
    orig_c_seq, _, _ = extract_chain_sequence_and_ca(parse_structure_atoms(ab_pdb), "A")

    res = run_surfmpnn_v2(
        ab_pdb=ab_pdb,
        full_pdb=full_pdb,
        out_dir=out_dir / "surfmpnn_v2_bb03",
        seed=501,
        orig_c_seq=orig_c_seq,
        num_batches=4,
        batch_size=4,
        temp=0.10,
    )
    assert res["unlocked_inside_5p5"] == ["W7", "F25", "V29"], (
        f"Expected ONLY ['W7', 'F25', 'V29'] unlocked inside 5.5 A, got {res['unlocked_inside_5p5']}"
    )
    valid = [
        c for c in res["candidates"]
        if c["rim_wf"] == 0
        and c["max_apo_hyd_patch_A2"] <= 200.0
        and c["catcher_fto_ok"]
        and c["d_min_sfgfp_bbcb_A"] >= 3.0
        and c["frozen_pocket_mutations"] == 0
    ]
    assert valid, f"No valid surfMPNN_v2 candidate <= 200 A^2 with rim_wf==0 on bb03! All={[ (c['max_apo_hyd_patch_A2'], c['rim_wf']) for c in res['candidates'] ]}"
    valid.sort(key=lambda r: (r["max_apo_hyd_patch_A2"], -r["bb_hbs"]))
    best = valid[0]

    rep = {
        "dry_test": "W5-2",
        "unlocked_inside_5p5": res["unlocked_inside_5p5"],
        "n_candidates": len(res["candidates"]),
        "n_passing_le_200": len(valid),
        "n_passing_le_180": sum(1 for c in valid if c["max_apo_hyd_patch_A2"] <= 180.0),
        "best_max_apo_hyd_patch_A2": best["max_apo_hyd_patch_A2"],
        "best_max_holo_exposed_hyd_patch_A2": best["max_holo_exposed_hyd_patch_A2"],
        "best_rim_wf": best["rim_wf"],
        "best_frozen_pocket_mutations": best["frozen_pocket_mutations"],
        "best_catcher_fto_ok": best["catcher_fto_ok"],
        "best_d_min_sfgfp_bbcb_A": best["d_min_sfgfp_bbcb_A"],
        "best_pI": best["pI"],
    }
    (out_dir / "dry_test_w5_2.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_w5_3(out_dir: Path) -> Dict[str, Any]:
    """Dry Test W5-3: bb04 t1 (C:78-T:13-C:6) + T_std_1 minimal-perturbation triad graft + Chimeric A3M + unified cat counts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    bb04_cif = pick_best_af3_cif(BB04_HOLO_DIR, "seed-101_sample-1")
    bb04_ab = cif_to_ab_pdb(bb04_cif, out_dir / "bb04_holo_ab.pdb")
    slots = select_bb04_verified_slots(bb04_ab, out_dir / "bb04_scan")
    assert len(slots) == 3, f"Expected 3 verified bb04 slots, got {len(slots)}"
    t1_slot = slots[0]
    assert (t1_slot["chemistry"], t1_slot["catcher_cat_resseq"], t1_slot["tag_cat_resseq"], t1_slot["catcher_glu_resseq"]) == (
        "MC_4H_std", 78, 13, 6
    )

    tag_seq = "RVSYRVSEGTYQDQVQ"  # T_std_1
    recs = run_minimal_perturbation_triad_mpnn_v5(
        ab_pdb=bb04_ab,
        cand=t1_slot,
        deterministic_tag_seq=tag_seq,
        out_dir=out_dir / "bb04_t1_T_std_1",
        multistate_res_range=(73, 96),
        num_seqs=6,
        seed=1101,
        apo_weight=0.45,
        mpnn_temp=0.10,
        relax=True,
    )
    assert len(recs) >= 3, f"Expected >= 3 valid designs for bb04 t1 + T_std_1, got {len(recs)}"
    for r in recs:
        assert r["tag_seq"] == tag_seq
        assert r["mut_in_dtag_le_5p5_dtriad_gt_5p5"] == 0
        assert r["mut_s2_in_triad_shell"] == 0
        assert r["glu_collar_banned_aa"] == 0
        assert r["glu_collar_polar"] == 0
        assert r["min_d_tag_arg_cat_A"] > 5.5
        assert "C" not in r["catcher_seq"] and "C" not in r["tag_seq"]

    d0 = {
        "design_id": "dry_w5_3_bb04_t1",
        "meta_json": "",
        "tag_template_meta": H2_TEMPLATE_META,
        **recs[0],
    }
    jobs = build_wave4c_af3_jobs([d0], modes=("loop_gfp", "loop_halo", "bare_host_gfp"))
    wt_msas = prepare_wt_host_msas(jobs, DEFAULT_MSA_CACHE, jackhmmer_cpus=4)
    jsons = assemble_pilot40_jsons(jobs, wt_msas, out_dir / "dry_a3m", seeds=[101])
    assert len(jsons) == 3, f"Expected 3 assembled chimeric A3M JSONs, got {len(jsons)}"
    for jp in jsons:
        payload = json.loads(jp.read_text())
        msa_str = payload["sequences"][0]["protein"]["unpairedMsa"]
        assert len(msa_str.splitlines()) >= 4

    # Verify unified catalytic counts on arm1a_bb04_t2__s02 holo samples
    t2_s02_holo: List[Dict[str, Any]] = []
    if ARM1A_AF3_TSV.exists():
        with ARM1A_AF3_TSV.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if row["design_id"] == "arm1a_bb04_t2__s02" and row["eval_mode"] == "holo":
                    t2_s02_holo.append(row)
        n_s, n_n, _, _, _ = _compute_catalytic_counts(t2_s02_holo)
        assert n_s == 0 and n_n == 3, f"Expected n_cat_strict=0, n_cat_near=3 on t2__s02, got {(n_s, n_n)}"
    else:
        n_s, n_n = -1, -1

    rep = {
        "dry_test": "W5-3",
        "bb04_verified_slots": [
            (s["chemistry"], s["catcher_cat_resseq"], s["tag_cat_resseq"], s["catcher_glu_resseq"])
            for s in slots
        ],
        "n_valid_designs": len(recs),
        "top_design": {
            "tag_seq": recs[0]["tag_seq"],
            "n_s1_unlocked": recs[0]["n_s1_unlocked"],
            "n_s2_redesign": recs[0]["n_s2_redesign"],
            "mut_in_dtag_le_5p5_dtriad_gt_5p5": recs[0]["mut_in_dtag_le_5p5_dtriad_gt_5p5"],
            "mut_s2_in_triad_shell": recs[0]["mut_s2_in_triad_shell"],
            "glu_collar_banned_aa": recs[0]["glu_collar_banned_aa"],
            "glu_collar_nonpolar": recs[0]["glu_collar_nonpolar"],
            "glu_collar_polar": recs[0]["glu_collar_polar"],
            "min_d_tag_arg_cat_A": recs[0]["min_d_tag_arg_cat_A"],
            "catcher_pI": recs[0]["catcher_pI"],
        },
        "assembled_chimeric_a3m_count": len(jsons),
        "t2_s02_unified_cat_check": {"n_cat_strict": n_s, "n_cat_near": n_n},
    }
    (out_dir / "dry_test_w5_3.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50/dry_tests"))
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    r1 = run_w5_1(args.out_dir / "w5_1")
    r2 = run_w5_2(args.out_dir / "w5_2")
    r3 = run_w5_3(args.out_dir / "w5_3")
    summary = {"wall_s": round(time.time() - t0, 1), "W5-1": r1, "W5-2": r2, "W5-3": r3}
    (args.out_dir / "dry_tests_all_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
