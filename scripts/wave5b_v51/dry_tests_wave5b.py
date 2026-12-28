#!/usr/bin/env python3
"""Mandatory Neon Dry Tests W5B-1, W5B-2, W5B-3 on work CPU before launching Wave-5B GPU production."""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5_DIR),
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

from common_wave4c import DEFAULT_MSA_CACHE, build_wave4c_af3_jobs, check_tag_fto_and_dev  # noqa: E402
from common_wave5b import (  # noqa: E402
    DETERMINISTIC_TAG_PANEL,
    TAG_PANEL_LABELS,
    calibrated_apo1x_ok,
    cif_to_ab_pdb,
    evaluate_stage1_gate,
)
from install_triad_on_binder_v5 import prescreen_deterministic_tags, scan_triads_union  # noqa: E402
from run_af3_pilot40_validation import assemble_pilot40_jsons  # noqa: E402
from run_af3_stageAB_reanchor import prepare_wt_host_msas  # noqa: E402
from trackA_backside import WAVE5_TRACK2_PDBS, rescue_track2_backbone_outer_only  # noqa: E402
from trackB_bb04 import generate_trackB_designs  # noqa: E402

WAVE5_ROOT = Path("<DATA_ROOT>/peptide_tag/wave5_v50")
BB07_HOLO_CIF = WAVE5_ROOT / "track0/af3_stage1/preds/t0_v43_L102_340x__bb07__surfMPNN_v2_s01__holo/seed-101_sample-0/t0_v43_L102_340x__bb07__surfMPNN_v2_s01__holo_seed-101_sample-0_model.cif"
BB08_HOLO_CIF = WAVE5_ROOT / "track0/af3_stage1/preds/t0_v43_L106_340x__bb08__surfMPNN_v2_s01__holo/seed-101_sample-0/t0_v43_L106_340x__bb08__surfMPNN_v2_s01__holo_seed-101_sample-0_model.cif"


def run_w5b_1(out_dir: Path) -> Dict[str, Any]:
    """Dry Test W5B-1: Track-2 disk rescue (no bb03 polish) + chimeric A3M + calibrated Stage-1/promote gate."""
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Calibrated Stage-1 gate check on Wave-5 Track 0 / Track 1 / Track 2 design-level TSVs
    rows_by_id: Dict[str, Dict[str, str]] = {}
    for tsv_p in (
        WAVE5_ROOT / "track0/summary_track0_design_level.tsv",
        WAVE5_ROOT / "track1/summary_track1_design_level.tsv",
        WAVE5_ROOT / "track2/summary_track2_design_level.tsv",
    ):
        with tsv_p.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rows_by_id[r["design_id"]] = r

    expected_gate = {
        "t0_v43_L102_340x__bb07__surfMPNN_v2_s01": True,
        "t0_v43_L106_340x__bb08__surfMPNN_v2_s01": True,
        "t0_s4183_rescue_s01": True,
        "t1_bb04_s3_T_inv_1": True,
        "t1_bb04_s3_T_inv_2": True,
        "t2_rfd4_v5_H2_Ip_EG_v2_L102_340x__bb07__surfMPNN_v2": False,
        "t1_v43_bb03_polished_s4_T_inv11_1": False,
    }
    gate_checks: Dict[str, Any] = {}
    for did, exp in expected_gate.items():
        r = rows_by_id[did]
        is_cat = r["chemistry"] != "NONE"
        got = evaluate_stage1_gate(
            apo1_med_ptm=float(r["apo1x_med_ptm"]),
            apo1_med_plddt=float(r["apo1x_med_plddt"]),
            holo_max_ip=float(r["holo_max_ipsae"]),
            holo_med_rmsd=float(r["holo_med_ca_rmsd_A"]),
            f2_max_ip=float(r["free2x_max_ipsae"]),
            n_cat_strict=int(float(r["n_cat_strict"])),
            apo_holo_rmsd=float(r["apo_vs_holo_rmsd_A"]),
            is_cat=is_cat,
        )
        assert got is exp, f"Gate mismatch for {did}: expected {exp}, got {got} (row={r})"
        apo_ok = calibrated_apo1x_ok(
            float(r["apo1x_med_ptm"]),
            float(r["apo1x_med_plddt"]),
            float(r["holo_max_ipsae"]),
            int(float(r["n_cat_strict"])),
            float(r["apo_vs_holo_rmsd_A"]),
        )
        gate_checks[did] = {
            "expected": exp,
            "s1_pass": got,
            "calibrated_apo1x_ok": apo_ok,
            "apo1x_med_ptm": float(r["apo1x_med_ptm"]),
            "apo1x_med_plddt": float(r["apo1x_med_plddt"]),
            "holo_max_ipsae": float(r["holo_max_ipsae"]),
            "apo_vs_holo_rmsd_A": float(r["apo_vs_holo_rmsd_A"]),
            "n_cat_strict": int(float(r["n_cat_strict"])),
        }

    # Verify bb07 (0.71), bb08 (0.69), s4183 (0.68) all pass calibrated_apo1x_ok for track0_promote
    for did in (
        "t0_v43_L102_340x__bb07__surfMPNN_v2_s01",
        "t0_v43_L106_340x__bb08__surfMPNN_v2_s01",
        "t0_s4183_rescue_s01",
    ):
        assert gate_checks[did]["calibrated_apo1x_ok"] is True

    # 2. Disk rescue outer-only surfMPNN_v2 on rfd4_v5_L106_bb07 & rfd4_v5_L102_bb02
    rescued_all: List[Dict[str, Any]] = []
    rescue_by_bb: Dict[str, Any] = {}
    for idx_r, bb_id in enumerate(
        ("rfd4_v5_H2_Ip_EG_v2_L106_340x__bb07", "rfd4_v5_H2_Ip_EG_v2_L102_340x__bb02"),
        1,
    ):
        short_id = bb_id.replace("rfd4_v5_H2_Ip_EG_v2_", "v5_")
        cands = rescue_track2_backbone_outer_only(
            bb_id=short_id,
            ab_pdb=WAVE5_TRACK2_PDBS / f"{bb_id}_ab.pdb",
            full_pdb=WAVE5_TRACK2_PDBS / f"{bb_id}_full.pdb",
            out_dir=out_dir / "rescue" / short_id,
            seed=5100 + idx_r * 19,
            k_pick=2,
        )
        assert len(cands) >= 2, f"Expected >= 2 valid rescue candidates for {short_id}, got {len(cands)}"
        for c in cands:
            assert c["cys_count"] == 0
            assert c["catcher_fto_ok"] is True
            assert c["max_apo_hyd_patch_A2"] <= 220.0
            assert c["unlocked_inside_5p5_resnums"] == []
            assert c["frozen_pocket_mutations"] == 0
        rescued_all.extend(cands)
        rescue_by_bb[short_id] = [
            {
                "design_id": c["design_id"],
                "max_apo_hyd_patch_A2": c["max_apo_hyd_patch_A2"],
                "core_np_total": c["core_np_total"],
                "rim_wf": c["rim_wf"],
                "holo_exposed_rim_w": c["holo_exposed_rim_w"],
                "max_theta_exit_deg": c["max_theta_exit_deg"],
                "cys_count": c["cys_count"],
                "catcher_fto_ok": c["catcher_fto_ok"],
                "pI": c["pI"],
            }
            for c in cands
        ]

    # 3. Chimeric A3M assembly check on rescued candidates (0 errors)
    jobs = build_wave4c_af3_jobs(rescued_all[:2], modes=("loop_gfp", "loop_halo", "bare_host_gfp"))
    wt_msas = prepare_wt_host_msas(jobs, DEFAULT_MSA_CACHE, jackhmmer_cpus=4)
    jsons = assemble_pilot40_jsons(jobs, wt_msas, out_dir / "chimeric_a3m", seeds=[101])
    assert len(jsons) == len(jobs) and len(jsons) >= 6
    for jp in jsons:
        payload = json.loads(jp.read_text())
        assert len(payload["sequences"][0]["protein"]["unpairedMsa"].splitlines()) >= 4

    rep = {
        "dry_test": "W5B-1",
        "gate_checks": gate_checks,
        "rescue_counts": {k: len(v) for k, v in rescue_by_bb.items()},
        "rescue_details": rescue_by_bb,
        "chimeric_a3m_assembled": len(jsons),
        "chimeric_a3m_errors": 0,
    }
    (out_dir / "dry_test_w5b_1.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_w5b_2(out_dir: Path) -> Dict[str, Any]:
    """Dry Test W5B-2: Track B bb04_hybrid_base + oxyanion locks + Glu-collar omit Y + 8+8+6=22 unique seqs."""
    out_dir.mkdir(parents=True, exist_ok=True)

    # Verify deterministic Tag panel T_std_1..3 & T_inv_1..2
    assert DETERMINISTIC_TAG_PANEL[("MC_4H_std", 13)][2] == "RVSYQVREGTYTDQVQ"
    tag_checks: Dict[str, Any] = {}
    for (chem, t_cat_r), seqs in (
        (("MC_4H_std", 13), DETERMINISTIC_TAG_PANEL[("MC_4H_std", 13)]),
        (("MC_4H_inv", 4), DETERMINISTIC_TAG_PANEL[("MC_4H_inv", 4)]),
    ):
        for seq in seqs:
            ok, info = check_tag_fto_and_dev(
                seq, cat_tag_idx0=t_cat_r - 1, allow_catalytic_lys=(chem == "MC_4H_inv"), post_triad=True
            )
            assert ok is True, f"Tag {seq} failed check_tag_fto_and_dev: {info}"
            tag_checks[TAG_PANEL_LABELS[seq]] = {"seq": seq, "ok": ok, "gravy": info["gravy"], "nw_id": info["tag_max_ref_nw_id"]}

    gen = generate_trackB_designs(out_dir / "trackB_gen")
    hb_info = gen["hb_info"]
    designs = gen["designs"]

    assert hb_info["diffs_inside_5p5"] == []
    assert len(designs) == 22
    assert len({d["pair_sha1"] for d in designs}) == 22

    by_sub: Dict[str, List[Dict[str, Any]]] = {"B1_s1": [], "B2_s3": [], "B3_s2": []}
    for d in designs:
        c_seq = d["catcher_seq"]
        t_seq = d["tag_seq"]
        sub = d["subtrack"]
        assert "C" not in c_seq and "C" not in t_seq
        assert not re.search(r"N[^P][ST]", c_seq)
        assert d["catcher_fto_ok"] is True
        assert d["glu_collar_polar"] == 0
        assert d["glu_collar_banned_aa"] == 0
        assert d["min_d_tag_arg_cat_A"] > 5.5
        if sub == "B1_s1":
            assert c_seq[89] == "Y"  # Y90 locked
            assert c_seq[81] == "L"  # L82 locked (L82A banned)
            for p1, aa in ((1, "S"), (8, "I"), (23, "V"), (29, "D"), (30, "A"), (34, "K"), (52, "E")):
                assert c_seq[p1 - 1] == aa
        elif sub == "B2_s3":
            assert c_seq[43] == "N"  # N44 locked
            for p1, aa in ((6, "V"), (9, "E"), (15, "L"), (20, "D"), (23, "V"), (24, "L"), (52, "E"), (78, "F")):
                assert c_seq[p1 - 1] == aa
        elif sub == "B3_s2":
            assert c_seq[89] == "Y"  # Y90 locked
            assert c_seq[81] not in ("A", "G")  # L82A/G omitted
            for p1, aa in ((8, "I"), (52, "E"), (94, "I"), (102, "Q")):
                assert c_seq[p1 - 1] == aa
        by_sub[sub].append(d)

    assert len(by_sub["B1_s1"]) == 8
    assert len(by_sub["B2_s3"]) == 8
    assert len(by_sub["B3_s2"]) == 6

    rep = {
        "dry_test": "W5B-2",
        "hb_diffs_vs_parent": hb_info["diffs_vs_parent"],
        "hb_diffs_inside_5p5": hb_info["diffs_inside_5p5"],
        "tag_checks": tag_checks,
        "counts": {k: len(v) for k, v in by_sub.items()},
        "total_unique_designs": len(designs),
        "max_glu_collar_polar": max(d["glu_collar_polar"] for d in designs),
        "min_glu_collar_nonpolar": min(d["glu_collar_nonpolar"] for d in designs),
        "all_catcher_fto_ok": all(d["catcher_fto_ok"] for d in designs),
        "b1_y90_locked_all": all(d["catcher_seq"][89] == "Y" for d in by_sub["B1_s1"]),
        "b1_l82_locked_all": all(d["catcher_seq"][81] == "L" for d in by_sub["B1_s1"]),
        "b2_n44_locked_all": all(d["catcher_seq"][43] == "N" for d in by_sub["B2_s3"]),
        "b3_y90_locked_all": all(d["catcher_seq"][89] == "Y" for d in by_sub["B3_s2"]),
        "b3_l82_no_AG_all": all(d["catcher_seq"][81] not in ("A", "G") for d in by_sub["B3_s2"]),
    }
    (out_dir / "dry_test_w5b_2.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_w5b_3(out_dir: Path) -> Dict[str, Any]:
    """Dry Test W5B-3: Step A2 scan_triads_union + T_std_3 triad compatibility on t0_v43_L102_bb07 (& bb08)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    results_by_scaf: Dict[str, Any] = {}

    for scaf_name, cif_p in (("t0_v43_L102_bb07", BB07_HOLO_CIF), ("t0_v43_L106_bb08", BB08_HOLO_CIF)):
        sc_dir = out_dir / scaf_name
        ab_pdb = cif_to_ab_pdb(cif_p, sc_dir / f"{scaf_name}_ab.pdb")
        cands = scan_triads_union(ab_pdb, sc_dir / "scan", allowed_tag_res=(4, 11, 13))
        std13_hits: List[Dict[str, Any]] = []
        for c in cands:
            if not (c["chemistry"] == "MC_4H_std" and int(c["tag_cat_resseq"]) == 13):
                continue
            ps_dir = sc_dir / f"ps_{c['catcher_cat_resseq']}_{c['tag_cat_resseq']}_{c['catcher_glu_resseq']}"
            vtags = prescreen_deterministic_tags(ab_pdb, c, ps_dir)
            bd = float(c["burgi_dunitz_deg"])
            std13_hits.append({
                "slot": f"C:{c['catcher_cat_resseq']}-T:{c['tag_cat_resseq']}-C:{c['catcher_glu_resseq']}",
                "d_nz_cg": float(c["d_nz_cg"]),
                "burgi_dunitz_deg": bd,
                "max_head_rasa_holo": float(c["max_head_rasa_holo"]),
                "oxy_mode": c["oxy_info"]["oxy_mode"],
                "oxy_resseq": c["oxy_info"].get("oxy_resseq"),
                "bd_in_90_125": bool(90.0 <= bd <= 125.0),
                "valid_tags": [
                    {
                        "tag_label": vt["tag_label"],
                        "tag_seq": vt["tag_seq"],
                        "min_d_tag_arg_cat_A": vt["min_d_tag_arg_cat_A"],
                        "tag_fto_pass": vt["tag_info"]["tag_fto_pass"],
                    }
                    for vt in vtags
                ],
            })
        t_std3_compat = [
            h for h in std13_hits
            if h["bd_in_90_125"] and any(t["tag_seq"] == "RVSYQVREGTYTDQVQ" and t["tag_fto_pass"] for t in h["valid_tags"])
        ]
        assert len(t_std3_compat) >= 1, f"{scaf_name}: expected >=1 MC_4H_std(13) site compatible with T_std_3, got {std13_hits}"
        results_by_scaf[scaf_name] = {
            "n_total_triad_sites": len(cands),
            "n_mc4h_std_t13_sites": len(std13_hits),
            "n_t_std3_bd90_125_compatible": len(t_std3_compat),
            "mc4h_std_t13_sites": std13_hits,
        }

    rep = {"dry_test": "W5B-3", "scaffolds": results_by_scaf}
    (out_dir / "dry_test_w5b_3.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5b_v51/dry_tests"))
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    r1 = run_w5b_1(args.out_dir / "w5b_1")
    r2 = run_w5b_2(args.out_dir / "w5b_2")
    r3 = run_w5b_3(args.out_dir / "w5b_3")
    summary = {"wall_s": round(time.time() - t0, 1), "W5B-1": r1, "W5B-2": r2, "W5B-3": r3}
    (args.out_dir / "dry_tests_all_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
