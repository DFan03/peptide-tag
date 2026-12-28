#!/usr/bin/env python3
"""Mandatory 3 Neon Dry Tests for Wave-5C v5.2 on work CPU before launching work:0 A100 production."""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE4_DIR),
    str(WAVE4B_DIR),
    str(WAVE4C_DIR),
    str(WAVE2_V30_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from arm2_bb08_polish import BB08_S1_HOLO_CIF, BB08_S2_HOLO_CIF, generate_arm2_designs  # noqa: E402
from common_wave4b import DEFAULT_REF_PDB_DIR, WT_SFGFP_238  # noqa: E402
from common_wave4c import DEFAULT_CAL_JSON, DEFAULT_MSA_CACHE, MTGASE_PREP_PYTHON  # noqa: E402
from common_wave5c import (  # noqa: E402
    WT_1HZH_FC_217,
    _load_1hzh_reference,
    build_wave5c_af3_jobs,
    prepare_wt_host_msas_v5c,
    score_af3_loop_v5c,
)
from run_af3_controls_r2 import seq_sha12  # noqa: E402
from run_af3_pilot40_validation import assemble_pilot40_jsons  # noqa: E402
from run_chai1_wave5c import build_chai1_wave5c_jobs  # noqa: E402
from score_bakeoff_filters import extract_chain_sequence_and_ca, parse_structure_atoms  # noqa: E402
from score_wave2_v30 import evaluate_two_tier_fto  # noqa: E402

WAVE5B_STEP_A2 = Path("<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2")


def run_dry_test_1(out_dir: Path) -> Dict[str, Any]:
    """Dry Test 1: Chimeric A3Ms (264/264/243/238 aa) + linker_pad mask + 1HZH ref + Chai-1 env."""
    out_dir.mkdir(parents=True, exist_ok=True)
    ab_src = Path(
        "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/triad_mpnn/v43_L106_340x__bb08/"
        "site02_MC_4H_std_T_std_2/clean_0_025.pdb"
    )
    meta_src = Path(
        "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/triad_mpnn/v43_L106_340x__bb08/"
        "site02_MC_4H_std_T_std_2/tA2_v43_L106_340x__bb08_s2_T_std_2_meta.json"
    )
    at = parse_structure_atoms(ab_src)
    c_seq, _, _ = extract_chain_sequence_and_ca(at, "A")
    t_seq, _, _ = extract_chain_sequence_and_ca(at, "B")
    design = {
        "design_id": "drytest_bb08_s2",
        "file": str(ab_src),
        "ab_pdb": str(ab_src),
        "meta_json": str(meta_src),
        "chemistry": "MC_4H_std",
        "catcher_seq": c_seq,
        "tag_seq": t_seq,
    }
    modes = ("loop_gfp_172_GGGGS", "loop_gfp_22_GGGGS", "igg_ch3_s428_GGGGS", "igg_hc_c")
    jobs = build_wave5c_af3_jobs([design], modes=modes)
    by_mode = {j["eval_mode"]: j for j in jobs}
    assert len(by_mode["loop_gfp_172_GGGGS"]["chains"][0][1]) == 264
    assert by_mode["loop_gfp_172_GGGGS"]["prefix_len"] == 172
    assert by_mode["loop_gfp_172_GGGGS"]["msa_insert_len"] == 26
    assert by_mode["loop_gfp_172_GGGGS"]["insert_range"] == (178, 193)
    assert by_mode["loop_gfp_172_GGGGS"]["linker_pad"] == (5, 5)

    assert len(by_mode["loop_gfp_22_GGGGS"]["chains"][0][1]) == 264
    assert by_mode["loop_gfp_22_GGGGS"]["prefix_len"] == 22
    assert by_mode["loop_gfp_22_GGGGS"]["msa_insert_len"] == 26
    assert by_mode["loop_gfp_22_GGGGS"]["insert_range"] == (28, 43)
    assert by_mode["loop_gfp_22_GGGGS"]["linker_pad"] == (5, 5)

    assert len(by_mode["igg_ch3_s428_GGGGS"]["chains"][0][1]) == 243
    assert by_mode["igg_ch3_s428_GGGGS"]["prefix_len"] == 170
    assert by_mode["igg_ch3_s428_GGGGS"]["msa_insert_len"] == 26
    assert by_mode["igg_ch3_s428_GGGGS"]["insert_range"] == (176, 191)
    assert by_mode["igg_ch3_s428_GGGGS"]["linker_pad"] == (5, 5)

    assert len(by_mode["igg_hc_c"]["chains"][0][1]) == 238
    assert by_mode["igg_hc_c"]["prefix_len"] == 217
    assert by_mode["igg_hc_c"]["msa_insert_len"] == 21
    assert by_mode["igg_hc_c"]["insert_range"] == (223, 238)
    assert by_mode["igg_hc_c"]["linker_pad"] == (5, 0)

    # Load real cached WT_SFGFP_238 (0731bc3a3850) + build stub A3M for WT_1HZH_FC_217 on CPU
    wt_msas = prepare_wt_host_msas_v5c(
        [by_mode["loop_gfp_172_GGGGS"]],
        msa_roots=[DEFAULT_MSA_CACHE],
        write_cache_dir=out_dir / "tmp_msa",
    )
    gfp_sha = seq_sha12(WT_SFGFP_238)
    assert gfp_sha == "0731bc3a3850" and gfp_sha in wt_msas
    fc_sha = seq_sha12(WT_1HZH_FC_217)
    stub_fc_a3m = f">query\n{WT_1HZH_FC_217}\n>homolog1\n{'A' * 217}\n>homolog2\n{WT_1HZH_FC_217.lower()[:0] + WT_1HZH_FC_217}\n"
    wt_msas[fc_sha] = stub_fc_a3m

    jsons = assemble_pilot40_jsons(jobs, wt_msas, out_dir / "assembled_a3m", seeds=[101])
    assert len(jsons) == 4
    a3m_lengths: Dict[str, int] = {}
    for jp in jsons:
        payload = json.loads(jp.read_text())
        mode = jp.stem.split("__", 1)[1]
        seq = payload["sequences"][0]["protein"]["sequence"]
        msa_lines = payload["sequences"][0]["protein"]["unpairedMsa"].splitlines()
        assert msa_lines[1] == seq
        assert len(msa_lines) >= 4
        for ln in msa_lines[3::2]:
            n_cols = sum(1 for c in ln if not c.islower())
            assert n_cols == len(seq), f"Col mismatch in {mode}: {n_cols} != {len(seq)}"
        a3m_lengths[mode] = len(seq)

    # Verify linker_pad excludes all 5 GGGGS residues from nontag_bsa & ipsae_nontag_cargo
    # Construct a minimal synthetic CIF + confidences JSON where GGGGS (173..177, 194..198) contacts Catcher (chain B)
    cif_p = out_dir / "synth_gfp172_5g.cif"
    conf_p = out_dir / "synth_gfp172_5g_conf.json"
    # Build 264-aa Chain A (1..264) + 10-aa Chain B (1..10), placing A:173..177 & A:194..198 right next to B:1..10,
    # and A:1..172 / A:199..264 50 A away!
    cif_lines = [
        "data_synth",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
    ]
    aid = 1
    for r in range(1, 265):
        if 173 <= r <= 198:
            x, y, z = 0.0 + (r - 173) * 0.5, 0.0, 0.0
        else:
            x, y, z = 80.0 + r * 0.1, 80.0, 80.0
        cif_lines.append(f"ATOM {aid} C CA ALA A {r} {x:.3f} {y:.3f} {z:.3f} {r} A")
        aid += 1
    for r in range(1, 11):
        x, y, z = 1.0 + r * 0.3, 2.0, 0.0
        cif_lines.append(f"ATOM {aid} C CA ALA B {r} {x:.3f} {y:.3f} {z:.3f} {r} B")
        aid += 1
    cif_p.write_text("\n".join(cif_lines) + "\n")

    n_tok = 274
    pae = np.full((n_tok, n_tok), 25.0, dtype=float)
    tc = ["A"] * 264 + ["B"] * 10
    tr = list(range(1, 265)) + list(range(1, 11))
    # Set low PAE=2.0 between Chain B and A:173..198 (both tag 178..193 AND GGGGS 173..177, 194..198)
    for bi in range(264, 274):
        for ai in range(172, 198):
            pae[bi, ai] = 2.0
            pae[ai, bi] = 2.0
    conf_p.write_text(json.dumps({
        "pae": pae.tolist(),
        "token_chain_ids": tc,
        "token_res_ids": tr,
    }))

    m_pad5 = score_af3_loop_v5c(
        conf_p, cif_p, host="gfp", host_chain="A", catcher_chain="B",
        tag_range_1based=(178, 193), linker_pad=(5, 5), cal_json=DEFAULT_CAL_JSON,
    )
    m_pad2 = score_af3_loop_v5c(
        conf_p, cif_p, host="gfp", host_chain="A", catcher_chain="B",
        tag_range_1based=(178, 193), linker_pad=(2, 2), cal_json=DEFAULT_CAL_JSON,
    )
    assert m_pad5["ipsae_nontag_cargo"] == 0.0 and m_pad5["nontag_bsa_1sided_A2"] == 0.0, f"linker_pad=(5,5) leaked: {m_pad5}"
    assert m_pad2["ipsae_nontag_cargo"] >= 0.15 and m_pad2["nontag_bsa_1sided_A2"] > 0.0, f"Expected pad=(2,2) leak signal: {m_pad2}"

    # Verify 1HZH reference geometry
    igg_ref = _load_1hzh_reference()
    assert igg_ref["fc_seq"] == WT_1HZH_FC_217
    assert len(igg_ref["cdr_xyz"]) == 1108
    assert len(igg_ref["fcrn_xyz"]) == 284

    # Verify Chai-1 env imports cleanly offline & emits strictly apo1x/holo/apo2x
    chai_jobs = build_chai1_wave5c_jobs([design])
    assert [j["eval_mode"] for j in chai_jobs] == ["apo1x", "holo", "apo2x"]
    chai_env = dict(os.environ)
    chai_env.update({
        "CHAI_DOWNLOADS_DIR": "<DATA_ROOT>/pd/weights/chai1",
        "HF_HOME": "<DATA_ROOT>/hf_cache",
        "HF_HUB_OFFLINE": "1",
        "TRANSFORMERS_OFFLINE": "1",
    })
    chk = subprocess.run(
        [
            "<DATA_ROOT>/miniforge3/envs/chai1/bin/python",
            "-c",
            "import os; from chai_lab.chai1 import run_inference; print('CHAI1_OK', os.environ['CHAI_DOWNLOADS_DIR'])",
        ],
        env=chai_env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "CHAI1_OK" in chk.stdout

    rep = {
        "dry_test": "DryTest_1",
        "status": "PASS",
        "a3m_lengths": a3m_lengths,
        "a3m_errors": 0,
        "linker_pad_5_5_nontag_ipsae": m_pad5["ipsae_nontag_cargo"],
        "linker_pad_5_5_nontag_bsa": m_pad5["nontag_bsa_1sided_A2"],
        "linker_pad_2_2_control_nontag_ipsae": m_pad2["ipsae_nontag_cargo"],
        "linker_pad_2_2_control_nontag_bsa": m_pad2["nontag_bsa_1sided_A2"],
        "wt_1hzh_fc_len": len(igg_ref["fc_seq"]),
        "igg_cdr_atoms": len(igg_ref["cdr_xyz"]),
        "igg_fcrn_atoms": len(igg_ref["fcrn_xyz"]),
        "chai1_import": chk.stdout.strip(),
        "chai1_modes": [j["eval_mode"] for j in chai_jobs],
    }
    (out_dir / "dry_test_1.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_dry_test_2(out_dir: Path) -> Dict[str, Any]:
    """Dry Test 2: Arm 2A/2B 16 surgical bb08 variants FTO & pre-mutation invariants."""
    out_dir.mkdir(parents=True, exist_ok=True)

    # Confirm raw I67K/A68E/M71E/K75E FAILS evaluate_two_tier_fto per BCO-5!
    at_s2 = parse_structure_atoms(BB08_S2_HOLO_CIF)
    c_s2, ca_s2, _ = extract_chain_sequence_and_ca(at_s2, "A")
    t_s2, _, _ = extract_chain_sequence_and_ca(at_s2, "B")
    bad_arr = list(c_s2)
    for pos1, aa in ((67, "K"), (68, "E"), (71, "E"), (75, "E")):
        bad_arr[pos1 - 1] = aa
    bad_fto = evaluate_two_tier_fto("".join(bad_arr), ca_s2, t_s2, ref_pdb_dir=DEFAULT_REF_PDB_DIR, tm_cap=0.45, cat_tag_idx0=12)
    assert bad_fto["catcher_fto_pass"] is False, f"Expected raw I67K/A68E/M71E/K75E to fail FTO, got {bad_fto}"

    gen = generate_arm2_designs(out_dir / "arm2_gen")
    designs = gen["designs"]
    assert len(designs) == 16

    arm2a = [d for d in designs if d["design_id"].startswith("w5c_arm2A_")]
    arm2b = [d for d in designs if d["design_id"].startswith("w5c_arm2B_")]
    assert len(arm2a) == 8 and len(arm2b) == 8

    for d in designs:
        c_seq = d["catcher_seq"]
        t_seq = d["tag_seq"]
        assert d["catcher_fto_pass"] is True
        assert "C" not in c_seq and "C" not in t_seq
        assert not re.search(r"N[^P][STC]", c_seq)
        assert t_seq[12] == "D"
        assert c_seq[94] == "K"  # K95

    for d in arm2a:
        c_seq = d["catcher_seq"]
        assert c_seq[66] != "I", f"{d['design_id']} failed I67 pre-mutation!"
        assert c_seq[69] == "E"  # E70
        assert c_seq[97] == "Y"  # Y98
        assert c_seq[85] == "T" and c_seq[90] == "E"  # D86T, Q91E locked

    for d in arm2b:
        c_seq = d["catcher_seq"]
        assert c_seq[85] in ("T", "D", "E"), f"{d['design_id']} failed V86 pre-mutation: {c_seq[85]}"
        assert c_seq[90] in ("E", "Q"), f"{d['design_id']} failed A91 pre-mutation: {c_seq[90]}"
        assert c_seq[86] == "E"  # E87
        assert c_seq[65] == "Y"  # Y66

    rep = {
        "dry_test": "DryTest_2",
        "status": "PASS",
        "raw_bad_revertant_fto_pass": bad_fto["catcher_fto_pass"],
        "n_arm2_total": len(designs),
        "n_arm2A": len(arm2a),
        "n_arm2B": len(arm2b),
        "n_fto_pass": sum(1 for d in designs if d["catcher_fto_pass"]),
        "arm2A_i67_mutated_all": all(d["catcher_seq"][66] != "I" for d in arm2a),
        "arm2B_v86_mutated_all": all(d["catcher_seq"][85] in ("T", "D", "E") for d in arm2b),
        "arm2A_triad_Y98_all": all(d["catcher_seq"][94] == "K" and d["catcher_seq"][69] == "E" and d["catcher_seq"][97] == "Y" for d in arm2a),
        "arm2B_triad_Y66_all": all(d["catcher_seq"][94] == "K" and d["catcher_seq"][86] == "E" and d["catcher_seq"][65] == "Y" for d in arm2b),
        "variants": [
            {
                "design_id": d["design_id"],
                "tag_seq": d["tag_seq"],
                "pos66_67_68_71_75": "".join(d["catcher_seq"][p - 1] for p in (66, 67, 68, 71, 75)),
                "pos86_91": f"{d['catcher_seq'][85]}{d['catcher_seq'][90]}",
                "catcher_fto_pass": d["catcher_fto_pass"],
                "max_sym_tm": round(d["catcher_max_sym_tm"], 4),
                "pI": d["pI"],
            }
            for d in designs
        ],
    }
    (out_dir / "dry_test_2.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_dry_test_3(out_dir: Path) -> Dict[str, Any]:
    """Dry Test 3: Patched score_universal_exit_and_cys.py --max-rigid-graze-nch 2 on bb08_s1 & bb08_s2."""
    out_dir.mkdir(parents=True, exist_ok=True)
    manifest = [
        {
            "id": "tA2_v43_L106_340x__bb08_s1_T_std_2",
            "catcher_chain": "A",
            "tag_chain": "B",
            "holo_path": str(WAVE5B_STEP_A2 / "af3_stage1/preds/tA2_v43_L106_340x__bb08_s1_T_std_2__holo"),
            "apo_path": str(WAVE5B_STEP_A2 / "af3_stage1/preds/tA2_v43_L106_340x__bb08_s1_T_std_2__apo1x"),
            "af3_chimeric_loop_status": "PASS",
            "af3_loop_0clash": True,
            "triad": {"lys": ["A", 95], "asx": ["B", 13], "acid_base": ["A", 87]},
        },
        {
            "id": "tA2_v43_L106_340x__bb08_s2_T_std_2",
            "catcher_chain": "A",
            "tag_chain": "B",
            "holo_path": str(WAVE5B_STEP_A2 / "af3_stage1/preds/tA2_v43_L106_340x__bb08_s2_T_std_2__holo"),
            "apo_path": str(WAVE5B_STEP_A2 / "af3_stage1/preds/tA2_v43_L106_340x__bb08_s2_T_std_2__apo1x"),
            "af3_chimeric_loop_status": "FAIL",
            "af3_loop_0clash": True,
            "triad": {"lys": ["A", 95], "asx": ["B", 13], "acid_base": ["A", 70]},
        },
    ]
    man_p = out_dir / "dry3_manifest.json"
    tsv_p = out_dir / "dry3_exit_cys.tsv"
    json_p = out_dir / "dry3_exit_cys.json"
    man_p.write_text(json.dumps(manifest, indent=2) + "\n")

    subprocess.run(
        [
            str(MTGASE_PREP_PYTHON),
            str(WAVE4_DIR / "score_universal_exit_and_cys.py"),
            "--input-manifest", str(man_p),
            "--out-tsv", str(tsv_p),
            "--out-json", str(json_p),
            "--max-rigid-graze-nch", "2",
        ],
        check=True,
    )
    recs = {r["id"]: r for r in json.loads(json_p.read_text())}
    s1 = recs["tA2_v43_L106_340x__bb08_s1_T_std_2"]
    s2 = recs["tA2_v43_L106_340x__bb08_s2_T_std_2"]

    s1_theta_n = float(s1["cones"]["N_term"]["theta_min_deg"])
    s2_theta_n = float(s2["cones"]["N_term"]["theta_min_deg"])
    assert s1_theta_n >= 124.0 and int(s1["cys_n_gold_rk"]) == 3
    assert s2_theta_n >= 124.0 and int(s2["cys_n_gold_rk"]) >= 1

    rep = {
        "dry_test": "DryTest_3",
        "status": "PASS",
        "bb08_s1": {
            "theta_N_deg": s1_theta_n,
            "theta_C_deg": float(s1["cones"]["C_term"]["theta_min_deg"]),
            "cys_n_gold_rk": int(s1["cys_n_gold_rk"]),
            "cys_top1_res": s1["cys_top1_res"],
            "cys_top1_tier": s1["cys_top1_tier"],
            "dye65_min_open_az": int(s1["cys_top1_metrics"]["dye65_min_open_az"]),
        },
        "bb08_s2": {
            "theta_N_deg": s2_theta_n,
            "theta_C_deg": float(s2["cones"]["C_term"]["theta_min_deg"]),
            "cys_n_gold_rk": int(s2["cys_n_gold_rk"]),
            "cys_top1_res": s2["cys_top1_res"],
            "cys_top1_tier": s2["cys_top1_tier"],
            "dye65_min_open_az": int(s2["cys_top1_metrics"]["dye65_min_open_az"]),
        },
    }
    (out_dir / "dry_test_3.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52/dry_tests"))
    args = ap.parse_args()

    t0 = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    r1 = run_dry_test_1(args.out_dir / "dt1")
    r2 = run_dry_test_2(args.out_dir / "dt2")
    r3 = run_dry_test_3(args.out_dir / "dt3")
    summary = {"wall_s": round(time.time() - t0, 1), "DryTest_1": r1, "DryTest_2": r2, "DryTest_3": r3}
    (args.out_dir / "dry_tests_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
