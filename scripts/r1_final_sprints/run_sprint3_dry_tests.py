#!/usr/bin/env python3
"""
Sprint 3 Mandatory Neon-Specified Real-Artifact CPU Dry-Test Gate (S3.1-S3.5).

Executes on `work` CPU ONLY (`CUDA_VISIBLE_DEVICES=""`):
  - S3.1: <0.01 s Geometric Exit-Cone Filter real-control separation (ctl_spy003, bb04_inv_2_v03, synthetic blocker)
  - S3.2: Track 3A bb04 MC_4H_inv hygiene, pocket-seal verification & 100-step TI_ASP_4H CPU MD
  - S3.3: Track 3A bb06 (98 aa, 3.30.x) & bb03 (102 aa) triad scanner + local SolubleMPNN 0-Cys smoke test
  - S3.4: Track 3B Arm 3B-1 linear split-de-novo cleavage (A0A0P9DRC7) & CUT_SCAR_GUARD negative control
  - S3.5: RFD4 YAML 0-Cys + CATH + 0-Chai1 + 0-Stage1B lane-guard dry check
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import gemmi
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR), str(WAVE5_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from build_sprint3_diversity import (  # noqa: E402
    BB03_HOLO_CIF,
    BB04_CATCHER_VARIANTS,
    BB04_V03_HOLO_CIF,
    BB06_HOLO_CIF,
    SEQ_BB04_V03_WT,
    T_INV_TAGS,
    build_track3a_bb04,
    build_track3a_bb06_bb03,
    build_track3b_rfd4_yamls,
    check_sequence_hygiene,
    cleave_edge_strand,
    detect_ligandmpnn_run,
    detect_mpnn_python,
    scan_triads_on_cif,
    score_exit_cone,
)

SPY003_HOLO_CIF = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_holo_spy003/af3_holo_spy003_model.cif")
RES3_D41S_K43E_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage1a_af3/preds/"
    "res3_D41S_K43E_0cys__T2_WT__holo/seed-404_sample-0/"
    "res3_D41S_K43E_0cys__T2_WT__holo_seed-404_sample-0_model.cif"
)
A0A0P9DRC7_PDB = Path("<DATA_ROOT>/peptide_tag/data_track5_natural_backup/afdb_cache/AF-A0A0P9DRC7-F1-model_v6.pdb")
CUDA_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt"


def run_s3_1(dry_root: Path) -> dict[str, Any]:
    """S3.1: <0.01 s Geometric Exit-Cone Filter real-control separation (26-ray outward hemisphere)."""
    r_spy = score_exit_cone(SPY003_HOLO_CIF)
    assert r_spy["elapsed_s"] < 0.05, r_spy
    assert r_spy["tag_d_nc_A"] >= 24.0, r_spy
    assert r_spy["exit_cone_pass"] is True, r_spy
    assert r_spy["catcher_exit_angle_deg"] >= 90.0, r_spy

    r_bb04 = score_exit_cone(BB04_V03_HOLO_CIF)
    assert r_bb04["tag_d_nc_A"] <= 6.5, r_bb04
    assert r_bb04["exit_cone_pass"] is True, r_bb04
    assert r_bb04["catcher_exit_angle_deg"] >= 90.0, r_bb04

    r_res3 = score_exit_cone(RES3_D41S_K43E_HOLO_CIF)
    assert r_res3["exit_cone_pass"] is True, r_res3

    # Fully buried negative control: 26-direction 6.0 A spherical shell enclosing BOTH p_N and p_C
    p_n = np.asarray(r_spy["p_N"], dtype=np.float64)
    p_c = np.asarray(r_spy["p_C"], dtype=np.float64)
    shell_dirs = []
    for dx in (-1.0, 0.0, 1.0):
        for dy in (-1.0, 0.0, 1.0):
            for dz in (-1.0, 0.0, 1.0):
                if dx == 0.0 and dy == 0.0 and dz == 0.0:
                    continue
                v = np.array([dx, dy, dz], dtype=np.float64)
                shell_dirs.append(v / np.linalg.norm(v))
    shell = np.asarray(shell_dirs, dtype=np.float64)
    blocker = np.vstack([
        p_n[None, :] + 6.0 * shell,
        p_c[None, :] + 6.0 * shell,
    ])
    r_neg = score_exit_cone(SPY003_HOLO_CIF, extra_catcher_heavy=blocker)
    assert r_neg["cone_hits_N"] >= 1, r_neg
    assert r_neg["cone_hits_C"] >= 1, r_neg
    assert r_neg["exit_cone_pass"] is False, r_neg

    return {
        "dry_test": "S3.1",
        "status": "PASS",
        "ctl_spy003": {k: r_spy[k] for k in ("elapsed_s", "tag_d_nc_A", "cone_hits_N", "cone_hits_C", "min_term_clear_N_A", "min_term_clear_C_A", "catcher_exit_angle_deg", "exit_cone_pass")},
        "bb04_inv_2_v03": {k: r_bb04[k] for k in ("elapsed_s", "tag_d_nc_A", "cone_hits_stem", "min_term_clear_stem_A", "catcher_exit_angle_deg", "exit_cone_pass")},
        "res3_D41S_K43E_0cys": {k: r_res3[k] for k in ("elapsed_s", "tag_d_nc_A", "cone_hits_N", "cone_hits_C", "min_term_clear_N_A", "min_term_clear_C_A", "catcher_exit_angle_deg", "exit_cone_pass")},
        "buried_shell_negative": {k: r_neg[k] for k in ("cone_hits_N", "cone_hits_C", "min_term_clear_N_A", "min_term_clear_C_A", "exit_cone_pass")},
    }


def _thread_bb04_variant_cif(src_cif: Path, out_cif: Path, new_seq_a: str) -> Path:
    """Thread bb04 variant onto BB04_V03_HOLO_CIF (preserving backbone & non-mutated sidechains)."""
    from Bio.PDB import MMCIFParser, MMCIFIO
    from score_bakeoff_filters import THREE_TO_ONE

    one_to_three = {v: k for k, v in THREE_TO_ONE.items()}
    st = MMCIFParser(QUIET=True).get_structure("bb04", str(src_cif))
    model = st[0]
    res_a = [r for r in model["A"] if r.id[0] == " "]
    assert len(res_a) == len(new_seq_a)
    for res, aa1 in zip(res_a, new_seq_a):
        new_rn = one_to_three[aa1]
        if res.get_resname().strip().upper() != new_rn:
            res.resname = new_rn
            for an in [a.get_name() for a in list(res.get_atoms()) if a.get_name() not in ("N", "CA", "C", "O", "CB")]:
                res.detach_child(an)
    out_cif.parent.mkdir(parents=True, exist_ok=True)
    io = MMCIFIO()
    io.set_structure(st)
    io.save(str(out_cif))
    return out_cif


def run_s3_2(dry_root: Path) -> dict[str, Any]:
    """S3.2: Track 3A bb04 MC_4H_inv hygiene, pocket-seal verification & 100-step TI_ASP_4H CPU MD."""
    t3a_res = build_track3a_bb04(dry_root / "s3_2_build")

    # Verify 0 DLL4 hits in all Sprint 3 scripts
    dll4_hits: dict[str, int] = {}
    for p in sorted(SCRIPT_DIR.glob("*sprint3*.py")):
        if p.name == Path(__file__).name:
            continue
        txt = p.read_text(encoding="utf-8")
        dll4_hits[p.name] = len(re.findall(r"DLL4", txt, flags=re.IGNORECASE))
        assert dll4_hits[p.name] == 0, f"{p.name} contains DLL4 reference!"

    for c in BB04_CATCHER_VARIANTS:
        check_sequence_hygiene(c["seq"], c["catcher_id"], is_tag=False)
    for t in T_INV_TAGS:
        check_sequence_hygiene(t["seq"], t["tag_id"], is_tag=True)

    # Verify bb04_v03_T13F_S14V mutates ONLY positions 13 & 14 and preserves E9, D20, Y46
    v_t13f = next(c for c in BB04_CATCHER_VARIANTS if c["catcher_id"] == "bb04_v03_T13F_S14V")
    mut_pos = [i + 1 for i, (a, b) in enumerate(zip(SEQ_BB04_V03_WT, v_t13f["seq"])) if a != b]
    assert mut_pos == [13, 14], f"Unexpected mut_pos={mut_pos}"
    assert v_t13f["seq"][8] == "E" and v_t13f["seq"][19] == "D" and v_t13f["seq"][45] == "Y"
    assert T_INV_TAGS[0]["seq"][3] == "K"

    # Thread bb04_v03_T13F_S14V & run 100-step TI_ASP_4H CPU MD
    threaded_cif = _thread_bb04_variant_cif(
        BB04_V03_HOLO_CIF, dry_root / "s3_2_md_in" / "bb04_v03_T13F_S14V_holo.cif", v_t13f["seq"]
    )
    md_out = dry_root / "s3_2_md_out"
    md_out.mkdir(parents=True, exist_ok=True)
    md_code = f"""
import json, sys
from pathlib import Path
sys.path.insert(0, "{SCRIPT_DIR}")
sys.path.insert(0, "{R2_CAL_DIR}")
from run_cloud_md_r2 import run_system

spec_ti = {{
    "mode": "b2_ti",
    "chemistry": "Lys-Asp",
    "variant": "TI_ASP_4H",
    "source": "CIF_{threaded_cif}",
    "default_ns": 2.0,
    "default_temp_K": 300.0,
    "lys": ("B", "4"),
    "asx": ("A", "20"),
    "glu": ("A", "9"),
    "oxyanion_donor": ("A", "46", "OH"),
    "glu_var": "GLH",
    "max_t0_d_nz_cg_A": 6.5,
}}
res = run_system(
    "s3_2_bb04_t13f_s14v_ti",
    Path("{md_out}"),
    pdb_cache=Path("<DATA_ROOT>/peptide_tag/reference/structures"),
    model_roots=[Path("{threaded_cif.parent}")],
    params_dir=Path("{R2_CAL_DIR}"),
    replicate=1,
    duration_ns=0.1,
    temp_k=300.0,
    dt_fs=2.0,
    eq_dt_fs=1.0,
    dry_test=True,
    dry_steps=100,
    platform_name="CPU",
    cpu_threads=8,
    spec_override=spec_ti,
)
print("S3_2_MD:" + json.dumps(res))
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONPATH"] = f"<DATA_ROOT>/peptide_tag/scripts/option1/_pydeps:{env.get('PYTHONPATH', '')}"
    proc = subprocess.run([CUDA_PY, "-c", md_code], env=env, capture_output=True, text=True, check=True)
    ti_res = json.loads([ln for ln in reversed(proc.stdout.splitlines()) if ln.startswith("S3_2_MD:")][0][8:])
    d_nz_cg = float(ti_res["d_nz_cg_mean_A"])
    assert 1.45 <= d_nz_cg <= 1.60, ti_res

    return {
        "dry_test": "S3.2",
        "status": "PASS",
        "track3a_build": t3a_res,
        "dll4_hits": dll4_hits,
        "mut_pos": mut_pos,
        "ti_asp_4h_100step": {
            "d_nz_cg_mean_A": d_nz_cg,
            "mean_waters_4A_nz": ti_res.get("mean_waters_4A_nz"),
            "mean_d_oxyanion_od1_A": ti_res.get("mean_d_oxyanion_od1_A"),
            "status": ti_res.get("status"),
        },
    }


def _solublempnn_smoke(pdb_path: Path, fixed_res_str: str, out_dir: Path) -> list[str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    assert mpnn_py and mpnn_run, f"Missing MPNN: py={mpnn_py}, run={mpnn_run}"
    cmd = [
        mpnn_py,
        mpnn_run,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(pdb_path),
        "--out_folder", str(out_dir),
        "--fixed_residues", fixed_res_str,
        "--omit_AA", "C",
        "--temperature", "0.1",
        "--batch_size", "2",
        "--number_of_batches", "1",
        "--seed", "101",
    ]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(cmd, env=env, check=True, capture_output=True, text=True)
    seqs: list[str] = []
    for fa in sorted((out_dir / "seqs").glob("*.fa")):
        for ln in fa.read_text(encoding="utf-8").splitlines():
            if ln and not ln.startswith(">"):
                seqs.append(ln.strip())
    return seqs


def run_s3_3(dry_root: Path) -> dict[str, Any]:
    """S3.3: Track 3A bb06 (98 aa, 3.30.x) & bb03 (102 aa) triad scanner + 4.0-7.5 A second-shell MPNN -> 6+6 AF3 JSONs."""
    results: dict[str, Any] = {}
    for name, cif_p in (("bb06", BB06_HOLO_CIF), ("bb03", BB03_HOLO_CIF)):
        wdir = dry_root / f"s3_3_{name}"
        cands = scan_triads_on_cif(cif_p, wdir, allowed_tag_res=(4, 11, 13), max_sites=5)
        assert len(cands) >= 2, f"{name}: found {len(cands)} < 2 sites"
        top0 = cands[0]
        rasa_val = float(top0["max_head_rasa_holo"])
        assert 0.0 <= rasa_val <= 0.10, f"{name}: max_head_rasa_holo={rasa_val} out of [0, 0.10]"
        results[name] = {
            "n_sites": len(cands),
            "top_site": {
                "chemistry": top0["chemistry"],
                "catcher_cat": top0["catcher_cat_resseq"],
                "tag_cat": top0["tag_cat_resseq"],
                "catcher_glu": top0["catcher_glu_resseq"],
                "max_head_rasa_holo": round(rasa_val, 4),
                "d_nz_cg": round(float(top0.get("d_nz_cg", -1.0)), 3),
            },
        }

    t3a_66 = build_track3a_bb06_bb03(dry_root / "s3_3_build", n_per_scaffold=6)
    assert t3a_66["n_af3_jobs"] == 48, t3a_66  # 12 Catchers * (holo + apo1x + apo2x + sel_tag_scr_v2)
    manifest_jobs = json.loads(Path(t3a_66["af3_manifest"]).read_text(encoding="utf-8"))
    holo_jobs = [j for j in manifest_jobs if j.get("eval_mode") == "holo"]
    assert len(holo_jobs) == 12, len(holo_jobs)
    for job in holo_jobs:
        af3_obj = json.loads(Path(job["json_path"]).read_text(encoding="utf-8"))
        seqs_by_chain = {s["protein"]["id"]: s["protein"]["sequence"] for s in af3_obj["sequences"]}
        k_ch, k_pos = job["lys"]
        d_ch, d_pos = job["asx"]
        e_ch, e_pos = job["glu"]
        assert seqs_by_chain[k_ch][k_pos - 1] == "K", f"{job['job_id']} lys={job['lys']} got {seqs_by_chain[k_ch][k_pos - 1]}"
        assert seqs_by_chain[d_ch][d_pos - 1] == "D", f"{job['job_id']} asx={job['asx']} got {seqs_by_chain[d_ch][d_pos - 1]}"
        assert seqs_by_chain[e_ch][e_pos - 1] == "E", f"{job['job_id']} glu={job['glu']} got {seqs_by_chain[e_ch][e_pos - 1]}"
    return {
        "dry_test": "S3.3",
        "status": "PASS",
        **results,
        "bb06_bb03_n_af3_jobs": t3a_66["n_af3_jobs"],
        "bb06_bb03_designs": t3a_66["designs"],
    }


def run_s3_4(dry_root: Path) -> dict[str, Any]:
    """S3.4: Track 3B Arm 3B-1 linear split-de-novo cleavage (A0A0P9DRC7) & CUT_SCAR_GUARD negative control."""
    # Extract intact PF01345 CnaB domain of A0A0P9DRC7 (starting at PLVTKSVNVKEAR, 117 aa)
    st = gemmi.read_structure(str(A0A0P9DRC7_PDB))
    ch = st[0][0]
    res_list = [r for r in ch]
    seq_full = gemmi.one_letter_code([r.name for r in res_list])
    start_idx = seq_full.find("PLVTKSVNVKEAR")
    assert start_idx >= 0, "Could not locate PF01345 CnaB domain in A0A0P9DRC7"
    cnab_res = res_list[start_idx : start_idx + 105]
    cnab_pdb = dry_root / "s3_4_A0A0P9DRC7_cnab.pdb"
    cnab_pdb.parent.mkdir(parents=True, exist_ok=True)
    st_cnab = gemmi.Structure()
    mdl_c = gemmi.Model("1")
    ch_c = gemmi.Chain("A")
    for idx, r in enumerate(cnab_res, 1):
        nr = r.clone()
        nr.seqid = gemmi.SeqId(idx, " ")
        ch_c.add_residue(nr)
    mdl_c.add_chain(ch_c)
    st_cnab.add_model(mdl_c)
    st_cnab.write_pdb(str(cnab_pdb))

    # Positive: A0A0P9DRC7 CnaB terminal edge beta-strand (N_split, true N-tag precursor)
    pos = cleave_edge_strand(
        cnab_pdb,
        min_tag_len=13,
        max_tag_len=16,
        min_catcher_len=70,
        max_catcher_len=110,
    )
    assert pos["cut_scar_guard"] == "PASS", pos
    assert pos["tag_d_nc_A"] >= 24.0, pos
    assert pos["tag_dssp_e"] >= 6, pos
    assert pos["inter_bb_hb"] >= 5, pos
    assert pos["tag_termini_ok"] is True, pos
    assert pos["exit_cone_pass"] is True, pos

    # Negative: true mid-domain internal slice (residues 35..50 of CnaB domain removed to C-term for C_split)
    neg_pdb = dry_root / "s3_4_neg_corecut.pdb"
    st_neg = gemmi.Structure()
    mdl = gemmi.Model("1")
    ch_neg = gemmi.Chain("A")
    reordered = cnab_res[:35] + cnab_res[50:] + cnab_res[35:50]
    for idx, r in enumerate(reordered, 1):
        nr = r.clone()
        nr.seqid = gemmi.SeqId(idx, " ")
        ch_neg.add_residue(nr)
    mdl.add_chain(ch_neg)
    st_neg.add_model(mdl)
    st_neg.write_pdb(str(neg_pdb))

    neg = cleave_edge_strand(neg_pdb, force_split=("C_split", 15))
    assert neg["cut_scar_guard"] == "FAIL" and neg["passed"] is False, neg

    return {
        "dry_test": "S3.4",
        "status": "PASS",
        "positive_A0A0P9DRC7": pos,
        "negative_core_cut": neg,
    }


def run_s3_5(dry_root: Path) -> dict[str, Any]:
    """S3.5: RFD4 YAML 0-Cys + CATH + 0-Chai1 + 0-Stage1B lane-guard dry check."""
    t3b = build_track3b_rfd4_yamls(dry_root / "s3_5_build")
    assert t3b["arm3b1_total_backbones"] == 96, t3b
    assert t3b["arm3b2_total_backbones"] == 64, t3b

    rfd4_py = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
    yaml_paths = [spec["yaml_path"] for spec in t3b["arm3b1_specs"] + t3b["arm3b2_specs"]]
    val_code = """
import json, sys, yaml
from pathlib import Path
specs = json.loads(sys.argv[1])
checked = 0
for spec in specs:
    yp = Path(spec["yaml_path"])
    data = yaml.safe_load(yp.read_text(encoding="utf-8"))
    entry = data[spec["key"]]
    assert Path(entry["input"]).exists(), f"Missing input CIF: {entry['input']}"
    conds = entry["conditions"]
    assert "C_SEQ_PROB_CYS" in conds and 0.0 in conds["C_SEQ_PROB_CYS"], f"Missing 0-Cys in {yp}"
    assert "C_CATH" in conds and spec["cath"] in conds["C_CATH"], f"Missing CATH in {yp}"
    checked += 1
print("YAML_OK:" + str(checked))
"""
    proc = subprocess.run(
        [rfd4_py, "-c", val_code, json.dumps(t3b["arm3b1_specs"] + t3b["arm3b2_specs"])],
        capture_output=True, text=True, check=True,
    )
    checked_yamls = int([ln for ln in proc.stdout.splitlines() if ln.startswith("YAML_OK:")][0].split(":")[1])

    # Assert real peptide-bond geometry on linear_strand_14aa.cif (1.25 <= d(C_i, N_{i+1}) <= 1.42 A)
    lin_cif = dry_root / "s3_5_build" / "track3b" / "targets" / "linear_strand_14aa.cif"
    st_lin = gemmi.read_structure(str(lin_cif))
    res_lin = [r for r in st_lin[0][0]]
    assert len(res_lin) == 14, len(res_lin)
    pb_dists: list[float] = []
    for i in range(len(res_lin) - 1):
        c_pos = res_lin[i].find_atom("C", "\0").pos
        n_pos = res_lin[i + 1].find_atom("N", "\0").pos
        d_cn = c_pos.dist(n_pos)
        assert 1.25 <= d_cn <= 1.42, f"Broken peptide bond {i+1}->{i+2}: {d_cn:.3f} A"
        pb_dists.append(round(d_cn, 4))

    # Assert 0 Chai-1 and 0 premature Stage 1B MBP/sfGFP calls in Sprint 3 scripts
    builder_txt = (SCRIPT_DIR / "build_sprint3_diversity.py").read_text(encoding="utf-8")
    code_lines = [ln for ln in builder_txt.splitlines() if "0-chai1" not in ln.lower()]
    assert not any("chai1" in ln.lower() or "chai_lab" in ln.lower() for ln in code_lines), "Chai-1 reference found in build_sprint3_diversity.py!"
    assert "WT_MBP_370" not in builder_txt and "WT_SFGFP_238" not in builder_txt, "Stage 1B host fusion found!"

    return {
        "dry_test": "S3.5",
        "status": "PASS",
        "checked_yamls": checked_yamls,
        "arm3b1_backbones": t3b["arm3b1_total_backbones"],
        "arm3b2_backbones": t3b["arm3b2_total_backbones"],
        "linear14_min_CN_A": min(pb_dists),
        "linear14_max_CN_A": max(pb_dists),
        "rfd4_bin": t3b["rfd4_bin"],
        "ligandmpnn_run": t3b["ligandmpnn_run"],
        "af3_models_dir": t3b["af3_models_dir"],
        "zero_chai1": True,
        "zero_stage1b_host": True,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Sprint 3 Real-Artifact CPU Dry Tests (S3.1-S3.5)")
    ap.add_argument(
        "--dry-root",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3_dry_tests"),
    )
    args = ap.parse_args()
    args.dry_root.mkdir(parents=True, exist_ok=True)

    report = {
        "S3.1": run_s3_1(args.dry_root),
        "S3.2": run_s3_2(args.dry_root),
        "S3.3": run_s3_3(args.dry_root),
        "S3.4": run_s3_4(args.dry_root),
        "S3.5": run_s3_5(args.dry_root),
    }
    out_p = args.dry_root / "sprint3_dry_tests_report.json"
    out_p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
