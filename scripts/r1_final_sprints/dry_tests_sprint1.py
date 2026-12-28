#!/usr/bin/env python3
"""
Neon-Specified Real-Artifact Dry Tests S1.1v2 - S1.4v2 for Sprint 1 (work CPU ONLY, CUDA_VISIBLE_DEVICES="").

Runs inside isolated r1_sprint1_dry_tmp/ and prints every raw measured output:
  - S1.1v2: Hygiene, 0-Cys, DLL4 Purge, Furin/His6-Spacer/N-Glyc Guards & Chimeric MSA Integrity
  - S1.2v2: Real-Artifact Stage 0 Paired Rescue (D41S,K43E), E86-Retained Patch Trim (az21_dc3_E78Q) & Backside Spatial Partitioning
  - S1.3v2: Topology-Invariant Hairpin Packing (FastRelax + InterfaceAnalyzer + DH150mM) Real Control Separation
  - S1.4v2: OpenMM 100-step TI_ASP_4H + apo CPU Dry Test with Y66 Oxyanion-Hole Tracking, Non-Binary p_shuttle & S1-BUG1 Check
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import Bio.PDB
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
XVAL_SOTA_DIR = REPO_ROOT / "scripts" / "xval_sota"
XVAL_OPTA_DIR = REPO_ROOT / "scripts" / "xval_optionA"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
OPTION1_DIR = REPO_ROOT / "scripts" / "option1"
for _p in (str(SCRIPT_DIR), str(XVAL_SOTA_DIR), str(XVAL_OPTA_DIR), str(R2_CAL_DIR), str(OPTION1_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import build_sprint1_denovo as b1  # noqa: E402
from build_sprint1_denovo import (  # noqa: E402
    SEQ_MPNN3_WT,
    SPRINT1_CATCHERS,
    SPRINT1_TAGS,
    TEMPLATE_BACKBONES,
    WT_SFGFP_238,
    ZONE_C_MASK_1BASED,
    assemble_stage1b_af3_jsons,
    build_stage1b_host_jobs,
    thread_pdb_from_cif,
    validate_chimeric_host_json,
    validate_host_junction_sequence,
    verify_sprint1_invariants,
)
from run_sprint1_stage0_cpu import _pdb_to_cif, evaluate_stage0_catchers  # noqa: E402
from score_sprint1_stage1 import (  # noqa: E402
    compute_ph55_protonation_map,
    evaluate_stage2_ti_triage,
    score_single_holo_cif,
)

DEFAULT_DRY_ROOT = Path("<DATA_ROOT>/peptide_tag/r1_sprint1_dry_tmp")
CUDA_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python"


def _find_best_xval_cif(control_id: str) -> Path:
    for root in (
        Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds"),
        Path("<DATA_ROOT>/peptide_tag/r2_af3/preds"),
    ):
        if not root.exists():
            continue
        for pat in (
            f"**/*holo*{control_id}*/seed-101_sample-0/*_model.cif",
            f"**/*{control_id}*holo*/seed-101_sample-0/*_model.cif",
            f"**/*{control_id}*/seed-101_sample-0/*_model.cif",
        ):
            cands = sorted(root.glob(pat))
            if cands:
                return cands[0]
    raise FileNotFoundError(f"Could not find AF3 holo CIF for {control_id}")


def run_s1_1v2(dry_root: Path) -> dict[str, Any]:
    """S1.1v2: Hygiene, 0-Cys, DLL4 Purge, Furin/Spacer/N-Glyc Guards & Chimeric MSA Integrity."""
    inv = verify_sprint1_invariants()
    assert len(SPRINT1_CATCHERS) == 11
    assert not hasattr(b1, "SPRINT1_E61C_MIRRORS"), "SPRINT1_E61C_MIRRORS must be purged"
    assert not hasattr(b1, "WT_DLL4_EGF5_44"), "WT_DLL4_EGF5_44 must be purged"

    dll4_hits: list[str] = []
    for p in list(SCRIPT_DIR.glob("*.py")) + list(SCRIPT_DIR.glob("*.sh")):
        if p.name in (Path(__file__).name, "run_sprint2_dry_tests.py"):
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        if "dll4" in txt.lower():
            dll4_hits.append(p.name)
    assert not dll4_hits, f"Found DLL4 references in {dll4_hits}"

    # Negative controls
    neg_guards: dict[str, str] = {}
    for label, fn in (
        ("furin", lambda: validate_host_junction_sequence("neg_furin", WT_SFGFP_238[:-5] + "KKVDRGS" + "RVSYRVSQGTYSDKVK", len(WT_SFGFP_238) + 2, len(WT_SFGFP_238) + 18)),
        ("his6_spacer", lambda: validate_host_junction_sequence("neg_his6", WT_SFGFP_238 + "GSG" + "RVSYRVSQGTYSDKVK" + "HHHHHH", 241, 257)),
        ("nglyc", lambda: validate_host_junction_sequence("neg_nglyc", WT_SFGFP_238 + "GSG" + "RVSYRVSNGTYSDKVK", 241, 257)),
    ):
        caught = False
        try:
            fn()
        except ValueError as exc:
            caught = True
            neg_guards[label] = str(exc)
        assert caught, f"Negative control {label} failed to raise ValueError"

    # Build 5 Stage 1B chimeric-MSA JSONs
    jobs = build_stage1b_host_jobs(pairs=[("az21_dc3_E78Q_0cys", "T2_E8Q_Q14S_Q16K")], seeds=(101, 202, 303))
    jsons = assemble_stage1b_af3_jsons(jobs, dry_root / "s1_1_host_jsons", seeds=(101, 202, 303))
    expected_lens = {"sfGFP_N": 257, "sfGFP_C": 257, "sfGFP_C_his6": 266, "MBP_N": 389, "MBP_C": 389}
    host_checks = []
    for jp, j in zip(jsons, jobs):
        vc = validate_chimeric_host_json(jp, j, check_rows=20)
        payload = json.loads(jp.read_text())
        b_seq = payload["sequences"][1]["protein"]["sequence"]
        assert len(b_seq) == expected_lens[j["eval_mode"]], f"{j['eval_mode']}: len={len(b_seq)}"
        host_checks.append({
            "eval_mode": j["eval_mode"],
            "len_B": len(b_seq),
            "n_msa_B": vc["n_msa_B"],
            "tag_range_b": j["tag_range_b"],
            "linker_pad": j["linker_pad"],
        })

    return {
        "dry_test": "S1.1v2",
        "status": "PASS",
        "n_catchers_verified": len(inv["catchers"]),
        "n_tags_verified": len(inv["tags"]),
        "dll4_hits": dll4_hits,
        "negative_guards": neg_guards,
        "host_chimeric_checks": host_checks,
    }


def run_s1_2v2(dry_root: Path) -> dict[str, Any]:
    """S1.2v2: Real-Artifact Stage 0 Paired Rescue, E86-Retained Patch Trim & Backside Spatial Partitioning."""
    s0_out = dry_root / "s1_2_stage0"
    s0_out.mkdir(parents=True, exist_ok=True)
    c_rows, _ = evaluate_stage0_catchers(s0_out, s0_out, n_af3_seeds_thermompnn=5, include_ctrls=True)
    by_id = {r["catcher_id"]: r for r in c_rows}

    # 1. Paired rescue D41S, K43E (az21_dc3_D41S_K43E <= 0.50; res3/az32_D41S_K43E <= 0.85 in apo since Tag R1 is absent)
    for cid in ("res3_D41S_K43E_0cys", "az32_D41S_K43E_0cys"):
        assert float(by_id[cid]["thermompnn_d_epi_tmpl"]) <= 0.85, by_id[cid]
    assert float(by_id["az21_dc3_D41S_K43E_0cys"]["thermompnn_d_epi_tmpl"]) <= 0.50, by_id["az21_dc3_D41S_K43E_0cys"]

    # 2. az21_dc3_E78Q_0cys retains E86/E87 & dh_max <= 500.0 A^2
    az_e78q = by_id["az21_dc3_E78Q_0cys"]
    az_e78q_seq = next(c["seq"] for c in SPRINT1_CATCHERS if c["catcher_id"] == "az21_dc3_E78Q_0cys")
    assert az_e78q_seq[85] == "E" and az_e78q_seq[86] == "E"
    assert float(az_e78q["dh_max_neg_patch_A2"]) <= 500.0, az_e78q
    assert -18.5 <= float(az_e78q["q7_4"]) <= -2.5 and float(az_e78q["pI"]) <= 5.68, az_e78q

    # 3. mpnn3_backside_cb_0cys programmatic 3D check against real mpnn3_holo CIF
    m3_cif = TEMPLATE_BACKBONES["mpnn3"]["holo"]
    model = Bio.PDB.MMCIFParser(QUIET=True).get_structure("m3h", str(m3_cif))[0]
    tag_pts = np.asarray([a.get_coord() for r in model["B"] for a in r if (a.element or a.get_name()[0]).upper() != "H"], dtype=float)
    triad_pts = np.vstack([
        np.asarray([a.get_coord() for a in model["A"][95] if (a.element or a.get_name()[0]).upper() != "H"], dtype=float),
        np.asarray([a.get_coord() for a in model["A"][87] if (a.element or a.get_name()[0]).upper() != "H"], dtype=float),
        np.asarray([a.get_coord() for a in model["B"][13] if (a.element or a.get_name()[0]).upper() != "H"], dtype=float),
    ])
    bs_seq = next(c["seq"] for c in SPRINT1_CATCHERS if c["catcher_id"] == "mpnn3_backside_cb_0cys")
    bs_mut_dists = []
    for pos1, (w, m) in enumerate(zip(SEQ_MPNN3_WT, bs_seq), 1):
        if w == m:
            continue
        assert pos1 not in ZONE_C_MASK_1BASED, f"mpnn3_backside_cb_0cys mutates Zone C pos {pos1}"
        rpts = np.asarray([a.get_coord() for a in model["A"][pos1] if (a.element or a.get_name()[0]).upper() != "H"], dtype=float)
        d_tag = float(np.min(np.linalg.norm(rpts[:, None, :] - tag_pts[None, :, :], axis=2)))
        d_tri = float(np.min(np.linalg.norm(rpts[:, None, :] - triad_pts[None, :, :], axis=2)))
        assert d_tag > 8.0 and d_tri > 10.0, f"pos {pos1} too close: d_tag={d_tag:.2f}, d_triad={d_tri:.2f}"
        bs_mut_dists.append({"mut": f"{w}{pos1}{m}", "d_tag_A": round(d_tag, 2), "d_triad_A": round(d_tri, 2)})

    # 4. mpnn3_cb_cleftsafe_0cys check
    cs_seq = next(c["seq"] for c in SPRINT1_CATCHERS if c["catcher_id"] == "mpnn3_cb_cleftsafe_0cys")
    for p1 in (49, 68, 90):
        assert cs_seq[p1 - 1] not in ("K", "R"), f"Basic residue at {p1}: {cs_seq[p1-1]}"
    cs_row = by_id["mpnn3_cb_cleftsafe_0cys"]
    assert -11.0 <= float(cs_row["q7_4"]) <= -7.0 and float(cs_row["dh_max_neg_patch_A2"]) <= 580.0, cs_row

    return {
        "dry_test": "S1.2v2",
        "status": "PASS",
        "stage0_key_rows": {
            cid: {
                "thermompnn_d_epi_tmpl": by_id[cid]["thermompnn_d_epi_tmpl"],
                "dh_max_neg_patch_A2": by_id[cid]["dh_max_neg_patch_A2"],
                "q7_4": by_id[cid]["q7_4"],
                "pI": by_id[cid]["pI"],
                "gnm_cleft_core_ratio": by_id[cid]["gnm_cleft_core_ratio"],
            }
            for cid in (
                "res3_D41S_K43E_0cys",
                "res3_D41S_K43E_T76V_0cys",
                "az32_D41S_K43E_0cys",
                "az21_dc3_0cys",
                "az21_dc3_E78Q_0cys",
                "mpnn3_cb_cleftsafe_0cys",
                "mpnn3_backside_cb_0cys",
            )
        },
        "mpnn3_backside_min_d_tag_A": min(x["d_tag_A"] for x in bs_mut_dists),
        "mpnn3_backside_min_d_triad_A": min(x["d_triad_A"] for x in bs_mut_dists),
        "mpnn3_backside_muts": bs_mut_dists,
    }


def run_s1_3v2(dry_root: Path) -> dict[str, Any]:
    """S1.3v2: Topology-Invariant Hairpin Packing (FastRelax + InterfaceAnalyzer + DH150mM) Real Control Separation."""
    az21_sc = score_single_holo_cif(
        TEMPLATE_BACKBONES["az21"]["holo"], "s13_az21_holo",
        lys_pos=("A", 95), asx_pos=("B", 13), glu_pos=("A", 87),
        run_rism=True, run_packstat=True, is_hairpin=True,
    )
    print("[S1.3v2 RAW] az21_holo:", json.dumps(az21_sc), flush=True)
    mpnn3_sc = score_single_holo_cif(
        TEMPLATE_BACKBONES["mpnn3"]["holo"], "s13_mpnn3_holo",
        lys_pos=("A", 95), asx_pos=("B", 13), glu_pos=("A", 87),
        run_rism=True, run_packstat=True, is_hairpin=True,
    )
    print("[S1.3v2 RAW] mpnn3_holo:", json.dumps(mpnn3_sc), flush=True)
    dnc_cif = _find_best_xval_cif("spy001_dN1dC2")
    dnc_sc = score_single_holo_cif(
        dnc_cif, "s13_spy001_dN1dC2",
        lys_pos=("A", 11), asx_pos=("B", 7), glu_pos=("A", 57),
        run_rism=True, run_packstat=True, is_hairpin=False,
    )
    print("[S1.3v2 RAW] ctl_spy001_dN1dC2:", json.dumps(dnc_sc), flush=True)
    lemon_dead_cif = _find_best_xval_cif("lemon_dead")
    lemon_dead_sc = score_single_holo_cif(
        lemon_dead_cif, "s13_lemon_dead",
        lys_pos=("A", 34), asx_pos=("B", 8), glu_pos=("A", 80),
        run_rism=True, run_packstat=True, is_hairpin=False,
    )
    print("[S1.3v2 RAW] ctl_lemon_dead:", json.dumps(lemon_dead_sc), flush=True)

    for nm, sc in (("az21_holo", az21_sc), ("mpnn3_holo", mpnn3_sc)):
        assert sc["cat_pass"] == 1, (nm, sc)
        assert sc["ros_packstat"] >= 0.62, (nm, sc)
        assert sc["ros_sc_value"] >= 0.74, (nm, sc)
        assert sc["ros_dG_sep_dSASAx100"] <= -3.10, (nm, sc)
        assert sc["static_d_y66_d13_minO_A"] <= 3.2, (nm, sc)
        assert sc["rism_Nwat_4A_nz"] <= 0.58, (nm, sc)
        assert sc["dh150_interface_elec_kcal"] < 0.0, (nm, sc)
        assert not any("buns" in k.lower() or "unsat" in k.lower() for k in sc)

    assert dnc_sc["cat_pass"] == 1, dnc_sc
    assert abs(dnc_sc["ros_packstat"] - 0.727) <= 0.05, dnc_sc
    assert abs(dnc_sc["ros_sc_value"] - 0.795) <= 0.05, dnc_sc

    # Negative controls: stem20 + ctl_lemon_dead
    stem20_cif = Path("<DATA_ROOT>/peptide_tag/option1/specD_partD1/tag_stem_af3/preds/az21_az18_qbal14__sfGFP_Nterm_stem20/seed-101_sample-0/az21_az18_qbal14__sfGFP_Nterm_stem20_seed-101_sample-0_model.cif")
    stem20_sc = score_single_holo_cif(
        stem20_cif, "s13_stem20",
        lys_pos=("B", 95), asx_pos=("A", 15), glu_pos=("B", 87),
        run_rism=False, run_packstat=False, is_hairpin=True,
    )
    assert stem20_sc["cat_pass"] == 0, stem20_sc
    assert lemon_dead_sc["cat_pass"] == 0, lemon_dead_sc
    assert lemon_dead_sc["ros_sc_value"] < dnc_sc["ros_sc_value"], (lemon_dead_sc, dnc_sc)
    assert lemon_dead_sc["ros_dG_sep_dSASAx100"] > dnc_sc["ros_dG_sep_dSASAx100"], (lemon_dead_sc, dnc_sc)

    return {
        "dry_test": "S1.3v2",
        "status": "PASS",
        "az21_holo": az21_sc,
        "mpnn3_holo": mpnn3_sc,
        "ctl_spy001_dN1dC2": dnc_sc,
        "ctl_lemon_dead": lemon_dead_sc,
        "stem20_cat_pass": stem20_sc["cat_pass"],
    }


def run_s1_4v2(dry_root: Path) -> dict[str, Any]:
    """S1.4v2: OpenMM 100-step TI_ASP_4H + apo CPU Dry Test with Y66 Oxyanion-Hole, Non-Binary p_shuttle & S1-BUG1."""
    c_cs = next(c["seq"] for c in SPRINT1_CATCHERS if c["catcher_id"] == "mpnn3_cb_cleftsafe_0cys")
    t_p3 = next(t["seq"] for t in SPRINT1_TAGS if t["tag_id"] == "T2_E8Q_Q14K_Q16K")
    md_in = dry_root / "s1_4_md_inputs"
    md_in.mkdir(parents=True, exist_ok=True)
    holo_pdb = md_in / "mpnn3_cb_cleftsafe_0cys__T2_E8Q_Q14K_Q16K__holo.pdb"
    apo_pdb = md_in / "mpnn3_cb_cleftsafe_0cys__apo.pdb"
    holo_cif = md_in / "mpnn3_cb_cleftsafe_0cys__T2_E8Q_Q14K_Q16K__holo.cif"
    apo_cif = md_in / "mpnn3_cb_cleftsafe_0cys__apo.cif"
    thread_pdb_from_cif(TEMPLATE_BACKBONES["mpnn3"]["holo"], holo_pdb, {"A": c_cs, "B": t_p3})
    thread_pdb_from_cif(TEMPLATE_BACKBONES["mpnn3"]["apo"], apo_pdb, {"A": c_cs})
    _pdb_to_cif(holo_pdb, holo_cif)
    _pdb_to_cif(apo_pdb, apo_cif)

    # [S1-BUG1] Check compute_ph55_protonation_map applies 0 GLH/ASH to non-E/D AND positive control on az21_apo
    prot_map = compute_ph55_protonation_map(apo_cif)
    for k_pos, state in prot_map.items():
        aa = c_cs[int(k_pos) - 1]
        assert (aa == "E" and state == "GLH") or (aa == "D" and state == "ASH"), (k_pos, aa, state)
    prot_az21 = compute_ph55_protonation_map(TEMPLATE_BACKBONES["az21"]["apo"])
    assert prot_az21 == {"47": "ASH", "53": "GLH"}, f"Expected az21 apo pH5.5 map {{'47':'ASH','53':'GLH'}}, got {prot_az21}"

    md_out = dry_root / "s1_4_md_runs"
    md_code = f"""
import json, sys
from pathlib import Path
sys.path.insert(0, "{SCRIPT_DIR}")
sys.path.insert(0, "{R2_CAL_DIR}")
sys.path.insert(0, "{OPTION1_DIR}")
from run_cloud_md_r2 import run_system
from run_apo_bidir_md import run_apo_md

md_out = Path("{md_out}")
spec_ti = {{
    "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
    "source": "CIF_{holo_cif}", "default_ns": 2.0, "default_temp_K": 300.0,
    "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"),
    "oxyanion_donor": ("A", "66", "OH"), "glu_var": "GLH",
    "max_t0_d_nz_cg_A": 5.0,
}}
ti_res = run_system(
    "s1_4_cleftsafe_ti_4h", md_out,
    pdb_cache=Path("<DATA_ROOT>/peptide_tag/reference/structures"),
    model_roots=[Path("{md_in}")],
    params_dir=Path("{R2_CAL_DIR}"),
    replicate=1, duration_ns=0.1, temp_k=300.0, dt_fs=2.0, eq_dt_fs=1.0,
    dry_test=True, dry_steps=100, platform_name="CPU", cpu_threads=8,
    spec_override=spec_ti,
)
apo_res = run_apo_md(
    run_tag="s1_4_cleftsafe_apo", sys_key="bb08_s1_mpnn3",
    input_struct=Path("{apo_cif}"), holo_ref_cif=Path("{holo_cif}"),
    outdir=md_out, temp_k=310.0, duration_ns=0.1, dt_fs=2.0,
    platform_name="CPU", cpu_threads=8, dry_test=True, dry_steps=100, ph=7.4,
)
print("MD_JSON:" + json.dumps({{"ti": ti_res, "apo": apo_res}}))
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONPATH"] = f"<DATA_ROOT>/peptide_tag/scripts/option1/_pydeps:{env.get('PYTHONPATH','')}"
    proc = subprocess.run([CUDA_PY, "-c", md_code], env=env, capture_output=True, text=True, check=True)
    md_payload = json.loads([ln for ln in reversed(proc.stdout.splitlines()) if ln.startswith("MD_JSON:")][0][8:])
    ti_res = md_payload["ti"]
    apo_res = md_payload["apo"]

    assert 1.45 <= float(ti_res["d_nz_cg_mean_A"]) <= 1.60, ti_res
    assert math.isfinite(float(ti_res["mean_d_oxyanion_od1_A"])) and float(ti_res["mean_d_oxyanion_od1_A"]) <= 3.5, ti_res
    assert math.isfinite(float(ti_res["mean_p_oxyanion_hb_3p2"]))
    assert math.isfinite(float(ti_res["mean_p_glu_near_leave_3p5"]))
    assert len(list(md_out.rglob("*_mc_*"))) == 0

    # Non-binary p_shuttle triage test
    syn_ok, syn_fails = evaluate_stage2_ti_triage({
        "mean_p_shuttle": 0.0,
        "mean_waters_4A_nz": 0.0,
        "chiral_sign_match_frac": 1.0,
        "mean_d_glu_leave_A": 3.1,
        "mean_p_glu_near_leave_3p5": 0.90,
        "mean_d_glu_lys_A": 3.9,
        "mean_p_oxyanion_hb_3p2": 0.90,
    }, is_family_a=True)
    assert syn_ok and not syn_fails, (syn_ok, syn_fails)

    return {
        "dry_test": "S1.4v2",
        "status": "PASS",
        "ph55_protonation_map": prot_map,
        "ph55_az21_apo_pos_ctrl": prot_az21,
        "ti_summary": {
            "d_nz_cg_mean_A": ti_res["d_nz_cg_mean_A"],
            "mean_d_oxyanion_od1_A": ti_res["mean_d_oxyanion_od1_A"],
            "mean_d_oxyanion_od2_A": ti_res["mean_d_oxyanion_od2_A"],
            "mean_p_oxyanion_hb_3p2": ti_res["mean_p_oxyanion_hb_3p2"],
            "mean_p_glu_near_leave_3p5": ti_res["mean_p_glu_near_leave_3p5"],
            "mean_p_shuttle": ti_res["mean_p_shuttle"],
        },
        "apo_summary": {
            "mean_temp_K": apo_res["mean_temp_K"],
            "mean_core_rmsd_A": apo_res["mean_core_rmsd_A"],
        },
        "synthetic_p_shuttle_0_triage_pass": syn_ok,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-root", type=Path, default=DEFAULT_DRY_ROOT)
    ap.add_argument("--tests", nargs="+", choices=["S1.1v2", "S1.2v2", "S1.3v2", "S1.4v2"], default=["S1.1v2", "S1.2v2", "S1.3v2", "S1.4v2"])
    args = ap.parse_args()

    args.dry_root.mkdir(parents=True, exist_ok=True)
    out: dict[str, Any] = {}
    if "S1.1v2" in args.tests:
        out["S1.1v2"] = run_s1_1v2(args.dry_root)
    if "S1.2v2" in args.tests:
        out["S1.2v2"] = run_s1_2v2(args.dry_root)
    if "S1.3v2" in args.tests:
        out["S1.3v2"] = run_s1_3v2(args.dry_root)
    if "S1.4v2" in args.tests:
        out["S1.4v2"] = run_s1_4v2(args.dry_root)

    report_p = args.dry_root / "sprint1_dry_tests_v2_report.json"
    merged: dict[str, Any] = {}
    if report_p.exists():
        try:
            merged = json.loads(report_p.read_text(encoding="utf-8"))
        except Exception:
            merged = {}
    merged.update(out)
    report_p.write_text(json.dumps(merged, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
