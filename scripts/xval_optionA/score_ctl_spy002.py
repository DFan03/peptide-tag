#!/usr/bin/env python3
"""
Complete Tier 1 + Kd Proxy + SOTA CPU Scoring for ctl_spy002 on `work` CPU.

Reuses existing cross-validation scorers (`score_xval_tier1`, `run_xval_tier1_chai1`,
`run_kd_proxy_xval`, `run_p1_water_xval`, `run_p3_solpatch_xval`, `run_p4_pka_mlip_xval`,
`run_p5_conformational_xval`) and prints the exact Spy001 -> Spy002 -> Spy003 3-step ladder
across k_on, Kd, and k_chem.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
XVAL_SOTA_DIR = REPO_ROOT / "scripts" / "xval_sota"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for _p in (str(SCRIPT_DIR), str(XVAL_SOTA_DIR), str(R2_CAL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from run_kd_proxy_xval import _run_gbn2_worker, _run_rosetta_ia_worker, select_top5_holo_per_system  # noqa: E402
from run_p3_solpatch_xval import _score_single_structure, collect_seed_cifs, get_cleft_resseqs  # noqa: E402
from run_p5_conformational_xval import run_prody_worker  # noqa: E402
from run_xval_tier1_chai1 import score_chai1_tier1  # noqa: E402
from score_xval_tier1 import score_af3_tier1  # noqa: E402

MPNN_PY = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
MTGASE_PREP_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
PDB2PQR_BIN = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pdb2pqr"
APBS_BIN = "/opt/soft/schrodinger2024/utilities/apbs"


def _mean_finite(vals: list[float]) -> float:
    f = [float(v) for v in vals if v is not None and math.isfinite(float(v))]
    return float(np.mean(f)) if f else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier2/ctl_spy002"))
    ap.add_argument("--panel-json", type=Path, default=SCRIPT_DIR / "xval_panel_n23.json")
    ap.add_argument("--ref-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures"))
    ap.add_argument("--out-tsv", type=Path, default=REPO_ROOT / "results" / "xval_sota" / "ctl_spy002_full_scores.tsv")
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--rism-max-seeds", type=int, default=5)
    args = ap.parse_args()

    panel = json.loads(args.panel_json.read_text(encoding="utf-8"))
    entry = next(x for x in panel if x["control_id"] == "ctl_spy002")

    af3_preds = args.work_root / "af3_preds"
    chai1_preds = args.work_root / "chai1_preds"
    chai_meta = json.loads((args.work_root / "chai1_inputs" / "chai1_jobs_meta.json").read_text(encoding="utf-8"))
    chai_holo_jobs = [j for j in chai_meta if j["category"] == "holo"]

    af3_jobs = [
        {
            "job_id": "af3_holo_spy002",
            "category": "holo",
            "control_id": "ctl_spy002",
            "short_id": "spy002",
            "apo_short_id": "spy002",
            "lys": ["A", int(entry["lys_idx"])],
            "asx": ["B", int(entry["asx_idx"])],
            "glu": ["A", int(entry["glu_idx"])],
            "host_context": "",
        },
        {
            "job_id": "af3_apo_spy002",
            "category": "apo1x",
            "control_id": "ctl_spy002",
            "short_id": "spy002",
            "apo_short_id": "spy002",
            "lys": None,
            "asx": None,
            "glu": None,
            "host_context": "",
        },
        {
            "job_id": "af3_apo2x_spy002",
            "category": "apo2x",
            "control_id": "ctl_spy002",
            "short_id": "spy002",
            "apo_short_id": "spy002",
            "lys": None,
            "asx": None,
            "glu": None,
            "host_context": "",
        },
    ]

    score_dir = args.work_root / "scores"
    score_dir.mkdir(parents=True, exist_ok=True)

    # 1. Tier 1 AF3 + Chai-1
    af3_rows, _ = score_af3_tier1(af3_jobs, af3_preds, args.ref_dir)
    af3_models_tsv = score_dir / "ctl_spy002_af3_models.tsv"
    with af3_models_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(af3_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(af3_rows)

    chai_rows = score_chai1_tier1(chai_holo_jobs, chai1_preds, args.ref_dir)

    holo_af3 = [r for r in af3_rows if r["category"] == "holo"]
    apo1x_af3 = [r for r in af3_rows if r["category"] == "apo1x"]
    apo2x_af3 = [r for r in af3_rows if r["category"] == "apo2x"]

    # Top-1 holo & apo1x per seed (5 seeds)
    by_seed_holo: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in holo_af3:
        by_seed_holo[r["sample"].split("_")[0]].append(r)
    top5_holo = [
        max(rs, key=lambda x: (float(x["ranking_score"]), float(x["ipsae"]), float(x["iptm"]), x["sample"]))
        for _, rs in sorted(by_seed_holo.items())
    ]

    by_seed_apo: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in apo1x_af3:
        by_seed_apo[r["sample"].split("_")[0]].append(r)
    top5_apo = [
        max(rs, key=lambda x: (float(x["ranking_score"]), float(x["ptm"]), x["sample"]))
        for _, rs in sorted(by_seed_apo.items())
    ]

    best_holo_row = max(
        holo_af3,
        key=lambda r: (
            round(float(r["ipsae"]), 4),
            round(float(r["iptm"]), 4),
            -(float(r["d_nz_cg_A"]) if math.isfinite(float(r["d_nz_cg_A"])) else 99.0),
        ),
    )

    # 2. Fast Kd Proxy (Rosetta InterfaceAnalyzer + OpenMM ff19SB+GBn2)
    kd_tasks = select_top5_holo_per_system([entry], af3_models_tsv)
    kd_tmp = str(score_dir / "kd_tmp")
    Path(kd_tmp).mkdir(parents=True, exist_ok=True)
    kd_rows: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=min(args.workers, len(kd_tasks))) as ex:
        futs = {ex.submit(_run_rosetta_ia_worker, t, kd_tmp): t for t in kd_tasks}
        for fut in as_completed(futs):
            res = fut.result()
            res.update(_run_gbn2_worker(res["cif_path"], max_iters=200, cpu_threads=2))
            kd_rows.append(res)

    # 3. Manifest for Pillar 1 (3D-RISM + pyKVFinder) & Pillar 4 (pKAI + PROPKA3)
    manifest = [
        {
            "dataset": "REAL_WETLAB_N23",
            "control_id": "ctl_spy002",
            "short_id": "spy002",
            "tier": entry["tier"],
            "probe_role": entry["tier"],
            "chemistry": entry["chemistry"],
            "lys_chain": "A",
            "lys_idx": int(entry["lys_idx"]),
            "asx_chain": "B",
            "asx_idx": int(entry["asx_idx"]),
            "glu_chain": "A",
            "glu_idx": int(entry["glu_idx"]),
            "asx_expected": entry["asx_expected"],
            "glu_expected": entry["glu_expected"],
            "cat_axis1a": int(entry["cat_axis1a"]),
            "cat_axis1b": int(entry["cat_axis1b"]),
            "log10_k2_all": float(entry["log10_k2_all"]),
            "log10_k2_measured": float(entry["log10_k2_measured"]),
            "sol_binary_all": int(entry["sol_binary_all"]),
            "sol_binary_strict": int(entry["sol_binary_strict"]),
            "n_cifs": len(top5_holo),
            "cif_paths": [r["cif_path"] for r in top5_holo],
        }
    ]
    manifest_path = score_dir / "ctl_spy002_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    p1_env = {"PYTHONPATH": str(REPO_ROOT / "_sota_pydeps_py311")}
    subprocess.run(
        [
            MPNN_PY, "-u", str(XVAL_SOTA_DIR / "run_p1_water_xval.py"),
            "--manifest", str(manifest_path),
            "--out-dir", str(score_dir),
            "--workers", str(min(args.workers, 8)),
            "--run-rism", "--rism-max-seeds", str(args.rism_max_seeds),
        ],
        env={**dict(__import__("os").environ), **p1_env, "CUDA_VISIBLE_DEVICES": ""},
        check=True,
    )
    subprocess.run(
        [
            MTGASE_PREP_PY, "-u", str(XVAL_SOTA_DIR / "run_p4_pka_mlip_xval.py"),
            "--manifest", str(manifest_path),
            "--out-dir", str(score_dir),
            "--workers", str(min(args.workers, 8)),
        ],
        env={**dict(__import__("os").environ), "CUDA_VISIBLE_DEVICES": ""},
        check=True,
    )

    p1_row = list(csv.DictReader((score_dir / "p1_water_panel.tsv").open(), delimiter="\t"))[0]
    p4_row = list(csv.DictReader((score_dir / "p4_pka_panel.tsv").open(), delimiter="\t"))[0]

    # 4. Pillar 3 (150 mM DH + APBS + CamSol)
    cleft_res = get_cleft_resseqs(Path(best_holo_row["cif_path"]))
    p3_tasks = [
        {
            "group": "N23",
            "item_id": "ctl_spy002",
            "model_label": r["sample"],
            "cif_path": r["cif_path"],
            "cleft_res": sorted(cleft_res),
            "mpnn_info": None,
            "pdb2pqr_bin": PDB2PQR_BIN,
            "apbs_bin": APBS_BIN,
            "use_apbs": Path(APBS_BIN).exists(),
        }
        for r in top5_apo
    ]
    p3_rows = [_score_single_structure(t) for t in p3_tasks]

    # 5. Pillar 5 (ProDy GNM/ANM)
    prody_tasks = [
        {
            "group": "N23",
            "item_id": "ctl_spy002",
            "model_label": r["sample"],
            "apo_cif": r["cif_path"],
            "holo_cif": best_holo_row["cif_path"],
        }
        for r in top5_apo
    ]
    prody_res = run_prody_worker(prody_tasks, MPNN_PY)["results"]

    # Assemble unified ctl_spy002 row
    summary: dict[str, Any] = {
        "control_id": "ctl_spy002",
        "catcher_name": entry["catcher_name"],
        "tag_name": entry["tag_name"],
        "n_af3_holo_models": len(holo_af3),
        "n_chai1_holo_models": len(chai_rows),
        "best_holo_cif": best_holo_row["cif_path"],
        "best_holo_ipsae": best_holo_row["ipsae"],
        "best_holo_d_nz_cg_A": best_holo_row["d_nz_cg_A"],
        # Tier 1 AF3 (all 25 models & top5)
        "af3_holo_ipsae_mean": round(_mean_finite([r["ipsae"] for r in holo_af3]), 4),
        "af3_holo_iptm_mean": round(_mean_finite([r["iptm"] for r in holo_af3]), 4),
        "af3_holo_ptm_mean": round(_mean_finite([r["ptm"] for r in holo_af3]), 4),
        "af3_top5_ipsae_mean": round(_mean_finite([r["ipsae"] for r in top5_holo]), 4),
        "af3_top5_iptm_mean": round(_mean_finite([r["iptm"] for r in top5_holo]), 4),
        "af3_apo_ptm_mean": round(_mean_finite([r["ptm"] for r in apo1x_af3]), 4),
        "af3_apo2x_ipsae_mean": round(_mean_finite([r["ipsae"] for r in apo2x_af3]), 4),
        "af3_apo2x_iptm_mean": round(_mean_finite([r["iptm"] for r in apo2x_af3]), 4),
        # Tier 1 Chai-1
        "chai1_holo_ipsae_mean": round(_mean_finite([r["ipsae"] for r in chai_rows]), 4),
        "chai1_holo_iptm_mean": round(_mean_finite([r["iptm"] for r in chai_rows]), 4),
        "chai1_d_nz_cg_A_mean": round(_mean_finite([r["d_nz_cg_A"] for r in chai_rows]), 4),
        # Kd Proxy (Rosetta IA + OpenMM GBn2)
        "dG_separated": round(_mean_finite([r["dG_separated"] for r in kd_rows]), 4),
        "dG_sep_dSASA": round(_mean_finite([r["dG_sep_dSASA"] for r in kd_rows]), 4),
        "sc_value": round(_mean_finite([r["sc_value"] for r in kd_rows]), 4),
        "packstat": round(_mean_finite([r["packstat"] for r in kd_rows]), 4),
        "delta_unsatHbonds": round(_mean_finite([r["delta_unsatHbonds"] for r in kd_rows]), 4),
        "dSASA_int": round(_mean_finite([r["dSASA_int"] for r in kd_rows]), 4),
        "dSASA_hphobic": round(_mean_finite([r["dSASA_hphobic"] for r in kd_rows]), 4),
        "dSASA_polar": round(_mean_finite([r["dSASA_polar"] for r in kd_rows]), 4),
        "hbonds_int": round(_mean_finite([r["hbonds_int"] for r in kd_rows]), 4),
        "dG_MMGBSA_total": round(_mean_finite([r["dG_MMGBSA_total"] for r in kd_rows]), 4),
        "dG_MMGBSA_nb": round(_mean_finite([r["dG_MMGBSA_nb"] for r in kd_rows]), 4),
        "dG_MMGBSA_gb": round(_mean_finite([r["dG_MMGBSA_gb"] for r in kd_rows]), 4),
        # Pillar 4 pKa
        "d_nz_cg_A": p4_row["d_nz_cg_A"],
        "d_cat_acid_A": p4_row["d_cat_acid_A"],
        "d_acid_nz_A": p4_row["d_acid_nz_A"],
        "propka_pka_lys": p4_row["propka_pka_lys"],
        "propka_pka_acid": p4_row["propka_pka_acid"],
        "propka_dG_pH74": p4_row["propka_dG_pH74"],
        "propka_dG_PBS_max": p4_row["propka_dG_PBS_max"],
        "pkai_pka_lys": p4_row["pkai_pka_lys"],
        "pkai_pka_acid": p4_row["pkai_pka_acid"],
        "pkai_dG_pH74": p4_row["pkai_dG_pH74"],
        "pkai_plus_dG_pH74": p4_row["pkai_plus_dG_pH74"],
        "ens_dG_pH74": p4_row["ens_dG_pH74"],
        # Pillar 1 Water / RISM / KVFinder
        "holo_mean_triad_rASA": p1_row["holo_mean_triad_rASA"],
        "py_polar_intrusion_5p5A": p1_row["py_polar_intrusion_5p5A"],
        "kv_vol_tot": p1_row["kv_vol_tot"],
        "kv_vol_6A_nz": p1_row["kv_vol_6A_nz"],
        "kv_surf_open_6A": p1_row["kv_surf_open_6A"],
        "ros_packstat": p1_row["ros_packstat"],
        "rism_Nwat_4A_nz": p1_row["rism_Nwat_4A_nz"],
        "rism_gO_max_4p5A": p1_row["rism_gO_max_4p5A"],
        # Pillar 3 DH + APBS + CamSol
        "q7_4": round(_mean_finite([r["q7_4"] for r in p3_rows]), 4),
        "pI": round(_mean_finite([r["pI"] for r in p3_rows]), 4),
        "CamSol_min7": round(_mean_finite([r["CamSol_min7"] for r in p3_rows]), 4),
        "CamSol_intrinsic": round(_mean_finite([r["CamSol_intrinsic"] for r in p3_rows]), 4),
        "CamSol_struct_SP": round(_mean_finite([r["CamSol_struct_SP"] for r in p3_rows]), 4),
        "dh_max_neg_patch_A2": round(_mean_finite([r["dh_max_neg_patch_A2"] for r in p3_rows]), 4),
        "dh_tot_neg_patch_A2": round(_mean_finite([r["dh_tot_neg_patch_A2"] for r in p3_rows]), 4),
        "apbs_max_neg_patch_A2": round(_mean_finite([r["apbs_max_neg_patch_A2"] for r in p3_rows]), 4),
        "apbs_tot_neg_patch_A2": round(_mean_finite([r["apbs_tot_neg_patch_A2"] for r in p3_rows]), 4),
        "cleft_hyd_SASA_A2": round(_mean_finite([r["cleft_hyd_SASA_A2"] for r in p3_rows]), 4),
        "bindcraft_surf_hyd": round(_mean_finite([r["bindcraft_surf_hyd"] for r in p3_rows]), 4),
        "n_unprot_beta_edge_hb": round(_mean_finite([r["n_unprot_beta_edge_hb"] for r in p3_rows]), 4),
        # Pillar 5 ProDy GNM/ANM
        "gnm_mean_sqf": round(_mean_finite([r["gnm_mean_sqf"] for r in prody_res]), 4),
        "gnm_cleft_msf": round(_mean_finite([r["gnm_cleft_msf"] for r in prody_res]), 4),
        "gnm_noncleft_msf": round(_mean_finite([r["gnm_noncleft_msf"] for r in prody_res]), 4),
        "gnm_cleft_core_ratio": round(_mean_finite([r["gnm_cleft_core_ratio"] for r in prody_res]), 4),
        "anm_cleft_overlap_max10": round(_mean_finite([r["anm_cleft_overlap_max10"] for r in prody_res]), 4),
        "anm_k_eff_open": round(_mean_finite([r["anm_k_eff_open"] for r in prody_res]), 4),
        "apo_holo_ca_rmsd": round(_mean_finite([r["apo_holo_ca_rmsd"] for r in prody_res]), 4),
    }

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary.keys()), delimiter="\t")
        w.writeheader()
        w.writerow(summary)

    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
