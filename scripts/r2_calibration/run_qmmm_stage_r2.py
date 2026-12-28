#!/usr/bin/env python3
"""
Staged QM/MM Runner for P1-A (18-snap v2.1 controls) and P1-B (Production De Novo + t5_r8).
Runs xtb 6.5.1 PCEM scans (OMP_NUM_THREADS=4, mtgase_prep) + GPU4PySCF DFT SP (qm_dft, GPU 0).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
for p in (str(SCRIPT_DIR), str(WAVE2B_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from extract_ti_snaps_pbc import extract_snapshots  # noqa: E402
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402

MTGASE_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
QM_DFT_PY = "<DATA_ROOT>/miniforge3/envs/qm_dft/bin/python"
XTB_SCAN_SCRIPT = str(SCRIPT_DIR / "run_xtb_ti_scan_r2.py")
DFT_SP_SCRIPT = str(SCRIPT_DIR / "run_gpu4pyscf_sp_r2.py")

RT_KCAL_300K = 0.00198720425864083 * 300.0  # ~0.59616 kcal/mol


def _boltzmann_avg_trimmed(vals: list[float], rt: float = RT_KCAL_300K) -> float:
    """Trimmed Boltzmann average at 300 K (drop single highest-barrier outlier if n >= 4)."""
    if not vals:
        return float("nan")
    s = sorted(vals)
    if len(s) >= 4:
        s = s[:-1]
    e_min = min(s)
    w = [math.exp(-(v - e_min) / rt) for v in s]
    return float(sum(wi * vi for wi, vi in zip(w, s)) / sum(w))


def _p25(vals: list[float]) -> float:
    if not vals:
        return float("nan")
    return float(np.percentile(np.asarray(vals, dtype=float), 25.0))


def _run_target_qmmm(
    target_id: str,
    snap_pdbs: list[Path],
    variant: str,
    lys: str,
    asx: str,
    glu: str,
    out_dir: Path,
    gpu_device: int = 0,
    xtb_cores: int = 4,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    snap_pdbs = sorted(snap_pdbs)
    assert len(snap_pdbs) > 0, f"No snapshots for {target_id}"

    env_xtb = os.environ.copy()
    env_xtb["OMP_NUM_THREADS"] = str(xtb_cores)
    env_xtb["MKL_NUM_THREADS"] = "1"
    env_xtb["OPENBLAS_NUM_THREADS"] = "1"

    env_dft = os.environ.copy()
    env_dft["CUDA_VISIBLE_DEVICES"] = str(gpu_device)

    batch_args = [str(p) for p in snap_pdbs]
    snap_rows: list[dict[str, Any]] = []
    norm_var = "TI_ASN_5H" if variant in ("TI_ASN", "TI_ASN_5H") else variant

    for i, pdb_p in enumerate(snap_pdbs, 1):
        sdir = out_dir / f"snap{i}"
        sdir.mkdir(parents=True, exist_ok=True)
        xtb_json_4h = sdir / f"xtb_scan_{norm_var.lower()}_summary.json"
        xtb_json_3h = sdir / "xtb_scan_ti_asp_3h_summary.json"
        xtb_json = xtb_json_3h if xtb_json_3h.exists() else xtb_json_4h
        dft_json = sdir / "gpu4pyscf_sp_summary.json"

        if not xtb_json.exists():
            print(f"[{target_id} snap{i}/{len(snap_pdbs)}] Running xtb PCEM scan: {pdb_p.name}", flush=True)
            cmd_x = [
                MTGASE_PY, XTB_SCAN_SCRIPT,
                "--pdb", str(pdb_p),
                "--variant", variant,
                "--lys", lys,
                "--asx", asx,
                "--glu", glu,
                "--outdir", str(sdir),
                "--cores", str(xtb_cores),
                "--batch-pdbs", *batch_args,
            ]
            subprocess.run(cmd_x, env=env_xtb, check=True)
            xtb_json = xtb_json_3h if xtb_json_3h.exists() else xtb_json_4h
        else:
            print(f"[{target_id} snap{i}/{len(snap_pdbs)}] Reusing {xtb_json.name}", flush=True)

        xres = json.loads(xtb_json.read_text())

        if not dft_json.exists():
            print(f"[{target_id} snap{i}/{len(snap_pdbs)}] Running GPU4PySCF DFT SP (GPU {gpu_device})", flush=True)
            cmd_d = [
                QM_DFT_PY, DFT_SP_SCRIPT,
                "--scan-dir", str(sdir),
                "--out", str(dft_json),
            ]
            subprocess.run(cmd_d, env=env_dft, check=True)
        else:
            print(f"[{target_id} snap{i}/{len(snap_pdbs)}] Reusing {dft_json.name}", flush=True)

        dres = json.loads(dft_json.read_text())
        rel = dres.get("rel_kcal_vs_mc", {})
        snap_rows.append({
            "target_id": target_id,
            "snap": f"snap{i}",
            "pdb": pdb_p.name,
            "variant": norm_var,
            "n_atoms": xres["n_atoms"],
            "q_total": xres["q_total"],
            "n_pcem": xres["n_pcem_charges"],
            "m1_m2_err": xres["m1_m2_charge_conservation_err"],
            "he2_replaced": int(bool(xres["he2_replaced"])),
            "glu_routing_mode": xres["glu_routing_mode"],
            "unfrozen_exit_waters": ";".join(xres.get("unfrozen_exit_waters", [])),
            "max_step_jump_kcal": xres["max_step_jump_kcal"],
            "min_key5_uHv_mm_A": xres["min_key5_uHv_any_mm_A"],
            "min_key5_uH_mm_neg_A": xres["min_key5_uH_mm_neg_A"],
            "max_bbO_disp_A": xres["max_bbO_disp_A"],
            "qmmm_snap_valid": int(bool(xres["qmmm_snap_valid"])),
            "failed_qc": ";".join(k for k, ok in xres["qmmm_qc_checks"].items() if not ok),
            "xtb_dE_TS1": xres["dE_TS1_kcal"],
            "xtb_dE_TI": xres["dE_TI_kcal"],
            "xtb_dE_TS2": xres["dE_TS2_kcal"],
            "xtb_dE_dag_eff": xres["dE_dag_eff_kcal"],
            "xtb_dE_rxn": xres["dE_rxn_kcal"],
            "dft_dE_TS1": dres.get("dE_TS1_kcal", float("nan")),
            "dft_dE_TI": rel.get("ti", float("nan")),
            "dft_dE_TS2": dres.get("dE_TS2_kcal", float("nan")),
            "dft_dE_dag_eff": dres.get("dE_dag_eff_kcal", float("nan")),
            "dft_dE_rxn": dres.get("dE_rxn_kcal", float("nan")),
        })

    valid = [r for r in snap_rows if r["qmmm_snap_valid"] == 1]
    use_rows = valid if valid else snap_rows
    dft_eff = [float(r["dft_dE_dag_eff"]) for r in use_rows if math.isfinite(float(r["dft_dE_dag_eff"]))]
    dft_ts1 = [float(r["dft_dE_TS1"]) for r in use_rows if math.isfinite(float(r["dft_dE_TS1"]))]
    dft_ti = [float(r["dft_dE_TI"]) for r in use_rows if math.isfinite(float(r["dft_dE_TI"]))]
    dft_ts2 = [float(r["dft_dE_TS2"]) for r in use_rows if math.isfinite(float(r["dft_dE_TS2"]))]
    dft_rxn = [float(r["dft_dE_rxn"]) for r in use_rows if math.isfinite(float(r["dft_dE_rxn"]))]
    xtb_eff = [float(r["xtb_dE_dag_eff"]) for r in use_rows]
    xtb_rxn = [float(r["xtb_dE_rxn"]) for r in use_rows]

    summary = {
        "target_id": target_id,
        "variant": norm_var,
        "n_snaps": len(snap_rows),
        "n_valid": len(valid),
        "n_he2_replaced": sum(r["he2_replaced"] for r in snap_rows),
        "n_monodentate_seq": sum(1 for r in snap_rows if r["glu_routing_mode"] == "MONODENTATE_SEQ"),
        "xtb_tb300k_eff": round(_boltzmann_avg_trimmed(xtb_eff), 2),
        "xtb_tb300k_rxn": round(statistics.median(xtb_rxn), 2),
        "dft_tb300k_TS1": round(_boltzmann_avg_trimmed(dft_ts1), 2),
        "dft_tb300k_TI": round(_boltzmann_avg_trimmed(dft_ti), 2),
        "dft_tb300k_TS2": round(_boltzmann_avg_trimmed(dft_ts2), 2),
        "dft_tb300k_dag_eff": round(_boltzmann_avg_trimmed(dft_eff), 2),
        "dft_p25_dag_eff": round(_p25(dft_eff), 2),
        "dft_med_rxn": round(statistics.median(dft_rxn), 2) if dft_rxn else float("nan"),
        "dft_min_dag_eff": round(min(dft_eff), 2) if dft_eff else float("nan"),
    }
    return snap_rows, summary


def run_p1a(out_root: Path, gpu_device: int = 0, xtb_cores: int = 4) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    snap_base = Path("<DATA_ROOT>/peptide_tag/r2_ti_snapshots")
    controls = [
        ("Spy003", sorted((snap_base / "ti_spy003_4h_rep1").glob("*snap*.pdb")), "TI_ASP_4H", "A:34", "B:10", "A:80"),
        ("4MLI", sorted((snap_base / "ti_4mli_4h_rep1").glob("*snap*.pdb")), "TI_ASP_4H", "C:31", "D:117", "C:77"),
        ("Dog", sorted((snap_base / "ti_dog_5h_rep1").glob("*snap*.pdb")), "TI_ASN_5H", "A:742", "B:854", "A:803"),
    ]
    all_snaps: list[dict[str, Any]] = []
    summaries: list[dict[str, Any]] = []
    for tid, pdbs, var, lys, asx, glu in controls:
        srows, sum_row = _run_target_qmmm(
            tid, pdbs, var, lys, asx, glu, out_root / tid, gpu_device=gpu_device, xtb_cores=xtb_cores
        )
        all_snaps.extend(srows)
        summaries.append(sum_row)

    _write_tsv(out_root / "summary_p1a_controls_v21_snaps.tsv", all_snaps)
    _write_tsv(out_root / "summary_p1a_controls_v21.tsv", summaries)
    (out_root / ".done_p1a_controls").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[P1-A v2.1 Controls COMPLETE] wall={time.time()-t0:.1f}s", flush=True)
    return 0


def _cloud_scp_if_done(cloud_dir: str, local_dir: Path, run_prefix: str, wait_sec: int = 0) -> bool:
    """Read-only copy finished MD trajectory from cloud onto work."""
    done_marker = f"{cloud_dir}/.done_{run_prefix}"
    t_start = time.time()
    while True:
        chk = subprocess.run(
            ["ssh", "cloud", f"test -f {done_marker} && echo DONE || echo PENDING"],
            capture_output=True, text=True,
        )
        if chk.returncode == 0 and "DONE" in chk.stdout:
            break
        if time.time() - t_start >= wait_sec:
            return False
        print(f"[P1-B] Waiting for cloud {run_prefix} to finish...", flush=True)
        time.sleep(60)

    local_dir.mkdir(parents=True, exist_ok=True)
    files = [
        f"cloud:{cloud_dir}/{run_prefix}_solvated.pdb",
        f"cloud:{cloud_dir}/{run_prefix}.dcd",
        f"cloud:{cloud_dir}/{run_prefix}_metrics.tsv",
        f"cloud:{cloud_dir}/{run_prefix}_final.pdb",
    ]
    subprocess.run(["scp", "-q", *files, str(local_dir) + "/"], check=True)
    return True


def _check_md_entry_gate(metrics_tsv: Path, t_min_ns: float, t_max_ns: float) -> dict[str, Any]:
    with open(metrics_tsv, newline="") as fh:
        rows = [
            r for r in csv.DictReader(fh, delimiter="\t")
            if t_min_ns * 1000.0 - 1e-6 <= float(r["time_ps"]) <= t_max_ns * 1000.0 + 1e-6
        ]
    omegas = [float(r["chiral_omega_deg"]) for r in rows]
    med_omega = float(np.median(omegas))
    sign = 1 if med_omega >= 0 else -1
    chiral_match = float(np.mean([1.0 if (w * sign) > 15.0 else 0.0 for w in omegas]))
    mean_waters = float(np.mean([float(r["waters_4A_nz"]) for r in rows]))
    mean_p_dual = float(np.mean([float(r["p_dual_reach"]) for r in rows]))
    n_dual_dry = sum(
        1 for r in rows
        if float(r["p_dual_reach"]) >= 0.5 and float(r["waters_4A_nz"]) == 0.0 and (float(r["chiral_omega_deg"]) * sign) > 15.0
    )
    return {
        "n_frames": len(rows),
        "med_omega_deg": round(med_omega, 2),
        "chiral_match": round(chiral_match, 4),
        "mean_waters_4A_nz": round(mean_waters, 4),
        "mean_p_dual_reach": round(mean_p_dual, 4),
        "n_dual_dry_frames": n_dual_dry,
    }


def run_p1b(out_root: Path, p1a_root: Path, gpu_device: int = 0, xtb_cores: int = 4) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    fv_root = out_root.parent
    cloud_cache = fv_root / "cloud_trajs"
    snaps_root = fv_root / "snaps_p1b"

    # Check P1-A Dog 5H gate
    p1a_tsv = p1a_root / "summary_p1a_controls_v21.tsv"
    dog_5h_ok = False
    if p1a_tsv.exists():
        with open(p1a_tsv, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["target_id"] == "Dog":
                    nv = int(r["n_valid"])
                    de = float(r["dft_tb300k_dag_eff"])
                    dog_5h_ok = (nv >= 5 and 15.0 <= de <= 35.0)
                    print(f"[P1-B] P1-A Dog 5H gate: n_valid={nv}/6, dft_tb300k_dag_eff={de} -> unlock={dog_5h_ok}", flush=True)

    targets = [
        {
            "target_id": "t5_r8_ti_rep1",
            "cloud_dir": "<DATA_ROOT>/peptide_tag/r2_md/gpu0_h2_t5/t5_r8_A0A016QLI0_478_ti_rep1",
            "run_prefix": "t5_r8_A0A016QLI0_478_ti_rep1",
            "variant": "TI_ASN_5H",
            "lys": "B:5", "asx": "A:88", "glu": "A:29",
            "t_min_ns": 8.0, "t_max_ns": 20.0,
            "wait_sec": 0,
            "requires_dog_5h": True,
        },
        {
            "target_id": "w5b_bb08_s1_ti_4h_rep1",
            "cloud_dir": "<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_md/w5b_bb08_s1_ti_4h_rep1",
            "run_prefix": "w5b_bb08_s1_ti_4h_rep1",
            "variant": "TI_ASP_4H",
            "lys": "A:95", "asx": "B:13", "glu": "A:87",
            "t_min_ns": 8.0, "t_max_ns": 20.0,
            "wait_sec": 1800,  # Wait up to 30m if nearly done (~01:33Z)
            "requires_dog_5h": False,
        },
        {
            "target_id": "w5_s1_std1_ti_4h_rep1",
            "cloud_dir": "<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_md/w5_s1_std1_ti_4h_rep1",
            "run_prefix": "w5_s1_std1_ti_4h_rep1",
            "variant": "TI_ASP_4H",
            "lys": "A:78", "asx": "B:13", "glu": "A:6",
            "t_min_ns": 0.0, "t_max_ns": 6.0,
            "wait_sec": 0,
            "requires_dog_5h": False,
        },
        {
            "target_id": "w5b_bb04_v04_ti_4h",
            "cloud_dir": "<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_md/w5b_bb04_v04_ti_4h_rep1",
            "run_prefix": "w5b_bb04_v04_ti_4h_rep1",
            "variant": "TI_ASP_4H",
            "lys": "B:4", "asx": "A:20", "glu": "A:9",
            "t_min_ns": 8.0, "t_max_ns": 20.0,
            "wait_sec": 3600,
            "requires_dog_5h": False,
        },
    ]

    all_snaps: list[dict[str, Any]] = []
    summaries: list[dict[str, Any]] = []

    for tgt in targets:
        tid = tgt["target_id"]
        if tgt["requires_dog_5h"] and not dog_5h_ok:
            print(f"[P1-B] SKIPPING {tid}: Dog 5H calibration gate did not pass!", flush=True)
            summaries.append({"target_id": tid, "variant": tgt["variant"], "status": "BLOCKED_DOG_5H_GATE"})
            continue

        ldir = cloud_cache / tid
        met_p = ldir / f"{tgt['run_prefix']}_metrics.tsv"
        dcd_p = ldir / f"{tgt['run_prefix']}.dcd"
        sol_p = ldir / f"{tgt['run_prefix']}_solvated.pdb"
        if not (met_p.exists() and dcd_p.exists() and sol_p.exists()):
            ok = _cloud_scp_if_done(tgt["cloud_dir"], ldir, tgt["run_prefix"], wait_sec=int(tgt["wait_sec"]))
            if not ok:
                # Also check un-suffixed dir name for w5b_bb04_v04_ti_4h
                if tid == "w5b_bb04_v04_ti_4h":
                    ok = _cloud_scp_if_done(
                        "<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_md/w5b_bb04_v04_ti_4h",
                        ldir, "w5b_bb04_v04_ti_4h", wait_sec=0,
                    )
                    if ok:
                        tgt["run_prefix"] = "w5b_bb04_v04_ti_4h"
                        met_p = ldir / "w5b_bb04_v04_ti_4h_metrics.tsv"
                        dcd_p = ldir / "w5b_bb04_v04_ti_4h.dcd"
                        sol_p = ldir / "w5b_bb04_v04_ti_4h_solvated.pdb"
            if not ok:
                print(f"[P1-B] SKIPPING {tid}: cloud TI trajectory not finished yet.", flush=True)
                summaries.append({"target_id": tid, "variant": tgt["variant"], "status": "NOT_FINISHED_ON_CLOUD"})
                continue

        md_gate = _check_md_entry_gate(met_p, tgt["t_min_ns"], tgt["t_max_ns"])
        print(f"[P1-B] {tid} MD entry gate [{tgt['t_min_ns']}-{tgt['t_max_ns']}ns]: {md_gate}", flush=True)

        sdir = snaps_root / tid
        lys_t = tuple(tgt["lys"].split(":"))
        if not (sdir / "manifest.json").exists():
            try:
                extract_snapshots(
                    solvated_pdb=sol_p,
                    dcd_path=dcd_p,
                    metrics_tsv=met_p,
                    lys_loc=(lys_t[0], lys_t[1]),
                    out_dir=sdir,
                    prefix=tid,
                    n_snaps=6,
                    t_min_ns=tgt["t_min_ns"],
                    t_max_ns=tgt["t_max_ns"],
                )
            except RuntimeError as exc:
                print(f"[P1-B] SKIPPING {tid}: snapshot extraction gate failed ({exc})", flush=True)
                summaries.append({
                    "target_id": tid,
                    "variant": tgt["variant"],
                    "status": "FAILED_DRY_CHIRAL_GATE",
                    "md_window_ns": f"{tgt['t_min_ns']}-{tgt['t_max_ns']}",
                    "md_chiral_match": md_gate["chiral_match"],
                    "md_waters_4A_nz": md_gate["mean_waters_4A_nz"],
                    "md_p_dual_reach": md_gate["mean_p_dual_reach"],
                })
                continue
        manifest_data = json.loads((sdir / "manifest.json").read_text())
        snap_pdbs = [Path(s["pdb"]) for s in manifest_data["snapshots"]]
        srows, sum_row = _run_target_qmmm(
            tid, snap_pdbs, tgt["variant"], tgt["lys"], tgt["asx"], tgt["glu"],
            out_root / tid, gpu_device=gpu_device, xtb_cores=xtb_cores,
        )
        sum_row.update({
            "status": "DONE",
            "md_window_ns": f"{tgt['t_min_ns']}-{tgt['t_max_ns']}",
            "md_chiral_match": md_gate["chiral_match"],
            "md_waters_4A_nz": md_gate["mean_waters_4A_nz"],
            "md_p_dual_reach": md_gate["mean_p_dual_reach"],
        })
        all_snaps.extend(srows)
        summaries.append(sum_row)

    _write_tsv(out_root / "summary_p1b_denovo_qmmm_snaps.tsv", all_snaps)
    _write_tsv(out_root / "summary_p1b_denovo_qmmm.tsv", summaries)
    (out_root / ".done_p1b_qmmm").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[P1-B De Novo QM/MM COMPLETE] wall={time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", required=True, choices=["p1a", "p1b"])
    ap.add_argument("--out-root", type=Path, required=True)
    ap.add_argument("--p1a-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/final_verification/p1a_controls_v21"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--xtb-cores", type=int, default=4)
    args = ap.parse_args()

    if args.stage == "p1a":
        return run_p1a(args.out_root, gpu_device=args.gpu_device, xtb_cores=args.xtb_cores)
    return run_p1b(args.out_root, p1a_root=args.p1a_root, gpu_device=args.gpu_device, xtb_cores=args.xtb_cores)


if __name__ == "__main__":
    raise SystemExit(main())
