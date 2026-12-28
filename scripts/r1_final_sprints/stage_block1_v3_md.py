#!/usr/bin/env python3
"""Block-1 v3.0 MD Stager & Manifest Validator (Control Sigma Calibration + Q4 Rescue).

Default mode is ``--dry-run``: verifies 100% of input CIF paths exist on ``work``
over SSH (without touching ``runs/colab_md_queue/pending/`` or active GPUs) and
writes ``runs/block1_v3_md_manifest_2026-12-21.json``.

Pass ``--enqueue`` only after Wave-12A RFD4 GPUs are cleared and PI/auditor
authorizes Block-1 MD launch.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PT_REPO_ROOT = Path(__file__).resolve().parents[2]
QUEUE_PENDING = PT_REPO_ROOT / "runs" / "colab_md_queue" / "pending"
QUEUE_STAGE = PT_REPO_ROOT / "runs" / "colab_md_queue" / "stage"
QUEUE_INPUTS = PT_REPO_ROOT / "runs" / "colab_md_queue" / "inputs"
DEFAULT_MANIFEST_OUT = PT_REPO_ROOT / "runs" / "block1_v3_md_manifest_2026-12-21.json"
GATES_YAML = PT_REPO_ROOT / "config" / "gates_v3_1_locked.yaml"
GATES_YAML_LEGACY = PT_REPO_ROOT / "config" / "gates_v3_0_locked.yaml"
WORK_ROOT = "<DATA_ROOT>/peptide_tag"


def _gates_meta() -> dict[str, str]:
    target = GATES_YAML if GATES_YAML.exists() else GATES_YAML_LEGACY
    if target.exists():
        sha = hashlib.sha256(target.read_bytes()).hexdigest()
        ver = "3.1.0" if target == GATES_YAML else "3.0.0"
        for line in target.read_text().splitlines():
            if line.strip().startswith("gates_version:"):
                ver = line.split(":", 1)[1].strip().strip('"').strip("'")
                break
        meta = {"gates_version": ver, "gates_sha256": sha}
        if GATES_YAML_LEGACY.exists():
            meta["legacy_gates_v30_sha256"] = hashlib.sha256(GATES_YAML_LEGACY.read_bytes()).hexdigest()
        return meta
    return {"gates_version": "3.1.0", "gates_sha256": "MISSING"}


def _build_specs() -> list[dict[str, Any]]:
    """Return full Block-1 v3.0 job specifications (Control Calibration + Q4 Rescue)."""
    specs: list[dict[str, Any]] = []

    def add_b1(
        group: str,
        name: str,
        sys_prefix: str,
        work_cif: str,
        chemistry: str,
        lys: list[str],
        glu: list[str],
        asx: list[str],
        reps: list[int],
        priority_score: int,
        work_sync_dir: str,
        note: str = "",
    ) -> None:
        variant = "HOLO_NEUT_ASN_5H" if chemistry == "Lys-Asn" else "HOLO_NEUT_ASP_4H"
        for rep in reps:
            job_id = f"b1v3_{name}__b1_holo_neut_10ns_rep{rep}"
            specs.append(
                {
                    "job_id": job_id,
                    "block": "block1_v3",
                    "group": group,
                    "candidate": name,
                    "job_type": "stage2_3_md",
                    "md_mode": "b1_holo_neut",
                    "priority": "high" if group == "control_calibration" else "normal",
                    "priority_score": priority_score,
                    "sys_name": f"{sys_prefix}_{name}",
                    "work_input_cif": work_cif,
                    "input_cif": str(QUEUE_INPUTS / name / Path(work_cif).name),
                    "output_dir": str(QUEUE_STAGE / f"{job_id}_out"),
                    "gpu_waterfall": ["G4", "A100", "L4"],
                    "spec_override": {
                        "mode": "b1_holo_neut",
                        "chemistry": chemistry,
                        "variant": variant,
                        "default_ns": 10.0,
                        "default_temp_K": 310.0,
                        "lys": lys,
                        "asx": asx,
                        "glu": glu,
                        "oxyanion_donor": None,
                        "glu_var": "GLH",
                        "max_t0_d_nz_cg_A": 4.5,
                    },
                    "replicate": rep,
                    "temp_k": 310.0,
                    "duration_ns": 10.0,
                    "dt_fs": 2.0,
                    "eq_dt_fs": 1.0,
                    "hmr_amu": None,
                    "box_shape": "dodecahedron",
                    "eq_preset": "standard",
                    "direct_step": True,
                    "ho_sigma_nm": 0.04,
                    "max_retries": 3,
                    "max_infra_attempts": 10,
                    "work_sync_dir": work_sync_dir,
                    "work_sync_host": "work",
                    "claim_ssh_host": "work",
                    "claim_dir": work_sync_dir,
                    "claim_run_tag": f"{sys_prefix}_{name}_rep{rep}",
                    "note": note,
                }
            )

    def add_ti(
        group: str,
        name: str,
        work_cif: str,
        chemistry: str,
        lys: list[str],
        glu: list[str],
        asx: list[str],
        reps: list[int],
        priority_score: int,
        work_sync_dir: str,
        note: str = "",
    ) -> None:
        variant = "TI_ASN" if chemistry == "Lys-Asn" else "TI_ASP_4H"
        for rep in reps:
            job_id = f"b1v3_{name}__ti_2ns_rep{rep}"
            specs.append(
                {
                    "job_id": job_id,
                    "block": "block1_v3",
                    "group": group,
                    "candidate": name,
                    "job_type": "stage2_3_md",
                    "md_mode": "b2_ti",
                    "priority": "normal",
                    "priority_score": priority_score,
                    "sys_name": f"{name}__ti_2ns",
                    "work_input_cif": work_cif,
                    "input_cif": str(QUEUE_INPUTS / name / Path(work_cif).name),
                    "output_dir": str(QUEUE_STAGE / f"{job_id}_out"),
                    "gpu_waterfall": ["G4", "A100", "L4"],
                    "spec_override": {
                        "mode": "b2_ti",
                        "chemistry": chemistry,
                        "variant": variant,
                        "default_ns": 2.0,
                        "default_temp_K": 300.0,
                        "lys": lys,
                        "asx": asx,
                        "glu": glu,
                        "oxyanion_donor": None,
                        "glu_var": "GLH",
                        "max_t0_d_nz_cg_A": 4.5,
                    },
                    "replicate": rep,
                    "temp_k": 300.0,
                    "duration_ns": 2.0,
                    "dt_fs": 1.0,
                    "eq_dt_fs": 1.0,
                    "hmr_amu": None,
                    "box_shape": "dodecahedron",
                    "eq_preset": "standard",
                    "direct_step": True,
                    "ho_sigma_nm": 0.04,
                    "max_retries": 3,
                    "max_infra_attempts": 10,
                    "work_sync_dir": work_sync_dir,
                    "work_sync_host": "work",
                    "claim_ssh_host": "work",
                    "claim_dir": work_sync_dir,
                    "claim_run_tag": f"{name}__ti_2ns_rep{rep}",
                    "note": note,
                }
            )

    def add_apo350(
        group: str,
        name: str,
        work_cif: str,
        lys: list[str],
        glu: list[str],
        reps: list[int],
        priority_score: int,
        work_sync_dir: str,
        note: str = "",
    ) -> None:
        for rep in reps:
            job_id = f"b1v3_{name}_apo_pH74_350K_rep{rep}"
            specs.append(
                {
                    "job_id": job_id,
                    "block": "block1_v3",
                    "group": group,
                    "candidate": name,
                    "job_type": "stage2_3_md",
                    "md_mode": "b1_apo",
                    "priority": "high",
                    "priority_score": priority_score,
                    "sys_name": f"{name}_apo_pH74",
                    "work_input_cif": work_cif,
                    "input_cif": str(QUEUE_INPUTS / name / Path(work_cif).name),
                    "output_dir": str(QUEUE_STAGE / f"{job_id}_out"),
                    "gpu_waterfall": ["G4", "A100", "L4"],
                    "spec_override": {
                        "mode": "b1_apo",
                        "chemistry": "apo",
                        "variant": "APO",
                        "default_ns": 5.0,
                        "default_temp_K": 350.0,
                        "lys": lys,
                        "asx": None,
                        "glu": glu,
                        "glu_var": None,
                        "ph": 7.4,
                        "apo_variants": None,
                    },
                    "replicate": rep,
                    "temp_k": 350.0,
                    "duration_ns": 5.0,
                    "dt_fs": 2.0,
                    "eq_dt_fs": 1.0,
                    "hmr_amu": 0.0,
                    "box_shape": "dodecahedron",
                    "eq_preset": "standard",
                    "direct_step": True,
                    "max_retries": 3,
                    "max_infra_attempts": 10,
                    "work_sync_dir": work_sync_dir,
                    "work_sync_host": "work",
                    "claim_ssh_host": "work",
                    "claim_dir": work_sync_dir,
                    "claim_run_tag": f"{name}_apo_pH74_350K_rep{rep}",
                    "note": note,
                }
            )

    ctl_dir = f"{WORK_ROOT}/runs/block1_v3_ctrl_calib_2026-12-21"
    q4_dir = f"{WORK_ROOT}/runs/block1_v3_q4_rescue_2026-12-21"

    # --- Control Sigma Calibration (Q1.1: 19x10ns B1 + 9x5ns A350 = 235 ns) ---
    add_b1(
        "control_calibration", "ctl_spy003", "b1_holo_neut",
        f"{WORK_ROOT}/xval_tier2/inputs/af3_holo_spy003_best.cif",
        "Lys-Asp", ["A", "34"], ["A", "80"], ["B", "10"], [1, 2, 3, 4, 5], 500, ctl_dir,
        "Carbon-High v3.0 Q1.1 control sigma calibration",
    )
    add_apo350(
        "control_calibration", "ctl_spy003",
        f"{WORK_ROOT}/xval_tier2/inputs/af3_apo_spy003_best.cif",
        ["A", "34"], ["A", "80"], [1, 2, 3], 495, ctl_dir,
        "Carbon-High v3.0 Q1.1 apo 350K calibration",
    )
    add_b1(
        "control_calibration", "ctl_dog", "b1_holo_neut",
        f"{WORK_ROOT}/xval_tier2/inputs/af3_holo_dog_best.cif",
        "Lys-Asn", ["A", "12"], ["A", "73"], ["B", "17"], [1, 2, 3, 4, 5], 490, ctl_dir,
        "Carbon-High v3.0 Q1.1 control sigma calibration",
    )
    add_apo350(
        "control_calibration", "ctl_dog",
        f"{WORK_ROOT}/xval_tier2/inputs/af3_apo_dog_best.cif",
        ["A", "12"], ["A", "73"], [1, 2, 3], 485, ctl_dir,
        "Carbon-High v3.0 Q1.1 apo 350K calibration",
    )
    add_b1(
        "control_calibration", "ctl_spy002", "b1_holo_neut",
        f"{WORK_ROOT}/xval_tier2/ctl_spy002/af3_preds/af3_holo_spy002/seed-101_sample-2/af3_holo_spy002_seed-101_sample-2_model.cif",
        "Lys-Asp", ["A", "34"], ["A", "80"], ["B", "8"], [1, 2, 3], 480, ctl_dir,
        "Carbon-High v3.0 Q1.1 control sigma calibration",
    )
    add_apo350(
        "control_calibration", "ctl_spy002",
        f"{WORK_ROOT}/xval_tier2/ctl_spy002/af3_preds/af3_apo_spy002/af3_apo_spy002_model.cif",
        ["A", "34"], ["A", "80"], [1, 2, 3], 475, ctl_dir,
        "Carbon-High v3.0 Q1.1 apo 350K calibration",
    )
    add_b1(
        "control_calibration", "ctl_r2", "b1_holo_neut",
        f"{WORK_ROOT}/xval_tier2/inputs/af3_holo_r2_best.cif",
        "Lys-Asn", ["A", "9"], ["A", "70"], ["B", "17"], [1, 2, 3], 470, ctl_dir,
        "Carbon-High v3.0 Q1.1 control sigma calibration",
    )
    add_b1(
        "control_calibration", "ctl_sdy_dang_short", "b1_holo_neut",
        f"{WORK_ROOT}/r2_af3/preds/af3_holo_sdy_dC6/af3_holo_sdy_dC6_model.cif",
        "Lys-Asp", ["A", "26"], ["A", "72"], ["B", "7"], [1, 2, 3], 465, ctl_dir,
        "Carbon-High v3.0 Q1.1 control sigma calibration (canonical top-ranked MSA-backed AF3)",
    )

    # --- Q4 Rescue MD (6x10ns B1 + 7x2ns TI = 74 ns incl. P59R conditional pass) ---
    v28_cif = (
        f"{WORK_ROOT}/runs/wave11c_l108_167_resurface_2026-12-20/min_bundle/"
        "L108_167_w10d_1_w11c_V28Q_V29D__holo/seed-101_sample-0/"
        "L108_167_w10d_1_w11c_V28Q_V29D__holo_seed-101_sample-0_model.cif"
    )
    add_b1(
        "q4_rescue", "Wave11C_V28Q_V29D", "b1_holo_neut", v28_cif,
        "Lys-Asp", ["A", "73"], ["A", "52"], ["B", "8"], [2, 3], 440, q4_dir,
        "Q4 REOPEN #1 (rep1 bridge pass: dl=3.724, d_glu_lys=3.22, wat4=0.0, hb_tri=0.735, pRet=1.0)",
    )
    add_ti(
        "q4_rescue", "Wave11C_V28Q_V29D", v28_cif,
        "Lys-Asp", ["A", "73"], ["A", "52"], ["B", "8"], [1, 2, 3], 435, q4_dir,
        "Q4 REOPEN #1 TI 3x2ns",
    )

    l232_cif = (
        f"{WORK_ROOT}/runs/wave10p_stage1a_v21_2026-12-20/preds_all/"
        "w10d_out_L108_gpu3_b8_inference_samples_w10_backfill_L108_232_generated_prep_w10d_2__holo/"
        "seed-101_sample-0/"
        "w10d_out_L108_gpu3_b8_inference_samples_w10_backfill_L108_232_generated_prep_w10d_2__holo_seed-101_sample-0_model.cif"
    )
    add_b1(
        "q4_rescue", "L108_232_w10d_2", "b1_holo_neut", l232_cif,
        "Lys-Asp", ["A", "73"], ["A", "20"], ["B", "8"], [1], 430, q4_dir,
        "Q4 REOPEN #2 (p3a_ok=True; new fold)",
    )
    add_ti(
        "q4_rescue", "L108_232_w10d_2", l232_cif,
        "Lys-Asp", ["A", "73"], ["A", "20"], ["B", "8"], [3], 425, q4_dir,
        "Q4 REOPEN #2 TI rep3 (reps 1-2 already complete on work)",
    )

    w40_cif = (
        f"{WORK_ROOT}/runs/wave11a_stage1a_v21_2026-12-20/min_bundle/"
        "Y66F_tox5_cN13Q_w11a_40__holo/seed-101_sample-0/"
        "Y66F_tox5_cN13Q_w11a_40__holo_seed-101_sample-0_model.cif"
    )
    add_b1(
        "q4_rescue", "Y66F_tox5_cN13Q_w11a_40", "b1_holo_neut", w40_cif,
        "Lys-Asp", ["A", "53"], ["A", "34"], ["B", "8"], [2, 3], 410, q4_dir,
        "Q4 REOPEN RESERVE (2x10ns B1 reps 2-3)",
    )
    add_ti(
        "q4_rescue", "Y66F_tox5_cN13Q_w11a_40", w40_cif,
        "Lys-Asp", ["A", "53"], ["A", "34"], ["B", "8"], [1, 2, 3], 405, q4_dir,
        "Q4 REOPEN RESERVE TI 3x2ns",
    )

    p59r_cif = (
        f"{WORK_ROOT}/runs/wave11e_stage1a_v21_2026-12-20/min_bundle/"
        "L108_238_w11d_22_P59R/holo/seed-101_sample-0/"
        "L108_238_w11d_22_P59R__holo_s101_seed-101_sample-0_model.cif"
    )
    add_b1(
        "q4_rescue", "L108_238_w11d_22_P59R", "b1_holo_neut", p59r_cif,
        "Lys-Asp", ["A", "23"], ["A", "72"], ["B", "8"], [1], 400, q4_dir,
        "Q4 CONDITIONAL 10ns (Item B buried-His clean: 0 HIS total; Arg59 is 16.463 A from Glu72)",
    )

    return specs


def _verify_paths_on_work(paths: list[str]) -> dict[str, bool]:
    unique_paths = sorted(set(paths))
    py = (
        "import json, pathlib; "
        f"ps = {json.dumps(unique_paths)}; "
        "print(json.dumps({p: pathlib.Path(p).exists() for p in ps}))"
    )
    res = subprocess.run(
        ["ssh", "work", "python3", "-"],
        input=py,
        text=True,
        capture_output=True,
        check=True,
    )
    return json.loads(res.stdout.strip())


def main() -> int:
    ap = argparse.ArgumentParser(description="Stage Block-1 v3.0 MD jobs (dry-run by default).")
    ap.add_argument("--manifest-out", type=Path, default=DEFAULT_MANIFEST_OUT)
    ap.add_argument("--dry-run", action="store_true", help="Verify paths and write manifest only (default behavior when --enqueue is absent).")
    ap.add_argument("--enqueue", action="store_true", help="Write job JSONs to runs/colab_md_queue/pending/ (NOT default).")
    args = ap.parse_args()
    do_enqueue = bool(args.enqueue and not args.dry_run)

    jobs = _build_specs()
    work_paths = [j["work_input_cif"] for j in jobs]
    exists_map = _verify_paths_on_work(work_paths)
    missing = [p for p, ok in exists_map.items() if not ok]

    ctl_ns = sum(j["duration_ns"] for j in jobs if j["group"] == "control_calibration")
    q4_ns = sum(j["duration_ns"] for j in jobs if j["group"] == "q4_rescue")
    gmeta = _gates_meta()

    manifest = {
        "manifest_version": "block1_v3.0",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        **gmeta,
        "mode": "enqueue" if do_enqueue else "dry_run",
        "n_jobs": len(jobs),
        "n_control_jobs": sum(1 for j in jobs if j["group"] == "control_calibration"),
        "n_q4_jobs": sum(1 for j in jobs if j["group"] == "q4_rescue"),
        "total_ns": round(ctl_ns + q4_ns, 1),
        "control_calibration_ns": round(ctl_ns, 1),
        "q4_rescue_ns": round(q4_ns, 1),
        "unique_input_cifs_checked": len(exists_map),
        "missing_input_cifs": missing,
        "all_inputs_exist_on_work": len(missing) == 0,
        "jobs": jobs,
    }

    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    args.manifest_out.write_text(json.dumps(manifest, indent=2) + "\n")

    print(f"Manifest written: {args.manifest_out}")
    print(f"Jobs: {manifest['n_jobs']} (controls={manifest['n_control_jobs']} / {ctl_ns:.1f} ns, q4={manifest['n_q4_jobs']} / {q4_ns:.1f} ns, total={ctl_ns + q4_ns:.1f} ns)")
    print(f"Unique CIFs checked on work: {len(exists_map)} | missing: {len(missing)}")
    if missing:
        for m in missing:
            print(f"  MISSING: {m}")
        return 1

    if do_enqueue:
        QUEUE_PENDING.mkdir(parents=True, exist_ok=True)
        now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        for j in jobs:
            job_doc = {
                **{k: v for k, v in j.items() if k not in ("block", "group", "candidate", "md_mode", "work_input_cif", "note")},
                "attempts": 0,
                "infra_attempts": 0,
                "status": "pending",
                "created_utc": now_utc,
                "history": [],
                **gmeta,
            }
            out_j = QUEUE_PENDING / f"{j['job_id']}.json"
            out_j.write_text(json.dumps(job_doc, indent=2) + "\n")
        print(f"Enqueued {len(jobs)} jobs to {QUEUE_PENDING}")
    else:
        print("DRY-RUN complete: 0 jobs written to pending/ (active Wave-12A GPUs untouched).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
