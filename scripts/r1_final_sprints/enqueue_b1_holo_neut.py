#!/usr/bin/env python3
"""Build (and optionally enqueue) P3 20 ns neutral-triad b1_holo_neut MD jobs."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

DEFAULT_QUEUE_DIR = Path("<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue")
DEFAULT_WORK_SYNC_DIR = "<DATA_ROOT>/peptide_tag/runs/b1_holo_neut_2026-12-17"

P3_TARGETS: list[dict[str, Any]] = [
    {
        "name": "ctl_spy003",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/c1_parity_ctl_spy003__ti_2ns_rep1.cif",
        "chemistry": "Lys-Asp",
        "lys": ["A", "34"],
        "asx": ["B", "10"],
        "glu": ["A", "80"],
        "glu_var": "GLH",
    },
    {
        "name": "ctl_dog",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/c1_parity_ctl_dog__ti_2ns_rep1.cif",
        "chemistry": "Lys-Asn",
        "lys": ["A", "12"],
        "asx": ["B", "17"],
        "glu": ["A", "73"],
        "glu_var": "GLH",
    },
    {
        "name": "ctl_snoopjr_dogc_bad",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/b1_holo_neut_ctl_snoopjr_dogc_bad.cif",
        "chemistry": "Lys-Asn",
        "lys": ["A", "12"],
        "asx": None,
        "glu": ["A", "73"],
        "glu_var": "GLH",
    },
    {
        "name": "bb08_res3",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/c1_parity_bb08_res3__ti_2ns_rep1.cif",
        "chemistry": "Lys-Asp",
        "lys": ["A", "95"],
        "asx": ["B", "13"],
        "glu": ["A", "87"],
        "glu_var": "GLH",
    },
    {
        "name": "bb08_az21",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/c1_parity_bb08_az21__ti_2ns_rep1.cif",
        "chemistry": "Lys-Asp",
        "lys": ["A", "95"],
        "asx": ["B", "13"],
        "glu": ["A", "87"],
        "glu_var": "GLH",
    },
    {
        "name": "A0A9X2H4H0_402",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/b1_holo_neut_A0A9X2H4H0_402.cif",
        "chemistry": "Lys-Asp",
        "lys": ["A", "5"],
        "asx": ["B", "10"],
        "glu": ["A", "64"],
        "glu_var": "GLH",
    },
    {
        "name": "A0A9X2H4H0_402_Tsteer2",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/A0A9X2H4H0_402_Tsteer2/A0A9X2H4H0_402_Tsteer2_seed1_holo.cif",
        "chemistry": "Lys-Asp",
        "lys": ["A", "5"],
        "asx": ["B", "10"],
        "glu": ["A", "64"],
        "glu_var": "GLH",
    },
    {
        "name": "w8_L104_48_s5_Y66F",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/w8_L104_48_s5_Y66F/w8_L104_48_s5_Y66F_seed1_holo.cif",
        "chemistry": "Lys-Asp",
        "lys": ["A", "53"],
        "asx": ["B", "8"],
        "glu": ["A", "34"],
        "glu_var": "GLH",
    },
    {
        "name": "w7_L98_310x_1_s4",
        "cif": "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/w7_L98_310x_1_s4/w7_L98_310x_1_s4_seed1_holo.cif",
        "chemistry": "Lys-Asp",
        "lys": ["A", "48"],
        "asx": ["B", "8"],
        "glu": ["A", "87"],
        "glu_var": "GLH",
    },
]


def build_b1_holo_neut_jobs(
    *,
    queue_dir: Path = DEFAULT_QUEUE_DIR,
    work_sync_dir: str = DEFAULT_WORK_SYNC_DIR,
    priority_score: int = 320,
    duration_ns: float = 20.0,
) -> list[dict[str, Any]]:
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    jobs: list[dict[str, Any]] = []
    for t in P3_TARGETS:
        name = t["name"]
        sys_name = f"b1_holo_neut_{name}"
        jid = f"p3_{sys_name}_rep1"
        jobs.append({
            "job_id": jid,
            "job_type": "stage2_3_md",
            "priority": "normal",
            "priority_score": int(priority_score),
            "output_dir": str(queue_dir / "stage" / f"{jid}_out"),
            "gpu_waterfall": ["G4", "A100", "L4"],
            "sys_name": sys_name,
            "input_cif": t["cif"],
            "spec_override": {
                "mode": "b1_holo_neut",
                "chemistry": t["chemistry"],
                "variant": "HOLO_NEUT_ASP_4H" if t["chemistry"] == "Lys-Asp" else "HOLO_NEUT_ASN_5H",
                "default_ns": float(duration_ns),
                "default_temp_K": 310.0,
                "lys": t["lys"],
                "asx": t["asx"],
                "glu": t["glu"],
                "glu_var": t["glu_var"],
            },
            "replicate": 1,
            "temp_k": 310.0,
            "duration_ns": float(duration_ns),
            "dt_fs": 2.0,
            "eq_dt_fs": 1.0,
            "hmr_amu": None,
            "box_shape": "dodecahedron",
            "eq_preset": "standard",
            "direct_step": True,
            "ho_sigma_nm": 0.04,
            "attempts": 0,
            "max_retries": 3,
            "infra_attempts": 0,
            "max_infra_attempts": 10,
            "status": "pending",
            "created_utc": now_utc,
            "history": [],
            "work_sync_dir": work_sync_dir,
            "work_sync_host": "work",
            "claim_ssh_host": "work",
            "claim_dir": work_sync_dir,
            "claim_run_tag": f"{sys_name}_rep1",
        })
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    ap.add_argument("--manifest-out", type=Path, default=Path("runs/b1_holo_neut_p3_manifest.json"))
    ap.add_argument("--enqueue", action="store_true", help="Write pending/*.json into queue_dir.")
    ap.add_argument("--duration-ns", type=float, default=20.0, help="Simulation duration in ns (10.0 or 20.0, default: 20.0).")
    args = ap.parse_args()

    jobs = build_b1_holo_neut_jobs(queue_dir=args.queue_dir, duration_ns=args.duration_ns)
    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    args.manifest_out.write_text(json.dumps(jobs, indent=2) + "\n", encoding="utf-8")
    if args.enqueue:
        pend_dir = args.queue_dir / "pending"
        pend_dir.mkdir(parents=True, exist_ok=True)
        for j in jobs:
            p = pend_dir / f"{j['job_id']}.json"
            if not p.exists():
                p.write_text(json.dumps(j, indent=2) + "\n", encoding="utf-8")
    print(f"Built {len(jobs)} b1_holo_neut P3 jobs -> {args.manifest_out} (enqueue={args.enqueue})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
