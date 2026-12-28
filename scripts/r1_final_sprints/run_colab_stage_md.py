#!/usr/bin/env python3
"""Colab remote runner for Stage-2 / Stage-3 MD via patched `run_cloud_md_r2.run_system`."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from run_cloud_md_r2 import run_system  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description="Run Stage-2/Stage-3 MD job on Colab via run_cloud_md_r2.")
    ap.add_argument("--job-json", required=True)
    ap.add_argument("--inputs-dir", required=True)
    ap.add_argument("--params-dir", required=True)
    ap.add_argument("--pdb-cache", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--gpu-index", type=int, default=0)
    args = ap.parse_args()

    job = json.loads(Path(args.job_json).read_text(encoding="utf-8"))
    inputs_dir = Path(args.inputs_dir)
    spec_override = dict(job["spec_override"])
    if job.get("input_cif"):
        spec_override["source"] = f"CIF_{inputs_dir / Path(job['input_cif']).name}"

    run_system(
        str(job["sys_name"]),
        Path(args.outdir),
        pdb_cache=Path(args.pdb_cache),
        model_roots=[inputs_dir],
        params_dir=Path(args.params_dir),
        gpu_index=int(args.gpu_index),
        replicate=int(job["replicate"]),
        duration_ns=float(job["duration_ns"]),
        temp_k=float(job["temp_k"]),
        dt_fs=float(job["dt_fs"]),
        eq_dt_fs=float(job.get("eq_dt_fs", 1.0)),
        platform_name="CUDA",
        spec_override=spec_override,
        box_shape=str(job.get("box_shape", "dodecahedron")),
        hmr_amu=job.get("hmr_amu", None),
        eq_preset=str(job.get("eq_preset", "standard")),
        direct_step=bool(job.get("direct_step", True)),
        ho_sigma_nm=float(job.get("ho_sigma_nm", 0.1400)),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
