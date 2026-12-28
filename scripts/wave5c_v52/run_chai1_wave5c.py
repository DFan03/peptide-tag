#!/usr/bin/env python3
"""Wave-5C Step 3: Orthogonal Chai-1 Cross-Check (apo1x, holo, apo2x ONLY; loop constructs BANNED per BCO-1)."""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional

# BCO-1: Mandatory offline weights & HF cache BEFORE importing chai_lab / transformers
os.environ["CHAI_DOWNLOADS_DIR"] = "<DATA_ROOT>/pd/weights/chai1"
os.environ["HF_HOME"] = "<DATA_ROOT>/hf_cache"
os.environ["HF_HUB_OFFLINE"] = "1"
os.environ["TRANSFORMERS_OFFLINE"] = "1"
os.environ.setdefault("DISABLE_PANDERA_IMPORT_WARNING", "True")

import numpy as np  # noqa: E402

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_af3_controls_r2 import parse_mmcif_chains  # noqa: E402
from run_chai1_controls_r2 import run_chai1_job, write_summary_tsv  # noqa: E402


def _extract_ca_pure(chains: Dict[str, List[Dict[str, Any]]], chain_id: str) -> np.ndarray:
    if chain_id not in chains:
        return np.zeros((0, 3), dtype=float)
    pts = [r["atoms"]["CA"][0] for r in chains[chain_id] if "CA" in r["atoms"]]
    return np.asarray(pts, dtype=float) if pts else np.zeros((0, 3), dtype=float)


def _kabsch_rmsd_pure(p: np.ndarray, q: np.ndarray) -> float:
    if len(p) == 0 or len(p) != len(q):
        return float("nan")
    pc = p - p.mean(axis=0)
    qc = q - q.mean(axis=0)
    u, _, vt = np.linalg.svd(pc.T @ qc)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    return float(np.sqrt(np.mean(np.sum((pc @ r.T - qc) ** 2, axis=1))))


def _load_triad_for_chai(rec: Dict[str, Any]) -> Dict[str, Any]:
    meta: Dict[str, Any] = {}
    if rec.get("meta_json") and Path(rec["meta_json"]).exists():
        meta = json.loads(Path(rec["meta_json"]).read_text())
    chem = str(rec.get("chemistry") or meta.get("chemistry") or "NONE")
    if chem == "NONE":
        return {"lys": None, "glu": None, "asx": None}
    triad_c = [int(x) for x in (meta.get("triad_catcher_res") or rec["triad_catcher_res"])]
    cat_tag_r = int(meta.get("cat_tag_res") or rec["cat_tag_res"])
    if chem == "MC_4H_std":
        return {"lys": ("A", triad_c[0]), "glu": ("A", triad_c[1]), "asx": ("B", cat_tag_r)}
    return {"asx": ("A", triad_c[0]), "glu": ("A", triad_c[1]), "lys": ("B", cat_tag_r)}


def build_chai1_wave5c_jobs(panel: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Build strictly apo1x, holo, apo2x Chai-1 jobs (ZERO loop/chimeric constructs per BCO-1)."""
    jobs: List[Dict[str, Any]] = []
    for rec in panel:
        did = str(rec["design_id"])
        c_seq = str(rec["catcher_seq"])
        t_seq = str(rec["tag_seq"])
        chem = str(rec.get("chemistry", "NONE"))
        triad = _load_triad_for_chai(rec)

        jobs.append({
            "job_id": f"{did}__apo1x",
            "design_id": did,
            "eval_mode": "apo1x",
            "axis": "Axis2_apo",
            "control_id": did,
            "chemistry": chem,
            "chains": [("A", c_seq)],
            "lys": None, "glu": None, "asx": None,
            "host": None, "insert_range_b": None,
        })
        jobs.append({
            "job_id": f"{did}__holo",
            "design_id": did,
            "eval_mode": "holo",
            "axis": "Axis1_holo",
            "control_id": did,
            "chemistry": chem,
            "chains": [("A", c_seq), ("B", t_seq)],
            "lys": triad["lys"], "glu": triad["glu"], "asx": triad["asx"],
            "host": None, "insert_range_b": None,
        })
        jobs.append({
            "job_id": f"{did}__apo2x",
            "design_id": did,
            "eval_mode": "apo2x",
            "axis": "Axis2_apo2x",
            "control_id": did,
            "chemistry": chem,
            "chains": [("A", c_seq), ("B", c_seq)],
            "lys": None, "glu": None, "asx": None,
            "host": None, "insert_range_b": None,
        })
    for j in jobs:
        assert j["eval_mode"] in ("apo1x", "holo", "apo2x") and j["host"] is None
    return jobs


def run_chai1_wave5c(
    arm1_manifest: Path,
    arm1_design_tsv: Optional[Path],
    out_root: Path,
    num_samples: int = 5,
    seed: int = 101,
    device: str = "cuda:0",
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    panel = json.loads(arm1_manifest.read_text())
    jobs = build_chai1_wave5c_jobs(panel)

    af3_best_holo: Dict[str, str] = {}
    if arm1_design_tsv is not None and arm1_design_tsv.exists():
        with arm1_design_tsv.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("best_holo_cif"):
                    af3_best_holo[r["design_id"]] = r["best_holo_cif"]

    ref_cache: Dict[str, Any] = {}
    all_rows: List[Dict[str, Any]] = []
    for idx, job in enumerate(jobs, 1):
        print(f"[Chai-1 {idx}/{len(jobs)}] Running {job['job_id']}...", flush=True)
        rows = run_chai1_job(
            job,
            out_root,
            pdb_cache=out_root / "pdb_cache",
            ref_cache=ref_cache,
            num_samples=num_samples,
            seed=seed,
            device=device,
        )
        for r in rows:
            r["design_id"] = job["design_id"]
            r["eval_mode"] = job["eval_mode"]
        all_rows.extend(rows)

    write_summary_tsv(all_rows, out_root / "summary_chai1_wave5c.tsv")

    by_dm: Dict[tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in all_rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    design_rows: List[Dict[str, Any]] = []
    for rec in panel:
        did = str(rec["design_id"])
        apo1_l = by_dm.get((did, "apo1x"), [])
        holo_l = by_dm.get((did, "holo"), [])
        apo2_l = by_dm.get((did, "apo2x"), [])

        best_holo = max(holo_l, key=lambda r: float(r["aggregate_score"])) if holo_l else None
        holo_vs_af3_rmsd = float("nan")
        af3_cif = af3_best_holo.get(did, "")
        if best_holo and af3_cif and Path(af3_cif).exists() and Path(best_holo["cif_path"]).exists():
            ch_c = parse_mmcif_chains(Path(best_holo["cif_path"]))
            ch_a = parse_mmcif_chains(Path(af3_cif))
            pts_c = np.vstack([_extract_ca_pure(ch_c, "A"), _extract_ca_pure(ch_c, "B")])
            pts_a = np.vstack([_extract_ca_pure(ch_a, "A"), _extract_ca_pure(ch_a, "B")])
            holo_vs_af3_rmsd = _kabsch_rmsd_pure(pts_c, pts_a)

        holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
        apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
        apo2_max_ip = max([float(r["ipsae"]) for r in apo2_l], default=99.0)
        apo2_max_iptm = max([float(r["iptm"]) for r in apo2_l], default=99.0)
        dka_vals = [float(r["d_lys_asx_A"]) for r in holo_l if math.isfinite(float(r["d_lys_asx_A"]))]
        bd_vals = [float(r["burgi_dunitz_deg"]) for r in holo_l if math.isfinite(float(r["burgi_dunitz_deg"]))]

        chai_agree = bool(
            (math.isnan(holo_vs_af3_rmsd) or holo_vs_af3_rmsd < 2.0)
            and apo2_max_ip <= 0.30
            and apo2_max_iptm <= 0.30
        )

        design_rows.append({
            "design_id": did,
            "chai1_apo1x_med_ptm": round(apo1_med_ptm, 4),
            "chai1_holo_max_ipsae": round(holo_max_ip, 4),
            "chai1_holo_max_iptm": round(max([float(r["iptm"]) for r in holo_l], default=0.0), 4),
            "chai1_holo_min_d_ka_A": round(min(dka_vals), 3) if dka_vals else float("nan"),
            "chai1_holo_med_bd_deg": round(statistics.median(bd_vals), 2) if bd_vals else float("nan"),
            "chai1_holo_vs_af3_ca_rmsd_A": round(holo_vs_af3_rmsd, 3) if math.isfinite(holo_vs_af3_rmsd) else float("nan"),
            "chai1_apo2x_max_ipsae": round(apo2_max_ip, 4),
            "chai1_apo2x_max_iptm": round(apo2_max_iptm, 4),
            "chai1_orthogonal_agree": int(chai_agree),
            "chai1_best_holo_cif": str(best_holo["cif_path"]) if best_holo else "",
        })

    out_tsv = out_root / "summary_chai1_design_level.tsv"
    if design_rows:
        cols = list(design_rows[0].keys())
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            for r in design_rows:
                w.writerow({k: ("nan" if isinstance(v, float) and math.isnan(v) else v) for k, v in r.items()})

    (out_root / ".done_wave5c_chai1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"designs={len(design_rows)} jobs={len(jobs)} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Wave-5C Chai-1 COMPLETE] {len(design_rows)} designs ({len(jobs)} jobs) in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm1-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/arm1_manifest.json"))
    ap.add_argument("--arm1-design-tsv", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/summary_arm1_design_level.tsv"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52/chai1"))
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--seed", type=int, default=101)
    ap.add_argument("--device", type=str, default="cuda:0")
    args = ap.parse_args()
    return run_chai1_wave5c(
        args.arm1_manifest,
        args.arm1_design_tsv,
        args.out_root,
        num_samples=args.num_samples,
        seed=args.seed,
        device=args.device,
    )


if __name__ == "__main__":
    raise SystemExit(main())
