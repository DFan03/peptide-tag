#!/usr/bin/env python3
"""
AF3-compatible adapter of rescore_apo2x_gbn2_mmgbsa.py.

Runs CPU-only OpenMM ff14SB + GBn2 (0.15 M salt) MM-GBSA rescoring, Rg_ratio
(vs matching AF3 apo1x), and interfacial acidic-clash checks on the top-ranked
(best_iptm / best_ipsae) models of all AF3 apo2x jobs (MSA and single_seq),
plus PROPKA 3.5.1 triad evaluation on af3_apo_snoop and AF3 Axis1 holo models.

Intended to run on `work` CPU ONLY (CUDA_VISIBLE_DEVICES='' platform='CPU').
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from rescore_apo2x_gbn2_mmgbsa import (
    count_interfacial_acidic_clashes,
    heavy_atom_rg_by_chain,
    run_gbn2_mmgbsa_single,
    write_tsv,
)
from run_af3_controls_r2 import build_jobs, load_controls_map


def _f(val: str) -> float:
    try:
        return float(val)
    except (TypeError, ValueError):
        return float("nan")


def _extract_short_id(job_id: str, axis: str) -> str:
    if axis == "Axis1_holo":
        return job_id.removeprefix("af3_holo_")
    if axis == "Axis2_apo":
        return job_id.removeprefix("af3_apo_")
    if axis == "Axis2_apo2x":
        return job_id.removeprefix("af3_apo2x_")
    if axis == "Axis2_apo2x_singleseq":
        return job_id.removeprefix("af3_apo2x_singleseq_")
    return job_id


def _load_summary_by_job(summary_tsv: Path) -> dict[str, list[dict[str, Any]]]:
    by_job: dict[str, list[dict[str, Any]]] = {}
    with summary_tsv.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            parsed = dict(row)
            for col in (
                "ptm",
                "iptm",
                "ipsae",
                "ranking_score",
                "fraction_disordered",
                "mean_plddt",
                "min_pae_inter",
                "d_lys_asx_A",
                "d_glu_asx_A",
                "burgi_dunitz_deg",
            ):
                parsed[col] = _f(row[col])
            by_job.setdefault(row["job_id"], []).append(parsed)
    return by_job


def _worker_af3_apo2x(task: dict[str, Any]) -> dict[str, Any]:
    cif_path = Path(task["cif_path"])
    rg_map = heavy_atom_rg_by_chain(cif_path)
    n_oo, n_sc, min_oo = count_interfacial_acidic_clashes(cif_path, cutoff_A=6.0)
    mmgbsa = run_gbn2_mmgbsa_single(cif_path, cpu_threads=int(task["cpu_threads"]))

    rg_a = rg_map.get("A", float("nan"))
    rg_b = rg_map.get("B", float("nan"))
    valid_rgs = [v for v in (rg_a, rg_b) if math.isfinite(v)]
    rg_apo1x = float(task["rg_apo1x"])
    rg_ratio = (
        max(valid_rgs) / rg_apo1x
        if valid_rgs and math.isfinite(rg_apo1x) and rg_apo1x > 0
        else float("nan")
    )

    e_mono = mmgbsa["e_monomers_kcal"]
    holo_ipsae = float(task["holo_best_ipsae"])
    holo_iptm = float(task["holo_best_iptm"])
    ipsae = float(task["ipsae"])
    iptm = float(task["iptm"])

    return {
        "job_id": task["job_id"],
        "axis": task["axis"],
        "short_id": task["short_id"],
        "control_id": task["control_id"],
        "msa_mode": task["msa_mode"],
        "sample": task["sample"],
        "is_best_iptm": int(task["is_best_iptm"]),
        "is_best_ipsae": int(task["is_best_ipsae"]),
        "is_primary": int(task["is_primary"]),
        "ptm": float(task["ptm"]),
        "iptm": iptm,
        "ipsae": ipsae,
        "ranking_score": float(task["ranking_score"]),
        "mean_plddt": float(task["mean_plddt"]),
        "holo_best_iptm": holo_iptm,
        "holo_best_ipsae": holo_ipsae,
        "iptm_margin": holo_iptm - iptm if math.isfinite(holo_iptm) else float("nan"),
        "ipsae_margin": holo_ipsae - ipsae if math.isfinite(holo_ipsae) else float("nan"),
        "apo1x_sample": task["apo1x_sample"],
        "apo1x_ptm": float(task["apo1x_ptm"]),
        "rg_monomer_A": rg_a,
        "rg_monomer_B": rg_b,
        "rg_apo1x": rg_apo1x,
        "rg_ratio": rg_ratio,
        "n_acidic_oo_lt6A": n_oo,
        "n_acidic_sc_lt6A": n_sc,
        "min_acidic_oo_A": min_oo,
        "e_complex_kcal": mmgbsa["e_complex_kcal"],
        "e_A_kcal": e_mono.get("A", float("nan")),
        "e_B_kcal": e_mono.get("B", float("nan")),
        "dg_bind_gbn2_kcal": mmgbsa["dg_bind_gbn2_kcal"],
        "cif_path": str(cif_path),
    }


def collect_af3_tasks(
    by_job: dict[str, list[dict[str, Any]]], cpu_threads: int
) -> list[dict[str, Any]]:
    apo1x_cache: dict[str, dict[str, Any]] = {}
    holo_cache: dict[str, dict[str, float]] = {}

    for jid, rs in by_job.items():
        axis = rs[0]["axis"]
        short_id = _extract_short_id(jid, axis)
        if axis == "Axis2_apo":
            best_apo = max(
                rs,
                key=lambda r: (
                    r["ranking_score"] if math.isfinite(r["ranking_score"]) else -1.0,
                    r["ptm"] if math.isfinite(r["ptm"]) else -1.0,
                ),
            )
            rg_a = heavy_atom_rg_by_chain(Path(best_apo["cif_path"])).get("A", float("nan"))
            apo1x_cache[short_id] = {
                "sample": best_apo["sample"],
                "ptm": best_apo["ptm"],
                "rg": rg_a,
            }
        elif axis == "Axis1_holo":
            best_ipsae_row = max(
                rs,
                key=lambda r: (
                    r["ipsae"] if math.isfinite(r["ipsae"]) else -1.0,
                    r["iptm"] if math.isfinite(r["iptm"]) else -1.0,
                ),
            )
            best_iptm_row = max(
                rs,
                key=lambda r: (
                    r["iptm"] if math.isfinite(r["iptm"]) else -1.0,
                    r["ipsae"] if math.isfinite(r["ipsae"]) else -1.0,
                ),
            )
            holo_cache[short_id] = {
                "holo_best_ipsae": best_ipsae_row["ipsae"],
                "holo_best_iptm": best_iptm_row["iptm"],
            }

    tasks: list[dict[str, Any]] = []
    for jid, rs in sorted(by_job.items()):
        axis = rs[0]["axis"]
        if axis not in ("Axis2_apo2x", "Axis2_apo2x_singleseq"):
            continue
        short_id = _extract_short_id(jid, axis)
        best_iptm = max(
            rs,
            key=lambda r: (
                r["iptm"] if math.isfinite(r["iptm"]) else -1.0,
                r["ipsae"] if math.isfinite(r["ipsae"]) else -1.0,
                r["ranking_score"] if math.isfinite(r["ranking_score"]) else -1.0,
            ),
        )
        best_ipsae = max(
            rs,
            key=lambda r: (
                r["ipsae"] if math.isfinite(r["ipsae"]) else -1.0,
                r["iptm"] if math.isfinite(r["iptm"]) else -1.0,
                r["ranking_score"] if math.isfinite(r["ranking_score"]) else -1.0,
            ),
        )

        # If best_ipsae has ipsae > 0, use best_ipsae as primary; else best_iptm.
        primary_sample = (
            best_ipsae["sample"] if best_ipsae["ipsae"] > 0.0 else best_iptm["sample"]
        )

        selected: dict[str, dict[str, Any]] = {}
        for r in (best_iptm, best_ipsae):
            selected[r["sample"]] = r

        apo1x_info = apo1x_cache.get(short_id, {})
        holo_info = holo_cache.get(short_id, {})

        for sample, r in selected.items():
            tasks.append(
                {
                    "job_id": jid,
                    "axis": axis,
                    "short_id": short_id,
                    "control_id": r["control_id"],
                    "msa_mode": r["msa_mode"],
                    "sample": sample,
                    "is_best_iptm": sample == best_iptm["sample"],
                    "is_best_ipsae": sample == best_ipsae["sample"],
                    "is_primary": sample == primary_sample,
                    "ptm": r["ptm"],
                    "iptm": r["iptm"],
                    "ipsae": r["ipsae"],
                    "ranking_score": r["ranking_score"],
                    "mean_plddt": r["mean_plddt"],
                    "holo_best_iptm": holo_info.get("holo_best_iptm", float("nan")),
                    "holo_best_ipsae": holo_info.get("holo_best_ipsae", float("nan")),
                    "apo1x_sample": apo1x_info.get("sample", "NA"),
                    "apo1x_ptm": apo1x_info.get("ptm", float("nan")),
                    "rg_apo1x": apo1x_info.get("rg", float("nan")),
                    "cif_path": r["cif_path"],
                    "cpu_threads": cpu_threads,
                }
            )
    return tasks


def run_propka_af3(
    by_job: dict[str, list[dict[str, Any]]],
    controls_json: Path,
    propka_python: Path,
    out_tsv: Path,
) -> list[dict[str, Any]]:
    """Run PROPKA 3.5.1 on af3_apo_snoop and top-ranked Axis1_holo AF3 models."""
    controls_map = load_controls_map(controls_json)
    jobs = build_jobs(controls_map)
    job_meta = {j["job_id"]: j for j in jobs}

    targets: list[dict[str, Any]] = []
    if "af3_apo_snoop" in by_job:
        top_snoop = max(
            by_job["af3_apo_snoop"],
            key=lambda r: (r["ranking_score"], r["ptm"]),
        )
        targets.append(
            {
                "job_id": "af3_apo_snoop",
                "sample": top_snoop["sample"],
                "cif_path": top_snoop["cif_path"],
                "lys": None,
                "glu": ("A", 59),
                "asx": ("A", 107),
            }
        )

    for jid, rs in sorted(by_job.items()):
        if rs[0]["axis"] != "Axis1_holo":
            continue
        top_h = max(
            rs,
            key=lambda r: (
                r["ipsae"] if math.isfinite(r["ipsae"]) else -1.0,
                r["iptm"] if math.isfinite(r["iptm"]) else -1.0,
            ),
        )
        jm = job_meta[jid]
        targets.append(
            {
                "job_id": jid,
                "sample": top_h["sample"],
                "cif_path": top_h["cif_path"],
                "lys": jm["lys"],
                "glu": jm["glu"],
                "asx": jm["asx"],
            }
        )

    inline_py = r"""
import json, sys, tempfile
from Bio.PDB import MMCIFParser, PDBIO
import propka.run as pk

targets = json.loads(sys.argv[1])
parser = MMCIFParser(QUIET=True)
io = PDBIO()
out = []
for t in targets:
    st = parser.get_structure(t["job_id"], t["cif_path"])
    with tempfile.NamedTemporaryFile(suffix=".pdb") as tf:
        io.set_structure(st)
        io.save(tf.name)
        mol = pk.single(tf.name, optargs=["-q"], write_pka=False)
    groups = mol.conformations["AVR"].groups
    by_cr = {(g.atom.chain_id, int(g.atom.res_num)): g for g in groups}

    def _info(cr):
        if cr is None:
            return ("NA", float("nan"), float("nan"), float("nan"), float("nan"))
        g = by_cr.get((cr[0], int(cr[1])))
        if g is None:
            return (f"{cr[0]}:{cr[1]}(non-titr)", float("nan"), float("nan"), float("nan"), float("nan"))
        return (
            f"{cr[0]}:{cr[1]}({g.atom.res_name.strip()})",
            round(float(g.pka_value), 3),
            round(float(g.model_pka), 2),
            round(float(g.pka_value - g.model_pka), 3),
            round(float(g.buried), 3),
        )

    k_id, k_pka, k_mod, k_sh, k_bur = _info(t["lys"])
    e_id, e_pka, e_mod, e_sh, e_bur = _info(t["glu"])
    a_id, a_pka, a_mod, a_sh, a_bur = _info(t["asx"])
    out.append({
        "job_id": t["job_id"],
        "sample": t["sample"],
        "lys_id": k_id, "lys_pKa": k_pka, "lys_shift": k_sh, "lys_buried": k_bur,
        "glu_id": e_id, "glu_pKa": e_pka, "glu_shift": e_sh, "glu_buried": e_bur,
        "asx_id": a_id, "asx_pKa": a_pka, "asx_shift": a_sh, "asx_buried": a_bur,
    })
print(json.dumps(out))
"""
    res = subprocess.run(
        [str(propka_python), "-c", inline_py, json.dumps(targets)],
        check=True,
        capture_output=True,
        text=True,
    )
    rows = json.loads(res.stdout.strip())
    write_tsv(out_tsv, rows)
    return rows


def main() -> int:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--summary-tsv",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/r2_af3/summary_af3_r2.tsv"),
    )
    ap.add_argument(
        "--controls-json",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json"),
    )
    ap.add_argument(
        "--propka-python",
        type=Path,
        default=Path("<DATA_ROOT>/miniforge3/envs/qm_dft/bin/python"),
    )
    ap.add_argument(
        "--out-mmgbsa-tsv",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/r2_af3/af3_apo2x_gbn2_summary.tsv"),
    )
    ap.add_argument(
        "--out-propka-tsv",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/r2_af3/af3_propka_summary.tsv"),
    )
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--cpu-threads", type=int, default=4)
    ap.add_argument("--skip-propka", action="store_true")
    args = ap.parse_args()

    by_job = _load_summary_by_job(args.summary_tsv)
    tasks = collect_af3_tasks(by_job, cpu_threads=args.cpu_threads)
    print(
        f"Collected {len(tasks)} top-ranked AF3 apo2x models to rescore on CPU "
        f"({args.workers} workers x {args.cpu_threads} threads)",
        flush=True,
    )

    rows: list[dict[str, Any]] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(_worker_af3_apo2x, tasks):
            rows.append(row)

    rows.sort(key=lambda r: (r["axis"], r["job_id"], -r["is_primary"], r["sample"]))
    write_tsv(args.out_mmgbsa_tsv, rows)
    print(f"Wrote AF3 apo2x GBn2 summary ({len(rows)} rows) -> {args.out_mmgbsa_tsv}", flush=True)

    if not args.skip_propka:
        pka_rows = run_propka_af3(
            by_job, args.controls_json, args.propka_python, args.out_propka_tsv
        )
        print(f"Wrote AF3 PROPKA summary ({len(pka_rows)} rows) -> {args.out_propka_tsv}", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
