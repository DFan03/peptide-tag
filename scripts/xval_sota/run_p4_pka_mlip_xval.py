#!/usr/bin/env python3
"""
Pillar 4 SOTA Cross-Validation Runner (Stage 4.0 Competence Gate + Stage 4.1 PROPKA3 / pKAI / pKAI+).

Runs strictly on `work` CPUs (ProcessPoolExecutor <= 40 workers):
  - Stage 4.0: Triad chemical competence (K, D/N, E/D) + d_NZ_CG <= 5.5 A
  - Stage 4.1: PROPKA 3.5.1 + pKAI + pKAI+ across all N=5 AF3 seeds
  - Computes coupled plain-PBS dG_pKa_act at pH 5.5, 7.4, 8.0, max_PBS [5.5-8.0], and pKa_gap
  - Computes BOTH raw scores and Stage-4.0-gated scores (penalty = 99.0 kcal/mol if chemically incompetent or uncomplexed)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import Bio.PDB
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
TORCH_PY = "<DATA_ROOT>/miniforge3/envs/torch/bin/python"
TORCH_DEPS = "<DATA_ROOT>/peptide_tag/_sota_pydeps_torch"
KT_LN10 = 1.364  # kcal/mol at 298-300 K


def _cif_to_clean_pdb_and_geom(
    cif_path: str,
    out_pdb: Path,
    lys_chain: str, lys_idx: int,
    asx_chain: str, asx_idx: int,
    glu_chain: str, glu_idx: int,
) -> dict[str, Any]:
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("x", cif_path)
    model = struct[0]
    io = Bio.PDB.PDBIO()
    io.set_structure(model)
    io.save(str(out_pdb))

    def _res_info(ch: str, idx: int) -> tuple[str, dict[str, np.ndarray]]:
        if ch not in model or int(idx) not in model[ch]:
            return "UNK", {}
        res = model[ch][int(idx)]
        atoms = {a.get_name().strip(): np.asarray(a.get_coord(), dtype=float) for a in res}
        return res.get_resname().strip().upper(), atoms

    rn_k, ak = _res_info(lys_chain, lys_idx)
    rn_a, aa = _res_info(asx_chain, asx_idx)
    rn_e, ae = _res_info(glu_chain, glu_idx)

    d_nz_cg = float("nan")
    d_cat_acid = float("nan")
    d_acid_nz = float("nan")
    bd_deg = float("nan")

    if "NZ" in ak and "CG" in aa:
        d_nz_cg = float(np.linalg.norm(ak["NZ"] - aa["CG"]))
        if "OD1" in aa:
            v1 = ak["NZ"] - aa["CG"]
            v2 = aa["OD1"] - aa["CG"]
            n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
            if n1 > 1e-8 and n2 > 1e-8:
                bd_deg = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))))

    e_pts = [ae[k] for k in ("OE1", "OE2", "OD1", "OD2") if k in ae]
    a_pts = [aa[k] for k in ("OD1", "OD2", "ND2") if k in aa]
    if e_pts and "NZ" in ak:
        d_acid_nz = min(float(np.linalg.norm(ep - ak["NZ"])) for ep in e_pts)
    if e_pts and a_pts:
        d_cat_acid = min(float(np.linalg.norm(ep - ap)) for ep in e_pts for ap in a_pts)

    cat_competent = int(rn_k == "LYS" and rn_a in ("ASP", "ASN") and rn_e in ("GLU", "ASP"))
    return {
        "rn_k": rn_k, "rn_a": rn_a, "rn_e": rn_e,
        "cat_competent": cat_competent,
        "d_nz_cg_A": d_nz_cg,
        "d_cat_acid_A": d_cat_acid,
        "d_acid_nz_A": d_acid_nz,
        "burgi_dunitz_deg": bd_deg,
    }


def _run_propka_on_pdb(pdb_path: Path) -> dict[tuple[str, int], float]:
    import propka.run as prun
    mol = prun.single(str(pdb_path), optargs=["--quiet"], write_pka=False)
    out: dict[tuple[str, int], float] = {}
    conf = mol.conformations["AVR"]
    for g in conf.groups:
        rn = g.residue_type.strip().upper()
        if rn in ("ASP", "GLU", "LYS", "HIS", "ARG", "TYR", "CYS"):
            ch = str(g.atom.chain_id).strip() or "A"
            rnum = int(g.atom.res_num)
            out[(ch, rnum)] = float(g.pka_value)
    return out


def _coupled_dg(pka_lys: float, pka_acid: float, ph: float) -> float:
    if not (math.isfinite(pka_lys) and math.isfinite(pka_acid)):
        return float("nan")
    return KT_LN10 * (max(0.0, pka_lys - ph) + max(0.0, ph - pka_acid))


def _worker_propka_and_prep(task: dict[str, Any]) -> dict[str, Any]:
    t0 = time.time()
    pdb_path = Path(task["pdb_path"])
    pdb_path.parent.mkdir(parents=True, exist_ok=True)
    geom = _cif_to_clean_pdb_and_geom(
        task["cif_path"], pdb_path,
        task["lys_chain"], task["lys_idx"],
        task["asx_chain"], task["asx_idx"],
        task["glu_chain"], task["glu_idx"],
    )
    pk_map = _run_propka_on_pdb(pdb_path)
    k_key = (task["lys_chain"], int(task["lys_idx"]))
    a_key = (task["asx_chain"], int(task["asx_idx"]))
    e_key = (task["glu_chain"], int(task["glu_idx"]))
    pk_k = pk_map.get(k_key, float("nan"))
    pk_e = pk_map.get(e_key, float("nan"))
    pk_a = pk_map.get(a_key, float("nan"))
    dt = time.time() - t0
    return {
        **task,
        **geom,
        "propka_pka_lys": pk_k,
        "propka_pka_acid": pk_e,
        "propka_pka_asx": pk_a,
        "propka_rt_s": dt,
    }


def _batch_run_pkai(tasks: list[dict[str, Any]], workers: int = 16) -> dict[str, dict[str, Any]]:
    """Run pKAI and pKAI+ in torch env via a single batch subprocess."""
    job_json = Path(tempfile.mkdtemp(dir="<DATA_ROOT>/tmp")) / "pkai_jobs.json"
    out_json = job_json.with_name("pkai_out.json")
    job_json.write_text(json.dumps(tasks))

    script = """
import json, sys, time
from concurrent.futures import ThreadPoolExecutor
from pkai.pKAI import pKAI

jobs = json.loads(open(sys.argv[1]).read())
results = {}
for j in jobs:
    pdb = j["pdb_path"]
    rec = {}
    for mname, prefix in [("pKAI", "pkai"), ("pKAI+", "pkai_plus")]:
        t0 = time.time()
        pks = pKAI(pdb, model_name=mname, device="cpu", threads=1)
        dt = time.time() - t0
        # pks entries: tuple/list like (chain, resnum, resname, pka) or similar
        pmap = {}
        for item in pks:
            ch = str(item[0]).strip() or "A"
            rn = int(item[1])
            val = float(item[3])
            pmap[f"{ch}:{rn}"] = val
        k_key = f"{j['lys_chain']}:{j['lys_idx']}"
        e_key = f"{j['glu_chain']}:{j['glu_idx']}"
        a_key = f"{j['asx_chain']}:{j['asx_idx']}"
        rec[f"{prefix}_pka_lys"] = pmap.get(k_key, float("nan"))
        rec[f"{prefix}_pka_acid"] = pmap.get(e_key, float("nan"))
        rec[f"{prefix}_pka_asx"] = pmap.get(a_key, float("nan"))
        rec[f"{prefix}_rt_s"] = dt
    results[j["model_uid"]] = rec
open(sys.argv[2], "w").write(json.dumps(results))
"""
    # Split into chunks across subprocesses for speed (each ~0.4s)
    chunk_size = max(1, math.ceil(len(tasks) / min(workers, max(1, len(tasks)))))
    chunks = [tasks[i : i + chunk_size] for i in range(0, len(tasks), chunk_size)]
    env = dict(os.environ)
    env["PYTHONPATH"] = TORCH_DEPS
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    def _run_chunk(idx: int, chunk: list[dict[str, Any]]) -> dict[str, Any]:
        c_in = job_json.with_name(f"pkai_in_{idx}.json")
        c_out = job_json.with_name(f"pkai_out_{idx}.json")
        c_in.write_text(json.dumps(chunk))
        subprocess.run([TORCH_PY, "-c", script, str(c_in), str(c_out)], env=env, check=True)
        return json.loads(c_out.read_text())

    merged: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=len(chunks)) as ex:
        futs = [ex.submit(_run_chunk, i, ch) for i, ch in enumerate(chunks)]
        for f in as_completed(futs):
            merged.update(f.result())
    return merged


def _enrich_pka_metrics(row: dict[str, Any], prefix: str) -> None:
    pk_k = float(row.get(f"{prefix}_pka_lys", float("nan")))
    pk_e = float(row.get(f"{prefix}_pka_acid", float("nan")))
    dg55 = _coupled_dg(pk_k, pk_e, 5.5)
    dg74 = _coupled_dg(pk_k, pk_e, 7.4)
    dg80 = _coupled_dg(pk_k, pk_e, 8.0)
    vals = [v for v in (dg55, dg74, dg80) if math.isfinite(v)]
    dg_max = max(vals) if vals else float("nan")
    gap = pk_k - pk_e if (math.isfinite(pk_k) and math.isfinite(pk_e)) else float("nan")

    row[f"{prefix}_dG_pH55"] = dg55
    row[f"{prefix}_dG_pH74"] = dg74
    row[f"{prefix}_dG_PBS_max"] = dg_max
    row[f"{prefix}_pKa_gap"] = gap

    comp_ok = (row["cat_competent"] == 1)
    geom_ok = (math.isfinite(row["d_nz_cg_A"]) and row["d_nz_cg_A"] <= 5.5)
    gated_74 = dg74 if (comp_ok and geom_ok and math.isfinite(dg74)) else 99.0
    gated_max = dg_max if (comp_ok and geom_ok and math.isfinite(dg_max)) else 99.0
    row[f"{prefix}_dG_pH74_gated"] = gated_74
    row[f"{prefix}_dG_PBS_max_gated"] = gated_max


def _nanmean(vals: list[float]) -> float:
    clean = [v for v in vals if v is not None and math.isfinite(v)]
    return float(np.mean(clean)) if clean else float("nan")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=REPO_ROOT / "results" / "xval_sota" / "master_benchmark_manifest.json")
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "results" / "xval_sota")
    ap.add_argument("--workers", type=int, default=32)
    args = ap.parse_args()

    manifest = json.loads(args.manifest.read_text())
    work_tmp = Path("<DATA_ROOT>/tmp/p4_xval_pdbs")
    work_tmp.mkdir(parents=True, exist_ok=True)

    tasks: list[dict[str, Any]] = []
    for entry in manifest:
        for si, cif in enumerate(entry["cif_paths"]):
            uid = f"{entry['control_id']}__seed{si}"
            tasks.append({
                "model_uid": uid,
                "dataset": entry["dataset"],
                "control_id": entry["control_id"],
                "short_id": entry["short_id"],
                "seed_idx": si,
                "cif_path": cif,
                "pdb_path": str(work_tmp / f"{uid}.pdb"),
                "lys_chain": entry["lys_chain"],
                "lys_idx": entry["lys_idx"],
                "asx_chain": entry["asx_chain"],
                "asx_idx": entry["asx_idx"],
                "glu_chain": entry["glu_chain"],
                "glu_idx": entry["glu_idx"],
            })

    print(f"[P4] Running PROPKA3 + geometry on {len(tasks)} models ({args.workers} workers)...", flush=True)
    t0 = time.time()
    per_model: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(_worker_propka_and_prep, t) for t in tasks]
        for f in as_completed(futs):
            per_model.append(f.result())
    print(f"[P4] PROPKA3 finished in {time.time() - t0:.1f} s", flush=True)

    print(f"[P4] Running pKAI + pKAI+ on {len(tasks)} models...", flush=True)
    t1 = time.time()
    pkai_res = _batch_run_pkai(tasks, workers=min(24, args.workers))
    print(f"[P4] pKAI + pKAI+ finished in {time.time() - t1:.1f} s", flush=True)

    for row in per_model:
        row.update(pkai_res[row["model_uid"]])
        for pref in ("propka", "pkai", "pkai_plus"):
            _enrich_pka_metrics(row, pref)
        # Ensemble mean of pKAI + PROPKA3
        row["ens_dG_pH74"] = _nanmean([row["pkai_dG_pH74"], row["propka_dG_pH74"]])
        row["ens_dG_PBS_max"] = _nanmean([row["pkai_dG_PBS_max"], row["propka_dG_PBS_max"]])
        comp_ok = (row["cat_competent"] == 1) and math.isfinite(row["d_nz_cg_A"]) and (row["d_nz_cg_A"] <= 5.5)
        row["ens_dG_pH74_gated"] = row["ens_dG_pH74"] if (comp_ok and math.isfinite(row["ens_dG_pH74"])) else 99.0
        row["ens_dG_PBS_max_gated"] = row["ens_dG_PBS_max"] if (comp_ok and math.isfinite(row["ens_dG_PBS_max"])) else 99.0

    per_model.sort(key=lambda r: (r["dataset"], r["control_id"], r["seed_idx"]))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    pm_tsv = args.out_dir / "p4_pka_per_model.tsv"
    pm_cols = [
        "dataset", "control_id", "short_id", "seed_idx", "rn_k", "rn_a", "rn_e",
        "cat_competent", "d_nz_cg_A", "d_cat_acid_A", "d_acid_nz_A", "burgi_dunitz_deg",
        "propka_pka_lys", "propka_pka_acid", "propka_pka_asx", "propka_dG_pH55", "propka_dG_pH74", "propka_dG_PBS_max", "propka_pKa_gap", "propka_dG_pH74_gated", "propka_dG_PBS_max_gated", "propka_rt_s",
        "pkai_pka_lys", "pkai_pka_acid", "pkai_pka_asx", "pkai_dG_pH55", "pkai_dG_pH74", "pkai_dG_PBS_max", "pkai_pKa_gap", "pkai_dG_pH74_gated", "pkai_dG_PBS_max_gated", "pkai_rt_s",
        "pkai_plus_pka_lys", "pkai_plus_pka_acid", "pkai_plus_pka_asx", "pkai_dG_pH55", "pkai_dG_pH74", "pkai_dG_PBS_max", "pkai_plus_pKa_gap", "pkai_plus_dG_pH74_gated", "pkai_plus_dG_PBS_max_gated", "pkai_plus_rt_s",
        "ens_dG_pH74", "ens_dG_PBS_max", "ens_dG_pH74_gated", "ens_dG_PBS_max_gated",
    ]
    # Note: fix pkai_plus column names explicitly
    pm_cols = [c if c != "pkai_plus_pKa_gap" else c for c in pm_cols]
    # Actually let's use exact keys from per_model[0]:
    pm_cols = [k for k in per_model[0].keys() if k not in ("model_uid", "cif_path", "pdb_path", "lys_chain", "lys_idx", "asx_chain", "asx_idx", "glu_chain", "glu_idx")]
    with pm_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pm_cols, delimiter="\t")
        w.writeheader()
        for r in per_model:
            w.writerow({k: ("" if (r[k] is None or (isinstance(r[k], float) and not math.isfinite(r[k]))) else round(r[k], 4) if isinstance(r[k], float) else r[k]) for k in pm_cols})

    # Aggregate per complex (mean across seeds)
    by_cid: dict[str, list[dict[str, Any]]] = {}
    for r in per_model:
        by_cid.setdefault(r["control_id"], []).append(r)

    num_cols = [k for k in pm_cols if k not in ("dataset", "control_id", "short_id", "seed_idx", "rn_k", "rn_a", "rn_e")]
    panel_rows: list[dict[str, Any]] = []
    for entry in manifest:
        cid = entry["control_id"]
        sub = by_cid.get(cid, [])
        if not sub:
            continue
        agg: dict[str, Any] = {
            "dataset": entry["dataset"],
            "control_id": cid,
            "short_id": entry["short_id"],
            "tier": entry["tier"],
            "n_seeds": len(sub),
            "cat_competent": int(sub[0]["cat_competent"]),
        }
        for c in num_cols:
            if c == "cat_competent":
                continue
            vals = [float(x[c]) for x in sub if x.get(c) is not None and not (isinstance(x[c], float) and not math.isfinite(x[c]))]
            agg[c] = round(float(np.mean(vals)), 4) if vals else ""
        panel_rows.append(agg)

    panel_tsv = args.out_dir / "p4_pka_panel.tsv"
    p_cols = list(panel_rows[0].keys())
    with panel_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=p_cols, delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)

    print(f"[P4] Wrote {len(per_model)} model rows -> {pm_tsv} and {len(panel_rows)} panel rows -> {panel_tsv}")


if __name__ == "__main__":
    main()
