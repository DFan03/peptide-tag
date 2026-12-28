#!/usr/bin/env python3
"""
Pillar 5 Fast Conformational & 0-2 ns MD Slice Cross-Validation on work CPU.

Evaluates:
  1. ProDy 2.6.1 ANM/GNM on N=22 apo1x (and holo-to-apo overlap) + internal probes
     (v43_bb03, res3, az01, az18, az21, mpnn3).
  2. Direct 0-2 ns vs 0-5 ns vs full (20-50 ns / completed Tier-2 >=5 ns) MD Slice Audit
     across ALL completed trajectories harvested from work, cloud, and <WORKSTATION>:
       (i)   apo_open downhill collapse (d_wall_A, p_open, n_HB_cross)
       (ii)  covalent TI catalysis (waters_4A_nz, p_shuttle, p_dual_reach)
       (iii) 350 K & 310 K core RMSD (core_rmsd_A)
       (iv)  non-covalent MC reference check (showing why 1-2 ns MC fails)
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
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from xval_metrics_utils import compute_classification_metrics, write_summary_tsv  # noqa: E402


def run_prody_worker(tasks: list[dict[str, Any]], mpnn_py: str) -> dict[str, Any]:
    """Run ProDy 2.6.1 ANM/GNM across all structures on CPU using the mpnn env."""
    helper = r"""
import json, math, os, sys, tempfile, time
import numpy as np
import prody
import Bio.PDB
from scipy.spatial import cKDTree

prody.confProDy(verbosity="none")

def cif_to_pdb(cif_path, pdb_path):
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("s", cif_path)
    class SelA(Bio.PDB.Select):
        def accept_chain(self, chain):
            return 1 if chain.id == "A" else 0
        def accept_residue(self, res):
            return 1 if res.id[0] == " " else 0
    io = Bio.PDB.PDBIO()
    io.set_structure(struct)
    io.save(pdb_path, SelA())
    return struct[0]

def get_cleft_idx(holo_cif):
    if not holo_cif or not os.path.exists(holo_cif):
        return set()
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    m = parser.get_structure("h", holo_cif)[0]
    if "A" not in m or "B" not in m:
        return set()
    a_pts, a_rns = [], []
    for r in m["A"].get_residues():
        if r.id[0] != " ": continue
        rn = int(r.id[1])
        for a in r.get_atoms():
            if (a.element or a.get_name()[0]).strip().upper() == "H": continue
            a_pts.append(np.asarray(a.get_coord(), dtype=np.float64))
            a_rns.append(rn)
    b_pts = [
        np.asarray(a.get_coord(), dtype=np.float64)
        for r in m["B"].get_residues() if r.id[0] == " "
        for a in r.get_atoms() if (a.element or a.get_name()[0]).strip().upper() != "H"
    ]
    if not a_pts or not b_pts:
        return set()
    tree = cKDTree(np.asarray(b_pts))
    d, _ = tree.query(np.asarray(a_pts), k=1)
    return {a_rns[i] for i, dist in enumerate(d) if dist <= 5.0}

def kabsch_align(P, Q):
    # Align P onto Q
    p0 = P.mean(axis=0)
    q0 = Q.mean(axis=0)
    Pc = P - p0
    Qc = Q - q0
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return (Pc @ R.T) + q0

payload = json.loads(sys.stdin.read())
tasks = payload["tasks"]
t0 = time.perf_counter()
out = []

with tempfile.TemporaryDirectory(prefix="prody_p5_") as td:
    for idx, t in enumerate(tasks):
        ts = time.perf_counter()
        pdb_a = os.path.join(td, f"a_{idx}.pdb")
        m_apo = cif_to_pdb(t["apo_cif"], pdb_a)
        cleft_rns = get_cleft_idx(t.get("holo_cif"))

        calphas = prody.parsePDB(pdb_a, subset="ca")
        rnums = [int(x) for x in calphas.getResnums()]
        cleft_mask = np.array([rn in cleft_rns for rn in rnums], dtype=bool)
        if not np.any(cleft_mask):
            cleft_mask = np.zeros(len(rnums), dtype=bool)

        # GNM (cutoff 10 A)
        gnm = prody.GNM("gnm")
        gnm.buildKirchhoff(calphas, cutoff=10.0)
        gnm.calcModes(n_modes=min(20, max(3, len(rnums) - 2)))
        gnm_sqf = np.asarray(prody.calcSqFlucts(gnm), dtype=np.float64)
        gnm_mean_sqf = float(np.mean(gnm_sqf))
        gnm_cleft_msf = float(np.mean(gnm_sqf[cleft_mask])) if np.any(cleft_mask) else float("nan")
        gnm_noncleft_msf = float(np.mean(gnm_sqf[~cleft_mask])) if np.any(~cleft_mask) else gnm_mean_sqf
        gnm_ratio = (gnm_cleft_msf / max(1e-6, gnm_noncleft_msf)) if math.isfinite(gnm_cleft_msf) else float("nan")

        # ANM (cutoff 15 A)
        anm = prody.ANM("anm")
        anm.buildHessian(calphas, cutoff=15.0)
        n_m = min(20, max(6, 3 * len(rnums) - 7))
        anm.calcModes(n_modes=n_m)
        eigvals = np.asarray(anm.getEigvals(), dtype=np.float64)
        eigvecs = np.asarray(anm.getEigvecs(), dtype=np.float64) # [3N, n_m]
        anm_sqf = np.asarray(prody.calcSqFlucts(anm), dtype=np.float64)
        anm_lambda1 = float(eigvals[0]) if len(eigvals) > 0 else float("nan")
        anm_mean_sqf = float(np.mean(anm_sqf))
        anm_cleft_msf = float(np.mean(anm_sqf[cleft_mask])) if np.any(cleft_mask) else float("nan")

        # Holo-to-apo opening vector overlap
        overlap_max10 = float("nan")
        k_eff_open = float("nan")
        apo_holo_rmsd = float("nan")
        hcif = t.get("holo_cif")
        if hcif and os.path.exists(hcif):
            pdb_h = os.path.join(td, f"h_{idx}.pdb")
            cif_to_pdb(hcif, pdb_h)
            ca_h = prody.parsePDB(pdb_h, subset="ca")
            if len(ca_h) == len(calphas):
                xyz_a = np.asarray(calphas.getCoords(), dtype=np.float64)
                xyz_h = np.asarray(ca_h.getCoords(), dtype=np.float64)
                xyz_h_al = kabsch_align(xyz_h, xyz_a)
                dr = (xyz_a - xyz_h_al).ravel()
                apo_holo_rmsd = float(np.sqrt(np.mean(np.sum((xyz_a - xyz_h_al) ** 2, axis=1))))
                norm_dr = float(np.linalg.norm(dr))
                if norm_dr > 1e-6:
                    dr_hat = dr / norm_dr
                    ov = np.abs(eigvecs[:, :min(10, eigvecs.shape[1])].T @ dr_hat)
                    overlap_max10 = float(np.max(ov))
                    ov_all = np.abs(eigvecs.T @ dr_hat)
                    k_eff_open = float(np.sum(eigvals * (ov_all ** 2)))

        dt = time.perf_counter() - ts
        out.append({
            "group": t["group"],
            "item_id": t["item_id"],
            "model_label": t["model_label"],
            "gnm_mean_sqf": gnm_mean_sqf,
            "gnm_cleft_msf": gnm_cleft_msf,
            "gnm_noncleft_msf": gnm_noncleft_msf,
            "gnm_cleft_core_ratio": gnm_ratio,
            "anm_lambda1": anm_lambda1,
            "anm_mean_sqf": anm_mean_sqf,
            "anm_cleft_msf": anm_cleft_msf,
            "anm_cleft_overlap_max10": overlap_max10,
            "anm_k_eff_open": k_eff_open,
            "apo_holo_ca_rmsd": apo_holo_rmsd,
            "elapsed_sec": dt,
        })

print(json.dumps({"results": out, "elapsed_sec": time.perf_counter() - t0}))
"""
    proc = subprocess.run(
        [mpnn_py, "-c", helper],
        input=json.dumps({"tasks": tasks}),
        text=True,
        capture_output=True,
        check=True,
    )
    return json.loads(proc.stdout)


def _safe_float(v: Any) -> float:
    try:
        x = float(v)
        return x if math.isfinite(x) else float("nan")
    except Exception:
        return float("nan")


def _window_mean(rows: list[dict[str, str]], col: str, t_max_ps: float) -> float:
    vals = []
    for r in rows:
        t = _safe_float(r.get("time_ps"))
        if math.isfinite(t) and t <= t_max_ps + 1e-6:
            v = _safe_float(r.get(col))
            if math.isfinite(v):
                vals.append(v)
    return float(np.mean(vals)) if vals else float("nan")


def _window_min(rows: list[dict[str, str]], col: str, t_max_ps: float) -> float:
    vals = []
    for r in rows:
        t = _safe_float(r.get("time_ps"))
        if math.isfinite(t) and t <= t_max_ps + 1e-6:
            v = _safe_float(r.get(col))
            if math.isfinite(v):
                vals.append(v)
    return float(np.min(vals)) if vals else float("nan")


def _window_end(rows: list[dict[str, str]], col: str, t_max_ps: float) -> float:
    sub = [
        (_safe_float(r.get("time_ps")), _safe_float(r.get(col)))
        for r in rows
        if math.isfinite(_safe_float(r.get("time_ps"))) and _safe_float(r.get("time_ps")) <= t_max_ps + 1e-6
    ]
    sub = [p for p in sub if math.isfinite(p[1])]
    if not sub:
        return float("nan")
    sub.sort(key=lambda x: x[0])
    return float(sub[-1][1])


def _classify_md_traj(name: str, cols: list[str]) -> tuple[str, str, int]:
    """
    Returns (traj_family, ground_truth_label_name, binary_good_1_bad_0).
    -1 means unlabeled / excluded from binary AUROC (still included in 0-2ns vs full Spearman rho!).
    """
    low = name.lower()
    if "apo_open" in low:
        # GOOD=1 stays open; BAD=0 collapses/melts
        if "v43_bb03" in low or "mpnn3" in low:
            return "APO_OPEN", "BAD_COLLAPSE_OR_MELT", 0
        if any(k in low for k in ("spy003", "az01", "az18", "az21", "az31", "bb04_v04")):
            return "APO_OPEN", "GOOD_OPEN", 1
        return "APO_OPEN", "UNKNOWN", -1
    if "apo_closed" in low:
        return "APO_CLOSED", "TRAPPED_START", -1
    if "_ti_" in low or low.startswith("ti_") or "_cat_rep" in low:
        # Covalent TI trajectories
        if any(k in low for k in ("f75v", "e77d", "e77q", "lemon_dead", "snoopjr_dogc", "dnipb1", "dnipb2", "3phs", "3kpt", "sdytag", "r2_cat")):
            return "TI_CAT", "BAD_CAT", 0
        if any(k in low for k in ("4mli", "spy003", "spy001_dn1dc2", "dog", "snoop", "lemon", "t5_r8", "bb08_s1", "bb08_s2", "bb04_v04", "w5_s1", "w5_s3", "res3", "az18", "az21", "az31", "sdy_dc6")):
            return "TI_CAT", "GOOD_OR_MID_CAT", 1
        return "TI_CAT", "UNKNOWN", -1
    if "_350k" in low:
        if any(k in low for k in ("3kptn", "mpnn3", "3phs")):
            return "APO_350K", "BAD_MELT_350K", 0
        if any(k in low for k in ("dog", "snoop", "spy001_dn1dc2", "res3", "v43_bb03", "sdy_dc6", "sdy_long", "r2_apo", "bb08_s1", "t5_r8", "t5_r3")):
            return "APO_350K", "STABLE_350K", 1
        return "APO_350K", "UNKNOWN", -1
    if "_310k" in low and ("_apo" in low):
        if any(k in low for k in ("3kptn", "3phs", "r2_apo", "mpnn3")):
            return "APO_310K", "BAD_INSOL_OR_MELT", 0
        return "APO_310K", "GOOD_APO_310K", 1
    if "_mc" in low:
        if any(k in low for k in ("f75v", "dnipb1", "spy001_sdytag", "mpnn3")):
            return "MC_NONCOV", "BAD_MC", 0
        if any(k in low for k in ("4mli", "lemon", "spy003", "dog", "snoop", "res3", "bb08", "bb04")):
            return "MC_NONCOV", "GOOD_MC", 1
        return "MC_NONCOV", "UNKNOWN", -1
    return "OTHER", "UNKNOWN", -1


def audit_md_trajectories(md_dirs: list[Path], out_dir: Path) -> list[dict[str, Any]]:
    """
    Scan all *_metrics.tsv and cv_timeseries.tsv files across md_dirs,
    deduplicate by run stem (keeping longest duration), and compute 0-2ns, 0-5ns, and full metrics.
    """
    found: dict[str, tuple[float, Path]] = {}
    for root in md_dirs:
        if not root.exists():
            continue
        for pat in ("*_metrics.tsv", "cv_timeseries.tsv"):
            for p in root.rglob(pat):
                if "_dry" in p.name or "dry_test" in str(p):
                    continue
                stem = p.parent.name if p.name == "cv_timeseries.tsv" else p.name.replace("_metrics.tsv", "")
                try:
                    with p.open() as fh:
                        rdr = csv.DictReader(fh, delimiter="\t")
                        rows = list(rdr)
                    if not rows or "time_ps" not in rows[0]:
                        continue
                    max_t = max((_safe_float(r["time_ps"]) for r in rows if math.isfinite(_safe_float(r["time_ps"]))), default=0.0)
                    if max_t < 1500.0:  # ignore stub/crashed < 1.5 ns
                        continue
                    if stem not in found or max_t > found[stem][0]:
                        found[stem] = (max_t, p)
                except Exception:
                    continue

    traj_rows: list[dict[str, Any]] = []
    for stem, (max_t, p) in sorted(found.items()):
        with p.open() as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            cols = list(rdr.fieldnames or [])
            rows = list(rdr)
        fam, gt_lab, y_bin = _classify_md_traj(stem, cols)
        full_t = max_t
        rec: dict[str, Any] = {
            "traj_id": stem,
            "family": fam,
            "gt_label": gt_lab,
            "y_good": y_bin,
            "duration_ns": f"{full_t / 1000.0:.2f}",
            "n_frames": len(rows),
            "source_path": str(p),
        }
        # Extract harmonized metrics for 0-2ns (2000 ps), 0-5ns (5000 ps), and full
        for metric_col, out_base in [
            ("d_wall_A", "d_wall"),
            ("is_open", "p_open"),
            ("n_HB_cross", "n_hb_cross"),
            ("core_rmsd_A", "core_rmsd"),
            ("waters_4A_nz", "waters_4A_nz"),
            ("p_shuttle", "p_shuttle"),
            ("p_dual_reach", "p_dual_reach"),
            ("burgi_dunitz_deg", "burgi_dunitz"),
            ("n_hb_od1_triad", "n_hb_od1_triad"),
        ]:
            if metric_col in cols:
                rec[f"{out_base}_2ns"] = f"{_window_mean(rows, metric_col, 2000.0):.4f}"
                rec[f"{out_base}_5ns"] = f"{_window_mean(rows, metric_col, 5000.0):.4f}" if full_t >= 4500.0 else "nan"
                rec[f"{out_base}_full"] = f"{_window_mean(rows, metric_col, full_t):.4f}"
                if metric_col == "d_wall_A":
                    rec["d_wall_min_2ns"] = f"{_window_min(rows, metric_col, 2000.0):.4f}"
                    rec["d_wall_end_2ns"] = f"{_window_end(rows, metric_col, 2000.0):.4f}"
                    rec["d_wall_min_full"] = f"{_window_min(rows, metric_col, full_t):.4f}"
                    rec["d_wall_end_full"] = f"{_window_end(rows, metric_col, full_t):.4f}"
                if metric_col == "core_rmsd_A":
                    rec["core_rmsd_end_2ns"] = f"{_window_end(rows, metric_col, 2000.0):.4f}"
                    rec["core_rmsd_end_full"] = f"{_window_end(rows, metric_col, full_t):.4f}"
            else:
                rec[f"{out_base}_2ns"] = "nan"
                rec[f"{out_base}_5ns"] = "nan"
                rec[f"{out_base}_full"] = "nan"
        for k_opt in ("d_wall_min_2ns", "d_wall_end_2ns", "d_wall_min_full", "d_wall_end_full", "core_rmsd_end_2ns", "core_rmsd_end_full"):
            if k_opt not in rec:
                rec[k_opt] = "nan"
        traj_rows.append(rec)

    if traj_rows:
        with (out_dir / "p5_md_slice_audit.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(traj_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(traj_rows)
    return traj_rows


def collect_seed_cifs(pred_dir: Path, max_models: int = 5) -> list[tuple[str, Path]]:
    out = []
    if not pred_dir.exists():
        return out
    for sdir in sorted(pred_dir.glob("seed-*_sample-*")):
        cifs = sorted(sdir.glob("*_model.cif"))
        if cifs:
            out.append((sdir.name, cifs[0]))
        if len(out) >= max_models:
            break
    if not out:
        cifs = sorted(pred_dir.glob("*_model.cif"))
        if cifs:
            out.append(("top", cifs[0]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n22-tsv", default="<DATA_ROOT>/peptide_tag/scripts/xval_optionA/xval_panel_n22.tsv")
    ap.add_argument("--xval-preds", default="<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds")
    ap.add_argument("--work-root", default="<DATA_ROOT>/peptide_tag")
    ap.add_argument("--out-dir", default="<DATA_ROOT>/peptide_tag/results/xval_sota")
    ap.add_argument("--mpnn-py", default="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python")
    ap.add_argument("--md-dirs", nargs="+", default=[
        "<DATA_ROOT>/peptide_tag/option1_apo/runs",
        "<DATA_ROOT>/peptide_tag/cloud_archive/option1_apo_runs",
        "<DATA_ROOT>/peptide_tag/option1/specD_partD2",
        "<DATA_ROOT>/peptide_tag/cloud_archive/wave5c_superstar_md",
        "<DATA_ROOT>/peptide_tag/cloud_archive/gpu0_h2_t5",
        "<DATA_ROOT>/peptide_tag/xval_tier2/runs",
        "<DATA_ROOT>/peptide_tag/results/xval_sota/md_cache",
    ])
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    xval_preds = Path(args.xval_preds)
    work_root = Path(args.work_root)

    with Path(args.n22_tsv).open() as fh:
        n22_rows = list(csv.DictReader(fh, delimiter="\t"))

    prody_tasks = []
    meta_map: dict[tuple[str, str], dict[str, Any]] = {}
    for r in n22_rows:
        cid = r["control_id"]
        adir = xval_preds / f"af3_apo_{r['apo_short_id']}"
        hdir = xval_preds / f"af3_holo_{r['short_id']}"
        hcifs = collect_seed_cifs(hdir, max_models=1)
        hcif_s = str(hcifs[0][1]) if hcifs else None
        meta_map[("N22", cid)] = {
            "group": "N22", "item_id": cid, "label_name": r["catcher_name"], "tier": r["tier"],
            "sol_binary_strict": 1 if int(r["sol_tier_ord"]) >= 2 else 0,
            "sol_binary_all": 1 if int(r["sol_tier_ord"]) == 3 else 0,
            "cat_axis1a": int(r["cat_axis1a"]) if r["cat_axis1a"] in ("0", "1") else -1,
            "catcher_seq": r["catcher_seq"],
        }
        for ml, cif in collect_seed_cifs(adir, max_models=5):
            prody_tasks.append({"group": "N22", "item_id": cid, "model_label": ml, "apo_cif": str(cif), "holo_cif": hcif_s})

    probe_defs = [
        ("v43_bb03", "COLLAPSED_TRAP", 0,
         work_root / "wave4c_v43/arm1b/af3_stage1/preds/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__apo1x",
         work_root / "wave4c_v43/arm1b/af3_stage1/preds/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__holo"),
        ("res3", "OPEN_STABLE", 1,
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x",
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__holo"),
        ("az01", "ANTIZIP_OPEN", 1,
         work_root / "option1/partA_antizip/tier1_af3/preds/az01_res3_combE_K79__apo1x",
         work_root / "option1/partA_antizip/tier1_af3/preds/az01_res3_combE_K79__holo"),
        ("az18", "ANTIZIP_OPEN", 1,
         work_root / "option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__apo1x",
         work_root / "option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__holo"),
        ("az21", "ANTIZIP_OPEN", 1,
         work_root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x",
         work_root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo"),
        ("mpnn3", "MELT_350K", 0,
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x",
         work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo"),
    ]
    for pid, ptier, ylab, adir, hdir in probe_defs:
        hcifs = collect_seed_cifs(hdir, max_models=1)
        hcif_s = str(hcifs[0][1]) if hcifs else None
        meta_map[("PROBE", pid)] = {
            "group": "PROBE", "item_id": pid, "label_name": pid, "tier": ptier,
            "sol_binary_strict": -1, "sol_binary_all": -1, "cat_axis1a": ylab,
        }
        for ml, cif in collect_seed_cifs(adir, max_models=5):
            prody_tasks.append({"group": "PROBE", "item_id": pid, "model_label": ml, "apo_cif": str(cif), "holo_cif": hcif_s})

    print(f"[P5] Running ProDy 2.6.1 ANM/GNM on {len(prody_tasks)} structures...", flush=True)
    prody_out = run_prody_worker(prody_tasks, args.mpnn_py)
    rt_prody = prody_out["elapsed_sec"] / max(1, len(prody_out["results"]))
    print(f"[P5] ProDy done in {prody_out['elapsed_sec']:.2f}s ({rt_prody:.3f}s/struct)", flush=True)

    by_item: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in prody_out["results"]:
        by_item[(r["group"], r["item_id"])].append(r)

    pcols = [
        "gnm_mean_sqf", "gnm_cleft_msf", "gnm_noncleft_msf", "gnm_cleft_core_ratio",
        "anm_lambda1", "anm_mean_sqf", "anm_cleft_msf", "anm_cleft_overlap_max10",
        "anm_k_eff_open", "apo_holo_ca_rmsd",
    ]
    prody_panel: list[dict[str, Any]] = []
    for (grp, iid), items in by_item.items():
        m = meta_map[(grp, iid)]
        row = {
            "group": grp, "item_id": iid, "label_name": m["label_name"], "tier": m["tier"],
            "n_models": len(items),
            "sol_binary_strict": m["sol_binary_strict"], "sol_binary_all": m["sol_binary_all"],
            "cat_axis1a": m["cat_axis1a"],
        }
        for c in pcols:
            vals = [x[c] for x in items if x[c] is not None and math.isfinite(float(x[c]))]
            row[c] = f"{float(np.mean(vals)):.4f}" if vals else "nan"
        prody_panel.append(row)

    with (out_dir / "p5_prody_panel.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(prody_panel[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(prody_panel)

    # Audit MD trajectories
    print("[P5] Auditing all completed MD trajectories (0-2ns vs 0-5ns vs full)...", flush=True)
    md_rows = audit_md_trajectories([Path(d) for d in args.md_dirs], out_dir)
    print(f"[P5] Audited {len(md_rows)} unique completed MD trajectories (>=1.5 ns)", flush=True)

    sum_rows: list[dict[str, Any]] = []

    # ProDy AUROCs on N22
    n22_p = [r for r in prody_panel if r["group"] == "N22"]
    by_id_n22 = {r["control_id"]: r for r in n22_rows}
    seen_seq = set()
    n22_uniq = []
    for r in n22_p:
        cseq = by_id_n22[r["item_id"]]["catcher_seq"]
        if cseq not in seen_seq:
            seen_seq.add(cseq)
            n22_uniq.append(r)

    for ds_name, sub, lcol, task in [
        ("N22_all22", n22_p, "sol_binary_strict", "sol_strict_insol"),
        ("N22_uniq_catcher", n22_uniq, "sol_binary_strict", "sol_strict_insol"),
        ("N22_all22", n22_p, "cat_axis1a", "cat_active_vs_dead"),
    ]:
        for c in pcols:
            sum_rows.append(
                compute_classification_metrics(
                    [float(r[c]) for r in sub], [int(r[lcol]) for r in sub],
                    task=task, dataset=ds_name, method=f"ProDy_{c}",
                    runtime_sec_per_struct=rt_prody,
                )
            )

    # MD 0-2ns vs full slice evaluations
    # (i) apo_open collapse
    apo_open = [r for r in md_rows if r["family"] == "APO_OPEN"]
    if apo_open:
        for base in ("d_wall", "d_wall_min", "d_wall_end", "p_open", "n_hb_cross"):
            c2 = f"{base}_2ns"
            cf = f"{base}_full"
            if c2 in apo_open[0]:
                # Spearman 2ns vs full across all apo_open trajectories
                sum_rows.append(
                    compute_classification_metrics(
                        [float(r[c2]) for r in apo_open],
                        [int(r["y_good"]) for r in apo_open],
                        task="md_2ns_apo_open_collapse",
                        dataset="MD_apo_open_all",
                        method=f"MD_0_2ns_{base}",
                        cont_targets=[float(r[cf]) for r in apo_open],
                        runtime_sec_per_struct=120.0,
                    )
                )
                sum_rows.append(
                    compute_classification_metrics(
                        [float(r[cf]) for r in apo_open],
                        [int(r["y_good"]) for r in apo_open],
                        task="md_full_apo_open_collapse",
                        dataset="MD_apo_open_all",
                        method=f"MD_full_{base}",
                        cont_targets=[float(r[cf]) for r in apo_open],
                        runtime_sec_per_struct=1800.0,
                    )
                )

    # (ii) covalent TI catalysis (waters_4A_nz, p_shuttle, p_dual_reach)
    ti_rows = [r for r in md_rows if r["family"] == "TI_CAT"]
    if ti_rows:
        for base in ("waters_4A_nz", "p_shuttle", "p_dual_reach", "n_hb_od1_triad"):
            for win_tag, rt_s in (("2ns", 180.0), ("5ns", 450.0), ("full", 1800.0)):
                col = f"{base}_{win_tag}"
                cf = f"{base}_full"
                sum_rows.append(
                    compute_classification_metrics(
                        [float(r[col]) for r in ti_rows],
                        [int(r["y_good"]) for r in ti_rows],
                        task=f"md_{win_tag}_TI_catalysis",
                        dataset="MD_TI_all",
                        method=f"MD_{win_tag}_{base}",
                        cont_targets=[float(r[cf]) for r in ti_rows],
                        runtime_sec_per_struct=rt_s,
                    )
                )

    # (iii) 350 K core_rmsd
    r350 = [r for r in md_rows if r["family"] == "APO_350K"]
    if r350:
        for win_tag, rt_s in (("2ns", 120.0), ("5ns", 300.0), ("full", 1200.0)):
            col = f"core_rmsd_{win_tag}"
            cf = "core_rmsd_full"
            sum_rows.append(
                compute_classification_metrics(
                    [float(r[col]) for r in r350],
                    [int(r["y_good"]) for r in r350],
                    task=f"md_{win_tag}_350K_core_melt",
                    dataset="MD_350K_all",
                    method=f"MD_{win_tag}_core_rmsd",
                    cont_targets=[float(r[cf]) for r in r350],
                    runtime_sec_per_struct=rt_s,
                )
            )

    # (iv) MC non-covalent check (proving 1-2ns MC failure)
    mc_rows = [r for r in md_rows if r["family"] == "MC_NONCOV"]
    if mc_rows:
        for base in ("waters_4A_nz", "p_shuttle", "burgi_dunitz"):
            for win_tag, rt_s in (("2ns", 120.0), ("5ns", 300.0), ("full", 1800.0)):
                col = f"{base}_{win_tag}"
                cf = f"{base}_full"
                sum_rows.append(
                    compute_classification_metrics(
                        [float(r[col]) for r in mc_rows],
                        [int(r["y_good"]) for r in mc_rows],
                        task=f"md_{win_tag}_MC_noncov",
                        dataset="MD_MC_all",
                        method=f"MD_MC_{win_tag}_{base}",
                        cont_targets=[float(r[cf]) for r in mc_rows],
                        runtime_sec_per_struct=rt_s,
                    )
                )

    write_summary_tsv(out_dir / "p5_conformational_summary.tsv", sum_rows)
    print(f"[P5 DONE] Wrote {out_dir / 'p5_conformational_summary.tsv'}", flush=True)


if __name__ == "__main__":
    main()
