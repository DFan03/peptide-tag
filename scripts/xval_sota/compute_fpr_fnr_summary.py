#!/usr/bin/env python3
"""
Compute Exact Classification Metrics (AUROC [95% CI], MW p, Spearman rho, FPR, FNR)
for Pillar 1 (Water/Pocket Dryness) and Pillar 4 (pKa & Competence) across:
  - REAL_WETLAB_N22_StrictCat (cat_axis1a: 5 pos vs 10 neg)
  - REAL_WETLAB_N22_AllFuncCat (cat_axis1b: 12 pos vs 10 neg)
  - MD_WATER_FLOOD_ALL (md_flood_label: waters >= 0.30 vs <= 0.20 across all MD-matched complexes)
  - MD_WATER_FLOOD_INTERNAL (internal de novo / Track5 MD probes only)
  - MD_WATER_FLOOD_WETLAB (real wet-lab MD controls only)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

REPO_ROOT = Path(__file__).resolve().parents[2]


def _roc_auc_exact(y: np.ndarray, s: np.ndarray) -> float:
    """Exact rank-based AUROC (higher s = higher probability of y==1)."""
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    # Pairwise comparison with 0.5 for ties
    diff = pos[:, None] - neg[None, :]
    return float(np.mean((diff > 0).astype(float) + 0.5 * (diff == 0).astype(float)))


def _bootstrap_auroc_ci(y: np.ndarray, s: np.ndarray, n_boot: int = 10000, seed: int = 42) -> tuple[float, float, float]:
    auc = _roc_auc_exact(y, s)
    if not math.isfinite(auc):
        return auc, float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        pi = rng.choice(pos_idx, size=len(pos_idx), replace=True)
        ni = rng.choice(neg_idx, size=len(neg_idx), replace=True)
        yb = np.concatenate([np.ones(len(pi)), np.zeros(len(ni))])
        sb = np.concatenate([s[pi], s[ni]])
        boots[b] = _roc_auc_exact(yb, sb)
    return auc, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def _confusion_at_threshold(y: np.ndarray, raw_vals: np.ndarray, thresh: float, direction: str) -> dict[str, Any]:
    if direction == "higher_is_pos":
        pred = (raw_vals >= thresh).astype(int)
    else:
        pred = (raw_vals <= thresh).astype(int)
    tp = int(np.sum((y == 1) & (pred == 1)))
    fp = int(np.sum((y == 0) & (pred == 1)))
    tn = int(np.sum((y == 0) & (pred == 0)))
    fn = int(np.sum((y == 1) & (pred == 0)))
    fpr = fp / max(1, fp + tn)
    fnr = fn / max(1, fn + tp)
    return {"tp": tp, "fp": fp, "tn": tn, "fn": fn, "fpr": fpr, "fnr": fnr, "j": (1.0 - fnr) - fpr}


def _find_thresholds(y: np.ndarray, raw_vals: np.ndarray, direction: str) -> tuple[dict[str, Any], dict[str, Any]]:
    """Return (youden_J_dict, high_recall_FNR_le_0p10_dict)."""
    uniq = np.unique(raw_vals)
    # Candidate thresholds: midpoints + endpoints
    mids = (uniq[:-1] + uniq[1:]) / 2.0 if len(uniq) > 1 else uniq
    eps = 1e-6
    cands = np.unique(np.concatenate([uniq - eps, uniq, uniq + eps, mids]))

    best_j = None
    best_recall = None
    for th in cands:
        cm = _confusion_at_threshold(y, raw_vals, float(th), direction)
        cm["thresh"] = float(th)
        if best_j is None or (cm["j"], -cm["fpr"]) > (best_j["j"], -best_j["fpr"]):
            best_j = cm
        if cm["fnr"] <= 0.10 + 1e-9:
            # Among thresholds achieving FNR <= 0.10, minimize FPR (tie-break lowest FNR)
            if best_recall is None or (cm["fpr"], cm["fnr"]) < (best_recall["fpr"], best_recall["fnr"]):
                best_recall = cm
    if best_recall is None:
        # Fallback to lowest FNR achievable
        for th in cands:
            cm = _confusion_at_threshold(y, raw_vals, float(th), direction)
            cm["thresh"] = float(th)
            if best_recall is None or (cm["fnr"], cm["fpr"]) < (best_recall["fnr"], best_recall["fpr"]):
                best_recall = cm
    return best_j, best_recall


def evaluate_metric(
    rows: list[dict[str, Any]],
    metric: str,
    pillar: str,
    task: str,
    label_col: str,
    corr_col: str | None,
    direction: str,
    rt_col: str | None,
) -> dict[str, Any] | None:
    sub = []
    for r in rows:
        lbl = r.get(label_col)
        val = r.get(metric)
        if lbl in (None, "") or val in (None, ""):
            continue
        try:
            fv = float(val)
            iv = int(float(lbl))
        except Exception:
            continue
        if not math.isfinite(fv):
            continue
        sub.append((iv, fv, r))

    if len(sub) < 4:
        return None
    y = np.array([x[0] for x in sub], dtype=int)
    raw = np.array([x[1] for x in sub], dtype=float)
    n_pos = int(np.sum(y == 1))
    n_neg = int(np.sum(y == 0))
    if n_pos == 0 or n_neg == 0:
        return None

    score = raw if direction == "higher_is_pos" else -raw
    auc, ci_lo, ci_hi = _bootstrap_auroc_ci(y, score, n_boot=10000, seed=42)
    try:
        _, mw_p = mannwhitneyu(score[y == 1], score[y == 0], alternative="two-sided")
    except Exception:
        mw_p = float("nan")

    rho, rho_p = float("nan"), float("nan")
    if corr_col:
        c_pairs = [(float(x[1]), float(x[2][corr_col])) for x in sub if x[2].get(corr_col) not in (None, "") and math.isfinite(float(x[2][corr_col]))]
        if len(c_pairs) >= 4:
            cv_x = np.array([p[0] for p in c_pairs])
            cv_y = np.array([p[1] for p in c_pairs])
            if np.std(cv_x) > 0 and np.std(cv_y) > 0:
                sp = spearmanr(cv_x, cv_y)
                rho, rho_p = float(sp.statistic), float(sp.pvalue)

    best_j, best_r = _find_thresholds(y, raw, direction)
    rt_vals = [float(x[2][rt_col]) for x in sub if rt_col and x[2].get(rt_col) not in (None, "") and math.isfinite(float(x[2][rt_col]))]
    rt_mean = float(np.mean(rt_vals)) if rt_vals else float("nan")

    return {
        "pillar": pillar,
        "method": metric,
        "task": task,
        "direction": direction,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "AUROC": round(auc, 4),
        "CI95_lo": round(ci_lo, 4),
        "CI95_hi": round(ci_hi, 4),
        "AUROC_CI95": f"{auc:.3f} [{ci_lo:.3f}, {ci_hi:.3f}]",
        "MW_p": f"{mw_p:.2e}" if math.isfinite(mw_p) else "",
        "Spearman_rho": round(rho, 4) if math.isfinite(rho) else "",
        "Spearman_p": f"{rho_p:.2e}" if math.isfinite(rho_p) else "",
        "opt_J_thresh": round(best_j["thresh"], 4),
        "TP_J": best_j["tp"], "FP_J": best_j["fp"], "TN_J": best_j["tn"], "FN_J": best_j["fn"],
        "FPR_J": round(best_j["fpr"], 4), "FNR_J": round(best_j["fnr"], 4),
        "triage_FNR10_thresh": round(best_r["thresh"], 4),
        "TP_90": best_r["tp"], "FP_90": best_r["fp"], "TN_90": best_r["tn"], "FN_90": best_r["fn"],
        "FPR_90": round(best_r["fpr"], 4), "FNR_90": round(best_r["fnr"], 4),
        "runtime_sec_per_struct": round(rt_mean, 3) if math.isfinite(rt_mean) else "",
    }


def _load_tsv(p: Path) -> dict[str, dict[str, Any]]:
    if not p.exists():
        return {}
    with p.open() as fh:
        return {r["control_id"]: r for r in csv.DictReader(fh, delimiter="\t")}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "results" / "xval_sota")
    args = ap.parse_args()

    d = args.out_dir
    man = _load_tsv(d / "master_benchmark_manifest.tsv")
    p1 = _load_tsv(d / "p1_water_panel.tsv")
    p4 = _load_tsv(d / "p4_pka_panel.tsv")
    aim = _load_tsv(d / "p4_aimnet_aimnet2.tsv")

    merged: list[dict[str, Any]] = []
    for cid, m in man.items():
        row = dict(m)
        for src in (p1, p4, aim):
            if cid in src:
                for k, v in src[cid].items():
                    if k not in row or row[k] == "":
                        row[k] = v
        # Add AIMNet2 gated & joint P1+P4 ensemble scores
        try:
            comp = int(float(row.get("cat_competent", 0)))
        except Exception:
            comp = 0
        try:
            d_nc = float(row.get("d_nz_cg_A", "nan"))
        except Exception:
            d_nc = float("nan")
        if row.get("dE_PT_kcal") not in (None, ""):
            dept = float(row["dE_PT_kcal"])
            row["aimnet_dE_PT_gated"] = dept if (comp == 1 and math.isfinite(d_nc) and d_nc <= 5.5) else 99.0
        elif row.get("dataset") == "REAL_WETLAB_N22":
            # Incompetent / non-complexed (>7.5 A) gets penalty 99.0
            row["aimnet_dE_PT_gated"] = 99.0

        # Joint P1+P4 fast ensemble: rism_Nwat_4A_nz + 0.25*kv_vol_6A_nz/50 + 0.1*ens_dG_pH74_gated
        try:
            rism_v = float(row.get("rism_Nwat_4A_nz") or 0.0)
            kv_v = float(row.get("kv_vol_6A_nz") or 0.0) / 50.0
            pol_v = float(row.get("py_polar_intrusion_5p5A") or 0.0) / 4.0
            dg_v = float(row.get("ens_dG_pH74_gated") or 0.0)
            row["p1_p4_joint_risk"] = round(rism_v + kv_v + 0.5 * pol_v + 0.15 * dg_v, 4)
        except Exception:
            pass
        merged.append(row)

    # Define metrics: (pillar, col, wetlab_dir, md_flood_dir, rt_col)
    p1_metrics = [
        ("P1_1A_pyKVFinder", "kv_vol_6A_nz", "lower_is_pos", "higher_is_pos", "kv_rt_s"),
        ("P1_1A_pyKVFinder", "kv_vol_tot", "lower_is_pos", "higher_is_pos", "kv_rt_s"),
        ("P1_1A_pyKVFinder", "kv_surf_open_6A", "lower_is_pos", "higher_is_pos", "kv_rt_s"),
        ("P1_1A_Rosetta", "ros_buns_triad_6A", "lower_is_pos", "higher_is_pos", "ros_rt_s"),
        ("P1_1A_Rosetta", "ros_buns_iface", "lower_is_pos", "higher_is_pos", "ros_rt_s"),
        ("P1_1A_Rosetta", "ros_cav_vol", "lower_is_pos", "higher_is_pos", "ros_rt_s"),
        ("P1_1A_Rosetta", "ros_packstat", "higher_is_pos", "lower_is_pos", "ros_rt_s"),
        ("P1_1A_PyWick", "py_polar_intrusion_5p5A", "lower_is_pos", "higher_is_pos", "py_rt_s"),
        ("P1_1A_PyWick", "holo_mean_triad_rASA", "lower_is_pos", "higher_is_pos", "py_rt_s"),
        ("P1_1C_3DRISM", "rism_Nwat_4A_nz", "lower_is_pos", "higher_is_pos", "rism_rt_s"),
        ("P1_1C_3DRISM", "rism_gO_max_4p5A", "lower_is_pos", "higher_is_pos", "rism_rt_s"),
        ("P1_Ensemble", "p1_ens_risk", "lower_is_pos", "higher_is_pos", None),
    ]
    p4_metrics = [
        ("P4_0_Gate", "cat_competent", "higher_is_pos", None, None),
        ("P4_0_Gate", "d_nz_cg_A", "lower_is_pos", None, None),
        ("P4_1_PROPKA3", "propka_pka_acid", "higher_is_pos", None, "propka_rt_s"),
        ("P4_1_PROPKA3", "propka_dG_pH74", "lower_is_pos", None, "propka_rt_s"),
        ("P4_1_PROPKA3", "propka_dG_PBS_max", "lower_is_pos", None, "propka_rt_s"),
        ("P4_1_PROPKA3", "propka_dG_pH74_gated", "lower_is_pos", None, "propka_rt_s"),
        ("P4_1_PROPKA3", "propka_dG_PBS_max_gated", "lower_is_pos", None, "propka_rt_s"),
        ("P4_1_pKAI", "pkai_pka_acid", "higher_is_pos", None, "pkai_rt_s"),
        ("P4_1_pKAI", "pkai_dG_pH74", "lower_is_pos", None, "pkai_rt_s"),
        ("P4_1_pKAI", "pkai_dG_PBS_max", "lower_is_pos", None, "pkai_rt_s"),
        ("P4_1_pKAI", "pkai_dG_pH74_gated", "lower_is_pos", None, "pkai_rt_s"),
        ("P4_1_pKAI", "pkai_dG_PBS_max_gated", "lower_is_pos", None, "pkai_rt_s"),
        ("P4_1_pKAI_plus", "pkai_plus_dG_pH74_gated", "lower_is_pos", None, "pkai_plus_rt_s"),
        ("P4_1_Ens", "ens_dG_pH74_gated", "lower_is_pos", None, None),
        ("P4_1_Ens", "ens_dG_PBS_max_gated", "lower_is_pos", None, None),
        ("P4_2_AIMNet2", "dE_PT_kcal", "lower_is_pos", None, "rt_s"),
        ("P4_2_AIMNet2", "aimnet_dE_PT_gated", "lower_is_pos", None, "rt_s"),
        ("P1_P4_Joint", "p1_p4_joint_risk", "lower_is_pos", None, None),
    ]

    wetlab = [r for r in merged if r["dataset"] == "REAL_WETLAB_N22"]
    internal = [r for r in merged if r["dataset"] == "INTERNAL_MD_PROBE"]

    out_rows: list[dict[str, Any]] = []
    for pillar, col, w_dir, m_dir, rt_col in p1_metrics + p4_metrics:
        for task, subset, lcol, ccol, ddir in [
            ("REAL_WETLAB_N22_StrictCat", wetlab, "cat_axis1a", "log10_k2_all", w_dir),
            ("REAL_WETLAB_N22_AllFuncCat", wetlab, "cat_axis1b", "log10_k2_all", w_dir),
            ("MD_WATER_FLOOD_ALL", merged, "md_flood_label", "md_waters_4A_nz", m_dir),
            ("MD_WATER_FLOOD_INTERNAL", internal, "md_flood_label", "md_waters_4A_nz", m_dir),
            ("MD_WATER_FLOOD_WETLAB", wetlab, "md_flood_label", "md_waters_4A_nz", m_dir),
        ]:
            if ddir is None:
                continue
            res = evaluate_metric(subset, col, pillar, task, lcol, ccol, ddir, rt_col)
            if res is not None:
                out_rows.append(res)

    out_tsv = d / "p1_p4_fpr_fnr_summary.tsv"
    if out_rows:
        cols = list(out_rows[0].keys())
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(out_rows)
    print(f"Wrote {len(out_rows)} rows -> {out_tsv}")


if __name__ == "__main__":
    main()
