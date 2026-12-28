#!/usr/bin/env python3
"""Shared statistical classification and correlation utilities for SOTA cross-validation."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr


def _auroc_directed(pos: np.ndarray, neg: np.ndarray, higher_is_pos: bool) -> float:
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    # Vectorized Mann-Whitney U statistic
    diff = pos[:, None] - neg[None, :]
    if higher_is_pos:
        wins = np.sum(diff > 0) + 0.5 * np.sum(diff == 0)
    else:
        wins = np.sum(diff < 0) + 0.5 * np.sum(diff == 0)
    return float(wins / (len(pos) * len(neg)))


def compute_classification_metrics(
    scores: Sequence[float],
    labels: Sequence[int],
    *,
    task: str,
    dataset: str,
    method: str,
    cont_targets: Sequence[float] | None = None,
    runtime_sec_per_struct: float = float("nan"),
    fixed_direction: str | None = None,
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """
    Compute AUROC [95% CI], Mann-Whitney U p, Spearman rho, Youden-J & FNR<=0.10 cutoffs,
    and TP/FP/TN/FN/FPR/FNR. Positive class (label=1) is PASS/GOOD/HEALTHY; label=0 is FAIL/BAD.
    """
    valid = [
        (float(s), int(y), float(cont_targets[i]) if cont_targets is not None else float("nan"))
        for i, (s, y) in enumerate(zip(scores, labels))
        if s is not None and math.isfinite(float(s)) and y in (0, 1)
    ]
    pos = np.array([v[0] for v in valid if v[1] == 1], dtype=np.float64)
    neg = np.array([v[0] for v in valid if v[1] == 0], dtype=np.float64)
    n_pos, n_neg = len(pos), len(neg)

    def _mean_sd(arr: np.ndarray) -> str:
        if len(arr) == 0:
            return "NA"
        sd = float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0
        return f"{float(np.mean(arr)):.4f} +/- {sd:.4f}"

    # Spearman rho (computed whenever cont_targets is provided)
    rho_val, sp_p_val = float("nan"), float("nan")
    if cont_targets is not None:
        sp_pairs = [
            (float(s), float(c))
            for s, c in zip(scores, cont_targets)
            if s is not None and c is not None and math.isfinite(float(s)) and math.isfinite(float(c))
        ]
        if len(sp_pairs) >= 3:
            xs = np.array([p[0] for p in sp_pairs], dtype=np.float64)
            ys = np.array([p[1] for p in sp_pairs], dtype=np.float64)
            if np.std(xs) > 0 and np.std(ys) > 0:
                res = spearmanr(xs, ys)
                rho_val = float(res.statistic)
                sp_p_val = float(res.pvalue)

    if n_pos < 2 or n_neg < 2:
        return {
            "task": task,
            "dataset": dataset,
            "method": method,
            "direction": "NA",
            "n_pos": n_pos,
            "n_neg": n_neg,
            "pos_mean_sd": _mean_sd(pos),
            "neg_mean_sd": _mean_sd(neg),
            "auroc": "nan",
            "auroc_ci95_lo": "nan",
            "auroc_ci95_hi": "nan",
            "auroc_95ci": "NA",
            "mw_p": "nan",
            "spearman_rho": f"{rho_val:.4f}" if math.isfinite(rho_val) else "nan",
            "spearman_p": f"{sp_p_val:.4g}" if math.isfinite(sp_p_val) else "nan",
            "opt_thresh_youden": "nan",
            "tp_youden": 0, "fp_youden": 0, "tn_youden": 0, "fn_youden": 0,
            "fpr_youden": "nan", "fnr_youden": "nan",
            "opt_thresh_lowfnr10": "nan",
            "tp_lowfnr10": 0, "fp_lowfnr10": 0, "tn_lowfnr10": 0, "fn_lowfnr10": 0,
            "fpr_lowfnr10": "nan", "fnr_lowfnr10": "nan",
            "runtime_sec_per_struct": f"{runtime_sec_per_struct:.3f}" if math.isfinite(runtime_sec_per_struct) else "NA",
        }

    auc_high = _auroc_directed(pos, neg, True)
    if fixed_direction in ("higher_is_pos", "lower_is_pos"):
        higher_is_pos = fixed_direction == "higher_is_pos"
        auc = auc_high if higher_is_pos else (1.0 - auc_high)
        direction = fixed_direction
    else:
        if auc_high >= 0.5:
            higher_is_pos = True
            auc = auc_high
            direction = "higher_is_pos"
        else:
            higher_is_pos = False
            auc = 1.0 - auc_high
            direction = "lower_is_pos"

    mw_p = float(mannwhitneyu(pos, neg, alternative="two-sided").pvalue)

    # Stratified bootstrap 95% CI
    rng = np.random.default_rng(seed)
    boot_aucs = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        bp = rng.choice(pos, size=n_pos, replace=True)
        bn = rng.choice(neg, size=n_neg, replace=True)
        boot_aucs[b] = _auroc_directed(bp, bn, higher_is_pos)
    ci_lo, ci_hi = np.percentile(boot_aucs, [2.5, 97.5])

    # Threshold sweep across exact midpoints & boundary values
    uniq = np.sort(np.unique(np.concatenate([pos, neg])))
    if len(uniq) == 1:
        cands = [float(uniq[0]) - 1e-6, float(uniq[0]), float(uniq[0]) + 1e-6]
    else:
        mids = 0.5 * (uniq[:-1] + uniq[1:])
        cands = [float(uniq[0]) - 1e-6] + [float(m) for m in mids] + [float(uniq[-1]) + 1e-6]
        # Also include exact unique values for discrete metrics
        cands = sorted(set(cands + [float(u) for u in uniq]))

    evals = []
    for thr in cands:
        if higher_is_pos:
            tp = int(np.sum(pos >= thr))
            fp = int(np.sum(neg >= thr))
        else:
            tp = int(np.sum(pos <= thr))
            fp = int(np.sum(neg <= thr))
        fn = n_pos - tp
        tn = n_neg - fp
        tpr = tp / n_pos
        fpr = fp / n_neg
        fnr = fn / n_pos
        j = tpr - fpr
        evals.append((j, -fpr, tpr, thr, tp, fp, tn, fn, fpr, fnr))

    # 1. Youden-J optimum
    best_y = max(evals, key=lambda x: (round(x[0], 12), round(x[1], 12)))
    # 2. Low-FNR <= 0.10 triage cutoff (minimize FPR subject to FNR <= 0.10)
    low_fnr_cands = [e for e in evals if e[9] <= 0.10 + 1e-12]
    if low_fnr_cands:
        # Lowest FPR, then highest TPR (lowest FNR), then tightest cutoff
        best_l = min(low_fnr_cands, key=lambda x: (round(x[8], 12), round(x[9], 12), -x[0]))
    else:
        best_l = min(evals, key=lambda x: (round(x[9], 12), round(x[8], 12)))

    return {
        "task": task,
        "dataset": dataset,
        "method": method,
        "direction": direction,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "pos_mean_sd": _mean_sd(pos),
        "neg_mean_sd": _mean_sd(neg),
        "auroc": f"{auc:.4f}",
        "auroc_ci95_lo": f"{float(ci_lo):.4f}",
        "auroc_ci95_hi": f"{float(ci_hi):.4f}",
        "auroc_95ci": f"{auc:.3f} [{float(ci_lo):.3f}-{float(ci_hi):.3f}]",
        "mw_p": f"{mw_p:.4g}",
        "spearman_rho": f"{rho_val:.4f}" if math.isfinite(rho_val) else "nan",
        "spearman_p": f"{sp_p_val:.4g}" if math.isfinite(sp_p_val) else "nan",
        "opt_thresh_youden": f"{best_y[3]:.4f}",
        "tp_youden": best_y[4],
        "fp_youden": best_y[5],
        "tn_youden": best_y[6],
        "fn_youden": best_y[7],
        "fpr_youden": f"{best_y[8]:.4f}",
        "fnr_youden": f"{best_y[9]:.4f}",
        "opt_thresh_lowfnr10": f"{best_l[3]:.4f}",
        "tp_lowfnr10": best_l[4],
        "fp_lowfnr10": best_l[5],
        "tn_lowfnr10": best_l[6],
        "fn_lowfnr10": best_l[7],
        "fpr_lowfnr10": f"{best_l[8]:.4f}",
        "fnr_lowfnr10": f"{best_l[9]:.4f}",
        "runtime_sec_per_struct": f"{runtime_sec_per_struct:.3f}" if math.isfinite(runtime_sec_per_struct) else "NA",
    }


SUMMARY_FIELDS = [
    "task", "dataset", "method", "direction", "n_pos", "n_neg",
    "pos_mean_sd", "neg_mean_sd",
    "auroc", "auroc_ci95_lo", "auroc_ci95_hi", "auroc_95ci",
    "mw_p", "spearman_rho", "spearman_p",
    "opt_thresh_youden", "tp_youden", "fp_youden", "tn_youden", "fn_youden", "fpr_youden", "fnr_youden",
    "opt_thresh_lowfnr10", "tp_lowfnr10", "fp_lowfnr10", "tn_lowfnr10", "fn_lowfnr10", "fpr_lowfnr10", "fnr_lowfnr10",
    "runtime_sec_per_struct",
]


def write_summary_tsv(path: Path, rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY_FIELDS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
