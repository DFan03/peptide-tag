#!/usr/bin/env python3
"""Unit tests for xval_sota manifest integrity and AUROC/FPR/FNR statistical engine."""

import csv
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compute_fpr_fnr_summary import (
    _confusion_at_threshold,
    _find_thresholds,
    _roc_auc_exact,
)

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_roc_auc_and_confusion_exact():
    y = np.array([1, 1, 1, 0, 0, 0])
    s = np.array([0.9, 0.8, 0.7, 0.3, 0.2, 0.1])
    assert _roc_auc_exact(y, s) == 1.0
    cm = _confusion_at_threshold(y, s, 0.5, "higher_is_pos")
    assert cm["tp"] == 3 and cm["tn"] == 3 and cm["fp"] == 0 and cm["fn"] == 0
    assert cm["fpr"] == 0.0 and cm["fnr"] == 0.0

    best_j, best_r = _find_thresholds(y, s, "higher_is_pos")
    assert best_j["fpr"] == 0.0 and best_j["fnr"] == 0.0
    assert best_r["fnr"] <= 0.10


def test_lower_is_pos_direction():
    y = np.array([1, 1, 0, 0])
    raw = np.array([0.0, 0.1, 1.5, 2.0])
    assert _roc_auc_exact(y, -raw) == 1.0
    best_j, _ = _find_thresholds(y, raw, "lower_is_pos")
    assert best_j["tp"] == 2 and best_j["tn"] == 2 and best_j["fpr"] == 0.0 and best_j["fnr"] == 0.0


def test_manifest_strict_separation_and_snoop_e56():
    man_p = REPO_ROOT / "results" / "xval_sota" / "master_benchmark_manifest.tsv"
    if not man_p.exists():
        return
    rows = list(csv.DictReader(man_p.open(), delimiter="\t"))
    wet = [r for r in rows if r["dataset"] == "REAL_WETLAB_N22"]
    internal = [r for r in rows if r["dataset"] == "INTERNAL_MD_PROBE"]
    assert len(wet) == 22
    assert len(internal) >= 15
    for r in wet:
        if r["control_id"] in ("ctl_snoop", "ctl_snoopjr_snoopc"):
            assert int(r["glu_idx"]) == 56 and r["glu_expected"] == "E"
    for r in internal:
        assert r["cat_axis1a"] == "" and r["cat_axis1b"] == ""
