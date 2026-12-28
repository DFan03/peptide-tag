#!/usr/bin/env python3
"""
Build the unified 3-way head-to-head calibration table (AF3 vs Boltz-2 vs Chai-1)
across Axis 1 (holo catalysis/binding), Axis 2 (apo/apo2x monomericity + GBn2 MM-GBSA
+ 84-aa Spy001 dN1dC2), and Axis 3 (HaloTag7SS & sfGFP LoopA steric clash).

Pure CSV/TSV aggregation & statistical evaluation (CPU-light, zero GPU calls).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from collections import defaultdict
from pathlib import Path
from typing import Any


# Quantitative k2 (M^-1 s^-1) ground truth for Spearman correlation
# Excludes qualitative-only or dead knockouts where noted
QUANT_K2_MAP: dict[str, float] = {
    "ctl_spy003": 5.5e5,
    "ctl_lemon": 6.0e5,         # >5.5e5 faster than SC003/ST002 (Hammerschmid 2026)
    "ctl_spy001": 1.55e3,       # 1.4e3 to 1.7e3 (Zakeri 2012)
    "ctl_spy001_dN1dC2": 1.55e3,
    "ctl_dog": 760.0,           # Keeble 2022
    "ctl_sdy_dang_short": 75.0, # Tan 2016
    "ctl_dog_r2c": 30.0,        # Keeble 2022
    "ctl_r2": 3.0,              # Keeble 2022
    "ctl_spy001_sdytag": 1.0,   # Tan 2016 cross-pair
    "ctl_dnipb2_split": 0.1,    # ~15% 24h in 1.5M TMAO 37C (Tezcan 2025)
    "ctl_dnipb1_split": 0.0,    # 0% split yield in 1.5M TMAO 37C (Tezcan 2025)
}

# Binary Axis-1 reactivity/activity ground truth:
# 1 = active/moderate spontaneous covalent pair (k2 >= 30 or RT-active cognate)
# 0 = dead/non-reactive/stalled/autoinhibited/shuttle-impaired (< 5 M^-1 s^-1 or trace/crash)
AXIS1_BINARY_LABEL: dict[str, int] = {
    "ctl_spy003": 1,
    "ctl_lemon": 1,
    "ctl_spy001": 1,
    "ctl_spy001_dN1dC2": 1,
    "ctl_dog": 1,
    "ctl_snoop": 1,
    "ctl_snoopjr_snoopc": 1,
    "ctl_sdy_dang_short": 1,
    "ctl_dog_r2c": 1,
    # Impaired / stalled / dead / non-binding
    "ctl_sdy_dang_long": 0,
    "ctl_sdy_wt_short": 0,
    "ctl_spy001_e77d": 0,
    "ctl_spy001_f75v_f92a_i3y": 0,
    "ctl_spy001_sdytag": 0,
    "ctl_r2": 0,
    "ctl_dnipb2_split": 0,
    "ctl_dnipb1_split": 0,
    "ctl_3kptN": 0,
    "ctl_lemon_dead": 0,
    "ctl_snoopjr_dogc_nonreactive": 0,
}

# Strict binding-vs-dead subset (excludes intact-affinity shuttle knockouts like e77d or slow-but-folding variants)
AXIS1_BINDING_LABEL: dict[str, int] = {
    "ctl_spy003": 1,
    "ctl_lemon": 1,
    "ctl_spy001": 1,
    "ctl_spy001_dN1dC2": 1,
    "ctl_dog": 1,
    "ctl_snoop": 1,
    "ctl_snoopjr_snoopc": 1,
    "ctl_sdy_dang_short": 1,
    "ctl_dog_r2c": 1,
    "ctl_r2": 0,
    "ctl_dnipb2_split": 0,
    "ctl_dnipb1_split": 0,
    "ctl_lemon_dead": 0,
    "ctl_snoopjr_dogc_nonreactive": 0,
}

# Axis-2 monomericity & soluble expression ground truth:
# 1 = verified soluble monomeric catcher in solution
# 0 = verified insoluble / precipitates in E. coli
AXIS2_MONOMER_LABEL: dict[str, int] = {
    "ctl_spy001_dN1dC2": 1,
    "ctl_spy001": 1,
    "ctl_spy003": 1,
    "ctl_dog": 1,
    "ctl_lemon": 1,
    "ctl_snoop": 1,
    "ctl_sdy_dang_short": 1,
    "ctl_sdy_dang_long": 1,
    "ctl_sdy_wt_short": 1,
    "ctl_dnipb1_split": 1,
    "ctl_dnipb2_split": 1,
    "ctl_spy001_e77d": 1,
    "ctl_r2": 0,
    "ctl_3kptN": 0,
}

AXIS1_ORDER = [
    "ctl_spy003",
    "ctl_lemon",
    "ctl_spy001",
    "ctl_spy001_dN1dC2",
    "ctl_dog",
    "ctl_snoop",
    "ctl_snoopjr_snoopc",
    "ctl_sdy_dang_short",
    "ctl_dog_r2c",
    "ctl_sdy_dang_long",
    "ctl_sdy_wt_short",
    "ctl_spy001_e77d",
    "ctl_spy001_f75v_f92a_i3y",
    "ctl_spy001_sdytag",
    "ctl_r2",
    "ctl_dnipb2_split",
    "ctl_dnipb1_split",
    "ctl_3kptN",
    "ctl_lemon_dead",
    "ctl_snoopjr_dogc_nonreactive",
    "ctl_9n2x_proxy",
]

AXIS2_ORDER = [
    "ctl_spy001_dN1dC2",
    "ctl_spy001",
    "ctl_spy003",
    "ctl_dog",
    "ctl_lemon",
    "ctl_snoop",
    "ctl_sdy_dang_short",
    "ctl_sdy_dang_long",
    "ctl_sdy_wt_short",
    "ctl_dnipb1_split",
    "ctl_dnipb2_split",
    "ctl_spy001_e77d",
    "ctl_r2",
    "ctl_3kptN",
    "ctl_9n2x_proxy",
]

AXIS3_SPECS = [
    ("HaloTag7SS", "ctl_dog", 1),
    ("HaloTag7SS", "ctl_spy003", 0),
    ("HaloTag7SS", "ctl_snoop", None),
    ("HaloTag7SS", "ctl_snoopjr_snoopc", None),
    ("sfGFP_LoopA", "ctl_dog", 1),
    ("sfGFP_LoopA", "ctl_spy003", 0),
    ("sfGFP_LoopA", "ctl_snoop", None),
    ("sfGFP_LoopA", "ctl_snoopjr_snoopc", None),
]


def _f(val: Any) -> float:
    try:
        v = float(val)
        return v
    except (TypeError, ValueError):
        return float("nan")


def _fmt(val: Any) -> str:
    if val is None:
        return "NA"
    if isinstance(val, float):
        return "nan" if math.isnan(val) else f"{val:.4f}"
    return str(val)


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def compute_auroc(scores: list[float], labels: list[int], higher_is_pos: bool = True) -> float:
    """Exact tie-aware Mann-Whitney / Wilcoxon AUROC without external dependencies."""
    pairs = [
        (s if higher_is_pos else -s, y)
        for s, y in zip(scores, labels)
        if s is not None and math.isfinite(s) and y in (0, 1)
    ]
    pos = [s for s, y in pairs if y == 1]
    neg = [s for s, y in pairs if y == 0]
    if not pos or not neg:
        return float("nan")
    wins = 0.0
    for sp in pos:
        for sn in neg:
            if sp > sn:
                wins += 1.0
            elif sp == sn:
                wins += 0.5
    return wins / (len(pos) * len(neg))


def _average_ranks(vals: list[float]) -> list[float]:
    n = len(vals)
    indexed = sorted(enumerate(vals), key=lambda kv: kv[1])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i + 1
        while j < n and indexed[j][1] == indexed[i][1]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        for k in range(i, j):
            ranks[indexed[k][0]] = avg_rank
        i = j
    return ranks


def compute_spearman(xs: list[float], ys: list[float]) -> float:
    pairs = [
        (x, y)
        for x, y in zip(xs, ys)
        if x is not None and y is not None and math.isfinite(x) and math.isfinite(y)
    ]
    n = len(pairs)
    if n < 3:
        return float("nan")
    rx = _average_ranks([p[0] for p in pairs])
    ry = _average_ranks([p[1] for p in pairs])
    mx = sum(rx) / n
    my = sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    denx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    deny = math.sqrt(sum((b - my) ** 2 for b in ry))
    if denx == 0 or deny == 0:
        return float("nan")
    return num / (denx * deny)


def summarize_af3(af3_rows: list[dict[str, str]], af3_gbn2_rows: list[dict[str, str]]) -> dict[str, Any]:
    by_job: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in af3_rows:
        by_job[r["job_id"]].append(r)

    gbn2_primary: dict[str, dict[str, str]] = {}
    for r in af3_gbn2_rows:
        if r.get("axis") == "Axis2_apo2x" and r.get("is_primary") == "1":
            gbn2_primary[r["control_id"]] = r

    holo: dict[str, dict[str, Any]] = {}
    apo1x: dict[str, dict[str, Any]] = {}
    apo2x: dict[str, dict[str, Any]] = {}
    loop: dict[tuple[str, str], dict[str, Any]] = {}

    for jid, rs in by_job.items():
        axis = rs[0]["axis"]
        cid = rs[0]["control_id"]
        if axis == "Axis1_holo":
            best_iptm = max(rs, key=lambda x: (_f(x["iptm"]), _f(x["ipsae"]), _f(x["ranking_score"])))
            best_ipsae = max(rs, key=lambda x: (_f(x["ipsae"]), _f(x["iptm"]), _f(x["ranking_score"])))
            best_ptm = max(rs, key=lambda x: _f(x["ptm"]))
            best_rank = max(rs, key=lambda x: _f(x["ranking_score"]))
            # Use best_ipsae as primary model for geometry (or best_iptm if ipsae==0)
            prim = best_ipsae if _f(best_ipsae["ipsae"]) > 0 else best_iptm
            holo[cid] = {
                "n_samples": len(rs),
                "best_iptm": _f(best_iptm["iptm"]),
                "best_ipsae": _f(best_ipsae["ipsae"]),
                "best_ptm": _f(best_ptm["ptm"]),
                "best_rank": _f(best_rank["ranking_score"]),
                "d_lys_asx_A": _f(prim["d_lys_asx_A"]),
                "d_glu_asx_A": _f(prim["d_glu_asx_A"]),
                "burgi_dunitz_deg": _f(prim["burgi_dunitz_deg"]),
                "n_cat_lt5A": max(int(float(x["n_cat_lt5A"])) for x in rs),
            }
        elif axis == "Axis2_apo":
            best = max(rs, key=lambda x: (_f(x["ranking_score"]), _f(x["ptm"])))
            apo1x[cid] = {"ptm": _f(best["ptm"]), "best_ptm": max(_f(x["ptm"]) for x in rs)}
        elif axis == "Axis2_apo2x":
            best_iptm = max(rs, key=lambda x: (_f(x["iptm"]), _f(x["ipsae"]), _f(x["ranking_score"])))
            best_ipsae = max(rs, key=lambda x: (_f(x["ipsae"]), _f(x["iptm"]), _f(x["ranking_score"])))
            best_ptm = max(rs, key=lambda x: _f(x["ptm"]))
            g = gbn2_primary.get(cid, {})
            rg_ratio = _f(g.get("rg_ratio"))
            apo2x[cid] = {
                "iptm": _f(best_iptm["iptm"]),
                "ipsae": _f(best_ipsae["ipsae"]),
                "ptm": _f(best_ptm["ptm"]),
                "rg_ratio": rg_ratio,
                "n_acidic_oo_lt6A": _f(g.get("n_acidic_oo_lt6A")),
                "min_acidic_oo_A": _f(g.get("min_acidic_oo_A")),
                "dg_bind_gbn2_kcal": _f(g.get("dg_bind_gbn2_kcal")),
                "domain_swap": 1 if math.isfinite(rg_ratio) and rg_ratio > 1.10 else (0 if math.isfinite(rg_ratio) else None),
            }
        elif axis == "Axis3_loop":
            host = "HaloTag7SS" if "_halo_" in jid else "sfGFP_LoopA"
            best_iptm = max(rs, key=lambda x: (_f(x["iptm"]), _f(x["ipsae"])))
            best_ipsae = max(rs, key=lambda x: (_f(x["ipsae"]), _f(x["iptm"])))
            best_ptm = max(rs, key=lambda x: _f(x["ptm"]))
            prim = best_ipsae if _f(best_ipsae["ipsae"]) > 0 else best_iptm
            loop[(host, cid)] = {
                "best_iptm": _f(best_iptm["iptm"]),
                "best_ipsae": _f(best_ipsae["ipsae"]),
                "best_ptm": _f(best_ptm["ptm"]),
                "d_lys_asx_A": _f(prim["d_lys_asx_A"]),
                "host_core_rmsd_A": _f(prim["host_core_rmsd_A"]),
                "heavy_clashes_lt2p2A": _f(prim["heavy_clashes_lt2p2A"]),
            }

    return {"holo": holo, "apo1x": apo1x, "apo2x": apo2x, "loop": loop}


def summarize_boltz2(
    b1_rows: list[dict[str, str]],
    b2_rows: list[dict[str, str]],
    b1_gbn2_rows: list[dict[str, str]],
    b2_gbn2_rows: list[dict[str, str]],
) -> dict[str, Any]:
    holo: dict[str, dict[str, Any]] = {}
    apo1x: dict[str, dict[str, Any]] = {}
    apo2x: dict[str, dict[str, Any]] = {}
    loop: dict[tuple[str, str], dict[str, Any]] = {}

    # Aggregate GBn2 MM-GBSA by run_id (pick is_best_iptm == True, fallback max iptm)
    gbn2_by_run: dict[str, dict[str, str]] = {}
    for src in (b1_gbn2_rows, b2_gbn2_rows):
        grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
        for r in src:
            if r.get("mode") == "apo2x":
                grouped[r["run_id"]].append(r)
        for rid, rs in grouped.items():
            best = next((x for x in rs if x.get("is_best_iptm") in ("True", "1", "true")), None)
            if best is None:
                best = max(rs, key=lambda x: _f(x["iptm"]))
            gbn2_by_run[rid] = best

    # Parse v1 (20 jobs)
    for r in b1_rows:
        cid = r["control_name"]
        mode = r["mode"]
        if mode == "holo":
            holo[cid] = {
                "n_samples": int(float(r["n_samples"])),
                "best_iptm": _f(r["best_iptm"]),
                "best_ipsae": float("nan"),
                "best_ptm": _f(r["best_ptm"]),
                "best_rank": _f(r["best_conf"]),
                "d_lys_asx_A": _f(r["d_cat_best_iptm"]),
                "d_glu_asx_A": _f(r["d_glu_cat"]),
                "burgi_dunitz_deg": float("nan"),
                "n_cat_lt5A": int(float(r["n_cat_lt5A"])),
            }
        elif mode == "apo":
            apo1x[cid] = {"ptm": _f(r["best_ptm"]), "best_ptm": _f(r["best_ptm"])}
        elif mode == "apo2x":
            g = gbn2_by_run.get(r["run_id"], {})
            rg_ratio = _f(g.get("rg_ratio"))
            apo2x[cid] = {
                "iptm": _f(r["best_iptm"]),
                "ipsae": float("nan"),
                "ptm": _f(r["best_ptm"]),
                "rg_ratio": rg_ratio,
                "n_acidic_oo_lt6A": _f(g.get("n_acidic_oo_lt6A")),
                "min_acidic_oo_A": _f(g.get("min_acidic_oo_A")),
                "dg_bind_gbn2_kcal": _f(g.get("dg_bind_gbn2_kcal")),
                "domain_swap": 1 if math.isfinite(rg_ratio) and rg_ratio > 1.10 else (0 if math.isfinite(rg_ratio) else None),
            }
        elif mode == "halotag_loop":
            loop[("HaloTag7SS", cid)] = {
                "best_iptm": _f(r["best_iptm"]),
                "best_ipsae": float("nan"),
                "best_ptm": _f(r["best_ptm"]),
                "d_lys_asx_A": _f(r["d_cat_best_iptm"]),
                "host_core_rmsd_A": float("nan"),
                "heavy_clashes_lt2p2A": float("nan"),
            }

    # Parse v2 (63 jobs)
    for r in b2_rows:
        cid = r["control_id"]
        st = r["state"]
        if st == "holo_complex":
            holo[cid] = {
                "n_samples": int(float(r["n_samples"])),
                "best_iptm": _f(r["best_iptm_score"]),
                "best_ipsae": float("nan"),
                "best_ptm": _f(r["best_iptm_ptm"]),
                "best_rank": _f(r["best_conf_score"]),
                "d_lys_asx_A": _f(r["best_iptm_d_lys_asx_A"]),
                "d_glu_asx_A": _f(r["best_iptm_d_glu_asx_A"]),
                "burgi_dunitz_deg": float("nan"),
                "n_cat_lt5A": int(float(r["n_cat_lt5A"])),
            }
        elif st == "apo_monomer":
            apo1x[cid] = {"ptm": _f(r["best_iptm_ptm"]), "best_ptm": _f(r["best_iptm_ptm"])}
        elif st == "apo_homodimer":
            g = gbn2_by_run.get(r["target"], {})
            rg_ratio = _f(g.get("rg_ratio"))
            apo2x[cid] = {
                "iptm": _f(r["best_iptm_score"]),
                "ipsae": float("nan"),
                "ptm": _f(r["best_iptm_ptm"]),
                "rg_ratio": rg_ratio,
                "n_acidic_oo_lt6A": _f(g.get("n_acidic_oo_lt6A")),
                "min_acidic_oo_A": _f(g.get("min_acidic_oo_A")),
                "dg_bind_gbn2_kcal": _f(g.get("dg_bind_gbn2_kcal")),
                "domain_swap": 1 if math.isfinite(rg_ratio) and rg_ratio > 1.10 else (0 if math.isfinite(rg_ratio) else None),
            }
        elif st == "sfgfp_loopA_complex":
            loop[("sfGFP_LoopA", cid)] = {
                "best_iptm": _f(r["best_iptm_score"]),
                "best_ipsae": float("nan"),
                "best_ptm": _f(r["best_iptm_ptm"]),
                "d_lys_asx_A": _f(r["best_iptm_d_lys_asx_A"]),
                "host_core_rmsd_A": float("nan"),
                "heavy_clashes_lt2p2A": float("nan"),
            }

    return {"holo": holo, "apo1x": apo1x, "apo2x": apo2x, "loop": loop}


def summarize_chai1(chai_rows: list[dict[str, str]], chai_gbn2_rows: list[dict[str, str]]) -> dict[str, Any]:
    by_job: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in chai_rows:
        by_job[r["job_id"]].append(r)

    gbn2_primary: dict[str, dict[str, str]] = {}
    for r in chai_gbn2_rows:
        if r.get("is_primary") == "1":
            gbn2_primary[r["control_id"]] = r

    holo: dict[str, dict[str, Any]] = {}
    apo1x: dict[str, dict[str, Any]] = {}
    apo2x: dict[str, dict[str, Any]] = {}
    loop: dict[tuple[str, str], dict[str, Any]] = {}

    for jid, rs in by_job.items():
        axis = rs[0]["axis"]
        cid = rs[0]["control_id"]
        if cid == "ctl_snoop_apo":
            cid = "ctl_snoop"  # align SnoopCatcher_apo on ctl_snoop Axis2 row
        if axis == "Axis1_holo":
            best_iptm = max(rs, key=lambda x: (_f(x["iptm"]), _f(x["ipsae"]), _f(x["aggregate_score"])))
            best_ipsae = max(rs, key=lambda x: (_f(x["ipsae"]), _f(x["iptm"]), _f(x["aggregate_score"])))
            best_ptm = max(rs, key=lambda x: _f(x["ptm"]))
            best_rank = max(rs, key=lambda x: _f(x["aggregate_score"]))
            prim = best_ipsae if _f(best_ipsae["ipsae"]) > 0 else best_iptm
            holo[cid] = {
                "n_samples": len(rs),
                "best_iptm": _f(best_iptm["iptm"]),
                "best_ipsae": _f(best_ipsae["ipsae"]),
                "best_ptm": _f(best_ptm["ptm"]),
                "best_rank": _f(best_rank["aggregate_score"]),
                "d_lys_asx_A": _f(prim["d_lys_asx_A"]),
                "d_glu_asx_A": _f(prim["d_glu_asx_A"]),
                "burgi_dunitz_deg": _f(prim["burgi_dunitz_deg"]),
                "n_cat_lt5A": max(int(float(x["n_cat_lt5A"])) for x in rs),
            }
        elif axis == "Axis2_apo":
            best = max(rs, key=lambda x: (_f(x["aggregate_score"]), _f(x["ptm"])))
            apo1x[cid] = {"ptm": _f(best["ptm"]), "best_ptm": max(_f(x["ptm"]) for x in rs)}
        elif axis == "Axis2_apo2x":
            best_iptm = max(rs, key=lambda x: (_f(x["iptm"]), _f(x["ipsae"]), _f(x["aggregate_score"])))
            best_ipsae = max(rs, key=lambda x: (_f(x["ipsae"]), _f(x["iptm"]), _f(x["aggregate_score"])))
            best_ptm = max(rs, key=lambda x: _f(x["ptm"]))
            g = gbn2_primary.get(cid, {})
            rg_ratio = _f(g.get("rg_ratio"))
            apo2x[cid] = {
                "iptm": _f(best_iptm["iptm"]),
                "ipsae": _f(best_ipsae["ipsae"]),
                "ptm": _f(best_ptm["ptm"]),
                "rg_ratio": rg_ratio,
                "n_acidic_oo_lt6A": _f(g.get("n_acidic_oo_lt6A")),
                "min_acidic_oo_A": _f(g.get("min_acidic_oo_A")),
                "dg_bind_gbn2_kcal": _f(g.get("dg_bind_gbn2_kcal")),
                "domain_swap": 1 if math.isfinite(rg_ratio) and rg_ratio > 1.10 else (0 if math.isfinite(rg_ratio) else None),
            }
        elif axis == "Axis3_loop":
            host = "HaloTag7SS" if "_halo_" in jid else "sfGFP_LoopA"
            best_iptm = max(rs, key=lambda x: (_f(x["iptm"]), _f(x["ipsae"])))
            best_ipsae = max(rs, key=lambda x: (_f(x["ipsae"]), _f(x["iptm"])))
            best_ptm = max(rs, key=lambda x: _f(x["ptm"]))
            prim = best_ipsae if _f(best_ipsae["ipsae"]) > 0 else best_iptm
            loop[(host, cid)] = {
                "best_iptm": _f(best_iptm["iptm"]),
                "best_ipsae": _f(best_ipsae["ipsae"]),
                "best_ptm": _f(best_ptm["ptm"]),
                "d_lys_asx_A": _f(prim["d_lys_asx_A"]),
                "host_core_rmsd_A": _f(prim["host_core_rmsd_A"]),
                "heavy_clashes_lt2p2A": _f(prim["heavy_clashes_lt2p2A"]),
            }

    return {"holo": holo, "apo1x": apo1x, "apo2x": apo2x, "loop": loop}


def build_unified_rows(
    controls_meta: dict[str, dict[str, Any]],
    af3: dict[str, Any],
    b2: dict[str, Any],
    ch: dict[str, Any],
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []

    def _p_holo(pdata: dict[str, Any], cid: str, prefix: str) -> dict[str, Any]:
        d = pdata["holo"].get(cid, {})
        return {
            f"{prefix}_n_samples": d.get("n_samples", "NA"),
            f"{prefix}_best_iptm": d.get("best_iptm", float("nan")),
            f"{prefix}_best_ipsae": d.get("best_ipsae", float("nan")),
            f"{prefix}_best_ptm": d.get("best_ptm", float("nan")),
            f"{prefix}_best_rank": d.get("best_rank", float("nan")),
            f"{prefix}_d_lys_asx_A": d.get("d_lys_asx_A", float("nan")),
            f"{prefix}_d_glu_asx_A": d.get("d_glu_asx_A", float("nan")),
            f"{prefix}_burgi_dunitz_deg": d.get("burgi_dunitz_deg", float("nan")),
            f"{prefix}_n_cat_lt5A": d.get("n_cat_lt5A", "NA"),
        }

    # Axis 1 rows
    common13 = {
        cid for cid in AXIS1_ORDER
        if cid in af3["holo"] and cid in b2["holo"] and cid in ch["holo"]
    }
    for cid in AXIS1_ORDER:
        meta = controls_meta.get(cid, {})
        k2_val = QUANT_K2_MAP.get(cid, float("nan"))
        log10_k2 = math.log10(max(k2_val, 1e-3)) if math.isfinite(k2_val) else float("nan")
        row: dict[str, Any] = {
            "axis": "Axis1_holo",
            "condition": "holo",
            "control_id": cid,
            "chemistry": meta.get("chemistry", "NA"),
            "gt_label": AXIS1_BINARY_LABEL.get(cid, "NA"),
            "gt_binding_label": AXIS1_BINDING_LABEL.get(cid, "NA"),
            "in_common_3way": 1 if cid in common13 else 0,
            "exp_k2_M_1_s_1": k2_val,
            "exp_log10_k2": log10_k2,
            "gt_notes": meta.get("k2_M_1_s_1", meta.get("role", "")),
        }
        row.update(_p_holo(af3, cid, "af3"))
        row.update(_p_holo(b2, cid, "boltz2"))
        row.update(_p_holo(ch, cid, "chai1"))
        # Placeholder Axis2/3 cols for flat rectangular TSV
        rows.append(row)

    # Axis 2 rows
    for cid in AXIS2_ORDER:
        meta = controls_meta.get(cid, {})
        row = {
            "axis": "Axis2_apo",
            "condition": "apo1x_apo2x",
            "control_id": cid,
            "chemistry": meta.get("chemistry", "NA"),
            "gt_label": AXIS2_MONOMER_LABEL.get(cid, "NA"),
            "gt_binding_label": "NA",
            "in_common_3way": 1 if (cid in af3["apo2x"] and cid in b2["apo2x"] and cid in ch["apo2x"]) else 0,
            "exp_k2_M_1_s_1": float("nan"),
            "exp_log10_k2": float("nan"),
            "gt_notes": meta.get("solubility_label", meta.get("role", "")),
        }
        for prefix, pdata in (("af3", af3), ("boltz2", b2), ("chai1", ch)):
            a1 = pdata["apo1x"].get(cid, {})
            a2 = pdata["apo2x"].get(cid, {})
            h = pdata["holo"].get(cid, {})
            h_iptm = h.get("best_iptm", float("nan"))
            h_ipsae = h.get("best_ipsae", float("nan"))
            a2_iptm = a2.get("iptm", float("nan"))
            a2_ipsae = a2.get("ipsae", float("nan"))
            row[f"{prefix}_apo1x_ptm"] = a1.get("ptm", float("nan"))
            row[f"{prefix}_apo2x_iptm"] = a2_iptm
            row[f"{prefix}_apo2x_ipsae"] = a2_ipsae
            row[f"{prefix}_apo2x_ptm"] = a2.get("ptm", float("nan"))
            row[f"{prefix}_iptm_margin"] = (h_iptm - a2_iptm) if (math.isfinite(h_iptm) and math.isfinite(a2_iptm)) else float("nan")
            row[f"{prefix}_ipsae_margin"] = (h_ipsae - a2_ipsae) if (math.isfinite(h_ipsae) and math.isfinite(a2_ipsae)) else float("nan")
            row[f"{prefix}_apo2x_rg_ratio"] = a2.get("rg_ratio", float("nan"))
            row[f"{prefix}_apo2x_n_acidic_oo_lt6A"] = a2.get("n_acidic_oo_lt6A", float("nan"))
            row[f"{prefix}_apo2x_min_acidic_oo_A"] = a2.get("min_acidic_oo_A", float("nan"))
            row[f"{prefix}_apo2x_dg_bind_gbn2_kcal"] = a2.get("dg_bind_gbn2_kcal", float("nan"))
            row[f"{prefix}_apo2x_domain_swap"] = a2.get("domain_swap", "NA")
        rows.append(row)

    # Axis 3 rows
    for host, cid, lbl in AXIS3_SPECS:
        meta = controls_meta.get(cid, {})
        row = {
            "axis": "Axis3_loop",
            "condition": host,
            "control_id": cid,
            "chemistry": meta.get("chemistry", "NA"),
            "gt_label": lbl if lbl is not None else "NA",
            "gt_binding_label": "NA",
            "in_common_3way": 1 if cid in ("ctl_dog", "ctl_spy003") else 0,
            "exp_k2_M_1_s_1": float("nan"),
            "exp_log10_k2": float("nan"),
            "gt_notes": meta.get("loop_label", ""),
        }
        for prefix, pdata in (("af3", af3), ("boltz2", b2), ("chai1", ch)):
            lp = pdata["loop"].get((host, cid), {})
            row[f"{prefix}_best_iptm"] = lp.get("best_iptm", float("nan"))
            row[f"{prefix}_best_ipsae"] = lp.get("best_ipsae", float("nan"))
            row[f"{prefix}_best_ptm"] = lp.get("best_ptm", float("nan"))
            row[f"{prefix}_d_lys_asx_A"] = lp.get("d_lys_asx_A", float("nan"))
            row[f"{prefix}_host_core_rmsd_A"] = lp.get("host_core_rmsd_A", float("nan"))
            row[f"{prefix}_heavy_clashes_lt2p2A"] = lp.get("heavy_clashes_lt2p2A", float("nan"))
        rows.append(row)

    # Normalize columns across all rows
    all_cols: list[str] = []
    seen_cols: set[str] = set()
    for r in rows:
        for k in r.keys():
            if k not in seen_cols:
                seen_cols.add(k)
                all_cols.append(k)
    for r in rows:
        for c in all_cols:
            if c not in r:
                r[c] = "NA"
    return rows


def evaluate_metrics(rows: list[dict[str, Any]]) -> dict[str, Any]:
    metrics: dict[str, Any] = {"Axis1": {}, "Axis2": {}, "Axis3": {}}

    # Axis 1
    a1_rows = [r for r in rows if r["axis"] == "Axis1_holo"]
    for subset_name, filter_fn in (
        ("common_13", lambda r: r["in_common_3way"] == 1 and r["gt_label"] in (0, 1)),
        ("all_available", lambda r: r["gt_label"] in (0, 1)),
    ):
        sub = [r for r in a1_rows if filter_fn(r)]
        metrics["Axis1"][subset_name] = {}
        for pred in ("af3", "boltz2", "chai1"):
            iptm_s = [_f(r[f"{pred}_best_iptm"]) for r in sub]
            ipsae_s = [_f(r[f"{pred}_best_ipsae"]) for r in sub]
            dka_s = [_f(r[f"{pred}_d_lys_asx_A"]) for r in sub]
            lbls = [int(r["gt_label"]) for r in sub]

            # Binding subset
            b_sub = [r for r in sub if r["gt_binding_label"] in (0, 1)]
            b_iptm = [_f(r[f"{pred}_best_iptm"]) for r in b_sub]
            b_ipsae = [_f(r[f"{pred}_best_ipsae"]) for r in b_sub]
            b_lbls = [int(r["gt_binding_label"]) for r in b_sub]

            # Spearman vs log10(k2)
            k_sub = [r for r in a1_rows if math.isfinite(_f(r["exp_log10_k2"])) and math.isfinite(_f(r[f"{pred}_best_iptm"]))]
            if subset_name == "common_13":
                k_sub = [r for r in k_sub if r["in_common_3way"] == 1]
            k_vals = [_f(r["exp_log10_k2"]) for r in k_sub]

            metrics["Axis1"][subset_name][pred] = {
                "n_binary": sum(1 for x in iptm_s if math.isfinite(x)),
                "auroc_activity_iptm": round(compute_auroc(iptm_s, lbls, True), 4),
                "auroc_activity_ipsae": round(compute_auroc(ipsae_s, lbls, True), 4),
                "auroc_activity_d_lys_asx_lt": round(compute_auroc(dka_s, lbls, False), 4),
                "n_binding": sum(1 for x in b_iptm if math.isfinite(x)),
                "auroc_binding_iptm": round(compute_auroc(b_iptm, b_lbls, True), 4),
                "auroc_binding_ipsae": round(compute_auroc(b_ipsae, b_lbls, True), 4),
                "n_k2": len(k_sub),
                "spearman_log10k2_vs_iptm": round(compute_spearman([_f(r[f"{pred}_best_iptm"]) for r in k_sub], k_vals), 4),
                "spearman_log10k2_vs_ipsae": round(compute_spearman([_f(r[f"{pred}_best_ipsae"]) for r in k_sub], k_vals), 4),
                "spearman_log10k2_vs_neg_dka": round(compute_spearman([-_f(r[f"{pred}_d_lys_asx_A"]) for r in k_sub], k_vals), 4),
            }

    # Axis 2
    a2_rows = [r for r in rows if r["axis"] == "Axis2_apo"]
    a2_lbl = [r for r in a2_rows if r["gt_label"] in (0, 1)]
    for pred in ("af3", "boltz2", "chai1"):
        apo1x_ptm = [_f(r[f"{pred}_apo1x_ptm"]) for r in a2_lbl]
        lbls = [int(r["gt_label"]) for r in a2_lbl]
        pos_monomers = [r for r in a2_lbl if r["gt_label"] == 1]
        a2x_pos_iptm = [_f(r[f"{pred}_apo2x_iptm"]) for r in pos_monomers if math.isfinite(_f(r[f"{pred}_apo2x_iptm"]))]
        a2x_pos_ipsae = [_f(r[f"{pred}_apo2x_ipsae"]) for r in pos_monomers if math.isfinite(_f(r[f"{pred}_apo2x_ipsae"]))]
        a2x_pos_swap = [r for r in pos_monomers if r[f"{pred}_apo2x_domain_swap"] in (0, 1)]
        n_swaps = sum(1 for r in a2x_pos_swap if r[f"{pred}_apo2x_domain_swap"] == 1)

        # Monomer-vs-Insoluble separation via apo1x_ptm & apo2x_iptm_margin
        margins = [_f(r[f"{pred}_iptm_margin"]) for r in a2_lbl]
        # R2 vs Dog direct check
        r2_row = next((r for r in a2_rows if r["control_id"] == "ctl_r2"), None)
        dog_row = next((r for r in a2_rows if r["control_id"] == "ctl_dog"), None)
        spy84_row = next((r for r in a2_rows if r["control_id"] == "ctl_spy001_dN1dC2"), None)
        kpt_row = next((r for r in a2_rows if r["control_id"] == "ctl_3kptN"), None)

        metrics["Axis2"][pred] = {
            "n_apo1x_labeled": sum(1 for x in apo1x_ptm if math.isfinite(x)),
            "auroc_monomer_vs_insol_apo1x_ptm": round(compute_auroc(apo1x_ptm, lbls, True), 4),
            "auroc_monomer_vs_insol_iptm_margin": round(compute_auroc(margins, lbls, True), 4),
            "n_monomer_apo2x_tested": len(a2x_pos_iptm),
            "monomer_apo2x_fp_iptm_ge0p50": sum(1 for x in a2x_pos_iptm if x >= 0.50),
            "monomer_apo2x_fp_ipsae_ge0p30": sum(1 for x in a2x_pos_ipsae if x >= 0.30),
            "monomer_apo2x_domain_swaps_rg_gt1p10": f"{n_swaps}/{len(a2x_pos_swap)}",
            "spy001_84aa_apo1x_ptm": round(_f(spy84_row[f"{pred}_apo1x_ptm"]), 4) if spy84_row else None,
            "spy001_84aa_apo2x_iptm": round(_f(spy84_row[f"{pred}_apo2x_iptm"]), 4) if spy84_row else None,
            "spy001_84aa_apo2x_ipsae": round(_f(spy84_row[f"{pred}_apo2x_ipsae"]), 4) if spy84_row else None,
            "spy001_84aa_apo2x_dg_gbn2": round(_f(spy84_row[f"{pred}_apo2x_dg_bind_gbn2_kcal"]), 2) if spy84_row else None,
            "ctl_3kptN_apo1x_ptm": round(_f(kpt_row[f"{pred}_apo1x_ptm"]), 4) if kpt_row else None,
            "r2_vs_dog_apo2x_dg_diff_kcal": (
                round(_f(r2_row[f"{pred}_apo2x_dg_bind_gbn2_kcal"]) - _f(dog_row[f"{pred}_apo2x_dg_bind_gbn2_kcal"]), 2)
                if r2_row and dog_row else None
            ),
        }

    # Axis 3
    a3_rows = [r for r in rows if r["axis"] == "Axis3_loop" and r["gt_label"] in (0, 1)]
    for pred in ("af3", "boltz2", "chai1"):
        iptms = [_f(r[f"{pred}_best_iptm"]) for r in a3_rows]
        ipsaes = [_f(r[f"{pred}_best_ipsae"]) for r in a3_rows]
        dkas = [_f(r[f"{pred}_d_lys_asx_A"]) for r in a3_rows]
        lbls = [int(r["gt_label"]) for r in a3_rows]

        def _get(host: str, cid: str, col: str) -> float:
            m = next((r for r in a3_rows if r["condition"] == host and r["control_id"] == cid), None)
            return round(_f(m[col]), 4) if m else float("nan")

        metrics["Axis3"][pred] = {
            "n_labeled": sum(1 for x in iptms if math.isfinite(x)),
            "auroc_loop_iptm": round(compute_auroc(iptms, lbls, True), 4),
            "auroc_loop_ipsae": round(compute_auroc(ipsaes, lbls, True), 4),
            "auroc_loop_neg_d_lys_asx": round(compute_auroc(dkas, lbls, False), 4),
            "halo_dog_iptm": _get("HaloTag7SS", "ctl_dog", f"{pred}_best_iptm"),
            "halo_spy003_iptm": _get("HaloTag7SS", "ctl_spy003", f"{pred}_best_iptm"),
            "halo_delta_iptm_dog_minus_spy003": round(
                _get("HaloTag7SS", "ctl_dog", f"{pred}_best_iptm") - _get("HaloTag7SS", "ctl_spy003", f"{pred}_best_iptm"),
                4,
            ),
            "gfp_dog_iptm": _get("sfGFP_LoopA", "ctl_dog", f"{pred}_best_iptm"),
            "gfp_spy003_iptm": _get("sfGFP_LoopA", "ctl_spy003", f"{pred}_best_iptm"),
            "gfp_delta_iptm_dog_minus_spy003": round(
                _get("sfGFP_LoopA", "ctl_dog", f"{pred}_best_iptm") - _get("sfGFP_LoopA", "ctl_spy003", f"{pred}_best_iptm"),
                4,
            ),
        }

    return metrics


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    cols = list(rows[0].keys())
    with path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow([_fmt(r[c]) for c in cols])


def main() -> int:
    root = Path("<HOME>/protein-design/peptide_tag")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--controls-json", type=Path, default=root / "scripts/controls_v2/controls_v2_verified.json")
    ap.add_argument("--af3-tsv", type=Path, default=root / "results/controls_r2/summary_af3_r2.tsv")
    ap.add_argument("--af3-gbn2-tsv", type=Path, default=root / "results/controls_r2/af3_apo2x_gbn2_summary.tsv")
    ap.add_argument("--boltz2-v1-tsv", type=Path, default=root / "results/controls_r1/controls_v1_boltz2_summary.tsv")
    ap.add_argument("--boltz2-v2-tsv", type=Path, default=root / "results/controls_r2/summary_boltz2_v2.tsv")
    ap.add_argument("--boltz2-v1-gbn2-tsv", type=Path, default=root / "results/controls_r1/apo2x_gbn2_mmgbsa_summary.tsv")
    ap.add_argument("--boltz2-v2-gbn2-tsv", type=Path, default=root / "results/controls_r2/boltz2_v2_apo2x_gbn2_summary.tsv")
    ap.add_argument("--chai1-tsv", type=Path, default=root / "results/controls_r2/summary_chai1_r2.tsv")
    ap.add_argument("--chai1-gbn2-tsv", type=Path, default=root / "results/controls_r2/chai1_apo2x_gbn2_summary.tsv")
    ap.add_argument("--out-tsv", type=Path, default=root / "results/controls_r2/three_way_calibration_af3_boltz2_chai1.tsv")
    ap.add_argument("--out-json", type=Path, default=root / "results/controls_r2/three_way_metrics_summary.json")
    args = ap.parse_args()

    controls_list = json.loads(args.controls_json.read_text())
    controls_meta = {c["control_id"]: c for c in controls_list}
    # Inject derived control metadata
    if "ctl_spy001" in controls_meta:
        controls_meta.setdefault("ctl_spy001_dN1dC2", {
            **controls_meta["ctl_spy001"],
            "control_id": "ctl_spy001_dN1dC2",
            "catcher_name": "SpyCatcher001_dN1dC2 (84 aa)",
            "solubility_label": "soluble crystal monomer (4MLI core, 84 aa)",
            "k2_M_1_s_1": "active (~1.4e3 core)",
        })
        controls_meta.setdefault("ctl_spy001_f75v_f92a_i3y", {
            **controls_meta["ctl_spy001"],
            "control_id": "ctl_spy001_f75v_f92a_i3y",
            "k2_M_1_s_1": "impaired hydrophobic pocket triple mutant",
        })
        controls_meta.setdefault("ctl_spy001_sdytag", {
            **controls_meta["ctl_spy001"],
            "control_id": "ctl_spy001_sdytag",
            "k2_M_1_s_1": "~1.0 M^-1 s^-1 cross-pair (Tan 2016)",
        })

    af3 = summarize_af3(read_tsv(args.af3_tsv), read_tsv(args.af3_gbn2_tsv))
    b2 = summarize_boltz2(
        read_tsv(args.boltz2_v1_tsv),
        read_tsv(args.boltz2_v2_tsv),
        read_tsv(args.boltz2_v1_gbn2_tsv),
        read_tsv(args.boltz2_v2_gbn2_tsv),
    )
    ch = summarize_chai1(read_tsv(args.chai1_tsv), read_tsv(args.chai1_gbn2_tsv))

    rows = build_unified_rows(controls_meta, af3, b2, ch)
    write_tsv(args.out_tsv, rows)

    metrics = evaluate_metrics(rows)
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(metrics, indent=2) + "\n")

    print(f"Wrote {len(rows)} rows -> {args.out_tsv}")
    print(f"Wrote metrics summary -> {args.out_json}")
    print(json.dumps(metrics, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
