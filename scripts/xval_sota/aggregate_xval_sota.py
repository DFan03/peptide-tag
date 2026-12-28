#!/usr/bin/env python3
"""Aggregate Pillar 2, 3, 5 cross-validations + compute Combined Ensembles into p2_p3_p5_fpr_fnr_summary.tsv."""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from xval_metrics_utils import compute_classification_metrics, write_summary_tsv  # noqa: E402


def _read_tsv(p: Path) -> list[dict[str, str]]:
    if not p.exists():
        return []
    with p.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _z_combine(rows: list[dict[str, Any]], specs: list[tuple[str, float]]) -> list[float]:
    """Compute sign-aligned z-score sum across columns [(col, sign)]."""
    if not rows:
        return []
    mat = []
    for col, sgn in specs:
        vals = [float(r.get(col, "nan")) for r in rows]
        finite = [v for v in vals if math.isfinite(v)]
        if len(finite) < 2 or np.std(finite) < 1e-12:
            z = [0.0] * len(vals)
        else:
            mu, sd = float(np.mean(finite)), float(np.std(finite))
            z = [sgn * ((v - mu) / sd) if math.isfinite(v) else 0.0 for v in vals]
        mat.append(z)
    arr = np.asarray(mat, dtype=np.float64)
    return [float(x) for x in np.mean(arr, axis=0)]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="<DATA_ROOT>/peptide_tag/results/xval_sota")
    ap.add_argument("--n22-tsv", default="<DATA_ROOT>/peptide_tag/scripts/xval_optionA/xval_panel_n22.tsv")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    all_rows: list[dict[str, Any]] = []
    for fname in ("p2_ddg_summary.tsv", "p3_solpatch_summary.tsv", "p5_conformational_summary.tsv"):
        for r in _read_tsv(out_dir / fname):
            all_rows.append(r)

    # Load panels for Combined Ensembles
    p2_panel = {(r["group"], r["item_id"]): r for r in _read_tsv(out_dir / "p2_mpnn_nll_panel.tsv")}
    p3_panel = {(r["group"], r["item_id"]): r for r in _read_tsv(out_dir / "p3_solpatch_panel.tsv")}
    p5_panel = {(r["group"], r["item_id"]): r for r in _read_tsv(out_dir / "p5_prody_panel.tsv")}
    n22_meta = {r["control_id"]: r for r in _read_tsv(Path(args.n22_tsv))}

    merged_n22 = []
    for cid, m in n22_meta.items():
        k = ("N22", cid)
        r = {**m}
        r["sol_binary_strict"] = "1" if int(m["sol_tier_ord"]) >= 2 else "0"
        r["sol_binary_all"] = "1" if int(m["sol_tier_ord"]) == 3 else "0"
        if k in p2_panel:
            r.update(p2_panel[k])
        if k in p3_panel:
            r.update(p3_panel[k])
        if k in p5_panel:
            r.update(p5_panel[k])
        merged_n22.append(r)

    seen_seq = set()
    merged_uniq = []
    for r in merged_n22:
        if r["catcher_seq"] not in seen_seq:
            seen_seq.add(r["catcher_seq"])
            merged_uniq.append(r)

    # Combined Ensembles (physically non-inverted components)
    ensembles = [
        (
            "ENSEMBLE_P3_Tier0_Core (CamSol_min7 + q7.4 + cleft_hyd_SASA)",
            [("CamSol_min7", +1.0), ("q7_4", -1.0), ("cleft_hyd_SASA_A2", -1.0)],
            0.25,
        ),
        (
            "ENSEMBLE_P3_Clean_Sol (CamSol_min7 + CamSol_struct_SP + q7.4 + pI)",
            [("CamSol_min7", +1.0), ("CamSol_struct_SP", +1.0), ("q7_4", -1.0), ("pI", -1.0)],
            0.30,
        ),
        (
            "ENSEMBLE_P3_Full (CamSol_min7 + CamSol_struct_SP + q7.4 + cleft_hyd + A3D_nc + dLL_sol_surf)",
            [
                ("CamSol_min7", +1.0),
                ("CamSol_struct_SP", +1.0),
                ("q7_4", -1.0),
                ("cleft_hyd_SASA_A2", -1.0),
                ("A3D_noncleft_max", -1.0),
                ("delta_ll_sol_surf", +1.0),
            ],
            2.0,
        ),
    ]

    for ds_name, sub in [("N22_all22", merged_n22), ("N22_uniq_catcher", merged_uniq)]:
        for lcol, task in [("sol_binary_strict", "sol_strict_insol"), ("sol_binary_all", "sol_incl_lowyield")]:
            labs = [int(r[lcol]) for r in sub]
            for ename, espec, ert in ensembles:
                scores = _z_combine(sub, espec)
                all_rows.append(
                    compute_classification_metrics(
                        scores, labs, task=task, dataset=ds_name, method=ename,
                        runtime_sec_per_struct=ert,
                    )
                )

    # Combined stickiness ensemble (APBS/DH neg patch + beta-edge anionic + unsat beta-edge HB)
    sticky_rows = [r for r in _read_tsv(out_dir / "p3_solpatch_panel.tsv") if r.get("sticky_clean_label") in ("0", "1")]
    if sticky_rows:
        labs_s = [int(r["sticky_clean_label"]) for r in sticky_rows]
        s_scores = _z_combine(
            sticky_rows,
            [
                ("apbs_nc_max_neg_patch_A2", -1.0),
                ("n_anionic_beta_edge_res", -1.0),
                ("n_unprot_beta_edge_hb", -1.0),
            ],
        )
        all_rows.append(
            compute_classification_metrics(
                s_scores, labs_s, task="clean_vs_b3_sticky", dataset="Stickiness_Probe_7",
                method="ENSEMBLE_P3_StickySink_APBS (APBS_nc_neg + AnionicBetaEdge + UnsatBetaHB)",
                runtime_sec_per_struct=2.0,
            )
        )
        dh_scores = _z_combine(
            sticky_rows,
            [
                ("dh_max_neg_patch_A2", -1.0),
                ("n_anionic_beta_edge_res", -1.0),
            ],
        )
        all_rows.append(
            compute_classification_metrics(
                dh_scores, labs_s, task="clean_vs_b3_sticky", dataset="Stickiness_Probe_7",
                method="ENSEMBLE_P3_StickySink_DH150mM (dh_max_neg_patch + AnionicBetaEdge)",
                runtime_sec_per_struct=0.1,
                fixed_direction="higher_is_pos",
            )
        )

    out_path = out_dir / "p2_p3_p5_fpr_fnr_summary.tsv"
    write_summary_tsv(out_path, all_rows)
    print(f"[AGG DONE] Wrote {len(all_rows)} rows to {out_path}", flush=True)


if __name__ == "__main__":
    main()
