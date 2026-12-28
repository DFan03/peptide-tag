#!/usr/bin/env python3
"""Assemble the compact dashboard_bundle_2026-12-14.json from remote extractions + local TSVs."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


ROOT = Path("<HOME>/protein-design/peptide_tag")


def _parse_val(v: Any) -> Any:
    if v is None:
        return None
    if isinstance(v, bool):
        return v
    if isinstance(v, (int,)):
        return v
    if isinstance(v, float):
        return round(v, 4) if math.isfinite(v) else None
    s = str(v).strip()
    if s == "" or s.lower() in ("na", "nan", "inf", "-inf", "none", "null"):
        return None
    # Try int
    if re.fullmatch(r"-?\d+", s):
        return int(s)
    # Try float
    try:
        f = float(s)
        return round(f, 4) if math.isfinite(f) else None
    except ValueError:
        return s


def read_tsv(path: Path, drop_cols: set[str] | None = None, filter_fn=None) -> list[dict[str, Any]]:
    if not path.exists():
        raise FileNotFoundError(f"Missing TSV: {path}")
    drop = drop_cols or set()
    out: list[dict[str, Any]] = []
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if filter_fn and not filter_fn(row):
                continue
            item = {}
            for k, v in row.items():
                if k in drop:
                    continue
                item[k] = _parse_val(v)
            out.append(item)
    return out


def sanitize_obj(obj: Any) -> Any:
    if isinstance(obj, float):
        return round(obj, 4) if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: sanitize_obj(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize_obj(v) for v in obj]
    return obj


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-json", required=True)
    ap.add_argument("--cloud-json", required=True)
    ap.add_argument("--antiflip-json", required=True)
    ap.add_argument("--p1b-json", required=True)
    ap.add_argument("--out", default=str(ROOT / "results/option1/dashboard_bundle_2026-12-14.json"))
    args = ap.parse_args()

    work_d = json.loads(Path(args.work_json).read_text())
    cloud_d = json.loads(Path(args.cloud_json).read_text())
    antiflip_d = json.loads(Path(args.antiflip_json).read_text())
    p1b_d = json.loads(Path(args.p1b_json).read_text())

    # Merge structures & movies
    structures = {}
    structures.update(work_d.get("structures", {}))
    structures.update(cloud_d.get("structures", {}))

    movies = {}
    movies.update(work_d.get("movies", {}))
    movies.update(cloud_d.get("movies", {}))

    # Option 1A (az01..az12) + patched anti-flip coreR/b34R
    drop_path_cols = {"ab_pdb", "meta_json", "best_holo_cif", "arm1_best_holo_cif", "chai1_best_holo_cif", "tag_template_meta"}
    opt1a_rows = read_tsv(ROOT / "results/option1/partA_antizip/tier1_summary.tsv", drop_cols=drop_path_cols)
    af_map = {r["design_id"]: r for r in antiflip_d.get("all_12_variants", [])}
    for r in opt1a_rows:
        did = r.get("design_id")
        if did in af_map:
            af = af_map[did]
            for k in (
                "fold_guard_pass", "af3_apo1x_hb_zipped", "af3_apo1x_narrow",
                "af3_apo1x_med_core_plddt", "af3_apo1x_med_core_rmsd_A", "af3_apo1x_med_b34_rmsd_A",
                "chai1_apo1x_hb_zipped", "chai1_apo1x_med_core_rmsd_A", "chai1_apo1x_med_b34_rmsd_A",
                "af3_apo2x_med_iptm",
            ):
                r[k] = _parse_val(af.get(k))

    opt1a_tier2 = read_tsv(ROOT / "results/option1/partA_antizip/tier2_summary.tsv")
    opt1a_v2_rows = read_tsv(ROOT / "results/option1/partA_v2/tier1_summary.tsv", drop_cols=drop_path_cols)
    opt1b_rows = read_tsv(ROOT / "results/option1/partB_track5/tier1_summary.tsv", drop_cols={"best_holo_cif"})
    wave5c_rows = read_tsv(ROOT / "results/wave5c_v52/wave5c_final_portfolio.tsv", drop_cols=drop_path_cols)

    # t5_r8 summary rows from track5_natural_backup
    t5_r8_af3 = read_tsv(
        ROOT / "results/track5_natural_backup/summary_track5_af3.tsv",
        drop_cols={"cif_path"},
        filter_fn=lambda row: "t5_r8" in str(row.get("control_id", "")),
    )
    t5_md_harvest = read_tsv(ROOT / "results/track5_natural_backup/md_gpu0_h2_t5_harvest.tsv")

    p1a_rows = read_tsv(ROOT / "results/final_verification/summary_p1a_controls_v21.tsv")
    p2_igg_rows = read_tsv(ROOT / "results/final_verification/summary_p2_dimeric_igg.tsv")
    p2_cys_rows = read_tsv(ROOT / "results/final_verification/summary_p2_single_cys.tsv")

    p1b_qmmm = {
        "snaps": p1b_d,
        "t5_r8_status": "SKIPPED (P1-A Dog 5H calibration dft_tb300k_dag_eff=39.12 kcal/mol failed Dog 5H unlock gate)",
        "protocol_bug_note": (
            "P1-B w5b_bb08_s1_ti_4h_rep1 returned 0/6 valid QM/MM snaps (xtb_dE_dag_eff=17.92-54.45 kcal/mol, "
            "DFT TS1=27.32-101.20 / TS2=27.31-84.51 kcal/mol). Root cause verified in snap1-6 JSONs: "
            "(1) included_sc=['TYR66','ALA85'] (plus MET70 in snap4/6) without Y66 oxyanion-hole restraint/clearance, "
            "causing vi_mm_clearance_and_anchors=False in 5/6 snaps (min_key5_uH_mm_neg_A=0.232-0.998 A < 1.30 A); "
            "(2) glu_routing_mode='MONODENTATE_UNREACHABLE' (ti_d_o_other_od1=5.408 A, ti_d_o_donor_od1=4.657 A in snap1) "
            "triggered iv_ts2_clean_relay=False in 6/6 snaps."
        ),
    }

    bundle = sanitize_obj({
        "meta": {
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "project": "peptide_tag",
            "viewer_schema": "KryptonCartoonViewer",
            "n_structures": len(structures),
            "n_movies": len(movies),
        },
        "structures": structures,
        "movies": movies,
        "tables": {
            "option1a_antizip": opt1a_rows,
            "option1a_tier2_az01": opt1a_tier2,
            "option1a_v2": opt1a_v2_rows,
            "option1b_track5": opt1b_rows,
            "wave5c_portfolio": wave5c_rows,
            "t5_r8_af3": t5_r8_af3,
            "t5_md_harvest": t5_md_harvest,
            "p1a_controls_qmmm": p1a_rows,
            "p1b_qmmm": p1b_qmmm,
            "p2_dimeric_igg": p2_igg_rows,
            "p2_single_cys": p2_cys_rows,
        },
    })

    out_p = Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    txt = json.dumps(bundle, separators=(",", ":"), allow_nan=False)
    assert "NaN" not in txt and "Infinity" not in txt, "Found NaN or Infinity in JSON output!"
    out_p.write_text(txt)
    size_mb = len(txt) / (1024 * 1024)
    print(f"Wrote {out_p}: {len(txt)} bytes ({size_mb:.3f} MB)")
    print(f"  structures ({len(structures)}): {sorted(structures.keys())}")
    print(f"  movies ({len(movies)}):")
    for k in sorted(movies.keys()):
        m = movies[k]
        print(f"    {k}: {m['n_movie_frames']}/{m['total_dcd_frames']} frames, ts_pts={m['timeseries']['n_pts']}")
    for tk, tv in bundle["tables"].items():
        cnt = len(tv) if isinstance(tv, list) else len(tv.get("snaps", []))
        print(f"  table {tk}: {cnt} entries")


if __name__ == "__main__":
    main()
