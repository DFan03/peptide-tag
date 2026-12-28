#!/usr/bin/env python3
"""
Phase-B 16-Design GPU Smoke Test + BoltzGen covale1 vs ts1_fallback Verification.
Runs on work:0 A100:
  - 1 backbone x 4 tracks (1A, 1B, 2, 3) x 4 arms (Arm 1 BG-IF, Arm 2 BG-LIG, Arm 3 RFD4-PMPNN, Arm 4 RFD4-LIG)
    at L = 86 aa, 1 seq/backbone = 16 designs total.
  - Side-by-side BoltzGen --ts1-fallback check (1 backbone x 4 tracks x 2 BG arms = 8 designs)
    comparing sp3 covale1 bond geometry vs non-covalent TS1+NH3 dummy mode.
  - Scores every design with score_bakeoff_filters.score_design() + triad/bond geometry audit
    + Stage-1 -> Stage-2 merge audit.
  - Writes phaseB_gpu_smoke.json and phaseB_gpu_smoke.tsv.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from arm_boltzgen import write_arm_scripts  # noqa: E402
from arm_rfd4 import write_rfd4_arms  # noqa: E402
from score_bakeoff_filters import parse_structure_atoms, score_design  # noqa: E402


TRACKS = [
    "track1a_beta_ppii",
    "track1b_beta_hairpin",
    "track2_radial_ncap",
    "track3_open_saddle",
]


def _angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = a - b
    v2 = c - b
    n1 = float(np.linalg.norm(v1))
    n2 = float(np.linalg.norm(v2))
    if n1 < 1e-8 or n2 < 1e-8:
        return float("nan")
    return float(math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2)) / (n1 * n2))))))


def measure_triad_bond_geometry(struct_path: Path, track: str, meta: Dict[str, Any]) -> Dict[str, Any]:
    """Measure exact catalytic Lys-NZ <-> Asx-CG distance, CG bond angles, and NH3 dummy count."""
    atoms = parse_structure_atoms(struct_path)
    by_ca: Dict[tuple[str, int], Dict[str, np.ndarray]] = {}
    nh3_chains: set[str] = set()
    for a in atoms:
        if str(a["resname"]).strip() == "NH3":
            nh3_chains.add(str(a["chain"]))
            continue
        if not a["is_het"]:
            by_ca.setdefault((str(a["chain"]), int(a["resseq"])), {})[str(a["atom"])] = a["xyz"]  # type: ignore[assignment]

    triad_res = [int(x) for x in meta["triad_res"]]
    if "track2" in track:
        asx_key = ("A", triad_res[0])
        glu_key = ("A", triad_res[1])
        lys_key = ("B", 5)
        leave_atom = "ND2"
    else:
        lys_key = ("A", triad_res[0])
        glu_key = ("A", triad_res[1])
        asx_key = ("B", 6)
        leave_atom = "OD2"

    lys_ad = by_ca.get(lys_key, {})
    asx_ad = by_ca.get(asx_key, {})
    glu_ad = by_ca.get(glu_key, {})

    d_nz_cg = float("nan")
    ang_nz_cg_cb = float("nan")
    ang_nz_cg_od1 = float("nan")
    ang_od1_cg_leave = float("nan")
    d_glu_nz = float("nan")

    if "NZ" in lys_ad and "CG" in asx_ad:
        nz = lys_ad["NZ"]
        cg = asx_ad["CG"]
        d_nz_cg = round(float(np.linalg.norm(nz - cg)), 3)
        if "CB" in asx_ad:
            ang_nz_cg_cb = round(_angle_deg(nz, cg, asx_ad["CB"]), 1)
        if "OD1" in asx_ad:
            ang_nz_cg_od1 = round(_angle_deg(nz, cg, asx_ad["OD1"]), 1)
        if "OD1" in asx_ad and leave_atom in asx_ad:
            ang_od1_cg_leave = round(_angle_deg(asx_ad["OD1"], cg, asx_ad[leave_atom]), 1)
        oes = [glu_ad[k] for k in ("OE1", "OE2", "OD1", "OD2") if k in glu_ad]
        if oes:
            d_glu_nz = round(min(float(np.linalg.norm(nz - oe)) for oe in oes), 3)

    return {
        "d_NZ_CG_A": d_nz_cg,
        "ang_NZ_CG_CB_deg": ang_nz_cg_cb,
        "ang_NZ_CG_OD1_deg": ang_nz_cg_od1,
        "ang_OD1_CG_leave_deg": ang_od1_cg_leave,
        "d_glu_lys_A": d_glu_nz,
        "nh3_dummy_count": len(nh3_chains),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_smoke"))
    ap.add_argument("--motif-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/data/ti_motifs_v21"))
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--igg-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/1HZH.pdb"))
    ap.add_argument("--sfgfp-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb"))
    ap.add_argument("--halotag-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb"))
    ap.add_argument("--skip-ts1-fallback", action="store_true")
    ap.add_argument("--score-only", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    spec_root = args.work_root / "specs"
    bg_sp3_spec = spec_root / "boltzgen_sp3"
    bg_ts1_spec = spec_root / "boltzgen_ts1"
    rfd4_spec = spec_root / "rfd4"

    # 1 backbone at L=86 (index 1 of 84,86,88,90), 1 seq/bb -> 4 tracks x 4 arms = 16 designs
    counts = (0, 1, 0, 0)
    bg_sp3_m = write_arm_scripts(bg_sp3_spec, args.motif_dir, ts1_fallback=False, counts_per_bin=counts, seqs_per_backbone=1)
    bg_ts1_m = write_arm_scripts(bg_ts1_spec, args.motif_dir, ts1_fallback=True, counts_per_bin=counts, seqs_per_backbone=1)
    rfd4_m = write_rfd4_arms(rfd4_spec, args.motif_dir, counts_per_bin=counts, seqs_per_backbone=1)

    bg_sp3_out = args.work_root / "out_bg_sp3"
    bg_ts1_out = args.work_root / "out_bg_ts1"
    rfd4_out = args.work_root / "out_rfd4"

    if not args.score_only:
        bg_done = all(
            (bg_sp3_out / "arm2_bg_lig_seqs" / f"{t}_L86_ti_sp3" / "merge_audit.json").exists()
            for t in TRACKS
        )
        if bg_done:
            print("[Phase-B] Reusing already-completed BoltzGen ti_sp3 outputs...", flush=True)
        else:
            print("[Phase-B] Launching BoltzGen ti_sp3 shared pool + Arm 1 (BG-IF) + Arm 2 (BG-LIG)...", flush=True)
            subprocess.run(["bash", bg_sp3_m["runner_sh"], str(bg_sp3_out)], check=True)

        rfd4_done = all(
            (rfd4_out / "arm4_rfd4_lig_seqs" / f"{t}_L86_rfd4" / "merge_audit.json").exists()
            for t in TRACKS
        )
        if rfd4_done:
            print("[Phase-B] Reusing already-completed RFD4 outputs...", flush=True)
        else:
            print("[Phase-B] Launching RFD4 shared pool + Arm 3 (RFD4-PMPNN) + Arm 4 (RFD4-LIG)...", flush=True)
            subprocess.run(["bash", rfd4_m["runner_sh"], str(rfd4_out)], check=True)

        if not args.skip_ts1_fallback:
            print("[Phase-B] Launching BoltzGen ts1_fallback comparison (Arm 1 & Arm 2)...", flush=True)
            subprocess.run(["bash", bg_ts1_m["runner_sh"], str(bg_ts1_out)], check=True)

    # Collect & score all 16 primary designs + 8 ts1_fallback designs
    rows: List[Dict[str, Any]] = []
    arm_configs = [
        ("arm1_bg_if", "BG_ti_sp3", bg_sp3_out, bg_sp3_spec / "yamls", "_ti_sp3", "arm1_bg_if_seqs"),
        ("arm2_bg_lig", "BG_ti_sp3", bg_sp3_out, bg_sp3_spec / "yamls", "_ti_sp3", "arm2_bg_lig_seqs"),
        ("arm3_rfd4_pmpnn", "RFD4_ti_sp3", rfd4_out, rfd4_spec / "yamls", "_rfd4", "arm3_rfd4_pmpnn_seqs"),
        ("arm4_rfd4_lig", "RFD4_ti_sp3", rfd4_out, rfd4_spec / "yamls", "_rfd4", "arm4_rfd4_lig_seqs"),
    ]
    if not args.skip_ts1_fallback and (bg_ts1_out / "arm1_bg_if_seqs").exists():
        arm_configs.extend([
            ("arm1_bg_if_ts1", "BG_ts1_fallback", bg_ts1_out, bg_ts1_spec / "yamls", "_ts1", "arm1_bg_if_seqs"),
            ("arm2_bg_lig_ts1", "BG_ts1_fallback", bg_ts1_out, bg_ts1_spec / "yamls", "_ts1", "arm2_bg_lig_seqs"),
        ])

    for arm_name, mode_label, out_root, yaml_dir, suffix, seq_subdir in arm_configs:
        for track in TRACKS:
            base = f"{track}_L86{suffix}"
            meta = json.loads((yaml_dir / f"{base}_meta.json").read_text())
            design_dir = out_root / seq_subdir / base / "final_designs"
            audit_json = out_root / seq_subdir / base / "merge_audit.json"
            merge_ok = False
            s1_s2_counts: Dict[str, Any] = {}
            if audit_json.exists():
                aud = json.loads(audit_json.read_text())
                merge_ok = bool(aud) and all(bool(x.get("merge_verified")) for x in aud)
                s1_s2_counts = aud[0].get("counts", {}) if aud else {}

            pdbs = sorted(design_dir.glob("*.pdb"))
            if not pdbs:
                raise FileNotFoundError(f"Missing final design PDB in {design_dir}")
            for pdb_p in pdbs:
                sc = score_design(
                    pdb_p, track,
                    ref_pdb_dir=args.ref_pdb_dir,
                    igg_pdb=args.igg_pdb,
                    sfgfp_pdb=args.sfgfp_pdb,
                    halotag_pdb=args.halotag_pdb,
                )
                geom = measure_triad_bond_geometry(pdb_p, track, meta)
                row = {
                    "arm": arm_name,
                    "mode": mode_label,
                    "track": track,
                    "design_id": f"{arm_name}__{base}__{pdb_p.stem}",
                    "merge_verified": merge_ok,
                    "core_lt0p05": s1_s2_counts.get("core_lt0p05"),
                    "twilight_0p05_0p15": s1_s2_counts.get("twilight_0p05_0p15"),
                    "surface_ge0p15": s1_s2_counts.get("surface_ge0p15"),
                    **geom,
                    **sc,
                }
                rows.append(row)

    primary_rows = [r for r in rows if r["mode"] in ("BG_ti_sp3", "RFD4_ti_sp3")]
    ts1_rows = [r for r in rows if r["mode"] == "BG_ts1_fallback"]

    summary = {
        "wall_sec": round(time.time() - t0, 1),
        "primary_count": len(primary_rows),
        "ts1_fallback_count": len(ts1_rows),
        "primary_assertions": {
            "triad_found_16_16": sum(1 for r in primary_rows if r["triad_found"]),
            "merge_verified_16_16": sum(1 for r in primary_rows if r["merge_verified"]),
            "len86_cys0_hygiene_16_16": sum(
                1 for r in primary_rows
                if r["catcher_len"] == 86 and r["cys_catcher"] == 0 and r["tag_hygiene_pass"]
            ),
            "rg_le_14p5": sum(1 for r in primary_rows if r["rg_A"] <= 14.5),
            "exit_pore_pass": sum(1 for r in primary_rows if r["exit_pore_pass"]),
            "rim_wf_zero": sum(1 for r in primary_rows if r["rim_wf_count"] == 0),
            "igg_3d_pass": sum(1 for r in primary_rows if r["exit_3d_pass"]),
            "fto_clean": sum(
                1 for r in primary_rows
                if r["ubq_id"] < 0.25 and r["max_blacklist_id"] < 0.25 and r["max_blacklist_tm"] < 0.45
            ),
        },
        "rows": rows,
    }

    out_json = args.work_root / "phaseB_gpu_smoke.json"
    out_tsv = args.work_root / "phaseB_gpu_smoke.tsv"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    if rows:
        keys = list(rows[0].keys())
        with open(out_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    done_marker = args.work_root / ".done_phaseB_smoke"
    done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} primary={len(primary_rows)}\n")
    print(f"[Phase-B] COMPLETE in {summary['wall_sec']}s -> {out_tsv}", flush=True)
    print(json.dumps(summary["primary_assertions"], indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
