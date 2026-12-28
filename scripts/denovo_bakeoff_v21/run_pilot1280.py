#!/usr/bin/env python3
"""
Symmetric 4-Arm Pilot-1280 De Novo Bake-Off Runner & Scorer.
Generates 40 BoltzGen backbones (2,3,3,2 across L=84,86,88,90 x 4 tracks;
Track 2 uses --ts1-fallback, Tracks 1A/1B/3 use covale1) + 40 RFD4 backbones
(2,3,3,2 across L=84,86,88,90 x 4 tracks) x 2 MPNN arms each x 8 seqs/bb
= 1,280 symmetric candidate designs, then scores all 1,280 with
score_bakeoff_filters.score_design() -> pilot1280_scored.tsv + .done_pilot1280.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from arm_boltzgen import LENGTH_BINS, write_arm_scripts  # noqa: E402
from arm_rfd4 import write_rfd4_arms  # noqa: E402
from run_phaseB_gpu_smoke import measure_triad_bond_geometry  # noqa: E402
from score_bakeoff_filters import score_design  # noqa: E402


TRACKS = [
    "track1a_beta_ppii",
    "track1b_beta_hairpin",
    "track2_radial_ncap",
    "track3_open_saddle",
]
COUNTS_PER_BIN = (2, 3, 3, 2)  # 10/track x 4 tracks = 40 bb per generator


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot1280"))
    ap.add_argument("--motif-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/data/ti_motifs_v21"))
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--igg-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/1HZH.pdb"))
    ap.add_argument("--sfgfp-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb"))
    ap.add_argument("--halotag-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb"))
    ap.add_argument("--seqs-per-bb", type=int, default=8)
    ap.add_argument("--score-only", action="store_true")
    ap.add_argument("--prep-only", action="store_true")
    args = ap.parse_args()

    t0 = time.time()
    args.work_root.mkdir(parents=True, exist_ok=True)
    spec_root = args.work_root / "specs"
    bg_spec = spec_root / "boltzgen"
    rfd4_spec = spec_root / "rfd4"

    bg_m = write_arm_scripts(
        bg_spec,
        args.motif_dir,
        ts1_fallback=False,
        counts_per_bin=COUNTS_PER_BIN,
        seqs_per_backbone=args.seqs_per_bb,
        ts1_tracks=("track2_radial_ncap",),
    )
    rfd4_m = write_rfd4_arms(
        rfd4_spec,
        args.motif_dir,
        counts_per_bin=COUNTS_PER_BIN,
        seqs_per_backbone=args.seqs_per_bb,
    )

    if args.prep_only:
        print(
            f"[Pilot-1280 Prep] BoltzGen={bg_m['total_shared_backbones']}bb ({bg_m['designs_per_arm']}x2), "
            f"RFD4={rfd4_m['total_shared_backbones']}bb ({rfd4_m['designs_per_arm']}x2)"
        )
        return 0

    bg_out = args.work_root / "out_boltzgen"
    rfd4_out = args.work_root / "out_rfd4"

    if not args.score_only:
        print("[Pilot-1280] Running BoltzGen shared pool (40 bb) + Arm 1 (BG-IF) + Arm 2 (BG-LIG)...", flush=True)
        subprocess.run(["bash", str(bg_m["runner_sh"]), str(bg_out)], check=True)
        print("[Pilot-1280] Running RFD4 shared pool (40 bb) + Arm 3 (RFD4-PMPNN) + Arm 4 (RFD4-LIG)...", flush=True)
        subprocess.run(["bash", str(rfd4_m["runner_sh"]), str(rfd4_out)], check=True)

    rows: List[Dict[str, Any]] = []
    arm_configs = [
        ("arm1_bg_if", bg_out, bg_spec / "yamls", "arm1_bg_if_seqs", "boltzgen"),
        ("arm2_bg_lig", bg_out, bg_spec / "yamls", "arm2_bg_lig_seqs", "boltzgen"),
        ("arm3_rfd4_pmpnn", rfd4_out, rfd4_spec / "yamls", "arm3_rfd4_pmpnn_seqs", "rfd4"),
        ("arm4_rfd4_lig", rfd4_out, rfd4_spec / "yamls", "arm4_rfd4_lig_seqs", "rfd4"),
    ]

    for arm_name, out_root, yaml_dir, seq_subdir, gen_kind in arm_configs:
        for track in TRACKS:
            if gen_kind == "boltzgen":
                suffix = "_ts1" if track == "track2_radial_ncap" else "_ti_sp3"
                mode_label = f"BG{suffix}"
            else:
                suffix = "_rfd4"
                mode_label = "RFD4_ti_sp3"
            for length in LENGTH_BINS:
                base = f"{track}_L{length}{suffix}"
                meta = json.loads((yaml_dir / f"{base}_meta.json").read_text())
                design_dir = out_root / seq_subdir / base / "final_designs"
                audit_json = out_root / seq_subdir / base / "merge_audit.json"
                merge_ok = False
                if audit_json.exists():
                    aud = json.loads(audit_json.read_text())
                    merge_ok = bool(aud) and all(bool(x.get("merge_verified")) for x in aud)
                pdbs = sorted(design_dir.glob("*.pdb"))
                for pdb_p in pdbs:
                    sc = score_design(
                        pdb_p, track,
                        ref_pdb_dir=args.ref_pdb_dir,
                        igg_pdb=args.igg_pdb,
                        sfgfp_pdb=args.sfgfp_pdb,
                        halotag_pdb=args.halotag_pdb,
                    )
                    geom = measure_triad_bond_geometry(pdb_p, track, meta)
                    rows.append({
                        "arm": arm_name,
                        "mode": mode_label,
                        "track": track,
                        "target_len": length,
                        "design_id": f"{arm_name}__{base}__{pdb_p.stem}",
                        "merge_verified": merge_ok,
                        **geom,
                        **sc,
                    })

    out_tsv = args.work_root / "pilot1280_scored.tsv"
    if rows:
        keys = list(rows[0].keys())
        with open(out_tsv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    n_pass = sum(1 for r in rows if r["PASS_ALL"])
    summary = {
        "wall_sec": round(time.time() - t0, 1),
        "total_scored": len(rows),
        "pass_all_count": n_pass,
        "by_arm": {
            arm: {
                "total": sum(1 for r in rows if r["arm"] == arm),
                "pass_all": sum(1 for r in rows if r["arm"] == arm and r["PASS_ALL"]),
                "eps280_ge_5500": sum(1 for r in rows if r["arm"] == arm and r["eps280"] >= 5500),
                "pi_ok": sum(1 for r in rows if r["arm"] == arm and 4.0 <= r["pI"] <= 5.3),
                "rim_wf_0": sum(1 for r in rows if r["arm"] == arm and r["rim_wf_count"] == 0),
            }
            for arm in ("arm1_bg_if", "arm2_bg_lig", "arm3_rfd4_pmpnn", "arm4_rfd4_lig")
        },
    }
    (args.work_root / "pilot1280_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    done_m = args.work_root / ".done_pilot1280"
    done_m.write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} total={len(rows)} pass_all={n_pass}\n"
    )
    print(f"[Pilot-1280] COMPLETE in {summary['wall_sec']}s: {n_pass}/{len(rows)} PASS_ALL -> {out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
