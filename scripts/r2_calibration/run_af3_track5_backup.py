#!/usr/bin/env python3
"""
Track-5 Top-8 Elite Natural Backup AF3 v2.1 Validation Pipeline.
Runs template-free AF3 ("templates": [], "pairedMsa": "", 2 seeds x 5 samples)
for all Top-8 Elite Track-5 pairs (6 primary + 2 reserves from
neon_audit_denovo_bakeoff_v21_2026-12-12.md §5):
  - holo (Catcher + Tag)
  - apo (Catcher monomer)
  - apo2x (Catcher homodimer domain-swap gate: ipSAE < 0.30, ipTM < 0.25)
  - HaloTag7SS (D139-E140 internal loop insertion + Catcher)
  - sfGFP LoopA (internal loop insertion + Catcher)
40 AF3 jobs total -> summary_track5_af3.tsv + .done_track5_af3
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_af3_controls_r2 import (  # noqa: E402
    DEFAULT_JAX_CACHE,
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    parse_af3_outputs,
    seq_sha12,
    stage_a1_msa_cache,
    stage_a2_assemble_jsons,
    stage_a3_run_inference,
)


DEFAULT_PFAM_TSV = (
    Path(__file__).resolve().parents[2]
    / "results"
    / "track5_natural_backup"
    / "pfam_candidates_v21.tsv"
)
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/r2_track5_af3")
DEFAULT_MSA_CACHE = Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache")

# Top-8 Elite Shortlist from neon_audit_denovo_bakeoff_v21_2026-12-12.md §5
TOP8_SPECS = [
    ("t5_r1_A0A0A2X7A7", "Primary", "PF01345", "A0A0A2X7A7", 458),
    ("t5_r2_A0A016QLI0_593", "Primary", "PF01345", "A0A016QLI0", 593),
    ("t5_r3_A0A0G3GTT5", "Primary", "PF19407", "A0A0G3GTT5", 894),
    ("t5_r4_A0A0C1EZ10", "Primary", "PF24346", "A0A0C1EZ10", 229),
    ("t5_r5_A0A0C1DEH7", "Primary", "PF01345", "A0A0C1DEH7", 107),
    ("t5_r6_A0A0D0GJQ2", "Primary", "PF24346", "A0A0D0GJQ2", 433),
    ("t5_r7_A0A073K9F7", "ReserveA", "PF01345", "A0A073K9F7", 24),
    ("t5_r8_A0A016QLI0_478", "ReserveB", "PF01345", "A0A016QLI0", 478),
]


def load_top8_rows(pfam_tsv: Path) -> list[dict[str, Any]]:
    with open(pfam_tsv, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_key = {(r["uniprot"], int(r["dom_start"])): r for r in rows}

    selected: list[dict[str, Any]] = []
    for short_id, tier, pfam, uniprot, dom_start in TOP8_SPECS:
        row = by_key.get((uniprot, dom_start))
        if row is None:
            raise KeyError(f"Missing Track-5 shortlist entry ({uniprot}, dom_start={dom_start}) in {pfam_tsv}")
        if row["pfam"] != pfam:
            raise ValueError(f"Pfam mismatch for {short_id}: expected {pfam}, got {row['pfam']}")

        eff_start = int(row["eff_start"])
        tag_len = int(row["tag_len"])
        catcher_len = int(row["catcher_len"])
        catcher_seq = row["catcher_seq"].strip()
        tag_seq = row["tag_seq"].strip()
        assert len(catcher_seq) == catcher_len and len(tag_seq) == tag_len

        split_mode = row["split_mode"].strip()
        lys_res = int(row["lys_res"])
        asx_res = int(row["asx_res"])
        glu_res = int(row["glu_res"])
        asx_1 = "N" if row["asx_type"].strip() == "ASN" else "D"
        acid_1 = "E" if row["acid_type"].strip() == "GLU" else "D"

        if split_mode == "N_tag":
            lys_pos = ("B", lys_res - eff_start + 1)
            glu_pos = ("A", glu_res - (eff_start + tag_len) + 1)
            asx_pos = ("A", asx_res - (eff_start + tag_len) + 1)
        elif split_mode == "C_tag":
            lys_pos = ("A", lys_res - eff_start + 1)
            glu_pos = ("A", glu_res - eff_start + 1)
            asx_pos = ("B", asx_res - (eff_start + catcher_len) + 1)
        else:
            raise ValueError(f"Unsupported split_mode {split_mode} for {short_id}")

        seq_map = {"A": catcher_seq, "B": tag_seq}
        assert seq_map[lys_pos[0]][lys_pos[1] - 1] == "K", f"{short_id} Lys mismatch at {lys_pos}"
        assert seq_map[asx_pos[0]][asx_pos[1] - 1] == asx_1, f"{short_id} Asx mismatch at {asx_pos}"
        assert seq_map[glu_pos[0]][glu_pos[1] - 1] == acid_1, f"{short_id} Acid mismatch at {glu_pos}"

        selected.append({
            "short_id": short_id,
            "tier": tier,
            "pfam": pfam,
            "uniprot": uniprot,
            "dom_start": dom_start,
            "split_mode": split_mode,
            "chemistry": f"Lys-{row['asx_type'].capitalize()}/{row['acid_type'].capitalize()}",
            "catcher_seq": catcher_seq,
            "tag_seq": tag_seq,
            "lys": lys_pos,
            "glu": glu_pos,
            "asx": asx_pos,
        })
    return selected


def build_track5_jobs(selected: list[dict[str, Any]]) -> list[dict[str, Any]]:
    jobs: list[dict[str, Any]] = []
    for item in selected:
        sid = item["short_id"]
        c_seq = item["catcher_seq"]
        t_seq = item["tag_seq"]
        chem = item["chemistry"]

        # 1. holo
        jobs.append({
            "job_id": f"{sid}_holo",
            "axis": "Track5_holo",
            "control_id": sid,
            "chemistry": chem,
            "single_seq": False,
            "chains": [("A", c_seq), ("B", t_seq)],
            "lys": item["lys"],
            "glu": item["glu"],
            "asx": item["asx"],
            "host": None,
            "insert_range_b": None,
        })
        # 2. apo
        jobs.append({
            "job_id": f"{sid}_apo",
            "axis": "Track5_apo",
            "control_id": sid,
            "chemistry": chem,
            "single_seq": False,
            "chains": [("A", c_seq)],
            "lys": None,
            "glu": None,
            "asx": None,
            "host": None,
            "insert_range_b": None,
        })
        # 3. apo2x (Axis2_apo2x prefix triggers apo2x_domain_swap evaluation in parse_af3_outputs)
        jobs.append({
            "job_id": f"{sid}_apo2x",
            "axis": "Axis2_apo2x_track5",
            "control_id": sid,
            "chemistry": chem,
            "single_seq": False,
            "chains": [("A", c_seq), ("B", c_seq)],
            "lys": None,
            "glu": None,
            "asx": None,
            "host": None,
            "insert_range_b": None,
        })
        # 4. HaloTag7SS (D139-E140) & 5. sfGFP LoopA
        for host, prefix, suffix in (
            ("halo", HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX),
            ("gfp", SFGFP_LOOPA_PREFIX, SFGFP_LOOPA_SUFFIX),
        ):
            host_seq = prefix + t_seq + suffix
            tag_start = len(prefix)
            tag_end = tag_start + len(t_seq)
            k_ch, k_i = item["lys"]
            e_ch, e_i = item["glu"]
            a_ch, a_i = item["asx"]
            jobs.append({
                "job_id": f"{sid}_loop_{host}",
                "axis": f"Track5_loop_{host}",
                "control_id": sid,
                "chemistry": chem,
                "single_seq": False,
                "chains": [("A", c_seq), ("B", host_seq)],
                "lys": (k_ch, k_i if k_ch == "A" else tag_start + k_i),
                "glu": (e_ch, e_i if e_ch == "A" else tag_start + e_i),
                "asx": (a_ch, a_i if a_ch == "A" else tag_start + a_i),
                "host": host,
                "insert_range_b": (tag_start + 1, tag_end),
            })

    assert len(jobs) == 40, f"Expected 40 Track-5 jobs, got {len(jobs)}"
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pfam-tsv", type=Path, default=DEFAULT_PFAM_TSV)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=Path(DEFAULT_JAX_CACHE))
    ap.add_argument("--summary-tsv", type=Path, default=None)
    ap.add_argument("--msa-workers", type=int, default=4)
    ap.add_argument("--jackhmmer-cpus", type=int, default=8)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--stage", choices=["all", "msa", "assemble", "infer", "parse"], default="all")
    ap.add_argument("--plan-only", action="store_true")
    args = ap.parse_args()

    selected = load_top8_rows(args.pfam_tsv)
    jobs = build_track5_jobs(selected)
    if args.plan_only:
        print(f"Planned {len(jobs)} Track-5 AF3 jobs ({len(selected)} pairs x 5 states):")
        for i, j in enumerate(jobs, 1):
            lens = "+".join(str(len(s)) for _, s in j["chains"])
            print(f"  {i:2d}. {j['job_id']:34s} | {j['axis']:20s} | len={lens}")
        return 0

    args.out_root.mkdir(parents=True, exist_ok=True)
    (args.out_root / "track5_top8_manifest.json").write_text(json.dumps(selected, indent=2) + "\n")

    assembled_dir = args.out_root / "assembled_jsons"
    pred_dir = args.out_root / "preds"
    summary_tsv = args.summary_tsv or (args.out_root / "summary_track5_af3.tsv")

    if args.stage in ("all", "msa"):
        msa_map = stage_a1_msa_cache(jobs, args.msa_root, args.msa_workers, args.jackhmmer_cpus)
    else:
        msa_map = {
            seq_sha12(seq): args.msa_root / seq_sha12(seq) / f"msa_{seq_sha12(seq)}" / f"msa_{seq_sha12(seq)}_data.json"
            for j in jobs if not j.get("single_seq") for _, seq in j["chains"]
        }

    if args.stage in ("all", "assemble"):
        stage_a2_assemble_jsons(jobs, msa_map, assembled_dir, seeds=args.seeds)

    if args.stage in ("all", "infer"):
        stage_a3_run_inference(
            assembled_dir, pred_dir, args.jax_cache_dir,
            num_samples=args.num_samples, gpu_device=args.gpu_device,
        )

    if args.stage in ("all", "parse"):
        rows = parse_af3_outputs(jobs, pred_dir, summary_tsv)
        expected_rows = len(jobs) * len(args.seeds) * args.num_samples
        print(f"[Track-5 AF3] Parsed {len(rows)}/{expected_rows} model rows -> {summary_tsv}", flush=True)
        if len(rows) >= expected_rows:
            done_marker = args.out_root / ".done_track5_af3"
            done_marker.write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} rows={len(rows)} jobs={len(jobs)}\n"
            )
            print(f"[Track-5 AF3] Wrote {done_marker}", flush=True)
        else:
            raise RuntimeError(f"Incomplete Track-5 AF3 rows: {len(rows)} < {expected_rows}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
