#!/usr/bin/env python3
"""
Build and validate the 14-job paired-MSA AF3 manifest (8 holo_paired + 6 new apo2x,
3-seed [101, 202, 303], templates=[]) for Natural-Batch-2 (4 PF01345 + 2 PF05738)
+ 2 A0A9X2H4H0_402 steered-Tag variants (#539).

Usage on work:
  /opt/soft/anaconda3/envs/af3/bin/python scripts/r1_final_sprints/build_exh_miner_batch2_af3_manifest.py --stage all-cpu
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import sys
import time
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_exh_miner_af3_manifest import (  # noqa: E402
    LYS_ASP_TSV,
    SUMMARY_TSV,
    run_msa_for_sequence,
    seq_sha12,
    slice_paired_and_catcher_a3m,
    validate_af3_jsons,
)

DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_batch2_af3_2026-12-17")
SHARED_MSA_CACHE = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/msa_cache")

BATCH2_CANDIDATES: list[dict[str, Any]] = [
    {"cid": "A0A1D2L960_684", "uniprot": "A0A1D2L960", "dom_start": "684", "tag_muts": None, "skip_apo2x": False},
    {"cid": "A0ABD5EHN0_337", "uniprot": "A0ABD5EHN0", "dom_start": "337", "tag_muts": None, "skip_apo2x": False},
    {"cid": "A0A7Y6A1U9_351", "uniprot": "A0A7Y6A1U9", "dom_start": "351", "tag_muts": None, "skip_apo2x": False},
    {"cid": "D7UY71_54", "uniprot": "D7UY71", "dom_start": "54", "tag_muts": None, "skip_apo2x": False},
    {"cid": "A0A133XWA0_1096", "uniprot": "A0A133XWA0", "dom_start": "1096", "tag_muts": None, "skip_apo2x": False},
    {"cid": "E6MHV8_500", "uniprot": "E6MHV8", "dom_start": "500", "tag_muts": None, "skip_apo2x": False},
    {
        "cid": "A0A9X2H4H0_402_Tsteer1",
        "msa_cid": "A0A9X2H4H0_402",
        "uniprot": "A0A9X2H4H0",
        "dom_start": "402",
        "tag_muts": [("S", 4, "K"), ("T", 6, "K"), ("T", 13, "R")],
        "skip_apo2x": True,
    },
    {
        "cid": "A0A9X2H4H0_402_Tsteer2",
        "msa_cid": "A0A9X2H4H0_402",
        "uniprot": "A0A9X2H4H0",
        "dom_start": "402",
        "tag_muts": [("S", 4, "K"), ("T", 6, "K"), ("E", 12, "Q"), ("T", 13, "R")],
        "skip_apo2x": True,
    },
]


def load_batch2_rows() -> list[dict[str, Any]]:
    by_key: dict[tuple[str, str], dict[str, str]] = {}
    for tsv in (SUMMARY_TSV, LYS_ASP_TSV):
        with tsv.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                by_key[(row["uniprot"], str(row["dom_start"]))] = row

    out: list[dict[str, Any]] = []
    for spec in BATCH2_CANDIDATES:
        key = (spec["uniprot"], spec["dom_start"])
        if key not in by_key:
            raise KeyError(f"Missing batch2 candidate {key} in catalog TSVs")
        row = by_key[key]
        cseq = row["catcher_seq"].strip()
        tseq_wt = row["tag_seq"].strip()
        mode = row["split_mode"].strip()
        assert mode in ("N_tag", "C_tag"), f"Unexpected split_mode={mode} for {spec['cid']}"

        t_chars = list(tseq_wt)
        if spec["tag_muts"]:
            for wt_aa, idx0, mut_aa in spec["tag_muts"]:
                assert t_chars[idx0] == wt_aa, f"{spec['cid']} tag[{idx0}] expected {wt_aa}, got {t_chars[idx0]}"
                t_chars[idx0] = mut_aa
        tseq = "".join(t_chars)

        precursor_wt = (tseq_wt + cseq) if mode == "N_tag" else (cseq + tseq_wt)
        if mode == "N_tag":
            tag_cols = (0, len(tseq_wt))
            catcher_cols = (len(tseq_wt), len(tseq_wt) + len(cseq))
        else:
            catcher_cols = (0, len(cseq))
            tag_cols = (len(cseq), len(cseq) + len(tseq_wt))

        out.append({
            "cid": spec["cid"],
            "msa_cid": spec.get("msa_cid", spec["cid"]),
            "uniprot": spec["uniprot"],
            "dom_start": int(spec["dom_start"]),
            "dom_end": int(row["dom_end"]),
            "pfam": row["pfam"],
            "split_mode": mode,
            "catcher_seq": cseq,
            "tag_seq": tseq,
            "tag_seq_wt": tseq_wt,
            "precursor_seq_wt": precursor_wt,
            "catcher_cols": catcher_cols,
            "tag_cols": tag_cols,
            "skip_apo2x": bool(spec["skip_apo2x"]),
        })
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--msa-cache", type=Path, default=SHARED_MSA_CACHE)
    ap.add_argument("--stage", choices=["msa", "assemble", "all-cpu"], default="all-cpu")
    ap.add_argument("--max-workers", type=int, default=6)
    ap.add_argument("--jackhmmer-cpus", type=int, default=16)
    args = ap.parse_args()

    out_root = args.out_root
    msa_dir = args.msa_cache
    jsons_dir = out_root / "assembled_jsons"
    out_root.mkdir(parents=True, exist_ok=True)
    msa_dir.mkdir(parents=True, exist_ok=True)

    candidates = load_batch2_rows()
    seeds = [101, 202, 303]

    if args.stage in ("msa", "all-cpu"):
        unique_msa: dict[str, str] = {}
        for c in candidates:
            unique_msa[c["msa_cid"]] = c["precursor_seq_wt"]
        t0 = time.time()
        print(f"[MSA] Checking/running parallel jackhmmer for {len(unique_msa)} unique precursors...", flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_workers) as pool:
            futs = {
                pool.submit(run_msa_for_sequence, mcid, seq, msa_dir, args.jackhmmer_cpus): mcid
                for mcid, seq in unique_msa.items()
            }
            for fut in concurrent.futures.as_completed(futs):
                mcid = futs[fut]
                p = fut.result()
                print(f"  [MSA done] {mcid} -> {p}", flush=True)
        print(f"[MSA] Finished in {time.time() - t0:.1f}s", flush=True)

    if args.stage in ("assemble", "all-cpu"):
        jsons_dir.mkdir(parents=True, exist_ok=True)
        built_jsons: list[Path] = []
        manifest_rows: list[dict[str, Any]] = []
        for c in candidates:
            cid = c["cid"]
            mcid = c["msa_cid"]
            sha = seq_sha12(c["precursor_seq_wt"])
            data_json = msa_dir / f"{mcid}_{sha}" / f"msa_{mcid}_{sha}" / f"msa_{mcid}_{sha}_data.json"
            assert data_json.exists(), f"Missing MSA data json: {data_json}"
            precursor_a3m = json.loads(data_json.read_text())["sequences"][0]["protein"]["unpairedMsa"]
            paired_a, paired_b, cat_a3m, n_pair, n_cat = slice_paired_and_catcher_a3m(
                precursor_a3m=precursor_a3m,
                catcher_seq=c["catcher_seq"],
                tag_seq=c["tag_seq"],
                catcher_cols=c["catcher_cols"],
                tag_cols=c["tag_cols"],
                cid=cid,
            )
            holo_name = f"{cid}__holo_paired"
            holo_p = jsons_dir / f"{holo_name}.json"
            holo_payload = {
                "name": holo_name,
                "dialect": "alphafold3",
                "version": 2,
                "modelSeeds": seeds,
                "sequences": [
                    {"protein": {"id": "A", "sequence": c["catcher_seq"], "unpairedMsa": cat_a3m, "pairedMsa": paired_a, "templates": []}},
                    {"protein": {"id": "B", "sequence": c["tag_seq"], "unpairedMsa": paired_b, "pairedMsa": paired_b, "templates": []}},
                ],
            }
            holo_p.write_text(json.dumps(holo_payload) + "\n")
            built_jsons.append(holo_p)

            apo_p: Path | None = None
            if not c["skip_apo2x"]:
                apo_name = f"{cid}__apo2x"
                apo_p = jsons_dir / f"{apo_name}.json"
                apo_payload = {
                    "name": apo_name,
                    "dialect": "alphafold3",
                    "version": 2,
                    "modelSeeds": seeds,
                    "sequences": [
                        {"protein": {"id": "A", "sequence": c["catcher_seq"], "unpairedMsa": cat_a3m, "pairedMsa": "", "templates": []}},
                        {"protein": {"id": "B", "sequence": c["catcher_seq"], "unpairedMsa": cat_a3m, "pairedMsa": "", "templates": []}},
                    ],
                }
                apo_p.write_text(json.dumps(apo_payload) + "\n")
                built_jsons.append(apo_p)

            manifest_rows.append({
                "cid": cid,
                "pfam": c["pfam"],
                "split_mode": c["split_mode"],
                "catcher_len": len(c["catcher_seq"]),
                "tag_len": len(c["tag_seq"]),
                "tag_seq": c["tag_seq"],
                "n_paired_msa": n_pair,
                "n_catcher_msa": n_cat,
                "holo_json": str(holo_p),
                "apo2x_json": str(apo_p) if apo_p else None,
            })

        validate_af3_jsons(built_jsons)
        man_p = out_root / "batch2_af3_manifest.json"
        man_p.write_text(json.dumps(manifest_rows, indent=2) + "\n")
        print(f"[Manifest] Wrote {len(built_jsons)} AF3 JSONs ({len(manifest_rows)} pairs) -> {man_p}", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
