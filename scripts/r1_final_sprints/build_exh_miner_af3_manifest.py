#!/usr/bin/env python3
"""
Build and validate the 16-job paired-MSA AF3 manifest (8 holo + 8 apo2x, 3-seed [101, 202, 303], templates=[])
for the 8 locked natural isopeptide split candidates (#479 + #484).

Usage on work:
  # 1. Run parallel jackhmmer MSAs + assemble + validate 16/16 Input.from_json & Msa.from_a3m:
  /opt/soft/anaconda3/envs/af3/bin/python scripts/r1_final_sprints/build_exh_miner_af3_manifest.py --stage all-cpu

  # 2. Run AF3 inference on work:0 (ONLY after Gate-1 approval & Wave-7 completion):
  CUDA_VISIBLE_DEVICES=0 /opt/soft/anaconda3/envs/af3/bin/python scripts/r1_final_sprints/build_exh_miner_af3_manifest.py --stage infer
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
CATALOG_DIR = REPO_ROOT / "results" / "r1_final_sprints" / "natural_isopeptide_catalog_2026-12-16"
SUMMARY_TSV = CATALOG_DIR / "exhaustive_full_summary.tsv"
LYS_ASP_TSV = CATALOG_DIR / "exhaustive_full_summary_evaluated_lys_asp.tsv"

DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16")
if Path("/opt/soft/alphafold3").exists():
    AF3_BIN_DIR = "/opt/soft/anaconda3/envs/af3/bin"
    AF3_SCRIPT = "/opt/soft/alphafold3/run_alphafold.py"
else:
    AF3_BIN_DIR = "/data/miniforge3/envs/af3/bin"
    AF3_SCRIPT = "/data/tools/alphafold3/run_alphafold.py"

AF3_MODEL_DIR = next(
    (
        d
        for d in ("/opt/soft/alphafold3/models", "/data/tools/alphafold3/models", "/data/weights/af3")
        if (Path(d) / "af3.bin").is_file()
    ),
    "/opt/soft/alphafold3/models",
)
AF3_PYTHON = f"{AF3_BIN_DIR}/python"
AF3_DB_DIR = "/opt/soft/alphafold3/public_databases"
DEFAULT_JAX_CACHE = "<DATA_ROOT>/peptide_tag/af3_jax_cache"

# Locked 8 candidates (#479 + #484)
LOCKED_CANDIDATES: list[dict[str, Any]] = [
    {"cid": "A0A9X2H4H0_402", "uniprot": "A0A9X2H4H0", "dom_start": "402", "mut": None},
    {"cid": "A0A4Q7TZ11_381", "uniprot": "A0A4Q7TZ11", "dom_start": "381", "mut": None},
    {"cid": "A0AAW8EST4_348", "uniprot": "A0AAW8EST4", "dom_start": "348", "mut": None},
    {"cid": "A0AAV5P8C5_374", "uniprot": "A0AAV5P8C5", "dom_start": "374", "mut": None},
    {"cid": "D4YQI9_647", "uniprot": "D4YQI9", "dom_start": "647", "mut": None},
    {"cid": "A0A2A2HN99_340_S82A", "uniprot": "A0A2A2HN99", "dom_start": "340", "mut": ("S", 81, "A")},
    {"cid": "A0A0X8FHC7_783", "uniprot": "A0A0X8FHC7", "dom_start": "783", "mut": None},
    {"cid": "A0A1B2JLC7_493", "uniprot": "A0A1B2JLC7", "dom_start": "493", "mut": None},
]


def load_locked_rows() -> list[dict[str, Any]]:
    by_key: dict[tuple[str, str], dict[str, str]] = {}
    for tsv in (SUMMARY_TSV, LYS_ASP_TSV):
        with tsv.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                by_key[(row["uniprot"], str(row["dom_start"]))] = row

    out: list[dict[str, Any]] = []
    for spec in LOCKED_CANDIDATES:
        key = (spec["uniprot"], spec["dom_start"])
        if key not in by_key:
            raise KeyError(f"Missing locked candidate {key} in catalog TSVs")
        row = by_key[key]
        cseq_wt = row["catcher_seq"].strip()
        tseq = row["tag_seq"].strip()
        mode = row["split_mode"].strip()
        assert mode in ("N_tag", "C_tag"), f"Unexpected split_mode={mode} for {spec['cid']}"

        cseq = cseq_wt
        if spec["mut"] is not None:
            wt_aa, idx0, mut_aa = spec["mut"]
            assert cseq_wt[idx0] == wt_aa, f"{spec['cid']} expected {wt_aa} at 0-idx {idx0}, got {cseq_wt[idx0]}"
            cseq = cseq_wt[:idx0] + mut_aa + cseq_wt[idx0 + 1 :]
            assert "ETLIYNAVSIS" in cseq, f"{spec['cid']} missing ETLIYNAVSIS after S82A"
            assert "NS" not in cseq[idx0 - 2 : idx0 + 3], f"{spec['cid']} still has NS near S82A"

        precursor_wt = (tseq + cseq_wt) if mode == "N_tag" else (cseq_wt + tseq)
        if mode == "N_tag":
            tag_cols = (0, len(tseq))
            catcher_cols = (len(tseq), len(tseq) + len(cseq_wt))
        else:
            catcher_cols = (0, len(cseq_wt))
            tag_cols = (len(cseq_wt), len(cseq_wt) + len(tseq))

        out.append({
            "cid": spec["cid"],
            "uniprot": spec["uniprot"],
            "dom_start": int(spec["dom_start"]),
            "dom_end": int(row["dom_end"]),
            "pfam": row["pfam"],
            "split_mode": mode,
            "catcher_seq": cseq,
            "catcher_seq_wt": cseq_wt,
            "tag_seq": tseq,
            "precursor_seq_wt": precursor_wt,
            "catcher_cols": catcher_cols,
            "tag_cols": tag_cols,
            "is_lys_asp": int(row.get("is_lys_asp", 0)),
        })
    return out


def seq_sha12(seq: str) -> str:
    return hashlib.sha256(seq.encode("utf-8")).hexdigest()[:12]


def run_msa_for_sequence(cid: str, seq: str, msa_root: Path, jackhmmer_n_cpu: int = 16) -> Path:
    sha = seq_sha12(seq)
    seq_dir = msa_root / f"{cid}_{sha}"
    seq_dir.mkdir(parents=True, exist_ok=True)
    done_marker = seq_dir / f".done_msa_{sha}"
    job_name = f"msa_{cid}_{sha}"
    expected_data_json = seq_dir / job_name / f"{job_name}_data.json"
    if done_marker.exists() and expected_data_json.exists():
        return expected_data_json

    input_json = seq_dir / f"{job_name}_input.json"
    payload = {
        "name": job_name,
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": [101],
        "sequences": [{"protein": {"id": "A", "sequence": seq}}],
    }
    input_json.write_text(json.dumps(payload, indent=2) + "\n")
    cmd = [
        AF3_PYTHON,
        AF3_SCRIPT,
        f"--json_path={input_json}",
        f"--output_dir={seq_dir}",
        f"--db_dir={AF3_DB_DIR}",
        f"--jackhmmer_binary_path={AF3_BIN_DIR}/jackhmmer",
        f"--nhmmer_binary_path={AF3_BIN_DIR}/nhmmer",
        f"--hmmalign_binary_path={AF3_BIN_DIR}/hmmalign",
        f"--hmmsearch_binary_path={AF3_BIN_DIR}/hmmsearch",
        f"--hmmbuild_binary_path={AF3_BIN_DIR}/hmmbuild",
        "--run_data_pipeline=true",
        "--norun_inference",
        f"--jackhmmer_n_cpu={jackhmmer_n_cpu}",
        "--force_output_dir=true",
    ]
    env = os.environ.copy()
    env["PATH"] = f"{AF3_BIN_DIR}:{env.get('PATH', '')}"
    log_path = seq_dir / "msa.log"
    with log_path.open("w") as lf:
        proc = subprocess.run(cmd, env=env, stdout=lf, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0 or not expected_data_json.exists():
        raise RuntimeError(f"AF3 MSA failed for {cid} ({sha}), rc={proc.returncode}, see {log_path}")
    done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")
    return expected_data_json


def replace_a3m_query_seq(a3m_text: str, new_query_seq: str) -> str:
    """Replace row-0 query sequence in an A3M string while keeping all homolog alignments."""
    lines = [ln.strip() for ln in a3m_text.splitlines() if ln.strip()]
    assert len(lines) >= 2 and lines[0].startswith(">"), "Invalid A3M header"
    lines[1] = new_query_seq
    return "\n".join(lines) + "\n"


def slice_paired_and_catcher_a3m(
    precursor_a3m: str,
    catcher_seq: str,
    tag_seq: str,
    catcher_cols: tuple[int, int],
    tag_cols: tuple[int, int],
    cid: str,
    min_cov: float = 0.75,
) -> tuple[str, str, str, int, int]:
    """Slice precursor A3M into paired Catcher+Tag MSAs (>=min_cov on both) and Catcher-only A3M."""
    lines = [ln.strip() for ln in precursor_a3m.splitlines() if ln.strip()]
    records: list[tuple[str, str]] = []
    i = 0
    while i < len(lines):
        if lines[i].startswith(">") and i + 1 < len(lines):
            records.append((lines[i], lines[i + 1]))
            i += 2
        else:
            i += 1
    assert records, f"Empty precursor A3M for {cid}"

    c0, c1 = catcher_cols
    t0, t1 = tag_cols
    c_len = c1 - c0
    t_len = t1 - t0
    assert len(catcher_seq) == c_len, f"{cid}: catcher len {len(catcher_seq)} != {c_len}"
    assert len(tag_seq) == t_len, f"{cid}: tag len {len(tag_seq)} != {t_len}"

    paired_a_rows = [f">{cid}_A", catcher_seq]
    paired_b_rows = [f">{cid}_B", tag_seq]
    catcher_only_rows = [f">{cid}_A", catcher_seq]
    n_paired = 1
    n_catcher = 1

    for idx, (hdr, seq_raw) in enumerate(records):
        if idx == 0:
            continue
        aligned = "".join(ch for ch in seq_raw if not ch.islower())
        if len(aligned) < max(c1, t1):
            continue
        c_sub = aligned[c0:c1]
        t_sub = aligned[t0:t1]
        c_cov = sum(1 for ch in c_sub if ch != "-") / float(c_len)
        t_cov = sum(1 for ch in t_sub if ch != "-") / float(t_len)
        if c_cov >= min_cov:
            catcher_only_rows.extend([hdr, c_sub])
            n_catcher += 1
            if t_cov >= min_cov:
                sp5 = np.base_repr(n_paired, 36).zfill(5)[-5:]
                syn_hdr = f">tr|P{sp5}0|P{sp5}0_{sp5}"
                paired_a_rows.extend([syn_hdr, c_sub])
                paired_b_rows.extend([syn_hdr, t_sub])
                n_paired += 1

    paired_a = replace_a3m_query_seq("\n".join(paired_a_rows) + "\n", catcher_seq)
    paired_b = replace_a3m_query_seq("\n".join(paired_b_rows) + "\n", tag_seq)
    cat_a3m = replace_a3m_query_seq("\n".join(catcher_only_rows) + "\n", catcher_seq)
    return paired_a, paired_b, cat_a3m, n_paired, n_catcher


def validate_af3_jsons(json_paths: list[Path]) -> None:
    from alphafold3.common import folding_input
    from alphafold3.data import msa as af3_msa
    from alphafold3.data import msa_identifiers

    for jp in json_paths:
        raw = jp.read_text(encoding="utf-8")
        inp = folding_input.Input.from_json(raw)
        for ch in inp.chains:
            assert ch.unpaired_msa, f"{jp.name} chain {ch.id} empty unpaired_msa"
            m_unp = af3_msa.Msa.from_a3m(
                query_sequence=ch.sequence,
                chain_poly_type="proteinChain",
                a3m=ch.unpaired_msa,
                deduplicate=False,
            )
            assert m_unp.depth >= 1
            if ch.paired_msa:
                m_pair = af3_msa.Msa.from_a3m(
                    query_sequence=ch.sequence,
                    chain_poly_type="proteinChain",
                    a3m=ch.paired_msa,
                    deduplicate=False,
                )
                assert m_pair.depth >= 1
                assert all(
                    msa_identifiers.get_identifiers(d).species_id
                    for d in m_pair.descriptions[1:]
                ), f"{jp.name} chain {ch.id} has paired_msa rows without species_id"
    print(f"[Validate] {len(json_paths)}/{len(json_paths)} Input.from_json + Msa.from_a3m + species_id PASSED", flush=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--stage", choices=["msa", "assemble", "all-cpu", "infer"], default="all-cpu")
    ap.add_argument("--max-workers", type=int, default=8)
    ap.add_argument("--jackhmmer-cpus", type=int, default=16)
    ap.add_argument("--jax-cache-dir", type=Path, default=Path(DEFAULT_JAX_CACHE))
    args = ap.parse_args()

    out_root = args.out_root
    msa_dir = out_root / "msa_cache"
    jsons_dir = out_root / "assembled_jsons"
    preds_dir = out_root / "af3_preds"
    out_root.mkdir(parents=True, exist_ok=True)

    candidates = load_locked_rows()
    seeds = [101, 202, 303]

    if args.stage in ("msa", "all-cpu"):
        t0 = time.time()
        print(f"[MSA] Running parallel jackhmmer for {len(candidates)} precursors (workers={args.max_workers}, cpus={args.jackhmmer_cpus})...", flush=True)
        msa_paths: dict[str, Path] = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.max_workers) as pool:
            futs = {
                pool.submit(run_msa_for_sequence, c["cid"], c["precursor_seq_wt"], msa_dir, args.jackhmmer_cpus): c["cid"]
                for c in candidates
            }
            for fut in concurrent.futures.as_completed(futs):
                cid = futs[fut]
                msa_paths[cid] = fut.result()
                print(f"  [MSA done] {cid} -> {msa_paths[cid]}", flush=True)
        print(f"[MSA] All {len(msa_paths)} precursors finished in {time.time() - t0:.1f}s", flush=True)

    if args.stage in ("assemble", "all-cpu"):
        jsons_dir.mkdir(parents=True, exist_ok=True)
        built_jsons: list[Path] = []
        manifest_rows: list[dict[str, Any]] = []
        for c in candidates:
            cid = c["cid"]
            sha = seq_sha12(c["precursor_seq_wt"])
            data_json = msa_dir / f"{cid}_{sha}" / f"msa_{cid}_{sha}" / f"msa_{cid}_{sha}_data.json"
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
                "n_paired_msa": n_pair,
                "n_catcher_msa": n_cat,
                "holo_json": str(holo_p),
                "apo2x_json": str(apo_p),
            })
            print(f"  [Assembled] {cid}: paired_msa={n_pair}, catcher_msa={n_cat}", flush=True)

        assert len(built_jsons) == 16, f"Expected 16 JSONs, got {len(built_jsons)}"
        validate_af3_jsons(built_jsons)
        (out_root / "exh_miner_af3_manifest.json").write_text(json.dumps(manifest_rows, indent=2) + "\n")
        print(f"[Assemble] Wrote {len(built_jsons)} JSONs + exh_miner_af3_manifest.json", flush=True)

    if args.stage == "infer":
        preds_dir.mkdir(parents=True, exist_ok=True)
        args.jax_cache_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            AF3_PYTHON,
            AF3_SCRIPT,
            f"--input_dir={jsons_dir}",
            f"--output_dir={preds_dir}",
            f"--model_dir={AF3_MODEL_DIR}",
            f"--db_dir={AF3_DB_DIR}",
            f"--jax_compilation_cache_dir={args.jax_cache_dir}",
            "--norun_data_pipeline",
            "--run_inference",
            "--num_diffusion_samples=5",
        ]
        env = os.environ.copy()
        env["PATH"] = f"{AF3_BIN_DIR}:{env.get('PATH', '')}"
        env["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
        env.setdefault("CUDA_VISIBLE_DEVICES", "0")
        print(f"[Infer] Launching 16-job AF3 batch -> {preds_dir}", flush=True)
        subprocess.run(cmd, env=env, check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
