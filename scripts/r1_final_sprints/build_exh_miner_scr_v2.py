#!/usr/bin/env python3
"""Build & run 3-seed sel_tag_scr_v2 AF3 negative controls for top 5 exh_miner splits."""
from __future__ import annotations

import argparse
import json
import os
import random
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

AF3_PYTHON = "/opt/soft/anaconda3/envs/af3/bin/python"
AF3_BIN_DIR = "/opt/soft/anaconda3/envs/af3/bin"
AF3_SCRIPT = "/opt/soft/alphafold3/run_alphafold.py"
AF3_MODEL_DIR = "/opt/soft/alphafold3/models"
AF3_DB_DIR = "/opt/soft/alphafold3/public_databases"
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16")
DEFAULT_CIDS = (
    "A0AAV5P8C5_374",
    "D4YQI9_647",
    "A0A9X2H4H0_402",
    "A0A1B2JLC7_493",
    "A0AAW8EST4_348",
)
NGLYC_RE = re.compile(r"N[^P][ST]")
FURIN_RE = re.compile(r"R.[KR]R")


def make_same_comp_scramble(tag_seq: str, cat_pos_1idx: int, seed: int) -> str:
    """Return a same-composition scramble that mutates the catalytic position and avoids sequons."""
    rng = random.Random(seed)
    chars = list(tag_seq)
    orig_cat = chars[cat_pos_1idx - 1]
    for _ in range(500):
        cand_chars = chars[:]
        rng.shuffle(cand_chars)
        cand = "".join(cand_chars)
        if (
            cand != tag_seq
            and cand[cat_pos_1idx - 1] != orig_cat
            and not NGLYC_RE.search(cand)
            and not FURIN_RE.search(cand)
            and "NG" not in cand
            and "NS" not in cand
        ):
            return cand
    for shift in range(1, len(tag_seq)):
        cand = tag_seq[shift:] + tag_seq[:shift]
        if (
            cand != tag_seq
            and cand[cat_pos_1idx - 1] != orig_cat
            and not NGLYC_RE.search(cand)
            and not FURIN_RE.search(cand)
        ):
            return cand
    raise RuntimeError(f"Could not scramble {tag_seq}")


def build_scr_v2(out_root: Path, cids: list[str]) -> list[dict[str, Any]]:
    """Build 5 sel_tag_scr_v2 JSONs from exh_miner holo_paired JSONs and validate with AF3."""
    af3_man = {r["cid"]: r for r in json.loads((out_root / "exh_miner_af3_manifest.json").read_text())}
    s1a_man = {r["catcher_id"]: r for r in json.loads((out_root / "exh_miner_stage1a_manifest.json").read_text())}

    scr_dir = out_root / "scr_v2_jsons"
    scr_dir.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, Any]] = []
    written: list[Path] = []

    for idx, cid in enumerate(cids, 1):
        holo_p = Path(af3_man[cid]["holo_json"])
        holo = json.loads(holo_p.read_text())
        s1a = s1a_man[cid]
        asx_chain, asx_pos = s1a["asx"]
        if asx_chain != "B":
            raise ValueError(f"{cid}: expected catalytic Asx on chain B, got {s1a['asx']}")

        prot_a = holo["sequences"][0]["protein"]
        prot_b = holo["sequences"][1]["protein"]
        assert prot_a["id"] == "A" and prot_b["id"] == "B"
        tag_seq = prot_b["sequence"]
        scr_seq = make_same_comp_scramble(tag_seq, int(asx_pos), seed=900 + idx)

        jid = f"{cid}__sel_tag_scr_v2"
        payload = {
            "name": jid,
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": [101, 202, 303],
            "sequences": [
                {
                    "protein": {
                        "id": "A",
                        "sequence": prot_a["sequence"],
                        "unpairedMsa": prot_a["unpairedMsa"],
                        "pairedMsa": "",
                        "templates": [],
                    }
                },
                {
                    "protein": {
                        "id": "B",
                        "sequence": scr_seq,
                        "unpairedMsa": "",
                        "pairedMsa": "",
                        "templates": [],
                    }
                },
            ],
        }
        jp = scr_dir / f"{jid}.json"
        jp.write_text(json.dumps(payload, indent=2) + "\n")
        written.append(jp)
        rows.append({
            "job_id": jid,
            "cid": cid,
            "orig_tag": tag_seq,
            "scr_tag": scr_seq,
            "asx_pos_B": int(asx_pos),
            "json_path": str(jp),
        })
        print(f"  [Built] {jid}: {tag_seq} -> {scr_seq} (asx B:{asx_pos} {tag_seq[int(asx_pos)-1]}->{scr_seq[int(asx_pos)-1]})", flush=True)

    val_code = "\n".join([
        "from pathlib import Path; import sys",
        "from alphafold3.common import folding_input",
        "from alphafold3.data import msa",
        "for p in sys.argv[1:]:",
        "    inp = folding_input.Input.from_json(Path(p).read_text())",
        "    ch = inp.chains[0]",
        "    m = msa.Msa.from_a3m(query_sequence=ch.sequence, chain_poly_type='proteinChain', a3m=ch.unpaired_msa, deduplicate=False)",
        "    assert m.depth >= 1, p",
        "    assert inp.chains[1].unpaired_msa == '' and inp.chains[1].paired_msa == '', p",
        "print(f'[Validate] {len(sys.argv)-1}/{len(sys.argv)-1} Input.from_json + Msa.from_a3m PASSED')",
    ])
    subprocess.run([AF3_PYTHON, "-c", val_code, *[str(p) for p in written]], check=True)
    man_p = out_root / "exh_miner_scr_v2_manifest.json"
    man_p.write_text(json.dumps(rows, indent=2) + "\n")
    print(f"[Manifest] Wrote {len(rows)} jobs -> {man_p}", flush=True)
    return rows


def run_infer(out_root: Path, jax_cache_dir: Path) -> None:
    """Run AF3 inference for scr_v2_jsons into af3_preds."""
    scr_dir = out_root / "scr_v2_jsons"
    preds_dir = out_root / "af3_preds"
    preds_dir.mkdir(parents=True, exist_ok=True)
    jax_cache_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        AF3_PYTHON,
        AF3_SCRIPT,
        f"--input_dir={scr_dir}",
        f"--output_dir={preds_dir}",
        f"--model_dir={AF3_MODEL_DIR}",
        f"--db_dir={AF3_DB_DIR}",
        f"--jax_compilation_cache_dir={jax_cache_dir}",
        "--norun_data_pipeline",
        "--run_inference",
        "--num_diffusion_samples=5",
    ]
    env = os.environ.copy()
    env["PATH"] = f"{AF3_BIN_DIR}:{env.get('PATH', '')}"
    env["XLA_FLAGS"] = "--xla_gpu_enable_triton_gemm=false"
    env.setdefault("CUDA_VISIBLE_DEVICES", "0")
    print(f"[Infer] Launching scr_v2 AF3 batch -> {preds_dir}", flush=True)
    subprocess.run(cmd, env=env, check=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("build", "infer"), required=True)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--cids", nargs="+", default=list(DEFAULT_CIDS))
    ap.add_argument("--jax-cache-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/af3_jax_cache"))
    args = ap.parse_args()
    if args.stage == "build":
        build_scr_v2(args.out_root, args.cids)
    else:
        run_infer(args.out_root, args.jax_cache_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
