#!/usr/bin/env python3
"""
Build and validate the 5-job R1 Follow-up Paired-MSA AF3 Manifest (#583):
  1. E6MHV8_500__sel_tag_scr_v2
  2. A0A9X2H4H0_402_Tsteer2__sel_tag_scr_v2
  3. A0A9X2H4H0_402_patch4_Tsteer2 (V71K+A51K+L28Q+V90Q Catcher + Tsteer2 Tag):
     holo_paired, apo2x, sel_tag_scr_v2
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_exh_miner_af3_manifest import (  # noqa: E402
    AF3_PYTHON,
    replace_a3m_query_seq,
    seq_sha12,
    slice_paired_and_catcher_a3m,
    validate_af3_jsons,
)
from build_wave7_af3_manifest import make_same_comp_scramble  # noqa: E402

DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/r1_followup_af3_2026-12-17")
SHARED_MSA_CACHE = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/msa_cache")
E6_HOLO_JSON = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_batch2_af3_2026-12-17/assembled_jsons/E6MHV8_500__holo_paired.json")
A0A_HOLO_JSON = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/assembled_jsons/A0A9X2H4H0_402__holo_paired.json")
A0A_TS2_JSON = Path("<DATA_ROOT>/peptide_tag/runs/exh_miner_batch2_af3_2026-12-17/assembled_jsons/A0A9X2H4H0_402_Tsteer2__holo_paired.json")


def _make_scr_json(src_holo_json: Path, dst_json: Path, job_name: str, cat_pos_1idx: int) -> Path:
    d = json.loads(src_holo_json.read_text())
    cseq = d["sequences"][0]["protein"]["sequence"]
    tseq = d["sequences"][1]["protein"]["sequence"]
    cat_unp = d["sequences"][0]["protein"]["unpairedMsa"]
    scr_seq = make_same_comp_scramble(tseq, cat_pos_1idx=cat_pos_1idx, seed=42)
    payload = {
        "name": job_name,
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": [101, 202, 303],
        "sequences": [
            {"protein": {"id": "A", "sequence": cseq, "unpairedMsa": cat_unp, "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": scr_seq, "unpairedMsa": f">{job_name}_B\n{scr_seq}\n", "pairedMsa": "", "templates": []}},
        ],
    }
    dst_json.write_text(json.dumps(payload) + "\n")
    return dst_json


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    args = ap.parse_args()

    out_root = args.out_root
    jsons_dir = out_root / "assembled_jsons"
    jsons_dir.mkdir(parents=True, exist_ok=True)
    built: list[Path] = []

    # 1. E6MHV8_500__sel_tag_scr_v2 (B:10=N)
    built.append(_make_scr_json(E6_HOLO_JSON, jsons_dir / "E6MHV8_500__sel_tag_scr_v2.json", "E6MHV8_500__sel_tag_scr_v2", 10))

    # 2. A0A9X2H4H0_402_Tsteer2__sel_tag_scr_v2 (B:10=D)
    built.append(_make_scr_json(A0A_TS2_JSON, jsons_dir / "A0A9X2H4H0_402_Tsteer2__sel_tag_scr_v2.json", "A0A9X2H4H0_402_Tsteer2__sel_tag_scr_v2", 10))

    # 3. A0A9X2H4H0_402_patch4_Tsteer2 (V71K+A51K+L28Q+V90Q Catcher + Tsteer2 Tag)
    a0a_wt = json.loads(A0A_HOLO_JSON.read_text())
    c_wt = a0a_wt["sequences"][0]["protein"]["sequence"]
    t_ts2 = json.loads(A0A_TS2_JSON.read_text())["sequences"][1]["protein"]["sequence"]
    t_wt = a0a_wt["sequences"][1]["protein"]["sequence"]

    chars = list(c_wt)
    for idx0, wt_aa, mut_aa in ((27, "L", "Q"), (50, "A", "K"), (70, "V", "K"), (89, "V", "Q")):
        assert chars[idx0] == wt_aa, f"Expected {wt_aa} at 0-idx {idx0}, got {chars[idx0]}"
        chars[idx0] = mut_aa
    c_patch = "".join(chars)

    precursor_wt = c_wt + t_wt
    sha = seq_sha12(precursor_wt)
    data_json = SHARED_MSA_CACHE / f"A0A9X2H4H0_402_{sha}" / f"msa_A0A9X2H4H0_402_{sha}" / f"msa_A0A9X2H4H0_402_{sha}_data.json"
    assert data_json.exists(), f"Missing MSA data json: {data_json}"
    precursor_a3m = json.loads(data_json.read_text())["sequences"][0]["protein"]["unpairedMsa"]
    paired_a, paired_b, cat_a3m, n_pair, n_cat = slice_paired_and_catcher_a3m(
        precursor_a3m=precursor_a3m,
        catcher_seq=c_patch,
        tag_seq=t_ts2,
        catcher_cols=(0, len(c_wt)),
        tag_cols=(len(c_wt), len(c_wt) + len(t_wt)),
        cid="A0A9X2H4H0_402_patch4_Tsteer2",
    )

    p_cid = "A0A9X2H4H0_402_patch4_Tsteer2"
    holo_p = jsons_dir / f"{p_cid}__holo_paired.json"
    holo_p.write_text(json.dumps({
        "name": f"{p_cid}__holo_paired",
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": [101, 202, 303],
        "sequences": [
            {"protein": {"id": "A", "sequence": c_patch, "unpairedMsa": cat_a3m, "pairedMsa": paired_a, "templates": []}},
            {"protein": {"id": "B", "sequence": t_ts2, "unpairedMsa": paired_b, "pairedMsa": paired_b, "templates": []}},
        ],
    }) + "\n")
    built.append(holo_p)

    apo_p = jsons_dir / f"{p_cid}__apo2x.json"
    apo_p.write_text(json.dumps({
        "name": f"{p_cid}__apo2x",
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": [101, 202, 303],
        "sequences": [
            {"protein": {"id": "A", "sequence": c_patch, "unpairedMsa": cat_a3m, "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": c_patch, "unpairedMsa": cat_a3m, "pairedMsa": "", "templates": []}},
        ],
    }) + "\n")
    built.append(apo_p)
    built.append(_make_scr_json(holo_p, jsons_dir / f"{p_cid}__sel_tag_scr_v2.json", f"{p_cid}__sel_tag_scr_v2", 10))

    val_env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    val_code = (
        "import sys; from pathlib import Path; "
        "sys.path.insert(0, '<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints'); "
        "from build_exh_miner_af3_manifest import validate_af3_jsons; "
        "validate_af3_jsons([Path(p) for p in sys.argv[1:]])"
    )
    subprocess.run([AF3_PYTHON, "-c", val_code, *[str(p) for p in built]], env=val_env, check=True)
    man_p = out_root / "r1_followup_manifest.json"
    man_p.write_text(json.dumps([{"json": str(p)} for p in built], indent=2) + "\n")
    print(f"[R1 Followup] DONE: {len(built)} AF3 JSONs -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
