#!/usr/bin/env python3
"""Build Bundle A surgical AF3 manifest (22 0-MSA 3-seed JSONs):
  - Y66F_cN13Q_tS9A (6 JSONs: holo, apo1x, apo2x, sel_tag_scr_v2_{1,2,3})
  - w9_L108_R87{L,M,F,V}_N24R (16 JSONs: holo, apo1x, apo2x, sel_tag_scr_v2)
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys
from typing import Any, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_sprint3_diversity import _write_af3_json  # noqa: E402
from build_wave7_af3_manifest import AF3_PYTHON  # noqa: E402
from score_v21_pipeline import check_p0_seq_hygiene_v21  # noqa: E402
from build_y66f_polish_and_stage3 import (  # noqa: E402
    Y66F_WT_CATCHER,
    Y66F_WT_TAG,
    apply_mutations,
    check_polish_hygiene,
    make_same_comp_scramble,
)

DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/bundle_a_surgical_af3_2026-12-18")
SEEDS = (101, 202, 303)

W9_L108_WT_CATCHER = (
    "MSTVTTMKAPGAAATFTAPNTVYNVIPKPAGLTGYEVTVTVTYGDDTWVIVEFVADAADAARAKALGIPTANAGDTAADLAAEAAARTTVTDDGEAVAADITATATAV"
)
W9_L108_WT_TAG = "MPRVTVADAATTRA"

NGLYC_RE = re.compile(r"N[^P][ST]")
FURIN_RE = re.compile(r"R.[KR]R")


def verify_bundle_a_anchors() -> None:
    """Assert exact residue anchors on Y66F and w9_L108 WT sequences."""
    assert Y66F_WT_CATCHER[12] == "N", f"Y66F A:13 expected N, got {Y66F_WT_CATCHER[12]}"
    assert Y66F_WT_CATCHER[52] == "K" and Y66F_WT_CATCHER[33] == "E"
    assert Y66F_WT_TAG[7:9] == "DS", f"Y66F B:8-9 expected DS, got {Y66F_WT_TAG[7:9]}"

    assert len(W9_L108_WT_CATCHER) == 108
    assert W9_L108_WT_CATCHER[7] == "K", f"w9_L108 A:8 expected K, got {W9_L108_WT_CATCHER[7]}"
    assert W9_L108_WT_CATCHER[23] == "N", f"w9_L108 A:24 expected N, got {W9_L108_WT_CATCHER[23]}"
    assert W9_L108_WT_CATCHER[51] == "E", f"w9_L108 A:52 expected E, got {W9_L108_WT_CATCHER[51]}"
    assert W9_L108_WT_CATCHER[86] == "R", f"w9_L108 A:87 expected R, got {W9_L108_WT_CATCHER[86]}"
    assert len(W9_L108_WT_TAG) == 14
    assert W9_L108_WT_TAG[7] == "D", f"w9_L108 B:8 expected D, got {W9_L108_WT_TAG[7]}"


def make_distinct_scrambles(tag_seq: str, cat_pos_1idx: int, n: int, base_seed: int, *, step: int = 37) -> list[str]:
    out: list[str] = []
    seen = {tag_seq}
    for k in range(n):
        scr = make_same_comp_scramble(
            tag_seq,
            cat_pos_1idx=cat_pos_1idx,
            seed=base_seed + k * step,
            exclude=tuple(seen),
        )
        assert scr not in seen
        assert sorted(scr) == sorted(tag_seq)
        assert scr[cat_pos_1idx - 1] != tag_seq[cat_pos_1idx - 1]
        seen.add(scr)
        out.append(scr)
    return out


def build_bundle_a_specs() -> list[dict[str, Any]]:
    verify_bundle_a_anchors()
    specs: list[dict[str, Any]] = []

    y_cseq = apply_mutations(Y66F_WT_CATCHER, {13: "Q"})
    y_tseq = apply_mutations(Y66F_WT_TAG, {9: "A"})
    check_polish_hygiene(y_cseq, y_tseq, label="Y66F_cN13Q_tS9A", is_combo=True, check_toxsyn=False)
    y_hyg_ok, y_hyg_reason = check_p0_seq_hygiene_v21(y_cseq, y_tseq, "Lys-Asp", ("A", 53), ("B", 8))
    assert y_hyg_ok, f"Y66F_cN13Q_tS9A: P0 hygiene failed: {y_hyg_reason}"
    y_scrs = make_distinct_scrambles(y_tseq, cat_pos_1idx=8, n=3, base_seed=43, step=1)
    specs.append(
        {
            "catcher_id": "Y66F_cN13Q_tS9A",
            "family": "w8_L104_Y66F",
            "cseq": y_cseq,
            "tseq": y_tseq,
            "lys": ["A", 53],
            "asx": ["B", 8],
            "glu": ["A", 34],
            "scrambles": [("sel_tag_scr_v2_1", y_scrs[0]), ("sel_tag_scr_v2_2", y_scrs[1]), ("sel_tag_scr_v2_3", y_scrs[2])],
        }
    )

    for idx, r87_aa in enumerate(("L", "M", "F", "V"), 1):
        cid = f"w9_L108_R87{r87_aa}_N24R"
        cseq = apply_mutations(W9_L108_WT_CATCHER, {24: "R", 87: r87_aa})
        tseq = W9_L108_WT_TAG
        hyg_ok, hyg_reason = check_p0_seq_hygiene_v21(cseq, tseq, "Lys-Asp", ("A", 8), ("B", 8))
        assert hyg_ok, f"{cid}: P0 hygiene failed: {hyg_reason}"
        assert "C" not in cseq and "C" not in tseq
        assert not NGLYC_RE.search(cseq) and not NGLYC_RE.search(tseq)
        assert not FURIN_RE.search(cseq) and not FURIN_RE.search(tseq)
        assert "NG" not in tseq
        scr = make_distinct_scrambles(tseq, cat_pos_1idx=8, n=1, base_seed=5300 + idx)[0]
        specs.append(
            {
                "catcher_id": cid,
                "family": "w9_L108",
                "cseq": cseq,
                "tseq": tseq,
                "lys": ["A", 8],
                "asx": ["B", 8],
                "glu": ["A", 52],
                "scrambles": [("sel_tag_scr_v2", scr)],
            }
        )
    return specs


def build_bundle_a_manifest(out_root: Path, *, validate_af3: bool = True) -> Path:
    specs = build_bundle_a_specs()
    af3_dir = out_root / "inputs"
    af3_dir.mkdir(parents=True, exist_ok=True)

    jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for spec in specs:
        cid = spec["catcher_id"]
        cseq = spec["cseq"]
        tseq = spec["tseq"]
        modes: list[tuple[str, list[tuple[str, str]]]] = [
            ("holo", [("A", cseq), ("B", tseq)]),
            ("apo1x", [("A", cseq)]),
            ("apo2x", [("A", cseq), ("B", cseq)]),
            *[(mname, [("A", cseq), ("B", sseq)]) for mname, sseq in spec["scrambles"]],
        ]
        for em, chs in modes:
            jid = f"{cid}__{em}"
            jp = af3_dir / f"{jid}.json"
            _write_af3_json(jp, jid, chs, SEEDS)
            written_jsons.append(jp)
            jobs.append(
                {
                    "job_id": jid,
                    "catcher_id": cid,
                    "family": spec["family"],
                    "eval_mode": em,
                    "chemistry": "Lys-Asp",
                    "lys": spec["lys"],
                    "asx": spec["asx"],
                    "glu": spec["glu"],
                    "cseq": cseq,
                    "tseq": tseq,
                    "json_path": str(jp),
                }
            )

    assert len(written_jsons) == 22, f"Expected 22 JSONs, got {len(written_jsons)}"
    if validate_af3 and Path(AF3_PYTHON).exists():
        val_code = (
            "from pathlib import Path; import sys; "
            "from alphafold3.common import folding_input; "
            "[folding_input.Input.from_json(Path(p).read_text()) for p in sys.argv[1:]]; "
            "print(f'[Validate] {len(sys.argv)-1}/{len(sys.argv)-1} Input.from_json PASSED')"
        )
        val_env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
        subprocess.run([AF3_PYTHON, "-c", val_code, *[str(p) for p in written_jsons]], env=val_env, check=True)

    man_p = out_root / "bundle_a_manifest.json"
    man_p.write_text(
        json.dumps(
            {
                "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "n_jobs": len(jobs),
                "seeds": list(SEEDS),
                "jobs": jobs,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(f"[BundleA] Wrote {len(jobs)} AF3 JSONs -> {man_p}", flush=True)
    return man_p


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--skip-af3-validate", action="store_true")
    args = ap.parse_args()
    build_bundle_a_manifest(args.out_root, validate_af3=not args.skip_af3_validate)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
