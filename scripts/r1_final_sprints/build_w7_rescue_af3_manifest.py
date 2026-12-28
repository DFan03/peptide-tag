#!/usr/bin/env python3
"""
Wave-7 Rescue & Packing-Polish CPU Funnel (#564):
  1. L106_310x_17_s6: 8 surgical H78/S42 rescues (H78{L,I,V,F} & H78{L,F}+S42{A,V})
     -> Rosetta IA + PROPKA3 -> top 4 to 3-seed AF3.
  2. L98_310x_1_s4: triad-frozen (K48, E87, D8, 5.5 A CHDEKRSNTQ ban) SolubleMPNN
     packing polish (16 seqs) -> Rosetta IA + PROPKA3 -> top 4 to 3-seed AF3.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import gemmi

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_sprint1_denovo import thread_pdb_from_cif  # noqa: E402
from build_sprint3_diversity import (  # noqa: E402
    SOLUBLEMPNN_CKPT_DEFAULT,
    _write_af3_json,
    check_sequence_hygiene,
    detect_ligandmpnn_run,
    detect_mpnn_python,
)
from build_wave7_af3_manifest import (  # noqa: E402
    AF3_PYTHON,
    _parse_mpnn_seqs,
    build_omit_per_residue_json,
    make_same_comp_scramble,
    run_rosetta_single_relax_ia,
)
from score_sprint1_stage1 import evaluate_af3_dir_metrics  # noqa: E402
from score_v21_pipeline import run_propka_v21  # noqa: E402
from sprint2_utils import compute_fto_identities, compute_net_charge  # noqa: E402

W7_MANIFEST = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/wave7_stage1a_manifest.json")
W7_AF3_OUT = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/w7_rescue_af3_2026-12-17")


def _score_and_filter_variant(
    uid: str,
    base_cif: Path,
    cseq: str,
    tseq: str,
    idx_k: int,
    idx_e: int,
    work_dir: Path,
    min_dG: float = -60.0,
) -> dict[str, Any] | None:
    qc = compute_net_charge(cseq)
    qt = compute_net_charge(tseq)
    if not (qc * qt < 0.0):
        return None
    try:
        check_sequence_hygiene(cseq, uid, is_tag=False)
        hyg_t = check_sequence_hygiene(tseq, f"{uid}_tag", is_tag=True)
        if hyg_t["fto_global"] >= 0.35:
            return None
        fto_c, _ = compute_fto_identities(cseq, tseq)
        if fto_c >= 0.30:
            return None
    except AssertionError:
        return None

    thr_pdb = work_dir / f"{uid}_threaded.pdb"
    if not thr_pdb.exists():
        thread_pdb_from_cif(base_cif, thr_pdb, {"A": cseq, "B": tseq})
    ia = run_rosetta_single_relax_ia(thr_pdb, work_dir, uid)
    if not ia or ia["dG_separated"] > min_dG:
        return None
    pk = run_propka_v21(
        Path(ia["relaxed_pdb"]),
        lys_ref=("A", idx_k),
        asx_ref=("B", 8),
        acid_ref=("A", idx_e),
        chem="Lys-Asp",
        tmp_dir=work_dir,
        uid=uid,
    )
    return {
        "catcher_id": uid,
        "L_c": len(cseq),
        "L_T": len(tseq),
        "chemistry": "Lys-Asp",
        "lys": ["A", idx_k],
        "asx": ["B", 8],
        "glu": ["A", idx_e],
        "cseq": cseq,
        "tseq": tseq,
        "qC": round(qc, 2),
        "qT": round(qt, 2),
        **{k: v for k, v in ia.items() if k != "relaxed_pdb"},
        **pk,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--top-l106", type=int, default=4)
    ap.add_argument("--top-l98", type=int, default=4)
    args = ap.parse_args()

    out_root = args.out_root
    work_dir = out_root / "work"
    af3_dir = out_root / "assembled_jsons"
    work_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    rows = {r["catcher_id"]: r for r in json.loads(W7_MANIFEST.read_text())}
    l106_row = next(v for k, v in rows.items() if "L106_310x_17_s6" in k)
    l98_row = next(v for k, v in rows.items() if "L98_310x_1_s4" in k)

    # 1. L106_310x_17_s6 surgical H78/S42 rescues (8 variants -> top 4)
    l106_cid = l106_row["catcher_id"]
    l106_cif = Path(evaluate_af3_dir_metrics(W7_AF3_OUT / f"{l106_cid}__holo")["best_cif"])
    c_wt = l106_row["cseq"]
    t_wt = l106_row["tseq"]
    assert c_wt[41] == "S" and c_wt[77] == "H"

    l106_muts = [
        ("w7_L106_H78L", {77: "L"}),
        ("w7_L106_H78I", {77: "I"}),
        ("w7_L106_H78V", {77: "V"}),
        ("w7_L106_H78F", {77: "F"}),
        ("w7_L106_H78L_S42A", {77: "L", 41: "A"}),
        ("w7_L106_H78L_S42V", {77: "L", 41: "V"}),
        ("w7_L106_H78F_S42A", {77: "F", 41: "A"}),
        ("w7_L106_H78F_S42V", {77: "F", 41: "V"}),
    ]
    l106_scored: list[dict[str, Any]] = []
    for uid, mdict in l106_muts:
        chars = list(c_wt)
        for idx0, aa in mdict.items():
            chars[idx0] = aa
        res = _score_and_filter_variant(
            uid, l106_cif, "".join(chars), t_wt,
            int(l106_row["lys"][1]), int(l106_row["glu"][1]),
            work_dir / "l106",
        )
        if res is not None:
            l106_scored.append(res)
            print(f"[L106] {uid}: dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, sc={res['sc_value']:.3f}, pk_acid={res['pka_acid']:.2f}, pk_ok={res['propka_v21_pass']}", flush=True)

    l106_scored.sort(key=lambda x: (0 if x.get("propka_v21_pass") else 1, -x["pka_acid"], x["dG_separated"]))
    l106_top = l106_scored[: args.top_l106]

    # 2. L98_310x_1_s4 triad-frozen SolubleMPNN packing polish (16 seqs -> top 4)
    l98_cid = l98_row["catcher_id"]
    l98_cif = Path(evaluate_af3_dir_metrics(W7_AF3_OUT / f"{l98_cid}__holo")["best_cif"])
    l98_dir = work_dir / "l98"
    l98_dir.mkdir(parents=True, exist_ok=True)
    l98_pdb = l98_dir / "l98_wt_best.pdb"
    if not l98_pdb.exists():
        gemmi.read_structure(str(l98_cif)).write_pdb(str(l98_pdb))
    omit_json = l98_dir / "omit_per_res.json"
    build_omit_per_residue_json(l98_pdb, int(l98_row["lys"][1]), int(l98_row["glu"][1]), omit_json)

    mpnn_out = l98_dir / "sol_mpnn"
    if not list((mpnn_out / "seqs").glob("*.fa")):
        mpnn_out.mkdir(parents=True, exist_ok=True)
        mpnn_env = dict(os.environ)
        mpnn_env["CUDA_VISIBLE_DEVICES"] = ""
        mpnn_env["OMP_NUM_THREADS"] = "1"
        mpnn_env["MKL_NUM_THREADS"] = "1"
        mpnn_env["OPENBLAS_NUM_THREADS"] = "1"
        mpnn_env["TORCH_NUM_THREADS"] = "1"
        cmd = [
            detect_mpnn_python(),
            detect_ligandmpnn_run(),
            "--model_type", "soluble_mpnn",
            "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT,
            "--pdb_path", str(l98_pdb),
            "--out_folder", str(mpnn_out),
            "--fixed_residues", f"A{l98_row['lys'][1]} A{l98_row['glu'][1]} B8",
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--temperature", "0.10",
            "--batch_size", "8",
            "--number_of_batches", "2",
            "--seed", "8801",
        ]
        subprocess.run(cmd, env=mpnn_env, check=True, capture_output=True, text=True)

    seq_cands = _parse_mpnn_seqs(mpnn_out / "seqs", "l98_wt_best")
    seq_cands.sort(key=lambda x: (x[0], x[1]), reverse=True)
    l98_scored: list[dict[str, Any]] = []
    seen_seqs: set[str] = set()
    for s_idx, (_, conf, cseq, tseq, _, _) in enumerate(seq_cands, 1):
        if (cseq, tseq) in seen_seqs:
            continue
        seen_seqs.add((cseq, tseq))
        uid = f"w7_L98_pol_s{s_idx}"
        res = _score_and_filter_variant(
            uid, l98_cif, cseq, tseq,
            int(l98_row["lys"][1]), int(l98_row["glu"][1]),
            l98_dir,
        )
        if res is not None:
            l98_scored.append(res)
            print(f"[L98] {uid}: dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, sc={res['sc_value']:.3f}, pk_acid={res['pka_acid']:.2f}, pk_ok={res['propka_v21_pass']}", flush=True)

    l98_scored.sort(
        key=lambda x: (
            0 if x.get("propka_v21_pass") else 1,
            -(x["packstat"] + x["sc_value"]),
            x["dG_separated"],
        )
    )
    l98_top = l98_scored[: args.top_l98]

    # 3. Assemble 3-seed AF3 JSONs (holo, apo1x, apo2x, sel_tag_scr_v2) + validate Input.from_json
    survivors = l106_top + l98_top
    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for s in survivors:
        cid = s["catcher_id"]
        cseq = s["cseq"]
        tseq = s["tseq"]
        scr = make_same_comp_scramble(tseq, cat_pos_1idx=8, seed=42)
        for em, chs in (
            ("holo", [("A", cseq), ("B", tseq)]),
            ("apo1x", [("A", cseq)]),
            ("apo2x", [("A", cseq), ("B", cseq)]),
            ("sel_tag_scr_v2", [("A", cseq), ("B", scr)]),
        ):
            jid = f"{cid}__{em}"
            jp = af3_dir / f"{jid}.json"
            _write_af3_json(jp, jid, chs, seeds)
            written_jsons.append(jp)
            af3_jobs.append({**s, "job_id": jid, "eval_mode": em, "json_path": str(jp)})

    if written_jsons:
        val_code = (
            "from pathlib import Path; import sys; "
            "from alphafold3.common import folding_input; "
            "[folding_input.Input.from_json(Path(p).read_text()) for p in sys.argv[1:]]; "
            "print(f'[Validate] {len(sys.argv)-1}/{len(sys.argv)-1} Input.from_json PASSED')"
        )
        val_env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
        subprocess.run([AF3_PYTHON, "-c", val_code, *[str(p) for p in written_jsons]], env=val_env, check=True)

    man_p = out_root / "w7_rescue_af3_manifest.json"
    man_p.write_text(json.dumps(af3_jobs, indent=2) + "\n")
    print(f"[W7 Rescue] DONE: {len(l106_top)} L106 + {len(l98_top)} L98 ({len(af3_jobs)} AF3 JSONs) -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
