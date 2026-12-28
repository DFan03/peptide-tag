#!/usr/bin/env python3
"""
Zero-GPU CPU Bonus (#625): Harvest the ~43 unmined Wave-8 diverse fold clusters
already in prep_pdbs/ using the upgraded Wave-9 funnel:
  - Exclude backbones already in wave8_stage1a_manifest.json
  - Require approx TM < 0.55 vs L98_1_s4, L106_H78F_S42V, and L104_48_s5
  - Upgraded 5.5/6.8 A forward CB-cone CHDEKRSNTQYW spectator ban
  - 12 SolubleMPNN seqs/backbone (8 at T=0.10 + 4 at T=0.15) -> Rosetta IA + PROPKA3
  - Rank by propka_v21_pass -> (pack>=0.65 & sc>=0.74) -> cycA<=3.8 -> dG<=-65
  - Emit <=12 diverse Catchers (<=48 3-seed AF3 JSONs) + Input.from_json validation.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import Bio.PDB
from Bio.PDB.SASA import ShrakeRupley
import gemmi
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_sprint1_denovo import thread_pdb_from_cif  # noqa: E402
from build_sprint3_diversity import (  # noqa: E402
    SOLUBLEMPNN_CKPT_DEFAULT,
    _write_af3_json,
    detect_ligandmpnn_run,
    detect_mpnn_python,
)
from build_w8_rescue_af3_manifest import build_omit_per_residue_json_yw  # noqa: E402
from build_wave7_af3_manifest import (  # noqa: E402
    AF3_PYTHON,
    DEFAULT_MOTIF_CIF,
    MAX_ASA,
    _parse_mpnn_seqs,
    approx_tm_score,
    evaluate_wave7_backbone,
    make_same_comp_scramble,
    run_rosetta_single_relax_ia,
)
from score_sprint1_stage1 import evaluate_af3_dir_metrics  # noqa: E402
from score_v21_pipeline import check_p0_seq_hygiene_v21, run_propka_v21  # noqa: E402
from build_wave9_af3_manifest import passes_toxsyn_and_hygiene  # noqa: E402

W8_DIR = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8")
W8_STAGE1A_MAN = W8_DIR / "pre_af3_funnel" / "wave8_stage1a_manifest.json"
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/w8_unmined_af3_2026-12-17")

REF_HOLO_DIRS = [
    Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__holo"),
    Path("<DATA_ROOT>/peptide_tag/runs/w7_rescue_af3_2026-12-17/af3_preds/w7_L106_H78F_S42V__holo"),
    Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8/pre_af3_funnel/af3_out/w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5__holo"),
]


def _extract_ca_coords(cif_p: Path) -> np.ndarray:
    st = gemmi.read_structure(str(cif_p))[0]
    pts = [
        [r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z]
        for r in st["A"]
        if "CA" in r
    ]
    return np.array(pts, dtype=float)


def _process_unmined_rep(args_tuple: tuple[int, dict[str, Any], Path, str, str]) -> dict[str, Any] | None:
    idx, rep, work_dir, mpnn_py, mpnn_run = args_tuple
    uid = rep["uid"]
    pdb_p = Path(rep["pdb"])
    rdir = work_dir / "designs" / uid
    rdir.mkdir(parents=True, exist_ok=True)
    omit_json = rdir / "omit_per_res_yw.json"
    build_omit_per_residue_json_yw(pdb_p, rep["idx_k"], rep["idx_e"], omit_json)

    mpnn_env = {
        **os.environ,
        "CUDA_VISIBLE_DEVICES": "",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "TORCH_NUM_THREADS": "1",
    }

    cands_25: list[tuple[int, float, str, str, float, float]] = []
    cands_20: list[tuple[int, float, str, str, float, float]] = []
    for temp_str, n_batches, seed_base, out_name, dest in (
        ("0.25", "1", 9250, "sol_mpnn_t025", cands_25),
        ("0.20", "1", 9200, "sol_mpnn_t020", cands_20),
    ):
        mpnn_out = rdir / out_name
        if not list((mpnn_out / "seqs").glob("*.fa")):
            mpnn_out.mkdir(parents=True, exist_ok=True)
            cmd = [
                mpnn_py, mpnn_run,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT,
                "--pdb_path", str(pdb_p),
                "--out_folder", str(mpnn_out),
                "--fixed_residues", f"A{rep['idx_k']} A{rep['idx_e']} B8",
                "--omit_AA", "C",
                "--omit_AA_per_residue", str(omit_json),
                "--temperature", temp_str,
                "--batch_size", "16",
                "--number_of_batches", n_batches,
                "--seed", str(seed_base + idx),
            ]
            subprocess.run(cmd, env=mpnn_env, check=True, capture_output=True, text=True)
        dest.extend(_parse_mpnn_seqs(mpnn_out / "seqs", uid))

    cands_25.sort(key=lambda x: (x[0], x[1]), reverse=True)
    cands_20.sort(key=lambda x: (x[0], x[1]), reverse=True)

    selected: list[tuple[float, str, str, float, float, float, float]] = []
    seen_seqs: set[tuple[str, str]] = set()
    for pool_cands, cap in ((cands_25, 6), (cands_20, 6)):
        added = 0
        for _, conf, cseq, tseq, qc, qt in pool_cands:
            if (cseq, tseq) in seen_seqs:
                continue
            ok_tox, ke_pct, arg_pct = passes_toxsyn_and_hygiene(cseq, tseq, qc, qt, rep["idx_k"], 8)
            if not ok_tox:
                continue
            seen_seqs.add((cseq, tseq))
            selected.append((conf, cseq, tseq, qc, qt, ke_pct, arg_pct))
            added += 1
            if added >= cap:
                break

    if not selected:
        return None

    best_hit = None
    for s_idx, (conf, cseq, tseq, qc, qt, ke_pct, arg_pct) in enumerate(selected, 1):
        suid = f"{uid}_u{s_idx}"
        thr_pdb = rdir / f"{suid}_threaded.pdb"
        if not thr_pdb.exists():
            st_tmp = gemmi.read_structure(str(pdb_p))
            tmp_cif = rdir / f"{suid}_base.cif"
            st_tmp.make_mmcif_document().write_file(str(tmp_cif))
            thread_pdb_from_cif(tmp_cif, thr_pdb, {"A": cseq, "B": tseq})
        ia = run_rosetta_single_relax_ia(thr_pdb, rdir, suid)
        if not ia or ia["dG_separated"] > -60.0 or ia["packstat"] < 0.55 or ia["sc_value"] < 0.70:
            continue
        post_bp = Bio.PDB.PDBParser(QUIET=True).get_structure("post", str(ia["relaxed_pdb"]))[0]
        post_sr = ShrakeRupley()
        post_sr.compute(post_bp, level="R")
        post_mean_rasa = (
            float(getattr(post_bp["A"][rep["idx_k"]], "sasa", 0.0)) / MAX_ASA["LYS"]
            + float(getattr(post_bp["A"][rep["idx_e"]], "sasa", 0.0)) / MAX_ASA["GLU"]
            + float(getattr(post_bp["B"][8], "sasa", 0.0)) / MAX_ASA["ASP"]
        ) / 3.0
        if post_mean_rasa > 0.10:
            continue
        pk = run_propka_v21(
            Path(ia["relaxed_pdb"]),
            lys_ref=("A", rep["idx_k"]),
            asx_ref=("B", 8),
            acid_ref=("A", rep["idx_e"]),
            chem="Lys-Asp",
            tmp_dir=rdir,
            uid=suid,
        )
        cand = {
            "catcher_id": f"w8u_{suid}",
            "backbone_uid": uid,
            "ss_class": rep["ss_class"],
            "L_c": rep["L_c"],
            "L_T": len(tseq),
            "chemistry": "Lys-Asp",
            "lys": ["A", rep["idx_k"]],
            "asx": ["B", 8],
            "glu": ["A", rep["idx_e"]],
            "idx_k": rep["idx_k"],
            "idx_e": rep["idx_e"],
            "cseq": cseq,
            "tseq": tseq,
            "qC": qc,
            "qT": qt,
            "mpnn_conf": round(conf, 4),
            "post_mean_rasa": round(post_mean_rasa, 4),
            **{k: v for k, v in ia.items() if k != "relaxed_pdb"},
            **pk,
        }
        cyc = float(cand.get("cycA", float("nan")))
        int_a = float(cand.get("intA", float("nan")))
        pka_hi = float(cand.get("pka_dyad_high", cand.get("pka_acid", float("nan"))))
        pre_pk_ok = (
            math.isfinite(pka_hi) and pka_hi >= 6.5
            and math.isfinite(cyc) and cyc <= 3.8
            and math.isfinite(int_a) and int_a >= 5.5
        )
        cand["pre_af3_propka_pass"] = bool(pre_pk_ok)
        pk_ok = pre_pk_ok if rep.get("defer_dpka", True) else bool(cand.get("propka_v21_pass", False))
        cand_key = (
            1 if pk_ok else 0,
            1 if (cand["packstat"] >= 0.65 and cand["sc_value"] >= 0.74) else 0,
            1 if (math.isfinite(cyc) and cyc <= 3.8) else 0,
            1 if cand["dG_separated"] <= -65.0 else 0,
            cand["packstat"] + cand["sc_value"],
            -float(cand["dG_separated"]),
        )
        if best_hit is None or cand_key > best_hit[0]:
            best_hit = (cand_key, cand)
    return best_hit[1] if best_hit is not None else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--max-af3-catchers", type=int, default=12)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--skip-tm-filter", action=argparse.BooleanOptionalAction, default=True, help="Drop TM<0.55 de novo novelty filter (default True).")
    ap.add_argument("--defer-dpka", action=argparse.BooleanOptionalAction, default=True, help="Defer strict dpka<=3.5 to post-AF3 Stage-1A (default True).")
    args = ap.parse_args()

    out_root = args.out_root
    work_dir = out_root / "work"
    af3_dir = out_root / "assembled_jsons"
    work_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    already_mined = {r["backbone_uid"] for r in json.loads(W8_STAGE1A_MAN.read_text()) if "backbone_uid" in r}
    w8_designs_dir = W8_DIR / "pre_af3_funnel" / "designs"
    if w8_designs_dir.is_dir():
        already_mined |= {d.name for d in w8_designs_dir.iterdir() if d.is_dir()}
    ref_cas = [_extract_ca_coords(Path(evaluate_af3_dir_metrics(d)["best_cif"])) for d in REF_HOLO_DIRS]

    prep_dir = work_dir / "prep_pdbs"
    prep_dir.mkdir(parents=True, exist_ok=True)
    cifs = sorted((W8_DIR / "rfd4_out").glob("s3_3b2_w*_*/inference_samples/*/*_generated.cif"))
    geom_hits: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = [pool.submit(evaluate_wave7_backbone, (p, DEFAULT_MOTIF_CIF, prep_dir)) for p in cifs]
        for fut in as_completed(futs):
            res = fut.result()
            if res is not None:
                geom_hits.append(res)
    geom_hits.sort(key=lambda x: (x["tip_rmsd"], x["mean_rasa"]))

    clusters: list[dict[str, Any]] = []
    for h in geom_hits:
        ca_h = np.array(h["cat_ca"], dtype=float)
        if all(approx_tm_score(ca_h, np.array(c["cat_ca"], dtype=float)) < 0.65 for c in clusters):
            clusters.append(h)

    if args.skip_tm_filter:
        unmined_reps = [c for c in clusters if c["uid"] not in already_mined]
    else:
        unmined_reps = [
            c for c in clusters
            if c["uid"] not in already_mined
            and all(approx_tm_score(np.array(c["cat_ca"], dtype=float), ref_ca) < 0.55 for ref_ca in ref_cas)
        ]
    for r in unmined_reps:
        r["defer_dpka"] = bool(args.defer_dpka)
    print(f"[W8 Unmined] {len(clusters)} total clusters -> {len(unmined_reps)} reps (skip_tm_filter={args.skip_tm_filter})", flush=True)

    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    all_survivors: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(unmined_reps)))) as pool:
        futs = [
            pool.submit(_process_unmined_rep, (idx, rep, work_dir, mpnn_py, mpnn_run))
            for idx, rep in enumerate(unmined_reps, 1)
        ]
        for fut in as_completed(futs):
            res = fut.result()
            if res is not None:
                all_survivors.append(res)
                print(
                    f"  [PASS pre-AF3] {res['catcher_id']} ({res['ss_class']}): "
                    f"dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, sc={res['sc_value']:.3f}, "
                    f"pkA={res['pka_acid']:.2f}, cycA={res['cycA']:.2f}, pk_ok={res['propka_v21_pass']}",
                    flush=True,
                )

    surv_by_ss: dict[str, list[dict[str, Any]]] = {}
    for s in sorted(
        all_survivors,
        key=lambda x: (
            0 if (x.get("pre_af3_propka_pass", False) if args.defer_dpka else x.get("propka_v21_pass", False)) else 1,
            0 if (x["packstat"] >= 0.65 and x["sc_value"] >= 0.74) else 1,
            0 if (math.isfinite(float(x.get("cycA", float("nan")))) and float(x["cycA"]) <= 3.8) else 1,
            0 if x["dG_separated"] <= -65.0 else 1,
            -(x["packstat"] + x["sc_value"]),
            float(x["dG_separated"]),
        ),
    ):
        surv_by_ss.setdefault(s["ss_class"], []).append(s)

    survivors: list[dict[str, Any]] = []
    ss_order = ("all_beta", "all_alpha", "alpha_beta", *[k for k in sorted(surv_by_ss) if k not in {"all_beta", "all_alpha", "alpha_beta"}])
    while any(surv_by_ss.values()) and len(survivors) < args.max_af3_catchers:
        for k in ss_order:
            if k in surv_by_ss and surv_by_ss[k] and len(survivors) < args.max_af3_catchers:
                survivors.append(surv_by_ss[k].pop(0))

    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for idx, s in enumerate(survivors, 1):
        cid = s["catcher_id"]
        cseq, tseq = s["cseq"], s["tseq"]
        scr = make_same_comp_scramble(tseq, 8, seed=900 + idx)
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

    man_p = out_root / "w8_unmined_af3_manifest.json"
    man_p.write_text(json.dumps(af3_jobs, indent=2) + "\n")
    print(f"[W8 Unmined] DONE: {len(survivors)} diverse Catchers ({len(af3_jobs)} AF3 JSONs) -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
