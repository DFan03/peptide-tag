#!/usr/bin/env python3
"""
Wave-10D Audit-Patched Multi-Seq Re-Harvest (scientist-31 #1502/#1504 fixes):
  1. Remove hard kills on pka_dyad_high > 9.0 and cycA < 0.8 (keep pka_dyad_high >= 6.5, cycA <= 3.8, intA >= 5.5, dpka <= 3.7)
  2. Ban PRO ('P') at Tag D-3..D+3 in omit_map (prevents DP/P9 helix/strand unzip)
  3. Sample SolubleMPNN T=0.15 (2x32) + T=0.25 (2x32) and raise pre-AF3 packstat >= 0.62
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
from pathlib import Path
import subprocess
import sys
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
from build_wave7_af3_manifest import (  # noqa: E402
    AF3_PYTHON,
    MAX_ASA,
    _parse_mpnn_seqs,
    make_same_comp_scramble,
    run_rosetta_single_relax_ia,
)
from build_wave9_af3_manifest import passes_toxsyn_and_hygiene  # noqa: E402
from build_wave9_v2_reharvest import (  # noqa: E402
    build_omit_per_residue_json_w9_v2,
    count_nontriad_polar_within_4a,
    extract_prep_pdb_metadata,
    select_diverse_af3_catchers,
)
from run_wave10b_reharvest import (  # noqa: E402
    build_bias_per_residue_json_w10b,
    min_dist_e_to_k,
    passes_w10_flap_filter,
)
from score_sprint1_stage1 import _run_3drism  # noqa: E402
from score_v21_pipeline import run_propka_v21  # noqa: E402

DEFAULT_PREP_DIRS = (
    Path("<DATA_ROOT>/peptide_tag/runs/wave10c_backfill_2026-12-18/prep_pdbs_flapfree"),
)
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/wave10d_reharvest_2026-12-18")


def build_omit_per_residue_json_w10d(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    is_hp16: bool,
    out_json: Path,
) -> dict[str, str]:
    """Wave-10D omit map: v2 triad shell + ban PRO ('P') at Tag D-3..D+3."""
    omit_map = build_omit_per_residue_json_w9_v2(pdb_p, idx_k, idx_e, idx_d, is_hp16, out_json)
    st = gemmi.read_structure(str(pdb_p))[0]
    l_t = len(st["B"])
    for pos in range(max(1, idx_d - 3), min(l_t, idx_d + 3) + 1):
        if pos == idx_d:
            continue
        key = f"B{pos}"
        omit_map[key] = "".join(sorted(set(omit_map.get(key, "")) | {"P"}))
    out_json.write_text(json.dumps(omit_map) + "\n", encoding="utf-8")
    return omit_map


def _process_wave10d_rep(args_tuple: tuple[int, dict[str, Any], Path, str, str]) -> list[dict[str, Any]]:
    idx, rep, work_dir, mpnn_py, mpnn_run = args_tuple
    uid = rep["uid"]
    pdb_p = Path(rep["pdb"])
    idx_k = int(rep["idx_k"])
    idx_e = int(rep["idx_e"])
    idx_d = int(rep["idx_d"])
    is_hp16 = bool(rep["is_hp16"])

    rdir = work_dir / "designs" / uid
    rdir.mkdir(parents=True, exist_ok=True)
    omit_json = rdir / "omit_per_res_w10d.json"
    omit_map = build_omit_per_residue_json_w10d(pdb_p, idx_k, idx_e, idx_d, is_hp16, omit_json)
    bias_json = rdir / "bias_per_res_w10b.json"
    build_bias_per_residue_json_w10b(pdb_p, idx_k, idx_e, idx_d, is_hp16, omit_map, bias_json)

    fixed_str = f"A{idx_k} A{idx_e} B{idx_d}" + (" B9" if is_hp16 else "")
    mpnn_env = {
        **os.environ,
        "CUDA_VISIBLE_DEVICES": "",
        "OMP_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "TORCH_NUM_THREADS": "1",
    }

    cands_15: list[tuple[int, float, str, str, float, float]] = []
    cands_20: list[tuple[int, float, str, str, float, float]] = []
    for temp_str, n_batches, seed_base, out_name, dest in (
        ("0.15", "2", 11150, "sol_mpnn_t015_2x32", cands_15),
        ("0.20", "2", 11200, "sol_mpnn_t020_2x32", cands_20),
    ):
        mpnn_out = rdir / out_name
        if not list((mpnn_out / "seqs").glob("*.fa")):
            mpnn_out.mkdir(parents=True, exist_ok=True)
            cmd = [
                mpnn_py,
                mpnn_run,
                "--model_type",
                "soluble_mpnn",
                "--checkpoint_soluble_mpnn",
                SOLUBLEMPNN_CKPT_DEFAULT,
                "--pdb_path",
                str(pdb_p),
                "--out_folder",
                str(mpnn_out),
                "--fixed_residues",
                fixed_str,
                "--omit_AA",
                "C",
                "--omit_AA_per_residue",
                str(omit_json),
                "--bias_AA_per_residue",
                str(bias_json),
                "--temperature",
                temp_str,
                "--batch_size",
                "32",
                "--number_of_batches",
                n_batches,
                "--seed",
                str(seed_base + idx),
            ]
            subprocess.run(cmd, env=mpnn_env, check=True, capture_output=True, text=True)
        dest.extend(_parse_mpnn_seqs(mpnn_out / "seqs", uid, idx_d=idx_d, fixed_gly_pos=9 if is_hp16 else None))

    cands_15.sort(key=lambda x: (x[0], x[1]), reverse=True)
    cands_20.sort(key=lambda x: (x[0], x[1]), reverse=True)

    selected: list[tuple[float, str, str, float, float, float, float]] = []
    seen_seqs: set[tuple[str, str]] = set()
    for pool_cands, cap in ((cands_15, 8), (cands_20, 8)):
        added = 0
        for _, conf, cseq, tseq, qc, qt in pool_cands:
            if (cseq, tseq) in seen_seqs or not (-8.5 <= qc <= -2.0):
                continue
            ok_tox, ke_pct, arg_pct = passes_toxsyn_and_hygiene(cseq, tseq, qc, qt, idx_k, idx_d)
            if not ok_tox:
                continue
            seen_seqs.add((cseq, tseq))
            selected.append((conf, cseq, tseq, qc, qt, ke_pct, arg_pct))
            added += 1
            if added >= cap:
                break
    for pool_cands in (cands_15, cands_20):
        if len(selected) >= 16:
            break
        for _, conf, cseq, tseq, qc, qt in pool_cands:
            if len(selected) >= 16:
                break
            if (cseq, tseq) in seen_seqs or not (-8.5 <= qc <= -2.0):
                continue
            ok_tox, ke_pct, arg_pct = passes_toxsyn_and_hygiene(cseq, tseq, qc, qt, idx_k, idx_d)
            if not ok_tox:
                continue
            seen_seqs.add((cseq, tseq))
            selected.append((conf, cseq, tseq, qc, qt, ke_pct, arg_pct))

    if not selected:
        return []

    dg_cut = -60.0 if is_hp16 else -65.0
    passed: list[dict[str, Any]] = []
    for s_idx, (conf, cseq, tseq, qc, qt, ke_pct, arg_pct) in enumerate(selected, 1):
        suid = f"{uid}_w10d_{s_idx}"
        thr_pdb = rdir / f"{suid}_threaded.pdb"
        if not thr_pdb.exists():
            st_tmp = gemmi.read_structure(str(pdb_p))
            tmp_cif = rdir / f"{suid}_base.cif"
            st_tmp.make_mmcif_document().write_file(str(tmp_cif))
            thread_pdb_from_cif(tmp_cif, thr_pdb, {"A": cseq, "B": tseq})
        ia = run_rosetta_single_relax_ia(thr_pdb, rdir, suid, triad_refs=(("A", idx_k), ("B", idx_d), ("A", idx_e)))
        if not ia or ia["dG_separated"] > dg_cut or ia["packstat"] < 0.62 or ia["sc_value"] < 0.70:
            continue
        relaxed_pdb = Path(ia["relaxed_pdb"])
        post_bp = Bio.PDB.PDBParser(QUIET=True).get_structure("post", str(relaxed_pdb))[0]
        post_sr = ShrakeRupley()
        post_sr.compute(post_bp, level="R")
        post_mean_rasa = (
            float(getattr(post_bp["A"][idx_k], "sasa", 0.0)) / MAX_ASA["LYS"]
            + float(getattr(post_bp["A"][idx_e], "sasa", 0.0)) / MAX_ASA["GLU"]
            + float(getattr(post_bp["B"][idx_d], "sasa", 0.0)) / MAX_ASA["ASP"]
        ) / 3.0
        if post_mean_rasa > 0.10:
            continue
        if count_nontriad_polar_within_4a(relaxed_pdb, idx_k, idx_e, idx_d) > 0:
            continue

        d_ek = min_dist_e_to_k(relaxed_pdb, idx_k, idx_e)
        if not math.isfinite(d_ek) or d_ek < 3.1:
            continue

        pk = run_propka_v21(
            relaxed_pdb,
            lys_ref=("A", idx_k),
            asx_ref=("B", idx_d),
            acid_ref=("A", idx_e),
            chem="Lys-Asp",
            tmp_dir=rdir,
            uid=suid,
        )
        pka_dyad_high = float(pk.get("pka_dyad_high", float("nan")))
        dpka = float(pk.get("dpka", float("nan")))
        cyc_a = float(pk.get("cycA", float("nan")))
        int_a = float(pk.get("intA", float("nan")))
        if not (
            math.isfinite(pka_dyad_high)
            and pka_dyad_high >= 6.5
            and math.isfinite(dpka)
            and dpka <= 3.7
            and math.isfinite(cyc_a)
            and cyc_a <= 3.8
            and math.isfinite(int_a)
            and int_a >= 5.5
        ):
            continue

        st_r = gemmi.read_structure(str(relaxed_pdb))[0]
        rk_r = st_r["A"][idx_k - 1]
        re_r = st_r["A"][idx_e - 1]
        rd_r = st_r["B"][idx_d - 1]
        nz_pt = np.array([rk_r["NZ"][0].pos.x, rk_r["NZ"][0].pos.y, rk_r["NZ"][0].pos.z], dtype=float)
        tri_pts = np.array(
            [
                [a.pos.x, a.pos.y, a.pos.z]
                for r in (rk_r, rd_r, re_r)
                for a in r
                if a.name in ("NZ", "CG", "OD1", "OD2", "CD", "OE1", "OE2")
            ],
            dtype=float,
        )
        st_clean = gemmi.read_structure(str(relaxed_pdb))
        st_clean.remove_hydrogens()
        clean_pdb = rdir / f"{suid}_rism_clean.pdb"
        st_clean.write_pdb(str(clean_pdb))
        try:
            rism_out = _run_3drism(clean_pdb, nz_pt, tri_pts, rdir, f"rism_{suid}", "kh", 0.6, 1e-4, 12.0)
            rism_nwat = float(rism_out.get("rism_Nwat_4A_nz", float("nan")))
        except Exception as exc:
            print(f"  [WARN 3D-RISM] {suid}: {exc}", flush=True)
            rism_nwat = float("nan")
        finally:
            clean_pdb.unlink(missing_ok=True)
        if not math.isfinite(rism_nwat) or rism_nwat > 0.65:
            continue

        passed.append(
            {
                "catcher_id": f"w10d_{suid}",
                "backbone_uid": uid,
                "tag_mode": rep["tag_mode"],
                "ss_class": rep["ss_class"],
                "L_c": rep["L_c"],
                "L_T": len(tseq),
                "chemistry": "Lys-Asp",
                "lys": ["A", idx_k],
                "asx": ["B", idx_d],
                "glu": ["A", idx_e],
                "idx_k": idx_k,
                "idx_e": idx_e,
                "idx_d": idx_d,
                "cseq": cseq,
                "tseq": tseq,
                "qC": qc,
                "qT": qt,
                "ke_pct": round(ke_pct, 2),
                "arg_pct": round(arg_pct, 2),
                "arg_count": cseq.count("R"),
                "mpnn_conf": round(conf, 4),
                "post_mean_rasa": round(post_mean_rasa, 4),
                "d_E_K": round(d_ek, 3),
                "rism_4A_nz": round(rism_nwat, 4),
                **{k: v for k, v in ia.items() if k != "relaxed_pdb"},
                **pk,
            }
        )
    return passed


def passes_w10d_symmetric_flap_filter(pdb_p: Path) -> tuple[bool, dict[str, Any]]:
    """Symmetric N+C flap-free burial check (adds n8 >= 4 and n10_tag_hb <= 2 to Wave-10 filter)."""
    ok, m = passes_w10_flap_filter(pdb_p)
    if not ok:
        return False, m
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch, tag_ch = st["A"], st["B"]
    if m.get("is_hp16"):
        return True, m
    ca = np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in cat_ch if "CA" in r], dtype=float)
    d_ca = np.linalg.norm(ca[:, None, :] - ca[None, :, :], axis=-1)
    idx = np.arange(len(ca))
    nl = (d_ca <= 8.0) & (np.abs(idx[:, None] - idx[None, :]) >= 10)
    n8 = int(np.sum(nl[:8]))
    tag_n = np.array([[r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z] for r in tag_ch if "N" in r], dtype=float)
    tag_o = np.array([[r["O"][0].pos.x, r["O"][0].pos.y, r["O"][0].pos.z] for r in tag_ch if "O" in r], dtype=float)
    cat_n = np.array([[r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z] for r in cat_ch if "N" in r], dtype=float)
    cat_o = np.array([[r["O"][0].pos.x, r["O"][0].pos.y, r["O"][0].pos.z] for r in cat_ch if "O" in r], dtype=float)
    n10_n, n10_o = cat_n[:10], cat_o[:10]
    n10_tag_hb = int(np.sum(np.min(np.linalg.norm(n10_n[:, None, :] - tag_o[None, :, :], axis=-1), axis=1) <= 3.5))
    n10_tag_hb += int(np.sum(np.min(np.linalg.norm(n10_o[:, None, :] - tag_n[None, :, :], axis=-1), axis=1) <= 3.5))
    sym_ok = n8 >= 4 and n10_tag_hb <= 2
    return sym_ok, {**m, "n8": n8, "n10_tag_hb": n10_tag_hb}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prep-dirs", nargs="+", type=Path, default=list(DEFAULT_PREP_DIRS))
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--max-af3-catchers", type=int, default=24)
    ap.add_argument("--workers", type=int, default=160)
    ap.add_argument("--only-uids", nargs="+", default=None)
    args = ap.parse_args()

    out_root = args.out_root
    work_dir = out_root / "work"
    af3_dir = out_root / "assembled_jsons"
    work_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    seen: dict[str, Path] = {}
    for d in args.prep_dirs:
        if d.is_dir():
            for p in sorted(d.glob("*.pdb")):
                seen.setdefault(p.name, p)
    prep_pdbs = [p for _, p in sorted(seen.items()) if passes_w10d_symmetric_flap_filter(p)[0]]
    if args.only_uids:
        prep_pdbs = [p for p in prep_pdbs if any(sub in p.stem for sub in args.only_uids)]
    reps = [extract_prep_pdb_metadata(p) for p in prep_pdbs]
    print(f"[Wave10D] Selected {len(reps)} flap-free reps", flush=True)

    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    all_survivors: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(reps)))) as pool:
        futs = [pool.submit(_process_wave10d_rep, (idx, rep, work_dir, mpnn_py, mpnn_run)) for idx, rep in enumerate(reps, 1)]
        for fut in as_completed(futs):
            try:
                hits = fut.result()
            except Exception as exc:
                print(f"  [WARN rep] worker failed: {exc}", flush=True)
                continue
            for res in hits:
                all_survivors.append(res)
                print(
                    f"  [PASS pre-AF3+RISM] {res['catcher_id']}: qC={res['qC']:.2f}, rism={res['rism_4A_nz']:.3f}, "
                    f"pack={res['packstat']:.3f}, pkA={res['pka_acid']:.2f}, cycA={res['cycA']:.2f}",
                    flush=True,
                )

    survivors = select_diverse_af3_catchers(all_survivors, max_af3_catchers=args.max_af3_catchers, hp16_quota=8)
    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for idx, s in enumerate(survivors, 1):
        cid = s["catcher_id"]
        cseq, tseq = s["cseq"], s["tseq"]
        scr = make_same_comp_scramble(tseq, int(s["idx_d"]), seed=1400 + idx)
        for em, chs in (("holo", [("A", cseq), ("B", tseq)]), ("apo1x", [("A", cseq)]), ("apo2x", [("A", cseq), ("B", cseq)]), ("sel_tag_scr_v2", [("A", cseq), ("B", scr)])):
            jid = f"{cid}__{em}"
            jp = af3_dir / f"{jid}.json"
            _write_af3_json(jp, jid, chs, seeds)
            written_jsons.append(jp)
            af3_jobs.append({**s, "job_id": jid, "eval_mode": em, "json_path": str(jp)})

    if written_jsons:
        val_code = (
            "from pathlib import Path; import sys; from alphafold3.common import folding_input; "
            "[folding_input.Input.from_json(Path(p).read_text()) for p in sys.argv[1:]]; "
            "print(f'[Validate] {len(sys.argv)-1}/{len(sys.argv)-1} Input.from_json PASSED')"
        )
        subprocess.run([AF3_PYTHON, "-c", val_code, *[str(p) for p in written_jsons]], env={**os.environ, "CUDA_VISIBLE_DEVICES": ""}, check=True)

    man_p = out_root / "wave10d_af3_manifest.json"
    man_p.write_text(json.dumps(af3_jobs, indent=2) + "\n", encoding="utf-8")
    print(f"[Wave10D] DONE: {len(survivors)} diverse Catchers ({len(af3_jobs)} AF3 JSONs) -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
