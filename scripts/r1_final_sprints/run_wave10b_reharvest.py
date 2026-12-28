#!/usr/bin/env python3
"""
Wave-10B Audit-Patched Multi-Seq Re-Harvest (zero new RFD4 diffusion):
  - Selects strict flap-free buried Wave-10 backbones (linear14 + hp16) + L96_arm1_ras_66
  - Drops surface D:+0.15; softens linear14 Tag bias (K/R:+0.8, D/E:-1.0);
    shifts hp16 Tag bias outside omit_map (B1, B2, B7, B8, B16)
  - Enforces -8.5 <= qC <= -2.0 alongside ToxSyn/Hygiene/FTO
  - Uses Arm B + Shell1 (sd=0.50 A) via run_rosetta_single_relax_ia -> build_rosetta_ia_v21_xml
  - Enforces strict pre-AF3 PROPKA3 + geometry:
    dpka <= 3.7, 6.5 <= pka_dyad_high <= 9.0, 0.8 <= cycA <= 3.8, intA >= 5.5, d_E_K >= 3.1 A
  - Supports --only-uids for the 2-backbone Neon-Specified Dry Test (L100_38 + L104_48)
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
from build_wave9_af3_manifest import (  # noqa: E402
    _MAX_ASA_20,
    passes_toxsyn_and_hygiene,
)
from build_wave9_v2_reharvest import (  # noqa: E402
    build_omit_per_residue_json_w9_v2,
    count_nontriad_polar_within_4a,
    extract_prep_pdb_metadata,
    select_diverse_af3_catchers,
)
from score_sprint1_stage1 import _run_3drism  # noqa: E402
from score_v21_pipeline import run_propka_v21  # noqa: E402

DEFAULT_PREP_DIRS = (
    Path("<DATA_ROOT>/peptide_tag/runs/wave10_stream1_2026-12-18/prep_pdbs_top32"),
    Path("<DATA_ROOT>/peptide_tag/runs/wave10_stream2_2026-12-18/prep_pdbs_top64"),
    Path("<DATA_ROOT>/peptide_tag/runs/wave10_stream3_2026-12-18/prep_pdbs_rest"),
)
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/wave10b_reharvest_2026-12-18")
RESCUE_L96_66_NAME = "w10a_linear14_L96_arm1_ras_66_generated_prep.pdb"


def passes_w10_flap_filter(pdb_p: Path) -> tuple[bool, dict[str, Any]]:
    """Strict fold-agnostic flap-free burial check for Wave-10B linear14 and hp16 backbones."""
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch, tag_ch = st["A"], st["B"]
    is_hp16 = len(tag_ch) == 16
    ca = np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in cat_ch if "CA" in r], dtype=float)
    d_ca = np.linalg.norm(ca[:, None, :] - ca[None, :, :], axis=-1)
    idx = np.arange(len(ca))
    nl = (d_ca <= 8.0) & (np.abs(idx[:, None] - idx[None, :]) >= 10)
    n15 = int(np.sum(nl[:15]))
    c15 = int(np.sum(nl[-15:]))
    c8 = int(np.sum(nl[-8:]))

    tag_n = np.array([[r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z] for r in tag_ch if "N" in r], dtype=float)
    tag_o = np.array([[r["O"][0].pos.x, r["O"][0].pos.y, r["O"][0].pos.z] for r in tag_ch if "O" in r], dtype=float)
    cat_n = np.array([[r["N"][0].pos.x, r["N"][0].pos.y, r["N"][0].pos.z] for r in cat_ch if "N" in r], dtype=float)
    cat_o = np.array([[r["O"][0].pos.x, r["O"][0].pos.y, r["O"][0].pos.z] for r in cat_ch if "O" in r], dtype=float)
    n_zip = int(np.sum(np.min(np.linalg.norm(tag_n[:, None, :] - cat_o[None, :, :], axis=-1), axis=1) <= 3.5))
    n_zip += int(np.sum(np.min(np.linalg.norm(tag_o[:, None, :] - cat_n[None, :, :], axis=-1), axis=-1) <= 3.5))
    c10_n, c10_o = cat_n[-10:], cat_o[-10:]
    c10_tag_hb = int(np.sum(np.min(np.linalg.norm(c10_n[:, None, :] - tag_o[None, :, :], axis=-1), axis=1) <= 3.5))
    c10_tag_hb += int(np.sum(np.min(np.linalg.norm(c10_o[:, None, :] - tag_n[None, :, :], axis=-1), axis=1) <= 3.5))

    if is_hp16:
        cat_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cat_ch for a in r], dtype=float)
        b_hits = []
        for r in tag_ch:
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r], dtype=float)
            b_hits.append(float(np.min(np.linalg.norm(pts[:, None, :] - cat_pts[None, :, :], axis=-1))) <= 4.5)
        b1_8 = sum(b_hits[:8])
        tot16 = sum(b_hits)
        ok = b1_8 >= 5 and tot16 >= 12 and n15 >= 8 and c15 >= 8 and n_zip >= 4
        return ok, {"is_hp16": True, "n15": n15, "c15": c15, "n_zip": n_zip, "b1_8": b1_8, "tot16": tot16}

    ok = n15 >= 8 and c15 >= 8 and c8 >= 4 and c10_tag_hb <= 2 and n_zip >= 4
    return ok, {"is_hp16": False, "n15": n15, "c15": c15, "c8": c8, "c10_tag_hb": c10_tag_hb, "n_zip": n_zip}


def build_bias_per_residue_json_w10b(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    is_hp16: bool,
    omit_map: dict[str, str],
    out_json: Path,
) -> dict[str, dict[str, float]]:
    """
    Wave-10B bias:
      - Drop surface D:+0.15 (neutral-charge balance)
      - Soften linear14 Tag flank bias (K/R:+0.8, D/E:-1.0)
      - Shift hp16 Tag flank bias outside omit_map: {1, 2, 7, 8, 16}
    """
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    tag_ch = st["B"]
    tag_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in tag_ch for a in r], dtype=float)
    triad_pts = np.array(
        [
            [a.pos.x, a.pos.y, a.pos.z]
            for r in (cat_ch[idx_k - 1], cat_ch[idx_e - 1], tag_ch[idx_d - 1])
            for a in r
        ],
        dtype=float,
    )

    bp = Bio.PDB.PDBParser(QUIET=True).get_structure("bias", str(pdb_p))[0]
    sr = ShrakeRupley()
    sr.compute(bp, level="R")

    bias_map: dict[str, dict[str, float]] = {}
    surf_bias = {"K": -0.6, "E": -0.6, "R": 0.25, "Q": 0.25, "N": 0.20, "T": 0.20, "S": 0.15}
    for i, r in enumerate(cat_ch, 1):
        key = f"A{i}"
        if i in (idx_k, idx_e) or key in omit_map:
            continue
        pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r], dtype=float)
        d_tag = float(np.min(np.linalg.norm(pts[:, None, :] - tag_pts[None, :, :], axis=-1)))
        d_tri = float(np.min(np.linalg.norm(pts[:, None, :] - triad_pts[None, :, :], axis=-1)))
        max_asa = _MAX_ASA_20.get(r.name, 180.0)
        rasa = float(getattr(bp["A"][i], "sasa", 0.0)) / max_asa
        if d_tag > 8.0 and d_tri > 10.0 and rasa >= 0.30:
            bias_map[key] = dict(surf_bias)

    l_t = len(tag_ch)
    flank_pos = {1, 2, 7, 8, 16} if is_hp16 else {1, 2, 3, l_t - 2, l_t - 1, l_t}
    flank_bias = {"K": 0.8, "R": 0.8, "D": -1.0, "E": -1.0}
    for i in sorted(flank_pos):
        if i < 1 or i > l_t or i == idx_d or (is_hp16 and i == 9):
            continue
        key = f"B{i}"
        if key not in omit_map:
            bias_map[key] = dict(flank_bias)

    out_json.write_text(json.dumps(bias_map) + "\n", encoding="utf-8")
    return bias_map


def min_dist_e_to_k(pdb_p: Path, idx_k: int, idx_e: int) -> float:
    """Minimum distance (A) from catalytic Glu OE1/OE2 to Lys NZ."""
    st = gemmi.read_structure(str(pdb_p))[0]
    rk = st["A"][idx_k - 1]
    re_res = st["A"][idx_e - 1]
    if "NZ" not in rk:
        return float("nan")
    nz = np.array([rk["NZ"][0].pos.x, rk["NZ"][0].pos.y, rk["NZ"][0].pos.z], dtype=float)
    oes = [
        np.array([re_res[an][0].pos.x, re_res[an][0].pos.y, re_res[an][0].pos.z], dtype=float)
        for an in ("OE1", "OE2")
        if an in re_res
    ]
    if not oes:
        return float("nan")
    return float(min(np.linalg.norm(oe - nz) for oe in oes))


def _process_wave10b_rep(args_tuple: tuple[int, dict[str, Any], Path, str, str]) -> list[dict[str, Any]]:
    idx, rep, work_dir, mpnn_py, mpnn_run = args_tuple
    uid = rep["uid"]
    pdb_p = Path(rep["pdb"])
    idx_k = int(rep["idx_k"])
    idx_e = int(rep["idx_e"])
    idx_d = int(rep["idx_d"])
    is_hp16 = bool(rep["is_hp16"])

    rdir = work_dir / "designs" / uid
    rdir.mkdir(parents=True, exist_ok=True)
    omit_json = rdir / "omit_per_res_v2.json"
    omit_map = build_omit_per_residue_json_w9_v2(pdb_p, idx_k, idx_e, idx_d, is_hp16, omit_json)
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

    cands_20: list[tuple[int, float, str, str, float, float]] = []
    cands_25: list[tuple[int, float, str, str, float, float]] = []
    for temp_str, n_batches, seed_base, out_name, dest in (
        ("0.20", "2", 10200, "sol_mpnn_t020_2x32", cands_20),
        ("0.25", "2", 10250, "sol_mpnn_t025_2x32", cands_25),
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

    cands_20.sort(key=lambda x: (x[0], x[1]), reverse=True)
    cands_25.sort(key=lambda x: (x[0], x[1]), reverse=True)

    selected: list[tuple[float, str, str, float, float, float, float]] = []
    seen_seqs: set[tuple[str, str]] = set()
    for pool_cands, cap in ((cands_20, 8), (cands_25, 8)):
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
    for pool_cands in (cands_20, cands_25):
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
        suid = f"{uid}_w10b_{s_idx}"
        thr_pdb = rdir / f"{suid}_threaded.pdb"
        if not thr_pdb.exists():
            st_tmp = gemmi.read_structure(str(pdb_p))
            tmp_cif = rdir / f"{suid}_base.cif"
            st_tmp.make_mmcif_document().write_file(str(tmp_cif))
            thread_pdb_from_cif(tmp_cif, thr_pdb, {"A": cseq, "B": tseq})
        ia = run_rosetta_single_relax_ia(thr_pdb, rdir, suid, triad_refs=(("A", idx_k), ("B", idx_d), ("A", idx_e)))
        if not ia or ia["dG_separated"] > dg_cut or ia["packstat"] < 0.58 or ia["sc_value"] < 0.70:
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
            and 6.5 <= pka_dyad_high <= 9.0
            and math.isfinite(dpka)
            and dpka <= 3.7
            and math.isfinite(cyc_a)
            and 0.8 <= cyc_a <= 3.8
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
                "catcher_id": f"w10b_{suid}",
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


def collect_wave10b_prep_pdbs(prep_dirs: tuple[Path, ...]) -> list[Path]:
    """Deduplicate buried prep_pdbs across Wave-10 streams and apply strict flap filter + L96_66 rescue."""
    seen: dict[str, Path] = {}
    for d in prep_dirs:
        if d.is_dir():
            for p in sorted(d.glob("*.pdb")):
                seen.setdefault(p.name, p)
    selected: list[Path] = []
    for name, p in sorted(seen.items()):
        ok, _ = passes_w10_flap_filter(p)
        if ok or name == RESCUE_L96_66_NAME:
            selected.append(p)
    return selected


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prep-dirs", nargs="+", type=Path, default=list(DEFAULT_PREP_DIRS))
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--max-af3-catchers", type=int, default=24)
    ap.add_argument("--workers", type=int, default=64)
    ap.add_argument("--only-uids", nargs="+", default=None, help="Optional UID substrings for dry-test runs.")
    args = ap.parse_args()

    out_root = args.out_root
    work_dir = out_root / "work"
    af3_dir = out_root / "assembled_jsons"
    work_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    prep_pdbs = collect_wave10b_prep_pdbs(tuple(args.prep_dirs))
    if args.only_uids:
        prep_pdbs = [p for p in prep_pdbs if any(sub in p.stem for sub in args.only_uids)]
    reps = [extract_prep_pdb_metadata(p) for p in prep_pdbs]
    n_hp = sum(1 for r in reps if r["is_hp16"])
    n_lin = len(reps) - n_hp
    print(f"[Wave10B] Selected {len(reps)} flap-free reps ({n_hp} hp16 + {n_lin} linear14)", flush=True)

    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    all_survivors: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(reps)))) as pool:
        futs = [
            pool.submit(_process_wave10b_rep, (idx, rep, work_dir, mpnn_py, mpnn_run))
            for idx, rep in enumerate(reps, 1)
        ]
        for fut in as_completed(futs):
            try:
                hits = fut.result()
            except Exception as exc:
                print(f"  [WARN rep] worker failed: {exc}", flush=True)
                continue
            for res in hits:
                all_survivors.append(res)
                print(
                    f"  [PASS pre-AF3+RISM] {res['catcher_id']} ({res['tag_mode']}/{res['ss_class']}): "
                    f"qC={res['qC']:.2f}, rism={res['rism_4A_nz']:.3f}, dG={res['dG_separated']:.1f}, "
                    f"pack={res['packstat']:.3f}, sc={res['sc_value']:.3f}, pkA={res['pka_acid']:.2f}, "
                    f"dpka={res['dpka']:.2f}, cycA={res['cycA']:.2f}, dEK={res['d_E_K']:.2f}",
                    flush=True,
                )

    survivors = select_diverse_af3_catchers(all_survivors, max_af3_catchers=args.max_af3_catchers, hp16_quota=8)
    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for idx, s in enumerate(survivors, 1):
        cid = s["catcher_id"]
        cseq, tseq = s["cseq"], s["tseq"]
        scr = make_same_comp_scramble(tseq, int(s["idx_d"]), seed=1000 + idx)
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

    man_p = out_root / "wave10b_af3_manifest.json"
    man_p.write_text(json.dumps(af3_jobs, indent=2) + "\n", encoding="utf-8")
    print(f"[Wave10B] DONE: {len(survivors)} diverse Catchers ({len(af3_jobs)} AF3 JSONs) -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
