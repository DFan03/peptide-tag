#!/usr/bin/env python3
"""
Wave-9 v2 Multi-Seq Re-Harvest (zero new RFD4 diffusion):
  - Reuses existing 128 geometry-clean prep_pdbs (37 hp16 + 91 linear14)
  - Keeps ALL 37 hp16 + TM<0.70 novel linear14 clusters (TM<0.55 vs L98/L104/L106/bb08/Dog)
  - Upgraded triad mask: 5.5 A heavy / 6.8 A fwd-CB (cos>=0.50) omit CHDEKRSNTQYW
    PLUS 8.0 A fwd-CB (cos>=0.45) omit RKQEHWY
  - SolubleMPNN T=0.20 (2x32) + T=0.25 (2x32) = 128 seqs/bb -> up to 16 unique ToxSyn+Hygiene+FTO seqs
  - 3-Stage Pre-AF3 CPU Gate (Rosetta FastRelax+IA -> PROPKA3 + 0 non-triad polar<4A -> 3D-RISM <= 0.65)
  - Selects <=24 diverse Catchers (8 hp16 + 16 linear14, round-robin SS) -> <=96 0-MSA 3-seed AF3 JSONs.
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
from build_w8_rescue_af3_manifest import _virtual_cb  # noqa: E402
from build_wave7_af3_manifest import (  # noqa: E402
    AF3_PYTHON,
    MAX_ASA,
    _parse_mpnn_seqs,
    approx_tm_score,
    classify_ss_from_chain,
    make_same_comp_scramble,
    run_rosetta_single_relax_ia,
)
from build_wave9_af3_manifest import (  # noqa: E402
    CTL_DOG_HOLO_DIR,
    REF_HOLO_DIRS,
    _extract_ca_coords,
    build_bias_per_residue_json_w9,
    passes_toxsyn_and_hygiene,
)
from run_track3b_wave9_rfd4 import SRC_HP16_CIF, SRC_LINEAR_CIF  # noqa: E402
from score_sprint1_stage1 import _run_3drism, evaluate_af3_dir_metrics  # noqa: E402
from score_v21_pipeline import run_propka_v21  # noqa: E402

DEFAULT_PREP_DIR = Path("<DATA_ROOT>/peptide_tag/runs/wave9_af3_2026-12-17/work/prep_pdbs")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/wave9_v2_reharvest_2026-12-18")
POLAR_CHARGED_RES = frozenset({"ARG", "LYS", "ASP", "GLU", "ASN", "GLN", "HIS", "SER", "THR", "TYR", "TRP"})
BACKBONE_ATOMS = frozenset({"N", "CA", "C", "O", "OXT"})


def extract_prep_pdb_metadata(pdb_p: Path) -> dict[str, Any]:
    """Extract triad indices (idx_k, idx_e, idx_d), tag_mode, ss_class, and cat_ca from a prep_pdb."""
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    tag_ch = st["B"]
    l_t = len(tag_ch)
    is_hp16 = l_t == 16
    idx_d = 13 if is_hp16 else 8
    rd = tag_ch[idx_d - 1]
    cg = np.array([rd["CG"][0].pos.x, rd["CG"][0].pos.y, rd["CG"][0].pos.z], dtype=float)
    ods = np.array(
        [
            [rd["OD1"][0].pos.x, rd["OD1"][0].pos.y, rd["OD1"][0].pos.z],
            [rd["OD2"][0].pos.x, rd["OD2"][0].pos.y, rd["OD2"][0].pos.z],
        ],
        dtype=float,
    )

    best_k: tuple[float, int] | None = None
    best_e: tuple[float, int] | None = None
    for i, r in enumerate(cat_ch, 1):
        if r.name == "LYS" and "NZ" in r:
            d_k = float(np.linalg.norm(np.array([r["NZ"][0].pos.x, r["NZ"][0].pos.y, r["NZ"][0].pos.z]) - cg))
            if best_k is None or d_k < best_k[0]:
                best_k = (d_k, i)
        if r.name == "GLU" and "OE1" in r and "OE2" in r:
            oes = np.array(
                [
                    [r["OE1"][0].pos.x, r["OE1"][0].pos.y, r["OE1"][0].pos.z],
                    [r["OE2"][0].pos.x, r["OE2"][0].pos.y, r["OE2"][0].pos.z],
                ],
                dtype=float,
            )
            d_e = float(np.min(np.linalg.norm(oes[:, None, :] - ods[None, :, :], axis=-1)))
            if best_e is None or d_e < best_e[0]:
                best_e = (d_e, i)
    if best_k is None or best_e is None:
        raise ValueError(f"Could not locate LYS/GLU triad in {pdb_p}")

    _, _, ss_class = classify_ss_from_chain(cat_ch)
    cat_ca = [[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in cat_ch if "CA" in r]
    return {
        "uid": pdb_p.stem,
        "pdb": str(pdb_p),
        "tag_mode": "hp16" if is_hp16 else "linear14",
        "is_hp16": is_hp16,
        "idx_k": best_k[1],
        "idx_e": best_e[1],
        "idx_d": idx_d,
        "L_c": len(cat_ch),
        "L_T": l_t,
        "ss_class": ss_class,
        "cat_ca": cat_ca,
    }


def build_omit_per_residue_json_w9_v2(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    is_hp16: bool,
    out_json: Path,
) -> dict[str, str]:
    """
    Upgraded v2 triad mask:
      - 5.5 A heavy OR 6.8 A fwd-CB (cos >= 0.50) omit CHDEKRSNTQYW
      - PLUS 8.0 A fwd-CB (cos >= 0.45) omit long polar/charged RKQEHWY
      - PLUS B{idx_d+1} G,S ban (DG/DS)
    """
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    tag_ch = st["B"]
    res_k = cat_ch[idx_k - 1]
    res_e = cat_ch[idx_e - 1]
    res_d = tag_ch[idx_d - 1]
    triad_pts = np.array(
        [
            [a.pos.x, a.pos.y, a.pos.z]
            for r, anames in (
                (res_k, ("CG", "CD", "CE", "NZ")),
                (res_e, ("CG", "CD", "OE1", "OE2")),
                (res_d, ("CG", "OD1", "OD2")),
            )
            for an in anames
            if an in r
            for a in [r[an][0]]
        ],
        dtype=float,
    )
    skip_tag = {idx_d, 9} if is_hp16 else {idx_d}
    omit_map: dict[str, str] = {}
    for ch_id, ch, skip_set in (("A", cat_ch, {idx_k, idx_e}), ("B", tag_ch, skip_tag)):
        for i, r in enumerate(ch, 1):
            if i in skip_set:
                continue
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r], dtype=float)
            d_all = float(np.min(np.linalg.norm(pts[:, None, :] - triad_pts[None, :, :], axis=-1)))
            ban_shell = d_all < 5.5
            ban_roof = False
            if "CA" in r:
                ca = np.array([r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z], dtype=float)
                cb = _virtual_cb(r)
                if cb is not None:
                    dists_cb = np.linalg.norm(triad_pts - cb[None, :], axis=-1)
                    j_min = int(np.argmin(dists_cb))
                    d_cb = float(dists_cb[j_min])
                    v_cb = cb - ca
                    v_ke = triad_pts[j_min] - ca
                    cos_ang = float(np.dot(v_cb, v_ke) / ((np.linalg.norm(v_cb) * np.linalg.norm(v_ke)) + 1e-12))
                    if d_cb < 6.8 and cos_ang >= 0.50:
                        ban_shell = True
                    if d_cb < 8.0 and cos_ang >= 0.45:
                        ban_roof = True
            letters: set[str] = set()
            if ban_shell:
                letters.update("CHDEKRSNTQYW")
            if ban_roof:
                letters.update("RKQEHWY")
            if letters:
                omit_map[f"{ch_id}{i}"] = "".join(sorted(letters))
    if idx_d + 1 <= len(tag_ch):
        b_next = f"B{idx_d + 1}"
        prev_ban = omit_map.get(b_next, "")
        omit_map[b_next] = "".join(sorted(set(prev_ban) | {"G", "S"}))
    out_json.write_text(json.dumps(omit_map) + "\n", encoding="utf-8")
    return omit_map


def count_nontriad_polar_within_4a(
    pdb_p: Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
) -> int:
    """Count non-triad polar/charged sidechain heavy (N/O/S) atoms within 4.0 A of K.NZ, E.OE1/2, D.OD1/2."""
    st = gemmi.read_structure(str(pdb_p))[0]
    rk = st["A"][idx_k - 1]
    re_res = st["A"][idx_e - 1]
    rd = st["B"][idx_d - 1]
    tri_pts = np.array(
        [
            [r[an][0].pos.x, r[an][0].pos.y, r[an][0].pos.z]
            for r, anames in ((rk, ("NZ",)), (re_res, ("OE1", "OE2")), (rd, ("OD1", "OD2")))
            for an in anames
            if an in r
        ],
        dtype=float,
    )
    if len(tri_pts) == 0:
        return 999
    hits = 0
    for ch_id, skip_set in (("A", {idx_k, idx_e}), ("B", {idx_d})):
        for i, r in enumerate(st[ch_id], 1):
            if i in skip_set or r.name not in POLAR_CHARGED_RES:
                continue
            for a in r:
                if a.name in BACKBONE_ATOMS or a.element.name not in {"N", "O", "S"}:
                    continue
                pt = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                if float(np.min(np.linalg.norm(tri_pts - pt[None, :], axis=-1))) < 4.0:
                    hits += 1
    return hits


def select_diverse_clusters(
    reps: list[dict[str, Any]],
    ref_cas: list[np.ndarray],
    *,
    lin_cluster_tm: float = 0.70,
    novel_tm_cap: float | None = None,
) -> list[dict[str, Any]]:
    """Keep all hp16 + TM<0.70 linear14 clusters (optional ref TM cap when novel_tm_cap is set)."""
    hp16_reps = [
        r
        for r in reps
        if r["is_hp16"]
        and (novel_tm_cap is None or all(approx_tm_score(np.array(r["cat_ca"], dtype=float), ref_ca) < novel_tm_cap for ref_ca in ref_cas))
    ]
    lin_novel = [
        r
        for r in reps
        if (not r["is_hp16"])
        and (novel_tm_cap is None or all(approx_tm_score(np.array(r["cat_ca"], dtype=float), ref_ca) < novel_tm_cap for ref_ca in ref_cas))
    ]
    lin_clusters: list[dict[str, Any]] = []
    for r in sorted(lin_novel, key=lambda x: x["uid"]):
        ca_r = np.array(r["cat_ca"], dtype=float)
        if all(approx_tm_score(ca_r, np.array(c["cat_ca"], dtype=float)) < lin_cluster_tm for c in lin_clusters):
            lin_clusters.append(r)
    return sorted(hp16_reps, key=lambda x: x["uid"]) + lin_clusters


def _process_wave9_v2_rep(args_tuple: tuple[int, dict[str, Any], Path, str, str]) -> list[dict[str, Any]]:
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
    bias_json = rdir / "bias_per_res.json"
    build_bias_per_residue_json_w9(pdb_p, idx_k, idx_e, idx_d, is_hp16, omit_map, bias_json)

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
        ("0.20", "2", 9200, "sol_mpnn_t020_2x32", cands_20),
        ("0.25", "2", 9250, "sol_mpnn_t025_2x32", cands_25),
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
            if (cseq, tseq) in seen_seqs:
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
            if (cseq, tseq) in seen_seqs:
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
        suid = f"{uid}_v2_{s_idx}"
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
        defer_dpka = bool(rep.get("defer_dpka", True))
        if not (
            math.isfinite(pka_dyad_high)
            and pka_dyad_high >= 6.5
            and (defer_dpka or (math.isfinite(dpka) and dpka <= 3.5))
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
                "catcher_id": f"w9v2_{suid}",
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
                "rism_4A_nz": round(rism_nwat, 4),
                **{k: v for k, v in ia.items() if k != "relaxed_pdb"},
                **pk,
            }
        )
    return passed


def select_diverse_af3_catchers(
    all_survivors: list[dict[str, Any]],
    *,
    max_af3_catchers: int = 24,
    hp16_quota: int = 8,
) -> list[dict[str, Any]]:
    """Keep best survivor per backbone, rank bone-dry (rism<=0.35) first, quota 8 hp16 + 16 linear14, round-robin SS."""
    def _rank_key(x: dict[str, Any]) -> tuple[Any, ...]:
        rism_val = float(x.get("rism_4A_nz", 99.0))
        pka_rank = float(x.get("pka_dyad_high", 0.0))
        if not math.isfinite(pka_rank):
            pka_rank = 0.0
        return (
            0 if rism_val <= 0.35 else 1,
            rism_val,
            -pka_rank,
            -(float(x["packstat"]) + float(x["sc_value"])),
            float(x["dG_separated"]),
        )

    best_per_bb: dict[str, dict[str, Any]] = {}
    for s in sorted(all_survivors, key=_rank_key):
        bb = s["backbone_uid"]
        if bb not in best_per_bb:
            best_per_bb[bb] = s

    hp16_by_ss: dict[str, list[dict[str, Any]]] = {}
    lin_by_ss: dict[str, list[dict[str, Any]]] = {}
    for s in sorted(best_per_bb.values(), key=_rank_key):
        dest = hp16_by_ss if s.get("tag_mode") == "hp16" else lin_by_ss
        dest.setdefault(s["ss_class"], []).append(s)

    def _pick_rr(by_ss: dict[str, list[dict[str, Any]]], quota: int, chosen: list[dict[str, Any]]) -> None:
        ss_order = ("all_beta", "alpha_beta", "all_alpha", *[k for k in sorted(by_ss) if k not in {"all_beta", "alpha_beta", "all_alpha"}])
        while any(by_ss.values()) and len(chosen) < quota:
            for k in ss_order:
                if k in by_ss and by_ss[k] and len(chosen) < quota:
                    chosen.append(by_ss[k].pop(0))

    survivors: list[dict[str, Any]] = []
    _pick_rr(hp16_by_ss, min(hp16_quota, max_af3_catchers), survivors)
    _pick_rr(lin_by_ss, max_af3_catchers, survivors)
    if len(survivors) < max_af3_catchers:
        _pick_rr(hp16_by_ss, max_af3_catchers, survivors)
    return survivors


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prep-dir", type=Path, default=DEFAULT_PREP_DIR)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--max-af3-catchers", type=int, default=24)
    ap.add_argument("--workers", type=int, default=64)
    ap.add_argument("--skip-tm-filter", "--skip-tm-novelty", dest="skip_tm_filter", action="store_true", default=True, help="Skip TM<0.55 novelty & 0.70 clustering (default True).")
    ap.add_argument("--no-skip-tm-filter", "--enforce-tm-novelty", dest="skip_tm_filter", action="store_false", help="Legacy opt-in to TM<0.55 novelty & 0.70 clustering.")
    ap.add_argument("--defer-dpka", dest="defer_dpka", action="store_true", default=True, help="Defer dpka<=3.5 to post-AF3, keeping pka_dyad_high>=6.5, cycA<=3.8, intA>=5.5 (default True).")
    ap.add_argument("--no-defer-dpka", dest="defer_dpka", action="store_false", help="Enforce strict dpka<=3.5 pre-AF3.")
    args = ap.parse_args()

    out_root = args.out_root
    work_dir = out_root / "work"
    af3_dir = out_root / "assembled_jsons"
    work_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    ref_cas = [_extract_ca_coords(Path(evaluate_af3_dir_metrics(d)["best_cif"])) for d in REF_HOLO_DIRS if d.is_dir()]
    for ref_p in (SRC_HP16_CIF, SRC_LINEAR_CIF):
        if ref_p.exists():
            ref_cas.append(_extract_ca_coords(ref_p, "A"))
    if CTL_DOG_HOLO_DIR.is_dir():
        ref_cas.append(_extract_ca_coords(Path(evaluate_af3_dir_metrics(CTL_DOG_HOLO_DIR)["best_cif"])))

    prep_pdbs = sorted(args.prep_dir.glob("*.pdb"))
    raw_reps = [extract_prep_pdb_metadata(p) for p in prep_pdbs]
    novel_reps = raw_reps if args.skip_tm_filter else select_diverse_clusters(raw_reps, ref_cas, lin_cluster_tm=0.70, novel_tm_cap=0.55)
    for r in novel_reps:
        r["defer_dpka"] = bool(args.defer_dpka)
    n_hp = sum(1 for r in novel_reps if r["is_hp16"])
    n_lin = len(novel_reps) - n_hp
    print(f"[Wave9-v2] {len(prep_pdbs)} prep_pdbs -> {len(novel_reps)} reps ({n_hp} hp16 + {n_lin} linear14 clusters)", flush=True)

    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    all_survivors: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(novel_reps)))) as pool:
        futs = [
            pool.submit(_process_wave9_v2_rep, (idx, rep, work_dir, mpnn_py, mpnn_run))
            for idx, rep in enumerate(novel_reps, 1)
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
                    f"rism={res['rism_4A_nz']:.3f}, dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, "
                    f"sc={res['sc_value']:.3f}, pkA={res['pka_acid']:.2f}, cycA={res['cycA']:.2f}",
                    flush=True,
                )

    survivors = select_diverse_af3_catchers(all_survivors, max_af3_catchers=args.max_af3_catchers, hp16_quota=8)
    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for idx, s in enumerate(survivors, 1):
        cid = s["catcher_id"]
        cseq, tseq = s["cseq"], s["tseq"]
        scr = make_same_comp_scramble(tseq, int(s["idx_d"]), seed=900 + idx)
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

    man_p = out_root / "wave9_v2_af3_manifest.json"
    man_p.write_text(json.dumps(af3_jobs, indent=2) + "\n", encoding="utf-8")
    print(f"[Wave9-v2] DONE: {len(survivors)} diverse Catchers ({len(af3_jobs)} AF3 JSONs) -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
