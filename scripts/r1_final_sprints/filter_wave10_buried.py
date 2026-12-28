#!/usr/bin/env python3
"""Wave-10 0.1 s/bb Pre-MPNN Burial & Novelty Filter on raw RFD4 *_generated.cif files.

Gates (calibrated on 128 Wave-9 prep_pdbs):
  1. Geometry: check_generated_sanity (tip_rmsd<=0.8, d_k_cg<=3.5, d_e_d<=3.2, d_e_k>=3.2, bb_clash==0),
     3 <= idx_k, idx_e <= L_c - 2, min_term_dist >= 6.0 A.
  2. Burial Roof: Shrake-Rupley pre_mean_rasa(K,E,D) <= 0.08, k_rasa <= 0.05 (0.06 hp16 fallback if <20),
     ca_min8 >= 12 (non-triad Catcher CA within 8.0 A of any triad tip atom K:CE,NZ / E:CD,OE1,OE2 / D:CG,OD1,OD2).
  3. Clustering: de novo TM < 0.55 novelty filter DROPPED by default (--skip-tm-filter default True);
     dedupe near-identical clones at TM >= 0.92 keeping lowest pre_mean_rasa per cluster, cap <= 160 clusters.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import io
import json
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

MAX_ASA = {
    "LYS": 236.0,
    "GLU": 223.0,
    "ASP": 193.0,
}

DEFAULT_REF_CIFS = [
    Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__holo/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__holo_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/runs/w7_rescue_af3_2026-12-17/af3_preds/w7_L106_H78F_S42V__holo/w7_L106_H78F_S42V__holo_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8/pre_af3_funnel/af3_out/w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5__holo/w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5__holo_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/runs/wave9_af3_2026-12-17/af3_preds/w9_w9a_polyala14_L108_260x_fb_uncond__w9a_polyala14_L108_260x_fb_uncond_16_w9_1__holo/w9_w9a_polyala14_L108_260x_fb_uncond__w9a_polyala14_L108_260x_fb_uncond_16_w9_1__holo_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/runs/wave9_v2_reharvest_2026-12-18/af3_preds/w9v2_w9a_polyala14_L108_260x_fb_uncond__w9a_polyala14_L108_260x_fb_uncond_5_v2_3__holo/w9v2_w9a_polyala14_L108_260x_fb_uncond__w9a_polyala14_L108_260x_fb_uncond_5_v2_3__holo_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/runs/wave9_v2_reharvest_2026-12-18/af3_preds/w9v2_w9a_polyala14_L100_260x_fb_uncond__w9a_polyala14_L100_260x_fb_uncond_48_v2_2__holo/w9v2_w9a_polyala14_L100_260x_fb_uncond__w9a_polyala14_L100_260x_fb_uncond_48_v2_2__holo_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/inputs/res3_D41S_K43E_0cys/res3_D41S_K43E_0cys_holo.cif"),
    Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_spy003/af3_holo_spy003_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_dog/af3_holo_dog_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_snoop/af3_holo_snoop_model.cif"),
    Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_r2/af3_holo_r2_model.cif"),
]


def approx_tm_score(ca1: np.ndarray, ca2: np.ndarray) -> float:
    """Fast sequence-independent structural TM-score via multi-offset fragment-seeded Kabsch."""
    c1 = np.asarray(ca1, dtype=float)
    c2 = np.asarray(ca2, dtype=float)
    n1, n2 = len(c1), len(c2)
    if min(n1, n2) < 20:
        return 0.0
    l_norm = float(max(n1, n2))
    d0 = max(0.5, 1.24 * ((l_norm - 15.0) ** (1.0 / 3.0)) - 1.8)
    d0_sq = d0 * d0

    def _kabsch(p: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        pm, qm = p.mean(axis=0), q.mean(axis=0)
        h = (p - pm).T @ (q - qm)
        u, _, vt = np.linalg.svd(h)
        r = vt.T @ u.T
        if np.linalg.det(r) < 0:
            vt[-1, :] *= -1
            r = vt.T @ u.T
        return r, pm, qm

    def _score_transform(r: np.ndarray, pm: np.ndarray, qm: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
        c1_rot = (c1 - pm) @ r.T + qm
        d2 = np.sum((c1_rot[:, None, :] - c2[None, :, :]) ** 2, axis=-1)
        idx2 = np.argmin(d2, axis=1)
        best_for_j: dict[int, tuple[float, int]] = {}
        for i_k, j_k in enumerate(idx2):
            val = float(d2[i_k, j_k])
            if val <= 16.0 * d0_sq:
                prev = best_for_j.get(int(j_k))
                if prev is None or val < prev[0]:
                    best_for_j[int(j_k)] = (val, int(i_k))
        if len(best_for_j) < 8:
            return 0.0, np.empty(0, dtype=int), np.empty(0, dtype=int)
        pairs = sorted((i_k, j_k) for j_k, (_, i_k) in best_for_j.items())
        ii = np.array([p[0] for p in pairs], dtype=int)
        jj = np.array([p[1] for p in pairs], dtype=int)
        tm = float(np.sum(1.0 / (1.0 + d2[ii, jj] / d0_sq)) / l_norm)
        return tm, ii, jj

    frag = min(16, n1, n2)
    step = max(4, frag // 2)
    best_tm = 0.0
    for i0 in range(0, n1 - frag + 1, step):
        p = c1[i0 : i0 + frag]
        for j0 in range(0, n2 - frag + 1, step):
            r, pm, qm = _kabsch(p, c2[j0 : j0 + frag])
            tm, ii, jj = _score_transform(r, pm, qm)
            if tm > best_tm:
                best_tm = tm
                if len(ii) >= 8:
                    r2, pm2, qm2 = _kabsch(c1[ii], c2[jj])
                    tm2, _, _ = _score_transform(r2, pm2, qm2)
                    best_tm = max(best_tm, tm2)
    return float(best_tm)


def exact_tm_score(ca1: np.ndarray, ca2: np.ndarray) -> float:
    """Exact TM-score via tmtools.tm_align when available, else approx_tm_score."""
    try:
        import tmtools  # type: ignore
    except ImportError:
        return approx_tm_score(ca1, ca2)
    s1 = "A" * len(ca1)
    s2 = "A" * len(ca2)
    res = tmtools.tm_align(np.asarray(ca1, dtype=float), np.asarray(ca2, dtype=float), s1, s2)
    return float(max(res.tm_norm_chain1, res.tm_norm_chain2))


def evaluate_cif_geometry_and_burial(
    cif_path: Path,
    ref_cif: Path,
    tag_len: int,
    asp_idx1: int,
    *,
    min_term_dist_min: float = 6.0,
) -> dict[str, Any]:
    """Evaluate raw RFD4 *_generated.cif geometry, triad indices, termini clearance, Shrake-Rupley rASA, and ca_min8."""
    ref = gemmi.read_structure(str(ref_cif))[0]
    gen_st = gemmi.read_structure(str(cif_path))
    gen = gen_st[0]

    tag_cands = [c for c in gen if len(c) == tag_len]
    cat_cands = [c for c in gen if len(c) != tag_len]
    if not tag_cands or not cat_cands:
        return {"ok_geom": False, "reason": "chain_len_mismatch"}
    tag_ch = tag_cands[0]
    cat_ch = cat_cands[0]
    l_c = len(cat_ch)

    sup = gemmi.superpose_positions(
        [ref["A"][str(i)][0][an][0].pos for i in range(1, tag_len + 1) for an in ("N", "CA", "C", "O")],
        [tag_ch[i - 1][an][0].pos for i in range(1, tag_len + 1) for an in ("N", "CA", "C", "O")],
    )

    def _xform(pos: gemmi.Position) -> np.ndarray:
        p = sup.transform.apply(pos)
        return np.array([p.x, p.y, p.z], dtype=float)

    ref_nz = np.array(ref["B"]["1"][0]["NZ"][0].pos.tolist(), dtype=float)
    ref_cd = np.array(ref["B"]["2"][0]["CD"][0].pos.tolist(), dtype=float)
    ref_cg = np.array(ref["A"][str(asp_idx1)][0]["CG"][0].pos.tolist(), dtype=float)

    best_k = min(
        (
            (float(np.linalg.norm(_xform(r["NZ"][0].pos) - ref_nz)), i + 1, r)
            for i, r in enumerate(cat_ch)
            if r.name == "LYS" and "NZ" in r
        ),
        key=lambda x: x[0],
        default=(99.0, -1, None),
    )
    best_e = min(
        (
            (float(np.linalg.norm(_xform(r["CD"][0].pos) - ref_cd)), i + 1, r)
            for i, r in enumerate(cat_ch)
            if r.name == "GLU" and "CD" in r
        ),
        key=lambda x: x[0],
        default=(99.0, -1, None),
    )
    if best_k[2] is None or best_e[2] is None:
        return {"ok_geom": False, "reason": "missing_ke", "tip_rmsd": 99.0}

    idx_k, res_k = best_k[1], best_k[2]
    idx_e, res_e = best_e[1], best_e[2]
    gen_asp = tag_ch[asp_idx1 - 1]
    ref_asp = ref["A"][str(asp_idx1)][0]

    sq_dists = [
        float(np.sum((_xform(gen_asp["CG"][0].pos) - ref_cg) ** 2)),
        float(np.sum((_xform(res_e["CD"][0].pos) - ref_cd) ** 2)),
    ]
    for an in ("CE", "NZ"):
        sq_dists.append(
            float(np.sum((_xform(res_k[an][0].pos) - np.array(ref["B"]["1"][0][an][0].pos.tolist())) ** 2))
        )

    od_p1 = float(
        np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2)
        + np.sum((_xform(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2)
    )
    od_p2 = float(
        np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2)
        + np.sum((_xform(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2)
    )
    oe_p1 = float(
        np.sum((_xform(res_e["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2)
        + np.sum((_xform(res_e["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2)
    )
    oe_p2 = float(
        np.sum((_xform(res_e["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2)
        + np.sum((_xform(res_e["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2)
    )
    tip_rmsd = float(np.sqrt((sum(sq_dists) + min(od_p1, od_p2) + min(oe_p1, oe_p2)) / 8.0))

    nz = _xform(res_k["NZ"][0].pos)
    cg = _xform(gen_asp["CG"][0].pos)
    od1, od2 = _xform(gen_asp["OD1"][0].pos), _xform(gen_asp["OD2"][0].pos)
    oe1, oe2 = _xform(res_e["OE1"][0].pos), _xform(res_e["OE2"][0].pos)
    d_k_cg = float(np.linalg.norm(nz - cg))
    d_e_d = float(min(np.linalg.norm(oe1 - od1), np.linalg.norm(oe1 - od2), np.linalg.norm(oe2 - od1), np.linalg.norm(oe2 - od2)))
    d_e_k = float(min(np.linalg.norm(oe1 - nz), np.linalg.norm(oe2 - nz)))

    bb_a = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in tag_ch for a in r if a.name in ("N", "CA", "C", "O")], dtype=float)
    bb_c = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cat_ch for a in r if a.name in ("N", "CA", "C", "O")], dtype=float)
    n_clash = int(np.sum(np.linalg.norm(bb_a[:, None, :] - bb_c[None, :, :], axis=-1) < 2.2))

    sanity_ok = (tip_rmsd <= 0.8) and (d_k_cg <= 3.5) and (d_e_d <= 3.2) and (d_e_k >= 3.2) and (n_clash == 0)
    internal_ok = (3 <= idx_k <= l_c - 2) and (3 <= idx_e <= l_c - 2)

    # Termini clearance (>= 6.0 A from triad tip atoms to Catcher & Tag terminal CA)
    tip_raw = np.array(
        [
            [res_k["NZ"][0].pos.x, res_k["NZ"][0].pos.y, res_k["NZ"][0].pos.z],
            [res_e["OE1"][0].pos.x, res_e["OE1"][0].pos.y, res_e["OE1"][0].pos.z],
            [res_e["OE2"][0].pos.x, res_e["OE2"][0].pos.y, res_e["OE2"][0].pos.z],
            [gen_asp["OD1"][0].pos.x, gen_asp["OD1"][0].pos.y, gen_asp["OD1"][0].pos.z],
            [gen_asp["OD2"][0].pos.x, gen_asp["OD2"][0].pos.y, gen_asp["OD2"][0].pos.z],
        ],
        dtype=float,
    )
    term_cas = np.array(
        [
            [cat_ch[0]["CA"][0].pos.x, cat_ch[0]["CA"][0].pos.y, cat_ch[0]["CA"][0].pos.z],
            [cat_ch[-1]["CA"][0].pos.x, cat_ch[-1]["CA"][0].pos.y, cat_ch[-1]["CA"][0].pos.z],
            [tag_ch[0]["CA"][0].pos.x, tag_ch[0]["CA"][0].pos.y, tag_ch[0]["CA"][0].pos.z],
            [tag_ch[-1]["CA"][0].pos.x, tag_ch[-1]["CA"][0].pos.y, tag_ch[-1]["CA"][0].pos.z],
        ],
        dtype=float,
    )
    min_term_dist = float(np.min(np.linalg.norm(tip_raw[:, None, :] - term_cas[None, :, :], axis=-1)))
    ok_geom = bool(sanity_ok and internal_ok and (min_term_dist >= float(min_term_dist_min)))

    # ca_min8: non-triad Catcher CA within 8.0 A of any triad tip atom (K:CE,NZ / E:CD,OE1,OE2 / D:CG,OD1,OD2)
    triad_tip8 = np.array(
        [
            [r[an][0].pos.x, r[an][0].pos.y, r[an][0].pos.z]
            for r, anames in (
                (res_k, ("CE", "NZ")),
                (res_e, ("CD", "OE1", "OE2")),
                (gen_asp, ("CG", "OD1", "OD2")),
            )
            for an in anames
            if an in r
        ],
        dtype=float,
    )
    nontriad_cas = np.array(
        [
            [r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z]
            for i, r in enumerate(cat_ch, 1)
            if i not in (idx_k, idx_e) and "CA" in r
        ],
        dtype=float,
    )
    if len(nontriad_cas) > 0 and len(triad_tip8) > 0:
        dmat = np.linalg.norm(nontriad_cas[:, None, :] - triad_tip8[None, :, :], axis=-1)
        ca_min8 = int(np.sum(np.min(dmat, axis=1) <= 8.0))
    else:
        ca_min8 = 0

    # Shrake-Rupley burial on raw generated CIF (convert via gemmi PDB string since RFD4 CIFs omit B_iso_or_equiv)
    import Bio.PDB
    from Bio.PDB.SASA import ShrakeRupley

    bp = Bio.PDB.PDBParser(QUIET=True).get_structure("gen", io.StringIO(gen_st.make_pdb_string()))[0]
    sr = ShrakeRupley()
    sr.compute(bp, level="R")
    bp_cat = bp[cat_ch.name]
    bp_tag = bp[tag_ch.name]
    cat_res_list = list(bp_cat.get_residues())
    tag_res_list = list(bp_tag.get_residues())
    k_rasa = float(getattr(cat_res_list[idx_k - 1], "sasa", 0.0)) / MAX_ASA["LYS"]
    e_rasa = float(getattr(cat_res_list[idx_e - 1], "sasa", 0.0)) / MAX_ASA["GLU"]
    d_rasa = float(getattr(tag_res_list[asp_idx1 - 1], "sasa", 0.0)) / MAX_ASA["ASP"]
    pre_mean_rasa = (k_rasa + e_rasa + d_rasa) / 3.0

    cat_ca = [[float(r["CA"][0].pos.x), float(r["CA"][0].pos.y), float(r["CA"][0].pos.z)] for r in cat_ch if "CA" in r]

    return {
        "cif": str(cif_path),
        "cat_chain": cat_ch.name,
        "tag_chain": tag_ch.name,
        "L_c": l_c,
        "idx_k": idx_k,
        "idx_e": idx_e,
        "idx_d": asp_idx1,
        "sanity_ok": sanity_ok,
        "ok_geom": ok_geom,
        "tip_rmsd": round(tip_rmsd, 3),
        "d_k_cg": round(d_k_cg, 2),
        "d_e_d": round(d_e_d, 2),
        "d_e_k": round(d_e_k, 2),
        "bb_clash": n_clash,
        "min_term_dist": round(min_term_dist, 2),
        "ca_min8": ca_min8,
        "k_rasa": round(k_rasa, 4),
        "e_rasa": round(e_rasa, 4),
        "d_rasa": round(d_rasa, 4),
        "pre_mean_rasa": round(pre_mean_rasa, 4),
        "cat_ca": cat_ca,
    }


def _eval_worker(task: tuple[Any, ...]) -> dict[str, Any]:
    if len(task) == 6:
        cif_s, ref_s, tag_len, asp_idx1, mode_tag, min_term_dist_min = task
    else:
        cif_s, ref_s, tag_len, asp_idx1, mode_tag = task
        min_term_dist_min = 6.0
    res = evaluate_cif_geometry_and_burial(
        Path(cif_s), Path(ref_s), tag_len, asp_idx1, min_term_dist_min=float(min_term_dist_min)
    )
    res["mode_tag"] = mode_tag
    return res


def load_reference_cas(ref_paths: list[Path]) -> list[tuple[str, np.ndarray]]:
    out: list[tuple[str, np.ndarray]] = []
    for rp in ref_paths:
        if not rp.exists():
            continue
        st = gemmi.read_structure(str(rp))[0]
        ch = st.find_chain("A")
        if ch is None or len(ch) < 40:
            continue
        ca = np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in ch if "CA" in r], dtype=float)
        if len(ca) >= 40:
            out.append((rp.stem, ca))
    return out


def export_standardized_prep_pdb(cif_path: Path, out_pdb: Path, tag_len: int) -> Path:
    """Export raw RFD4 CIF as standardized PDB with chain A=Catcher, chain B=Tag (1-based seqids)."""
    gen = gemmi.read_structure(str(cif_path))[0]
    tag_ch = [c for c in gen if len(c) == tag_len][0]
    cat_ch = [c for c in gen if len(c) != tag_len][0]

    new_st = gemmi.Structure()
    new_m = gemmi.Model("1")
    for new_id, src_ch in (("A", cat_ch), ("B", tag_ch)):
        ch = gemmi.Chain(new_id)
        for idx, res in enumerate(src_ch, start=1):
            r = res.clone()
            r.subchain = new_id
            r.seqid = gemmi.SeqId(idx, " ")
            r.label_seq = idx
            ch.add_residue(r)
        new_m.add_chain(ch)
    new_st.add_model(new_m)
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    new_st.write_pdb(str(out_pdb))
    return out_pdb


def cluster_and_filter_novel(
    records: list[dict[str, Any]],
    ref_cas: list[tuple[str, np.ndarray]],
    *,
    novel_tm_cap: float = 0.55,
    cluster_tm: float = 0.92,
    max_clusters: int = 160,
    mean_rasa_max: float = 0.08,
    k_rasa_max: float = 0.05,
    hp16_k_rasa_fallback: float = 0.06,
    ca_min8_min: int = 12,
    skip_tm_filter: bool = True,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Filter buried survivors; when skip_tm_filter=True (Wave-10 default), keep convergent de novo folds and dedupe only near-identical clones (TM >= cluster_tm)."""
    geom_pass = [r for r in records if r.get("ok_geom")]
    buried = [
        r
        for r in geom_pass
        if r["pre_mean_rasa"] <= mean_rasa_max and r["k_rasa"] <= k_rasa_max and r["ca_min8"] >= ca_min8_min
    ]
    hp16_buried = [r for r in buried if r.get("mode_tag") == "hp16"]
    if len(hp16_buried) < 20 and hp16_k_rasa_fallback > k_rasa_max:
        seen_cifs = {r["cif"] for r in buried}
        for r in geom_pass:
            if (
                r.get("mode_tag") == "hp16"
                and r["cif"] not in seen_cifs
                and r["pre_mean_rasa"] <= mean_rasa_max
                and r["k_rasa"] <= hp16_k_rasa_fallback
                and r["ca_min8"] >= ca_min8_min
            ):
                buried.append(r)

    novel: list[dict[str, Any]] = []
    if skip_tm_filter:
        for r in buried:
            r_copy = dict(r)
            r_copy["max_ref_tm"] = None
            novel.append(r_copy)
    else:
        for r in buried:
            ca = np.array(r["cat_ca"], dtype=float)
            max_tm = 0.0
            for _, rca in ref_cas:
                atm = approx_tm_score(ca, rca)
                if atm >= novel_tm_cap - 0.08:
                    tm = exact_tm_score(ca, rca)
                else:
                    tm = atm
                if tm > max_tm:
                    max_tm = tm
                if max_tm >= novel_tm_cap:
                    break
            if max_tm < novel_tm_cap:
                r_copy = dict(r)
                r_copy["max_ref_tm"] = round(max_tm, 4)
                novel.append(r_copy)

    # Sort lowest pre_mean_rasa first, cluster greedily at TM < cluster_tm
    novel.sort(key=lambda x: (x["pre_mean_rasa"], -x["ca_min8"], x["tip_rmsd"]))
    clusters: list[dict[str, Any]] = []
    cluster_cas: list[np.ndarray] = []
    for r in novel:
        ca = np.array(r["cat_ca"], dtype=float)
        if any(exact_tm_score(ca, cca) >= cluster_tm for cca in cluster_cas):
            continue
        clusters.append({k: v for k, v in r.items() if k != "cat_ca"})
        cluster_cas.append(ca)
        if len(clusters) >= max_clusters:
            break

    stats = {
        "total_scanned": len(records),
        "geom_pass": len(geom_pass),
        "buried_pass": len(buried),
        "novel_pass": len(novel),
        "clusters_kept": len(clusters),
    }
    return clusters, stats


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-manifest", type=Path, required=True, help="Wave-10 RFD4 production manifest JSON.")
    ap.add_argument("--output-json", type=Path, required=True, help="Output clustered buried manifest JSON.")
    ap.add_argument("--workers", type=int, default=64)
    ap.add_argument("--max-clusters", type=int, default=160)
    ap.add_argument("--out-prep-dir", type=Path, default=None, help="Optional dir to export A=Catcher, B=Tag PDBs.")
    ap.add_argument("--skip-tm-filter", action=argparse.BooleanOptionalAction, default=True, help="Keep convergent de novo folds (default True; dedupe clones at TM>=0.92).")
    ap.add_argument("--min-term-dist", type=float, default=6.0, help="Minimum distance (A) from triad tip atoms to Catcher/Tag termini (default: 6.0).")
    ap.add_argument("--ref-cifs", nargs="*", type=Path, default=[])
    args = ap.parse_args()

    manifest = json.loads(args.input_manifest.read_text(encoding="utf-8"))
    tasks: list[tuple[Any, ...]] = []
    for sp in manifest["specs"]:
        out_dir = Path(sp["out_dir"])
        for cp in sorted((out_dir / "inference_samples").rglob("*_generated.cif")):
            tasks.append((str(cp), str(sp["base_cif"]), int(sp["tag_len"]), int(sp["asp_idx1"]), str(sp["mode_tag"]), float(args.min_term_dist)))

    records: list[dict[str, Any]] = []
    if args.workers > 1 and len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for res in ex.map(_eval_worker, tasks, chunksize=8):
                records.append(res)
    else:
        for t in tasks:
            records.append(_eval_worker(t))

    ref_paths = list(args.ref_cifs) if args.ref_cifs else list(DEFAULT_REF_CIFS)
    ref_cas = [] if args.skip_tm_filter else load_reference_cas(ref_paths)

    clusters, stats = cluster_and_filter_novel(
        records,
        ref_cas,
        max_clusters=args.max_clusters,
        skip_tm_filter=args.skip_tm_filter,
    )
    if args.out_prep_dir is not None:
        for cl in clusters:
            cp = Path(cl["cif"])
            tlen = 16 if cl.get("mode_tag") == "hp16" else 14
            pdb_out = export_standardized_prep_pdb(cp, args.out_prep_dir / f"{cp.stem}_prep.pdb", tlen)
            cl["prep_pdb"] = str(pdb_out)
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(
        json.dumps({"stats": stats, "clusters": clusters}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"[Wave-10 Filter] {json.dumps(stats)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
