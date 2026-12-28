"""Reusable Track-C & Backbone Catalytic-Stability Geometry Module.

Computes local backbone/sidechain catalytic-stability features from a holo PDB
(chain A = Catcher, chain B = Tag) and 1-based triad indices (idx_k, idx_e, idx_d).

Can be imported by Wave-12B1, Wave-12B2, and Wave-11D-S3 Stage-1A rankers.
Run directly for the 4-PDB real-artifact control dry test:
  <DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python track_c_catalytic_geom.py --dry-test
"""
from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

import gemmi
import numpy as np

# Pre-filter backbone catalytic-stability thresholds (Wave-12B2 spec)
PREFILTER_DEFAULTS = {
    "glu_ss_allowed": ("H_mid", "Strand"),
    "d_ecb_asp_cg_min": 5.70,
    "d_ecb_asp_cg_max": 6.55,
    "d_eca_asp_cg_min": 7.00,
    "d_eca_asp_cg_max": 7.85,
    "d_glu_unsat_bbNH_min": 4.50,
    "ca_min8_min": 13,
    "ca_glu6_min": 5,
}


def _pos(res: gemmi.Residue, atom_name: str) -> np.ndarray | None:
    if atom_name not in res:
        return None
    a = res[atom_name][0]
    return np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)


def _dist(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a - b))


def _bb_hbond_ok(donor_res: gemmi.Residue, acceptor_res: gemmi.Residue, d_on_max: float = 3.55) -> bool:
    """Geometric backbone N...O H-bond proxy (works with or without explicit H)."""
    n_p = _pos(donor_res, "N")
    o_p = _pos(acceptor_res, "O")
    if n_p is None or o_p is None:
        return False
    d_no = _dist(n_p, o_p)
    if d_no > d_on_max or d_no < 2.2:
        return False
    ca_p = _pos(donor_res, "CA")
    c_p = _pos(acceptor_res, "C")
    if c_p is not None:
        v_co = o_p - c_p
        v_on = n_p - o_p
        n1, n2 = np.linalg.norm(v_co), np.linalg.norm(v_on)
        if n1 > 1e-6 and n2 > 1e-6:
            cos_con = float(np.dot(v_co, v_on) / (n1 * n2))
            if cos_con < 0.25:  # ~75 deg bent max
                return False
    if ca_p is not None:
        v_n_o = o_p - n_p
        v_n_ca = ca_p - n_p
        n1, n2 = np.linalg.norm(v_n_o), np.linalg.norm(v_n_ca)
        if n1 > 1e-6 and n2 > 1e-6:
            cos_onca = float(np.dot(v_n_o, v_n_ca) / (n1 * n2))
            # N-H points roughly away from C(i-1)-N-CA bisector; reject acute angle to CA
            if cos_onca > 0.65:
                return False
    return True


def _res_list(chain: gemmi.Chain) -> list[gemmi.Residue]:
    return [r for r in chain if r.entity_type == gemmi.EntityType.Polymer or r.name in gemmi.find_tabulated_residue.__class__.__name__ or "CA" in r]


def _get_polymer_residues(chain: gemmi.Chain) -> list[gemmi.Residue]:
    return [r for r in chain if "CA" in r and "N" in r and "C" in r and "O" in r]


def _classify_glu_ss(res_a: list[gemmi.Residue], idx_e_1based: int) -> tuple[str, dict[str, Any]]:
    """DSSP-like backbone H-bond classifier for Glu secondary structure.

    Classes:
      - H_mid: interior of alpha-helix (has i->i-4 or i+4->i H-bond AND neighbors also helical,
               NOT at the bare N-cap where i+1/i+2 have open N-H caps with no i->i-4 H-bond).
      - H_Ncap: N-terminal cap/first turn of alpha-helix (i+4->i or i+3->i present, no i->i-4).
      - Strand: beta-strand (participates in non-local |j-i|>=3 backbone H-bond ladder/pair).
      - Loop: coil/turn/other.
    """
    pos_map = {r.seqid.num: i for i, r in enumerate(res_a)}
    if idx_e_1based not in pos_map:
        return "Loop", {"hb_i_im4": False, "hb_ip4_i": False, "hb_im1_im5": False, "hb_ip3_im1": False, "strand_hb": 0}
    ei = pos_map[idx_e_1based]
    n = len(res_a)

    def has_hb(d_idx: int, a_idx: int, dmax: float = 3.55) -> bool:
        if 0 <= d_idx < n and 0 <= a_idx < n:
            return _bb_hbond_ok(res_a[d_idx], res_a[a_idx], d_on_max=dmax)
        return False

    hb_i_im4 = has_hb(ei, ei - 4)          # Glu.N -> (i-4).O
    hb_ip4_i = has_hb(ei + 4, ei)          # (i+4).N -> Glu.O
    hb_im1_im5 = has_hb(ei - 1, ei - 5)    # (i-1).N -> (i-5).O
    hb_ip1_im3 = has_hb(ei + 1, ei - 3)    # (i+1).N -> (i-3).O
    hb_ip3_im1 = has_hb(ei + 3, ei - 1)    # (i+3).N -> (i-1).O
    hb_ip2_im2 = has_hb(ei + 2, ei - 2)    # (i+2).N -> (i-2).O
    hb_i_im3 = has_hb(ei, ei - 3)          # 3-10 helix fallback

    # Non-local beta-sheet H-bonds (|j - i| >= 5, excluding helical i+-3/4)
    strand_hb = 0
    for j in range(n):
        if abs(j - ei) < 5:
            continue
        if has_hb(ei, j, 3.50) or has_hb(j, ei, 3.50):
            strand_hb += 1
        elif ei - 1 >= 0 and (has_hb(ei - 1, j, 3.50) or has_hb(j, ei - 1, 3.50)):
            if ei + 1 < n and any(has_hb(ei + 1, k, 3.50) or has_hb(k, ei + 1, 3.50) for k in range(n) if abs(k - ei) >= 5):
                strand_hb += 1

    # Also check helix phi/psi geometry as tie-breaker if slightly long H-bond (3.55-3.75)
    info = {
        "hb_i_im4": hb_i_im4,
        "hb_ip4_i": hb_ip4_i,
        "hb_im1_im5": hb_im1_im5,
        "hb_ip1_im3": hb_ip1_im3,
        "hb_ip2_im2": hb_ip2_im2,
        "hb_ip3_im1": hb_ip3_im1,
        "hb_i_im3": hb_i_im3,
        "strand_hb": strand_hb,
    }

    # Strict helical check
    if hb_i_im4 and (hb_ip4_i or hb_ip1_im3 or hb_im1_im5):
        return "H_mid", info
    if hb_ip4_i and (hb_ip3_im1 or hb_ip2_im2 or hb_ip1_im3):
        return "H_mid", info
    if hb_ip4_i and not hb_i_im4:
        return "H_Ncap", info
    if hb_i_im4 and not hb_ip4_i:
        # C-terminal end of helix or mid with slight geometry stretch
        if hb_im1_im5 or hb_ip1_im3:
            return "H_mid", info
        return "H_Ccap", info
    if strand_hb >= 1:
        return "Strand", info
    if hb_i_im3 or has_hb(ei + 3, ei):
        return "H_310", info
    return "Loop", info


def _is_bb_nh_satisfied(res_list: list[gemmi.Residue], res_idx: int, d_on_max: float = 3.45) -> bool:
    """True if backbone N of res_list[res_idx] already forms an intra-chain backbone H-bond."""
    n = len(res_list)
    donor = res_list[res_idx]
    for j in range(n):
        if abs(j - res_idx) < 3:
            continue
        if _bb_hbond_ok(donor, res_list[j], d_on_max=d_on_max):
            return True
    return False


def compute_track_c_features(
    pdb_path: str | Path,
    idx_k: int,
    idx_e: int,
    idx_d: int,
    chain_c: str = "A",
    chain_t: str = "B",
    ala84_num: int | None = None,
    leu87_num: int | None = None,
) -> dict[str, Any]:
    """Compute Track-C & backbone catalytic-stability features for one holo PDB."""
    st = gemmi.read_structure(str(pdb_path))[0]
    res_a = _get_polymer_residues(st[chain_c])
    res_b = _get_polymer_residues(st[chain_t])
    map_a = {r.seqid.num: r for r in res_a}
    map_b = {r.seqid.num: r for r in res_b}

    rk = map_a[idx_k]
    re_ = map_a[idx_e]
    rd = map_b[idx_d]

    glu_ss, ss_info = _classify_glu_ss(res_a, idx_e)

    # Sidechain / backbone triad atoms
    ecb = _pos(re_, "CB")
    eca = _pos(re_, "CA")
    ecd = _pos(re_, "CD")
    e_oes = [p for nm in ("OE1", "OE2") if (p := _pos(re_, nm)) is not None]
    d_cg = _pos(rd, "CG")
    d_ods = [(nm, p) for nm in ("OD1", "OD2") if (p := _pos(rd, nm)) is not None]
    k_nz = _pos(rk, "NZ")

    d_ecb_asp_cg = _dist(ecb, d_cg) if (ecb is not None and d_cg is not None) else 99.0
    d_eca_asp_cg = _dist(eca, d_cg) if (eca is not None and d_cg is not None) else 99.0
    d_ek_min = min((_dist(oe, k_nz) for oe in e_oes), default=99.0) if k_nz is not None else 99.0
    d_ed_min = min((_dist(oe, od) for oe in e_oes for _, od in d_ods), default=99.0)

    # Determine OD_near (closer to Glu OE) vs OD_far (further from Glu OE)
    od_dists_to_glu = sorted(
        [(min((_dist(oe, od) for oe in e_oes), default=99.0), nm, od) for nm, od in d_ods],
        key=lambda x: x[0],
    )
    if len(od_dists_to_glu) == 2:
        d_oe_od_near, od_near_nm, od_near = od_dists_to_glu[0]
        d_oe_od_far, od_far_nm, od_far = od_dists_to_glu[1]
        asym_od_pin_A = abs(d_oe_od_far - d_oe_od_near)
    elif len(od_dists_to_glu) == 1:
        d_oe_od_near, od_near_nm, od_near = od_dists_to_glu[0]
        d_oe_od_far, od_far_nm, od_far = d_oe_od_near, od_near_nm, od_near
        asym_od_pin_A = 0.0
    else:
        raise ValueError(f"Asp {chain_t}:{idx_d} missing OD1/OD2 in {pdb_path}")

    # d_glu_unsat_bbNH_min: min distance from Glu OE1/OE2 to any non-triad, non-adjacent (|i-idx_e|>=2)
    # backbone N (including Tag B{idx_d+1}.N) that is NOT already intra-chain H-bonded.
    d_glu_all_bbNH_min = 99.0
    d_glu_all_bbNH_who = ""
    d_glu_unsat_bbNH_min = 99.0
    d_glu_unsat_bbNH_who = ""
    d_glu_tag_dp1_N = 99.0

    for ch_id, rlist in ((chain_c, res_a), (chain_t, res_b)):
        for idx0, r in enumerate(rlist):
            rnum = r.seqid.num
            if ch_id == chain_c and abs(rnum - idx_e) < 2:
                continue
            if ch_id == chain_c and rnum == idx_k:
                continue
            if ch_id == chain_t and rnum == idx_d:
                continue
            if r.name == "PRO":
                continue  # Proline has no backbone N-H donor
            n_p = _pos(r, "N")
            if n_p is None:
                continue
            d_min = min((_dist(oe, n_p) for oe in e_oes), default=99.0)
            who = f"{ch_id}{rnum}.{r.name}"
            if ch_id == chain_t and rnum == idx_d + 1:
                d_glu_tag_dp1_N = d_min
            if d_min < d_glu_all_bbNH_min:
                d_glu_all_bbNH_min = d_min
                d_glu_all_bbNH_who = who
            # Unsatisfied check: Tag D+1.N is considered solvent/ligand-facing unless intra-chain bonded
            if not _is_bb_nh_satisfied(rlist, idx0):
                if d_min < d_glu_unsat_bbNH_min:
                    d_glu_unsat_bbNH_min = d_min
                    d_glu_unsat_bbNH_who = who

    # Oxyanion-hole donors pinning OD_far
    n_od1_oxyhole_donors_3p5 = 0
    has_bb_oxyhole_3p5 = False
    bb_oxyhole_who = []
    if k_nz is not None and _dist(k_nz, od_far) <= 3.1:
        n_od1_oxyhole_donors_3p5 += 1
    for ch_id, rlist in ((chain_c, res_a), (chain_t, res_b)):
        for r in rlist:
            rnum = r.seqid.num
            if ch_id == chain_c and rnum in (idx_k, idx_e):
                continue
            if ch_id == chain_t and rnum == idx_d:
                continue
            if r.name == "PRO":
                continue
            n_p = _pos(r, "N")
            if n_p is not None and _dist(n_p, od_far) <= 3.5:
                n_od1_oxyhole_donors_3p5 += 1
                has_bb_oxyhole_3p5 = True
                bb_oxyhole_who.append(f"{ch_id}{rnum}.{r.name}({_dist(n_p, od_far):.2f})")

    # min_steric_C_to_OD_near: closest non-triad carbon to OD_near
    min_steric_C_to_OD_near = 99.0
    min_steric_C_who = ""
    # nC_glu_collar_4p8: non-triad nonpolar carbons within 4.8 A of Glu OE1/OE2
    nC_glu_collar_4p8 = 0
    for ch_id, rlist in ((chain_c, res_a), (chain_t, res_b)):
        for r in rlist:
            rnum = r.seqid.num
            is_triad = (ch_id == chain_c and rnum in (idx_k, idx_e)) or (ch_id == chain_t and rnum == idx_d)
            if is_triad:
                continue
            for a in r:
                if a.element.name != "C":
                    continue
                ap = np.array([a.pos.x, a.pos.y, a.pos.z], dtype=float)
                dc = _dist(ap, od_near)
                if dc < min_steric_C_to_OD_near:
                    min_steric_C_to_OD_near = dc
                    min_steric_C_who = f"{ch_id}{rnum}.{a.name}"
                # Nonpolar carbon collar: exclude carbonyl backbone C (only aliphatic/aromatic C + CA)
                if a.name != "C":
                    if min((_dist(ap, oe) for oe in e_oes), default=99.0) <= 4.8:
                        nC_glu_collar_4p8 += 1

    # Packing density: ca_min8 (Catcher CAs within 8.0 A of triad) & ca_glu6 (Catcher CAs within 6.5 A of Glu CD/OE)
    tri_pts = []
    for p in (k_nz, ecd, d_cg, *(od for _, od in d_ods), *e_oes):
        if p is not None:
            tri_pts.append(p)
    tri_arr = np.asarray(tri_pts, dtype=float)
    glu_pts = [p for p in (ecd, *e_oes) if p is not None]
    glu_arr = np.asarray(glu_pts, dtype=float)

    ca_min8 = 0
    ca_glu6 = 0
    for r in res_a:
        ca_p = _pos(r, "CA")
        if ca_p is None:
            continue
        if float(np.linalg.norm(tri_arr - ca_p, axis=-1).min()) <= 8.0:
            ca_min8 += 1
        if float(np.linalg.norm(glu_arr - ca_p, axis=-1).min()) <= 6.5:
            ca_glu6 += 1

    out: dict[str, Any] = {
        "pdb": str(pdb_path),
        "idx_k": idx_k,
        "idx_e": idx_e,
        "idx_d": idx_d,
        "glu_ss": glu_ss,
        "glu_ss_info": ss_info,
        "d_ecb_asp_cg": round(d_ecb_asp_cg, 3),
        "d_eca_asp_cg": round(d_eca_asp_cg, 3),
        "d_ek_min": round(d_ek_min, 3),
        "d_ed_min": round(d_ed_min, 3),
        "d_glu_unsat_bbNH_min": round(d_glu_unsat_bbNH_min, 3),
        "d_glu_unsat_bbNH_who": d_glu_unsat_bbNH_who,
        "d_glu_all_bbNH_min": round(d_glu_all_bbNH_min, 3),
        "d_glu_all_bbNH_who": d_glu_all_bbNH_who,
        "d_glu_tag_dp1_N": round(d_glu_tag_dp1_N, 3),
        "n_od1_oxyhole_donors_3p5": n_od1_oxyhole_donors_3p5,
        "has_bb_oxyhole_3p5": has_bb_oxyhole_3p5,
        "bb_oxyhole_who": bb_oxyhole_who,
        "asym_od_pin_A": round(asym_od_pin_A, 3),
        "od_near_nm": od_near_nm,
        "od_far_nm": od_far_nm,
        "min_steric_C_to_OD_near": round(min_steric_C_to_OD_near, 3),
        "min_steric_C_who": min_steric_C_who,
        "nC_glu_collar_4p8": nC_glu_collar_4p8,
        "ca_min8": ca_min8,
        "ca_glu6": ca_glu6,
    }

    # Optional explicit anchor distances (e.g., L104_326_w11b_3 ALA84.N & LEU87.CD1/2)
    if ala84_num is not None and ala84_num in map_a:
        a84_n = _pos(map_a[ala84_num], "N")
        if a84_n is not None:
            out[f"d_A{ala84_num}_N_to_Asp_OD_min"] = round(min(_dist(a84_n, od) for _, od in d_ods), 3)
            out[f"d_A{ala84_num}_N_to_Asp_OD1"] = round(_dist(a84_n, d_ods[0][1]), 3)
            if len(d_ods) > 1:
                out[f"d_A{ala84_num}_N_to_Asp_OD2"] = round(_dist(a84_n, d_ods[1][1]), 3)
    if leu87_num is not None and leu87_num in map_a:
        cd_pts = [p for nm in ("CD1", "CD2") if (p := _pos(map_a[leu87_num], nm)) is not None]
        if cd_pts:
            out[f"d_A{leu87_num}_CD_to_Asp_OD_min"] = round(min(_dist(cd, od) for cd in cd_pts for _, od in d_ods), 3)

    return out


def passes_backbone_prefilter(feats: dict[str, Any], cfg: dict[str, Any] | None = None) -> tuple[bool, list[str]]:
    c = dict(PREFILTER_DEFAULTS)
    if cfg:
        c.update(cfg)
    fails: list[str] = []
    if feats["glu_ss"] not in c["glu_ss_allowed"]:
        fails.append(f"glu_ss={feats['glu_ss']}")
    if not (c["d_ecb_asp_cg_min"] <= feats["d_ecb_asp_cg"] <= c["d_ecb_asp_cg_max"]):
        fails.append(f"d_ecb_asp_cg={feats['d_ecb_asp_cg']:.2f}")
    if not (c["d_eca_asp_cg_min"] <= feats["d_eca_asp_cg"] <= c["d_eca_asp_cg_max"]):
        fails.append(f"d_eca_asp_cg={feats['d_eca_asp_cg']:.2f}")
    if feats["d_glu_unsat_bbNH_min"] < c["d_glu_unsat_bbNH_min"]:
        fails.append(f"d_glu_unsat_bbNH_min={feats['d_glu_unsat_bbNH_min']:.2f}({feats['d_glu_unsat_bbNH_who']})")
    if feats["ca_min8"] < c["ca_min8_min"]:
        fails.append(f"ca_min8={feats['ca_min8']}")
    if feats["ca_glu6"] < c["ca_glu6_min"]:
        fails.append(f"ca_glu6={feats['ca_glu6']}")
    return (len(fails) == 0), fails


def track_c_score(feats: dict[str, Any]) -> float:
    """Higher is better: rewards oxyanion-hole donors, asymmetric OD pin, nonpolar collar, packing."""
    return (
        2.0 * float(feats.get("n_od1_oxyhole_donors_3p5", 0))
        + 1.5 * (1.0 if feats.get("has_bb_oxyhole_3p5") else 0.0)
        + 1.0 * float(feats.get("asym_od_pin_A", 0.0))
        + 0.25 * float(feats.get("nC_glu_collar_4p8", 0))
        + 0.15 * float(feats.get("ca_min8", 0))
        + 0.20 * float(feats.get("ca_glu6", 0))
        + 0.50 * min(float(feats.get("d_glu_unsat_bbNH_min", 0.0)), 6.5)
    )


def _dry_test() -> None:
    controls = [
        ("L104_216_M23L_T5V_tL14Q", "<DATA_ROOT>/peptide_tag/runs/t5v_tl14q_stage2_md_2026-12-18/b1_holo_neut_L104_216_M23L_T5V_tL14Q_rep1/b1_holo_neut_L104_216_M23L_T5V_tL14Q_rep1_clean.pdb", 57, 39, 8, True),
        ("L104_326_w11b_3", "<DATA_ROOT>/peptide_tag/runs/wave11b_r1_stage1a_v21_2026-12-20/inputs/L104_326_w11b_3_relaxed_noh.pdb", 81, 59, 8, True),
        ("L108_406_w10d_2", "<DATA_ROOT>/peptide_tag/runs/wave10r_stage2_md_2026-12-20/b1_holo_neut_L108_406_w10d_2_rep1/b1_holo_neut_L108_406_w10d_2_rep1_clean.pdb", 75, 26, 8, False),
        ("L108_211_w10d_6", "<DATA_ROOT>/peptide_tag/runs/l108_211_w10d6_stage2_md_2026-12-18/b1_holo_neut_L108_211_w10d_6_rep1/b1_holo_neut_L108_211_w10d_6_rep1_clean.pdb", 13, 28, 8, False),
    ]
    print("=== Track-C & Backbone Catalytic-Stability Control Dry Test ===")
    scores = {}
    pf_results = {}
    for name, path, ik, ie, id_, expect_pass in controls:
        assert Path(path).is_file(), f"Missing control PDB: {path}"
        extra = {"ala84_num": 84, "leu87_num": 87} if name == "L104_326_w11b_3" else {}
        feats = compute_track_c_features(path, ik, ie, id_, **extra)
        ok, fails = passes_backbone_prefilter(feats)
        sc = track_c_score(feats)
        scores[name] = sc
        pf_results[name] = ok
        status = "PASS" if ok else "FAIL"
        print(f"\n[{name}] strict_prefilter={status} score={sc:.2f} fails={fails}")
        print(json.dumps({k: v for k, v in feats.items() if k != "pdb"}, indent=2))
    top_name = max(scores, key=lambda k: scores[k])
    assert top_name == "L104_326_w11b_3", f"Expected L104_326_w11b_3 #1 by track_c_score, got {top_name} ({scores})"
    assert pf_results["L104_216_M23L_T5V_tL14Q"] is True
    assert pf_results["L108_406_w10d_2"] is False
    assert pf_results["L108_211_w10d_6"] is False
    print(f"\nDRY_TEST_OK: L104_326_w11b_3 ranked #1 by track_c_score ({scores['L104_326_w11b_3']:.2f}); strict prefilter kept untouched (L104_216=PASS, L108_406=FAIL, L108_211=FAIL)!")


if __name__ == "__main__":
    if "--dry-test" in sys.argv:
        _dry_test()
    else:
        print("Import compute_track_c_features / passes_backbone_prefilter / track_c_score, or pass --dry-test.")
