#!/usr/bin/env python3
"""Wave-4B Step 0: Extract crystal 2B3P Type I'/II' beta-hairpins, graft outward +Face-A onto intact 2B3P (251 aa), and verify preflight."""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OPENMM_CPU_THREADS", "4")

import numpy as np
from scipy.optimize import minimize

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR), str(WAVE4_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import ONE_TO_THREE, THREE_TO_ONE, _norm, _rodrigues, build_peptide_backbone, nerf_place  # noqa: E402
from build_wave4_sfgfp_targets import (  # noqa: E402
    _load_2b3p_intact_sfgfp,
    _place_sidechain_with_bb,
    _save_chain_pdb,
    compute_gravy,
    compute_tag_sc_charge_74,
    relax_loop_with_openmm,
)
from common_wave4b import DEFAULT_2B3P_PDB, REFERENCE_HAIRPINS_16, WAVE4B_CANDIDATES, count_kabsch_sander_beta_e  # noqa: E402
from score_bakeoff_filters import KD_HYDRO, check_tag_hygiene, needleman_wunsch_identity  # noqa: E402
from score_wave2_v30 import evaluate_two_tier_fto  # noqa: E402


def _extract_crystal_hairpin_bb(
    pdb_2b3p: Path,
    span_1: Tuple[int, int],
    face_a_idx0: Sequence[int],
) -> Tuple[List[Dict[str, np.ndarray]], np.ndarray]:
    """Extract crystal [N,CA,C,O] from 2B3P chain A and orient +n_sheet strictly along +Face A."""
    lo, hi = span_1
    res_map: Dict[int, Dict[str, np.ndarray]] = {}
    for line in pdb_2b3p.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        if (line[21].strip() or "A") != "A" or line[16] not in (" ", "A"):
            continue
        rn = int(line[22:26])
        if lo <= rn <= hi:
            an = line[12:16].strip()
            if an in ("N", "CA", "C", "O", "CB"):
                res_map.setdefault(rn, {})[an] = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64
                )
    expected = list(range(lo, hi + 1))
    assert len(expected) == 16 and all(r in res_map for r in expected), f"Missing crystal span {span_1} in {pdb_2b3p}"
    bbs = [{k: res_map[r][k].copy() for k in ("N", "CA", "C", "O")} for r in expected]

    # +n_sheet = normalize(cross(CA_6 - CA_1, CA_16 - CA_1)), flipped so all +Face-A CB-CA dots > 0
    n_sheet = _norm(np.cross(bbs[5]["CA"] - bbs[0]["CA"], bbs[15]["CA"] - bbs[0]["CA"]))
    dots = []
    for idx0 in face_a_idx0:
        r = expected[idx0]
        cb = res_map[r].get("CB")
        if cb is None:
            cb = nerf_place(bbs[idx0]["C"], bbs[idx0]["N"], bbs[idx0]["CA"], 1.522, 110.5, -122.7)
        dots.append(float(np.dot(cb - bbs[idx0]["CA"], n_sheet)))
    if np.mean(dots) < 0:
        n_sheet = -n_sheet
        dots = [-d for d in dots]
    assert all(d > 0.0 for d in dots), f"Crystal {span_1} +Face-A parity broken: {dots}"
    return bbs, n_sheet


def _compute_placed_face_a_normal(
    tag_bb: List[Dict[str, np.ndarray]],
    face_a_idx0: Sequence[int],
) -> np.ndarray:
    n_sheet = _norm(np.cross(tag_bb[5]["CA"] - tag_bb[0]["CA"], tag_bb[15]["CA"] - tag_bb[0]["CA"]))
    dots = []
    for idx0 in face_a_idx0:
        cb = nerf_place(tag_bb[idx0]["C"], tag_bb[idx0]["N"], tag_bb[idx0]["CA"], 1.522, 110.5, -122.7)
        dots.append(float(np.dot(cb - tag_bb[idx0]["CA"], n_sheet)))
    if np.mean(dots) < 0:
        n_sheet = -n_sheet
        dots = [-d for d in dots]
    assert all(d > 0.0 for d in dots), f"Placed +Face-A parity broken: {dots}"
    return n_sheet


def _count_intra_tag_bb_hbs(tag_res: List[Tuple[str, Dict[str, np.ndarray]]]) -> int:
    cnt = 0
    n = len(tag_res)
    for i in range(n):
        d1 = tag_res[i][1]
        for j in range(i + 3, n):
            d2 = tag_res[j][1]
            if {"N", "O"}.issubset(d1) and {"N", "O"}.issubset(d2):
                if float(np.linalg.norm(d1["N"] - d2["O"])) <= 3.5:
                    cnt += 1
                if float(np.linalg.norm(d1["O"] - d2["N"])) <= 3.5:
                    cnt += 1
    return cnt


def _graft_crystal_hairpin_on_sfgfp(
    sfgfp_res: List[Tuple[int, str, Dict[str, np.ndarray]]],
    canon_bb: List[Dict[str, np.ndarray]],
    canon_n_sheet: np.ndarray,
    tag_seq: str,
    face_a_idx0: Sequence[int],
    linker_l: str = "GS",
    linker_r: str = "SG",
) -> Tuple[List[Tuple[str, Dict[str, np.ndarray]]], Dict[str, Any]]:
    """Mount 2-aa GS + crystal 16-aa Tag + 2-aa SG radially onto intact 2B3P (total 251 aa) with outward +Face-A."""
    idx_172 = next(i for i, (rn, _, _) in enumerate(sfgfp_res) if rn == 172)
    idx_173 = next(i for i, (rn, _, _) in enumerate(sfgfp_res) if rn == 173)
    host_l = sfgfp_res[: idx_172 + 1]
    host_r = sfgfp_res[idx_173:]

    host_ca = np.asarray([d["CA"] for _, _, d in sfgfp_res], dtype=np.float64)
    com_sfgfp = host_ca.mean(axis=0)
    ca_172 = sfgfp_res[idx_172][2]["CA"]
    ca_173 = sfgfp_res[idx_173][2]["CA"]
    mid_172_173 = 0.5 * (ca_172 + ca_173)
    u_out = _norm(mid_172_173 - com_sfgfp)

    host_heavy = np.asarray([xyz for _, _, d in sfgfp_res for xyz in d.values()], dtype=np.float64)
    host_heavy_excl = np.asarray(
        [xyz for rn, _, d in sfgfp_res if rn not in (172, 173) for xyz in d.values()],
        dtype=np.float64,
    )

    canon_ca = np.asarray([b["CA"] for b in canon_bb], dtype=np.float64)
    mid_idx = len(tag_seq) // 2
    base_ca = 0.5 * (canon_ca[0] + canon_ca[-1])
    apex_ca = 0.5 * (canon_ca[mid_idx - 1] + canon_ca[mid_idx])
    e1 = _norm(apex_ca - base_ca)
    e3 = _norm(canon_n_sheet - float(np.dot(canon_n_sheet, e1)) * e1)
    e2 = _norm(np.cross(e3, e1))
    frame_canon = np.column_stack([e1, e2, e3])

    chord_host = _norm(ca_173 - ca_172)
    t_e1 = u_out
    t_e2 = _norm(chord_host - float(np.dot(chord_host, t_e1)) * t_e1)
    t_e3 = _norm(np.cross(t_e1, t_e2))
    frame_host = np.column_stack([t_e1, t_e2, t_e3])

    r_172 = sfgfp_res[idx_172][2]
    r_173 = sfgfp_res[idx_173][2]

    def _build_full_loop(
        az_deg: float,
        tilt_deg: float,
        base_dist: float,
        psi_172: float,
        phi_l1: float,
        psi_l1: float,
        phi_l2: float,
        psi_l2: float,
        phi_r1: float,
        psi_r1: float,
        phi_r2: float,
        psi_r2: float,
    ) -> Tuple[List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]]]:
        rot_az = _rodrigues(t_e1, math.radians(az_deg))
        rot_tilt = _rodrigues(rot_az @ t_e2, math.radians(tilt_deg))
        rot_mat = rot_tilt @ rot_az @ frame_host @ frame_canon.T
        base_target = mid_172_173 + base_dist * u_out

        tag_bb: List[Dict[str, np.ndarray]] = []
        for bb in canon_bb:
            tag_bb.append({k: (v - base_ca) @ rot_mat.T + base_target for k, v in bb.items()})

        link_l_bb = build_peptide_backbone(
            r_172["N"], r_172["CA"], r_172["C"], psi_172,
            [(phi_l1, psi_l1, 180.0), (phi_l2, psi_l2, 180.0)],
        )
        link_r_bb = build_peptide_backbone(
            tag_bb[-1]["N"], tag_bb[-1]["CA"], tag_bb[-1]["C"], -135.0,
            [(phi_r1, psi_r1, 180.0), (phi_r2, psi_r2, 180.0)],
        )
        return link_l_bb, tag_bb, link_r_bb

    candidates_az: List[Tuple[float, Tuple[List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]]], Dict[str, Any]]] = []

    for az0 in range(0, 360, 15):
        def _obj(p: np.ndarray) -> float:
            tilt_d, bdist, psi172, phl1, psl1, phl2, psl2, phr1, psr1, phr2, psr2 = p
            ll, tb, lr = _build_full_loop(az0, tilt_d, bdist, psi172, phl1, psl1, phl2, psl2, phr1, psr1, phr2, psr2)
            d_l = float(np.linalg.norm(ll[-1]["C"] - tb[0]["N"]))
            d_r = float(np.linalg.norm(lr[-1]["C"] - r_173["N"]))
            d_ca_l = float(np.linalg.norm(ll[-1]["CA"] - tb[0]["CA"]))
            d_ca_r = float(np.linalg.norm(lr[-1]["CA"] - r_173["CA"]))
            loss = 120.0 * ((d_l - 1.33) ** 2 + (d_r - 1.33) ** 2)
            loss += 40.0 * ((d_ca_l - 3.80) ** 2 + (d_ca_r - 3.80) ** 2)
            t_pts = np.asarray([b[a] for b in tb for a in ("N", "CA", "C", "O")], dtype=np.float64)
            d_th = np.linalg.norm(t_pts[:, None, :] - host_heavy[None, :, :], axis=-1).min(axis=1)
            loss += float(np.sum(np.maximum(0.0, 10.0 - d_th) ** 2)) * 55.0
            l_pts = np.asarray([b[a] for b in ll + lr for a in ("N", "CA", "C", "O")], dtype=np.float64)
            d_lh = float(np.linalg.norm(l_pts[:, None, :] - host_heavy_excl[None, :, :], axis=-1).min())
            if d_lh < 2.8:
                loss += 150.0 * (2.8 - d_lh) ** 2
            return loss

        x_init = np.array([0.0, 10.8, 120.0, -70.0, 140.0, -90.0, 140.0, -90.0, 140.0, -70.0, 140.0])
        bnds = [
            (-12.0, 12.0), (9.8, 12.6),
            (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0),
            (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0),
        ]
        res = minimize(_obj, x_init, method="L-BFGS-B", bounds=bnds, options={"maxiter": 100})
        p = res.x
        ll, tb, lr = _build_full_loop(az0, p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10])

        # Hard outward +Face-A azimuthal constraint (Round 9C / Patch 2)
        t_pts_pre = np.asarray([b[a] for b in tb for a in ("N", "CA", "C", "O")], dtype=np.float64)
        d_min_pre = float(np.linalg.norm(t_pts_pre[:, None, :] - host_heavy[None, :, :], axis=-1).min())
        v_fa = _compute_placed_face_a_normal(tb, face_a_idx0)
        cent_tag = np.asarray([b["CA"] for b in tb], dtype=np.float64).mean(axis=0)
        hits_14a = int(np.sum(np.linalg.norm(host_heavy - (cent_tag + 5.0 * v_fa)[None, :], axis=-1) < 14.0))
        dmin8_fa = float(np.linalg.norm(host_heavy - (cent_tag + 8.0 * v_fa)[None, :], axis=-1).min())
        dmin8_fb = float(np.linalg.norm(host_heavy - (cent_tag - 8.0 * v_fa)[None, :], axis=-1).min())
        diff_8 = dmin8_fa - dmin8_fb
        if hits_14a != 0 or diff_8 < 1.65:
            continue

        pose_score = float(res.fun) - 0.5 * min(diff_8, 6.0) - 0.5 * min(d_min_pre, 10.0)
        candidates_az.append((pose_score, (ll, tb, lr), {
            "az0": az0,
            "graft_fun": round(float(res.fun), 4),
            "d_min_pre": round(d_min_pre, 2),
            "hits_14A_faceA": hits_14a,
            "dmin8_faceA": round(dmin8_fa, 2),
            "dmin8_faceB": round(dmin8_fb, 2),
        }))

    assert candidates_az, "No az0 satisfied outward +Face-A orientation constraint!"
    candidates_az.sort(key=lambda x: x[0])
    best_score, best_loop, best_az_diag = candidates_az[0]
    link_l_bb, tag_bb, link_r_bb = best_loop

    full_chain: List[Tuple[str, Dict[str, np.ndarray]]] = []
    for _, r3, d in host_l:
        full_chain.append((r3, dict(d)))
    loop_seq_bb = (
        [(aa1, bb) for aa1, bb in zip(linker_l, link_l_bb)]
        + [(aa1, bb) for aa1, bb in zip(tag_seq, tag_bb)]
        + [(aa1, bb) for aa1, bb in zip(linker_r, link_r_bb)]
    )
    existing_bb = np.asarray([b[a] for _, b in loop_seq_bb for a in ("N", "CA", "C", "O")], dtype=np.float64)
    for aa1, bb in loop_seq_bb:
        if aa1 == "G":
            full_chain.append(("GLY", {"N": bb["N"], "CA": bb["CA"], "C": bb["C"], "O": bb["O"]}))
        else:
            best_d, best_sc = -1.0, None
            for c1 in (-65.0, 180.0, 65.0):
                cand = _place_sidechain_with_bb(bb, aa1, chi1=c1)
                sc_pts = [v for k, v in cand.items() if k not in ("N", "CA", "C", "O", "CB")]
                if not sc_pts:
                    best_sc = cand
                    break
                d_m = float(np.linalg.norm(np.asarray(sc_pts)[:, None, :] - existing_bb[None, :, :], axis=-1).min())
                if d_m > best_d:
                    best_d, best_sc = d_m, cand
            full_chain.append((ONE_TO_THREE[aa1], best_sc))
    for _, r3, d in host_r:
        full_chain.append((r3, dict(d)))

    n_hl = len(host_l)
    n_ll = len(linker_l)
    n_tag = len(tag_seq)
    n_lr = len(linker_r)
    tag_start_1 = n_hl + n_ll + 1
    tag_end_1 = tag_start_1 + n_tag - 1
    host_indices_1 = list(range(1, n_hl + 1)) + list(range(n_hl + n_ll + n_tag + n_lr + 1, len(full_chain) + 1))
    linker_indices_1 = list(range(n_hl + 1, n_hl + n_ll + 1)) + list(range(tag_end_1 + 1, tag_end_1 + n_lr + 1))

    info = {
        "host_indices_1": host_indices_1,
        "linker_indices_1": linker_indices_1,
        "tag_indices_1": list(range(tag_start_1, tag_end_1 + 1)),
        "u_out": u_out.tolist(),
        "mid_172_173": mid_172_173.tolist(),
        "com_sfgfp": com_sfgfp.tolist(),
        "graft_opt_loss": round(best_score, 4),
        "az_diag": best_az_diag,
    }
    return full_chain, info


def run_wave4b_preflight_checks(
    chain_res: List[Tuple[str, Dict[str, np.ndarray]]],
    info: Dict[str, Any],
    apical_rel_idx0: Sequence[int],
    face_a_idx0: Sequence[int],
    tmp_tag_pdb: Path,
) -> Dict[str, Any]:
    """Enforce all Step-0 crystal template assertions on the relaxed 251-aa target."""
    host_set = set(info["host_indices_1"])
    tag_idx = info["tag_indices_1"]
    apical_set = {tag_idx[i] for i in apical_rel_idx0}

    all_atoms: List[Tuple[int, str, np.ndarray]] = []
    for r1, (_, ad) in enumerate(chain_res, 1):
        for aname, xyz in ad.items():
            all_atoms.append((r1, aname, np.asarray(xyz, dtype=np.float64)))
    clashes: List[str] = []
    for i in range(len(all_atoms)):
        r1, a1, p1 = all_atoms[i]
        for j in range(i + 1, len(all_atoms)):
            r2, a2, p2 = all_atoms[j]
            if r1 == r2:
                continue
            if abs(r1 - r2) == 1 and {a1, a2} <= {"N", "CA", "C", "O", "CB"}:
                continue
            d = float(np.linalg.norm(p1 - p2))
            if d < 2.40:
                clashes.append(f"{r1}.{a1}-{r2}.{a2}={d:.2f}")

    r_n = chain_res[tag_idx[0] - 1][1]
    r_c = chain_res[tag_idx[-1] - 1][1]
    d_nc = float(np.linalg.norm(r_n["N"] - r_c["C"]))
    d_ca_nc = float(np.linalg.norm(r_n["CA"] - r_c["CA"]))

    u_out = np.asarray(info["u_out"], dtype=np.float64)
    mid_i = len(tag_idx) // 2
    base_pt = 0.5 * (r_n["CA"] + r_c["CA"])
    apex_pt = 0.5 * (chain_res[tag_idx[mid_i - 1] - 1][1]["CA"] + chain_res[tag_idx[mid_i] - 1][1]["CA"])
    u_hairpin = _norm(apex_pt - base_pt)
    axis_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u_hairpin, u_out))))))

    host_pts = np.asarray([xyz for r1 in host_set for xyz in chain_res[r1 - 1][1].values()], dtype=np.float64)
    tag_pts = np.asarray([xyz for r1 in tag_idx for xyz in chain_res[r1 - 1][1].values()], dtype=np.float64)
    apical_pts = np.asarray([xyz for r1 in apical_set for xyz in chain_res[r1 - 1][1].values()], dtype=np.float64)
    d_min_tag_host = float(np.linalg.norm(tag_pts[:, None, :] - host_pts[None, :, :], axis=-1).min())
    d_min_apical_host = float(np.linalg.norm(apical_pts[:, None, :] - host_pts[None, :, :], axis=-1).min())

    tag_res = [chain_res[r1 - 1] for r1 in tag_idx]
    tag_bb = [{k: ad[k] for k in ("N", "CA", "C", "O")} for _, ad in tag_res]
    v_fa = _compute_placed_face_a_normal(tag_bb, face_a_idx0)
    cent_tag = np.asarray([b["CA"] for b in tag_bb], dtype=np.float64).mean(axis=0)
    hits_14a = int(np.sum(np.linalg.norm(host_pts - (cent_tag + 5.0 * v_fa)[None, :], axis=-1) < 14.0))
    dmin8_fa = float(np.linalg.norm(host_pts - (cent_tag + 8.0 * v_fa)[None, :], axis=-1).min())
    dmin8_fb = float(np.linalg.norm(host_pts - (cent_tag - 8.0 * v_fa)[None, :], axis=-1).min())

    intra_hbs = _count_intra_tag_bb_hbs(tag_res)
    _save_chain_pdb(tag_res, tmp_tag_pdb)
    dssp_e_count, dssp_ss_str, _ = count_kabsch_sander_beta_e([ad for _, ad in tag_res])

    assert not clashes, f"Input-PDB clashes < 2.4 A: {clashes[:5]}"
    assert d_nc <= 5.0, f"d_NC={d_nc:.2f} > 5.0 A"
    assert axis_deg <= 15.0, f"Hairpin axis tilt={axis_deg:.2f} > 15 deg"
    assert d_min_tag_host >= 5.5, f"d_min(Tag, sfGFP)={d_min_tag_host:.2f} < 5.5 A"
    assert d_min_apical_host >= 12.0, f"d_min(Apical, sfGFP)={d_min_apical_host:.2f} < 12.0 A"
    assert intra_hbs >= 7, f"intra_tag_bb_hbs={intra_hbs} < 7"
    assert dssp_e_count >= 12, f"dssp_E_count={dssp_e_count} < 12"
    assert hits_14a == 0, f"hits_14A(+FaceA)={hits_14a} != 0"
    assert dmin8_fa >= dmin8_fb + 1.5, f"dmin8(+FA)={dmin8_fa:.2f} < dmin8(-FA)+1.5={dmin8_fb + 1.5:.2f}"

    return {
        "clashes_lt2p4": 0,
        "d_nc_A": round(d_nc, 3),
        "d_ca_nc_A": round(d_ca_nc, 3),
        "axis_tilt_deg": round(axis_deg, 2),
        "d_min_tag_sfgfp_A": round(d_min_tag_host, 2),
        "d_min_apical_sfgfp_A": round(d_min_apical_host, 2),
        "intra_tag_bb_hbs": intra_hbs,
        "dssp_E_count": dssp_e_count,
        "hits_14A_faceA": hits_14a,
        "dmin8_faceA_A": round(dmin8_fa, 2),
        "dmin8_faceB_A": round(dmin8_fb, 2),
        "dmin8_diff_A": round(dmin8_fa - dmin8_fb, 2),
    }


def build_wave4b_targets(
    out_dir: Path,
    pdb_2b3p: Path = DEFAULT_2B3P_PDB,
    use_openmm_relax: bool = True,
) -> List[Dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    sfgfp_res, _ = _load_2b3p_intact_sfgfp(pdb_2b3p)
    assert len(sfgfp_res) == 231, f"Expected 231-aa 2B3P intact sfGFP, got {len(sfgfp_res)}"

    manifest: List[Dict[str, Any]] = []
    for tmpl in WAVE4B_CANDIDATES:
        tid = tmpl["template_id"]
        seq = tmpl["seq"]

        # Programmatic FTO + sequence hygiene assertions (Override 4)
        hyg = check_tag_hygiene(seq, "track1b")
        assert hyg["tag_hygiene_pass"] is True, f"{tid} hygiene failed: {hyg}"
        assert all(aa not in seq for aa in ("K", "C", "W", "P")), f"{tid} contains banned K/C/W/P: {seq}"
        assert seq.count("Y") + seq.count("F") <= 2, f"{tid} Y+F > 2"
        q_int = seq.count("R") - seq.count("D") - seq.count("E")
        assert q_int in (0, 1), f"{tid} q_int={q_int} not in [0, +1]"
        fto = evaluate_two_tier_fto("A" * 96, np.zeros((96, 3)), seq, ref_pdb_dir=None)
        assert fto["tag_fto_pass"] is True, f"{tid} failed tag_fto_pass: {fto}"
        ref_ids = {k: round(needleman_wunsch_identity(seq, v), 4) for k, v in REFERENCE_HAIRPINS_16.items()}
        assert max(ref_ids.values()) < 0.25, f"{tid} ref hairpin seqID >= 0.25: {ref_ids}"

        canon_bb, canon_n_sheet = _extract_crystal_hairpin_bb(pdb_2b3p, tuple(tmpl["backbone_span"]), tmpl["face_a_idx0"])
        chain_res, info = _graft_crystal_hairpin_on_sfgfp(
            sfgfp_res, canon_bb, canon_n_sheet, seq, tmpl["face_a_idx0"], linker_l="GS", linker_r="SG"
        )
        assert len(chain_res) == 251, f"Expected 251 aa grafted 2B3P, got {len(chain_res)}"
        assert info["tag_indices_1"] == list(range(174, 190)), f"Unexpected tag indices: {info['tag_indices_1']}"

        raw_pdb = out_dir / f"sfgfp_{tid}_raw.pdb"
        if use_openmm_relax:
            chain_res = relax_loop_with_openmm(chain_res, info, raw_pdb)
        for p in (raw_pdb, raw_pdb.with_suffix(".cif")):
            if p.exists():
                p.unlink()

        free_tag_pdb = out_dir / f"free_tag_{tid}.pdb"
        preflight = run_wave4b_preflight_checks(
            chain_res,
            info,
            apical_rel_idx0=tmpl["hotspot_rel_idx0"],
            face_a_idx0=tmpl["face_a_idx0"],
            tmp_tag_pdb=free_tag_pdb,
        )
        out_pdb = out_dir / f"sfgfp_{tid}.pdb"
        _save_chain_pdb(chain_res, out_pdb)

        tag_idx = info["tag_indices_1"]
        hotspots_1 = [tag_idx[i] for i in tmpl["hotspot_rel_idx0"]]
        assert hotspots_1 == [177, 179, 184, 186], f"Expected [177,179,184,186], got {hotspots_1}"

        entry = {
            "template_id": tid,
            "tag_seq": seq,
            "backbone_span_2b3p": list(tmpl["backbone_span"]),
            "turn_type": tmpl["turn_type"],
            "turn_idx0": tmpl["turn_idx0"],
            "face_a_idx0": tmpl["face_a_idx0"],
            "face_b_idx0": tmpl["face_b_idx0"],
            "s1_indices_1": [tag_idx[i] for i in tmpl["s1_rel_idx0"]],
            "s2_indices_1": [tag_idx[i] for i in tmpl["s2_rel_idx0"]],
            "pdb_path": str(out_pdb),
            "cif_path": str(out_pdb.with_suffix(".cif")),
            "free_tag_pdb": str(free_tag_pdb),
            "total_len": len(chain_res),
            "host_indices_1": info["host_indices_1"],
            "linker_indices_1": info["linker_indices_1"],
            "tag_indices_1": tag_idx,
            "apical_hotspots_1": hotspots_1,
            "u_out": info["u_out"],
            "hygiene": hyg,
            "tag_fto": {
                "tag_max_win10_id": fto["tag_max_win10_id"],
                "tag_max_sw_blosum62": fto["tag_max_sw_blosum62"],
                "tag_max_exact_run": fto["tag_max_exact_run"],
                "tag_fto_pass": fto["tag_fto_pass"],
                "q_int": q_int,
                "q74_sc": round(compute_tag_sc_charge_74(seq), 3),
                "gravy": round(compute_gravy(seq), 3),
                "ref_seq_ids": ref_ids,
            },
            "preflight": preflight,
        }
        manifest.append(entry)
        print(f"[Step 0 Build {tid}] len={len(chain_res)} hotspots={hotspots_1} preflight={preflight}", flush=True)

    (out_dir / "targets_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets"))
    ap.add_argument("--pdb-2b3p", type=Path, default=DEFAULT_2B3P_PDB)
    ap.add_argument("--no-openmm", action="store_true")
    args = ap.parse_args()
    build_wave4b_targets(args.out_dir, args.pdb_2b3p, use_openmm_relax=not args.no_openmm)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
