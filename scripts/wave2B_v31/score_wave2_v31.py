#!/usr/bin/env python3
"""Wave-2B v3.1 Recalibrated Scorer & Gate Suite.

Applies Round-5B/5C converged patches over score_wave2_v30.py:
  - tm_cap = 0.38 (instead of 0.45)
  - U-tag (d_NC <= 7.5 A) Goldilocks BSA in [1150, 2200] A^2 and hydBSA in [520, 1050] A^2
  - Removes hardcoded 3 <= n_strands <= 4 and helix_frac >= 0.25 fold-class ban;
    replaces with (helix_frac + sheet_frac >= 0.50), (TM_max < 0.38), and
    ((bb_hbs >= 5 and gatekeepers >= 2) or total_interchain_hbs >= 5).
  - Computes Guard 2 (3-res stem chord) u_host half-space clearance metrics.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for p in (str(WAVE2_V30_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from score_bakeoff_filters import (  # noqa: E402
    THREE_TO_ONE,
    compute_caver_voronoi_exit_radius,
    compute_charge_and_pi,
    detect_catcher_tag_chains,
    extract_chain_sequence_and_ca,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    DEFAULT_CAL_JSON,
    HYDROPHOBIC_LID_AA,
    POLAR_GATEKEEPER_AA,
    TRIAD_FUNC_ATOMS,
    TRIAD_FUNC_MAX_ASA,
    check_loop_cones_and_rigid_clashes,
    compute_bounded_interface_and_apo,
    compute_secondary_structure_summary,
    count_interchain_hbonds,
    evaluate_two_tier_fto,
    score_af3_wave2_v30 as score_af3_wave2_v31,
)


def compute_halfspace_metrics(ca_a: np.ndarray, ca_b: np.ndarray) -> Dict[str, float]:
    """Compute Guard 2 (3-residue stem chord) host half-space tangent-plane clearance metrics."""
    if len(ca_a) < 4 or len(ca_b) < 8:
        return {
            "tag_nc_ca_A": float("nan"),
            "u_dot_exit": float("nan"),
            "halfspace_max_A": float("nan"),
            "com_dot_host": float("nan"),
            "halfspace_pass": False,
        }
    d_nc = float(np.linalg.norm(ca_b[0] - ca_b[-1]))
    v_n = ca_b[0] - ca_b[3]
    v_c = ca_b[-1] - ca_b[-4]
    u_n = v_n / max(1e-8, float(np.linalg.norm(v_n)))
    u_c = v_c / max(1e-8, float(np.linalg.norm(v_c)))
    u_dot = float(np.dot(u_n, u_c))
    u_sum = u_n + u_c
    u_host = u_sum / max(1e-8, float(np.linalg.norm(u_sum)))
    p_base = 0.5 * (ca_b[0] + ca_b[-1])

    proj = (ca_a - p_base[None, :]) @ u_host
    halfspace_max = float(np.max(proj))
    com_a = ca_a.mean(axis=0)
    com_b = ca_b.mean(axis=0)
    v_ab = com_a - com_b
    u_ab = v_ab / max(1e-8, float(np.linalg.norm(v_ab)))
    com_dot = float(np.dot(u_ab, u_host))
    hs_ok = (halfspace_max <= 1.0) and (com_dot <= -0.45) and (u_dot >= 0.45)
    return {
        "tag_nc_ca_A": round(d_nc, 2),
        "u_dot_exit": round(u_dot, 3),
        "halfspace_max_A": round(halfspace_max, 2),
        "com_dot_host": round(com_dot, 3),
        "halfspace_pass": bool(hs_ok),
    }


def score_complex_v31(
    struct_path: Path,
    subtrack: str = "armA_a1_std",
    ref_pdb_dir: Optional[Path] = None,
    sfgfp_pdb: Optional[Path] = None,
    halotag_pdb: Optional[Path] = None,
) -> Dict[str, Any]:
    """Score a Catcher+Tag complex against Round-5B/5C Wave-2B v3.1 calibrated gates."""
    atoms = parse_structure_atoms(struct_path)
    catcher_cid, tag_cid = detect_catcher_tag_chains(atoms)
    seq_a, ca_a, res_a = extract_chain_sequence_and_ca(atoms, catcher_cid)
    seq_b, ca_b, res_b = extract_chain_sequence_and_ca(atoms, tag_cid) if tag_cid else ("", np.zeros((0, 3)), [])
    n_a = len(seq_a)
    is_t2 = ("t2_" in subtrack) or ("armc" in subtrack.lower()) or ("track2" in subtrack.lower())
    is_natural_ctrl = (
        "ctrl" in subtrack
        or "4mli" in struct_path.stem.lower()
        or "dog" in struct_path.stem.lower()
        or "9n2x" in struct_path.stem.lower()
    )

    iface = compute_bounded_interface_and_apo(atoms, catcher_cid, tag_cid)
    c_atoms = iface.get("c_atoms") or [a for a in atoms if a["chain"] == catcher_cid and not a["is_het"]]
    t_atoms = iface.get("t_atoms") or [a for a in atoms if tag_cid and a["chain"] == tag_cid and not a["is_het"]]

    ss = compute_secondary_structure_summary(atoms, catcher_cid)
    hbs = count_interchain_hbonds(atoms, catcher_cid, tag_cid)
    hs = compute_halfspace_metrics(ca_a, ca_b)

    # Triad detection
    lys_nz = [a for a in atoms if not a["is_het"] and a["resname"] == "LYS" and a["atom"] == "NZ"]
    asx_cg = [a for a in atoms if not a["is_het"] and a["resname"] in ("ASP", "ASN") and a["atom"] == "CG"]
    glu_oes = [a for a in c_atoms if a["resname"] in ("GLU", "ASP") and a["atom"] in ("OE1", "OE2", "OD1", "OD2")]
    triad_found = False
    triad_center = np.zeros(3, dtype=np.float64)
    leaving_xyz = np.zeros(3, dtype=np.float64)
    leaving_res_key: Optional[Tuple[str, int]] = None
    triad_c_rnums: set[int] = set()
    best_d = 9.9
    nz_pt, cg_pt = np.zeros(3), np.zeros(3)
    tag_cat_rnum: Optional[int] = None
    for l_a in lys_nz:
        for d_a in asx_cg:
            if l_a["chain"] == d_a["chain"]:
                continue
            dp = float(np.linalg.norm(l_a["xyz"] - d_a["xyz"]))
            if dp >= 5.5 or dp >= best_d:
                continue
            g_hit = [
                g for g in glu_oes
                if int(g["resseq"]) != int(l_a["resseq"]) and int(g["resseq"]) != int(d_a["resseq"])
                and float(np.linalg.norm(g["xyz"] - l_a["xyz"])) <= 5.5
                and float(np.linalg.norm(g["xyz"] - d_a["xyz"])) <= 5.5
            ]
            if not g_hit:
                continue
            best_d = dp
            triad_found = True
            nz_pt, cg_pt = np.asarray(l_a["xyz"]), np.asarray(d_a["xyz"])
            triad_center = 0.5 * (nz_pt + cg_pt)
            triad_c_rnums = {int(g_hit[0]["resseq"])}
            if l_a["chain"] == catcher_cid:
                triad_c_rnums.add(int(l_a["resseq"]))
            if d_a["chain"] == catcher_cid:
                triad_c_rnums.add(int(d_a["resseq"]))
            tag_cat_rnum = int(d_a["resseq"]) if d_a["chain"] == tag_cid else int(l_a["resseq"])
            ln = "OD2" if d_a["resname"] == "ASP" else "ND2"
            lm = [x["xyz"] for x in atoms if x["chain"] == d_a["chain"] and int(x["resseq"]) == int(d_a["resseq"]) and x["atom"] == ln]
            if lm:
                leaving_xyz = np.asarray(lm[0], dtype=np.float64)
                leaving_res_key = (str(d_a["chain"]), int(d_a["resseq"]))

    rasa_apo_triad = 0.0
    rasa_holo_triad = 1.0
    if triad_c_rnums and "sa_c_apo" in iface and "sa_c_holo" in iface:
        sa_apo_vec = iface["sa_c_apo"]
        sa_holo_vec = iface["sa_c_holo"]
        func_apo: Dict[int, float] = {}
        func_holo: Dict[int, float] = {}
        triad_rname: Dict[int, str] = {}
        for idx_a, a in enumerate(c_atoms):
            rn = int(a["resseq"])
            if rn not in triad_c_rnums:
                continue
            r3 = str(a["resname"]).strip().upper()
            if str(a["atom"]).strip().upper() in TRIAD_FUNC_ATOMS.get(r3, set()):
                triad_rname[rn] = r3
                func_apo[rn] = func_apo.get(rn, 0.0) + float(sa_apo_vec[idx_a])
                func_holo[rn] = func_holo.get(rn, 0.0) + float(sa_holo_vec[idx_a])
        if triad_rname:
            rasa_apo_triad = min(
                func_apo.get(rn, 0.0) / TRIAD_FUNC_MAX_ASA.get(triad_rname[rn], 95.0)
                for rn in triad_rname
            )
            rasa_holo_triad = max(
                func_holo.get(rn, 0.0) / TRIAD_FUNC_MAX_ASA.get(triad_rname[rn], 95.0)
                for rn in triad_rname
            )

    lid_count = 0
    if triad_found and t_atoms:
        by_tb: Dict[int, list] = {}
        by_tb_aa: Dict[int, str] = {}
        for a in t_atoms:
            rn = int(a["resseq"])
            if rn == tag_cat_rnum:
                continue
            by_tb_aa[rn] = THREE_TO_ONE.get(str(a["resname"]), "G")
            if str(a["atom"]) not in ("N", "CA", "C", "O"):
                by_tb.setdefault(rn, []).append(np.asarray(a["xyz"], dtype=np.float64))
        for rn, pts in by_tb.items():
            if by_tb_aa.get(rn, "G") not in HYDROPHOBIC_LID_AA:
                continue
            arr = np.asarray(pts, dtype=np.float64)
            d_axis = min(
                float(np.linalg.norm(arr - nz_pt, axis=-1).min()),
                float(np.linalg.norm(arr - cg_pt, axis=-1).min()),
            )
            if d_axis <= 4.5:
                lid_count += 1

    eps280 = 5500 * seq_a.count("W") + 1490 * seq_a.count("Y")
    q74, pi_val = compute_charge_and_pi(seq_a)
    q_per_res = q74 / max(1, n_a)
    cys_a = seq_a.count("C")
    nglycan_a = bool(re.search(r"N[^P][STC]", seq_a))

    t_coords = np.asarray([a["xyz"] for a in t_atoms], dtype=np.float64) if t_atoms else np.zeros((0, 3))
    gatekeepers = 0
    for rn, aa1 in zip(res_a, seq_a):
        if aa1 in POLAR_GATEKEEPER_AA and iface["rasa_apo"].get(rn, 0.0) >= 0.40:
            rpts = np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
            if len(t_coords) and float(np.linalg.norm(rpts[:, None, :] - t_coords[None, :, :], axis=-1).min()) <= 6.0:
                gatekeepers += 1

    tag_com = ca_b.mean(axis=0) if len(ca_b) else triad_center
    cat_com = ca_a.mean(axis=0) if len(ca_a) else triad_center
    terms = []
    for term, pt in (("C", ca_a[-1]), ("N", ca_a[0])):
        de = float(np.linalg.norm(pt - triad_center))
        v1 = tag_com - cat_com
        v2 = pt - cat_com
        cos_t = float(np.dot(v1, v2) / max(1e-8, float(np.linalg.norm(v1) * np.linalg.norm(v2))))
        ang = math.degrees(math.acos(max(-1.0, min(1.0, cos_t))))
        terms.append((term, pt, de, ang))
    terms.sort(key=lambda t: (21.0 <= t[2] <= 28.0, t[3]), reverse=True)
    best_term, cargo_ca, d_exit, theta_backside = terms[0]

    cone_res = check_loop_cones_and_rigid_clashes(
        c_atoms, t_atoms, triad_center, cargo_ca, sfgfp_pdb=sfgfp_pdb, halotag_pdb=halotag_pdb
    )
    caver_res = (
        compute_caver_voronoi_exit_radius(atoms, leaving_xyz, leaving_res_key=leaving_res_key)
        if triad_found and np.linalg.norm(leaving_xyz) > 1e-3
        else {"exit_r_min_A": 0.0, "exit_cavity_vol_A3": 0.0, "exit_pore_pass": False}
    )

    # Wave-2B v3.1 Recalibration: tm_cap = 0.38
    tm_cap = 0.38
    cat_tag_idx0 = res_b.index(tag_cat_rnum) if (tag_cat_rnum is not None and tag_cat_rnum in res_b) else None
    fto = evaluate_two_tier_fto(seq_a, ca_a, seq_b, ref_pdb_dir=ref_pdb_dir, tm_cap=tm_cap, cat_tag_idx0=cat_tag_idx0)

    # Wave-2B v3.1 Recalibration: U-tag BSA [1150, 2200] / hydBSA [520, 1050]
    is_utag = math.isfinite(hs["tag_nc_ca_A"]) and hs["tag_nc_ca_A"] <= 7.5
    bsa_lo, bsa_hi = (1150.0, 2200.0) if is_utag else (1400.0, 2350.0)
    hyd_lo, hyd_hi = (520.0, 1050.0) if is_utag else (650.0, 1100.0)

    hb_ok = (hbs["total_interchain_hbs"] >= 5) if is_t2 else (
        ((hbs["bb_hbs"] >= 5 and gatekeepers >= 2)) or (hbs["total_interchain_hbs"] >= 5)
    )
    core_np_req = 10 if n_a <= 95 else 12
    iface_pass = bool(
        bsa_lo <= iface["bsa_total_A2"] <= bsa_hi
        and hyd_lo <= iface["hyd_bsa_A2"] <= hyd_hi
        and iface["d_hyd_sasa_catcher_A2"] <= 500.0
        and iface["d_hyd_sasa_tag_A2"] >= 0.50 * iface["hyd_bsa_A2"]
        and 0.38 <= iface["tag_burial"] <= 0.65
        and hb_ok
        and triad_found
        and rasa_holo_triad <= 0.08
        and lid_count >= 1
    )

    # Wave-2B v3.1: Remove 3 <= n_strands <= 4 and helix_frac >= 0.25 ban; enforce helix+sheet >= 0.50 & TM_max < 0.38
    ss_total = float(ss["helix_frac"]) + float(ss["sheet_frac"])
    sol_fold_pass = bool(
        cys_a == 0
        and not nglycan_a
        and eps280 >= 5500
        and 3.8 <= pi_val <= 5.5
        and -0.12 <= q_per_res <= -0.04
        and iface["max_apo_hyd_patch_A2"] <= 400.0
        and iface["apo_hyd_sasa_per_res_A2"] <= 16.0
        and iface["core_np_total"] >= core_np_req
        and iface["core_np_percolating"] >= 8
        and ss_total >= 0.50
        and (True if is_natural_ctrl else fto["catcher_max_sym_tm"] < tm_cap)
    )
    sol_soft_pref = bool(4.0 <= pi_val <= 5.3 and -0.11 <= q_per_res <= -0.06)
    geom_pass = bool(
        cone_res["loop_steric_pass"]
        and theta_backside >= 110.0
        and 19.0 <= d_exit <= 30.0
        and float(caver_res["exit_r_min_A"]) >= 1.25
        and hs["halfspace_pass"]
    )

    return {
        "file": str(struct_path),
        "subtrack": subtrack,
        "catcher_len": n_a,
        "tag_len": len(seq_b),
        "triad_found": triad_found,
        "d_ka_design_A": round(best_d, 3) if triad_found else 9.9,
        "bsa_total_A2": iface["bsa_total_A2"],
        "hyd_bsa_A2": iface["hyd_bsa_A2"],
        "d_hyd_sasa_catcher_A2": iface["d_hyd_sasa_catcher_A2"],
        "d_hyd_sasa_tag_A2": iface["d_hyd_sasa_tag_A2"],
        "tag_burial": iface["tag_burial"],
        "bb_hbs": hbs["bb_hbs"],
        "total_interchain_hbs": hbs["total_interchain_hbs"],
        "rasa_apo_triad": round(rasa_apo_triad, 3),
        "rasa_holo_triad": round(rasa_holo_triad, 3),
        "tag_lid_count": lid_count,
        "helix_frac": ss["helix_frac"],
        "sheet_frac": ss["sheet_frac"],
        "ss_total_frac": round(ss_total, 3),
        "n_helices": ss["n_helices"],
        "n_strands": ss["n_strands"],
        "max_apo_hyd_patch_A2": iface["max_apo_hyd_patch_A2"],
        "apo_hyd_sasa_per_res_A2": iface["apo_hyd_sasa_per_res_A2"],
        "core_np_total": iface["core_np_total"],
        "core_np_percolating": iface["core_np_percolating"],
        "beta_edge_gatekeepers": gatekeepers,
        "eps280": eps280,
        "pI": round(pi_val, 2),
        "q74_per_res": round(q_per_res, 4),
        "cys_catcher": cys_a,
        "nglycan_catcher": nglycan_a,
        "best_cargo_term": best_term,
        "d_exit_A": round(d_exit, 2),
        "theta_backside_deg": round(theta_backside, 1),
        **hs,
        **cone_res,
        **caver_res,
        **fto,
        "iface_pass": iface_pass,
        "sol_fold_pass": sol_fold_pass,
        "sol_soft_pref": sol_soft_pref,
        "geom_pass": geom_pass,
        "PASS_ALL": bool(iface_pass and sol_fold_pass and geom_pass and (True if is_natural_ctrl else fto["fto_pass"])),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--subtrack", default="armA_a1_std")
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--ref-pdb-dir", type=Path, default=None)
    parser.add_argument("--sfgfp-pdb", type=Path, default=None)
    parser.add_argument("--halotag-pdb", type=Path, default=None)
    args = parser.parse_args()

    files = [args.input] if args.input.is_file() else sorted(list(args.input.glob("*.pdb")) + list(args.input.glob("*.cif")))
    rows = [
        score_complex_v31(f, subtrack=args.subtrack, ref_pdb_dir=args.ref_pdb_dir, sfgfp_pdb=args.sfgfp_pdb, halotag_pdb=args.halotag_pdb)
        for f in files
    ]
    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if rows:
        keys = list(rows[0].keys())
        lines = ["\t".join(keys)] + ["\t".join(str(r[k]) for k in keys) for r in rows]
        args.out_tsv.write_text("\n".join(lines) + "\n")
    args.out_tsv.with_suffix(".json").write_text(json.dumps(rows, indent=2) + "\n")
    print(f"Scored {len(rows)} structures -> {sum(1 for r in rows if r['PASS_ALL'])}/{len(rows)} PASS_ALL -> {args.out_tsv}")


if __name__ == "__main__":
    main()
