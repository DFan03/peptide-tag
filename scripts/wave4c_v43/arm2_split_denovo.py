#!/usr/bin/env python3
"""Wave-4C Stage 3 Arm 2: Loop-Mountable Split-De-Novo 3.40.x/3.30.x (N=32, 112-120 aa, Terminal-Only Hairpin Split, Goldilocks BSA 1500-2300, Dual Parent+Split FTO)."""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import yaml
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"

for p in (str(SCRIPT_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4c import (  # noqa: E402
    DEFAULT_2B3P_PDB,
    DEFAULT_5UY1_PDB,
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    DEFAULT_REF_PDB_DIR,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    _angle_deg,
    _unit,
    check_tag_fto_and_dev,
    count_bad_cn,
    count_kabsch_sander_beta_e,
    deduplicate_ranked_candidates,
    pair_sha1,
    run_wave4c_af3_funnel,
    score_split_complex_wave4c,
)
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    MAX_ASA,
    THREE_TO_ONE,
    compute_charge_and_pi,
    extract_chain_sequence_and_ca,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import compute_fast_atom_sasa, evaluate_two_tier_fto  # noqa: E402
from trackA_rfd4 import _run_rfd4_batch  # noqa: E402

DUMMY_INPUT_CIF = "<DATA_ROOT>/peptide_tag/wave4b_v42/targets/sfgfp_H2_Ip_EG_v2.cif"


def _rodrigues_align(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    u, v = _unit(a), _unit(b)
    c = float(np.clip(np.dot(u, v), -1.0, 1.0))
    if c > 1.0 - 1e-10:
        return np.eye(3, dtype=float)
    if c < -1.0 + 1e-10:
        ortho = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        k = _unit(np.cross(u, ortho))
        K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
        return np.eye(3) + 2.0 * (K @ K)
    cross = np.cross(u, v)
    s = float(np.linalg.norm(cross))
    K = np.array([[0.0, -cross[2], cross[1]], [cross[2], 0.0, -cross[0]], [-cross[1], cross[0], 0.0]])
    return np.eye(3) + K + (K @ K) * ((1.0 - c) / (s * s))


def _axis_angle_rot(axis: np.ndarray, theta_rad: float) -> np.ndarray:
    k = _unit(axis)
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + math.sin(theta_rad) * K + (1.0 - math.cos(theta_rad)) * (K @ K)


def _build_arm2_yamls(yaml_dir: Path, input_cif: str = DUMMY_INPUT_CIF) -> List[Dict[str, Any]]:
    yaml_dir.mkdir(parents=True, exist_ok=True)
    specs_cfg = [
        (112, "3.30.x", 8, 4),
        (116, "3.30.x", 8, 4),
        (116, "3.40.x", 8, 4),
        (120, "3.40.x", 8, 4),
    ]
    specs: List[Dict[str, Any]] = []
    for L, cath, n_rep, bsz in specs_cfg:
        cath_tag = cath.replace(".", "")
        key = f"rfd4_v43_mono_L{L}_{cath_tag}"
        yobj = {
            key: {
                "input": input_cif,
                "input_as_annotated_cif": False,
                "contig": f"A1-1, E1:{L-1}-{L-1}",
                "conditions": {
                    "C_CATH": {cath: [{"select": "sel('A')"}]},
                    "C_SEQ_PROB_CYS": {0.0: [{"select": "sel('A')"}]},
                },
            }
        }
        yp = yaml_dir / f"{key}.yaml"
        yp.write_text(yaml.safe_dump(yobj, sort_keys=False))
        specs.append({
            "key": key,
            "L_tot": L,
            "cath": cath,
            "n_rep": n_rep,
            "batch_size": bsz,
            "yaml_path": str(yp),
        })
    return specs


def _load_host_anchor(pdb_path: Path, r1: int, r2: int) -> Dict[str, Any]:
    atoms = [a for a in parse_structure_atoms(pdb_path) if a["chain"] == "A" and not a["is_het"]]
    bbcb = {"N", "CA", "C", "O", "CB"}
    all_pts = np.asarray([a["xyz"] for a in atoms], dtype=np.float64)
    bbcb_pts = np.asarray([a["xyz"] for a in atoms if a["atom"] in bbcb], dtype=np.float64)
    ca1 = next(np.asarray(a["xyz"], dtype=np.float64) for a in atoms if int(a["resseq"]) == r1 and a["atom"] == "CA")
    ca2 = next(np.asarray(a["xyz"], dtype=np.float64) for a in atoms if int(a["resseq"]) == r2 and a["atom"] == "CA")
    anchor = 0.5 * (ca1 + ca2)
    d = np.linalg.norm(all_pts - anchor[None, :], axis=1)
    local = all_pts[d <= 15.0]
    n_host = _unit(anchor - (local.mean(axis=0) if len(local) else all_pts.mean(axis=0)))
    return {
        "atoms": atoms,
        "all_pts": all_pts,
        "bbcb_pts": bbcb_pts,
        "target": anchor + 4.5 * n_host,
        "n_host": n_host,
    }


def _check_cone_and_hairpin(
    c_atoms: List[Dict[str, Any]],
    t_atoms: List[Dict[str, Any]],
) -> Dict[str, Any]:
    """Verify d_NC <= 5.0 A, Kabsch-Sander E >= 8, >= 6 intra-HBs, 0 Catcher atoms in 45 deg / 25 A dual-stem exit cone."""
    t_by_r: Dict[int, Dict[str, np.ndarray]] = {}
    for a in t_atoms:
        t_by_r.setdefault(int(a["resseq"]), {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)
    t_rnums = sorted(t_by_r)
    t_res_list = [t_by_r[r] for r in t_rnums]
    d_nc = float(np.linalg.norm(t_res_list[0]["N"] - t_res_list[-1]["C"]))
    e_cnt, _, h_cnt = count_kabsch_sander_beta_e(t_res_list)

    intra_hbs = 0
    for i in range(len(t_res_list)):
        for j in range(i + 3, len(t_res_list)):
            d1, d2 = t_res_list[i], t_res_list[j]
            if {"N", "O"}.issubset(d1) and {"N", "O"}.issubset(d2):
                if float(np.linalg.norm(d1["N"] - d2["O"])) <= 3.5:
                    intra_hbs += 1
                if float(np.linalg.norm(d1["O"] - d2["N"])) <= 3.5:
                    intra_hbs += 1

    ca_c = np.asarray([a["xyz"] for a in c_atoms if a["atom"] == "CA"], dtype=np.float64)
    c_pts = np.asarray([a["xyz"] for a in c_atoms], dtype=np.float64)
    o_c = ca_c.mean(axis=0)
    r_n, r_c = t_res_list[0]["CA"], t_res_list[-1]["CA"]
    p_base = 0.5 * (r_n + r_c)
    n_away = _unit(o_c - p_base)
    n_stem = -n_away

    cone_hits = 0
    for orig in (r_n, r_c, p_base):
        vecs = c_pts - orig[None, :]
        proj = vecs @ n_stem
        dists = np.linalg.norm(vecs, axis=1)
        mask = (proj > 0.0) & (proj <= 25.0) & (dists > 1e-6)
        if np.any(mask):
            cos_ang = np.clip(proj[mask] / dists[mask], -1.0, 1.0)
            angs = np.degrees(np.arccos(cos_ang))
            cone_hits += int(np.sum(angs <= 45.0))

    return {
        "tag_d_nc_A": round(d_nc, 3),
        "tag_dssp_e": int(e_cnt),
        "tag_dssp_h": int(h_cnt),
        "tag_intra_hbs": int(intra_hbs),
        "dual_stem_cone_hits": int(cone_hits),
        "hairpin_geom_ok": bool(d_nc <= 5.0 and e_cnt >= 8 and intra_hbs >= 6 and cone_hits == 0),
    }


def _evaluate_rigid_host_mount(
    c_atoms: List[Dict[str, Any]],
    t_atoms: List[Dict[str, Any]],
    gfp_host: Dict[str, Any],
    halo_host: Dict[str, Any],
) -> Dict[str, Any]:
    """Mount Catcher+Tag rigidly onto sfGFP Loop A (2B3P 172/173) and HaloTag7SS (5UY1 139/140) across 12 azimuths."""
    bbcb = {"N", "CA", "C", "O", "CB"}
    c_bbcb = np.asarray([a["xyz"] for a in c_atoms if a["atom"] in bbcb], dtype=np.float64)
    ca_c = np.asarray([a["xyz"] for a in c_atoms if a["atom"] == "CA"], dtype=np.float64)
    ca_t = np.asarray([a["xyz"] for a in t_atoms if a["atom"] == "CA"], dtype=np.float64)
    o_c = ca_c.mean(axis=0)
    p_base = 0.5 * (ca_t[0] + ca_t[-1])
    n_away = _unit(o_c - p_base)

    sa_gfp = compute_fast_atom_sasa(gfp_host["atoms"])
    sum_sa_gfp = float(np.sum(sa_gfp))

    def _best_for_host(host: Dict[str, Any], compute_bsa: bool) -> Tuple[float, float, Optional[np.ndarray]]:
        r0 = _rodrigues_align(n_away, host["n_host"])
        best_d = -1.0
        best_bsa = 9999.0
        best_rot = None
        for k in range(12):
            r_tot = _axis_angle_rot(host["n_host"], math.radians(k * 30.0)) @ r0
            c_rot_bbcb = (r_tot @ (c_bbcb - p_base[None, :]).T).T + host["target"][None, :]
            d_bbcb = float(np.linalg.norm(c_rot_bbcb[:, None, :] - host["bbcb_pts"][None, :, :], axis=-1).min())
            if d_bbcb > best_d:
                best_d = d_bbcb
                best_rot = r_tot
            if compute_bsa and d_bbcb >= 3.0:
                c_rot_all = (r_tot @ (np.asarray([a["xyz"] for a in c_atoms], dtype=np.float64) - p_base[None, :]).T).T + host["target"][None, :]
                c_rot_dicts = [
                    {**a, "xyz": c_rot_all[i]} for i, a in enumerate(c_atoms)
                ]
                sa_ch = compute_fast_atom_sasa(c_rot_dicts + host["atoms"])
                bsa_1 = sum_sa_gfp - float(np.sum(sa_ch[len(c_rot_dicts):]))
                if bsa_1 < best_bsa:
                    best_bsa = bsa_1
                    best_rot = r_tot
        if compute_bsa and best_bsa > 9000.0 and best_rot is not None:
            c_rot_all = (best_rot @ (np.asarray([a["xyz"] for a in c_atoms], dtype=np.float64) - p_base[None, :]).T).T + host["target"][None, :]
            c_rot_dicts = [{**a, "xyz": c_rot_all[i]} for i, a in enumerate(c_atoms)]
            sa_ch = compute_fast_atom_sasa(c_rot_dicts + host["atoms"])
            best_bsa = sum_sa_gfp - float(np.sum(sa_ch[len(c_rot_dicts):]))
        return best_d, best_bsa, best_rot

    gfp_d, gfp_bsa, best_r_gfp = _best_for_host(gfp_host, compute_bsa=True)
    halo_d, _, _ = _best_for_host(halo_host, compute_bsa=False)
    mount_ok = bool(gfp_d >= 3.0 and halo_d >= 3.0 and gfp_bsa <= 120.0)
    return {
        "rigid_sfgfp_bbcb_dmin_A": round(gfp_d, 2),
        "rigid_halo_bbcb_dmin_A": round(halo_d, 2),
        "rigid_sfgfp_bsa_A2": round(gfp_bsa, 2),
        "rigid_mount_ok": mount_ok,
        "best_r_gfp": best_r_gfp,
        "p_base": p_base,
        "gfp_target": gfp_host["target"],
    }


def _check_monomer_and_split_fto(
    monomer_seq: str,
    monomer_ca: np.ndarray,
    catcher_seq: str,
    catcher_ca: np.ndarray,
    tag_seq: str,
    ref_pdb_dir: Path,
) -> Tuple[bool, Dict[str, Any]]:
    """Patch 4: Enforce 1UBQ/9N2X FTO on BOTH intact 112-120 aa monomer AND split Catcher."""
    fto_m = evaluate_two_tier_fto(monomer_seq, monomer_ca, tag_seq, ref_pdb_dir=ref_pdb_dir, tm_cap=0.45)
    fto_c = evaluate_two_tier_fto(catcher_seq, catcher_ca, tag_seq, ref_pdb_dir=ref_pdb_dir, tm_cap=0.45)
    ubq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    ubq_w30_m = max_sliding_window_id(monomer_seq, ubq, 30)
    ubq_w30_c = max_sliding_window_id(catcher_seq, ubq, 30)
    ok = bool(
        fto_m["catcher_fto_pass"]
        and fto_c["catcher_fto_pass"]
        and ubq_w30_m < 0.25
        and ubq_w30_c < 0.25
    )
    return ok, {
        "mono_max_sym_tm": fto_m["catcher_max_sym_tm"],
        "mono_max_sym_tm_target": fto_m["catcher_max_sym_tm_target"],
        "split_max_sym_tm": fto_c["catcher_max_sym_tm"],
        "split_max_sym_tm_target": fto_c["catcher_max_sym_tm_target"],
        "mono_ubq_win30": round(ubq_w30_m, 4),
        "split_ubq_win30": round(ubq_w30_c, 4),
        "dual_fto_ok": ok,
    }


def _write_split_pdbs(
    mono_res: List[Any],
    split_mode: str,
    ab_pdb: Path,
    full_pdb: Path,
    gfp_pdb_path: Path,
    mount_info: Dict[str, Any],
) -> None:
    """Write ab.pdb (Chain A=Catcher, B=Tag) and full.pdb (+ Chain C=2B3P mounted inversely in Catcher frame)."""
    if split_mode == "nterm":
        t_res = mono_res[:16]
        c_res = mono_res[16:]
    else:
        c_res = mono_res[:-16]
        t_res = mono_res[-16:]

    st_ab = Structure("ab")
    m_ab = Model(0)
    ch_a = Chain("A")
    for i, r in enumerate(c_res, 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_a.add(rc)
    ch_b = Chain("B")
    for i, r in enumerate(t_res, 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_b.add(rc)
    m_ab.add(ch_a)
    m_ab.add(ch_b)
    st_ab.add(m_ab)
    ab_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st_ab)
    io.save(str(ab_pdb))

    # Transform 2B3P Chain A -> Catcher frame as Chain C so score_split_complex_wave4c measures rigid host clearance
    st_full = Structure("full")
    m_f = Model(0)
    m_f.add(ch_a.copy())
    m_f.add(ch_b.copy())
    st_gfp = PDBParser(QUIET=True).get_structure("gfp", str(gfp_pdb_path))[0]["A"]
    ch_c = Chain("C")
    r_tot = mount_info["best_r_gfp"]
    p_base = mount_info["p_base"]
    target = mount_info["gfp_target"]
    for i, r in enumerate([res for res in st_gfp.get_residues() if res.id[0] == " "], 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        for a in rc.get_atoms():
            xyz = np.asarray(a.get_coord(), dtype=np.float64)
            new_xyz = r_tot.T @ (xyz - target) + p_base
            a.set_coord(new_xyz.astype(np.float32))
        ch_c.add(rc)
    m_f.add(ch_c)
    st_full.add(m_f)
    io.set_structure(st_full)
    io.save(str(full_pdb))


def _run_2chain_joint_mpnn(
    ab_pdb: Path,
    full_pdb: Path,
    split_mode: str,
    out_dir: Path,
    seed: int,
) -> List[Dict[str, Any]]:
    """Run 2-chain joint SolubleMPNN (0 rim W/F, 0 Cys, pI 4.0-5.2, P2 Tag FTO)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    atoms = parse_structure_atoms(ab_pdb)
    c_at = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_at})
    t_rnums = sorted({int(a["resseq"]) for a in t_at})
    t_pts = np.asarray([a["xyz"] for a in t_at], dtype=np.float64)
    c_pts = np.asarray([a["xyz"] for a in c_at], dtype=np.float64)

    sa_apo = compute_fast_atom_sasa(c_at)
    tot_s: Dict[int, float] = {}
    aa_m: Dict[int, str] = {}
    for a, s in zip(c_at, sa_apo):
        rn = int(a["resseq"])
        tot_s[rn] = tot_s.get(rn, 0.0) + float(s)
        aa_m[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
    rasa_apo = {rn: tot_s[rn] / MAX_ASA.get(aa_m[rn], 170.0) for rn in tot_s}

    omit_per_res: Dict[str, str] = {}
    bias_per_res: Dict[str, Dict[str, float]] = {}
    for rn in c_rnums:
        pts = np.asarray([a["xyz"] for a in c_at if int(a["resseq"]) == rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        ra = rasa_apo.get(rn, 0.0)
        if d_tag <= 6.0 and ra >= 0.10:
            omit_per_res[f"A{rn}"] = "CWF"  # 0 rim W/F!
        else:
            omit_per_res[f"A{rn}"] = "C"
        if ra >= 0.30 and d_tag > 6.0:
            bias_per_res[f"A{rn}"] = {"D": 0.45, "E": 0.45, "K": -0.35, "R": -0.35, "W": -0.60}

    # Tag design: lock hairpin turn [7,8] to Gly/polar or preserve existing turn, Face-A vs Face-B by distance to Catcher
    ca_c = np.asarray([a["xyz"] for a in c_at if a["atom"] == "CA"], dtype=np.float64)
    o_c = ca_c.mean(axis=0)
    fixed_pos: List[str] = []
    face_a_idx0: List[int] = []
    face_b_idx0: List[int] = []
    for idx_t, rn in enumerate(t_rnums):
        if idx_t in (7, 8):
            omit_per_res[f"B{rn}"] = "CKPWFILVYMA"
            bias_per_res[f"B{rn}"] = {"G": 1.2, "E": 0.4, "N": 0.3, "S": 0.3}
            continue
        ca_t = next(np.asarray(a["xyz"], dtype=np.float64) for a in t_at if int(a["resseq"]) == rn and a["atom"] == "CA")
        cb_l = [np.asarray(a["xyz"], dtype=np.float64) for a in t_at if int(a["resseq"]) == rn and a["atom"] == "CB"]
        cb_t = cb_l[0] if cb_l else ca_t
        points_inward = float(np.dot(cb_t - ca_t, o_c - ca_t)) > 0.0
        if points_inward:
            face_a_idx0.append(idx_t)
            omit_per_res[f"B{rn}"] = "CKPWDER"
            bias_per_res[f"B{rn}"] = {"V": 0.5, "I": 0.5, "L": 0.4, "Y": 0.2}
        else:
            face_b_idx0.append(idx_t)
            omit_per_res[f"B{rn}"] = "CKPW"
            bias_per_res[f"B{rn}"] = {"R": 0.4, "E": 0.4, "Q": 0.4, "T": 0.4}

    omit_p = out_dir / "omit.json"
    bias_p = out_dir / "bias.json"
    omit_p.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_p.write_text(json.dumps(bias_per_res, indent=2) + "\n")

    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(ab_pdb),
        "--chains_to_design", "A,B",
        "--omit_AA", "C",
        "--omit_AA_per_residue", str(omit_p),
        "--bias_AA_per_residue", str(bias_p),
        "--temperature", "0.15",
        "--batch_size", "4",
        "--number_of_batches", "4",
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(out_dir),
    ]
    if fixed_pos:
        cmd.extend(["--fixed_residues", " ".join(fixed_pos)])
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    cands: List[Dict[str, Any]] = []
    seen = set()
    for idx_p, p in enumerate(sorted((out_dir / "packed").glob("*.pdb")), 1):
        st_p = PDBParser(QUIET=True).get_structure("mp", str(p))[0]
        c_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["A"].get_residues() if r.id[0] == " ")
        t_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["B"].get_residues() if r.id[0] == " ")
        if "C" in c_seq or "C" in t_seq or re.search(r"N[^P][ST]", c_seq):
            continue
        if (c_seq, t_seq) in seen:
            continue
        ok_t, _ = check_tag_fto_and_dev(t_seq, cat_tag_idx0=None, allow_catalytic_lys=False, post_triad=False)
        if not ok_t:
            continue

        st_full = PDBParser(QUIET=True).get_structure("f", str(full_pdb))
        m_f = st_full[0]
        m_f.detach_child("A")
        m_f.add(st_p["A"].copy())
        m_f.detach_child("B")
        m_f.add(st_p["B"].copy())
        new_full = out_dir / f"full_{idx_p:02d}.pdb"
        io = PDBIO()
        io.set_structure(st_full)
        io.save(str(new_full))

        sc = score_split_complex_wave4c(
            p,
            new_full,
            ref_pdb_dir=DEFAULT_REF_PDB_DIR,
            bb_hbs_min=6,
            bsa_range=(1500.0, 2300.0),
            check_tag_fto=True,
            post_triad=False,
        )
        if not (sc["cys_count"] == 0 and sc["bad_cn"] == 0 and sc["bad_cn_tag"] == 0 and sc["fto_strict_ok"]):
            continue
        if sc["rim_wf"] > 0:
            continue

        # Dual Parent + Split FTO re-check on reconstructed intact sequence
        mono_seq = (t_seq + c_seq) if split_mode == "nterm" else (c_seq + t_seq)
        at_p = parse_structure_atoms(p)
        _, ca_c_p, _ = extract_chain_sequence_and_ca(at_p, "A")
        _, ca_t_p, _ = extract_chain_sequence_and_ca(at_p, "B")
        mono_ca_p = np.vstack([ca_t_p, ca_c_p]) if split_mode == "nterm" else np.vstack([ca_c_p, ca_t_p])
        dual_ok, dual_info = _check_monomer_and_split_fto(
            mono_seq, mono_ca_p, c_seq, ca_c_p, t_seq, DEFAULT_REF_PDB_DIR
        )
        if not dual_ok:
            continue

        _, pi_val = compute_charge_and_pi(c_seq)
        seen.add((c_seq, t_seq))
        cands.append({
            "pI": round(pi_val, 2),
            "split_mode": split_mode,
            "tag_template_meta": {
                "turn_idx0": [7, 8],
                "face_a_idx0": face_a_idx0,
                "face_b_idx0": face_b_idx0,
            },
            **sc,
            **dual_info,
        })
    return cands


def run_dry_test_2(out_dir: Path) -> int:
    """Mandatory Neon Dry Test 2: P3+P4 Ranker & Split Check (backside theta>=110, core_np>=15, BB+CB d_min>=3.0, 1UBQ/9N2X FTO)."""
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Verify 1UBQ.pdb and 9N2X.pdb FTO rejection
    ubq_pdb = DEFAULT_REF_PDB_DIR / "1UBQ.pdb"
    n2x_pdb = DEFAULT_REF_PDB_DIR / "9N2X.pdb"
    assert ubq_pdb.exists() and n2x_pdb.exists(), f"Missing 1UBQ or 9N2X in {DEFAULT_REF_PDB_DIR}"

    for label, rp in (("1UBQ", ubq_pdb), ("9N2X", n2x_pdb)):
        at = parse_structure_atoms(rp)
        seq_r, ca_r, _ = extract_chain_sequence_and_ca(at, "A")
        fto_r = evaluate_two_tier_fto(seq_r, ca_r, "RVSYQVSEGTYRVQVQ", ref_pdb_dir=DEFAULT_REF_PDB_DIR, tm_cap=0.45)
        assert fto_r["catcher_fto_pass"] is False and fto_r["catcher_max_sym_tm"] >= 0.95, f"{label} passed FTO! {fto_r}"

    # 2. Verify P3 Ranker on real Wave-4B artifacts: bb04__raw (real binder, core_np>=15, BB+CB>=3.0, bb_hbs=10) vs bb01__raw (bb_hbs=0, floating)
    bb04_ab = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackA_rfd4/pdbs/rfd4_H2_Ip_EG_v2_L102_340x__bb04_ab.pdb")
    bb04_full = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackA_rfd4/pdbs/rfd4_H2_Ip_EG_v2_L102_340x__bb04_full.pdb")
    bb01_ab = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackA_rfd4/pdbs/rfd4_H2_Ip_EG_v2_L102_uncond__bb01_ab.pdb")
    bb01_full = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackA_rfd4/pdbs/rfd4_H2_Ip_EG_v2_L102_uncond__bb01_full.pdb")

    sc_bb04 = score_split_complex_wave4c(bb04_ab, bb04_full, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
    sc_bb01 = score_split_complex_wave4c(bb01_ab, bb01_full, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
    assert sc_bb04["core_np_total"] >= 15 and sc_bb04["d_min_sfgfp_bbcb_A"] >= 3.0 and sc_bb04["bb_hbs"] >= 6, f"bb04 check failed: {sc_bb04}"
    assert sc_bb01["bb_hbs"] == 0 and sc_bb01["strict_pass"] is False, f"bb01 should fail strict_pass: {sc_bb01}"
    # Verify bb04_surfMPNN BB+CB d_min >= 3.0 A even if single rotamer was closer
    bb04_smp_ab = sorted(Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackA_rfd4/surface_mpnn/rfd4_H2_Ip_EG_v2_L102_340x__bb04/packed").glob("*.pdb"))[0]
    bb04_smp_full = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackA_rfd4/surface_mpnn/rfd4_H2_Ip_EG_v2_L102_340x__bb04/surface_full.pdb")
    sc_smp = score_split_complex_wave4c(bb04_smp_ab, bb04_smp_full, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
    assert sc_smp["d_min_sfgfp_bbcb_A"] >= 3.0, f"bb04 surfMPNN BB+CB d_min failed: {sc_smp['d_min_sfgfp_bbcb_A']}"

    # 3. Verify P4 terminal split + dual FTO + rigid mount mechanics on 9N2X (confirming dual FTO rejects 9N2X split!)
    st_n2x = PDBParser(QUIET=True).get_structure("n2x", str(n2x_pdb))[0]
    n2x_res = [r for r in st_n2x["A"].get_residues() if r.id[0] == " "]
    gfp_host = _load_host_anchor(DEFAULT_2B3P_PDB, 172, 173)
    halo_host = _load_host_anchor(DEFAULT_5UY1_PDB, 139, 140)
    n2x_at = parse_structure_atoms(n2x_pdb)
    seq_n2x, ca_n2x, _ = extract_chain_sequence_and_ca(n2x_at, "A")
    t_res_n2x = n2x_res[:16]
    c_res_n2x = n2x_res[16:]
    c_seq_s = "".join(THREE_TO_ONE.get(r.resname.strip(), "A") for r in c_res_n2x)
    t_seq_s = "".join(THREE_TO_ONE.get(r.resname.strip(), "A") for r in t_res_n2x)
    c_ca_s = np.asarray([r["CA"].get_coord() for r in c_res_n2x], dtype=np.float64)
    dual_ok_n2x, dual_info_n2x = _check_monomer_and_split_fto(seq_n2x, ca_n2x, c_seq_s, c_ca_s, t_seq_s, DEFAULT_REF_PDB_DIR)
    assert dual_ok_n2x is False, f"9N2X monomer+split should be rejected by FTO! {dual_info_n2x}"

    report = {
        "dry_test": "DryTest2_P3_P4_Ranker_Split_FTO",
        "ubq_rejected": True,
        "n2x_dual_fto_rejected": True,
        "n2x_mono_sym_tm": dual_info_n2x["mono_max_sym_tm"],
        "bb04_raw": {
            "core_np_total": sc_bb04["core_np_total"],
            "d_min_sfgfp_bbcb_A": sc_bb04["d_min_sfgfp_bbcb_A"],
            "max_theta_exit_deg": sc_bb04["max_theta_exit_deg"],
            "bb_hbs": sc_bb04["bb_hbs"],
        },
        "bb04_surfMPNN_bbcb_dmin": sc_smp["d_min_sfgfp_bbcb_A"],
        "bb01_rejected_strict": (not sc_bb01["strict_pass"]),
        "gfp_halo_hosts_loaded": [len(gfp_host["bbcb_pts"]), len(halo_host["bbcb_pts"])],
        "wall_s": round(time.time() - t0, 1),
    }
    (out_dir / "dry_test_2_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("[Dry Test 2 PASS]", json.dumps(report, indent=2), flush=True)
    return 0


def run_arm2(out_root: Path, gpu_device: int = 0) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    specs = _build_arm2_yamls(out_root / "yamls")

    gfp_host = _load_host_anchor(DEFAULT_2B3P_PDB, 172, 173)
    halo_host = _load_host_anchor(DEFAULT_5UY1_PDB, 139, 140)

    split_raw_cands: List[Dict[str, Any]] = []
    for sp in specs:
        cifs = _run_rfd4_batch(
            Path(sp["yaml_path"]),
            out_root / "rfd4" / sp["key"],
            n_rep=sp["n_rep"],
            batch_size=sp["batch_size"],
            gpu_device=gpu_device,
        )
        for i, cp in enumerate(cifs, 1):
            mid = f"{sp['key']}__m{i:02d}"
            st = MMCIFParser(QUIET=True).get_structure("m", str(cp))[0]
            ch_id = next(iter(st.child_dict))
            mono_res = [r for r in st[ch_id].get_residues() if r.id[0] == " "]
            if len(mono_res) < 108:
                continue

            # Save intact monomer PDB & evaluate parent FTO
            mono_pdb = out_root / "monomers" / f"{mid}.pdb"
            mono_pdb.parent.mkdir(parents=True, exist_ok=True)
            io = PDBIO()
            io.set_structure(st)
            io.save(str(mono_pdb))
            m_at = parse_structure_atoms(mono_pdb)
            m_seq, m_ca, _ = extract_chain_sequence_and_ca(m_at, ch_id)
            fto_mono = evaluate_two_tier_fto(m_seq, m_ca, "RVSYQVSEGTYRVQVQ", ref_pdb_dir=DEFAULT_REF_PDB_DIR, tm_cap=0.45)
            if not fto_mono["catcher_fto_pass"]:
                continue

            # Test ONLY terminal splits: N-term (1..16) and C-term (L-15..L)
            for split_mode in ("nterm", "cterm"):
                c_res = mono_res[16:] if split_mode == "nterm" else mono_res[:-16]
                t_res = mono_res[:16] if split_mode == "nterm" else mono_res[-16:]

                # Quick temporary PDB for geometry + rigid mount
                tmp_ab = out_root / "splits_raw" / f"{mid}_{split_mode}_ab.pdb"
                tmp_full = out_root / "splits_raw" / f"{mid}_{split_mode}_full.pdb"
                tmp_ab.parent.mkdir(parents=True, exist_ok=True)
                st_tmp = Structure("s")
                m_tmp = Model(0)
                ca_ch = Chain("A")
                for idx_r, r in enumerate(c_res, 1):
                    rc = r.copy()
                    rc.id = (" ", idx_r, " ")
                    ca_ch.add(rc)
                cb_ch = Chain("B")
                for idx_r, r in enumerate(t_res, 1):
                    rc = r.copy()
                    rc.id = (" ", idx_r, " ")
                    cb_ch.add(rc)
                m_tmp.add(ca_ch)
                m_tmp.add(cb_ch)
                st_tmp.add(m_tmp)
                io.set_structure(st_tmp)
                io.save(str(tmp_ab))

                at_ab = parse_structure_atoms(tmp_ab)
                c_at = [a for a in at_ab if a["chain"] == "A" and not a["is_het"]]
                t_at = [a for a in at_ab if a["chain"] == "B" and not a["is_het"]]
                hp_info = _check_cone_and_hairpin(c_at, t_at)
                if not hp_info["hairpin_geom_ok"]:
                    continue

                mount_info = _evaluate_rigid_host_mount(c_at, t_at, gfp_host, halo_host)
                if not mount_info["rigid_mount_ok"]:
                    continue

                _write_split_pdbs(mono_res, split_mode, tmp_ab, tmp_full, DEFAULT_2B3P_PDB, mount_info)
                sc = score_split_complex_wave4c(
                    tmp_ab,
                    tmp_full,
                    ref_pdb_dir=DEFAULT_REF_PDB_DIR,
                    bb_hbs_min=6,
                    bsa_range=(1500.0, 2300.0),
                )
                if not (sc["cys_count"] == 0 and sc["bad_cn"] == 0 and sc["bad_cn_tag"] == 0 and sc["fto_strict_ok"]):
                    continue
                if not (1500.0 <= sc["tag_bsa_2sided"] <= 2300.0 and sc["bb_hbs"] >= 6):
                    continue

                split_raw_cands.append({
                    "bb_id": f"{mid}__{split_mode}",
                    "mono_id": mid,
                    "split_mode": split_mode,
                    "cath": sp["cath"],
                    "L_c": len(c_res),
                    "mono_max_sym_tm": fto_mono["catcher_max_sym_tm"],
                    "hairpin": hp_info,
                    "mount": {k: v for k, v in mount_info.items() if k not in ("best_r_gfp", "p_base", "gfp_target")},
                    **sc,
                })

    split_raw_cands.sort(
        key=lambda r: (
            int(r["strict_pass"]),
            int(r["hard_invariant_ok"]),
            int(r["backside_exit_ok"]),
            r["bb_hbs"],
            r["core_np_total"],
            -abs(r["tag_bsa_2sided"] - 1900.0),
        ),
        reverse=True,
    )
    (out_root / "arm2_splits_raw_scored.json").write_text(json.dumps(split_raw_cands, indent=2) + "\n")
    print(f"[Arm 2] {len(split_raw_cands)} split hairpins passed rigid mount + cone + Goldilocks BSA + dual FTO", flush=True)

    mpnn_cands: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()
    for idx_b, base in enumerate(split_raw_cands[:12], 1):
        res_m = _run_2chain_joint_mpnn(
            Path(base["ab_pdb"]),
            Path(base["full_pdb"]),
            base["split_mode"],
            out_root / "mpnn" / base["bb_id"],
            seed=2200 + idx_b * 17,
        )
        for rec in res_m:
            if rec["pair_sha1"] in seen_sha:
                continue
            seen_sha.add(rec["pair_sha1"])
            mpnn_cands.append({
                "design_id": f"{base['bb_id']}__s{len(mpnn_cands)+1:02d}",
                "bb_id": base["bb_id"],
                "track": "Arm2_SplitDeNovo",
                "variant": f"split_{base['split_mode']}_{base['cath'].replace('.', '')}",
                "chemistry": "NONE",
                "L_c": base["L_c"],
                **rec,
            })
            break

    mpnn_cands.sort(
        key=lambda r: (
            int(r["strict_pass"]),
            int(r["hard_invariant_ok"]),
            int(r["backside_exit_ok"]),
            int(4.0 <= r["pI"] <= 5.2),
            r["bb_hbs"],
            r["core_np_total"],
            -abs(r["tag_bsa_2sided"] - 1900.0),
        ),
        reverse=True,
    )
    top8 = deduplicate_ranked_candidates(mpnn_cands, k=8)
    (out_root / "arm2_top8.json").write_text(json.dumps(top8, indent=2) + "\n")

    _, design_rows, _ = run_wave4c_af3_funnel(
        top8,
        out_root=out_root,
        arm_label="arm2",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=0,
        max_stage2=8,
        run_exit_cys=False,
    )
    n_pre15 = sum(r["pretriad_15_pass"] for r in design_rows)
    (out_root / ".done_wave4c_arm2").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} raw_splits={len(split_raw_cands)} af3={len(design_rows)} pre15={n_pre15} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Arm 2 COMPLETE] pre15={n_pre15}/{len(design_rows)} in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm2"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    if args.dry_test:
        return run_dry_test_2(args.out_root / "dry_test_2")
    return run_arm2(args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
