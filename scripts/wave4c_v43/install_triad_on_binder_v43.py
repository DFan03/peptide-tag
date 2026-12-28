#!/usr/bin/env python3
"""Wave-4C Patch 1 + Patch 2: Triad Installer & Multistate apo+holo C-Lip/Core Co-Design with all 4 H2 Traps Fixed."""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBIO, PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE4_DIR), str(WAVE2B_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import THREE_TO_ONE  # noqa: E402
from build_wave4_sfgfp_targets import compute_gravy  # noqa: E402
from common_wave4c import (  # noqa: E402
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    check_tag_fto_and_dev,
)
from install_triad_on_binder import (  # noqa: E402
    LIGANDMPNN_CKPT,
    _mutate_tag_residue_in_pdb,
    relax_pocket_openmm,
    scan_and_place_triads,
    strip_interface_to_polyala,
    write_installed_triad_pdb,
)
from multistate_mpnn_v31 import MPNN_ALPHABET, compute_apo_soluble_log_probs, write_apo_catcher_pdb  # noqa: E402
from score_bakeoff_filters import MAX_ASA, compute_charge_and_pi, parse_structure_atoms  # noqa: E402
from score_wave2_v30 import compute_fast_atom_sasa  # noqa: E402


def _build_apo_bias_for_res(
    lp_apo: Optional[Dict[int, Dict[str, float]]],
    rn: int,
    apo_weight: float = 0.45,
) -> Dict[str, float]:
    if not lp_apo or rn not in lp_apo:
        return {}
    row = lp_apo[rn]
    vals = [row[aa] for aa in MPNN_ALPHABET[:20] if aa != "C"]
    mean_v = float(np.mean(vals)) if vals else 0.0
    out: Dict[str, float] = {}
    for aa in MPNN_ALPHABET[:20]:
        if aa == "C":
            continue
        delta = float(np.clip(apo_weight * (row[aa] - mean_v), -1.5, 1.5))
        if abs(delta) >= 0.05:
            out[aa] = round(delta, 3)
    return out


def _merge_bias(base: Dict[str, float], extra: Dict[str, float]) -> Dict[str, float]:
    merged = dict(base)
    for k, v in extra.items():
        merged[k] = round(float(np.clip(merged.get(k, 0.0) + v, -2.5, 2.5)), 3)
    return merged


def run_hybrid_pocket_and_surface_mpnn_v43(
    relaxed_pdb: Path,
    cand: Dict[str, Any],
    out_dir: Path,
    tag_template_meta: Dict[str, Any],
    joint_tag_codesign: bool = True,
    num_seqs: int = 8,
    seed: int = 101,
    multistate_res_range: Optional[Tuple[int, int]] = None,
    unfreeze_core_in_s2: bool = False,
    apo_weight: float = 0.45,
    mpnn_temp: float = 0.10,
) -> List[Dict[str, Any]]:
    """Patch 1 + Patch 2: Fixed H2 traps (i)-(iv), multistate apo+holo C-lip/core co-design, and pre-AF3 Tag FTO gate."""
    out_dir.mkdir(parents=True, exist_ok=True)
    lmpnn_in = out_dir / "lmpnn_input_with_hoh.pdb"
    write_installed_triad_pdb(relaxed_pdb, cand, lmpnn_in, add_leaving_hoh=True)

    atoms = parse_structure_atoms(lmpnn_in)
    c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_atoms})
    t_rnums = sorted({int(a["resseq"]) for a in t_atoms})

    chem = cand["chemistry"]
    c_cat = cand["catcher_cat_resseq"]
    c_glu = cand["catcher_glu_resseq"]
    t_cat = cand["tag_cat_resseq"]
    t_cat_idx0 = t_rnums.index(t_cat)
    oxy_res = cand["oxy_info"]["oxy_resseq"] if cand["oxy_info"]["oxy_mode"] == "sidechain_locked" else None

    cat_pts = np.asarray(
        list(cand["lys_dict"].values()) + list(cand["asp_dict"].values()) + list(cand["glu_dict"].values()),
        dtype=np.float64,
    )
    asp_pts = np.asarray([cand["asp_dict"][k] for k in ("CG", "OD1", "OD2")], dtype=np.float64)
    glu_pts = np.asarray([cand["glu_dict"][k] for k in ("CD", "OE1", "OE2")], dtype=np.float64)
    kr_ban_pts = np.vstack([asp_pts, glu_pts])

    # Patch 1(i): Robust H2 metadata handling (no KeyError; turn_prox_thr_idx0 only includes actual 'T' residues)
    t_tmpl_seq = str(tag_template_meta.get("seq") or tag_template_meta.get("tag_seq") or "")
    face_a_rel = set(int(i) for i in tag_template_meta["face_a_idx0"])
    face_b_rel = set(int(i) for i in tag_template_meta["face_b_idx0"])
    turn_rel = set(int(i) for i in tag_template_meta["turn_idx0"])
    tprox_cands = tag_template_meta.get("turn_prox_thr_idx0", [6, 9])
    tprox_rel = {
        int(i) for i in tprox_cands
        if 0 <= int(i) < len(t_tmpl_seq) and t_tmpl_seq[int(i)] == "T"
    }
    mid_arg_cands = tag_template_meta.get("unlocked_mid_arg_idx0")
    if mid_arg_cands is None:
        mid_arg_cands = [i for i in (4, 11) if 0 <= i < len(t_tmpl_seq) and t_tmpl_seq[i] == "R"]

    # Ensure Tag non-catalytic residues start from template sequence
    mutated_in = False
    if len(t_tmpl_seq) == len(t_rnums):
        cur_t_resnames = {int(a["resseq"]): THREE_TO_ONE.get(str(a["resname"]), "X") for a in t_atoms}
        for idx_t, rn_t in enumerate(t_rnums):
            if rn_t == t_cat:
                continue
            want_aa = t_tmpl_seq[idx_t]
            if cur_t_resnames.get(rn_t) != want_aa:
                _mutate_tag_residue_in_pdb(lmpnn_in, "B", rn_t, want_aa)
                mutated_in = True
        if mutated_in:
            atoms = parse_structure_atoms(lmpnn_in)
            c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
            t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
            mutated_in = False

    # Patch 1(ii): Guard R0 <-> E_last swap strictly on seq[0]=='R' and seq[-1]=='E'
    r1_pts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == t_rnums[0]], dtype=np.float64)
    en_pts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == t_rnums[-1]], dtype=np.float64)
    d_r1 = float(np.linalg.norm(r1_pts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
    d_en = float(np.linalg.norm(en_pts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
    has_re_staple = len(t_tmpl_seq) == len(t_rnums) and t_tmpl_seq[0] == "R" and t_tmpl_seq[-1] == "E"

    if has_re_staple:
        if d_r1 > 5.5:
            staple_rel = {0, len(t_rnums) - 1}
        elif d_en > 5.5 and t_rnums[0] != t_cat and t_rnums[-1] != t_cat:
            _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[0], "E")
            _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[-1], "R")
            staple_rel = {0, len(t_rnums) - 1}
            mutated_in = True
        else:
            staple_rel = set()
            if not joint_tag_codesign and t_rnums[0] != t_cat:
                _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[0], "Q")
                mutated_in = True
    else:
        # e.g. H2_Ip_EG_v2 (R1..Q16): NEVER swap R0<->E15!
        staple_rel = {0} if (d_r1 > 5.5 and t_tmpl_seq and t_tmpl_seq[0] == "R") else set()
        if d_r1 <= 5.5 and not joint_tag_codesign and t_rnums[0] != t_cat:
            _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[0], "Q")
            mutated_in = True

    # Patch 1(iii): Pre-mutate ANY non-catalytic Tag Arg within <= 5.5 A of cat_D/E (e.g., R12 when T:13 is catalytic!)
    for idx_t, rn_t in enumerate(t_rnums):
        if rn_t == t_cat:
            continue
        cur_aa = t_tmpl_seq[idx_t] if idx_t < len(t_tmpl_seq) else "X"
        if cur_aa == "R":
            rpts_t = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == rn_t], dtype=np.float64)
            if len(rpts_t) and float(np.linalg.norm(rpts_t[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min()) <= 5.5:
                _mutate_tag_residue_in_pdb(lmpnn_in, "B", rn_t, "Q")
                mutated_in = True
                staple_rel.discard(idx_t)

    # Patch 1(iv): Prevent 'DS'/'DG'/'DN'/'DP' after catalytic Asp under MC_4H_std
    if chem == "MC_4H_std" and (t_cat_idx0 + 1) < len(t_rnums):
        next_idx0 = t_cat_idx0 + 1
        tprox_rel.discard(next_idx0)
        if next_idx0 < len(t_tmpl_seq) and t_tmpl_seq[next_idx0] in ("S", "G", "N", "P"):
            _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[next_idx0], "T")
            mutated_in = True

    if chem == "MC_4H_inv" and not joint_tag_codesign:
        for mid_idx0 in mid_arg_cands:
            if t_rnums[int(mid_idx0)] != t_cat:
                _mutate_tag_residue_in_pdb(lmpnn_in, "B", t_rnums[int(mid_idx0)], "Q")
                mutated_in = True
                break

    if mutated_in:
        atoms = parse_structure_atoms(lmpnn_in)
        c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
        t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]

    locked_c = {c_cat, c_glu} | ({oxy_res} if oxy_res is not None else set())
    mid_arg_lock_rel: set[int] = set()
    if chem == "MC_4H_std":
        for mid_idx0 in mid_arg_cands:
            rn_m = t_rnums[int(mid_idx0)]
            if rn_m == t_cat:
                continue
            mpts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == rn_m], dtype=np.float64)
            if float(np.linalg.norm(mpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min()) > 5.5:
                mid_arg_lock_rel.add(int(mid_idx0))

    locked_t = {t_cat} | {t_rnums[i] for i in (turn_rel | tprox_rel | staple_rel | mid_arg_lock_rel)}

    # Compute apo SolubleMPNN log-probs for multistate apo+holo C-lip/core stabilization
    apo_pdb = out_dir / "apo_catcher_for_mpnn.pdb"
    write_apo_catcher_pdb(lmpnn_in, apo_pdb)
    lp_apo = compute_apo_soluble_log_probs(apo_pdb, out_dir / "apo_soluble_score", seed=seed)

    # SASA on apo Catcher for rim W ban + surface charge bias
    sa_apo = compute_fast_atom_sasa(c_atoms)
    rasa_apo: Dict[int, float] = {}
    aa_c_map: Dict[int, str] = {}
    for a, s in zip(c_atoms, sa_apo):
        rn = int(a["resseq"])
        rasa_apo[rn] = rasa_apo.get(rn, 0.0) + float(s)
        aa_c_map[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
    for rn in list(rasa_apo):
        rasa_apo[rn] = rasa_apo[rn] / MAX_ASA.get(aa_c_map[rn], 170.0)

    t_pts_all = np.asarray([a["xyz"] for a in t_atoms], dtype=np.float64)

    pocket_c: List[int] = []
    outer_c: List[int] = []
    omit_per_res: Dict[str, str] = {}
    bias_s1: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        if rn in locked_c:
            continue
        rpts = np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
        d_triad = float(np.linalg.norm(rpts[:, None, :] - cat_pts[None, :, :], axis=-1).min())
        d_kr = float(np.linalg.norm(rpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
        d_tag = float(np.linalg.norm(rpts[:, None, :] - t_pts_all[None, :, :], axis=-1).min())
        in_clip = multistate_res_range is not None and (multistate_res_range[0] <= rn <= multistate_res_range[1])

        omit = "C"
        if d_kr <= 5.5:
            omit += "KR"
        if d_tag <= 6.0 and rasa_apo.get(rn, 0.0) >= 0.15:
            omit += "W"  # 0 W on rim!
        omit_per_res[f"A{rn}"] = omit

        if d_triad <= 8.0 or in_clip:
            pocket_c.append(rn)
            b_base: Dict[str, float] = {"N": -0.40}
            if in_clip or unfreeze_core_in_s2:
                b_base = _merge_bias(b_base, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))
            bias_s1[f"A{rn}"] = b_base
        else:
            outer_c.append(rn)

    pocket_t: List[int] = []
    for idx_t, rn in enumerate(t_rnums):
        if not joint_tag_codesign or rn in locked_t:
            continue
        rpts = np.asarray([a["xyz"] for a in t_atoms if int(a["resseq"]) == rn], dtype=np.float64)
        d_kr = float(np.linalg.norm(rpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())
        if idx_t in face_b_rel:
            omit_t = "CKPW"
            if d_kr <= 5.5:
                omit_t += "R"
            if (idx_t - 1 in turn_rel and idx_t - 1 < len(t_tmpl_seq) and t_tmpl_seq[idx_t - 1] == "E") or (
                idx_t + 1 in turn_rel and idx_t + 1 < len(t_tmpl_seq) and t_tmpl_seq[idx_t + 1] == "E"
            ):
                omit_t += "DE"
            if chem == "MC_4H_std" and idx_t == t_cat_idx0 + 1:
                omit_t += "GSNP"
            omit_per_res[f"B{rn}"] = omit_t
            if chem == "MC_4H_std":
                bias_s1[f"B{rn}"] = (
                    {"R": 1.40, "Q": 0.60, "S": 0.20, "T": -0.35, "A": -0.80, "E": -1.50, "D": -2.00}
                    if d_kr > 5.5
                    else {"Q": 0.65, "S": 0.25, "T": -0.35, "A": -0.80, "E": -1.50, "D": -2.00}
                )
            else:
                bias_s1[f"B{rn}"] = {"E": 0.45, "Q": 0.60, "S": 0.20, "T": -0.35, "A": -0.80, "R": -0.65, "D": -0.40}
        else:
            omit_t_fa = "CKPWDER"
            if chem == "MC_4H_std" and idx_t == t_cat_idx0 + 1:
                omit_t_fa += "GSNP"
            omit_per_res[f"B{rn}"] = omit_t_fa
        pocket_t.append(rn)

    fixed_s1 = [f"A{r}" for r in c_rnums if r not in pocket_c] + [f"B{r}" for r in t_rnums if r not in pocket_t]
    omit_json = out_dir / "omit_per_res.json"
    omit_json.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_s1_json = out_dir / "bias_s1.json"
    bias_s1_json.write_text(json.dumps(bias_s1, indent=2) + "\n")

    s1_dir = out_dir / "stage1_ligandmpnn"
    s1_dir.mkdir(parents=True, exist_ok=True)
    if fixed_s1 and (len(pocket_c) + len(pocket_t)) > 0:
        cmd_s1 = [
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "ligand_mpnn",
            "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
            "--pdb_path", str(lmpnn_in),
            "--chains_to_design", "A,B" if pocket_t else "A",
            "--fixed_residues", " ".join(fixed_s1),
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--ligand_mpnn_use_atom_context", "1",
            "--ligand_mpnn_use_side_chain_context", "1",
            "--ligand_mpnn_cutoff_for_score", "8.0",
            "--temperature", str(max(0.28, mpnn_temp + 0.18)),
            "--batch_size", "4",
            "--number_of_batches", str(max(12, (num_seqs + 3) // 4 + 8)),
            "--pack_side_chains", "1",
            "--checkpoint_path_sc", PACKER_CKPT,
            "--pack_with_ligand_context", "1",
            "--seed", str(seed),
            "--out_folder", str(s1_dir),
        ]
        if bias_s1:
            cmd_s1.extend(["--bias_AA_per_residue", str(bias_s1_json)])
        subprocess.run(cmd_s1, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        s1_pdbs = sorted((s1_dir / "packed").glob("*.pdb")) or sorted((s1_dir / "backbones").glob("*.pdb"))
    else:
        s1_pdbs = [lmpnn_in]

    # Filter Stage-1 outputs on Tag FTO + developability BEFORE Stage 2
    valid_s1_pdbs: List[Path] = []
    seen_s1_seqs: set[Tuple[str, str]] = set()
    for p1 in s1_pdbs:
        st1 = PDBParser(QUIET=True).get_structure("s1", str(p1))[0]
        c1_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st1["A"].get_residues() if r.id[0] == " ")
        t1_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st1["B"].get_residues() if r.id[0] == " ")
        if "C" in t1_seq or (c1_seq, t1_seq) in seen_s1_seqs:
            continue
        ok_t1, _ = check_tag_fto_and_dev(
            t1_seq,
            cat_tag_idx0=t_cat_idx0,
            allow_catalytic_lys=(chem == "MC_4H_inv"),
            post_triad=True,
            max_hyd=tag_template_meta.get("max_hyd"),
        )
        if not ok_t1:
            continue
        if not all(t1_seq[i] == "T" for i in tprox_rel if i < len(t_rnums) and t_rnums[i] != t_cat):
            continue
        seen_s1_seqs.add((c1_seq, t1_seq))
        valid_s1_pdbs.append(p1)
    if not valid_s1_pdbs:
        valid_s1_pdbs = s1_pdbs[:num_seqs]

    # Stage 2: Multistate SolubleMPNN on outer Catcher + unfrozen C-lip (73-96) / core
    s2_dir = out_dir / "stage2_solublempnn"
    s2_dir.mkdir(parents=True, exist_ok=True)
    clip_unfrozen = set()
    if multistate_res_range is not None:
        clip_unfrozen = {rn for rn in c_rnums if multistate_res_range[0] <= rn <= multistate_res_range[1]} - locked_c
    core_unfrozen = set(c_rnums) - locked_c if unfreeze_core_in_s2 else set()
    s2_redesign_c = set(outer_c) | clip_unfrozen | core_unfrozen
    # Keep direct <= 4.5 A triad shell from Stage 1 LigandMPNN fixed unless inside C-lip/core-unfrozen
    fixed_s2_c = sorted(locked_c | (set(c_rnums) - s2_redesign_c))
    fixed_s2_str = " ".join([f"A{r}" for r in fixed_s2_c] + [f"B{r}" for r in t_rnums])

    bias_s2: Dict[str, Dict[str, float]] = {}
    for rn in sorted(s2_redesign_c):
        ra = rasa_apo.get(rn, 0.0)
        b2: Dict[str, float] = {}
        if ra >= 0.30:
            b2 = {"D": 0.45, "E": 0.45, "K": -0.35, "R": -0.35, "W": -0.60, "N": -0.35}
        else:
            b2 = {"N": -0.35}
        b2 = _merge_bias(b2, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))
        bias_s2[f"A{rn}"] = b2

    bias_json = out_dir / "bias_s2.json"
    bias_json.write_text(json.dumps(bias_s2, indent=2) + "\n")

    records: List[Dict[str, Any]] = []
    seen_final: set[Tuple[str, str]] = set()
    for i_s1, p1 in enumerate(valid_s1_pdbs[:num_seqs], 1):
        sub_out = s2_dir / f"s1_{i_s1:02d}"
        sub_out.mkdir(parents=True, exist_ok=True)
        p1_no_hoh = sub_out / "in_nohoh.pdb"
        p1_no_hoh.write_text("\n".join(l for l in p1.read_text().splitlines() if " HOH " not in l) + "\n")
        cmd_s2 = [
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "soluble_mpnn",
            "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
            "--pdb_path", str(p1_no_hoh),
            "--chains_to_design", "A",
            "--fixed_residues", fixed_s2_str,
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--bias_AA_per_residue", str(bias_json),
            "--temperature", str(mpnn_temp),
            "--batch_size", "4",
            "--number_of_batches", "2",
            "--pack_side_chains", "1",
            "--checkpoint_path_sc", PACKER_CKPT,
            "--seed", str(seed + i_s1 * 13),
            "--out_folder", str(sub_out),
        ]
        subprocess.run(cmd_s2, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        packed = sorted((sub_out / "packed").glob("*.pdb"))
        for p2 in packed:
            st_p2 = PDBParser(QUIET=True).get_structure("p", str(p2))[0]
            c_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p2["A"].get_residues() if r.id[0] == " ")
            t_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p2["B"].get_residues() if r.id[0] == " ")
            if (c_seq, t_seq) in seen_final:
                continue
            if "C" in c_seq or "C" in t_seq or re.search(r"N[^P][ST]", c_seq):
                continue

            # Patch 2: Tag FTO + Reference Hairpin < 0.25 + Developability gate BEFORE AF3
            ok_t, tag_info = check_tag_fto_and_dev(
                t_seq,
                cat_tag_idx0=t_cat_idx0,
                allow_catalytic_lys=(chem == "MC_4H_inv"),
                post_triad=True,
                max_hyd=tag_template_meta.get("max_hyd"),
            )
            if not ok_t:
                continue
            if not all(t_seq[i] == "T" for i in tprox_rel if i < len(t_rnums) and t_rnums[i] != t_cat):
                continue

            at2 = parse_structure_atoms(p2)
            cat_acid_pts_p2 = np.asarray(
                [
                    a["xyz"]
                    for a in at2
                    if not a["is_het"]
                    and (
                        (a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2"))
                        or (
                            chem == "MC_4H_std"
                            and a["chain"] == "B"
                            and int(a["resseq"]) == t_cat
                            and a["atom"] in ("CG", "OD1", "OD2")
                        )
                        or (
                            chem == "MC_4H_inv"
                            and a["chain"] == "A"
                            and int(a["resseq"]) == c_cat
                            and a["atom"] in ("CG", "OD1", "OD2")
                        )
                    )
                ],
                dtype=np.float64,
            )
            min_d_tag_arg_cat = 99.0
            arg_viol = False
            for idx_r, aa_r in enumerate(t_seq):
                if aa_r != "R":
                    continue
                rn_r = t_rnums[idx_r]
                r_pts = np.asarray(
                    [a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "B" and int(a["resseq"]) == rn_r],
                    dtype=np.float64,
                )
                if len(r_pts) and len(cat_acid_pts_p2):
                    d_arg = float(np.linalg.norm(r_pts[:, None, :] - cat_acid_pts_p2[None, :, :], axis=-1).min())
                    min_d_tag_arg_cat = min(min_d_tag_arg_cat, d_arg)
                    if d_arg <= 5.5:
                        arg_viol = True
                        break
            if arg_viol:
                continue

            # Check rim W == 0
            rim_w = 0
            for rn_c in c_rnums:
                if c_seq[rn_c - 1] != "W":
                    continue
                if rasa_apo.get(rn_c, 0.0) < 0.15:
                    continue
                w_pts = np.asarray([a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "A" and int(a["resseq"]) == rn_c], dtype=np.float64)
                if len(w_pts) and float(np.linalg.norm(w_pts[:, None, :] - t_pts_all[None, :, :], axis=-1).min()) <= 6.0:
                    rim_w += 1
            if rim_w > 0:
                continue

            # Glu nonpolar collar
            e_xyz = np.asarray(
                [a["xyz"] for a in at2 if a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2")],
                dtype=np.float64,
            )
            collar_np, collar_pol = 0, 0
            by_rn: Dict[Tuple[str, int], Tuple[str, List[np.ndarray]]] = {}
            for a in at2:
                if a["is_het"] or a["atom"] in ("N", "CA", "C", "O"):
                    continue
                k = (str(a["chain"]), int(a["resseq"]))
                if k in (("A", c_cat), ("A", c_glu), ("B", t_cat)):
                    continue
                by_rn.setdefault(k, (THREE_TO_ONE.get(str(a["resname"]), "A"), []))[1].append(np.asarray(a["xyz"], dtype=np.float64))
            for _, (aa1, pts) in by_rn.items():
                if not pts or len(e_xyz) == 0:
                    continue
                if float(np.linalg.norm(np.asarray(pts)[:, None, :] - e_xyz[None, :, :], axis=-1).min()) <= 5.0:
                    if aa1 in "IVLFYMA":
                        collar_np += 1
                    elif aa1 in "STRKYWNQH":
                        collar_pol += 1

            q74, pi_val = compute_charge_and_pi(c_seq)
            seen_final.add((c_seq, t_seq))
            records.append({
                "pdb_path": str(p2),
                "ab_pdb": str(p2),
                "catcher_seq": c_seq,
                "tag_seq": t_seq,
                "chemistry": chem,
                "joint_tag_codesign": bool(joint_tag_codesign),
                "glu_collar_nonpolar": collar_np,
                "glu_collar_polar": collar_pol,
                "catcher_pI": round(pi_val, 2),
                "catcher_q74_per_res": round(q74 / max(1, len(c_seq)), 4),
                "tag_gravy": round(compute_gravy(t_seq), 3),
                "tag_q74_sc": tag_info["q74_sc"],
                "tag_q74_free": tag_info["q74_free"],
                "tag_q_int": tag_info["q_int"],
                "tag_n_arg": tag_info["n_arg"],
                "tag_fto_pass": tag_info["tag_fto_pass"],
                "tag_anc_blosum": tag_info["tag_anc_blosum"],
                "tag_max_ref_nw_id": tag_info["tag_max_ref_nw_id"],
                "min_d_tag_arg_cat_A": round(min_d_tag_arg_cat, 3),
                "triad_catcher_res": [c_cat, c_glu],
                "cat_tag_res": t_cat,
                "oxy_catcher_res": oxy_res,
            })

    records.sort(
        key=lambda r: (
            int(r["glu_collar_nonpolar"] >= 2 and r["glu_collar_polar"] <= 1),
            r["glu_collar_nonpolar"] - r["glu_collar_polar"],
            int(4.0 <= r["catcher_pI"] <= 5.4),
            -r["tag_anc_blosum"],
        ),
        reverse=True,
    )
    (out_dir / "triad_mpnn_designs.json").write_text(json.dumps(records, indent=2) + "\n")
    return records
