#!/usr/bin/env python3
"""Wave-5 Minimal-Perturbation Triad Installer implementing Round 11B Patches 3, 4, and 5."""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE4_DIR),
    str(WAVE4C_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import THREE_TO_ONE  # noqa: E402
from build_wave4_sfgfp_targets import compute_gravy  # noqa: E402
from common_wave5 import (  # noqa: E402
    DETERMINISTIC_TAG_PANEL,
    H2_TEMPLATE_META,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    TAG_PANEL_LABELS,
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
from install_triad_on_binder_v43 import _build_apo_bias_for_res, _merge_bias  # noqa: E402
from multistate_mpnn_v31 import compute_apo_soluble_log_probs, write_apo_catcher_pdb  # noqa: E402
from score_bakeoff_filters import MAX_ASA, compute_charge_and_pi, parse_structure_atoms  # noqa: E402
from score_wave2_v30 import compute_fast_atom_sasa  # noqa: E402

BANNED_GLU_COLLAR_AA = set("CWPDERKRNQHSTG")


def scan_triads_union(
    ab_pdb: Path,
    work_dir: Path,
    allowed_tag_res: Sequence[int] = (4, 11, 13),
    excluded_tag_res: Sequence[int] = (8, 9),
) -> List[Dict[str, Any]]:
    """PATCH 4(b): Deduplicated union of full-SC (head_rASA<=0.05) + poly-ALA interface scan."""
    work_dir.mkdir(parents=True, exist_ok=True)
    full_cands = scan_and_place_triads(
        ab_pdb,
        catcher_chain="A",
        tag_chain="B",
        allowed_tag_res=list(allowed_tag_res),
        excluded_tag_res=list(excluded_tag_res),
        allow_chems=("MC_4H_std", "MC_4H_inv"),
        require_headgroup_rasa=True,
        max_candidates=16,
    )
    stripped = work_dir / "polyala_iface.pdb"
    strip_interface_to_polyala(ab_pdb, "A", "B", stripped, rasa_thresh=0.25)
    poly_cands = scan_and_place_triads(
        stripped,
        catcher_chain="A",
        tag_chain="B",
        allowed_tag_res=list(allowed_tag_res),
        excluded_tag_res=list(excluded_tag_res),
        allow_chems=("MC_4H_std", "MC_4H_inv"),
        require_headgroup_rasa=False,
        max_candidates=24,
    )
    merged: List[Dict[str, Any]] = []
    seen = set()
    for c in full_cands + poly_cands:
        key = (
            str(c["chemistry"]),
            int(c["catcher_cat_resseq"]),
            int(c["tag_cat_resseq"]),
            int(c["catcher_glu_resseq"]),
        )
        if key in seen:
            continue
        seen.add(key)
        merged.append(c)
    return merged


def _install_triad_and_deterministic_tag(
    ab_pdb: Path,
    cand: Dict[str, Any],
    tag_seq: str,
    out_pdb: Path,
    add_leaving_hoh: bool = False,
) -> None:
    write_installed_triad_pdb(ab_pdb, cand, out_pdb, add_leaving_hoh=add_leaving_hoh)
    atoms = parse_structure_atoms(out_pdb)
    t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    t_rnums = sorted({int(a["resseq"]) for a in t_atoms})
    assert len(t_rnums) == len(tag_seq), f"Tag len mismatch: {len(t_rnums)} vs {len(tag_seq)}"
    t_cat = int(cand["tag_cat_resseq"])
    chem = str(cand["chemistry"])
    t_cat_idx0 = t_rnums.index(t_cat)
    expected_cat_aa = "D" if chem == "MC_4H_std" else "K"
    assert tag_seq[t_cat_idx0] == expected_cat_aa, (
        f"Tag {tag_seq} pos {t_cat} has {tag_seq[t_cat_idx0]} != {expected_cat_aa} for {chem}"
    )
    cur_aa = {int(a["resseq"]): THREE_TO_ONE.get(str(a["resname"]), "X") for a in t_atoms}
    for idx_t, rn_t in enumerate(t_rnums):
        if rn_t == t_cat:
            continue
        if cur_aa.get(rn_t) != tag_seq[idx_t]:
            _mutate_tag_residue_in_pdb(out_pdb, "B", rn_t, tag_seq[idx_t])


def measure_min_d_tag_arg_cat(
    pdb_path: Path,
    chem: str,
    c_cat: int,
    c_glu: int,
    t_cat: int,
) -> float:
    atoms = parse_structure_atoms(pdb_path)
    t_rnums = sorted({int(a["resseq"]) for a in atoms if a["chain"] == "B" and not a["is_het"]})
    cat_acid_pts = np.asarray(
        [
            a["xyz"]
            for a in atoms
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
    if len(cat_acid_pts) == 0:
        return 0.0
    min_d = 99.0
    for rn_r in t_rnums:
        r_atoms = [a for a in atoms if not a["is_het"] and a["chain"] == "B" and int(a["resseq"]) == rn_r]
        if not r_atoms:
            continue
        if THREE_TO_ONE.get(str(r_atoms[0]["resname"]), "X") != "R":
            continue
        r_pts = np.asarray([a["xyz"] for a in r_atoms], dtype=np.float64)
        d = float(np.linalg.norm(r_pts[:, None, :] - cat_acid_pts[None, :, :], axis=-1).min())
        min_d = min(min_d, d)
    return min_d


def prescreen_deterministic_tags(
    ab_pdb: Path,
    cand: Dict[str, Any],
    work_dir: Path,
) -> List[Dict[str, Any]]:
    """PATCH 4(d): Pre-screen deterministic panel tags in 3D after triad install; keep min_d_arg_cat > 5.5 A."""
    work_dir.mkdir(parents=True, exist_ok=True)
    chem = str(cand["chemistry"])
    c_cat = int(cand["catcher_cat_resseq"])
    c_glu = int(cand["catcher_glu_resseq"])
    t_cat = int(cand["tag_cat_resseq"])
    panel = DETERMINISTIC_TAG_PANEL.get((chem, t_cat), [])
    if not panel:
        return []

    atoms0 = parse_structure_atoms(ab_pdb)
    t_rnums0 = sorted({int(a["resseq"]) for a in atoms0 if a["chain"] == "B" and not a["is_het"]})
    t_cat_idx0 = t_rnums0.index(t_cat)

    valid: List[Dict[str, Any]] = []
    for idx_tag, tag_seq in enumerate(panel, 1):
        ok_t, t_info = check_tag_fto_and_dev(
            tag_seq,
            cat_tag_idx0=t_cat_idx0,
            allow_catalytic_lys=(chem == "MC_4H_inv"),
            post_triad=True,
        )
        if not ok_t:
            continue
        tmp_pdb = work_dir / f"prescreen_{chem}_c{c_cat}_t{t_cat}_e{c_glu}_tag{idx_tag}.pdb"
        _install_triad_and_deterministic_tag(ab_pdb, cand, tag_seq, tmp_pdb, add_leaving_hoh=False)
        d_arg = measure_min_d_tag_arg_cat(tmp_pdb, chem, c_cat, c_glu, t_cat)
        if d_arg > 5.5:
            valid.append({
                "tag_seq": tag_seq,
                "tag_label": TAG_PANEL_LABELS.get(tag_seq, f"tag_{idx_tag}"),
                "min_d_tag_arg_cat_A": round(d_arg, 3),
                "tag_info": t_info,
            })
    return valid


def run_minimal_perturbation_triad_mpnn_v5(
    ab_pdb: Path,
    cand: Dict[str, Any],
    deterministic_tag_seq: str,
    out_dir: Path,
    multistate_res_range: Optional[Tuple[int, int]] = None,
    num_seqs: int = 6,
    seed: int = 101,
    apo_weight: float = 0.45,
    mpnn_temp: float = 0.10,
    relax: bool = True,
) -> List[Dict[str, Any]]:
    """PATCH 5: Deterministic Tag frozen 100%; Stage-1 d_triad<=5.5 (nonpolar Glu collar); Stage-2 outer/C-lip only."""
    out_dir.mkdir(parents=True, exist_ok=True)
    chem = str(cand["chemistry"])
    c_cat = int(cand["catcher_cat_resseq"])
    c_glu = int(cand["catcher_glu_resseq"])
    t_cat = int(cand["tag_cat_resseq"])
    oxy_res = cand["oxy_info"]["oxy_resseq"] if cand["oxy_info"]["oxy_mode"] == "sidechain_locked" else None
    locked_c = {c_cat, c_glu} | ({int(oxy_res)} if oxy_res is not None else set())

    placed_pdb = out_dir / "triad_placed.pdb"
    _install_triad_and_deterministic_tag(ab_pdb, cand, deterministic_tag_seq, placed_pdb, add_leaving_hoh=False)
    if relax:
        relaxed_pdb = relax_pocket_openmm(placed_pdb, cand, out_dir / "triad_relaxed.pdb")
    else:
        relaxed_pdb = placed_pdb

    lmpnn_in = out_dir / "lmpnn_input_with_hoh.pdb"
    _install_triad_and_deterministic_tag(relaxed_pdb, cand, deterministic_tag_seq, lmpnn_in, add_leaving_hoh=True)

    atoms = parse_structure_atoms(lmpnn_in)
    c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_atoms})
    t_rnums = sorted({int(a["resseq"]) for a in t_atoms})
    t_cat_idx0 = t_rnums.index(t_cat)

    # Original Catcher sequence map from lmpnn_in (identical Catcher AA to ab_pdb except triad/oxy_res)
    st_orig = PDBParser(QUIET=True).get_structure("orig", str(ab_pdb))[0]
    orig_c_map = {
        int(r.id[1]): THREE_TO_ONE[r.resname.strip()]
        for r in st_orig["A"].get_residues()
        if r.id[0] == " "
    }
    st_in = PDBParser(QUIET=True).get_structure("in", str(lmpnn_in))[0]
    in_c_map = {
        int(r.id[1]): THREE_TO_ONE[r.resname.strip()]
        for r in st_in["A"].get_residues()
        if r.id[0] == " "
    }

    # Check pre-MPNN 3D Arg-cat distance
    d_arg_in = measure_min_d_tag_arg_cat(lmpnn_in, chem, c_cat, c_glu, t_cat)
    if d_arg_in <= 5.5:
        return []

    cat_pts = np.asarray(
        [
            a["xyz"]
            for a in atoms
            if not a["is_het"]
            and (
                (a["chain"] == "A" and int(a["resseq"]) in (c_cat, c_glu))
                or (a["chain"] == "B" and int(a["resseq"]) == t_cat)
            )
        ],
        dtype=np.float64,
    )
    glu_pts = np.asarray(
        [a["xyz"] for a in c_atoms if int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2")],
        dtype=np.float64,
    )
    kr_ban_pts = np.asarray(
        [
            a["xyz"]
            for a in atoms
            if not a["is_het"]
            and (
                (a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2"))
                or (chem == "MC_4H_std" and a["chain"] == "B" and int(a["resseq"]) == t_cat and a["atom"] in ("CG", "OD1", "OD2"))
                or (chem == "MC_4H_inv" and a["chain"] == "A" and int(a["resseq"]) == c_cat and a["atom"] in ("CG", "OD1", "OD2"))
            )
        ],
        dtype=np.float64,
    )
    t_pts_all = np.asarray([a["xyz"] for a in t_atoms], dtype=np.float64)

    apo_pdb = out_dir / "apo_catcher_for_mpnn.pdb"
    write_apo_catcher_pdb(lmpnn_in, apo_pdb)
    lp_apo = compute_apo_soluble_log_probs(apo_pdb, out_dir / "apo_soluble_score", seed=seed)

    sa_apo = compute_fast_atom_sasa(c_atoms)
    rasa_apo: Dict[int, float] = {}
    aa_c_map: Dict[int, str] = {}
    for a, s in zip(c_atoms, sa_apo):
        rn = int(a["resseq"])
        rasa_apo[rn] = rasa_apo.get(rn, 0.0) + float(s)
        aa_c_map[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
    for rn in list(rasa_apo):
        rasa_apo[rn] = rasa_apo[rn] / MAX_ASA.get(aa_c_map[rn], 170.0)

    d_triad_map: Dict[int, float] = {}
    d_glu_map: Dict[int, float] = {}
    d_tag_map: Dict[int, float] = {}
    d_kr_map: Dict[int, float] = {}
    for rn in c_rnums:
        rpts = np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
        d_triad_map[rn] = float(np.linalg.norm(rpts[:, None, :] - cat_pts[None, :, :], axis=-1).min())
        d_glu_map[rn] = float(np.linalg.norm(rpts[:, None, :] - glu_pts[None, :, :], axis=-1).min())
        d_tag_map[rn] = float(np.linalg.norm(rpts[:, None, :] - t_pts_all[None, :, :], axis=-1).min())
        d_kr_map[rn] = float(np.linalg.norm(rpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())

    # PATCH 5(a): Stage 1 unlocks ONLY Catcher residues with d_triad <= 5.5 A (excl. locked_c); Tag frozen 100%
    s1_unlocked: List[int] = []
    glu_collar_rnums: List[int] = []
    omit_s1: Dict[str, str] = {}
    bias_s1: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        if rn in locked_c or d_triad_map[rn] > 5.5:
            continue
        s1_unlocked.append(rn)
        in_clip = multistate_res_range is not None and (multistate_res_range[0] <= rn <= multistate_res_range[1])
        if d_glu_map[rn] <= 5.0:
            glu_collar_rnums.append(rn)
            # Strict nonpolar collar: omit CWPDERKRNQHSTG -> allows ONLY {V, I, L, F, Y, M, A}
            omit_s1[f"A{rn}"] = "CWPDERKRNQHSTG"
            bias_s1[f"A{rn}"] = {"V": 0.40, "I": 0.40, "L": 0.40, "F": 0.30, "Y": 0.20, "M": 0.20, "A": 0.20}
        else:
            omit = "C"
            if d_kr_map[rn] <= 5.5:
                omit += "KR"
            if d_tag_map[rn] <= 6.0 and rasa_apo.get(rn, 0.0) >= 0.15:
                omit += "W"
            omit_s1[f"A{rn}"] = omit
            b_base: Dict[str, float] = {"N": -0.40}
            if in_clip:
                b_base = _merge_bias(b_base, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))
            bias_s1[f"A{rn}"] = b_base

    fixed_s1 = [f"A{r}" for r in c_rnums if r not in s1_unlocked] + [f"B{r}" for r in t_rnums]
    omit_s1_json = out_dir / "omit_s1.json"
    bias_s1_json = out_dir / "bias_s1.json"
    omit_s1_json.write_text(json.dumps(omit_s1, indent=2) + "\n")
    bias_s1_json.write_text(json.dumps(bias_s1, indent=2) + "\n")

    s1_dir = out_dir / "stage1_ligandmpnn"
    s1_dir.mkdir(parents=True, exist_ok=True)
    if s1_unlocked:
        cmd_s1 = [
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "ligand_mpnn",
            "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
            "--pdb_path", str(lmpnn_in),
            "--chains_to_design", "A",
            "--fixed_residues", " ".join(fixed_s1),
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_s1_json),
            "--bias_AA_per_residue", str(bias_s1_json),
            "--ligand_mpnn_use_atom_context", "1",
            "--ligand_mpnn_use_side_chain_context", "1",
            "--ligand_mpnn_cutoff_for_score", "8.0",
            "--temperature", str(max(0.22, mpnn_temp + 0.12)),
            "--batch_size", "4",
            "--number_of_batches", str(max(6, (num_seqs + 3) // 4 + 4)),
            "--pack_side_chains", "1",
            "--checkpoint_path_sc", PACKER_CKPT,
            "--pack_with_ligand_context", "1",
            "--seed", str(seed),
            "--out_folder", str(s1_dir),
        ]
        subprocess.run(cmd_s1, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        s1_pdbs = sorted((s1_dir / "packed").glob("*.pdb")) or sorted((s1_dir / "backbones").glob("*.pdb"))
    else:
        s1_pdbs = [lmpnn_in]

    # Deduplicate Stage-1 sequences and verify zero Glu-collar banned AAs
    valid_s1_pdbs: List[Path] = []
    seen_s1: set[str] = set()
    for p1 in s1_pdbs:
        st1 = PDBParser(QUIET=True).get_structure("s1", str(p1))[0]
        c1_map = {int(r.id[1]): THREE_TO_ONE[r.resname.strip()] for r in st1["A"].get_residues() if r.id[0] == " "}
        c1_seq = "".join(c1_map[rn] for rn in c_rnums)
        t1_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st1["B"].get_residues() if r.id[0] == " ")
        if t1_seq != deterministic_tag_seq or "C" in c1_seq:
            continue
        if any(c1_map[rn] in BANNED_GLU_COLLAR_AA for rn in glu_collar_rnums):
            continue
        if c1_seq in seen_s1:
            continue
        seen_s1.add(c1_seq)
        valid_s1_pdbs.append(p1)
    if not valid_s1_pdbs:
        valid_s1_pdbs = s1_pdbs[:num_seqs]

    # PATCH 5(b): Stage 2 freezes Tag + d_triad<=5.5 + d_tag<=5.5 + buried core (rASA_apo < 0.15);
    # redesigns ONLY (d_tag > 5.5 and d_triad > 5.5) where (rASA_apo >= 0.15 or in_clip)
    s2_redesign_c: List[int] = []
    omit_s2: Dict[str, str] = {}
    bias_s2: Dict[str, Dict[str, float]] = {}
    for rn in c_rnums:
        if rn in locked_c or d_tag_map[rn] <= 5.5 or d_triad_map[rn] <= 5.5:
            continue
        in_clip = multistate_res_range is not None and (multistate_res_range[0] <= rn <= multistate_res_range[1])
        ra = rasa_apo.get(rn, 0.0)
        if not (ra >= 0.15 or in_clip):
            continue
        s2_redesign_c.append(rn)
        omit_s2[f"A{rn}"] = "CWF" if (d_tag_map[rn] <= 6.0 and ra >= 0.10) else "C"
        if ra >= 0.30:
            b2 = {"D": 0.45, "E": 0.45, "K": -0.35, "R": -0.35, "W": -0.60, "F": -0.45, "N": -0.35}
        else:
            b2 = {"N": -0.35}
        bias_s2[f"A{rn}"] = _merge_bias(b2, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))

    fixed_s2 = [f"A{r}" for r in c_rnums if r not in s2_redesign_c] + [f"B{r}" for r in t_rnums]
    omit_s2_json = out_dir / "omit_s2.json"
    bias_s2_json = out_dir / "bias_s2.json"
    omit_s2_json.write_text(json.dumps(omit_s2, indent=2) + "\n")
    bias_s2_json.write_text(json.dumps(bias_s2, indent=2) + "\n")

    frozen_dtag_only = [rn for rn in c_rnums if d_tag_map[rn] <= 5.5 and d_triad_map[rn] > 5.5 and rn not in locked_c]
    frozen_triad_shell = [rn for rn in c_rnums if d_triad_map[rn] <= 5.5]

    s2_dir = out_dir / "stage2_solublempnn"
    s2_dir.mkdir(parents=True, exist_ok=True)
    ok_t, tag_info = check_tag_fto_and_dev(
        deterministic_tag_seq,
        cat_tag_idx0=t_cat_idx0,
        allow_catalytic_lys=(chem == "MC_4H_inv"),
        post_triad=True,
    )
    if not ok_t:
        return []

    records: List[Dict[str, Any]] = []
    seen_final: set[Tuple[str, str]] = set()
    for i_s1, p1 in enumerate(valid_s1_pdbs[: max(2, num_seqs)], 1):
        st_s1_ref = PDBParser(QUIET=True).get_structure("s1r", str(p1))[0]
        s1_c_map = {int(r.id[1]): THREE_TO_ONE[r.resname.strip()] for r in st_s1_ref["A"].get_residues() if r.id[0] == " "}

        sub_out = s2_dir / f"s1_{i_s1:02d}"
        sub_out.mkdir(parents=True, exist_ok=True)
        p1_no_hoh = sub_out / "in_nohoh.pdb"
        p1_no_hoh.write_text("\n".join(l for l in p1.read_text().splitlines() if " HOH " not in l) + "\n")
        if s2_redesign_c:
            cmd_s2 = [
                MPNN_PYTHON, LIGANDMPNN_RUN,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
                "--pdb_path", str(p1_no_hoh),
                "--chains_to_design", "A",
                "--fixed_residues", " ".join(fixed_s2),
                "--omit_AA", "C",
                "--omit_AA_per_residue", str(omit_s2_json),
                "--bias_AA_per_residue", str(bias_s2_json),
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
        else:
            packed = [p1_no_hoh]

        for p2 in packed:
            st_p2 = PDBParser(QUIET=True).get_structure("p", str(p2))[0]
            c2_map = {int(r.id[1]): THREE_TO_ONE[r.resname.strip()] for r in st_p2["A"].get_residues() if r.id[0] == " "}
            c_seq = "".join(c2_map[rn] for rn in c_rnums)
            t_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p2["B"].get_residues() if r.id[0] == " ")
            if t_seq != deterministic_tag_seq or (c_seq, t_seq) in seen_final:
                continue
            if "C" in c_seq or "C" in t_seq or re.search(r"N[^P][ST]", c_seq):
                continue

            # Assert PATCH 5 invariants: 0 mutations in (d_tag<=5.5 & d_triad>5.5), 0 S2 mutations in d_triad<=5.5
            mut_pocket = sum(1 for rn in frozen_dtag_only if c2_map[rn] != orig_c_map[rn])
            mut_s2_triad = sum(1 for rn in frozen_triad_shell if c2_map[rn] != s1_c_map[rn])
            if mut_pocket > 0 or mut_s2_triad > 0:
                continue

            # Check 3D Arg-cat distance > 5.5 A on final packed PDB
            min_d_arg = measure_min_d_tag_arg_cat(p2, chem, c_cat, c_glu, t_cat)
            if min_d_arg <= 5.5:
                continue

            # Check Glu-collar <= 5.0 A has 0 CWPDERKRNQHSTG on BOTH input geometry and final packed geometry
            at2 = parse_structure_atoms(p2)
            e_xyz = np.asarray(
                [a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2")],
                dtype=np.float64,
            )
            by_rn_c: Dict[int, Tuple[str, List[np.ndarray]]] = {}
            for a in at2:
                if a["is_het"] or a["chain"] != "A" or a["atom"] in ("N", "CA", "C", "O"):
                    continue
                rn = int(a["resseq"])
                if rn in locked_c:
                    continue
                by_rn_c.setdefault(rn, (THREE_TO_ONE.get(str(a["resname"]), "A"), []))[1].append(np.asarray(a["xyz"], dtype=np.float64))

            glu_collar_r_p2: set[int] = set(glu_collar_rnums)
            for rn, (_, pts) in by_rn_c.items():
                if pts and len(e_xyz) and float(np.linalg.norm(np.asarray(pts)[:, None, :] - e_xyz[None, :, :], axis=-1).min()) <= 5.0:
                    glu_collar_r_p2.add(rn)

            banned_collar = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in BANNED_GLU_COLLAR_AA)
            if banned_collar > 0:
                continue

            collar_np = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in "IVLFYMA")
            collar_pol = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in "STRKYWNQH")

            # Rim W check (0 exposed rim W within 6.0 A of Tag)
            rim_w = 0
            for rn_c in c_rnums:
                if c2_map[rn_c] != "W" or rasa_apo.get(rn_c, 0.0) < 0.15:
                    continue
                w_pts = np.asarray([a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "A" and int(a["resseq"]) == rn_c], dtype=np.float64)
                if len(w_pts) and float(np.linalg.norm(w_pts[:, None, :] - t_pts_all[None, :, :], axis=-1).min()) <= 6.0:
                    rim_w += 1
            if rim_w > 0:
                continue

            q74, pi_val = compute_charge_and_pi(c_seq)
            seen_final.add((c_seq, t_seq))
            records.append({
                "pdb_path": str(p2),
                "ab_pdb": str(p2),
                "catcher_seq": c_seq,
                "tag_seq": t_seq,
                "tag_label": TAG_PANEL_LABELS.get(t_seq, "det_tag"),
                "chemistry": chem,
                "joint_tag_codesign": False,
                "n_s1_unlocked": len(s1_unlocked),
                "n_s2_redesign": len(s2_redesign_c),
                "mut_in_dtag_le_5p5_dtriad_gt_5p5": mut_pocket,
                "mut_s2_in_triad_shell": mut_s2_triad,
                "glu_collar_banned_aa": banned_collar,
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
                "min_d_tag_arg_cat_A": round(min_d_arg, 3),
                "triad_catcher_res": [c_cat, c_glu],
                "cat_tag_res": t_cat,
                "oxy_catcher_res": oxy_res,
            })

    records.sort(
        key=lambda r: (
            int(r["glu_collar_nonpolar"] >= 2 and r["glu_collar_polar"] == 0),
            r["glu_collar_nonpolar"] - r["glu_collar_polar"],
            int(4.0 <= r["catcher_pI"] <= 5.4),
            -r["tag_anc_blosum"],
        ),
        reverse=True,
    )
    (out_dir / "triad_mpnn_designs.json").write_text(json.dumps(records, indent=2) + "\n")
    return records
