#!/usr/bin/env python3
"""Wave-5B v5.1 Minimal-Perturbation Triad Installer & Track-B bb04 Maturation (Overrides 2, 4, 5, 6)."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5_DIR),
    str(WAVE4_DIR),
    str(WAVE4C_DIR),
    str(WAVE4B_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import THREE_TO_ONE  # noqa: E402
from build_wave4_sfgfp_targets import compute_gravy  # noqa: E402
from common_wave4b import DEFAULT_REF_PDB_DIR  # noqa: E402
from common_wave5b import (  # noqa: E402
    DETERMINISTIC_TAG_PANEL,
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
    write_installed_triad_pdb,
)
from install_triad_on_binder_v43 import _build_apo_bias_for_res, _merge_bias  # noqa: E402
from install_triad_on_binder_v5 import (  # noqa: E402
    _install_triad_and_deterministic_tag,
    measure_min_d_tag_arg_cat,
    prescreen_deterministic_tags,
    scan_triads_union,
)
from multistate_mpnn_v31 import compute_apo_soluble_log_probs, write_apo_catcher_pdb  # noqa: E402
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    MAX_ASA,
    compute_charge_and_pi,
    extract_chain_sequence_and_ca,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import compute_fast_atom_sasa, evaluate_two_tier_fto  # noqa: E402

# OVERRIDE 6: Strictly omit "Y" alongside CWPDERKRNQHSTG on Glu-collar positions
BANNED_GLU_COLLAR_AA = set("CWPDERKRNQHSTGY")

# OVERRIDE 4: Exact 8 d_tag > 5.5 A distant hybrid mutations (explicitly applying D52E)
DISTANT_HYBRID_MUTS: Dict[int, str] = {
    1: "S",
    21: "A",
    23: "V",
    25: "R",
    29: "D",
    30: "A",
    34: "K",
    52: "E",
}


def _check_catcher_fto_strict(seq_a: str, ca_a: np.ndarray, seq_b: str, cat_tag_idx0: int) -> Tuple[bool, Dict[str, Any]]:
    ubq_seq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    ubq_gid = needleman_wunsch_identity(seq_a, ubq_seq)
    ubq_w30 = max_sliding_window_id(seq_a, ubq_seq, 30)
    blk_gid = max(needleman_wunsch_identity(seq_a, b) for b in BLACKLIST_CATCHERS.values())
    if not (ubq_gid < 0.25 and ubq_w30 < 0.35 and blk_gid < 0.30):
        return False, {"catcher_fto_ok": False}
    fto_fast = evaluate_two_tier_fto(
        seq_a, ca_a, seq_b, ref_pdb_dir=None, tm_cap=0.45, cat_tag_idx0=cat_tag_idx0
    )
    if not fto_fast["catcher_fto_pass"]:
        return False, {"catcher_fto_ok": False}
    fto = evaluate_two_tier_fto(
        seq_a, ca_a, seq_b, ref_pdb_dir=DEFAULT_REF_PDB_DIR, tm_cap=0.45, cat_tag_idx0=cat_tag_idx0
    )
    ok = bool(fto["catcher_fto_pass"])
    return ok, {
        "catcher_fto_ok": ok,
        "catcher_max_sym_tm": fto["catcher_max_sym_tm"],
        "catcher_max_exact_run": int(fto["catcher_max_exact_run"]),
        "ubq_global_id": round(ubq_gid, 4),
        "ubq_win30_id": round(ubq_w30, 4),
        "blk_global_id": round(blk_gid, 4),
    }


def build_bb04_hybrid_base(
    bb04_ab_pdb: Path,
    out_pdb: Path,
    extra_muts: Optional[Dict[int, str]] = None,
) -> Dict[str, Any]:
    """OVERRIDE 4: Build bb04_hybrid_base grafting ONLY the 8 verified d_tag > 5.5 A mutations (incl D52E)."""
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(bb04_ab_pdb, out_pdb)

    atoms0 = parse_structure_atoms(bb04_ab_pdb)
    c_atoms0 = [a for a in atoms0 if a["chain"] == "A" and not a["is_het"]]
    t_atoms0 = [a for a in atoms0 if a["chain"] == "B" and not a["is_het"]]
    t_pts = np.asarray([a["xyz"] for a in t_atoms0], dtype=np.float64)
    c_rnums = sorted({int(a["resseq"]) for a in c_atoms0})
    d_tag_map: Dict[int, float] = {}
    orig_aa: Dict[int, str] = {}
    for rn in c_rnums:
        r_at = [a for a in c_atoms0 if int(a["resseq"]) == rn]
        orig_aa[rn] = THREE_TO_ONE.get(str(r_at[0]["resname"]), "A")
        pts = np.asarray([a["xyz"] for a in r_at], dtype=np.float64)
        d_tag_map[rn] = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())

    muts = dict(DISTANT_HYBRID_MUTS)
    if extra_muts:
        muts.update(extra_muts)

    for rn, target_aa in sorted(muts.items()):
        if orig_aa.get(rn) != target_aa:
            _mutate_tag_residue_in_pdb(out_pdb, "A", rn, target_aa)

    atoms1 = parse_structure_atoms(out_pdb)
    seq_a, _, _ = extract_chain_sequence_and_ca(atoms1, "A")
    seq_b, _, _ = extract_chain_sequence_and_ca(atoms1, "B")

    diffs_all = [rn for rn in c_rnums if seq_a[rn - 1] != orig_aa[rn]]
    diffs_inside_5p5 = [rn for rn in diffs_all if d_tag_map[rn] <= 5.5]
    return {
        "pdb_path": str(out_pdb),
        "catcher_seq": seq_a,
        "tag_seq": seq_b,
        "applied_muts": muts,
        "diffs_vs_parent": [(rn, orig_aa[rn], seq_a[rn - 1], round(d_tag_map[rn], 2)) for rn in diffs_all],
        "diffs_inside_5p5": diffs_inside_5p5,
        "d_tag_map": {rn: round(d, 2) for rn, d in d_tag_map.items()},
    }


def run_minimal_perturbation_triad_mpnn_v5b(
    ab_pdb: Path,
    cand: Dict[str, Any],
    deterministic_tag_seq: str,
    out_dir: Path,
    multistate_res_range: Optional[Tuple[int, int]] = None,
    num_seqs: int = 4,
    seed: int = 101,
    apo_weight: float = 0.45,
    mpnn_temp: float = 0.10,
    relax: bool = True,
) -> List[Dict[str, Any]]:
    """Wave-5B Step A2 triad grafting (fixed Glu-collar omit including Y, FTO check, >=32 draws if needed)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    chem = str(cand["chemistry"])
    c_cat = int(cand["catcher_cat_resseq"])
    c_glu = int(cand["catcher_glu_resseq"])
    t_cat = int(cand["tag_cat_resseq"])
    oxy_res = cand["oxy_info"]["oxy_resseq"] if cand["oxy_info"]["oxy_mode"] == "sidechain_locked" else None
    locked_c = {c_cat, c_glu} | ({int(oxy_res)} if oxy_res is not None else set())

    placed_pdb = out_dir / "triad_placed.pdb"
    _install_triad_and_deterministic_tag(ab_pdb, cand, deterministic_tag_seq, placed_pdb, add_leaving_hoh=False)
    relaxed_pdb = relax_pocket_openmm(placed_pdb, cand, out_dir / "triad_relaxed.pdb") if relax else placed_pdb

    lmpnn_in = out_dir / "lmpnn_input_with_hoh.pdb"
    _install_triad_and_deterministic_tag(relaxed_pdb, cand, deterministic_tag_seq, lmpnn_in, add_leaving_hoh=True)

    atoms = parse_structure_atoms(lmpnn_in)
    c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_atoms})
    t_rnums = sorted({int(a["resseq"]) for a in t_atoms})
    t_cat_idx0 = t_rnums.index(t_cat)

    st_orig = PDBParser(QUIET=True).get_structure("orig", str(ab_pdb))[0]
    orig_c_map = {int(r.id[1]): THREE_TO_ONE[r.resname.strip()] for r in st_orig["A"].get_residues() if r.id[0] == " "}

    if measure_min_d_tag_arg_cat(lmpnn_in, chem, c_cat, c_glu, t_cat) <= 5.5:
        return []

    cat_pts = np.asarray(
        [
            a["xyz"]
            for a in atoms
            if not a["is_het"]
            and ((a["chain"] == "A" and int(a["resseq"]) in (c_cat, c_glu)) or (a["chain"] == "B" and int(a["resseq"]) == t_cat))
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
            # OVERRIDE 6: omit CWPDERKRNQHSTGY (no Y!)
            omit_s1[f"A{rn}"] = "CWPDERKRNQHSTGY"
            bias_s1[f"A{rn}"] = {"V": 0.40, "I": 0.40, "L": 0.40, "F": 0.30, "M": 0.20, "A": 0.20}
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

    ok_t, tag_info = check_tag_fto_and_dev(
        deterministic_tag_seq,
        cat_tag_idx0=t_cat_idx0,
        allow_catalytic_lys=(chem == "MC_4H_inv"),
        post_triad=True,
    )
    if not ok_t:
        return []

    frozen_dtag_only = [rn for rn in c_rnums if d_tag_map[rn] <= 5.5 and d_triad_map[rn] > 5.5 and rn not in locked_c]

    records: List[Dict[str, Any]] = []
    seen_final: set[Tuple[str, str]] = set()
    for t_step, temp_run in enumerate((max(0.20, mpnn_temp + 0.10), 0.30), 0):
        s1_dir = out_dir / f"stage1_ligandmpnn_t{t_step}"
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
                "--temperature", str(temp_run),
                "--batch_size", "8",
                "--number_of_batches", "4",
                "--pack_side_chains", "1",
                "--checkpoint_path_sc", PACKER_CKPT,
                "--pack_with_ligand_context", "1",
                "--seed", str(seed + t_step * 97),
                "--out_folder", str(s1_dir),
            ]
            subprocess.run(cmd_s1, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            s1_pdbs = sorted((s1_dir / "packed").glob("*.pdb")) or sorted((s1_dir / "backbones").glob("*.pdb"))
        else:
            s1_pdbs = [lmpnn_in]

        for idx_p, p1 in enumerate(s1_pdbs, 1):
            p_nohoh = out_dir / f"clean_{t_step}_{idx_p:03d}.pdb"
            p_nohoh.write_text("\n".join(l for l in p1.read_text().splitlines() if " HOH " not in l) + "\n")
            at2 = parse_structure_atoms(p_nohoh)
            c_seq, ca_a, _ = extract_chain_sequence_and_ca(at2, "A")
            t_seq, _, _ = extract_chain_sequence_and_ca(at2, "B")
            if t_seq != deterministic_tag_seq or (c_seq, t_seq) in seen_final:
                continue
            if "C" in c_seq or "C" in t_seq or re.search(r"N[^P][ST]", c_seq):
                continue

            c2_map = {rn: c_seq[rn - 1] for rn in c_rnums}
            mut_pocket = sum(1 for rn in frozen_dtag_only if c2_map[rn] != orig_c_map[rn])
            if mut_pocket > 0:
                continue

            min_d_arg = measure_min_d_tag_arg_cat(p_nohoh, chem, c_cat, c_glu, t_cat)
            if min_d_arg <= 5.5:
                continue

            e_xyz = np.asarray(
                [a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2")],
                dtype=np.float64,
            )
            by_rn_c: Dict[int, List[np.ndarray]] = {}
            for a in at2:
                if a["is_het"] or a["chain"] != "A" or a["atom"] in ("N", "CA", "C", "O"):
                    continue
                rn = int(a["resseq"])
                if rn in locked_c:
                    continue
                by_rn_c.setdefault(rn, []).append(np.asarray(a["xyz"], dtype=np.float64))

            glu_collar_r_p2: set[int] = set(glu_collar_rnums)
            for rn, pts in by_rn_c.items():
                if pts and len(e_xyz) and float(np.linalg.norm(np.asarray(pts)[:, None, :] - e_xyz[None, :, :], axis=-1).min()) <= 5.0:
                    glu_collar_r_p2.add(rn)

            banned_collar = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in BANNED_GLU_COLLAR_AA)
            if banned_collar > 0:
                continue
            collar_np = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in "IVLFMA")
            collar_pol = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in "STRKYWNQH")
            if collar_pol > 0:
                continue

            rim_w = 0
            for rn_c in c_rnums:
                if c2_map[rn_c] != "W" or rasa_apo.get(rn_c, 0.0) < 0.15:
                    continue
                w_pts = np.asarray([a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "A" and int(a["resseq"]) == rn_c], dtype=np.float64)
                if len(w_pts) and float(np.linalg.norm(w_pts[:, None, :] - t_pts_all[None, :, :], axis=-1).min()) <= 6.0:
                    rim_w += 1
            if rim_w > 0:
                continue

            fto_ok, fto_info = _check_catcher_fto_strict(c_seq, ca_a, t_seq, t_cat_idx0)
            if not fto_ok:
                continue

            q74, pi_val = compute_charge_and_pi(c_seq)
            seen_final.add((c_seq, t_seq))
            records.append({
                "pdb_path": str(p_nohoh),
                "ab_pdb": str(p_nohoh),
                "catcher_seq": c_seq,
                "tag_seq": t_seq,
                "tag_label": TAG_PANEL_LABELS.get(t_seq, "det_tag"),
                "chemistry": chem,
                "joint_tag_codesign": False,
                "n_s1_unlocked": len(s1_unlocked),
                "n_s2_redesign": 0,
                "mut_in_dtag_le_5p5_dtriad_gt_5p5": mut_pocket,
                "mut_s2_in_triad_shell": 0,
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
                **fto_info,
            })

        if len(records) >= num_seqs or not s1_unlocked:
            break

    records.sort(
        key=lambda r: (
            int(r["glu_collar_nonpolar"] >= 2 and r["glu_collar_polar"] == 0),
            r["glu_collar_nonpolar"] - r["glu_collar_polar"],
            int(4.0 <= r["catcher_pI"] <= 5.4),
            -r["tag_anc_blosum"],
        ),
        reverse=True,
    )
    out_recs = records[:num_seqs]
    (out_dir / "triad_mpnn_designs.json").write_text(json.dumps(out_recs, indent=2) + "\n")
    return out_recs


def run_trackB_maturation_slot(
    base_ab_pdb: Path,
    cand: Optional[Dict[str, Any]],
    chem: str,
    c_cat: int,
    t_cat: int,
    c_glu: int,
    oxy_res: int,
    deterministic_tag_seq: str,
    unlocked_c_res: Sequence[int],
    explicit_glu_collar_res: Sequence[int],
    locked_aa_expectations: Dict[int, str],
    out_dir: Path,
    target_count: int,
    seed: int,
    omit_extra: Optional[Dict[int, str]] = None,
    apo_weight: float = 0.45,
    install_triad_from_cand: bool = True,
    relax: bool = True,
) -> List[Dict[str, Any]]:
    """OVERRIDES 4, 5, 6: Track-B exact lock/unlock maturation with >=32 draws & T step-up."""
    out_dir.mkdir(parents=True, exist_ok=True)
    unlocked_set = sorted(set(int(x) for x in unlocked_c_res))
    explicit_collar_set = set(int(x) for x in explicit_glu_collar_res)
    locked_c_triad = {int(c_cat), int(c_glu), int(oxy_res)}

    # Ensure oxy_res and triad residues are NEVER in unlocked_set
    assert not (set(unlocked_set) & locked_c_triad), (
        f"Unlocked set {unlocked_set} overlaps locked triad/oxy {locked_c_triad}!"
    )

    if install_triad_from_cand:
        assert cand is not None
        placed_pdb = out_dir / "triad_placed.pdb"
        _install_triad_and_deterministic_tag(base_ab_pdb, cand, deterministic_tag_seq, placed_pdb, add_leaving_hoh=False)
        relaxed_pdb = relax_pocket_openmm(placed_pdb, cand, out_dir / "triad_relaxed.pdb") if relax else placed_pdb
        lmpnn_in = out_dir / "lmpnn_input_with_hoh.pdb"
        _install_triad_and_deterministic_tag(relaxed_pdb, cand, deterministic_tag_seq, lmpnn_in, add_leaving_hoh=True)
    else:
        # B2: already-installed triad on restored s3_T_inv_2 -> update Tag sequence ONLY
        lmpnn_in = out_dir / "lmpnn_input.pdb"
        shutil.copyfile(base_ab_pdb, lmpnn_in)
        atoms_b = parse_structure_atoms(lmpnn_in)
        t_atoms_b = [a for a in atoms_b if a["chain"] == "B" and not a["is_het"]]
        t_rnums_b = sorted({int(a["resseq"]) for a in t_atoms_b})
        cur_t_aa = {int(a["resseq"]): THREE_TO_ONE.get(str(a["resname"]), "X") for a in t_atoms_b}
        for idx_t, rn_t in enumerate(t_rnums_b):
            if cur_t_aa.get(rn_t) != deterministic_tag_seq[idx_t]:
                _mutate_tag_residue_in_pdb(lmpnn_in, "B", rn_t, deterministic_tag_seq[idx_t])

    atoms = parse_structure_atoms(lmpnn_in)
    c_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_atoms = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_atoms})
    t_rnums = sorted({int(a["resseq"]) for a in t_atoms})
    t_cat_idx0 = t_rnums.index(t_cat)

    c_in_map: Dict[int, str] = {}
    for a in c_atoms:
        c_in_map[int(a["resseq"])] = THREE_TO_ONE.get(str(a["resname"]), "A")
    for rn, exp_aa in locked_aa_expectations.items():
        assert c_in_map.get(int(rn)) == exp_aa, (
            f"Input PDB mismatch at locked pos {rn}: got {c_in_map.get(int(rn))}, expected {exp_aa}"
        )

    if measure_min_d_tag_arg_cat(lmpnn_in, chem, c_cat, c_glu, t_cat) <= 5.5:
        raise RuntimeError(f"Input {lmpnn_in} fails min_d_tag_arg_cat > 5.5 A")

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
    for a, s in zip(c_atoms, sa_apo):
        rn = int(a["resseq"])
        rasa_apo[rn] = rasa_apo.get(rn, 0.0) + float(s)
    for rn in list(rasa_apo):
        rasa_apo[rn] = rasa_apo[rn] / MAX_ASA.get(c_in_map[rn], 170.0)

    omit_s1: Dict[str, str] = {}
    bias_s1: Dict[str, Dict[str, float]] = {}
    glu_collar_rnums: set[int] = set(explicit_collar_set)
    for rn in unlocked_set:
        rpts = np.asarray([a["xyz"] for a in c_atoms if int(a["resseq"]) == rn], dtype=np.float64)
        d_glu = float(np.linalg.norm(rpts[:, None, :] - glu_pts[None, :, :], axis=-1).min())
        d_tag = float(np.linalg.norm(rpts[:, None, :] - t_pts_all[None, :, :], axis=-1).min())
        d_kr = float(np.linalg.norm(rpts[:, None, :] - kr_ban_pts[None, :, :], axis=-1).min())

        extra = (omit_extra or {}).get(rn, "")
        if d_glu <= 5.0 or rn in explicit_collar_set:
            glu_collar_rnums.add(rn)
            # OVERRIDE 6: omit CWPDERKRNQHSTGY (+ any extra such as AG at 82)
            omit_chars = "".join(sorted(set("CWPDERKRNQHSTGY" + extra)))
            omit_s1[f"A{rn}"] = omit_chars
            b_collar: Dict[str, float] = {"V": 0.40, "I": 0.40, "L": 0.40, "F": 0.30, "M": 0.20, "A": 0.20}
            for ch_rm in omit_chars:
                b_collar.pop(ch_rm, None)
            bias_s1[f"A{rn}"] = b_collar
        else:
            omit = set("C" + extra)
            if d_kr <= 5.5:
                omit.update("KR")
            if d_tag <= 6.0 and rasa_apo.get(rn, 0.0) >= 0.15:
                omit.add("W")
            omit_s1[f"A{rn}"] = "".join(sorted(omit))
            b_base: Dict[str, float] = {"N": -0.40}
            bias_s1[f"A{rn}"] = _merge_bias(b_base, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))

    fixed_res = [f"A{r}" for r in c_rnums if r not in unlocked_set] + [f"B{r}" for r in t_rnums]
    omit_json = out_dir / "omit.json"
    bias_json = out_dir / "bias.json"
    omit_json.write_text(json.dumps(omit_s1, indent=2) + "\n")
    bias_json.write_text(json.dumps(bias_s1, indent=2) + "\n")

    ok_t, tag_info = check_tag_fto_and_dev(
        deterministic_tag_seq,
        cat_tag_idx0=t_cat_idx0,
        allow_catalytic_lys=(chem == "MC_4H_inv"),
        post_triad=True,
    )
    assert ok_t, f"Tag {deterministic_tag_seq} failed check_tag_fto_and_dev: {tag_info}"

    records: List[Dict[str, Any]] = []
    seen_seqs: set[Tuple[str, str]] = set()
    # OVERRIDE 6: >=32 MPNN draws/tag with T=0.10 -> 0.20 (-> 0.30) step-up if needed
    for t_idx, temp_run in enumerate((0.10, 0.20, 0.30), 0):
        mp_dir = out_dir / f"mpnn_T{temp_run:.2f}".replace(".", "p")
        mp_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            MPNN_PYTHON, LIGANDMPNN_RUN,
            "--model_type", "ligand_mpnn",
            "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
            "--pdb_path", str(lmpnn_in),
            "--chains_to_design", "A",
            "--fixed_residues", " ".join(fixed_res),
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--bias_AA_per_residue", str(bias_json),
            "--ligand_mpnn_use_atom_context", "1",
            "--ligand_mpnn_use_side_chain_context", "1",
            "--ligand_mpnn_cutoff_for_score", "8.0",
            "--temperature", str(temp_run),
            "--batch_size", "8",
            "--number_of_batches", "4",
            "--pack_side_chains", "1",
            "--checkpoint_path_sc", PACKER_CKPT,
            "--pack_with_ligand_context", "1",
            "--seed", str(seed + t_idx * 101),
            "--out_folder", str(mp_dir),
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        packed_pdbs = sorted((mp_dir / "packed").glob("*.pdb")) or sorted((mp_dir / "backbones").glob("*.pdb"))

        for idx_p, p in enumerate(packed_pdbs, 1):
            p_nohoh = out_dir / f"cand_T{t_idx}_{idx_p:03d}.pdb"
            p_nohoh.write_text("\n".join(l for l in p.read_text().splitlines() if " HOH " not in l) + "\n")
            at2 = parse_structure_atoms(p_nohoh)
            c_seq, ca_a, _ = extract_chain_sequence_and_ca(at2, "A")
            t_seq, _, _ = extract_chain_sequence_and_ca(at2, "B")
            if t_seq != deterministic_tag_seq or (c_seq, t_seq) in seen_seqs:
                continue
            if "C" in c_seq or "C" in t_seq or re.search(r"N[^P][ST]", c_seq):
                continue

            c2_map = {rn: c_seq[rn - 1] for rn in c_rnums}
            # Verify ALL non-unlocked residues remained identical to input
            if any(c2_map[rn] != c_in_map[rn] for rn in c_rnums if rn not in unlocked_set):
                continue
            if any(c2_map[int(rn)] != exp_aa for rn, exp_aa in locked_aa_expectations.items()):
                continue

            # Extra omit enforcement (e.g. L82 != A/G)
            if omit_extra:
                bad_extra = False
                for rn_ex, chars_ex in omit_extra.items():
                    if c2_map.get(int(rn_ex)) in set(chars_ex):
                        bad_extra = True
                        break
                if bad_extra:
                    continue

            min_d_arg = measure_min_d_tag_arg_cat(p_nohoh, chem, c_cat, c_glu, t_cat)
            if min_d_arg <= 5.5:
                continue

            e_xyz = np.asarray(
                [a["xyz"] for a in at2 if not a["is_het"] and a["chain"] == "A" and int(a["resseq"]) == c_glu and a["atom"] in ("CD", "OE1", "OE2")],
                dtype=np.float64,
            )
            by_rn_c: Dict[int, List[np.ndarray]] = {}
            for a in at2:
                if a["is_het"] or a["chain"] != "A" or a["atom"] in ("N", "CA", "C", "O"):
                    continue
                rn = int(a["resseq"])
                if rn in locked_c_triad:
                    continue
                by_rn_c.setdefault(rn, []).append(np.asarray(a["xyz"], dtype=np.float64))

            glu_collar_r_p2: set[int] = set(glu_collar_rnums)
            for rn, pts in by_rn_c.items():
                if pts and len(e_xyz) and float(np.linalg.norm(np.asarray(pts)[:, None, :] - e_xyz[None, :, :], axis=-1).min()) <= 5.0:
                    glu_collar_r_p2.add(rn)

            unlocked_collar = glu_collar_r_p2 & set(unlocked_set)
            banned_collar = sum(1 for rn in unlocked_collar if c2_map[rn] in BANNED_GLU_COLLAR_AA)
            collar_np = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in "IVLFMA")
            collar_pol = sum(1 for rn in glu_collar_r_p2 if c2_map[rn] in "STRKYWNQH")
            if banned_collar > 0 or collar_pol > 0:
                continue

            fto_ok, fto_info = _check_catcher_fto_strict(c_seq, ca_a, t_seq, t_cat_idx0)
            if not fto_ok:
                continue

            q74, pi_val = compute_charge_and_pi(c_seq)
            seen_seqs.add((c_seq, t_seq))
            records.append({
                "pdb_path": str(p_nohoh),
                "ab_pdb": str(p_nohoh),
                "catcher_seq": c_seq,
                "tag_seq": t_seq,
                "tag_label": TAG_PANEL_LABELS.get(t_seq, "det_tag"),
                "chemistry": chem,
                "joint_tag_codesign": False,
                "mpnn_temp_used": temp_run,
                "unlocked_res": unlocked_set,
                "glu_collar_res": sorted(glu_collar_r_p2),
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
                **fto_info,
            })

        if len(records) >= target_count:
            break

    records.sort(
        key=lambda r: (
            int(r["glu_collar_nonpolar"] >= 2 and r["glu_collar_polar"] == 0),
            r["glu_collar_nonpolar"] - r["glu_collar_polar"],
            int(4.0 <= r["catcher_pI"] <= 5.4),
        ),
        reverse=True,
    )
    out_recs = records[:target_count]
    (out_dir / "trackB_slot_designs.json").write_text(json.dumps(out_recs, indent=2) + "\n")
    return out_recs
