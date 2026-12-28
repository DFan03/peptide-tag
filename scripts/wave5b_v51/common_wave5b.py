#!/usr/bin/env python3
"""Wave-5B v5.1 shared utilities implementing Round 12B Overrides 1-6."""

from __future__ import annotations

import csv
import json
import math
import re
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5_DIR),
    str(WAVE4C_DIR),
    str(WAVE4B_DIR),
    str(WAVE4_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from Bio.PDB import PDBIO, PDBParser  # noqa: E402
from common_wave4b import DEFAULT_REF_PDB_DIR  # noqa: E402
from common_wave4c import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    H2_TEMPLATE_META,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    MTGASE_PREP_PYTHON,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    _map_triad_positions,
    _measure_tag_d_nc,
    build_wave4c_af3_jobs,
    check_tag_fto_and_dev,
)
from common_wave5 import (  # noqa: E402
    DETERMINISTIC_TAG_PANEL,
    TAG_PANEL_LABELS,
    _compute_catalytic_counts,
    cif_to_ab_pdb,
    compute_backside_exit_metrics_v5,
    compute_holo_exposed_hyd_metrics,
    pick_best_af3_cif,
    score_split_complex_wave5,
)
from install_triad_on_binder_v43 import _build_apo_bias_for_res, _merge_bias  # noqa: E402
from multistate_mpnn_v31 import compute_apo_soluble_log_probs, write_apo_catcher_pdb  # noqa: E402
from run_af3_controls_r2 import parse_mmcif_chains  # noqa: E402
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd, parse_design_pdb  # noqa: E402
from run_wave2B_v31_funnel import _execute_and_score_af3_jobs, _write_tsv  # noqa: E402
from run_wave4_funnel import check_outer_beta_edge_gatekeepers, evaluate_apo_cleft_openness  # noqa: E402
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    THREE_TO_ONE,
    compute_charge_and_pi,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import compute_bounded_interface_and_apo, evaluate_two_tier_fto  # noqa: E402

# Override 2: Ensure verified T_std_3 = RVSYQVREGTYTDQVQ (NEVER Q12)
assert DETERMINISTIC_TAG_PANEL[("MC_4H_std", 13)][2] == "RVSYQVREGTYTDQVQ"


def calibrated_apo1x_ok(
    apo1_med_ptm: float,
    apo1_med_plddt: float,
    holo_max_ip: float,
    n_cat_strict: int,
    apo_holo_rmsd: float,
) -> bool:
    """Round 12B Override 3 calibrated apo1x gate with apo_vs_holo_rmsd <= 4.0 A guard."""
    clause1 = (apo1_med_ptm >= 0.68 and apo1_med_plddt >= 78.0 and apo_holo_rmsd <= 4.0)
    clause2 = (
        apo1_med_ptm >= 0.66
        and apo1_med_plddt >= 76.0
        and (holo_max_ip >= 0.80 or n_cat_strict >= 3)
        and apo_holo_rmsd <= 4.0
    )
    return bool(clause1 or clause2)


def evaluate_stage1_gate(
    apo1_med_ptm: float,
    apo1_med_plddt: float,
    holo_max_ip: float,
    holo_med_rmsd: float,
    f2_max_ip: float,
    n_cat_strict: int,
    apo_holo_rmsd: float,
    is_cat: bool,
) -> bool:
    """Round 12B Override 3 Stage-1 gate evaluated AFTER apo_vs_holo_rmsd_A is computed."""
    holo_min = 0.55 if is_cat else 0.65
    cat_ok = (n_cat_strict >= 1) if is_cat else True
    apo_ok = calibrated_apo1x_ok(
        apo1_med_ptm=apo1_med_ptm,
        apo1_med_plddt=apo1_med_plddt,
        holo_max_ip=holo_max_ip,
        n_cat_strict=n_cat_strict,
        apo_holo_rmsd=apo_holo_rmsd,
    )
    return bool(
        apo_ok
        and holo_max_ip >= holo_min
        and holo_med_rmsd <= 2.2
        and f2_max_ip < 0.20
        and cat_ok
    )


def run_surfmpnn_v2_outer_only(
    ab_pdb: Path,
    full_pdb: Path,
    out_dir: Path,
    seed: int,
    orig_c_seq: str,
    num_batches: int = 4,
    batch_size: int = 4,
    temp: float = 0.10,
    apo_weight: float = 0.45,
    min_core_np: int = 0,
) -> Dict[str, Any]:
    """Round 12B Override 1: surfMPNN_v2 freezing 100% of (rASA_apo < 0.15) OR (d_tag <= 5.5 A)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    atoms = parse_structure_atoms(ab_pdb)
    c_at = [a for a in atoms if a["chain"] == "A" and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    t_at = [a for a in atoms if a["chain"] == "B" and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    c_rnums = sorted({int(a["resseq"]) for a in c_at})
    t_rnums = sorted({int(a["resseq"]) for a in t_at})
    t_pts = np.asarray([a["xyz"] for a in t_at], dtype=np.float64)

    iface = compute_bounded_interface_and_apo(c_at + t_at, "A", "B")
    holo_hm = compute_holo_exposed_hyd_metrics(c_at + t_at, "A", "B", iface=iface)
    rasa_apo = holo_hm["rasa_apo"]

    apo_pdb = out_dir / "apo_catcher_for_mpnn.pdb"
    write_apo_catcher_pdb(ab_pdb, apo_pdb)
    lp_apo = compute_apo_soluble_log_probs(apo_pdb, out_dir / "apo_soluble_score", seed=seed)

    res_aa: Dict[int, str] = {}
    res_pts: Dict[int, List[np.ndarray]] = defaultdict(list)
    for a in c_at:
        rn = int(a["resseq"])
        res_aa[rn] = THREE_TO_ONE[str(a["resname"])]
        res_pts[rn].append(np.asarray(a["xyz"], dtype=np.float64))

    fixed_pos: List[str] = [f"B{r}" for r in t_rnums]
    unlocked_c: List[int] = []
    unlocked_inside_5p5: List[int] = []
    frozen_inside_5p5: List[int] = []
    omit_per_res: Dict[str, str] = {}
    bias_per_res: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        pts = np.asarray(res_pts[rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        ra_a = rasa_apo.get(rn, 0.0)
        if (ra_a < 0.15) or (d_tag <= 5.5):
            fixed_pos.append(f"A{rn}")
            if d_tag <= 5.5:
                frozen_inside_5p5.append(rn)
            continue

        unlocked_c.append(rn)
        omit_str = "CWF" if (d_tag <= 6.0 and ra_a >= 0.10) else "C"
        # Prevent pre-existing or newly formed N-X-S/T sequons on unlocked positions
        if res_aa.get(rn + 2) in ("S", "T") or (rn + 2 in c_rnums and rasa_apo.get(rn + 2, 0.0) >= 0.15):
            omit_str += "N"
        omit_per_res[f"A{rn}"] = "".join(sorted(set(omit_str)))
        if ra_a >= 0.30:
            b_base = {"D": 0.40, "E": 0.40, "K": -0.30, "R": -0.30, "W": -0.50, "F": -0.50, "N": -2.0}
        else:
            b_base = {"N": -2.0}
        bias_per_res[f"A{rn}"] = _merge_bias(b_base, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))

    assert not unlocked_inside_5p5, f"Expected 0 unlocks inside 5.5 A, got {unlocked_inside_5p5}"

    omit_p = out_dir / "omit.json"
    bias_p = out_dir / "bias.json"
    omit_p.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_p.write_text(json.dumps(bias_per_res, indent=2) + "\n")

    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(ab_pdb),
        "--chains_to_design", "A",
        "--fixed_residues", " ".join(fixed_pos),
        "--omit_AA", "C",
        "--omit_AA_per_residue", str(omit_p),
        "--bias_AA_per_residue", str(bias_p),
        "--temperature", str(temp),
        "--batch_size", str(batch_size),
        "--number_of_batches", str(num_batches),
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(out_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    candidates: List[Dict[str, Any]] = []
    seen = set()
    ubq_seq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    for idx_p, p in enumerate(sorted((out_dir / "packed").glob("*.pdb")), 1):
        st_p = PDBParser(QUIET=True).get_structure("mp", str(p))[0]
        c_new = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["A"].get_residues() if r.id[0] == " ")
        t_new = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["B"].get_residues() if r.id[0] == " ")
        if "C" in c_new or "C" in t_new or re.search(r"N[^P][ST]", c_new):
            continue
        if (c_new, t_new) in seen:
            continue
        seen.add((c_new, t_new))

        frozen_viol = [rn for rn in frozen_inside_5p5 if c_new[rn - 1] != orig_c_seq[rn - 1]]
        if frozen_viol:
            continue

        # Fast sequence-only FTO pre-screen before expensive TM-align
        fto_fast = evaluate_two_tier_fto(c_new, np.zeros((len(c_new), 3)), t_new, ref_pdb_dir=None, tm_cap=0.45)
        if not (
            fto_fast["catcher_fto_pass"]
            and needleman_wunsch_identity(c_new, ubq_seq) < 0.25
            and max_sliding_window_id(c_new, ubq_seq, 30) < 0.35
            and max(needleman_wunsch_identity(c_new, b) for b in BLACKLIST_CATCHERS.values()) < 0.30
        ):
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

        sc = score_split_complex_wave5(
            p,
            new_full,
            ref_pdb_dir=DEFAULT_REF_PDB_DIR,
            bb_hbs_min=6,
            min_core_np=min_core_np,
        )
        _, pi_m = compute_charge_and_pi(c_new)
        candidates.append({
            "ab_pdb": str(p),
            "full_pdb": str(new_full),
            "file": str(p),
            "pI": round(pi_m, 2),
            "unlocked_inside_5p5_labels": [],
            "unlocked_inside_5p5_resnums": [],
            "frozen_inside_5p5_resnums": frozen_inside_5p5,
            "frozen_pocket_mutations": 0,
            **sc,
        })

    return {
        "unlocked_inside_5p5": [],
        "unlocked_inside_5p5_resnums": [],
        "frozen_inside_5p5_resnums": frozen_inside_5p5,
        "unlocked_total": len(unlocked_c),
        "candidates": candidates,
    }


def run_wave5b_af3_funnel(
    designs: List[Dict[str, Any]],
    out_root: Path,
    arm_label: str,
    msa_root: Path = DEFAULT_MSA_CACHE,
    jax_cache_dir: Path = DEFAULT_JAX_CACHE,
    cal_json: Path = DEFAULT_CAL_JSON,
    gpu_device: int = 0,
    fallback_top_k: int = 4,
    max_stage2: int = 8,
    run_exit_cys: bool = True,
    direct_stage2_ids: Optional[Sequence[str]] = None,
    advance_cat_close_misses: int = 0,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    """Wave-5B Gated 2-Stage AF3 Funnel implementing Round 12B Override 3."""
    out_root.mkdir(parents=True, exist_ok=True)
    if not designs:
        return [], [], {}

    s1_jobs = build_wave4c_af3_jobs(designs, modes=("apo1x", "holo", "free_2x"))
    s1_rows = _execute_and_score_af3_jobs(
        s1_jobs,
        af3_root=out_root / "af3_stage1",
        msa_root=msa_root,
        jax_cache_dir=jax_cache_dir,
        cal_json=cal_json,
        gpu_device=gpu_device,
        seeds=[101],
        num_samples=5,
    )
    for r in s1_rows:
        r["tag_d_nc_A"] = (
            round(_measure_tag_d_nc(Path(r["cif_path"]), "B"), 3)
            if (r["eval_mode"] == "holo" and Path(r["cif_path"]).exists())
            else float("nan")
        )

    by_dm1: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s1_rows:
        by_dm1[(r["design_id"], r["eval_mode"])].append(r)

    cleft_qc_map: Dict[str, Dict[str, Any]] = {}
    edge_qc_map: Dict[str, Dict[str, Any]] = {}
    apo1x_rg_ref: Dict[str, float] = {}
    apo_holo_rmsd_map: Dict[str, float] = {}
    stage1_status: List[Tuple[bool, float, Dict[str, Any]]] = []
    direct_s2_set = set(direct_stage2_ids or [])

    for d in designs:
        did = str(d["design_id"])
        apo1_l = by_dm1.get((did, "apo1x"), [])
        holo_l = by_dm1.get((did, "holo"), [])
        f2_l = by_dm1.get((did, "free_2x"), [])

        apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
        apo1_med_plddt = statistics.median([float(r["catcher_plddt"]) for r in apo1_l]) if apo1_l else 0.0
        holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
        holo_med_rmsd = statistics.median([float(r["catcher_ca_rmsd_A"]) for r in holo_l]) if holo_l else 99.0
        f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)

        best_apo = max(apo1_l, key=lambda r: float(r["ranking_score"])) if apo1_l else None
        best_holo = max(holo_l, key=lambda r: float(r["ranking_score"])) if holo_l else None
        if best_apo and math.isfinite(float(best_apo.get("rg_core_A", float("nan")))):
            apo1x_rg_ref[did] = float(best_apo["rg_core_A"])

        # OVERRIDE 3a: Compute apo_vs_holo_rmsd_A BEFORE evaluating s1_pass
        apo_holo_rmsd = 99.0
        if best_apo and best_holo and Path(best_apo["cif_path"]).exists() and Path(best_holo["cif_path"]).exists():
            ca_a = _extract_chain_ca(parse_mmcif_chains(Path(best_apo["cif_path"])), "A")
            ca_h = _extract_chain_ca(parse_mmcif_chains(Path(best_holo["cif_path"])), "A")
            apo_holo_rmsd = kabsch_ca_rmsd(ca_a, ca_h)
        apo_holo_rmsd_map[did] = apo_holo_rmsd

        is_cat = str(d.get("chemistry", "NONE")) != "NONE"
        n_strict, n_near, _, _, _ = _compute_catalytic_counts(holo_l)

        s1_pass = evaluate_stage1_gate(
            apo1_med_ptm=apo1_med_ptm,
            apo1_med_plddt=apo1_med_plddt,
            holo_max_ip=holo_max_ip,
            holo_med_rmsd=holo_med_rmsd,
            f2_max_ip=f2_max_ip,
            n_cat_strict=n_strict,
            apo_holo_rmsd=apo_holo_rmsd,
            is_cat=is_cat,
        )

        if best_holo and apo1_l and Path(best_holo["cif_path"]).exists():
            apo_cifs = [Path(r["cif_path"]) for r in apo1_l if Path(r["cif_path"]).exists()]
            if apo_cifs:
                ab_path = Path(d.get("ab_pdb") or d.get("pdb_path") or d["file"])
                parsed = parse_design_pdb(ab_path)
                lys_pos, _, _, _ = _map_triad_positions(d, parsed)
                c_cat_1 = int(lys_pos[1]) if (lys_pos is not None and lys_pos[0] == "catcher") else 1
                try:
                    cleft_qc_map[did] = evaluate_apo_cleft_openness(Path(best_holo["cif_path"]), apo_cifs, c_cat_1)
                except Exception:
                    pass
                if best_apo and Path(best_apo["cif_path"]).exists():
                    try:
                        edge_qc_map[did] = check_outer_beta_edge_gatekeepers(
                            Path(best_apo["cif_path"]), Path(best_holo["cif_path"])
                        )
                    except Exception:
                        pass

        near_bonus = 0.25 if (is_cat and n_near >= 1) else 0.0
        strict_bonus = 0.50 if (is_cat and n_strict >= 1) else 0.0
        score_s1 = (
            holo_max_ip
            + 0.5 * apo1_med_ptm
            + 0.005 * apo1_med_plddt
            + strict_bonus
            + near_bonus
            - 0.5 * max(0.0, f2_max_ip - 0.15)
        )
        stage1_status.append((s1_pass, score_s1, d))

    stage1_status.sort(key=lambda x: (int(x[0]), x[1]), reverse=True)
    survivors = [x[2] for x in stage1_status if x[0]][:max_stage2]
    s1_pass_ids = {str(x[2]["design_id"]) for x in stage1_status if x[0]}
    seen_s = {str(d["design_id"]) for d in survivors}

    # Ensure explicitly requested direct Stage-2 designs (e.g., Step A1 s4183_s02) run Stage-2
    if direct_s2_set:
        for _, _, d in stage1_status:
            did = str(d["design_id"])
            if did in direct_s2_set and did not in seen_s and len(survivors) < max_stage2:
                survivors.append(d)
                seen_s.add(did)

    # Advance top close-misses with n_cat_strict >= 3 & holo >= 0.45 if slots remain (Spec L96)
    if advance_cat_close_misses > 0 and len(survivors) < max_stage2:
        cm_added = 0
        for _, _, d in stage1_status:
            did = str(d["design_id"])
            if did in seen_s or len(survivors) >= max_stage2 or cm_added >= advance_cat_close_misses:
                continue
            holo_l = by_dm1.get((did, "holo"), [])
            f2_l = by_dm1.get((did, "free_2x"), [])
            holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
            holo_med_rmsd = statistics.median([float(r["catcher_ca_rmsd_A"]) for r in holo_l]) if holo_l else 99.0
            f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)
            n_strict, _, _, _, _ = _compute_catalytic_counts(holo_l)
            if n_strict >= 3 and holo_max_ip >= 0.45 and holo_med_rmsd <= 2.2 and f2_max_ip < 0.20:
                survivors.append(d)
                seen_s.add(did)
                cm_added += 1

    if len(survivors) < min(fallback_top_k, max_stage2):
        for _, _, d in stage1_status:
            did = str(d["design_id"])
            if did in seen_s:
                continue
            apo1_l = by_dm1.get((did, "apo1x"), [])
            holo_l = by_dm1.get((did, "holo"), [])
            f2_l = by_dm1.get((did, "free_2x"), [])
            apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
            holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
            f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)
            if apo1_med_ptm >= 0.66 and holo_max_ip >= 0.60 and f2_max_ip < 0.20 and apo_holo_rmsd_map.get(did, 99.0) <= 4.0:
                survivors.append(d)
                seen_s.add(did)
            if len(survivors) >= min(fallback_top_k, max_stage2):
                break

    (out_root / f"{arm_label}_stage1_survivors.json").write_text(json.dumps(survivors, indent=2) + "\n")
    print(
        f"[{arm_label} Stage 1] {len(s1_pass_ids)}/{len(designs)} passed calibrated Stage-1 gate; "
        f"advancing {len(survivors)} to Stage 2...",
        flush=True,
    )

    s2_rows: List[Dict[str, Any]] = []
    if survivors:
        s2_modes = ("apo2x", "loop_gfp", "loop_halo", "bare_host_gfp", "bare_host_halo", "tag_scrambled")
        s2_jobs = build_wave4c_af3_jobs(survivors, modes=s2_modes)
        s2_rows = _execute_and_score_af3_jobs(
            s2_jobs,
            af3_root=out_root / "af3_stage2",
            msa_root=msa_root,
            jax_cache_dir=jax_cache_dir,
            cal_json=cal_json,
            gpu_device=gpu_device,
            seeds=[101],
            num_samples=5,
            apo1x_rg_ref=apo1x_rg_ref,
        )
        for r in s2_rows:
            r["tag_d_nc_A"] = float("nan")

    all_af3_rows = s1_rows + s2_rows
    _write_tsv(out_root / f"summary_{arm_label}_af3.tsv", all_af3_rows)

    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in all_af3_rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    design_rows: List[Dict[str, Any]] = []
    exit_manifest: List[Dict[str, Any]] = []

    for d in designs:
        did = str(d["design_id"])
        holo_l = by_dm.get((did, "holo"), [])
        apo1_l = by_dm.get((did, "apo1x"), [])
        f2_l = by_dm.get((did, "free_2x"), [])
        apo2_l = by_dm.get((did, "apo2x"), [])
        gfp_l = by_dm.get((did, "loop_gfp"), [])
        halo_l = by_dm.get((did, "loop_halo"), [])
        bgfp_l = by_dm.get((did, "bare_host_gfp"), [])
        bhalo_l = by_dm.get((did, "bare_host_halo"), [])
        scr_l = by_dm.get((did, "tag_scrambled"), [])

        holo_max_ip = max([float(r["ipsae"]) for r in holo_l], default=0.0)
        holo_med_ip = statistics.median([float(r["ipsae"]) for r in holo_l]) if holo_l else 0.0
        holo_max_iptm = max([float(r["iptm"]) for r in holo_l], default=0.0)
        holo_med_rmsd = statistics.median([float(r["catcher_ca_rmsd_A"]) for r in holo_l]) if holo_l else 99.0
        holo_med_dnc = statistics.median([float(r["tag_d_nc_A"]) for r in holo_l]) if holo_l else 99.0

        apo1_med_ptm = statistics.median([float(r["ptm"]) for r in apo1_l]) if apo1_l else 0.0
        apo1_med_plddt = statistics.median([float(r["catcher_plddt"]) for r in apo1_l]) if apo1_l else 0.0
        apo_holo_rmsd = apo_holo_rmsd_map.get(did, 99.0)
        best_holo_cif = ""
        if holo_l:
            b_holo = max(holo_l, key=lambda r: float(r["ranking_score"]))
            best_holo_cif = str(b_holo["cif_path"])

        f2_max_ip = max([float(r["ipsae"]) for r in f2_l], default=99.0)
        gfp_max_ip = max([float(r["ipsae_tag"]) for r in gfp_l], default=0.0)
        gfp_med_ip = statistics.median([float(r["ipsae_tag"]) for r in gfp_l]) if gfp_l else 0.0
        gfp_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in gfp_l], default=99.0)
        gfp_max_nt_bsa = max([float(r["nontag_bsa_1sided_A2"]) for r in gfp_l], default=999.0)
        gfp_min_clashes = min([int(r["heavy_clashes_lt2p2A"]) for r in gfp_l if int(r.get("heavy_clashes_lt2p2A", -1)) >= 0], default=99)

        apo2_max_ip = max([float(r["ipsae"]) for r in apo2_l], default=99.0)
        apo2_max_iptm = max([float(r["iptm"]) for r in apo2_l], default=99.0)

        halo_max_ip = max([float(r["ipsae_tag"]) for r in halo_l], default=0.0)
        halo_max_nt = max([float(r["ipsae_nontag_cargo"]) for r in halo_l], default=99.0)

        bgfp_max_ip = max([float(r["ipsae"]) for r in bgfp_l], default=0.0)
        bhalo_max_ip = max([float(r["ipsae"]) for r in bhalo_l], default=0.0)
        scr_med_ip = statistics.median([float(r["ipsae"]) for r in scr_l]) if scr_l else float("nan")

        is_cat = str(d.get("chemistry", "NONE")) != "NONE"
        n_cat_strict, n_cat_near, holo_min_dka, holo_min_dak, holo_min_daa = _compute_catalytic_counts(holo_l)

        apo1x_ok = calibrated_apo1x_ok(
            apo1_med_ptm=apo1_med_ptm,
            apo1_med_plddt=apo1_med_plddt,
            holo_max_ip=holo_max_ip,
            n_cat_strict=n_cat_strict,
            apo_holo_rmsd=apo_holo_rmsd,
        )

        # OVERRIDE 3b: Align pretriad_15_pass, track0_promote, and full_pass to calibrated apo1x gate
        pretriad_15_pass = bool(
            holo_max_ip >= 0.55
            and holo_med_ip >= 0.45
            and holo_med_rmsd <= 2.2
            and holo_med_dnc <= 6.5
            and apo1x_ok
            and gfp_max_ip >= 0.45
            and gfp_max_nt <= 0.10
            and gfp_min_clashes == 0
            and apo2_max_ip <= 0.30
            and apo2_max_iptm <= 0.30
            and halo_max_ip >= 0.65
            and halo_max_nt <= 0.10
            and bgfp_max_ip <= 0.10
            and bhalo_max_ip <= 0.10
            and f2_max_ip < 0.20
        )

        track0_promote = bool(
            holo_max_ip >= 0.65
            and holo_med_rmsd <= 2.2
            and apo1x_ok
            and apo2_max_ip <= 0.30
            and apo2_max_iptm <= 0.25
            and gfp_max_ip >= 0.45
            and gfp_max_nt <= 0.10
            and gfp_min_clashes == 0
            and halo_max_ip >= 0.65
            and halo_max_nt <= 0.10
            and bgfp_max_ip <= 0.10
            and bhalo_max_ip <= 0.10
            and f2_max_ip < 0.20
        )

        max_theta = float(d.get("max_theta_exit_deg", 0.0))
        d_exit_tag = float(d.get("d_exit_tag_A", 0.0))
        if best_holo_cif and Path(best_holo_cif).exists():
            try:
                holo_atoms = parse_structure_atoms(Path(best_holo_cif))
                ex_h = compute_backside_exit_metrics_v5(holo_atoms, "A", "B")
                max_theta = float(ex_h["max_theta_exit_deg"])
                d_exit_tag = float(ex_h["d_exit_tag_A"])
            except Exception:
                pass
        track0_backside_pass = bool(track0_promote and max_theta >= 110.0 and d_exit_tag >= 18.0)

        if is_cat and run_exit_cys and holo_l and apo1_l:
            ab_path = Path(d.get("ab_pdb") or d.get("pdb_path") or d["file"])
            parsed = parse_design_pdb(ab_path)
            lys_pos, asx_pos, glu_pos, _ = _map_triad_positions(d, parsed)
            if lys_pos is not None:
                b_holo = max(holo_l, key=lambda r: float(r["ranking_score"]))
                b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"]))
                triad_obj = {
                    "lys": ["A" if lys_pos[0] == "catcher" else "B", int(lys_pos[1])],
                    "asx": ["A" if asx_pos[0] == "catcher" else "B", int(asx_pos[1])],
                    "acid_base": ["A" if glu_pos[0] == "catcher" else "B", int(glu_pos[1])],
                }
                exit_manifest.append({
                    "id": did,
                    "catcher_chain": "A",
                    "tag_chain": "B",
                    "holo_path": str(Path(b_holo["cif_path"]).parents[1]),
                    "apo_path": str(Path(b_apo["cif_path"]).parents[1]),
                    "af3_chimeric_loop_status": (
                        "PASS"
                        if (gfp_max_ip >= 0.45 and gfp_max_nt <= 0.10 and gfp_min_clashes == 0 and halo_max_ip >= 0.65 and halo_max_nt <= 0.10)
                        else "FAIL"
                    ),
                    "triad": triad_obj,
                })

        cq = cleft_qc_map.get(did, {})
        eq = edge_qc_map.get(did, {})
        design_rows.append({
            "design_id": did,
            "arm": arm_label,
            "track": d.get("track", arm_label),
            "variant": d.get("variant", d.get("subtrack", "")),
            "scaffold_id": d.get("scaffold_id", d.get("bb_id", "")),
            "chemistry": d.get("chemistry", "NONE"),
            "L_c": d.get("L_c", d.get("catcher_len", 0)),
            "tag_seq": d.get("tag_seq", ""),
            "best_holo_cif": best_holo_cif,
            "stage1_gate_pass": int(did in s1_pass_ids),
            "holo_max_ipsae": round(holo_max_ip, 4),
            "holo_med_ipsae": round(holo_med_ip, 4),
            "holo_max_iptm": round(holo_max_iptm, 4),
            "holo_med_ca_rmsd_A": round(holo_med_rmsd, 3),
            "holo_med_tag_d_nc_A": round(holo_med_dnc, 3),
            "n_cat_strict": n_cat_strict,
            "n_cat_near": n_cat_near,
            "holo_min_d_ka_A": round(holo_min_dka, 3),
            "holo_min_d_ak_A": round(holo_min_dak, 3),
            "holo_min_d_aa_A": round(holo_min_daa, 3),
            "apo1x_med_ptm": round(apo1_med_ptm, 4),
            "apo1x_med_plddt": round(apo1_med_plddt, 2),
            "apo_vs_holo_rmsd_A": round(apo_holo_rmsd, 3),
            "free2x_max_ipsae": round(f2_max_ip, 4),
            "loop_gfp_max_ipsae_tag": round(gfp_max_ip, 4),
            "loop_gfp_med_ipsae_tag": round(gfp_med_ip, 4),
            "loop_gfp_max_nontag": round(gfp_max_nt, 4),
            "loop_gfp_max_nontag_bsa": round(gfp_max_nt_bsa, 1),
            "loop_gfp_min_clashes": gfp_min_clashes,
            "apo2x_max_ipsae": round(apo2_max_ip, 4),
            "apo2x_max_iptm": round(apo2_max_iptm, 4),
            "loop_halo_max_ipsae_tag": round(halo_max_ip, 4),
            "loop_halo_max_nontag": round(halo_max_nt, 4),
            "bare_gfp_max_ipsae": round(bgfp_max_ip, 4),
            "bare_halo_max_ipsae": round(bhalo_max_ip, 4),
            "tag_scr_med_ipsae": round(scr_med_ip, 4) if math.isfinite(scr_med_ip) else float("nan"),
            "max_theta_exit_deg": round(max_theta, 2),
            "d_exit_tag_A": round(d_exit_tag, 2),
            "cleft_ok": int(bool(cq.get("cleft_ok", False))) if cq else -1,
            "uncapped_outer_beta_edges": int(eq.get("uncapped_outer_beta_edges", -1)) if eq else -1,
            "pretriad_15_pass": int(pretriad_15_pass),
            "track0_promote": int(track0_promote),
            "track0_backside_pass": int(track0_backside_pass),
            "universal_loop_pass": 0,
            "full_pass": int(pretriad_15_pass) if not is_cat else 0,
            "cloud_md_ready": 0,
        })

    exit_cys_map: Dict[str, Any] = {}
    if exit_manifest and MTGASE_PREP_PYTHON.exists():
        ec_manifest_p = out_root / f"{arm_label}_exit_cys_manifest.json"
        ec_tsv_p = out_root / f"{arm_label}_exit_cys.tsv"
        ec_json_p = out_root / f"{arm_label}_exit_cys.json"
        ec_manifest_p.write_text(json.dumps(exit_manifest, indent=2) + "\n")
        subprocess.run(
            [
                str(MTGASE_PREP_PYTHON),
                str(WAVE4_DIR / "score_universal_exit_and_cys.py"),
                "--input-manifest", str(ec_manifest_p),
                "--out-tsv", str(ec_tsv_p),
                "--out-json", str(ec_json_p),
            ],
            check=True,
        )
        if ec_json_p.exists():
            for rec_ec in json.loads(ec_json_p.read_text()):
                exit_cys_map[rec_ec["id"]] = rec_ec

        for row in design_rows:
            did = row["design_id"]
            ec = exit_cys_map.get(did, {})
            theta_ec = float(ec.get("theta_min_deg", row["max_theta_exit_deg"])) if ec else float(row["max_theta_exit_deg"])
            dmin_ec = float(ec.get("d_min_A", row["d_exit_tag_A"])) if ec else float(row["d_exit_tag_A"])
            cys_tier = str(ec.get("cys_top1_tier", "NONE")) if ec else "NONE"
            dye65_az = int(ec.get("cys_top1_metrics", {}).get("dye65_min_open_az", 0)) if ec else 0
            row["exit_tier"] = ec.get("exit_tier", "")
            row["theta_min_deg_ec"] = round(theta_ec, 2)
            row["d_min_A_ec"] = round(dmin_ec, 2)
            row["cys_top1_res"] = ec.get("cys_top1_res", "")
            row["cys_top1_tier"] = cys_tier
            row["dye65_min_open_az"] = dye65_az
            row["catalytic_pose_ok"] = int(bool(ec.get("catalytic_pose_ok", False))) if ec else 0

            loop_ok = bool(
                row["loop_gfp_max_ipsae_tag"] >= 0.45
                and row["loop_gfp_max_nontag"] <= 0.10
                and row["loop_gfp_min_clashes"] == 0
                and row["loop_halo_max_ipsae_tag"] >= 0.65
                and row["loop_halo_max_nontag"] <= 0.10
                and ((theta_ec >= 110.0 and dmin_ec >= 18.0) or (cys_tier == "GOLD_RK" and dye65_az >= 10))
            )
            row["universal_loop_pass"] = int(loop_ok)
            if row["chemistry"] != "NONE":
                row_apo1x_ok = calibrated_apo1x_ok(
                    apo1_med_ptm=float(row["apo1x_med_ptm"]),
                    apo1_med_plddt=float(row["apo1x_med_plddt"]),
                    holo_max_ip=float(row["holo_max_ipsae"]),
                    n_cat_strict=int(row["n_cat_strict"]),
                    apo_holo_rmsd=float(row["apo_vs_holo_rmsd_A"]),
                )
                full_ok = bool(
                    row["holo_max_ipsae"] >= 0.70
                    and row["holo_med_ca_rmsd_A"] <= 2.2
                    and row_apo1x_ok
                    and row["apo2x_max_ipsae"] <= 0.30
                    and row["apo2x_max_iptm"] <= 0.30
                    and row["free2x_max_ipsae"] < 0.20
                    and row["bare_gfp_max_ipsae"] <= 0.10
                    and row["bare_halo_max_ipsae"] <= 0.10
                    and row["n_cat_strict"] >= 1
                    and loop_ok
                )
                row["full_pass"] = int(full_ok)
                row["cloud_md_ready"] = int(
                    full_ok
                    and row["holo_max_ipsae"] >= 0.75
                    and row["apo2x_max_ipsae"] <= 0.30
                    and row["apo2x_max_iptm"] <= 0.25
                )

    _write_tsv(out_root / f"summary_{arm_label}_design_level.tsv", design_rows)
    return all_af3_rows, design_rows, exit_cys_map
