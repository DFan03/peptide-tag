#!/usr/bin/env python3
"""Wave-5C v5.2 shared utilities implementing Round 13B Overrides BCO-1..BCO-7."""

from __future__ import annotations

import csv
import json
import math
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5B_DIR = REPO_ROOT / "scripts" / "wave5b_v51"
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
    str(WAVE5B_DIR),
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
from common_wave4b import DEFAULT_REF_PDB_DIR, WT_HALO, WT_SFGFP_238  # noqa: E402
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
    _map_triad_for_mode,
    _map_triad_positions,
    _measure_tag_d_nc,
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
from common_wave5b import calibrated_apo1x_ok, evaluate_stage1_gate  # noqa: E402
from install_triad_on_binder_v43 import _build_apo_bias_for_res, _merge_bias  # noqa: E402
from multistate_mpnn_v31 import compute_apo_soluble_log_probs, write_apo_catcher_pdb  # noqa: E402
from run_af3_controls_r2 import (  # noqa: E402
    AA3TO1,
    AF3_DB_DIR,
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
    run_msa_for_sequence,
    seq_sha12,
)
from run_af3_pilot40_validation import (  # noqa: E402
    _extract_chain_ca,
    assemble_pilot40_jsons,
    kabsch_ca_rmsd,
    parse_design_pdb,
    run_pending_inference,
)
from run_af3_stageAB_reanchor import (  # noqa: E402
    _nw_align_pairs,
    compute_core_rg_and_plddt,
    compute_strict_triad_metrics,
    compute_two_chain_bsa,
    parse_cif_atom_plddt_by_residue,
)
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402
from run_wave4_funnel import (  # noqa: E402
    check_outer_beta_edge_gatekeepers,
    evaluate_apo_cleft_openness,
    make_periodicity_preserving_scramble,
)
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    THREE_TO_ONE,
    compute_charge_and_pi,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    compute_bounded_interface_and_apo,
    compute_fast_atom_sasa,
    evaluate_two_tier_fto,
)

# BCO-3: Canonical continuous 1HZH Chain H Fc (CH2-CH3, Kabat A244..K478, 217 aa)
WT_1HZH_FC_217 = (
    "APELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK"
)
assert len(WT_1HZH_FC_217) == 217
assert WT_1HZH_FC_217[169] == "S"  # 1-based idx 170 = Kabat S428

WAVE5C_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/wave5c_v52")
WAVE5C_MSA_CACHE = WAVE5C_OUT_ROOT / "msa_cache"

DEFAULT_1HZH_PDB = Path("<DATA_ROOT>/peptide_tag/reference/structures/1HZH.pdb")
if not DEFAULT_1HZH_PDB.exists():
    local_1hzh = REPO_ROOT / "reference" / "structures" / "1HZH.pdb"
    if local_1hzh.exists():
        DEFAULT_1HZH_PDB = local_1hzh

GLYCAN_RESNAMES = {"NAG", "MAN", "FUC", "GAL", "BMA", "NDG", "SIA"}


def prepare_wt_host_msas_v5c(
    jobs: Sequence[Dict[str, Any]],
    msa_roots: Optional[Sequence[Path]] = None,
    write_cache_dir: Path = WAVE5C_MSA_CACHE,
    jackhmmer_cpus: int = 8,
) -> Dict[str, str]:
    """Load WT host MSAs from existing cache dirs (0s for WT_SFGFP_238) or run jackhmmer 1x into wave5c_v52/msa_cache."""
    search_roots = list(msa_roots) if msa_roots is not None else [DEFAULT_MSA_CACHE, write_cache_dir]
    wt_msas: Dict[str, str] = {}
    write_cache_dir.mkdir(parents=True, exist_ok=True)
    for j in jobs:
        wt_seq = j.get("wt_host_seq")
        if not wt_seq:
            continue
        sha = seq_sha12(wt_seq)
        if sha in wt_msas:
            continue
        found_json: Optional[Path] = None
        for r in search_roots:
            cand = r / sha / f"msa_{sha}" / f"msa_{sha}_data.json"
            done = r / sha / f".done_msa_{sha}"
            if done.exists() and cand.exists():
                found_json = cand
                break
        if found_json is None:
            found_json = run_msa_for_sequence(sha, wt_seq, write_cache_dir, jackhmmer_n_cpu=jackhmmer_cpus)
        d = json.loads(found_json.read_text())
        wt_msas[sha] = d["sequences"][0]["protein"]["unpairedMsa"]
    return wt_msas


def build_wave5c_af3_jobs(
    designs: Sequence[Dict[str, Any]],
    modes: Sequence[str],
) -> List[Dict[str, Any]]:
    """Build Wave-5C AF3 jobs honoring BCO-2 (sfGFP-172/22 GGGGS), BCO-3 (1HZH Fc), and BCO-4 (linker_pad)."""
    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(designs, 1):
        did = str(row["design_id"])
        ab_path = Path(row.get("ab_pdb") or row.get("pdb_path") or row["file"])
        parsed = parse_design_pdb(ab_path)
        c_seq = parsed["catcher_seq"]
        t_seq = parsed["tag_seq"]
        lys_pos, asx_pos, glu_pos, meta = _map_triad_positions(row, parsed)
        chem = str(row.get("chemistry") or (meta.get("chemistry") if meta else "NONE") or "NONE")

        base = {
            "design_idx": idx,
            "design_id": did,
            "arm": row.get("arm", row.get("track", "")),
            "branch": row.get("branch", row.get("variant", "")),
            "generator": row.get("generator", row.get("track", "")),
            "subtrack": row.get("subtrack", row.get("variant", "")),
            "chemistry": chem,
            "mode": "catalytic" if chem != "NONE" else "pre_triad",
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": bool(row.get("strict_pass", False)),
            "linker_pad": (0, 0),
        }

        if "apo1x" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__apo1x",
                "eval_mode": "apo1x",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq)],
                "chain_msa_modes": ["single_seq"],
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "holo" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__holo",
                "eval_mode": "holo",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", t_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": _map_triad_for_mode(lys_pos, "A", "B", 0),
                "asx": _map_triad_for_mode(asx_pos, "A", "B", 0),
                "glu": _map_triad_for_mode(glu_pos, "A", "B", 0),
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "free_2x" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__free_2x",
                "eval_mode": "free_2x",
                "msa_mode": "single_seq",
                "chains": [("A", t_seq), ("B", t_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "apo2x" in modes:
            jobs.append({
                **base,
                "job_id": f"{did}__apo2x",
                "eval_mode": "apo2x",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", c_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
        if "loop_gfp" in modes:
            gfp_seq = WT_SFGFP_238[:172] + "GS" + t_seq + "SG" + WT_SFGFP_238[172:]
            jobs.append({
                **base,
                "job_id": f"{did}__loop_gfp",
                "eval_mode": "loop_gfp",
                "msa_mode": "chimeric_msa",
                "chains": [("A", gfp_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_SFGFP_238,
                "prefix_len": 172,
                "msa_insert_len": len(gfp_seq) - len(WT_SFGFP_238),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", 174),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", 174),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", 174),
                "host": "gfp", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (175, 174 + len(t_seq)),
                "linker_pad": (2, 2),
            })
        if "loop_gfp_172_GGGGS" in modes:
            gfp_172_seq = WT_SFGFP_238[:172] + "GGGGS" + t_seq + "GGGGS" + WT_SFGFP_238[172:]
            tag_off = 177
            jobs.append({
                **base,
                "job_id": f"{did}__loop_gfp_172_GGGGS",
                "eval_mode": "loop_gfp_172_GGGGS",
                "msa_mode": "chimeric_msa",
                "chains": [("A", gfp_172_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_SFGFP_238,
                "prefix_len": 172,
                "msa_insert_len": 10 + len(t_seq),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_off),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_off),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_off),
                "host": "gfp", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (tag_off + 1, tag_off + len(t_seq)),
                "linker_pad": (5, 5),
            })
        if "loop_gfp_22_GGGGS" in modes:
            gfp_22_seq = WT_SFGFP_238[:22] + "GGGGS" + t_seq + "GGGGS" + WT_SFGFP_238[22:]
            assert gfp_22_seq == SFGFP_LOOPA_PREFIX + t_seq + SFGFP_LOOPA_SUFFIX
            tag_off = 27
            jobs.append({
                **base,
                "job_id": f"{did}__loop_gfp_22_GGGGS",
                "eval_mode": "loop_gfp_22_GGGGS",
                "msa_mode": "chimeric_msa",
                "chains": [("A", gfp_22_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_SFGFP_238,
                "prefix_len": 22,
                "msa_insert_len": 10 + len(t_seq),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_off),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_off),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_off),
                "host": "gfp", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (tag_off + 1, tag_off + len(t_seq)),
                "linker_pad": (5, 5),
            })
        if "loop_halo" in modes:
            halo_seq = HALOTAG7SS_PREFIX + t_seq + HALOTAG7SS_SUFFIX
            h_start = len(HALOTAG7SS_PREFIX)
            h_wt_prefix_len = h_start - 6
            jobs.append({
                **base,
                "job_id": f"{did}__loop_halo",
                "eval_mode": "loop_halo",
                "msa_mode": "chimeric_msa",
                "chains": [("A", halo_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_HALO,
                "prefix_len": h_wt_prefix_len,
                "msa_insert_len": len(halo_seq) - len(WT_HALO),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", h_start),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", h_start),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", h_start),
                "host": "halo", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (h_start + 1, h_start + len(t_seq)),
                "linker_pad": (6, 6),
            })
        if "igg_ch3_s428_GGGGS" in modes:
            ch3_seq = WT_1HZH_FC_217[:170] + "GGGGS" + t_seq + "GGGGS" + WT_1HZH_FC_217[170:]
            tag_off = 175
            jobs.append({
                **base,
                "job_id": f"{did}__igg_ch3_s428_GGGGS",
                "eval_mode": "igg_ch3_s428_GGGGS",
                "msa_mode": "chimeric_msa",
                "chains": [("A", ch3_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_1HZH_FC_217,
                "prefix_len": 170,
                "msa_insert_len": 10 + len(t_seq),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_off),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_off),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_off),
                "host": "igg_fc", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (tag_off + 1, tag_off + len(t_seq)),
                "linker_pad": (5, 5),
            })
        if "igg_hc_c" in modes:
            hcc_seq = WT_1HZH_FC_217 + "GGGGS" + t_seq
            tag_off = 222
            jobs.append({
                **base,
                "job_id": f"{did}__igg_hc_c",
                "eval_mode": "igg_hc_c",
                "msa_mode": "chimeric_msa",
                "chains": [("A", hcc_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": WT_1HZH_FC_217,
                "prefix_len": 217,
                "msa_insert_len": 5 + len(t_seq),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_off),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_off),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_off),
                "host": "igg_fc", "host_chain": "A", "catcher_chain": "B",
                "insert_range": (tag_off + 1, tag_off + len(t_seq)),
                "linker_pad": (5, 0),
            })
        for hname, wt_seq in (("gfp", WT_SFGFP_238), ("halo", WT_HALO)):
            if f"bare_host_{hname}" not in modes:
                continue
            jobs.append({
                **base,
                "job_id": f"{did}__bare_host_{hname}",
                "eval_mode": f"bare_host_{hname}",
                "msa_mode": "chimeric_msa",
                "chains": [("A", wt_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": wt_seq,
                "prefix_len": 0,
                "msa_insert_len": 0,
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "B", "insert_range": None,
            })
        if "tag_scrambled" in modes:
            t_map = parsed["tag_res_to_1based"]
            cat_tag_r = meta.get("cat_tag_res") if meta else row.get("cat_tag_res")
            cat_idx0 = (t_map[int(cat_tag_r)] - 1) if (cat_tag_r is not None and int(cat_tag_r) in t_map) else 5
            tmpl_meta = row.get("tag_template_meta") or H2_TEMPLATE_META
            t_scr = make_periodicity_preserving_scramble(t_seq, tmpl_meta, cat_idx0, seed=42 + idx)
            jobs.append({
                **base,
                "job_id": f"{did}__tag_scrambled",
                "eval_mode": "tag_scrambled",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", t_scr)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": None, "asx": None, "glu": None,
                "host": None, "host_chain": None, "catcher_chain": "A", "insert_range": None,
            })
    return jobs


def score_af3_loop_v5c(
    confidences_json: Path,
    cif_path: Path,
    host: str,
    host_chain: str,
    catcher_chain: str,
    tag_range_1based: Tuple[int, int],
    linker_pad: Tuple[int, int] = (2, 2),
    cal_json: Path = DEFAULT_CAL_JSON,
) -> Dict[str, Any]:
    """BCO-4: Tag-restricted ipSAE_tag & non-Tag host PAE/BSA excluding explicit (pad_l, pad_r) linker flanks."""
    floors = {"halo": 0.3781, "gfp": 0.2500, "igg_fc": 0.3500}
    if cal_json.exists():
        cal = json.loads(cal_json.read_text())
        lf = cal.get("calibration_1b_loop_ipsae_tag_and_nontag_bsa", {}).get("locked_floors", {})
        if "halo_from_top_ranking" in lf:
            floors["halo"] = float(lf["halo_from_top_ranking"])
        if "gfp_from_top_ranking" in lf:
            floors["gfp"] = float(lf["gfp_from_top_ranking"])

    cf = json.loads(confidences_json.read_text())
    pae = np.asarray(cf["pae"], dtype=float)
    tc = np.asarray(cf["token_chain_ids"])
    tr = np.asarray(cf["token_res_ids"], dtype=int)
    lo, hi = tag_range_1based
    pad_l, pad_r = linker_pad
    excl_lo = lo - int(pad_l)
    excl_hi = hi + int(pad_r)

    c_idx = np.where(tc == catcher_chain)[0]
    t_idx = np.where((tc == host_chain) & (tr >= lo) & (tr <= hi))[0]
    h_nontag_idx = np.where((tc == host_chain) & ((tr < excl_lo) | (tr > excl_hi)))[0]

    def _dir(src: np.ndarray, dst: np.ndarray, cutoff: float = 10.0) -> float:
        if len(src) == 0 or len(dst) == 0:
            return 0.0
        sub = pae[np.ix_(src, dst)]
        best = 0.0
        for row in sub:
            mask = row < cutoff
            n_i = int(np.sum(mask))
            if n_i == 0:
                continue
            d0 = max(1.0, 1.24 * ((n_i - 15) ** (1.0 / 3.0)) - 1.8) if n_i > 27 else 1.0
            sc = float(np.mean(1.0 / (1.0 + (row[mask] / d0) ** 2)))
            best = max(best, sc)
        return best

    ipsae_tag = max(_dir(c_idx, t_idx), _dir(t_idx, c_idx))
    ipsae_nontag_cargo = max(_dir(c_idx, h_nontag_idx), _dir(h_nontag_idx, c_idx))

    atoms = parse_structure_atoms(cif_path)
    host_nontag = [
        a for a in atoms
        if a["chain"] == host_chain and not a["is_het"] and not (excl_lo <= int(a["resseq"]) <= excl_hi)
    ]
    cat_atoms = [a for a in atoms if a["chain"] == catcher_chain and not a["is_het"]]
    sa_h = float(np.sum(compute_fast_atom_sasa(host_nontag))) if host_nontag else 0.0
    sa_c = float(np.sum(compute_fast_atom_sasa(cat_atoms))) if cat_atoms else 0.0
    sa_hc = float(np.sum(compute_fast_atom_sasa(host_nontag + cat_atoms))) if (host_nontag and cat_atoms) else (sa_h + sa_c)
    nontag_bsa_1sided = 0.5 * (sa_h + sa_c - sa_hc)
    floor_req = floors.get(host.lower(), 0.30)

    return {
        "host": host,
        "ipsae_tag": round(ipsae_tag, 4),
        "ipsae_tag_floor": round(floor_req, 4),
        "ipsae_nontag_cargo": round(ipsae_nontag_cargo, 4),
        "nontag_bsa_1sided_A2": round(nontag_bsa_1sided, 2),
        "af3_loop_pass": bool(ipsae_tag >= floor_req and ipsae_nontag_cargo <= 0.10 and nontag_bsa_1sided <= 650.0),
    }


def _load_1hzh_reference(pdb_path: Path = DEFAULT_1HZH_PDB) -> Dict[str, Any]:
    """Load 1HZH.pdb Chain H Fc (244..478) CA + CDR/FcRn/partner+glycan coordinates."""
    st = PDBParser(QUIET=True).get_structure("1hzh", str(pdb_path))[0]
    fc_seq_chars: List[str] = []
    fc_ca: List[np.ndarray] = []
    cdr_pts: List[np.ndarray] = []
    fcrn_pts: List[np.ndarray] = []
    partner_glycan_pts: List[np.ndarray] = []

    for ch in st:
        cname = ch.id
        if cname not in ("H", "K", "L", "M", "A", "B"):
            continue
        for res in ch:
            het_flag, resnum, _ = res.id
            rname = res.resname.strip()
            is_aa = (het_flag == " ") and (rname in AA3TO1)
            is_gly = (cname in ("A", "B")) and (rname in GLYCAN_RESNAMES)
            if not (is_aa or is_gly):
                continue
            heavy = np.asarray(
                [a.get_coord() for a in res if (a.element or a.get_name()[0]).strip().upper() != "H"],
                dtype=float,
            )
            if len(heavy) == 0:
                continue
            if cname == "H" and is_aa and 244 <= int(resnum) <= 478 and "CA" in res:
                fc_seq_chars.append(AA3TO1[rname])
                fc_ca.append(np.asarray(res["CA"].get_coord(), dtype=float))
            if cname in ("H", "K") and is_aa:
                if (31 <= resnum <= 35) or (50 <= resnum <= 65) or (95 <= resnum <= 102):
                    cdr_pts.append(heavy)
                if (265 <= resnum <= 269) or (329 <= resnum <= 333) or (462 <= resnum <= 467):
                    fcrn_pts.append(heavy)
            elif cname in ("L", "M") and is_aa:
                if (24 <= resnum <= 34) or (50 <= resnum <= 56) or (89 <= resnum <= 97):
                    cdr_pts.append(heavy)
            if (cname == "K" and is_aa) or is_gly:
                partner_glycan_pts.append(heavy)

    return {
        "fc_seq": "".join(fc_seq_chars),
        "fc_ca": np.asarray(fc_ca, dtype=float),
        "cdr_xyz": np.vstack(cdr_pts),
        "fcrn_xyz": np.vstack(fcrn_pts),
        "partner_glycan_xyz": np.vstack(partner_glycan_pts),
    }


def _load_crystal_host_seq_ca_v5c(host: str) -> Tuple[str, np.ndarray]:
    if host == "igg_fc":
        ref = _load_1hzh_reference()
        return ref["fc_seq"], ref["fc_ca"]
    pdb_id = "5y2y" if host == "halo" else "2b3p"
    cif_path = Path(AF3_DB_DIR) / "mmcif_files" / f"{pdb_id}.cif"
    if not cif_path.exists():
        return "", np.zeros((0, 3), dtype=float)
    chains = parse_mmcif_chains(cif_path)
    if "A" not in chains:
        return "", np.zeros((0, 3), dtype=float)
    seq_chars, ca_coords = [], []
    for res in chains["A"]:
        if "CA" not in res["atoms"]:
            continue
        seq_chars.append(AA3TO1.get(res["resname"].strip().upper(), "X"))
        ca_coords.append(res["atoms"]["CA"][0])
    return "".join(seq_chars), np.asarray(ca_coords, dtype=float)


def compute_flank_aligned_host_metrics_v5c(
    chains_struct: Dict[str, List[Dict[str, Any]]],
    host: str,
    host_chain: str,
    catcher_chain: str,
    insert_range: Tuple[int, int],
    linker_pad: Tuple[int, int],
    host_ref_cache: Dict[str, Any],
) -> Dict[str, Any]:
    """BCO-3 + BCO-4: Linker-masked host_core_rmsd_A, heavy clashes, and 1HZH intact IgG1 Kabsch clearance."""
    out: Dict[str, Any] = {
        "host_core_rmsd_A": float("nan"),
        "heavy_clashes_lt2p2A": -1,
        "igg_d_cdr_A": float("nan"),
        "igg_d_fcrn_A": float("nan"),
        "igg_partner_glycan_clashes": -1,
    }
    if host_chain not in chains_struct or catcher_chain not in chains_struct:
        return out

    c_atoms = [
        coord
        for res in chains_struct[catcher_chain]
        for _, (coord, elem) in res["atoms"].items()
        if elem != "H"
    ]
    h_res_list = chains_struct[host_chain]
    ins_lo, ins_hi = insert_range
    pad_l, pad_r = linker_pad
    excl_clash_lo = ins_lo - int(pad_l)
    excl_clash_hi = ins_hi + int(pad_r)

    h_host_atoms = []
    for idx_1, res in enumerate(h_res_list, 1):
        if excl_clash_lo <= idx_1 <= excl_clash_hi:
            continue
        for _, (coord, elem) in res["atoms"].items():
            if elem != "H":
                h_host_atoms.append(coord)

    n_clashes = 0
    if c_atoms and h_host_atoms:
        c_xyz = np.asarray(c_atoms, dtype=float)
        h_xyz = np.asarray(h_host_atoms, dtype=float)
        dmat = np.linalg.norm(c_xyz[:, None, :] - h_xyz[None, :, :], axis=2)
        n_clashes = int(np.sum(dmat < 2.2))
    out["heavy_clashes_lt2p2A"] = n_clashes

    if host not in host_ref_cache:
        host_ref_cache[host] = _load_crystal_host_seq_ca_v5c(host)
    ref_seq, ref_ca = host_ref_cache[host]
    if not ref_seq:
        return out

    mob_chars, mob_ca, mob_1based = [], [], []
    for idx_1, res in enumerate(h_res_list, 1):
        if "CA" not in res["atoms"]:
            continue
        mob_chars.append(AA3TO1.get(res["resname"].strip().upper(), "X"))
        mob_ca.append(res["atoms"]["CA"][0])
        mob_1based.append(idx_1)
    mob_seq = "".join(mob_chars)
    mob_ca_arr = np.asarray(mob_ca, dtype=float)

    excl_rmsd_lo = excl_clash_lo - 2
    excl_rmsd_hi = excl_clash_hi + 2

    pairs = _nw_align_pairs(ref_seq, mob_seq)
    ref_pts, mob_pts = [], []
    for ri, mi in pairs:
        if excl_rmsd_lo <= mob_1based[mi] <= excl_rmsd_hi:
            continue
        if ref_seq[ri] == "X" or mob_seq[mi] == "X" or ref_seq[ri] != mob_seq[mi]:
            continue
        ref_pts.append(ref_ca[ri])
        mob_pts.append(mob_ca_arr[mi])

    if len(ref_pts) < 20:
        return out
    p = np.asarray(mob_pts, dtype=float)
    q = np.asarray(ref_pts, dtype=float)
    p_mean = p.mean(axis=0)
    q_mean = q.mean(axis=0)
    p_c = p - p_mean
    q_c = q - q_mean
    u, _, vt = np.linalg.svd(p_c.T @ q_c)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    rmsd = float(np.sqrt(np.mean(np.sum((p_c @ r.T - q_c) ** 2, axis=1))))
    out["host_core_rmsd_A"] = rmsd

    if host == "igg_fc" and c_atoms:
        if "1hzh_full" not in host_ref_cache:
            host_ref_cache["1hzh_full"] = _load_1hzh_reference()
        igg_ref = host_ref_cache["1hzh_full"]
        c_xyz = np.asarray(c_atoms, dtype=float)
        c_on_1hzh = (c_xyz - p_mean[None, :]) @ r.T + q_mean[None, :]
        d_cdr = float(np.min(np.linalg.norm(c_on_1hzh[:, None, :] - igg_ref["cdr_xyz"][None, :, :], axis=2)))
        d_fcrn = float(np.min(np.linalg.norm(c_on_1hzh[:, None, :] - igg_ref["fcrn_xyz"][None, :, :], axis=2)))
        d_pg = np.linalg.norm(c_on_1hzh[:, None, :] - igg_ref["partner_glycan_xyz"][None, :, :], axis=2)
        out["igg_d_cdr_A"] = round(d_cdr, 2)
        out["igg_d_fcrn_A"] = round(d_fcrn, 2)
        out["igg_partner_glycan_clashes"] = int(np.sum(d_pg < 2.2))

    return out


def _execute_and_score_af3_jobs_v5c(
    jobs: List[Dict[str, Any]],
    af3_root: Path,
    jax_cache_dir: Path,
    cal_json: Path,
    gpu_device: int = 0,
    seeds: Optional[List[int]] = None,
    num_samples: int = 5,
    apo1x_rg_ref: Optional[Dict[str, float]] = None,
    msa_roots: Optional[Sequence[Path]] = None,
    write_msa_dir: Path = WAVE5C_MSA_CACHE,
) -> List[Dict[str, Any]]:
    if seeds is None:
        seeds = [101]
    af3_root.mkdir(parents=True, exist_ok=True)
    assembled_dir = af3_root / "assembled_jsons"
    pending_dir = af3_root / "pending_jsons"
    pred_dir = af3_root / "preds"

    wt_msas = prepare_wt_host_msas_v5c(
        jobs, msa_roots=msa_roots, write_cache_dir=write_msa_dir, jackhmmer_cpus=8
    )
    assemble_pilot40_jsons(jobs, wt_msas, assembled_dir, seeds=seeds)
    run_pending_inference(
        jobs,
        assembled_dir,
        pending_dir,
        pred_dir,
        jax_cache_dir,
        seeds=seeds,
        num_samples=num_samples,
        gpu_device=gpu_device,
        skip_existing=True,
    )

    host_ref_cache: Dict[str, Any] = {}
    af3_rows: List[Dict[str, Any]] = []
    for job in jobs:
        jid = job["job_id"]
        job_out = pred_dir / jid
        if not job_out.exists():
            continue
        for sample_label, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue

            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            token_chains = list(cf["token_chain_ids"])
            atom_plddts = np.asarray(cf["atom_plddts"], dtype=float)

            ptm = float(sc.get("ptm", float("nan")))
            iptm_raw = sc.get("iptm", None)
            iptm = float(iptm_raw) if iptm_raw is not None else 0.0
            ranking_score = float(sc.get("ranking_score", float("nan")))
            frac_dis = float(sc.get("fraction_disordered", float("nan")))
            has_clash = bool(sc.get("has_clash", False))
            mean_plddt = float(np.mean(atom_plddts)) if len(atom_plddts) > 0 else float("nan")

            chains_uniq = sorted(set(token_chains))
            if len(chains_uniq) >= 2:
                ch_arr = np.array(token_chains)
                inter_mask = ch_arr[:, None] != ch_arr[None, :]
                min_pae_inter = float(np.min(pae[inter_mask]))
                ipsae = compute_dunbrack_ipsae(pae, token_chains, cutoff=10.0)
            else:
                min_pae_inter = float("nan")
                ipsae = 0.0

            chains_struct = parse_mmcif_chains(cif_f)
            res_plddt_map = parse_cif_atom_plddt_by_residue(cif_f, cf)
            rg_map, ch_plddt_map = compute_core_rg_and_plddt(
                chains_struct, res_plddt_map, plddt_thresh=70.0
            )
            catcher_ch = job["catcher_chain"]
            catcher_plddt = ch_plddt_map.get(catcher_ch, float("nan"))
            rg_core_a = rg_map.get("A", float("nan"))
            rg_core_b = rg_map.get("B", float("nan"))
            af3_catcher_ca = _extract_chain_ca(chains_struct, catcher_ch)
            catcher_ca_rmsd = kabsch_ca_rmsd(af3_catcher_ca, job["design_ca"])

            bsa_total, hyd_bsa = (
                compute_two_chain_bsa(chains_struct)
                if len(chains_uniq) >= 2
                else (float("nan"), float("nan"))
            )
            triad = (
                compute_strict_triad_metrics(chains_struct, job["lys"], job["asx"], job["glu"])
                if job["lys"] is not None
                else {
                    "triad_valid": False,
                    "d_lys_asx_A": float("nan"),
                    "d_glu_lys_A": float("nan"),
                    "d_glu_asx_A": float("nan"),
                    "glu_reach_min_A": float("nan"),
                    "glu_reach_max_A": float("nan"),
                    "burgi_dunitz_deg": float("nan"),
                    "n_cat_lt5A": 0,
                }
            )

            host_rmsd = float("nan")
            heavy_clashes = -1
            igg_d_cdr = float("nan")
            igg_d_fcrn = float("nan")
            igg_pg_clashes = -1
            ipsae_tag = ipsae if job["eval_mode"] == "holo" else float("nan")
            ipsae_tag_floor = float("nan")
            ipsae_nontag_cargo = float("nan")
            nontag_bsa_1sided = float("nan")
            af3_loop_pass: Any = ""

            if job["host"] is not None and job["insert_range"] is not None:
                lpad = tuple(job.get("linker_pad", (2, 2)))
                hm = compute_flank_aligned_host_metrics_v5c(
                    chains_struct,
                    job["host"],
                    job["host_chain"],
                    catcher_ch,
                    job["insert_range"],
                    lpad,  # type: ignore[arg-type]
                    host_ref_cache,
                )
                host_rmsd = float(hm["host_core_rmsd_A"])
                heavy_clashes = int(hm["heavy_clashes_lt2p2A"])
                igg_d_cdr = float(hm["igg_d_cdr_A"])
                igg_d_fcrn = float(hm["igg_d_fcrn_A"])
                igg_pg_clashes = int(hm["igg_partner_glycan_clashes"])

                loop_m = score_af3_loop_v5c(
                    conf_f,
                    cif_f,
                    host=job["host"],
                    host_chain=job["host_chain"],
                    catcher_chain=catcher_ch,
                    tag_range_1based=job["insert_range"],
                    linker_pad=lpad,  # type: ignore[arg-type]
                    cal_json=cal_json,
                )
                ipsae_tag = float(loop_m["ipsae_tag"])
                ipsae_tag_floor = float(loop_m["ipsae_tag_floor"])
                ipsae_nontag_cargo = float(loop_m["ipsae_nontag_cargo"])
                nontag_bsa_1sided = float(loop_m["nontag_bsa_1sided_A2"])
                af3_loop_pass = int(bool(loop_m["af3_loop_pass"]))

            rg_ratio = float("nan")
            if job["eval_mode"] == "apo2x" and apo1x_rg_ref is not None:
                denom = apo1x_rg_ref.get(job["design_id"], float("nan"))
                num = max(rg_core_a, rg_core_b)
                if math.isfinite(denom) and denom > 0 and math.isfinite(num):
                    rg_ratio = num / denom

            af3_rows.append({
                "design_idx": job["design_idx"],
                "design_id": job["design_id"],
                "arm": job["arm"],
                "branch": job["branch"],
                "generator": job["generator"],
                "subtrack": job["subtrack"],
                "chemistry": job["chemistry"],
                "mode": job["mode"],
                "pass_all_pre_af3": int(job["pass_all_pre_af3"]),
                "eval_mode": job["eval_mode"],
                "msa_mode": job["msa_mode"],
                "job_id": jid,
                "sample": sample_label,
                "catcher_len": job["catcher_len"],
                "tag_len": job["tag_len"],
                "ptm": ptm,
                "iptm": iptm,
                "ipsae": ipsae,
                "ipsae_tag": ipsae_tag,
                "ipsae_tag_floor": ipsae_tag_floor,
                "ipsae_nontag_cargo": ipsae_nontag_cargo,
                "nontag_bsa_1sided_A2": nontag_bsa_1sided,
                "af3_loop_pass": af3_loop_pass,
                "ranking_score": ranking_score,
                "fraction_disordered": frac_dis,
                "has_clash": int(has_clash),
                "mean_plddt": mean_plddt,
                "catcher_plddt": catcher_plddt,
                "catcher_ca_rmsd_A": catcher_ca_rmsd,
                "min_pae_inter": min_pae_inter,
                "triad_valid": int(triad["triad_valid"]),
                "d_lys_asx_A": triad["d_lys_asx_A"],
                "d_glu_lys_A": triad["d_glu_lys_A"],
                "d_glu_asx_A": triad["d_glu_asx_A"],
                "glu_reach_min_A": triad["glu_reach_min_A"],
                "glu_reach_max_A": triad["glu_reach_max_A"],
                "burgi_dunitz_deg": triad["burgi_dunitz_deg"],
                "n_cat_lt5A": triad["n_cat_lt5A"],
                "host_core_rmsd_A": host_rmsd,
                "heavy_clashes_lt2p2A": heavy_clashes,
                "igg_d_cdr_A": igg_d_cdr,
                "igg_d_fcrn_A": igg_d_fcrn,
                "igg_partner_glycan_clashes": igg_pg_clashes,
                "bsa_total_A2": bsa_total,
                "interchain_hyd_bsa_A2": hyd_bsa,
                "rg_core_A": rg_core_a,
                "rg_core_B": rg_core_b,
                "rg_ratio_core": rg_ratio,
                "cif_path": str(cif_f),
            })
    return af3_rows


def run_surfmpnn_v2_outer_only_v5c(
    ab_pdb: Path,
    out_dir: Path,
    seed: int,
    orig_c_seq: str,
    num_batches: int = 4,
    batch_size: int = 4,
    temp: float = 0.10,
    apo_weight: float = 0.65,
    extra_fixed_res: Optional[Sequence[int]] = None,
    cat_tag_idx0: int = 12,
    full_pdb: Optional[Path] = None,
) -> Dict[str, Any]:
    """BCO-5 / BCO-6 outer-only surfMPNN_v2 with explicit extra_fixed_res and FTO assertion."""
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

    locked_set = set(extra_fixed_res or [])
    fixed_pos: List[str] = [f"B{r}" for r in t_rnums]
    unlocked_c: List[int] = []
    frozen_inside_5p5: List[int] = []
    omit_per_res: Dict[str, str] = {}
    bias_per_res: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        pts = np.asarray(res_pts[rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        ra_a = rasa_apo.get(rn, 0.0)
        if (rn in locked_set) or (ra_a < 0.15) or (d_tag <= 5.5):
            fixed_pos.append(f"A{rn}")
            if d_tag <= 5.5:
                frozen_inside_5p5.append(rn)
            continue

        unlocked_c.append(rn)
        omit_str = "CWF" if (d_tag <= 6.0 and ra_a >= 0.10) else "C"
        if res_aa.get(rn + 2) in ("S", "T") or (rn + 2 in c_rnums and rasa_apo.get(rn + 2, 0.0) >= 0.15):
            omit_str += "N"
        omit_per_res[f"A{rn}"] = "".join(sorted(set(omit_str)))
        if ra_a >= 0.30:
            b_base = {"D": 0.40, "E": 0.40, "K": -0.30, "R": -0.30, "W": -0.50, "F": -0.50, "N": -2.0}
        else:
            b_base = {"N": -2.0}
        bias_per_res[f"A{rn}"] = _merge_bias(b_base, _build_apo_bias_for_res(lp_apo, rn, apo_weight=apo_weight))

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
        "--number_of_packs_per_design", "1",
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
        if "C" in c_new or "C" in t_new or re_has_sequon(c_new):
            continue
        if (c_new, t_new) in seen:
            continue
        seen.add((c_new, t_new))

        if any(c_new[rn - 1] != orig_c_seq[rn - 1] for rn in frozen_inside_5p5):
            continue
        if any(c_new[rn - 1] != orig_c_seq[rn - 1] for rn in locked_set):
            continue

        at_p = parse_structure_atoms(p)
        ca_c = np.asarray([a["xyz"] for a in at_p if a["chain"] == "A" and a["atom"] == "CA"], dtype=np.float64)
        fto_fast = evaluate_two_tier_fto(c_new, ca_c, t_new, ref_pdb_dir=None, tm_cap=0.45, cat_tag_idx0=cat_tag_idx0)
        if not (
            fto_fast["catcher_fto_pass"]
            and needleman_wunsch_identity(c_new, ubq_seq) < 0.25
            and max_sliding_window_id(c_new, ubq_seq, 30) < 0.35
            and max(needleman_wunsch_identity(c_new, b) for b in BLACKLIST_CATCHERS.values()) < 0.30
        ):
            continue

        new_full_str = ""
        if full_pdb is not None and full_pdb.exists():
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
            new_full_str = str(new_full)
        else:
            new_full = None

        sc = score_split_complex_wave5(
            p,
            new_full,
            ref_pdb_dir=DEFAULT_REF_PDB_DIR,
            bb_hbs_min=5,
            min_core_np=0,
            cat_tag_idx0=cat_tag_idx0,
        )
        if not sc.get("catcher_fto_pass_twotier", False):
            continue
        _, pi_m = compute_charge_and_pi(c_new)
        candidates.append({
            "ab_pdb": str(p),
            "full_pdb": new_full_str,
            "file": str(p),
            "pI": round(pi_m, 2),
            "unlocked_c_resnums": unlocked_c,
            "frozen_inside_5p5_resnums": frozen_inside_5p5,
            **sc,
        })

    return {
        "unlocked_c_resnums": unlocked_c,
        "frozen_inside_5p5_resnums": frozen_inside_5p5,
        "candidates": candidates,
    }


def re_has_sequon(seq: str) -> bool:
    import re
    return bool(re.search(r"N[^P][STC]", seq))


def run_wave5c_af3_funnel(
    designs: List[Dict[str, Any]],
    out_root: Path,
    arm_label: str,
    jax_cache_dir: Path = DEFAULT_JAX_CACHE,
    cal_json: Path = DEFAULT_CAL_JSON,
    gpu_device: int = 0,
    fallback_top_k: int = 4,
    max_stage2: int = 16,
    run_exit_cys: bool = True,
    max_rigid_graze_nch: int = 2,
    msa_roots: Optional[Sequence[Path]] = None,
    write_msa_dir: Path = WAVE5C_MSA_CACHE,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    """Wave-5C Gated 2-Stage AF3 Funnel implementing BCO-4 & BCO-7."""
    out_root.mkdir(parents=True, exist_ok=True)
    if not designs:
        return [], [], {}

    s1_jobs = build_wave5c_af3_jobs(designs, modes=("apo1x", "holo", "free_2x"))
    s1_rows = _execute_and_score_af3_jobs_v5c(
        s1_jobs,
        af3_root=out_root / "af3_stage1",
        jax_cache_dir=jax_cache_dir,
        cal_json=cal_json,
        gpu_device=gpu_device,
        seeds=[101],
        num_samples=5,
        msa_roots=msa_roots,
        write_msa_dir=write_msa_dir,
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
        s2_jobs = build_wave5c_af3_jobs(survivors, modes=s2_modes)
        s2_rows = _execute_and_score_af3_jobs_v5c(
            s2_jobs,
            af3_root=out_root / "af3_stage2",
            jax_cache_dir=jax_cache_dir,
            cal_json=cal_json,
            gpu_device=gpu_device,
            seeds=[101],
            num_samples=5,
            apo1x_rg_ref=apo1x_rg_ref,
            msa_roots=msa_roots,
            write_msa_dir=write_msa_dir,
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
        bd_vals = [float(r["burgi_dunitz_deg"]) for r in holo_l if math.isfinite(float(r.get("burgi_dunitz_deg", float("nan"))))]
        holo_bd_med = statistics.median(bd_vals) if bd_vals else float("nan")
        holo_bd_min = min(bd_vals) if bd_vals else float("nan")
        holo_bd_max = max(bd_vals) if bd_vals else float("nan")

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
        halo_min_clashes = min([int(r["heavy_clashes_lt2p2A"]) for r in halo_l if int(r.get("heavy_clashes_lt2p2A", -1)) >= 0], default=99)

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
                    "af3_loop_0clash": bool(gfp_min_clashes == 0 and halo_min_clashes == 0),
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
            "catcher_seq": d.get("catcher_seq", ""),
            "ab_pdb": str(d.get("ab_pdb") or d.get("pdb_path") or d.get("file", "")),
            "meta_json": str(d.get("meta_json", "")),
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
            "holo_bd_med_deg": round(holo_bd_med, 2) if math.isfinite(holo_bd_med) else float("nan"),
            "holo_bd_min_deg": round(holo_bd_min, 2) if math.isfinite(holo_bd_min) else float("nan"),
            "holo_bd_max_deg": round(holo_bd_max, 2) if math.isfinite(holo_bd_max) else float("nan"),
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
            "exit_tier": "",
            "theta_backside_ec": float("nan"),
            "d_exit_backside_ec": float("nan"),
            "cys_top1_res": "",
            "cys_top1_tier": "NONE",
            "cys_n_gold_rk": 0,
            "dye65_min_open_az": 0,
            "catalytic_pose_ok": 0,
            "universal_loop_pass": 0,
            "full_pass": 0,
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
                "--max-rigid-graze-nch", str(int(max_rigid_graze_nch)),
            ],
            check=True,
        )
        if ec_json_p.exists():
            for rec_ec in json.loads(ec_json_p.read_text()):
                exit_cys_map[rec_ec["id"]] = rec_ec

        for row in design_rows:
            did = row["design_id"]
            ec = exit_cys_map.get(did, {})
            # BCO-7: Evaluate max(N_term, C_term) exit angle and matching d_min_A
            cones = ec.get("cones", {}) if ec else {}
            if cones and "N_term" in cones and "C_term" in cones:
                n_c = cones["N_term"]
                c_c = cones["C_term"]
                if float(n_c.get("theta_min_deg", 0.0)) >= float(c_c.get("theta_min_deg", 0.0)):
                    theta_backside = float(n_c.get("theta_min_deg", 0.0))
                    dmin_backside = float(n_c.get("d_min_A", 0.0))
                else:
                    theta_backside = float(c_c.get("theta_min_deg", 0.0))
                    dmin_backside = float(c_c.get("d_min_A", 0.0))
            else:
                theta_backside = float(row["max_theta_exit_deg"])
                dmin_backside = float(row["d_exit_tag_A"])

            cys_tier = str(ec.get("cys_top1_tier", "NONE")) if ec else "NONE"
            cys_n_gold = int(ec.get("cys_n_gold_rk", 0)) if ec else 0
            dye65_az = int(ec.get("cys_top1_metrics", {}).get("dye65_min_open_az", 0)) if ec else 0

            row["exit_tier"] = ec.get("exit_tier", "")
            row["theta_backside_ec"] = round(theta_backside, 2)
            row["d_exit_backside_ec"] = round(dmin_backside, 2)
            row["cys_top1_res"] = ec.get("cys_top1_res", "")
            row["cys_top1_tier"] = cys_tier
            row["cys_n_gold_rk"] = cys_n_gold
            row["dye65_min_open_az"] = dye65_az
            row["catalytic_pose_ok"] = int(bool(ec.get("catalytic_pose_ok", False))) if ec else 0

            # BCO-7: dye65_az >= 3 & max(N_term, C_term) >= 110 deg with d >= 18 A
            loop_ok = bool(
                row["loop_gfp_max_ipsae_tag"] >= 0.45
                and row["loop_gfp_max_nontag"] <= 0.10
                and row["loop_gfp_min_clashes"] == 0
                and row["loop_halo_max_ipsae_tag"] >= 0.65
                and row["loop_halo_max_nontag"] <= 0.10
                and ((theta_backside >= 110.0 and dmin_backside >= 18.0) or (cys_tier == "GOLD_RK" and dye65_az >= 3))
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
                scr_v = float(row["tag_scr_med_ipsae"])
                scr_ok = math.isfinite(scr_v) and (scr_v < 0.15)
                full_ok = bool(
                    row["holo_max_ipsae"] >= 0.70
                    and row["holo_med_ca_rmsd_A"] <= 2.2
                    and row_apo1x_ok
                    and row["apo2x_max_ipsae"] <= 0.30
                    and row["apo2x_max_iptm"] <= 0.30
                    and row["free2x_max_ipsae"] < 0.20
                    and row["bare_gfp_max_ipsae"] <= 0.10
                    and row["bare_halo_max_ipsae"] <= 0.10
                    and scr_ok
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
