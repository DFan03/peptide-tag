#!/usr/bin/env python3
"""
Option 1 — PART A Input Builder, Dry-Test #1 & AF3/Chai-1 Runner (`bb08_s1` Anti-Zip Variants az01..az12).

Builds deterministic, template-free single-sequence AF3 JSONs (apo1x, holo, apo2x; seeds 101/202/303)
and Chai-1 FASTAs/jobs (apo1x, holo) for all 12 locked anti-zip variants paired with catalytic Tag T2,
plus Tier-2 5-host universal-exit + tag_scrambled + D37C single-Cys AF3 jobs for Tier-1 winners.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBIO, PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5C_DIR),
    str(WAVE5_DIR),
    str(WAVE4C_DIR),
    str(WAVE4B_DIR),
    str(WAVE4_DIR),
    str(WAVE2B_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

def _ensure_af3_deps() -> None:
    """Lazy-import AF3/SciPy helpers so --stage tier1_chai1 runs cleanly in the chai1 env."""
    global DEFAULT_JAX_CACHE, DEFAULT_MSA_CACHE, H2_TEMPLATE_META
    global WAVE5C_MSA_CACHE, build_wave5c_af3_jobs, prepare_wt_host_msas_v5c
    global assemble_pilot40_jsons, parse_design_pdb, run_pending_inference
    global THREE_TO_ONE, compute_charge_and_pi, ONE_TO_THREE
    if "DEFAULT_JAX_CACHE" in globals():
        return
    from common_wave4c import DEFAULT_JAX_CACHE, DEFAULT_MSA_CACHE, H2_TEMPLATE_META  # noqa: E402
    from common_wave5c import (  # noqa: E402
        WAVE5C_MSA_CACHE,
        build_wave5c_af3_jobs,
        prepare_wt_host_msas_v5c,
    )
    from run_af3_pilot40_validation import (  # noqa: E402
        assemble_pilot40_jsons,
        parse_design_pdb,
        run_pending_inference,
    )
    from score_bakeoff_filters import THREE_TO_ONE, compute_charge_and_pi  # noqa: E402

    ONE_TO_THREE = {v: k for k, v in THREE_TO_ONE.items()}

DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/partA_antizip")

TAG_T2_SEQ = "RVSYRVSEGTYSDQVQ"  # 16 aa, catalytic D13

PARENT_MPNN3_SEQ = (
    "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKES"
)
PARENT_RES3_SEQ = (
    "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES"
)

PARENT_AB_PDBS = {
    "mpnn3": Path(
        "<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/prep/w5c_arm2B_s1_mpnn3_E86_Q91_T2/"
        "mpnn_s0/packed/w5c_arm2B_s1_mpnn3_E86_Q91_T2_pre_ab_packed_2_1.pdb"
    ),
    "res3": Path(
        "<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/prep/w5c_arm2B_s1_res3_E86_Q91_T2/"
        "w5c_arm2B_s1_res3_E86_Q91_T2_ab.pdb"
    ),
}

# Exact 12 Anti-Zip variants from spec_option1_antizip_linear_pmf_2026-12-14.md Table A.4
OPT1A_VARIANTS: List[Dict[str, Any]] = [
    {
        "design_id": "az01_res3_combE_K79",
        "parent": "res3",
        "group": "G1",
        "muts": {53: "E", 55: "E", 79: "K", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFETTKKGNEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az02_mpnn3_combE_K79",
        "parent": "mpnn3",
        "group": "G1",
        "muts": {43: "K", 45: "T", 53: "E", 55: "E", 79: "K", 82: "E", 84: "E"},
        "catcher_seq": "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYMEEHFEVTKKGNEVEAEESKEQFIEKIRKFVEILKES",
    },
    {
        "design_id": "az03_res3_combE_E86Q",
        "parent": "res3",
        "group": "G2",
        "muts": {53: "E", 55: "E", 79: "K", 82: "E", 84: "E", 86: "Q"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFETTKKGNEVEAQESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az04_mpnn3_combE_E86Q",
        "parent": "mpnn3",
        "group": "G2",
        "muts": {43: "K", 45: "T", 53: "E", 55: "E", 79: "K", 82: "E", 84: "E", 86: "Q"},
        "catcher_seq": "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYMEEHFEVTKKGNEVEAQESKEQFIEKIRKFVEILKES",
    },
    {
        "design_id": "az05_res3_combE_E86T_I76",
        "parent": "res3",
        "group": "G2",
        "muts": {53: "E", 55: "E", 76: "I", 79: "K", 82: "E", 84: "E", 86: "T"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEATESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az06_res3_farcat_T82E_S84Q",
        "parent": "res3",
        "group": "G3",
        "muts": {53: "E", 55: "E", 76: "I", 79: "K", 82: "E", 84: "Q", 86: "Q"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVQAQESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az07_mpnn3_farcat_T82E_S84Q",
        "parent": "mpnn3",
        "group": "G3",
        "muts": {43: "K", 45: "T", 53: "E", 55: "E", 76: "I", 79: "K", 82: "E", 84: "Q", 86: "Q"},
        "catcher_seq": "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYMEEHFEITKKGNEVQAQESKEQFIEKIRKFVEILKES",
    },
    {
        "design_id": "az08_res3_wedgeQY_T82E",
        "parent": "res3",
        "group": "G4",
        "muts": {53: "Q", 55: "Y", 79: "K", 82: "E", 84: "Q", 86: "Q"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVQLYIEVSQEIADKYKEYMEENFETTKKGNEVQAQESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az09_mpnn3_wedgeYQ_T82E",
        "parent": "mpnn3",
        "group": "G4",
        "muts": {43: "K", 45: "T", 53: "Y", 55: "E", 79: "K", 82: "E", 84: "Q", 86: "Q"},
        "catcher_seq": "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVYLEIEVSQEIADKYKEYMEEHFEVTKKGNEVQAQESKEQFIEKIRKFVEILKES",
    },
    {
        "design_id": "az10_res3_buttress_IL_combE",
        "parent": "res3",
        "group": "G5",
        "muts": {53: "E", 55: "E", 70: "L", 76: "I", 79: "K", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYLEENFEITKKGNEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az11_mpnn3_buttress_IL_combE",
        "parent": "mpnn3",
        "group": "G5",
        "muts": {43: "K", 45: "T", 53: "E", 55: "E", 70: "L", 76: "I", 79: "K", 82: "E", 84: "E"},
        "catcher_seq": "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYLEEHFEITKKGNEVEAEESKEQFIEKIRKFVEILKES",
    },
    {
        "design_id": "az12_res3_qbal_combE_E86Q",
        "parent": "res3",
        "group": "G6",
        "muts": {6: "K", 15: "Q", 19: "Q", 22: "K", 53: "E", 55: "E", 76: "I", 79: "K", 82: "E", 84: "E", 86: "Q"},
        "catcher_seq": "DEKLEKILEKLENAQTIEQYYKAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEAQESKEQFIEKIKKFVEILKES",
    },
]


def verify_variant_invariants(v: Dict[str, Any]) -> None:
    par_seq = PARENT_MPNN3_SEQ if v["parent"] == "mpnn3" else PARENT_RES3_SEQ
    arr = list(par_seq)
    for pos1, aa in v["muts"].items():
        arr[int(pos1) - 1] = aa
    built = "".join(arr)
    seq = v["catcher_seq"]
    assert built == seq, f"{v['design_id']}: sequence mismatch vs parent+muts"
    assert len(seq) == 106, f"{v['design_id']}: len={len(seq)} != 106"
    assert "C" not in seq, f"{v['design_id']}: Cys found"
    assert "P" not in seq[81:87], f"{v['design_id']}: Pro in C_beta4 (82..87): {seq[81:87]}"
    assert seq[36] == "D", f"{v['design_id']}: D37 mutated to {seq[36]}"
    assert seq[65] == "Y", f"{v['design_id']}: Y66 mutated to {seq[65]}"
    assert seq[84] == "A", f"{v['design_id']}: A85 mutated to {seq[84]}"
    assert seq[86] == "E", f"{v['design_id']}: E87 mutated to {seq[86]}"
    assert seq[90] == "Q", f"{v['design_id']}: Q91 mutated to {seq[90]}"
    assert seq[94] == "K", f"{v['design_id']}: K95 mutated to {seq[94]}"
    assert not re.search(r"N[^P][ST]", seq), f"{v['design_id']}: cryptic N-glycan sequon"
    assert "KKK" not in seq and "EEE" not in seq, f"{v['design_id']}: homopolymer KKK/EEE run"


def _write_mutated_ab_pdb(parent_pdb: Path, out_pdb: Path, muts: Dict[int, str], expected_seq: str) -> None:
    """Create a clean 2-chain A+B PDB from parent_pdb with mutated resnames (backbone-preserved)."""
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    st = PDBParser(QUIET=True).get_structure("par", str(parent_pdb))
    chain_a = st[0]["A"]
    res_list = [r for r in chain_a.get_residues() if r.id[0] == " "]
    assert len(res_list) == len(expected_seq), f"Parent chain A len {len(res_list)} != {len(expected_seq)}"
    for pos1, new_aa in muts.items():
        res = res_list[int(pos1) - 1]
        new_res3 = ONE_TO_THREE[new_aa]
        if res.resname.strip() != new_res3:
            res.resname = new_res3
            keep = {"N", "CA", "C", "O"} if new_aa == "G" else {"N", "CA", "C", "O", "CB"}
            for atom_id in [a.id for a in list(res.get_atoms()) if a.id not in keep]:
                res.detach_child(atom_id)
    io = PDBIO()
    io.set_structure(st)
    io.save(str(out_pdb))
    parsed = parse_design_pdb(out_pdb)
    assert parsed["catcher_seq"] == expected_seq, f"Written PDB catcher_seq mismatch for {out_pdb}"
    assert parsed["tag_seq"] == TAG_T2_SEQ, f"Written PDB tag_seq mismatch for {out_pdb}"


def build_panel_and_inputs(out_root: Path) -> List[Dict[str, Any]]:
    inputs_dir = out_root / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    panel: List[Dict[str, Any]] = []
    for idx, v in enumerate(OPT1A_VARIANTS, 1):
        verify_variant_invariants(v)
        did = v["design_id"]
        c_seq = v["catcher_seq"]
        q74, pI = compute_charge_and_pi(c_seq)

        vdir = inputs_dir / did
        vdir.mkdir(parents=True, exist_ok=True)
        ab_pdb = vdir / f"{did}_ab.pdb"
        meta_json = vdir / f"{did}_meta.json"

        par_pdb = PARENT_AB_PDBS[v["parent"]]
        if par_pdb.exists():
            _write_mutated_ab_pdb(par_pdb, ab_pdb, v["muts"], c_seq)
            parsed = parse_design_pdb(ab_pdb)
            design_ca = parsed["catcher_ca"]
        else:
            design_ca = np.zeros((0, 3), dtype=float)

        meta_obj = {
            "design_id": did,
            "parent": v["parent"],
            "group": v["group"],
            "chemistry": "MC_4H_std",
            "triad_catcher_res": [95, 87],
            "cat_tag_res": 13,
            "tag_seq": TAG_T2_SEQ,
            "muts": {str(k): val for k, val in v["muts"].items()},
        }
        meta_json.write_text(json.dumps(meta_obj, indent=2) + "\n")

        panel.append({
            "design_idx": idx,
            "design_id": did,
            "parent": v["parent"],
            "group": v["group"],
            "arm": "opt1a_antizip",
            "branch": v["group"],
            "generator": "rational_antizip",
            "subtrack": v["parent"],
            "scaffold_id": f"bb08_s1_{v['parent']}",
            "chemistry": "MC_4H_std",
            "triad_catcher_res": [95, 87],
            "cat_tag_res": 13,
            "L_c": len(c_seq),
            "catcher_seq": c_seq,
            "tag_seq": TAG_T2_SEQ,
            "pI": round(pI, 2),
            "q74": round(q74, 2),
            "muts": {str(k): val for k, val in v["muts"].items()},
            "ab_pdb": str(ab_pdb),
            "meta_json": str(meta_json),
            "tag_template_meta": H2_TEMPLATE_META,
            "design_ca_ready": bool(len(design_ca) == 106),
        })

    (out_root / "opt1a_manifest.json").write_text(json.dumps(panel, indent=2) + "\n")
    return panel


def _panel_to_af3_jobs(panel: Sequence[Dict[str, Any]], modes: Sequence[str]) -> List[Dict[str, Any]]:
    """Build AF3 jobs directly from panel sequences when ab_pdb is present or absent (dry-test portable)."""
    all_have_pdb = all(Path(r["ab_pdb"]).exists() for r in panel)
    if all_have_pdb:
        return build_wave5c_af3_jobs(panel, modes=modes)

    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(panel, 1):
        did = str(row["design_id"])
        c_seq = str(row["catcher_seq"])
        t_seq = str(row["tag_seq"])
        base = {
            "design_idx": idx,
            "design_id": did,
            "arm": row.get("arm", "opt1a_antizip"),
            "branch": row.get("group", ""),
            "generator": "rational_antizip",
            "subtrack": row.get("parent", ""),
            "chemistry": "MC_4H_std",
            "mode": "catalytic",
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": np.zeros((0, 3), dtype=float),
            "pass_all_pre_af3": True,
            "linker_pad": (0, 0),
        }
        if "apo1x" in modes:
            jobs.append({
                **base, "job_id": f"{did}__apo1x", "eval_mode": "apo1x", "msa_mode": "single_seq",
                "chains": [("A", c_seq)], "chain_msa_modes": ["single_seq"],
                "lys": None, "asx": None, "glu": None, "host": None, "host_chain": None,
                "catcher_chain": "A", "insert_range": None,
            })
        if "holo" in modes:
            jobs.append({
                **base, "job_id": f"{did}__holo", "eval_mode": "holo", "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", t_seq)], "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": ("A", 95), "asx": ("B", 13), "glu": ("A", 87), "host": None, "host_chain": None,
                "catcher_chain": "A", "insert_range": None,
            })
        if "apo2x" in modes:
            jobs.append({
                **base, "job_id": f"{did}__apo2x", "eval_mode": "apo2x", "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", c_seq)], "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": None, "asx": None, "glu": None, "host": None, "host_chain": None,
                "catcher_chain": "A", "insert_range": None,
            })
    return jobs


def build_tier1_chai1_jobs(panel: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    jobs: List[Dict[str, Any]] = []
    for row in panel:
        did = str(row["design_id"])
        c_seq = str(row["catcher_seq"])
        t_seq = str(row["tag_seq"])
        jobs.append({
            "job_id": f"{did}__apo1x",
            "design_id": did,
            "eval_mode": "apo1x",
            "axis": "Axis2_apo",
            "control_id": did,
            "chemistry": "MC_4H_std",
            "chains": [("A", c_seq)],
            "lys": None, "glu": None, "asx": None,
            "host": None, "insert_range_b": None,
        })
        jobs.append({
            "job_id": f"{did}__holo",
            "design_id": did,
            "eval_mode": "holo",
            "axis": "Axis1_holo",
            "control_id": did,
            "chemistry": "MC_4H_std",
            "chains": [("A", c_seq), ("B", t_seq)],
            "lys": ("A", 95), "glu": ("A", 87), "asx": ("B", 13),
            "host": None, "insert_range_b": None,
        })
    return jobs


def build_tier2_af3_jobs(winners: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Build Tier-2 5-host + tag_scrambled + D37C single-Cys AF3 jobs ONLY for Tier-1 winners."""
    if not winners:
        return []
    host_modes = (
        "loop_gfp_172_GGGGS",
        "loop_gfp_22_GGGGS",
        "loop_halo",
        "igg_ch3_s428_GGGGS",
        "igg_hc_c",
        "tag_scrambled",
    )
    jobs = build_wave5c_af3_jobs(winners, modes=host_modes)
    for j in jobs:
        j["tier2_group"] = "hosts"

    for row in winners:
        did = str(row["design_id"])
        c_wt = str(row["catcher_seq"])
        t_seq = str(row["tag_seq"])
        assert c_wt[36] == "D", f"{did}: expected D37, got {c_wt[36]}"
        c_mut = c_wt[:36] + "C" + c_wt[37:]
        assert c_mut.count("C") == 1 and len(c_mut) == 106
        mut_id = f"{did}__D37C"
        parsed = parse_design_pdb(Path(row["ab_pdb"]))
        base = {
            "design_idx": row["design_idx"],
            "design_id": mut_id,
            "wt_design_id": did,
            "mut_label": "D37C",
            "tier2_group": "single_cys",
            "chemistry": "MC_4H_std",
            "catcher_len": len(c_mut),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": True,
            "linker_pad": (0, 0),
            "msa_mode": "single_seq",
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        }
        jobs.append({
            **base, "job_id": f"{mut_id}__holo", "eval_mode": "holo",
            "chains": [("A", c_mut), ("B", t_seq)], "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": ("A", 95), "asx": ("B", 13), "glu": ("A", 87),
        })
        jobs.append({
            **base, "job_id": f"{mut_id}__apo1x", "eval_mode": "apo1x",
            "chains": [("A", c_mut)], "chain_msa_modes": ["single_seq"],
            "lys": None, "asx": None, "glu": None,
        })
        jobs.append({
            **base, "job_id": f"{mut_id}__apo2x", "eval_mode": "apo2x",
            "chains": [("A", c_mut), ("B", c_mut)], "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": None, "asx": None, "glu": None,
        })
    return jobs


def stage_tier1_build(out_root: Path, seeds: Sequence[int]) -> Dict[str, Any]:
    panel = build_panel_and_inputs(out_root)
    af3_root = out_root / "tier1_af3"
    af3_root.mkdir(parents=True, exist_ok=True)
    jobs = _panel_to_af3_jobs(panel, modes=("apo1x", "holo", "apo2x"))
    assert len(jobs) == 36, f"Expected 36 Tier-1 AF3 jobs, got {len(jobs)}"
    assembled_dir = af3_root / "assembled_jsons"
    json_paths = assemble_pilot40_jsons(jobs, {}, assembled_dir, seeds=list(seeds))

    chai_root = out_root / "tier1_chai1"
    chai_root.mkdir(parents=True, exist_ok=True)
    chai_jobs = build_tier1_chai1_jobs(panel)
    assert len(chai_jobs) == 24, f"Expected 24 Tier-1 Chai-1 jobs, got {len(chai_jobs)}"
    fasta_dir = chai_root / "fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    for cj in chai_jobs:
        lines = []
        for ch_id, seq in cj["chains"]:
            lines.append(f">protein|name={cj['job_id']}_chain{ch_id}")
            lines.append(seq)
        (fasta_dir / f"{cj['job_id']}.fasta").write_text("\n".join(lines) + "\n")
    (chai_root / "tier1_chai1_jobs.json").write_text(json.dumps(chai_jobs, indent=2) + "\n")

    (out_root / ".done_opt1a_build").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} af3_jobs={len(json_paths)} chai_jobs={len(chai_jobs)}\n"
    )
    return {"panel": panel, "af3_jsons": json_paths, "chai_jobs": chai_jobs}


def run_dry_test_1(out_root: Path) -> Dict[str, Any]:
    """Neon Dry Test A.6 #1: Sequence & Constraint Integrity Test on all 12 assembled JSONs."""
    res = stage_tier1_build(out_root, seeds=[101, 202, 303])
    assembled_dir = out_root / "tier1_af3" / "assembled_jsons"
    checked_jsons = 0
    checked_designs: List[Dict[str, Any]] = []
    for jp in sorted(assembled_dir.glob("*.json")):
        payload = json.loads(jp.read_text())
        seqs = payload["sequences"]
        p_a = seqs[0]["protein"]
        seq_a = p_a["sequence"]
        assert len(seq_a) == 106, f"{jp.name}: len(A)={len(seq_a)}"
        assert "C" not in seq_a, f"{jp.name}: Cys in A"
        assert "P" not in seq_a[81:87], f"{jp.name}: Pro in C_beta4"
        assert seq_a[36] == "D" and seq_a[65] == "Y" and seq_a[84] == "A" and seq_a[86] == "E" and seq_a[94] == "K"
        assert not re.search(r"N[^P][ST]", seq_a), f"{jp.name}: N-glycan sequon"
        for entry in seqs:
            pr = entry["protein"]
            assert pr["templates"] == [], f"{jp.name}: templates non-empty"
            assert pr["pairedMsa"] == "", f"{jp.name}: pairedMsa non-empty"
            assert pr["unpairedMsa"] == "", f"{jp.name}: unpairedMsa non-empty"
        if jp.name.endswith("__holo.json"):
            seq_b = seqs[1]["protein"]["sequence"]
            assert len(seq_b) == 16 and seq_b == TAG_T2_SEQ, f"{jp.name}: bad Tag {seq_b}"
            checked_designs.append({
                "design_id": jp.stem.replace("__holo", ""),
                "len_A": len(seq_a),
                "len_B": len(seq_b),
                "D37_Y66_A85_E87_Q91_K95": "".join(seq_a[p - 1] for p in (37, 66, 85, 87, 91, 95)),
                "C_b4_82_87": seq_a[81:87],
                "cys_count": seq_a.count("C"),
                "nglyc_count": len(re.findall(r"N[^P][ST]", seq_a)),
            })
        checked_jsons += 1

    assert checked_jsons == 36 and len(checked_designs) == 12
    rep = {
        "dry_test": "PartA_DryTest_1_Sequence_Constraint_Integrity",
        "status": "PASS",
        "n_variants": len(checked_designs),
        "n_assembled_jsons": checked_jsons,
        "n_chai1_fastas": len(res["chai_jobs"]),
        "tag_T2": TAG_T2_SEQ,
        "templates_empty_all": True,
        "pairedMsa_empty_all": True,
        "variants_verified": checked_designs,
    }
    (out_root / "dry_test_a1.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_chai1_tier1(out_root: Path, device: str = "cuda:0", num_samples: int = 5, seed: int = 101, only_job: Optional[str] = None) -> int:
    os.environ["CHAI_DOWNLOADS_DIR"] = "<DATA_ROOT>/pd/weights/chai1"
    os.environ["HF_HOME"] = "<DATA_ROOT>/hf_cache"
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    os.environ.setdefault("DISABLE_PANDERA_IMPORT_WARNING", "True")

    from run_chai1_controls_r2 import run_chai1_job, write_summary_tsv  # noqa: E402

    chai_root = out_root / "tier1_chai1"
    jobs = json.loads((chai_root / "tier1_chai1_jobs.json").read_text())
    if only_job is not None:
        jobs = [j for j in jobs if j["job_id"] == only_job]
        assert len(jobs) == 1, f"Job {only_job} not found in tier1_chai1_jobs.json"

    ref_cache: Dict[str, Any] = {}
    all_rows: List[Dict[str, Any]] = []
    for idx, job in enumerate(jobs, 1):
        print(f"[Opt1A Chai-1 {idx}/{len(jobs)}] {job['job_id']}...", flush=True)
        rows = run_chai1_job(
            job, chai_root, pdb_cache=chai_root / "pdb_cache", ref_cache=ref_cache,
            num_samples=num_samples, seed=seed, device=device,
        )
        for r in rows:
            r["design_id"] = job["design_id"]
            r["eval_mode"] = job["eval_mode"]
        all_rows.extend(rows)

    if only_job is None:
        write_summary_tsv(all_rows, chai_root / "summary_chai1_tier1.tsv")
        (out_root / ".done_opt1a_tier1_chai1").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} rows={len(all_rows)}\n"
        )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument(
        "--stage",
        choices=["tier1_build", "tier1_af3", "tier1_chai1", "tier2_build", "tier2_af3"],
        default="tier1_build",
    )
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202, 303])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--device", type=str, default="cuda:0")
    ap.add_argument("--max-tier2", type=int, default=4)
    ap.add_argument("--winners-json", type=Path, default=None)
    ap.add_argument("--only-job", type=str, default=None)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    args.out_root.mkdir(parents=True, exist_ok=True)
    if args.stage == "tier1_chai1" and not args.dry_test:
        return run_chai1_tier1(
            args.out_root, device=args.device, num_samples=args.num_samples, seed=args.seeds[0], only_job=args.only_job
        )

    _ensure_af3_deps()
    if args.dry_test:
        rep = run_dry_test_1(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0

    if args.stage == "tier1_build":
        res = stage_tier1_build(args.out_root, seeds=args.seeds)
        print(f"[Opt1A Build] Built {len(res['af3_jsons'])} AF3 JSONs + {len(res['chai_jobs'])} Chai-1 jobs", flush=True)
        return 0

    if args.stage == "tier1_af3":
        panel = json.loads((args.out_root / "opt1a_manifest.json").read_text())
        jobs = _panel_to_af3_jobs(panel, modes=("apo1x", "holo", "apo2x"))
        if args.only_job:
            jobs = [j for j in jobs if j["job_id"] == args.only_job]
        af3_root = args.out_root / "tier1_af3"
        run_pending_inference(
            jobs,
            assembled_dir=af3_root / "assembled_jsons",
            pending_dir=af3_root / "pending_jsons",
            pred_dir=af3_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=list(args.seeds),
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        if not args.only_job:
            (args.out_root / ".done_opt1a_tier1_af3").write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
            )
        return 0

    if args.stage == "tier1_chai1":
        return run_chai1_tier1(
            args.out_root, device=args.device, num_samples=args.num_samples, seed=args.seeds[0], only_job=args.only_job
        )

    if args.stage == "tier2_build":
        win_p = args.winners_json or (args.out_root / "tier1_winners.json")
        winners = json.loads(win_p.read_text())[: args.max_tier2]
        t2_root = args.out_root / "tier2_af3"
        t2_root.mkdir(parents=True, exist_ok=True)
        if not winners:
            (t2_root / "tier2_jobs_meta.json").write_text("[]\n")
            (args.out_root / ".done_opt1a_tier2_build").write_text("DONE empty winners=0\n")
            print("[Opt1A Tier2 Build] 0 Tier-1 winners -> skipping Tier 2.", flush=True)
            return 0

        jobs = build_tier2_af3_jobs(winners)
        wt_msas = prepare_wt_host_msas_v5c(
            jobs, msa_roots=[DEFAULT_MSA_CACHE, WAVE5C_MSA_CACHE], write_cache_dir=WAVE5C_MSA_CACHE, jackhmmer_cpus=8
        )
        assemble_pilot40_jsons(jobs, wt_msas, t2_root / "assembled_jsons", seeds=[101])
        meta_jobs = [{k: v for k, v in j.items() if k != "design_ca"} for j in jobs]
        (t2_root / "tier2_jobs_meta.json").write_text(json.dumps(meta_jobs, indent=2) + "\n")
        (args.out_root / ".done_opt1a_tier2_build").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} winners={len(winners)} jobs={len(jobs)}\n"
        )
        print(f"[Opt1A Tier2 Build] Built {len(jobs)} AF3 jobs for {len(winners)} winners", flush=True)
        return 0

    if args.stage == "tier2_af3":
        t2_root = args.out_root / "tier2_af3"
        jobs = json.loads((t2_root / "tier2_jobs_meta.json").read_text())
        if not jobs:
            (args.out_root / ".done_opt1a_tier2_af3").write_text("DONE empty jobs=0\n")
            return 0
        run_pending_inference(
            jobs,
            assembled_dir=t2_root / "assembled_jsons",
            pending_dir=t2_root / "pending_jsons",
            pred_dir=t2_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=[101],
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        (args.out_root / ".done_opt1a_tier2_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
        )
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
