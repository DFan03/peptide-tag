#!/usr/bin/env python3
"""
Sprint 1 De Novo Input Builder & GPU Stage-1 Runner (`Spy003`-in-One-Shot v2):
  - Exact 6 +2/+3 T2_asym Tags (L = 16 aa, 0 Cys, 0 N-X-S/T, 0 Furin)
  - Exact 11 De Novo Catchers (100% 0-Cys general Tag-Catcher,
    plus mpnn3_0cys_ctrl benchmark reference)
  - Threaded Stage-0 apo/holo PDBs (from real res3/az32/az21/mpnn3 AF3 models)
  - Stage 1 cached Chai-1 jobs (apo1x + holo) & AF3 JSONs:
      * Stage 1A: apo1x, apo2x, holo, + selectivity decoys (tag_scr_v2, Myc_16, SpyTag003)
      * Stage 1B: multi-host chimeric-MSA AF3 (sfGFP_N/C/C_his6 + MBP_N/C, n_msa >= 400)
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
OPTION1_DIR = REPO_ROOT / "scripts" / "option1"
XVAL_OPTA_DIR = REPO_ROOT / "scripts" / "xval_optionA"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for _p in (
    str(SCRIPT_DIR),
    str(OPTION1_DIR),
    str(XVAL_OPTA_DIR),
    str(WAVE4B_DIR),
    str(WAVE4C_DIR),
    str(WAVE5C_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from build_xval_tier1_inputs import WT_MBP_370, WT_SFGFP_238  # noqa: E402

NGLYC_RE = re.compile(r"N[^P][ST]")
FURIN_CANON_RE = re.compile(r"R.[KR]R")
FURIN_MIN_RE = re.compile(r"R..R")

DEFAULT_SPRINT1_ROOT = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1")
DEFAULT_JAX_CACHE = Path("<DATA_ROOT>/peptide_tag/af3_jax_cache")

MSA_CACHE_PATHS: dict[str, Path] = {
    "WT_SFGFP_238": Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/0731bc3a3850/msa_0731bc3a3850/msa_0731bc3a3850_data.json"),
    "WT_MBP_370": Path("<DATA_ROOT>/peptide_tag/xval_tier1/msa_cache/feb621d3b9bc/msa_feb621d3b9bc/msa_feb621d3b9bc_data.json"),
}

# Verified AF3 template backbones on work
TEMPLATE_BACKBONES: dict[str, dict[str, Path]] = {
    "res3": {
        "apo": Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x/seed-101_sample-0/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x_seed-101_sample-0_model.cif"),
        "holo": Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__holo/seed-101_sample-0/w5c_arm2B_s1_res3_E86_Q91_T2__holo_seed-101_sample-0_model.cif"),
    },
    "az32": {
        "apo": Path("<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az32_res3_qbal8_ctrl__apo1x/seed-101_sample-0/az32_res3_qbal8_ctrl__apo1x_seed-101_sample-0_model.cif"),
        "holo": Path("<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az32_res3_qbal8_ctrl__holo/seed-101_sample-0/az32_res3_qbal8_ctrl__holo_seed-101_sample-0_model.cif"),
    },
    "az21": {
        "apo": Path("<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x/seed-101_sample-0/az21_az18_qbal14__apo1x_seed-101_sample-0_model.cif"),
        "holo": Path("<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo/seed-101_sample-1/az21_az18_qbal14__holo_seed-101_sample-1_model.cif"),
    },
    "mpnn3": {
        "apo": Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x/seed-101_sample-0/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x_seed-101_sample-0_model.cif"),
        "holo": Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo/seed-101_sample-0/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo_seed-101_sample-0_model.cif"),
    },
}

SEQ_RES3_WT = "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES"
SEQ_AZ32_WT = "DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES"
SEQ_AZ21_WT = "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS"
SEQ_MPNN3_WT = "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKES"

# Zone C 1-based positions masked in ThermoMPNN-D (51..57, 66, 76..87, 95)
ZONE_C_MASK_1BASED = set(range(51, 58)) | {66} | set(range(76, 88)) | {95}
# Candidate pool of non-core mpnn3 surface acids (d_tag > 6.0 A, d_K95 > 8.0 A, outside Zone C; 0-Cys only)
MPNN3_TM_SURFACE_POOL_1BASED = (1, 2, 3, 5, 6, 9, 12, 13, 15, 18, 19, 22, 26, 29, 34, 37, 49, 68, 72, 75, 90, 101, 105)
MPNN3_PROTECTED_CORE_1BASED = ZONE_C_MASK_1BASED | {43, 45, 47, 48, 79}

# Exact 6 +2/+3 T2_asym Tags (v2 Spec §2.3, L = 16 aa, 0 Cys, 0 N-X-S/T, 0 Furin)
SPRINT1_TAGS: list[dict[str, Any]] = [
    {"tag_id": "T2_WT", "muts_vs_wt": "WT", "seq": "RVSYRVSEGTYSDQVQ", "role": "Baseline control"},
    {"tag_id": "T2_Q14K_Q16K", "muts_vs_wt": "Q14K/Q16K", "seq": "RVSYRVSEGTYSDKVK", "role": "+2 dual-end clamp (K14->82/84, K16->81/82)"},
    {"tag_id": "T2_E8Q_Q14K_Q16K", "muts_vs_wt": "E8Q/Q14K/Q16K", "seq": "RVSYRVSQGTYSDKVK", "role": "+3 SpyTag003-charge-matched (E8Q keeps N50 H-bond)"},
    {"tag_id": "T2_E8Q_Q14R_Q16K", "muts_vs_wt": "E8Q/Q14R/Q16K", "seq": "RVSYRVSQGTYSDRVK", "role": "+3 SpyTag003-charge-matched + bidentate R14"},
    {"tag_id": "T2_E8Q_Q14S_Q16K", "muts_vs_wt": "E8Q/Q14S/Q16K", "seq": "RVSYRVSQGTYSDSVK", "role": "+2 D13-insulated control (removes i+1 D13-K14/R14 clamp)"},
    {"tag_id": "T2_R5Q_E8Q_Q14K_Q16K", "muts_vs_wt": "R5Q/E8Q/Q14K/Q16K", "seq": "RVSYQVSQGTYSDKVK", "role": "Anti-flip dipole variant (R1 + K14/K16, neutralizes R5)"},
]

# Exact 11 Upgraded De Novo Catchers (v2 Spec §2.2, 100% 0-Cys general Tag-Catcher)
SPRINT1_CATCHERS: list[dict[str, Any]] = [
    {
        "catcher_id": "res3_0cys",
        "base_id": "res3",
        "template_key": "res3",
        "muts_spec": "res3 WT",
        "seq": SEQ_RES3_WT,
    },
    {
        "catcher_id": "res3_D41S_K43E_0cys",
        "base_id": "res3_D41S_K43E",
        "template_key": "res3",
        "muts_spec": "res3 + D41S, K43E",
        "seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES",
    },
    {
        "catcher_id": "res3_D41S_K43E_T76V_0cys",
        "base_id": "res3_D41S_K43E_T76V",
        "template_key": "res3",
        "muts_spec": "res3 + D41S, K43E, T76V",
        "seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFEVTKQGNTVSAEESKEQFIEKIKKFVEILKES",
    },
    {
        "catcher_id": "az32_0cys",
        "base_id": "az32",
        "template_key": "az32",
        "muts_spec": "az32 WT (E6K,E15Q,E19Q,E22K,E33K,T76I,N81D)",
        "seq": SEQ_AZ32_WT,
    },
    {
        "catcher_id": "az32_D41S_K43E_0cys",
        "base_id": "az32_D41S_K43E",
        "template_key": "az32",
        "muts_spec": "az32 + D41S, K43E",
        "seq": "DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES",
    },
    {
        "catcher_id": "az21_dc3_0cys",
        "base_id": "az21_dc3",
        "template_key": "az21",
        "muts_spec": "az21 + E53S, E55S, E82T, E84S",
        "seq": "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKEQGDTVSAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "catcher_id": "az21_dc3_E78Q_0cys",
        "base_id": "az21_dc3_E78Q",
        "template_key": "az21",
        "muts_spec": "az21 + E53S, E55S, E78Q, E82T, E84S",
        "seq": "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKQQGDTVSAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "catcher_id": "az21_dc3_D41S_K43E_0cys",
        "base_id": "az21_dc3_D41S_K43E",
        "template_key": "az21",
        "muts_spec": "az21 + D41S, K43E, E53S, E55S, E82T, E84S",
        "seq": "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKEQGDTVSAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "catcher_id": "mpnn3_tm_cb_opt_0cys",
        "base_id": "mpnn3_tm_cb_opt",
        "template_key": "mpnn3",
        "muts_spec": "mpnn3 + E9Q,E13N,E18Q,E22K,D37N,E49K,E68R,E75Q,E90K",
        "seq": "DEELEEILQKLENAETIQEYEKAFKELAEYLLKEFPNLVKSAEVERDDKNSVSLSIEVSQEIADKYKRYMEEHFQVTKEGNTVSAEESKKQFIEKIRKFVEILKES",
    },
    {
        "catcher_id": "mpnn3_cb_cleftsafe_0cys",
        "base_id": "mpnn3_cb_cleftsafe",
        "template_key": "mpnn3",
        "muts_spec": "mpnn3 + E2Q,E6K,E9Q,E13N,E18Q,E22K,D37N,E49Q,E68Q,E75Q,E90Q,E105Q",
        "seq": "DQELEKILQKLENAETIQEYEKAFKELAEYLLKEFPNLVKSAEVERDDQNSVSLSIEVSQEIADKYKQYMEEHFQVTKEGNTVSAEESKQQFIEKIRKFVEILKQS",
    },
    {
        "catcher_id": "mpnn3_backside_cb_0cys",
        "base_id": "mpnn3_backside_cb",
        "template_key": "mpnn3",
        "muts_spec": "mpnn3 + E2Q,E3K,E6K,E9Q,E13N,E18Q,E22K,E26Q,E29K,E34Q,D37N,E105Q",
        "seq": "DQKLEKILQKLENAETIQEYEKAFKQLAKYLLKQFPNLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKQS",
    },
]

SPRINT1_BENCHMARK_CTRLS: list[dict[str, Any]] = [
    {
        "catcher_id": "mpnn3_0cys_ctrl",
        "base_id": "mpnn3_ctrl",
        "template_key": "mpnn3",
        "muts_spec": "mpnn3 WT (catalytic benchmark control only)",
        "seq": SEQ_MPNN3_WT,
    },
]

SELECTIVITY_DECOYS: list[tuple[str, str]] = [
    ("tag_scr_v2", "GDQSEVVRYQSRTVSY"),
    ("Myc_16", "EQKLISEEDLEQKLIS"),
    ("SpyTag003", "RGVPHIVMVDAYKRYK"),
]

ONE_TO_THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}


def assert_zero_nglyc_in_host_junction(host_ctx: str, full_seq: str) -> None:
    """Enforce HARD 0 N-X-S/T (X != P), 0 furin, and mandatory GSG-HHHHHH spacer across host junctions."""
    hits = NGLYC_RE.findall(full_seq)
    if hits:
        raise ValueError(f"NGLYC_GUARD: {host_ctx}: cryptic N-X-S/T in host-tag construct: {hits}")
    if FURIN_CANON_RE.search(full_seq):
        raise ValueError(f"FURIN_JUNCTION_GUARD: {host_ctx}: canonical furin R.[KR]R motif in {full_seq}")
    if "HHHHHH" in full_seq and "GSGHHHHHH" not in full_seq:
        raise ValueError(f"HIS6_SPACER_GUARD: {host_ctx}: HHHHHH must be preceded by GSG spacer")


def validate_host_junction_sequence(host_ctx: str, full_seq: str, tag_start: int, tag_end: int) -> None:
    """Validate host-Tag junction hygiene: 0 N-X-S/T, 0 furin R.[KR]R, 0 junction R..R, mandatory GSG-HHHHHH."""
    assert_zero_nglyc_in_host_junction(host_ctx, full_seq)
    lo = max(0, tag_start - 6)
    hi = min(len(full_seq), tag_end + 6)
    win = full_seq[lo:hi]
    if FURIN_MIN_RE.search(win):
        raise ValueError(f"FURIN_JUNCTION_GUARD: {host_ctx}: R..R furin motif in junction window {win!r}")


def verify_sprint1_invariants() -> dict[str, Any]:
    """Enforce v2 sequence, 0-Cys, catalytic triad, core-mask, furin, His6-spacer, and 0 N-X-S/T invariants."""
    assert len(WT_SFGFP_238) == 238
    assert len(WT_MBP_370) == 370
    assert len(SPRINT1_CATCHERS) == 11
    assert len(SPRINT1_TAGS) == 6

    c_checks = []
    for c in SPRINT1_CATCHERS + SPRINT1_BENCHMARK_CTRLS:
        s = c["seq"]
        cid = c["catcher_id"]
        assert len(s) == 106, f"{cid}: len={len(s)} != 106"
        assert s.count("C") == 0, f"{cid}: 0-Cys default cys_count={s.count('C')} != 0"
        assert s[65] == "Y", f"{cid}: pos 66 is {s[65]} != Y"
        assert s[85] == "E", f"{cid}: pos 86 is {s[85]} != E (helper acid E86)"
        assert s[86] == "E", f"{cid}: pos 87 is {s[86]} != E"
        assert s[94] == "K", f"{cid}: pos 95 is {s[94]} != K"
        if NGLYC_RE.search(s):
            raise ValueError(f"NGLYC_GUARD: {cid}: cryptic N-glycan sequon found")
        if FURIN_CANON_RE.search(s):
            raise ValueError(f"FURIN_JUNCTION_GUARD: {cid}: canonical furin R.[KR]R motif found")
        if c["template_key"] == "mpnn3" and cid != "mpnn3_0cys_ctrl":
            mut_pos = {i + 1 for i, (a, b) in enumerate(zip(SEQ_MPNN3_WT, s)) if a != b}
            bad_core = mut_pos & MPNN3_PROTECTED_CORE_1BASED
            assert not bad_core, f"{cid}: forbidden mutation in protected core/Zone C: {sorted(bad_core)}"
        c_checks.append({
            "catcher_id": cid,
            "len": len(s),
            "cys_count": 0,
            "Y66_E86_E87_K95": s[65] + s[85] + s[86] + s[94],
            "nglyc_count": 0,
        })

    t_checks = []
    for t in SPRINT1_TAGS:
        s = t["seq"]
        tid = t["tag_id"]
        assert len(s) == 16, f"{tid}: len={len(s)} != 16"
        assert s.count("C") == 0, f"{tid}: cys_count={s.count('C')} != 0"
        assert s[12] == "D", f"{tid}: pos 13 is {s[12]} != D"
        if NGLYC_RE.search(s):
            raise ValueError(f"NGLYC_GUARD: {tid}: cryptic N-glycan sequon found")
        if FURIN_CANON_RE.search(s):
            raise ValueError(f"FURIN_JUNCTION_GUARD: {tid}: canonical furin R.[KR]R motif found")
        for host_ctx in ("sfGFP_N", "sfGFP_C", "sfGFP_C_his6", "MBP_N", "MBP_C"):
            hc = make_single_gsg_host_construct(host_ctx, s)
            assert_zero_nglyc_in_host_junction(host_ctx, hc["host_seq"])
        t_checks.append({
            "tag_id": tid,
            "len": len(s),
            "cys_count": 0,
            "D13": s[12],
            "nglyc_all_hosts": 0,
        })

    return {"catchers": c_checks, "tags": t_checks}


def count_a3m_seqs(a3m_text: str) -> int:
    if not a3m_text:
        return 0
    return sum(1 for ln in a3m_text.splitlines() if ln.startswith(">"))


def _load_cached_unpaired_msa(cache_json: Path, expected_seq: str) -> str:
    if not cache_json.exists():
        raise FileNotFoundError(f"Missing cached WT MSA: {cache_json}")
    data = json.loads(cache_json.read_text())
    prot = data["sequences"][0]["protein"]
    if prot["sequence"] != expected_seq:
        raise ValueError(f"MSA sequence mismatch in {cache_json}: len {len(prot['sequence'])} != {len(expected_seq)}")
    msa = prot["unpairedMsa"]
    n = count_a3m_seqs(msa)
    if n < 400:
        raise ValueError(f"MSA depth {n} < 400 in {cache_json}")
    return msa


def make_single_gsg_host_construct(host_ctx: str, tag_seq: str) -> dict[str, Any]:
    """
    Build single-sided terminal host-agnostic fusion constructs:
      - sfGFP_N:      Tag-GSG-sfGFP            (len 257)
      - sfGFP_C:      sfGFP-GSG-Tag            (len 257)
      - sfGFP_C_his6: sfGFP-GSG-Tag-GSG-HHHHHH (len 266)
      - MBP_N:        Tag-GSG-MBP              (len 389)
      - MBP_C:        MBP-GSG-Tag              (len 389)
    """
    assert len(tag_seq) == 16 and tag_seq[12] == "D"
    if host_ctx == "sfGFP_N":
        b_seq = tag_seq + "GSG" + WT_SFGFP_238
        tag_start, tag_end = 0, 16
        lpad = (0, 3)
        wt_host, wt_pref, ref_pdb = WT_SFGFP_238, 0, "2B3P"
    elif host_ctx == "sfGFP_C":
        b_seq = WT_SFGFP_238 + "GSG" + tag_seq
        tag_start, tag_end = 241, 257
        lpad = (3, 0)
        wt_host, wt_pref, ref_pdb = WT_SFGFP_238, 238, "2B3P"
    elif host_ctx == "sfGFP_C_his6":
        b_seq = WT_SFGFP_238 + "GSG" + tag_seq + "GSGHHHHHH"
        tag_start, tag_end = 241, 257
        lpad = (3, 9)
        wt_host, wt_pref, ref_pdb = WT_SFGFP_238, 238, "2B3P"
    elif host_ctx == "MBP_N":
        b_seq = tag_seq + "GSG" + WT_MBP_370
        tag_start, tag_end = 0, 16
        lpad = (0, 3)
        wt_host, wt_pref, ref_pdb = WT_MBP_370, 0, "1ANF"
    elif host_ctx == "MBP_C":
        b_seq = WT_MBP_370 + "GSG" + tag_seq
        tag_start, tag_end = 373, 389
        lpad = (3, 0)
        wt_host, wt_pref, ref_pdb = WT_MBP_370, 370, "1ANF"
    else:
        raise ValueError(f"Unsupported Sprint 1 host_ctx: {host_ctx}")

    assert not b_seq.startswith("GS"), f"{host_ctx}: unexpected N-tip GS slack in {b_seq[:20]}"
    assert not b_seq.endswith("GS"), f"{host_ctx}: unexpected C-tip GS slack in {b_seq[-20:]}"
    assert not b_seq.startswith("GSG") and not b_seq.endswith("GSG")
    assert "GGGGS" not in b_seq and "GSGSGS" not in b_seq
    validate_host_junction_sequence(host_ctx, b_seq, tag_start, tag_end)

    cat_asx_1based = tag_start + 13
    assert b_seq[cat_asx_1based - 1] == "D", f"{host_ctx}: expected D13 at {cat_asx_1based}"
    return {
        "host_context": host_ctx,
        "host_seq": b_seq,
        "wt_host_seq": wt_host,
        "wt_prefix_len": wt_pref,
        "msa_insert_len": len(b_seq) - len(wt_host),
        "tag_range_b": [tag_start + 1, tag_end],
        "linker_pad": list(lpad),
        "asx": ["B", cat_asx_1based],
        "ref_pdb": ref_pdb,
        "is_terminal": True,
        "is_fc_dimer": False,
    }


def validate_chimeric_host_json(
    json_path: Path,
    job: dict[str, Any],
    check_rows: int = 20,
    allow_catcher_msa: bool = False,
) -> dict[str, Any]:
    """Hard pre-AF3 guard for Stage 1B chimeric-MSA host JSONs."""
    payload = json.loads(json_path.read_text())
    seqs = payload["sequences"]
    assert len(seqs) == 2
    p_a = seqs[0]["protein"]
    p_b = seqs[1]["protein"]
    assert p_a["templates"] == [] and p_b["templates"] == []
    assert p_a["pairedMsa"] == "" and p_b["pairedMsa"] == ""
    if not allow_catcher_msa:
        assert p_a["unpairedMsa"] == "", f"{json_path.name}: single_seq Catcher A MSA must be empty"
    else:
        assert p_a["unpairedMsa"].strip() != "", f"{json_path.name}: natural PF01345 Catcher A MSA must be populated"

    host_seq = p_b["sequence"]
    lines = p_b["unpairedMsa"].splitlines()
    row_seqs: list[str] = []
    i = 0
    while i < len(lines):
        if lines[i].startswith(">") and i + 1 < len(lines):
            row_seqs.append(lines[i + 1].strip())
            i += 2
        else:
            i += 1
    n_msa_b = len(row_seqs)
    assert n_msa_b >= 400, f"{json_path.name}: host n_msa={n_msa_b} < 400"
    assert row_seqs[0] == host_seq, f"{json_path.name}: row 0 != host_seq"

    pref_len = int(job["wt_prefix_len"])
    ins_len = int(job["msa_insert_len"])
    expected_gap = "-" * ins_len
    idxs = list(range(1, min(check_rows, n_msa_b)))
    if n_msa_b > check_rows:
        idxs.append(n_msa_b - 1)
    for r_i in idxs:
        aligned = "".join(ch for ch in row_seqs[r_i] if not ch.islower())
        assert len(aligned) == len(host_seq), f"{json_path.name} row {r_i}: len {len(aligned)} != {len(host_seq)}"
        assert aligned[pref_len : pref_len + ins_len] == expected_gap, (
            f"{json_path.name} row {r_i}: bad chimeric gap at {pref_len}:{pref_len+ins_len}"
        )
    return {"job_id": job["job_id"], "n_msa_B": n_msa_b, "len_B": len(host_seq), "checked_rows": len(idxs)}


def thread_pdb_from_cif(
    src_cif: Path,
    out_pdb: Path,
    target_chain_seqs: dict[str, str],
    pdbfixer_py: str = "<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/python",
) -> None:
    """Thread target sequences onto a real AF3 CIF using Bio.PDB + PDBFixer (CPU-only)."""
    import Bio.PDB

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("tmpl", str(src_cif))
    model = struct[0]

    # Pre-clean PDB: strip H, mutate matching lengths, preserve exact atoms for D->N / E->Q
    raw_pdb = out_pdb.with_suffix(".raw_mut.pdb")
    keep_chains = set(target_chain_seqs.keys())
    for ch in list(model.get_chains()):
        if ch.id not in keep_chains:
            model.detach_child(ch.id)
            continue
        tseq = target_chain_seqs[ch.id]
        res_list = [r for r in ch.get_residues() if r.id[0] == " "]
        assert len(res_list) == len(tseq), f"Chain {ch.id} len {len(res_list)} != {len(tseq)} in {src_cif}"
        for idx, (res, aa1) in enumerate(zip(res_list, tseq)):
            new_rn = ONE_TO_THREE[aa1]
            old_rn = res.get_resname().strip().upper()
            # Strip hydrogens
            for an in [a.get_name() for a in list(res.get_atoms()) if (a.element or a.get_name()[0]).strip().upper() == "H"]:
                res.detach_child(an)
            if old_rn == new_rn:
                continue
            if old_rn == "ASP" and new_rn == "ASN":
                res.resname = "ASN"
                if "OD2" in res:
                    at = res["OD2"]
                    res.detach_child("OD2")
                    at.name = "ND2"
                    at.id = "ND2"
                    at.fullname = " ND2"
                    at.element = "N"
                    res.add(at)
                continue
            if old_rn == "GLU" and new_rn == "GLN":
                res.resname = "GLN"
                if "OE2" in res:
                    at = res["OE2"]
                    res.detach_child("OE2")
                    at.name = "NE2"
                    at.id = "NE2"
                    at.fullname = " NE2"
                    at.element = "N"
                    res.add(at)
                continue
            # Otherwise keep backbone + CB and let PDBFixer rebuild missing sidechain atoms
            keep_at = {"N", "CA", "C", "O", "CB"} if new_rn != "GLY" else {"N", "CA", "C", "O"}
            for a in list(res.get_atoms()):
                if a.get_name().strip() not in keep_at:
                    res.detach_child(a.id)
            res.resname = new_rn

    io = Bio.PDB.PDBIO()
    io.set_structure(struct)
    io.save(str(raw_pdb))

    # Run PDBFixer in mtgase_md env to fill any missing sidechain atoms cleanly
    fixer_code = """
import sys
from pdbfixer import PDBFixer
from openmm.app import PDBFile
fx = PDBFixer(filename=sys.argv[1])
fx.findMissingResidues()
fx.findMissingAtoms()
fx.addMissingAtoms()
with open(sys.argv[2], "w") as fh:
    PDBFile.writeFile(fx.topology, fx.positions, fh, keepIds=True)
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    pydeps = "<DATA_ROOT>/peptide_tag/scripts/option1/_pydeps"
    env["PYTHONPATH"] = f"{pydeps}:{env.get('PYTHONPATH', '')}"
    subprocess.run([pdbfixer_py, "-c", fixer_code, str(raw_pdb), str(out_pdb)], env=env, check=True)
    raw_pdb.unlink(missing_ok=True)


def build_threaded_inputs(
    out_root: Path,
    template_holo_tag: str = "T2_WT",
    include_ctrls: bool = True,
) -> dict[str, dict[str, str]]:
    """Build threaded apo and holo PDBs for all 11 0-Cys Catchers (+ benchmark ctrls) on CPU."""
    inputs_dir = out_root / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    paths_map: dict[str, dict[str, str]] = {}
    items = list(SPRINT1_CATCHERS)
    if include_ctrls:
        items.extend(SPRINT1_BENCHMARK_CTRLS)
    t_seq = next(t["seq"] for t in SPRINT1_TAGS if t["tag_id"] == template_holo_tag)
    for c in items:
        cid = c["catcher_id"]
        tkey = c["template_key"]
        cdir = inputs_dir / cid
        cdir.mkdir(parents=True, exist_ok=True)
        apo_pdb = cdir / f"{cid}_apo.pdb"
        holo_pdb = cdir / f"{cid}_holo.pdb"
        # Re-thread if missing or if cached PDB sequence does not match current spec
        def _pdb_chain_seq(pdb_p: Path, ch_id: str) -> str:
            import Bio.PDB
            from Bio.Data.IUPACData import protein_letters_3to1
            m = Bio.PDB.PDBParser(QUIET=True).get_structure("x", str(pdb_p))[0]
            if ch_id not in m:
                return ""
            return "".join(protein_letters_3to1.get(r.get_resname().strip().capitalize(), "X") for r in m[ch_id] if r.id[0] == " ")

        if (not apo_pdb.exists() or _pdb_chain_seq(apo_pdb, "A") != c["seq"]) and TEMPLATE_BACKBONES[tkey]["apo"].exists():
            apo_pdb.with_suffix(".cif").unlink(missing_ok=True)
            thread_pdb_from_cif(TEMPLATE_BACKBONES[tkey]["apo"], apo_pdb, {"A": c["seq"]})
        if (not holo_pdb.exists() or _pdb_chain_seq(holo_pdb, "A") != c["seq"]) and TEMPLATE_BACKBONES[tkey]["holo"].exists():
            holo_pdb.with_suffix(".cif").unlink(missing_ok=True)
            thread_pdb_from_cif(TEMPLATE_BACKBONES[tkey]["holo"], holo_pdb, {"A": c["seq"], "B": t_seq})
        paths_map[cid] = {"apo_pdb": str(apo_pdb), "holo_pdb": str(holo_pdb)}
    return paths_map


def build_stage1a_jobs(
    seeds: Sequence[int] = (101, 202, 303, 404, 505),
    active_catchers: Sequence[dict[str, Any]] | None = None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Build Stage 1A AF3 jobs (apo1x, apo2x, holo, selectivity decoys) & Chai-1 jobs (100% 0-Cys)."""
    af3_jobs: list[dict[str, Any]] = []
    chai_jobs: list[dict[str, Any]] = []

    catchers = list(active_catchers) if active_catchers is not None else list(SPRINT1_CATCHERS)

    for c in catchers:
        cid = c["catcher_id"]
        c_seq = c["seq"]
        assert c_seq.count("C") == 0, f"{cid}: 0-Cys hard gate violated"
        cys_mode = "0cys"
        af3_jobs.append({
            "job_id": f"{cid}__apo1x",
            "catcher_id": cid,
            "cys_mode": cys_mode,
            "eval_mode": "apo1x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq)],
            "chain_msa_modes": ["single_seq"],
            "lys": None, "asx": None, "glu": None,
            "seeds": list(seeds),
        })
        af3_jobs.append({
            "job_id": f"{cid}__apo2x",
            "catcher_id": cid,
            "cys_mode": cys_mode,
            "eval_mode": "apo2x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", c_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": None, "asx": None, "glu": None,
            "seeds": list(seeds),
        })
        if cys_mode == "0cys":
            chai_jobs.append({
                "job_id": f"{cid}__apo1x",
                "catcher_id": cid,
                "eval_mode": "apo1x",
                "chains": [{"id": "A", "seq": c_seq}],
                "all_seeds": [101],
                "lys": None, "asx": None, "glu": None,
            })
        for t in SPRINT1_TAGS:
            tid = t["tag_id"]
            t_seq = t["seq"]
            af3_jobs.append({
                "job_id": f"{cid}__{tid}__holo",
                "catcher_id": cid,
                "cys_mode": cys_mode,
                "tag_id": tid,
                "eval_mode": "holo",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", t_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": ["A", 95], "asx": ["B", 13], "glu": ["A", 87],
                "seeds": list(seeds),
            })
            if cys_mode == "0cys":
                chai_jobs.append({
                    "job_id": f"{cid}__{tid}__holo",
                    "catcher_id": cid,
                    "tag_id": tid,
                    "eval_mode": "holo",
                    "chains": [{"id": "A", "seq": c_seq}, {"id": "B", "seq": t_seq}],
                    "all_seeds": [101],
                    "lys": ["A", 95], "asx": ["B", 13], "glu": ["A", 87],
                })
        for dec_id, dec_seq in SELECTIVITY_DECOYS:
            af3_jobs.append({
                "job_id": f"{cid}__sel_{dec_id}",
                "catcher_id": cid,
                "cys_mode": cys_mode,
                "tag_id": dec_id,
                "eval_mode": f"sel_{dec_id}",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", dec_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": ["A", 95], "asx": None, "glu": ["A", 87],
                "seeds": list(seeds),
            })
    return af3_jobs, chai_jobs


def build_stage1b_host_jobs(
    pairs: Sequence[tuple[str, str]] | None = None,
    seeds: Sequence[int] = (101, 202, 303, 404, 505),
) -> list[dict[str, Any]]:
    """Build Stage 1B multi-host chimeric-MSA AF3 jobs across sfGFP_N/C/C_his6 and MBP_N/C."""
    c_map = {c["catcher_id"]: c for c in SPRINT1_CATCHERS}
    t_map = {t["tag_id"]: t for t in SPRINT1_TAGS}
    if pairs is None:
        pairs = [(c["catcher_id"], "T2_E8Q_Q14K_Q16K") for c in SPRINT1_CATCHERS]

    jobs: list[dict[str, Any]] = []
    for cid, tid in pairs:
        c_seq = c_map[cid]["seq"]
        assert c_seq.count("C") == 0, f"{cid}: 0-Cys hard gate violated"
        t_seq = t_map[tid]["seq"]
        for host_ctx in ("sfGFP_N", "sfGFP_C", "sfGFP_C_his6", "MBP_N", "MBP_C"):
            hc = make_single_gsg_host_construct(host_ctx, t_seq)
            jobs.append({
                "job_id": f"{cid}__{tid}__{host_ctx}",
                "catcher_id": cid,
                "tag_id": tid,
                "eval_mode": host_ctx,
                "msa_mode": "chimeric_msa",
                "chains": [("A", c_seq), ("B", hc["host_seq"])],
                "chain_msa_modes": ["single_seq", "chimeric"],
                "wt_host_seq": hc["wt_host_seq"],
                "wt_prefix_len": hc["wt_prefix_len"],
                "msa_insert_len": hc["msa_insert_len"],
                "tag_range_b": hc["tag_range_b"],
                "linker_pad": hc["linker_pad"],
                "ref_pdb": hc["ref_pdb"],
                "is_terminal": hc["is_terminal"],
                "is_fc_dimer": hc["is_fc_dimer"],
                "lys": ["A", 95],
                "asx": hc["asx"],
                "glu": ["A", 87],
                "seeds": list(seeds),
            })
    return jobs


def assemble_stage1a_af3_jsons(jobs: Sequence[dict[str, Any]], assembled_dir: Path, seeds: Sequence[int]) -> list[Path]:
    assembled_dir.mkdir(parents=True, exist_ok=True)
    out_paths: list[Path] = []
    for j in jobs:
        seqs = [
            {
                "protein": {
                    "id": ch_id,
                    "sequence": seq,
                    "unpairedMsa": "",
                    "pairedMsa": "",
                    "templates": [],
                }
            }
            for ch_id, seq in j["chains"]
        ]
        payload = {
            "name": j["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": list(seeds),
            "sequences": seqs,
        }
        p = assembled_dir / f"{j['job_id']}.json"
        p.write_text(json.dumps(payload) + "\n")
        out_paths.append(p)
    return out_paths


def assemble_stage1b_af3_jsons(
    jobs: Sequence[dict[str, Any]],
    assembled_dir: Path,
    seeds: Sequence[int],
    msa_cache_paths: dict[str, Path] = MSA_CACHE_PATHS,
) -> list[Path]:
    from run_af3_stageAB_reanchor import build_chimeric_a3m  # noqa: E402

    wt_msas = {
        WT_SFGFP_238: _load_cached_unpaired_msa(msa_cache_paths["WT_SFGFP_238"], WT_SFGFP_238),
        WT_MBP_370: _load_cached_unpaired_msa(msa_cache_paths["WT_MBP_370"], WT_MBP_370),
    }
    assembled_dir.mkdir(parents=True, exist_ok=True)
    out_paths: list[Path] = []
    for j in jobs:
        c_seq = j["chains"][0][1]
        b_seq = j["chains"][1][1]
        wt_msa = wt_msas[j["wt_host_seq"]]
        chim_a3m = build_chimeric_a3m(wt_msa, int(j["wt_prefix_len"]), int(j["msa_insert_len"]), b_seq)
        payload = {
            "name": j["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": list(seeds),
            "sequences": [
                {"protein": {"id": "A", "sequence": c_seq, "unpairedMsa": "", "pairedMsa": "", "templates": []}},
                {"protein": {"id": "B", "sequence": b_seq, "unpairedMsa": chim_a3m, "pairedMsa": "", "templates": []}},
            ],
        }
        p = assembled_dir / f"{j['job_id']}.json"
        p.write_text(json.dumps(payload) + "\n")
        validate_chimeric_host_json(p, j, check_rows=20)
        out_paths.append(p)
    return out_paths


def stage_build_all(
    out_root: Path,
    seeds: Sequence[int] = (101, 202, 303, 404, 505),
    host_pairs: Sequence[tuple[str, str]] | None = None,
    thread_pdbs: bool = True,
    filter_stage0_tsv: Path | None = None,
) -> dict[str, Any]:
    out_root.mkdir(parents=True, exist_ok=True)
    inv = verify_sprint1_invariants()
    threaded = build_threaded_inputs(out_root) if thread_pdbs else {}

    active_catchers = list(SPRINT1_CATCHERS)
    dropped_catchers: list[str] = []
    holo_salt_bridge_keep = (
        "res3_D41S_K43E_0cys",
        "res3_D41S_K43E_T76V_0cys",
        "az32_D41S_K43E_0cys",
        "az21_dc3_D41S_K43E_0cys",
        "mpnn3_backside_cb_0cys",
    )
    if filter_stage0_tsv is not None and filter_stage0_tsv.exists():
        import csv
        with filter_stage0_tsv.open(encoding="utf-8") as fh:
            s0_rows = {r["catcher_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
        kept = []
        for c in active_catchers:
            cid = c["catcher_id"]
            r = s0_rows.get(cid)
            if cid not in holo_salt_bridge_keep and r is not None and float(r["dh_max_neg_patch_A2"]) > 580.0:
                dropped_catchers.append(cid)
            else:
                kept.append(c)
        active_catchers = kept
        active_ids = {c["catcher_id"] for c in active_catchers}
        for keep_cid in holo_salt_bridge_keep:
            assert keep_cid in active_ids, f"Holo salt-bridge / backside variant {keep_cid} must remain active for Stage 1!"

    s1a_af3_jobs, chai_jobs = build_stage1a_jobs(seeds=seeds, active_catchers=active_catchers)
    s1a_root = out_root / "stage1a_af3"
    s1a_paths = assemble_stage1a_af3_jsons(s1a_af3_jobs, s1a_root / "assembled_jsons", seeds=seeds)
    (s1a_root / "stage1a_af3_jobs.json").write_text(json.dumps(s1a_af3_jobs, indent=2) + "\n")

    chai_root = out_root / "stage1_chai1"
    fasta_dir = chai_root / "fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    for cj in chai_jobs:
        lines = []
        for ch in cj["chains"]:
            lines.append(f">protein|name={cj['job_id']}_chain{ch['id']}")
            lines.append(ch["seq"])
        (fasta_dir / f"{cj['job_id']}.fasta").write_text("\n".join(lines) + "\n")
    (chai_root / "chai1_jobs.json").write_text(json.dumps(chai_jobs, indent=2) + "\n")

    if host_pairs is None:
        host_pairs = [(c["catcher_id"], "T2_E8Q_Q14K_Q16K") for c in active_catchers]
    s1b_root = out_root / "stage1b_af3"
    s1b_jobs = build_stage1b_host_jobs(pairs=host_pairs, seeds=seeds)
    s1b_paths = assemble_stage1b_af3_jsons(s1b_jobs, s1b_root / "assembled_jsons", seeds=seeds)
    (s1b_root / "stage1b_af3_jobs.json").write_text(json.dumps(s1b_jobs, indent=2) + "\n")

    manifest = {
        "invariants": inv,
        "active_catchers": [c["catcher_id"] for c in active_catchers],
        "dropped_stage0_dh_gt_580": dropped_catchers,
        "threaded_inputs": threaded,
        "n_stage1a_af3": len(s1a_paths),
        "n_chai1": len(chai_jobs),
        "n_stage1b_af3": len(s1b_paths),
    }
    (out_root / "sprint1_build_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (out_root / ".done_sprint1_build").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} s1a={len(s1a_paths)} chai={len(chai_jobs)} s1b={len(s1b_paths)}\n"
    )
    return manifest


def run_stage1_chai1(out_root: Path, device: str = "cuda:0", num_samples: int = 5, max_jobs: int | None = None) -> None:
    os.environ.setdefault("CHAI_DOWNLOADS_DIR", "<DATA_ROOT>/pd/weights/chai1")
    os.environ["HF_HOME"] = "<DATA_ROOT>/hf_cache"
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    os.environ.setdefault("DISABLE_PANDERA_IMPORT_WARNING", "True")

    from run_xval_tier1_chai1 import build_chai_feature_context, install_chai_caches, is_chai_seed_done, run_chai_seed

    chai_root = out_root / "stage1_chai1"
    jobs = json.loads((chai_root / "chai1_jobs.json").read_text())
    if max_jobs is not None:
        jobs = jobs[:max_jobs]
    pred_dir = chai_root / "preds"
    fasta_dir = chai_root / "fastas"
    install_chai_caches(device)
    for i, job in enumerate(jobs, 1):
        jid = job["job_id"]
        fasta_p = fasta_dir / f"{jid}.fasta"
        sdir = pred_dir / jid / "seed-101"
        if is_chai_seed_done(sdir, num_samples=num_samples):
            continue
        ctx = build_chai_feature_context(fasta_p, sdir, device=device)
        wall = run_chai_seed(job, 101, fasta_p, sdir, num_samples=num_samples, device=device, feature_context=ctx)
        print(f"[Sprint1 Chai-1 {i}/{len(jobs)}] {jid}: {wall:.1f}s", flush=True)
    (out_root / ".done_sprint1_stage1a_chai1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
    )


def run_stage1_af3(out_root: Path, stage_name: str, gpu_device: int = 0, num_samples: int = 5, seeds: Sequence[int] = (101, 202, 303)) -> None:
    from run_af3_pilot40_validation import run_pending_inference

    sub = out_root / ("stage1a_af3" if stage_name == "stage1a_af3" else "stage1b_af3")
    jobs_file = sub / ("stage1a_af3_jobs.json" if stage_name == "stage1a_af3" else "stage1b_af3_jobs.json")
    jobs = json.loads(jobs_file.read_text())
    if stage_name == "stage1b_af3":
        for j in jobs:
            validate_chimeric_host_json(sub / "assembled_jsons" / f"{j['job_id']}.json", j, check_rows=20)
    run_pending_inference(
        jobs,
        assembled_dir=sub / "assembled_jsons",
        pending_dir=sub / "pending_jsons",
        pred_dir=sub / "preds",
        jax_cache_dir=DEFAULT_JAX_CACHE,
        seeds=list(seeds),
        num_samples=num_samples,
        gpu_device=gpu_device,
        skip_existing=True,
        buckets=(128, 256, 384, 512),
    )
    marker = ".done_sprint1_stage1a_af3" if stage_name == "stage1a_af3" else ".done_sprint1_stage1b_af3"
    (out_root / marker).write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_SPRINT1_ROOT)
    ap.add_argument(
        "--stage",
        choices=["stage1_build", "stage1a_chai1", "stage1a_af3", "stage1b_af3"],
        default="stage1_build",
    )
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202, 303, 404, 505])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--no-thread-pdbs", action="store_true")
    ap.add_argument("--filter-stage0-tsv", type=Path, default=REPO_ROOT / "results" / "r1_final_sprints" / "sprint1_v2_stage0_catchers.tsv")
    args = ap.parse_args()

    if args.stage == "stage1_build":
        rep = stage_build_all(
            args.out_root,
            seeds=args.seeds,
            thread_pdbs=not args.no_thread_pdbs,
            filter_stage0_tsv=args.filter_stage0_tsv,
        )
        print(json.dumps({k: v for k, v in rep.items() if k != "invariants"}, indent=2))
        return 0
    if args.stage == "stage1a_chai1":
        run_stage1_chai1(args.out_root, device=args.device, num_samples=args.num_samples)
        return 0
    if args.stage in ("stage1a_af3", "stage1b_af3"):
        run_stage1_af3(args.out_root, args.stage, gpu_device=args.gpu_device, num_samples=args.num_samples, seeds=args.seeds)
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
