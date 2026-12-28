#!/usr/bin/env python3
"""
Tier 0 (<5 min, CPU on work) Cross-Validation Bake-Off on the N=21 Unified Real Catcher/Tag Panel.

Evaluates sequence, apo surface/solubility (FreeSASA, hydrophobic patch, cleft hyd SASA,
SAP, GRAVY, CamSol intrinsic proxy, q7.4, pI, L_catcher + existing apo2x_max_ipsae /
apo1x_med_pLDDT), and holo triad/catalysis (PROPKA3 pKa, triad rASA, d_NZ_CG, d_cat_acid)
across N=5 models per control (where on disk), then computes AUROC, two-sided Mann-Whitney U
p-values, and Spearman rho vs log10(k2).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict, deque
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import Bio.PDB
import freesasa
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import mannwhitneyu, spearmanr

freesasa.setVerbosity(freesasa.nowarnings)

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

HYD_PATCH_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "TYR", "PRO"}
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}

# Tien et al. 2013 theoretical max ASA (A^2)
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

# Approximate sidechain max ASA (Tien MAX_ASA - Gly backbone ~45-55 A^2, floor 60 A^2)
MAX_SC_ASA = {aa: max(60.0, val - 45.0) for aa, val in MAX_ASA.items()}
MAX_SC_ASA["G"] = 45.0

# Kyte-Doolittle hydropathy
KD_SCALE = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

# Black & Mould 1991 hydrophobicity normalized around Gly=0 (Chennamsetty SAP convention)
BM_RAW = {
    "F": 1.000, "L": 0.943, "I": 0.943, "Y": 0.880, "W": 0.878, "V": 0.825,
    "M": 0.738, "P": 0.711, "C": 0.680, "A": 0.616, "G": 0.501, "T": 0.450,
    "S": 0.359, "K": 0.283, "Q": 0.251, "N": 0.236, "H": 0.165, "E": 0.043,
    "D": 0.028, "R": 0.000,
}
BM_NORM = {aa: (v - BM_RAW["G"]) / (BM_RAW["F"] - BM_RAW["G"]) for aa, v in BM_RAW.items()}

# Sormanni CamSol-inspired residue solubility propensity (hydrophilicity + charge + gatekeeper)
CAMSOL_RES_SCORE = {
    "R": 1.45, "K": 1.35, "D": 1.30, "E": 1.25, "Q": 0.70, "N": 0.65,
    "S": 0.55, "T": 0.45, "H": 0.40, "P": 0.55, "G": 0.30, "A": -0.15,
    "Y": -0.45, "C": -0.35, "M": -0.60, "W": -0.75, "V": -0.95,
    "L": -1.10, "I": -1.20, "F": -1.25,
}

PKA_NEG = {"D": 3.9, "E": 4.1, "C": 8.3, "Y": 10.1}
PKA_POS = {"K": 10.5, "R": 12.5, "H": 6.0}

SPY001_DN1DC2_SEQ = (
    "EDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG"
)
SPY_TAG_001_I3Y_SEQ = "AHYVMVDAYKPTK"
SPY003_E77Q_SEQ = (
    "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVQTAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT"
)


@dataclass
class ControlSpec:
    control_id: str
    tier: str
    catcher_name: str
    tag_name: str
    catcher_seq: str
    tag_seq: str
    lys_chain: str  # "A" catcher, "B" tag
    lys_idx: int
    glu_chain: str
    glu_idx: int
    asx_chain: str
    asx_idx: int
    sol_good_vs_bad_incl_lowyield: int  # 1=Good+Mid soluble, 0=insol/precip/low-yield
    sol_good_vs_bad_strict_insol: int   # 1=soluble, 0=r2/dog_r2c/3kptN
    cat_active: int                     # 1=active (>3 M^-1 s^-1), 0=dead/ultra-slow (<=3)
    k2_quant: float                     # quantitative M^-1 s^-1 (nan if qualitative only)
    k2_bounded: float                   # bounded value for all-panel Spearman (nan if qualitative positive)
    apo_kind: str                       # AF3_apo1x | Boltz2_apo1x | AF3_holo_chainA_proxy | NA
    apo_key: str
    holo_kind: str                      # AF3_holo | Boltz2_holo | NA
    holo_key: str
    af3_r2_apo_job: str | None
    af3_r2_apo2x_job: str | None


def _make_spy001_f75v_f92a(spy001_seq: str) -> str:
    arr = list(spy001_seq)
    assert arr[77] == "F" and arr[94] == "F"
    arr[77] = "V"
    arr[94] = "A"
    return "".join(arr)


def build_panel_specs(controls_json: Path) -> list[ControlSpec]:
    raw = json.loads(controls_json.read_text())
    cmap = {r["control_id"]: r for r in raw}

    def _c(cid: str) -> dict[str, Any]:
        return cmap[cid]

    def _ch(s: str) -> str:
        return "A" if s == "catcher" else "B"

    specs = [
        # 5 GOOD
        ControlSpec(
            "ctl_lemon", "GOOD", "LemonCatcher", "LemonTag",
            _c("ctl_lemon")["catcher_seq"], _c("ctl_lemon")["tag_seq"],
            _ch(_c("ctl_lemon")["lys_chain"]), int(_c("ctl_lemon")["lys_idx"]),
            _ch(_c("ctl_lemon")["glu_chain"]), int(_c("ctl_lemon")["glu_idx"]),
            _ch(_c("ctl_lemon")["asx_chain"]), int(_c("ctl_lemon")["asx_idx"]),
            1, 1, 1, 6.0e5, 6.0e5,
            "AF3_apo1x", "af3_apo_lemon", "AF3_holo", "af3_holo_lemon",
            "af3_apo_lemon", "af3_apo2x_lemon",
        ),
        ControlSpec(
            "ctl_spy003", "GOOD", "SpyCatcher003", "SpyTag003",
            _c("ctl_spy003")["catcher_seq"], _c("ctl_spy003")["tag_seq"],
            _ch(_c("ctl_spy003")["lys_chain"]), int(_c("ctl_spy003")["lys_idx"]),
            _ch(_c("ctl_spy003")["glu_chain"]), int(_c("ctl_spy003")["glu_idx"]),
            _ch(_c("ctl_spy003")["asx_chain"]), int(_c("ctl_spy003")["asx_idx"]),
            1, 1, 1, 5.5e5, 5.5e5,
            "AF3_apo1x", "af3_apo_spy003", "AF3_holo", "af3_holo_spy003",
            "af3_apo_spy003", "af3_apo2x_spy003",
        ),
        ControlSpec(
            "ctl_spy001", "GOOD", "SpyCatcher001", "SpyTag001",
            _c("ctl_spy001")["catcher_seq"], _c("ctl_spy001")["tag_seq"],
            _ch(_c("ctl_spy001")["lys_chain"]), int(_c("ctl_spy001")["lys_idx"]),
            _ch(_c("ctl_spy001")["glu_chain"]), int(_c("ctl_spy001")["glu_idx"]),
            _ch(_c("ctl_spy001")["asx_chain"]), int(_c("ctl_spy001")["asx_idx"]),
            1, 1, 1, 1.55e3, 1.55e3,
            "Boltz2_apo1x", "ctl_spy001_apo", "AF3_holo", "af3_holo_spy001",
            None, None,
        ),
        ControlSpec(
            "ctl_spy001_dN1dC2", "GOOD", "SpyCatcher001_dN1dC2", "SpyTag001",
            SPY001_DN1DC2_SEQ, _c("ctl_spy001")["tag_seq"],
            "A", 11, "A", 57, "B", 7,
            1, 1, 1, 1.4e3, 1.4e3,
            "AF3_apo1x", "af3_apo_spy001_dN1dC2", "AF3_holo", "af3_holo_spy001_dN1dC2",
            "af3_apo_spy001_dN1dC2", "af3_apo2x_spy001_dN1dC2",
        ),
        ControlSpec(
            "ctl_dog", "GOOD", "DogCatcher", "DogTag",
            _c("ctl_dog")["catcher_seq"], _c("ctl_dog")["tag_seq"],
            _ch(_c("ctl_dog")["lys_chain"]), int(_c("ctl_dog")["lys_idx"]),
            _ch(_c("ctl_dog")["glu_chain"]), int(_c("ctl_dog")["glu_idx"]),
            _ch(_c("ctl_dog")["asx_chain"]), int(_c("ctl_dog")["asx_idx"]),
            1, 1, 1, 760.0, 760.0,
            "AF3_apo1x", "af3_apo_dog", "AF3_holo", "af3_holo_dog",
            "af3_apo_dog", "af3_apo2x_dog",
        ),
        # 7 MID
        ControlSpec(
            "ctl_snoop", "MID", "SnoopCatcher", "SnoopTag",
            _c("ctl_snoop")["catcher_seq"], _c("ctl_snoop")["tag_seq"],
            _ch(_c("ctl_snoop")["lys_chain"]), int(_c("ctl_snoop")["lys_idx"]),
            _ch(_c("ctl_snoop")["glu_chain"]), int(_c("ctl_snoop")["glu_idx"]),
            _ch(_c("ctl_snoop")["asx_chain"]), int(_c("ctl_snoop")["asx_idx"]),
            1, 1, 1, float("nan"), float("nan"),
            "AF3_apo1x", "af3_apo_snoop", "AF3_holo", "af3_holo_snoop",
            "af3_apo_snoop", "af3_apo2x_snoop",
        ),
        ControlSpec(
            "ctl_snoopjr_snoopc", "MID", "SnoopCatcher", "SnoopTagJr",
            _c("ctl_snoopjr_snoopc")["catcher_seq"], _c("ctl_snoopjr_snoopc")["tag_seq"],
            _ch(_c("ctl_snoopjr_snoopc")["lys_chain"]), int(_c("ctl_snoopjr_snoopc")["lys_idx"]),
            _ch(_c("ctl_snoopjr_snoopc")["glu_chain"]), int(_c("ctl_snoopjr_snoopc")["glu_idx"]),
            _ch(_c("ctl_snoopjr_snoopc")["asx_chain"]), int(_c("ctl_snoopjr_snoopc")["asx_idx"]),
            1, 1, 1, float("nan"), float("nan"),
            "AF3_apo1x", "af3_apo_snoop", "AF3_holo", "af3_holo_snoopjr_snoopc",
            "af3_apo_snoop", "af3_apo2x_snoop",
        ),
        ControlSpec(
            "ctl_sdy_dang_short", "MID", "SdyCatcher_DANG_short", "SdyTag",
            _c("ctl_sdy_dang_short")["catcher_seq"], _c("ctl_sdy_dang_short")["tag_seq"],
            _ch(_c("ctl_sdy_dang_short")["lys_chain"]), int(_c("ctl_sdy_dang_short")["lys_idx"]),
            _ch(_c("ctl_sdy_dang_short")["glu_chain"]), int(_c("ctl_sdy_dang_short")["glu_idx"]),
            _ch(_c("ctl_sdy_dang_short")["asx_chain"]), int(_c("ctl_sdy_dang_short")["asx_idx"]),
            0, 1, 1, 75.0, 75.0,
            "AF3_apo1x", "af3_apo_sdy_dC6", "AF3_holo", "af3_holo_sdy_dC6",
            "af3_apo_sdy_dC6", "af3_apo2x_sdy_dC6",
        ),
        ControlSpec(
            "ctl_dog_r2c", "MID", "R2Catcher_WT", "DogTag",
            _c("ctl_dog_r2c")["catcher_seq"], _c("ctl_dog_r2c")["tag_seq"],
            _ch(_c("ctl_dog_r2c")["lys_chain"]), int(_c("ctl_dog_r2c")["lys_idx"]),
            _ch(_c("ctl_dog_r2c")["glu_chain"]), int(_c("ctl_dog_r2c")["glu_idx"]),
            _ch(_c("ctl_dog_r2c")["asx_chain"]), int(_c("ctl_dog_r2c")["asx_idx"]),
            0, 0, 1, 30.0, 30.0,
            "AF3_apo1x", "af3_apo_r2", "AF3_holo", "af3_holo_dog_r2c",
            "af3_apo_r2", "af3_apo2x_r2",
        ),
        ControlSpec(
            "ctl_sdy_wt_short", "MID", "SdyCatcher_WT_short", "SdyTag",
            _c("ctl_sdy_wt_short")["catcher_seq"], _c("ctl_sdy_wt_short")["tag_seq"],
            _ch(_c("ctl_sdy_wt_short")["lys_chain"]), int(_c("ctl_sdy_wt_short")["lys_idx"]),
            _ch(_c("ctl_sdy_wt_short")["glu_chain"]), int(_c("ctl_sdy_wt_short")["glu_idx"]),
            _ch(_c("ctl_sdy_wt_short")["asx_chain"]), int(_c("ctl_sdy_wt_short")["asx_idx"]),
            0, 1, 1, float("nan"), 18.0,
            "Boltz2_apo1x", "ctl_sdy_wt_short_apo", "Boltz2_holo", "ctl_sdy_wt_short_holo",
            None, None,
        ),
        ControlSpec(
            "ctl_sdy_dang_long", "MID", "SdyCatcher_DANG_long", "SdyTag",
            _c("ctl_sdy_dang_long")["catcher_seq"], _c("ctl_sdy_dang_long")["tag_seq"],
            _ch(_c("ctl_sdy_dang_long")["lys_chain"]), int(_c("ctl_sdy_dang_long")["lys_idx"]),
            _ch(_c("ctl_sdy_dang_long")["glu_chain"]), int(_c("ctl_sdy_dang_long")["glu_idx"]),
            _ch(_c("ctl_sdy_dang_long")["asx_chain"]), int(_c("ctl_sdy_dang_long")["asx_idx"]),
            0, 1, 1, float("nan"), 15.0,
            "AF3_apo1x", "af3_apo_sdy_long", "AF3_holo", "af3_holo_sdy_long",
            "af3_apo_sdy_long", "af3_apo2x_sdy_long",
        ),
        ControlSpec(
            "ctl_spy001_sdytag", "MID", "SpyCatcher001", "SdyTag",
            _c("ctl_spy001")["catcher_seq"], _c("ctl_sdy_dang_short")["tag_seq"],
            "A", 34, "A", 80, "B", 7,
            1, 1, 0, 1.0, 1.0,
            "Boltz2_apo1x", "ctl_spy001_apo", "AF3_holo", "af3_holo_spy001_sdytag",
            None, None,
        ),
        # 9 BAD
        ControlSpec(
            "ctl_spy001_e77d", "BAD_Cat", "SpyCatcher001_E77D", "SpyTag001",
            _c("ctl_spy001_e77d")["catcher_seq"], _c("ctl_spy001_e77d")["tag_seq"],
            _ch(_c("ctl_spy001_e77d")["lys_chain"]), int(_c("ctl_spy001_e77d")["lys_idx"]),
            _ch(_c("ctl_spy001_e77d")["glu_chain"]), int(_c("ctl_spy001_e77d")["glu_idx"]),
            _ch(_c("ctl_spy001_e77d")["asx_chain"]), int(_c("ctl_spy001_e77d")["asx_idx"]),
            1, 1, 0, float("nan"), 0.01,
            "Boltz2_apo1x", "ctl_spy001_e77d_apo", "AF3_holo", "af3_holo_spy001_e77d",
            None, None,
        ),
        ControlSpec(
            "ctl_spy003_e77q", "BAD_Cat", "SpyCatcher003_E77Q", "SpyTag003",
            SPY003_E77Q_SEQ, _c("ctl_spy003")["tag_seq"],
            "A", 34, "A", 80, "B", 10,
            1, 1, 0, 0.0, 1e-4,
            "NA", "", "NA", "",
            None, None,
        ),
        ControlSpec(
            "ctl_spy001_f75v_f92a_i3y", "BAD_Cat", "SpyCatcher001_F75V_F92A", "SpyTag001_I3Y",
            _make_spy001_f75v_f92a(_c("ctl_spy001")["catcher_seq"]), SPY_TAG_001_I3Y_SEQ,
            "A", 34, "A", 80, "B", 7,
            1, 1, 0, 0.0, 1e-3,
            "AF3_holo_chainA_proxy", "af3_holo_spy001_f75v_f92a_i3y", "AF3_holo", "af3_holo_spy001_f75v_f92a_i3y",
            None, None,
        ),
        ControlSpec(
            "ctl_dnipb2_split", "BAD_Cat", "dnIPB-2_catcher", "dnIPB-2_tag",
            _c("ctl_dnipb2_split")["catcher_seq"], _c("ctl_dnipb2_split")["tag_seq"],
            _ch(_c("ctl_dnipb2_split")["lys_chain"]), int(_c("ctl_dnipb2_split")["lys_idx"]),
            _ch(_c("ctl_dnipb2_split")["glu_chain"]), int(_c("ctl_dnipb2_split")["glu_idx"]),
            _ch(_c("ctl_dnipb2_split")["asx_chain"]), int(_c("ctl_dnipb2_split")["asx_idx"]),
            1, 1, 0, 0.1, 0.1,
            "AF3_apo1x", "af3_apo_dnipb2", "AF3_holo", "af3_holo_dnipb2",
            "af3_apo_dnipb2", "af3_apo2x_dnipb2",
        ),
        ControlSpec(
            "ctl_dnipb1_split", "BAD_Cat", "dnIPB-1_catcher", "dnIPB-1_tag",
            _c("ctl_dnipb1_split")["catcher_seq"], _c("ctl_dnipb1_split")["tag_seq"],
            _ch(_c("ctl_dnipb1_split")["lys_chain"]), int(_c("ctl_dnipb1_split")["lys_idx"]),
            _ch(_c("ctl_dnipb1_split")["glu_chain"]), int(_c("ctl_dnipb1_split")["glu_idx"]),
            _ch(_c("ctl_dnipb1_split")["asx_chain"]), int(_c("ctl_dnipb1_split")["asx_idx"]),
            1, 1, 0, 0.0, 1e-4,
            "AF3_apo1x", "af3_apo_dnipb1", "AF3_holo", "af3_holo_dnipb1",
            "af3_apo_dnipb1", "af3_apo2x_dnipb1",
        ),
        ControlSpec(
            "ctl_lemon_dead", "BAD_Cat", "LemonCatcher", "LemonTag_M115P_D117A",
            _c("ctl_lemon_dead")["catcher_seq"], _c("ctl_lemon_dead")["tag_seq"],
            _ch(_c("ctl_lemon_dead")["lys_chain"]), int(_c("ctl_lemon_dead")["lys_idx"]),
            _ch(_c("ctl_lemon_dead")["glu_chain"]), int(_c("ctl_lemon_dead")["glu_idx"]),
            _ch(_c("ctl_lemon_dead")["asx_chain"]), int(_c("ctl_lemon_dead")["asx_idx"]),
            1, 1, 0, 0.0, 1e-4,
            "AF3_apo1x", "af3_apo_lemon", "AF3_holo", "af3_holo_lemon_dead",
            "af3_apo_lemon", "af3_apo2x_lemon",
        ),
        ControlSpec(
            "ctl_r2", "BAD_Sol_Slow", "R2Catcher_WT", "R2Tag_WT",
            _c("ctl_r2")["catcher_seq"], _c("ctl_r2")["tag_seq"],
            _ch(_c("ctl_r2")["lys_chain"]), int(_c("ctl_r2")["lys_idx"]),
            _ch(_c("ctl_r2")["glu_chain"]), int(_c("ctl_r2")["glu_idx"]),
            _ch(_c("ctl_r2")["asx_chain"]), int(_c("ctl_r2")["asx_idx"]),
            0, 0, 0, 3.0, 3.0,
            "AF3_apo1x", "af3_apo_r2", "AF3_holo", "af3_holo_r2",
            "af3_apo_r2", "af3_apo2x_r2",
        ),
        ControlSpec(
            "ctl_3kptN", "BAD_Sol", "3kptN_catcher", "3kptN_tag",
            _c("ctl_3kptN")["catcher_seq"], _c("ctl_3kptN")["tag_seq"],
            _ch(_c("ctl_3kptN")["lys_chain"]), int(_c("ctl_3kptN")["lys_idx"]),
            _ch(_c("ctl_3kptN")["glu_chain"]), int(_c("ctl_3kptN")["glu_idx"]),
            _ch(_c("ctl_3kptN")["asx_chain"]), int(_c("ctl_3kptN")["asx_idx"]),
            0, 0, 0, 0.0, 1e-4,
            "AF3_apo1x", "af3_apo_3kptN", "Boltz2_holo", "ctl_3kptN_holo",
            "af3_apo_3kptN", "af3_apo2x_3kptN",
        ),
        ControlSpec(
            "ctl_snoopjr_dogc_nonreactive", "BAD_Cross", "DogCatcher", "SnoopTagJr",
            _c("ctl_snoopjr_dogc_nonreactive")["catcher_seq"], _c("ctl_snoopjr_dogc_nonreactive")["tag_seq"],
            _ch(_c("ctl_snoopjr_dogc_nonreactive")["lys_chain"]), int(_c("ctl_snoopjr_dogc_nonreactive")["lys_idx"]),
            _ch(_c("ctl_snoopjr_dogc_nonreactive")["glu_chain"]), int(_c("ctl_snoopjr_dogc_nonreactive")["glu_idx"]),
            _ch(_c("ctl_snoopjr_dogc_nonreactive")["asx_chain"]), int(_c("ctl_snoopjr_dogc_nonreactive")["asx_idx"]),
            1, 1, 0, 0.0, 1e-4,
            "AF3_apo1x", "af3_apo_dog", "AF3_holo", "af3_holo_snoopjr_dogc_bad",
            "af3_apo_dog", "af3_apo2x_dog",
        ),
    ]
    assert len(specs) == 21
    return specs


def compute_net_charge(seq: str, ph: float) -> float:
    q = 1.0 / (1.0 + 10.0 ** (ph - 8.0)) - 1.0 / (1.0 + 10.0 ** (3.6 - ph))
    for aa in seq:
        if aa in PKA_POS:
            q += 1.0 / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
        elif aa in PKA_NEG:
            q -= 1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    return q


def compute_pi(seq: str) -> float:
    lo, hi = 1.0, 14.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if compute_net_charge(seq, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def compute_seq_metrics(seq: str) -> dict[str, float]:
    s = seq.strip().upper()
    n = len(s)
    gravy = sum(KD_SCALE.get(aa, 0.0) for aa in s) / n
    raw_cam = [CAMSOL_RES_SCORE.get(aa, 0.0) for aa in s]
    # 7-residue window smoothed intrinsic CamSol proxy
    win7 = []
    for i in range(n):
        lo = max(0, i - 3)
        hi = min(n, i + 4)
        win7.append(sum(raw_cam[lo:hi]) / (hi - lo))
    return {
        "L_catcher": float(n),
        "q7_4": compute_net_charge(s, 7.4),
        "pI": compute_pi(s),
        "GRAVY": gravy,
        "CamSol_intrinsic_proxy": sum(win7) / n,
        "CamSol_min7": min(win7),
    }


def resolve_model_cifs(
    kind: str,
    key: str,
    af3_preds: Path,
    boltz_v1: Path,
    boltz_v2: Path,
    max_models: int = 5,
) -> list[tuple[str, Path]]:
    if kind == "NA" or not key:
        return []
    out: list[tuple[str, Path]] = []
    if kind in ("AF3_apo1x", "AF3_holo", "AF3_holo_chainA_proxy"):
        jdir = af3_preds / key
        if jdir.exists():
            # Take seed-101_sample-0..4 first (up to max_models), then seed-202 if needed
            for sdir in sorted(jdir.glob("seed-*_sample-*")):
                cifs = sorted(sdir.glob("*_model.cif"))
                if cifs:
                    out.append((sdir.name, cifs[0]))
                if len(out) >= max_models:
                    break
    elif kind in ("Boltz2_apo1x", "Boltz2_holo"):
        for base in (boltz_v2, boltz_v1):
            pdir = base / f"boltz_results_{key}" / "predictions" / key
            if pdir.exists():
                for cif in sorted(pdir.glob(f"{key}_model_*.cif")):
                    out.append((cif.stem.replace(f"{key}_", ""), cif))
                    if len(out) >= max_models:
                        break
                if out:
                    break
    return out


def _structure_to_pdb_file(structure: Bio.PDB.Structure.Structure, keep_chains: set[str] | None, out_pdb: Path) -> None:
    class ChainSelect(Bio.PDB.Select):
        def accept_chain(self, chain: Bio.PDB.Chain.Chain) -> int:
            return 1 if (keep_chains is None or chain.id in keep_chains) else 0

        def accept_residue(self, residue: Bio.PDB.Residue.Residue) -> int:
            return 1 if residue.id[0] == " " else 0

    io = Bio.PDB.PDBIO()
    io.set_structure(structure)
    io.save(str(out_pdb), ChainSelect())


def _collect_atoms_from_chain(chain: Bio.PDB.Chain.Chain) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    for res in chain.get_residues():
        if res.id[0] != " ":
            continue
        rnum = int(res.id[1])
        rname = res.get_resname().strip()
        for atom in res.get_atoms():
            elem = (atom.element or atom.get_name()[0]).strip().upper()
            if elem == "H":
                continue
            atoms.append({
                "resseq": rnum,
                "resname": rname,
                "atom": atom.get_name().strip(),
                "elem": elem,
                "xyz": np.asarray(atom.get_coord(), dtype=np.float64),
            })
    return atoms


def get_cleft_resseqs(holo_cif: Path) -> set[int]:
    """Identify Catcher (chain A) residues contacting Tag (chain B, heavy atom <= 5.0 A)."""
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("holo", str(holo_cif))
    model = struct[0]
    if "A" not in model or "B" not in model:
        return set()
    a_atoms = _collect_atoms_from_chain(model["A"])
    b_atoms = _collect_atoms_from_chain(model["B"])
    if not a_atoms or not b_atoms:
        return set()
    b_xyz = np.asarray([a["xyz"] for a in b_atoms], dtype=np.float64)
    a_xyz = np.asarray([a["xyz"] for a in a_atoms], dtype=np.float64)
    tree = cKDTree(b_xyz)
    dists, _ = tree.query(a_xyz, k=1)
    return {a_atoms[i]["resseq"] for i, d in enumerate(dists) if d <= 5.0}


def compute_apo_structure_metrics(
    cif_path: Path,
    cleft_resseqs: set[int],
    tmp_dir: Path,
) -> dict[str, float]:
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("apo", str(cif_path))
    model = struct[0]
    chain_a = model["A"]
    pdb_path = tmp_dir / "apo_A.pdb"
    _structure_to_pdb_file(struct, {"A"}, pdb_path)

    fs_struct = freesasa.Structure(str(pdb_path))
    fs_res = freesasa.calc(fs_struct)
    classified = freesasa.classifyResults(fs_res, fs_struct)
    total_sasa = float(fs_res.totalArea())
    apolar_sasa = float(classified.get("Apolar", 0.0))
    apolar_frac = apolar_sasa / total_sasa if total_sasa > 0 else float("nan")

    # Align freesasa atoms with Bio.PDB heavy atoms by order (same PDB written from chain A)
    atoms_a: list[dict[str, Any]] = []
    # Map (resseq, atom_name) -> xyz from Bio.PDB
    coord_map: dict[tuple[int, str], np.ndarray] = {}
    res_aa: dict[int, str] = {}
    for res in chain_a.get_residues():
        if res.id[0] != " ":
            continue
        rn = int(res.id[1])
        res_aa[rn] = THREE_TO_ONE.get(res.get_resname().strip(), "A")
        for atom in res.get_atoms():
            an = atom.get_name().strip()
            coord_map[(rn, an)] = np.asarray(atom.get_coord(), dtype=np.float64)

    res_sc_sasa: dict[int, float] = defaultdict(float)
    res_apolar_sasa: dict[int, float] = defaultdict(float)
    res_coords: dict[int, list[np.ndarray]] = defaultdict(list)

    for idx in range(fs_struct.nAtoms()):
        rn = int(fs_struct.residueNumber(idx))
        rname = fs_struct.residueName(idx).strip()
        an = fs_struct.atomName(idx).strip()
        sa = float(fs_res.atomArea(idx))
        xyz = coord_map.get((rn, an))
        if xyz is None:
            continue
        is_bb = an in BACKBONE_ATOMS
        if not is_bb:
            res_sc_sasa[rn] += sa
        # Apolar atoms (C or S)
        if an.startswith("C") or an.startswith("S"):
            res_apolar_sasa[rn] += sa
        res_coords[rn].append(xyz)
        atoms_a.append({
            "resseq": rn,
            "resname": rname,
            "atom": an,
            "is_bb": is_bb,
            "xyz": xyz,
            "sa": sa,
        })

    # 1. Max contiguous exposed hydrophobic patch (4.5 A clustering on exposed hydrophobic sidechain atoms >2 A^2)
    patch_idxs = [
        i for i, a in enumerate(atoms_a)
        if a["resname"] in HYD_PATCH_RES and not a["is_bb"] and a["sa"] > 2.0
    ]
    max_hyd_patch = 0.0
    if patch_idxs:
        p_xyz = np.asarray([atoms_a[i]["xyz"] for i in patch_idxs], dtype=np.float64)
        p_tree = cKDTree(p_xyz)
        visited: set[int] = set()
        for start in range(len(patch_idxs)):
            if start in visited:
                continue
            q = deque([start])
            visited.add(start)
            area = 0.0
            while q:
                u = q.popleft()
                area += atoms_a[patch_idxs[u]]["sa"]
                for v in p_tree.query_ball_point(p_xyz[u], 4.5):
                    if v not in visited:
                        visited.add(v)
                        q.append(v)
            if area > max_hyd_patch:
                max_hyd_patch = area

    # 2. Cleft hydrophobic SASA (apolar SASA on Tag-contacting cleft residues)
    cleft_hyd_sasa = sum(res_apolar_sasa.get(rn, 0.0) for rn in cleft_resseqs) if cleft_resseqs else float("nan")

    # 3. SAP (Chennamsetty 2009): atom-centered 5.0 A neighborhood over exposed hydrophobic sidechains
    # Compute residue SAP contributions w_r = (sc_sasa / max_sc_sasa) * BM_NORM[aa]
    res_sap_term: dict[int, float] = {}
    res_rep_xyz: dict[int, np.ndarray] = {}
    for rn, aa in res_aa.items():
        frac = min(1.0, res_sc_sasa.get(rn, 0.0) / MAX_SC_ASA.get(aa, 120.0))
        res_sap_term[rn] = frac * BM_NORM.get(aa, 0.0)
        if res_coords[rn]:
            res_rep_xyz[rn] = np.mean(np.asarray(res_coords[rn], dtype=np.float64), axis=0)

    all_xyz = np.asarray([a["xyz"] for a in atoms_a], dtype=np.float64)
    all_rn = [a["resseq"] for a in atoms_a]
    tree_all = cKDTree(all_xyz)

    # Atom-level SAP: for each atom i, sum res_sap_term[r] over unique residues having any atom within 5.0 A of atom i
    atom_saps: list[float] = []
    res_max_atom_sap: dict[int, float] = defaultdict(lambda: -1e9)
    for i, a in enumerate(atoms_a):
        nbrs = tree_all.query_ball_point(a["xyz"], 5.0)
        nbr_rns = {all_rn[j] for j in nbrs}
        val = sum(res_sap_term.get(r, 0.0) for r in nbr_rns)
        atom_saps.append(val)
        rn = a["resseq"]
        if val > res_max_atom_sap[rn]:
            res_max_atom_sap[rn] = val

    sap_max = max(atom_saps) if atom_saps else float("nan")
    sap_sum_pos = sum(max(0.0, v) for v in res_max_atom_sap.values()) if res_max_atom_sap else float("nan")

    return {
        "apolar_sasa_frac": apolar_frac,
        "hyd_sasa_per_res_A2": apolar_sasa / max(1, len(res_aa)),
        "max_hyd_patch_A2": max_hyd_patch,
        "cleft_hyd_SASA_A2": cleft_hyd_sasa,
        "SAP_max": sap_max,
        "SAP_sum_pos": sap_sum_pos,
    }


def compute_holo_geom_and_rasa(
    cif_path: Path,
    spec: ControlSpec,
    tmp_dir: Path,
    pdb_out_for_propka: Path,
) -> dict[str, float]:
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("holo", str(cif_path))
    model = struct[0]
    _structure_to_pdb_file(struct, {"A", "B"}, pdb_out_for_propka)

    fs_struct = freesasa.Structure(str(pdb_out_for_propka))
    fs_res = freesasa.calc(fs_struct)
    res_area = fs_res.residueAreas()

    def _get_rasa(ch: str, idx: int) -> float:
        ch_map = res_area.get(ch, {})
        ra = ch_map.get(str(idx))
        if ra is None:
            return float("nan")
        aa1 = THREE_TO_ONE.get(ra.residueType.strip(), "A")
        return float(ra.total) / MAX_ASA.get(aa1, 180.0)

    r_k = _get_rasa(spec.lys_chain, spec.lys_idx)
    r_e = _get_rasa(spec.glu_chain, spec.glu_idx)
    r_a = _get_rasa(spec.asx_chain, spec.asx_idx)
    triad_rasas = [x for x in (r_k, r_e, r_a) if math.isfinite(x)]
    mean_triad_rasa = sum(triad_rasas) / len(triad_rasas) if triad_rasas else float("nan")

    def _atom_xyz(ch: str, rnum: int, anames: list[str]) -> list[np.ndarray]:
        pts: list[np.ndarray] = []
        if ch not in model:
            return pts
        res_map = {int(r.id[1]): r for r in model[ch].get_residues() if r.id[0] == " "}
        res = res_map.get(rnum)
        if res is None:
            return pts
        for an in anames:
            if an in res:
                pts.append(np.asarray(res[an].get_coord(), dtype=np.float64))
        return pts

    k_nz = _atom_xyz(spec.lys_chain, spec.lys_idx, ["NZ"])
    a_cg = _atom_xyz(spec.asx_chain, spec.asx_idx, ["CG"])
    d_nz_cg = float(np.linalg.norm(k_nz[0] - a_cg[0])) if (k_nz and a_cg) else float("nan")

    e_oxy = _atom_xyz(spec.glu_chain, spec.glu_idx, ["OE1", "OE2", "OD1", "OD2", "NE2"])
    a_pol = _atom_xyz(spec.asx_chain, spec.asx_idx, ["OD1", "OD2", "ND2"])
    if e_oxy and a_pol:
        d_cat_acid = min(float(np.linalg.norm(ex - ax)) for ex in e_oxy for ax in a_pol)
    else:
        d_cat_acid = float("nan")
    if e_oxy and k_nz:
        d_acid_nz = min(float(np.linalg.norm(ex - k_nz[0])) for ex in e_oxy)
    else:
        d_acid_nz = float("nan")

    return {
        "holo_mean_triad_rASA": mean_triad_rasa,
        "d_NZ_CG_A": d_nz_cg,
        "d_cat_acid_A": d_cat_acid,
        "d_acid_NZ_A": d_acid_nz,
    }


def run_batch_propka(tasks: list[dict[str, Any]], qm_dft_python: str) -> dict[str, dict[str, float]]:
    if not tasks:
        return {}
    helper = """
import json, sys, propka.run
tasks = json.loads(sys.stdin.read())
out = {}
for t in tasks:
    try:
        mol = propka.run.single(t["pdb"], optargs=["--quiet"], write_pka=False)
        grps = mol.conformations["AVR"].groups
        pka_map = {(g.atom.chain_id, int(g.atom.res_num)): float(g.pka_value) for g in grps}
        out[t["key"]] = {
            "pKa_Lys": pka_map.get((t["lys_ch"], int(t["lys_idx"])), float("nan")),
            "pKa_cat_acid": pka_map.get((t["glu_ch"], int(t["glu_idx"])), float("nan")),
            "pKa_Asx_tag": pka_map.get((t["asx_ch"], int(t["asx_idx"])), float("nan")),
        }
    except Exception as exc:
        out[t["key"]] = {"pKa_Lys": float("nan"), "pKa_cat_acid": float("nan"), "pKa_Asx_tag": float("nan"), "err": str(exc)}
print(json.dumps(out))
"""
    proc = subprocess.run(
        [qm_dft_python, "-c", helper],
        input=json.dumps(tasks),
        text=True,
        capture_output=True,
        check=True,
    )
    return json.loads(proc.stdout)


def load_r2_existing_metrics(
    af3_summary_tsv: Path,
    boltz_v1_tsv: Path,
    boltz_v2_tsv: Path,
    specs: list[ControlSpec],
) -> dict[str, dict[str, float]]:
    af3_by_job: dict[str, list[dict[str, str]]] = defaultdict(list)
    if af3_summary_tsv.exists():
        with af3_summary_tsv.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                af3_by_job[r["job_id"]].append(r)

    b_by_target: dict[str, dict[str, str]] = {}
    for bp in (boltz_v1_tsv, boltz_v2_tsv):
        if bp.exists():
            with bp.open() as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    b_by_target[r["target"]] = r

    out: dict[str, dict[str, float]] = {}
    for sp in specs:
        apo1x_med_plddt = float("nan")
        apo2x_max_ipsae = float("nan")
        if sp.af3_r2_apo_job and sp.af3_r2_apo_job in af3_by_job:
            vals = [float(r["mean_plddt"]) for r in af3_by_job[sp.af3_r2_apo_job]]
            apo1x_med_plddt = float(statistics.median(vals))
        elif sp.apo_kind == "Boltz2_apo1x" and sp.apo_key in b_by_target:
            apo1x_med_plddt = float(b_by_target[sp.apo_key]["best_iptm_cplddt"]) * 100.0

        if sp.af3_r2_apo2x_job and sp.af3_r2_apo2x_job in af3_by_job:
            vals = [float(r["ipsae"]) for r in af3_by_job[sp.af3_r2_apo2x_job]]
            apo2x_max_ipsae = float(max(vals))
        out[sp.control_id] = {
            "apo1x_med_pLDDT": apo1x_med_plddt,
            "apo2x_max_ipsae": apo2x_max_ipsae,
        }
    return out


def compute_auroc_mw(scores: list[float], labels: list[int]) -> tuple[float, str, float]:
    """Compute directional AUROC (>=0.5), optimal direction ('high' or 'low' -> pos=1), and two-sided MW p."""
    pairs = [(s, y) for s, y in zip(scores, labels) if s is not None and math.isfinite(s) and y in (0, 1)]
    pos = [s for s, y in pairs if y == 1]
    neg = [s for s, y in pairs if y == 0]
    if len(pos) < 2 or len(neg) < 2:
        return float("nan"), "NA", float("nan")
    wins = 0.0
    for sp in pos:
        for sn in neg:
            if sp > sn:
                wins += 1.0
            elif sp == sn:
                wins += 0.5
    auc_high = wins / (len(pos) * len(neg))
    if auc_high >= 0.5:
        auc = auc_high
        direction = "higher_is_pos"
    else:
        auc = 1.0 - auc_high
        direction = "lower_is_pos"
    res = mannwhitneyu(pos, neg, alternative="two-sided")
    return auc, direction, float(res.pvalue)


def fmt_mean_sd(vals: list[float], dec: int = 3) -> tuple[float, float, str]:
    clean = [v for v in vals if v is not None and math.isfinite(v)]
    if not clean:
        return float("nan"), float("nan"), "NA"
    m = float(np.mean(clean))
    sd = float(np.std(clean, ddof=1)) if len(clean) > 1 else 0.0
    return m, sd, f"{m:.{dec}f} +/- {sd:.{dec}f}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--controls-json", default="<DATA_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json")
    ap.add_argument("--af3-preds", default="<DATA_ROOT>/peptide_tag/r2_af3/preds")
    ap.add_argument("--af3-summary", default="<DATA_ROOT>/peptide_tag/r2_af3/summary_af3_r2.tsv")
    ap.add_argument("--boltz-v1-preds", default="<DATA_ROOT>/peptide_tag/controls_v1/boltz2/preds")
    ap.add_argument("--boltz-v2-preds", default="<DATA_ROOT>/peptide_tag/controls_v2/boltz2/preds")
    ap.add_argument("--boltz-v1-summary", default="<DATA_ROOT>/peptide_tag/controls_v1/boltz2/summary.tsv")
    ap.add_argument("--boltz-v2-summary", default="<DATA_ROOT>/peptide_tag/controls_v2/boltz2/summary.tsv")
    ap.add_argument("--qm-dft-python", default="<DATA_ROOT>/miniforge3/envs/qm_dft/bin/python")
    ap.add_argument("--max-models", type=int, default=5)
    ap.add_argument("--out-dir", default="<DATA_ROOT>/peptide_tag/results/xval_optionA")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    af3_preds = Path(args.af3_preds)
    boltz_v1 = Path(args.boltz_v1_preds)
    boltz_v2 = Path(args.boltz_v2_preds)

    specs = build_panel_specs(Path(args.controls_json))
    r2_existing = load_r2_existing_metrics(
        Path(args.af3_summary), Path(args.boltz_v1_summary), Path(args.boltz_v2_summary), specs
    )

    per_model_rows: list[dict[str, Any]] = []
    panel_rows: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory(prefix="tier0_xval_") as td_str:
        td = Path(td_str)
        propka_tasks: list[dict[str, Any]] = []
        holo_cache: list[tuple[ControlSpec, str, Path, dict[str, float]]] = []

        for sp in specs:
            seq_m = compute_seq_metrics(sp.catcher_seq)
            apo_cifs = resolve_model_cifs(sp.apo_kind, sp.apo_key, af3_preds, boltz_v1, boltz_v2, args.max_models)
            holo_cifs = resolve_model_cifs(sp.holo_kind, sp.holo_key, af3_preds, boltz_v1, boltz_v2, args.max_models)

            cleft_res = get_cleft_resseqs(holo_cifs[0][1]) if holo_cifs else set()

            apo_metrics_list: list[dict[str, float]] = []
            for mlabel, cif in apo_cifs:
                am = compute_apo_structure_metrics(cif, cleft_res, td)
                apo_metrics_list.append(am)
                per_model_rows.append({
                    "control_id": sp.control_id,
                    "state": "apo1x",
                    "source": sp.apo_kind,
                    "model_label": mlabel,
                    **am,
                })

            for mlabel, cif in holo_cifs:
                pdb_p = td / f"{sp.control_id}_{mlabel}_holo.pdb"
                hm = compute_holo_geom_and_rasa(cif, sp, td, pdb_p)
                task_key = f"{sp.control_id}::{mlabel}"
                propka_tasks.append({
                    "key": task_key,
                    "pdb": str(pdb_p),
                    "lys_ch": sp.lys_chain,
                    "lys_idx": sp.lys_idx,
                    "glu_ch": sp.glu_chain,
                    "glu_idx": sp.glu_idx,
                    "asx_ch": sp.asx_chain,
                    "asx_idx": sp.asx_idx,
                })
                holo_cache.append((sp, mlabel, cif, hm))

        print(f"[Tier0] Running batch PROPKA3 on {len(propka_tasks)} holo models...", flush=True)
        propka_out = run_batch_propka(propka_tasks, args.qm_dft_python)

        holo_by_cid: dict[str, list[dict[str, float]]] = defaultdict(list)
        for sp, mlabel, cif, hm in holo_cache:
            pk = propka_out.get(f"{sp.control_id}::{mlabel}", {})
            merged = {
                **hm,
                "pKa_Lys": float(pk.get("pKa_Lys", float("nan"))),
                "pKa_cat_acid": float(pk.get("pKa_cat_acid", float("nan"))),
                "pKa_Asx_tag": float(pk.get("pKa_Asx_tag", float("nan"))),
            }
            holo_by_cid[sp.control_id].append(merged)
            per_model_rows.append({
                "control_id": sp.control_id,
                "state": "holo",
                "source": sp.holo_kind,
                "model_label": mlabel,
                **merged,
            })

        # Re-index apo per-model rows cleanly
        apo_by_cid: dict[str, list[dict[str, float]]] = defaultdict(list)
        for r in per_model_rows:
            if r["state"] == "apo1x":
                apo_by_cid[r["control_id"]].append(r)

        apo_keys = ["apolar_sasa_frac", "hyd_sasa_per_res_A2", "max_hyd_patch_A2", "cleft_hyd_SASA_A2", "SAP_max", "SAP_sum_pos"]
        holo_keys = ["pKa_Lys", "pKa_cat_acid", "pKa_Asx_tag", "holo_mean_triad_rASA", "d_NZ_CG_A", "d_cat_acid_A", "d_acid_NZ_A"]

        for sp in specs:
            seq_m = compute_seq_metrics(sp.catcher_seq)
            apo_ms = apo_by_cid[sp.control_id]
            holo_ms = holo_by_cid[sp.control_id]
            r2m = r2_existing[sp.control_id]

            row: dict[str, Any] = {
                "control_id": sp.control_id,
                "tier": sp.tier,
                "catcher_name": sp.catcher_name,
                "tag_name": sp.tag_name,
                "sol_good_vs_bad_incl_lowyield": sp.sol_good_vs_bad_incl_lowyield,
                "sol_good_vs_bad_strict_insol": sp.sol_good_vs_bad_strict_insol,
                "cat_active": sp.cat_active,
                "k2_quant": sp.k2_quant,
                "k2_bounded": sp.k2_bounded,
                "apo_source": sp.apo_kind,
                "holo_source": sp.holo_kind,
                "n_apo_models": len(apo_ms),
                "n_holo_models": len(holo_ms),
                "L_catcher": int(seq_m["L_catcher"]),
                "q7_4": round(seq_m["q7_4"], 3),
                "pI": round(seq_m["pI"], 3),
                "GRAVY": round(seq_m["GRAVY"], 4),
                "CamSol_intrinsic_proxy": round(seq_m["CamSol_intrinsic_proxy"], 4),
                "CamSol_min7": round(seq_m["CamSol_min7"], 4),
                "apo1x_med_pLDDT": round(r2m["apo1x_med_pLDDT"], 3) if math.isfinite(r2m["apo1x_med_pLDDT"]) else float("nan"),
                "apo2x_max_ipsae": round(r2m["apo2x_max_ipsae"], 4) if math.isfinite(r2m["apo2x_max_ipsae"]) else float("nan"),
            }
            for k in apo_keys:
                m, sd, txt = fmt_mean_sd([r[k] for r in apo_ms], dec=3)
                row[f"{k}_mean"] = m
                row[f"{k}_sd"] = sd
                row[f"{k}_mean_sd"] = txt
            for k in holo_keys:
                m, sd, txt = fmt_mean_sd([r[k] for r in holo_ms], dec=3)
                row[f"{k}_mean"] = m
                row[f"{k}_sd"] = sd
                row[f"{k}_mean_sd"] = txt
            panel_rows.append(row)

    # Write per-model TSV
    pm_fields = [
        "control_id", "state", "source", "model_label",
        "apolar_sasa_frac", "hyd_sasa_per_res_A2", "max_hyd_patch_A2", "cleft_hyd_SASA_A2",
        "SAP_max", "SAP_sum_pos",
        "pKa_Lys", "pKa_cat_acid", "pKa_Asx_tag", "holo_mean_triad_rASA",
        "d_NZ_CG_A", "d_cat_acid_A", "d_acid_NZ_A",
    ]
    with (out_dir / "tier0_surface_pka_per_model.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pm_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in per_model_rows:
            w.writerow({k: (f"{r[k]:.4f}" if isinstance(r.get(k), float) and math.isfinite(r[k]) else r.get(k, "NA")) for k in pm_fields})

    # Write panel TSV
    panel_fields = list(panel_rows[0].keys())
    with (out_dir / "tier0_surface_pka_panel.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=panel_fields, delimiter="\t")
        w.writeheader()
        for r in panel_rows:
            w.writerow({k: (f"{r[k]:.4f}" if isinstance(r[k], float) and math.isfinite(r[k]) else ("nan" if isinstance(r[k], float) else r[k])) for k in panel_fields})

    # Statistical cross-validation summary
    sol_metrics = [
        ("apolar_sasa_frac", "apolar_sasa_frac_mean"),
        ("hyd_sasa_per_res_A2", "hyd_sasa_per_res_A2_mean"),
        ("max_hyd_patch_A2", "max_hyd_patch_A2_mean"),
        ("cleft_hyd_SASA_A2", "cleft_hyd_SASA_A2_mean"),
        ("SAP_max", "SAP_max_mean"),
        ("SAP_sum_pos", "SAP_sum_pos_mean"),
        ("GRAVY", "GRAVY"),
        ("CamSol_intrinsic_proxy", "CamSol_intrinsic_proxy"),
        ("CamSol_min7", "CamSol_min7"),
        ("q7.4", "q7_4"),
        ("pI", "pI"),
        ("L_catcher", "L_catcher"),
        ("apo2x_max_ipsae", "apo2x_max_ipsae"),
        ("apo1x_med_pLDDT", "apo1x_med_pLDDT"),
    ]
    cat_metrics = [
        ("pKa_Lys", "pKa_Lys_mean"),
        ("pKa_cat_acid", "pKa_cat_acid_mean"),
        ("pKa_Asx_tag", "pKa_Asx_tag_mean"),
        ("holo_mean_triad_rASA", "holo_mean_triad_rASA_mean"),
        ("d_NZ_CG_A", "d_NZ_CG_A_mean"),
        ("d_cat_acid_A", "d_cat_acid_A_mean"),
        ("d_acid_NZ_A", "d_acid_NZ_A_mean"),
    ]

    # Deduplicated unique-catcher rows (first occurrence per unique catcher_seq)
    seen_cseq: set[str] = set()
    uniq_rows: list[dict[str, Any]] = []
    for sp, row in zip(specs, panel_rows):
        if sp.catcher_seq not in seen_cseq:
            seen_cseq.add(sp.catcher_seq)
            uniq_rows.append(row)

    summary_rows: list[dict[str, Any]] = []

    def _eval_sol(task_name: str, rows_sub: list[dict[str, Any]], label_col: str) -> None:
        for mname, col in sol_metrics:
            vals = [float(r[col]) for r in rows_sub]
            labs = [int(r[label_col]) for r in rows_sub]
            auc, direction, mwp = compute_auroc_mw(vals, labs)
            pos_v = [v for v, y in zip(vals, labs) if y == 1 and math.isfinite(v)]
            neg_v = [v for v, y in zip(vals, labs) if y == 0 and math.isfinite(v)]
            _, _, pos_txt = fmt_mean_sd(pos_v, dec=3)
            _, _, neg_txt = fmt_mean_sd(neg_v, dec=3)
            keep = "KEEP" if (math.isfinite(auc) and auc >= 0.80 and math.isfinite(mwp) and mwp < 0.05) else "DROP"
            summary_rows.append({
                "task": task_name,
                "metric": mname,
                "direction": direction,
                "n_pos": len(pos_v),
                "n_neg": len(neg_v),
                "pos_mean_sd": pos_txt,
                "neg_mean_sd": neg_txt,
                "auroc": f"{auc:.4f}" if math.isfinite(auc) else "nan",
                "mw_p": f"{mwp:.4g}" if math.isfinite(mwp) else "nan",
                "spearman_rho_logk2": "NA",
                "spearman_p": "NA",
                "keep_tier0": keep,
            })

    _eval_sol("sol_incl_lowyield_all21", panel_rows, "sol_good_vs_bad_incl_lowyield")
    _eval_sol("sol_strict_insol_all21", panel_rows, "sol_good_vs_bad_strict_insol")
    _eval_sol("sol_incl_lowyield_uniq_catcher", uniq_rows, "sol_good_vs_bad_incl_lowyield")
    _eval_sol("sol_strict_insol_uniq_catcher", uniq_rows, "sol_good_vs_bad_strict_insol")

    for mname, col in cat_metrics:
        vals = [float(r[col]) for r in panel_rows]
        labs = [int(r["cat_active"]) for r in panel_rows]
        auc, direction, mwp = compute_auroc_mw(vals, labs)
        pos_v = [v for v, y in zip(vals, labs) if y == 1 and math.isfinite(v)]
        neg_v = [v for v, y in zip(vals, labs) if y == 0 and math.isfinite(v)]
        _, _, pos_txt = fmt_mean_sd(pos_v, dec=3)
        _, _, neg_txt = fmt_mean_sd(neg_v, dec=3)

        # Spearman vs log10(k2_bounded)
        sp_pairs = [
            (v, math.log10(float(r["k2_bounded"])))
            for v, r in zip(vals, panel_rows)
            if math.isfinite(v) and math.isfinite(float(r["k2_bounded"])) and float(r["k2_bounded"]) > 0
        ]
        if len(sp_pairs) >= 4:
            rho, sp_p = spearmanr([p[0] for p in sp_pairs], [p[1] for p in sp_pairs])
            rho_s = f"{float(rho):.4f}"
            sp_p_s = f"{float(sp_p):.4g}"
        else:
            rho_s, sp_p_s = "nan", "nan"
        keep = "KEEP" if (math.isfinite(auc) and auc >= 0.80 and math.isfinite(mwp) and mwp < 0.05) else "DROP"
        summary_rows.append({
            "task": "cat_active_vs_dead_all21",
            "metric": mname,
            "direction": direction,
            "n_pos": len(pos_v),
            "n_neg": len(neg_v),
            "pos_mean_sd": pos_txt,
            "neg_mean_sd": neg_txt,
            "auroc": f"{auc:.4f}" if math.isfinite(auc) else "nan",
            "mw_p": f"{mwp:.4g}" if math.isfinite(mwp) else "nan",
            "spearman_rho_logk2": rho_s,
            "spearman_p": sp_p_s,
            "keep_tier0": keep,
        })

    sum_fields = [
        "task", "metric", "direction", "n_pos", "n_neg",
        "pos_mean_sd", "neg_mean_sd", "auroc", "mw_p",
        "spearman_rho_logk2", "spearman_p", "keep_tier0",
    ]
    with (out_dir / "tier0_metric_auroc_summary.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=sum_fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    print(f"[Tier0 DONE] Wrote {out_dir / 'tier0_surface_pka_panel.tsv'} and {out_dir / 'tier0_metric_auroc_summary.tsv'}")


if __name__ == "__main__":
    main()
