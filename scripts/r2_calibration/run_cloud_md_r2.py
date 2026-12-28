#!/usr/bin/env python3
"""
Workstream B (Round 2, MASTER_SPEC_v2.1_LOCKED): OpenMM 8.6.1 (AMBER ff19SB + 4-site OPC Water) Runner for:
  - Workstream B1: Michaelis-State (50 ns, neutral LYN+ASH/ASN+GLH) & Apo Catcher (310 K 50 ns + 350 K 20 ns).
  - Workstream B2: Covalent Zwitterionic Tetrahedral Intermediate (TI) MD (TI_ASP_4H primary +
    TI_ASP_3H comparison + TI_ASN 5H, auto-loading ti_dft_esp_params.json if present).
  - Logs n_hb_od1_prot, n_hb_od1_triad, n_hb_od1_water, Hu 2011 n_hb_glu_spectator,
    circular chi3 std, TI dual-reach + sequential toggle, MC approach, and SnoopCatcher_apo
    bridging water (< 0.02) & Glu-Ncap distance.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import urllib.request
import zlib
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer

SCRIPT_DIR = Path(__file__).resolve().parent
SCRIPTS_ROOT = SCRIPT_DIR.parent
for _p in (str(SCRIPT_DIR), str(SCRIPTS_ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from build_ti_openmm import (
    compute_dihedral_rad,
    patch_system_for_ti,
    precondition_ti_geometry,
)
from v3_gates import (
    eval_stage2a_b1_holo_neut_v3,
    is_fold_kill_1rep,
    stamp_gates_metadata,
)


RCSB_URL = "https://files.rcsb.org/download/{pdb}.{ext}"

DOG_CATCHER_MUTS = [
    "ASP-737-GLU", "ASN-744-ASP", "ASN-746-THR", "ASN-780-ASP", "LYS-792-THR",
    "PHE-802-ILE", "ALA-808-PRO", "ALA-820-SER", "GLN-822-ARG", "ASN-825-ASP",
]
DOG_TAG_MUTS = ["GLY-842-THR", "ASN-847-ASP", "ASP-848-GLY"]
SDYTAG_ON_4MLI_D_MUTS = [
    "ALA-111-ASP", "HIS-112-PRO", "VAL-116-ILE", "ALA-118-ASN", "TYR-119-ASP", "THR-122-ILE",
]
SPY_F75V_F92A_MUTS = ["PHE-75-VAL", "PHE-92-ALA"]
SPY_I3Y_MUTS = ["ILE-113-TYR"]
SNOOP_CATCHER_MUTS = ["GLY-842-THR", "ASP-848-GLY"]


SYSTEM_CATALOG: dict[str, dict[str, Any]] = {
    # --- Workstream B1: Set 1A/1B Michaelis-State (50 ns, neutral triad) ---
    "4mli_holo_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "4MLI", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("C", "31"), "asx": ("D", "117"), "glu": ("C", "77"), "glu_var": "GLH",
    },
    "dog_holo_mc_5h": {
        "mode": "b1_mc", "chemistry": "Lys-Asn", "variant": "MC_ASN_5H",
        "source": "2WW8_DOG", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "742"), "asx": ("B", "854"), "glu": ("A", "803"), "glu_var": "GLH",
    },
    "spy003_holo_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "MODEL_ctl_spy003_holo", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "34"), "asx": ("B", "10"), "glu": ("A", "80"), "glu_var": "GLH",
    },
    "spy003_holo_mc_4h_af3": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/af3_holo_spy003_best.cif",
        "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "34"), "asx": ("B", "10"), "glu": ("A", "80"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 3.2,
    },
    "snoop_holo_mc_5h": {
        "mode": "b1_mc", "chemistry": "Lys-Asn", "variant": "MC_ASN_5H",
        "source": "2WW8_SNOOP", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("B", "742"), "asx": ("A", "854"), "glu": ("A", "803"), "glu_var": "GLH",
    },
    "lemon_holo_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "MODEL_ctl_lemon_holo", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "34"), "asx": ("B", "8"), "glu": ("A", "80"), "glu_var": "GLH",
    },
    "spy001_sdytag_holo_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "4MLI_SDYTAG", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("C", "31"), "asx": ("D", "117"), "glu": ("C", "77"), "glu_var": "GLH",
    },
    "spy001_f75v_f92a_i3y_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "4MLI_F75V_F92A_I3Y", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("C", "31"), "asx": ("D", "117"), "glu": ("C", "77"), "glu_var": "GLH",
    },
    "dnipb1_holo_mc_5h": {
        "mode": "b1_mc", "chemistry": "Lys-Asn", "variant": "MC_ASN_5H",
        "source": "9MXW_SPLIT", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "35"), "asx": ("B", "104"), "glu": ("A", "62"), "glu_var": "GLH",
    },
    "r2_dogtag_holo_mc_5h": {
        "mode": "b1_mc", "chemistry": "Lys-Asn", "variant": "MC_ASN_5H",
        "source": "2WW8_R2_DOGTAG", "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "742"), "asx": ("B", "854"), "glu": ("A", "803"), "glu_var": "GLH",
    },
    # --- Workstream B1: Axis-2 Apo 1x (310 K 50 ns + 350 K 20 ns) ---
    "spy001_dN1dC2_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "4MLI_DN1DC2_APO", "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("C", "31"), "asx": None, "glu": ("C", "77"), "glu_var": None,
    },
    "dog_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "2WW8_DOG_APO", "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "742"), "asx": None, "glu": ("A", "803"), "glu_var": None,
    },
    "r2_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "2WW8_R2_APO", "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "742"), "asx": None, "glu": ("A", "803"), "glu_var": None,
    },
    "snoop_apo": {
        "mode": "b1_apo", "chemistry": "apo_Lys-Asn", "variant": "APO_SNOOP",
        "source": "2WW8_SNOOP_APO", "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": None, "asx": ("A", "854"), "glu": ("A", "803"), "glu_var": None,
    },
    "sdy_dC6_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "MODEL_chai_apo_sdy_dC6", "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "26"), "asx": None, "glu": ("A", "72"), "glu_var": None,
    },
    "sdy_long_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "MODEL_chai_apo_sdy_long", "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "26"), "asx": None, "glu": ("A", "72"), "glu_var": None,
    },
    "3kptN_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "3KPT_APO", "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "174"), "asx": None, "glu": ("A", "223"), "glu_var": None,
    },
    # --- Track-5 Winners (Apo 310K/350K & Holo Michaelis 300K) ---
    "t5_r3_A0A0G3GTT5_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/t5_r3_A0A0G3GTT5_apo_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "5"), "asx": None, "glu": ("A", "60"), "glu_var": None,
    },
    "t5_r3_A0A0G3GTT5_holo_mc": {
        "mode": "b1_mc", "chemistry": "Lys-Asn", "variant": "MC_ASN_5H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/t5_r3_A0A0G3GTT5_holo_model.cif",
        "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "5"), "asx": ("B", "9"), "glu": ("A", "60"), "glu_var": "GLH",
    },
    "t5_r8_A0A016QLI0_478_apo": {
        "mode": "b1_apo", "chemistry": "apo_Lys-Asn", "variant": "APO_SNOOP",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/t5_r8_A0A016QLI0_478_apo_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": None, "asx": ("A", "88"), "glu": ("A", "29"), "glu_var": None,
    },
    "t5_r8_A0A016QLI0_478_holo_mc": {
        "mode": "b1_mc", "chemistry": "Lys-Asn", "variant": "MC_ASN_5H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/t5_r8_A0A016QLI0_478_holo_model.cif",
        "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("B", "5"), "asx": ("A", "88"), "glu": ("A", "29"), "glu_var": "ASH",
    },
    "t5_r3_A0A0G3GTT5_ti": {
        "mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/t5_r3_A0A0G3GTT5_holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "5"), "asx": ("B", "9"), "glu": ("A", "60"), "glu_var": "GLH",
    },
    "t5_r8_A0A016QLI0_478_ti": {
        "mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/t5_r8_A0A016QLI0_478_holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "5"), "asx": ("A", "88"), "glu": ("A", "29"), "glu_var": "ASH",
    },
    "t5_r8_N88D_rimA_0cys__t5_E10K": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo/seed-101_sample-0/t5_r8_A0A016QLI0_478_holo_seed-101_sample-0_model.cif",
        "mutations_by_chain": {"A": ["SER-19-ASP", "ARG-20-GLU", "ASN-88-ASP", "THR-95-GLU"], "B": ["GLU-10-LYS"]},
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "5"), "asx": ("A", "88"), "glu": ("A", "29"), "glu_var": "ASH",
    },
    # --- Wave-4B Free-Tag Hairpin Stability (310 K 50 ns) ---
    "free_tag_h2_ip_eg_v2": {
        "mode": "b1_free_tag", "chemistry": "free_hairpin", "variant": "FREE_TAG",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/free_tag_H2_Ip_EG_v2.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": None, "asx": None, "glu": None, "glu_var": None,
        "hb_pairs_1based": [(1, 16), (3, 14), (5, 12), (7, 10)],
    },
    # --- Workstream B2: Covalent Zwitterionic TI (20 ns x 2) ---
    "ti_4mli_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "4MLI", "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("C", "31"), "asx": ("D", "117"), "glu": ("C", "77"), "glu_var": "GLH",
    },
    "ti_4mli_3h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_3H",
        "source": "4MLI", "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("C", "31"), "asx": ("D", "117"), "glu": ("C", "77"), "glu_var": "GLU",
    },
    "ti_dog_5h": {
        "mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN",
        "source": "2WW8_DOG", "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "742"), "asx": ("B", "854"), "glu": ("A", "803"), "glu_var": "GLH",
    },
    "ti_dog": {
        "mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN",
        "source": "2WW8_DOG", "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "742"), "asx": ("B", "854"), "glu": ("A", "803"), "glu_var": "GLH",
    },
    "ti_spy003_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/inputs/af3_holo_spy003_best.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "34"), "asx": ("B", "10"), "glu": ("A", "80"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 3.2,
    },
    "ti_snoop_5h": {
        "mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN",
        "source": "2WW8_SNOOP", "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "742"), "asx": ("A", "854"), "glu": ("A", "803"), "glu_var": "GLH",
    },
    "ti_lemon_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "MODEL_ctl_lemon_holo", "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "34"), "asx": ("B", "8"), "glu": ("A", "80"), "glu_var": "GLH",
    },
    "ti_dnipb1_5h": {
        "mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN",
        "source": "9MXW_SPLIT", "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "35"), "asx": ("B", "104"), "glu": ("A", "62"), "glu_var": "GLH",
    },
    # --- Round 7C Patch #8: Wave 3 bb06 De Novo Catalysis & Thermal MD ---
    "bb06_rim_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb06_inputs/bb06_rim_01_A74S__s02__holo_seed-101_sample-2_model.cif",
        "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "16"), "asx": ("B", "6"), "glu": ("A", "76"), "glu_var": "GLH",
    },
    "bb06_rim_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb06_inputs/bb06_rim_01_A74S__s02__holo_seed-101_sample-2_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "16"), "asx": ("B", "6"), "glu": ("A", "76"), "glu_var": "GLH",
    },
    "bb06_rim_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb06_inputs/bb06_rim_01_A74S__s02__apo1x_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "16"), "asx": None, "glu": ("A", "76"), "glu_var": None,
    },
    "bb06_panel_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb06_inputs/bb06_panel_des_A74A__s06__holo_seed-101_sample-1_model.cif",
        "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": ("A", "16"), "asx": ("B", "6"), "glu": ("A", "77"), "glu_var": "GLH",
    },
    "bb06_panel_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb06_inputs/bb06_panel_des_A74A__s06__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "16"), "asx": ("B", "6"), "glu": ("A", "77"), "glu_var": "GLH",
    },
    "bb06_panel_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb06_inputs/bb06_panel_des_A74A__s06__apo1x_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "16"), "asx": None, "glu": ("A", "77"), "glu_var": None,
    },
    # --- Wave-4C bb04 Pre-Triad & Triad Explicit-Water MD ---
    "bb04_pretriad_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb04_inputs/arm1a_bb04_pretriad_clip__s01__apo1x_seed-101_sample-1_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": None, "asx": None, "glu": None, "glu_var": None,
    },
    "bb04_pretriad_holo": {
        "mode": "b1_holo", "chemistry": "holo_std", "variant": "HOLO_STD",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb04_inputs/arm1a_bb04_pretriad_clip__s01__holo_seed-101_sample-4_model.cif",
        "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": None, "asx": None, "glu": None, "glu_var": None,
    },
    "bb04_t2_s02_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb04_inputs/arm1a_bb04_t2__s02__apo1x_seed-101_sample-2_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "6"), "asx": None, "glu": ("A", "80"), "glu_var": None,
    },
    "bb04_t2_s02_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/bb04_inputs/arm1a_bb04_t2__s02__holo_seed-101_sample-2_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "6"), "asx": ("B", "13"), "glu": ("A", "80"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 3.5,
    },
    # --- Wave-4C v43_L102_bb03 (Backside-Exit theta_C=131.2 deg Universal Binder) Explicit-Water MD ---
    "v43_bb03_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/v43_bb03_inputs/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__apo1x_seed-101_sample-3_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": None, "asx": None, "glu": None, "glu_var": None,
    },
    "v43_bb03_holo": {
        "mode": "b1_holo", "chemistry": "holo_std", "variant": "HOLO_STD",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/v43_bb03_inputs/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__holo_seed-101_sample-2_model.cif",
        "default_ns": 50.0, "default_temp_K": 300.0,
        "lys": None, "asx": None, "glu": None, "glu_var": None,
    },
    # --- Wave-5 Top 3 Strict-Catalytic De Novo Leads (MC_4H 20 ns + TI_ASP_4H 20 ns) ---
    "w5_s1_std1_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_inputs/t1_bb04_s1_T_std_1__holo_seed-101_sample-4_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "78"), "asx": ("B", "13"), "glu": ("A", "6"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5_s1_std1_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_inputs/t1_bb04_s1_T_std_1__holo_seed-101_sample-4_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "78"), "asx": ("B", "13"), "glu": ("A", "6"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5_s3_inv1_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_inputs/t1_bb04_s3_T_inv_1__holo_seed-101_sample-3_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5_s3_inv1_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_inputs/t1_bb04_s3_T_inv_1__holo_seed-101_sample-3_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5_s3_inv2_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_inputs/t1_bb04_s3_T_inv_2__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5_s3_inv2_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_inputs/t1_bb04_s3_T_inv_2__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    # --- Wave-5B Round 13B BCO-8 Pinned TOP-4 Catalytic Universal Winners ---
    "w5b_bb08_s2_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tA2_v43_L106_340x__bb08_s2_T_std_2__holo_seed-101_sample-3_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "70"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5b_bb08_s2_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tA2_v43_L106_340x__bb08_s2_T_std_2__holo_seed-101_sample-3_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "70"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5b_bb08_s2_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tA2_v43_L106_340x__bb08_s2_T_std_2__apo1x_seed-101_sample-3_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "95"), "asx": None, "glu": ("A", "70"), "glu_var": None,
    },
    "w5b_bb08_s1_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tA2_v43_L106_340x__bb08_s1_T_std_2__holo_seed-101_sample-2_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5b_bb08_s1_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tA2_v43_L106_340x__bb08_s1_T_std_2__holo_seed-101_sample-2_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5b_bb08_s1_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tA2_v43_L106_340x__bb08_s1_T_std_2__apo1x_seed-101_sample-4_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "95"), "asx": None, "glu": ("A", "87"), "glu_var": None,
    },
    "w5b_bb04_v04_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tB_B2_s3_T_inv_2_v04__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5b_bb04_v04_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tB_B2_s3_T_inv_2_v04__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5b_bb04_v03_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tB_B2_s3_T_inv_2_v03__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5b_bb04_v03_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_inputs/tB_B2_s3_T_inv_2_v03__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("B", "4"), "asx": ("A", "20"), "glu": ("A", "9"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    # --- Wave-5C Arm-2B bb08_s1 Superstars (BCO-14B-5: mpnn3, res1, res3) ---
    "w5c_mpnn3_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5c_mpnn3_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5c_mpnn3_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "95"), "asx": None, "glu": ("A", "87"), "glu_var": None,
    },
    "w5c_res1_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_res1_T86_E91_T2__holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5c_res1_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_res1_T86_E91_T2__holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5c_res1_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_res1_T86_E91_T2__apo1x_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "95"), "asx": None, "glu": ("A", "87"), "glu_var": None,
    },
    "w5c_res3_mc_4h": {
        "mode": "b1_mc", "chemistry": "Lys-Asp", "variant": "MC_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_res3_E86_Q91_T2__holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5c_res3_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_res3_E86_Q91_T2__holo_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "w5c_res3_apo": {
        "mode": "b1_apo", "chemistry": "apo", "variant": "APO",
        "source": "CIF_<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x_model.cif",
        "default_ns": 50.0, "default_temp_K": 310.0,
        "lys": ("A", "95"), "asx": None, "glu": ("A", "87"), "glu_var": None,
    },
    # --- Spec D Option 1 QBAL / Anti-Zip Catalytic TI_ASP_4H (20 ns, 300 K) ---
    "az21_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo/seed-101_sample-1/az21_az18_qbal14__holo_seed-101_sample-1_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "az18_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__holo/seed-101_sample-2/az18_res3_combE_I76_K77_E78_N81D__holo_seed-101_sample-2_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "az31_ti_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": "CIF_<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az31_az18_qbal6__holo/seed-101_sample-4/az31_az18_qbal6__holo_seed-101_sample-4_model.cif",
        "default_ns": 20.0, "default_temp_K": 300.0,
        "lys": ("A", "95"), "asx": ("B", "13"), "glu": ("A", "87"), "glu_var": "GLH",
        "max_t0_d_nz_cg_A": 4.5,
    },
}


def download_rcsb(pdb_id: str, cache_dir: Path, ext: str = "pdb") -> Path:
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / f"{pdb_id.upper()}.{ext}"
    if not dest.exists() or dest.stat().st_size < 1000:
        url = RCSB_URL.format(pdb=pdb_id.upper(), ext=ext)
        data = urllib.request.urlopen(url, timeout=45).read().decode("utf-8")
        dest.write_text(data)
    return dest


def _find_predicted_model(model_tag: str, search_roots: list[Path]) -> Path:
    """Locate best Boltz-2, AF3, or Chai-1 model CIF/PDB for MODEL_<run_id>."""
    run_id = model_tag.replace("MODEL_", "", 1)
    for root in search_roots:
        if not root.exists():
            continue
        # Chai-1 pattern
        chai_top = root / run_id / "pred.model_idx_0.cif"
        if chai_top.exists():
            return chai_top
        # Boltz-2 pattern
        cands = sorted(root.rglob(f"{run_id}_model_0.cif"))
        if cands:
            return cands[0]
        # AF3 pattern
        af3_top = root / run_id / f"{run_id}_model.cif"
        if af3_top.exists():
            return af3_top
    raise FileNotFoundError(f"Could not find predicted CIF for {model_tag} under {search_roots}")


def prepare_clean_pdb(
    sys_name: str,
    spec: dict[str, Any],
    pdb_cache: Path,
    model_roots: list[Path],
    out_pdb: Path,
) -> PDBFixer:
    """Extract clean starting structure (isopeptide stripped) and apply mutations."""
    src_type = spec["source"]
    lines_out: list[str] = []

    if src_type in ("4MLI", "4MLI_SDYTAG", "4MLI_F75V_F92A_I3Y", "4MLI_DN1DC2_APO"):
        src = download_rcsb("4MLI", pdb_cache, "pdb")
        keep_chains = ("C",) if src_type == "4MLI_DN1DC2_APO" else ("C", "D")
        for line in src.read_text().splitlines():
            if not line.startswith("ATOM"):
                continue
            if line[21] not in keep_chains or line[16] not in (" ", "A"):
                continue
            lines_out.append(line[:16] + " " + line[17:])
        out_pdb.write_text("\n".join(lines_out) + "\nEND\n")
        fixer = PDBFixer(filename=str(out_pdb))
        if src_type == "4MLI_SDYTAG":
            fixer.applyMutations(SDYTAG_ON_4MLI_D_MUTS, "D")
        elif src_type == "4MLI_F75V_F92A_I3Y":
            fixer.applyMutations(SPY_F75V_F92A_MUTS, "C")
            fixer.applyMutations(SPY_I3Y_MUTS, "D")
    elif src_type in ("2WW8_DOG", "2WW8_R2", "2WW8_R2_DOGTAG", "2WW8_SNOOP", "2WW8_DOG_APO", "2WW8_R2_APO", "2WW8_SNOOP_APO"):
        src = download_rcsb("2WW8", pdb_cache, "pdb")
        ch_a, ch_b = [], []
        for line in src.read_text().splitlines():
            if not line.startswith("ATOM") or line[21] != "A" or line[16] not in (" ", "A"):
                continue
            resi = int(line[22:26])
            clean_l = line[:16] + " " + line[17:]
            if src_type in ("2WW8_SNOOP", "2WW8_SNOOP_APO"):
                if 749 <= resi <= 860:
                    ch_a.append(clean_l)
                elif src_type == "2WW8_SNOOP" and 734 <= resi <= 745:
                    ch_b.append(clean_l[:21] + "B" + clean_l[22:])
            else:
                if 734 <= resi <= 837:
                    ch_a.append(clean_l)
                elif src_type in ("2WW8_DOG", "2WW8_R2", "2WW8_R2_DOGTAG") and 838 <= resi <= 860:
                    ch_b.append(clean_l[:21] + "B" + clean_l[22:])
        lines_out = ch_a + (["TER"] + ch_b if ch_b else []) + ["END"]
        out_pdb.write_text("\n".join(lines_out) + "\n")
        fixer = PDBFixer(filename=str(out_pdb))
        if src_type in ("2WW8_DOG", "2WW8_DOG_APO"):
            fixer.applyMutations(DOG_CATCHER_MUTS, "A")
            if src_type == "2WW8_DOG":
                fixer.applyMutations(DOG_TAG_MUTS, "B")
        elif src_type == "2WW8_R2_DOGTAG":
            fixer.applyMutations(DOG_TAG_MUTS, "B")
        elif src_type in ("2WW8_SNOOP", "2WW8_SNOOP_APO"):
            fixer.applyMutations(SNOOP_CATCHER_MUTS, "A")
    elif src_type == "9MXW_SPLIT":
        src = download_rcsb("9MXW", pdb_cache, "cif")
        fixer_raw = PDBFixer(filename=str(src))
        # Keep only res 1..88 as Chain A and 89..111 as Chain B (strip any covalent crosslink)
        top_new = app.Topology()
        pos_old = np.array(fixer_raw.positions.value_in_unit(unit.angstrom))
        ch_a = top_new.addChain("A")
        ch_b = top_new.addChain("B")
        pos_new = []
        src_residues = [r for r in fixer_raw.topology.residues() if r.chain.id == "A"]
        for res in src_residues:
            resi = int(res.id)
            if resi <= 88:
                r_n = top_new.addResidue(res.name, ch_a, str(resi))
            elif resi <= 111:
                r_n = top_new.addResidue(res.name, ch_b, str(resi))
            else:
                continue
            for at in res.atoms():
                if at.element is not None and at.element.symbol != "H":
                    top_new.addAtom(at.name, at.element, r_n)
                    pos_new.append(pos_old[at.index])
        with open(out_pdb, "w") as pf:
            app.PDBFile.writeFile(top_new, np.asarray(pos_new) * unit.angstrom, pf, keepIds=True)
        fixer = PDBFixer(filename=str(out_pdb))
    elif src_type == "3KPT_APO":
        src = download_rcsb("3KPT", pdb_cache, "pdb")
        for line in src.read_text().splitlines():
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if line[21] != "A" or line[16] not in (" ", "A"):
                continue
            resi = int(line[22:26])
            resn = line[17:20].strip()
            if 164 <= resi <= 255 and (line.startswith("ATOM") or resn == "MSE"):
                lines_out.append(line[:16] + " " + line[17:])
        out_pdb.write_text("\n".join(lines_out) + "\nEND\n")
        fixer = PDBFixer(filename=str(out_pdb))
    elif src_type == "3PHS_SPLIT":
        src = download_rcsb("3PHS", pdb_cache, "pdb")
        ch_a, ch_b = [], []
        for line in src.read_text().splitlines():
            if not line.startswith("ATOM") or line[21] != "A" or line[16] not in (" ", "A"):
                continue
            resi = int(line[22:26])
            clean_l = line[:16] + " " + line[17:]
            if 152 <= resi <= 245:
                r1 = resi - 151
                ch_a.append(clean_l[:22] + f"{r1:4d}" + clean_l[26:])
            elif 248 <= resi <= 263:
                r1 = resi - 247
                ch_b.append(clean_l[:21] + "B" + f"{r1:4d}" + clean_l[26:])
        lines_out = ch_a + ["TER"] + ch_b + ["END"]
        out_pdb.write_text("\n".join(lines_out) + "\n")
        fixer = PDBFixer(filename=str(out_pdb))
    elif src_type.startswith("CIF_"):
        cif_path = Path(src_type[4:])
        if not cif_path.exists():
            raise FileNotFoundError(f"Missing explicit CIF input: {cif_path}")
        fixer_cif = PDBFixer(filename=str(cif_path))
        with open(out_pdb, "w") as pf:
            app.PDBFile.writeFile(fixer_cif.topology, fixer_cif.positions, pf, keepIds=True)
        fixer = PDBFixer(filename=str(out_pdb))
        for ch_id, muts in (spec.get("mutations_by_chain") or {}).items():
            if muts:
                fixer.applyMutations(list(muts), ch_id)
    elif src_type.startswith("MODEL_"):
        cif_path = _find_predicted_model(src_type, model_roots)
        fixer_cif = PDBFixer(filename=str(cif_path))
        with open(out_pdb, "w") as pf:
            app.PDBFile.writeFile(fixer_cif.topology, fixer_cif.positions, pf, keepIds=True)
        fixer = PDBFixer(filename=str(out_pdb))
    else:
        raise ValueError(f"Unknown source: {src_type}")

    if spec.get("mode") == "b1_apo":
        target_ch = _resolve_apo_target_chain(spec)
        prot_chs = _get_protein_chain_ids(fixer.topology)
        if len(prot_chs) > 1 or (prot_chs and target_ch not in prot_chs and spec.get("catcher_chain")):
            if target_ch not in prot_chs:
                raise RuntimeError(
                    f"APO_MULTI_CHAIN_VIOLATION: requested catcher chain '{target_ch}' not found "
                    f"in protein chains {prot_chs} for {sys_name}"
                )
            top_apo = app.Topology()
            pos_old_nm = np.array(fixer.positions.value_in_unit(unit.nanometer), dtype=float)
            pos_new_nm: list[np.ndarray] = []
            for ch in fixer.topology.chains():
                if str(ch.id) != target_ch:
                    continue
                ch_n = top_apo.addChain(ch.id)
                atom_map: dict[Any, Any] = {}
                for res in ch.residues():
                    r_n = top_apo.addResidue(res.name, ch_n, res.id, res.insertionCode)
                    for at in res.atoms():
                        at_n = top_apo.addAtom(at.name, at.element, r_n, at.id)
                        atom_map[at] = at_n
                        pos_new_nm.append(pos_old_nm[at.index])
                for b_a, b_b in fixer.topology.bonds():
                    if b_a in atom_map and b_b in atom_map:
                        top_apo.addBond(atom_map[b_a], atom_map[b_b])
            with open(out_pdb, "w") as pf:
                app.PDBFile.writeFile(
                    top_apo,
                    np.asarray(pos_new_nm, dtype=float) * unit.nanometer,
                    pf,
                    keepIds=True,
                )
            fixer = PDBFixer(filename=str(out_pdb))
            stripped_chs = [c for c in prot_chs if c != target_ch]
            print(
                f"[APO_STRIP] {sys_name}: stripped non-target chains {stripped_chs} -> "
                f"kept only chain '{target_ch}' in {out_pdb.name}",
                flush=True,
            )

    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    return fixer


def _is_protein_atom(atom: Any) -> bool:
    rn = str(atom.residue.name).strip().upper()
    return rn not in _FREESASA_SOLVENT_RES


def _get_protein_chain_ids(topology: app.Topology) -> list[str]:
    chain_ids: list[str] = []
    for ch in topology.chains():
        if any(_is_protein_atom(a) for a in ch.atoms()):
            chain_ids.append(str(ch.id))
    return chain_ids


def _resolve_apo_target_chain(spec: Mapping[str, Any]) -> str:
    if spec.get("catcher_chain"):
        return str(spec["catcher_chain"])
    if spec.get("lys"):
        return str(spec["lys"][0])
    if spec.get("glu"):
        return str(spec["glu"][0])
    return "A"


def strip_apo_to_catcher_chain(
    modeller: app.Modeller,
    keep_chain: str | None = None,
    *,
    require_exact_chain: bool = False,
) -> tuple[list[str], list[str]]:
    """In b1_apo mode, strip all non-target protein chains so ONLY the Catcher chain remains.

    Returns (kept_protein_chain_ids, stripped_protein_chain_ids).
    """
    before_chains = _get_protein_chain_ids(modeller.topology)
    if not before_chains:
        return [], []
    target = str(keep_chain) if keep_chain else "A"
    if target not in before_chains:
        if (not require_exact_chain) and len(before_chains) == 1:
            return list(before_chains), []
        raise RuntimeError(
            f"APO_MULTI_CHAIN_VIOLATION: requested catcher chain '{target}' not found "
            f"in protein chains {before_chains}"
        )
    chains_to_delete = [
        ch for ch in modeller.topology.chains()
        if str(ch.id) != target and any(_is_protein_atom(a) for a in ch.atoms())
    ]
    stripped_ids = [str(ch.id) for ch in chains_to_delete]
    if chains_to_delete:
        modeller.delete(chains_to_delete)
    after_chains = _get_protein_chain_ids(modeller.topology)
    return after_chains, stripped_ids


def canonicalize_ash_od1_od2(modeller: app.Modeller, spec: dict[str, Any]) -> bool:
    """
    Canonicalize Asp OD1/OD2 BEFORE Modeller.addHydrogens(variants=["ASH"]) so the
    Glu-proximal Asp oxygen is always named OD2 (receiving HD2) instead of colliding
    with Lys.NZ or placing HD2 on the wrong carboxylate oxygen.
    Skips covalent crystal TI starts (d_init < 2.0 A) where precondition_ti_geometry
    constructs the full sp3 tetrahedron from crystal OD1.
    """
    if spec["mode"] not in ("b1_mc", "b2_ti", "b1_holo_neut") or spec["chemistry"] != "Lys-Asp":
        return False
    triad = locate_triad_indices(modeller.topology, spec)
    asx = triad.get("asx")
    glu = triad.get("glu")
    lys = triad.get("lys")
    if not asx or not glu or "OD1" not in asx or "OD2" not in asx:
        return False

    pos = np.array(modeller.positions.value_in_unit(unit.angstrom))
    if spec["mode"] == "b2_ti" and lys is not None:
        d_init = float(np.linalg.norm(pos[lys["NZ"]] - pos[asx["CG"]]))
        if d_init < 2.0:
            return False

    glu_o = [pos[glu[n]] for n in ("OE1", "OE2", "OD1", "OD2") if n in glu]
    if not glu_o:
        return False
    p_od1 = pos[asx["OD1"]].copy()
    p_od2 = pos[asx["OD2"]].copy()
    d_od1_glu = min(float(np.linalg.norm(p_od1 - g)) for g in glu_o)
    d_od2_glu = min(float(np.linalg.norm(p_od2 - g)) for g in glu_o)
    if d_od1_glu < d_od2_glu:
        pos[asx["OD1"]] = p_od2
        pos[asx["OD2"]] = p_od1
        pos_nm = pos / 10.0
        modeller.positions = [openmm.Vec3(float(r[0]), float(r[1]), float(r[2])) for r in pos_nm] * unit.nanometer
        return True
    return False


def canonicalize_glh_he2(modeller: app.Modeller, spec: dict[str, Any]) -> bool:
    """
    Canonicalize protonated Glu (GLH: CD/OE1/OE2/HE2) or Asp (ASH: CG/OD1/OD2/HD2)
    using PURE ground-state syn (0 deg) tautomers ONLY (never 180 deg anti).
    When d(O, Asx_target) <= 4.5 A, picks whichever of the two planar syn (0 deg)
    tautomers (H_syn_on_O2 vs H_syn_on_O1) minimizes d(H, Asx_target), swapping
    O1<->O2 if O1 is better.
    """
    glu_var = spec.get("glu_var")
    if spec["mode"] not in ("b1_mc", "b2_ti", "b1_holo_neut") or glu_var not in ("GLH", "ASH"):
        return False
    triad = locate_triad_indices(modeller.topology, spec)
    glu = triad.get("glu")
    asx = triad.get("asx")
    if not glu or not asx:
        return False
    if all(k in glu for k in ("CD", "OE1", "OE2", "HE2")):
        c_k, o1_k, o2_k, h_k = "CD", "OE1", "OE2", "HE2"
    elif all(k in glu for k in ("CG", "OD1", "OD2", "HD2")):
        c_k, o1_k, o2_k, h_k = "CG", "OD1", "OD2", "HD2"
    else:
        return False
    target_key = "OD2" if "OD2" in asx else ("ND2" if "ND2" in asx else None)
    if target_key is None:
        return False

    pos = np.array(modeller.positions.value_in_unit(unit.angstrom))
    p_target = pos[asx[target_key]].copy()
    p_c = pos[glu[c_k]].copy()
    p_o1 = pos[glu[o1_k]].copy()
    p_o2 = pos[glu[o2_k]].copy()
    p_h_cur = pos[glu[h_k]].copy()

    if min(float(np.linalg.norm(p_o1 - p_target)), float(np.linalg.norm(p_o2 - p_target))) > 4.5:
        return False

    def _syn_h(p_c_: np.ndarray, p_ocarb: np.ndarray, p_oprot: np.ndarray) -> np.ndarray:
        """Place H at r=0.973 A, angle(C-O_prot-H)=103 deg, dihedral(O_carb-C-O_prot-H)=0 deg (syn)."""
        u_co = p_oprot - p_c_
        u_co /= max(float(np.linalg.norm(u_co)), 1e-8)
        v_carb = p_ocarb - p_c_
        # Component of v_carb perpendicular to u_co (pointing toward O_carb = syn 0 deg)
        v_perp = v_carb - float(np.dot(v_carb, u_co)) * u_co
        v_perp /= max(float(np.linalg.norm(v_perp)), 1e-8)
        theta = math.radians(180.0 - 103.0)  # angle(C-O-H) = 103 deg -> outward along u_co * cos(77) + v_perp * sin(77)
        return p_oprot + 0.973 * (math.cos(theta) * u_co + math.sin(theta) * v_perp)

    h_on_o2 = _syn_h(p_c, p_o1, p_o2)
    h_on_o1 = _syn_h(p_c, p_o2, p_o1)
    d2 = float(np.linalg.norm(h_on_o2 - p_target))
    d1 = float(np.linalg.norm(h_on_o1 - p_target))

    if d1 < d2:
        new_o1, new_o2, new_h = p_o2, p_o1, h_on_o1
        swapped = True
    else:
        new_o1, new_o2, new_h = p_o1, p_o2, h_on_o2
        swapped = False

    if not swapped and float(np.linalg.norm(new_h - p_h_cur)) < 0.05:
        return False

    pos[glu[o1_k]] = new_o1
    pos[glu[o2_k]] = new_o2
    pos[glu[h_k]] = new_h
    pos_nm = pos / 10.0
    modeller.positions = [openmm.Vec3(float(r[0]), float(r[1]), float(r[2])) for r in pos_nm] * unit.nanometer
    return True


def build_variants_list(topology: app.Topology, spec: dict[str, Any]) -> list[str | None]:
    """Build exact Modeller.addHydrogens variants list for reactive protonation states."""
    variants: list[str | None] = [None] * topology.getNumResidues()
    if spec["mode"] in ("b1_apo", "b1_free_tag", "b1_holo") or spec.get("no_electrophile"):
        apo_vars = spec.get("apo_variants") or {}
        if apo_vars:
            for res in topology.residues():
                key = f"{res.chain.id}:{res.id}"
                if key in apo_vars:
                    variants[res.index] = apo_vars[key]
                elif (res.chain.id, res.id) in apo_vars:
                    variants[res.index] = apo_vars[(res.chain.id, res.id)]
        return variants

    lys_loc = spec.get("lys")
    glu_loc = spec.get("glu")
    asx_loc = spec.get("asx")
    glu_var = spec.get("glu_var")

    for res in topology.residues():
        if lys_loc and res.chain.id == lys_loc[0] and res.id == lys_loc[1]:
            variants[res.index] = "LYN"
        elif glu_loc and res.chain.id == glu_loc[0] and res.id == glu_loc[1]:
            # Bug fixes #1 & #2: GLN amide knockout gets None (never GLH); ASP acid gets ASH (never GLH)
            if res.name == "GLN":
                variants[res.index] = None
            elif res.name == "ASP":
                variants[res.index] = "ASH" if glu_var in ("ASH", "GLH") else glu_var
            else:
                variants[res.index] = glu_var
        elif asx_loc and res.chain.id == asx_loc[0] and res.id == asx_loc[1]:
            if spec["chemistry"] == "Lys-Asp":
                variants[res.index] = "ASH"
            # ASN has a single protonation state in OpenMM Modeller; leave variant as None
    return variants


def locate_triad_indices(topology: app.Topology, spec: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for ch_key, loc in [("lys", spec["lys"]), ("asx", spec["asx"]), ("glu", spec["glu"])]:
        if loc is None:
            continue
        ch_id, r_id = loc
        found = {}
        for ch in topology.chains():
            if ch.id == ch_id:
                for r in ch.residues():
                    if r.id == r_id:
                        for a in r.atoms():
                            found[a.name] = a.index
                        out[f"{ch_key}_res_idx"] = r.index
                        out[f"{ch_key}_res_name"] = r.name
        assert found, f"Missing {ch_key} at {loc}"
        out[ch_key] = found
    oxy = spec.get("oxyanion_donor")
    if oxy is not None:
        ch_id, r_id, at_name = oxy
        oxy_idx = None
        for ch in topology.chains():
            if ch.id == ch_id:
                for r in ch.residues():
                    if r.id == str(r_id):
                        for a in r.atoms():
                            if a.name == at_name:
                                oxy_idx = a.index
                                break
        assert oxy_idx is not None, f"Missing oxyanion_donor at {oxy}"
        out["oxyanion_donor_idx"] = oxy_idx
    return out


def min_image_triclinic(
    dv: np.ndarray,
    box_A: np.ndarray,
    inv_box_A: np.ndarray | None = None,
) -> np.ndarray:
    """Exact minimum-image displacement for 1D orthorhombic (3,) or 2D triclinic row-vector (3,3) box in Angstrom."""
    box = np.asarray(box_A, dtype=float)
    if box.ndim == 1:
        return dv - np.round(dv / box) * box
    inv = np.linalg.inv(box) if inv_box_A is None else inv_box_A
    frac = dv @ inv
    frac -= np.round(frac)
    r0 = frac @ box
    min_len_sq = float(np.min(np.sum(box * box, axis=1)))
    r0_flat = r0.reshape(-1, 3)
    norms_sq = np.sum(r0_flat * r0_flat, axis=1)
    mask = norms_sq > (0.20 * min_len_sq)
    if np.any(mask):
        shifts = np.array(
            [i * box[0] + j * box[1] + k * box[2] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)],
            dtype=float,
        )
        sub = r0_flat[mask]
        cands = sub[:, None, :] + shifts[None, :, :]
        cand_sq = np.sum(cands * cands, axis=2)
        best_idx = np.argmin(cand_sq, axis=1)
        r0_flat[mask] = cands[np.arange(len(sub)), best_idx]
        return r0_flat.reshape(r0.shape)
    return r0


def _sphere_from_support(pts: list[np.ndarray]) -> tuple[np.ndarray, float]:
    """Minimum enclosing sphere for <= 4 support points in 3D."""
    n = len(pts)
    if n == 0:
        return np.zeros(3, dtype=float), 0.0
    if n == 1:
        return pts[0].copy(), 0.0

    def _encloses_all(c: np.ndarray, r: float) -> bool:
        return all(float(np.linalg.norm(p - c)) <= r + 1e-9 for p in pts)

    best_c, best_r = np.zeros(3, dtype=float), float("inf")
    for i in range(n):
        for j in range(i + 1, n):
            c = 0.5 * (pts[i] + pts[j])
            r = 0.5 * float(np.linalg.norm(pts[j] - pts[i]))
            if r < best_r and _encloses_all(c, r):
                best_c, best_r = c, r
    if math.isfinite(best_r):
        return best_c, best_r

    if n >= 3:
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    a = pts[j] - pts[i]
                    b = pts[k] - pts[i]
                    axb = np.cross(a, b)
                    denom = 2.0 * float(np.dot(axb, axb))
                    if denom <= 1e-18:
                        continue
                    c = pts[i] + (
                        np.cross(axb, a) * float(np.dot(b, b)) + np.cross(b, axb) * float(np.dot(a, a))
                    ) / denom
                    r = float(np.linalg.norm(c - pts[i]))
                    if r < best_r and _encloses_all(c, r):
                        best_c, best_r = c, r
        if math.isfinite(best_r):
            return best_c, best_r

    a = pts[1] - pts[0]
    b = pts[2] - pts[0]
    c_vec = pts[3] - pts[0]
    mat = np.vstack([a, b, c_vec])
    rhs = 0.5 * np.array([np.dot(a, a), np.dot(b, b), np.dot(c_vec, c_vec)], dtype=float)
    det = float(np.linalg.det(mat))
    if abs(det) > 1e-12:
        rel = np.linalg.solve(mat, rhs)
        center = pts[0] + rel
        return center, float(np.linalg.norm(rel))
    return pts[0].copy(), 0.0


def compute_min_enclosing_sphere_nm(coords_nm: np.ndarray) -> tuple[np.ndarray, float]:
    """Compute exact 3D minimum enclosing sphere (center_nm, diameter_nm) using ConvexHull + Welzl."""
    pts = np.asarray(coords_nm, dtype=float)
    if len(pts) == 0:
        return np.zeros(3, dtype=float), 0.0
    try:
        from scipy.spatial import ConvexHull
        if len(pts) >= 5:
            pts = pts[ConvexHull(pts).vertices]
    except Exception:
        pass
    rng = np.random.default_rng(0)
    idx = rng.permutation(len(pts))
    shuffled = [pts[i] for i in idx]

    def _welzl(n_idx: int, support: list[np.ndarray]) -> tuple[np.ndarray, float]:
        if n_idx == 0 or len(support) == 4:
            return _sphere_from_support(support)
        c, r = _welzl(n_idx - 1, support)
        p = shuffled[n_idx - 1]
        if float(np.linalg.norm(p - c)) <= r + 1e-9:
            return c, r
        return _welzl(n_idx - 1, support + [p])

    if len(shuffled) <= 800:
        center, radius = _welzl(len(shuffled), [])
        return center, 2.0 * radius

    p0 = pts[0]
    p1 = pts[int(np.argmax(np.linalg.norm(pts - p0, axis=1)))]
    p2 = pts[int(np.argmax(np.linalg.norm(pts - p1, axis=1)))]
    center = 0.5 * (p1 + p2)
    radius = 0.5 * float(np.linalg.norm(p2 - p1))
    for _ in range(5):
        for q in pts:
            d = float(np.linalg.norm(q - center))
            if d > radius:
                r_new = 0.5 * (radius + d)
                center = center + ((r_new - radius) / d) * (q - center)
                radius = r_new
    return center, 2.0 * radius


def reimage_solute_chains_nm(
    coords_nm: np.ndarray,
    box_mat_nm: np.ndarray,
    chain_heavy_idx_groups: list[np.ndarray],
) -> np.ndarray:
    """Re-image non-anchor solute chains to the anchor chain's periodic image by COM.

    Prevents OpenMM enforcePeriodicBox=True chain-wise wrapping from splitting a bound
    multi-chain complex across periodic boundaries and causing false BOX_VIOLATIONs.
    """
    pts = np.array(coords_nm, dtype=float, copy=True)
    if len(chain_heavy_idx_groups) <= 1:
        return pts
    bv = np.asarray(box_mat_nm, dtype=float)
    if bv.ndim == 1:
        bv = np.diag(bv)
    inv_bv = np.linalg.inv(bv)
    anchor_com = pts[chain_heavy_idx_groups[0]].mean(axis=0)
    for idx_arr in chain_heavy_idx_groups[1:]:
        if len(idx_arr) == 0:
            continue
        chain_com = pts[idx_arr].mean(axis=0)
        diff_com = chain_com - anchor_com
        pbc_shift = diff_com - min_image_triclinic(diff_com, bv, inv_bv)
        pts[idx_arr] -= pbc_shift
    return pts


def compute_min_periodic_image_dist_nm(coords_nm: np.ndarray, box_mat_nm: np.ndarray) -> float:
    """Exact minimum non-self periodic image distance (nm) across 26 neighbor lattice cells."""
    pts = np.asarray(coords_nm, dtype=float)
    bv = np.asarray(box_mat_nm, dtype=float)
    if bv.ndim == 1:
        bv = np.diag(bv)
    min_d2 = float("inf")
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for k in (-1, 0, 1):
                if i == 0 and j == 0 and k == 0:
                    continue
                shift = i * bv[0] + j * bv[1] + k * bv[2]
                diff = (pts[:, None, :] + shift[None, None, :]) - pts[None, :, :]
                d2 = float(np.min(np.sum(diff * diff, axis=2)))
                if d2 < min_d2:
                    min_d2 = d2
    return float(math.sqrt(min_d2)) if math.isfinite(min_d2) else float("nan")


def get_min_img_gates_nm(box_shape: str) -> tuple[float, float]:
    """Return (t0_gate_nm, end_gate_nm) for periodic image distance check by box_shape."""
    if box_shape == "dodecahedron":
        return 2.0, 1.8
    return 1.5, 1.3


def _fast_step(sim: app.Simulation, steps: int) -> None:
    """Advance Simulation by `steps` using direct integrator.step(nextSteps) without 10-step Python loop."""
    if steps <= 0:
        return
    end_step = sim.currentStep + int(steps)
    next_report: list[dict[str, Any] | None] = [None] * len(sim.reporters)
    while sim.currentStep < end_step:
        next_steps = end_step - sim.currentStep
        any_report = False
        for i, reporter in enumerate(sim.reporters):
            report = reporter.describeNextReport(sim)
            if isinstance(report, tuple):
                report_dict: dict[str, Any] = {"steps": report[0]}
                if len(report) > 5:
                    report_dict["periodic"] = report[5]
                includes = ["positions", "velocities", "forces", "energy"]
                report_dict["include"] = [includes[j] for j in range(4) if report[j + 1]]
                report = report_dict
            next_report[i] = report
            r_steps = int(report["steps"])
            if 0 < r_steps <= next_steps:
                next_steps = r_steps
                any_report = True

        sim.integrator.step(int(next_steps))

        if any_report:
            wrapped, unwrapped, either = [], [], []
            for reporter, report in zip(sim.reporters, next_report):
                if report is not None and int(report["steps"]) == next_steps:
                    want_wrap = sim._usesPBC if report.get("periodic") is None else report["periodic"]
                    if "positions" not in report["include"]:
                        either.append((reporter, report))
                    elif want_wrap:
                        wrapped.append((reporter, report))
                    else:
                        unwrapped.append((reporter, report))
            if len(wrapped) > len(unwrapped):
                wrapped += either
            else:
                unwrapped += either
            if wrapped:
                sim._generate_reports(wrapped, True)
            if unwrapped:
                sim._generate_reports(unwrapped, False)


def _count_hbonds_to_acceptors(
    pos_A: np.ndarray,
    donors: list[tuple[int, int]],
    acc_indices: list[int],
    box_A: np.ndarray | None = None,
    inv_box_A: np.ndarray | None = None,
) -> int:
    cnt = 0
    for d_idx, h_idx in donors:
        p_d = pos_A[d_idx]
        p_h = pos_A[h_idx]
        for a_idx in acc_indices:
            dv = pos_A[a_idx] - p_d
            if box_A is not None:
                dv = min_image_triclinic(dv, box_A, inv_box_A)
            if float(np.linalg.norm(dv)) <= 3.2:
                vh1 = p_d - p_h
                vh2 = (p_d + dv) - p_h
                if box_A is not None:
                    vh1 = min_image_triclinic(vh1, box_A, inv_box_A)
                    vh2 = min_image_triclinic(vh2, box_A, inv_box_A)
                ang = math.degrees(
                    math.acos(np.clip(np.dot(vh1, vh2) / (np.linalg.norm(vh1) * np.linalg.norm(vh2) + 1e-12), -1.0, 1.0))
                )
                if ang >= 135.0:
                    cnt += 1
                    break
    return cnt


def count_kabsch_sander_beta_e(res_atoms_list: list[dict[str, np.ndarray]]) -> tuple[int, str, int]:
    """Exact Kabsch-Sander antiparallel+parallel beta-bridge E assignment and backbone H-bond count."""
    n = len(res_atoms_list)
    if n < 6:
        return 0, "C" * n, 0
    h_pts: dict[int, np.ndarray] = {}
    for idx in range(1, n):
        r_prev, r_cur = res_atoms_list[idx - 1], res_atoms_list[idx]
        if not ("C" in r_prev and "N" in r_cur and "CA" in r_cur):
            continue
        v1 = r_cur["N"] - r_prev["C"]
        v2 = r_cur["N"] - r_cur["CA"]
        u = v1 / max(1e-8, float(np.linalg.norm(v1))) + v2 / max(1e-8, float(np.linalg.norm(v2)))
        nu = float(np.linalg.norm(u))
        if nu > 1e-6:
            h_pts[idx] = r_cur["N"] + 1.01 * (u / nu)

    def _hb(i: int, j: int) -> bool:
        if not (0 <= i < n and 0 <= j < n) or j not in h_pts:
            return False
        if not ("C" in res_atoms_list[i] and "O" in res_atoms_list[i] and "N" in res_atoms_list[j]):
            return False
        o_i, c_i = res_atoms_list[i]["O"], res_atoms_list[i]["C"]
        n_j, h_j = res_atoms_list[j]["N"], h_pts[j]
        d_on = float(np.linalg.norm(o_i - n_j))
        d_oh = float(np.linalg.norm(o_i - h_j))
        d_ch = float(np.linalg.norm(c_i - h_j))
        d_cn = float(np.linalg.norm(c_i - n_j))
        if min(d_on, d_oh, d_ch, d_cn) < 0.5:
            return False
        return (27.888 * (1.0 / d_on + 1.0 / d_ch - 1.0 / d_oh - 1.0 / d_cn)) < -0.5

    n_bb_hb = sum(1 for i in range(n) for j in range(n) if abs(i - j) >= 3 and _hb(i, j))
    ss = ["C"] * n
    for i in range(n - 4):
        if _hb(i, i + 4):
            for k in range(i + 1, i + 5):
                ss[k] = "H"
    for i in range(n):
        if ss[i] == "H":
            continue
        for j in range(n):
            if abs(i - j) < 3:
                continue
            anti = (_hb(i, j) and _hb(j, i)) or (_hb(i - 1, j + 1) and _hb(j - 1, i + 1))
            para = (_hb(i - 1, j) and _hb(j, i + 1)) or (_hb(j - 1, i) and _hb(i, j + 1))
            if anti or para:
                if ss[i] == "C":
                    ss[i] = "E"
                if ss[j] == "C":
                    ss[j] = "E"
    ss_str = "".join(ss)
    return ss_str.count("E"), ss_str, n_bb_hb


def _kabsch_rmsd(p: np.ndarray, q: np.ndarray) -> float:
    p_c = p - p.mean(axis=0)
    q_c = q - q.mean(axis=0)
    u, _, vt = np.linalg.svd(p_c.T @ q_c)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    return float(np.sqrt(np.mean(np.sum((p_c @ r.T - q_c) ** 2, axis=1))))


def _is_geom_bb_hb(p_n: np.ndarray, p_h: np.ndarray | None, p_o: np.ndarray) -> bool:
    d_no = float(np.linalg.norm(p_o - p_n))
    if d_no > 3.5:
        return False
    if p_h is None:
        return d_no <= 3.2
    v1 = p_n - p_h
    v2 = p_o - p_h
    ang = math.degrees(math.acos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0)))
    return ang >= 135.0


def compute_free_tag_metrics(
    pos_A: np.ndarray,
    tag_res_atoms: list[dict[str, int]],
    bb4_idx: np.ndarray,
    ref_tmpl_bb4_A: np.ndarray,
    hb_pairs_1based: list[tuple[int, int]],
) -> dict[str, float]:
    """Compute free-hairpin backbone RMSD to template, d_NC, core pair H-bonds, and DSSP E fraction."""
    bb_tmpl_rmsd = _kabsch_rmsd(pos_A[bb4_idx], ref_tmpl_bb4_A)
    r_n = tag_res_atoms[0]
    r_c = tag_res_atoms[-1]
    d_nc = float(np.linalg.norm(pos_A[r_n["N"]] - pos_A[r_c["C"]]))
    d_ca_nc = float(np.linalg.norm(pos_A[r_n["CA"]] - pos_A[r_c["CA"]]))

    res_bb_pts = [
        {k: pos_A[v] for k, v in r.items() if k in ("N", "CA", "C", "O")}
        for r in tag_res_atoms
    ]
    dssp_e_cnt, _, n_ks_hb = count_kabsch_sander_beta_e(res_bb_pts)
    dssp_e_frac = dssp_e_cnt / max(1, len(tag_res_atoms))

    n_core_hb = 0
    n_pairs_intact = 0
    pair_out: dict[str, float] = {}
    for r1, r2 in hb_pairs_1based:
        a1 = tag_res_atoms[r1 - 1]
        a2 = tag_res_atoms[r2 - 1]
        h1_list = [pos_A[a1[hn]] for hn in ("H", "H1", "H2", "H3") if hn in a1]
        h2_list = [pos_A[a2[hn]] for hn in ("H", "H1", "H2", "H3") if hn in a2]
        hb_no = any(_is_geom_bb_hb(pos_A[a1["N"]], h, pos_A[a2["O"]]) for h in h1_list) if h1_list else _is_geom_bb_hb(pos_A[a1["N"]], None, pos_A[a2["O"]])
        hb_on = any(_is_geom_bb_hb(pos_A[a2["N"]], h, pos_A[a1["O"]]) for h in h2_list) if h2_list else _is_geom_bb_hb(pos_A[a2["N"]], None, pos_A[a1["O"]])
        n_core_hb += int(hb_no) + int(hb_on)
        intact = int(hb_no or hb_on)
        n_pairs_intact += intact
        pair_out[f"hb_{r1}_{r2}_no"] = float(hb_no)
        pair_out[f"hb_{r1}_{r2}_on"] = float(hb_on)
        pair_out[f"hb_{r1}_{r2}_any"] = float(intact)

    out = {
        "tmpl_bb_rmsd_A": bb_tmpl_rmsd,
        "d_nc_A": d_nc,
        "d_ca_nc_A": d_ca_nc,
        "dssp_e_count": float(dssp_e_cnt),
        "dssp_e_frac": dssp_e_frac,
        "ks_intra_bb_hbs": float(n_ks_hb),
        "core_pair_hbs": float(n_core_hb),
        "core_pairs_intact": float(n_pairs_intact),
    }
    out.update(pair_out)
    return out


def compute_holo_retention_metrics(
    pos_A: np.ndarray,
    box_nm: np.ndarray,
    chain_a_bb_idx: np.ndarray,
    chain_b_bb_idx: np.ndarray,
    ref_a_bb_A: np.ndarray,
    ref_b_bb_A: np.ndarray,
    chain_a_heavy_idx: np.ndarray,
    chain_b_heavy_idx: np.ndarray,
) -> dict[str, float]:
    """Compute PBC-safe 2-chain untethered holo peptide retention metrics (cube or triclinic)."""
    box_A = np.asarray(box_nm, dtype=float) * 10.0
    inv_box_A = np.linalg.inv(box_A) if box_A.ndim == 2 else None
    pos_a_bb = pos_A[chain_a_bb_idx]
    pos_b_bb = pos_A[chain_b_bb_idx].copy()
    pos_a_hv = pos_A[chain_a_heavy_idx]
    pos_b_hv = pos_A[chain_b_heavy_idx].copy()

    # Minimum-image shift of Chain B relative to Chain A COM
    com_a = pos_a_bb.mean(axis=0)
    com_b = pos_b_bb.mean(axis=0)
    diff_com = com_b - com_a
    pbc_shift = diff_com - min_image_triclinic(diff_com, box_A, inv_box_A)
    pos_b_bb -= pbc_shift
    pos_b_hv -= pbc_shift
    d_com = float(np.linalg.norm(pos_b_bb.mean(axis=0) - com_a))

    # Align Chain A backbone onto reference and measure Chain B backbone RMSD
    p_c = pos_a_bb - com_a
    ref_a_c = ref_a_bb_A - ref_a_bb_A.mean(axis=0)
    u, _, vt = np.linalg.svd(p_c.T @ ref_a_c)
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1
        rot = vt.T @ u.T
    catcher_rmsd = float(np.sqrt(np.mean(np.sum((p_c @ rot.T - ref_a_c) ** 2, axis=1))))

    pos_b_aligned = (pos_b_bb - com_a) @ rot.T + ref_a_bb_A.mean(axis=0)
    tag_aligned_rmsd = float(np.sqrt(np.mean(np.sum((pos_b_aligned - ref_b_bb_A) ** 2, axis=1))))
    tag_internal_rmsd = _kabsch_rmsd(pos_b_bb, ref_b_bb_A)

    dmat = np.linalg.norm(pos_b_hv[:, None, :] - pos_a_hv[None, :, :], axis=2)
    n_contacts = int(np.sum(np.any(dmat <= 4.5, axis=1)))
    return {
        "catcher_core_rmsd_A": catcher_rmsd,
        "tag_aligned_rmsd_A": tag_aligned_rmsd,
        "tag_internal_rmsd_A": tag_internal_rmsd,
        "d_com_tag_catcher_A": d_com,
        "n_inter_heavy_contacts_4p5A": float(n_contacts),
    }


_FREESASA_HYD_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "TYR", "PRO"}
_FREESASA_MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
_FREESASA_ELEM_RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.10}
_FREESASA_SOLVENT_RES = {"HOH", "WAT", "TIP3", "TIP4", "OPC", "NA", "CL", "K", "MG", "CA", "ZN", "SOD", "CLA", "NA+", "CL-"}


def _import_iter_dcd_frames():
    """Import iter_dcd_frames from option1/cv_common.py (same implementation used by _APO_FREESASA_CODE)."""
    for cand in (str(SCRIPTS_ROOT / "option1"), "<DATA_ROOT>/peptide_tag/scripts/option1"):
        if cand not in sys.path and Path(cand).exists():
            sys.path.insert(0, cand)
    from cv_common import iter_dcd_frames  # noqa: PLC0415
    return iter_dcd_frames


def compute_apo_freesasa_telemetry(
    solvated_pdb: Path,
    dcd_path: Path,
    max_frames: int = 50,
) -> dict[str, Any]:
    """Compute canonical *_solvated.pdb FreeSASA metrics matching _APO_FREESASA_CODE on worker before DCD cleanup."""
    from collections import deque

    solvated_pdb = Path(solvated_pdb)
    dcd_path = Path(dcd_path)
    if solvated_pdb.name.endswith("_clean.pdb") or not solvated_pdb.name.endswith("_solvated.pdb"):
        raise ValueError(f"Refusing non-canonical PDB for FreeSASA telemetry (require canonical *_solvated.pdb): {solvated_pdb}")
    if not solvated_pdb.exists():
        raise FileNotFoundError(f"Missing canonical solvated PDB for FreeSASA: {solvated_pdb}")
    if not dcd_path.exists():
        raise FileNotFoundError(f"Missing DCD trajectory for FreeSASA: {dcd_path}")

    try:
        import freesasa  # noqa: PLC0415
    except ImportError as exc:
        return {
            "freesasa_status": "MISSING_FREESASA",
            "freesasa_warning": f"freesasa package not available: {exc}",
            "freesasa_pdb_source": solvated_pdb.name,
            "n_frames_total": None,
            "n_frames_eval": None,
            "dyn_hyd_sasa_per_res_A2": None,
            "dyn_max_hyd_patch_A2": None,
            "last_half_hyd_sasa_per_res_A2": None,
            "last_half_max_hyd_patch_A2": None,
            "last_half_hyd_patch_A2": None,
        }

    iter_dcd_frames = _import_iter_dcd_frames()
    freesasa.setVerbosity(freesasa.nowarnings)

    res_map: dict[tuple[str, int], dict[str, Any]] = {}
    res_order: list[tuple[str, int]] = []
    heavy_indices: list[int] = []
    heavy_radii: list[float] = []
    heavy_res_idx: list[int] = []
    heavy_is_hyd: list[bool] = []
    with open(solvated_pdb, "r", encoding="utf-8", errors="ignore") as fh:
        atom_idx = 0
        for ln in fh:
            if ln.startswith(("ATOM  ", "HETATM")):
                resname = ln[17:20].strip()
                if resname in _FREESASA_SOLVENT_RES:
                    atom_idx += 1
                    continue
                aname = ln[12:16].strip()
                ch = ln[21].strip()
                try:
                    rnum = int(ln[22:26].strip())
                except ValueError:
                    atom_idx += 1
                    continue
                elem = ln[76:78].strip() or (aname[0] if aname else "C")
                key = (ch, rnum)
                if key not in res_map:
                    res_map[key] = {"r_idx": len(res_order), "resname": resname, "ca": None}
                    res_order.append(key)
                r = res_map[key]
                if aname == "CA":
                    r["ca"] = atom_idx
                if not elem.startswith("H") and not aname.startswith("H"):
                    heavy_indices.append(atom_idx)
                    heavy_radii.append(_FREESASA_ELEM_RADIUS.get(elem, 1.70))
                    heavy_res_idx.append(r["r_idx"])
                    heavy_is_hyd.append(resname in _FREESASA_HYD_RES)
                atom_idx += 1
    total_pdb_atoms = atom_idx

    res_list = [res_map[k] for k in res_order]
    n_res = len(res_list)
    ca_idx_arr = [r["ca"] if r["ca"] is not None else 0 for r in res_list]
    heavy_idx_arr = np.asarray(heavy_indices, dtype=int)
    heavy_res_arr = np.asarray(heavy_res_idx, dtype=int)
    heavy_hyd_arr = np.asarray(heavy_is_hyd, dtype=bool)

    all_frames = [fr for fr, _ in iter_dcd_frames(dcd_path)]
    if not all_frames:
        raise ValueError(f"Empty DCD trajectory: {dcd_path}")
    if len(all_frames[0]) != total_pdb_atoms:
        raise ValueError(
            f"Atom count mismatch: DCD {dcd_path} has {len(all_frames[0])} atoms, PDB {solvated_pdb} has {total_pdb_atoms} atoms"
        )
    n_tot_frames = len(all_frames)
    stride = max(1, n_tot_frames // max(1, int(max_frames)))
    sel_indices = list(range(0, n_tot_frames, stride))[: max(1, int(max_frames))]
    hyd_sasa_vals: list[float] = []
    max_patch_vals: list[float] = []
    for fi in sel_indices:
        fr = all_frames[fi]
        if len(fr) != total_pdb_atoms:
            raise ValueError(
                f"Atom count mismatch at frame {fi}: DCD {dcd_path} has {len(fr)} atoms, PDB {solvated_pdb} has {total_pdb_atoms} atoms"
            )
        hv_xyz = fr[heavy_idx_arr]
        res_sasa = freesasa.calcCoord(hv_xyz.reshape(-1).tolist(), heavy_radii)
        atom_areas = np.array([res_sasa.atomArea(ai) for ai in range(len(heavy_idx_arr))], dtype=np.float64)
        per_res_sasa = np.zeros(n_res, dtype=np.float64)
        np.add.at(per_res_sasa, heavy_res_arr, atom_areas)
        hyd_sasa_vals.append(float(np.sum(atom_areas[heavy_hyd_arr])) / max(1, n_res))
        exp_hyd_res = [
            r_i for r_i in range(n_res)
            if res_list[r_i]["resname"] in _FREESASA_HYD_RES
            and (per_res_sasa[r_i] / _FREESASA_MAX_ASA.get(res_list[r_i]["resname"], 180.0)) >= 0.15
        ]
        max_patch = 0.0
        if exp_hyd_res:
            ca_pts_exp = fr[[ca_idx_arr[r_i] for r_i in exp_hyd_res]]
            dmat_exp = np.linalg.norm(ca_pts_exp[:, None, :] - ca_pts_exp[None, :, :], axis=2)
            visited = [False] * len(exp_hyd_res)
            for s_i in range(len(exp_hyd_res)):
                if visited[s_i]:
                    continue
                q = deque([s_i])
                visited[s_i] = True
                patch_area = 0.0
                while q:
                    cur = q.popleft()
                    patch_area += per_res_sasa[exp_hyd_res[cur]]
                    for nxt in np.where(dmat_exp[cur] <= 7.5)[0]:
                        if not visited[nxt]:
                            visited[nxt] = True
                            q.append(int(nxt))
                max_patch = max(max_patch, patch_area)
        max_patch_vals.append(max_patch)

    mid = len(hyd_sasa_vals) // 2
    lh_sasa = round(float(np.mean(hyd_sasa_vals[mid:])), 3) if hyd_sasa_vals else None
    lh_patch = round(float(np.mean(max_patch_vals[mid:])), 2) if max_patch_vals else None
    return {
        "freesasa_status": "OK",
        "freesasa_warning": None,
        "freesasa_pdb_source": solvated_pdb.name,
        "n_frames_total": n_tot_frames,
        "n_frames_eval": len(hyd_sasa_vals),
        "dyn_hyd_sasa_per_res_A2": round(float(np.mean(hyd_sasa_vals)), 3) if hyd_sasa_vals else None,
        "dyn_max_hyd_patch_A2": round(float(np.mean(max_patch_vals)), 2) if max_patch_vals else None,
        "last_half_hyd_sasa_per_res_A2": lh_sasa,
        "last_half_max_hyd_patch_A2": lh_patch,
        "last_half_hyd_patch_A2": lh_patch,
    }


def select_folded_core_ca_indices(
    res_bb_idx_list: list[dict[str, int]],
    ref_pos_A: np.ndarray,
    min_core_res: int = 15,
) -> tuple[np.ndarray, str]:
    """Select Catcher folded-core CA indices via Kabsch-Sander H/E (excludes floppy N/C tails)."""
    res_bb_pts = [
        {k: ref_pos_A[v] for k, v in r.items() if k in ("N", "CA", "C", "O")}
        for r in res_bb_idx_list
    ]
    _, ss_str, _ = count_kabsch_sander_beta_e(res_bb_pts)
    he_idx = [
        r["CA"] for r, ss_ch in zip(res_bb_idx_list, ss_str)
        if ss_ch in ("H", "E") and "CA" in r
    ]
    if len(he_idx) >= int(min_core_res):
        return np.asarray(he_idx, dtype=int), "kabsch_sander_HE"
    all_ca = [r["CA"] for r in res_bb_idx_list if "CA" in r]
    return np.asarray(all_ca, dtype=int), "full_chain_fallback"


def compute_fitcore_b_rmsd_A(
    pos_A: np.ndarray,
    box_A: np.ndarray | None,
    catcher_core_ca_idx: np.ndarray,
    tag_ca_idx: np.ndarray,
    ref_catcher_core_ca_A: np.ndarray,
    ref_tag_ca_A: np.ndarray,
) -> float:
    """Tag CA RMSD (A) after Kabsch-aligning on Catcher folded-core CA atoms (PBC min-image safe)."""
    p_core = pos_A[catcher_core_ca_idx]
    p_mean = p_core.mean(axis=0)
    q_mean = ref_catcher_core_ca_A.mean(axis=0)
    u, _, vt = np.linalg.svd((p_core - p_mean).T @ (ref_catcher_core_ca_A - q_mean))
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1
        rot = vt.T @ u.T
    b_rel = pos_A[tag_ca_idx] - p_mean
    if box_A is not None:
        b_arr = np.asarray(box_A, dtype=float)
        inv_b = np.linalg.inv(b_arr) if b_arr.ndim == 2 else None
        b_rel = min_image_triclinic(b_rel, b_arr, inv_b)
    b_al = b_rel @ rot.T + q_mean
    return float(np.sqrt(np.mean(np.sum((b_al - ref_tag_ca_A) ** 2, axis=1))))


def compute_b1_core_telemetry_from_traj(
    solvated_pdb: Path,
    dcd_path: Path,
    metrics_tsv: Path | None = None,
    catcher_chain: str = "A",
    tag_chain: str = "B",
) -> dict[str, Any]:
    """Compute b1_holo_neut core-aligned telemetry fields from a canonical *_solvated.pdb + DCD."""
    solvated_pdb = Path(solvated_pdb)
    dcd_path = Path(dcd_path)
    if solvated_pdb.name.endswith("_clean.pdb"):
        raise ValueError(f"Refusing dry *_clean.pdb (require canonical *_solvated.pdb): {solvated_pdb}")
    if not solvated_pdb.exists():
        raise FileNotFoundError(f"Missing solvated PDB: {solvated_pdb}")
    if not dcd_path.exists():
        raise FileNotFoundError(f"Missing DCD trajectory: {dcd_path}")

    iter_dcd_frames = _import_iter_dcd_frames()
    a_res_map: dict[int, dict[str, int]] = {}
    b_ca_idx: list[int] = []
    with open(solvated_pdb, "r", encoding="utf-8", errors="ignore") as fh:
        atom_idx = 0
        for ln in fh:
            if ln.startswith(("ATOM  ", "HETATM")):
                rn = ln[17:20].strip()
                if rn in _FREESASA_SOLVENT_RES:
                    atom_idx += 1
                    continue
                ch = ln[21].strip()
                an = ln[12:16].strip()
                try:
                    rnum = int(ln[22:26].strip())
                except ValueError:
                    atom_idx += 1
                    continue
                if ch == catcher_chain and an in ("N", "CA", "C", "O"):
                    a_res_map.setdefault(rnum, {})[an] = atom_idx
                elif ch == tag_chain and an == "CA":
                    b_ca_idx.append(atom_idx)
                atom_idx += 1
    total_pdb_atoms = atom_idx
    a_res_list = [a_res_map[k] for k in sorted(a_res_map)]
    b_ca_arr = np.asarray(b_ca_idx, dtype=int)
    if not a_res_list or len(b_ca_arr) == 0:
        raise ValueError(f"Missing chains ({catcher_chain}/{tag_chain}) in {solvated_pdb}")

    frames_and_boxes = list(iter_dcd_frames(dcd_path))
    if not frames_and_boxes:
        raise ValueError(f"Empty DCD trajectory: {dcd_path}")
    if len(frames_and_boxes[0][0]) != total_pdb_atoms:
        raise ValueError(
            f"Atom count mismatch: DCD {dcd_path} has {len(frames_and_boxes[0][0])} atoms, PDB {solvated_pdb} has {total_pdb_atoms} atoms"
        )
    ref_pos_A = frames_and_boxes[0][0]
    core_ca_arr, core_method = select_folded_core_ca_indices(a_res_list, ref_pos_A)
    ref_core_A = ref_pos_A[core_ca_arr]
    ref_tag_ca_A = ref_pos_A[b_ca_arr]

    fitcore_vals = []
    for fr, bx in frames_and_boxes:
        if len(fr) != total_pdb_atoms:
            raise ValueError(
                f"Atom count mismatch: DCD {dcd_path} has {len(fr)} atoms, PDB {solvated_pdb} has {total_pdb_atoms} atoms"
            )
        fitcore_vals.append(
            compute_fitcore_b_rmsd_A(fr, bx, core_ca_arr, b_ca_arr, ref_core_A, ref_tag_ca_A)
        )
    fc_arr = np.asarray(fitcore_vals, dtype=float)
    mid_fc = max(0, len(fc_arr) // 2)

    p_dnz_full = None
    p_dnz_lh = None
    if metrics_tsv is not None and Path(metrics_tsv).exists():
        lines = Path(metrics_tsv).read_text(encoding="utf-8").splitlines()
        if len(lines) >= 2:
            hdr = lines[0].split("\t")
            if "d_nz_cg_A" in hdr:
                idx_d = hdr.index("d_nz_cg_A")
                vals_d = []
                for ln in lines[1:]:
                    parts = ln.split("\t")
                    if idx_d < len(parts):
                        try:
                            vals_d.append(float(parts[idx_d]))
                        except ValueError:
                            vals_d.append(float("nan"))
                d_arr = np.asarray(vals_d, dtype=float)
                fin_d = d_arr[np.isfinite(d_arr)]
                if len(fin_d):
                    p_dnz_full = round(float(np.mean(fin_d < 4.5)), 4)
                mid_d = max(0, len(d_arr) // 2)
                fin_dlh = d_arr[mid_d:][np.isfinite(d_arr[mid_d:])]
                if len(fin_dlh):
                    p_dnz_lh = round(float(np.mean(fin_dlh < 4.5)), 4)

    fc_mean = round(float(np.mean(fc_arr)), 3)
    fc_final = round(float(fc_arr[-1]), 3)
    fc_lh = round(float(np.mean(fc_arr[mid_fc:])), 3)
    return {
        "b1_p_dnz_lt4p5": p_dnz_full,
        "b1_p_dnz_lt4p5_last_half": p_dnz_lh,
        "b1_fitcore_b_rmsd_A": fc_mean,
        "b1_fitcore_b_rmsd_final_A": fc_final,
        "b1_fitcore_b_rmsd_last_half_A": fc_lh,
        "b1_fitcore_n_res": int(len(core_ca_arr)),
        "b1_fitcore_method": core_method,
        "p_dnz_lt4p5": p_dnz_full,
        "p_dnz_lt4p5_last_half": p_dnz_lh,
        "fitcore_b_rmsd_A": fc_mean,
        "fitcore_b_rmsd_final_A": fc_final,
        "n_frames_eval": int(len(fc_arr)),
    }


def compute_frame_metrics(
    pos_A: np.ndarray,
    box_nm: np.ndarray,
    triad: dict[str, Any],
    water_o_idx: np.ndarray,
    water_h1_idx: np.ndarray,
    water_h2_idx: np.ndarray,
    prot_donors: list[tuple[int, int]],
    triad_donors: list[tuple[int, int]],
    non_triad_bb_n_idx: np.ndarray,
    non_triad_heavy: np.ndarray,
    backbone_core_idx: np.ndarray,
    ca_idx: np.ndarray,
    ref_core_A: np.ndarray,
    variant: str,
    force_no_catalysis: bool = False,
) -> dict[str, float]:
    lys = triad.get("lys")
    glu = triad.get("glu")
    asx = triad.get("asx")

    box_A = np.asarray(box_nm, dtype=float) * 10.0
    inv_box_A = np.linalg.inv(box_A) if box_A.ndim == 2 else None
    w_pos = pos_A[water_o_idx]
    p_nz = pos_A[lys["NZ"]] if lys is not None else None
    glu_o_idx = [glu[n] for n in ("OE1", "OE2", "OD1", "OD2") if n in glu] if glu is not None else []

    # Glu chi3 (CB-CG-CD-OE1)
    if glu is not None and all(k in glu for k in ("CB", "CG", "CD", "OE1")):
        glu_chi3_deg = math.degrees(
            compute_dihedral_rad(pos_A[glu["CB"]], pos_A[glu["CG"]], pos_A[glu["CD"]], pos_A[glu["OE1"]])
        )
    else:
        glu_chi3_deg = float("nan")

    # Glu -> non-adjacent backbone N distance (Track 2 N-cap lock / apo Glu lock)
    if glu_o_idx and len(non_triad_bb_n_idx) > 0:
        d_glu_ncap = min(
            float(np.min(np.linalg.norm(pos_A[non_triad_bb_n_idx] - pos_A[g], axis=1)))
            for g in glu_o_idx
        )
    else:
        d_glu_ncap = float("nan")

    d_nz_cg = float("nan")
    d_cg_od1 = float("nan")
    d_cg_xleave = float("nan")
    omega_deg = float("nan")
    bd_deg = float("nan")
    d_glu_lys = min(float(np.linalg.norm(pos_A[g] - p_nz)) for g in glu_o_idx) if (p_nz is not None and glu_o_idx) else float("nan")
    d_glu_leave = float("nan")
    d_glu_asp_o_min = float("nan")
    d_glu_asx_cg = float("nan")
    p_shuttle = 0.0
    p_dual_reach = 0.0
    p_apo_bridge_w = None
    d_oxyanion_od1 = float("nan")
    d_oxyanion_od2 = float("nan")
    p_oxyanion_hb_3p2 = float("nan")
    p_oxyanion_hb_3p5 = float("nan")
    p_glu_near_leave_3p5 = 0.0
    p_dir_he2_od2 = float("nan")
    p_dir_he2_asp_o = float("nan")
    n_hb_od1_prot = 0
    n_hb_od1_triad = 0
    n_hb_asp_prot = 0
    n_hb_asp_triad = 0
    n_hb_od1_water = 0
    leave_clearance = float("nan")
    sp3_frame: dict[str, float] = {}

    if asx is not None:
        p_cg = pos_A[asx["CG"]]
        p_od1 = pos_A[asx["OD1"]]
        x_name = "ND2" if "ND2" in asx else "OD2"
        p_xd2 = pos_A[asx[x_name]]

        d_cg_od1 = float(np.linalg.norm(p_cg - p_od1))
        d_cg_xleave = float(np.linalg.norm(p_cg - p_xd2))
        d_glu_leave = min(float(np.linalg.norm(pos_A[g] - p_xd2)) for g in glu_o_idx) if glu_o_idx else float("nan")
        d_glu_asx_cg = min(float(np.linalg.norm(pos_A[g] - p_cg)) for g in glu_o_idx) if glu_o_idx else float("nan")
        if math.isfinite(d_glu_leave) and d_glu_leave <= 3.5:
            p_glu_near_leave_3p5 = 1.0
        oxy_idx = triad.get("oxyanion_donor_idx")
        if oxy_idx is not None:
            p_oxy = pos_A[oxy_idx]
            d_oxyanion_od1 = float(np.linalg.norm(min_image_triclinic(p_oxy - p_od1, box_A, inv_box_A)))
            d_oxyanion_od2 = float(np.linalg.norm(min_image_triclinic(p_oxy - p_xd2, box_A, inv_box_A)))
            p_oxyanion_hb_3p2 = 1.0 if d_oxyanion_od1 <= 3.2 else 0.0
            p_oxyanion_hb_3p5 = 1.0 if d_oxyanion_od1 <= 3.5 else 0.0

        n_hb_od1_prot = _count_hbonds_to_acceptors(pos_A, prot_donors, [asx["OD1"]], box_A=box_A, inv_box_A=inv_box_A)
        n_hb_od1_triad = _count_hbonds_to_acceptors(pos_A, triad_donors, [asx["OD1"]], box_A=box_A, inv_box_A=inv_box_A)
        if x_name == "OD2" and "OD2" in asx:
            asp_o_indices = [asx["OD1"], asx["OD2"]]
            if glu_o_idx:
                d_glu_asp_o_min = min(
                    float(np.linalg.norm(pos_A[g] - pos_A[ao]))
                    for g in glu_o_idx for ao in asp_o_indices
                )
            n_hb_asp_prot = _count_hbonds_to_acceptors(pos_A, prot_donors, asp_o_indices, box_A=box_A, inv_box_A=inv_box_A)
            n_hb_asp_triad = _count_hbonds_to_acceptors(pos_A, triad_donors, asp_o_indices, box_A=box_A, inv_box_A=inv_box_A)
        if x_name == "OD2" and glu is not None:
            he_k = "HE2" if "HE2" in glu else ("HD2" if "HD2" in glu else None)
            oe_k = "OE2" if "OE2" in glu else ("OD2" if "OD2" in glu else None)
            if he_k is not None and oe_k is not None:
                v1_he = min_image_triclinic(pos_A[glu[oe_k]] - pos_A[glu[he_k]], box_A, inv_box_A)
                n1_he = float(np.linalg.norm(v1_he))
                v2_he = min_image_triclinic(p_xd2 - pos_A[glu[he_k]], box_A, inv_box_A)
                d_he_od2 = float(np.linalg.norm(v2_he))
                if n1_he > 1e-8 and d_he_od2 > 1e-8:
                    ang_he = math.degrees(math.acos(np.clip(float(np.dot(v1_he, v2_he)) / (n1_he * d_he_od2), -1.0, 1.0)))
                    p_dir_he2_od2 = 1.0 if (d_he_od2 <= 2.6 and ang_he >= 120.0) else 0.0
                # Symmetric {OD1, OD2} directional HE2 check (used ONLY in b1_holo_neut KD when d_glu_lys <= 3.60 A)
                dir_hits = []
                for ao in (asx["OD1"], asx["OD2"]):
                    v2_ao = min_image_triclinic(pos_A[ao] - pos_A[glu[he_k]], box_A, inv_box_A)
                    d_he_ao = float(np.linalg.norm(v2_ao))
                    if n1_he > 1e-8 and d_he_ao > 1e-8:
                        ang_ao = math.degrees(math.acos(np.clip(float(np.dot(v1_he, v2_ao)) / (n1_he * d_he_ao), -1.0, 1.0)))
                        dir_hits.append(1.0 if (d_he_ao <= 2.6 and ang_ao >= 120.0) else 0.0)
                if dir_hits:
                    p_dir_he2_asp_o = max(dir_hits)

        # Vectorized PBC water H-bonds to OD1
        dv_w = min_image_triclinic(w_pos - p_od1, box_A, inv_box_A)
        dist_w = np.linalg.norm(dv_w, axis=1)
        cand_w = np.where(dist_w <= 3.2)[0]
        for ci in cand_w:
            wo = w_pos[ci]
            od1_img = wo - dv_w[ci]
            for h_arr in (water_h1_idx, water_h2_idx):
                wh = pos_A[h_arr[ci]]
                vh1 = min_image_triclinic(wo - wh, box_A, inv_box_A)
                vh2 = min_image_triclinic(od1_img - wh, box_A, inv_box_A)
                ang = math.degrees(
                    math.acos(np.clip(np.dot(vh1, vh2) / (np.linalg.norm(vh1) * np.linalg.norm(vh2) + 1e-12), -1.0, 1.0))
                )
                if ang >= 135.0:
                    n_hb_od1_water += 1
                    break

        # Dead p_apo_bridge_w per-frame water loop removed in v3.1.1 (schema stub kept as None).

        if p_nz is not None and lys is not None:
            d_nz_cg = float(np.linalg.norm(p_nz - p_cg))
            omega_deg = math.degrees(compute_dihedral_rad(pos_A[asx["CB"]], p_od1, p_xd2, p_cg))
            v1 = p_nz - p_cg
            v2 = p_od1 - p_cg
            bd_deg = float(math.degrees(math.acos(np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-12), -1.0, 1.0))))
            hz_idx = [idx for nm, idx in lys.items() if nm.startswith("HZ")]
            glu_is_acid = triad.get("glu_res_name") in ("GLU", "GLH", "ASP", "ASH")
            if (not force_no_catalysis) and glu_is_acid and glu_o_idx and hz_idx:
                d_glu_hz = min(float(np.linalg.norm(pos_A[g] - pos_A[h])) for g in glu_o_idx for h in hz_idx)
                p_shuttle = 1.0 if (d_glu_hz <= 2.3 and d_glu_leave <= 3.2) else 0.0
                p_dual_reach = 1.0 if (d_glu_lys <= 3.3 and d_glu_leave <= 3.3) else 0.0
            else:
                # Non-acidic mutant (e.g., E77Q GLN) or untethered docking-fail / no-electrophile: zero catalysis
                p_shuttle = 0.0
                p_dual_reach = 0.0
            leave_clearance = float(np.min(np.linalg.norm(pos_A[non_triad_heavy] - p_xd2, axis=1))) if len(non_triad_heavy) else float("nan")

            p_cb = pos_A[asx["CB"]]
            cg_nbrs = [("CB", p_cb), ("OD1", p_od1), (x_name, p_xd2), ("NZ", p_nz)]
            for ii in range(4):
                for jj in range(ii + 1, 4):
                    v1a = cg_nbrs[ii][1] - p_cg
                    v2a = cg_nbrs[jj][1] - p_cg
                    ang = math.degrees(math.acos(np.clip(np.dot(v1a, v2a) / (np.linalg.norm(v1a) * np.linalg.norm(v2a) + 1e-12), -1.0, 1.0)))
                    sp3_frame[f"ang_{cg_nbrs[ii][0]}_CG_{cg_nbrs[jj][0]}"] = ang

    # Hu 2011 Glu spectator H-bond count (strictly non-triad protein donors to Glu OE1/OE2)
    n_hb_glu_spectator = _count_hbonds_to_acceptors(pos_A, prot_donors, glu_o_idx, box_A=box_A, inv_box_A=inv_box_A) if glu_o_idx else 0

    # Water counts (PBC min-image via box_A)
    w4_nz = 0
    if p_nz is not None:
        dv_nz = min_image_triclinic(w_pos - p_nz, box_A, inv_box_A)
        w4_nz = int(np.sum(np.linalg.norm(dv_nz, axis=1) <= 4.0))

    w4_od1 = 0
    if asx is not None:
        dv_o = min_image_triclinic(w_pos - pos_A[asx["OD1"]], box_A, inv_box_A)
        w4_od1 = int(np.sum(np.linalg.norm(dv_o, axis=1) <= 4.0))

    # Kabsch backbone core RMSD & CA Rg
    core_rmsd = _kabsch_rmsd(pos_A[backbone_core_idx], ref_core_A)

    ca_pts = pos_A[ca_idx]
    rg_ca = float(np.sqrt(np.mean(np.sum((ca_pts - ca_pts.mean(axis=0)) ** 2, axis=1)))) if len(ca_pts) else float("nan")

    out_m = {
        "d_nz_cg_A": d_nz_cg,
        "d_cg_od1_A": d_cg_od1,
        "d_cg_xleave_A": d_cg_xleave,
        "chiral_omega_deg": omega_deg,
        "burgi_dunitz_deg": bd_deg,
        "d_glu_lys_A": d_glu_lys,
        "d_glu_leave_A": d_glu_leave,
        "d_glu_asp_o_min_A": d_glu_asp_o_min,
        "d_glu_asx_cg_A": d_glu_asx_cg,
        "d_glu_ncap_A": d_glu_ncap,
        "glu_chi3_deg": glu_chi3_deg,
        "n_hb_od1_prot": n_hb_od1_prot,
        "n_hb_od1_triad": n_hb_od1_triad,
        "n_hb_asp_prot": n_hb_asp_prot,
        "n_hb_asp_triad": n_hb_asp_triad,
        "n_hb_od1_water": n_hb_od1_water,
        "n_hb_glu_spectator": n_hb_glu_spectator,
        "p_shuttle": p_shuttle,
        "p_dual_reach": p_dual_reach,
        "p_apo_bridging_water": p_apo_bridge_w,
        "d_oxyanion_od1_A": d_oxyanion_od1,
        "d_oxyanion_od2_A": d_oxyanion_od2,
        "p_oxyanion_hb_3p2": p_oxyanion_hb_3p2,
        "p_oxyanion_hb_3p5": p_oxyanion_hb_3p5,
        "p_glu_near_leave_3p5": p_glu_near_leave_3p5,
        "p_dir_he2_od2": p_dir_he2_od2,
        "p_dir_he2_asp_o": p_dir_he2_asp_o,
        "waters_4A_nz": w4_nz,
        "waters_4A_od1": w4_od1,
        "leave_clearance_A": leave_clearance,
        "core_rmsd_A": core_rmsd,
        "rg_ca_A": rg_ca,
    }
    out_m.update(sp3_frame)
    return out_m


def _to_float_array(vals: Any) -> np.ndarray:
    """Convert sequence possibly containing None values to a float numpy array (None -> nan)."""
    return np.array([float("nan") if v is None else float(v) for v in vals], dtype=float)


def _fmt_metric_val(v: Any, fmt: str = ".3f") -> str:
    """Format a frame metric value for TSV output, guarding None and NaN."""
    if v is None:
        return "nan"
    fv = float(v)
    return "nan" if math.isnan(fv) else format(fv, fmt)


def _format_metrics_row(
    step: int,
    time_ps: float,
    pe: float,
    temp_k: float,
    density: float,
    cols: list[str],
    metrics: Mapping[str, Any],
) -> str:
    row_vals = [str(step), f"{time_ps:.2f}", f"{pe:.2f}", f"{temp_k:.2f}", f"{density:.4f}"]
    for c in cols[5:]:
        row_vals.append(_fmt_metric_val(metrics.get(c), ".3f"))
    return "\t".join(row_vals) + "\n"


def _safe_agg(vals: Any, fn: Any = np.mean, digits: int | None = None) -> float | None:
    """Aggregate numeric values ignoring None/NaN/Inf; return None if empty."""
    arr = _to_float_array(vals)
    fin = arr[np.isfinite(arr)]
    if len(fin) == 0:
        return None
    res = float(fn(fin))
    return round(res, digits) if digits is not None else res


def add_backbone_restraint(topology: app.Topology, positions_nm: np.ndarray, k_kcal: float) -> openmm.CustomExternalForce:
    k_kj_nm2 = k_kcal * 4.184 * 100.0
    force = openmm.CustomExternalForce("0.5*k_bb*periodicdistance(x, y, z, x0, y0, z0)^2")
    force.addGlobalParameter("k_bb", k_kj_nm2)
    force.addPerParticleParameter("x0")
    force.addPerParticleParameter("y0")
    force.addPerParticleParameter("z0")
    for at in topology.atoms():
        if at.residue.name not in ("HOH", "NA", "CL") and at.name in ("N", "CA", "C", "O"):
            p = positions_nm[at.index]
            force.addParticle(at.index, [float(p[0]), float(p[1]), float(p[2])])
    return force


def run_system(
    sys_name: str,
    outdir: Path,
    pdb_cache: Path,
    model_roots: list[Path],
    params_dir: Path,
    gpu_index: int = 0,
    replicate: int = 1,
    duration_ns: float | None = None,
    temp_k: float | None = None,
    dt_fs: float | None = None,
    eq_dt_fs: float | None = None,
    dry_test: bool = False,
    dry_steps: int | None = None,
    platform_name: str = "CUDA",
    cpu_threads: int = 2,
    force_rep_tag: bool = False,
    spec_override: dict[str, Any] | None = None,
    box_shape: str = "cube",
    hmr_amu: float | None = None,
    eq_preset: str = "standard",
    direct_step: bool = False,
    dt_ti_fs: float | None = None,
    dt_apo_fs: float | None = None,
    ho_sigma_nm: float = 0.1400,
    ho_eps_kj: float | None = None,
) -> dict[str, Any]:
    spec = dict(spec_override) if spec_override is not None else dict(SYSTEM_CATALOG[sys_name])
    is_no_electrophile = bool(spec.get("no_electrophile") or spec.get("chemistry") == "NO_ELECTROPHILE")
    if is_no_electrophile:
        spec["mode"] = "b1_holo"
        spec["asx"] = None
    is_ti = spec["mode"] == "b2_ti"
    effective_mode = spec["mode"]
    ti_mode_status = (
        "NO_ELECTROPHILE_UNTETHERED" if is_no_electrophile
        else ("TI_COVALENT" if is_ti else effective_mode.upper())
    )
    force_no_catalysis = is_no_electrophile

    target_ns = 0.1 if dry_test else (duration_ns if duration_ns is not None else spec["default_ns"])
    target_temp_K = float(temp_k if temp_k is not None else spec.get("default_temp_K", 300.0))
    if hmr_amu is not None:
        hmr_mass = (float(hmr_amu) * unit.amu) if float(hmr_amu) > 0.0 else None
    else:
        hmr_mass = None
    if dt_fs is not None:
        prod_dt_fs = float(dt_fs)
    elif is_ti and dt_ti_fs is not None:
        prod_dt_fs = float(dt_ti_fs)
    elif (not is_ti) and dt_apo_fs is not None:
        prod_dt_fs = float(dt_apo_fs)
    else:
        prod_dt_fs = 1.0 if is_ti else (2.0 if hmr_mass is None else 4.0)
    eq_step_fs = float(eq_dt_fs) if eq_dt_fs is not None else (1.0 if is_ti else prod_dt_fs)
    vel_seed = 10000 + 1000 * int(replicate) + (zlib.crc32(sys_name.encode("utf-8")) % 997)

    if spec["mode"] in ("b1_apo", "b1_free_tag", "b1_holo"):
        base_tag = f"{sys_name}_{int(round(target_temp_K))}K"
        if replicate != 1 or spec.get("always_rep_tag") or force_rep_tag:
            run_tag = f"{base_tag}_rep{replicate}"
        else:
            run_tag = base_tag
    elif is_ti or spec["mode"] == "b1_holo_neut":
        run_tag = f"{sys_name}_rep{replicate}"
    else:
        run_tag = sys_name
    if dry_test:
        if is_ti and replicate == 1 and not force_rep_tag:
            run_tag = f"{sys_name}_dry"
        else:
            run_tag = f"{run_tag}_dry"
    sys_dir = outdir / run_tag
    sys_dir.mkdir(parents=True, exist_ok=True)
    done_marker = sys_dir / f".done_{run_tag}"
    if done_marker.exists() and not dry_test:
        print(f"SKIP {run_tag}: {done_marker} exists", flush=True)
        return json.loads((sys_dir / f"{run_tag}_summary.json").read_text())

    clean_pdb = sys_dir / f"{run_tag}_clean.pdb"
    fixer = prepare_clean_pdb(sys_name, spec, pdb_cache, model_roots, clean_pdb)

    tmpl_bb4_A_by_pos: np.ndarray | None = None
    if spec["mode"] == "b1_free_tag":
        tmpl_bb4_A_by_pos = np.array(
            [
                fixer.positions.value_in_unit(unit.angstrom)[a.index]
                for a in fixer.topology.atoms()
                if a.name in ("N", "CA", "C", "O")
            ],
            dtype=float,
        )

    try:
        ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
        ff_label = "amber19/ff19SB+OPC"
    except Exception:
        ff = app.ForceField("amber14/protein.ff14SB.xml", "amber14/opc.xml")
        ff_label = "amber14/ff14SB+OPC"
    modeller = app.Modeller(fixer.topology, fixer.positions)
    # Strip any existing H atoms so Modeller.addHydrogens applies exact reactive variants
    h_atoms = [a for a in modeller.topology.atoms() if a.element is not None and a.element.symbol == "H"]
    if h_atoms:
        modeller.delete(h_atoms)

    apo_stripped_chains: list[str] = []
    if spec["mode"] == "b1_apo":
        apo_target_ch = _resolve_apo_target_chain(spec)
        _kept_chs, apo_stripped_chains = strip_apo_to_catcher_chain(
            modeller,
            keep_chain=apo_target_ch,
            require_exact_chain=bool(spec.get("catcher_chain")),
        )
        if apo_stripped_chains:
            with open(clean_pdb, "w") as pf:
                app.PDBFile.writeFile(modeller.topology, modeller.positions, pf, keepIds=True)
            print(
                f"[APO_STRIP] {run_tag}: stripped non-target chains {apo_stripped_chains} -> kept {_kept_chs}",
                flush=True,
            )

    d_nz_cg_t0: float | None = None
    if ("max_t0_d_nz_cg_A" in spec) or (is_ti and spec.get("docking_fail_thresh_A") is not None):
        triad_t0 = locate_triad_indices(modeller.topology, spec)
        pos_t0 = np.array(modeller.positions.value_in_unit(unit.angstrom))
        d_t0 = float(np.linalg.norm(pos_t0[triad_t0["lys"]["NZ"]] - pos_t0[triad_t0["asx"]["CG"]]))
        d_nz_cg_t0 = d_t0
        if "max_t0_d_nz_cg_A" in spec:
            assert d_t0 <= spec["max_t0_d_nz_cg_A"], (
                f"t=0 d_nz_cg={d_t0:.3f} A exceeds limit {spec['max_t0_d_nz_cg_A']} A for {run_tag}"
            )
            print(f"[t=0 check] {run_tag}: d_nz_cg={d_t0:.3f} A <= {spec['max_t0_d_nz_cg_A']} A", flush=True)
        elif d_t0 > float(spec["docking_fail_thresh_A"]):
            print(
                f"[DOCKING_FAIL_GUARD] {run_tag}: d_nz_cg_t0={d_t0:.3f} A > {spec['docking_fail_thresh_A']} A -> switching to DOCKING_FAIL_UNTETHERED (b1_holo)",
                flush=True,
            )
            spec["mode"] = "b1_holo"
            effective_mode = "b1_holo"
            is_ti = False
            ti_mode_status = "DOCKING_FAIL_UNTETHERED"
            force_no_catalysis = True
            target_temp_K = 300.0
            prod_dt_fs = float(dt_fs) if dt_fs is not None else 2.0
            eq_step_fs = float(eq_dt_fs) if eq_dt_fs is not None else prod_dt_fs
            hmr_mass = None

    swapped_od = canonicalize_ash_od1_od2(modeller, spec)
    if swapped_od:
        print(f"[OD1/OD2 canonicalize] {run_tag}: swapped Asp OD1<->OD2 so Glu-proximal O is OD2-HD2", flush=True)

    variants = build_variants_list(modeller.topology, spec)
    modeller.addHydrogens(ff, pH=float(spec.get("ph", 7.4)), variants=variants)

    precond_info = {}
    if is_ti:
        precond_info = precondition_ti_geometry(
            modeller, spec["variant"], spec["lys"], spec["asx"], spec["glu"]
        )

    swapped_he2 = canonicalize_glh_he2(modeller, spec)
    if swapped_he2:
        print(f"[GLH/HE2 canonicalize] {run_tag}: oriented Glu OE2-HE2 (syn 0 deg) toward Asx target", flush=True)

    protein_chains_simulated = _get_protein_chain_ids(modeller.topology)
    if spec["mode"] == "b1_apo":
        if len(protein_chains_simulated) != 1:
            raise RuntimeError(
                f"APO_MULTI_CHAIN_VIOLATION: b1_apo mode requires exactly 1 protein chain before solvation "
                f"for {run_tag}, found {len(protein_chains_simulated)} chains: {protein_chains_simulated}"
            )

    # CRITICAL OpenMM 8.6 OPC Solvation Rule: tip4pew 4-site geometry for OPC XML
    sphere_diam_nm: float | None = None
    box_width_nm: float | None = None
    if box_shape == "dodecahedron":
        solute_nm = np.array(modeller.positions.value_in_unit(unit.nanometer), dtype=float)
        sph_center_nm, sphere_diam_nm = compute_min_enclosing_sphere_nm(solute_nm)
        box_width_nm = max(sphere_diam_nm + 2.4, 4.4)
        bv_dodec = modeller._computeBoxVectors(box_width_nm, "dodecahedron")
        cell_center_nm = np.array([0.5 * box_width_nm, 0.5 * box_width_nm, 0.25 * math.sqrt(2.0) * box_width_nm])
        shifted_nm = solute_nm - sph_center_nm[None, :] + cell_center_nm[None, :]
        modeller.positions = [openmm.Vec3(float(r[0]), float(r[1]), float(r[2])) for r in shifted_nm] * unit.nanometer
        modeller.addSolvent(
            ff,
            model="tip4pew",
            boxVectors=bv_dodec,
            ionicStrength=0.15 * unit.molar,
            positiveIon="Na+",
            negativeIon="Cl-",
        )
    else:
        modeller.addSolvent(
            ff,
            model="tip4pew",
            padding=1.0 * unit.nanometer,
            ionicStrength=0.15 * unit.molar,
            positiveIon="Na+",
            negativeIon="Cl-",
        )

    solv_pdb = sys_dir / f"{run_tag}_solvated.pdb"
    with open(solv_pdb, "w") as pf:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, pf, keepIds=True)

    solute_heavy_idx = np.array([
        a.index for a in modeller.topology.atoms()
        if a.residue.name not in ("HOH", "NA", "CL") and a.element is not None and a.element.symbol != "H"
    ], dtype=int)
    solute_chain_heavy_groups = [
        np.array(
            [
                a.index for a in ch.atoms()
                if a.residue.name not in ("HOH", "NA", "CL") and a.element is not None and a.element.symbol != "H"
            ],
            dtype=int,
        )
        for ch in modeller.topology.chains()
    ]
    solute_chain_heavy_groups = [g for g in solute_chain_heavy_groups if len(g) > 0]
    init_bv_vecs = modeller.topology.getPeriodicBoxVectors()
    init_bv_nm = init_bv_vecs.value_in_unit(unit.nanometer)
    init_bv_mat_nm = np.array([[init_bv_nm[r][c] for c in range(3)] for r in range(3)], dtype=float)
    init_pos_nm = np.array(modeller.positions.value_in_unit(unit.nanometer), dtype=float)
    t0_gate_nm, end_gate_nm = get_min_img_gates_nm(box_shape)
    init_pos_reimaged_nm = reimage_solute_chains_nm(init_pos_nm, init_bv_mat_nm, solute_chain_heavy_groups)
    min_img_dist_t0_nm = compute_min_periodic_image_dist_nm(init_pos_reimaged_nm[solute_heavy_idx], init_bv_mat_nm)
    if (not math.isfinite(min_img_dist_t0_nm)) or min_img_dist_t0_nm < t0_gate_nm:
        err_msg = f"BOX_VIOLATION: min_img_dist_t0_nm={min_img_dist_t0_nm:.3f} < {t0_gate_nm:.1f} nm for {run_tag}"
        (sys_dir / f"{run_tag}_summary.json").write_text(json.dumps({
            "system": sys_name,
            "run_tag": run_tag,
            "box_shape": box_shape,
            "sphere_diam_nm": round(sphere_diam_nm, 3) if sphere_diam_nm is not None else None,
            "box_width_nm": round(box_width_nm, 3) if box_width_nm is not None else None,
            "min_img_dist_t0_nm": round(min_img_dist_t0_nm, 3) if math.isfinite(min_img_dist_t0_nm) else None,
            "min_img_t0_gate_nm": t0_gate_nm,
            "min_img_end_gate_nm": end_gate_nm,
            "min_img_gate_pass": False,
            "box_violation": err_msg,
        }, indent=2) + "\n")
        raise RuntimeError(err_msg)

    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        hydrogenMass=hmr_mass,
    )

    # Guard against Amber zero-LJ (eps=0) protein hydroxyl/carboxyl H (ASH.HD2, GLH.HE2, etc.)
    # collapsing onto OPC M-sites or TI oxyanion OD1 (-0.88e); keep HOH untouched.
    ho_sig_val = 0.0400 if (spec["mode"] == "b1_holo_neut" and abs(float(ho_sigma_nm) - 0.1400) < 1e-9) else float(ho_sigma_nm)
    ho_eps_val = float(ho_eps_kj) if ho_eps_kj is not None else (0.0600 if ho_sig_val <= 0.05 else 0.0800)
    nb_f = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    prot_h_idx: set[int] = set()
    for at in modeller.topology.atoms():
        if at.residue.name not in ("HOH", "NA", "CL") and at.element is not None and at.element.symbol == "H":
            prot_h_idx.add(at.index)
            q_p, s_p, e_p = nb_f.getParticleParameters(at.index)
            if e_p.value_in_unit(unit.kilojoules_per_mole) == 0.0:
                nb_f.setParticleParameters(at.index, q_p, ho_sig_val, ho_eps_val)
    for exc_i in range(nb_f.getNumExceptions()):
        p1, p2, qp, sp, ep = nb_f.getExceptionParameters(exc_i)
        if (p1 in prot_h_idx or p2 in prot_h_idx):
            qp_v = qp.value_in_unit(unit.elementary_charge ** 2)
            ep_v = ep.value_in_unit(unit.kilojoules_per_mole)
            if abs(qp_v) > 1e-6 and ep_v == 0.0:
                _, s1, e1 = nb_f.getParticleParameters(p1)
                _, s2, e2 = nb_f.getParticleParameters(p2)
                sp_v = max(0.20, 0.5 * (s1.value_in_unit(unit.nanometer) + s2.value_in_unit(unit.nanometer)))
                ep_new = max(0.08, 0.5 * math.sqrt(e1.value_in_unit(unit.kilojoules_per_mole) * e2.value_in_unit(unit.kilojoules_per_mole)))
                nb_f.setExceptionParameters(exc_i, p1, p2, qp, sp_v * unit.nanometer, ep_new * unit.kilojoules_per_mole)

    patch_info = {}
    if is_ti:
        patch_info = patch_system_for_ti(
            modeller.topology,
            system,
            spec["variant"],
            spec["lys"],
            spec["asx"],
            precond_info["chiral_sign"],
            params_dir,
        )

    pos0_nm = np.array(modeller.positions.value_in_unit(unit.nanometer))
    bb_restraint = add_backbone_restraint(modeller.topology, pos0_nm, 0.0)
    bb_force_idx = system.addForce(bb_restraint)

    barostat = openmm.MonteCarloBarostat(1.0 * unit.bar, target_temp_K * unit.kelvin)
    barostat.setRandomNumberSeed(vel_seed)
    barostat.setFrequency(0)  # Disabled during NVT heating
    system.addForce(barostat)

    integrator = openmm.LangevinMiddleIntegrator(
        100.0 * unit.kelvin, 1.0 / unit.picosecond, eq_step_fs * unit.femtoseconds
    )
    integrator.setRandomNumberSeed(vel_seed)
    if platform_name.upper() == "CPU":
        platform = openmm.Platform.getPlatformByName("CPU")
        props = {"Threads": str(cpu_threads)}
    else:
        platform = openmm.Platform.getPlatformByName("CUDA")
        cvd = os.environ.get("CUDA_VISIBLE_DEVICES", "")
        openmm_dev_idx = "0" if (cvd and "," not in cvd) else str(gpu_index)
        props = {"Precision": "mixed", "DeviceIndex": openmm_dev_idx}
    sim = app.Simulation(modeller.topology, system, integrator, platform, props)
    sim.context.setPositions(modeller.positions)
    sim.context.applyConstraints(1e-6)
    sim.context.computeVirtualSites()

    # 2-stage minimization + deterministic sidechain jitter fallback if E_min > 0
    if dry_test and platform_name.upper() == "CPU":
        sim.minimizeEnergy(
            tolerance=50.0 * unit.kilojoules_per_mole / unit.nanometer,
            maxIterations=200,
        )
    else:
        sim.minimizeEnergy(
            tolerance=100.0 * unit.kilojoules_per_mole / unit.nanometer,
            maxIterations=500,
        )
        sim.minimizeEnergy(
            tolerance=10.0 * unit.kilojoules_per_mole / unit.nanometer,
            maxIterations=2000,
        )
    sim.context.applyConstraints(1e-6)
    sim.context.computeVirtualSites()
    st_min = sim.context.getState(getEnergy=True, getPositions=True)
    e_min = st_min.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    if not (math.isfinite(e_min) and e_min < 0.0):
        print(f"[min-retry] {run_tag}: initial E_min={e_min}, applying 0.1 A sidechain jitter + 2000 iter", flush=True)
        rng = np.random.default_rng(42)
        pos_retry = np.array(modeller.positions.value_in_unit(unit.angstrom))
        for at in modeller.topology.atoms():
            if at.residue.name not in ("HOH", "NA", "CL") and at.name not in ("N", "CA", "C", "O"):
                pos_retry[at.index] += rng.uniform(-0.1, 0.1, size=3)
        sim.context.setPositions((pos_retry / 10.0) * unit.nanometer)
        sim.context.applyConstraints(1e-6)
        sim.context.computeVirtualSites()
        sim.minimizeEnergy(
            tolerance=100.0 * unit.kilojoules_per_mole / unit.nanometer,
            maxIterations=1000,
        )
        sim.minimizeEnergy(
            tolerance=10.0 * unit.kilojoules_per_mole / unit.nanometer,
            maxIterations=2000,
        )
        sim.context.applyConstraints(1e-6)
        sim.context.computeVirtualSites()
        st_min = sim.context.getState(getEnergy=True, getPositions=True)
        e_min = st_min.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    assert math.isfinite(e_min) and e_min < 0.0, f"Invalid E_min={e_min}"

    pos_min_nm = np.array(st_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    p_i = 0
    for at in modeller.topology.atoms():
        if at.residue.name not in ("HOH", "NA", "CL") and at.name in ("N", "CA", "C", "O"):
            pm = pos_min_nm[at.index]
            bb_restraint.setParticleParameters(p_i, at.index, [float(pm[0]), float(pm[1]), float(pm[2])])
            p_i += 1
    bb_restraint.updateParametersInContext(sim.context)
    sim.context.setParameter("k_bb", 5.0 * 4.184 * 100.0)

    # Pre-index observables
    triad = locate_triad_indices(modeller.topology, spec)
    water_o_idx_list, water_h1_list, water_h2_list = [], [], []
    for res in modeller.topology.residues():
        if res.name == "HOH":
            w_at = {a.name: a.index for a in res.atoms()}
            if "O" in w_at and "H1" in w_at and "H2" in w_at:
                water_o_idx_list.append(w_at["O"])
                water_h1_list.append(w_at["H1"])
                water_h2_list.append(w_at["H2"])
    water_o_idx = np.array(water_o_idx_list, dtype=int)
    water_h1_idx = np.array(water_h1_list, dtype=int)
    water_h2_idx = np.array(water_h2_list, dtype=int)
    triad_res_indices = {triad[k] for k in ("lys_res_idx", "asx_res_idx", "glu_res_idx") if k in triad}
    glu_res_idx = triad.get("glu_res_idx", -999)

    prot_donors: list[tuple[int, int]] = []
    triad_donors: list[tuple[int, int]] = []
    for a1, a2 in modeller.topology.bonds():
        if a1.residue.name in ("HOH", "NA", "CL"):
            continue
        if a1.element.symbol in ("N", "O") and a2.element.symbol == "H":
            d_at, h_at = a1, a2
        elif a2.element.symbol in ("N", "O") and a1.element.symbol == "H":
            d_at, h_at = a2, a1
        else:
            continue
        if d_at.residue.index in triad_res_indices and d_at.name != "N":
            triad_donors.append((d_at.index, h_at.index))
        else:
            prot_donors.append((d_at.index, h_at.index))

    non_triad_bb_n_idx = np.array([
        a.index for a in modeller.topology.atoms()
        if a.residue.name not in ("HOH", "NA", "CL")
        and a.name == "N"
        and abs(a.residue.index - glu_res_idx) >= 3
    ], dtype=int)
    non_triad_heavy = np.array([
        a.index for a in modeller.topology.atoms()
        if a.residue.name not in ("HOH", "NA", "CL")
        and a.residue.index not in triad_res_indices
        and a.element is not None and a.element.symbol != "H"
    ], dtype=int)
    bb_core_idx = np.array([
        a.index for a in modeller.topology.atoms()
        if a.residue.name not in ("HOH", "NA", "CL") and a.name in ("N", "CA", "C")
    ], dtype=int)
    ca_idx = np.array([
        a.index for a in modeller.topology.atoms()
        if a.residue.name not in ("HOH", "NA", "CL") and a.name == "CA"
    ], dtype=int)
    ref_core_A = np.array(st_min.getPositions(asNumpy=True).value_in_unit(unit.angstrom))[bb_core_idx]

    is_free_tag = spec["mode"] == "b1_free_tag"
    is_holo_std = spec["mode"] in ("b1_holo", "b1_holo_neut")
    catcher_chain = str(spec.get("catcher_chain", "A"))
    tag_chain = str(spec.get("tag_chain", "B"))
    triad_res_indices = {
        triad.get(f"{k}_res_idx")
        for k in ("lys", "asx", "glu")
        if triad.get(f"{k}_res_idx") is not None
    }
    triad_heavy_idx = np.array([
        a.index for a in modeller.topology.atoms()
        if a.residue.index in triad_res_indices
        and a.element is not None and a.element.symbol != "H"
    ], dtype=int)
    tag_res_atoms: list[dict[str, int]] = []
    bb4_idx = np.array([], dtype=int)
    hb_pairs_1based: list[tuple[int, int]] = list(spec.get("hb_pairs_1based", []))
    chain_a_bb_idx = np.array([], dtype=int)
    chain_b_bb_idx = np.array([], dtype=int)
    chain_b_core_bb_idx = np.array([], dtype=int)
    chain_a_heavy_idx = np.array([], dtype=int)
    chain_b_heavy_idx = np.array([], dtype=int)
    ref_a_bb_A = np.zeros((0, 3), dtype=float)
    ref_b_bb_A = np.zeros((0, 3), dtype=float)
    ref_b_core_bb_A = np.zeros((0, 3), dtype=float)
    chain_a_fitcore_ca_idx = np.array([], dtype=int)
    chain_b_ca_idx = np.array([], dtype=int)
    ref_a_fitcore_ca_A = np.zeros((0, 3), dtype=float)
    ref_b_ca_A = np.zeros((0, 3), dtype=float)
    fitcore_method = "unused"
    if is_holo_std:
        chain_a_bb_idx = np.array([
            a.index for a in modeller.topology.atoms()
            if a.residue.chain.id == catcher_chain and a.residue.name not in ("HOH", "NA", "CL") and a.name in ("N", "CA", "C")
        ], dtype=int)
        chain_b_bb_idx = np.array([
            a.index for a in modeller.topology.atoms()
            if a.residue.chain.id == tag_chain and a.residue.name not in ("HOH", "NA", "CL") and a.name in ("N", "CA", "C")
        ], dtype=int)
        chain_b_ca_idx = np.array([
            a.index for a in modeller.topology.atoms()
            if a.residue.chain.id == tag_chain and a.residue.name not in ("HOH", "NA", "CL") and a.name == "CA"
        ], dtype=int)
        asx_ref_spec = spec.get("asx")
        asx_res_num = int(asx_ref_spec[1]) if (asx_ref_spec and str(asx_ref_spec[0]) == tag_chain) else None
        if asx_res_num is not None:
            chain_b_core_bb_idx = np.array([
                a.index for a in modeller.topology.atoms()
                if a.residue.chain.id == tag_chain
                and a.residue.name not in ("HOH", "NA", "CL")
                and a.name in ("N", "CA", "C")
                and abs(int(a.residue.id) - asx_res_num) <= 4
            ], dtype=int)
        else:
            chain_b_core_bb_idx = chain_b_bb_idx.copy()
        chain_a_heavy_idx = np.array([
            a.index for a in modeller.topology.atoms()
            if a.residue.chain.id == catcher_chain and a.residue.name not in ("HOH", "NA", "CL")
            and a.element is not None and a.element.symbol != "H"
        ], dtype=int)
        chain_b_heavy_idx = np.array([
            a.index for a in modeller.topology.atoms()
            if a.residue.chain.id == tag_chain and a.residue.name not in ("HOH", "NA", "CL")
            and a.element is not None and a.element.symbol != "H"
        ], dtype=int)
        pos_min_A = np.array(st_min.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
        ref_a_bb_A = pos_min_A[chain_a_bb_idx]
        ref_b_bb_A = pos_min_A[chain_b_bb_idx]
        ref_b_core_bb_A = pos_min_A[chain_b_core_bb_idx]
        if spec["mode"] == "b1_holo_neut" and len(chain_b_ca_idx) > 0:
            catcher_res_bb = [
                {a.name: a.index for a in res.atoms() if a.name in ("N", "CA", "C", "O")}
                for res in modeller.topology.residues()
                if res.chain.id == catcher_chain and res.name not in ("HOH", "NA", "CL")
            ]
            chain_a_fitcore_ca_idx, fitcore_method = select_folded_core_ca_indices(catcher_res_bb, pos_min_A)
            ref_a_fitcore_ca_A = pos_min_A[chain_a_fitcore_ca_idx]
            ref_b_ca_A = pos_min_A[chain_b_ca_idx]
        assert len(chain_a_bb_idx) > 0 and len(chain_b_bb_idx) > 0, "b1_holo requires both Chain A and Chain B"
    if is_free_tag:
        tag_res_atoms = [
            {a.name: a.index for a in res.atoms()}
            for res in modeller.topology.residues()
            if res.name not in ("HOH", "NA", "CL")
        ]
        bb4_idx = np.array([
            a.index for a in modeller.topology.atoms()
            if a.residue.name not in ("HOH", "NA", "CL") and a.name in ("N", "CA", "C", "O")
        ], dtype=int)
        assert tmpl_bb4_A_by_pos is not None and len(bb4_idx) == len(tmpl_bb4_A_by_pos)

    n_atoms = modeller.topology.getNumAtoms()
    n_massive = sum(1 for i in range(n_atoms) if system.getParticleMass(i).value_in_unit(unit.dalton) > 0.0)
    dof = 3 * n_massive - system.getNumConstraints() - 3

    if eq_preset == "fast233k" and not dry_test:
        nvt_ps = 100.0
        npt_eq_ps = 200.0
        eq_nvt_dt_fs = min(1.0, eq_step_fs) if eq_dt_fs is not None else 1.0
        eq_npt_dt_fs = min(1.5, eq_step_fs) if eq_dt_fs is not None else 1.5
    else:
        nvt_ps = 10.0 if dry_test else 200.0
        npt_eq_ps = 10.0 if dry_test else 800.0
        eq_nvt_dt_fs = eq_step_fs
        eq_npt_dt_fs = eq_step_fs

    step_fn = _fast_step if direct_step else (lambda s, n: s.step(n))

    def _run_equilibration(cur_nvt_dt_fs: float, cur_npt_dt_fs: float, seed_offset: int = 0) -> tuple[int, int]:
        nvt_st = 10 if (dry_test and dry_steps is not None) else int(round((nvt_ps * 1000.0) / cur_nvt_dt_fs))
        npt_st = 10 if (dry_test and dry_steps is not None) else int(round((npt_eq_ps * 1000.0) / cur_npt_dt_fs))
        barostat.setFrequency(0)
        sim.context.setParameter("k_bb", 5.0 * 4.184 * 100.0)
        integrator.setTemperature(100.0 * unit.kelvin)
        integrator.setStepSize(cur_nvt_dt_fs * unit.femtoseconds)
        sim.context.setVelocitiesToTemperature(100.0 * unit.kelvin, vel_seed + seed_offset)
        n_ramp = 10
        for r_i in range(1, n_ramp + 1):
            t_cur = 100.0 + ((target_temp_K - 100.0) * r_i / n_ramp)
            integrator.setTemperature(t_cur * unit.kelvin)
            step_fn(sim, max(1, nvt_st // n_ramp))

        if cur_npt_dt_fs != cur_nvt_dt_fs:
            integrator.setStepSize(cur_npt_dt_fs * unit.femtoseconds)
        barostat.setFrequency(25)
        for k_kcal, frac in [(5.0, 0.25), (1.0, 0.50), (0.0, 0.25)]:
            sim.context.setParameter("k_bb", k_kcal * 4.184 * 100.0)
            step_fn(sim, max(1, int(round(npt_st * frac))))

        st_eq = sim.context.getState(getEnergy=True)
        pe_eq = st_eq.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        ke_eq = st_eq.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole)
        if not (math.isfinite(pe_eq) and math.isfinite(ke_eq)):
            raise openmm.OpenMMException(f"Particle coordinate is NaN/Inf after equilibration (pe={pe_eq}, ke={ke_eq})")
        return nvt_st, npt_st

    t_eq0 = time.time()
    eq_nan_retried = False
    try:
        nvt_steps, npt_eq_steps = _run_equilibration(eq_nvt_dt_fs, eq_npt_dt_fs, seed_offset=0)
    except Exception as eq_exc:
        eq_msg = str(eq_exc)
        is_nan_eq = ("Particle coordinate is NaN" in eq_msg) or ("NaN/Inf" in eq_msg) or ("nan" in eq_msg.lower())
        if is_nan_eq and (eq_nvt_dt_fs > 0.5 or eq_npt_dt_fs > 0.5):
            print(
                f"[EQ_NAN_RETRY eq_dt=0.5fs] {run_tag}: {eq_exc} — resetting to minimized state and retrying eq at 0.5 fs",
                flush=True,
            )
            eq_nan_retried = True
            eq_nvt_dt_fs = min(0.5, eq_nvt_dt_fs)
            eq_npt_dt_fs = 0.5
            barostat.setFrequency(0)
            integrator.setTemperature(100.0 * unit.kelvin)
            integrator.setStepSize(eq_nvt_dt_fs * unit.femtoseconds)
            sim.context.reinitialize(preserveState=False)
            sim.context.setPeriodicBoxVectors(
                openmm.Vec3(float(init_bv_mat_nm[0, 0]), float(init_bv_mat_nm[0, 1]), float(init_bv_mat_nm[0, 2])) * unit.nanometer,
                openmm.Vec3(float(init_bv_mat_nm[1, 0]), float(init_bv_mat_nm[1, 1]), float(init_bv_mat_nm[1, 2])) * unit.nanometer,
                openmm.Vec3(float(init_bv_mat_nm[2, 0]), float(init_bv_mat_nm[2, 1]), float(init_bv_mat_nm[2, 2])) * unit.nanometer,
            )
            sim.context.setPositions(pos_min_nm * unit.nanometer)
            sim.context.applyConstraints(1e-6)
            sim.context.computeVirtualSites()
            nvt_steps, npt_eq_steps = _run_equilibration(eq_nvt_dt_fs, eq_npt_dt_fs, seed_offset=17)
        else:
            raise

    if direct_step:
        system.removeForce(bb_force_idx)
        sim.context.reinitialize(preserveState=True)

    if prod_dt_fs != eq_npt_dt_fs:
        integrator.setStepSize(prod_dt_fs * unit.femtoseconds)
    eq_wall_sec = time.time() - t_eq0

    prod_steps = int(dry_steps) if (dry_test and dry_steps is not None) else int(round((target_ns * 1e6) / prod_dt_fs))
    save_ps = 2.0 if dry_test else 50.0
    if dry_test and dry_steps is not None:
        report_interval = max(1, prod_steps // 20) if prod_steps >= 200 else max(1, min(prod_steps, 5))
    else:
        report_interval = max(1, int(round((save_ps * 1000.0) / prod_dt_fs)))
    chk_interval = max(report_interval, int(round(1e6 / prod_dt_fs)))

    dcd_path = sys_dir / f"{run_tag}.dcd"
    state_csv = sys_dir / f"{run_tag}_state.csv"
    chk_path = sys_dir / f"{run_tag}.chk"
    metrics_tsv = sys_dir / f"{run_tag}_metrics.tsv"
    final_pdb = sys_dir / f"{run_tag}_final.pdb"

    sim.reporters.append(app.DCDReporter(str(dcd_path), report_interval))
    sim.reporters.append(
        app.StateDataReporter(
            str(state_csv), report_interval, step=True, time=True,
            potentialEnergy=True, temperature=True, density=True, volume=True, speed=True,
        )
    )
    sim.reporters.append(app.CheckpointReporter(str(chk_path), chk_interval))

    cols = [
        "step", "time_ps", "pe_kj_mol", "temp_K", "density_g_cm3",
        "d_nz_cg_A", "d_cg_od1_A", "d_cg_xleave_A", "chiral_omega_deg", "burgi_dunitz_deg",
        "d_glu_lys_A", "d_glu_leave_A", "d_glu_asx_cg_A", "d_glu_ncap_A", "glu_chi3_deg",
        "n_hb_od1_prot", "n_hb_od1_triad", "n_hb_od1_water", "n_hb_glu_spectator",
        "p_shuttle", "p_dual_reach", "p_apo_bridging_water",
        "d_oxyanion_od1_A", "d_oxyanion_od2_A", "p_oxyanion_hb_3p2", "p_oxyanion_hb_3p5", "p_glu_near_leave_3p5",
        "waters_4A_nz", "waters_4A_od1", "leave_clearance_A", "core_rmsd_A", "rg_ca_A",
    ]
    if is_free_tag:
        cols += [
            "tmpl_bb_rmsd_A", "d_nc_A", "d_ca_nc_A", "dssp_e_count", "dssp_e_frac",
            "ks_intra_bb_hbs", "core_pair_hbs", "core_pairs_intact",
        ] + [
            f"hb_{r1}_{r2}_{suf}"
            for r1, r2 in hb_pairs_1based
            for suf in ("no", "on", "any")
        ]
    if is_holo_std:
        cols += [
            "catcher_core_rmsd_A", "tag_aligned_rmsd_A", "tag_core_rmsd_A", "tag_internal_rmsd_A",
            "d_com_tag_catcher_A", "n_inter_heavy_contacts_4p5A",
        ]
    metrics_tsv.write_text("\t".join(cols) + "\n")

    total_mass_amu = sum(
        system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n_atoms)
    )
    amu_to_g = 1.66053906660e-24

    t0 = time.time()
    hist: list[dict[str, float]] = []
    triad_heavy_traj: list[np.ndarray] = []
    fitcore_b_rmsds: list[float] = []
    step = 0
    while step < prod_steps:
        chunk = min(report_interval, prod_steps - step)
        step_fn(sim, chunk)
        step += chunk

        st = sim.context.getState(getEnergy=True, getPositions=True)
        pe = st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        ke = st.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole)
        temp_k = (2.0 * ke) / (dof * 8.314462618e-3)
        assert math.isfinite(pe) and math.isfinite(temp_k), f"NaN/Inf at step {step}"

        bv = st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
        vol_nm3 = float(np.linalg.det(bv))
        density = (total_mass_amu * amu_to_g) / (vol_nm3 * 1e-21)

        pos_A = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
        box_nm = np.asarray(bv, dtype=float)
        m = compute_frame_metrics(
            pos_A, box_nm, triad, water_o_idx, water_h1_idx, water_h2_idx,
            prot_donors, triad_donors, non_triad_bb_n_idx,
            non_triad_heavy, bb_core_idx, ca_idx, ref_core_A, spec["variant"],
            force_no_catalysis=force_no_catalysis,
        )
        if is_free_tag:
            m.update(
                compute_free_tag_metrics(
                    pos_A, tag_res_atoms, bb4_idx, tmpl_bb4_A_by_pos, hb_pairs_1based
                )
            )
        if is_holo_std:
            h_met = compute_holo_retention_metrics(
                pos_A, box_nm, chain_a_bb_idx, chain_b_bb_idx,
                ref_a_bb_A, ref_b_bb_A, chain_a_heavy_idx, chain_b_heavy_idx,
            )
            if len(chain_b_core_bb_idx) > 0:
                p_al_tc = pos_A[chain_a_bb_idx]
                p_mean_tc = p_al_tc.mean(axis=0)
                q_mean_tc = ref_a_bb_A.mean(axis=0)
                u_tc, _, vt_tc = np.linalg.svd((p_al_tc - p_mean_tc).T @ (ref_a_bb_A - q_mean_tc))
                rot_tc = vt_tc.T @ u_tc.T
                if np.linalg.det(rot_tc) < 0:
                    vt_tc[-1, :] *= -1
                    rot_tc = vt_tc.T @ u_tc.T
                box_A_tc = box_nm * 10.0
                inv_box_A_tc = np.linalg.inv(box_A_tc)
                bc_rel = min_image_triclinic(pos_A[chain_b_core_bb_idx] - p_mean_tc, box_A_tc, inv_box_A_tc)
                bc_al = bc_rel @ rot_tc.T + q_mean_tc
                h_met["tag_core_rmsd_A"] = float(np.sqrt(np.mean(np.sum((bc_al - ref_b_core_bb_A) ** 2, axis=1))))
            else:
                h_met["tag_core_rmsd_A"] = float("nan")
            m.update(h_met)
            if spec["mode"] == "b1_holo_neut" and len(triad_heavy_idx) > 0:
                p_al = pos_A[chain_a_bb_idx]
                p_mean = p_al.mean(axis=0)
                q_mean = ref_a_bb_A.mean(axis=0)
                u_k, _, vt_k = np.linalg.svd((p_al - p_mean).T @ (ref_a_bb_A - q_mean))
                rot_k = vt_k.T @ u_k.T
                if np.linalg.det(rot_k) < 0:
                    vt_k[-1, :] *= -1
                    rot_k = vt_k.T @ u_k.T
                box_A_k = box_nm * 10.0
                inv_box_A_k = np.linalg.inv(box_A_k)
                th_rel = min_image_triclinic(pos_A[triad_heavy_idx] - p_mean, box_A_k, inv_box_A_k)
                triad_heavy_traj.append(th_rel @ rot_k.T + q_mean)
            if spec["mode"] == "b1_holo_neut" and len(chain_a_fitcore_ca_idx) > 0 and len(chain_b_ca_idx) > 0:
                fitcore_b_rmsds.append(
                    compute_fitcore_b_rmsd_A(
                        pos_A, box_nm * 10.0, chain_a_fitcore_ca_idx, chain_b_ca_idx,
                        ref_a_fitcore_ca_A, ref_b_ca_A,
                    )
                )
        m["pe_kj_mol"] = pe
        m["temp_K"] = temp_k
        m["density_g_cm3"] = density
        hist.append(m)

        time_ps = step * prod_dt_fs / 1000.0
        with open(metrics_tsv, "a") as mf:
            mf.write(_format_metrics_row(step, time_ps, pe, temp_k, density, cols, m))

    elapsed = time.time() - t0
    st_fin = sim.context.getState(getPositions=True, enforcePeriodicBox=True)
    fin_bv_nm = st_fin.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer)
    fin_pos_nm = np.array(st_fin.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=float)
    fin_pos_reimaged_nm = reimage_solute_chains_nm(fin_pos_nm, fin_bv_nm, solute_chain_heavy_groups)
    min_img_dist_end_nm = compute_min_periodic_image_dist_nm(fin_pos_reimaged_nm[solute_heavy_idx], fin_bv_nm)
    min_img_t0_ok = math.isfinite(min_img_dist_t0_nm) and (min_img_dist_t0_nm >= t0_gate_nm)
    min_img_end_ok = math.isfinite(min_img_dist_end_nm) and (min_img_dist_end_nm >= end_gate_nm)
    min_img_gate_pass = bool(min_img_t0_ok and min_img_end_ok)
    box_violation_msg = None if min_img_gate_pass else (
        f"BOX_VIOLATION: min_img_t0={min_img_dist_t0_nm:.3f} nm (gate>={t0_gate_nm:.1f}), "
        f"min_img_end={min_img_dist_end_nm:.3f} nm (gate>={end_gate_nm:.1f})"
    )
    if is_ti:
        nz_atom = next(a for a in modeller.topology.atoms() if a.index == triad["lys"]["NZ"])
        cg_atom = next(a for a in modeller.topology.atoms() if a.index == triad["asx"]["CG"])
        modeller.topology.addBond(nz_atom, cg_atom)
    with open(final_pdb, "w") as pf:
        app.PDBFile.writeFile(modeller.topology, st_fin.getPositions(), pf, keepIds=True)

    temps = _to_float_array([h.get("temp_K") for h in hist])
    dens = _to_float_array([h.get("density_g_cm3") for h in hist])
    rmsds = _to_float_array([h.get("core_rmsd_A") for h in hist])
    rg_cas = _to_float_array([h.get("rg_ca_A") for h in hist])
    d_nz_cg = _to_float_array([h.get("d_nz_cg_A") for h in hist])
    d_cg_od1 = _to_float_array([h.get("d_cg_od1_A") for h in hist])
    omegas = _to_float_array([h.get("chiral_omega_deg") for h in hist])
    bd_degs = _to_float_array([h.get("burgi_dunitz_deg") for h in hist])
    hb_od1_prot = _to_float_array([h.get("n_hb_od1_prot") for h in hist])
    hb_od1_triad = _to_float_array([h.get("n_hb_od1_triad") for h in hist])
    hb_od1_water = _to_float_array([h.get("n_hb_od1_water") for h in hist])
    hb_glu_spec = _to_float_array([h.get("n_hb_glu_spectator") for h in hist])
    chi3_rad = np.radians(_to_float_array([h.get("glu_chi3_deg") for h in hist]))
    valid_chi3 = chi3_rad[np.isfinite(chi3_rad)]
    if len(valid_chi3) > 0:
        r_bar = float(np.abs(np.mean(np.exp(1j * valid_chi3))))
        r_bar = min(max(r_bar, 1e-12), 1.0)
        chi3_circ_std_rad = float(math.sqrt(-2.0 * math.log(r_bar)))
        chi3_circ_std_deg = float(math.degrees(chi3_circ_std_rad))
    else:
        chi3_circ_std_rad = float("nan")
        chi3_circ_std_deg = float("nan")

    d_glu_lys_arr = _to_float_array([h.get("d_glu_lys_A") for h in hist])
    d_glu_leave_arr = _to_float_array([h.get("d_glu_leave_A") for h in hist])
    d_glu_ncap_arr = _to_float_array([h.get("d_glu_ncap_A") for h in hist])

    n_toggle = 0
    last_state = None
    for dl, dx in zip(d_glu_lys_arr, d_glu_leave_arr):
        if math.isnan(dl) or math.isnan(dx):
            continue
        cur_state = "lys" if (dl <= 3.3 and dx > 3.3) else ("leave" if (dx <= 3.3 and dl > 3.3) else None)
        if cur_state is not None:
            if last_state is not None and cur_state != last_state:
                n_toggle += 1
            last_state = cur_state

    mid_idx = max(0, len(rmsds) // 2)
    last_half_core_rmsd = _safe_agg(rmsds[mid_idx:], np.mean, 3) if len(rmsds) else None
    summary: dict[str, Any] = {
        "system": sys_name,
        "run_tag": run_tag,
        "replicate": int(replicate),
        "vel_seed": int(vel_seed),
        "ti_mode_status": ti_mode_status,
        "glu_res_name": triad.get("glu_res_name"),
        "d_nz_cg_t0_A": round(d_nz_cg_t0, 3) if d_nz_cg_t0 is not None else None,
        "variant": spec["variant"],
        "ho_sigma_nm": ho_sig_val,
        "ho_eps_kj": ho_eps_val,
        "force_field": ff_label,
        "target_temp_K": target_temp_K,
        "n_atoms": n_atoms,
        "n_waters": len(water_o_idx),
        "e_min_kj_mol": round(e_min, 2),
        "mean_pe_kj_mol": _safe_agg([h.get("pe_kj_mol") for h in hist], np.mean, 2),
        "mean_temp_K": _safe_agg(temps, np.mean, 2),
        "mean_tail_temp_K": _safe_agg(temps[-max(1, len(temps)//2):], np.mean, 2),
        "mean_density_g_cm3": _safe_agg(dens, np.mean, 4),
        "mean_core_rmsd_A": _safe_agg(rmsds, np.mean, 3),
        "last_half_core_rmsd_A": last_half_core_rmsd,
        "max_core_rmsd_A": _safe_agg(rmsds, np.max, 3),
        "mean_rg_ca_A": _safe_agg(rg_cas, np.mean, 3),
        "mean_n_hb_glu_spectator": _safe_agg(hb_glu_spec, np.mean, 3),
        "chi3_circ_std_rad": round(chi3_circ_std_rad, 4) if math.isfinite(chi3_circ_std_rad) else None,
        "chi3_circ_std_deg": round(chi3_circ_std_deg, 2) if math.isfinite(chi3_circ_std_deg) else None,
        "mean_d_glu_lys_A": _safe_agg(d_glu_lys_arr, np.mean, 3),
        "mean_d_glu_leave_A": _safe_agg(d_glu_leave_arr, np.mean, 3),
        "mean_d_glu_ncap_A": _safe_agg(d_glu_ncap_arr, np.mean, 3),
        "p_glu_ncap_lt3p5": round(float(np.mean(d_glu_ncap_arr[np.isfinite(d_glu_ncap_arr)] < 3.5)), 4) if np.any(np.isfinite(d_glu_ncap_arr)) else None,
        "duration_ns": target_ns,
        "box_shape": box_shape,
        "sphere_diam_nm": round(sphere_diam_nm, 3) if sphere_diam_nm is not None else None,
        "box_width_nm": round(box_width_nm, 3) if box_width_nm is not None else None,
        "box_vol_t0_nm3": round(float(np.linalg.det(init_bv_mat_nm)), 2),
        "box_vol_end_nm3": round(float(np.linalg.det(fin_bv_nm)), 2),
        "min_img_dist_t0_nm": round(min_img_dist_t0_nm, 3),
        "min_img_dist_end_nm": round(min_img_dist_end_nm, 3),
        "min_img_t0_gate_nm": t0_gate_nm,
        "min_img_end_gate_nm": end_gate_nm,
        "min_img_gate_pass": min_img_gate_pass,
        "box_violation": box_violation_msg,
        "hmr_amu": float(hmr_mass.value_in_unit(unit.amu)) if hmr_mass is not None else None,
        "eq_preset": eq_preset,
        "eq_nvt_steps": int(nvt_steps),
        "eq_npt_steps": int(npt_eq_steps),
        "eq_wall_sec": round(eq_wall_sec, 2),
        "direct_step": bool(direct_step),
        "eq_dt_fs": eq_npt_dt_fs,
        "eq_nvt_dt_fs": eq_nvt_dt_fs,
        "eq_nan_retried": eq_nan_retried,
        "dt_fs": prod_dt_fs,
        "wall_sec": round(elapsed, 2),
        "total_wall_sec": round(eq_wall_sec + elapsed, 2),
        "ns_per_day_est": round((target_ns / max(elapsed, 1e-3)) * 86400.0, 1),
        "precond": precond_info,
        "patch": patch_info,
        "final_pdb": str(final_pdb),
    }

    if spec["mode"] == "b1_apo":
        fs_tel: dict[str, Any]
        try:
            fs_tel = compute_apo_freesasa_telemetry(solv_pdb, dcd_path)
            if fs_tel.get("freesasa_status") == "OK":
                fs_json_path = sys_dir / f"{run_tag}_freesasa.json"
                fs_json_path.write_text(json.dumps(fs_tel, indent=2) + "\n")
            else:
                print(
                    f"[WARN] in-worker FreeSASA ({fs_tel.get('freesasa_status')}) for {run_tag}: {fs_tel.get('freesasa_warning')}",
                    file=sys.stderr,
                    flush=True,
                )
        except Exception as fs_exc:
            fs_warn = f"{type(fs_exc).__name__}: {fs_exc}"
            print(f"[WARN] in-worker FreeSASA ERROR for {run_tag}: {fs_warn}", file=sys.stderr, flush=True)
            fs_tel = {
                "freesasa_status": "ERROR",
                "freesasa_warning": fs_warn,
                "freesasa_pdb_source": solv_pdb.name,
                "n_frames_total": None,
                "n_frames_eval": None,
                "dyn_hyd_sasa_per_res_A2": None,
                "dyn_max_hyd_patch_A2": None,
                "last_half_hyd_sasa_per_res_A2": None,
                "last_half_max_hyd_patch_A2": None,
                "last_half_hyd_patch_A2": None,
            }
        summary.update({
            "n_protein_chains_simulated": int(len(protein_chains_simulated)),
            "protein_chains_simulated": list(protein_chains_simulated),
            "apo_monomer_verified": bool(len(protein_chains_simulated) == 1),
            "apo_chains_stripped": list(apo_stripped_chains),
            "p_apo_bridging_water": None,
            "mean_d_glu_asx_cg_A": _safe_agg([h.get("d_glu_asx_cg_A") for h in hist], np.mean, 3) if triad.get("asx") else None,
            "mean_n_hb_od1_water": _safe_agg(hb_od1_water, np.mean, 3) if triad.get("asx") else None,
            "dyn_hyd_sasa_per_res_A2": fs_tel.get("dyn_hyd_sasa_per_res_A2"),
            "dyn_max_hyd_patch_A2": fs_tel.get("dyn_max_hyd_patch_A2"),
            "last_half_hyd_sasa_per_res_A2": fs_tel.get("last_half_hyd_sasa_per_res_A2"),
            "last_half_max_hyd_patch_A2": fs_tel.get("last_half_max_hyd_patch_A2"),
            "last_half_hyd_patch_A2": fs_tel.get("last_half_hyd_patch_A2"),
            "freesasa_pdb_source": fs_tel.get("freesasa_pdb_source"),
            "freesasa_n_frames_total": fs_tel.get("n_frames_total"),
            "freesasa_n_frames_eval": fs_tel.get("n_frames_eval"),
            "freesasa_status": fs_tel.get("freesasa_status"),
            "freesasa_warning": fs_tel.get("freesasa_warning"),
        })

    if is_free_tag:
        tmpl_rmsds = _to_float_array([h.get("tmpl_bb_rmsd_A") for h in hist])
        d_ncs = _to_float_array([h.get("d_nc_A") for h in hist])
        d_ca_ncs = _to_float_array([h.get("d_ca_nc_A") for h in hist])
        dssp_e_fracs = _to_float_array([h.get("dssp_e_frac") for h in hist])
        ks_hbs = _to_float_array([h.get("ks_intra_bb_hbs") for h in hist])
        core_hbs = _to_float_array([h.get("core_pair_hbs") for h in hist])
        core_pairs = _to_float_array([h.get("core_pairs_intact") for h in hist])
        pair_persistence = {}
        for r1, r2 in hb_pairs_1based:
            pair_persistence[f"{r1}-{r2}"] = {
                "p_N_to_O": _safe_agg([h.get(f"hb_{r1}_{r2}_no") for h in hist], np.mean, 4),
                "p_O_to_N": _safe_agg([h.get(f"hb_{r1}_{r2}_on") for h in hist], np.mean, 4),
                "p_any": _safe_agg([h.get(f"hb_{r1}_{r2}_any") for h in hist], np.mean, 4),
            }
        fin_d_ncs = d_ncs[np.isfinite(d_ncs)]
        summary.update({
            "mean_tmpl_bb_rmsd_A": _safe_agg(tmpl_rmsds, np.mean, 3),
            "max_tmpl_bb_rmsd_A": _safe_agg(tmpl_rmsds, np.max, 3),
            "final_tmpl_bb_rmsd_A": round(float(tmpl_rmsds[-1]), 3) if (len(tmpl_rmsds) and math.isfinite(tmpl_rmsds[-1])) else None,
            "mean_d_nc_A": _safe_agg(d_ncs, np.mean, 3),
            "final_d_nc_A": round(float(d_ncs[-1]), 3) if (len(d_ncs) and math.isfinite(d_ncs[-1])) else None,
            "p_d_nc_lt6p0": round(float(np.mean(fin_d_ncs < 6.0)), 4) if len(fin_d_ncs) else None,
            "mean_d_ca_nc_A": _safe_agg(d_ca_ncs, np.mean, 3),
            "mean_dssp_e_frac": _safe_agg(dssp_e_fracs, np.mean, 4),
            "final_dssp_e_frac": round(float(dssp_e_fracs[-1]), 4) if (len(dssp_e_fracs) and math.isfinite(dssp_e_fracs[-1])) else None,
            "mean_ks_intra_bb_hbs": _safe_agg(ks_hbs, np.mean, 3),
            "mean_core_pair_hbs": _safe_agg(core_hbs, np.mean, 3),
            "mean_core_pairs_intact": _safe_agg(core_pairs, np.mean, 3),
            "core_hb_persistence": pair_persistence,
        })

    if is_holo_std:
        tag_al_rmsds = _to_float_array([h.get("tag_aligned_rmsd_A") for h in hist])
        tag_core_rmsds = _to_float_array([h.get("tag_core_rmsd_A") for h in hist])
        tag_int_rmsds = _to_float_array([h.get("tag_internal_rmsd_A") for h in hist])
        c_rmsds = _to_float_array([h.get("catcher_core_rmsd_A") for h in hist])
        d_coms = _to_float_array([h.get("d_com_tag_catcher_A") for h in hist])
        n_conts = _to_float_array([h.get("n_inter_heavy_contacts_4p5A") for h in hist])
        mid_t = max(0, len(tag_al_rmsds) // 2)
        d_nz_cg_mean_val = _safe_agg(d_nz_cg, np.mean, 4)
        d_nz_cg_rank_val = d_nz_cg_mean_val if d_nz_cg_mean_val is not None else 99.0
        fin_tag_al = tag_al_rmsds[np.isfinite(tag_al_rmsds)]
        summary.update({
            "mean_catcher_core_rmsd_A": _safe_agg(c_rmsds, np.mean, 3),
            "mean_tag_aligned_rmsd_A": _safe_agg(tag_al_rmsds, np.mean, 3),
            "tag_rmsd_last5ns_A": _safe_agg(tag_al_rmsds[mid_t:], np.mean, 3) if len(tag_al_rmsds) else None,
            "tag_core_rmsd_A": _safe_agg(tag_core_rmsds, np.mean, 3),
            "final_tag_aligned_rmsd_A": round(float(tag_al_rmsds[-1]), 3) if (len(tag_al_rmsds) and math.isfinite(tag_al_rmsds[-1])) else None,
            "p_tag_retained_lt4A": round(float(np.mean(fin_tag_al < 4.0)), 4) if len(fin_tag_al) else None,
            "mean_tag_internal_rmsd_A": _safe_agg(tag_int_rmsds, np.mean, 3),
            "mean_d_com_tag_catcher_A": _safe_agg(d_coms, np.mean, 3),
            "mean_n_inter_heavy_contacts_4p5A": _safe_agg(n_conts, np.mean, 2),
            "d_nz_cg_mean_A": d_nz_cg_mean_val,
            "d_nz_cg_rank_A": d_nz_cg_rank_val,
            "mean_p_shuttle": 0.0 if force_no_catalysis else _safe_agg([h.get("p_shuttle") for h in hist], np.mean, 3),
            "mean_p_dual_reach": 0.0 if force_no_catalysis else _safe_agg([h.get("p_dual_reach") for h in hist], np.mean, 4),
            "mean_waters_4A_nz": _safe_agg([h.get("waters_4A_nz") for h in hist], np.mean, 3),
        })

    if spec["mode"] in ("b1_mc", "b1_holo_neut"):
        finite_mc_nz = d_nz_cg[np.isfinite(d_nz_cg)]
        finite_mc_bd = bd_degs[np.isfinite(bd_degs)]
        valid_mc = np.isfinite(d_nz_cg) & np.isfinite(bd_degs)
        p_mc_approach = float(np.mean((d_nz_cg[valid_mc] <= 3.6) & (bd_degs[valid_mc] >= 90.0) & (bd_degs[valid_mc] <= 125.0))) if np.any(valid_mc) else 0.0
        triad_rmsf_val = None
        if triad_heavy_traj:
            th_arr = np.asarray(triad_heavy_traj, dtype=float)
            th_mean = th_arr.mean(axis=0, keepdims=True)
            triad_rmsf_val = round(float(np.mean(np.sqrt(np.mean(np.sum((th_arr - th_mean) ** 2, axis=-1), axis=0)))), 4)
        def _finite_mean(vals: Any, digits: int = 3) -> float | None:
            return _safe_agg(vals, np.mean, digits)

        summary.update({
            "d_nz_cg_mean_A": _finite_mean(d_nz_cg, 4),
            "burgi_dunitz_mean_deg": _finite_mean(bd_degs, 2),
            "p_mc_approach": round(p_mc_approach, 4),
            "mean_n_hb_od1_prot": _finite_mean(hb_od1_prot, 3),
            "mean_n_hb_od1_triad": _finite_mean(hb_od1_triad, 3),
            "mean_n_hb_od1_water": _finite_mean(hb_od1_water, 3),
            "mean_p_shuttle": _finite_mean([h.get("p_shuttle") for h in hist], 3),
            "mean_p_dual_reach": _finite_mean([h.get("p_dual_reach") for h in hist], 3),
            "mean_waters_4A_nz": _finite_mean([h.get("waters_4A_nz") for h in hist], 3),
            "frac_dir_he2_od2": _finite_mean([h.get("p_dir_he2_od2") for h in hist], 4),
            "triad_heavy_rmsf_A": triad_rmsf_val,
        })
        if spec["mode"] == "b1_holo_neut":
            tag_al_arr = _to_float_array([h.get("tag_aligned_rmsd_A") for h in hist])
            fin_tag_al_b1 = tag_al_arr[np.isfinite(tag_al_arr)]
            is_kn = (
                str(spec.get("chemistry", "")).lower() in ("lys-asn", "kn")
                or "ASN" in str(spec.get("variant", "")).upper()
                or triad.get("asx_res_name") == "ASN"
            )
            glu_ok = str(summary.get("glu_res_name") or "").upper() in ("GLU", "GLH", "ASP", "ASH")
            p_ret_v = float(np.mean(fin_tag_al_b1 < 4.0)) if len(fin_tag_al_b1) else 0.0
            tag_r_v = float(np.mean(fin_tag_al_b1)) if len(fin_tag_al_b1) else float("nan")
            mid_t = max(0, len(tag_al_arr) // 2)
            fin_tag_al_lh = tag_al_arr[mid_t:][np.isfinite(tag_al_arr[mid_t:])]
            tag_r_last5 = float(np.mean(fin_tag_al_lh)) if len(fin_tag_al_lh) else float("nan")
            if not is_kn:
                summary["mean_d_glu_asp_o_min_A"] = _finite_mean([h.get("d_glu_asp_o_min_A") for h in hist], 3)
                summary["mean_n_hb_asp_triad"] = _finite_mean([h.get("n_hb_asp_triad") for h in hist], 3)
                summary["mean_n_hb_asp_prot"] = _finite_mean([h.get("n_hb_asp_prot") for h in hist], 3)
                summary["frac_dir_he2_asp_o"] = _finite_mean([h.get("p_dir_he2_asp_o") for h in hist], 4)
            d_glu_lys_v = summary.get("mean_d_glu_lys_A")
            use_asp_flip_sym = (
                (not is_kn)
                and (d_glu_lys_v is not None)
                and math.isfinite(float(d_glu_lys_v))
                and (float(d_glu_lys_v) <= 3.60)
            )
            summary["b1_asp_flip_sym_applied"] = bool(use_asp_flip_sym)
            # Compute v3.1 core-aligned retention + pivot-guard telemetry BEFORE gating
            mid_dnz = max(0, len(d_nz_cg) // 2)
            fin_dnz_lh = d_nz_cg[mid_dnz:][np.isfinite(d_nz_cg[mid_dnz:])]
            p_dnz_full = round(float(np.mean(finite_mc_nz < 4.5)), 4) if len(finite_mc_nz) else None
            p_dnz_lh = round(float(np.mean(fin_dnz_lh < 4.5)), 4) if len(fin_dnz_lh) else None
            if fitcore_b_rmsds:
                fc_arr = np.asarray(fitcore_b_rmsds, dtype=float)
                mid_fc = max(0, len(fc_arr) // 2)
                fc_mean = round(float(np.mean(fc_arr)), 3)
                fc_final = round(float(fc_arr[-1]), 3)
                fc_lh = round(float(np.mean(fc_arr[mid_fc:])), 3)
            else:
                fc_mean = None
                fc_final = None
                fc_lh = None

            b1_ev = eval_stage2a_b1_holo_neut_v3(
                chemistry="KN" if is_kn else "KD",
                glu_ok=glu_ok,
                min_img_gate_pass=bool(min_img_gate_pass),
                p_tag_retained_lt4A=p_ret_v,
                mean_tag_aligned_rmsd_A=tag_r_v,
                b1_tag_int_mean=summary.get("mean_tag_internal_rmsd_A"),
                d_nz_cg_mean_A=summary.get("d_nz_cg_mean_A"),
                wat4=summary.get("mean_waters_4A_nz"),
                d_glu_leave=(summary.get("mean_d_glu_asp_o_min_A") if use_asp_flip_sym else summary.get("mean_d_glu_leave_A")),
                hb_tri=(summary.get("mean_n_hb_asp_triad") if use_asp_flip_sym else summary.get("mean_n_hb_od1_triad")),
                hb_prot=(summary.get("mean_n_hb_asp_prot") if use_asp_flip_sym else summary.get("mean_n_hb_od1_prot")),
                dir_he2_od2=(summary.get("frac_dir_he2_asp_o") if use_asp_flip_sym else summary.get("frac_dir_he2_od2")),
                d_glu_lys=d_glu_lys_v,
                b1_p_dnz_lt4p5=p_dnz_full,
                b1_fitcore_b_rmsd_A=fc_mean,
            )
            summary["b1_holo_neut_gate_pass"] = bool(b1_ev["pass"])
            summary["b1_holo_neut_primary_ok"] = bool(b1_ev["primary_ok"])
            summary["b1_holo_neut_bridge_ok"] = bool(b1_ev["bridge_ok"])
            summary["b1_holo_neut_fitcore_ok"] = bool(b1_ev.get("fitcore_ok", True))
            summary["b1_holo_neut_retention_ok"] = bool(b1_ev.get("retention_ok", True))
            summary["fold_kill_1rep"] = bool(
                is_fold_kill_1rep(
                    p_tag_retained_lt4A=p_ret_v,
                    tag_rmsd_last5ns=tag_r_last5,
                    wat4=summary.get("mean_waters_4A_nz"),
                    b1_p_dnz_lt4p5=p_dnz_full,
                    b1_fitcore_b_rmsd_A=fc_mean,
                )
            )
            # Legacy + v3.1 telemetry fields preserved on summary
            summary.update({
                "b1_p_dnz_lt4p5": p_dnz_full,
                "b1_p_dnz_lt4p5_last_half": p_dnz_lh,
                "b1_fitcore_b_rmsd_A": fc_mean,
                "b1_fitcore_b_rmsd_final_A": fc_final,
                "b1_fitcore_b_rmsd_last_half_A": fc_lh,
                "b1_fitcore_n_res": int(len(chain_a_fitcore_ca_idx)),
                "b1_fitcore_method": fitcore_method,
                "p_dnz_lt4p5": p_dnz_full,
                "p_dnz_lt4p5_last_half": p_dnz_lh,
                "fitcore_b_rmsd_A": fc_mean,
                "fitcore_b_rmsd_final_A": fc_final,
            })

    if is_ti:
        fin_omegas = omegas[np.isfinite(omegas)]
        fin_hb_od1_prot = hb_od1_prot[np.isfinite(hb_od1_prot)]
        fin_d_glu_lys = d_glu_lys_arr[np.isfinite(d_glu_lys_arr)]
        fin_d_glu_leave = d_glu_leave_arr[np.isfinite(d_glu_leave_arr)]
        sign_match_frac = float(np.mean(np.sign(fin_omegas) == precond_info["chiral_sign"])) if len(fin_omegas) else None
        hb_retain_frac = float(np.mean(fin_hb_od1_prot >= 1.0)) if len(fin_hb_od1_prot) else None
        summary.update({
            "d_nz_cg_mean_A": _safe_agg(d_nz_cg, np.mean, 4),
            "d_nz_cg_sd_A": _safe_agg(d_nz_cg, np.std, 4),
            "d_cg_od1_mean_A": _safe_agg(d_cg_od1, np.mean, 4),
            "d_cg_xleave_mean_A": _safe_agg([h.get("d_cg_xleave_A") for h in hist], np.mean, 4),
            "omega_mean_deg": _safe_agg(omegas, np.mean, 2),
            "chiral_sign_match_frac": round(sign_match_frac, 4) if sign_match_frac is not None else None,
            "mean_n_hb_od1_prot": _safe_agg(hb_od1_prot, np.mean, 3),
            "mean_n_hb_od1_triad": _safe_agg(hb_od1_triad, np.mean, 3),
            "mean_n_hb_od1_water": _safe_agg(hb_od1_water, np.mean, 3),
            "hb_od1_ge1_frac": round(hb_retain_frac, 3) if hb_retain_frac is not None else None,
            "mean_p_shuttle": _safe_agg([h.get("p_shuttle") for h in hist], np.mean, 3),
            "mean_p_dual_reach": _safe_agg([h.get("p_dual_reach") for h in hist], np.mean, 4),
            "p_glu_near_lys_3p3": round(float(np.mean(fin_d_glu_lys <= 3.3)), 4) if len(fin_d_glu_lys) else None,
            "p_glu_near_leave_3p3": round(float(np.mean(fin_d_glu_leave <= 3.3)), 4) if len(fin_d_glu_leave) else None,
            "mean_p_glu_near_leave_3p5": _safe_agg([h.get("p_glu_near_leave_3p5") for h in hist], np.mean, 4),
            "mean_d_oxyanion_od1_A": _safe_agg([h.get("d_oxyanion_od1_A") for h in hist], np.mean, 4),
            "mean_d_oxyanion_od2_A": _safe_agg([h.get("d_oxyanion_od2_A") for h in hist], np.mean, 4),
            "mean_p_oxyanion_hb_3p2": _safe_agg([h.get("p_oxyanion_hb_3p2") for h in hist], np.mean, 4),
            "mean_p_oxyanion_hb_3p5": _safe_agg([h.get("p_oxyanion_hb_3p5") for h in hist], np.mean, 4),
            "n_toggle_transitions": n_toggle,
            "mean_waters_4A_nz": _safe_agg([h.get("waters_4A_nz") for h in hist], np.mean, 3),
        })

        ang_keys = sorted(k for k in hist[0] if k.startswith("ang_"))
        sp3_angles = {
            k.replace("ang_", "").replace("_", "-"): _safe_agg([h.get(k) for h in hist], np.mean, 2)
            for k in ang_keys
        }
        summary["mean_cg_sp3_angles_deg"] = sp3_angles
        stamp_gates_metadata(summary)
        (sys_dir / f"{run_tag}_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

        if dry_test:
            failures = []
            if abs(patch_info["total_system_charge_e"]) >= 1e-4:
                failures.append(f"charge={patch_info['total_system_charge_e']}")
            if not (1.48 <= summary["d_nz_cg_mean_A"] <= 1.56 and summary["d_nz_cg_sd_A"] <= 0.05):
                failures.append(f"d_nz_cg={summary['d_nz_cg_mean_A']}+/-{summary['d_nz_cg_sd_A']}")
            if not (1.26 <= summary["d_cg_od1_mean_A"] <= 1.35):
                failures.append(f"d_cg_od1={summary['d_cg_od1_mean_A']}")
            ang_lo, ang_hi = (104.0, 115.0) if (dry_steps is None or dry_steps >= 5000) else (100.0, 118.0)
            for aname, aval in sp3_angles.items():
                if not (ang_lo <= aval <= ang_hi):
                    failures.append(f"angle_{aname}={aval}")
            if not (sign_match_frac == 1.0 and 25.0 <= abs(summary["omega_mean_deg"]) <= 45.0):
                failures.append(f"chiral_match={sign_match_frac}_omega={summary['omega_mean_deg']}")
            if (dry_steps is None or dry_steps >= 5000) and not (290.0 <= summary["mean_tail_temp_K"] <= 310.0):
                failures.append(f"temp={summary['mean_tail_temp_K']}")
            dens_lo, dens_hi = (0.95, 1.08) if (dry_steps is None or dry_steps >= 5000) else (0.90, 1.10)
            if not (dens_lo <= summary["mean_density_g_cm3"] <= dens_hi):
                failures.append(f"density={summary['mean_density_g_cm3']}")
            if not (summary["max_core_rmsd_A"] < 2.0):
                failures.append(f"rmsd={summary['max_core_rmsd_A']}")
            if patch_info["max_cg_sp2_k"] != 0.0:
                failures.append(f"sp2_k={patch_info['max_cg_sp2_k']}")
            summary["dry_test_failures"] = failures
            summary["hb_od1_note"] = f"n_hb_od1_prot={summary['mean_n_hb_od1_prot']} (4MLI/2WW8 CnaB crystals lack <3.2 A non-triad backbone NH)"
            summary["dry_test_status"] = "PASS_CORE_INVARIANTS" if not failures else "FAIL"
            stamp_gates_metadata(summary)
            (sys_dir / f"{run_tag}_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
            if failures:
                print(json.dumps(summary, indent=2), flush=True)
                raise AssertionError(f"Dry test failed: {failures}")

    stamp_gates_metadata(summary)
    (sys_dir / f"{run_tag}_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    if not min_img_gate_pass:
        print(json.dumps(summary, indent=2), flush=True)
        raise RuntimeError(box_violation_msg)
    if not dry_test:
        done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")
    print(json.dumps(summary, indent=2), flush=True)
    return summary


def main() -> int:
    ap = argparse.ArgumentParser(description="Round 2 Cloud OpenMM B1/B2 Runner (ff19SB+OPC)")
    ap.add_argument("--system", required=True, choices=list(SYSTEM_CATALOG.keys()))
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--pdb-cache", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r2_md/pdb_cache"))
    ap.add_argument("--model-roots", type=Path, nargs="*", default=[
        Path("<DATA_ROOT>/peptide_tag/controls_v1/boltz2/preds"),
        Path("<DATA_ROOT>/peptide_tag/controls_v2/boltz2/preds"),
        Path("<DATA_ROOT>/peptide_tag/r2_chai1/preds"),
        Path("<DATA_ROOT>/peptide_tag/r2_af3/preds"),
    ])
    ap.add_argument("--params-dir", type=Path, default=SCRIPT_DIR)
    ap.add_argument("--gpu-index", type=int, default=0)
    ap.add_argument("--replicate", type=int, default=None)
    ap.add_argument("--rep-tag", action="store_true", help="Always append _rep{replicate} to run_tag even for b1_apo/b1_holo rep 1")
    ap.add_argument("--duration-ns", type=float, default=None)
    ap.add_argument("--temp-k", type=float, default=None)
    ap.add_argument("--dt-fs", type=float, default=None)
    ap.add_argument("--dt-ti", type=float, default=None, help="Policy B override timestep for TI runs when --dt-fs is unset")
    ap.add_argument("--dt-apo", type=float, default=None, help="Policy B override timestep for apo/non-TI runs when --dt-fs is unset")
    ap.add_argument("--eq-dt-fs", type=float, default=None)
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--dry-steps", type=int, default=None)
    ap.add_argument("--platform", type=str, default="CUDA", choices=["CUDA", "CPU"])
    ap.add_argument("--cpu-threads", type=int, default=2)
    ap.add_argument("--box-shape", type=str, default="cube", choices=["cube", "dodecahedron"])
    ap.add_argument("--hmr", type=float, default=None, help="Hydrogen mass repartitioning in amu (e.g. 3.0)")
    ap.add_argument("--eq-preset", type=str, default="standard", choices=["standard", "fast233k"])
    ap.add_argument("--direct-step", action="store_true", help="Use direct integrator.step() and remove k_bb=0 restraint before production")
    ap.add_argument("--ho-sigma-nm", type=float, default=0.1400, help="Protein zero-LJ HO guard sigma (nm); 0.0400 for v3.1 C1")
    args = ap.parse_args()

    if args.platform == "CUDA" and args.gpu_index not in (0, 1, 2, 3):
        raise ValueError("Allowed cloud GPUs are 0, 1, 2, or 3.")

    rep_val = 1 if args.replicate is None else int(args.replicate)
    force_rep = bool(args.rep_tag or (args.replicate is not None))

    run_system(
        sys_name=args.system,
        outdir=args.outdir,
        pdb_cache=args.pdb_cache,
        model_roots=args.model_roots,
        params_dir=args.params_dir,
        gpu_index=args.gpu_index,
        replicate=rep_val,
        duration_ns=args.duration_ns,
        temp_k=args.temp_k,
        dt_fs=args.dt_fs,
        eq_dt_fs=args.eq_dt_fs,
        dry_test=args.dry_test,
        dry_steps=args.dry_steps,
        platform_name=args.platform,
        cpu_threads=args.cpu_threads,
        force_rep_tag=force_rep,
        box_shape=args.box_shape,
        hmr_amu=args.hmr,
        eq_preset=args.eq_preset,
        direct_step=args.direct_step,
        dt_ti_fs=args.dt_ti,
        dt_apo_fs=args.dt_apo,
        ho_sigma_nm=args.ho_sigma_nm,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
