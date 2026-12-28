#!/usr/bin/env python3
"""
Build Master Unified Structure + Ground-Truth Manifest for Pillar 1 & Pillar 4 SOTA Cross-Validation.

Produces:
  - results/xval_sota/master_benchmark_manifest.tsv (one row per complex/probe)
  - results/xval_sota/master_benchmark_manifest.json (includes all seed CIF paths & MD metadata)

Strictly separates:
  - dataset = REAL_WETLAB_N22 (N = 22 verified real Catcher/Tag controls; c:E56-fixed Snoop)
  - dataset = INTERNAL_MD_PROBE (all completed explicit-solvent MD internal designs + PF24346 unlidded probes;
                                 NEVER mixed into wet-lab AUROC!)
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_N22_JSON = REPO_ROOT / "scripts" / "xval_optionA" / "xval_panel_n22.json"
WORK_DATA_ROOT = Path("<DATA_ROOT>/peptide_tag")


# Exact verified explicit-solvent MD water records from completed TI/MC runs on work & cloud
# (mean_waters_4A_nz, mean_p_shuttle, mean_p_dual_reach, variant, duration_ns, source_note)
MD_WATER_RECORDS: dict[str, dict[str, Any]] = {
    # --- REAL WETLAB CONTROLS (completed explicit-solvent TI/MC MD) ---
    "ctl_spy003": {
        "md_waters_4A_nz": 0.000,
        "md_p_shuttle": 0.586,
        "md_p_dual_reach": 0.651,
        "md_variant": "TI_ASP_4H",
        "md_duration_ns": 20.0,
        "md_flood_label": 0,
        "md_source": "cloud:r2_md/gpu0_wave2/ti_spy003_4h_rep1 (core_rmsd=4.55; 8-20ns spec_qmmm_v2.1=0.000)",
    },
    "ctl_spy001": {
        "md_waters_4A_nz": 0.000,
        "md_p_shuttle": 0.446,
        "md_p_dual_reach": 0.537,
        "md_variant": "TI_ASP_4H",
        "md_duration_ns": 20.0,
        "md_flood_label": 0,
        "md_source": "cloud:r2_md/gpu1_mc_ti/ti_4mli_4h_rep1+rep2 (mean 0.000, 0.000)",
    },
    "ctl_spy001_dN1dC2": {
        "md_waters_4A_nz": 0.000,
        "md_p_shuttle": 0.069,
        "md_p_dual_reach": 0.092,
        "md_variant": "TI_ASP_4H",
        "md_duration_ns": 5.0,
        "md_flood_label": 0,
        "md_source": "cloud:xval_tier2/runs/t2_ctl_spy001_dN1dC2_cat_rep1..3 (0.000, 0.000, 0.000)",
    },
    "ctl_dog": {
        "md_waters_4A_nz": 0.000,
        "md_p_shuttle": 0.077,
        "md_p_dual_reach": 0.156,
        "md_variant": "TI_ASN",
        "md_duration_ns": 20.0,
        "md_flood_label": 0,
        "md_source": "cloud:r2_md/gpu1_mc_ti/ti_dog_5h_rep1+rep2 (0.000, 0.000)",
    },
    "ctl_snoop": {
        "md_waters_4A_nz": 0.000,
        "md_p_shuttle": 0.054,
        "md_p_dual_reach": 0.085,
        "md_variant": "TI_ASN",
        "md_duration_ns": 20.0,
        "md_flood_label": 0,
        "md_source": "cloud:r2_md/gpu1_mc_ti/ti_snoop_5h_rep1+rep2 (0.000, 0.000)",
    },
    "ctl_spy001_f75v_f92a_i3y": {
        "md_waters_4A_nz": 1.990,
        "md_p_shuttle": 0.000,
        "md_p_dual_reach": 0.000,
        "md_variant": "TI_ASP_4H",
        "md_duration_ns": 5.0,
        "md_flood_label": 1,
        "md_source": "cloud:xval_tier2/runs/t2_ctl_spy001_f75v_f92a_i3y_cat_rep1..3 (mean of 2.42, 1.85, 1.70)",
    },
    "ctl_3phs": {
        "md_waters_4A_nz": 0.693,
        "md_p_shuttle": 0.178,
        "md_p_dual_reach": 0.366,
        "md_variant": "TI_ASN",
        "md_duration_ns": 5.0,
        "md_flood_label": 1,
        "md_source": "work:xval_tier2/runs/t2_ctl_3phs_cat_rep1",
    },
    "ctl_lemon": {
        "md_waters_4A_nz": 0.000,
        "md_p_shuttle": 0.050,
        "md_p_dual_reach": 0.363,
        "md_variant": "MC_ASP_4H",
        "md_duration_ns": 50.0,
        "md_flood_label": 0,
        "md_source": "cloud:r2_md/gpu1_mc_ti/lemon_holo_mc_4h",
    },
    "ctl_spy001_sdytag": {
        "md_waters_4A_nz": 0.015,
        "md_p_shuttle": 0.020,
        "md_p_dual_reach": 0.326,
        "md_variant": "MC_ASP_4H",
        "md_duration_ns": 50.0,
        "md_flood_label": 0,
        "md_source": "cloud:r2_md/gpu1_mc_ti/spy001_sdytag_holo_mc_4h",
    },
    "ctl_dnipb1_split": {
        "md_waters_4A_nz": 1.347,
        "md_p_shuttle": 0.000,
        "md_p_dual_reach": 0.000,
        "md_variant": "MC_ASN_5H",
        "md_duration_ns": 50.0,
        "md_flood_label": 1,
        "md_source": "cloud:r2_md/gpu1_mc_ti/dnipb1_holo_mc_5h",
    },
}


# Internal MD & unlidded probes (STRICTLY quarantined from wet-lab AUROC)
INTERNAL_PROBES: list[dict[str, Any]] = [
    {
        "control_id": "probe_bb04_v04",
        "short_id": "bb04_v04",
        "probe_role": "FLOODED_DEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/af3_stage1/preds/tB_B2_s3_T_inv_2_v04__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/af3_stage1/preds/tB_B2_s3_T_inv_2_v04__holo/seed-101_sample-1/tB_B2_s3_T_inv_2_v04__holo_seed-101_sample-1_model.cif",
        "lys_chain": "B", "lys_idx": 4, "asx_chain": "A", "asx_idx": 20, "glu_chain": "A", "glu_idx": 9,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 2.638, "md_p_shuttle": 0.000, "md_p_dual_reach": 0.000,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 1,
        "md_source": "cloud:r2_md/wave5b_cat_md/w5b_bb04_v04_ti_4h_rep1",
    },
    {
        "control_id": "probe_bb08_s2",
        "short_id": "bb08_s2",
        "probe_role": "FLOODED_DEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/af3_stage1/preds/tA2_v43_L106_340x__bb08_s2_T_std_2__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/af3_stage1/preds/tA2_v43_L106_340x__bb08_s2_T_std_2__holo/seed-101_sample-3/tA2_v43_L106_340x__bb08_s2_T_std_2__holo_seed-101_sample-3_model.cif",
        "lys_chain": "A", "lys_idx": 95, "asx_chain": "B", "asx_idx": 13, "glu_chain": "A", "glu_idx": 70,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.471, "md_p_shuttle": 0.002, "md_p_dual_reach": 0.0025,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 1,
        "md_source": "cloud:r2_md/wave5b_cat_md/w5b_bb08_s2_ti_4h_rep1",
    },
    {
        "control_id": "probe_w5_s3_inv1",
        "short_id": "w5_s3_inv1",
        "probe_role": "FLOODED_DEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5_v50/track1/af3_stage1/preds/t1_bb04_s3_T_inv_1__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5_v50/track1/af3_stage1/preds/t1_bb04_s3_T_inv_1__holo/seed-101_sample-3/t1_bb04_s3_T_inv_1__holo_seed-101_sample-3_model.cif",
        "lys_chain": "B", "lys_idx": 4, "asx_chain": "A", "asx_idx": 20, "glu_chain": "A", "glu_idx": 9,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 2.865, "md_p_shuttle": 0.058, "md_p_dual_reach": 0.150,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 1,
        "md_source": "cloud:r2_md/wave5_cat_md/w5_s3_inv1_ti_4h_rep1",
    },
    {
        "control_id": "probe_w5_s3_inv2",
        "short_id": "w5_s3_inv2",
        "probe_role": "FLOODED_DEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5_v50/track1/af3_stage1/preds/t1_bb04_s3_T_inv_2__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5_v50/track1/af3_stage1/preds/t1_bb04_s3_T_inv_2__holo/seed-101_sample-1/t1_bb04_s3_T_inv_2__holo_seed-101_sample-1_model.cif",
        "lys_chain": "B", "lys_idx": 4, "asx_chain": "A", "asx_idx": 20, "glu_chain": "A", "glu_idx": 9,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 1.028, "md_p_shuttle": 0.000, "md_p_dual_reach": 0.000,
        "md_variant": "MC_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 1,
        "md_source": "cloud:r2_md/wave5_cat_md/w5_s3_inv2_mc_4h",
    },
    {
        "control_id": "probe_bb06_panel",
        "short_id": "bb06_panel",
        "probe_role": "FLOODED_DEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave3_v32/af3_stage1/preds/bb06_panel_des_A74A__s06__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/r2_md/bb06_inputs/bb06_panel_des_A74A__s06__holo_seed-101_sample-1_model.cif",
        "lys_chain": "A", "lys_idx": 16, "asx_chain": "B", "asx_idx": 6, "glu_chain": "A", "glu_idx": 77,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.958, "md_p_shuttle": 0.152, "md_p_dual_reach": 0.4165,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 1,
        "md_source": "cloud:r2_md/bb06_md/bb06_panel_ti_4h_rep1",
    },
    {
        "control_id": "probe_w5c_res3",
        "short_id": "w5c_res3",
        "probe_role": "DRY_MID",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__holo/seed-101_sample-2/w5c_arm2B_s1_res3_E86_Q91_T2__holo_seed-101_sample-2_model.cif",
        "lys_chain": "A", "lys_idx": 95, "asx_chain": "B", "asx_idx": 13, "glu_chain": "A", "glu_idx": 87,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.117, "md_p_shuttle": 0.535, "md_p_dual_reach": 0.8025,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "work:cloud_archive/wave5c_superstar_md/w5c_res3_ti_4h_rep1",
    },
    {
        "control_id": "probe_w5c_mpnn3",
        "short_id": "w5c_mpnn3",
        "probe_role": "DRY_LEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo/seed-101_sample-0/w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo_seed-101_sample-0_model.cif",
        "lys_chain": "A", "lys_idx": 95, "asx_chain": "B", "asx_idx": 13, "glu_chain": "A", "glu_idx": 87,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.013, "md_p_shuttle": 0.802, "md_p_dual_reach": 0.905,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "work:cloud_archive/wave5c_superstar_md/w5c_mpnn3_ti_4h_rep1",
    },
    {
        "control_id": "probe_az21",
        "short_id": "az21",
        "probe_role": "DRY_LEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo/seed-101_sample-1/az21_az18_qbal14__holo_seed-101_sample-1_model.cif",
        "lys_chain": "A", "lys_idx": 95, "asx_chain": "B", "asx_idx": 13, "glu_chain": "A", "glu_idx": 87,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.000, "md_p_shuttle": 0.162, "md_p_dual_reach": 0.6459,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "work:option1/specD_partD2/az21_ti_4h_rep1",
    },
    {
        "control_id": "probe_az18",
        "short_id": "az18",
        "probe_role": "DRY_LEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__holo/seed-101_sample-2/az18_res3_combE_I76_K77_E78_N81D__holo_seed-101_sample-2_model.cif",
        "lys_chain": "A", "lys_idx": 95, "asx_chain": "B", "asx_idx": 13, "glu_chain": "A", "glu_idx": 87,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.000, "md_p_shuttle": 0.207, "md_p_dual_reach": 0.606,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "work:option1/specD_partD2/az18_ti_4h_rep1",
    },
    {
        "control_id": "probe_bb08_s1",
        "short_id": "bb08_s1",
        "probe_role": "DRY_LEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/af3_stage1/preds/tA2_v43_L106_340x__bb08_s1_T_std_2__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/af3_stage1/preds/tA2_v43_L106_340x__bb08_s1_T_std_2__holo/seed-101_sample-2/tA2_v43_L106_340x__bb08_s1_T_std_2__holo_seed-101_sample-2_model.cif",
        "lys_chain": "A", "lys_idx": 95, "asx_chain": "B", "asx_idx": 13, "glu_chain": "A", "glu_idx": 87,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.000, "md_p_shuttle": 0.180, "md_p_dual_reach": 0.6608,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "cloud:r2_md/wave5b_cat_md/w5b_bb08_s1_ti_4h_rep1",
    },
    {
        "control_id": "probe_w5_s1_std1",
        "short_id": "w5_s1_std1",
        "probe_role": "DRY_LEAD",
        "chemistry": "Lys-Asp",
        "pred_dir": "<DATA_ROOT>/peptide_tag/wave5_v50/track1/af3_stage1/preds/t1_bb04_s1_T_std_1__holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/wave5_v50/track1/af3_stage1/preds/t1_bb04_s1_T_std_1__holo/seed-101_sample-4/t1_bb04_s1_T_std_1__holo_seed-101_sample-4_model.cif",
        "lys_chain": "A", "lys_idx": 78, "asx_chain": "B", "asx_idx": 13, "glu_chain": "A", "glu_idx": 6,
        "asx_expected": "D", "glu_expected": "E",
        "md_waters_4A_nz": 0.000, "md_p_shuttle": 0.170, "md_p_dual_reach": 0.205,
        "md_variant": "TI_ASP_4H", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "cloud:r2_md/wave5_cat_md/w5_s1_std1_ti_4h_rep1",
    },
    {
        "control_id": "probe_t5_r8",
        "short_id": "t5_r8",
        "probe_role": "DRY_LEAD",
        "chemistry": "Lys-Asn",
        "pred_dir": "<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo/seed-101_sample-0/t5_r8_A0A016QLI0_478_holo_seed-101_sample-0_model.cif",
        "lys_chain": "B", "lys_idx": 5, "asx_chain": "A", "asx_idx": 88, "glu_chain": "A", "glu_idx": 29,
        "asx_expected": "N", "glu_expected": "D",
        "md_waters_4A_nz": 0.0035, "md_p_shuttle": 0.083, "md_p_dual_reach": 0.191,
        "md_variant": "TI_ASN", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "work:cloud_archive/gpu0_h2_t5/t5_r8_A0A016QLI0_478_ti_rep1 (0.005) + cloud rep2 (0.002)",
    },
    {
        "control_id": "probe_t5_r3",
        "short_id": "t5_r3",
        "probe_role": "DRY_MID",
        "chemistry": "Lys-Asn",
        "pred_dir": "<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r3_A0A0G3GTT5_holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r3_A0A0G3GTT5_holo/seed-101_sample-0/t5_r3_A0A0G3GTT5_holo_seed-101_sample-0_model.cif",
        "lys_chain": "A", "lys_idx": 5, "asx_chain": "B", "asx_idx": 9, "glu_chain": "A", "glu_idx": 60,
        "asx_expected": "N", "glu_expected": "E",
        "md_waters_4A_nz": 0.180, "md_p_shuttle": 0.182, "md_p_dual_reach": 0.2718,
        "md_variant": "TI_ASN", "md_duration_ns": 20.0, "md_flood_label": 0,
        "md_source": "cloud:r2_md/gpu0_h2_t5/t5_r3_A0A0G3GTT5_ti_rep1",
    },
    # Unlidded PF24346 probes (from option1/partB_track5)
    {
        "control_id": "probe_t5_r14_pf24346",
        "short_id": "t5_r14",
        "probe_role": "UNLIDDED_PF24346",
        "chemistry": "Lys-Asn",
        "pred_dir": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r14_A0A066WSJ8_328_holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r14_A0A066WSJ8_328_holo/seed-101_sample-1/t5_r14_A0A066WSJ8_328_holo_seed-101_sample-1_model.cif",
        "lys_chain": "B", "lys_idx": 8, "asx_chain": "A", "asx_idx": 76, "glu_chain": "A", "glu_idx": 35,
        "asx_expected": "N", "glu_expected": "D",
        "md_waters_4A_nz": None, "md_p_shuttle": None, "md_p_dual_reach": None,
        "md_variant": "NO_MD_UNLIDDED", "md_duration_ns": None, "md_flood_label": None,
        "md_source": "work:option1/partB_track5 (unlidded PF24346)",
    },
    {
        "control_id": "probe_t5_r17_pf24346",
        "short_id": "t5_r17",
        "probe_role": "UNLIDDED_PF24346",
        "chemistry": "Lys-Asn",
        "pred_dir": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r17_A0A066WS34_44_holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r17_A0A066WS34_44_holo/seed-101_sample-1/t5_r17_A0A066WS34_44_holo_seed-101_sample-1_model.cif",
        "lys_chain": "B", "lys_idx": 8, "asx_chain": "A", "asx_idx": 72, "glu_chain": "A", "glu_idx": 30,
        "asx_expected": "N", "glu_expected": "D",
        "md_waters_4A_nz": None, "md_p_shuttle": None, "md_p_dual_reach": None,
        "md_variant": "NO_MD_UNLIDDED", "md_duration_ns": None, "md_flood_label": None,
        "md_source": "work:option1/partB_track5 (unlidded PF24346)",
    },
    {
        "control_id": "probe_t5_r18_pf24346",
        "short_id": "t5_r18",
        "probe_role": "UNLIDDED_PF24346",
        "chemistry": "Lys-Asn",
        "pred_dir": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r18_A0A066WSJ8_460_holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r18_A0A066WSJ8_460_holo/seed-101_sample-2/t5_r18_A0A066WSJ8_460_holo_seed-101_sample-2_model.cif",
        "lys_chain": "B", "lys_idx": 8, "asx_chain": "A", "asx_idx": 76, "glu_chain": "A", "glu_idx": 35,
        "asx_expected": "N", "glu_expected": "D",
        "md_waters_4A_nz": None, "md_p_shuttle": None, "md_p_dual_reach": None,
        "md_variant": "NO_MD_UNLIDDED", "md_duration_ns": None, "md_flood_label": None,
        "md_source": "work:option1/partB_track5 (unlidded PF24346)",
    },
    {
        "control_id": "probe_t5_r20_pf24346",
        "short_id": "t5_r20",
        "probe_role": "UNLIDDED_PF24346",
        "chemistry": "Lys-Asn",
        "pred_dir": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r20_A0A066WSJ8_830_holo",
        "md_primary_cif": "<DATA_ROOT>/peptide_tag/option1/partB_track5/tier1_af3/preds/t5_r20_A0A066WSJ8_830_holo/seed-101_sample-1/t5_r20_A0A066WSJ8_830_holo_seed-101_sample-1_model.cif",
        "lys_chain": "B", "lys_idx": 8, "asx_chain": "A", "asx_idx": 72, "glu_chain": "A", "glu_idx": 30,
        "asx_expected": "N", "glu_expected": "D",
        "md_waters_4A_nz": None, "md_p_shuttle": None, "md_p_dual_reach": None,
        "md_variant": "NO_MD_UNLIDDED", "md_duration_ns": None, "md_flood_label": None,
        "md_source": "work:option1/partB_track5 (unlidded PF24346)",
    },
]


def _pick_seed_cifs(pred_dir: Path, max_seeds: int = 5, primary_cif: str | None = None) -> list[str]:
    """Select top-ranked AF3 holo CIF per seed (up to max_seeds), preferring primary_cif for its seed."""
    if not pred_dir.exists():
        if primary_cif and Path(primary_cif).exists():
            return [primary_cif]
        return []

    by_seed: dict[str, list[tuple[float, str]]] = {}
    for sdir in sorted(pred_dir.glob("seed-*_sample-*")):
        if not sdir.is_dir():
            continue
        seed = sdir.name.split("_")[0]
        cifs = list(sdir.glob("*_model.cif"))
        if not cifs:
            continue
        cif_p = str(cifs[0])
        score = -1e9
        sc_files = list(sdir.glob("*_summary_confidences.json"))
        if sc_files:
            try:
                score = float(json.loads(sc_files[0].read_text()).get("ranking_score", -1e9))
            except Exception:
                pass
        if primary_cif and cif_p == primary_cif:
            score = 1e9  # ensure MD-starting model is selected for its seed
        by_seed.setdefault(seed, []).append((score, cif_p))

    out: list[str] = []
    for seed in sorted(by_seed.keys()):
        cands = sorted(by_seed[seed], key=lambda x: (-x[0], x[1]))
        out.append(cands[0][1])
    if primary_cif and Path(primary_cif).exists() and primary_cif not in out:
        out = [primary_cif] + out[:-1] if len(out) >= max_seeds else [primary_cif] + out
    return out[:max_seeds]


def _check_live_xval_tier2_updates() -> dict[str, dict[str, Any]]:
    """Scan work:<DATA_ROOT>/peptide_tag/xval_tier2/runs/ for any newly completed Tier 2 runs."""
    runs_dir = WORK_DATA_ROOT / "xval_tier2" / "runs"
    if not runs_dir.exists():
        return {}
    by_ctl: dict[str, list[dict[str, Any]]] = {}
    for sp in sorted(runs_dir.glob("*/*_summary.json")):
        try:
            d = json.loads(sp.read_text())
        except Exception:
            continue
        sys_name = str(d.get("system", ""))
        if not sys_name.startswith("t2_ctl_") or not sys_name.endswith("_cat"):
            continue
        cid = sys_name[len("t2_") : -len("_cat")]
        if d.get("mean_waters_4A_nz") is not None:
            by_ctl.setdefault(cid, []).append(d)

    updates: dict[str, dict[str, Any]] = {}
    for cid, reps in by_ctl.items():
        w_vals = [float(r["mean_waters_4A_nz"]) for r in reps]
        s_vals = [float(r.get("mean_p_shuttle", 0.0)) for r in reps]
        d_vals = [float(r.get("mean_p_dual_reach", 0.0)) for r in reps]
        w_mean = sum(w_vals) / len(w_vals)
        updates[cid] = {
            "md_waters_4A_nz": round(w_mean, 4),
            "md_p_shuttle": round(sum(s_vals) / len(s_vals), 4),
            "md_p_dual_reach": round(sum(d_vals) / len(d_vals), 4),
            "md_variant": str(reps[0].get("variant", "TI")),
            "md_duration_ns": float(reps[0].get("duration_ns", 5.0)),
            "md_flood_label": 1 if w_mean >= 0.30 else (0 if w_mean <= 0.05 else None),
            "md_source": f"work:xval_tier2/runs ({len(reps)} reps, w={w_vals})",
        }
    return updates


def build_manifest(
    n22_json: Path,
    out_dir: Path,
    af3_preds_dir: Path,
    max_seeds: int = 5,
) -> list[dict[str, Any]]:
    n22 = json.loads(n22_json.read_text())
    live_t2 = _check_live_xval_tier2_updates()
    md_map = dict(MD_WATER_RECORDS)
    md_map.update(live_t2)

    records: list[dict[str, Any]] = []

    # 1. REAL_WETLAB_N22
    for row in n22:
        cid = row["control_id"]
        sid = row["short_id"]
        # Enforce c:E56 verification for SnoopCatcher
        if cid in ("ctl_snoop", "ctl_snoopjr_snoopc"):
            assert int(row["glu_idx"]) == 56 and row["glu_expected"] == "E", f"{cid} glu_idx mismatch!"

        pred_dir = af3_preds_dir / f"af3_holo_{sid}"
        cifs = _pick_seed_cifs(pred_dir, max_seeds=max_seeds)
        md = md_map.get(cid, {})

        records.append({
            "dataset": "REAL_WETLAB_N22",
            "control_id": cid,
            "short_id": sid,
            "tier": row["tier"],
            "probe_role": row["tier"],
            "chemistry": row["chemistry"],
            "lys_chain": "A" if row["lys_chain"] == "catcher" else "B",
            "lys_idx": int(row["lys_idx"]),
            "asx_chain": "A" if row["asx_chain"] == "catcher" else "B",
            "asx_idx": int(row["asx_idx"]),
            "glu_chain": "A" if row["glu_chain"] == "catcher" else "B",
            "glu_idx": int(row["glu_idx"]),
            "asx_expected": row["asx_expected"],
            "glu_expected": row["glu_expected"],
            "cat_axis1a": row["cat_axis1a"],
            "cat_axis1b": row["cat_axis1b"],
            "log10_k2_all": row["log10_k2_all"],
            "log10_k2_measured": row["log10_k2_measured"],
            "sol_binary_all": row["sol_binary_all"],
            "sol_binary_strict": row["sol_binary_strict"],
            "md_waters_4A_nz": md.get("md_waters_4A_nz"),
            "md_p_shuttle": md.get("md_p_shuttle"),
            "md_p_dual_reach": md.get("md_p_dual_reach"),
            "md_variant": md.get("md_variant", ""),
            "md_duration_ns": md.get("md_duration_ns"),
            "md_flood_label": md.get("md_flood_label"),
            "md_source": md.get("md_source", ""),
            "n_cifs": len(cifs),
            "cif_paths": cifs,
        })

    # 2. INTERNAL_MD_PROBE
    for p in INTERNAL_PROBES:
        cifs = _pick_seed_cifs(Path(p["pred_dir"]), max_seeds=max_seeds, primary_cif=p["md_primary_cif"])
        records.append({
            "dataset": "INTERNAL_MD_PROBE",
            "control_id": p["control_id"],
            "short_id": p["short_id"],
            "tier": p["probe_role"],
            "probe_role": p["probe_role"],
            "chemistry": p["chemistry"],
            "lys_chain": p["lys_chain"],
            "lys_idx": int(p["lys_idx"]),
            "asx_chain": p["asx_chain"],
            "asx_idx": int(p["asx_idx"]),
            "glu_chain": p["glu_chain"],
            "glu_idx": int(p["glu_idx"]),
            "asx_expected": p["asx_expected"],
            "glu_expected": p["glu_expected"],
            "cat_axis1a": None,
            "cat_axis1b": None,
            "log10_k2_all": None,
            "log10_k2_measured": None,
            "sol_binary_all": None,
            "sol_binary_strict": None,
            "md_waters_4A_nz": p["md_waters_4A_nz"],
            "md_p_shuttle": p["md_p_shuttle"],
            "md_p_dual_reach": p["md_p_dual_reach"],
            "md_variant": p["md_variant"],
            "md_duration_ns": p["md_duration_ns"],
            "md_flood_label": p["md_flood_label"],
            "md_source": p["md_source"],
            "n_cifs": len(cifs),
            "cif_paths": cifs,
        })

    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "master_benchmark_manifest.json"
    tsv_path = out_dir / "master_benchmark_manifest.tsv"
    json_path.write_text(json.dumps(records, indent=2) + "\n")

    cols = [k for k in records[0].keys() if k != "cif_paths"] + ["cif_0"]
    with tsv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in records:
            row = {k: ("" if r[k] is None else r[k]) for k in cols if k != "cif_0"}
            row["cif_0"] = r["cif_paths"][0] if r["cif_paths"] else ""
            w.writerow(row)

    print(f"Wrote {len(records)} entries ({sum(1 for r in records if r['dataset']=='REAL_WETLAB_N22')} REAL_WETLAB_N22, "
          f"{sum(1 for r in records if r['dataset']=='INTERNAL_MD_PROBE')} INTERNAL_MD_PROBE) -> {tsv_path}")
    missing = [r["control_id"] for r in records if r["n_cifs"] == 0]
    if missing:
        print("WARNING missing CIFs:", missing)
    return records


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n22-json", type=Path, default=DEFAULT_N22_JSON)
    ap.add_argument("--af3-preds-dir", type=Path, default=WORK_DATA_ROOT / "xval_tier1" / "af3_preds")
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "results" / "xval_sota")
    ap.add_argument("--max-seeds", type=int, default=5)
    args = ap.parse_args()
    build_manifest(args.n22_json, args.out_dir, args.af3_preds_dir, args.max_seeds)


if __name__ == "__main__":
    main()
