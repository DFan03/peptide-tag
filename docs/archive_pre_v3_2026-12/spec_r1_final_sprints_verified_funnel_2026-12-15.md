# Round 1 Final Design Sprints — Verified `100×` Pre-MD Triage Funnel & Executable Specification (`2026-12-15`)

**Author:** `sci-r1-sprints` (`gemini-4-neon-high`)  
**Status:** LOCKED FOR IMMEDIATE CPU BUILD & DRY-TEST (GPU Launch Ready Immediately Upon Tier-2 `N=22×3` Completion)  
**Ground-Truth Anchors:**
- Project Governance: [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md)
- Red-Team Synthesis & Single-Optimal-Terminus Addendum: [`audit_synthesis_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/audit_synthesis_2026-12-15.md)
- Cross-Validation Cutoffs (P1/P4 & P2/P3/P5): [`p1_p4_fpr_fnr_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/p1_p4_fpr_fnr_summary.tsv), [`p2_p3_p5_fpr_fnr_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/p2_p3_p5_fpr_fnr_summary.tsv)
- Per-Control Calibration Panels: [`p1_water_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/p1_water_panel.tsv), [`p3_solpatch_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/p3_solpatch_panel.tsv), [`p4_pka_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/p4_pka_panel.tsv), [`p5_prody_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/p5_prody_panel.tsv), [`p5_md_slice_audit.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/p5_md_slice_audit.tsv)
- Existing `res3`/`az21`/`az32` & `PF01345` Data: [`tier1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/tier1_summary.tsv), `work:<DATA_ROOT>/peptide_tag/data_track5_natural_backup/` (`187` cached AFDB PDBs + `natural_backup_pfams_candidates.json`)

---

## 1. Verified `100×` Pre-MD Triage Funnel & Exact Cutoffs (Zero Failed Metrics)

### 1.1 Explicitly BANNED Metrics & Methods (NEVER Run, Plot, or Gate On)
1. **`Rosetta BUNS` (`ros_buns_triad_6A`, `ros_buns_iface`):** **BANNED.** Anti-correlated / random on both real wet-lab catalysis (`AUROC = 0.240–0.575`) and MD water flooding (`AUROC = 0.254–0.417`, `p > 0.06`). Do NOT run `BuriedUnsatHbonds` anywhere in Sprint 1/2.
2. **Vanilla Non-Covalent `MC` Micro-MD (`MD_MC_2ns/5ns/full`):** **BANNED.** Fails across every metric (`waters_4A_nz AUROC = 0.650, p = 0.39`; `p_shuttle AUROC = 0.550–0.650, p = 0.42–0.83`; `burgi_dunitz AUROC = 0.550–0.700, p = 0.30–0.84`). Use **covalent tetrahedral intermediate (`TI`)** MD exclusively (`waters_4A_nz AUROC = 1.000, p = 1.21e-5`!).
3. **`apo2x` As a Solubility Proxy:** **BANNED.** `apo2x` (`max_ipSAE <= 0.05`, `max_ipTM <= 0.30`, `min_Cys_Cys >= 3.6 Å`) is used **strictly** as a **homodimer / domain-swap / Cys-disulfide guard** (`binder-design` hard gate), NEVER to claim monomeric *E. coli* expression/solubility. Solubility is gated by Stage 0 `CamSol + q7.4/pI + DH150mM + ProDy GNM`.
4. **`Stage 3 FFS` (Forward Flux Sampling):** **BANNED** for Round 1 (`AGENTS.md` Option A cut).
5. **`Y66` Cluster DFT / Uncalibrated `q=-1` DFT:** **BANNED** as a Round 1 hard killer (`AGENTS.md` Option A cut; `pKAI`/`PROPKA3` + `3D-RISM` + `TI` MD already separate catalytic activity at `AUROC = 0.90–1.00`).
6. **`mpnn3` Backbone (`mpnn3_qbal_E61C`) & Manual `< 9.5 kDa` Truncations:** **BANNED** from Round 1 low-risk pool (`5/5` `mpnn3` anti-zip variants misfolded, open `350 K` MD melted to `coreR = 3.11 Å`).

### 1.2 Locked Four-Stage Funnel Gate Table (Directly Derived from `p1_p4` & `p2_p3_p5` TSVs)

All cutoffs below use **`FNR <= 0.10` high-recall triage thresholds** (`triage_FNR10_thresh` / `opt_thresh_lowfnr10`) for screening and **Youden optimal thresholds** (`opt_J_thresh` / `opt_thresh_youden`) for finalist locking, with scaffold-calibrated annotations verified on the raw panels.

| Stage & Walltime | Metric / Tool (Script Module) | Verified Benchmark Proof (TSV) | Triage Cutoff (`FNR <= 0.10` / Keep) | Finalist Target (Youden / Strict) | Hard Fail (Auto-Drop) & Scope Notes |
|---|---|---|---:|---:|---|
| **Stage 0** (`< 1 s / cand`, CPU) | **Sequence Hygiene & FTO** (`extract_natural_backup_pfams.py`) | Hard governance gate (`AGENTS.md`) | `0` un-intended Cys (`1` locked handle only); `0` N-glycan `N-X-[S/T]` (`X!=P`); FTO Catcher `< 30%`, Tag `< 45%` | Catcher `< 25%`, Tag `< 40%`; `L_c = 88–112 aa` | Any FTO violation, extra Cys, or Tag `> 20 aa` |
| **Stage 0** (`~0.3 s`) | **`CamSol` + `q7.4 / pI`** (`run_p3_solpatch_xval.py`) | `CamSol_min7` (`sol_incl_lowyield` uniq): **`AUROC 0.909`, `p=0.0070`**; `CamSol_intrinsic`: **`AUROC 0.838`, `p=0.0135`**; `q7.4` (`sol_strict`): **`AUROC 0.905`, `p=0.037`**; `pI`: **`AUROC 0.929`, `p=0.027`** | `CamSol_min7 >= -0.53` (`FNR=0.091`); `CamSol_intrinsic >= 0.218` (`FNR=0.091`); `pI <= 5.68` (`FNR=0.071`); `q7.4 in [-12.0, -2.5]` | `CamSol_min7 >= -0.486`; `CamSol_intrinsic >= 0.254`; `pI in [4.1, 4.92]`; `q7.4 in [-10.0, -4.5]` | `q7.4 > -1.2` (`pI > 5.7`, insolubility) OR `q7.4 < -16.0` (super-acidic stickiness). `res3_E61C` (`q=-15.3`) kept strictly as Sprint 1 baseline control. |
| **Stage 0** (`~0.21 s`) | **`ThermoMPNN-D` (Zone C Masked)** (`run_p2_ddg_xval.py`) | `ThermoMPNN_D_epistatic`: **`AUROC 1.000`, `p=0.056`**, `FNR=0, FPR=0`; `ThermoMPNN_additive`: **`AUROC 0.958`, `p=0.044`**, `FNR=0.083, FPR=0` | `ThermoMPNN_D_epistatic <= +1.21 kcal/mol` (non-Zone-C muts) AND `ThermoMPNN_additive <= +2.68 kcal/mol` | `epistatic <= +0.80`; `additive <= +1.50` | `> +1.50` epistatic OR `> +3.0` additive. **MUST mask Zone C** (catalytic triad + direct cleft contact residues) so stabilizing/destabilizing catalytic muts are never mis-penalized. |
| **Stage 0** (`~0.25 s`, natural `PF01345` only) | **`ProteinMPNN / SolubleMPNN NLL`** (`run_p2_ddg_xval.py`) | `ProteinMPNN_NLL_res` (`sol_strict`): **`AUROC 0.917`, `p=0.0119`** (`uniq`: `0.881`, `p=0.047`); `SolubleMPNN_NLL_res`: **`AUROC 0.847`, `p=0.037`** | `ProteinMPNN_NLL_res >= 1.503` (`FNR=0.056`) | `>= 1.521` (`FPR=0.00`) | Applied ONLY to natural `PF01345` folds (NOT MPNN-generated de novo `bb08_s1`). |
| **Stage 0** (`~0.10 s`) | **`150 mM` Debye-Hückel Patch (`DH150mM`)** (`run_p3_solpatch_xval.py`) | **Two-sided physics:** `clean_vs_b3_sticky` `dh_max_neg_patch_A2`: **`AUROC 1.000`** (`opt=547.7 Å²`, `FNR=0, FPR=0`); `dh_tot_neg_patch_A2`: **`AUROC 1.000`** (`opt=835.8 Å²`); `sol_strict`: **`AUROC 0.881`, `p=0.049`** (`opt >= 64.9 Å²`) | **Upper anti-stickiness cap:** `dh_max_neg_patch_A2 <= 580 Å²` & `dh_tot_neg_patch_A2 <= 850 Å²`; **Lower sol floor:** `>= 65 Å²` (for `q7.4 <= -4`) | `dh_max_neg_patch_A2 in [65, 550] Å²`; `dh_tot_neg_patch_A2 <= 835 Å²`; `dh_max_pos_patch_A2 == 0` | `dh_max_neg_patch_A2 > 600 Å²` (sticky β2/β4 cationic magnet: `az01=628`, `az21=869`, `az31=990`, `az18=1024 Å²` vs clean `res3=548`, `Spy003=248 Å²`). |
| **Stage 0** (`~0.085 s`) | **`ProDy GNM`** (`run_p5_conformational_xval.py`) | `ProDy_gnm_cleft_core_ratio` (`sol_strict`): **`AUROC 0.931`, `p=0.0094`** (`uniq`: `0.905`, `p=0.032`); separates `res3 (0.67)`/`az21 (0.74)` from collapsed `v43_bb03 (1.29)` & frayed `az01/az18 (1.30/1.34)` | `gnm_cleft_core_ratio <= 1.224` (`FNR=0.00` on N22; `<= 1.10` for de novo `bb08_s1`) | `<= 0.970` (`FPR=0.00`) | `> 1.224` (unstable cleft/core coupling or trapped collapse). |
| **Stage 1** (`~35 s`, GPU) | **Cached `Chai-1` (`5` samples)** (`holo` + `apo1x`) | Orthogonal fold/docking guard (`0/5` Chai HB zip on `az32/az21`, `5/5` misfold catch on `mpnn3`) | `holo` `>= 4/5` catalytic triad (`d_NZ_CG <= 4.0 Å`); `apo1x` `core_rmsd <= 1.5 Å`, `hb_zipped == 0/5` (de novo) | `5/5` catalytic; `apo1x core_rmsd <= 1.2 Å`, `pTM >= 0.80` | `< 4/5` triad OR `apo1x` misfold (`core_rmsd > 2.0 Å`) |
| **Stage 1** (`~45 s`, GPU, cached MSAs) | **`AF3` (`3` seeds × `5` = `15` models) + 5-Point Host-Integrity Gate** | `AGENTS.md` + `audit_synthesis` + multi-end anti-overfitting across `sfGFP` N/C & `MBP` N/C | **Holo:** `>= 13/15` cat (`d_NZ_CG <= 4.0 Å`; `d_NC_tag <= 7.0 Å` for hairpins), `med_ipSAE >= 0.65`. **5-Point Host-Integrity (`sfGFP` N/C + `MBP` N/C):** (1) `host_core_rmsd <= 1.5 Å`, (2) `max_host_strand_CA_disp <= 2.0 Å`, (3) loop `flanking_CA_gap <= 7.5 Å` (if loop tested), (4) `native_HB >= 90%`, (5) `0` host-tail hijack + `nontag_ipSAE <= 0.05`. **Oligomer/Cys:** `apo2x max_ipSAE <= 0.05`, `max_ipTM <= 0.30`, `min_Cys_Cys >= 3.6 Å`. **Selectivity (de novo):** `tag_scr_v2 <= 0.25`, `Myc_16 <= 0.25`, `SpyTag003 <= 0.05`. | `15/15` cat on both `sfGFP` N/C & `MBP` N/C; `holo med_ipSAE >= 0.78`; `apo1x pLDDT >= 85` (de novo) / `>= 90` (`PF01345`); `tag_scr_v2 <= 0.20` | Any Arm-2 ejection (`d_NC_tag > 10 Å` in `> 2/15` models), host-tail hijack, `nontag_ipSAE > 0.05`, `apo2x max_ipSAE > 0.05`, `min_Cys_Cys < 3.5 Å`, or `tag_scr_v2 > 0.35`. (Any Fc loop test MUST use intact 2-chain dimeric `1HZH` `H+K`.) |
| **Stage 1** (`0.18 s` total, CPU) | **`pKAI` (`0.05 s`) + `PROPKA3` (`0.13 s`)** (`run_p4_pka_mlip_xval.py`) | `pkai_pka_acid` (`StrictCat`): **`AUROC 0.978`, `p=2.00e-3`** (`AllFuncCat`: **`0.972`, `p=3.32e-4`**); `propka_pka_acid`: **`AUROC 0.933`, `p=6.99e-3`** (`AllFuncCat`: **`0.907`, `p=1.99e-3`**); `propka_dG_pH74_gated`: **`AUROC 0.860`, `p=0.031`** | **Chemistry-calibrated (CRITICAL):** **Lys-Asp / Glu-acid (`bb08_s1`):** `cat_competent == 1`, `pkai_pka_acid >= 3.52` (`FNR=0.00/0.083`), `propka_pka_acid >= 6.34`, `propka_dG_pH74_gated <= 5.55 kcal/mol`. **Lys-Asn / Asp-acid (`PF01345`):** `cat_competent == 1`, `propka_pka_acid >= 5.20` (`t5_r8=5.83`), `propka_dG_pH74_gated <= 5.55` (`t5_r8=3.50`), `pkai_plus_dG_pH74_gated <= 12.5` *(do NOT hard-kill Asp-acid `PF01345` on raw `pkai_pka_acid < 3.52`, where `t5_r8 = 1.34`!)*. | Glu-acid: `pkai_pka_acid >= 4.07`, `propka_pka_acid >= 6.96`, `propka_dG_pH74 <= 4.39`; Asp-acid (`PF01345`): `propka_pka_acid >= 5.80`, `propka_dG_pH74 <= 4.00` | `cat_competent == 0` OR `d_nz_cg > 3.99 Å` OR `propka_dG_pH74_gated > 5.55` (Glu-acid) / `> 6.0` (Asp-acid) |
| **Stage 1** (`~8.3 s`, CPU) | **`pyKVFinder` (`0.15 s`) + `PyWick` (`0.29 s`) + `Rosetta PackStat` (`7.86 s`)** (`run_p1_water_xval.py`) | `kv_vol_6A_nz` (`MD_WATER_INTERNAL`): **`AUROC 1.000`, `p=1.14e-3`** (`ALL`: **`0.867`, `p=2.94e-3`**); `kv_surf_open_6A` (`INTERNAL`): **`AUROC 0.900`, `p=5.20e-3`**; `py_polar_intrusion_5p5A` (`StrictCat`): **`AUROC 0.850`, `p=0.024`** (`MD_WETLAB`: **`0.905`, `p=0.040`**); `holo_mean_triad_rASA` (`MD_ALL`): **`AUROC 0.867`, `p=3.24e-3`**; `ros_packstat` (`StrictCat`): **`AUROC 0.860`, `p=0.028`** (`MD_WETLAB`: **`1.000`, `p=0.017`**) | `kv_vol_6A_nz <= 2.42 Å³` (`0.0 Å³` for de novo `bb08_s1`); `kv_surf_open_6A <= 0.333`; `py_polar_intrusion_5p5A <= 2.0` (`<= 1.0` non-catalytic polar atoms; `Y66-OH` in `bb08_s1` counts as `1.0`); `holo_mean_triad_rASA <= 0.0498`; `ros_packstat >= 0.643` (`PF01345`) / `>= 0.600` (de novo `bb08_s1`, where `az21=0.607, res3=0.661`) | `kv_vol_6A_nz == 0.0 Å³`; `kv_surf_open_6A <= 0.20`; `py_polar_intrusion_5p5A == 0` (natural) / `1.0` (`Y66` only); `holo_mean_triad_rASA <= 0.035`; `ros_packstat >= 0.683` (`PF01345`) / `>= 0.64` (`bb08_s1`) | `kv_vol_6A_nz > 7.08 Å³` OR `holo_mean_triad_rASA > 0.05` OR `ros_packstat < 0.59` |
| **Stage 1** (`~45 s`, CPU) | **`3D-RISM` (`rism_Nwat_4A_nz`)** (`run_p1_water_xval.py`) | `StrictCat`: **`AUROC 0.900`, `p=0.0118`**; `AllFuncCat`: **`AUROC 0.808`, `p=0.0115`**; `MD_WATER_ALL`: **`AUROC 0.917`, `p=1.10e-3`, `ρ=0.725`**; `MD_WETLAB`: **`AUROC 1.000`, `p=5.04e-3`** | **Scaffold-calibrated:** `PF01345` natural: **`rism_Nwat_4A_nz <= 0.140`** (`FNR=0.083`, `t5_r8=0.000, t5_r3=0.052`); De novo `bb08_s1`: **`<= 0.580`** (`MD_WATER_ALL` Youden `0.578`; `az21=0.499, bb08_s1=0.565` vs flooded `bb04_v04=3.95, PF24346=3.07–4.11`) | `PF01345`: `<= 0.028` (`0.000` ideal); `bb08_s1`: `<= 0.50` | `PF01345 > 0.30` OR `bb08_s1 > 0.80` (guaranteed MD water flooding) |
| **Stage 2** (`~3 min / cand`, GPU) | **`2 ns` Covalent `TI` Micro-MD** (`TI_ASP_4H` or `TI_ASN_5H`) + **`2 ns` `apo_open` Micro-MD** (`310 K` plain PBS) | `MD_2ns_waters_4A_nz`: **`AUROC 1.000 [1.0–1.0]`, `p=1.21e-5`, `ρ=0.779`**; `MD_2ns_p_shuttle`: **`ρ=0.929`, `p=4.53e-10`**; `MD_2ns_p_dual_reach`: **`ρ=0.942`, `p=5.96e-11`**; `MD_0_2ns_d_wall`: **`ρ=0.850`, `p=0.0037`** (`d_wall_min`: **`ρ=0.833`, `p=0.0053`**) | **TI (`2 ns`):** `waters_4A_nz <= 0.05` (`0.00` ideal), `core_rmsd <= 1.45 Å`; **De novo `bb08_s1`:** `p_shuttle >= 0.30`, `p_dual_reach >= 0.50`, `n_hb_od1_prot (Y66) >= 0.80`; **Natural `PF01345` (`TI_ASN_5H`):** `p_dual_reach >= 0.10`, `p_shuttle >= 0.025` (or `>= 0.05` at `5 ns` if `p_dual_reach >= 0.15` at `2 ns`, matching `t5_r8`). **`apo_open` (`2 ns`, de novo):** `p_open >= 0.50`, `d_wall_min >= 9.96 Å`, `n_hb_cross <= 0.033`. | `waters_4A_nz == 0.00`; de novo `p_shuttle >= 0.40`, `p_dual_reach >= 0.65`, `p_open >= 0.80`; `PF01345` `p_shuttle >= 0.07`, `p_dual_reach >= 0.20` | `MD_2ns_waters_4A_nz > 0.10` OR `core_rmsd > 1.80 Å` OR (de novo) `p_open < 0.50` / `d_wall_min < 9.96 Å` |
| **Stage 3** (`~2–3 h / finalist`, GPU) | **Finalist `20 ns × 3` Covalent `TI` MD + `50 ns` `pH 5.5` & `pH 7.4` Plain-PBS `apo` MD** (+ optional `2 ns` `350 K` melt screen `<= 1.80 Å`, `ρ=0.883`) | `MD_full_waters_4A_nz`: **`AUROC 1.000`, `p=3.51e-4`**; `MD_full_p_shuttle`: **`AUROC 0.846`, `p=0.039`**; `MD_full_p_dual_reach`: **`AUROC 0.831`, `p=0.048`**; `MD_full_350K_core_rmsd`: **`AUROC 1.000`** (`<= 2.41 Å`) | **`TI` (`20 ns × 3` mean across reps):** `waters_4A_nz <= 0.05` (`<= 0.12` acceptable ONLY for `res3_E61C` baseline), `core_rmsd <= 1.35 Å`; **De novo:** `p_shuttle >= 0.45`, `p_dual_reach >= 0.55`, `Y66_hb >= 0.85`; **`PF01345` (`TI_ASN_5H`):** `p_shuttle >= 0.06`, `p_dual_reach >= 0.16` (`TI_ASP_4H` upside `N88D`: `p_shuttle >= 0.25`, `p_dual_reach >= 0.40`). **`apo` (`50 ns`, BOTH `pH 5.5` & `pH 7.4`):** `core_rmsd <= 1.50 Å`, `p_open >= 0.60` (de novo), `n_HB_b3b4 >= 2.5`. | De novo: `p_shuttle >= 0.50`, `waters == 0.00`, `p_open >= 0.80` at both pHs; `PF01345`: `p_shuttle >= 0.10`, `waters == 0.00` | Any rep `waters > 0.20`, `core_rmsd > 1.80 Å`, de novo `p_shuttle < 0.35`, or `pH 5.5` collapse (`p_open < 0.40` / `n_HB_b3b4 < 1.8`) |

---

## 2. Sprint 1 — De Novo `res3`/`az21`/`az32` Arm-2 Charge Fix, `p_shuttle` Recovery & `C_β2`/`β4` Stickiness Cure

### 2.1 Verified Atomic Root Cause of `p_shuttle` Drop (`res3 53.5%` → `az18 20.7%` / `az21 16.2%`)
Direct trajectory audit on `work` comparing `w5c_res3_ti_4h_rep1` (`400` frames), `az18_ti_4h_rep1` (`401` frames), and `az21_ti_4h_rep1` (`401` frames) exposes the exact atomic mechanism:
- **`res3`** (`b2=SVSLSIE`, `b3=TTKQG`, `b4=NTVSAEE`): `d_glu_lys_A = 3.058 Å` (median `3.024 Å`), `d_glu_leave_A = 2.979 Å`, `Y66_hb = 0.943`, `p_dual_reach = 0.802`, **`p_shuttle = 0.535`**, `waters_4A_nz = 0.117`.
- **`az18`** (`b2=SVELEIE`, `b3=IKEQG`, `b4=DEVEAEE`, **ZERO QBAL mutations**): `d_glu_lys_A = 3.238 Å` (median `3.237 Å`), `d_glu_leave_A = 2.950 Å`, `Y66_hb = 0.970`, `p_dual_reach = 0.606`, **`p_shuttle = 0.207`**, `waters_4A_nz = 0.000`.
- **`az21`** (`b2=SVELEIE`, `b3=IKEQG`, `b4=DEVEAEE`, **+ QBAL14**): `d_glu_lys_A = 3.247 Å` (median `3.231 Å`), `d_glu_leave_A = 2.909 Å`, `Y66_hb = 0.953`, `p_dual_reach = 0.646`, **`p_shuttle = 0.162`**, `waters_4A_nz = 0.000`.

**Mechanistic Diagnosis:** QBAL14 is **NOT** what dropped `p_shuttle` — `az18` (zero QBAL) already dropped to `20.7%`. The `-5` poly-anionic `β4` strip (`D81-E82-V83-E84-A85-E86-E87`) repels both itself axially and Arm 2 (`T2: GTYSDQVQ`, `-1` at `D13`), nudging `Glu87` just **`+0.21 Å`** outward from `Lys95` (`3.024 → 3.231 Å`, right across the `3.20 Å` binary shuttle threshold) while simultaneously driving `dh_max_neg_patch = 869 Å²` (`tag_scr_v2 = 0.649`) and ejecting Arm 2 on flexible termini (`stem20` `20/20` failure).

**Synergistic Two-Sided Cure:** (1) Positive Arm-2 counter-charge on `T2_opt` (`Q14K/Q16K/Q14R` directly facing `E84/E82/D81` at `4.3–5.7 Å`) neutralizes `β4` repulsion and pulls `β4` (`Glu87`) inward toward `Lys95`; (2) surgical `β4`/`C_β2` de-acidification (`az32_E61C` + `D81N`, `E55Q` [`res3: S55Q`], `E82Q`, keeping `E84/E86/E87` + `I76-K77-E78` turn lock!) drops `dh_max_neg_patch <= 580 Å²`, cures `tag_scr_v2 <= 0.25`, and restores `d_glu_lys <= 3.05 Å` (`p_shuttle >= 0.45`) with `waters_4A_nz <= 0.05` and plain-PBS `pH 5.5/7.4` openness!

### 2.2 Exact Sprint 1 Tag Panel (`T2_opt`, `6` Variants, `L = 16 aa`, `0 Cys`)
**Mandatory Spacer Rule:** Single-sided host-only `GSG` spacer at protein termini (**N-term:** `Tag–GSG–Host`; **C-term:** `Host–GSG–Tag`). **ZERO** symmetric `GS...GS` slack (`stem20`) on the free tip!

| Tag ID | Mutations (vs `T2_WT`) | Exact 16-aa Sequence | `q7.4` | Arm-2 Charge (`9–16`) | Mechanistic Role |
|---|---|---|---:|---:|---|
| `T2_WT` | — | `RVSYRVSEGTYSDQVQ` | `-0.20` | `-1` | Unmutated baseline control |
| `T2_Q14K` | `Q14K` | `RVSYRVSEGTYSDKVQ` | `+0.80` | `0` | Direct salt bridge `K14 → E84` (`4.3 Å`) |
| `T2_Q16K` | `Q16K` | `RVSYRVSEGTYSDQVK` | `+0.80` | `0` | Direct salt bridge `K16 → E82/D81` (`4.9–5.7 Å`) |
| `T2_Q14K_Q16K` | `Q14K/Q16K` | `RVSYRVSEGTYSDKVK` | `+1.79` | `+1` | Dual Arm-2 clamp onto `E84 + E82/D81` |
| `T2_Q14R` | `Q14R` | `RVSYRVSEGTYSDRVQ` | `+0.80` | `0` | Bidentate Arg clamp onto `E84` |
| `T2_R5Q_Q14K_Q16K` | `R5Q/Q14K/Q16K` | `RVSYQVSEGTYSDKVK` | `+0.79` | `+1` | Balances Arm-1 (`+1` vs `+2`) + Arm-2 (`+1`) to eliminate single-strand Arm-1 capture while clamping Arm 2 |

### 2.3 Exact Sprint 1 Catcher Panel (`8` `res3`-Core Catchers, `L = 106 aa`, ALL Locked `E61C` + `0` Cys Elsewhere)
**Invariants (All `8`):** `K95` (nucleophile), `E87` (general acid/base), `Y66` (oxyanion donor), `E86`, `E61C` (single backside maleimide handle, verified `min_Cys_Cys = 3.79 Å` on `az21_E61C`), `0` `mpnn3` mutations. Note on numbering: `res3` has `S53/S55` on `C_β2`, whereas `az21` carries `S53E/S55E` (`E53/E55`); mutations below are annotated on both `az21` and `res3` frames.

| # | Catcher ID | Diff from `az21_E61C` (`res3` frame) | `C_β2 (51–57)` | `β3 (76–80)` | `β4 (81–87)` | `q7.4` | Exact 106-aa Sequence |
|---:|---|---|---|---|---|---:|---|
| 1 | `res3_E61C` | `res3 + E61C` (baseline) | `SVSLSIE` (`-1`) | `TTKQG` | `NTVSAEE` (`-2`) | `-15.32` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQCIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES` |
| 2 | `az32_E61C` | `az32_qbal8 + E61C` (neutral β2/β4!) | `SVSLSIE` (`-1`) | `ITKQG` | `DTVSAEE` (`-3`) | `-8.33` | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVSLSIEVSQCIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES` |
| 3 | `az21_E61C` | `az21_qbal14 + E61C` | `SVELEIE` (`-3`) | `IKEQG` | `DEVEAEE` (`-5`) | `-7.33` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQCIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS` |
| 4 | `az21_D81N_E61C` | `D81N` (reverts `N81D`, keeps `E82/E84` + `IKEQG`) | `SVELEIE` (`-3`) | `IKEQG` | `NEVEAEE` (`-4`) | `-6.33` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQCIADKYKEYMEENFEIKEQGNEVEAEESKEQFIEKIKKFVEILKQS` |
| 5 | `az21_E55Q_E61C` | `E55Q` (`res3: S55Q`, breaks `R8→E55` sticky sink) | `SVELQIE` (`-2`) | `IKEQG` | `DEVEAEE` (`-5`) | `-6.33` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELQIEVSQCIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS` |
| 6 | `az21_D81N_E55Q_E61C` | `D81N + E55Q` (`res3: S55Q`, keeps `E82/E84` + `IKEQG`) | `SVELQIE` (`-2`) | `IKEQG` | `NEVEAEE` (`-4`) | `-5.33` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELQIEVSQCIADKYKEYMEENFEIKEQGNEVEAEESKEQFIEKIKKFVEILKQS` |
| 7 | `az21_E82Q_E61C` | `E82Q` (relieves β4 axial `-5` stress, keeps `E84/E86/E87` + `IKEQG`) | `SVELEIE` (`-3`) | `IKEQG` | `DQVEAEE` (`-4`) | `-6.33` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQCIADKYKEYMEENFEIKEQGDQVEAEESKEQFIEKIKKFVEILKQS` |
| 8 | `az21_E53Q_E55Q_D81N_E61C` | `E53Q + E55Q + D81N` (neutralizes `C_β2`, keeps `E82/E84/E86/E87` + `IKEQG`) | `SVQLQIE` (`-1`) | `IKEQG` | `NEVEAEE` (`-4`) | `-4.33` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVQLQIEVSQCIADKYKEYMEENFEIKEQGNEVEAEESKEQFIEKIKKFVEILKQS` |

### 2.4 Sprint 1 Execution Protocol (`scripts/r1_sprints/run_sprint1_denovo.py`)
1. **Stage 0 (`< 30 s` CPU, all `8` Catchers × `6` Tags = `48` pairs):** Compute `CamSol`, `q7.4/pI`, `ThermoMPNN-D` (Zone C masked: positions `51–57, 66, 76–87, 95`), `DH150mM` (`dh_max_neg_patch_A2`, `dh_tot_neg_patch_A2`), and `ProDy GNM` (`gnm_cleft_core_ratio`) on `res3`/`az21` apo/holo threaded backbones. Rank Catchers by `dh_max_neg_patch_A2 <= 580 Å²`; keep all `8` Catchers that clear `ThermoMPNN-D <= +1.21` (flagging `az21_E61C` / `res3_E61C` as explicit controls).
2. **Stage 1A — Bare Holo + Selectivity + `apo1x`/`apo2x` (`Chai-1` + `AF3` cached MSAs):**
   - Run `Chai-1` (`5` samples) on `apo1x` + top `24` (`Catcher × Tag`) pairs → drop any pair with `< 4/5` catalytic triad or `apo1x` misfold.
   - Run 3-seed `AF3` (`15` models) on surviving Catchers for `apo1x`, `apo2x` (verifying `max_ipSAE <= 0.05`, `min_Cys_Cys >= 3.6 Å`), and **selectivity decoys** (`tag_scr_v2 = GDQSEVVRYQSRTVSY`, `Myc_16`, `SpyTag003` — require `tag_scr_v2 <= 0.25`, `Myc_16 <= 0.25`, `SpyTag003 <= 0.05`).
   - Run Stage 1 CPU scorers (`pKAI`, `PROPKA3`, `pyKVFinder`, `PyWick`, `PackStat`, `3D-RISM`) on best holo CIFs → prune any `rism_Nwat_4A_nz > 0.58` or `pkai_pka_acid < 3.52`.
3. **Stage 1B — Multi-Host, Multi-End Anti-Overfitting Matrix (`sfGFP` N/C + `MBP` N/C):**
   - Take the top **`<= 8`** `(Catcher, T2_opt)` pairs (targeting ONE unified winning `T2_opt` across `4–5` Catchers!) and run 3-seed chimeric-MSA `AF3` (`WT_SFGFP_238` + `WT_MBP_370`, single-sided `GSG` spacer) on **ALL 4 host fusions** (`Tag–GSG–sfGFP`, `sfGFP–GSG–Tag`, `Tag–GSG–MBP`, `MBP–GSG–Tag`).
   - **Hard Pass:** `>= 13/15` (target `15/15`) catalytic orientation (`d_K95_D13 <= 4.0 Å`, `d_NC_tag <= 7.0 Å`, `0` Arm-2 ejection), `nontag_ipSAE <= 0.05`, and ALL 5 local host-integrity gates (`host_core_rmsd <= 1.5 Å`, `max_host_strand_CA_disp <= 2.0 Å`, `native_HB >= 90%`, `0` host-tail hijack).
4. **Stage 2 — `2 ns` Micro-MD Triage (`~3 min / cand` on RTX 4090 / A100):**
   - Run `2 ns` covalent `TI_ASP_4H` MD (`300 K`) + `2 ns` `apo_open` MD (`310 K` plain PBS) on all Stage-1B passers.
   - **Hard Advance:** `MD_2ns_waters_4A_nz <= 0.05`, `MD_2ns_p_shuttle >= 0.30` (confirming `d_glu_lys` recovered toward `<= 3.05 Å`!), `MD_2ns_p_dual_reach >= 0.50`, `MD_0_2ns_p_open >= 0.50`, `MD_0_2ns_d_wall_min >= 9.96 Å`.
5. **Stage 3 — Finalist Validation (`5` De Novo Low-Risk Workhorse Slots):**
   - Run `20 ns × 3` independent `TI_ASP_4H` MD + `50 ns` plain-PBS `apo` MD at **BOTH `pH 5.5` and `pH 7.4`** (verifying `p_shuttle >= 0.45`, `waters_4A_nz <= 0.05`, `p_open >= 0.60`, `n_HB_b3b4 >= 2.5`) on the top `5` Catchers + `1` universal-loop candidate (verified on `sfGFP-172` + intact **2-chain dimeric `1HZH` Fc `H+K`** for Upside slot `G19`).

---

## 3. Sprint 2 — `PF01345` `0 cis-Pro` Dry-Pocket Linear Widening + Atomic-Safe `t5_r8` Maturation

### 3.1 Existing Dataset Audit & Widening Rationale
Direct audit of `work:<DATA_ROOT>/peptide_tag/data_track5_natural_backup/natural_backup_pfams_candidates.json` (`22` entries from the old `max_hits = 60` InterPro pull; `187` cached PDBs in `afdb_cache/`) and [`partB_track5/tier1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partB_track5/tier1_summary.tsv) proved two critical facts:
1. **3 of the 6 driest (`rASA <= 0.03`) `PF01345` hits had an obligate *cis*-Proline at Tag position 9:** `A0A016QLI0_478` (`t5_r8`, `ω = -2.5°`), `A0A0A2X7A7_458` (`ω = +0.1°`), and `A0A016QLI0_204` (`ω = -3.8°`), whereas `A0A0C1DEH7_107` (`0` Pro), `A0A0D0GDP5_217` (`0` Pro), and `A0A016QLQ3_546` (`Pro9 ω = +174.3°`, *trans*) had `0` *cis*-Prolines.
2. **All `14` remaining `t5_r9..t5_r22` entries from the `max_hits = 60` pull failed Tier 1** (`PF24346` was unlidded `rASA = 0.12–0.23`; `PF01345` entries failed `holo_n_triad_pass` or `apo2x` dimerization). Widening `PF01345` pagination `15×` (`max_hits = 1000`, `pages <= 40`) while enforcing `0 cis-Pro` + `>= 4` apolar lid contacts upfront yields clean monomeric natural linear Catchers directly into our `100×` faster triage funnel.

### 3.2 `PF01345` `0 cis-Pro` AFDB Mining Script Spec (`scripts/r1_sprints/mine_pf01345_zero_cispro.py`)
- **Reuse Cache:** Read/write AFDB PDBs directly in `work:<DATA_ROOT>/peptide_tag/data_track5_natural_backup/afdb_cache/` (`187` PDBs already cached; never re-download existing files). Exclude previously failed `(uniprot, dom_start)` pairs from `t5_r9..t5_r22` unless explicitly re-audited.
- **InterPro Query:** `PF01345` ONLY (drop unlidded `PF24346` and `PF19407`!), `page_size = 100`, `pages <= 40`, `max_hits = 1000`, `full_len <= 1500`, `70 <= dom_len <= 130`, exclude `streptococc`, `lactobacill`, `staphylococc`.
- **Hard Geometric & Sequence Pre-Filters (on intact AFDB PDB, CPU `< 0.2 s / domain`):**
  1. **HARD `0 cis-Pro` Gate:** For every residue `k` in the extracted Tag (`eff_start .. eff_start + tag_len - 1`) with `resname == PRO`, compute peptide dihedral `ω(Cα_{k-1}, C_{k-1}, N_k, Cα_k)` on the intact AFDB PDB. **HARD REJECT if `|ω| <= 90°`** (prefer `|ω| >= 150°` and `<= 1` total internal Pro in Tag).
  2. **Triad & Burial Gate:** `d(Lys_NZ, Asx_CG) <= 4.2 Å`, `d(acid_O, Lys_NZ) <= 4.5 Å`, `d(acid_O, Asx_CG) <= 4.5 Å`, **`AFDB mean_triad_rASA <= 0.05`**.
  3. **Apolar Lid Gate:** **`>= 4` non-triad hydrophobic heavy atoms** (`C/S` of `A,V,I,L,M,F,W,Y,P`) within `<= 4.5 Å` of `Lys_NZ` or `Asx_CG` (eliminates unlidded water-flooding pockets before AF3).
  4. **Size, Cys & FTO Gate:** `L_c in [88, 112] aa`, `L_t in [12, 16] aa`, `0 Cys` in both Catcher and Tag, `max_blacklist_catcher_id < 0.30` (target `< 0.25`), `max_blacklist_tag_id < 0.45`, `0` N-glycan sequons (`N-X-[S/T]`, `X != P`), `split_mode in {N_tag, C_tag}`.
  5. **Diversity Clustering:** Cluster surviving `PF01345` Catchers at `70%` sequence identity (`MMseqs2` or pairwise NW) to prevent redundant paralogs from hogging slots.
- **Verified Funnel Throughput:**
  - **AFDB Hard Filter → Top `50–100` diverse `0 cis-Pro` hits** →
  - **Stage 0 (`< 1 s`, CPU):** `CamSol_min7 >= -0.53`, `CamSol_intrinsic >= 0.218`, `q7.4 in [-12, -2.5]`, `pI <= 5.68`, `DH150mM <= 580 Å²`, `ProDy gnm_cleft_core_ratio <= 1.22`, `ProteinMPNN_NLL_res >= 1.50` → **Top `15–20`** →
  - **Stage 1 (`~1.5 min`, cached `Chai-1` + `AF3` + CPU):** `Chai-1` `>= 4/5` triad → `AF3` (`holo`, `apo1x`, `apo2x`) requiring `holo >= 13/15` triad, `holo med_ipSAE >= 0.65`, `apo1x pLDDT >= 90`, `apo2x max_ipSAE <= 0.05` & `max_ipTM <= 0.30` → `PROPKA3` (`propka_pka_acid >= 5.20`, `propka_dG_pH74_gated <= 5.55`), `pyKVFinder` (`kv_vol_6A_nz <= 2.42 Å³`), `PackStat >= 0.643`, **`3D-RISM rism_Nwat_4A_nz <= 0.140`** → **Top `6–8`** →
  - **Stage 1B Multi-Host Check:** Verify top `6–8` on `sfGFP` N/C + `MBP` N/C (all 5 local host-integrity gates + `nontag_ipSAE <= 0.05`) + screen `2–3` exposed backside single-Cys sites per hit (`nb8 <= 7`, `d_tag >= 12 Å`, `d_triad >= 14 Å`, `apo2x max_ipSAE <= 0.05`, `min_Cys_Cys >= 3.6 Å`) →
  - **Stage 2 (`2 ns` covalent `TI_ASN_5H` micro-MD, `~3 min`):** Require `MD_2ns_waters_4A_nz <= 0.05`, `MD_2ns_p_dual_reach >= 0.10`, `core_rmsd <= 1.45 Å` → **Top `2–3` independent monomeric *cis*-Pro-free natural linear Catchers** →
  - **Stage 3 (`20 ns × 3` `TI_ASN_5H` + `50 ns` `pH 5.5/7.4` apo MD):** Lock `PF01345_hit2_Cys` and `PF01345_hit3_Cys` (and optional `<= 92 aa` compact hit for Upside `G20`).

### 3.3 Atomic-Safe `t5_r8` Maturation Panel (`8` Catcher Variants × `5` Tag Variants)
**Atomic Protection Rules (Verified Directly on `t5_r8` Holo CIF & `AF-A0A016QLI0-F1-model_v6.pdb`):**
- **IMMUTABLE (NEVER mutate):** `Tag K5` (nucleophile, `rASA = 0.005`), `Tag P11` (`90.2%` buried core kink, `rASA = 0.098`, anchors `T12/R13` clasp), `Catcher D29` (general acid, unless testing `N88D/D29E` Upside `G19`), `Catcher N88` (except Upside `G19`).
- **TRAP GUARD #1 (`Tag E2`):** `E2` forms a **`2.76 Å` direct salt bridge to `Catcher R15`**. **NEVER mutate `Tag E2K/R` uncoupled** — ONLY test `Tag E2K` coupled with `Catcher R15E` (`t5_r8_swapR15E_rimA_S50C`)!
- **TRAP GUARD #2 (`Tag P9`):** `Ser8–Pro9` is an obligate native *cis*-Pro (`ω = -2.5°` AFDB / `-9.2°` AF3). Do NOT blindly mutate `P9` in the low-risk maturation set (let Sprint 2's `0 cis-Pro` `PF01345` widening supply naturally *cis*-Pro-free orthologs!).
- **#1 SAFE STEERING SITE (`Tag E10`):** `rASA = 0.572`, **`0` Catcher contacts `<= 4.0 Å`** → immediate `E10K` / `E10R` electrostatic steering!

#### Exact `t5_r8` Tag Variants (`L = 13 aa`, `0 Cys`)
| Tag ID | Mutations | Exact 13-aa Sequence | `q7.4` | Pairing Rule |
|---|---|---|---:|---|
| `t5_WT` | — | `PELLKTVSPEPTR` | `-0.20` | WT baseline (`G09` & control) |
| `t5_E10K` | `E10K` | `PELLKTVSPKPTR` | `+1.80` | Pairs with `t5_r8_WT_Cys` & `rimA`/`rimB` |
| `t5_E10R` | `E10R` | `PELLKTVSPRPTR` | `+1.80` | Pairs with `t5_r8_WT_Cys` & `rimA`/`rimB` |
| `t5_E2K_E10K` | `E2K/E10K` | `PKLLKTVSPKPTR` | `+3.80` | **COUPLED ONLY** with `t5_r8_swapR15E_rimA_Cys` |
| `t5_P1A_E10K` | `P1A/E10K` | `AELLKTVSPKPTR` | `+1.80` | Optional C-term fusion anti-`Gly–Pro1` *cis* guard |

#### Exact `t5_r8` Catcher Panel (`8` Variants, `L = 106 aa`, `1` Backside Cys Each)
All surface rim steering sites (`S19, R20, T95, T99`, with backup pool `A33, T39, A52`) and all `4` backside Cys handles (`S50C`, `E60C`, `Q49C`, `A63C`) were atomically verified on `t5_r8_A0A016QLI0_478_holo` (`nb8 <= 7`, `d_tag = 10.0–17.1 Å`, `d_triad = 14.4–26.1 Å`) and MUST pass **`ThermoMPNN-D_epistatic <= +1.21 kcal/mol`** before GPU folding. Once Step 1 locks the best single-Cys site among `{S50C, E60C, Q49C, A63C}` via 3-seed WT-MSA AF3 (`holo med_ipSAE >= 0.65`, `apo2x <= 0.05`, `min_Cys_Cys >= 3.6 Å`), propagate that exact winning Cys handle onto Variants `5–8`.

| # | Catcher ID | Mutations (vs `t5_r8_WT`) | `q7.4` | Target Purpose & Gate | Exact 106-aa Sequence (shown with `S50C` default) |
|---:|---|---|---:|---|---|
| 1 | `t5_r8_WT_S50C` | `S50C` (`nb8=5, d_tag=15.8, d_tri=14.4 Å`) | `-3.28` | Primary Cys verification (3-seed WT-MSA AF3 + `min_Cys_Cys >= 3.6 Å`) | `PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGQCGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISTELPTPLPSNEV` |
| 2 | `t5_r8_WT_E60C` | `E60C` (`nb8=7, d_tag=14.4, d_tri=19.1 Å`) | `-2.28` | Cys comparison #2 | `PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLCALAPGETRTFTVTAKVSERAVDGESLKNTFNLISTELPTPLPSNEV` |
| 3 | `t5_r8_WT_Q49C` | `Q49C` (`nb8=5, d_tag=17.1, d_tri=14.8 Å`) | `-3.28` | Backside Cys backup #1 (furthest from Tag) | `PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGCSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISTELPTPLPSNEV` |
| 4 | `t5_r8_WT_A63C` | `A63C` (`nb8=6, d_tag=11.6, d_tri=21.9 Å`) | `-3.28` | Backside Cys backup #2 (furthest from triad) | `PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALCPGETRTFTVTAKVSERAVDGESLKNTFNLISTELPTPLPSNEV` |
| 5 | `t5_r8_rimA_Cys` | `S19D/R20E/T95E` + best Cys | `-7.27` | `k_on` rim steering #1 (`q7.4 → -7.3`), paired with `t5_E10K/R` | `PVAQGETLTYTLKVRNPYDEPLTGVTVQDPLPAHVDFVTASGGGIAGGQCGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISEELPTPLPSNEV` |
| 6 | `t5_r8_rimB_Cys` | `S19D/R20E/T95E/T99D` + best Cys | `-8.27` | `k_on` rim steering #2 (`q7.4 → -8.3`), paired with `t5_E10K/R` | `PVAQGETLTYTLKVRNPYDEPLTGVTVQDPLPAHVDFVTASGGGIAGGQCGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISEELPDPLPSNEV` |
| 7 | `t5_r8_swapR15E_rimA_Cys` | `R15E/R20E/T95E` + best Cys | `-8.27` | Coupled charge-swap (`Catcher R15E + Tag E2K/E10K`, `q_cat=-8.3, q_tag=+3.8`) | `PVAQGETLTYTLKVENPYSEPLTGVTVQDPLPAHVDFVTASGGGIAGGQCGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISEELPTPLPSNEV` |
| 8 | `t5_r8_N88D_Cys` | `N88D` (+ optional `D29E` sub-variant) + best Cys | `-4.28` | **UPSIDE ONLY (`G19`):** Lys-Asp chemistry upgrade; **STRICTLY GATED** by `2 ns` & `20 ns` `TI_ASP_4H` MD (`waters <= 0.05`, `p_shuttle >= 0.25`, `p_dual_reach >= 0.40`) | `PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGQCGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKDTFNLISTELPTPLPSNEV` |

---

## 4. Target Round 1 `<= 20`-Gene Single-Optimal-Terminus Order Sheet Template (AA-Only)

Per PI Directives (`2026-12-15`, [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) & [`audit_synthesis_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/audit_synthesis_2026-12-15.md) Addendum):
- **AA Sequences ONLY** (ZERO DNA / codon optimization).
- **Single-Optimal-Terminus Wet-Lab Reporters** (no duplicate N+C wet-lab reporter genes, no dual-tag coupling; every ordered Tag+Catcher still computationally verified across **BOTH N/C `sfGFP` AND N/C `MBP`** with `nontag_ipSAE <= 0.05` & all 5 local host-integrity gates!).
- **Strict `>= 10 / 20` Low-Risk Beat-Spy Termini Workhorse Catchers** balanced **`5:5` (`PF01345` : De Novo `res3`/`az21`/`az32`)**, plus `4` controls, `3–4` experimental single-tag reporters, and `2–3` upside shots = **`20` genes total**.

| Slot(s) | Count | Category | Gene Slot Assignment | Wet-Lab Terminus & Role | Hard Promotion Gate |
|---|---:|---|---|---|---|
| `G01–G02` | `2` | **Positive Control Catchers** | `G01`: `SpyCatcher003_S49C` (`116 aa`)<br>`G02`: `DogCatcher_Cys` (`107 aa`, verified single-Cys) | Baselines (linear vs hairpin) | Verified canonical AA + `0` extra Cys |
| `G03–G04` | `2` | **Positive Control Single-Tag Reporters** | `G03`: `SpyTag003–GSG–sfGFP`<br>`G04`: `sfGFP–GSG–DogTag` *(or `MBP–GSG–DogTag`)* | Single unobstructed optimal terminus per control | `>= 13/15` cat, 5-pt host integrity PASS |
| `G05–G07` *(+ opt `G08`)* | `3–4` | **Experimental Single-Tag Reporters** | `G05`: `T2_opt–GSG–sfGFP` *(or `sfGFP–GSG–T2_opt`, single winning end)*<br>`G06`: `t5_r8_optTag–GSG–sfGFP` *(N-term for `N_tag`)*<br>`G07`: `PF01345_hit2_Tag–GSG–sfGFP` *(N-term)*<br>`G08` *(opt)*: `PF01345_hit3_Tag–GSG–sfGFP` *(or `T2_WT–GSG–sfGFP`; if `3` reporters used, `G08` becomes 3rd Upside Catcher)* | 1 simple single-tag reporter per tag family (zero dual-tag coupling) | **Multi-host anti-overfitting PASS** on BOTH N/C `sfGFP` & `MBP` (`nontag_ipSAE <= 0.05`, 5-pt integrity PASS); cross-reactivity `<= 0.05` vs `Spy003`/`Dog` |
| `G09–G13` | `5` | **Low-Risk Workhorse Catchers — `PF01345` Linear (`5` slots)** | `G09`: `t5_r8_WT_Cys` *(0-risk natural baseline; paired w/ `t5_E10K` if cross-active, else `t5_WT`)*<br>`G10`: `t5_r8_rimA/B_Cys` *(electrostatic `k_on` steered)*<br>`G11`: `t5_r8_swapR15E_Cys` *(or 2nd rim variant)*<br>`G12`: `PF01345_hit2_WT_Cys` *(**`0 cis-Pro`**)*<br>`G13`: `PF01345_hit3_WT_Cys` *(**`0 cis-Pro`**, or `hit2_rim_Cys`)* | Beat-Spy termini linear workhorses (`10.0–11.1 kDa`, `0` FTO) | Stage 0–3 PASS: `0 cis-Pro` (`G12–G13`), `rism <= 0.14`, `apo2x <= 0.05`, `min_Cys_Cys >= 3.6 Å`, `20 ns × 3 TI_ASN`: `waters <= 0.05`, `p_shuttle >= 0.06` |
| `G14–G18` | `5` | **Low-Risk Workhorse Catchers — De Novo `res3`-Core (`5` slots)** | `G14`: `az32_E61C` *(neutral β2/β4, `q=-8.3`)*<br>`G15`: `az21_E61C` *(proven `pH 5.5/7.4` open, paired w/ `T2_opt`)*<br>`G16`: `az21_mildB4_win1_E61C` *(best Sprint 1 surgical trim, e.g. `D81N_E55Q`)*<br>`G17`: `az21_mildB4_win2_E61C` *(2nd Sprint 1 surgical trim, e.g. `E82Q` or `E53Q_E55Q_D81N`)*<br>`G18`: `res3_E61C` *(native cleft baseline if apo passes, else 3rd surgical trim)* | Beat-Spy de novo workhorses (`106 aa`, `100%` FTO-clean, `0` `mpnn3`) | Stage 0–3 PASS: `dh_max_neg_patch <= 580 Å²`, `tag_scr_v2 <= 0.25`, `15/15` cat on `sfGFP` & `MBP` N/C, `20 ns × 3 TI_ASP_4H`: `p_shuttle >= 0.45`, `waters <= 0.05`, `50 ns pH 5.5/7.4` `p_open >= 0.60` |
| `G19–G20` *(+ opt `G08`)* | `2–3` | **Higher-Upside Shots** | `G19`: `az21_univ_loop_E61C` *(universal backside exit clearing `sfGFP-172` + dimeric `1HZH` Fc `H+K` + N/C)*<br>`G20`: `t5_r8_N88D_Cys` *(Lys-Asp chemistry upgrade; fallback: `<= 92 aa` monomeric `0 cis-Pro` `PF01345` compact hit)* | Round 2 bridge (loop + size + chemistry upside) | `G19`: intact 2-chain dimeric `1HZH` `H+K` + `sfGFP-172` 5-pt PASS. `G20`: `TI_ASP_4H` `p_shuttle >= 0.25, waters <= 0.05` (or `apo2x <= 0.05` for compact `PF01345`) |
| **TOTAL** | **`20`** | — | **`4` Controls + `3–4` Exp Reporters + `10` Low-Risk Workhorses (`5:5`) + `2–3` Upside Shots** | **AA-Only (`0` DNA)** | Final fresh-memory `gemini-4-carbon-high` audit sign-off |

---

## 5. Mandatory Neon-Specified Real-Artifact Dry-Test Assertions for `Coder`

Before **ANY** production GPU launch (AF3, Chai-1, or micro-MD), `Coder` (`Model="flash"`) MUST execute these `6` real-artifact dry tests on actual files on disk and return raw measured numbers to `Main`/`Auditor` (ZERO mocked inputs, ZERO invented pass criteria):

### Sprint 1 Dry Tests (`S1.1–S1.3`)
- **`S1.1` — Sequence, Numbering, Single-Cys & Zone-C Mask Integrity (Real Panel + Real PDBs):**
  - **Input:** All `8` Sprint 1 Catchers × `6` Tags (`§2.2–2.3`) + real `res3`/`az21` holo CIFs from `<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/`.
  - **Pass Assertions:**
    1. Every Catcher has `len == 106`, `seq.count('C') == 1`, `seq[60] == 'C'` (`E61C`), `seq[65] == 'Y'` (`Y66`), `seq[86] == 'E'` (`E87`), `seq[94] == 'K'` (`K95`), `0` `N-X-[S/T]` sequons. Every Tag has `len == 16`, `seq.count('C') == 0`, `seq[12] == 'D'` (`D13`).
    2. Chimeric host-fusion builder emits **single-sided** `GSG` ONLY (`len(Tag–GSG–sfGFP) == 16 + 3 + 238 = 257`; `len(sfGFP–GSG–Tag) == 257`; `len(Tag–GSG–MBP) == 16 + 3 + 370 = 389`; `len(MBP–GSG–Tag) == 389`); assert ZERO `GS...GS` flanking on free termini.
    3. `ThermoMPNN-D` Zone-C mask explicitly excludes `{51..57, 66, 76..87, 95}`; confirm `az32_E61C` and `az21_D81N_E55Q_E61C` return finite `ddG` values (`<= +1.21 kcal/mol`) and runtime `<= 1.0 s / struct`.
- **`S1.2` — Stage 0 `DH150mM` + `ProDy GNM` + `CamSol` Discrimination Control (Real `res3` vs `az21` vs `v43_bb03` CIFs):**
  - **Input:** Real AF3 `apo1x` CIFs of `res3` (clean control), `az21` (sticky positive control), and `v43_bb03` (collapsed trap control) from `master_benchmark_manifest.json`, plus threaded `az21_D81N_E55Q_E61C` and `az21_E53Q_E55Q_D81N_E61C`.
  - **Pass Assertions:**
    1. `DH150mM` reproduces verified separation: `dh_max_neg_patch_A2(res3) <= 560 Å²` (`547.7 Å²` ref) vs `dh_max_neg_patch_A2(az21) >= 820 Å²` (`868.7 Å²` ref), AND surgical trim `az21_E53Q_E55Q_D81N_E61C` drops `dh_max_neg_patch_A2` by `>= 250 Å²` below `az21_E61C`.
    2. `ProDy GNM` reproduces `gnm_cleft_core_ratio(res3) <= 0.75` (`0.671` ref) and `gnm_cleft_core_ratio(az21) <= 0.80` (`0.742` ref) vs `gnm_cleft_core_ratio(v43_bb03) >= 1.20` (`1.290` ref).
    3. Verify banned `Rosetta BUNS` is NOT invoked anywhere in the Stage 0/1 pipeline (`assert "buns" not in stage0_1_metrics`).
- **`S1.3` — Stage 1 & 2 Dry-Run Smoke + 5-Point Host-Integrity Negative Control (Real Artifacts):**
  - **Input:** (a) Real `az21__sfGFP_Nterm_stem20` CIF from `work:<DATA_ROOT>/peptide_tag/option1/specD_partD1/` (known Arm-2 ejection `d_NC_tag = 29–41 Å`) as **negative control**; (b) real `az21_az18_qbal14__holo` CIF (`d_K95_D13 <= 4.0 Å`, `d_NC_tag <= 7.0 Å`) as **positive control**; (c) 100-step (`0.2 ps`) OpenMM `TI_ASP_4H` + `apo_open` topology/energy dry test on `az21_D81N_E55Q_E61C + T2_Q14K_Q16K`.
  - **Pass Assertions:**
    1. Scorer **REJECTS** `az21__sfGFP_Nterm_stem20` (`d_NC_tag > 15 Å`, `cat_pass == 0`) and **PASSES** `az21__holo` (`cat_pass == 1`, `pkai_pka_acid >= 4.0`, `rism_Nwat_4A_nz <= 0.58`).
    2. 5-point host-integrity validator runs cleanly on real `sfGFP` & `MBP` CIFs, outputting all 5 required columns (`host_core_rmsd`, `max_host_strand_CA_disp`, `flanking_CA_gap`, `native_HB_pct`, `host_tail_hijack`, `nontag_ipSAE`).
    3. OpenMM `TI_ASP_4H` dry test verifies exact covalent `K95:NZ–D13:CG` bond (`1.45–1.60 Å`), `0` NaN energies, `0` disallowed `MC` non-covalent trajectories generated.

### Sprint 2 Dry Tests (`S2.1–S2.3`)
- **`S2.1` — `PF01345` `0 cis-Pro` Dihedral & Apolar Lid Real-Artifact Filter Test:**
  - **Input:** Existing `work:<DATA_ROOT>/peptide_tag/data_track5_natural_backup/afdb_cache/` PDBs for **`A0A016QLI0` (`ds=478`, `t5_r8`)**, **`A0A0A2X7A7` (`ds=458`)**, **`A0A0C1DEH7` (`ds=107`)**, **`A0A0D0GDP5` (`ds=217`)**, and **`A0A016QLQ3` (`ds=546`)**.
  - **Pass Assertions:**
    1. `mine_pf01345_zero_cispro.py` measures exact Tag Proline `ω` angles within `±2°` of verified truth and **HARD REJECTS** `A0A016QLI0_478` (`P9 ω ≈ -2.5°`) and `A0A0A2X7A7_458` (`P9 ω ≈ +0.1°`) with reason `CIS_PRO_TAG`.
    2. Same filter **PASSES** `0`-Pro `A0A0C1DEH7_107` (`pros=[]`) and `A0A0D0GDP5_217` (`pros=[]`) AND **PASSES** *trans*-Pro `A0A016QLQ3_546` (`P9 ω ≈ +174.3°`, `|ω| > 90°`), confirming it kills *cis*-Pro without falsely killing *trans*-Pro.
    3. Apolar lid counter confirms `>= 4` non-triad hydrophobic heavy atoms within `<= 4.5 Å` of `NZ/CG` on `A0A016QLI0_478` (`rASA = 0.005`) and rejects unlidded `PF24346` (`A0A066WSJ8_328`, `rASA = 0.119`).
- **`S2.2` — `t5_r8` Atomic Protection & Chemistry-Calibrated `pKAI/PROPKA3` Gate Test:**
  - **Input:** All `8` Sprint 2 `t5_r8` Catchers × `5` Tags (`§3.3`) + real `t5_r8_A0A016QLI0_478_holo` CIF (`work:<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo/seed-101_sample-0/...model.cif`).
  - **Pass Assertions:**
    1. Automated sequence guard **ASSERTS** `Tag[4] == 'K'` (`K5`), `Tag[10] == 'P'` (`P11`), and **RAISES `ValueError`** if any pairing combines `Tag E2K/R` with wild-type `Catcher R15` (uncoupled `E2K + R15` clash guard!).
    2. Chemistry-calibrated Stage 1 `pKa` gate **PASSES** real `t5_r8` holo CIF (`propka_pka_acid ≈ 5.83 >= 5.20`, `propka_dG_pH74 ≈ 3.50 <= 5.55`, `rism_Nwat_4A_nz ≈ 0.000 <= 0.140`) — proving `PF01345` Asp-acid hits are NOT falsely killed by raw `pkai_pka_acid = 1.34`.
    3. `ThermoMPNN-D` (Zone C masked: `D29`, `N88`, `R15` + direct tag-contact shell) verifies `t5_r8_rimA_S50C`, `t5_r8_rimB_S50C`, and `t5_r8_WT_{S50C,E60C,Q49C,A63C}` return finite `ddG <= +1.21 kcal/mol`, `q7.4(rimA) ≈ -7.3`, `q7.4(rimB) ≈ -8.3`, and `dh_max_neg_patch_A2 <= 580 Å²`.
- **`S2.3` — `PF01345` `TI_ASN_5H` & `t5_r8_N88D` `TI_ASP_4H` Topology Dry Test:**
  - **Input:** Real `t5_r8` holo CIF (`TI_ASN_5H`) and threaded `t5_r8_N88D_S50C` (`TI_ASP_4H`).
  - **Pass Assertions:**
    1. `TI_ASN_5H` builds exact covalent `Tag_K5:NZ–Catcher_N88:CG` tetrahedral intermediate (`1.45–1.60 Å`) with `D29` protonated (`ASH`), runs 100 steps (`0.2 ps`) with finite PE and `0` NaNs.
    2. `TI_ASP_4H` builds exact covalent `Tag_K5:NZ–Catcher_D88:CG` (`t5_r8_N88D_S50C`), runs 100 steps (`0.2 ps`) with finite PE, and enforces the strict Upside-only gate (`p_shuttle >= 0.25`, `waters_4A_nz <= 0.05` before `G20` eligibility).
