# Evidence Dossier A — 3 New De Novo Finalists (`2026-12-18`)

**Scope:** Raw-file-verified dossier for `w10c_L104_61`, `L104_b11_L104_216_w10d_2`, and `L108_b5_L108_13_w10d_12` queried directly from `work:<DATA_ROOT>/peptide_tag/runs/`. Unexecuted checks are marked **`MISSING / NOT YET RUN`** (live Colab jobs marked **`RUNNING ON COLAB`**).

## 0. Authoritative Source Paths on `work`

| Candidate (Short ID) | Stage-1A v2.1 JSON/TSV & Manifest on `work` | AF3 Preds & MD Runs Dir on `work` |
| --- | --- | --- |
| **`w10c_L104_61`** (`...L104_61_generated_prep_w10b_4`, GOLD-locked) | `<DATA_ROOT>/peptide_tag/runs/wave10c_reharvest_2026-12-18/stage1a_v21_wave10c.json` (`.tsv`) · `wave10b_af3_manifest.json` | `af3_preds`: `.../wave10c_reharvest_2026-12-18/af3_preds/w10b_out_L104_b2_inference_samples_w10_backfill_L104_61_generated_prep_w10b_4__*` · `md`: `<DATA_ROOT>/peptide_tag/runs/fasttrack_b1_md_2026-12-18/` |
| **`L104_b11_L104_216_w10d_2`** (`...L104_216_generated_prep_w10d_2`) | `<DATA_ROOT>/peptide_tag/runs/wave10g_reharvest_2026-12-18/wave10g_a_stage1a_v21.json` (`.tsv`) · `wave10d_af3_manifest.json` | `af3_preds`: `.../wave10g_reharvest_2026-12-18/af3_preds/w10d_out_L104_b11_inference_samples_w10_backfill_L104_216_generated_prep_w10d_2__*` · `md`: `<DATA_ROOT>/peptide_tag/runs/wave10g_stage2_md_2026-12-18/` |
| **`L108_b5_L108_13_w10d_12`** (`...L108_13_generated_prep_w10d_12`) | `<DATA_ROOT>/peptide_tag/runs/wave10f_reharvest_2026-12-18/wave10f_a_stage1a_v21.json` (`.tsv`) · `wave10d_af3_manifest.json` | `af3_preds`: `.../wave10f_reharvest_2026-12-18/af3_preds/w10d_out_L108_b5_inference_samples_w10_backfill_L108_13_generated_prep_w10d_12__*` · `md`: `<DATA_ROOT>/peptide_tag/runs/wave10f_stage2_md_2026-12-18/` |

---

## 1. Sequences, Catalytic Triad, Sequence Motifs & Static Solubility

**Exact AA Sequences (1-based triad indices from `wave10b_af3_manifest.json` / `wave10d_af3_manifest.json`):**
- **`w10c_L104_61`** (`104 aa`, `alpha_beta`, `Lys-Asp`, Triad `K66(A) / E41(A) / D8(B)`):
  - **Catcher:** `MREEVFELTFEGDELVLSHEGKEIARFPVDASNPESVLEAELKAMEKIAEWLASNYPPGTEIRLVKVVPDTPEAISIARKALEYLKRLLEERGYRVVGTELKTY`
  - **Tag (`14 aa`):** `MLRVILVDAEIKKA`
- **`L104_b11_L104_216_w10d_2`** (`104 aa`, `all_alpha`, `Lys-Asp`, Triad `K57(A) / E39(A) / D8(B)`):
  - **Catcher:** `SEKQRIIDELLEHGKGTISAELMVELIKRYGVKGLAEFEAEIALEVLRREPDAVFVKVFPDTSKASPEVQAIMKQIRDEFIAIMRAKGYKVTQVSDTEVEITYR`
  - **Tag (`14 aa`):** `MKVYTLIDALIKKL`
- **`L108_b5_L108_13_w10d_12`** (`108 aa`, `all_alpha`, `Lys-Asp`, Triad `K97(A) / E79(A) / D8(B)`):
  - **Catcher:** `SAQQQAIKAFARKFVEEFVSSRVFANREEALAAIEAEGYAYFDMNDPRERALFREAAIRFLKDEAKLSDDEAEAVVDVELEAVDAVLAADPDAHVLKAVPKSFLKYVP`
  - **Tag (`14 aa`):** `MKTVVIFDFEVKKA`

| Metric (Catcher / Tag) | `w10c_L104_61` | `L104_b11_L104_216_w10d_2` | `L108_b5_L108_13_w10d_12` |
| --- | --- | --- | --- |
| `L_c / L_T` & Fold | `104 / 14` (`alpha_beta`) | `104 / 14` (`all_alpha`) | `108 / 14` (`all_alpha`) |
| `q7.4_C / q7.4_T` & `pI_C / pI_T` | `-7.17 / +0.80` · `4.48 / 9.09` | `-3.17 / +1.80` · `4.97 / 9.91` | `-8.16 / +0.80` · `4.36 / 9.00` |
| `KE% / Arg%` (Catcher) | `24.04% / 6.73%` (`7 Arg`) | `22.12% / 6.73%` (`7 Arg`) | `18.52% / 6.48%` (`7 Arg`) |
| `His` count & 1-idx pos (C / T) | `1` (`H19`) / `0` | `1` (`H13`) / `0` | `1` (`H94`) / `0` |
| `Cys / NG / NS / DG / DS` (C / T) | `0 / 0 / 0 / 0 / 0` (both) | `0 / 0 / 0 / 0 / 0` (both) | `0 / 0 / 0 / 0 / 0` (both) |
| `Dibasic` (C / T) | `RK@79, KR@86` / `KK@12` | `KR@28, RR@48` / `KK@12` | `RK@12` / `KK@12` |
| `N-glycan / Furin` (C / T) | `0 / 0` (both) | `0 / 0` (both) | `0 / 0` (both) |
| `A3D_noncleft_max` (`apo1x`) | `0.0645` | `0.1332` | `0.1657` |
| `CamSol_min7` | `-0.3357` | `-0.5929` (`camsol_warn=True`) | `-0.3083` |
| `DH150mM` max neg / pos (`Å²`) | `25.86 / 0.00` | `23.54 / 20.02` | `112.35 / 36.02` |
| `ThermoMPNN-D` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` |

---

## 2. AF3 `3-Seed` (`15`-Model, `0-MSA`) Metrics

*(Computed directly over all `15` models [`seeds 101, 202, 303 × samples 0..4`] on disk + `stage1a_v21_*.json`; `p0b_dgap_med` / `core_nnHB_med` from `score_v21_pipeline.compute_pillar0b_apo1x_deltagap`.)*

| Metric | `w10c_L104_61` | `L104_b11_L104_216_w10d_2` | `L108_b5_L108_13_w10d_12` |
| --- | --- | --- | --- |
| `holo_ipSAE` (`mean / C2T_min_mean / max_all`) | `0.6777 / 0.1598 / 0.7819` (`sd=0.0521`) | `0.8816 / 0.3325 / 0.8980` (`sd=0.0076`) | `0.8819 / 0.3401 / 0.8997` (`sd=0.0083`) |
| `holo_ipTM` (`15-model mean / min / max`) | `0.8260 / 0.7900 / 0.8600` | `0.8940 / 0.8900 / 0.9100` | `0.8973 / 0.8900 / 0.9100` |
| `triad_CA_pLDDT` (`mean / min / max`; `all-atom`) | `95.42 / 93.93 / 96.47` (`91.58`) | `97.98 / 97.62 / 98.35` (`95.91`) | `98.58 / 98.26 / 98.80` (`96.36`) |
| `triad CA pLDDT` per residue (`K / E / D`) | `97.16 / 97.59 / 91.51` | `98.82 / 98.74 / 96.38` | `98.95 / 98.80 / 97.99` |
| `d(Lys_NZ, Asp_CG)` `15` models (`mean / min / max Å`) | `3.389 / 3.200 / 4.598` | `2.935 / 2.852 / 2.995` | `3.255 / 2.747 / 3.663` |
| `d(NZ, CG)` all `15` values (`Å`) | `3.214, 3.366, 3.337, 3.284, 3.320, 3.334, 3.222, 3.240, 3.268, 3.249, 3.200, 3.276, 3.390, 3.535, 4.598` | `2.967, 2.897, 2.995, 2.994, 2.852, 2.925, 2.947, 2.931, 2.935, 2.933, 2.961, 2.978, 2.858, 2.939, 2.908` | `3.421, 3.106, 3.344, 3.005, 2.748, 3.663, 3.632, 3.408, 3.376, 3.564, 3.208, 3.284, 2.966, 3.352, 2.747` |
| `apo1x pTM` (`15-model mean / med / min / max`) | `0.7720 / 0.7700 / 0.7600 / 0.7900` | `0.7307 / 0.7200 / 0.7200 / 0.7700` | `0.7513 / 0.7600 / 0.7200 / 0.7800` |
| `Pillar 0b` (`dgap_med / wHB_core / core_nnHB / pass`) | `-1.138 Å / 2.0 / 3.0 / False (0/15)` | `-0.642 Å / 1.0 / 3.0 / False (0/15)` | `-1.003 Å / 3.0 / 4.0 / False (0/15)` |
| `apo2x` (`ipSAE_best / ipTM_mean / ipTM_best`) | `0.0133 / 0.1360 / 0.3400` | `0.0117 / 0.1407 / 0.3300` | `0.0127 / 0.2253 / 0.3200` |
| `sel_tag_scr_v2` (`1` scr, `15` models: `mean / best`) | `0.0659 / 0.1147` (`2` add'l scr `MISSING`) | `0.0765 / 0.2429` (`2` add'l scr `MISSING`) | `0.0638 / 0.2669` (`2` add'l scr `MISSING`) |

---

## 3. Pillar 1 (`k_on` / Exit) & Pillar 2 (`Kd` 3-Seed Rosetta)

| Metric | `w10c_L104_61` | `L104_b11_L104_216_w10d_2` | `L108_b5_L108_13_w10d_12` |
| --- | --- | --- | --- |
| `qC × qT` & `cis-Pro` count | `-5.736` (`-7.17 × 0.8`) · `0` | `-5.706` (`-3.17 × 1.8`) · `0` | `-6.528` (`-8.16 × 0.8`) · `0` |
| Exit cone (`deg`) & `min_term_dist` (`N / C Å`) | `87.06°` · `7.077 / 9.834 Å` (`hits=0/0`) | `124.16°` · `11.296 / 8.811 Å` (`hits=0/0`) | `127.50°` · `7.942 / 10.201 Å` (`hits=0/0`) |
| 3-seed Rosetta `dG_separated` (`REU`) | `-85.092` | `-71.169` | `-72.907` |
| `ia_packstat / sc_value / dG/dSASA×100` | `0.6470 / 0.7180 / -3.729` (`p2_denovo_triage=True`) | `0.6210 / 0.7527 / -3.548` (`p2_denovo_triage=True`) | `0.6770 / 0.7273 / -3.342` (`p2_denovo_triage=True`) |

---

## 4. Pillar 3A (`PROPKA3`, `3D-RISM`, `AIMNet2`)

*(Post-AF3 `stage1a_v21` reports coupled `pk_acid = max(pKa_Glu, pKa_Asp)` and `pk_dyad_low = min(pKa_Glu, pKa_Asp)` across 3 AF3 seeds; pre-AF3 manifest values `pka_acid (Glu) / pka_asx (Asp)` are noted in parentheses.)*

| Metric | `w10c_L104_61` | `L104_b11_L104_216_w10d_2` | `L108_b5_L108_13_w10d_12` |
| --- | --- | --- | --- |
| `PROPKA3` `pKa_Lys` (post-AF3 med / pre-AF3) | `12.351` (`pre: 10.745`) | `10.983` (`pre: 11.538`) | `11.985` (`pre: 11.725`) |
| `PROPKA3` `pk_acid` (`dyad_high`) / `pk_dyad_low` | `8.822 / 3.485` (`pre E/D: 8.801 / 3.838`) | `9.791 / 3.904` (`pre E/D: 9.835 / 3.573`) | `9.288 / 4.202` (`pre E/D: 9.316 / 3.287`) |
| `PROPKA3` `dpka / cycA / intA` | `3.529 / 1.773 / 7.997` (`overburied=True`) | `1.192 / 0.728 / 8.104` (`overburied=True`) | `2.697 / 0.821 / 8.599` (`overburied=True`) |
| `pKAI` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` |
| `3D-RISM` `Nwat_4A_nz` (`ion / neut`) | `0.5035 / 0.3040` (`yellow_flag=True`) | `0.1154 / 0.0699` (`rism_ok=True`) | `0.0612 / 0.0139` (`rism_ok=True`) |
| `AIMNet2` Check A (`d(E,K) / d(HE2,NZ) / nh_ok`) | `3.155 / 4.781 Å / True` | `4.061 / 3.823 Å / True` | `3.186 / 5.320 Å / True` |
| `AIMNet2` Check B `ΔΔE_PT` (`kcal/mol`) | `5.191` (`aimnet_soft_flag=False`) | `-1.462` (`aimnet_soft_flag=False`) | `7.119` (`aimnet_soft_flag=False`) |

---

## 5. Stage-2 / Stage-3 MD (`*_summary.json` on `work`)

| Run | `w10c_L104_61` (`fasttrack_b1_md_2026-12-18`) | `L104_b11_L104_216_w10d_2` (`wave10g_stage2_md_2026-12-18`) | `L108_b5_L108_13_w10d_12` (`wave10f_stage2_md_2026-12-18`) |
| --- | --- | --- | --- |
| **`ti_2ns_rep1`** (`d_leave / wat4 / hbTri / hbTot / p33 / chiral / rmsd`) | `4.128 / 0.875 / 0.0 / 0.0 / 0.075 / 1.0 / 1.174` (**FAIL**) | `3.053 / 0.0 / 0.925 / 0.925 / 0.825 / 1.0 / 0.929` (**PASS**) | `3.058 / 0.0 / 0.675 / 0.675 / 0.850 / 1.0 / 1.154` (**PASS**) |
| **`ti_2ns_rep2`** (`d_leave / wat4 / hbTri / hbTot / p33 / chiral / rmsd`) | `2.895 / 0.0 / 1.0 / 1.0 / 0.950 / 1.0 / 0.920` (**PASS**) | `3.170 / 0.0 / 1.0 / 1.0 / 0.800 / 1.0 / 0.994` (**PASS**) | `2.796 / 0.0 / 1.0 / 1.0 / 0.975 / 1.0 / 1.340` (**PASS**) |
| **`ti_2ns_rep3`** (`d_leave / wat4 / hbTri / hbTot / p33 / chiral / rmsd`) | `2.994 / 0.0 / 1.0 / 1.0 / 0.850 / 1.0 / 0.922` (**PASS**) | `MISSING / NOT YET RUN` (`2/2` pass already) | `MISSING / NOT YET RUN` (`2/2` pass already) |
| **`b1_holo_neut_10ns`** (`d_leave / d_nz_cg / wat4 / hbTri / rmsd / tag_rmsd / p_lt4A / rmsf`) | `4.618 / 3.414 / 0.0 / 0.980 / 1.193 / 2.596 / 0.98 / 0.426` (**PASS**) | **`RUNNING ON COLAB`** (`.claim_b1_holo_neut_w10g_L104_216_w10d_2_rep1`) | **`RUNNING ON COLAB`** (`.claim_b1_holo_neut_w10f_L108_13_w10d_12_rep1`) |
| **`apo_pH74_310K` `5 ns`** (`core_rmsd / max / d_glu_lys`) | `0.899 / 1.280 / 2.783 Å` | `1.463 / 1.878 / 2.778 Å` | `1.258 / 1.968 / 4.212 Å` |
| **`apo_pH74_350K` `5 ns`** (`core_rmsd / max / d_glu_lys`) | `0.982 / 1.280 / 2.970 Å` | `2.120 / 3.251 / 2.899 Å` | `1.349 / 1.931 / 2.987 Å` |
| **`apo_pH55_310K` `5 ns`** (`core_rmsd / max / d_glu_lys`) | `1.007 / 1.386 / 2.922 Å` | **`RUNNING ON COLAB`** (`.claim_w10g_L104_216_w10d_2_apo_pH55_310K`) | **`RUNNING ON COLAB`** (`.claim_w10f_L108_13_w10d_12_apo_pH55_310K`) |
| **`apo_50ns` & `dyn_hyd_sasa` / `dyn_max_hyd_patch` / cleft-ext** | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` |

---

## 6. Critical Gaps Check (New 3)

| Check | `w10c_L104_61` | `L104_b11_L104_216_w10d_2` | `L108_b5_L108_13_w10d_12` |
| --- | --- | --- | --- |
| **Multi-host N/C-term AF3 (`sfGFP` / `MBP` / `IgG1`)** | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** |
| **FTO / Patent Check (`fto_alignment_summary.tsv` 202-cluster)** | **`MISSING / NOT YET RUN`** (`stage1a_v21` internal `fto_ok=True, max_win20_id=0.40` only) | **`MISSING / NOT YET RUN`** (`stage1a_v21` internal `fto_ok=True, max_win20_id=0.45` only) | **`MISSING / NOT YET RUN`** (`stage1a_v21` internal `fto_ok=True, max_win20_id=0.40` only) |
| **`apo_pH55` (`5 ns 310K`)** | **DONE:** `core_rmsd=1.007 Å (max 1.386), d_EK=2.922 Å` | **`RUNNING ON COLAB`** (claimed `2026-12-18 23:57`) | **`RUNNING ON COLAB`** (claimed `2026-12-18 23:57`) |
| **Other Gaps** | `2` extra `scr_v2` reps, `ThermoMPNN-D`, `pKAI`, `dyn_hyd_sasa`/`patch` (`MISSING / NOT YET RUN`) | `b1_holo_neut_10ns` & `apo_pH55` live on Colab; `ti_rep3`, `2` extra `scr_v2`, `ThermoMPNN-D`, `pKAI`, `dyn_hyd_sasa`/`patch` (`MISSING`) | `b1_holo_neut_10ns` & `apo_pH55` live on Colab; `ti_rep3`, `2` extra `scr_v2`, `ThermoMPNN-D`, `pKAI`, `dyn_hyd_sasa`/`patch` (`MISSING`) |
