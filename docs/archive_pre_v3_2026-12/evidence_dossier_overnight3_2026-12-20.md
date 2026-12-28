# Evidence Dossier — 3 Newly MD-Locked Finalists (`2026-12-20`)

**Scope:** 100% raw-artifact-verified, self-contained evidence dossier extracted directly from on-disk JSON/TSV/PDB/CIF/MD artifacts on `work:<DATA_ROOT>/peptide_tag/`, `work:<DATA_ROOT>/tmp/`, and `work:<DATA_ROOT>/protein-design/peptide_tag/` for the 3 newly MD-locked finalists awaiting fresh-memory failure-mode auditing:
1. **`L104_216_M23L_T5V_tL14Q_sib_3`** (`104 aa` de novo `all_alpha`, `Lys-Asp`, shared Tag `MKVYVLIDALIKKQ`)
2. **`L108_211_w10d_6`** (`w10d_out_L108_b38_inference_samples_w10_backfill_L108_211_generated_prep_w10d_6`, `108 aa` Wave-10M `alpha_beta` de novo Fold #3, `Lys-Asp`)
3. **`A0A133XWA0_1096_sib3`** (`91 aa` natural `PF05738` split sibling `A42R/A58R/Q59R/A81Q` from *Atopobium deltae* `A0A133XWA0`, `Lys-Asn`)

All unexecuted metrics are explicitly marked **`MISSING / NOT YET RUN`**.

---

## 0. Authoritative Source Paths on `work`

| Candidate | Stage-1A `v2.1` & Core AF3 Paths | Multi-Host, Fc Dimer, Rosetta/PROPKA & MD Paths |
| --- | --- | --- |
| **`L104_216_M23L_T5V_tL14Q_sib_3`** | `<DATA_ROOT>/peptide_tag/runs/mega64_af3_2026-12-18/stage1a_v21/flagship_siblings.json` (`.tsv`) · `runs/flagship_siblings_2026-12-18/{flagship_siblings_af3_manifest.json,all_scored.json}` · `mega64_af3_2026-12-18/af3_preds/L104_216_M23L_T5V_tL14Q_sib_3__{apo1x,apo2x,holo,sel_tag_scr_v2}` | Multi-host: `<DATA_ROOT>/peptide_tag/runs/mega113_af3_2026-12-18/stage1a_v21/flagship_siblings_multihost_scored.json` + `mega113_af3_2026-12-18/af3_preds/L104_216_M23L_T5V_tL14Q_sib_3__{sfGFP_N,sfGFP_C,MBP_N,MBP_C}` · Fc (`JSON staged only`): `runs/preflight_fc_c3_af3_2026-12-19/jsons/T5V_tL14Q_sib_3__1HZH_Fc_dimer_HC_C.json` · Rosetta/AIMNet2 tmp: `<DATA_ROOT>/tmp/s1a_v21_flagship_siblings/` · MD: `<DATA_ROOT>/peptide_tag/runs/t5v_sib3_stage2_md_2026-12-18/` |
| **`L108_211_w10d_6`** | `<DATA_ROOT>/peptide_tag/runs/mega64_af3_2026-12-18/stage1a_v21/wave10m.json` (`.tsv`) · `runs/wave10m_reharvest_2026-12-18/wave10d_af3_manifest.json` · `mega64_af3_2026-12-18/af3_preds/w10d_out_L108_b38_inference_samples_w10_backfill_L108_211_generated_prep_w10d_6__{apo1x,apo2x,holo,sel_tag_scr_v2}` | Multi-host: `<DATA_ROOT>/peptide_tag/runs/mega113_af3_2026-12-18/stage1a_v21/flagship_siblings_multihost_scored.json` + `mega113_af3_2026-12-18/af3_preds/w10d_out_L108_b38_inference_samples_w10_backfill_L108_211_generated_prep_w10d_6__{sfGFP_N,sfGFP_C,MBP_N,MBP_C}` · Fc (`JSON staged only`): `runs/preflight_fc_c3_af3_2026-12-19/jsons/L108_211_w10d_6__1HZH_Fc_dimer_HC_C.json` · Rosetta/AIMNet2 tmp: `<DATA_ROOT>/tmp/s1a_v21_wave10m/` · MD: `<DATA_ROOT>/peptide_tag/runs/l108_211_w10d6_stage2_md_2026-12-18/` |
| **`A0A133XWA0_1096_sib3`** | `<DATA_ROOT>/peptide_tag/runs/mega113_af3_2026-12-18/stage1a_v21/natsplit_siblings.json` (`.tsv`) · `runs/natsplit_siblings_2026-12-18/{natsplit_siblings_af3_manifest.json,all_scored.json}` · `mega113_af3_2026-12-18/af3_preds/A0A133XWA0_1096_sib3__{apo1x,apo2x,holo,sel_tag_scr_v2}` | Multi-host: `<DATA_ROOT>/peptide_tag/runs/mega113_af3_2026-12-18/stage1a_v21/natsplit_siblings_multihost_scored.json` + `mega113_af3_2026-12-18/af3_preds/A0A133XWA0_1096_sib3__{sfGFP_N,sfGFP_C,MBP_N,MBP_C}` · Fc (`JSON staged only`): `runs/preflight_fc_c3_af3_2026-12-19/jsons/A0A133XWA0_1096_sib3__1HZH_Fc_dimer_HC_C.json` · Rosetta/AIMNet2 tmp: `<DATA_ROOT>/tmp/s1a_v21_natsplit_siblings/` · MD: `<DATA_ROOT>/peptide_tag/runs/a0a133_sib3_stage2_md_2026-12-18/` |
| **Benchmarks (`xval`)** | `<DATA_ROOT>/peptide_tag/runs/locked13_audit_2026-12-18/xval_4axis_master.json` (`ctl_spy003`, `ctl_dog`) | FTO patent registry (`64` deduplicated sequences): `<DATA_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/{spy,competitor}_patented_seqs.json` |

---

## 1. Exact AA Sequences, Triad Indices, Physicochemical Properties & Sequence Hygiene

*(All sequences verified 100% character-for-character against top-1 AF3 holo `*_model.cif` chains `A`/`B`. `pI` and net charge reported both from `sprint2_utils` [`stage1a_v21` authoritative] and BioPython `ProtParam`.)*

- **`L104_216_M23L_T5V_tL14Q_sib_3`** (`104 aa` de novo `all_alpha`, `Lys-Asp`, Triad **`K57(A) / E39(A) / D8(B)`**):
  - **Catcher (`104 aa`):** `SFKEQLIQELLENGEATISSEDLLSLIEKHGVDGLAQFEYDIAKQVLDQEPDAVFVKRFPDTSKSSEEVRELVEKVKETFIELMKSDGYKVEEVSETEIRITRV`
  - **Tag (`14 aa`):** `MKVYVLIDALIKKQ`
- **`L108_211_w10d_6`** (`108 aa` Wave-10M de novo `alpha_beta`, `Lys-Asp`, Triad **`K13(A) / E28(A) / D8(B)`**):
  - **Catcher (`108 aa`):** `SVSLKVGDFELVKAFPADRPVFGGVEVEAEVLVKAVELVKQGLTEPQSFTVRGLEYTLTPQKDDVYTVKLAPASVEQLRAAGLRVVPAEKHEEFGREVLEKAKELLTK`
  - **Tag (`14 aa`):** `MPKIILFDAAVTRA`
- **`A0A133XWA0_1096_sib3`** (`91 aa` natural `PF05738` split + `A42R/A58R/Q59R/A81Q` vs `A0A133XWA0_1096` WT, `Lys-Asn`, Triad **`K5(A) / E70(A) / N10(B)`**):
  - **Catcher (`91 aa`):** `VKVTKTWHNHAGEKIAGPVASVDVELYKNGVATGTRLTLNARNNWAGEFKSLPVYESRRNPTSFEYSVKEVGEDKAQVTLQGTVFEVSYTG`
  - **Tag (`14 aa`):** `DMATGFIITNKEKP`

| Property / Hygiene (Catcher / Tag) | `L104_216_M23L_T5V_tL14Q_sib_3` | `L108_211_w10d_6` | `A0A133XWA0_1096_sib3` |
| --- | --- | --- | --- |
| Length (`L_C / L_T`) & Class | `104 / 14` (`de novo all_alpha`) | `108 / 14` (`de novo alpha_beta`) | `91 / 14` (`nat split PF05738`) |
| Triad (1-based `K(A) / Acid(A) / Asx(B)`) | `K57 / E39 / D8` | `K13 / E28 / D8` | `K5 / E70 / N10` |
| MW (`Da` / `kDa`, C / T) | `11,922.22 (11.922)` / `1,662.09 (1.662)` | `11,864.52 (11.865)` / `1,545.89 (1.546)` | `10,031.06 (10.031)` / `1,564.80 (1.565)` |
| `pI` (`sprint2_utils` / BioPython, C) | `4.164` (`4.16` in `v2.1`) / `4.455` | `4.955` (`4.95` in `v2.1`) / `5.249` | `8.595` (`8.60` in `v2.1`) / `8.185` |
| `pI` (`sprint2_utils` / BioPython, T) | `9.914` / `9.525` | `9.248` / `8.498` | `6.195` / `6.069` |
| Net charge `pH 7.4` (`s2u` / BioPy, C) | `-12.162` (`-12.16` in `v2.1`) / `-12.715` | `-3.166` (`-3.17` in `v2.1`) / `-3.723` | `+0.867` (`+0.87` in `v2.1`) / `+0.579` |
| Net charge `pH 7.4` (`s2u` / BioPy, T) | `+1.795` (`+1.80` in `v2.1`) / `+1.275` | `+0.799` (`+0.80` in `v2.1`) / `+0.283` | `-0.201` (`-0.20` in `v2.1`) / `-0.446` |
| Net charge `pH 5.5` (`s2u` / BioPy, C) | `-10.370` / `-9.561` | `-1.597` / `-0.991` | `+2.884` / `+3.225` |
| Net charge `pH 5.5` (`s2u` / BioPy, T) | `+2.034` / `+2.015` | `+1.034` / `+1.015` | `+0.072` / `+0.117` |
| `Cys` / N-glycan / Furin (C & T) | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) |
| `NG / NS / DG / DS` (1-idx, C / T) | `C: NG@13, DG@33,87` (`NS=0, DS=0`) · `T: 0` | `0 / 0 / 0 / 0` (both) | `C: NG@29` (`NS/DG/DS=0`) · `T: 0` |
| `His` pos (1-idx, C / T) | `1` (`H30`) / `0` | `1` (`H91`) / `0` | `2` (`H8, H10`) / `0` |
| `Met` pos & min 3D heavy-atom dist to triad | `A:84` (`5.69 Å` to `A:39 E39`), `B:1` (`12.16 Å` to `A:57 K57`) | `C: 0 Met` · `B:1` (`12.86 Å` to `A:13 K13`) | `C: 0 Met` · `B:2` (`16.00 Å` to `A:5 K5`) |
| `Dibasic` (`KK/KR/RK/RR`, 1-idx) | `C: KR@57` · `T: KK@12` | `0` (both) | `C: RR@58` · `T: 0` |
| `Arg%` (`Arg` count, C / T) | `3.85%` (`4 Arg`) / `0.0%` (`0 Arg`) | `4.63%` (`5 Arg`) / `7.14%` (`1 Arg`) | `4.40%` (`4 Arg`) / `0.0%` (`0 Arg`) |
| `KE%` (C / T) | `25.96%` / `21.43%` | `22.22%` / `7.14%` | `16.48%` / `21.43%` |
| `ToxSyn` / `hyg_ok` / Soft flags | `False` / `True` / `TOTAL_DG:2,TAG_DIBASIC` | `False` / `True` / *(none)* | `False` / `True` / *(none)* |

---

## 2. Patent FTO Audit (`run_fto_alignment_audit.py` vs `64` Patented/Prior-Art Seqs)

*(Computed directly against `<DATA_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/{spy,competitor}_patented_seqs.json`, `N = 64` deduplicated sequences, plus `max 20-aa` sliding window and Markush motif check.)*

| FTO Metric | `L104_216_M23L_T5V_tL14Q_sib_3` | `L108_211_w10d_6` | `A0A133XWA0_1096_sib3` |
| --- | --- | --- | --- |
| **Catcher Top Any Hit** (`eff_id`, `g_b62`, `g_smp`, `loc`, `kmer`) | `KTag` (cross-role `tag`, `WO2016193746A1`): `eff=40.00%`, `g_b62=40.00%`, `g_smp=100.0%`, `loc=40.00%`, `kmer=2` | `SnoopTag` (cross-role `tag`, `WO2016193746A1`): `eff=41.67%`, `g_b62=50.00%`, `g_smp=66.67%`, `loc=41.67%`, `kmer=2` | `L_plantarum_lp2578_full_precursor` (`WO2024/231728`): `eff=32.97%`, `g_b62=39.56%`, `g_smp=80.22%`, `loc=32.97%`, `kmer=3` |
| **Catcher Top Same-Role Hit** | `SpyStapler` (`CN111073925B`, `catcher`): `eff=33.90%`, `g_b62=33.90%`, `g_smp=32.20%`, `loc=13.56%`, `kmer=3` | `SilkCatcher_template_8BDW` (`WO2024/231728`, `precursor`): `eff=28.57%`, `g_b62=28.57%`, `g_smp=29.59%`, `loc=20.41%`, `kmer=3` | `L_plantarum_lp2578_full_precursor` (`WO2024/231728`): `eff=32.97%` (`g_b62=39.56%`, `loc=32.97%`, `kmer=3`) |
| **Catcher Max `20-aa` Window** | **`45.0%`** (`9/20` vs `SpyCatcher003`, pos `77..96` vs `72..91`, `WO2020183198A1`) | **`40.0%`** (`8/20` vs `SpySwitch`, pos `86..105` vs `27..46`, `WO2023099876A1`) | **`40.0%`** (`8/20` vs `L_plantarum_lp2578`, pos `4..23` vs `261..280`, `WO2024/231728`) |
| **Tag Top Hit (Any / Patented)** | `L_plantarum_lp2578_full_precursor` (`WO2024/231728`): `eff=42.86%`, `g_b62=64.29%`, `g_smp=100.0%`, `loc=35.71%`, `ungap=42.86%`, `kmer=3` | `Spy0128` (`WO2011098772A1`): `eff=42.86%`, `g_b62=42.86%`, `g_smp=92.86%`, `loc=28.57%`, `ungap=42.86%`, `kmer=2` | Any: `DIPS_LM2379` (UNPATENTED, `eff=42.86%`) · **Patented:** `Isopeptag` (`WO2011098772A1`): `eff=42.86%`, `g_b62=42.86%`, `g_smp=28.57%`, `loc=42.86%`, `ungap=28.57%`, `kmer=3` |
| **Markush Hits (C / T)** & `fto_ok` | `[] / []` · `True` (`max_win20_id = 0.45`) | `[] / []` · `True` (`max_win20_id = 0.40`) | `[] / []` · `True` (`max_win20_id = 0.40`) |
| **Parent Organism / Patent Family** | Synthetic *de novo* (`0` natural parent; exempt from `EP2534484B1` Cl. 1–2) | Synthetic *de novo* (`0` natural parent; exempt from `EP2534484B1` Cl. 1–2) | **UniProt `A0A133XWA0`** (aa `1096–1200`, `PF05738` Cna-B domain, ***Atopobium deltae***; `4` muts `A42R/A58R/Q59R/A81Q`, `95.6%` vs WT). `0` species/accession patents; **EP `EP2534484B1` Cl. 1–2 watch (exp `2031-02-11`)**; US/CN clear. |

---

## 3. Pillar 0 & Pillar 0b (`apo1x` 15-Model Cleft Pre-Organization, `apo2x` & Static Surface)

*(All `apo1x`/`apo2x` stats computed across all `15` models [`3` seeds × `5` models]; `CamSol_min7`, `A3D_noncleft_max`, and `DH150mM` from `stage1a_v21` JSONs.)*

| Metric | `L104_216_M23L_T5V_tL14Q_sib_3` | `L108_211_w10d_6` | `A0A133XWA0_1096_sib3` |
| --- | --- | --- | --- |
| `apo1x pTM` (`15`-model `mean / med [min,max]`) | `0.7133 / 0.71 [0.70, 0.75]` (`s101/202/303`: `0.710/0.714/0.716`) | `0.7960 / 0.80 [0.78, 0.81]` (`s101/202/303`: `0.798/0.792/0.798`) | `0.8247 / 0.82 [0.82, 0.83]` (`s101/202/303`: `0.820/0.830/0.824`) |
| `apo1x core_pLDDT` (`med / mean [min,max]`) | `83.49 / 83.48 [82.41, 85.03]` (`104/104` core res) | `90.38 / 90.34 [89.05, 91.61]` (`108/108` core res) | `95.45 / 95.45 [95.14, 95.69]` (`91/91` core res) |
| `apo1x triad_window(±2)_pLDDT` (`med / mean [min,max]`) | `85.25 / 85.16 [84.38, 86.19]` (`37–41, 55–59`) | `88.51 / 88.55 [86.90, 89.84]` (`11–15, 26–30`) | `96.92 / 96.89 [96.56, 97.16]` (`3–7, 68–72`) |
| `P0b` (`ok / n_pass / n_pairs`) | **`False`** (`0 / 15`, `268` pairs) | **`False`** (`0 / 15`, `286` pairs) | **`True`** (`15 / 15`, `224` pairs) |
| `P0b Δgap` (`mean_med / p10_med / p90_med Å`) | `-1.596 /` **`-3.921`** `(< -3.0)` `/ +0.231` | `-0.866 /` **`-3.527`** `(< -3.0)` `/ +0.611` | `-0.205 / -0.532 / +0.167` |
| `P0b wHB_core_med` / `core_nnHB_med` / `bbHB_med` | **`3.0`** `(>= 2)` / **`5.0`** `(>= 5)` / `50.0` | **`4.0`** `(>= 2)` / **`8.0`** `(>= 5)` / `45.0` | `0.0 / 0.0 / 18.0` |
| `apo2x ipSAE_best` / `ipTM_best` (`ipTM_mean`) | `0.0135 / 0.42` (`mean=0.166`, `s101/202/303 max: 0.19/0.34/0.42`) | `0.0000 / 0.21` (`mean=0.116`, `s101/202/303 max: 0.21/0.15/0.12`) | `0.1886 / 0.53` (`mean=0.237`, `s101/202/303 max: 0.53/0.30/0.28`) |
| `CamSol_min7` (`camsol_warn`) | `-0.2643` (`False`) | `-0.3214` (`False`) | `-0.2000` (`False`) |
| `ThermoMPNN-D` | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** |
| `A3D_noncleft_max` | `0.1945` | `0.1245` | `0.1066` |
| `DH150mM` (`max_neg / max_pos Å²`, `dh_ok`) | `106.48 / 0.0` (`True`) | `101.43 / 0.0` (`True`) | `0.0 / 0.0` (`True`) |
| Static hydrophobic patch (`stage1a_v21`) | **`MISSING`** *(see §6 `dyn_max_hyd_patch`)* | **`MISSING`** *(see §6 `dyn_max_hyd_patch`)* | **`MISSING`** *(see §6 `dyn_max_hyd_patch`)* |

---

## 4. Pillar 1 (`k_on` Steering & Exit) & Pillar 2 (`Kd` Packing & Specificity)

*(Rosetta 3-seed FastRelaxed `-packstat::oversample 100` extracted both from `stage1a_v21` JSONs and individual `score.sc` files in `<DATA_ROOT>/tmp/s1a_v21_*/ia_v21_*_s{101,202,303}/score.sc`.)*

| Metric | `L104_216_M23L_T5V_tL14Q_sib_3` | `L108_211_w10d_6` | `A0A133XWA0_1096_sib3` |
| --- | --- | --- | --- |
| `qC × qT` (`steer_ok`) / `cis-Pro` | `-21.89` (`True`) / `0` | `-2.54` (`True`) / `0` | `-0.17` (`True`) / `0` |
| `exit_cone_deg` (`min_term N / C Å`) | `125.39°` (`10.493 / 11.874`, `ok=True`) | `160.69°` (`7.871 / 14.970`, `ok=True`) | `87.12°` (`13.400 / 10.008`, `ok=True`) |
| `holo ipSAE` (`mean / best / sd / C2T_mean`) | `0.9192 / 0.9200 / 0.0018 / 0.4151` | `0.8065 / 0.8425 / 0.0223 / 0.2166` | `0.6428 / 0.6611 / 0.0138 / 0.1483` |
| `holo ipTM` (`15`-model `mean [min,max]`; seed means) | `0.9247 [0.92, 0.93]` (`s101/202/303`: `0.926/0.926/0.922`) | `0.8567 [0.85, 0.88]` (`s101/202/303`: `0.850/0.864/0.856`) | `0.7873 [0.77, 0.80]` (`s101/202/303`: `0.792/0.782/0.788`) |
| `holo pTM` (`15`-model `mean [min,max]`; seed means) | `0.9267 [0.92, 0.93]` (`s101/202/303`: `0.930/0.928/0.922`) | `0.8713 [0.86, 0.89]` (`s101/202/303`: `0.870/0.874/0.870`) | `0.7860 [0.77, 0.80]` (`s101/202/303`: `0.792/0.782/0.784`) |
| `holo d(NZ,CG)` (`15`-model `mean [min,max] Å`) | `2.923 [2.863, 2.966]` (`s101/202/303 min: 2.883/2.863/2.875`) | `2.907 [2.765, 3.071]` (`s101/202/303 min: 2.797/2.897/2.765`) | `2.713 [2.590, 3.157]` (`s101/202/303 min: 2.616/2.642/2.590`) |
| `scr_v2 ipSAE` (`mean / best`) | `0.1113 / 0.1808` | `0.0854 / 0.2478` | `0.0292 / 0.0906` |
| `scr_v2 ipTM` (`15`-model `mean / best`; seed max) | `0.5120 / 0.57` (`s101/202/303 max: 0.54/0.52/0.57`) | `0.4920 / 0.64` (`s101/202/303 max: 0.52/0.49/0.64`) | `0.3700 / 0.46` (`s101/202/303 max: 0.46/0.36/0.43`) |
| **Rosetta 3-seed mean** (`dG_sep / pack / sc / dens`) | `-77.168 /` **`0.6560`** `/ 0.7620 / -3.499` (`triage=True, tier1=False`) | `-77.393 /` **`0.6567`** `/ 0.7627 / -3.685` (`triage=True, tier1=False`) | **`-63.476`** `/ 0.7277 / 0.7697 / -3.100` (`triage=False, tier1=False`) |
| Rosetta `s101` (`dG_sep / pack / sc / dSASA / dens`) | `-78.188 / 0.643 / 0.752 / 2179.6 / -3.587` | `-76.307 / 0.649 / 0.743 / 2076.3 / -3.675` | `-61.464 / 0.710 / 0.770 / 2000.1 / -3.073` |
| Rosetta `s202` (`dG_sep / pack / sc / dSASA / dens`) | `-74.956 / 0.659 / 0.771 / 2234.7 / -3.354` | `-78.247 / 0.661 / 0.763 / 2101.6 / -3.723` | `-64.419 / 0.741 / 0.773 / 2077.6 / -3.101` |
| Rosetta `s303` (`dG_sep / pack / sc / dSASA / dens`) | `-78.359 / 0.666 / 0.763 / 2203.1 / -3.557` | `-77.626 / 0.660 / 0.782 / 2121.9 / -3.658` | `-64.545 / 0.732 / 0.766 / 2064.9 / -3.126` |

---

## 5. Pillar 3 CPU Catalysis (`PROPKA3`, `pKAI`, `3D-RISM`, `AIMNet2 v2.1`)

*(3-seed `PROPKA3` evaluated on `relaxed_noh.pdb` for `s101/s202/s303`; `Spy003` `AIMNet2 v2.1` benchmark from `xval_4axis_master.json`: `checkA_pass=True`, `d_glu_lys=4.302 Å`, `d_glh_he2_knz=4.951 Å`, `dE_PT = +9.357 kcal/mol`.)*

| Metric | `L104_216_M23L_T5V_tL14Q_sib_3` | `L108_211_w10d_6` | `A0A133XWA0_1096_sib3` |
| --- | --- | --- | --- |
| `PROPKA3` 3-seed med (`pKa_Lys / pKa_Acid / ΔpKa`) | **`11.007 / 10.005 / 1.002`** (`low=3.882`, `span=0.207`) | **`11.105 / 9.155 / 1.950`** (`low=4.728`, `span=0.406`) | `7.356 /` **`6.077 (<6.5)`** `/ 1.279` (`span=0.075`) |
| `PROPKA3` `ΔpKa_shift` (`acid_shift` vs `modE=4.50`) | **`+5.505`** (`s101/202/303`: `+5.505/+5.373/+5.580`) | **`+4.655`** (`s101/202/303`: `+4.811/+4.655/+4.405`) | **`+1.577 (<+2.0)`** (`s101/202/303`: `+1.608/+1.577/+1.533`) |
| `PROPKA3` per-seed `pKa_Lys / pKa_Acid` (`s101; s202; s303`) | `11.035/10.005; 11.007/9.873; 10.974/10.080` | `10.792/9.311; 11.568/9.155; 11.105/8.905` | `7.428/6.108; 7.294/6.077; 7.356/6.033` |
| `PROPKA3 cycA / intA / overburied / pk_ok` | `0.691 / 8.065 / True / True` | `0.955 / 8.113 / True / True` | `NaN / NaN / False / False` (`cat_asp_requires_md=False`) |
| `pKAI` (`pkai_acid`) | **`MISSING / NOT YET RUN`** (`NaN`) | **`MISSING / NOT YET RUN`** (`NaN`) | **`MISSING / NOT YET RUN`** (`NaN`) |
| `3D-RISM Nwat_4A_nz` (`ion / neut`) | `0.0333 / 0.0000` (`rism_ok=True`) | `0.0357 / 0.0249` (`rism_ok=True`) | `0.0000 / 0.0000` (`rism_ok=True`) |
| `AIMNet2` Check A (`am_nh_ok`, `d_ek`, `d_ehk`) | `True`, `3.176 Å`, `3.598 Å` (`am_ok=True`) | `True`, `4.518 Å`, `4.891 Å` (`am_ok=True`) | `True`, `5.281 Å`, `6.792 Å` (`am_ok=True`) |
| `AIMNet2` Check B `ΔΔE_PT` (`dE_PT` vs `Spy003 +9.357`) | `+8.622 kcal/mol` (`Δ vs Spy003 = -0.735`) | `+14.945 kcal/mol` (`Δ vs Spy003 = +5.588`) | `-2.804 kcal/mol` (`Δ vs Spy003 = -12.161`) |
| `cat_comp` (`d_K_CG / d_E_D Å`) | `True` (`2.926 / 2.614`) | `True` (`3.107 / 3.012`) | `True` (`2.872 / 3.146`) |

---

## 6. Explicit-Solvent MD Trajectories (Covalent TI, `10 ns` Untethered Holo & Apo)

*(All MD summary values extracted directly from `*_summary.json` on `work`; dynamic FreeSASA/RMSD/cleft metrics computed directly from on-disk `*_solvated.pdb` + `*.dcd` via `scripts/xval_optionA/analyze_xval_tier2.py::analyze_apo_trajectory` [`100` frames, `sasa_stride=5`]. Note: `n_hb_od1_total = mean_n_hb_od1_triad + mean_n_hb_od1_prot`.)*

### 6A. `L104_216_M23L_T5V_tL14Q_sib_3` (`work:<DATA_ROOT>/peptide_tag/runs/t5v_sib3_stage2_md_2026-12-18/`)
- **`ti_2ns_rep1`** (`.../T5V_tL14Q_sib_3__ti_2ns_rep1/T5V_tL14Q_sib_3__ti_2ns_rep1_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.883 Å`, `d_nz_cg_mean=1.5245 Å`, `d_leave=3.060 Å`, `d_glu_lys=4.018 Å`, `hbTri=0.900`, `hbProt=0.0`, `n_hb_od1_total=0.900`, `core_rmsd=0.964 Å` (`max=1.137 Å`), `chiral=1.0`, `p_glu_near_leave_3p5=0.95`.
- **`ti_2ns_rep2`** (`.../T5V_tL14Q_sib_3__ti_2ns_rep2/T5V_tL14Q_sib_3__ti_2ns_rep2_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.863 Å`, `d_nz_cg_mean=1.5253 Å`, `d_leave=3.099 Å`, `d_glu_lys=4.019 Å`, `hbTri=0.975`, `hbProt=0.0`, `n_hb_od1_total=0.975`, `core_rmsd=0.974 Å` (`max=1.259 Å`), `chiral=1.0`, `p_glu_near_leave_3p5=1.00`.
- **`ti_2ns_rep3`:** **`MISSING / NOT YET RUN`** (`2/2` TI completed).
- **`b1_holo_neut_10ns_rep1`** (`.../b1_holo_neut_T5V_tL14Q_sib_3_rep1/b1_holo_neut_T5V_tL14Q_sib_3_rep1_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.883 Å`, `d_nz_cg_mean=4.0031 Å`, `d_leave=3.066 Å`, `d_glu_lys=3.130 Å`, `hbTri=0.875`, `hbProt=0.0`, `n_hb_od1_total=0.875`, `p_ret=1.000` (`tag_aligned_rmsd=1.761 Å`, `final=1.669 Å`), `core_rmsd=1.011 Å` (`max=1.390 Å`, `catcher_core=0.867 Å`), `triad_rmsf=0.7068 Å`, `gate_pass=True`.
- **`apo_pH74_310K` (`5 ns`)** (`.../T5V_tL14Q_sib_3_apo_pH74_310K/`): summary `core_rmsd=1.294 Å` (`max=1.688`, `d_glu_lys=2.674`); `analyze_apo_trajectory`: `core_rmsd=0.800 Å` (`p90=0.978`), `dyn_hyd_sasa=11.768 Å²/res` (`p90=12.268`), `dyn_max_hyd_patch=233.31 Å²`, `native_beta_hb=1.0493`, `cleft_width_drift=0.514 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_pH74_350K` (`5 ns`)** (`.../T5V_tL14Q_sib_3_apo_pH74_350K/`): summary `core_rmsd=1.259 Å` (`max=1.702`, `d_glu_lys=2.685`); `analyze_apo_trajectory`: `core_rmsd=1.084 Å` (`p90=1.302`), `dyn_hyd_sasa=11.809 Å²/res` (`p90=12.635`), `dyn_max_hyd_patch=239.02 Å²`, `native_beta_hb=1.0123`, `cleft_width_drift=0.864 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_pH55_310K` (`5 ns`)** (`.../T5V_tL14Q_sib_3_apo_pH55_310K/`): summary `core_rmsd=1.158 Å` (`max=1.460`, `d_glu_lys=2.679`); `analyze_apo_trajectory`: `core_rmsd=0.977 Å` (`p90=1.187`), `dyn_hyd_sasa=11.816 Å²/res` (`p90=12.547`), `dyn_max_hyd_patch=211.36 Å²`, `native_beta_hb=0.9430`, `cleft_width_drift=0.444 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_50ns`:** **`MISSING / NOT YET RUN`**.

### 6B. `L108_211_w10d_6` (`work:<DATA_ROOT>/peptide_tag/runs/l108_211_w10d6_stage2_md_2026-12-18/`)
- **`ti_2ns_rep1`** (`.../L108_211_w10d_6__ti_2ns_rep1/L108_211_w10d_6__ti_2ns_rep1_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.797 Å`, `d_nz_cg_mean=1.5288 Å`, `d_leave=2.888 Å`, `d_glu_lys=4.026 Å`, `hbTri=1.000`, `hbProt=0.0`, `n_hb_od1_total=1.000`, `core_rmsd=1.292 Å` (`max=1.568 Å`), `chiral=1.0`, `p_glu_near_leave_3p5=0.975`.
- **`ti_2ns_rep2`** (`.../L108_211_w10d_6__ti_2ns_rep2/L108_211_w10d_6__ti_2ns_rep2_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.897 Å`, `d_nz_cg_mean=1.5202 Å`, `d_leave=2.977 Å`, `d_glu_lys=3.269 Å`, `hbTri=1.000`, `hbProt=0.0`, `n_hb_od1_total=1.000`, `core_rmsd=1.019 Å` (`max=1.233 Å`), `chiral=1.0`, `p_glu_near_leave_3p5=0.95`.
- **`ti_2ns_rep3`:** **`MISSING / NOT YET RUN`** (`2/2` TI completed).
- **`b1_holo_neut_10ns_rep1`** (`.../b1_holo_neut_L108_211_w10d_6_rep1/b1_holo_neut_L108_211_w10d_6_rep1_summary.json`): `wat4=0.040`, `d_nz_cg_t0=2.797 Å`, `d_nz_cg_mean=3.4129 Å`, `d_leave=4.250 Å`, `d_glu_lys=3.462 Å`, `hbTri=0.550`, `hbProt=0.0`, `n_hb_od1_total=0.550`, `p_ret=0.995` (`tag_aligned_rmsd=2.381 Å`, `final=1.949 Å`), `core_rmsd=1.176 Å` (`max=1.664 Å`, `catcher_core=0.920 Å`), `triad_rmsf=0.7518 Å`, `gate_pass=True`.
- **`apo_pH74_310K` (`5 ns`)** (`.../L108_211_w10d_6_apo_pH74_310K/`): summary `core_rmsd=1.088 Å` (`max=1.328`, `d_glu_lys=2.907`); `analyze_apo_trajectory`: `core_rmsd=1.089 Å` (`p90=1.325`), `dyn_hyd_sasa=17.695 Å²/res` (`p90=18.407`), `dyn_max_hyd_patch=755.77 Å²`, `native_beta_hb=1.0182`, `cleft_width_drift=0.472 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_pH74_350K` (`5 ns`)** (`.../L108_211_w10d_6_apo_pH74_350K/`): summary `core_rmsd=1.595 Å` (`max=2.271`, `d_glu_lys=3.026`); `analyze_apo_trajectory`: `core_rmsd=1.441 Å` (`p90=1.830`), `dyn_hyd_sasa=18.070 Å²/res` (`p90=18.840`), **`dyn_max_hyd_patch=823.16 Å²`** (`> 800 Å²`), `native_beta_hb=1.0385`, `cleft_width_drift=0.616 Å`, `p_cleft_open=0.01`, `p_tail_self_occlude=0.99`.
- **`apo_pH55_310K` (`5 ns`)** (`.../L108_211_w10d_6_apo_pH55_310K/`): summary `core_rmsd=1.234 Å` (`max=1.638`, `d_glu_lys=4.290`); `analyze_apo_trajectory`: `core_rmsd=1.148 Å` (`p90=1.297`), `dyn_hyd_sasa=18.443 Å²/res` (`p90=19.133`), **`dyn_max_hyd_patch=1042.95 Å²`** (`> 800 Å²`), `native_beta_hb=0.9869`, `cleft_width_drift=0.483 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_50ns`:** **`MISSING / NOT YET RUN`**.

### 6C. `A0A133XWA0_1096_sib3` (`work:<DATA_ROOT>/peptide_tag/runs/a0a133_sib3_stage2_md_2026-12-18/`)
- **`ti_2ns_rep1`** (`.../A0A133XWA0_1096_sib3__ti_2ns_rep1/A0A133XWA0_1096_sib3__ti_2ns_rep1_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.616 Å`, `d_nz_cg_mean=1.5111 Å`, `d_leave=3.277 Å`, `d_glu_lys=2.863 Å`, `hbTri=1.000`, `hbProt=0.0`, `n_hb_od1_total=1.000`, `core_rmsd=1.424 Å` (`max=1.869 Å`), `chiral=1.0`, `p_glu_near_leave_3p5=0.825`.
- **`ti_2ns_rep2`** (`.../A0A133XWA0_1096_sib3__ti_2ns_rep2/A0A133XWA0_1096_sib3__ti_2ns_rep2_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.642 Å`, `d_nz_cg_mean=1.5157 Å`, `d_leave=3.166 Å`, `d_glu_lys=3.173 Å`, `hbTri=1.000`, `hbProt=0.0`, `n_hb_od1_total=1.000`, `core_rmsd=1.296 Å` (`max=1.690 Å`), `chiral=1.0`, `p_glu_near_leave_3p5=0.95`.
- **`ti_2ns_rep3`:** **`MISSING / NOT YET RUN`** (`2/2` TI completed).
- **`b1_holo_neut_10ns_rep1`** (`.../b1_holo_neut_A0A133XWA0_1096_sib3_rep1/b1_holo_neut_A0A133XWA0_1096_sib3_rep1_summary.json`): `wat4=0.0`, `d_nz_cg_t0=2.616 Å`, **`d_nz_cg_mean=5.3589 Å`**, `d_leave=3.236 Å`, `d_glu_lys=3.259 Å`, `hbTri=0.990`, `hbProt=0.0`, `n_hb_od1_total=0.990`, `p_ret=0.945` (`tag_aligned_rmsd=2.746 Å`, `final=3.885 Å`), `core_rmsd=1.756 Å` (`max=2.548 Å`, `catcher_core=1.556 Å`), `triad_rmsf=0.5996 Å`, `gate_pass=True`.
- **`apo_pH74_310K` (`5 ns`)** (`.../A0A133XWA0_1096_sib3_apo_pH74_310K/`): summary `core_rmsd=1.880 Å` (`max=2.721`, `d_glu_lys=2.992`); `analyze_apo_trajectory`: `core_rmsd=1.609 Å` (`p90=1.902`), `dyn_hyd_sasa=20.151 Å²/res` (`p90=21.094`), `dyn_max_hyd_patch=699.79 Å²`, `native_beta_hb=1.0319`, `cleft_width_drift=0.475 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_pH74_350K` (`5 ns`)** (`.../A0A133XWA0_1096_sib3_apo_pH74_350K/`): summary `core_rmsd=1.787 Å` (`max=2.591`, `d_glu_lys=2.789`); `analyze_apo_trajectory`: `core_rmsd=1.710 Å` (`p90=2.092`), `dyn_hyd_sasa=21.421 Å²/res` (`p90=22.126`), `dyn_max_hyd_patch=699.08 Å²`, `native_beta_hb=0.8750`, `cleft_width_drift=0.420 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_pH55_310K` (`5 ns`)** (`.../A0A133XWA0_1096_sib3_apo_pH55_310K/`): summary `core_rmsd=1.854 Å` (`max=2.478`, `d_glu_lys=2.826`); `analyze_apo_trajectory`: `core_rmsd=2.103 Å` (`p90=2.495`), `dyn_hyd_sasa=21.612 Å²/res` (`p90=22.938`), `dyn_max_hyd_patch=717.82 Å²`, `native_beta_hb=1.0088`, `cleft_width_drift=0.486 Å`, `p_cleft_open=0.0`, `p_tail_self_occlude=1.0`.
- **`apo_50ns`:** **`MISSING / NOT YET RUN`**.

---

## 7. Host Portability (`sfGFP_N/C`, `MBP_N/C`, Intact Dimeric `1HZH IgG1 Fc [H+K]`)

*(Extracted verbatim from `flagship_siblings_multihost_scored.json` and `natsplit_siblings_multihost_scored.json` in `<DATA_ROOT>/peptide_tag/runs/mega113_af3_2026-12-18/stage1a_v21/`. Note: `MBP` `host_core_rmsd = 3.24–3.52 Å` reflects apo-vs-closed MBP domain hinge motion across all designs/controls.)*

| Host Context | `L104_216_M23L_T5V_tL14Q_sib_3` | `L108_211_w10d_6` | `A0A133XWA0_1096_sib3` |
| --- | --- | --- | --- |
| **`sfGFP_N`** (`dock rate`; `d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `nontag`; 5-pt) | `3/3` docked · `2.602 / 2.594 / 2.622 Å` · `0.229 / 0.252 / 0.228` (`best=0.252`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=0.849, disp=4.038, hij=0`) | `3/3` docked · `2.623 / 2.580 / 2.567 Å` · `0.620 / 0.573 / 0.608` (`best=0.620`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=1.585, disp=4.888, hij=1`) | `3/3` docked · `2.424 / 2.389 / 2.268 Å` · `0.439 / 0.379 / 0.463` (`best=0.463`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=0.907, disp=5.460, hij=0`) |
| **`sfGFP_C`** (`dock rate`; `d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `nontag`; 5-pt) | `3/3` docked · `2.675 / 2.707 / 2.706 Å` · `0.415 / 0.497 / 0.442` (`best=0.497`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=0.967, disp=5.586, hij=0`) | `3/3` docked · `2.590 / 2.609 / 2.579 Å` · `0.569 / 0.601 / 0.568` (`best=0.601`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=0.855, disp=2.406, hij=0`) | `3/3` docked · `2.395 / 2.347 / 2.312 Å` · `0.354 / 0.324 / 0.238` (`best=0.354`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=0.913, disp=2.369,` **`hij=5`**) |
| **`MBP_N`** (`dock rate`; `d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `nontag`; 5-pt) | `3/3` docked · `2.615 / 2.629 / 2.618 Å` · `0.398 / 0.372 / 0.388` (`best=0.398`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=3.396, disp=8.133, hij=0`) | `3/3` docked · `2.579 / 2.568 / 2.571 Å` · `0.744 / 0.730 / 0.733` (`best=0.744`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=3.491, disp=8.189, hij=1`) | `3/3` docked · `2.320 / 2.287 / 2.343 Å` · `0.358 / 0.352 / 0.318` (`best=0.358`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=3.493, disp=8.364, hij=0`) |
| **`MBP_C`** (`dock rate`; `d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `nontag`; 5-pt) | `3/3` docked · `2.709 / 2.680 / 2.654 Å` · `0.252 / 0.283 / 0.280` (`best=0.283`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=3.504, disp=2.504, hij=0`) | `3/3` docked · `2.583 / 2.596 / 2.549 Å` · `0.563 / 0.578 / 0.504` (`best=0.578`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=3.244, disp=2.300, hij=0`) | `3/3` docked · `2.441 / 2.318 / 2.515 Å` · `0.314 / 0.284 / 0.291` (`best=0.314`) · `nontag=0.0` · `pass_5pt=False` (`rmsd=3.519, disp=2.936, hij=0`) |
| **`1HZH IgG1 Fc [H+K]`** | **`MISSING / NOT YET RUN`** *(JSON staged in `preflight_fc_c3_af3_2026-12-19/jsons/T5V_tL14Q_sib_3__1HZH_Fc_dimer_HC_C.json`)* | **`MISSING / NOT YET RUN`** *(JSON staged in `preflight_fc_c3_af3_2026-12-19/jsons/L108_211_w10d_6__1HZH_Fc_dimer_HC_C.json`)* | **`MISSING / NOT YET RUN`** *(JSON staged in `preflight_fc_c3_af3_2026-12-19/jsons/A0A133XWA0_1096_sib3__1HZH_Fc_dimer_HC_C.json`)* |

---

## 8. Side-by-Side Ground-Truth Benchmarks (`xval_4axis_master.json`: `Spy003` & `Dog`)

*(All benchmark fields extracted verbatim from `<DATA_ROOT>/peptide_tag/runs/locked13_audit_2026-12-18/xval_4axis_master.json`: `ctl_spy003` and `ctl_dog`.)*

| System (`Chem`, `L_C/L_T`, Wet-Lab `k2` & Sol) | `CamSol` / `pI_C` / `qC×qT` | `P0b` (`pTM_0msa` / `dgap` / `wHB`) & `apo2x` | `holo ipSAE` (`scr_v2`) & `Rosetta` (`dG / pack / sc / dens`) | `PROPKA3` (`K / Acid / dPKa / cycA`) & `RISM` | `AIMNet2 v2.1` (`ChkA / dE_PT`) | `TI 2ns` (`pass`, `wat4`, `d_leave`, `hbTri`) | `b1_holo_neut` (`dur`, `wat4`, `d_leave`, `hbTri`, `p_ret`) | `apo 310/350` (`rmsd`, `hyd_sasa`, `patch`) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **`SpyCatcher003 / SpyTag003`** (`KD`, `116/16`, `5.5e5 M^-1 s^-1`, `>1 mM` monomer) | `-0.35 / 3.986 / -42.73` | `0.665 / +0.249 / 0.0` (`pass=True`); `apo2x=0.038 / 0.41` | `0.7065` (`0.1306 / 0.2754`); `-69.86 / 0.702 / 0.777 / -3.116` *(3-seed v2.1)* | `9.815 / 7.466 / 2.349 / 2.777` (`shift=+2.966`); `RISM=0.073–0.089` | `PASS / +9.357` (`d_ek=4.302, d_ehk=4.951`) | `2/3` (`0.0, 3.173, 0.94`) *(parity `1/3`: `0.0, 3.028, 0.975`)* | `20ns`: `0.0, 3.529, 0.973, p_ret=0.805` | `1.986 / 2.853`; `15.66 / 16.40`; `396.5 / 470.1` |
| **`DogCatcher / DogTag`** (`KN`, `107/23`, `760 M^-1 s^-1`, `6–8 mg/L`, agg `1.8 mM`) | `-0.507 / 5.677 / +2.55` | `0.391 (0msa)` (`dgap/wHB=MISSING`); `apo2x=0.242 / 0.53` | `0.794` (`0msa=0.0044`, `scr=0.0116/0.0153`); `-65.36 / 0.677 / 0.774 / -3.301` *(5-seed legacy)* | `7.390 / 6.852 / 0.538 / —`; `RISM=0.0` *(legacy)* | `PASS / -15.466` (`d_ek=4.585, d_ehk=3.808`) | `3/3` (`0.0, 3.611, 0.0` [tot `0.307`]) *(parity `3/3`: `0.0, 3.090, 1.0`)* | `20ns`: `0.0, 5.972, 0.797, p_ret=1.000` | `1.350 / 1.726`; `20.25 / 20.67`; `612.1 / 594.7` |
| **`L104_216_M23L_T5V_tL14Q_sib_3`** (`KD`, `104/14`, de novo) | `-0.264 / 4.164 / -21.89` | `0.713 / -1.596 / 3.0` (`pass=False` `p10=-3.921`); `apo2x=0.014 / 0.42` | `0.9192` (`0.1113 / 0.1808`); `-77.17 / 0.656 / 0.762 / -3.499` | `11.007 / 10.005 / 1.002 / 0.691` (`shift=+5.505`); `RISM=0.033 / 0.0` | `PASS / +8.622` (`d_ek=3.176, d_ehk=3.598`) | `2/2` (`0.0, 3.06–3.10, 0.90–0.975`) (`rep3 MISSING`) | `10ns`: `0.0, 3.066, 0.875, p_ret=1.000` (`d_nz_cg=4.003`) | `0.800 / 1.084`; `11.77 / 11.81`; `233.3 / 239.0` |
| **`L108_211_w10d_6`** (`KD`, `108/14`, de novo) | `-0.321 / 4.955 / -2.54` | `0.796 / -0.866 / 4.0` (`pass=False` `p10=-3.527`); `apo2x=0.000 / 0.21` | `0.8065` (`0.0854 / 0.2478`); `-77.39 / 0.657 / 0.763 / -3.685` | `11.105 / 9.155 / 1.950 / 0.955` (`shift=+4.655`); `RISM=0.036 / 0.025` | `PASS / +14.945` (`d_ek=4.518, d_ehk=4.891`) | `2/2` (`0.0, 2.89–2.98, 1.00`) (`rep3 MISSING`) | `10ns`: `0.04, 4.250, 0.550, p_ret=0.995` (`d_nz_cg=3.413`) | `1.089 / 1.441`; `17.70 / 18.07`; `755.8 / 823.2` (`pH5.5: 1043.0`) |
| **`A0A133XWA0_1096_sib3`** (`KN`, `91/14`, nat split `sib3`) | `-0.200 / 8.595 / -0.17` | `0.825 / -0.205 / 0.0` (`pass=True`); `apo2x=0.189 / 0.53` | `0.6428` (`0.0292 / 0.0906`); `-63.48 / 0.728 / 0.770 / -3.100` | `7.356 / 6.077 / 1.279 / —` (`shift=+1.577`); `RISM=0.0 / 0.0` | `PASS / -2.804` (`d_ek=5.281, d_ehk=6.792`) | `2/2` (`0.0, 3.17–3.28, 1.00`) (`rep3 MISSING`) | `10ns`: `0.0, 3.236, 0.990, p_ret=0.945` (`d_nz_cg=5.359`) | `1.609 / 1.710`; `20.15 / 21.42`; `699.8 / 699.1` |
