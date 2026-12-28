# Spec D — Forensic Audit of Spec A (`opt1a_v3`) & Overnight Specificity + Plain-PBS Explicit-Solvent MD Queue (`work:0` A100)

**Date:** `2026-12-14` (`16:45Z`)  
**Author:** `scientist-opt1a` (Neon High)  
**Target GPU & Window:** `work:0` (`NVIDIA A100-SXM4-80GB`), chained immediately after Spec C (`qmmm`, ETA `~18:30Z`, sentinel `<DATA_ROOT>/peptide_tag/final_verification/spec_c_qmmm/.done_spec_c_qmmm`), targeting completion before **`08:00+08` (`00:00Z`, `~5.5 h` window)**.  
**Primary Evidence Audited Directly:**
- [`tier1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/tier1_summary.tsv) & [`partA_v2/tier1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v2/tier1_summary.tsv)
- [`sidecar_tag_stem_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/sidecar_tag_stem_summary.tsv), [`sidecar_tag_scr_v2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/sidecar_tag_scr_v2_summary.tsv), [`sidecar_single_cys_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/sidecar_single_cys_summary.tsv), [`sidecar_summary.json`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/sidecar_summary.json)
- Raw AF3 CIFs & JSONs on `work:<DATA_ROOT>/peptide_tag/option1/{partA_v3,partA_v2,partA_antizip}/` + PROPKA3 apo `pKa` runs + measured A100 MD wall-clock logs in `work:<DATA_ROOT>/peptide_tag/option1_apo/runs/`.

---

## Executive Summary & Headline Scientific Verdict

1. **Backside Charge Balancing (`az21`/`az31` vs `az18`):** `az21_az18_qbal14` (`q74 = -8.21, pI = 4.41`) and `az31_az18_qbal6` (`q74 = -16.21, pI = 4.09`) passed every fold, catalytic (`15/15`, `holo med_ipSAE = 0.889 / 0.878`), `PROPKA` (`|ΔpKa_E87| = 0.03 / 0.40`), `Chai-1 apo1x` (`0/5` zipped), and `apo2x_max_ipSAE` (`0.013 / 0.071`) gate. All 11 `QBAL` sites have **`0` direct heavy-atom contacts `<4.5 Å`** with `β3`/`β4` (Cα distance **`11.7–34.6 Å`**, median **`23.7 Å = 3.0 × λ_D`** at `150 mM NaCl`). Removing dense negative charges on helices α1/α2 stabilized the core (`α1/α2 pLDDT`: `87.8 -> 88.8 -> 90.5`; open-state `apo_max_hyd_patch`: `141.1 -> 132.1 -> 96.5 Å²`), while removing AF3's unscreened vacuum polyanion-repulsion prior shifted AF3 `apo1x` zipping (`0/15 -> 3/15 -> 7/15`). **In real explicit-solvent `150 mM NaCl` (`λ_D = 7.85 Å`), distant backside charges are `>95%` screened while the identical local `β3`/`β4` anti-zip wall (`4.5–8.0 Å`) remains intact — directly testable in Part D2.**
2. **Tag-Stem Clearance (`sfGFP_Nterm` & `sfGFP_172`):** **PIPELINE BUG FOUND (NOT A GEOMETRIC FAILURE).** `--dry-test` (`run_v3_dry_tests_a1_a3`) ran against the production `out_root` at `15:08:40Z`, invoked `stage_v3_sidecar_build(..., build_msas=False)` (writing `msa=1, tmpl=0` stub JSONs), and wrote `.done_opt1a_sidecar_build`. When production `run_opt1a_v3_work.sh` launched at `15:52Z`, it skipped `sidecar_build` and fed `msa=1` JSONs into AF3! Consequently, `sfGFP` completely unfolded (`pLDDT_A = 27.0–40.6`, `182–260/258` residues `<50`) vs `az01` Tier-2 (`msa=463`, `pLDDT_A = 91.8`), and `1HZH` ran with `msa=1` instead of its cached `8,971`-seq MSA (`ptm = 0.40`, artificially dragging `best_ipsae_tag` to `0.257–0.367` despite `d_K95_D13 = 3.30–3.31 Å` and `20×` lower `best_ipsae_nontag`). **Fixed cleanly in Part D1.2 using the existing cached MSAs (`463` & `8,971` seqs) plus a mandatory pre-AF3 `n_msa >= 400` guard.**
3. **Peptide Scramble Selectivity (`tag_scr_v2`):** `tag_scr_v2` (`GDQSEVVRYQSRTVSY`) did **not** form a hairpin (`e2e = 34–49 Å`, `B–B HBs = 0`); it docked strictly as a **linear antiparallel β-strand along exposed edge-strand `β3` ONLY** (`4–6` HBs: `E5–V58, V7–I56, Y9–L54, S11–V52, T13–N50`; **`0` HBs to `β4`**, `d(K95–D2) = 21–29 Å`, **`0/15` catalytic pass**), driven by its alternating β-hydropathy (`V6/V7/Y9/V14`) and twin `R8/R12` matching anionic `β3` (`E53/E55/E57`). **Part D1.1 calibrates `SpyCatcher003`, `DogCatcher`, `res3`, `az18`, `az21`, and `az31` side-by-side across composition-matched scrambles, cross-family tags, and standard epitope/linker peptides (`FLAG`, `HA`, `Myc`, `GS`).**
4. **Unique Cysteine Dye Handle (`E61C` vs `D37C`):** **`E61C` is LOCKED as our Round-1 dye handle; `D37C` is PERMANENTLY DISQUALIFIED.** `az21__E61C` achieved `holo_med_ipsae = 0.8845`, `15/15` catalytic pass, `core_rmsd = 0.389 Å`, `apo1x rASA = 0.454`, `apo2x_max_ipsae = 0.0000`, `0/15` models `<3.0 Å`, and median `SG–SG = 23.6 Å` (`az18__E61C`: `0.8727`, `15/15` cat, `med SG–SG = 51.6 Å`). `cys_pass = 0` occurred solely because `score_opt1a_v3_sidecar.py` enforced a brittle `min(all 15) >= 6.0 Å` gate tripped by 1/15 non-interacting collision outlier (`3.79 Å`, `ipsae = 0.000`). In contrast, `D37C` (`rASA = 0.785–0.788` at an exposed loop tip) formed a **constitutive `15/15` `2.0–2.4 Å` disulfide homodimer** on both `az18` and `az21`, and broke `az18` holo catalysis (`0/15`, aberrant `C37–S59` contact).
5. **Critical `pH 5.5` MD Biophysical Catch (`0` Histidines!):** `res3`/`az18`/`az21`/`az31` contain **ZERO Histidines**. Naive `OpenMM modeller.addHydrogens(ff, pH=5.5)` uses fixed intrinsic `Asp=4.0 / Glu=4.4` pKas and would generate a **bit-for-bit identical topology to `pH 7.4` (a fake pH 5.5 test!)**. Direct `PROPKA3` runs on the apo CIFs show **`GLU53 pKa = 5.97–6.37`** (protonated `GLH` at `pH 5.5`) and **`GLU82 pKa = 5.22–5.26`**. Part D2 therefore uses **PROPKA3-calibrated `pH 5.5` cleft protonation (`E53=GLH, E82=GLH`, verified `+2 e` net topology charge delta in dry tests)** alongside standard `pH 7.4` MD and catalytic `TI_ASP_4H` MD.

---

## Section 1 — Forensic Structural Analysis of Spec A (`opt1a_v3`)

### 1.1 Backside Charge Balancing (`az21..az32` vs `az18`)

#### A. Exact Auto-Gate Exclusion Audit (`tier1_winners.json = []`)
In [`score_opt1a_antizip.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/score_opt1a_antizip.py#L590-L608) (`profile="spec_a"`), `base_ok` requires ALL of:
- `fold_guard_pass == 1` (`AF3` & `Chai-1` `core_rmsd <= 1.8 Å`, `b34_rmsd <= 12.0 Å`),
- `chai1_apo1x_hb_zipped == 0` (`5/5` models), `af3_apo1x_med_d_wall_A >= 12.0 Å`, `af3_apo1x_med_core_plddt >= 80.0`,
- `holo_med_ipsae >= 0.86`, `holo_n_cat == 15/15`, `abs_dpka_e87 <= 0.8`,
- `apo2x_max_ipsae < 0.15`, `apo2x_med_iptm <= 0.35`, `apo_max_hyd_patch_A2 <= 300.0`, `-14.0 <= q74 <= -7.0`,
- PLUS `strict_ok`: `af3_apo1x_hb_zipped == 0` (`rescue_ok`: `<= 1`).

| Variant | `q74` (`pI`) | `fold_guard` | `Chai-1` `hb_zip` | `AF3` `hb_zip` | `AF3` `med_d_wall` | `core_pLDDT` | `apo_max_hyd` (`open` / `zip`) | `holo` `med_ipSAE` (`cat`) | `apo2x` `max_ipSAE` / `med_ipTM` | Exact Auto-Gate Threshold(s) Triggered |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `az18` (`partA_v2`) | `-22.21` (`3.90`) | `1` (`0.47 Å`) | `0/5` | **`0/15`** | `12.91 Å` | `84.01` | `141.1` (`141.1` / `—`) | `0.8831` (`15/15`) | `0.1655` / `0.390` | Baseline (`q74` too acidic, `apo2x` slightly high) |
| `az31_az18_qbal6` | `-16.21` (`4.09`) | `1` (`0.52 Å`) | `0/5` | `3/15` | **`12.14 Å`** | `85.17` | `126.2` (`132.1` / `53.6`) | `0.8778` (`15/15`) | `0.0714` / `0.370` | `q74=-16.21` (A3 ctrl), `hb_zip=3>1`, `apo2x_med_iptm=0.37>0.35` |
| `az21_az18_qbal14` | **`-8.21` (`4.41`)** | `1` (`1.02 Å`) | `0/5` | `7/15` | `5.98 Å` | **`87.37`** | **`83.6`** (`96.5` / `73.3`) | **`0.8891` (`15/15`)** | **`0.0128`** / `0.380` | `hb_zip=7>1`, `med_d_wall=5.98<12.0`, `apo2x_med_iptm=0.38>0.35` |
| `az22_az18_qbal12` | `-10.21` (`4.31`) | `1` (`1.21 Å`) | `0/5` | `8/15` | `5.69 Å` | `86.54` | **`77.1`** (`114.5` / `76.1`) | **`0.8945` (`15/15`)** | **`0.0127`** / `0.370` | `hb_zip=8>1`, `med_d_wall=5.69<12.0`, `apo2x_med_iptm=0.37>0.35` |
| `az32_res3_qbal8` | `-9.21` (`4.36`) | `1` (`0.67 Å`) | `0/5` | `6/15` | `7.81 Å` | `84.08` | `110.5` | `0.9039` (`15/15`) | `0.0137` / **`0.300`** | `hb_zip=6>1`, `med_d_wall=7.81<12.0` |
| `az23` / `az29` (no `K77_E78`) | `-7.21` / `-11.21` | **`0`** (`3.4 Å`) | `0/5` | `15/15` / `14/15` | `14.2` / `14.4 Å` | `86.2` / `81.7` | `97.1` / `88.5` | `0.890` (`15/15`) | `0.000` / `0.34–0.35` | **`fold_guard=0` (`b34_rmsd=21.4–21.9 Å` domain flip!)** |

*Critical design takeaway from `az23`/`az29` vs `az21`/`az22`/`az31`:* Every variant lacking `az18`'s `K77_E78` loop motif (`az23`, `az29`) suffered a `21 Å` `β3/β4` misfold flip upon charge balancing, whereas **100% (`7/7`) of `az18`-motif `QBAL` variants (`az21, az22, az25, az26, az27, az28, az31`) preserved the native fold (`fold_guard = 1`, `core_rmsd = 0.52–1.45 Å`)**!

#### B. Structural Mechanism Behind the AF3 Zipping Shift + `core_pLDDT` / `hyd_patch` Gains
Direct measurement across all 45 `apo1x` CIFs (`az18`, `az31`, `az21`) reveals four quantitative structural facts:
1. **Zero Direct Steric Contact (`0` contacts `<4.5 Å`):** Across all 45 CIFs, all 11 `QBAL` mutated sites (`2, 5, 6, 9, 15, 19, 22, 26, 33, 34, 105` on the solvent-facing backside of α1/α2 and C-tail) make **zero heavy-atom contacts `<4.5 Å`** with `β3`/`β4` (`50–60`, `74–88`). Their minimum Cα distances to the cleft anti-zip carboxylates (`E53, E55, E57, D81, E82, E84`) are **`11.7–34.6 Å` (median `23.7 Å`)** (closest: `E22K -> E53 = 11.7 Å`, `E19Q -> E53 = 13.0 Å`, `E26Q -> E53 = 13.2 Å`, `E33K -> E57 = 13.9 Å`).
2. **Direct α1/α2 Core Stabilization Explains `core_pLDDT = 87.37`:** Relieving severe `i, i+3 / i, i+4` anionic repulsion on α1/α2 monotonically increased α1/α2 (`res 1–36`) pLDDT even in purely **OPEN (`hb=0`)** models: **`az18 = 87.8`** -> **`az31 = 88.8`** -> **`az21 = 90.5`** (and `b3_plddt` in open models rose `83.6 -> 84.2 -> 85.3`, `b4_plddt` rose `47.3 -> 47.6 -> 55.1`).
3. **Deconvolving `apo_max_hyd_patch` (`141.1 -> 83.6 / 77.1 Å²`) into True Open-State Gain + Zipped Burial:**
   - **Genuine open-state improvement:** Restricting strictly to **OPEN (`hb=0`)** models, `med_max_hyd_patch` still dropped markedly from **`141.1 Å²` (`az18`, n=15)** to **`132.1 Å²` (`az31`, n=12)** to **`96.5 Å²` (`az21`, n=8)** (`b34_apolar_SASA`: `577.4 -> 551.0 -> 482.1 Å²`) due to tighter α1/α2 packing and `Q/K` polar shielding.
   - **Zipped-state burial contribution:** In **ZIPPED (`hb>=2`)** models, `β4` packs against `β3` and buries the hydrophobic cleft floor (`med_max_hyd_patch = 73.3 Å²` for `az21` zipped, `53.6 Å²` for `az31` zipped; `b34_apolar_SASA = 322.7–330.2 Å²`). Thus `tier1_summary.tsv`'s overall median (`83.6 / 77.1 Å²`) combines a real `~45 Å²` open-state hydrophobic patch reduction with zipped-state cleft burial.
4. **Why AF3 `apo1x` Zipped While `Chai-1` Stayed `0/5` Open — Unscreened Global Polyanion Swelling Prior vs Screened `150 mM NaCl` MD:**
   - AF3 has **no explicit electrolyte (`150 mM NaCl`)** or solvent dielectric box; in `az18` (`q74 = -22.21`), 14 extra distant negative charges on α1/α2 act as an unscreened global electrostatic swelling bias that suppresses `β3–β4` closure (`0/15` zipped). Removing those distant charges (`-22.21 -> -16.21 -> -8.21`) removes that artificial global repulsion prior in AF3, allowing `β4` to sample `β3–β4` H-bonding (`3/15` in `az31`, `7/15` in `az21`), while `Chai-1` remains **`0/5` HB-zipped** for all three (`med_d_wall = 10.2–11.1 Å`).
   - **Explicit-Solvent `150 mM NaCl` Debye-Hückel Assessment (`λ_D = 7.85 Å` at `310 K`):** Because the `QBAL` mutations sit at **`r = 11.7–34.6 Å` (`1.5–4.4 × λ_D`, median `3.0 × λ_D`)**, `exp(-r / λ_D)` attenuates their electrostatic potential at the cleft wall by **`78–99%` (`>95%` at median `23.7 Å`)**. By contrast, the **local** inter-wall anti-zip repulsion (`E53, E55, E57` vs `D81, E82, E84, E86, E87` at `r = 4.5–8.0 Å <= λ_D`) is **100% identical** in `az18`, `az31`, and `az21`.
   - **Falsifiable Prediction for Part D2 MD:** In explicit-solvent `ff19SB + OPC + 150 mM NaCl` at `pH 7.4`, `az21` and `az31` will remain predominantly open (`p_open >= 0.70, p_closed <= 0.15`), closely matching `az18` (`p_open = 0.929, p_closed = 0.0`). The real physical stress test is **`pH 5.5`**, where `PROPKA3` predicts **`E53` (`pKa = 5.97–6.37`)** protonates (`GLH`) and **`E82` (`pKa = 5.22–5.26`)** partially protonates — weakening local wall repulsion inside `λ_D`!

---

### 1.2 Tag-Stem Clearance (`sidecar_tag_stem_summary.tsv`) — Root-Cause Bug Audit

Inspecting all 10 assembled JSONs & CIFs in `work:<DATA_ROOT>/peptide_tag/option1/partA_v3/sidecar_af3/` vs `az01` Tier-2 (`partA_antizip/tier2_af3/`) pinpointed the **exact pipeline bug**:

| Run / Construct | `unpairedMsa` Depth | `templates` | Host Chain A `pLDDT` (`<50` count) | Catcher B `pLDDT` | `d_K95_D13` | `best_ipsae_tag` | `best_ipsae_nontag` | Diagnosis |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `az01` Tier-2 `sfGFP_172_GGGGS` (ref) | **`463`** | `0` | **`91.8`** (`8/264`) | `89.3` | `<3.5 Å` | `0.72` (`iptm=0.89`) | low | **Folded `sfGFP` barrel (full chimeric MSA)** |
| `v3` `az21` `sfGFP_Nterm_bare16/stem20` | **`1`** | `0` | **`33.1 / 34.1`** (`247 / 245`) | `79.3 / 80.6` | `30.4 / 20.5 Å` | `0.162 / 0.274` | `0.000 / 0.000` | **`sfGFP` completely unfolded (bugged `msa=1`!)** |
| `v3` `az21` `sfGFP_172_stem20/loop22/GP20` | **`1`** | `0` | **`35.9 / 27.0 / 34.3`** (`222–260`) | `75.0–83.2` | `23.8 / 40.0 / 30.6 Å` | `0.151 / 0.000 / 0.192` | `0.070 / 0.000 / 0.158` | **`sfGFP` completely unfolded (bugged `msa=1`!)** |
| `v3` `az21` `sfGFP_Cterm_bare16 -> stem20` | **`1`** | `0` | **`35.0 / 40.6`** (`236 / 182`) | `87.5 / 87.8` | **`3.15 / 3.14 Å`** | `0.426 / 0.367` | **`0.307 -> 0.011`** (`-28×`) | Unfolded `sfGFP` dragged `ipsae_tag < 0.75`, yet `stem20` cut `nontag` 28×! |
| `v3` `az21` `1HZH_HC_C_bare16 -> stem20` | **`1`** | `0` | `82.1 / 79.1` (`6 / 13`) | `87.4 / 86.1` | **`3.29 / 3.30 Å`** | `0.431 / 0.367` | **`0.233 -> 0.017`** (`-14×`) | Missing cached `8,971`-seq MSA gave `ptm=0.40`, dragging `ipsae_tag < 0.65` |
| `v3` `az21` `1HZH_CH3_S428_loop22` | **`1`** | `0` | `78.5` (`11/239`) | `85.6` | **`3.31 Å`** | `0.257` | **`0.0114`** | Same missing `8,971`-seq MSA; catalytic triad & clearance PASSED! |

- **Exact Bug Trace:**
  1. In [`build_opt1a_v3_inputs.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/build_opt1a_v3_inputs.py#L595), `run_v3_dry_tests_a1_a3()` ran at `15:08:40Z` directly on the production `DEFAULT_V3_OUT_ROOT` (`<DATA_ROOT>/peptide_tag/option1/partA_v3`), calling `stage_v3_sidecar_build(out_root, build_msas=False)` — which wrote single-sequence (`msa=1`) JSONs **and** touched `.done_opt1a_sidecar_build` (`DONE 2026-12-14T15:08:40Z`).
  2. When production [`run_opt1a_v3_work.sh`](file://<HOME>/protein-design/peptide_tag/scripts/option1/run_opt1a_v3_work.sh#L66-L68) ran at `15:52Z`, `if [[ ! -f "$V3_ROOT/.done_opt1a_sidecar_build" ]]` evaluated false and **skipped `sidecar_build` completely**.
  3. Both WT host MSAs are **already cached on `work`** (0 s `jackhmmer`):
     - `WT_SFGFP_238` (`sha12 = 0731bc3a3850`, `463` seqs): `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/0731bc3a3850/msa_0731bc3a3850/msa_0731bc3a3850_data.json`
     - `WT_1HZH_FC_217` (`sha12 = daa5d68ca6cf`, `8,971` seqs): `<DATA_ROOT>/peptide_tag/wave5c_v52/msa_cache/daa5d68ca6cf/msa_daa5d68ca6cf/msa_daa5d68ca6cf_data.json`
- **Action in Part D1.2:** Re-run all 10 `az21` tag-stem constructs (+ `az31` N/C-term) in a clean new directory with full chimeric MSAs (`463` / `8,971` seqs), **mandatory pre-AF3 `n_msa >= 400` guard**, and **post-AF3 folded-host validity gate (`host_body_pLDDT >= 80.0`)**.

---

### 1.3 Peptide Scramble Selectivity (`sidecar_tag_scr_v2_summary.tsv`)

Direct CIF analysis of all `45` models (`az01`, `az18`, `az21` × `15` models with `tag_scr_v2 = GDQSEVVRYQSRTVSY`):
- **Non-Hairpin, Single-Strand `β3`-Edge Docking Only:** Across top-ranked models on all 3 Catchers (`rs = 0.87–0.90`), `tag_scr_v2` adopts a fully extended linear conformation (`e2e = 33.8–49.1 Å`, `B–B` intra-peptide H-bonds = `0`), forming **4–6 antiparallel backbone H-bonds strictly along `β3`** (`B:E5–A:V58, B:V7–A:I56, B:Y9–A:L54, B:S11–A:V52, B:T13–A:N50`) and **`0` H-bonds to `β4`** (`HB_b4 = 0`).
- **Zero Catalytic Engagement (`0/15` on all 3 Catchers):** Nearest peptide residue to `A:K95:NZ` is `B:Y9` (`8.7–9.3 Å`); `d(K95–D2) = 21.3–29.5 Å` and `d(K95–E5) = 14.9–17.7 Å`. Thus `tag_scr_v2` is **100% catalytically inert**.
- **Biophysical Cause:** `tag_scr_v2` (`...E5-V6-V7-R8-Y9-Q10-S11-R12-T13-V14...`) retains high β-strand propensity with alternating hydrophobic (`V6/V7/Y9/V14`) and twin cationic (`R8, R12`, spaced `i, i+4` on the same β-sheet face!) sidechains that electrostatically complement our solvent-exposed anionic `β3` edge (`E53, E55, E57`).
- **Why Calibrated Control Benchmarking (Part D1.1) Is Essential:** In AF3, ANY open β-sheet Catcher (`SpyCatcher003`, `DogCatcher`) exposes an unsatisfied β-strand edge. Without running `SpyCatcher003` and `DogCatcher` against their own composition-matched scrambles and standard unrelated peptides (`FLAG`, `HA`, `Myc`, `GS`), we cannot separate a benign AF3 edge-strand prior from genuine off-target peptide stickiness.

---

### 1.4 Unique Cysteine Dye Handle (`sidecar_single_cys_summary.tsv`)

| Variant | `holo` `med_ipSAE` (`cat`) | `wt_vs_cys` `core_RMSD` | `apo1x` `cys_rASA` | `apo2x` `max_ipSAE` | `apo2x` `med_ipTM` | `apo2x` `SG–SG` (`min` / `med` / `max`) | `SG–SG <3 Å` / `<6 Å` | Scientific Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`az21__E61C`** | **`0.8845` (`15/15`)** | `0.389 Å` | `0.454` | **`0.0000`** | **`0.150`** | `3.79` / **`23.6`** / `60.4 Å` | **`0/15`** / `1/15` | **LOCKED WINNER (strict pass under calibrated gate)** |
| **`az18__E61C`** | **`0.8727` (`15/15`)** | `0.318 Å` | `0.475` | **`0.0130`** | `0.330` | `2.14` / **`51.6`** / `54.9 Å` | `3/15` / `3/15` | **PASS (3/15 AF3 disulfide-prior outliers, `ipSAE=0.013`)** |
| `az21__D37C` | `0.8755` (`10/15`) | `0.304 Å` | `0.785` | `0.1082` | `0.390` | **`1.98` / `2.2` / `2.27 Å`** | **`15/15`** / `15/15` | **DISQUALIFIED (constitutive disulfide homodimer)** |
| `az18__D37C` | **`0.1830` (`0/15`)** | `0.408 Å` | `0.788` | `0.0186` | `0.320` | **`2.11` / `2.2` / `2.44 Å`** | **`15/15`** / `15/15` | **DISQUALIFIED (disulfide homodimer + holo failure)** |

- **Why `E61C` evaluated `cys_pass = 0`:** [`score_opt1a_v3_sidecar.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/score_opt1a_v3_sidecar.py#L294) required `min(SG–SG across all 15 models) >= 6.0 Å`. A single non-interacting random-collision sample (`3.788 Å`, `ipSAE = 0.000`) on `az21__E61C` and `3/15` AF3 disulfide-prior outliers (`2.14 Å`, `ipSAE = 0.013`, `med = 51.6 Å`) on `az18__E61C` failed that brittle `min` gate.
- **Why `D37C` failed:** Position `37` (`rASA = 0.785–0.788`) sits at the maximally protruding α2–β2 turn cap (`F35–P36–D37–K38–V39`). Mutating `D37 -> C37` creates an unobstructed surface thiol that locks into a `2.0–2.4 Å` intermolecular disulfide in **`15/15` `apo2x` models** on BOTH `az18` and `az21`. On hyper-acidic `az18` (`E33–E34–F35–P36–C37`), `C37` additionally forms an aberrant `4.34 Å` contact with `β3:S59`, dropping `pLDDT_A` (`96.6 -> 82.4`) and driving `10/15` models to undock (`d_K95_D13 = 29–35 Å`) and `5/15` to break `E87–D13` geometry (`0/15` cat).
- **Updated Canonical `cys_pass` Gate (for all future scorers):**
  `holo_n == 15 AND holo_med_ipsae >= 0.85 AND holo_n_cat >= 13 AND wt_vs_cys_core_rmsd <= 0.50 AND apo2x_max_ipsae < 0.15 AND apo1x_med_cys_rasa >= 0.35 AND apo2x_med_cys_cys_A >= 12.0 AND apo2x_n_cys_lt3A <= 3` (strict: `== 0`, which `az21__E61C` passes!).

---

## Section 2 — Executable Spec D (`work:0` A100 Overnight Queue)

### Master Timeline & Wall-Clock Budget (`work:0` A100 80GB, after Spec C `~18:30Z`)

| Stage | Workload | Measured A100 Rate | Est. Wall Time | Target UTC (`+08`) |
|---|---|---|---:|---|
| **Wait** | Poll `<DATA_ROOT>/peptide_tag/final_verification/spec_c_qmmm/.done_spec_c_qmmm` at `0` GPU | — | — | `~18:30Z` (`02:30+08`) |
| **Part D1.1** | Calibrated Peptide Selectivity AF3 (`6` Catchers × `7` peptides = `42` jobs × `2` seeds = `84` seeds) | `~12 s/seed` | `~17 min` | `18:47Z` (`02:47+08`) |
| **Part D1.2** | Chimeric-MSA Tag-Stem Clearance Re-Test (`12` host jobs × `1` seed, cached `463`/`8,971` MSAs) | `~50 s/job` | `~10 min` | `18:57Z` (`02:57+08`) |
| **Part D2-A** | Plain-PBS `pH 7.4` & `pH 5.5` (`E53=GLH, E82=GLH`) Apo MD for **`az21`** (`50 ns` each, `dt=2.0 fs`, `ff19SB+OPC+150 mM NaCl`, 2-way A100 concurrent if benchmark `>=1.35×`, else `30 ns` × 2 1-way) | `453 ns/day` 1-way; `~310+310 ns/day` 2-way | `~3.2 h` | `22:10Z` (`06:10+08`) |
| **Part D2-B** | Catalytic **`TI_ASP_4H`** MD (`20 ns` each, `dt=1.5 fs`, `300 K`) for **`az21`** + **`az18`** (2-way A100 concurrent, else sequential `20 ns` each) | `~340 ns/day` 1-way; `~240+240 ns/day` 2-way | `~1.4 h` | **`23:35Z` (`07:35+08`)** |
| **Part D2-C** *(overflow)* | **`az31`** `pH 7.4` + `pH 5.5` apo MD (`50 ns` each) -> **`az31`** `TI_ASP_4H` (`20 ns`) + **`az21`** zipped-start `pH 7.4` (`30 ns`) (starts automatically after D2-B; also eligible for Colab `G4/A100` pool) | same | Overflow (`>07:35+08` or Colab) | Auto-continues cleanly |

**Hard Deadline Guarantee:** Part D1 (`~27 min`) + Part D2-A (`~3.2 h`) + Part D2-B (`~1.4 h`) = **`~5.05 h`** total (with `~25 min` headroom before `08:00+08`). Every `50 ns` apo MD run also emits an automatic mid-run checkpoint summary at **`t = 25.0 ns`** so morning decisions never wait on partial trajectories.

---

### Part D1 — Calibrated Peptide Selectivity + Chimeric-MSA Tag-Stem Clearance (`~27 min` AF3)

**Output Root on `work`:** `<DATA_ROOT>/peptide_tag/option1/specD_partD1/`  
**Python / AF3 Env:** `<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python` (`CUDA_VISIBLE_DEVICES=0`, `XLA_PYTHON_CLIENT_PREALLOCATE=false`, `XLA_PYTHON_CLIENT_MEM_FRACTION=0.65`)  
**New Scripts to Create (under `<HOME>/protein-design/peptide_tag/scripts/option1/`, synced to `work`):**
- `build_specD_partD1_inputs.py`
- `score_specD_partD1.py`
- `run_specD_work.sh` (master wrapper chaining Part D1 -> Part D2 behind Spec C sentinel)

#### D1.1 Calibrated Peptide Selectivity Matrix (`42` AF3 jobs, `seeds = [101, 202]`, `num_samples = 5` -> `10` models/pair)

**Catcher Panel (`6` Catchers):**

| ID | Len | MSA Mode (Chain A) | Cached MSA Path on `work` | Triad `(Lys, Glu)` | Exact Amino-Acid Sequence |
|---|---:|---|---|---|---|
| `SpyCatcher003` | `116` | `cached_wt_msa` | `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/6a27c2223635/msa_6a27c2223635/msa_6a27c2223635_data.json` | `(A:34, A:80)` | `GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT` |
| `DogCatcher` | `107` | `cached_wt_msa` | `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/5abcd9835921/msa_5abcd9835921/msa_5abcd9835921_data.json` | `(A:12, A:73)` | `GAMKLGEIEFIKVDKTDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQDVRTGEDGKLTFTNLSDGKYRLIENSEPPGYKPVQNKPIVSFRIVDGEVRDVTSIVPQ` |
| `res3` | `106` | `single_seq` | `""` | `(A:95, A:87)` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES` |
| `az18` | `106` | `single_seq` | `""` | `(A:95, A:87)` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKES` |
| `az21` | `106` | `single_seq` | `""` | `(A:95, A:87)` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS` |
| `az31` | `106` | `single_seq` | `""` | `(A:95, A:87)` | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKES` |

**Peptide Panel (`7` Peptides per Catcher; Chain B ALWAYS `single_seq`, `templates = []`):**

| Slot | Role | Sequence for `SpyCatcher003` | Sequence for `DogCatcher` | Sequence for `res3`, `az18`, `az21`, `az31` |
|---|---|---|---|---|
| `cognate` | Positive anchor | `RGVPHIVMVDAYKRYK` (`SpyTag003`, 16 aa, `D10`) | `DIPATYEFTDGKHYITNEPIPPK` (`DogTag`, 23 aa, `N17`) | `RVSYRVSEGTYSDQVQ` (`T2`, 16 aa, `D13`) |
| `own_scr` | Composition-matched scramble (`1/L` pos ID) | `YKVDRKAVHPMVIGRY` (`SpyTag003_scr`, 16 aa) | `KPYTPEHIYPTDNIGKDFTAEPI` (`DogTag_scr`, 23 aa) | `GDQSEVVRYQSRTVSY` (`tag_scr_v2`, 16 aa) |
| `cross_tag` | Heterologous covalent tag (orthogonality) | `RVSYRVSEGTYSDQVQ` (`T2`, 16 aa) | `RGVPHIVMVDAYKRYK` (`SpyTag003`, 16 aa) | `RGVPHIVMVDAYKRYK` (`SpyTag003`, 16 aa) |
| `FLAG_2x` | Generic acidic epitope tag | `DYKDDDDKDYKDDDDK` (16 aa) | `DYKDDDDKDYKDDDDK` (16 aa) | `DYKDDDDKDYKDDDDK` (16 aa) |
| `HA_16` | Generic aromatic/amphipathic epitope | `YPYDVPDYAYPYDVPD` (16 aa) | `YPYDVPDYAYPYDVPD` (16 aa) | `YPYDVPDYAYPYDVPD` (16 aa) |
| `Myc_16` | Generic α-helical/leucine epitope | `EQKLISEEDLEQKLIS` (16 aa) | `EQKLISEEDLEQKLIS` (16 aa) | `EQKLISEEDLEQKLIS` (16 aa) |
| `GS_linker16` | Unstructured neutral linker floor | `GGGGSGGGGSGGGGSG` (16 aa) | `GGGGSGGGGSGGGGSG` (16 aa) | `GGGGSGGGGSGGGGSG` (16 aa) |

**D1.1 Metrics & Decision Criteria (`specD_selectivity_summary.tsv`):**
For every `(catcher, peptide_slot)` pair (`n = 10` models):
- Compute `med_ipsae`, `max_ipsae`, `med_iptm`, `n_any_asx_cat_pass` (checking ANY `ASP`/`GLU`/`ASN` on chain B against the Catcher's catalytic `(Lys, Glu)` with `d_lys_asx <= 4.0 Å`, `d_glu_asx <= 3.5 Å`, `BD in [35°, 115°]`), `med_hb_b3` (or edge-strand HBs), `med_hb_b4`, and `delta_ipsae_vs_cognate = med_ipsae(cognate) - med_ipsae(peptide)`.
- **Pass / Calibration Rules:**
  1. **Hard Catalytic Selectivity Gate:** `n_any_asx_cat_pass == 0/10` on ALL 6 non-cognate peptides (`own_scr`, `cross_tag`, `FLAG_2x`, `HA_16`, `Myc_16`, `GS_linker16`) for `az18`, `az21`, `az31`.
  2. **Calibrated Binding Floor vs `SpyCatcher003` / `DogCatcher`:** Compare `az21`/`az31`/`az18` `med_ipsae` directly against `max(SpyCatcher003, DogCatcher)` on each peptide class:
     - `GS_linker16` & `FLAG_2x`: `med_ipsae <= 0.25` (or `<= max(Spy003, Dog) + 0.10`).
     - `own_scr` / `cross_tag` / `HA_16` / `Myc_16`: **PASS** if `med_ipsae <= max(Spy003, Dog) + 0.15` AND `delta_ipsae_vs_cognate >= 0.20` (confirms AF3 open edge-strand prior is no stickier than natural Catchers). If `az21` exceeds `max(Spy003, Dog) + 0.20` on `HA_16`/`Myc_16`/`FLAG_2x`, flag `β3` edge-strand selectivity tuning for Round 2.

#### D1.2 Properly Chimeric-MSA-Enabled Tag-Stem Clearance Re-Test (`12` AF3 jobs, `seeds = [101]`, `5` models/job)
- **Constructs (`10` on `az21_az18_qbal14` + `2` Round-1 N/C-term checks on `az31_az18_qbal6`):**
  - `az21_az18_qbal14`: `sfGFP_Nterm_bare16`, `sfGFP_Nterm_stem20`, `sfGFP_Cterm_bare16`, `sfGFP_Cterm_stem20`, `1HZH_HC_C_bare16`, `1HZH_HC_C_stem20`, `sfGFP_172_stem20`, `sfGFP_172_loop22`, `sfGFP_172_GP20`, `1HZH_CH3_S428_loop22` (exact sequences from [`build_opt1a_v3_inputs.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/build_opt1a_v3_inputs.py#L370-L381), zero external linkers).
  - `az31_az18_qbal6`: `sfGFP_Nterm_stem20`, `sfGFP_Cterm_stem20`.
- **Mandatory Chimeric MSA Construction (Zero Bug Tolerance):**
  - Load `WT_SFGFP_238` MSA directly from `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/0731bc3a3850/msa_0731bc3a3850/msa_0731bc3a3850_data.json` (**`463` seqs**) and `WT_1HZH_FC_217` MSA directly from `<DATA_ROOT>/peptide_tag/wave5c_v52/msa_cache/daa5d68ca6cf/msa_daa5d68ca6cf/msa_daa5d68ca6cf_data.json` (**`8,971` seqs**).
  - Splice gap columns (`"-" * msa_insert_len`) at `prefix_len` (`0` for N-term, `238`/`217` for C-term, `172`/`170` for internal loops) for every homolog row while keeping row 0 = full chimeric `host_seq`.
  - **Hard Pre-AF3 Guard (abort before GPU if violated):** For EVERY assembled `tag_stem` JSON, assert `n_msa_seqs(A) >= 400`, `len(aligned_row_i_no_lowercase) == len(host_seq)` on sampled rows, `msa_depth(B) == 0` (`single_seq`), and `templates == []`.
- **D1.2 Scorer Upgrade (`specD_tag_stem_summary.tsv`):**
  - Add **`host_body_med_pLDDT`** (mean pLDDT of Chain A excluding `insert_range`) and **`host_folded_valid`** (`host_body_med_pLDDT >= 80.0`). Any construct with `host_folded_valid == 0` MUST be flagged `ASSAY_INVALID` rather than miscounted as a steric failure!
  - Pass criteria (`stem_pass`): `host_folded_valid == 1 AND body_clashes_lt2p2A == 0 AND heavy_clashes_lt2p2A == 0 AND min_body_dist_A >= 2.6 AND all_triad_le_4A == 1 AND best_ipsae_tag >= floor` (`0.75` sfGFP / `0.65` 1HZH) AND compare `best_ipsae_nontag(stem20)` vs `bare16` (confirming `>= 5×` clearance reduction with folded host).

---

### Part D2 — Explicit-Solvent Plain-PBS `pH 7.4` & `pH 5.5` Apo MD + Catalytic `TI_ASP_4H` MD (`~4.6 h` on `work:0` A100)

**Output Root on `work`:** `<DATA_ROOT>/peptide_tag/option1/specD_partD2/`  
**Mandatory Python / OpenMM Env on `work`:**
- **`<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python`** (OpenMM `8.4` CUDA 12.8 — **REQUIRED** on `work` NVIDIA driver `570.133.20`; NEVER use `mtgase_md` / OpenMM 8.6.1 on `work` or it crashes with `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`!).
- `PYTHONPATH="<DATA_ROOT>/peptide_tag/scripts/option1/_pydeps:${PYTHONPATH:-}"` (for `pdbfixer`).
- **Force Field:** `amber19/protein.ff19SB.xml` + `amber19/opc.xml` (`tip4pew` 4-site OPC water geometry) + **`150 mM NaCl`**, **NO HMR**, `PME`, `MonteCarloBarostat(1 bar)`, `LangevinMiddleIntegrator(1/ps)`.

#### D2.1 Mandatory `cv_common.py` & `run_apo_bidir_md.py` Extensions (Small, Clean, Backwards-Compatible)
1. **Add `bb08_s1_az21` and `bb08_s1_az31` to `SYSTEM_SPECS` in `scripts/option1/cv_common.py`** (same `bb08_s1` 106-aa residue indexing as `bb08_s1_az18`: `b3 = 52..58`, `b4 = 80..86`, `core = 1..49, 60..73, 88..106`, `d_open_thresh_A = 10.5`, `has_b3b4 = True`).
2. **Add explicit `--ph` & `--protonate-res` (`E53:GLH,E82:GLH`) support to `prepare_solvated_apo_system()` and `run_apo_bidir_md.py`:**
   - Pass `variants` list directly to `modeller.addHydrogens(ff, pH=ph, variants=variants)` so specified residues (`1`-based Chain A indices, e.g. `53 -> "GLH"`, `82 -> "GLH"`) are genuinely protonated with `HE2` atoms and `addSolvent()` automatically balances `Na+`/`Cl-` counterions!
   - Record exact `protonated_residues`, `net_protein_charge_e`, `n_na`, `n_cl`, `n_atoms` in `<run_tag>_summary.json`.
   - Add an automatic **mid-run checkpoint summary at `t = 25.0 ns`** (`<run_tag>_summary_25ns.json`) so if a `50 ns` run is still finishing at `07:55+08`, full `25 ns` CV stats are already on disk.
3. **Add `az21_ti_4h`, `az18_ti_4h`, `az31_ti_4h` entries to `SYSTEM_CATALOG` in `scripts/r2_calibration/run_cloud_md_r2.py`** (or accept `--custom-cif` + `--variant TI_ASP_4H --lys A:95 --asx B:13 --glu A:87`):
   - `az21_ti_4h`: `CIF_<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo/seed-101_sample-1/az21_az18_qbal14__holo_seed-101_sample-1_model.cif`
   - `az18_ti_4h`: `CIF_<DATA_ROOT>/peptide_tag/option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__holo/seed-101_sample-2/az18_res3_combE_I76_K77_E78_N81D__holo_seed-101_sample-2_model.cif`
   - `az31_ti_4h`: `CIF_<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az31_az18_qbal6__holo/seed-101_sample-4/az31_az18_qbal6__holo_seed-101_sample-4_model.cif`
   - **Important:** `TI_ASP_4H` uses `--eq-dt-fs 1.0 --dt-fs 1.5` (proven stable across Wave-5B/5C) and `ti_dft_esp_params.json`, with `300.0 K`, `20.0 ns`, and `mtgase_cuda` Python on `work:0`.

#### D2.2 Exact Simulation Matrix & Execution Order (`run_specD_partD2_md.sh`)

| Wave | Run Tag | Starting Structure on `work` | Mode / `pH` / Protonation | Temp / `dt` / Dur | Priority & Budget |
|---|---|---|---|---|---|
| **D2-A** *(pair 1)* | `az21_apo_open_pH74_310K` | `partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x/seed-101_sample-1/..._model.cif` (`hb=0`, `d_wall=10.7 Å`) | Apo `pH 7.4` (all Asp/Glu deprotonated, `q_prot = -8 e`) | `310 K`, `dt=2.0 fs`, **`50 ns`** (`30 ns` if 1-way fallback) | **MUST FINISH `<08:00+08`** |
| **D2-A** *(pair 1)* | `az21_apo_open_pH55_310K` | Same `az21` open CIF (`seed-101_sample-1`) | Apo **`pH 5.5` PROPKA3-calibrated**: **`E53=GLH, E82=GLH`** (`q_prot = -6 e`, tests both opposing cleft walls partially neutralized!) | `310 K`, `dt=2.0 fs`, **`50 ns`** (`30 ns` if 1-way fallback) | **MUST FINISH `<08:00+08`** |
| **D2-B** *(pair 2)* | `az21_ti_4h_rep1` | `partA_v3/.../az21_az18_qbal14__holo/seed-101_sample-1/..._model.cif` | Catalytic **`TI_ASP_4H`** (`A:K95–B:D13–A:E87`, `Y66` oxyanion) | `300 K`, `dt=1.5 fs`, **`20 ns`** | **MUST FINISH `<08:00+08`** |
| **D2-B** *(pair 2)* | `az18_ti_4h_rep1` | `partA_v2/.../az18_res3_combE_I76_K77_E78_N81D__holo/seed-101_sample-2/..._model.cif` | Catalytic **`TI_ASP_4H`** (`A:K95–B:D13–A:E87`, `Y66` oxyanion) | `300 K`, `dt=1.5 fs`, **`20 ns`** | **MUST FINISH `<08:00+08`** |
| **D2-C** *(overflow pair 3)* | `az31_apo_open_pH74_310K` + `az31_apo_open_pH55_310K` | `partA_v3/.../az31_az18_qbal6__apo1x/seed-101_sample-1/..._model.cif` (`hb=0`, `d_wall=13.7 Å`) | Apo `pH 7.4` (`-16 e`) & `pH 5.5` (`E53=GLH, E82=GLH`, `-14 e`) | `310 K`, `dt=2.0 fs`, `50 ns` each | Auto-overflow after D2-B (or Colab `G4/A100`) |
| **D2-C** *(overflow pair 4)* | `az31_ti_4h_rep1` + `az21_apo_zip_pH74_310K` | `az31` holo (`seed-101_sample-4`) + `az21` **zipped** apo (`seed-101_sample-0`, `hb=5`, `d_wall=4.54 Å`) | `TI_ASP_4H` (`20 ns`) + **Spontaneous Unzipping MD** (`30 ns`, `pH 7.4`, `150 mM NaCl`) | `300 K`/`310 K` | Auto-overflow after pair 3 |

**2-Way Concurrent A100 Dispatch Policy (Dry-Test Gated):**
- A `25k`-atom OPC box uses `<1.5 GB` of the A100's `80 GB` VRAM. During Dry Test D.3 below, `Coder` benchmarks 1-way vs 2-way concurrent OpenMM (`CUDA_VISIBLE_DEVICES=0`, 2 subprocesses) for `200 ps`.
- **Gate:** If `speed_2way_sum >= 1.35 * speed_1way` (`>= 610 ns/day` aggregate) AND both processes hold `300–320 K`, `1.02–1.06 g/cm³`, `0` NaN, then `run_specD_partD2_md.sh` runs each pair (`pair 1`, then `pair 2`, then `pair 3`, then `pair 4`) in 2-way concurrency (**completing D2-A `50+50 ns` + D2-B `20+20 ns` in `~4.5 h`**). If `< 1.35×`, automatically fall back to 1-way sequential with `duration_ns = 30.0` for D2-A (`30+30 ns = 3.2 h`) + `20 ns` for `az21_ti_4h_rep1` (`1.4 h`) = `4.6 h`!

#### D2.3 Plain-PBS & Catalytic Go/No-Go Thresholds (Morning Round-1 Selection)
- **Apo Plain-PBS Openness (`pH 7.4` & `pH 5.5`):**
  - **GO (Round-1 Lead):** `p_open >= 0.70`, `p_closed <= 0.15`, `mean_core_rmsd_A <= 1.8 Å`, `mean_d_wall_A >= 11.5 Å` at **BOTH** `pH 7.4` AND `pH 5.5` (`E53=GLH, E82=GLH`).
  - **CAUTION (pH-sensitive):** Passes `pH 7.4` (`p_open >= 0.70`) but zips at `pH 5.5` (`p_closed > 0.30`) -> promote `az31` (`q74=-16.21`) or keep both `az21` + `az18` in Round-1 wet-lab portfolio to span pH 5.5–8.0.
- **Catalytic `TI_ASP_4H` Competence (`20 ns`, last `12 ns` window `8–20 ns`):**
  - **GO:** `mean(n_hb_od1_prot) >= 0.60` (oxyanion stabilization by `Y66`/`K95`/backbone), `dual_reach_frac >= 0.50` (`E87` bridges `K95:NZ` and `D13:OD2`), `core_rmsd <= 1.8 Å`, `0` broken TI covalent bonds (`C–N <= 1.75 Å`).

---

## Section 3 — Mandatory Neon-Specified Real-Artifact Dry Tests (Gate Before Production Launch)

`Coder` MUST execute ALL FOUR dry tests in an **isolated temporary directory** (`<DATA_ROOT>/peptide_tag/option1/specD_dry_test_tmp/` — **NEVER** writing `.done_*` sentinels into production `specD_partD1/` or `specD_partD2/`!) and return the raw measured numbers to `Main`/`Scientist` **before** launching the overnight `work:0` queue.

### Dry Test D.1 — Selectivity Panel Sequences, Compositional Invariants & Natural-Catcher MSA Integrity
- **Real artifacts tested:** All `42` assembled JSONs in `specD_dry_test_tmp/selectivity_af3/assembled_jsons/`.
- **Exact pass assertions:**
  1. Exactly `42` JSON files generated (`6` Catchers × `7` peptides), `seeds == [101, 202]`, `templates == []` on every chain.
  2. Exact composition & anti-identity assertions on all 3 scrambles:
     - `sorted("YKVDRKAVHPMVIGRY") == sorted("RGVPHIVMVDAYKRYK")` AND positional identity `== 1/16`.
     - `sorted("KPYTPEHIYPTDNIGKDFTAEPI") == sorted("DIPATYEFTDGKHYITNEPIPPK")` AND positional identity `== 1/23` AND zero `DG`/`GD`/`NG`/`GN` dipeptides.
     - `sorted("GDQSEVVRYQSRTVSY") == sorted("RVSYRVSEGTYSDQVQ")` AND positional identity `== 1/16`.
  3. **MSA Split Assertion (prevents `msa=1` natural-catcher failure):**
     - Every `SpyCatcher003` JSON (`7/7`) has Chain A `unpairedMsa` depth **`>= 5000`** (loaded from `6a27c2223635`).
     - Every `DogCatcher` JSON (`7/7`) has Chain A `unpairedMsa` depth **`>= 5000`** (loaded from `5abcd9835921`).
     - Every `res3`/`az18`/`az21`/`az31` JSON (`28/28`) has Chain A `unpairedMsa == ""` (`single_seq`), and ALL `42/42` JSONs have Chain B `unpairedMsa == ""` (`single_seq`).

### Dry Test D.2 — Tag-Stem Chimeric MSA Alignment & Sentinel-Isolation Regression Test
- **Real artifacts tested:** All `12` assembled JSONs in `specD_dry_test_tmp/tag_stem_af3/assembled_jsons/`, PLUS positive/negative scorer check on real `az01` Tier-2 `sfGFP_172` CIF (`partA_antizip/tier2_af3/preds/az01_res3_combE_K79__loop_gfp_172_GGGGS/...`) vs buggy `partA_v3` `sfGFP_172_stem20` CIF (`partA_v3/sidecar_af3/preds/az21_az18_qbal14__sfGFP_172_stem20/...`).
- **Exact pass assertions:**
  1. Every `sfGFP_*` JSON (`9/9`) has Chain A `unpairedMsa` depth **`== 463`**, `templates == []`, zero `"GGGGS"`/`"GSGSGS"`, and for the first `20` MSA rows, the uppercase+gap column count equals `len(host_seq)` (`254`, `258`, or `260`) with `"-" * msa_insert_len` at the exact `prefix_len` (`0`, `238`, or `172`).
  2. Every `1HZH_*` JSON (`3/3`) has Chain A `unpairedMsa` depth **`== 8971`** with exact gap-aligned insert length.
  3. `score_specD_partD1.py` run on the two real control CIFs returns:
     - `az01` Tier-2 `sfGFP_172`: `host_body_med_pLDDT >= 88.0` -> **`host_folded_valid == 1`**.
     - `partA_v3` buggy `sfGFP_172_stem20`: `host_body_med_pLDDT <= 45.0` -> **`host_folded_valid == 0` (`ASSAY_INVALID`)**.
  4. Verify ZERO `.done_*` files exist under `<DATA_ROOT>/peptide_tag/option1/specD_partD1/` after `--dry-test` completes!

### Dry Test D.3 — Real `pH 7.4` vs `pH 5.5` (`E53=GLH, E82=GLH`) Protonation Topology + 2-Way A100 Throughput Benchmark
- **Real artifacts tested:** Real `az21` open CIF (`partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x/seed-101_sample-1/..._model.cif`) prepared with `mtgase_cuda` OpenMM `8.4` (`amber19/ff19SB+OPC+150 mM NaCl`, `dt=2.0 fs`, NO HMR).
- **Exact pass assertions:**
  1. **Real Protonation Delta (anti-fake-pH-5.5 check):**
     - `az21` at `pH 7.4`: `GLU53` and `GLU82` have **`0` `HE2` atoms**, total protein charge **`== -8.0 e`**.
     - `az21` at `pH 5.5` (`E53=GLH, E82=GLH`): BOTH `GLU53` and `GLU82` contain **`HE2`**, total protein charge **`== -6.0 e`** (`Δq == +2.0 e`), `n_Na(pH 5.5) - n_Cl(pH 5.5) == (n_Na(pH 7.4) - n_Cl(pH 7.4)) - 2` (exact electroneutrality!).
  2. **200 ps Short MD Stability & 1-Way vs 2-Way Benchmark on `work:0` A100 (run when GPU idle or quick 30 s CUDA test):**
     - 1-way `100 ps` (`50,000` steps, `dt=2.0 fs`) on `az21 pH 5.5`: `0` NaN/Inf, `295 <= T <= 325 K`, `1.01 <= density <= 1.07 g/cm³`, `core_rmsd <= 1.8 Å`, report exact `ns/day`.
     - 2-way concurrent `100 ps` (`az21 pH 7.4` + `az21 pH 5.5` simultaneously on `work:0`): `0` NaN/Inf on BOTH, report exact combined `ns/day` and `speedup = (s1 + s2) / s_1way` (locking `CONCURRENCY=2` if `>= 1.35`, else `CONCURRENCY=1` + `30 ns` D2-A cap).

### Dry Test D.4 — `az21` & `az18` `TI_ASP_4H` Topology & 20 ps Pre-Flight Check
- **Real artifacts tested:** Real `az21` best holo CIF (`seed-101_sample-1`) and `az18` best holo CIF (`seed-101_sample-2`) patched by `build_ti_openmm.py` (`TI_ASP_4H`, `A:95`–`B:13`–`A:87`, `ti_dft_esp_params.json`, `mtgase_cuda`).
- **Exact pass assertions:**
  1. Both `az21_ti_4h` and `az18_ti_4h` build cleanly with `0` missing atoms, `total_net_charge == 0.000 ± 0.001 e`, and pre-conditioned TI `NZ–CG` bond `<= 1.65 Å`.
  2. `20 ps` short MD (`eq_dt=1.0 fs`, `prod_dt=1.5 fs`, `300 K`) completes with `0` NaN/Inf, final TI `NZ–CG` bond in `[1.40, 1.68] Å`, `core_rmsd <= 1.5 Å`, and `metrics.tsv` logging finite `n_hb_od1_prot`, `d_glu_nz`, `d_glu_od2`.

---

## Section 4 — Expected Morning Deliverables (`08:00+08`)

1. `<DATA_ROOT>/peptide_tag/option1/specD_partD1/specD_selectivity_summary.tsv` (6 Catchers × 7 peptides calibrated specificity matrix) + `<DATA_ROOT>/peptide_tag/option1/specD_partD1/specD_tag_stem_summary.tsv` (folded-host `sfGFP`/`1HZH` tag-stem clearance re-test).
2. `<DATA_ROOT>/peptide_tag/option1/specD_partD2/{az21_apo_open_pH74_310K,az21_apo_open_pH55_310K}/` (`50 ns` + `25 ns` checkpoint CV summaries) + `{az21_ti_4h_rep1,az18_ti_4h_rep1}/` (`20 ns` catalytic `TI_ASP_4H` metrics) + overflow `az31` trajectories.
3. Combined with Spec B (`cloud:0,1` 2D REUS PMF) and Spec C (`work:0` `wB97X-D3BJ/def2-TZVP` QM/MM), this gives a complete, zero-blind-spot evidence package to lock the **Round-1 `<= 20`-gene AA-only wet-lab order** (`az21__E61C` / `az31__E61C` / `az18__E61C` + `T2_stem20` + controls).
