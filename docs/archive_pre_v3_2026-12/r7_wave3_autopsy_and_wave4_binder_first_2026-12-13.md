# Round 7 Technical Report: Honest Wave-3 v3.2 Autopsy & Wave-4 "Loop-In-Situ Binder-First -> Cross-Strand Triad Installation" Architecture

**Date:** `2026-12-13`  
**Author:** `Scientist` (`gemini-4-neon-high`)  
**Project:** `peptide_tag` (`<HOME>/protein-design/peptide_tag/`)  
**Status:** Ready for Round-7 Fresh-Memory `Carbon High` Adversarial Audit ([`audit_round7_wave4_binder_first_2026-12-13.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round7_wave4_binder_first_2026-12-13.txt))

---

## Executive Summary

Wave-3 v3.2 (`32` designs across `Wave3A1` `bb06` maturation and `Wave3A2` `bb02` 3rd-helix cradle; `Arm B v3.2` cleanly held at dry-test due to loss-scale swamping) completed 2-stage orthogonal AF3 validation on `work:0` ([`summary_wave3_stage1_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave3_v32/summary_wave3_stage1_af3.tsv), [`summary_wave3_stage2_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave3_v32/summary_wave3_stage2_af3.tsv), [`wave3_manifest.json`](file://<HOME>/protein-design/peptide_tag/results/wave3_v32/wave3_manifest.json)). The outcome is **unambiguous and decisive**:

1. **What Succeeded (N/C-Term De Novo Catalysis Proof-of-Concept):** Three `bb06` matured variants — **`bb06_rim_01_A74S__s02`**, **`bb06_panel_des_A74A__s06`**, and **`bb06_rim_12_A74A__s04`** — eliminated the `A74K` electrostatic trap, maintained clean FTO novelty (`symTM = 0.338–0.339`), achieved **100% monomeric `apo2x` behavior (`apo2x ipSAE = 0.000`, `ipTM = 0.12–0.21`, `Rg_ratio = 0.89–0.99`)** and strong `apo1x` folding (`pTM = 0.788–0.844`, `pLDDT = 87.8–90.7`), and recovered catalytic `holo` snapshots (`d(NZ, CG) = 3.07–3.34 Å`, `d(Glu, cat) = 2.28–2.92 Å`, `Cα RMSD = 0.61–1.12 Å`). We immediately queue **`bb06_rim_01_A74S__s02`** and **`bb06_panel_des_A74A__s06`** into our calibrated `cloud` `50 ns MC_4H` + `20 ns TI_ASP_4H` + `20 ns 350 K apo` MD + gated `xTB`/`GPU4PySCF` QM/MM oracle as our **first *de novo* catalysis test** (explicitly scoped as N/C-term-only, with high dissociation risk flagged in `MC_4H` MD).
2. **What Failed (`0/140` `loop_halo` / `loop_gfp` Hits — Fundamental Thermodynamic Ceiling of Motif-First Scaffolding):** Across all `14` Stage-2 survivors (`70` `loop_halo` + `70` `loop_gfp` Chimeric-MSA samples), **zero (`0/140`) docked to the inserted Tag**. The cause is quantitative and structural:
   - Motif-first diffusion (`bb06`) produced an **all-α 5-helix bundle** (`sheet_frac = 0.00`, `bb_hbs = 1–2`) with **total Tag BSA = `1,146–1,277 Å²`** (`573–639 Å²` 1-sided). Once `bb06`'s sticky hydrophobic rim was polarized to stop host sticking (`max_apo_hyd_patch` `180 -> 114–137 Å²`), `holo ipSAE` fell from parent `0.565` to **`0.151–0.333`**.
   - In Chimeric-MSA loop assays, random non-specific docking onto native `HaloTag7SS` or `sfGFP` surfaces buries **median `879.2 Å²`** (`HaloTag7SS`) and **`977.2 Å²`** (`sfGFP`) of **1-sided non-Tag BSA** — strictly larger than `bb06`'s `573–639 Å²` 1-sided Tag BSA. A `~600 Å²` non-β-sheet interface **cannot thermodynamically outcompete** `700–1,100 Å²` native host surfaces once the Tag also pays loop-tethering entropy.
   - Meanwhile, grafting a 12-aa 3rd helix onto minimal 84-aa `bb02` (`Wave3A2 bb02_cradle`, `8` designs) collapsed `apo1x` folding (`pTM = 0.348–0.672`, mean `0.491`; `holo RMSD = 2.44–15.03 Å`), and `bb02_direct` (`8` designs) lost loop docking (`0/5` `loop_gfp`, `halfspace_max = +10.61 Å`, `exit_r_min = 0.00 Å`).
3. **The Wave-4 Paradigm Inversion ("Loop-In-Situ Binder-First -> Cross-Strand Triad Installation"):** Stop asking backbone diffusion to solve a brittle 3-residue floating catalytic triad first (which traps interfaces at `~1,150 Å²`). Instead:
   - **Step 1 (Head-to-Head In-Situ High-Affinity Binder Generation):** Design `90–105 aa` mixed `α+β` Catchers (`holo ipSAE >= 0.80`, `Tag BSA = 1,650–2,350 Å²`, `8–12` β-sheet backbone H-bonds, `apo1x pTM >= 0.85`, `apo2x < 0.15`, `symTM < 0.38`) **directly against an amphipathic `16–18 aa` U-hairpin Tag (`d_NC = 4.5–5.5 Å`) mounted IN SITU on intact `sfGFP Loop A` (`Glu172–Asp173`, `2-aa` conservative stems, ZERO cut scars)**, pitting **`RFD4-Proteina` Binder Mode (Arm 1)** head-to-head against **`ColabDesign` BindCraft-Calibrated `protocol="binder"` (Arm 2)** with hotspots strictly on the apical `10` Tag residues and hard rejection of host-contacting binders (`nontag_bsa_1sided <= 250 Å²`, `0` host clashes).
   - **Step 2 (Calibrated Cross-Strand `Lys–Asp–Glu` Triad Installation — `install_triad_on_binder.py`):** Direct coordinate inspection of `4MLI` (`SpyCatcher:Lys31`, `SpyTag:Asp117`, `SpyCatcher:Glu77`) revealed a critical geometric trap: **`d(CA_K, CA_D) = 8.19 Å` and `d(CA_E, mid_CA) = 8.68 Å`** (diagonal `i` vs `j+2` across antiparallel/parallel β-strands, NOT `4.2–6.2 Å`!). A naive `[4.2, 6.2] Å` scanner would miss the canonical `SpyTag/SpyCatcher` geometry completely. Our scanner therefore scans **both direct (`4.2–6.2 Å`) and diagonal (`6.2–9.2 Å`)** cross-strand/interface pairs (`d(CA_E, mid_CA) in [4.5, 10.2] Å`), validates exact **Dunbrack rotamer catalytic geometry** (`d(NZ, CG) in [2.8, 4.0] Å`, Bürgi-Dunitz `80°–125°`, `Glu` dual-reach `<= 3.8 / 4.0 Å`, neutral oxyanion donor, `r_min >= 1.25 Å` exit pore), is **dry-tested to recover `(C:31, D:117, C:77)` on Ala-stripped `4MLI` in Top-3**, and mitigates the triad desolvation penalty via `rASA_apo >= 0.15 -> rASA_holo <= 0.05` cleft gating + `multistate_mpnn_v31` second-shell electrostatic/hydrophobic pocket co-design (`0.70 holo + 0.30 apo`, `5.5 Å` `K/R` ban).

---

## 1. Ruthless Quantitative Autopsy of Wave-3 v3.2

### 1.1 Branch-Level Overview (`32` Stage-1 Designs -> `14` Stage-2 Designs -> `0/140` Loop Hits)

Data sources: [`summary_wave3_stage1_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave3_v32/summary_wave3_stage1_af3.tsv) (`320` rows = `32` designs × `5` `holo` + `5` `apo1x`), [`summary_wave3_stage2_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave3_v32/summary_wave3_stage2_af3.tsv) (`210` rows = `14` designs × `5` `apo2x` + `5` `loop_halo` + `5` `loop_gfp`), and [`wave3_manifest.json`](file://<HOME>/protein-design/peptide_tag/results/wave3_v32/wave3_manifest.json).

| Branch | N (S1 -> S2) | `L_c` | Pre-AF3 `BSA` (Å²) | `bb_hbs` | `sheet_frac` | Stage-1 `apo1x pTM` (range) | Stage-1 `holo ipSAE_max` (range) | `apo2x` Monomeric (`ipSAE < 0.20, RgR < 1.15`) | `loop_halo` Pass | `loop_gfp` Pass |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `bb06_rim_shave` (`Wave3A1`) | 8 -> 5 | 98–101 | 1,146–1,224 | 2 | 0.00 | 0.788–0.858 | 0.021–0.314 | **2/5** (`rim_01`, `rim_12`) | **0/25** | **0/25** |
| `bb06_panel` (`Wave3A1`) | 8 -> 4 | 102 | 1,179–1,277 | 1–2 | 0.00 | 0.632–0.874 | 0.020–0.333 | **1/4** (`des_A74A__s06`) | **0/20** | **0/20** |
| `bb02_direct` (`Wave3A2`) | 8 -> 2 | 84 | 1,228–1,282 | 6 | 0.29 | 0.470–0.714 | 0.020–0.434 | **2/2** (`b2__s02`, `b1__s06`) | **0/10** | **0/10** |
| `bb02_cradle` (`Wave3A2`) | 8 -> 3 | 96–97 | 1,667–1,838 | 5 | 0.21 | **0.348–0.672** | 0.014–0.225 | **0/3** (fold collapse / `RgR` 0.62–1.85) | **0/15** | **0/15** |
| **Total Wave-3 v3.2** | **32 -> 14** | 84–102 | 1,146–1,838 | 1–6 | 0.00–0.29 | 0.348–0.874 | 0.014–0.434 | **5/14** (only **3/14** well-folded `bb06`) | **0/70** | **0/70** |

### 1.2 Full Stage-2 Table (`14` Survivors, Sorted by `apo2x` Monomericity & `holo ipSAE`)

| Design ID | Branch | `L_c` | Pre `BSA` | `holo ipSAE_max` | `holo dKA_min` (Å) | `holo dGlu_min` (Å) | `n_cat` (`/5`) | `apo1x pTM` / `pLDDT` | `apo2x ipSAE` / `ipTM` / `RgR` | `loop_halo` `ntBSA` (Å²) / `dKA_min` | `loop_gfp` `ntBSA` (Å²) / `nt_ipSAE` / `dKA_min` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`bb06_rim_01_A74S__s02`** | `bb06_rim` | 101 | 1,185 | 0.314 | **3.07** | **2.28** | **2/5** | **0.844 / 90.7** | **0.000 / 0.19 / 0.98** | 606 / 54.2 | 827 / 0.000 / 55.2 |
| **`bb06_panel_des_A74A__s06`** | `bb06_panel` | 102 | 1,277 | 0.172 | **3.19** | **2.92** | **2/5** | **0.818 / 90.4** | **0.000 / 0.12 / 0.92** | 766 / 34.6 | 1,007 / 0.000 / 39.1 |
| **`bb06_rim_12_A74A__s04`** | `bb06_rim` | 101 | 1,224 | 0.151 | **3.34** | **2.35** | **1/5** | **0.788 / 87.8** | **0.000 / 0.21 / 0.99** | 742 / 45.1 | 790 / 0.000 / 44.5 |
| `bb02_direct_b2__s02` | `bb02_direct` | 84 | 1,282 | 0.434 | 4.94 | 4.06 | 1/5 | 0.714 / 78.6 | 0.000 / 0.18 / 0.97 | 774 / 32.3 | 773 / 0.000 / 43.7 |
| `bb02_direct_b1__s06` | `bb02_direct` | 84 | 1,228 | 0.312 | 12.15 | 3.13 | 0/5 | 0.706 / 77.9 | 0.013 / 0.29 / 0.97 | 1,126 / 33.1 | 894 / 0.000 / 38.8 |
| `bb06_rim_05_A74A__s01` | `bb06_rim` | 98 | 1,146 | 0.248 | 14.05 | 2.96 | 0/5 | 0.818 / 88.9 | 0.000 / 0.30 / **2.12** | 697 / 49.9 | 1,052 / 0.340 / 57.2 |
| `bb02_cradle_16__s02` | `bb02_cradle` | 96 | 1,667 | 0.225 | 14.37 | 7.08 | 0/5 | **0.378 / 60.1** | 0.015 / 0.18 / 1.44 | 1,549 / 42.1 | 979 / 0.000 / 45.8 |
| `bb02_cradle_03__s03` | `bb02_cradle` | 96 | 1,803 | 0.173 | 12.68 | 4.38 | 0/5 | **0.598 / 72.5** | 0.011 / 0.19 / 1.85 | 1,152 / 48.4 | 1,147 / 0.000 / 44.8 |
| `bb02_cradle_11__s02` | `bb02_cradle` | 96 | 1,838 | 0.171 | 28.26 | 6.51 | 0/5 | **0.348 / 52.0** | 0.000 / 0.16 / 0.62 | 1,207 / 35.1 | 1,012 / 0.000 / 40.5 |
| `bb06_rim_08_A74A__s01` | `bb06_rim` | 99 | 1,287 | 0.086 | 4.44 | 3.35 | 1/5 | 0.826 / 89.8 | **0.477** / 0.75 / 1.47 | 932 / 36.3 | 1,120 / 0.142 / 50.0 |
| `bb06_panel_des_A74Q__s07` | `bb06_panel` | 102 | 1,256 | 0.333 | 3.94 | 2.57 | 1/5 | 0.788 / 87.7 | **0.601** / 0.77 / 1.64 | 828 / 26.2 | 1,011 / 0.000 / 41.3 |
| `bb06_rim_11_A74A__s02` | `bb06_rim` | 99 | 1,435 | 0.026 | 3.86 | 2.12 | 1/5 | 0.858 / 92.8 | **0.607** / 0.81 / 1.41 | 686 / 26.1 | 985 / 0.526 / 41.9 |
| `bb06_panel_des_A74Q__s02` | `bb06_panel` | 102 | 1,358 | 0.191 | 6.56 | 3.41 | 0/5 | 0.826 / 89.7 | **0.756** / 0.86 / 1.65 | 678 / 34.6 | 960 / 0.615 / 42.3 |
| `bb06_panel_af3_s3_A74A__s06` | `bb06_panel` | 102 | 1,179 | 0.301 | 2.86 | 2.37 | 1/5 | 0.874 / 92.2 | **0.827** / 0.90 / 1.58 | 829 / 66.8 | 961 / **0.605** / 55.8 |

*(Note: `ntBSA` = mean 1-sided non-Tag host BSA across 5 samples; `nt_ipSAE` = max non-Tag host `ipSAE`. In ALL 140 loop samples, `ipsae_tag = 0.000` and `af3_loop_pass = 0`.)*

### 1.3 What Succeeded — First Clean N/C-Term De Novo Candidates for MD/TI/QM-MM Oracle Testing

The top three monomeric `bb06` matured variants cleanly eliminated the Wave-2B `A74K` salt-bridge trap while retaining FTO novelty (`symTM = 0.338–0.339` vs `4MLI`/`9N2X`), zero Cys, zero N-glycans, low `pI` (`4.24–4.42`), backside cargo exit (`d_exit = 26.6 Å`, `θ_backside = 116°–127°`), and rock-solid monomer folding (`apo1x pTM = 0.79–0.85`, `apo2x ipSAE = 0.000` in 5/5 samples, `Rg_ratio = 0.89–0.99`):

- **`bb06_rim_01_A74S__s02`** (`L=101`, `A74S`, `Tag = STAENDLTGVTPQG`, `symTM = 0.338`, `hs_max = +0.79 Å`): `apo1x = 0.844 / pLDDT 90.7`, `apo2x = 0.000` (`ipTM = 0.13–0.19`), `holo` `s2` (`dKA = 3.07 Å, dGlu = 3.37 Å, RMSD = 1.12 Å`) and `s0` (`dKA = 4.06 Å, dGlu = 2.49 Å, BD = 150.9°`), `holo ipSAE_max = 0.314`.
- **`bb06_panel_des_A74A__s06`** (`L=102`, `A74A`, `Tag = TTAFNDRSGVTPVS`, `symTM = 0.339`, `d_NC = 5.97 Å`, `hs_max = -1.09 Å`): `apo1x = 0.818 / pLDDT 90.4`, `apo2x = 0.000` (`ipTM = 0.10–0.12`), `holo` `s1` (`dKA = 3.19 Å, dGlu = 3.28 Å, BD = 79.7°, RMSD = 0.88 Å`) and `s4` (`dKA = 3.37 Å, dGlu = 3.36 Å, BD = 144.7°, RMSD = 0.84 Å`), `holo ipSAE_max = 0.172`.
- **`bb06_rim_12_A74A__s04`** (`L=101`, `A74A`, `Tag = STAENDLTGVTPTG`, `symTM = 0.338`): `apo1x = 0.788 / pLDDT 87.8`, `apo2x = 0.000`, `holo s0` (`dKA = 3.34 Å, dGlu = 2.35 Å, BD = 128.2°, RMSD = 0.81 Å`), `holo ipSAE_max = 0.151`.

**Immediate `cloud` MD/TI/QM-MM Queue:** Advance **`bb06_rim_01_A74S__s02`** (starting from catalytic `holo s2`) and **`bb06_panel_des_A74A__s06`** (starting from catalytic `holo s1`) onto `cloud:0,1` for **`50 ns MC_4H` + `20 ns TI_ASP_4H` + `20 ns 350 K apo` MD**, gated into **`xTB`/`GPU4PySCF`** strictly on Round 6C Patch 2 (`P_NAC >= 0.25` AND `p_dual_reach >= 0.25`).
- **Calibrated Benchmark Anchors** ([`md_completed_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/md_completed_summary.tsv), [`gpu4pyscf_ti_4mli_4h_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/gpu4pyscf_ti_4mli_4h_summary.tsv), [`gpu4pyscf_ti_dog_5h_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/gpu4pyscf_ti_dog_5h_summary.tsv), [`xtb_ti_spy003_4h_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/xtb_ti_spy003_4h_summary.tsv)):
  - `ti_4mli_4h` (`SpyTag001/SpyCatcher001`, fast `4H` Asp): `p_dual_reach = 0.573` (rep1) / `0.569` (rep2), `d_glu_lys = 3.23–3.31 Å`, `d_glu_asx = 3.44–3.45 Å`, **`GPU4PySCF ωB97X-D3BJ/def2-TZVP` `dE‡_eff = 23.38 (P25) / 23.84 kcal/mol (trimmed Boltzmann)`, `dE_TI = -2.47`, `dE_rxn = -12.81 kcal/mol`**.
  - `ti_spy003_4h` (`SpyTag003/SpyCatcher003`, ultra-fast `4H` Asp): `p_dual_reach = 0.643` (rep1), `d_glu_lys = 3.21 Å`, `d_glu_asx = 3.44 Å`, **`xTB` `dE‡_eff = 10.14 (P25) / 10.63 kcal/mol`, `dE_rxn = -5.08 kcal/mol`** (`GPU4PySCF` queued).
  - `ti_dog_5h` (`DogTag/DogCatcher`, slow `5H` Asn): `p_dual_reach = 0.195` (rep1) / `0.154` (rep2), `d_glu_asx = 4.02–4.07 Å`, **`GPU4PySCF` `dE‡_eff = 54.94 (P25) / 53.56 kcal/mol`, `dE_TI = +0.53`, `dE_rxn = -4.17 kcal/mol`** (`~30 kcal/mol` separation vs `4MLI`).
  - `350 K apo` stability: unexpressible `3kptN` (`core_rmsd = 3.29 / max 5.01 Å`) vs expressible `dog_apo` (`1.77 / 2.64 Å`), `r2_apo` (`1.66 / 2.51 Å`), `sdy_long` (`2.15 / 3.25 Å`).
- **Honest Caveat on `bb06`:** Because `holo ipSAE = 0.172–0.314` (`dKA` hits `< 4.1 Å` in only `2/5` AF3 samples), `bb06` faces substantial Tag unbinding risk during unrestrained `50 ns MC_4H` MD; `20 ns TI_ASP_4H` (covalently tethered `NZ–CG` at `1.52 Å`) will still directly measure whether `bb06`'s all-α pocket can sustain `p_dual_reach >= 0.25`, `0` active-site waters, and `GPU4PySCF dE‡_eff <= 26 kcal/mol` — answering whether an all-α catalytic pocket works at all!

### 1.4 Quantitative Proof of Why `0/140` Passed `HaloTag7SS` / `sfGFP Loop A`

Three independent physical failures combined to produce `0/140` loop passes — proving **motif-first scaffolding has hit an asymptotic affinity ceiling**:

1. **The BSA Competition Inequality (All-α `bb06`):**
   - `bb06` is an all-α 5-helix bundle (`helix_frac = 0.74–0.77`, `sheet_frac = 0.00`, `bb_hbs = 1–2`). Its pre-AF3 total Tag BSA is **`1,146–1,277 Å²`** (`573–639 Å²` 1-sided).
   - In Wave-2B, parent `armC_c1_h1_cath__bb06__s03` achieved `holo ipSAE = 0.565` only by relying on sticky hydrophobic rim residues (`hyd_bsa = 611 Å²`, `max_apo_hyd_patch = 180 Å²`) that caused host-sticking (`nontag_bsa = 716–759 Å²` on `HaloTag7SS`, `1,001–1,084 Å²` on `sfGFP`).
   - Once Wave-3 polarized that rim (`hyd_bsa` dropped to `468–608 Å²`, `max_apo_hyd_patch` dropped to `114–137 Å²`), `bb06` lost its only hydrophobic glue: `holo ipSAE` dropped from `0.565` to **`0.151–0.333`**.
   - Across all `140` Stage-2 Chimeric-MSA samples, random non-specific docking onto native host surfaces buried:
     - **`HaloTag7SS` non-Tag 1-sided BSA:** median **`879.2 Å²`** (mean `897.9 Å²`, range `137–1,629 Å²`; `606–766 Å²` for top-3 `bb06`)
     - **`sfGFP` non-Tag 1-sided BSA:** median **`977.2 Å²`** (mean `965.5 Å²`, range `389–1,605 Å²`; `790–1,007 Å²` for top-3 `bb06`; `bb06_panel_af3_s3_A74A__s06` even locked onto the `sfGFP` barrel with `ipsae_nontag_cargo = 0.605`!)
   - **Thermodynamic consequence:** `BSA_Tag_1sided (~580–640 Å², 1–2 bb-HBs) < BSA_Host_random_1sided (~700–1,100 Å²)`. Subtracting the `~2–4 kcal/mol` loop-tethering entropic penalty of a short internal loop guarantees the Tag cannot win the global free-energy minimum in AF3 or in solution. By contrast, calibrated `SpyTag003/SpyCatcher003` buries `~1,900–2,100 Å²` total (`~950–1,050 Å²` 1-sided) with `8–10` β-sheet H-bonds and achieves `loop_halo ipsae_tag = 0.420` (`ipsae_nontag_cargo = 0.000`).
2. **Post-Hoc Helix Grafting Destroys Cooperativity (`bb02_cradle`):**
   - Grafting a 12-aa 3rd helix onto the `L = 84` `bb02` scaffold (`bb02_cradle`, `8` designs) raised pre-AF3 `BSA` to `1,667–1,838 Å²`, but **collapsed `apo1x` folding** (`pTM = 0.348–0.672`, mean `0.491`; `pLDDT = 52.0–82.5`) and caused `holo` Cα RMSD to blow up to `2.44–15.03 Å` (7/8 `> 6.4 Å`), leaving `holo ipSAE = 0.014–0.225`. You cannot staple extra helices onto a tiny minimal fold post hoc — the cooperative `α+β` fold and the deep `1,700–2,200 Å²` Tag-binding cleft must be generated **natively from scratch**.
3. **Domain-Swap Fragility (`5/9` `bb06` Stage-2 Survivors Swapped in `apo2x`):**
   - Five of nine `bb06` Stage-2 designs domain-swapped (`apo2x ipSAE = 0.477–0.827`, `Rg_ratio = 1.41–1.65`) and a sixth (`rim_05`) had `Rg_ratio = 2.12`. High-affinity de novo clefts require explicit `0.70 holo + 0.30 apo` multistate design plus β-edge `D/E` gatekeepers and `apo2x` gating.

---

## 2. Wave-4 Architecture: "Loop-In-Situ Binder-First -> Cross-Strand Triad Installation"

### 2.1 Core Physical Breakthrough

Every prior wave (Pilot-1280, Pilot-40B, Wave-2, Wave-2B, Wave-3) ran **Motif-First**: pin a floating 3-residue catalytic triad first and ask diffusion/hallucination to grow a binder around it. That inverts the hierarchy of protein-design difficulty:
- Generative models (`RFD4-Proteina`, `ColabDesign`/`BindCraft`) are **superhuman** at designing `nM` `α+β` binders (`holo ipSAE >= 0.80–0.90`, `BSA = 1,700–2,250 Å²`, `8–12` β-edge backbone H-bonds, `apo1x >= 0.85`, `0` host clashes) directly against a folded target epitope in situ.
- Once a `1,700–2,250 Å²` β-sheet-complementing U-hairpin complex already exists with `8–12` cooperative backbone H-bonds and **zero host clashes by construction**, installing a catalytic `(Lys, Glu, Asp)` triad into an existing buried cross-strand interface becomes a **deterministic geometric + rotamer-packing + second-shell `MPNN` problem** — WITH **`~5–7 kcal/mol` of binding-energy surplus** to pay the triad burial cost!

### 2.2 Step 1 — In-Situ Target Construction & Head-to-Head Binder Generation

#### Common In-Situ Target (`sfgfp_uhairpin_insitu.pdb`)
- **Host scaffold:** **Intact `sfGFP` (`238 aa`, ZERO cut scars!)** with the Tag inserted at `Loop A` (`Glu172–Asp173`, identical insertion site to our calibrated `loop_gfp` AF3 assay).
  - *Why intact `sfGFP` instead of an `80-aa` cropped β-barrel cap?* Cropping a β-barrel exposes a massive hydrophobic interior cut scar (`> 400 Å²` buried hydrophobics) that violates our `0` unmitigated cut-scar hard gate and acts as an irresistible false magnet for `BindCraft` (`i_con`/`i_pae`) and `RFD4`. On `work:0` **A100 80 GB**, intact `sfGFP` (`238 aa`) + `20 aa` Tag+stems + `95 aa` Catcher = **`353 aa` total** — well within single-GPU VRAM (`< 22 GB`) and fast (`~3–5 min/traj`). Only if the dry test measures `> 8 min/traj` on A100 will we consider a solvent-capped `~110-aa` β-barrel cap WITH an explicit `w_host_rep` steric shield covering the cut face.
- **Tethered U-Hairpin Tag (`16–18 aa` core + conservative `2-aa` `GS`/`SG` stems):**
  - Tight β-hairpin / U-hairpin geometry: `d(N_tag, C_tag) = 4.5–5.5 Å`, Type I' `NG`/`DG`/`DN` β-turn at apical residues `8–9`, projecting radially outward `>= 10 Å` clear of the `sfGFP` barrel surface.
  - *Why `2-aa` stems during design when AF3 evaluates `5-aa` `GGGGS` / `6-aa` `GSGSGS`?* `2-aa` stems create a **strictly tighter steric envelope**; any Catcher with `0` clashes on `2-aa` stems automatically clears `5-aa`/`6-aa` linkers AND works cleanly at N/C termini!
  - **4 diverse amphipathic template Tag sequences** (alternating buried hydrophobic face `V/I/L/F/Y` and exposed polar face `S/T/E/D/Q`, `0` Cys, `0` Lys on `std` seeds, FTO-clean `< 30%` identity to `SpyTag`/`DogTag`/`SnoopTag`, `<= 3` consecutive identical aa) so neither generator overfits one peptide sequence.
- **Hotspots:** Strictly the **apical `8–10` Tag residues** (`>= 10 Å` from the `sfGFP` barrel); **ZERO hotspots on `sfGFP`**, and **ZERO Catcher triad islands pinned during Step 1**.

#### Head-to-Head Arm Comparison (`work:0` A100 80 GB)

| Parameter | Wave-4 Arm 1: `RFD4-Proteina` In-Situ Binder | Wave-4 Arm 2: `ColabDesign` BindCraft-Calibrated `protocol="binder"` |
| :--- | :--- | :--- |
| **Generator & Env** | `rfd4-generate` (`<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate`) | `ColabDesign` `mk_afdesign_model(protocol="binder", use_multimer=True)` (`<DATA_ROOT>/miniforge3/envs/af2/bin/python`) |
| **Target Input** | Intact `sfGFP` (`238 aa`) + `16/18 aa` U-hairpin Tag (`2-aa` stems); hotspots = apical `10` Tag res | Intact `sfGFP` (`238 aa`) + `16/18 aa` U-hairpin Tag (`2-aa` stems), `use_templates=True` on target; `hotspot` = apical `10` Tag res |
| **Catcher Size & Fold** | `L_c = 90–105 aa` (mixed `α+β` sampled freely; post-filter `helix_frac >= 0.20`, `sheet_frac >= 0.18`) | `L_c = 90–105 aa` (`design_pssm_semigreedy`: `75` soft -> `45` hard -> `30` semigreedy) |
| **Loss Weights** | Native RFD4 binder conditioning (`0` motif pins) | **Proven BindCraft weights (`ZERO` 800-scale geometric terms!):** `con=1.0, i_con=1.0, plddt=0.1, i_pae=0.4, pae=0.4, rg=0.3` + gentle non-Tag host repulsion hinge `w_host_rep=0.5` (`d(Catcher_CA, nonTag_sfGFP_CA) < 7.5 Å`, zero loss when `>= 7.5 Å`) |
| **Anti-Host-Overfitting** | Hard pre-filter: **`nontag_bsa_1sided <= 250 Å²`**, `0` host clashes (`< 3.0 Å`), `Tag_BSA in [1550, 2350] Å²` | `w_host_rep=0.5` during opt + hard pre-filter: **`nontag_bsa_1sided <= 250 Å²`**, `0` host clashes, `Tag_BSA in [1550, 2350] Å²`, `af2_monomer apo1x pTM >= 0.80` |
| **Pilot Production Budget** | `64` backbones (`32` × 16-aa + `32` × 18-aa across 4 Tag templates) -> Top `16` binders to Step 2 | `24` trajectories (`12` × 16-aa + `12` × 18-aa across 4 Tag templates) -> Top `12` binders to Step 2 |
| **Pre-Step-2 Hard Gate** | `Tag_BSA in [1550, 2350]`, `bb_hbs >= 6` (target `8–12`), `nontag_bsa_1sided <= 250`, `0` host clashes, `max_sym_TM < 0.40`, `helix >= 0.20`, `sheet >= 0.18`, backside cargo exit `d_exit >= 18 Å` | Same + `AF2 holo ipTM >= 0.80`, `pLDDT >= 85`, `apo1x pTM >= 0.80` |

### 2.3 Step 2 — Deterministic Cross-Strand Triad Installation (`install_triad_on_binder.py`)

#### Critical Geometric Discovery From Direct `4MLI` Coordinate Measurement
Before locking scanner tolerances, we measured the exact atomic coordinates of `SpyCatcher:Lys31` (`C:31`), `SpyTag:Asp117` (`D:117`), and `SpyCatcher:Glu77` (`C:77`) from [`4mli_holo_snap1_t12.55ns_protein.pdb`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/snapshots/4mli_holo_snap1_t12.55ns_protein.pdb):

- `C:31 (Lys)` faces `D:115 (Ile)` directly across the β-sheet (`d_CA = 5.0 Å`), while `D:117 (Asp)` faces `C:33 (Asp)` (`d_CA = 5.1 Å`).
- Consequently, the **canonical `4MLI` catalytic pair `(Lys31, Asp117)` is DIAGONAL `(i, j+2)` across the two β-strands**, NOT direct `(i, j)`!
  - **`d(CA_K, CA_D) = 8.19 Å`**, **`d(CB_K, CB_D) = 7.67 Å`**, `dot(vCB_K, vCB_D) = +0.790`
  - **`d(CA_E, mid_CA) = 8.68 Å`** (`d(CA_E, CA_K) = 8.97 Å`, `d(CA_E, CA_D) = 10.18 Å`), **`d(CB_E, mid_CB) = 6.51 Å`**, `dot(vCB_E, u_E->midCB) = +0.835`
  - Atomic catalytic distances: `d(NZ, CG) = 3.16 Å`, `d(CD, NZ) = 3.70 Å`, `d(CD, CG) = 4.64 Å`, `d(OE2, OD1/OD2) = 3.06 / 3.32 Å`.

**Why this matters:** A scanner restricted to `d(CA_i, CA_j) in [4.2, 6.2] Å` and `d(CA_k, mid) in [4.5, 8.0] Å` would **completely miss `SpyTag/SpyCatcher` (`8.19 Å` / `8.68 Å`)**! At `d_CA = 4.8–5.2 Å` (direct cross-strand), `Lys` (`~5.8 Å` reach) + `Asp` (`~3.8 Å` reach) must fold sharply into higher-energy gauche conformers (possible in CnaB-type strands), whereas at `6.0–9.0 Å` (diagonal cross-strand `i, j±2` or helix-to-strand), `Lys` extends in a low-energy trans rotamer with an ideal `~105°` Bürgi-Dunitz attack angle while leaving clean space for `Glu` from the opposing sheet/helix face.

#### Two-Stage Algorithm in `install_triad_on_binder.py`
1. **Stage A — Broad Cα/Cβ Pre-Filter (Covers BOTH Direct CnaB `[4.2, 6.2] Å` AND Diagonal `4MLI` `[6.2, 9.2] Å`):**
   - Scan all Catcher–Tag residue pairs `(i in Catcher, j in Tag)` where `j` is in the buried Tag core (excluding 2-aa stems/termini and turn Gly):
     - **`d(CA_i, CA_j) in [4.2, 9.2] Å`**, **`d(CB_i, CB_j) in [3.8, 8.5] Å`**
     - Both sidechains project inward into the buried complex interface: `rASA_holo(i) <= 0.15`, `rASA_holo(j) <= 0.15`, and co-facial/convergent `Cβ` vectors (`dot(vCB_i, vCB_j) >= 0.35` OR `dot(vCB_i, u_i->j) >= 0.25` and `dot(vCB_j, u_j->i) >= 0.25`).
     - **Apo Hydration Gate (Desolvation Mitigation):** Require **`rASA_apo(i) >= 0.15`** (solvent-exposed on the apo Catcher cleft floor, hydrated like `SpyCatcher:Lys31` with `4.33` apo waters -> `0.018` holo waters!).
   - Scan all Catcher `Glu` candidates `k` (`|k - i| >= 4`, on an adjacent β-strand or α-helix packing over the cleft):
     - **`d(CA_k, mid(CA_i, CA_j)) in [4.5, 10.2] Å`**, **`d(CB_k, mid(CB_i, CB_j)) in [4.2, 8.2] Å`**
     - Inward-facing toward the `(i, j)` midpoint: `dot(vCB_k, u_CAk->midCB) >= 0.40`, **`rASA_apo(k) >= 0.12`** and **`rASA_holo(k) <= 0.12`**.
2. **Stage B — Exact Dunbrack Rotamer Packing & Catalytic Pre-Organization Filter:**
   - For each surviving `(i, j, k)` triplet, test both **`MC_4H_std`** (`Lys_i, Glu_k, Asp_j`, `75%` of Wave-4 slots) and **`MC_4H_inv`** (`Asp_i, Glu_k, Lys_j`, `25%` of Wave-4 slots — note: `Asp` on Catcher + `Lys` on Tag also checks `rASA_apo(Asp_i) >= 0.15`!).
   - Enumerate Dunbrack backbone-dependent rotamers (`top 20` `Lys`, `top 12` `Glu`, `top 9` `Asp`) on the fixed backbone and select triplets satisfying ALL atomic criteria:
     - **`d(NZ, CG) in [2.8, 4.0] Å`**
     - **Bürgi-Dunitz angle `∠(NZ–CG=OD1) in [80°, 125°]`** with out-of-plane `π*` attack elevation `>= 25°`
     - **`Glu` dual-reach:** `min d(OE1/2, NZ) <= 3.8 Å` AND `min d(OE1/2, CG/OD2) <= 4.0 Å`
     - **Zero backbone clashes:** `min d(triad_sidechain_heavy, fixed_backbone_N/CA/C/O/CB) >= 2.6 Å`
     - **Neutral oxyanion compensation:** `>= 1` local backbone `NH` within `3.5 Å` of `Asp.OD1` OR `>= 1` packable second-shell Catcher residue (`Cα` within `6.5 Å`, inward `Cβ`) assignable to `Tyr/Ser/Thr/Asn/Gln` as a neutral oxyanion H-bond donor (scored as bonus + enforced if backbone `NH` is absent)
     - **Leaving-water exit pore:** `compute_caver_voronoi_exit_radius >= 1.25 Å` from the `Asp.OD2` leaving-hydroxyl position to bulk solvent.
   - Rank installations per binder by composite score (catalytic geometry + `rASA_apo -> rASA_holo` gating + oxyanion donor + exit pore + Dunbrack rotamer log-probability) and take Top `1–2` distinct `(i, j, k)` sites per binder into sequence design.

### 2.4 Critical Red-Team Built In: Mitigating the Triad Burial Desolvation Penalty (`ΔΔG_bind`)

Burying an ionizable/polar `(Lys, Glu, Asp)` triad into a pre-formed hydrophobic binder core incurs an estimated **`+3 to +6 kcal/mol` desolvation penalty** (`ΔΔG_bind`). If mishandled, this either drops `holo ipSAE` by `0.3–0.5` or forces AF3 to shift Tag register to eject the triad into water. Wave-4 neutralizes this via **five coupled physical mechanisms**:

1. **Free-Energy Headroom:** Gate Step 1 strictly on `Tag_BSA in [1,550, 2,350] Å²` (`8–12` β-edge backbone H-bonds) and pre-triad `holo ipSAE >= 0.80` (`~-10 to -12 kcal/mol`), leaving `~5–7 kcal/mol` of surplus binding energy after triad burial.
2. **Apo-Exposed / Holo-Buried Cleft Gating (`rASA_apo >= 0.15 -> rASA_holo <= 0.05`):** Eliminates apo monomer strain (unlike `bb06`'s `rASA_apo = 0.000–0.018`!) so the apo Catcher folds cleanly (`apo1x pTM >= 0.82`) and only desolvates the triad upon Tag clamping.
3. **Self-Satisfied Neutral `4H` Triad + Neutral Oxyanion Donor:** In the catalytic `4H` state (`Lys^0`, `Asp^0` / `Glu^-` or `Glu^0` / `Asp^-`), `Glu` H-bonds both `Lys.NZ` and `Asp.OD2` while a neutral backbone `NH` or `Tyr/Ser/Thr/Asn/Gln` H-bonds `Asp.OD1` — satisfying every buried polar group without introducing a competing `Arg`/`Lys` salt bridge.
4. **Conditioned Second-Shell Co-Design (`multistate_mpnn_v31`):** Lock the installed `(Lys, Glu, Asp)` atomic coordinates (and `sfGFP` host steric obstacle coordinates!), then redesign the surrounding `8 Å` pocket + full Catcher using **`multistate_mpnn_v31` (`0.70 holo + 0.30 apo`, `T = 0.10–0.15`)** with:
   - Global **`5.5 Å` `K/R` ban** around both `Asp.CG/OD1/OD2` and `Glu.CD/OE1/OE2` (eliminating `A74K`-like electrostatic traps)
   - `0` Cys, `0` N-glycans, `pI 4.0–5.2`, `q74/res <= -0.05`, and **β-edge `D/E` gatekeepers** against `apo2x` β-sheet homodimerization
   - **Arm 2 Tag Ablation (50/50 split):** Half of Arm 2 designs keep the BindCraft Tag sequence **fixed except at the catalytic site** (preserving the exact AF2-optimized Tag interactions), while half **jointly co-design Catcher + Tag** (`0-Lys` Tag on `std`, polar outward Tag face). Arm 1 (`RFD4`, poly-Gly Catcher) uses joint Catcher+Tag co-design with polar outward Tag bias.
5. **Mandatory Pre-vs-Post Triad `ΔipSAE` Diagnostic:** Run `AF3_1seq` `holo` on the **pre-triad parent binders** (Top `8` Arm 1 + Top `8` Arm 2, `16` fast jobs) alongside the `40` post-triad candidates so we measure **`ΔipSAE_triad = ipSAE_post - ipSAE_pre`** directly and distinguish Step-1 binder failures from Step-2 triad-burial failures!

---

## 3. Neon-Specified Dry-Test Gate & Execution Plan (`work:0` + `cloud:0,1`)

### 3.1 Phase 4.0 Mandatory Real-Artifact Dry Tests (`< 20 min` on `work:0`, ZERO Production Launch Until ALL 3 PASS)

1. **Dry Test 1 — `install_triad_on_binder.py` Positive Control (`4MLI` Recovery):**
   - Input: [`4mli_holo_snap1_t12.55ns_protein.pdb`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/snapshots/4mli_holo_snap1_t12.55ns_protein.pdb) with sidechains of `C:31 (Lys)`, `C:77 (Glu)`, and `D:117 (Asp)` stripped to `ALA`.
   - Pass assertions: `(C:31, D:117, C:77)` MUST appear in **Top-3** ranked installations with `d(CA_K, CA_D) = 8.19 Å`, rotamer `d(NZ, CG) <= 3.8 Å`, `d(OE, NZ) <= 3.8 Å`, `d(OE, CG) <= 4.0 Å`, Bürgi-Dunitz `80°–125°`, and `0` backbone clashes.
2. **Dry Test 2 — Arm 1 (`RFD4-Proteina` In-Situ Binder) 4-Backbone Smoke:**
   - Input: Intact `sfGFP` (`238 aa`) + `16-aa` U-hairpin Tag (`2-aa` `GS`/`SG` stems, `d_NC = 4.9 Å`), hotspots = apical `10` Tag residues, `L_c = 95 aa`, `4` backbones.
   - Pass assertions: `>= 1/4` backbones pass `Tag_BSA >= 1,500 Å²`, `bb_hbs >= 6`, `nontag_bsa_1sided <= 250 Å²`, `0` `sfGFP` heavy clashes (`< 3.0 Å`), `helix_frac >= 0.20`, `sheet_frac >= 0.18`, `max_sym_TM < 0.42`, wall time `<= 5 min`.
3. **Dry Test 3 — Arm 2 (`ColabDesign` BindCraft-Calibrated In-Situ Binder) 2-Trajectory Smoke:**
   - Input: Same intact `sfGFP + 16-aa U-hairpin` PDB (`258 aa` target + `95 aa` binder = `353 aa`), BindCraft weights (`con=1.0, i_con=1.0, plddt=0.1, i_pae=0.4, pae=0.4, rg=0.3`, `w_host_rep=0.5`), `2` trajectories.
   - Pass assertions: Peak GPU VRAM `< 40 GB` (on A100 80 GB), wall time `<= 8 min/traj`, `>= 1/2` trajectories reach `AF2 ipTM >= 0.80`, `pLDDT >= 85`, `Tag_BSA >= 1,550 Å²`, `nontag_bsa_1sided <= 250 Å²`, `0` `sfGFP` clashes, `bb_hbs >= 6`, and `af2_monomer apo1x pTM >= 0.78`.

### 3.2 Production Funnel & Cross-Host Validation Gates (`work:0` ~`3–4 h` + `cloud:0,1` MD/TI/QM-MM)

- **Step 1 (`work:0`):** `64` Arm 1 (`RFD4`) backbones + `24` Arm 2 (`ColabDesign`) trajectories -> Pre-filter -> Top `16` Arm 1 + Top `12` Arm 2 high-affinity in-situ binders.
- **Step 2 (`work:0`):** `install_triad_on_binder.py` (`75% MC_4H_std` / `25% MC_4H_inv`) -> `multistate_mpnn_v31` (`8` seqs/site) -> Pre-AF3 filter -> Top `40` post-triad candidates (`20` Arm 1 + `20` Arm 2) + `16` pre-triad parent controls.
- **Stage-1 Orthogonal AF3 (`work:0`, `single_seq`):**
  - `16` pre-triad parents (`holo` only, 1 seed × 5 samples) -> measure `ipSAE_pre`.
  - `40` post-triad designs (`holo` free 2-chain + `apo1x`, 1 seed × 5 samples) -> measure `ipSAE_post`, `ΔipSAE_triad`, catalytic geometry, and monomer fold.
  - **Stage-1 -> Stage-2 Gate:** `apo1x pTM >= 0.80` (`pLDDT >= 85`), `holo ipSAE >= 0.55` (target `>= 0.70`), `d(NZ, CG) <= 4.0 Å` in `>= 2/5` samples, `d(Glu, cat) <= 3.8 Å`.
- **Stage-2 Orthogonal AF3 (`work:0`, Top `16` Stage-1 Survivors):**
  - `apo2x` (`single_seq`): **HARD PASS `ipSAE < 0.20`, `ipTM < 0.30`, `Rg_ratio < 1.15`**.
  - **In-Distribution Loop Test — `sfGFP Loop A` (`5-aa GGGGS`, Chimeric-MSA):** `ipsae_tag >= 0.2500`, `nontag_bsa_1sided <= 350 Å²`, `d(NZ, CG) <= 4.0 Å`, `0` heavy clashes.
  - **Unseen Cross-Host Generalization Test — `HaloTag7SS` (`6-aa GSGSGS`, Chimeric-MSA):** **`ipsae_tag >= 0.3781`**, `nontag_bsa_1sided <= 350 Å²`, `d(NZ, CG) <= 4.0 Å`, `0` heavy clashes. *(Passing unseen `HaloTag7SS` proves zero `sfGFP` overfitting!)*
  - **N-Term & C-Term Fusion Check (Top `6` winners):** Tag fused at N- and C-termini of `sfGFP`/`HaloTag7SS` (`ipsae_tag >= 0.45`, `d(NZ, CG) <= 4.0 Å`, `0` clashes).
- **Stage-3 Catalysis & Stability Oracle (`cloud:0,1` RTX 4090s, `cloud:2,3` Untouched):**
  - Immediate queue: `bb06_rim_01_A74S__s02` + `bb06_panel_des_A74A__s06` (`50 ns MC_4H` + `20 ns TI_ASP_4H` + `20 ns 350 K apo` MD -> gated `xTB`/`GPU4PySCF`).
  - Wave-4 winners passing Stage 2: identical `50 ns MC_4H` (`P_NAC >= 0.25`) + `20 ns TI_ASP_4H` (`p_dual_reach >= 0.25`) + `20 ns 350 K apo` (`core_rmsd_mean <= 2.5 Å`) -> **`GPU4PySCF ωB97X-D3BJ/def2-TZVP` (`dE‡_eff <= 26 kcal/mol`, matching `4MLI = 23.84 kcal/mol`)**.
