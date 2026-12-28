# Round 2A Unified Mechanistic & Architectural Synthesis — Upgraded Master De Novo Architecture v2.0 (`peptide_tag`)

**Date:** `2026-12-12`  
**Author:** Biophysical Scientist (`Gemini 4 Neon High`)  
**Project Root:** `<HOME>/protein-design/peptide_tag/`  
**Status:** PRE-DE-NOVO UNIFIED BLUEPRINT (ready for dual fresh-memory `Carbon High` adversarial audit via [`audit_round2a_unified_blueprint_2026-12-12.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round2a_unified_blueprint_2026-12-12.txt))

**Primary Evidence & Calibration Inputs Integrated (Zero Unverified Metrics):**
1. [`controls_v1_boltz2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/controls_v1_boltz2_summary.tsv) (`20/20` completed Tier-A Boltz-2 controls) & [`controls_v2_boltz2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/controls_v2_boltz2_summary.tsv) (`ctl_spy001_apo3x`) + direct `work` mmCIF coordinate inspection of `apo`/`apo2x`/`apo3x` models
2. [`controls_md_r1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/controls_md_r1_summary.tsv) (`4 × 50 ns` Tier-B MD controls: `4mli_holo`, `dog_holo`, `4mli_apo`, `r2_apo`) & timeseries files (`4mli_holo_timeseries.tsv`, `dog_holo_timeseries.tsv`)
3. [`neon_deepread_A_catalysis_kinetics_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/neon_deepread_A_catalysis_kinetics_2026-12-12.md) (18 primary full-text papers: Hagan 2010, Hu 2011, Li 2014, Kang 2014, Tan 2016, Kwon 2017, Keeble 2017/2022, Liu 2017, Vester 2022, SpyLock 2024, Costa 2025a/b, Yosaatmadja 2025, Srisantitham 2025, Hammerschmid 2026, Milles 2026, Sleutel 2026)
4. [`neon_deepread_B_denovo_minifold_solubility_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/neon_deepread_B_denovo_minifold_solubility_2026-12-12.md) (mini-fold expression floor, `split-DIPS` `76%` failure forensics, `SolubleMPNN` / Sahtoe implicit negative design, BoltzGen/BindCraft/RFdiffusion2 traps)
5. [`neon_deepread_C_loop_sterics_developability_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/neon_deepread_C_loop_sterics_developability_2026-12-12.md) (universal exit cone, `HaloTag7SS`/`sfGFP`/`Gre2p`/`MAP8` loop geometry, Track 1/2 loop red-teaming, `S49C` vs `S59C` dye handle, CHO/IgG developability)
6. [`scout_si_sequences_and_tool_dossier_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/scout_si_sequences_and_tool_dossier_2026-12-12.md) (verified RCSB sequences `9N2X–9NMZ`/`8BDW`/`9MXW`/`9MXX`, code-level `BoltzGen v0.3.2`, `RFD4-Proteina v0.0.3`, `Isopeptor`, 2025–2026 out-of-the-box check)

---

## 1. Forensic Analysis of Round-1 Real Calibration Data (`20` Boltz-2 + `apo3x` + `4 × 50 ns` MD)

Every anomaly in the Round-1 control runs exposed a critical calibration trap that would have silently poisoned *de novo* screening if left undiagnosed. Below is the complete forensic ledger.

### 1.1 Anomaly #1 — Why Every Monomeric Catcher Scored `Boltz-2 apo2x ipTM = 0.806–0.920` (and `apo3x = 0.8861`)

**Raw Observed Numbers ([`controls_v1_boltz2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/controls_v1_boltz2_summary.tsv), [`controls_v2_boltz2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/controls_v2_boltz2_summary.tsv), & direct `work` CIF geometry inspection):**

| Control | Len (aa) | Wet-Lab State | `apo` `best_ptm` | `apo` `Rg_A` (Å) | `apo2x` `best_iptm` | `apo2x` `best_ptm` | `apo2x` `Rg_A` (Å) | `d_COM(A,B)` (Å) | `n_CA < 6 Å` | Residues of Chain A Closer to `COM_B` | Structural Mechanism in Boltz-2 |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **`ctl_spy001_apo2x`** | `116` | Soluble monomer (`>7 mM`) | `0.8049` | `13.81` | **`0.8973`** | `0.9165` | **`17.73` (`+3.92`)** | **`10.6`** | `59` | **`27` (`res 1–25`, 63, 65)** | **3D domain swap of disordered N-term `β0` (`1–25`) into partner Tag cleft** |
| **`ctl_spy001_apo3x`** | `116` | Soluble monomer (`>7 mM`) | `0.8049` | `13.81` | **`0.8861`** | `0.9075` | **`18.39` (`+4.58`)** | `20.8` | `31` | `6` (`res 1–6` cyclic) | **Cyclic trimer 3D domain swap of N-term `β0` (`1–25`)** |
| **`ctl_spy003_apo2x`** | `116` | Soluble monomer | `0.8207` | — | **`0.8660`** | `0.8618` | **`18.30`** | **`13.5`** | `72` | **`26` (`res 1–25`, 116)** | **Same 3D domain swap of N-term `β0` (`1–25`)** |
| **`ctl_lemon_apo2x`** | `116` | Soluble monomer | `0.8304` | — | **`0.8616`** | `0.8837` | **`18.01`** | **`11.4`** | `73` | **`26` (`res 1–25`, 116)** | **Same 3D domain swap of N-term `β0` (`1–25`)** |
| **`ctl_dog_apo2x`** | `107` | Soluble monomer (`1.8 mM`) | `0.8657` | `14.13` | **`0.8060`** | `0.8731` | **`14.23` (`+0.10`)** | **`18.8`** | `28` | `11` (`res 15–18, 100–107`) | **Rigid face-to-face open-cleft β-edge docking (no domain swap)** |
| **`ctl_r2_apo2x`** | `104` | Precipitates (`0.6 mM`, `pI 6.6`) | `0.8821` | — | **`0.9202`** | `0.9440` | **`13.86`** | **`17.4`** | `30` | `13` (`res 12–15, 96–104`) | **Tighter face-to-face open-cleft β-edge docking (highest score!)** |

**Exact Two-Mechanism Root-Cause Diagnosis:**
1. **Mechanism A — Full-Length `β0` (`res 1–25`) 3D Domain-Swap in `Spy001`/`Spy003`/`Lemon` (`116 aa`):** Direct inspection of the Boltz-2 mmCIF coordinates proves that `ctl_spy001_apo2x`, `ctl_spy003_apo2x`, and `ctl_lemon_apo2x` did **not** form a loose crystal-packing artifact—Boltz-2 physically unfolded the dispensable N-terminal 25-aa segment (`res 1–25`, disordered in `4MLI` and deleted in `84 aa` `SpyCatcher ΔN1ΔC2`, Li et al. 2014) of Chain A and **threaded it directly into the empty SpyTag-binding cleft of Chain B** (and vice versa), inflating `Rg_A` from `13.81 Å` to `17.73–18.30 Å`, collapsing `d_COM(A,B)` to `10.6–13.5 Å`, and raising `best_ptm` (`0.9165`) *above* the monomeric `apo` fold (`0.8049`). In `ctl_spy001_apo3x`, the exact same N-terminal `1–25` arm formed a cyclic 3-way domain-swapped trimer (`Rg_A = 18.39 Å`, `iptm = 0.8861`).
2. **Mechanism B — Open-Cleft β-Edge Face-to-Face Homodimerization in `Dog` (`107 aa`) & `R2` (`104 aa`):** Neither `Dog` nor `R2` has a 25-aa disordered N-tail, and neither inflated `Rg_A` (`14.13 → 14.23 Å`). Instead, Boltz-2 docked their two exposed β-hairpin clefts face-to-face (`d_COM = 17.4–18.8 Å`, contacts at N-edge `res 5–15` and C-edge `res 96–107`). Crucially, **real relative physical signal IS present**: precipitation-prone WT `R2Catcher` (`0.6 mM` ppt, `pI 6.6`) scored the **highest `apo2x ipTM = 0.9202`**, whereas supercharged monomeric `DogCatcher` (`1.8 mM`, `pI ~4.8`) dropped `-0.1142` to the **lowest `apo2x ipTM = 0.8060`**.
3. **Mandatory Calibration Action:** Blindly enforcing `Boltz-2 apo2x ipTM < 0.25` would **falsely reject 100% of monomeric natural Catchers** (`0.806–0.897`). Therefore:
   - We MUST run **head-to-head `AF3` (template-free, `"pairedMsa": ""`, Dunbrack `ipSAE` + `ipTM`) vs `Boltz-2` vs `Chai-1`** across BOTH full-length `116 aa` `Spy001` AND **trimmed `84 aa` `Spy001 ΔN1ΔC2`** (isolating the `β0` domain-swap artifact from open-cleft β-edge docking!), plus `Dog` vs `R2`, `3kptN`, `dnIPB-1/2`, and `Sdy`.
   - For *de novo* Catchers (Tracks 1–3), we structurally defeat **both** mechanisms simultaneously: (i) **zero disordered N/C tails** (`<= 3 aa` past terminal SSE, eliminating Mechanism A), and (ii) **Sahtoe 2022 Principle 3 flanking α-helical steric bumpers + acidic rim** (physically blocking Mechanism B face-to-face β-edge docking!).

---

### 1.2 Anomaly #2 — Why Dead Knockout `ctl_lemon_dead_holo` Still Scored `Boltz-2 best_iptm = 0.9214`

- **Observed:** `ctl_lemon_holo` (`best_iptm = 0.9473`, `best_iptm_cplddt = 0.8348`, `d_cat_best_iptm = 2.8707 Å`, `n_cat_lt5A = 5/5`, `d_glu_cat = 2.8491 Å`) vs `ctl_lemon_dead_holo` (`best_iptm = 0.9214`, `ΔipTM = -0.0259`; `best_iptm_cplddt = 0.7324`, `Δ = -0.1024`; `d_cat_best_iptm = 3.7845 Å`, `Δ = +0.9138 Å`; `n_cat_lt5A = 4/5`; `d_glu_cat = nan` since `D117A` removes `Oδ1/Oδ2`).
- **Diagnosis:** MSA-conditioned diffusion structure predictors (`Boltz-2`, `AF3`, `Chai-1`) score **backbone complementarity / non-covalent binding**, NOT **chemical reactivity** or single/double point-mutant $K_d$ abolition (`SpyTag003 D117A` retains `Kd ≈ 10 nM` experimentally per Vester 2022; even `LemonTag(PA)` `M115P/D117A` loses only `-0.026` in Boltz-2 `ipTM` despite `0%` experimental binding/catalysis).
- **Operational Consequence:** Permanently keep catalytic knockouts (`D117A`, `E77Q/A`, `LemonTag(PA)`) **excluded from catalytic AUROC** (use solely as chemistry-mask sanity checks) and rely strictly on **Tier-B covalent `TI` MD + Tier-C `DFT//xTB`** to separate catalytically active from stalled/dead triads. Also note that Boltz-2 `n_cat_lt5A` was noisy even on fast gold-standard `ctl_spy003_holo` (`1/5` samples `< 5 Å`, `best_iptm = 0.9477`, `d_glu_cat = 4.2524 Å`) vs `ctl_spy001_holo` (`4/5`, `2.29 Å`) and `ctl_lemon_holo` (`5/5`, `2.51 Å`), confirming why multi-predictor ensembling (`AF3 + Boltz-2 + Chai-1`) is mandatory.

---

### 1.3 Anomaly #3 — Why `4mli_holo` & `dog_holo` Gave `BD = 29.6° / 43.6°` (`0%` in `95–120°`) AND Inverted `Dog` > `4MLI` in Default-Protonation MD

**Raw Observed Numbers ([`controls_md_r1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/controls_md_r1_summary.tsv), `equil_20_50ns`, `600` frames):**

| Metric (`20–50 ns`) | **`4mli_holo` (`Spy001`, `Lys–Asp`)** | **`dog_holo` (`Dog`, `Lys–Asn`)** | Wet-Lab Ground Truth |
| :--- | :---: | :---: | :--- |
| Experimental $k_2$ (`25 °C`) | **`1,700 ± 400 M⁻¹s⁻¹`** (`2.2×` faster) | **`760 ± 20 M⁻¹s⁻¹`** (term) / `1,000` (loop) | `Spy001 > Dog` (`2.2×`) |
| `d(Lys.Nζ – Asx.Cγ)` (Å) | `3.889 ± 0.238` (`1.8% < 3.5 Å`, `78.3% < 4.0 Å`) | **`3.575 ± 0.124`** (`24.5% < 3.5 Å`, `100% < 4.0 Å`) | *Inverted in default MD!* |
| `BD ∠(Nζ–Cγ–Oδ1)` (deg) | **`29.59 ± 10.27°`** (`0.0%` in `95–120°`) | **`43.57 ± 6.22°`** (`0.0%` in `95–120°`) | *Both `0%` NAC in default MD!* |
| `d(Glu – Lys)` (Å) | `2.749 ± 0.110` (**`99.8% < 3.5 Å`**) | `2.698 ± 0.067` (**`100.0% < 3.5 Å`**) | Locked `Lys+···Glu-` salt bridge |
| `d(Glu – Asx)` (Å) | **`3.282 ± 0.234` (`82.3% < 3.5 Å`)** | **`3.786 ± 0.360` (`21.5% < 3.5 Å`)** | **`Spy` engages `Asx`; `Dog` drifts!** |
| `n_wat (< 4.5 Å center / triad)` | **`2.023 / 4.168`** (wet!) | **`0.357 / 0.492`** (dry!) | *Electrostriction artifact in `4MLI`!* |
| `BSA_half` (Å²) | `832.8 ± 41.0` | `1089.4 ± 37.8` (`+256.6 Å²`) | `Dog` hairpin buries larger area |

**Exact Mechanistic Resolution (Connecting Directly to Hagan 2010 & Hu 2011):**
1. **Why `BD = 29.6° / 43.6°` (`0%` in `95–120°`):** Batch-1 MD ran in **default pH 7.4 protonation (`Lys-NH3+`, `Glu-COO-`, `Asp-COO-`/`Asn`)**. A positively charged `Lys-NH3+` is NOT a nucleophile—it acts as a hydrogen-bond donor forming a tight salt bridge to `Glu-COO-` (`2.70–2.75 Å`, `99.8–100%`) and an **in-plane electrostatic H-bond directly onto the negative carbonyl oxygen `Oδ1`**. By elementary triangle geometry (`Cγ–Oδ1 = 1.24 Å`, `Nζ···Oδ1 ≈ 2.8 Å`, `Nζ···Cγ ≈ 3.6–3.9 Å`), `Nζ` H-bonding to `Oδ1` mathematically forces $\angle(\text{N}\zeta\text{–C}\gamma\text{–O}\delta 1)$ into **`25–50°`**, making the `95–120°` Bürgi–Dunitz attack cone **physically inaccessible** in default protonation! (Even starting straight from cleaved `4MLI` at `t = 0.05 ns` with `BD = 59.6°`, `Lys-NH3+` snapped onto `Oδ1` within nanoseconds to `29.6°`.)
2. **Why `dog_holo` Looked Closer (`3.58` vs `3.89 Å`) and Drier (`0.36` vs `2.02` waters) Than `4mli_holo`:**
   - **Buried Net-Charge Electrostriction Artifact (`Hagan 2010` Validation):** In default protonation, `dog_holo` (`Lys+ / Asn0 / Glu-`) has **net charge `0`** under a `1,089 Å²` β-hairpin lid (admitting only `0.36` waters), whereas `4mli_holo` (`Lys+ / Asp- / Glu-`) traps **THREE formal ions with net charge `-1`** under an `833 Å²` single-strand cleft! That unphysical buried `-1` charge electrostriction-pulls **`2.02` center / `4.17` triad waters** into the pocket and electrostatically repels `Asp-COO-` away from `Glu-COO-` (`3.89 Å`). This directly confirms **Hagan et al. 2010**: the real reactive `Spy001` (`CnaB2`) triad MUST be protonated to the **all-neutral `4 H+` (`Q = 0`: `Lys0 + Asp-COOH + Glu-COOH`)** state!
   - **Functional Water Wire in `Lys–Asp`:** Even in the true neutral state, `Spy` (`Lys–Asp`) retains Hagan's linear 3-water exit wire adjacent to `Asp Oδ2H` to drain the leaving `H2O` from `TS2`, whereas `Dog` (`Lys–Asn`) is deeply buried under its hairpin.
   - **The `d(Glu–Asx)` & `Hu 2011` Compliance Signal:** Crucially, even in default MD, `4mli_holo` kept `Glu77` engaged with `Asp117` (**`d(Glu–Asp) = 3.28 Å`, `82.3% < 3.5 Å`**), whereas in `dog_holo` `Glu803` locked `100.0%` onto `Lys742` (`2.70 ± 0.067 Å`, ultra-stiff `std = 0.067 Å`) and pulled away from `Asn854` (**`d(Glu–Asn) = 3.79 Å`, only `21.5% < 3.5 Å`**). In our Round 2 reactive-protonation MD (`LYN + ASH + GLH` vs `LYN + ASH + GLU` vs `LYN + ASN + GLH`) + covalent `TI` MD, removing the artificial `Lys+···Glu-` salt bridge directly tests `Glu` shuttle reach and `Hu 2011` torsional freedom!

---

### 1.4 Calibration Win #1 (Axis-2 Apo MD): Massive `+580 Å²` Hydrophobic SASA & `+83%` Cleft RMSF Separation

| Apo MD Metric (`20–50 ns`) | **`4mli_apo` (`Spy001`, `>7 mM` soluble)** | **`r2_apo` (`R2Catcher WT`, `0.6 mM` ppt)** | Delta (`R2 − 4MLI`) | Biophysical Meaning |
| :--- | :---: | :---: | :---: | :--- |
| **`hydrophobic_sasa_mean`** | **`1114.24 Å²`** (`19.8%` of total; `13.4 Å²/res`) | **`1694.09 Å²`** (`23.4%` of total; `16.3 Å²/res`) | **`+579.85 Å²` (`+52.0%` total / `+21.6%/res`)** | Massive exposed hydrophobic surface driving `0.6 mM` precipitation |
| `total_sasa_mean` | `5637.27 Å²` | `7240.85 Å²` | `+1603.58 Å²` | Larger uncompacted surface |
| `cleft_sasa_mean` | `2000.53 Å²` | `2248.32 Å²` | **`+247.79 Å²`** | Wider exposed apo hairpin canyon |
| **`cleft_ca_rmsf_max`** | **`2.467 Å`** | **`4.523 Å`** | **`+2.057 Å` (`+83.4%`)** | Disordered apo turn (`A808` -> `A808P` rescue in `DogCatcher`!) |
| `d_glu_lys_mean` (`% < 3.5 Å`) | `3.481 Å` (**`82.2%`**) | `4.392 Å` (**`35.2%`**) | `+0.911 Å` (`-47.0%`) | `4MLI` pre-organizes catalytic dyad in `apo`; `R2` collapses |

- **Takeaway:** `50 ns apo MD` is a **gold-standard Axis-2 discriminator**, cleanly separating soluble monomeric `4mli_apo` from precipitating/slow `r2_apo` across exposed hydrophobic SASA, cleft SASA, cleft flexibility, and apo dyad pre-organization. Adding matched-length `dog_apo` (`107 aa`, `1.8 mM`) and `3kptN_apo` (`92 aa`, `0%` soluble) in Round 2 locks the exact quantitative pass threshold.

---

### 1.5 Calibration Win #2 (Axis-3 Internal Loop): `HaloTag7SS_loop` Cleanly Separates Wet-Lab FAIL (`Spy003`) from PASS (`Dog`)

| Boltz-2 Loop Metric (`5` samples) | **`ctl_spy003_halo_loop` (Wet-Lab FAIL: `0%` sol)** | **`ctl_dog_halo_loop` (Wet-Lab PASS: `98%` conv)** | Separation Margin (`Dog − Spy003`) |
| :--- | :---: | :---: | :---: |
| **`best_iptm`** | **`0.6856`** (`-0.2621` vs terminal `0.9477`) | **`0.8812`** (`-0.0713` vs terminal `0.9525`) | **`+0.1956`** |
| `best_conf` / `best_iptm_cplddt` | `0.8168` / `0.8496` | `0.9053` / `0.9113` | `+0.0885` / `+0.0617` |
| **`d_cat_min` / `d_cat_best_iptm`** | `3.0170` / **`4.1335 Å`** | **`2.6333`** / **`2.8210 Å`** (`5/5 < 5 Å`) | **`-1.3125 Å`** |
| **`d_glu_cat`** | **`5.1239 Å`** (catalytic geometry broken!) | **`3.0980 Å`** (intact catalytic triad!) | **`-2.0259 Å`** |

- **Takeaway:** Even in a single predictor (`Boltz-2`), intact host-loop prediction on `HaloTag7SS D139–E140` (`3.8 Å` α-helix) cleanly separates experimental catastrophic failure from quantitative reactivity across `ipTM`, `d_cat`, and `d_glu_cat`. Round 2 extends this exact test to `sfGFP Loop A` (`Dog 1,000` vs `Spy003 87 M⁻¹s⁻¹`) across `AF3 + Boltz-2 + Chai-1`.

---

## 2. Reconciling Deep-Read A/B/C Revisions & Patching 4 Round-1B/1C Spec Bugs

### 2.1 Four Mandatory Immediate Patches to Control Tables & Tier-B/C Scripts
1. **DELETE invalid `CTL-07` (`SnoopTagJr + DogCatcher = 5.8e3 M⁻¹s⁻¹`):** Keeble et al. (2022, Fig. S6B) proved `SnoopTagJr + DogCatcher` gives **`0%` reaction** (both carry the N-terminal `Lys742` strand!). Replace `CTL-07` with the verified 250× `RrgA` `Lys–Asn` kinetic ladder: **`DogTag + DogCatcher` (`760 ± 20` term / `1,000 ± 80` sfGFP Loop A)** > **`SnoopTag + SnoopCatcher` (`<760`, TMAO-boosted)** > **`DogTag + R2Catcher` (`30 ± 2 M⁻¹s⁻¹`)** > **`R2Tag + R2Catcher` (`3 ± 0.1 M⁻¹s⁻¹`)** > **`dnIPB-2 split` (`~15%` TMAO)** > **`dnIPB-1 split` (`0%` TMAO)**. Fix `HaloTag7SS-DogTag` accession from `MZ365293` to **`MZ365294`** (`MZ365293` = `AviTag-DogTag-MBP`).
2. **DELETE unverified `CTL-05` (`SpyCatcher E77D`):** `E77D` appears `0` times across all 172 downloaded papers. Substitute verbatim DOI-tabulated slow intact-triad `Lys–Asp` controls: **`SdyCatcher DANG short + SdyTag` (`75 ± 10 M⁻¹s⁻¹`, `73%`)**, **`SdyCatcher DANG long` (`26%`, C-tail autoinhibition)** / **`DENG short` (`23%`)**, **`SpyCatcher F75V/F92A + SpyTag I3Y` (`14%` at 5 h, Liu 2017)**, and **`SpyCatcher + SdyTag` (`1.0 ± 0.17 M⁻¹s⁻¹`, `320×` slower than `SpyCatcher + SpyTag`, Tan 2016 Table 2)**!
3. **Restrict Aromatic-Cap Metric Strictly to *cis* `Lys–Asn` (Costa 2025b):** Across all PDB IPDs, **`0%` of `Lys–Asp` bonds are *cis* and `0%` have an above-ring aromatic cap**, whereas **`94%` of *cis* `Lys–Asn` bonds have a `<= 5 Å` aromatic cap** (`24%` of *trans* `Lys–Asn`). NEVER place or score an above-ring Phe/Trp cap on `Lys–Asp` (Track 1); use a lateral `Tag-Tyr` lid + *trans* geometry instead.
4. **Enforce `L = 78–88 aa` Floor for BoltzGen (`Ubiquitin` Memorization Guard):** BoltzGen Appendix C.6 (Fig. 19) showed **`156/156` designs at `73–76 aa` collapsed to `>97%` identity to human Ubiquitin**! Lock ALL de novo Catchers to **`78–86 aa`** (BoltzGen sampling **`78–88 aa`**) + hard `Ubiquitin < 25% seq ID` & `TM(1UBQ) < 0.50` filter.

---

### 2.2 Resolving Hagan 2010 (`TI_ASP_4H`, `Q=0`) vs. Round 1C Carbon High (`TI_ASP_3H`, `Q=-1`) Empirically

| Axis | **`TI_ASP_4H` (Hagan 2010, `Q=0`, 4 active-site H⁺)** | **`TI_ASP_3H` (Round 1C Fix 4, `Q=-1`, 3 active-site H⁺)** |
| :--- | :--- | :--- |
| **Reactant (`MC`) & `TI` Stoichiometry** | `Lys0 + Asp-COOH + Glu-COOH` $\to$ `TI_ASP(0) + Glu-COOH(0)` (`Q = 0` throughout; `dQ_box = 0.000e`) | `Lys0 + Asp-COOH + Glu-COO-` $\to$ `TI_ASP(0) + Glu-COO-(-1)` (`Q = -1` buried inside apolar cleft) |
| **Proton Shuttle & TS2** | Concerted 8-membered shuttle through neutral `Glu-COOH` (`TS1 = 15.3 kcal/mol`) $\to$ neutral gem-diol $\to$ rate-limiting `H2O` loss (`TS2 = 24.4 kcal/mol` in CnaB2) | General-base `Glu-COO-` abstracts `H+` from `Lys-NH2+` $\to$ `Glu-COOH` then protonates `Asp-OH` for `H2O` loss |
| **pH Profile Consistency** | **Natively explains `Spy` pH 5–7 optimum (poor pH 9) & `Lemon` pH 2.5 activity:** both `Asp` and `Glu` remain neutral in low-ε core (`pKa >= 7`), deprotonating above pH 8 | Requires **opposite pKa shifts in the same hydrophobic pocket** (`pKa(Glu) < 5` anionic while `pKa(Asp) > 7` neutral) — electrostatically fragile |
| **Round-1 `4mli_holo` Clue** | Predicts dry active site (`<= 1` stray water at `Nζ`, keeping only Hagan's `Oδ2H` exit wire) | Burying `Q = -1` in Batch-1 `4mli_holo` drove `2.02` center / `4.17` triad waters via electrostriction |

- **Empirical Resolution Plan (Round 2 `cloud:0` + `work` `xtb`/`GPU4PySCF`):** Run **BOTH `TI_ASP_4H` (`+ GLH`) AND `TI_ASP_3H` (`+ GLU-`)** (`20 ns × 2` in `OPC` + `6–8` snapshot 2-segment `xtb`/`GPU4PySCF` scans) across the exact verified `Lys–Asp` kinetic ladder (`Lemon`, `Spy003`, `Spy001/4MLI`, `Sdy DANG short`, `Spy F75V/F92A + I3Y`, `SpyCatcher + SdyTag`). Lock whichever manifold wins on three falsifiable metrics: (1) active-site hydration & crystal fidelity (`4MLI` `RMSD < 1.2 Å`, `waters_4A_lys <= 1`), (2) quantitative barrier realism (`ΔG‡_eff = 17.5–20.5 kcal/mol` for `Spy003`/`Spy001`/`Lemon`), and (3) highest Spearman `ρ` across the 6-point `Lys–Asp` kinetic ladder. *(Prior expectation: **`TI_ASP_4H`** wins as primary for `Lys–Asp`, matching Hagan 2010 and keeping `Q = 0`.)*

---

### 2.3 Incorporating the `Hu 2011` `Glu` Anti-Over-Locking Law & `Sleutel 2026` All-α `A-ENA` Insight

1. **`Hu 2011` `Glu` Anti-Over-Locking Law (`+16.7 kcal/mol` Penalty — Universal Gate Across All Tracks):**
   - In `Spy0128` Site A (`Hu 2011`), locking `Glu117` into **two rigid H-bonds with `Asn168`** spiked the proton-shuttle barrier from `14.7` to `31.4 kcal/mol` (`+16.7 kcal/mol`). Experimentally, fast/functional sites preserve `Glu` rotational compliance: `FctB-iso` (`5TTD`) shows two `~90°` `Glu67` rotamers; `dnIPB-1` (`9MXW`) spans `2.6–3.9 Å`; and `DogCatcher` evolution selected **`F802I`** at `i-1` directly next to catalytic `Glu803` (contributing to `25×` rate acceleration).
   - **Hard Tier-B MD Gate:** In `MC` MD, require **`0.6 <= mean_hbonds(Glu, Asx) <= 1.4`** (reject `>= 1.8` rigid bidentate over-locking!) + **`std(Glu χ3) >= 15°`** (`< 12°` = rigid `split-DIPS`-like trap) + steric swing room around `Glu Cγ/Cδ` (ban bulky `Phe/Trp` immediately flanking `Glu` at `< 3.8 Å`), AND in `TI` MD require simultaneous shuttle reach (`d(Glu_Oε, Lys_HNζ) <= 2.3 Å` & `d(Glu_OεH, X_leave) <= 3.2 Å`, `P_shuttle >= 0.25`).
2. **`Sleutel, Sogues & Remaut 2026` (`A-ENA` All-α Autocatalytic Crosslink) — Red-Teamed Scope:**
   - **What it overturns:** `A-ENA` (`11 kDa` two-helix bundle cross-α fibril) forms **5 spontaneous intermolecular isopeptide bonds (`K–N`, `K–Q`, `K–E`, `G2–Q`)** in *E. coli* via knobs-in-holes desolvation + `Glu-COOH` with **ZERO β-sheet and ZERO main-chain NH oxyanion hole**. Thus, Round 1B's claim that α-helices *cannot* catalyze isopeptide formation is empirically refuted.
   - **Why `A-ENA` MUST NOT replace Track 2 (Three Hard Caveats):** (i) `A-ENA` achieves desolvation via **insoluble polymeric cross-α fibril stacking** (antithetical to a `>100 µM` soluble monomer!); (ii) a short `14–16 aa` helical Tag is mostly unfolded in water (`< 15%` helicity) and exposes a sticky hydrophobic stripe unless heavily salt-bridged (`ALFA`-like); (iii) a rigid `14–16 aa` α-helix spans `21–24 Å` pole-to-pole, **failing tight `3.8–5.6 Å` internal loops** just like linear `SpyTag003`.
   - **Decision:** Keep Track 2 as the **Radial-Spine Helix-N-Cap α/β roll** (which combines β–PPII loop compatibility + `+0.5e` N-cap catalysis), and park an **`A-ENA`-inspired Track 5 Wild Card** (`<= 5%` optional Phase-2 reserve, strictly N/C-term-only: monomeric 3/4-helix knobs-in-holes cradle + `ALFA`-like salt-bridged helical Tag) ONLY after Tracks 1–4 pass calibration.

---

## 3. Upgraded Master De Novo Architecture v2.0 (Unified Portfolio Spec)

### 3.1 Universal Cross-Track Invariants (Priority #1: Solubility & Expression > Compact Size; Catalysis = Pass/Fail)
- **Physical Size Floor:** **`78–86 aa`** (`~8.6–9.5 kDa`) for all de novo Catchers (`BoltzGen` sampled at **`78–88 aa`** to avoid the `73–76 aa` Ubiquitin collapse; strictly above the `< 75 aa` split-sheet core collapse floor).
- **Universal Solubility Stack (`SolubleMPNN` + Implicit Negative Design + Acidic Supercharging):**
  - Re-sequence all non-interface Catcher surface/core residues with **`SolubleMPNN` (`T = 0.1`)** (NEVER raw `BoltzIF` `1401 Å²` or standard `ProteinMPNN` `1449 Å²` patches); enforce **`pI = 4.3–5.1`**, `Q7.4/N <= -0.10`, `surface_hyd < 28%`, `RCO <= 0.16`, **`0` unpacked segments (`>7 aa` with `< 2.0` core contacts/res)**, **ZERO Catcher-rim exposed `Trp/Phe`** (shift water-sealing `Tyr/Val/Ile/Phe` roof strictly onto the **Tag**!), **charged β-edge breaker / flanking α-helix steric bumper** on non-binding sheet edge, **`apo_vs_holo Cα-RMSD <= 1.5 Å`** across orthogonal predictors + `ESMFold`, and calibrated **`apo 2×`/`3×` + `50 ns apo MD`** monomericity gates.
- **Universal Developability, Cys Dye Handle & FTO Gates:**
  - **Tag Hygiene (`14–16 aa`):** `<= 1` non-aromatic `Pro` across the *entire* Tag including turn (`0` `Y/F/W-P`, `PP`, `DP`), `0` `DG/DS/DN`, `NG/NS/NT/NA/NH`, `N-X-[S/T/C]` (including 6-aa flanking host junctions), `RR/RK/KR/KK` (`OmpT`), `R-X-X-R` (furin), C-term `K/R` (CHO CpB) or apolar `Tsp` tails (`-AA/-VA/-LA/-IA`), `0 Cys`, `0 Trp`, net charge `-1.0` to `+1.5`, `GRAVY <= -0.4`, `TANGO = 0`, `0` 7–8-mer matches to human/mouse/CHO/*E. coli* proteomes.
  - **Single Universal Backside Cys (`S49C` 5-Point Safe Zone):** `0` native Cys in base Catcher; `1` backside Cys in dye variant passing `min θ >= 100°` (target `>= 115°`), `min d >= 16 Å`, `rASA >= 0.45`, outward $\hat{\mathbf{v}}_{C\alpha\to C\beta}\cdot\hat{\mathbf{r}}_{\text{out}} \ge +0.60$, `>= 2` SSEs from triad, `0` adjacent core pores `< 5.0 Å`, `>= 2` `D/E` within `7 Å`; pair strictly with **poly-sulfonated dyes** (`AF488/555/647`, `Sulfo-Cy5`) + self-hydrolyzing maleimide/haloacetamide for serum IgG.
  - **FTO & Anti-Memorization:** `< 25%` ID & `TM < 0.50` to **human Ubiquitin (`1UBQ`)**; `< 20%` ID & `TM < 0.40` to all natural `CnaA/CnaB` (`Spy/Dog/Snoop/Sdy/Silk`) and Baker `DIPS` (`9N2X–9NMZ`); `0` Catcher N/C cloning-scar Tag mimics (`GAMVDT` guard).

### 3.2 Five-Track Diversified Portfolio Summary

| Track (Budget) | Architecture & Size | Chemistry & Catalytic Geometry | Universal Loop & Cargo-Exit Geometry | Key Upgrades Over Round 1C |
| :--- | :--- | :--- | :--- | :--- |
| **Track 1 — Co-Flagship A (`35%`)** | **`6+2+6` Equalized Apical-First `β–PPII` U-Latch** (`78–86 aa` 2-helix-buttressed α/β roll + `14–16 aa` Tag) | **`Lys–Asp` (`4 H+` Hagan neutral triad, *trans*)**: Tag-`Asp`, **`0` above-ring aromatic cap**, lateral `Tag-Tyr` water-sealing lid, **neutral backbone-NH/polar oxyanion hole** (`>8 Å` from any helix N-cap), compliant `Glu-COOH` (`1` H-bond, `χ3 std >= 15°`), `H2O` exit wire at `Oδ2H`. | **`6-aa` Arm 1 + `2-aa` `S/T/A-G` turn + `6-aa` Arm 2** (`Δz = 1.5 Å`, `d(N,C) = 5.5–6.5 Å`); **Apical-First Burial** (`h_stalk >= 6.5 Å`, basal `2 aa` free); co-directional exits $\hat{\mathbf{t}}\cdot(-\hat{\mathbf{n}}_{\text{away}})\ge +0.50$; Host Half-Space $\ge -1.5\text{ Å}$; backside cone `θ >= 130°`, `d >= 30 Å`, `GSG` linker; **`apo` Tag `pLDDT < 60`** (Pin-then-Latch non-collapse). | Fixes `4.6 Å` axial shear (`V1`), base-shelf collision (`V2`), free-Tag collapse (`V3`), `0%` `Lys–Asp` aromatic cap, `4 H+` Hagan triad, `Hu 2011` `Glu` compliance, `78–86 aa` Ubiquitin floor. |
| **Track 2 — Co-Flagship B (`30%`)** | **`Lys–Asn` Radial-Spine Helix-N-Cap Catcher** (`78–86 aa` 2-helix-buttressed α/β roll + `14–16 aa` `6+2+6` `β–PPII` Micro-Pin Tag; `12–14 aa` linear backup strictly N/C-only) | **`Lys–Asn` (`5 H+`, `Q=0`, `Tag-Lys` + `Catcher-[Asn,Glu]`)**: `+0.5e` `N1–N3` helix N-cap focused anti-collinearly on Catcher `Asn Oδ1` (`d(Lys,N1/2) >= d(Od1,N1/2) + 1.5 Å`, `cos θ <= -0.5`); `Tag-Lys` at rigid apical `pos 4–5` (NEVER C-term!); `+2` Tag hydrophobic lid; optional *cis* aromatic cap ONLY on Tag/deep core (never Catcher rim); compliant `Glu-COOH` + `NH3` exit cavity; flat `pH 7–9`, zero CHO Tag deamidation. | **Radial-Spine Helix Constraint ($\hat{\mathbf{h}}_{N\to C}\cdot\hat{\mathbf{n}}_{\text{away}} \ge +0.70$):** N-cap α-helix never protrudes into Host half-space $H^-$ AND its C-end IS the **`150–180°` (`32–38 Å`) universal backside cargo spine**! Same `6+2+6` apical-first U-Pin base (`d(N,C) = 5.5–6.5 Å`) + co-directional exits. | Fixes N-cap helix loop collision by unifying catalytic helix + backside cargo spine; locks `Tag-Lys` at apical `pos 4–5`; adds `Hu 2011` `Glu` compliance & `78–86 aa` floor. |
| **Track 3 — Mini N/C Backup (`15%`)** | **`78–84 aa` 2-Helix-Buttressed Open-Saddle α/β Roll** + `11–14 aa` linear/bulged Tag | Both `Lys–Asp` (`4 H+`, *trans*, `0` helix dipole) & `Lys–Asn` (`5 H+`) sub-arms obeying exact chemistry rules + `Sahtoe 2022` Class 2/3 flanking steric-bumper helices. | Explicitly **N/C-term & wide (`>= 15 Å`) loops**; native opposite pole (`θ >= 145°`) + **`(GGS)3` (`9 aa`)** flexible spacer so ONE Catcher serves both N- and C-term fusions cleanly. | Raised from `<75 aa` to `78–84 aa` (clears Ubiquitin & core-collapse floor); adds Sahtoe bumper helices + `SolubleMPNN`. |
| **Track 4 — Benchmark Anchor (`10%`)** | **`FTO-Cleared split-DIPS 2.0`** (`78–86 aa` fresh de novo β-sandwich + `11–14 aa` linear/hairpin Tag) | `Lys–Asn` (`5 H+`) fixing BOTH `split-DIPS` flaws: `76%` aggregation (`SolubleMPNN` `-305 Å²` + `pI 4.4–5.1` + `0` Catcher-rim `Phe/Trp` + Tag `+2` aromatic lid) AND `+4.6–6.5 kcal/mol` RT-stall (`TI_ASN` contraction + `Glu` compliance + `Oδ1` oxyanion + `V26F`-type `Lys` clamp + `NH3` clearance). | Strictly `< 20%` ID to `9N2X–9NMZ` & all natural CnaA/CnaB; N/C-term (`(GGS)3`) or hairpin loop variant. | Directly solves `split-DIPS` `76%` aggregation & `60 °C` RT-stall using primary-source forensics. |
| **Natural-Split Insurance (`10%`)** | **2–3 FTO-Clean `Isopeptor` PFAM Splits** (`~78–105 aa` trimmed) | Drawn ONLY from FTO-clean PFAMs (`PF01345` `CLIPPER`/`9IFR` [`ΔTm=+35 °C`, `116.5°` native cone], `PF24346` `CLIPPER_2`, `PF16570` `GramPos_pilinD3` [`90 aa` intact], `PF17210` `SdrD_B`, `PF19407` `DUF5979`, divergent `<25%` ID `PF05738`). **EXCLUDES `SilkCatcher` (`8BDW`, `WO2024/231728` / `WO2025/242766`) & Spy/Snoop/Dog/Sdy.** | Re-surfaced with `SolubleMPNN` acidic halo (`pI 4.5–5.0`) + `ΔC`-tail autoinhibition trim (`Sdy ΔC6` rule). | Strictly bounded `10%` wet-lab insurance per De-Novo-First Mandate; patent-screened. |

*(Optional Phase-2 Track 5 Wild Card `<= 5%` reserve: `A-ENA`-inspired monomeric 3/4-helix knobs-in-holes cradle + `ALFA`-like salt-bridged helical Tag, strictly N/C-term-only, ONLY after Tracks 1–4 pass calibration.)*

---

## 4. Zero-Familiarity-Bias Frontier Tool Bake-Off Protocol (PI Directive & `W11-48` Compliance)

To eliminate familiarity bias toward older tools and avoid unaudited fallbacks, BOTH the **scoring/validation stack** and the **backbone/sequence generation stack** are selected strictly by controlled head-to-head quantitative bake-offs on identical inputs and rubrics.

### 4.1 Bake-Off Part A — Scoring & Validation Stack (`AF3 [template-free]` vs. `Boltz-2` vs. `Chai-1`)

**Exact Patched 18-Control Calibration Matrix** (replaces fabricated `E77D` and invalid `SnoopTagJr+Dog`):
- **Axis 1 (`Lys–Asp` kinetics — `7` pairs + `1` dead sanity null):** `Spy003` (`5.5e5`), `Lemon` (`>5.5e5`, pH 2.5), `Spy001` (`1.7e3`), `Sdy DANG short` (`75`, `73%`), `Sdy DANG long` (`26%`, C-tail autoinhibition), `Spy F75V/F92A + I3Y` (`14%`, 5 h), `SpyCatcher + SdyTag` (`1.0`, `320×` slower intact triad!) + sanity null `LemonTag(PA)` (`0%`, excluded from catalytic AUROC).
- **Axis 1 (`Lys–Asn` kinetics — `6` pairs + `1` wrong-partner null):** `DogTag+DogCatcher` (`760`/`1,000`), `SnoopTag+SnoopCatcher` (`<760`, TMAO), `DogTag+R2Catcher` (`30`), `R2Tag+R2Catcher` (`3`), `dnIPB-2 split` (`~15%` TMAO), `dnIPB-1 split` (`0%` TMAO) + sanity null `SnoopTagJr+DogCatcher` (`0%`, excluded from catalytic AUROC).
- **Axis 2 (`apo` + `apo2x` + `apo3x` Monomericity — `9` Catchers):** **`Spy001 ΔN1ΔC2` (`84 aa`, `>7 mM` — mandatory control separating `β0` 1–25 domain swap from β-edge dimerization!)**, `Spy001` (`116 aa`), `Spy003` (`116 aa`), `Lemon` (`116 aa`), `Dog` (`1.8 mM`), `R2` (`0.6 mM` ppt), `Sdy DANG short` vs `long`, `3kptN` (`92 aa`, `0%` sol), `dnIPB-1/2`.
- **Axis 3 (Intact Internal-Loop Clash — `4` verified pairs):** `HaloTag7SS(DogTag)+Dog` (PASS `98%`) vs `HaloTag7SS(Spy003)+SC003` (FAIL `0%` sol); `sfGFP_LoopA(DogTag)+Dog` (PASS `1,000`) vs `sfGFP_LoopA(Spy003)+SC003` (FAIL `87`, `-6,000×`).

**Head-to-Head Evaluation Criteria (All 3 Predictors Run Template-Free on Identical Inputs):**
1. **`apo2x` / `apo3x` Monomer False-Positive Rate:** Specifically measures whether template-free `AF3` (`"pairedMsa": ""`, Dunbrack `ipSAE`) or `Chai-1` cleanly passes monomeric `Spy001 ΔN1ΔC2`, `Spy003`, `Lemon`, `Dog` while separating precipitating `R2` and insoluble `3kptN` (resolving Boltz-2's `0.806–0.920` false-dimer anomaly).
2. **Axis-3 Loop-Clash AUROC & Margin:** Separation on `HaloTag7SS` & `sfGFP Loop A` (`ipSAE`, `ipTM`, `d_cat`, `d_glu_cat`, `host_core_rmsd`, heavy clashes `< 2.2 Å`).
3. **Axis-1 Pose Consistency:** `n_cat_lt5A` reproducibility across seeds (checking whether `AF3`/`Chai-1` resolve Boltz-2's `1/5` `Spy003` holo jitter).
4. **Winner Selection:** Lock the top-2 orthogonal predictors with empirically calibrated per-tool thresholds (plus single-seq `ESMFold` for `dnIPB-3` unpacked-linker screening).

### 4.2 Bake-Off Part B — Frontier Generation & Sequence Design (`BoltzGen v0.3.2` vs. `RFD4-Proteina v0.0.3` × `BoltzIF` vs. `SolubleMPNN` vs. `LigandMPNN`)

**Controlled 4-Arm Factorial Pilot (`100` backbones × `8` seqs = `800` designs/arm = `3,200` total across Track 1 & Track 2, matched GPU-hour budget):**

| Arm | Backbone Generator (Installed & Verified on `work`) | Sequence Designer | Exact Conditioning & Mandatory Hygiene |
| :--- | :--- | :--- | :--- |
| **`BG-IF`** | **`BoltzGen v0.3.2`** (`L = 78–88 aa`, `--protocol peptide-anything` / custom YAML) | Native **`BoltzIF`** (`--inverse_fold_avoid C`) | SS conditioning (3–4 β + 2 backside α), `residue_constraints` on triad, covalent `constraints: bond:` during generation ONLY (removed at validation); Ubiquitin `<25%` ID filter. |
| **`BG-SOL`** | **`BoltzGen v0.3.2`** (exact same `100` backbones) | **`SolubleMPNN`** (`T=0.1`, triad + `4 Å` cleft contacts fixed) | Explicit acidic bias (`pI 4.3–5.1`, ban Catcher-rim `W/F/C`) + Sahtoe polar-rim pass. |
| **`RFD4-SOL`** | **`RFD4-Proteina v0.0.3`** (`L = 78–86 aa`, pre-checked with `write_condition_spec_cifs.py` to `0` warnings!) | **`SolubleMPNN`** (`T=0.1`, triad + `4 Å` cleft contacts fixed) | `C_INTCRD`/`C_CRDGRP` rigid pre-reactive/TI triad + `β–PPII` U-latch backbone, `C_HB`, `C_RAS: BURIED` on triad, `C_SEC`, `C_SEQ_PROB_CYS: 0.0`. |
| **`RFD4-LIG`** | **`RFD4-Proteina v0.0.3`** (exact same `100` backbones) | **Hybrid `LigandMPNN` (`4 Å` pocket) + `SolubleMPNN` (outer Catcher surface)** | `LigandMPNN` optimizes atomic packing around fixed `TI` geometry; `SolubleMPNN` enforces acidic hydrophilic exterior (`pI 4.3–5.1`, `0` rim `W/F`). |

**Identical Blind Scoring Rubric & Budget Allocation Rule:**
- Score every arm on the exact same 6-gate funnel: (1) FTO/Ubiquitin/Tag-grammar pass rate, (2) template-free refolding (`AF3 + Boltz-2/Chai-1 + ESMFold`, `apo_pTM >= 0.80`, `apo_vs_holo RMSD <= 1.5 Å`, `0` unpacked segments `>7 aa`), (3) triad/geometry preservation (`motif_heavy_RMSD <= 1.2 Å`, `rASA < 0.05`, Track-1 neutral oxyanion / Track-2 radial-spine dipole), (4) solubility & monomericity (`SAP_max_patch`, `surface_hyd < 28%`, `pI 4.3–5.1`, calibrated `apo2x/3x`, `0` rim `W/F`), (5) universal loop + exit cone (`Host Half-Space >= -1.5 Å`, `d(N,C) = 5.5–6.5 Å`, `θ_cargo >= 130°`, `S49C` Cys site, `HaloTag7SS` + `sfGFP Loop A` pass), and (6) **Tier-B `TI` MD + `xtb` survival on top 5/arm** (`P_shuttle >= 0.25`, `Glu` compliance, `ΔG‡_eff <= 19.8 kcal/mol`).
- **Zero-Familiarity-Bias Rule:** Allocate **`70%`** of production GPU budget to the highest-yield arm (pass rate × structural diversity per GPU-hour) and **`30%`** to the best orthogonal runner-up (e.g., `BoltzGen` + `RFD4-Proteina` joint portfolio) so wet-lab candidates span distinct generative priors. *(Only evaluate `RFdiffusion2` if `RFD4-Proteina` fails its `write_condition_spec_cifs.py` + pilot pass-rate gate.)*

---

## 5. Immediate Execution Sequence After Dual `Carbon High` Audit Convergence

1. **Dispatch Dual Fresh-Memory `Carbon High` Audits** on [`audit_round2a_unified_blueprint_2026-12-12.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round2a_unified_blueprint_2026-12-12.txt) (Auditor 1: Biophysical/QM/MD/Catalysis; Auditor 2: Wet-Lab/Solubility/Loop-Sterics/Developability/FTO).
2. **Patch Round-2 Control Spec (`r2_gpu_calibration_spec_2026-12-12.md`)** with the 4 Deep-Read A fixes (delete `E77D` & `SnoopTagJr+Dog`; add `Spy001 ΔN1ΔC2` `84 aa`, `SpyCatcher+SdyTag`, `Spy F75V/F92A+I3Y`, `DogTag+R2Catcher`, `TI_ASP_4H` co-primary, and `Chai-1` alongside `AF3` + `Boltz-2`).
3. **Complete Calibration Part A (`AF3` vs `Boltz-2` vs `Chai-1` + `TI_ASP_4H` vs `TI_ASP_3H` + `TI_ASN` + `apo` MD)** -> lock empirically validated thresholds.
4. **Launch Controlled 4-Arm Generative Bake-Off (`3,200` designs)** -> promote winning arms to full production generation across Tracks 1–4 + 10% FTO-clean natural-split backup.
