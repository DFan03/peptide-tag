# Phase 0 Physicochemical, Specificity-Floor, and Failure-Mode Audit (`peptide_tag`)

**Date:** 2026-12-10  
**Author:** `Researcher` (`peptide_tag` Literature & Biophysical Audit)  
**Scope:** Quantitative physicochemical benchmarking of covalent & gold-standard non-covalent tag–catcher pairs, human proteome collision analysis, exhaustive catalog of documented design failures, and enforceable computational filter guardrails for `peptide_tag`.  
**Upstream Anchors:** [`AGENTS.md`](../AGENTS.md) · [`phase0_fto_and_landscape_2026-12-10.md`](phase0_fto_and_landscape_2026-12-10.md) · [`phase0_design_strategy_2026-12-10.md`](phase0_design_strategy_2026-12-10.md)

---

## Executive Takeaways (The 5 Empirical Laws Governing Tag–Catcher Design)

1. **Electrostatic Asymmetry Is Mandatory (Neutral/Balanced Tag vs. Mildly Acidic Catcher):**
   - "Neutrality" applies differently to the **Tag** (fused to your enzyme/antibody) versus the **Catcher** (free soluble fluorophore carrier).
   - **Tag:** Must be hydrophilic (`GRAVY <= -0.30`), near-neutral (`net charge -1.5 to +1.5` at pH 7.4), and free of polybasic clusters (`KR`/`RR`/`KK`)—exemplified by **ALFA-tag** (`Q7.4 = -0.20`, `GRAVY = -1.687`, `0` Lys) and **SunTag v4** (`Q7.4 = -0.16`, `GRAVY = -1.121`). By contrast, `SpyTag003` (`RGVPHIVMVDAYKRYK`, `Q7.4 = +2.83`, `pI = 10.30`) achieved diffusion-limited $k_2$ by putting a `+4` cationic/dibasic `KRYK` motif onto the target, creating periplasmic/secretory protease (`OmpT`/`Tsp`/furin) vulnerability.
   - **Catcher:** A Catcher sitting near neutral `pI ~ 6.6–7.4` loses colloidal self-repulsion and aggregates! Native **R2Catcher** (`pI 6.6` tagged / `9.19` core) **precipitated at `0.6 mM`**, whereas adding 4 negative surface mutations (`N744D/N780D/K792T/N825D` $\rightarrow$ **R2CatcherB / DogCatcher**, `pI 5.74` core) raised solubility to **`> 2 mM`** (Keeble et al., *Cell Chem. Biol.* 2022). Every hyper-soluble covalent Catcher (`SpyCatcher001–003`, `SdyCatcher`, `DogCatcher`, `Cpe0147`, `Jo/In`) sits at **`pI = 4.1–5.8`** (`Q7.4 = -1.2` to `-15.1`), which simultaneously suppresses Catcher–Catcher self-association, mitigates hydrophobic dye-induced aggregation, and electrostatically repels anionic DNA, RNA, lipid membranes, and glass coverslips.
2. **Hydrophobic Core Exposure & Exposed Aromatics Are the #1 Catcher Failure Mode:**
   - In **split-DIPS** (Milles & Baker, bioRxiv 2026), **`76%` (`130/172`) of designed `DIPcatcher` domains failed due to insolubility or oligomerization**, and adding exposed `Phe`/`Trp` residues near the active site to accelerate catalysis caused **recurring aggregation and homodimerization**. Similarly, `GFP1–10` forms inclusion bodies unless heavily evolved, and truncating `SpyTag` down to a hydrophobic 8-mer plug (`AHIVMVDA`, `GRAVY = +1.462`, `75.0%` hydrophobic) collapsed coupling yield to **`28%`** in 30 min (Zakeri et al., *PNAS* 2012).
3. **Hard Size Floor (`~70–75 aa` Catcher; `12–16 aa` Tag) Is Set by Both Fold Cooperativity and Proteome Uniqueness:**
   - **Catcher floor:** Ig-like / CnaB $\beta$-sandwiches require `>= 65–75 aa` to maintain a cooperative two-state hydrophobic core. Trimming disordered tails of SpyCatcher down to **`84–92 aa` (`ΔN1ΔC2`, `~9.1–10.0 kDa`)** preserved `99.8%` of 1-min activity (`Li et al., JMB 2014`), whereas cutting into core $\beta$-strands—or splitting a poorly pre-organized `88 aa` *de novo* Catcher (`dnIPB-1`, `0%` covalent yield; Srisantitham & Tezcan, *JACS* 2025)—causes unfolding or catalytic deadness.
   - **Tag specificity floor (verified across `20,429` reviewed human proteins / `11,417,710` residues):** A 4-aa tag (`EPEA`) occurs **`258` times** in the human proteome; 6-aa `His6` occurs **`72` times**; **every tested tag** has **`2–126` exact 5-mer hits** (`LEEEL` = 126, `EELLS` = 85, `QELLE` = 64, `VMVDA` = 7). True proteome uniqueness (`0` exact hits) requires **`12–16 aa` tags** with **`>= 7–8` distributed contact positions** across a **`~600–900 Å²`** groove plus **3D catalytic triad geometry**.
4. **High AlphaFold pLDDT + Tight Binding $\neq$ Room-Temperature Catalysis:**
   - `dnIPB-3` (`AF2 pLDDT > 93`, motif `RMSD < 0.34 Å`) was **unfolded random coil by CD** until an ill-packed 28-aa linker was shortened by 8 residues (`Srisantitham & Tezcan 2025`). Meanwhile, `split-DIPS` (`DIPtag/DIPcatcher`) co-eluted tightly as a monodisperse complex on SEC yet formed **almost zero covalent bond overnight at RT**, needing `17 days–1 month` at `4 °C` or `60 °C` heating (`Milles & Baker 2026`).
5. **Fluorophore Conjugation & Mammalian/Antibody Hygiene Must Be Engineered Up Front:**
   - Hydrophobic dyes (`ATTO647N`, `Cy5`) act as "molecular velcro" on small proteins unless conjugated **1:1 at a single distal Cys** on an acidic, hydrophilic Catcher (`SpyCatcher003 S49C`, `Cys-DogCatcher`) and cleared of aggregates (`>= 16,000 × g` + SEC). For mammalian/CHO antibody fusions, tags must contain **`0` `N-X-S/T` sequons** (keep reactive `Asn` on the *E. coli* Catcher!), **`0` dibasic `KR/RR/RK` motifs**, **`0` caspase sites (`DXXD`)**, **`0` `Met`**, and **`0` unpaired `Cys`**.

---

## 1. Quantitative Physicochemical Benchmark Table

All sequence descriptors below were computed directly in Python from **verified primary sequences** (PDB FASTAs, NCBI GenBank translations, UniProtKB, and primary publications; purification `His6-TEV`/`thrombin` leader tags stripped where protease-cleaved in functional assays):
- **MW (kDa)** & **pI / Net Charge ($Q_{7.4}$):** Average residue masses + $\text{H}_2\text{O}$; Henderson–Hasselbalch bisection with EMBOSS/Bjellqvist $\text{p}K_a$ values (`N-term=8.0, C-term=3.6, K=10.5, R=12.5, H=6.0, D=3.9, E=4.3, C=8.3, Y=10.1`).
- **GRAVY:** Mean Kyte–Doolittle hydropathy (negative = hydrophilic; positive = hydrophobic).
- **% Hyd / % Aro / % Chg:** Fractions of `{I,L,V,F,W,M,A}`, `{F,W,Y}`, and `{D,E,K,R}`.
- **$\kappa$ (Kappa):** Das & Pappu (*PNAS* 2013) charge-patterning metric (`g = 5` sliding blob; `0` = well-mixed zwitterionic, `1` = segregated charge blocks).

### 1A. Covalent Tag–Catcher Systems (Tags)

| Construct | Sequence | Len | MW (kDa) | pI | $Q_{7.4}$ | GRAVY | % Hyd | % Aro | % Chg | $\kappa$ | Liabilities | Primary Source & Functional Notes |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| **SpyTag001** | `AHIVMVDAYKPTK` | 13 | 1.47 | 8.91 | +0.83 | +0.023 | 46.2 | 7.7 | 23.1 | 1.00 | `Met(1)` | Zakeri 2012 / PDB `4MLI`; $k_2 = 1.4\text{–}1.7 \times 10^3\text{ M}^{-1}\text{s}^{-1}$ |
| **SpyTag001 (8-mer trunc)** | `AHIVMVDA` | 8 | 0.86 | 5.05 | -1.16 | **+1.462** | **75.0** | 0.0 | 12.5 | 0.81 | `Met(1)` | Zakeri 2012; **only `28%` yield in 30 min** (too hydrophobic/short) |
| **SpyTag002** | `VPTIVMVDAYKRYK` | 14 | 1.68 | 9.81 | +1.79 | +0.007 | 42.9 | 14.3 | 28.6 | 1.00 | `KR@11`, `Met(1)` | Keeble 2017 (`PMC5814910`); $k_2 = 2.0 \times 10^4\text{ M}^{-1}\text{s}^{-1}$ |
| **SpyTag003** | `RGVPHIVMVDAYKRYK` | 16 | 1.93 | **10.30** | **+2.83** | -0.456 | 37.5 | 12.5 | 31.2 | 0.46 | `KR@13`, `Met(1)` | Keeble 2019 (`PMC6936558`); $k_2 = 5.5 \times 10^5\text{ M}^{-1}\text{s}^{-1}$; `OmpT/Tsp` clipped in *E. coli* periplasm |
| **SnoopTag** | `KLGDIEFIKVNK` | 12 | 1.40 | 9.00 | +0.80 | -0.233 | 41.7 | 8.3 | 41.7 | 0.89 | None | Veggiani 2016 / `2WW8`; orthogonal to SpyTag |
| **SnoopTagJr** | `KLGSIEFIKVNK` | 12 | 1.38 | 10.20 | +1.80 | -0.008 | 41.7 | 8.3 | 33.3 | 0.43 | None | Buldun 2018; requires SnoopLigase + TMAO/glycerol |
| **DogTag** | `DIPATYEFTDGKHYITNEPIPPK` | 23 | 2.65 | 4.63 | -2.17 | -0.952 | 21.7 | 13.0 | 26.1 | 0.50 | None | Keeble 2022 (`MZ223440`); $\beta$-hairpin loop-friendly, $k_2 = 760\text{ M}^{-1}\text{s}^{-1}$, 98% yield |
| **Isopeptag** | `TDKDMTITFTNKKDAE` | 16 | 1.86 | 4.56 | -1.20 | -1.312 | 25.0 | 6.2 | 43.8 | 0.14 | `KK@12`, `Met(1)` | Zakeri 2010 / `3B2M`; slow (~60% at 72 h) |
| **SdyTag** | `DPIVMIDNDKPIT` | 13 | 1.47 | 3.83 | -2.20 | -0.169 | 38.5 | 0.0 | 30.8 | 0.38 | `Met(1)` | Tan 2016 (`CAA80122.1`); 75× preference for SdyCatcher over SpyCatcher |
| **Cpe0147 Tag (ester)** | `DTKQVVKHEDKNDKAQTLVVEKP` | 23 | 2.65 | 7.01 | -0.16 | -1.361 | 26.1 | 0.0 | 43.5 | 0.09 | None | Young 2017 (`A0AAV3BQK0` 565–587); ester bond pH-reversible if T$\rightarrow$S |
| **E-Tag (ester)** | `KKHEVEHKDPKDKSQTFVVKP` | 21 | 2.50 | 9.81 | +1.87 | -1.743 | 19.0 | 4.8 | 47.6 | 0.06 | `KK@1` | Wang 2023 / `7UC3` 863–883; used with 20% glycerol overnight at 4 °C |
| **dnIPB-2 Tag (split)** | `KLTRKIYNKKAVKLP` | 15 | 1.80 | 11.13 | **+5.79** | -0.867 | 33.3 | 6.7 | 40.0 | 0.07 | `RK@4`, `KK@9` | Srisantitham 2025 / `9MXX` C-term; only ~15% yield at 24 h, 37 °C, 1.5 M TMAO |
| **DIP001 N-strand** | `KKITVNKTWAETLTFK` | 16 | 1.91 | 10.50 | +2.80 | -0.575 | 37.5 | 12.5 | 31.2 | 0.19 | `NGly(NKT)`, `KK@1` | Milles 2026 / `9N2X` N-term; representative split-DIPS N-tag motif |

### 1B. Covalent Catchers & Intact Parent Scaffolds

| Construct | Len | MW (kDa) | pI | $Q_{7.4}$ | GRAVY | % Hyd | % Aro | % Chg | $\kappa$ | Solubility / Reactivity / Notes |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **SpyCatcher001** (`JQ478411` post-TEV) | 116 | 12.40 | **4.35** | -9.13 | -0.508 | 31.0 | 7.8 | 25.0 | 0.19 | Soluble `> 1 mM` (`Li 2014`); $k_2 = 1.4\text{–}1.7 \times 10^3\text{ M}^{-1}\text{s}^{-1}$ |
| **SpyCatcher $\Delta\text{N1}\Delta\text{C2}$** (`4MLS`) | 92 | 9.98 | **4.86** | -4.13 | -0.545 | 31.5 | 9.8 | 26.1 | 0.15 | Core w/ `GSG`; `Li 2014` 84-aa core (`9.06 kDa`, `pI 4.47`, `Q7.4=-5.17`) retains 99.8% 1-min coupling |
| **SpyCatcher002** (`MF974388` post-TEV) | 116 | 12.34 | **4.37** | -10.09 | -0.553 | 29.3 | 7.8 | 24.1 | 0.17 | Soluble monomer; $k_2 = 2.0 \times 10^4\text{ M}^{-1}\text{s}^{-1}$ |
| **SpyCatcher003** (`MN433887` core) | 116 | 12.39 | **4.09** | **-15.08** | -0.603 | 28.4 | 7.8 | 26.7 | 0.19 | Hyper-acidic rim (`Q97D/K108E/T91E/N103D`); $k_2 = 5.5 \times 10^5\text{ M}^{-1}\text{s}^{-1}$; `S49C` Alexa555/DyLight680 clean lysate blots |
| **SnoopCatcher** (`KU500646` post-thrombin) | 112 | 12.60 | 7.17 | -0.14 | -0.753 | 27.7 | 10.7 | 23.2 | 0.20 | Soluble via very hydrophilic surface (`GRAVY -0.753`); `NGT`/`NLS` sequons (irrelevant in *E. coli*) |
| **R2Catcher (WT)** (`2WW8` 734–838) | 104 | 11.71 | **9.19** | **+1.83** | -0.732 | 29.8 | 9.6 | 26.9 | 0.20 | **AGGREGATION FAILURE (`0.6 mM` precipitation; `pI 6.6` w/ His-TEV)**; $k_2 \approx 3\text{ M}^{-1}\text{s}^{-1}$ w/ R2Tag |
| **DogCatcher** (`MZ365292` post-TEV) | 107 | 11.98 | **5.74** | -1.17 | -0.674 | 29.0 | 8.4 | 29.0 | 0.17 | `N744D/N780D/K792T/N825D` fixed solubility to **`> 2 mM` (`1.8 mM` w/o aggregation)**; $k_2 = 760\text{ M}^{-1}\text{s}^{-1}$ |
| **Pilin-C** (`3B2M` 18–299) | 275 | 30.24 | 5.15 | -6.12 | -0.610 | 28.4 | 9.1 | 24.7 | 0.17 | Bulky (`30.2 kDa`); slow kinetics (~60% at 72 h) |
| **SdyCatcher DANG short** (`CAA80122.1`) | 104 | 11.28 | 4.22 | -8.16 | -0.321 | 33.7 | 8.7 | 21.2 | 0.22 | Truncating 6 C-term aa (`Asp110` clash) jumped yield `26% -> 73%` (40 min, 25 °C) |
| **Silk CnaB1** (`F9UR90` 290–387 intact)* | 98 | 10.57 | 5.08 | -2.17 | -0.188 | 35.7 | 7.1 | 20.4 | 0.20 | Parent of SilkCatcher/Tag `S6/7a`; pH-inducible (optimal pH ~5–6); `S5/6` split misfolded/insoluble |
| **Silk CnaB2** (`8BDW` intact)* | 98 | 9.99 | 4.42 | -3.21 | -0.077 | 35.7 | 5.1 | 15.3 | 0.30 | Crystal structure template for Silk system; low % charged (`15.3%`) |
| **Jo / In** (`5MKC`, 2 domains) | 78 / 139 | 8.90 / 15.52 | 4.77 / 4.76 | -3.18 / -5.17 | -1.104 / -0.728 | 20.5 / 28.8 | 9.0 / 6.5 | 24.4 / 29.5 | 0.20 / 0.15 | Neither half is a `<=20 aa` tag; both halves are bulky folded domains |
| **Cpe0147 Catcher** (`A0AAV3BQK0` 439–563) | 125 | 13.49 | 4.14 | -12.16 | -0.553 | 31.2 | 6.4 | 25.6 | 0.13 | Ester ligation; hydrolyzes at alkaline pH if mutated (T$\rightarrow$S) |
| **EsterLigase** (`7UC3` 732–862) | 131 | 14.24 | 4.36 | -10.17 | -0.611 | 28.2 | 6.1 | 29.0 | 0.20 | Used with `20% glycerol` overnight at 4 °C to stabilize & prevent aggregation |
| **dnIPB-1** (`9MXW` intact)* | 111 | 11.27 | 4.78 | -2.22 | -0.008 | 37.8 | 9.0 | 18.0 | 0.20 | Monomeric intact; **splitting (`1–88` + `89–111`) gave `0%` covalent yield** |
| **DIP001** (`9N2X` intact)* | 143 | 15.77 | 5.37 | -1.22 | -0.405 | 31.5 | 11.2 | 21.7 | 0.19 | Split-DIPS family: `76%` of split Catchers insoluble/oligomeric; RT ligation takes weeks unless heated (`60 °C`) |

*\*Intact domain sequences listed where exact split-construct sequences are only in paywalled/Zenodo SI (`Silk CnaB1/2`, `dnIPB-1`, `DIP001`).*

### 1C. Gold-Standard Non-Covalent Mini-Tags, Binders & Legacy Cautionary Tags

| Construct | Sequence | Len | MW (kDa) | pI | $Q_{7.4}$ | GRAVY | % Hyd | % Aro | % Chg | $\kappa$ | Specificity / Background / Empirical Notes |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **ALFA-tag (Pro-capped)** | `PSRLEEELRRRLTEP` | 15 | 1.88 | **6.47** | **-0.20** | **-1.687** | **20.0** | **0.0** | **53.3** | 0.50 | **Gold standard neutrality:** `0` Lys, `0` human hits, `0` enzyme perturbation, ultra-clean HeLa/*E. coli* pull-downs & STED (`NbALFA` `124 aa`, `pI 5.54`, `Q7.4=-2.35`, `GRAVY -0.331`) |
| **Spot-tag** | `PDRVRAVSHWSS` | 12 | 1.40 | 10.10 | +0.84 | -0.867 | 33.3 | 8.3 | 25.0 | 1.00 | Evolved from `BC2-tag` (`PDRKAAVSHWQQ`, `1` exact human hit in $\beta$-catenin); `Spot-Nb` still cross-reacts w/ endogenous $\beta$-catenin unless controlled (`Götzke 2019`) |
| **BC2-Nb** (nanobody, `5IVN`) | *(122 aa VHH)* | 122 | 13.51 | 4.69 | -4.62 | -0.512 | 28.7 | 12.3 | 21.3 | 0.27 | Acidic, hydrophilic VHH surface; `2` native disulfides (`4 Cys`) |
| **MoonTag** | `KNEQELLELDKWASL` | 15 | 1.82 | 4.28 | -2.20 | -0.900 | 40.0 | 6.7 | 40.0 | 0.56 | HIV gp41 MPER; `0` human hits; bound by `2H10` Nb + `GB1` solubility tag (`Boersma 2019`) |
| **SunTag v4** | `EELLSKNYHLENEVARLKK` | 19 | 2.31 | 7.02 | **-0.16** | **-1.121** | 31.6 | 5.3 | 42.1 | 0.58 | Engineered to **reduce hydrophobicity & boost $\alpha$-helix** vs v1–v3 which aggregated; `scFv-GCN4` required `sfGFP+GB1` to prevent human-cell aggregates (`Tanenbaum 2014`) |
| **HiBiT** | `VSGWRLFKKIS` | 11 | 1.32 | **11.67** | **+2.80** | +0.009 | **45.5** | **18.2** | 27.3 | 0.40 | High hydrophobicity & `+2.8` charge tolerated ONLY because readout is enzymatic luminescence w/ `LgBiT` (`158 aa`, `pI 4.47`, `Q7.4=-9.09`, `GRAVY +0.111`) |
| **EPEA (C-tag)** | `EPEA` | 4 | 0.44 | 3.73 | -2.20 | -1.700 | 25.0 | 0.0 | 50.0 | — | **`258` exact hits in human Swiss-Prot**; `NbSyn2` binds endogenous $\alpha$-synuclein; C-term only (`Götzke 2019`) |
| **Strep-tag II** | `WSHPQFEK` | 8 | 1.06 | 7.01 | -0.16 | -1.825 | 25.0 | 25.0 | 25.0 | 0.50 | Fixation-sensitive; `Strep-Tactin` (`127 aa` tetramer, `pI 8.57`) is `~53 kDa` tetrameric |
| **FLAG-tag** *(legacy)* | `DYKDDDDK` | 8 | 1.01 | 3.85 | **-3.20** | -3.325 | 0.0 | 12.5 | **87.5** | 0.07 | Extreme `-3.2` charge perturbs native POI electrostatics & membrane interactions |
| **Myc-tag** *(legacy)* | `EQKLISEEDL` | 10 | 1.20 | 3.89 | -3.20 | -1.010 | 30.0 | 0.0 | 50.0 | 0.69 | **`1` exact human hit (`c-Myc`)**; Lys destroyed by aldehyde fixatives |
| **HA-tag** *(legacy)* | `YPYDVPDYA` | 9 | 1.10 | 3.49 | -2.21 | -0.900 | 22.2 | 33.3 | 22.2 | 0.36 | **Cleaved by mammalian caspases** (`DVPD|YA`) |
| **V5-tag** *(legacy)* | `GKPIPNPLLGLDST` | 14 | 1.42 | 6.04 | -0.20 | -0.150 | 28.6 | 0.0 | 14.3 | 1.00 | Derived from SV5; `47` 5-mer / `8` 6-mer human hits (`LLGLDS`) |
| **His6-tag** *(legacy)* | `HHHHHH` | 6 | 0.84 | 7.43 | +0.03 | -3.200 | 0.0 | 0.0 | 0.0 | 0.00 | **`72` exact human hits**; poor imaging signal-to-noise; chelates enzyme active-site metals |
| **GFP11** *(split-GFP)* | `RDHMVLHEYVNAAGIT` | 16 | 1.83 | 6.02 | -1.12 | -0.100 | **43.8** | 6.2 | 18.8 | 0.92 | Pairs w/ **`GFP1–10` which aggregates into inclusion bodies** due to exposed hydrophobic $\beta$-barrel core |

---

## 2. Exhaustive Failure-Mode & Lesson-Learned Catalog

### Lesson 1 — Hydrophobic / Sticky Tags, Exposed Catcher Cores & Dye-Induced Aggregation
1. **Exposed Hydrophobic Catcher Grooves Drive Massive Oligomerization (`split-DIPS` & `GFP1–10`):**
   - When Milles & Baker (*bioRxiv* 2026, `10.64898/2026.08.13.744004`) split *de novo* isopeptide proteins into `DIPtag` (10–12 aa) + `DIPcatcher` (100–120 aa), **`153/159 (96%)` of `DIPtag` fusions (with solubility partners) were monodisperse, whereas only `42/172 (24%)` of `DIPcatcher` domains were soluble and monomeric on SEC** (`76%` failed via insolubility or higher-order oligomers!). Worse, when they tried to rescue slow reactivity by **adding exposed `Phe`/`Trp` residues near the active site**, they directly observed **"recurring aggregation, and especially homodimer formation"**.
   - **Rule for `peptide_tag`:** Never leave an unshielded aromatic/hydrophobic patch (`F, W, Y, I, L, V`) exposed on the `apo` Catcher cleft rim. Use **multi-state design (bound + unbound)** plus a **hard `apo 2×` homodimer gate** and **SAP/Aggrescan surface-hydrophobicity filtering**.
2. **Hydrophobic or Unstructured Tags Aggregate or Inactivate Targets (`SunTag v1–v3` & `SpyTag 8-mer`):**
   - Tanenbaum et al. (*Cell* 2014, `PMC4252608`) found that early GCN4 repeats expressed poorly and aggregated due to their **"unstructured and hydrophobic nature"**, forcing rational mutagenesis to `v4` (`EELLSKNYHLENEVARLKK`, `GRAVY = -1.121`) to increase $\alpha$-helical propensity and cut hydrophobicity. Even then, `scFv-GCN4-GFP` formed aggregates in human cells until stabilized with `sfGFP + GB1`.
   - Cutting `SpyTag001` down to the buried 8-residue core `AHIVMVDA` (`GRAVY = +1.462`, **`75.0%` hydrophobic**, `Q7.4 = -1.16`) dropped covalent reconstitution to **`28%` at 30 min** (Zakeri et al., *PNAS* 2012); restoring the polar/charged flanking segment `YKPTK` was essential for solubility and >80–99% yield.
3. **Hydrophobic Fluorophores (`ATTO647N`, `Cy5`) Override Small-Protein Solubility:**
   - Far-red imaging dyes like **ATTO647N** (cationic + highly lipophilic, $\log D > 0$) and **Cy5** act as "molecular velcro" when attached to compact nanobodies/catchers (~10–15 kDa), driving non-specific glass coverslip adsorption, lipid membrane sticking, immobile single-molecule artifacts, and premature conjugate aggregation (especially under stochastic multi-Lys NHS-ester labeling).
   - **Verified mitigation (`SpyCatcher003 S49C`, `Cys-DogCatcher`, `NbALFA`):** (a) strictly **1:1 site-specific maleimide coupling** at **one distal engineered Cys** on a **Cys-free core** (`~150–180°` opposite the cleft), (b) strongly hydrophilic/acidic Catcher surface (`pI 4.4–5.4`) to buffer dye hydrophobicity, (c) hydrophilic/sulfonated dyes (e.g., Alexa Fluor 647, DyLight680, CF640R), and (d) post-conjugation DTT quench + `>= 16,000 × g` spin + SEC cleanup.

### Lesson 2 — Net Charge & Polyreactivity Trap (Catcher vs. Tag Asymmetry)
1. **Why Neutral Catcher `pI` (`~6.6–7.4`) Precipitates, While Acidic Catcher (`pI 4.4–5.4`) Thrives:**
   - Keeble et al. (*Cell Chem. Biol.* 2022, `10.1016/j.chembiol.2021.07.005`) hit a wall with `R2Catcher`: its predicted `pI` (`6.6` tagged; `9.19` core) sat near neutral, causing **visible clouding and precipitation at `0.6 mM`**. Mutating neutral Asn/Lys surface residues to Asp/Thr (`N744D, N780D, K792T, N825D` $\rightarrow$ `R2CatcherB`/`DogCatcher`, `pI 5.74` core) eliminated aggregation up to **`> 2 mM`**—matching `SpyCatcher001–003` (`pI 4.09–4.86`, soluble `> 1 mM`).
   - Meanwhile, **positively charged patches (`PPC`, high pI > 8)** on probes or antibodies are the #1 driver of **polyreactivity (PSR)** against DNA/RNA, heparan sulfate, anionic membranes (`PIP2`/`PS`), and rapid in vivo clearance (Raybould et al., *PNAS* 2019 TAP; Jain et al., *PNAS* 2017). A mildly acidic Catcher (`pI 4.4–5.4`) avoids *both* neutral-pI precipitation *and* polybasic sticking.
2. **The `SpyTag003` Electrostatic-Steering Trade-Off (`+2.83` Charge & Dibasic `KRYK`):**
   - To accelerate $k_2$ 400-fold to `5.5 × 10^5 M^-1 s^-1`, Keeble et al. (*PNAS* 2019, `PMC6936558`) engineered **long-range electrostatic steering**: `SpyTag003` (`RGVPHIVMVDAYKRYK`, `Q7.4 = +2.83`, `pI = 10.30`) docking onto `SpyCatcher003` (`Q7.4 = -15.08`, `pI = 4.09`).
   - **Hidden cost:** Putting `R` at the N-terminus and `KRYK` at the C-terminus introduces two adjacent **dibasic motifs (`KR`, `RK`)**—leading to **quantitative clipping by *E. coli* periplasmic proteases `OmpT` and `Tsp`** on SpyTagged antibody Fabs unless expressed in `ompT/tsp` double-knockout strains (Hentrich et al., *Cell Chem. Biol.* 2021), plus mammalian Golgi furin/proprotein-convertase and carboxypeptidase risks.
   - **Benchmark lesson from `ALFA-tag` (`Götzke et al., Nat. Commun. 2019`):** Starting from `SRLEEELRRRL` (`+1` net charge), Götzke et al. explicitly appended `TE` to **neutralize net charge to `0` (`-0.20` at pH 7.4)**, capped termini with `P...P` to insulate secondary structure, banned `Lys` (resistance to aldehyde fixatives), and achieved **`0` perturbation of enzyme/membrane-protein function** and **ultra-low imaging/lysate background**.
   - **Our Sweet Spot:** Keep the **Tag** near-neutral (`-1.5` to `+1.5`, max `+2.0`, zero `KR`/`RR`/`RK` dibasics) and **Catcher** mildly acidic (`pI 4.4–5.6`, `-4` to `-11`), settling cleanly for **`k2 >= 10^3–10^4 M^-1 s^-1`** (matching/beating SpyCatcher001–002) rather than over-charging the Tag to chase `5.5 × 10^5`.

### Lesson 3 — Truncation Limits, Catalytic Deadness & Proteome Specificity Floor
1. **Over-Truncating Catcher Destroys Cooperative Folding (`< 65–75 aa` Floor):**
   - **Successful minimal trim:** `Li et al. (JMB 2014)` showed SpyCatcher's N-terminal `23 aa` and C-terminal `9 aa` were disordered in `4MLI`; deleting them (`ΔN1ΔC2`, **`84 aa` core / `9.06 kDa`**) gave only a `0.2%` change at 1 min (`p=0.88`) and `10.4%` at 10 min. Cutting further into core $\beta$-strands disrupted folding/solubility—consistent with the **`~65–70 aa` cooperative folding floor** for Ig-like $\beta$-sandwiches.
   - **Failed de novo split (`dnIPB-1`, `88 aa` Catcher):** Srisantitham & Tezcan (*JACS* 2025) split `dnIPB-1` (`108 aa` total) into an **`88 aa` Catcher + `23 aa` $\beta$-hairpin** and observed **`0%` covalent complex** even at `15 µM, 37 °C, 1.5 M TMAO, 24 h` (the tag splayed away and the smaller Catcher lacked pre-organization). Their larger `dnIPB-2` (`128 aa` Catcher, buttressed by an N-terminal $\alpha$-helix) managed only `~15%` yield under the same harsh TMAO conditions.
   - **High AF2 pLDDT false positives (`dnIPB-3`):** `dnIPB-3` passed `AF2 pLDDT > 93` and active-site `RMSD < 0.34 Å`, yet **was completely unfolded (random coil by CD)** because an un-packed 28-aa linker/helix prevented hydrophobic core closure (rescued by deleting 8 linker residues).
2. **Split-Site & Neighbor-Clashes (`SdyCatcher` & `SilkCatcher`):**
   - `Tan et al. (PLOS ONE 2016)` initially split `SdyCatcher` between `Asp110` and `Asp111` (`SdyTag` N-term); steric/electrostatic clash at that junction cut yield to **`26%`**. Deleting 6 C-terminal residues (`SdyCatcher DANG short`) jumped yield to **`73%`**, whereas `Ile34Glu` (which helped SpyCatcher!) crashed `SdyCatcher` to **`23%`** by repelling `Glu119` on `SdyTag`. Moreover, `SdyTag/SdyCatcher` suffered partial **cross-reactivity** (`SdyTag` only `75×` selective over `SpyCatcher`; `SpyTag` unselective between the two).
   - `Fan/Taberman et al. (Angew. Chem. 2023)` found `SilkCatcher` split at loop `S5/6` misfolded/insoluble, while `S6/7b` (3 aa shorter tag than `S6/7a`) lost $T_m$ and yield; optimal reactivity required mildly acidic pH (`~5–6`).
3. **Slow / Crowding-Dependent Legacy Splits (`Isopeptag`, `SpyLigase`, `SnoopLigase`, `EsterLigase`, `split-DIPS`):**
   - `Isopeptag/Pilin-C` (`30.2 kDa` Catcher): `~60%` yield only after `72 h` (`Zakeri 2010`).
   - `SpyLigase` (`Fierer 2014`) & `SnoopLigase` (`Buldun 2018`): 3-component ligases requiring `1.5–2 M TMAO` or `glycerol` crowding + `4 °C` and inhibited by physiological NaCl (`SnoopLigase`) or product retention.
   - `EsterLigase` (`Wang 2023`): required `20% glycerol` overnight at `4 °C`, and ester bonds hydrolyze at basic pH.
   - `split-DIPS` (`Milles & Baker 2026`): high non-covalent affinity (`SEC` co-elution) but **almost zero RT covalent reaction overnight** (`17 days–1 month` at `4 °C`, or `60 °C` for `60 min`!).
4. **Empirical Proteome Specificity Floor (Exact Scan of `20,429` Human Swiss-Prot Proteins / `11,417,710` Residues):**
   - Measured exact substring collisions across all reviewed human proteins:

| Tag Length / Class | Exact Full-Length Human Hits | Max 5-mer Hits | Max 6-mer Hits | Max 7-mer Hits | Max 8-mer Hits | Empirical Specificity Verdict |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`4 aa` (`EPEA`)** | **`258`** | — | — | — | — | **UNSAFE alone:** 258 human proteins end/contain `EPEA`; `NbSyn2` binds endogenous $\alpha$-synuclein |
| **`6 aa` (`His6`)** | **`72`** | `84` | **`72`** | — | — | **HIGH BACKGROUND:** pulls down native poly-His host proteins |
| **`8 aa` (`FLAG`, `StrepII`)** | `0` | `2–16` | `0–1` | `0` | `0` | `FLAG` rescued only by extreme `-3.2` charge; `StrepII` fixation-sensitive |
| **`9–10 aa` (`HA`, `Myc`)** | `0` (`HA`), **`1` (`Myc`)** | `4–44` | `0–3` | **`1` (`Myc`)** | **`1` (`Myc`)** | Native human/viral origin causes endogenous cross-reactivity |
| **`11–12 aa` (`HiBiT`, `Spot`, `BC2`, `Snoop`)** | `0` (`1` for `BC2` in $\beta$-cat) | `9–21` | `0–2` | `0` (`1` for `BC2`) | `0` (`1` for `BC2`) | `BC2` (`12 aa`) still hits endogenous $\beta$-catenin; mutating 3 residues (`Spot`) eliminates exact human hit |
| **`13–16 aa` (`Spy001/002/003`, `Sdy`, `ALFA`, `Moon`)** | **`0`** | `6–126` | `0–15` | `0–4` | `0–1` (`ALFA` `CEP135`) | **`12–16 aa` is the specificity sweet spot:** `5-mer` windows collide constantly (`7–126×`), so the Catcher **must read `>= 7–8` distributed contact positions** across `~600–900 Å²` (+ covalent triad geometry) to hit `0` off-targets |

### Lesson 4 — Mammalian Secretion, Antibody Labeling & Enzyme Fusion Traps
1. **Extended Linear Tags Break Inside Internal Loops (`Keeble 2022`):** Inserting `SpyTag003` (`~38 Å` N-to-C span) into a HaloTag7 $\alpha$-helix caused **insoluble expression**, and in sfGFP loop A caused a **`>6,000-fold` rate crash** (`87 ± 8 M^-1 s^-1`). Adopting a **$\beta$-hairpin / closely spaced N–C termini geometry (`<= 12–15 Å`, like `DogTag`)** preserved enzyme/GFP/ion-channel (`TRPC5`) function and rapid reactivity.
2. **Protease Clipping (`OmpT`, `Tsp`, `Furin`, `Caspases`, `Carboxypeptidases`):**
   - `KRYK` / `KPTK` at an exposed C-terminus is clipped by *E. coli* `OmpT` (dibasic) and `Tsp` (`Hentrich 2021`) and risks mammalian carboxypeptidase/furin processing. `HA` (`YPYDVPDYA`) is cleaved by mammalian **caspases** (`Götzke 2019`).
3. **Post-Translational & Fixation Interference:**
   - **N-glycosylation (`N-X-S/T`, `X!=P`):** Secretion through CHO/HEK293 ER/Golgi attaches bulky N-glycans that sterically block Catcher binding. **Never put the reactive `Asn` on a secreted mammalian Tag if `N+2` is `S/T`** (better: put reactive `Lys` or `Asp` on the Tag and reactive `Asn` on the *E. coli*-expressed Catcher!).
   - **O-glycosylation & Oxidation:** Avoid dense `S/T/P` mucin-like runs in the Tag core, ban `Met` (oxidation in `SpyTag`), and ban unpaired `Cys` in the Tag (ER disulfide scrambling).

---

## 3. Actionable Quantitative Design Guardrails for `peptide_tag`

| Component & Metric | **HARD PASS/FAIL Gate (Reject on Failure)** | **Optimal Target Window (Rank/Score Bonus)** | Empirical Justification |
| :--- | :--- | :--- | :--- |
| **Tag Length** | **`12–18 aa`** (linear N/C flagship `12–16 aa`; $\beta$-hairpin loop variant `15–19 aa`) | **`13–15 aa`** (linear); **`16–18 aa`** (hairpin) | `< 10 aa` hits 5/6-mer human proteome collisions & loses contact surface (`Spy001 8-mer` = 28% yield); `> 20 aa` violates `AGENTS.md` |
| **Tag Net Charge ($Q_{7.4}$)** | **`-2.0` to `+2.0`** | **`-1.0` to `+1.0`** (near-neutral) | Prevents polybasic DNA/membrane/PSR sticking (`SpyTag003` `+2.83`) and polyanionic perturbation (`FLAG` `-3.20`) |
| **Tag Hydrophobicity (GRAVY & % Hyd)** | **`GRAVY <= -0.10`**, **`% Hyd <= 42%`**, max consecutive `ILVFWMA <= 3` | **`GRAVY -0.40 to -1.50`**, **`% Hyd 20–38%`** | Prevents `SpyTag 8-mer` (`+1.462`) / `SunTag v1–3` aggregation while keeping 2–3 buried $\beta$-zipper anchors |
| **Tag Charge Patterning ($\kappa$)** | No `>= 3` consecutive like-charged residues (`KKK`, `RRR`, `DDD`, `EEE`) | **`\kappa <= 0.65`** (alternating/zwitterionic) | Mirrors `ALFA-tag` (`\kappa=0.50`) and prevents local charge-patch stickiness |
| **Tag CHO / Protease / Fixation Hygiene** | **`0` `N-X-S/T` (`X!=P`), `0` `Cys`, `0` `Met`, `0` `KR/RR/RK` dibasics, `0` `DXXD` caspase sites** | Reactive **`Lys` or `Asp` on Tag** (`Asn` on Catcher); optional Pro/GSG flanking caps | Eliminates CHO N-glycosylation, `OmpT/furin` clipping (`Hentrich 2021`), caspase cleavage (`HA`), & Met oxidation |
| **Tag Proteome Uniqueness** | **`0` exact hits** across human/mouse/*E. coli* Swiss-Prot for full tag & any **7-mer** window; **`<= 1` 6-mer hit** | **`0` exact 6-mer hits**; **`>= 7–8`** distributed Catcher contacts across `~600–900 Å²` | Verified across `20,429` human proteins (`11.4M` residues) |
| **Catcher Length & Size** | **`>= 65 aa`** (Tier 1: `80–100 aa`, Tier 2: `65–80 aa`; exploratory ultra-mini `>= 58 aa` capped at small portfolio share) | **`70–95 aa` (`7.5–10.5 kDa`)** — beating SpyCatcher (`12.3 kDa`) & matching/beating $\Delta\text{N1}\Delta\text{C2}$ (`9.1–10.0 kDa`) | Below `~60–65 aa`, Ig/CnaB $\beta$-sandwiches lose cooperative hydrophobic core packing (`dnIPB-1` `88 aa` = `0%` yield) |
| **Catcher pI & Surface Charge ($Q_{7.4}$)** | **`pI 4.2–5.8`** (STRICTLY BAN `pI 6.0–8.5` neutral/basic precipitation zone!); **`Q7.4 = -2.5` to `-14.0`** | **`pI 4.5–5.3`**, **`Q7.4 = -4.0` to `-10.0`** | `R2Catcher` (`pI 6.6` tagged) aggregated at `0.6 mM`; acidic surface gives `> 2 mM` solubility (`DogCatcher`, `SpyCatcher`) & repels DNA/membranes/glass |
| **Catcher Hydrophobicity & Core/Surface Balance** | **`GRAVY <= -0.25`**, **`% Hyd <= 35%`**, `NetSolP >= 0.70`, `SAP <= 1.20×` parent, **zero exposed `F/W/Y/I/L/V` clusters on `apo` rim** | **`GRAVY -0.45 to -0.85`**, **`% Hyd 26–33%`**, `CamSol > +1.0` | Directly blocks `split-DIPS` (`76%` Catcher insolubility & Phe/Trp homodimerization) and maleimide-dye aggregation |
| **Catcher Multi-State & Anti-Dimer Gate** | **`apo 2×` homodimer `ipSAE < 0.30, ipTM < 0.25`**; `apo` vs `holo` pLDDT `> 85`; **no un-packed terminal helices/loops** | Open pre-organized `apo` groove; **opposite-pole (`150–180°`) cargo terminus**; **1 distal solvent-exposed Cys** (`0` native Cys) | Prevents `dnIPB-3` unfolded-coil trap, `SdyCatcher` split-junction clash, & ensures clash-free 1:1 dye / GFP conjugation |
| **Kinetics & Yield Gate** | **`k2 >= 10^3–10^4 M^-1 s^-1`** at pH `7.0–7.4`, `25–37 °C` (`>= 80%` SDS-boiling-resistant yield in `30 min` @ `1 µM`, zero TMAO/glycerol required) | **`k2 >= 10^4 M^-1 s^-1`** (`> 90%` in `15 min` @ `1 µM`) | Matches/beats SpyCatcher001–002 without sacrificing solubility or over-charging Tag; rejects RT-dead `split-DIPS` (`60 °C`) & TMAO-dependent ligases |
