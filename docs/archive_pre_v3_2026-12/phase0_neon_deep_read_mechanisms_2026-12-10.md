# Phase 0 Deep-Read Mechanistic Engineering Bible (`peptide_tag`)

**Author:** Deep-Read Neon Scientist (`Gemini 4 Neon High`)  
**Date:** 2026-12-10  
**Scope:** Direct full-text forensic analysis of the 9 highest-signal primary papers on disk (`reference/lit_2026-12-10/fulltext/` & `snowball_all_years/fulltext/`), unified root-cause biophysical theory of room-temperature (RT) spontaneous covalent isopeptide capture vs. RT stall, and the concrete, calibration-gated Phase 1 computational pipeline specification for `work` / `cloud` / Colab.

---

## Section 1. Paper-by-Paper Direct Full-Text Forensic Notes

### 1.1 `split-DIPS` / `DIPtag` + `DIPcatcher` — Milles, Baker et al. (Aug 2026 bioRxiv)
- **Source File:** [10.64898_2026.08.13.744004.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.64898_2026.08.13.744004.txt)
- **Intact *De Novo* DIPS Benchmarks & Crystal Structures:**
  - Started from 60 PDB IPD crystal structures (>40 templates), extracting the catalytic triad (`Lys`, `Asn/Asp`, catalytic `Glu`) ± 3 flanking residues in strict **N→C order `Lys → Glu → Asx`** (`Asx` sits at **`+2` β-strand register downstream of `Lys`** on paired parallel β-strands).
  - Scaffolded via Protein Inpainting / hallucination (Rounds 1–3, `90–150 aa`) and RFdiffusion (Round 4 from DIPS motifs, up to `250 aa`), sequence-designed with ProteinMPNN, filtered with **AF2 single-sequence mode** (`pTM > 0.7`, `LYS-NZ` to `ASX-CG < 4.5 Å` and tip-atom distances `LYS–ASX`, `LYS–GLU`, `GLU–ASX < 4.2 Å`, tip-atom **`SASA = 0.0 Å²`**, `TM-score < 0.5–0.6` to parent).
  - **Experimental funnel (588 intact DIPS across 4 rounds: 82, 192, 120, 192):** `380/588 (65%)` soluble -> `212/588 (36%)` monodisperse SEC -> **`54/588 (9.2%, 6–15% per round)` formed Lys–Asn IPB** (`-148 Da` total by LC-MS = `-131 Da` *E. coli* N-Met excision + `-17 Da` $\text{NH}_3$ loss). Round 4 (RFDiffusion from DIPS motifs) had lower success (`11/192 = 6%`, only `DIP046` quantitative).
  - **Yield & stability:** The 54 active DIPS achieved a **median yield of `58 mg/L` equivalent** vs **`27 mg/L`** for 19 native WT IPD controls. `DIP001` showed no loss of all-β CD signal up to `95 °C`. Five crystal structures validated continuous IPB electron density with TM-align RMSDs `0.94–1.75 Å`: **`9N2X`** (DIP001, TM 0.91, 1.57 Å), **`9N2Y`** (DIP003, TM 0.95, 1.04 Å), **`9N2Z`** (DIP013, TM 0.91, 1.36 Å), **`9N30`** (DIP014, TM 0.92, 1.75 Å), **`9NMZ`** (DIP046, TM 0.96, 0.94 Å).
- **Critical Mechanistic Subtleties Caught Directly From Full Text (Missed by Flash Summaries):**
  1. **Strict `Lys → Asx` Register Asymmetry (Fig. S9):** Swapping `Lys` and `Asx` positions produced soluble, monodisperse protein with **0% IPB formation**. Directionality along the parallel β-strands is mechanistically fixed.
  2. **The `K+2` Aromatic Cap (`Phe`/`Trp`) Double-Edged Sword (pp. 4–5, Fig. S6):**
     - In *intact* DIPS, placing a bulky **`Phe` or `Trp` exactly 2 residues downstream of `Lys` (`K+2`)** on the Lys β-strand was **crucial** to retain or accelerate bond formation.
     - In *split* DIPS (`DIPtag` 10–12 aa fused to Protein A / SUMO / GB1 / FIVAR + `DIPcatcher` 100–120 aa), `153/159 (96%)` of `DIPtag` fusions were soluble/monodisperse, whereas **only `42/172 (24%)` of `DIPcatchers` were soluble and monodisperse on SEC — a `76%` Catcher failure rate due to insolubility or higher-order oligomerization!**
     - **Direct quote (p. 5, L261–265):** *"Improving these designs by adding additional hydrophobic residues (PHE, TRP) near the active site lead to recurring aggregation, and especially homodimer formation - albeit the homodimers readily reacting with their cognate DIPtag targets. When adding these hydrophobic residues to the DIPtags, especially downstream of the reactive LYS in one case reaction rates improved."*
     - **Architectural Breakthrough for Our Pipeline:** **NEVER** bury excess `Phe/Trp` caps on the exposed Catcher docking rim (causes `apo` homodimerization/aggregation!). Instead, **mount the hydrophobic lid/cap (`Phe/Trp/Ile/Val`) on the `Tag` peptide itself** so the `apo` Catcher remains clean, acidic, and monomeric, and hydrophobic exclusion snaps shut **only after Tag docking!**
  3. **Exact Failure Mode of RT Stall Despite Tight Complex Formation (`sDIP01/02/03`, `rsDIP03`):**
     - Split-DIPS were redesigned with **multi-state ProteinMPNN** (jointly optimizing bound holo and open apo states) and filtered by AF2 (`< 1.5 Å` RMSD to active site, unbound `pTM > 0.8` with open cleft).
     - Upon mixing `10–20 µM` DIPcatcher + DIPtag for `1 h` at RT, **SEC showed a clean shift to the expected heterodimer complex** (proving strong non-covalent binding!), **YET SDS-PAGE of that exact SEC complex peak showed almost ZERO covalent adduct at 1 h!** Faint covalent bands appeared only after `17 h` RT; quantitative ligation required **`17 days–1 month` at `4 °C`** OR **`60 min` at `60 °C`** (`sDIP01` C-term Asp tag still reacted at `80 °C`; `sDIP02`/`sDIP03` carried N-term Lys tags and cross-reacted weakly with each other; all 3 were orthogonal to `SpyTag003/SpyCatcher003` even at `60 °C`).
     - **Buttressed `rsDIP03` (`RPXDock` + `< 12 Å` termini filter + RFDiffusion short loop + `WORMS`):** Fused helical bundles to both Catcher and Tag to build rigid `C4` (161 kDa square) and `C5` (215 kDa pentagon) rings, which STILL required **`60 °C` overnight** to complete covalent welding (`4 °C` yielded only partial dimers).
     - **Stability paradox (Ala-scan controls, p. 7, L358–362):** All 27 intact DIPS single-triad Ala knockouts stayed soluble and folded on SEC (10/27 for all three triad positions), proving DIPS scaffolds were *already* hyper-stable without the bond — lacking the cooperative folding-coupled thermodynamic drive and dynamic side-chain compliance of natural `SpyCatcher`!
- **FTO Status:** **BLOCKED / EXCLUDED** — University of Washington patent application filed on DIPS/sDIPS/rsDIPS (p. 12, L527–528). Use `sDIP01–03` strictly as **negative RT-stall calibration controls (`-ctl_rt_stall`)** in computational validation!

---

### 1.2 `LemonCatcher` / `LemonTag` — Hammerschmid, Keeble, Howarth, Reading (Aug 2026 bioRxiv)
- **Source File:** [10.64898_2026.08.26.747387.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.64898_2026.08.26.747387.txt)
- **Exact Sequences & Mutations (PDB `2X5P` numbering):**
  - **Starting scaffold:** `SpyCatcher003` + `SpyTag002` (`VPTIVMVDAYKRYK`, synthetic `GVPTIVMVDAYKRYK`), **NOT** `SpyTag003` (`RGVPHIVMVDAYKRYK`). At pH 2.5, `SpyCatcher003/SpyTag002` gave only `6 ± 1%` yield (120 min, 1 µM, 0 °C).
  - **LemonCatcher (5 mutations on `SpyCatcher003` + distal `S49C`):** **`R32V / T56A / S59T / V94I / N95T`** (`< 120 aa`, ~12.5 kDa; $\varepsilon_{280} = 17,420\text{ M}^{-1}\text{cm}^{-1}$).
    - **Rational `R32` mutagenesis (adjacent to catalytic nucleophile `Lys31`!):** `R32T` jumped yield from `6%` to `~20–25%`; **`R32V`** boosted a further **`+52 ± 4%`** over `R32T`! Mechanistic explanation (p. 16, L1128–1129): **`R32V` packs directly against `Val114` and `Val116` on LemonTag**, sealing the hydrophobic cage immediately beside `Lys31` to depress `Lys31` $pK_a$ from `~10.0` so deprotonated nucleophilic $-\text{NH}_2$ persists even at **pH 2.5** and **`-20 °C`** (with 37% w/w ethylene glycol)!
    - **Failed rational charge mutations (important negative lesson!):** `H26N`, `K28I`, `R37N`, `R47T`, `K52E`, `H62Q`, `K72E`, `H112Q` on Catcher and `K120E`, `R121T`, `K120E/R121T` on Tag all failed to improve acidic reactivity.
    - **Phage-evolved distal stability mutations:** Round 1 yielded **`S59T`** (`+39 ± 3%`) and **`V94I`** (`+21 ± 6%`) — the **EXACT same two core-stabilizing mutations previously discovered independently in `SpySwitch`** (`10.1038/s41467-022-31193-8`)! Round 2 on the triple mutant (`R32V/S59T/V94I`) added **`T56A`** and **`N95T`**.
  - **LemonTag (`14 aa` core, `SpyTag002 R121P`):** `VPTIVMVDAYKPYK` (synthetic `GVPTIVMVDAYKPYK`). Restoring `Pro121` (from SpyTag001) boosted yield by **`+20 ± 8%`** and removed 3 positive charges relative to `SpyTag003` (`R`, `H`, `R121`).
  - **CRITICAL SUBTLETY — `KRYK` C-terminal tail cannot simply be deleted (p. 5–6, L354–366):** Deleting the C-terminal `KRYK` of `SpyTag002` **drastically crashed amidation efficiency** even at pH 2.5, proving `Tyr119`/`Lys120` interactions (`Glu34`/`Asp35`/`Glu85` on Catcher) are structurally required to register the C-terminal half of the Tag!
  - **Dead Negative Control (`LemonTag(PA)`):** **`M115P / D117A`** — `D117A` abolishes covalent bonding while `M115P` breaks non-covalent β-strand docking (`0` assignable peptides pulled down even from whole *E. coli* lysate!).
- **pH Profile, Kinetics, Buffers & DSC Thermodynamics:**
  - Achieves **`> 60%` covalent capture in `< 5 min`** at `pH 2.5–3.0, 0 °C` (`1–10 µM`), AND **is even faster at physiological `pH 7.5`** than `SpyCatcher003/SpyTag002`! Tolerates `4 M` urea and `DDM` detergent; inhibited by high NaCl (`> 137 mM`), `OG`, and abolished by `Fos-Choline 12`; boosted by `5–15%` glycerol/sucrose.
  - **DSC $T_m$ (Fig. 2i–k):**
    - `apo` SpyCatcher003 & `apo` LemonCatcher: **$T_m = 51.2\text{–}56.1^\circ\text{C}$** (pH 2.5–7.5; wider FWHM for LemonCatcher at pH 2.5 = lower unfolding cooperativity).
    - `holo` covalent complex: **$T_m = 98.4^\circ\text{C}$** (`LemonTag:LemonCatcher`, pH 2.5) and **$105.3^\circ\text{C}$** (pH 3.0) — a **`+45 to +50 °C` stabilization jump** that thermodynamically drives the reaction to completion!
- **Distal Dye/Bead Handle (`S49C`) & AF3 Limitation:**
  - **`S49C`** sits on the **opposite backside** from the reactive center (`Lys31`/`Glu77`); conjugating Biotin-HPDP caused **zero loss of reactivity**, though **unmodified `S49C` forms disulfide Catcher dimers** unless kept reduced (`2.5–5 mM TCEP`) prior to conjugation.
  - **AF3 Modeling Caveat (p. 31, L2687–2696):** *"The final AlphaFold model used had the flexible termini of the Tag and Catcher truncated. The isopeptide bond was not recapitulated in the AlphaFold model."* — AF3 models the pre-reaction **Michaelis complex** only (never forms the unprompted side-chain amide bond) and requires trimming disordered tails for crisp interface geometry.
- **FTO Status:** **BLOCKED / EXCLUDED** — Patent `WO2025074091A1` + Oxford Spy patents (`EP2534484`, UK `1706430.4`, `1903479.2`). Use strictly as `+ctl` / `-ctl_dead` (`LemonTag(PA)`).

---

### 1.3 `dnIPB-1` / `dnIPB-2` / `dnIPB-3` — Srisantitham, Markel, Tezcan (*JACS* 2025)
- **Source File:** [10.1021_jacs.5c03319.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1021_jacs.5c03319.txt)
- **Design & Rewiring Strategy:**
  - Extracted **14 inward-facing motif residues within `8 Å` of `Lys742`** from *S. pneumoniae* `RrgA_CTerm` (PDB `2WW8`, `127 aa`, CnaB, `K742–N854–E803`) in 5 β-strand segments; **rewired topology to eliminate the Greek-key motif** (shifting N-terminus to original β3) using RFdiffusion + ProteinMPNN (fixing triad + 14 shell residues; `< 31%` seq id to `RrgA`, TM `0.57–0.65`).
  - Selected top 3 with AF2 **`pLDDT > 93`** and **`RMSD_motif < 0.34 Å`**: `dnIPB-1` (`108 aa`), `dnIPB-2` (`153 aa`, adds N-term α-helix buttressing 4/5 β-strands), `dnIPB-3` (`118 aa`). All 3 expressed solubly at `> 20 mg/L` and were **monomeric by AUC**.
- **Thermodynamics & Crystal Structures (Table 1):**
  - `dnIPB-1` (`K35–N104–E62`, 2.87 Å): `T_m ~ 85 °C`, `[GuHCl]_{1/2} = 3.26 ± 0.05 M`, $\Delta G^\circ = -27.3 \pm 3.5\text{ kJ/mol}$. **Subtlety:** In the 3 monomers/ASU, `Glu62–Asn104` distance is `2.6 Å` in chains A/C but `3.9 Å` in chain B -> catalytic Glu needs local breathing flexibility!
  - `dnIPB-2` (`K53–N148–E89`, 2.40 Å): `T_m > 100 °C`, `[GuHCl]_{1/2} = 3.84 ± 0.05 M`, $\Delta G^\circ = -29.6 \pm 4.0\text{ kJ/mol}$.
  - **`N148A dnIPB-2` knockout:** `T_m ~ 80 °C`, `[GuHCl]_{1/2} = 2.25 ± 0.13 M`, $\Delta G^\circ = -11.1 \pm 1.5\text{ kJ/mol}$ -> the single IPB supplies **`-18.5 kJ/mol`** folding free energy!
- **Exhaustive 13-Residue Ala-Scan (`dnIPB-2`, Table 2) — The Lid-Anchor Law:**
  - **9/13 Ala mutants COMPLETELY ABOLISHED IPB (`+1/+2/-1 Da`, 0% bond):**
    - Core hydrophobic shell (`6` residues): **`T33A`, `L39A`, `F51A`, `F67A`, `L87A`, `I146A`** (disrupt β-sandwich hydrophobic packing).
    - **Solvent-Protective Lid Anchor Triad (`3` strictly conserved residues): `Y96A`, `D55A`, `L62A`** — `Tyr96` phenol forms an H-bond + vdW lock with `Asp55` and `Leu62` that pins down a **15-residue lid loop (`90–105`)** directly over the triad!
  - **4/13 Ala mutants RETAINED IPB (`-15/-16 Da`):** `S92A`, `P93A`, `V99A`, `I104A` — all reside on the `90–105` lid segment, proving the lid loop tolerates surface/sequence mutations **so long as the `Tyr96–Asp55–Leu62` anchor lock stays unbroken!**
- **The `dnIPB-3` High-pLDDT False-Positive Trap (L336–350):**
  - `dnIPB-3` had **AF2 `pLDDT > 93`**, **`RMSD_motif < 0.34 Å`**, and all 14 catalytic shell residues intact, yet was **100% random coil by CD and `0%` IPB**! Root cause: a 28-aa Linker 4 (`α-helix 85–94`) failed to pack tightly against the β-sandwich core in AF2. **Shortening Linker 4 by 8 aa** restored core packing, β-sheet CD, and **quantitative IPB formation**!
  - **Pipeline Rule:** NEVER trust global `pLDDT > 90` alone — explicitly score **inter-sheet/loop packing (`packstat` / `SASA` / hydrophobic contact density)** and run **MD stability** on every candidate!
- **Why Split `dnIPB-1` (`88 aa` Catcher) Gave `0%` While `dnIPB-2` (`128 aa` Catcher) Gave `~15%` in `1.5 M` TMAO:**
  - Split into C-term β-hairpin Tag (`89–111` [23 aa] for `dnIPB-1`; `129–155` [27 aa] for `dnIPB-2`, fused to sfGFP) + Catcher (`1–88` [88 aa] for `dnIPB-1`; `1–128` [128 aa] for `dnIPB-2`), assayed at `15 µM, pH 8, 1.5 M TMAO, 24 h`.
  - **`dnIPB-1` (`88 aa` Catcher) = `0%`:** (1) Its C-term β-hairpin Tag **splays away** from the shortened 4-strand sheet in the crystal structure, and (2) the small `88 aa` Catcher lacks pre-organized receptor folding without the Tag.
  - **`dnIPB-2` (`128 aa` Catcher) = `~15%`** (worked for BOTH β-hairpin AND a shortened single β-strand tag!): Its N-terminal α-helix buttresses the 5-strand sheet, tightly packing the Tag groove and pre-organizing the `apo` Catcher — yet still stalled without `1.5 M` TMAO because it lacked Catcher surface supercharging and evolved Tag-docking contacts.

---

### 1.4 `Isopeptor` + Global AFDB Survey (`CLIPPER`) — Costa, Bateman, Barringer (*Bioinform Adv* & *Protein Sci* 2025)
- **Source Files:** [10.1093_bioadv_vbaf049.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1093_bioadv_vbaf049.txt) & [10.1002_pro.70342.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1002_pro.70342.txt)
- **`Isopeptor` Algorithm & AF2 Bias (v0.0.75, `pip install isopeptor`):**
  - 140 high-resolution PDB templates (`<= 2.5 Å`, 28 clusters at 30% id) + 1,606 eukaryotic negatives. Uses **Jess** 3D template matching (Set III -> `0` RMSD overlap between positives and negatives) + Scikit-learn Logistic Regression on **`(RMSD_template, Biotite_rASA)`** -> **precision `1.00`, recall `0.947`** on unmodeled/bad PDBs, **`94%` recall on AF2 models (`p > 0.65`)**!
  - **CRITICAL AF2 MODELING QUIRK (Fig. S2C–E):** AF2 pushes reactive `Lys Nζ` and `Asn/Asp Cγ` slightly apart to avoid steric clashes and disfavors *cis* pseudo-$\omega$ angles, yet `Isopeptor` still recognizes 94% of true IPDs.
- **Quantitative Physics of Natural IPDs (140 Non-Redundant PDBs + 69,718 AFDB Hits Across 33,049 Proteins / 214.7M):**
  1. **Burial Law:** Mean triad **`rASA < 0.05`**.
  2. **All 69,718 natural IPBs live in β-sandwich folds** (`0` hits in viral BFVD) spanning **26 Pfam families** (12 known, 4 newly verified, **10 brand-new 2025 Pfam families**) across 3 Pfam clans: Adhesin (`CL0204`, CnaA), Transthyretin (`CL0287`, CnaB), and E-set (`CL0159`, CnaA). *(Note: Discussion cites Remaut, Sleutel & Sogues 2025 for a natural intermolecular α-helical hairpin IPB).*
  3. **The "Aromatic Cap" Law (Fig. 2b–d, Fig. S1):**
     - Defined strictly as an aromatic ring centroid **`<= 5.0 Å`** from `Lys Nζ` with the `centroid→Nζ` vector **`< 50°` or `> 130°`** from the ring-plane normal ("above-ring" stacked amino-aromatic interaction, NOT H-bonding!).
     - Prevalence: **`84%` of CnaA**, **`35%` of CnaB**, **`94%` of *cis* Lys–Asn** vs **`24%` of *trans* Lys–Asn**, and **`0%` of Lys–Asp**!
     - **Aromatic residue preference (Fig. S1A):** **Tyrosine (`Tyr`)** dominates within `6 Å` of CnaA IPBs; **Phenylalanine (`Phe`)** dominates in CnaB IPBs!
     - **Isomer preference:** `100%` of Lys–Asp bonds are *trans* (`0%` *cis*); Lys–Asn bonds are `50%` *cis* / `48%` *trans* (`67%` *cis* in CnaB, `73%` *trans* in CnaA).
  4. **Leaving-Group Exit Water/$\text{NH}_3$ Channel (Table S1):** **`54%` of CnaB** and **`59%` of CnaA** high-res crystal structures show a buried water/$\text{NH}_3$ molecule **`< 5 Å`** from the IPB `Oδ` carbonyl oxygen — a conserved exit pocket/channel for the released $\text{NH}_3$ or $\text{H}_2\text{O}$!
  5. **Disulfide Co-occurrence Hazard (Table S4–S5):** `29.7%` of `CLIPPER` (`DUF11`) and `34.9%` of `CLIPPER_2` (`DUF7507`) carry native disulfides (e.g., PDB `9IFR` *A. silvestris* CLIPPER `708–828` has a `C818-T-T-C821` β9-bulge disulfide; `SpaA_2/3/4` and `DUF7933` are also disulfide-rich; `58.2%` in Pseudomonadota, `41.3%` in Actinomycetota). **Hard Stage 0 Filter:** Require **`0` native Cys** (`cys_count == 0`) when mining AFDB orthologs!
  6. **`CLIPPER` (`9IFR`, 121 aa) Biophysical Proof:** `CLIPPER_WT` (`K715–D748–N806`) melted at **`~80 °C`** and **reversibly refolded upon cooling from `95 °C`**, resisting `1 mg/mL` Proteinase K up to `50 °C`; `CLIPPER_K715A` melted at **`~45 °C` (`ΔTm = -35 °C`)** and failed to refold!
- **Top 8 Smallest (`90–125 aa`), Unpatented, Non-Streptococcal, Disulfide-Free Candidate Pfams for Phase 1 (Extracted Directly from Table 1):**

| Rank | Pfam Family (Acc) | Clan / Fold | Representative (Struct Range -> Length) | Triad (`K, cat, N/D`) | Est. Split Catcher Size | FTO & Engineering Rationale |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **1** | **`GramPos_pilinD3`** (`PF16570`) | `CL0287` / **CnaB** | PDB `2X9Z` (`344–433` = **`90 aa`**) | `K349, E405, N428` | **`~74–78 aa`** (`~8.2 kDa`) | **Ultra-compact natural CnaB** (*Bacillus cereus* BcpA D3 & non-Strep Bacillota orthologs); parallel N/C strands -> single-strand linear Tag! |
| **2** | **`SdrD_B`** (`PF17210`) | `CL0287` / **CnaB** | AFDB `A0A7C3F8X4` (`153–250` = **`98 aa`**) | `K159, E218, N248` | **`~80–84 aa`** (`~8.9 kDa`) | **Brand-new 2025 IPD annotation**; completely unpatented, `< 100 aa` compact CnaB, low disulfide prevalence, single-strand linear Tag! |
| **3** | **`DUF7507` (`CLIPPER_2`)** (`PF24346`) | `CL0159` / **CnaA** | AFDB `A0A2I2KYV6` (`65–176` = **`112 aa`**, 7 β-strands) | `K72, D112, N152` | **`~84–90 aa`** (`~9.3 kDa`) | **Brand-new 2025 Pfam**, Gram-neg & **archaeal** (zero Strep FTO, minimal human immunogenicity!). Filter to the `65.1%` Cys-free members; compact 7-strand CnaA! |
| **4** | **`Cna_B` (non-Strep)** (`PF05738`) | `CL0287` / **CnaB** | PDB `1D2O` (`625–721` = **`97 aa`**) + AFDB `< 25%` id to FbaB | `K633, E694, N717` | **`~80–84 aa`** (`~8.9 kDa`) | Ultra-compact `95–102 aa` *S. aureus*/Bacillota/environmental CnaB domains; **MUST enforce `< 30%` global & `< 35%` local seq id to Spy/Sdy/FbaB!** |
| **5** | **`DUF5979`** (`PF19407`) | `CL0287` / **CnaB** | PDB `4BUG` (`603–718` = **`116 aa`**) | `K610, E680, N715` | **`~95–100 aa`** (`~10.5 kDa`) | Structurally resolved non-Strep CnaB (`4BUG`, *Actinomyces* / diverse bacteria); trim terminal loops to ~`85–95 aa`. |
| **6** | **`DUF11` (`CLIPPER`)** (`PF01345`) | `CL0159` / **CnaA** | PDB `9IFR` (`708–828` = **`121 aa`**) + archaeal *Methanothermobacter* orthologs | `K715, D748, N806` | **`~92–100 aa`** (`~10.2 kDa`) | Most widespread IPD across Gram-neg & **thermophilic archaea**; `70.3%` are Cys-free! High intrinsic thermostability (`WT ~80 °C`, reversible refolding!). |
| **7** | **`SpaA_3` / `SpaA_4`** (`PF20674`/`PF24514`) | `CL0287` / **CnaB** | `A0A514BTT6` (`122 aa`) / `A0A4R4IAB0` (`122 aa`) | `K298, E353, N409` | **`~96–104 aa`** | Newly characterized CnaB families; mine Cys-free `100–115 aa` sub-variants for high-solubility workhorse Tier 1 backups. |
| **8** | **`DUF7601` / `DUF7927`** (`PF24547`/`PF25549`) | `CL0287` CnaB / `CL0159` CnaA | `B8QYD3` (`125 aa`) / `A0A6G8FG97` (`124 aa`) | `K190, E263, N305` / `K125, D161, N225` | **`~95–105 aa`** | Completely unpatented 2025 Pfams (`< 20%` identity to any commercial Tag/Catcher); strong diversity pool for orthogonal pairs! |

---

### 1.5 `DogTag` / `DogCatcher` — Keeble, Yadav, Ferla, Howarth (*Cell Chem Biol* 2022)
- **Source File:** [10.1016_j.chembiol.2021.07.005.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1016_j.chembiol.2021.07.005.txt)
- **Exact Engineering Trajectory (`250×` Rate Acceleration + Millimolar Solubility):**
  - Parent: *S. pneumoniae* `RrgA` D4 (`734–861`, PDB `2WW8`, `K742–E803–N854`). Split into `R2Catcher` (`734–838`, `104 aa`) + `R2Tag` (`839–860`, β-hairpin, `23 aa`).
  - **Baseline (`R2Tag/R2Catcher`):** $k_2 = 3 \pm 0.1\text{ M}^{-1}\text{s}^{-1}$ (PBS pH 7.4, 25 °C); yield `4 mg/L`; **precipitated at `0.6 mM` (`pI = 6.6`)**.
  - **Stage 1 — `R2Tag -> DogTag` (`10×` jump to $30 \pm 2\text{ M}^{-1}\text{s}^{-1}$):** `DIPATYEFTDGKHYITNEPIPPK` via 3 rational mutations: **`G842T`** (rigid β-sheet Thr), **`N847D`** (intra-hairpin salt bridge to `K849`), **`D848G`** (tight β-turn Gly).
  - **Stage 2 — The 7-Mutation `R2Catcher -> R2CatcherB` Solubility Blueprint (`0.6 mM` -> `> 2.0 mM`!):**
    - **Critical Negative Lesson:** Removing surface acidic residues (`D737S`, `D838G` from SnoopLigase PROSS) made `R2Catcher` **severely insoluble at neutral pH** because its `pI = 6.6` sat right at physiological pH (compare SpyCatcher family `pI = 4.5–4.9`).
    - **4 Acidic Supercharging Mutations:** **`N744D`, `N780D`, `K792T`, `N825D`** (`Δcharge = -4`, driving `pI` into the `~4.8–5.2` safe zone!).
    - **1 β-Turn Rigidifying Proline:** **`A808P`** (reduces unfolded entropy).
    - **2 Rosetta Stability Mutations (preserving negative charge):** **`D737E`, `N746T`**.
    - Result: `R2CatcherB` concentrated to **`> 2.0 mM`** with zero aggregation and enabled functional M13 phage display.
  - **Stage 3 — Phage Display (`R2CatcherB -> DogCatcher`, `25×` jump to $760 \pm 20\text{ M}^{-1}\text{s}^{-1}$, `98%` conversion, `1.8 mM` soluble, `6–8 mg/L`):** 3 **distal** mutations (**`F802I`, `A820S`, `Q822R`**) — confirming that kinetic optimization often comes from subtle core/allosteric packing away from the direct Tag interface.
- **Quantitative Internal-Loop Collapse of `SpyTag003` vs. `DogTag`:**
  - **`HaloTag7` (`D139–E140`):** `SpyTag003` insertion gave **ZERO soluble expression**; `DogTag` expressed solubly and reached **`98%` covalent ligation** at terminal-like rate.
  - **`sfGFP` Loop A (`G4S` flanks):** `SpyTag003/SpyCatcher003` collapsed **`6,000-fold`** from $5.5 \times 10^5$ (terminal) to **`87 ± 8 M⁻¹s⁻¹`**, whereas `DogTag/DogCatcher` reacted at **`1,000 ± 80 M⁻¹s⁻¹`** (**`11.5×` faster** than SpyTag003!).
  - **`Gre2p` enzyme Loop B:** `DogTag/DogCatcher` = **`850 ± 12 M⁻¹s⁻¹`** vs `SpyTag003/SpyCatcher003` = **`156 ± 14 M⁻¹s⁻¹`** (**`5.4×` faster**), retaining enzyme activity within `2×` of WT.
  - **Live-cell TRPC5 extracellular loop (`Y460–N461`):** `5 µM` `Cys-DogCatcher–AF647` (N-term unique Cys + `1 mM TCEP` + `3×` Alexa Fluor 647-maleimide) labeled cells specifically in **`1–10 min`** without altering agonist-evoked $\text{Ca}^{2+}$ flux!
- **CRITICAL pH LAW (Lys–Asn vs. Lys–Asp):**
  - **Lys–Asn (`DogTag`, `SnoopTag`):** Poor at pH 4–5 -> rises sharply to **high plateau across `pH 7.0–9.0`**!
  - **Lys–Asp (`SpyTag003`):** Peaks at `pH 5.0–7.0` -> **drops sharply at `pH 9.0`**!
  - **Implication for `peptide_tag`:** Natural `Lys–Asn` Pfam scaffolds (`GramPos_pilinD3`, `SdrD_B`, `CLIPPER`/`CLIPPER_2`) are **ideally matched to `pH 7.0–7.5` (and even pH 8.0 Tris/PBS antibody/enzyme buffers)** without high-pH falloff!
- **Cross-Reactivity / FTO Warning:** `DogCatcher` reacted to completion with `SnoopCatcher` (shared `RrgA D4` parent), and `DogTag/DogCatcher` is Oxford-patented (`RrgA D4`). Use strictly as `+ctl` benchmark.

---

### 1.6 `SpyCatcher ΔN1ΔC2` Minimal Crystal Structure — Li, Fierer, Rapoport, Howarth (*JMB* 2014)
- **Source File:** [10.1016_j.jmb.2013.10.021.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/snowball_all_years/fulltext/10.1016_j.jmb.2013.10.021.txt)
- **Crystal Structures (`4MLI`, 2.1 Å; `4MLS` `ΔN1`, 2.0 Å, `0.88 Å` all-atom RMSD) & Extreme Solubility:**
  - `SpyTag/SpyCatcher` complex concentrated to **`> 110 mg/mL (~7 mM)`** in Tris/NaCl pH 8.0!
- **The Open-Edge Minimal Core Law (`84 aa` Core = Residues `21–104`):**
  - In intact `CnaB2` (`2X5P`), SpyTag is sandwiched between β-strand 0 (N-term `1–6`) and β-strand 1 (`25–32`), and C-term residues form β-strand 8 + 3 overlapping residues (`AHI`).
  - **In the split complex, BOTH N-term `1–23` (β-strand 0!) AND C-term `105–116` (β-strand 8!) are completely disordered!** Deleting both (`ΔN1ΔC2`, `-32 aa`, leaving **84 aa**) caused **`-0.2%` change at 1 min (`p = 0.88`, NS)** and only `-10.4%` at 10 min!
  - **Why Deleting β-Strand 0 Accelerates Capture:** Sandwiched β-grooves (`isopeptag/pilin-C`) suffer severe steric threading penalties; deleting the flanking N-terminal cap strand creates a **1-sided open β-edge cleft** (`β1` exposed) for rapid peptide docking!
  - **Exact 10-aa Contact Footprint (`AHIVMVDAYK|PTK`):** `Ile3` & `Met5` plug into the Catcher hydrophobic pocket (`Phe29/75/92`, `Ile27/90`, `Met44`); parallel H-bonds to `β1` (`25–32`); **`Glu34`** (engineered from WT `Ile34`!) makes a `2.7 Å` H-bond to **backbone NH of `Tyr9`**; `Tyr9-OH` H-bonds to `Asp35`/water/`Lys37`; `Lys10` salt-bridges to `Glu85` + main-chain `Gly83`. `PTK` is dispensable.

---

### 1.7 `SpyLock` 81-Site Cysteine Scan & MD — Hentrich, Ylera (*Nat Commun* 2024)
- **Source File:** [10.1038_s41467-024-50296-y.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1038_s41467-024-50296-y.txt)
- **81-Position Cys Scan (`Asp22–Asp103` of `SpyCatcher003`, excluding `S49C`, yields `3.2–17.1 mg/L`, median `6.9 mg/L`):**
  - Only `K31C` and `E77C` killed unmodified reactivity; `L39C`, `W57C`, `P81C`, `Y84C` strongly slowed kinetics.
  - **8 Dye-Conjugation "Death Traps" (killed by DTNB or HPDP-biotin conjugation):**
    - **6 Steric Pocket Traps:** `I27C`, `F29C`, `M44C`, `F75C`, `Y84C`, `F92C`.
    - **2 Allosteric Distal Traps (`A42C`, `S59C`):** Even though **`Ser59` is on the OPPOSITE distal face**, conjugating a 12-atom linker at `S59C` dropped `apo` $T_m$ by **`-14 °C`** (`A42C`: **`-9 °C`**), threaded through a backside surface pore (`59–63`), and destabilized the `Lys31–Asp7` Cα distance in 100 ns MD, killing Tag binding in BLI!
  - **Disulfide Homodimerization Trap (Fig. 3D):** Unmodified `N-term Cys-SpyCatcher003` dimerized quantitatively in `PBS + 0.5 mM NiCl2` (24 h) both `apo` and `holo`! `S59C` also dimerized quantitatively in `apo` (completely killing Tag reactivity!).
  - **Safe 1:1 Fluorophore Handle Rule:** NEVER place the unique labeling Cys on an **inward-pointing β-strand sidechain** or adjacent to a **surface pore** (`S59C`-like)! Place it strictly on an **outward-pointing, solvent-exposed backside β-turn (`S49C`-like, > 15 Å from active site, `rASA > 0.50`, pointing radially away from the core)** OR on a short distal backside/N-term spacer, and **always label immediately after `1–2 mM` TCEP reduction** to guarantee 1:1 monomer stoichiometry!

---

### 1.8 Orthogonal Cavity Packing, Classic Snowball Failure Modes (`Proschel2017`, `Kwon2017`, `Keeble2017`, `Tan2016`), and `Cpe0147` Ester Controls
- **Orthogonal Pocket Packing (`10.1039/c7sc02686b`, Liu/Lai/Zhang, *Chem Sci* 2017):** Mutating `SpyTag I3W` (`+535 REU` steric clash with WT Catcher) + Catcher cavity **`F77V/F94A`** (`-36.1 REU` rescued) achieved `5.5–9.1×` orthogonality and **inverted temperature dependence** (faster at `4 °C` than `37 °C`), confirming that **Rosetta hydrophobic pocket packing (`packstat ~ 0.76` vs `0.68`)** directly governs kinetic coupling!
- **`Kwon2017` (`FctB-iso` Steric-Steering `V26F` Law):** Transplanting the catalytic triad alone into an Ig-like scaffold yielded **`0%` IPB** until a single bulky hydrophobic cavity-filler (**`V26F`**) sterically pushed the reactive `Lys` side chain into near-attack geometry — the exact mechanistic complement to `Isopeptor`'s `94%` aromatic cap rule and `split-DIPS` `K+2` `Phe/Trp` rule!
- **`Proschel2017` (`3KPT`/`3PHS` Empirical Split Failures):** Splitting `3kptN` and `3phs` yielded **completely insoluble** Catchers; `3kptC` reacted slowly (and its `mCherry` fusion degraded, rescued only by `SUMO`). **Hard Ban:** Immediately drop `3kptN` and `3phs` from all candidate lists!
- **Pilin N1 / Oligomer-Dependent IPB Trap (`GBS80`, `BP-2b`, `SpaD`, `RrgB`, `FimP`, `SspB 1061–1413`):** Native pilin N1 domains resist autocatalytic IPB formation as isolated monomers (requiring pilus polymerization/trans-assembly) and undergo rapid proteolysis -> **Hard Ban** on pilin N1 / oligomer-dependent domains in Stage 0!
- **`Keeble2017` Cloning-Scar Self-Ligation Trap (`GAMVDT -> GAMVTT`):** Fast Catchers spontaneously **self-react / covalently homodimerize** onto tag-like cloning scars containing `Asp/Asn` (`GAMVDT` after TEV cleavage -> fixed by `GAMVTT`)!
- **`SdyTag/SdyCatcher` (`10.1371/journal.pone.0165074`, `Tan2016`):** `63%` identity to *S. pyogenes* CnaB2 (`68%` in Catcher) -> **FTO RED FLAG** + poor yield (`~1 mg/L` Catcher). **HOWEVER, key positive engineering lesson:** C-terminal overlap truncation **`SdyCatcher ΔC6` jumped reconstitution yield from `26% -> 73%` (`2.8×`)** by removing self-competing donor-strand residues (matching `SpyCatcher ΔN1ΔC2`, `84 aa`, `> 110 mg/mL`, `-10.4%` at 10 min)!
- **`Cpe0147` Ester Bond (`10.1038/s41467-021-25425-6` & `10.1002/pro.70238`):** Thr–Gln ester requires **two structural $\text{Ca}^{2+}$ ions**, hydrolyzes at **basic pH or low $\text{Ca}^{2+}$ (EDTA-labile!)**, and `Thr -> Ser` triggers spontaneous hydrolysis. **VERDICT: DOA for physiological universal labeling.** Lock Phase 1 strictly to **spontaneous isopeptide bonds (`Lys–Asn` & `Lys–Asp`)**!

---

## Section 2. Unified Root-Cause Theory: Fast RT Spontaneous Isopeptide Capture vs. RT Stall

### 2.1 Why Passing AF2 Static Geometry (`d < 4.2 Å, SASA = 0.0 Å²`) STILL Stalled at RT in `split-DIPS` & `dnIPB`
Both Milles & Baker (`split-DIPS`) and Tezcan (`dnIPB-1/2/3`) proved that **AF2 static structure accuracy (`pTM > 0.8`, `pLDDT > 93`, `RMSD < 0.34–1.5 Å`, `d < 4.2 Å`, `SASA = 0.0 Å²`) is NECESSARY but COMPLETELY INSUFFICIENT for fast room-temperature intermolecular isopeptide ligation**:
1. **`split-DIPS` bound tightly at RT on SEC yet needed `60 °C` or `1 month` to form the covalent bond** — meaning the bottleneck was **chemical activation energy ($\Delta G^\ddagger_{\text{chem}}$)**, NOT binding ($K_d$)! Static AF2 models cannot detect:
   - **Dynamic micro-cavity water intrusion:** Even `1–2` transient water molecules entering the catalytic triad during ns-scale thermal breathing pin `Lys` as protonated $-\text{NH}_3^+$ ($pK_a \sim 10.0$) and `Glu/Asp` as deprotonated $-\text{COO}^-$ ($pK_a \sim 4.4$), destroying the **inverse protonation state** (`Lys-NH2` + `Glu/Asp-COOH`) required for nucleophilic attack!
   - **Missing induced-fit lid/cap closure:** In `split-DIPS`, moving `Phe/Trp` off the Catcher (to stop homodimerization) left an unsealed cavity edge unless the `K+2` aromatic cap was explicitly engineered onto the **Tag**; in `dnIPB-2`, breaking a single lid-anchor residue (`Y96A`, `D55A`, or `L62A`) abolished IPB despite an intact β-sandwich!
   - **Over-stabilized `apo` / rigidified Michaelis ground state (lack of thermodynamic driving force & local compliance):** `DIP001` did not melt up to `95 °C` and intact DIPS Ala-knockouts remained fully folded; conversely, `SpyCatcher003` and `LemonCatcher` sit in a **marginally stable `apo` state ($T_m = 51\text{–}56^\circ\text{C}$)** that undergoes a massive **`+45–50 °C` (`ΔΔG ≈ -18 to -25 kJ/mol`) folding/locking stabilization** upon Tag docking and covalent closure, while maintaining subtle catalytic `Glu` breathing flexibility (`2.6–3.9 Å` in `dnIPB-1` crystal monomers).
   - **Unvalidated leaving-group ($\text{NH}_3/\text{H}_2\text{O}$) exit pocket:** `54–59%` of natural IPDs have a dedicated buried solvent/$\text{NH}_3$ pocket `< 5 Å` from `Asn/Asp Oδ`; over-packed *de novo* cores trap the tetrahedral intermediate or block leaving-group departure until `60 °C` thermal fluctuations open an exit!

### 2.2 The 5 Mandatory Mechanistic Ingredients for Fast RT Capture + High Monomeric Solubility

| Ingredient | Exact Quantitative Physical Rule | Literature Proof | Failure Prevented |
| :--- | :--- | :--- | :--- |
| **(a) Pre-Organized `apo` Cleft WITHOUT Hydrophobic Rim Aggregation** | Open 1-sided β-edge cleft (delete flanking β0/β8 cap strands); **`0` exposed `Phe/Trp/Tyr` clusters** on the `apo` Catcher rim (`SAP_rim < 1.0`); pass `apo 2× homodimer` domain-swap gate (**`ipTM < 0.25, ipSAE < 0.30`**); place the hydrophobic plug (`Ile/Val/Met`) and **`K+2` / active-site sealing `Phe/Trp/Val` on the TAG**! | `split-DIPS` (`76%` Catcher aggregation/homodimer from Catcher `Phe/Trp`; Tag `Phe/Trp` accelerated rate safely); `SpyCatcher ΔN1ΔC2` (deleting β0 exposed 1-sided β1 cleft); `dnIPB-2` vs `dnIPB-1` (helix-buttressed pre-organization). | Eliminates the `76%` `DIPcatcher` oligomer/insolubility catastrophe AND `dnIPB-1` `0%` splayed-tag collapse! |
| **(b) Acidic Catcher Supercharging vs. Hydrophilic Near-Neutral Tag** | Engineer Catcher surface to **`pI = 4.4–5.4`** (`net charge -4 to -10` at pH 7.4) via `Asn/Gln -> Asp/Glu` & `Lys -> Thr` surface mutations (never remove existing Asp/Glu!) + rigidifying turn Prolines (`A808P`-style). Keep Tag hydrophilic, near-neutral (`net charge -1 to +2`), **`0` `KRYK`-like dibasic furin/trypsin clipping motifs**, and **`0` cryptic `N-X-S/T` N-glycan sequons**! | `DogCatcher` 7-mut playbook (`pI 6.6 -> ~4.8`, `0.6 mM -> > 2.0 mM`); `SpyCatcher` (`pI 4.5–4.9`, `> 7 mM`); `LemonTag` (`R121P` removes dibasic `RYK` charge clash while preserving `Y`/`K` register H-bonds). | Prevents `R2Catcher` precipitation, boosts soluble *E. coli* yield to `> 20–50 mg/L`, prevents mammalian protease clipping & aberrant glycosylation! |
| **(c) Induced-Fit Catalytic Cage + Dynamic Lid / Aromatic Cap (`<= 5 Å`)** | Upon Tag docking ONLY: (i) triad **`rASA < 0.05`**, (ii) **`<= 0.2` mean waters within `4.0 Å` of `Lys Nζ`** over 50 ns MD (while retaining a single H-bonded exit pocket `< 5 Å` from `Asn/Asp Oδ`), (iii) **`Lys Nζ – Asn/Asp Cγ <= 3.8 Å`** & **`cat-Glu/Asp Oε/Oδ – Asn/Asp Oδ/Nδ <= 3.5 Å`** for **`>= 60%` of MD frames**, (iv) **Aromatic Cap (`Phe/Tyr/Trp` centroid `<= 5.0 Å` from `Lys Nζ`, angle `< 50°` or `> 130°` to ring normal)** for `Lys–Asn` scaffolds + intact **`Tyr–Asp–Leu`-class lid anchor** + hydrophobic `R32V`-class shielding residue next to `Lys`! | `Isopeptor` global survey (`94%` *cis* `Lys–Asn` aromatic cap `<= 5 Å`, `rASA < 0.05`, `54–59%` `Oδ` exit pocket); `dnIPB-2` Ala-scan (`Y96/D55/L62` lid triad = `100%` essential); `LemonCatcher` (`R32V` packs against Tag `V114/V116`, dropping `Lys31` $pK_a$ even at pH 2.5!). | Eliminates `split-DIPS` RT stall; triggers inverse protonation (`Lys-NH2` + `Glu/Asp-COOH`) at `20–37 °C, pH 7.0–7.4, 0 M TMAO`! |
| **(d) Minimal Viable Cooperative Core (`75–95 aa` CnaB vs `90–105 aa` CnaA)** | **Do NOT shrink below cooperative folding floor!** Keep `apo` Catcher in the **`T_m = 50–65 °C`** Goldilocks window (stable enough to be monomeric & pre-organized; flexible enough to gain **`+30–45 °C` upon Tag locking!**): **`75–90 aa` (`~8.3–9.8 kDa`)** for CnaB single-strand linear Tag (`<= 14–16 aa`); **`90–105 aa` (`~9.8–11.5 kDa`)** for CnaA/β-hairpin (`15–20 aa` Tag, mandatory for fast internal-loop capture without `6,000×` `SpyTag003` penalty!). Avoid `dnIPB-3`-like unpacked long linkers. | `SpyCatcher ΔN1ΔC2` (`84 aa` = empirical CnaB minimal floor!); `GramPos_pilinD3` (`90 aa` intact -> `75 aa` Catcher); `SdrD_B` (`98 aa` -> `82 aa` Catcher); `dnIPB-1` (`88 aa` Catcher failed when 4-strand sheet splayed); `LemonCatcher` (`apo 51–56 °C -> holo 98–105 °C`); `DogTag` (`11.5×` faster than `SpyTag003` in loops). | Balances maximum miniaturization (`<< 9.5–12.3 kDa` SpyCatcher) with `Solubility & Expression > Size` priority and loop-friendly universality! |
| **(e) Safe 1:1 Backside Dye-Handle (`S49C`-like) + 0-Cys Genetic Fusions + Scar Hygiene** | **Zero native Cys** in scaffold; **genetic `GFP/mCherry–Catcher` constructs MUST stay strictly `0-Cys`**! For dedicated **small-molecule dye-labeling variants ONLY**, engineer ONE unique Cys on an **outward-pointing, solvent-exposed backside β-turn** (`>= 15 Å` from catalytic triad, `rASA > 0.50`, pointing away from any inter-sheet pore, `ΔΔG_Cys < +0.5 REU`, `0` shift in `Lys–Asx` Cα distance in MD; keep reduced in `1–2 mM TCEP` until 1:1 maleimide capping). Ban `Asp/Asn` tag-like motifs in all cloning scars & linkers (`GAMVDT -> GAMVTT` rule). Validate **single universal backside/radial exit** clash-free across N-term, C-term, and internal-loop Tag fusions! | `Vester2022` & `LemonCatcher` (`S49C` forms oxidizing dimers if uncapped -> `C49S` required for phage/genetic display); `SpyLock` (`S59C` distal pore trap = `-14 °C` $T_m$ drop & dead dimer); `Keeble2017` (`GAMVDT` cloning-scar self-ligation); `DogCatcher` (`Cys-DogCatcher–AF647` clean 1:1 cell labeling). | Eliminates disulfide dimerization in genetic GFP fusions, avoids `S59C` allosteric killing, prevents cloning-scar Catcher–Catcher self-crosslinking, and guarantees ONE universal Catcher for all Tag placements! |

---

## Section 3. Concrete Phase 1 Pipeline Spec (Calibration Controls, Tools & Hard Gates for `Coder`)

All sustained compute MUST run on **`work`** (`<DATA_ROOT>/peptide_tag/`), **`cloud`** (4× RTX 4090), or **Colab** (`G4`/`A100` only; NEVER `<WORKSTATION>`/`Mac`).

### 3.1 Mandatory Positive & Negative Calibration Control Panel (Run BEFORE Any Production Design!)
Every scoring script (Rosetta/tmol, Boltz-2/AF3, OpenMM MD water-exclusion) MUST first separate these **6 ground-truth controls** with zero overlap before ranking *de novo*/redesigned candidates:

| Control ID | Role | Pair (`Catcher` / `Tag`) | Chemistry / Fold | Ground-Truth Wet-Lab Phenotype | Expected Pipeline Signal |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`+ctl_spy`** | Fast linear gold standard | `SpyCatcher003` (`ΔN1ΔC2` & full) / `SpyTag003` | `Lys–Asp`, CnaB | $5.5 \times 10^5\text{ M}^{-1}\text{s}^{-1}$ (term), `pI 4.6`, `> 7 mM` soluble | High `holo ipTM/ipSAE`, `apo` monomer, `< 0.2` MD waters at `K31`, `d(K–D) <= 3.8 Å` |
| **`+ctl_lemon`** | Acid- & RT-superfast | `LemonCatcher` (`R32V/T56A/S59T/V94I/N95T`, `S49C`) / `LemonTag` (`VPTIVMVDAYKPYK`) | `Lys–Asp`, CnaB | Faster than `SC003/ST002` at pH 7.5; `> 60%` in `< 5 min` at pH 2.5, 0 °C; `apo Tm 54 °C -> holo 105 °C` | Tightest `R32V–V114/V116` hydrophobic seal; **`~0.0` MD waters at `K31`** |
| **`+ctl_dog`** | Loop-friendly `Lys–Asn` | `DogCatcher` (`104 aa`, `pI ~4.9`) / `DogTag` (`DIPATYEFTDGKHYITNEPIPPK`) | `Lys–Asn`, CnaB β-hairpin | $760\text{–}1,000\text{ M}^{-1}\text{s}^{-1}$ (term & loops!), `1.8 mM` soluble, `98%` yield, pH 7–9 | High `holo` loop-docked `ipTM`, clean aromatic cap (`<= 5 Å`), dry MD cage |
| **`-ctl_dead`** | Null binding + null catalysis | `LemonCatcher` / `LemonTag(PA)` (`M115P/D117A`) + `SpyTag003 D117A` | Dead control | `0%` capture in *E. coli* lysate | Fails `holo ipSAE` (`M115P`) & fails triad chemistry (`D117A`) |
| **`-ctl_rt_stall_sdip`** | **CRITICAL RT-stall control!** | `sDIP01` / `sDIP02` / `sDIP03` (Milles & Baker 2026) | `Lys–Asn`, *de novo* | Binds on SEC at RT, **~0% covalent at 1 h RT** (`60 °C` needed); Catcher oligomer risk | Passes static AF2 `d < 4.2 Å`, **FAILS** MD water-exclusion / lid-closure / `apo` homodimer or `ΔG_fold` drive! |
| **`-ctl_rt_stall_dnipb`** | **CRITICAL Split-collapse control!** | Split `dnIPB-1` (`88 aa` Catcher) & `dnIPB-2` (`128 aa` Catcher) | `Lys–Asn`, RFDiffusion | `dnIPB-1`: `0%` even in `1.5 M` TMAO; `dnIPB-2`: `~15%` in `1.5 M` TMAO | `dnIPB-1`: splayed Tag / low `holo ipTM` + wet MD cage; `dnIPB-2`: marginal MD catalytic residence time (`< 30%`) |

> **Neon Dry-Test Gate:** Stage 3 MD + geometric scoring is **INVALID** if it cannot numerically separate `{+ctl_spy, +ctl_lemon, +ctl_dog}` from `{-ctl_rt_stall_sdip, -ctl_rt_stall_dnipb}`!

---

### 3.2 Stage-by-Stage Phase 1 Pipeline Architecture

#### **Stage 0 — FTO-Clean Structural Mining (`work`, CPU, ~1–2 h)**
- **Inputs:** Zenodo dataset from Costa et al. 2025 (`doi:10.5281/zenodo.15024938`, 69,718 AFDB IPDs) + PDB 140 IPDs (`FranceCosta/Isopeptor_development`) + `Isopeptor` (`pip install isopeptor`).
- **Target Pfam Shortlist (Zero Streptococcal FTO):** Mine **ALL Cys-free (`cys == 0`)** single-domain entries (`75–125 aa`) from:
  1. **Ultra-Compact CnaB (`75–102 aa` intact -> `65–86 aa` Catcher, single-strand linear Tag `12–16 aa`):** `GramPos_pilinD3` (`PF16570`), `SdrD_B` (`PF17210`), non-Strep `Cna_B` (`PF05738`), `DUF5979` (`PF19407`), `SpaA_3/4` (`PF20674`/`PF24514`), `DUF7601` (`PF24547`).
  2. **Loop-Friendly Compact CnaA (`95–122 aa` intact -> `80–102 aa` Catcher, β-hairpin or compact `14–20 aa` Tag):** `DUF7507 / CLIPPER_2` (`PF24346`, Gram-neg/archaeal!), `DUF11 / CLIPPER` (`PF01345`, Gram-neg/archaeal!), `DUF7927` (`PF25549`).
- **Hard Stage 0 Filters:**
  1. `Isopeptor probability >= 0.75`, triad `rASA < 0.05`, AF2 triad `pLDDT >= 90`.
  2. **`cys_count == 0`** (eliminates `CLIPPER`/`SpaA` disulfide traps) and **`0` `N-X-[S/T]` (X != P)** cryptic N-glycan sequons.
  3. **Empirical DOA Domain Ban:** **Hard-ban** `3kptN` and `3phs` (`Proschel2017` insoluble splits), **hard-ban ALL pilin N1 / oligomer-dependent IPB domains** (`GBS80`, `BP-2b`, `SpaD`, `RrgB`, `FimP`, `SspB 1061–1413` — resist monomer IPB formation & suffer proteolysis), and ban $\text{Ca}^{2+}$-dependent ester (`TQ`) domains (`Cpe0147`).
  4. **FTO Sequence & Structural Firewall:** `< 30%` global sequence identity (`mmseqs2`/`biopython`) AND `< 35%` local sliding-window (15-aa) identity to **ALL patented/published Tag/Catcher scaffolds** (`SpyTag/Catcher 001–003`, `LemonTag/Catcher`, `SnoopTag/Catcher`, `DogTag/Catcher`, `SdyTag/Catcher`, `Jo/In`, `Spy0128/isopeptag`, `Cpe0147`, `DIPS/sDIPS`). Exclude genus *Streptococcus* entirely for parent scaffolds!
  5. **Aromatic Cap, Steric-Steering (`V26F`-class) & Exit Pocket Verification:** For `Lys–Asn` hits, verify aromatic cap (`Phe/Tyr/Trp` centroid `<= 5.0 Å` from `Lys Nζ`, angle `< 50°` or `> 130°` to ring normal), hydrophobic cavity-filler behind `Lys Cβ–Cε` (`Kwon2017 V26F` steric-steering rule — triad alone without cavity buttress = `0%` bond!), AND intact lid loop over the triad.
  6. **Automated Topological Splitting & Overlap Trimming (`ΔN1ΔC2` / `ΔC6` Law):**
     - **CnaB:** Excise N-term (`Lys`-carrying) or C-term (`Asn/Asp`-carrying) β-strand (`12–16 aa`), AND **trim BOTH disordered/flanking cap β-strands (`β0`/`β8`) AND any Catcher overlap tail residues (`Δoverlap`)** (`SpyCatcher ΔN1ΔC2` `84 aa` & `SdyCatcher ΔC6` `26% -> 73%` yield jump!) to prevent donor-strand self-competition! Keep Tag hydrophobic plug + `K+2` aromatic cap ON THE TAG!
     - **CnaA (`CLIPPER`/`CLIPPER_2`):** Excise C-term `β8–β9` edge hairpin (`16–20 aa`) OR single terminal strand (`13–16 aa`); test both N/C and internal-loop docking geometry.
- **Output:** Top **20–30 diverse FTO-clean split parent scaffolds** (spanning ≥ 6 Pfam families, archaeal + Gram-neg + non-Strep Gram-pos).

#### **Stage 1 — Solubility-First Multi-State Sequence Redesign (`cloud` 4× RTX 4090 / `work`)**
- **Tools:** **`SolubleMPNN`** + **`LigandMPNN`** (multi-state tied optimization of `apo` Catcher + `holo` Tag:Catcher, weighting `apo` solubility `0.5` and `holo` interface `0.5`) + **Rosetta / `tmol`** relaxation with explicit isopeptide harmonic constraints (`iso.cst`: `Lys NZ – Asn/Asp CG` `1.33 Å` [covalent state] vs `3.1 ± 0.3 Å` [Michaelis pre-reaction state], `cat-Glu/Asp OE/OD – Asn/Asp OD` `2.8 ± 0.3 Å`, aromatic cap preserved).
- **Mandatory Sequence Constraints (Baked Into Design Script):**
  1. **Freeze** catalytic triad (`Lys`, `Asn/Asp`, `Glu/Asp`), conserved lid-anchor triad (`Tyr–Asp–Leu` equivalent), and aromatic cap (preferring cap on Tag or buried core side, NEVER exposed on `apo` Catcher rim!).
  2. **Acidic Catcher Supercharging (`DogCatcher` Law):** Bias Catcher surface (`rASA > 0.30`) toward `Asp/Glu/Thr/Ser` to enforce **`pI = 4.4–5.4`** and **`net charge -4 to -10` at pH 7.4**; ban adding `Phe/Trp/Tyr/Ile/Val/Leu` to `apo`-exposed cleft rim (`SAP_rim` penalty); insert turn Prolines where φ/ψ matches `(-60°, +140° / -30°)`.
  3. **Hydrophilic Clean Tag (`12–20 aa`):** Net charge `-1 to +2`, **`0` dibasic (`KK/KR/RK/RR`) protease motifs**, **`0` `N-X-S/T` sequons**, **`GRAVY <= +0.3`**; retain `2–3` inward-pointing hydrophobic anchor plugs (`Ile/Val/Met/Phe/Trp` facing core) + `1–2` polar/electrostatic C-term register anchors (`Tyr/Glu/Asp/Lys` `Glu34`-style backbone H-bond!).
  4. **Cloning-Scar & Linker Self-Ligation Hygiene (`Keeble2017` `GAMVDT -> GAMVTT` Rule) + Strict 0-Cys Genetic Fusions (`Vester2022`):**
     - **Hard Sequence Gate:** ZERO `Asp`/`Asn` embedded in hydrophobic β-strand-like motifs (`[IVLMF]-X-[DN]` or `GAMVDT`-like TEV/cloning scars) in any Catcher N/C terminus, His-tag spacer, or `(GGS)3` cargo linker! Use strictly neutral `GS`/`GGS`/`GAMVTT`-style scars to eliminate Catcher–Catcher self-crosslinking!
     - **Two Clean Deliverable Formats per Lead Catcher:** (i) **`0-Cys` genetic fusion format** (for `Catcher–(GGS)3–GFP/mCherry` — prevents oxidizing disulfide dimers per `Vester2022`), and (ii) **1-Cys dye-labeling format** (post-Stage 2 scan of outward-pointing backside β-turns `>= 15 Å` from triad, `rASA > 0.50`, zero pore adjacency, `ΔΔG_Cys < +0.5 REU` — `S49C` analog, verified reduced/monomeric before 1:1 maleimide dye coupling!).
- **Output:** `~50–100` redesigned sequences per parent (`1,500–2,500` total) -> fast Rosetta/tmol `packstat >= 0.65`, `ddG_interface <= -25 REU`, `pI 4.4–5.4`, `0` buried unsatisfied polar atoms at interface -> top `300` advance to Stage 2.

#### **Stage 2 — Multi-State Structure & Steric Verification (`cloud` 4× RTX 4090 / Colab `G4`/`A100`)**
- **Tools:** **Boltz-2** (fast high-throughput screening on `cloud` 4× RTX 4090) -> **AlphaFold 3 (AF3)** (multi-seed rotating validation on `G4`/`A100` for top 60 candidates). *Remember LemonCatcher lesson: trim flexible fusion linkers during core active-site prediction, and evaluate non-covalent Michaelis geometry!*
- **4 Mandatory Structural Assays Per Candidate:**
  1. **`apo` Catcher Monomer:** `pLDDT >= 85`, `pTM >= 0.80`, open cleft preserved (`RMSD_cleft < 1.5 Å` to `holo` Catcher — pre-organized!), **`0` unpacked loose linkers** (prevents `dnIPB-3` random-coil trap!).
  2. **`apo 2× Homodimer` Anti-Aggregation Gate (Global Hard Gate!):** **`ipSAE < 0.30` AND `ipTM < 0.25`** (directly kills the `76%` `DIPcatcher` homodimer failure mode!).
  3. **`holo` Tag:Catcher Michaelis Complex (5 rotating seeds):** `ipTM >= 0.82`, `ipSAE >= 0.70`, `pAE_interface <= 4.5 Å`, `RMSD_triad <= 0.8 Å`, `Isopeptor_prob >= 0.70`, triad `rASA < 0.05`, **`d(Lys NZ – Asx CG) <= 4.2 Å`** (accounting for AF2/AF3 clash-repulsion offset), aromatic cap `<= 5.2 Å`.
  4. **Universal Cargo & Internal-Loop Fusion Steric Audit (Project DOA Gate!):**
     - Run Boltz-2/AF3 on **ALL 4 topologies using the SAME SINGLE Catcher**: (i) `Tag–sfGFP` (N-term Tag), (ii) `sfGFP–Tag` (C-term Tag), (iii) `sfGFP[LoopA–Tag]` (internal loop with `G4S` flanks), and (iv) `Catcher–(GGS)3–mCherry/GFP` (cargo on Catcher's universal backside exit!).
     - **Pass Gate:** `0` heavy-atom steric clashes (`< 2.5 Å`), `holo ipTM >= 0.78` across ALL 4 topologies, exit vector pointing `>= 90°` away from the target protein surface!
- **Output:** Top **`40–50` multi-state-clean candidates** advance to Stage 3 MD.

#### **Stage 3 — `50 ns` Explicit-Solvent OpenMM MD: Water Exclusion & Catalytic Residence Time (`cloud` 4× RTX 4090)**
*This is the decisive filter that separates fast RT ligation (`SpyTag003/LemonCatcher/DogTag`) from RT-stalled static mimics (`split-DIPS`/`dnIPB`)!*
- **Protocol:** `50 ns` NPT (`300 K`, `1 bar`, `150 mM NaCl`, pH 7.4 protonation + parallel inverse-protonation check, `TIP3P`/`OPC` water, Amber ff19SB/ff14SB) on `holo` Michaelis complex (2 replicates × 50 ns) + `20 ns` `apo` Catcher stability check (plus `350 K` 20 ns thermal stress test with maleimide-fluorophore surrogate attached at the unique backside Cys, replicating `SpyLock` MD!).
- **Hard Quantitative MD Pass Gates (Calibrated Against `+ctl` vs `-ctl_rt_stall`):**
  1. **Catalytic Cage Desolvation (Primary RT-Kinetics Filter):** Mean water oxygen count within **`4.0 Å` of `Lys Nζ`** <= **`0.3`** (target `~0.0–0.1` like `LemonCatcher`/`SpyTag003`), while retaining a polar/solvent exit channel (`>= 1` water or pocket `< 5.5 Å` from `Asn/Asp Oδ`).
  2. **Catalytic Residence Time (`NAC` — Near-Attack Conformation):** Fraction of frames (last `40 ns`) simultaneously satisfying **`d(Lys Nζ – Asx Cγ) <= 3.8 Å`** AND **`d(cat-Glu/Asp O – Asx Oδ/Nδ) <= 3.6 Å`** AND **aromatic cap `<= 5.2 Å`** must be **`>= 50%`** (target `>= 70%`).
  3. **`apo` Cleft Integrity & Dye-Handle Independence:** `apo` Catcher backbone `RMSD <= 2.0 Å` (no unfolding/collapse); attaching a 12-atom PEG/dye surrogate to the unique backside Cys causes **`<= 0.3 Å` shift** in mean `Lys–Asx` Cα distance at `350 K` (eliminates `SpyLock S59C` allosteric trap!).
  4. **PROPKA / Constant-pH Check (`pKa` Inversion Proxy):** Mean `ΔpKa(Lys) <= -2.0` units and `ΔpKa(cat-Glu/Asp) >= +1.5` units across MD snapshots (confirming electrostatic drive for inverse protonation at pH 7.4!).

#### **Stage 4 — Diversified AA-Only Phase 1 Wet-Lab Portfolio (`16–24` Pairs, Strict `Solubility > Size` Rule)**
Deliver **AA sequences ONLY** (zero DNA/codon scripts per global rule) spanning 3 risk-diversified tiers across **>= 5 distinct unpatented Pfam families**, plus 1 `SpyTag003/SpyCatcher003` wet-lab positive control and 1 `Asx->Ala` dead control per lead family:
- **Tier 1 — High-Expression FTO-Clean Workhorses (`8–10` pairs, `85–102 aa` Catcher, `~9.5–11.0 kDa`):** Compact disulfide-free `SdrD_B`, `Cna_B` (non-Strep `<25%` id), `DUF5979`, and archaeal/Gram-neg `DUF7507 (CLIPPER_2)` & `DUF11 (CLIPPER)` redesigned with `pI 4.5–5.2` acidic supercharging (`> 20–50 mg/L` target yield, guaranteed Phase 1 wet-lab hits!).
- **Tier 2 — Compact Miniaturized Catchers (`6–8` pairs, `72–85 aa` Catcher, `~7.9–9.3 kDa`, beating `SpyCatcher ΔN1ΔC1`!):** Trimmed open-edge `GramPos_pilinD3` (`PF16570`), `SdrD_B` (`PF17210`), and minimized 7-strand `CLIPPER_2` (`PF24346`) with Tag-mounted `K+2` aromatic cap + universal backside `(GGS)3` exit + `S49C`-analog dye handle.
- **Tier 3 — Aggressive Ultra-Mini & Loop-Specialist Shots (`4–6` pairs, `65–74 aa` Catcher `~7.2–8.1 kDa` OR `15–18 aa` CnaA β-hairpin loop-native tags):** High-upside compact CnaB trims (`dnIPB-2`-inspired mini-helix buttress if needed to preserve `apo` folding) + `CLIPPER_2` CnaA edge-hairpin pairs engineered for zero `6,000×` internal-loop penalty.

---

### Verification Audit Trail (Direct Full Texts Read)
1. [10.64898_2026.08.13.744004.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.64898_2026.08.13.744004.txt) (`split-DIPS`, Milles & Baker 2026)
2. [10.64898_2026.08.26.747387.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.64898_2026.08.26.747387.txt) (`LemonCatcher`, Hammerschmid/Keeble/Howarth/Reading 2026)
3. [10.1021_jacs.5c03319.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1021_jacs.5c03319.txt) (`dnIPB-1/2/3`, Srisantitham/Tezcan 2025)
4. [10.1093_bioadv_vbaf049.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1093_bioadv_vbaf049.txt) (`Isopeptor`, Costa et al. 2025)
5. [10.1002_pro.70342.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1002_pro.70342.txt) (Global AFDB Survey & `CLIPPER`, Costa/Bateman/Barringer 2025)
6. [10.1016_j.chembiol.2021.07.005.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1016_j.chembiol.2021.07.005.txt) (`DogTag/DogCatcher`, Keeble/Howarth 2022)
7. [10.1016_j.jmb.2013.10.021.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/snowball_all_years/fulltext/10.1016_j.jmb.2013.10.021.txt) (`SpyCatcher ΔN1ΔC2`, Li/Rapoport/Howarth 2014)
8. [10.1038_s41467-024-50296-y.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1038_s41467-024-50296-y.txt) (`SpyLock` 81-site Cys scan, Hentrich/Ylera 2024)
9. [10.1038_s41467-022-31193-8.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/snowball_all_years/fulltext/10.1038_s41467-022-31193-8.txt) (`SpySwitch`, Vester/Howarth 2022), [10.1039_c7sc02686b.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/snowball_all_years/fulltext/10.1039_c7sc02686b.txt) (Orthogonal cavity packing, Liu/Zhang 2017), [10.1371_journal.pone.0165074.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/snowball_all_years/fulltext/10.1371_journal.pone.0165074.txt) (`SdyTag`, Tan/Wong 2016), & [10.1038_s41467-021-25425-6.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/snowball_all_years/fulltext/10.1038_s41467-021-25425-6.txt) / [10.1002_pro.70238.txt](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1002_pro.70238.txt) (`Cpe0147` ester, Lei/Cao 2021 & Yosaatmadja/Squire 2025).
