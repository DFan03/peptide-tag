# Phase 0 Patent FTO & Scientific Landscape Audit (`peptide_tag`)

**Date:** 2026-12-10  
**Scope:** Freedom-to-Operate (FTO) audit, natural unpatented split-protein covalent scaffold mining, 2023–2026 *de novo* covalent binder/catcher SOTA, and antibody fluorescent-labeling engineering benchmarks.  
**Target Use Case:** Patent-free spontaneous covalent mini-tag (`<= 15–20 aa` linear peptide) + compact engineered Catcher (`~9–13 kDa`, Cys-free + 1 engineered Cys for 1:1 maleimide dye labeling) active at pH 7.0–7.4, 20–37 °C, low µM–nM concentration, compatible with N/C-termini and internal loops, with zero mammalian/antibody cross-reactivity.

---

## 1. Patent / FTO Minefield Audit (What MUST Be Avoided)

> **FTO Baseline:** The spontaneous split-isopeptide and split-ester "superglue" space is densely patented, primarily by **Oxford University Innovation (OUI)** (Howarth group) and **Auckland UniServices** (Young/Squire group), with newer filings from **Adaptvac ApS** and academic spinouts. Claims routinely protect both **specific reference SEQ ID NOs** and **sequence-identity ranges (`>= 70–99%`, most commonly `>= 80%`)** conditioned on retaining the catalytic triad at aligned positions.

| System | Parent Protein & Chemistry | Key Patent Families & Assignees | Priority / Estimated Expiry | Claim Scope & FTO Risk |
| :--- | :--- | :--- | :--- | :--- |
| **SpyTag / SpyCatcher (001)** | *S. pyogenes* FbaB **CnaB2** (PDB `2X5P`, `4MLI`); Lys31–Asp117 (Glu77 cat.) | **WO2011/098772**, **EP2534484B1**, **US9547003B2** (OUI) | Priority `2010-02-11`; US expiry `2033-07-23` (w/ PTA); EP/PCT ~`2031` | **DO NOT USE.** Broad independent claims on split bacterial adhesin/pilin pairs forming spontaneous isopeptide bonds + `>= 70–95%` identity variants of FbaB CnaB2 / Spy0128. |
| **Isopeptag / Pilin-C** | *S. pyogenes* **Spy0128** (PDB `3B2M`); Lys–Asn | Covered under **WO2011/098772** / **US9547003B2** (OUI) | Priority `2010-02-11`; US expiry `2033-07-23` | **DO NOT USE.** Explicitly claimed alongside FbaB CnaB2; also kinetically inferior to modern variants. |
| **SpyLigase** | *S. pyogenes* FbaB CnaB2 split into 3 parts (SpyTag + K-Tag + SpyLigase) | **WO2015/011462** (OUI; Fierer et al., *PNAS* 2014) | PCT `2014`; expiry ~`2034` | **DO NOT USE.** Also requires 3 components + TMAO/buffer additives; unsuitable for simple 1:1 antibody labeling. |
| **SpyTag002 / SpyCatcher002** | Engineered FbaB CnaB2 (`k2 ≈ 2.0 × 10^4 M^-1 s^-1`) | **WO2018/197854A1** (OUI) | Priority `2017-04-24`; expiry ~`2038-04-24` | **DO NOT USE.** Claim 1 covers polypeptides with **`>= 80%` sequence identity** to SEQ ID NO: 2 retaining Lys34, Glu80, and rate-enhancing mutations. |
| **SpyDock** | Unreactive SpyCatcher mutant for non-covalent affinity purification | **WO2020/115252A1** (OUI) | Priority `2018-12-05`; expiry ~`2039-12-05` | **DO NOT USE.** Non-covalent resin capture; still derived from CnaB2. |
| **SpyTag003 / SpyCatcher003** | Hyper-fast FbaB CnaB2 (`RGVPHIVMVDAYKRYK`, 16 aa; `k2 = 5.5 × 10^5 M^-1 s^-1`) | **WO2020/183198A1**; US `17/435,742`, EP `20715130.9` / `EP3615556B1`, CN `202080033169.0` / `CN118580325A` (OUI / SpyBiotech) | Priority `2019-03-14`; expiry ~`2040-03-13` | **DO NOT USE.** Active global family (US/EP/CN). *(Note: `US11046747` is an unrelated ImmunityBio HIV patent, NOT SpyTag003.)* |
| **SnoopTag / SnoopCatcher** | *S. pneumoniae* **RrgA D4** (PDB `2WW8`); SnoopTag `KLGDIEFIKVNK` (Lys742) + Catcher (Glu803, Asn854) | **WO2016/193746A1** (OUI) | PCT `2016`; expiry ~`2036` | **DO NOT USE.** Foundational OUI patent on RrgA D4 split pairs and `>= 80%` variants. |
| **SnoopLigase** | *S. pneumoniae* RrgA D4 catalytic ligase joining SnoopTagJr + DogTag | **WO2018/189517A1** (OUI; Buldun et al., *JACS* 2018) | PCT `2018`; expiry ~`2038` | **DO NOT USE.** Three-component peptide-peptide ligase; covered by OUI IP. |
| **DogTag / DogCatcher** | *S. pneumoniae* **RrgA D4** loop-friendly split; DogTag `DIPATYEFTDGKHYITNEPIPPK` (23 aa, Asn854) + Catcher (Lys742) | **GB2104999.4** / **WO2022/214795A1** (OUI; Keeble et al., *Cell Chem. Biol.* 2022, DOI: `10.1016/j.chembiol.2021.07.005`) | Priority `2021-04-08`; expiry ~`2042` | **DO NOT USE.** Claims loop/termini-reactive RrgA polypeptides (`>= 80–99%` sequence identity). Important **functional benchmark** for loop insertion. |
| **SdyTag / SdyCatcher** (+ *QueenCatcher / Mooncake / Katl*) | *S. dysgalactiae* CnaB domain (Tan et al., *PLOS ONE* 2016, `PMC5081190`); **`~63%` identity** to *S. pyogenes* FbaB CnaB2 | Sdy-derived engineered variants claimed in **WO2021/224451A1** (**Adaptvac ApS**, PCT/EP2021/062113) | PCT `2021`; expiry ~`2041` | **HIGH FTO RISK — AVOID.** `63%` identity to FbaB sits close to broad CnaB2 functional claims + cross-reacts with SpyCatcher (~75–320× selectivity only); Adaptvac claims `>= 70–99%` variants. |
| **Jo / In (BMW toolbox)** | *S. pneumoniae* **RrgA D2** split fragments (Bonnet et al., *Sci. Rep.* 2017, DOI: `10.1038/srep43564`) | Patented by **CNRS / CEA** (French/EP filings, e.g., `S39394 QT EP`) | ~`2016–2017`; expiry ~`2036–2037` | **AVOID.** Patented by CNRS/CEA and derived from *S. pneumoniae* RrgA; bulky two-domain split (~10+ kDa pieces, not a minimal <=20 aa linear peptide tag). |
| **SilkTag / SilkCatcher** | *Lactiplantibacillus plantarum* `lp_2578` **CnaB1** (PDB `8BDW`; Taberman et al., *Angew. Chem.* 2023, DOI: `10.1002/anie.202216371`) | Referenced/claimed in VLP/vaccine filings: **WO2024/231728**, **US20250082724A1**, **WO2025/242766A1** | `2023–2025` filings | **CAUTION / AVOID AS-IS.** Orthogonal to SpyCatcher (~99 aa Catcher), pH-inducible, but already appearing in 2024–2025 patent disclosures. |
| **Cpe0147 Split Ester** | *C. perfringens* **Cpe0147** (PDB `4NI6`/`4MKM`); Thr–Gln ester (Young et al., *Chem. Commun.* 2017, DOI: `10.1039/c6cc09899a`) | **WO2018/093274A1**, **US11807671B2** (**Auckland UniServices**; Squire & Young) | PCT `2017–2018`; expiry ~`2037–2038` | **DO NOT USE.** Core split-ester protein ligation patent family held by Auckland UniServices. |
| **EsterLigase / E-Tag** | *Gemella bergeri* adhesin (`UniProt U2Q1B9`, res. 732–882, split at Asp862; Wang et al., *Biosensors* 2023, DOI: `10.3390/bios14010010`) | Developed by Young & Squire; potential coverage under **Auckland UniServices** (`WO2018/093274` family/continuations) | `2017–2023` | **MEDIUM–HIGH FTO RISK.** Must obtain legal clearance against `US11807671B2` / Auckland UniServices claims before commercial use. |
| **PhoTag** | VHH conjugated to riboflavin tetraacetate (visible-light photocatalytic cell tagging) | MacMillan / Oslund / Fadeyi proximity-labeling IP | N/A | **NOT RELEVANT.** Requires visible light + flavin photocatalyst + radical phenoxy chemistry (non-selective surface labeling, not a tag/catcher). |
| **AilTag / Snooker** | N/A | None found in public literature or patent databases | N/A | **NON-EXISTENT / MISNOMERS.** Likely typos/conflations for *AviTag* / *SnoopTag* / *SnoopLigase*. |

### Commercial Antibody-Labeling Kits (Competitive Landscape)
1. **Bio-Rad TrailBlazer™ (SpyTag/SpyCatcher):** Uses recombinant HuCAL Fab/IgG antibodies genetically fused to a C-terminal **SpyTag**, conjugated to **SpyCatcher** pre-labeled with StarBright dyes, HRP, or biotin (`k2` rapid covalent assembly, exact 1:1 stoichiometry). **FTO status:** Directly relies on OUI SpyTag/SpyCatcher licenses.
2. **AlphaThera oYo-Link® (LASIC):** Uses a ~8 kDa Fc-binding domain carrying an embedded UV photo-crosslinker (**365 nm UV**, ~2 h illumination) to label *native, off-the-shelf* IgGs at the Fc region without genetic engineering. **Distinction:** Not a genetically encoded peptide tag/catcher; cannot label non-IgG enzymes/proteins or internal loops, and requires UV irradiation.

---

## 2. Natural Non-Patented / Distantly Related Covalent Split-Protein Families (FTO Whitespace)

Across bacterial surface proteins (Gram-positive pilins/MSCRAMMs and newly discovered Gram-negative fibrillar adhesins), three autocatalytic intramolecular covalent bond chemistries exist. A 2025 automated structural survey (**Isopeptor**, Costa et al., *Bioinformatics Advances* 2025; `github.com/FranceCosta/isopeptor` + Zenodo `pdb_isopeptide_models_biochemical_analysis.csv` / `afdb_scan_isopeptor.csv`) maps thousands of CnaA/CnaB-like structures across PDB and AlphaFoldDB, establishing **huge sequence-divergent whitespace (`< 20–25%` pairwise sequence identity)** relative to *S. pyogenes* FbaB (`2X5P`) and *S. pneumoniae* RrgA (`2WW8`).

### Chemistry Suitability Triage
1. **Intramolecular Isopeptide Bonds (CnaB-type & CnaA-type — HIGHEST SUITABILITY):**
   - **CnaB-type (reverse IgG-like, 7 $\beta$-strands):** Covalent bond links **adjacent N-terminal strand A (strand 1) and C-terminal strand G (strand 7)** on the same $\beta$-sheet (typically **Lys–Asn/Asp** with a catalytic **Glu** buried in a hydrophobic cage). Ideal for splitting off either the N-terminal or C-terminal $\beta$-strand (`12–18 aa`) as a linear peptide tag, leaving a compact `85–120 aa` Catcher.
   - **CnaA-type (DEv-IgG / IgG-like):** Covalent bond bridges **opposing $\beta$-sheets** (typically first and penultimate strand, **Lys–Asn** with catalytic **Asp**). Slightly harder to split at a simple terminus without destabilizing the fold, though C-terminal/penultimate strand splits or $\beta$-hairpin loop-friendly splits (analogous to DogTag) are feasible.
2. **Intramolecular Ester Bonds (Thr–Gln w/ His–Asp/Glu triad — MODERATE SUITABILITY):**
   - Forms via serine-protease-like nucleophilic attack of Thr on Gln (PDBs `4NI6`/`4MKM`, `5U5O`/`5U6F`, `7UC3`, `8F9L`).
   - **Caveats:** Auckland UniServices holds foundational IP (`WO2018/093274A1` / `US11807671B2`), and ester bonds are inherently **more susceptible to hydrolysis** at alkaline pH or prolonged storage than amide isopeptide bonds (though useful when pH-switchable reversibility is desired).
3. **Intramolecular Thioester Domains (TEDs: Cys–Gln — POOR SUITABILITY / AVOID):**
   - Found in *S. pyogenes* **Spy0125** (`2XIC`/`2XID`, Cys426–Gln575), **SfbI** (`5A0L`), **Cpa** (`4C0Z`/`5A0G`).
   - **Why unsuitable:** TEDs act biologically as **"chemical harpoons"** whose reactive internal thioester opens upon mechanical/environmental triggers to attack **host Lys amines** indiscriminately. Splitting a TED risks **off-target crosslinking to mammalian antibody Lys residues**, violating zero-cross-reactivity requirements.

### 10+ Concrete Low-Identity Natural Candidate Parent Scaffolds

*(Note: Sequence identity among distinct bacterial CnaA/CnaB/ester domains from different genera is documented to sit near random background (`< 20–25%`) despite conserved 3D folds; exact pairwise % identity to `2X5P` and `2WW8` must be computed locally via `EMBOSS needle` / Biopython in Phase 1 before wet-lab selection.)*

| # | Protein & Organism | PDB ID | Fold / Chemistry | Catalytic Triad & Topology | Native Split Suitability | Split / Patent Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | **CLIPPER (DUF11)** (*Acinetobacter silvestris*, Gram-negative) | `9IFR` | **CnaA-like** Ig fold (123 aa, ~12.5 kDa) | Spontaneous intramolecular isopeptide bond; hydrophobic core | **High:** Ultra-compact single domain (123 aa); Gram-negative origin maximizes sequence divergence from streptococcal patents | **Unsplit & Unpatented** (2025 structure) |
| 2 | **SpaA** major shaft pilin (*Corynebacterium diphtheriae*) | `3HTL`, `3HR6` | Tandem **CnaB-type** Ig-like domains | **Lys–Asn** + catalytic Glu; strand-to-strand terminal crosslink | **High:** Classic CnaB N/C-strand adjacency enables 12–16 aa terminal $\beta$-strand split | **Unsplit & Unpatented** |
| 3 | **SpaD** pilin backbone (*Corynebacterium diphtheriae*) | `4HSQ`, `4HSS` | Multiple Ig-like domains (D1, D2, D3) | **Lys–Asn** intramolecular bonds (D2/D3 fast; D1 slow regulatory) | **High (D2/D3):** Avoid D1 (slow kinetics); D2/D3 offer compact fast-forming folds | **Unsplit & Unpatented** |
| 4 | **BcpA** major pilin (*Bacillus cereus*) | `3KPT`, `3RKP` | **CNA1/CNA2/CNA3** (`CnaA`/`CnaB`-like) | **Lys–Asn** + Glu/Asp catalytic base across tandem domains | **High:** Well-resolved crystal structure; multiple distinct domains to mine | **Unsplit & Unpatented** |
| 5 | **FimP** major pilin (*Actinomyces oris*) | `3UXF` | Tandem IgG-like (**M-dom CnaA**, **C-dom CnaB**) | **Lys–Asn** autocatalytic bonds *(note: also contains native disulfides — must engineer Cys-free for Catcher)* | **Moderate–High:** C-terminal CnaB domain is splittable if native Cys is mutated out | **Unsplit & Unpatented** |
| 6 | **FimA** fimbrial adhesin (*Actinomyces naeslundii/oris*) | `3QDH` | Ig-like adhesin domains | Autocatalytic **Lys–Asn** intramolecular crosslinks | **Moderate–High:** Distinct Actinobacterial lineage | **Unsplit & Unpatented** |
| 7 | **SspB** C-terminal domain (*Streptococcus gordonii*) | `2WZA`, `2WOY`, `2WQS` | **DEv-IgG (CnaA-like)** + $\text{Ca}^{2+}$ sites | **Lys–Asn** intramolecular isopeptide bonds | **Moderate:** Requires testing $\text{Ca}^{2+}$ dependence and CnaA split geometry | **Unsplit & Unpatented** |
| 8 | **SpaP** C-terminal domain (*Streptococcus mutans*) | `3OPU`, `3QE5` | **DEv-IgG (CnaA-like)** | **Lys–Asn** intramolecular isopeptide bonds | **Moderate:** Same AgI/II family as SspB | **Unsplit & Unpatented** |
| 9 | **Cna** collagen adhesin (*Staphylococcus aureus*) | `2F68`, `1D2P` | A-region (**CnaA-type** N1/N2) & B-region (**CnaB-type** repeats) | **Lys–Asn** + Asp/Glu catalyst | **High (B-repeats):** Prototype CnaB fold in *Staphylococcus* (check sequence distance to FbaB) | **Unsplit & Unpatented** |
| 10 | **EbpC** shaft pilin (*Enterococcus faecalis*) | `9LLW` | Pilin Ig-like domains | Internal isopeptide scaffolds | **Moderate–High:** Newly resolved pilin shaft architecture | **Unsplit & Unpatented** |
| 11 | **M. mulieris adhesin** (*Mobiluncus mulieris*) | `5U5O`, `5U6F` | Ig-like repeat domains | Autocatalytic **Thr–Gln ester bond** (His/Asp triad) | **Moderate (Ester):** Divergent anaerobe; **check `WO2018/093274` scope** on ester ligation | **Unsplit** (Check Auckland IP) |
| 12 | **G. massiliensis adhesin** (*Gemella massiliensis*) | `8F9L` | Ig-like repeat domain | Autocatalytic **Thr–Gln ester bond** | **Moderate (Ester):** Homologous to *G. bergeri* (`7UC3` / EsterLigase); **high FTO risk vs Auckland IP** | **Unsplit** (Closely related to EsterLigase) |

### Newer 2022–2026 Split-Isopeptide / Split-Ester Systems Check
* **DogTag / DogCatcher (2022, Keeble & Howarth, *Cell Chem. Biol.*):** RrgA D4 split; loop-friendly; **Patented** (`WO2022/214795A1`).
* **SilkTag / SilkCatcher (2023, Taberman et al., *Angew. Chem.*, PDB `8BDW`):** *L. plantarum* `lp_2578` CnaB1 (~99 aa Catcher); orthogonal to SpyCatcher; pH-inducible; **cited in 2024–2025 VLP patents** (`WO2024/231728`, `WO2025/242766`).
* **EsterLigase / E-Tag (2023, Wang et al., *Biosensors*):** *Gemella bergeri* (`U2Q1B9`, split at Asp862); **check `WO2018/093274` / `US11807671B2` overlap**.
* **dnIPB-1 / dnIPB-2 (2025, Srisantitham & Tezcan, *JACS*, DOI: `10.1021/jacs.5c03319`, PDB `9MXW`, `9MXX`):** First *de novo* autocatalytic intramolecular isopeptide proteins (`< 31%` identity to RrgA), **not yet split into Tag/Catcher**.
* **split-DIPS / `DIPtag` + `DIPcatcher` (Aug 2026, Milles & Baker, bioRxiv DOI: `10.64898/2026.08.13.744004`):** First *de novo* split isopeptide Tag (`10–12 aa`) + Catcher (`100–120 aa`), orthogonal to SpyTag/SpyCatcher. **Critical experimental finding:** High binding affinity, **but covalent bond formation at room temperature is very slow (requires overnight–days at RT or heating to 60–80 °C)** — unsuitable for antibody labeling without further catalytic-pocket evolution.

---

## 3. De Novo / Computational Covalent Peptide–Catcher Design (2023–2026 SOTA)

### (a) De Novo / Sequence-Divergent Isopeptide Catcher + Tag
* **Verified Feasibility (`dnIPB-1`, 2025 & `split-DIPS`, 2026):**
  * **Srisantitham & Tezcan (2025):** Used **RFdiffusion** (motif scaffolding around the RrgA catalytic triad) + **ProteinMPNN** + **AlphaFold2** to build `dnIPB-1` (`9MXW`, 2.87 Å crystal structure) with **`< 31%` sequence identity to RrgA**, proving that solvent-protected hydrophobic cores can drive spontaneous intramolecular isopeptide formation in synthetic folds.
  * **Milles & Baker (2026):** Used **RFdiffusion** + **multi-state ProteinMPNN** to split *de novo* isopeptide proteins into `DIPtag` (10–12 aa) + `DIPcatcher` (100–120 aa).
* **Critical Kinetic Lesson for Our Project:** Pure *de novo* backbone generation (`split-DIPS`) achieves tight docking (`K_d` high affinity) **without** achieving fast room-temperature catalysis (`60–80 °C` needed to cross the amide condensation barrier). Why? Natural bacterial CnaB/CnaA domains evolved sub-Ångström pre-organization of the **hydrophobic cage + catalytic Glu/Asp $\text{p}K_\text{a}$ shift + water exclusion** upon strand insertion.
* **Optimal Hybrid Computational Strategy:** Rather than hallucinating a catalytic pocket from scratch, **mine a non-patented natural CnaB/CnaA domain (`< 20–25%` identity to Spy/Snoop/Dog/Silk)** OR perform **sequence-divergent ProteinMPNN/LigandMPNN + Rosetta redesign** fixing the natural catalytic triad + immediate hydrophobic shell while driving overall sequence identity `< 20%` from every patented Catcher, followed by targeted active-site mutagenesis / ESM3-guided evolution to push $k_2$ from $10^2\text{–}10^3$ to $10^4\text{–}10^5\text{ M}^{-1}\text{s}^{-1}$ at 20–37 °C.
* **Tooling Fit (2025–2026):** **RFdiffusion / RFdiffusion2** (for loop/pocket scaffolding or circular-permutant/$\beta$-hairpin grafting of loop-friendly tags), **LigandMPNN / ProteinMPNN** (multi-state sequence design of bound + unbound Catcher states), **BoltzGen / BindCraft** (useful for designing tight peptide-binding clefts, though they do **not** natively optimize transition-state $\text{p}K_\text{a}$ chemistry without explicit Rosetta/QM-derived geometric constraints), and **AlphaFold3 / Chai-1** (for complex + covalent isopeptide geometry filtering).

### (b) De Novo Split-Ester-Bond (Thr–Gln) Tag/Catcher
* **Feasibility & Risk:** Catalytically harder than Lys–Asp/Asn–Glu because Thr hydroxyl activation requires a precisely positioned **His–Asp/Glu oxyanion/general-base network** (serine-protease-like). Additionally, an intermolecular ester linkage is **hydrolytically labile** at pH > 8 or during long-term antibody storage, and shares mechanistic overlap with Auckland UniServices' `WO2018/093274` patent family. **Not recommended** as primary track when amide isopeptide stability is needed.

### (c) Proximity-Enabled Electrophile-Armed Catcher vs. 100% Canonical 20-AA Isopeptide
Since the **Catcher** is produced separately in *E. coli* and chemically conjugated to a fluorophore anyway, could the Catcher carry a site-specific proximity-reactive electrophile (reacting with a canonical Lys/Cys/His on a simple non-covalent peptide tag), avoiding bacterial isopeptide scaffolds altogether?

| Criterion | 100% Canonical 20-AA Isopeptide Catcher | Electrophile-Armed Catcher (Chemical Warhead or UAA/FSY) |
| :--- | :--- | :--- |
| **FTO / Patent Landscape** | Clean if built on `< 20–25%` identity unpatented scaffold or *de novo* fold | **UAA/FSY (`PERx`)** is encumbered by **UCSF / Lei Wang patents** (`WO2021/102624A1`, `US2024/0262791A1`); small-molecule SuFEx/acrylamide warheads require careful linker FTO check |
| **Catcher Production & Dye Labeling** | **Simple 1-step:** Express Cys-free Catcher + 1 Cys in *E. coli* $\rightarrow$ 1:1 maleimide-fluorophore labeling | **2 orthogonal chemistries required:** Must install BOTH fluorophore AND electrophilic warhead cleanly without cross-reaction (or use GCE/amber suppression + maleimide, lowering yield) |
| **Antibody Cross-Reactivity** | **Zero off-target reaction:** Unbound Catcher is chemically inert; chemistry fires **only** inside the folded hydrophobic pocket upon tag complementation | **Off-target / hydrolysis risk:** Exposed warheads (maleimide, sulfonyl fluoride, aryl fluorosulfate) can react slowly with antibody surface Lys/His/Tyr or hydrolyze in buffer over storage |
| **Kinetics at Low µM–nM** | Proven up to **$5.5 \times 10^5\text{ M}^{-1}\text{s}^{-1}$** (near diffusion limit) | Typically slower covalent step ($k_\text{inact}/K_I$) requiring high affinity ($K_d$ nM) first, plus finite reagent shelf-life |
| **Verdict** | **Clear Winner** for robust, shelf-stable, zero-cross-reactivity antibody labeling | Backup only if all isopeptide tracks fail; avoid UAA (`FSY`) due to UCSF IP & manufacturing cost |

---

## 4. Antibody & Fluorescent-Labeling Engineering Requirements

Benchmarking against **SpyTag003/SpyCatcher003** (`10.1073/pnas.1909653116`) and **DogTag/DogCatcher** (`10.1016/j.chembiol.2021.07.005`):

1. **Kinetic Target ($k_2$ at pH 7.0–7.4, 20–37 °C):**
   * Original SpyTag/SpyCatcher: $\sim 1.4 \times 10^3\text{ M}^{-1}\text{s}^{-1}$ (too slow at 10–100 nM antibody concentrations; takes hours).
   * SpyTag002/SpyCatcher002: $\sim 2.0 \times 10^4\text{ M}^{-1}\text{s}^{-1}$.
   * SpyTag003/SpyCatcher003: **$5.5 \pm 0.6 \times 10^5\text{ M}^{-1}\text{s}^{-1}$** ($t_{1/2} < 1\text{ min}$ at low µM; near-complete in 15–30 min at 100 nM).
   * DogTag/DogCatcher (internal loops): $\sim 10^3\text{ M}^{-1}\text{s}^{-1}$ (achieves up to 98% yield).
   * **Design Target for `peptide_tag`:** **$k_2 \ge 10^4\text{ M}^{-1}\text{s}^{-1}$** (minimum viable $\ge 10^3\text{ M}^{-1}\text{s}^{-1}$) at pH 7.0–7.4, 25–37 °C.
2. **Compact Catcher Size & 1:1 Maleimide Dye Handle:**
   * SpyCatcher WT is ~113–116 aa (~12.3 kDa); $\Delta\text{N1}\Delta\text{C1}$ core (PDB `4MLI`/`4MLS` lineage) trims disordered tails down to **~84–93 aa (~9.5–11.7 kDa)**; SpyCatcher003 is ~15.6 kDa; SilkCatcher is ~99 aa (~11 kDa).
   * **Design Target:** **85–115 aa (~9.5–13 kDa)** single-domain Catcher, **strictly Cys-free native core** (mutating out any native Cys as in `FimP`), plus **1 engineered solvent-exposed Cys** located on a distal loop opposite the tag-binding cleft (analogous to **SpyCatcher003 S49C**, Addgene `#133448`) for quantitative 1:1 maleimide-fluorophore conjugation without steric or electrostatic disruption of tag docking.
3. **Termini & Internal Loop Compatibility:**
   * N-/C-terminal linear tags (`12–16 aa`) disrupt termini least when flanked by short `GSG` / `GGSG` linkers.
   * Internal antibody loops (e.g., $\text{C}_\text{H}1/\text{C}_\text{H}2/\text{C}_\text{H}3$ surface loops or enzyme surface loops) impose **end-to-end distance constraints** that crash N/C-extended linear tags. Adopting a **$\beta$-hairpin / closely spaced N-to-C termini tag geometry** (like DogTag, 23 aa, or a 14–18 aa $\beta$-hairpin turn) allows both terminal and internal-loop insertion.
4. **Mammalian / CHO Secretion Compatibility (CRITICAL for Antibodies):**
   * **Zero `N-X-S/T` (`X != P`) N-glycosylation sequons** in the tag or at `linker–tag` junctions! Bulky ER/Golgi N-glycans attached to a secreted IgG tag sterically block Catcher binding.
   * **Practical Risk with Asn-bearing Tags:** Classic `CnaB`/`CnaA` tags carrying the reactive **Asn** (instead of **Asp**, like SpyTag) have an `N` residue in the peptide—designers MUST ensure positions `+1/+2` after that reactive `Asn` (and any other `Asn`) NEVER form `N-X-S/T`, OR orient the split so the **Tag carries the reactive `Lys` or `Asp`** while the **Catcher (expressed in *E. coli*) carries the `Asn`**.
   * Also avoid exposed dibasic cleavage motifs (`RR`/`KR`), unpaired `Cys`, or easily oxidized `Met` in the tag.

---

## 5. Summary Decision Matrix

| Track | Strategy | FTO Cleanliness | Kinetics Ceiling ($k_2$, RT, pH 7.4) | Termini & Loop Flexibility | Antibody / CHO Compatibility | Wet-Lab Risk |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Track A (Recommended Primary)** | **Unpatented Low-Identity Natural Isopeptide Mining & Split Engineering** (e.g., `9IFR` CLIPPER, `3HTL` SpaA, `4HSQ` SpaD, `3KPT` BcpA, `2F68` CnaB repeats + Isopeptor AFDB mining) | **Very High** (`< 20–25%` id to Spy/Snoop/Dog/Silk; verify pairwise + claim boundaries) | **High ($10^3\text{–}10^5\text{ M}^{-1}\text{s}^{-1}$)** after pocket/loop tuning | **High** (CnaB terminal strand split + optional $\beta$-hairpin loop variant) | **High** (tag carries Lys or Asp; enforce zero `N-X-S/T` sequons) | **Low–Moderate** (natural catalytic cage already works; main risk is split-state solubility & rate) |
| **Track C (Recommended Co-Track / Hybrid)** | **Sequence-Divergent AI Redesign of Isopeptide Scaffold (`< 20%` id)** (ProteinMPNN/LigandMPNN + AF3 redesign of Track A scaffold, or `split-DIPS` pocket optimization) | **Highest** (novel synthetic sequence `< 20%` id to all natural & patented proteins) | **Moderate–High** (Hybrid redesign of natural cage preserves catalysis; pure *de novo* `split-DIPS` currently stalls at RT and needs 60–80 °C) | **High** (can explicitly co-design $\beta$-hairpin loop-friendly tag geometry) | **Highest** (full sequence control: zero `N-X-S/T`, zero Met/Cys in tag, 1 distal Cys in Catcher) | **Moderate** (pure *de novo* catalytic pre-organization is hard; hybrid natural-cage redesign mitigates this) |
| **Track B** | **Unpatented Natural Split Ester-Bond Scaffold** (*M. mulieris* `5U5O`/`5U6F` or *Gemella*) | **Low–Moderate** (Auckland `WO2018/093274` / `US11807671B2` covers split ester ligation broadly) | **Moderate** (`~10^2–10^3 M^-1 s^-1`) | **Moderate** | **Moderate** (ester bond hydrolyzes at alkaline pH / prolonged storage) | **High** (IP overlap + ester hydrolysis) |
| **Track D** | **Canonical Peptide Tag + Electrophile-Armed Catcher** (BindCraft/BoltzGen mini-binder + SuFEx/FSY or chemical warhead) | **Mixed** (UAA/FSY encumbered by UCSF `WO2021/102624A1`; chemical warhead requires dual-labeling) | **Low–Moderate** (covalent step typically slower than diffusion-limited isopeptide) | **High** (BindCraft/BoltzGen can target short linear or loop peptides) | **Low–Moderate** (risk of off-target crosslinking to antibody Lys/His/Tyr + dye/warhead dual-conjugation complexity) | **High** (off-target labeling & reagent instability) |

### Recommended Strategic Path
1. **Primary Track (Track A + Track C Hybrid):** Mine **unpatented, low-identity (`< 20–25%` to `2X5P` / `2WW8`) CnaB/CnaA domains** (`9IFR` CLIPPER, `3HTL` SpaA, `4HSQ` SpaD D2/D3, `3KPT` BcpA, `2F68` Cna B-repeats, plus `Isopeptor` AFDB hits from non-streptococcal genera), test natural N-/C-strand splits **AND** generate sequence-divergent **LigandMPNN/ProteinMPNN (`< 20%` identity)** Catcher+Tag variants preserving the catalytic triad + hydrophobic cage, orienting the **Tag to carry Lys or Asp** (avoiding Asn/glycosylation risks in CHO antibodies) and engineering a **Cys-free + 1 distal Cys Catcher (~10–12 kDa)**.
2. **Co-Design Option for Loop Insertion:** Scaffold a short $\beta$-hairpin turn variant (analogous to DogTag topology on a non-RrgA, non-CnaB2 parent) if internal-loop antibody tagging is required alongside N-/C-termini.
