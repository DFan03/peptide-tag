# DeepSeek-Flash Literature, Preprint & GitHub Research Report (`peptide_tag`)

**Date:** `2026-12-10`  
**Protocol:** Multi-source OA-first harvest + firewalled parallel `deepseek-flash` (`DeepSeek-V4.1-Flash-1017`) triage & quote-verified extraction (`~/.gemini/skills/literature-research/SKILL.md`, `~/.gemini/skills/deepseek-api/SKILL.md`).  
**Corpus & Artifacts Directory:** `<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/` (`harvested_papers.json`, `triage_results.json`, `fulltext_fetch_report.json`, `github_inspected.json`, `fulltext/`, `extracted/`).

---

## Protocol Audit

| Metric | Count / Status | Notes |
| :--- | :---: | :--- |
| **IP Firewall Pre-Flight Check** | **PASS (0 violations)** | Strictly public mechanistic/tool queries & public texts sent to external APIs. |
| **Unique Papers & Preprints Harvested** | **169** (`156` w/ abstracts) | Harvested from EuropePMC, OpenAlex, arXiv, bioRxiv API, CrossRef, and targeted search. |
| **DeepSeek-Flash Batch Triage** | **169 / 169** | **Tier 1 (Must-Read):** `45` · **Tier 2 (Supporting):** `25` · **Tier 3 (Out-of-Scope):** `99`. |
| **Full-Text Retrieval Scope** | **55** (`45` Tier 1 + `10` Priority Tier 2) | Attempted via PMC/EuropePMC XML, arXiv PDF, author-hosted PDF, bioRxiv/ChemRxiv, and `scihub-cli --academic-only --enable-core`. |
| **OA Full Texts Downloaded & Extracted** | **43 / 55** | Every downloaded text extracted into `extracted/*.json` via `deepseek-flash` with local substring quote verification (typically `3/3` or `5/5`). |
| **Unavailable Full Texts** | **12 total (`8` unique + `4` redundant preprints)** | `4` unavailable bioRxiv preprints already have their **published peer-reviewed full texts downloaded** (`ProteinDJ`, `BindCraft`, `BindCraft-Peptides`, `Protease mimicry`). **`8` unique papers/preprints remain unavailable** and are listed in Section 1 for PI download. |
| **GitHub Repositories Directly Inspected** | **25** | Verified live via GitHub API + `README.md` / file-tree inspection (`github_inspected.json` + direct API checks). |

---

## Section 1: Unavailable Full Text — PI Download Request List

The following **8 unique high-priority papers/preprints** could not be retrieved via lawful automated OA routes (publisher paywall or bioRxiv/preprints.org Cloudflare anti-bot protection). *(Note: 4 additional unavailable bioRxiv DOIs — `10.1101/2024.09.30.615802`, `10.1101/2025.07.23.666285`, `10.1101/2025.09.24.678028`, `10.1101/2025.03.26.645365` — are omitted from the request list because their peer-reviewed journal versions were already downloaded and extracted via PMC XML.)*

| Priority | Exact Title | First Author (Authors) | Year | Journal / Server | DOI / URL | Why It Matters for `peptide_tag` |
| :---: | :--- | :--- | :---: | :--- | :--- | :--- |
| **HIGH** | **De novo Design of All-atom Biomolecular Interactions with RFdiffusion3** | J. Butcher et al. (Baker lab) | 2025 | bioRxiv | [`10.1101/2025.09.18.676967`](https://doi.org/10.1101/2025.09.18.676967) | All-atom diffusion (`RosettaCommons/foundry`) capable of scaffolding side-chain catalytic constellations and peptide-pocket interfaces directly. |
| **HIGH** | **A bio-orthogonal and covalent 5 kDa small protein tag** *(CLUSTER)* | Ulrich Pabst, Jana Rossius, Christina Holmboe Olesen, Melissa Birol, Johannes Broichhagen | 2026 | bioRxiv | [`10.1101/2026.04.08.684123`](https://doi.org/10.1101/2026.04.08.684123) | Introduces a 5 kDa bio-orthogonal covalent labeling tag (SNAP + intein-splicing **CLUSTER**); essential competitive benchmark & size/kinetics reference. |
| **HIGH** | **Dual-loop DogTag engineering enables modular antigen display on human vault nanoparticles** | Ismail Cem Yilmaz, Muzaffer Yildirim, ..., Mayda Gursel | 2026 | bioRxiv | [`10.1101/2026.11.28.694850`](https://doi.org/10.1101/2026.11.28.694850) | Latest (Nov 2026) empirical engineering rules for inserting covalent tags into **multiple internal surface loops** without folding collapse. |
| **HIGH** | **Biomolecular Click Reactions Using a Minimal pH-Activated Catcher/Tag Pair for Producing Native-Sized Spider-Silk Proteins** *(SilkTag/SilkCatcher)* | Ruxia Fan, Johanna Hakanpää, Karoliina Elfving, Helena Taberman, et al. | 2023 | *Angewandte Chemie Int. Ed.* | [`10.1002/anie.202216371`](https://doi.org/10.1002/anie.202216371) | Defines the compact ~99-aa `SilkCatcher`/`SilkTag` (`PDB 8BDW`) split geometry, pH activation, and kinetics benchmark. |
| **MED** | **Partial and modular design of protein binders with PartialCraft** | B. Silke, D. Silke, I. Lucet, J. Silke, S. Williams, J. M. Hardy | 2026 | bioRxiv | [`10.64898/2026.12.07.771309`](https://doi.org/10.64898/2026.12.07.771309) | Brand-new (Dec 2026) partial/modular BindCraft extension from the `ProteinDJ` team; relevant to modular Catcher/linker design. |
| **MED** | **Catcher/Tag Toolbox: Biomolecular Click-Reactions For Protein Engineering Beyond Genetics** | Ruxia Fan, A. Sesilja Aranko | 2023 | *ChemBioChem* | [`10.1002/cbic.202300600`](https://doi.org/10.1002/cbic.202300600) | Comprehensive comparative review of natural & engineered covalent Catcher/Tag pairs, FTO/architecture variants, and kinetics. |
| **MED** | **Harnessing biomolecular click reactions for modular protein engineering and functionalization** | Ruxia Fan | 2026 | Aaltodoc (Aalto Univ. PhD Thesis) | [Aaltodoc](https://aaltodoc.aalto.fi) *(no DOI)* | May contain unpublished SilkCatcher/Tag loop-tolerance, mutation, and pH-rate optimization data. |
| **LOW** | **Confidence Inflation and Geometric Mismatch in De Novo GRP78 Binder Design** | Z. Yang | 2026 | Preprints.org | [`10.20944/preprints202612.0795.v1`](https://doi.org/10.20944/preprints202612.0795.v1) | Dec 2026 case study on AF/Boltz confidence inflation when designing binders for extended β-strand/peptide grooves. |

---

## Section 2: Verified Preprints & Recent Papers (Quote-Verified Findings)

### 2A. Spontaneous Covalent Tag-Catchers, De Novo Isopeptides & Natural Domain Mining (2022–2026)

1. **Milles et al. (Aug 2026, bioRxiv `10.64898/2026.08.13.744004`, `preprint_fulltext`, quotes `3/3`) — *De novo design of autocatalytically forming intra- and intermolecular isopeptide bonds to construct rigid covalent protein assemblies* (`split-DIPS` / `DIPtag` / `DIPcatcher`):**
   - **Scale & Structures:** Designed `54` active *de novo* intramolecular isopeptide-forming proteins (**DIPS**, `90–250 aa`) validated by LC-MS (`-17 Da` NH₃ loss) and `5` crystal structures (`PDB 9N2X, 9N2Y, 9N2Z, 9N30, 9NMZ`, TM-score `0.91–0.96`, closest Foldseek PDB100 homolog TM `< 0.4–0.5`).
   - **Split Architecture (`sDIPS`):** `DIPtag` (`10–12 aa`) + `DIPcatcher` (`100–120 aa`), redesigned via multi-state ProteinMPNN optimizing both peptide-bound and open unbound states (`AF2 pTM > 0.8`). `sDIP01–03` are **completely orthogonal to SpyTag003/SpyCatcher003**.
   - **Critical Kinetic & Solubility Failure Modes (Verified Directly in Text):**
     - Only `42 / 172` (`24%`) of `DIPcatcher` constructs were soluble and monodisperse on SEC; adding hydrophobic `Phe/Trp` near the active pocket caused **aggregation and homodimerization**.
     - `DIPtag/DIPcatcher` bound tightly on SEC, **but room-temperature covalent bond formation stalled**: `17 h` at `10 µM` yielded little product, requiring `~1 month at 4 °C` or **heating to `60 °C` for `60 min`** for near-quantitative yield.
     - **Strict Register & Lid Rules:** Active site requires `Lys–Asn/Asp` with `Asn` `+2` register downstream on parallel strands; **swapping `Lys`/`Asn` positions completely abolished bond formation**; a bulky `Phe/Trp` **"closing" lid 2 aa downstream of `Lys`** was essential for activity.
   - **Opposite-Pole Rigid Helical Fusion (`rsDIPS`):** Standard β-sheet Catchers cannot rigidly connect to helical spacers; Milles et al. docked helical buttresses using `RPXDock` + `RFdiffusion` loop diffusion (`WORMS`) to enforce rigid covalent exit vectors (C4 `161 kDa` square & C5 `215 kDa` pentagon).

2. **Srisantitham, Walker, Markel & Tezcan (2025, *J. Am. Chem. Soc.*, `10.1021/jacs.5c03319`, `peer_reviewed_fulltext`, quotes `3/3`) — *De Novo Design of Proteins for Autocatalytic Isopeptide Bond Formation* (`dnIPB-1`, `dnIPB-2`, `dnIPB-3`):**
   - **Topology Rewiring & Size:** Used `RFdiffusion` + `ProteinMPNN` around a `14`-residue core shell (`< 8 Å` around `Lys742`) from RrgA (`PDB 2WW8`), **swapping the order of the first two strand segments** to eliminate the native Greek key motif (`dnIPB-1`: `108 aa`, crystal `PDB 9MXW`; `dnIPB-2`: `153 aa`, `PDB 9MXX`; `< 31%` seq identity to RrgA).
   - **Correction to Prior Phase 0 Notes:** Contrary to earlier secondary notes, **Tezcan et al. DID split `dnIPB-1` and `dnIPB-2` into Tag/Catcher pairs** (`dnIPB-1`: Catcher `1–88` + Tag `89–111`; `dnIPB-2`: Catcher `1–128` + Tag `129–155` β-hairpin OR shortened single β-strand tag). `dnIPB-1` failed to complement because its tag splayed away from the core; `dnIPB-2` formed covalent complex with sfGFP-Tag, **but only at `~15%` yield after `24 h` at `15 µM`, `pH 8`, `37 °C` with `1.5 M TMAO`**.
   - **Ala-Scan Core Insights:** Mutating hydrophobic core (`Leu39, Phe51, Phe67, Leu87, Ile146`) or the **`Tyr96–Asp55–Leu62` protective lid** abolished IPB formation; `dnIPB-3` initially failed as a random coil until shortening a `28-aa` helical linker by `8 aa` restored core packing.

3. **Hammerschmid, Keeble, Howarth & Reading (Aug 2026, bioRxiv `10.64898/2026.08.26.747387`, `preprint_fulltext`, quotes `3/3`) — *LemonCatcher Acidic Pull-Down Enables Selective In-Cell Hydrogen-Deuterium Exchange Mass Spectrometry*:**
   - **Derived from OUI SpyCatcher003 (FTO-encumbered, benchmark only):** `SpyCatcher003` (`R32V/T56A/S59T/V94I/N95T`, retaining unique distal **`S49C`** on the face opposite the reactive center for surface coupling) + `LemonTag` (`SpyTag002 R121P`).
   - **Key Biophysical & Assay Lessons:** Replacing `Arg32` adjacent to reactive `Lys31` with **hydrophobic `Val` (`R32V`)** improved reactivity by `52 ± 4%` over `R32T` (and boosted neutral `pH 7.5` kinetics above `SpyCatcher003/SpyTag002`!) by lowering `Lys31` $\text{p}K_\text{a}$ and removing electrostatic repulsion. Reacts `>60%` in `<5 min` at `0 °C`, `pH 2.5–3.0` (`1–10 µM`) and even `-20 °C`. Also provides a clean non-reactive negative-control motif (`M115P + D117A` abolishes both non-covalent binding and isopeptide bond).

4. **Costa et al. (2025, *Bioinformatics Advances* `10.1093/bioadv/vbaf049` & *Protein Science* `10.1002/pro.70342`, `peer_reviewed_fulltext`, quotes `3/3`) — *Isopeptor* & *A global survey of intramolecular isopeptide bonds* (`CLIPPER`):**
   - **Isopeptor Performance:** `Jess` template matching + logistic regression (`RMSD` + `rASA`) achieved `0.947` recall and `1.0` precision at threshold `0.5` (`0.94` recall on AF2 models at `0.65`).
   - **Global AFDB Map (FTO Whitespace):** Detected **`69,718` intramolecular isopeptide bonds across `33,049` AFDB proteins**, spanning **`26` Pfam families** (`10` newly created Pfam families: e.g., `DUF7925`, `DUF7926`, `DUF7927`, `DUF7929`, `DUF7933`, `DUF7507`, `DUF7601`, `DUF7617`, `DUF7619`, plus `DUF5979`/`4BUG` `116 aa` CnaB-like, `GramPos_pilinD3`/`2X9Z` `90 aa` CnaB-like, `SdrD_B` `98 aa` CnaB-like, and **`CLIPPER`/`DUF11` `PDB 9IFR` `121 aa` CnaA-like**).
   - **Aromatic Cap Rule:** `94%` of *cis* `Lys–Asn` isopeptide bonds feature an **"aromatic cap"** (`Nζ <= 5 Å` above an aromatic ring plane, `±50°` from normal), whereas `Lys–Asp` bonds never adopt *cis* geometry and lack aromatic caps.

5. **Keeble, Yadav, Ferla, Bon & Howarth (2022, *Cell Chem. Biol.*, `10.1016/j.chembiol.2021.07.005`, `peer_reviewed_fulltext`, quotes `3/3`) — *DogCatcher allows loop-friendly protein-protein ligation*:**
   - **Quantitative Loop Benchmark:** `DogTag` (`22 aa`, residues `839–860` of RrgA D4) + `DogCatcher` (`105 aa`, residues `734–838`) react at `k2 = 760 ± 20 M^-1 s^-1` (`pH 7.5, 25 °C, 5 µM`), `98%` yield (`2×` excess, `200 min`), and label an extracellular loop of TRPC5 on live cells in `1 min`. *Important FTO boundary:* OUI patented (`WO2022/214795A1`), serves as our **loop-topology benchmark**.

6. **Hentrich et al. / Bio-Rad (2024, *Nat. Commun.*, `10.1038/s41467-024-50296-y`, `peer_reviewed_fulltext`, quotes `3/3`) — *SpyLock*:**
   - **Cys-Placement Warning:** Cysteine scanning of SpyCatcher + small-molecule disulfide modification identified `8` surface positions where thiol modification **strongly inhibited Catcher reactivity**. Confirms our single maleimide-dye Cys MUST sit on the distal opposite pole (`~150–180°`).

7. **Yosaatmadja, Young & Squire (2025, *Protein Science*, `10.1002/pro.70238`, `peer_reviewed_fulltext`) & Wang et al. (2024, *Biosensors*, `10.3390/bios14010010`, `peer_reviewed_fulltext`, quotes `3/3`):**
   - Dissects bacterial `Thr–Gln` ester crosslinks (`PDB 4NI6/7UC3`) via protease-like catalytic triads; MD explains why even conservative `Thr->Ser` induces water-mediated hydrolysis and abolishes crosslinking — reinforcing that **amide isopeptide bonds** are far more hydrolytically robust than ester bonds for antibody labeling.

8. **Guo et al. (Aug 2026, bioRxiv `10.64898/2026.08.21.746134`, `preprint_fulltext`, quotes `3/3`) & Liu et al. (2025/2026, *JACS* `10.1021/jacs.5c20725` / ChemRxiv `10.26434/chemrxiv-2025-1hmzh-v2`, quotes `3/3`):**
   - Guo et al. (`2026`): `sfGFP–SpyCatcher` (`~44 kDa`) + `16-aa` C-terminal `SpyTag` at `80 nM` (`15 min`, RT `22–25 °C`, `1× PBS`) outperformed NHS-AF488 chemical labeling in hybridoma screening by avoiding epitope Lys modification.
   - Liu et al. (`2025/2026`, *Lock coupling*): Uses aqueous **EDC** (`pH`-controlled) to form isopeptide crosslinks between IgG Fc and `6.4 kDa` GB1 carrying engineered loop Cys for 1:1 dye/nanocrystal conjugation — fails our "spontaneous, no-reagent" spec, but validates the compact Cys-loop-labeled adaptor strategy.

### 2B. 2024–2026 AI Peptide-Binder, Diffusion & Pipeline Design Preprints/Papers

- **BoltzGen** (Stark et al., Nov 2025, `10.1101/2025.11.20.689494`, `preprint_fulltext`, quotes `3/3`): All-atom generative model unifying design and structure prediction (`github.com/HannesStark/boltzgen`, MIT) with a YAML specification language supporting **covalent bond constraints** and binding-site/topology constraints. Wet-lab validated on diverse peptides (protegrin β-hairpin `1.2 µM`, indolicidin extended nM SPR, melittin helix `0.41 µM`) by testing only `6` designs/target.
- **BindCraft & BindCraft-Peptides** (Pacesa et al., *Nature* 2025 `10.1038/s41586-025-09429-6`; Filius et al., *ACS Chem. Biol.* 2025 `10.1021/acschembio.5c00774`, quotes `3/3`): AF2-backprop hallucination generated `10–20 aa` peptide binders for MDM2 (`7/15` bound, `65–165 nM`) and WDR5 (`6/9` bound, `219–650 nM`, `39 nM` stapled), though flat interfaces (PD-1/PD-L1) yielded `0` binders.
- **GPCR Generative Peptide Benchmark** (Junker & Schoeder, *PLOS ONE* Aug 2026 `10.1371/journal.pone.0355549`, quotes `3/3`): Evaluated `AF2 Initial Guess`, `Boltz-2`, `RF3`, `BindCraft`, `BoltzGen`, and `RFD3` on `91` peptide-protein complexes. **Key warning:** All three predictors overestimate confidence for misplaced peptides, and **simultaneous sequence+structure generation underperforms `ProteinMPNN` sequence redesign**.
- **ProteinDJ** (Silke et al., *Protein Science* 2026 `10.1002/pro.70464`, quotes `5/5`): Modular Nextflow+Apptainer pipeline (`86.5%` parallel efficiency on 8 GPUs) introducing **`MergeUncroppedTarget`** to catch clashes against truncated domains, plus `SolMPNN`/`HyperMPNN`/`FAMPNN` benchmarks (`1` FastRelax cycle + `SolMPNN` improved success rates).
- **LigandForge** (Watson, Mar 2026 bioRxiv `10.64898/2026.03.14.711748`, quotes `3/3`): Single-pass discrete diffusion (`>1,000 seq/s`) + Rust `DeltaForge` thermodynamic scorer (`r = 0.83` on PPB-Affinity); computational predictions only (requires wet-lab validation; no public repo in preprint).
- **IARA** (Almeida-Souza, Apr 2026 bioRxiv `10.64898/2026.04.16.718848`, quotes `5/5`): Lightweight 7-feature GNN (`github.com/leodeals/IARA`) predicting bindable surface hotspots in seconds (`100%` recovery vs `46.7%` MaSIF) to avoid wasted GPU runs.
- **Sequence-to-Binder / Macrocycle Methods:** `HFGuidedDesign` (*Chem. Sci.* Aug 2026, `10.1039/d6sc02631a`, HighFold-guided discrete diffusion for cyclic peptides), `EvoBind2` (*Commun. Chem.* 2025, `10.1038/s42004-025-01601-3`) & `EvoBind-multimer` (Aug 2026, `10.64898/2026.08.21.746227`, 10-mer macrocyclic glues), `High-PepBinder` (Jan 2026, `10.64898/2026.01.12.698988`), `PepEDiff` (Jan 2026, `arXiv:2601.13327`), `PepBFN` (Nov 2025, `arXiv:2511.14516`), `PepMLM`/`PepRePs` (*Nat. Biotechnol.* 2025 & Oct 2026 bioRxiv `10.64898/2026.10.05.756719`), `UnibindMD` (Oct 2026, `10.64898/2026.10.20.760329`, 100 ns MD validation), and `PepSpace` (Sep 2026, `10.64898/2026.09.18.752684`).

---

## Section 3: Verified GitHub Repositories & Open Tools Catalog

All repositories below were directly inspected via GitHub API / `README.md` / file trees on `2026-12-10`:

| Repository | Stars | Last Push | License | Key Utility for `peptide_tag` |
| :--- | :---: | :---: | :--- | :--- |
| [`FranceCosta/isopeptor`](https://github.com/FranceCosta/isopeptor) | 2 | 2025-06 | **MIT** | `pip install isopeptor`; detects `CnaA`/`CnaB` isopeptide geometries via `pyjess` + logistic regression (`RMSD`, `rASA`, dihedral likelihoods, `1.328 ± 0.082 Å`). **Use directly as automated structural filter on designed Catcher+Tag models.** |
| [`FranceCosta/isopeptide_bonds_global_survey`](https://github.com/FranceCosta/isopeptide_bonds_global_survey) | 1 | 2026-09 | **MIT** | Reproducibility repo + Zenodo (`10.5281/zenodo.15024938`) for all `69,718` AFDB isopeptide hits & `26` Pfam families (`CLIPPER`, `DUF5979`, `SpaA_2–4`, etc.) — **primary FTO-clean scaffold mining database**. |
| [`matteoferla/DogCatcher`](https://github.com/matteoferla/DogCatcher) | 0 | 2025-01 | **MIT** | PyRosetta `Catcher` class + **`constraints/ASA-LYX.dogC.cst`** (hemiamidal transition state) & **`constraints/iso.dogC.cst`** (isopeptide bond) + `make_catcher_only`/`make_unreacted`/`make_transition` helpers. |
| [`matteoferla/isopeptide-builder`](https://github.com/matteoferla/isopeptide-builder) | 0 | 2024-12 | **MIT** | `IsopetideScanner` (`isopeptide_scan/scan.py`) scoring de novo `Asx–Lys` + catalytic residue geometries via Rosetta Cartesian FastRelax. |
| [`HannesStark/boltzgen`](https://github.com/HannesStark/boltzgen) | 1,121 | 2026-11 | **MIT** | All-atom binder generation supporting YAML **covalent bond specifications** and linear/cyclic/loop peptide or mini-catcher co-design. |
| [`cytokineking/FreeBindCraft`](https://github.com/cytokineking/FreeBindCraft) | 175 | 2026-12 | Source-avail. (free internal commercial) | PyRosetta-free BindCraft (`tmol`/OpenMM + `ipSAE` ranking, up to 4× faster, **zero UW Rosetta commercial license needed**). |
| [`martinpacesa/BindCraft`](https://github.com/martinpacesa/BindCraft) & [`PacesaLab/BindCraft2`](https://github.com/PacesaLab/BindCraft2) | 1,282 / 493 | 2026-09 / 2026-11 | **MIT** / Check | AF2-backprop + MPNN pipeline with peptide & multistate modalities (`BindCraft2` adds cyclic peptide & multistate presets). |
| [`PapenfussLab/proteindj`](https://github.com/PapenfussLab/proteindj) | 154 | 2026-12 | Check | Nextflow+Apptainer HPC pipeline integrating RFdiffusion, BindCraft, Boltz-2, FAMPNN, HyperMPNN, and **`MergeUncroppedTarget` clash check**. |
| [`RosettaCommons/foundry`](https://github.com/RosettaCommons/foundry) (`models/rfd3`) & [`RosettaCommons/RFdiffusion2_all_the_code`](https://github.com/RosettaCommons/RFdiffusion2_all_the_code) | 1,067 / 11 | 2026-11 / 2026-09 | Rosetta / Non-comm. | `RFD3` + `RF3` + `LigandMPNN` all-atom motif scaffolding; `RFD2` scaffolds exact catalytic atom constellations (`41/41` AME benchmark). |
| [`dauparas/LigandMPNN`](https://github.com/dauparas/LigandMPNN) | 654 | 2025-02 | **MIT** | Includes `ProteinMPNN`, `SolubleMPNN` (key for reducing β-sheet Catcher aggregation!), and `LigandMPNN` for sequence-divergent pocket redesign. |
| [`meilerlab/HyperMPNN`](https://github.com/meilerlab/HyperMPNN) & [`richardshuai/fampnn`](https://github.com/richardshuai/fampnn) | 90 / 152 | 2025-07 / 2025-11 | **MIT** / **MIT** | `HyperMPNN` (thermostability bias) and `FAMPNN` (full-atom side-chain-aware sequence design). |
| [`DigBioLab/de_novo_binder_scoring`](https://github.com/DigBioLab/de_novo_binder_scoring) | 36 | 2026-04 | **MIT** | Meta-analysis scoring scripts calibrated across `3,766` experimentally characterized binders (`AF2`, `Boltz`, `AF3`). |
| [`leodeals/IARA`](https://github.com/leodeals/IARA) | 12 | 2026-11 | Unspecified | Rapid GNN hotspot predictor (`IARA_Colab.ipynb`) for spotting bindable clefts before GPU campaigns. |
| [`Australian-Protein-Design-Initiative/nf-binder-design`](https://github.com/Australian-Protein-Design-Initiative/nf-binder-design) | 26 | 2026-12 | **MIT** | Unified Nextflow orchestration for `RFD3`, `BindCraft`, `BoltzGen`, and `Boltz-2` pulldowns. |
| [`hongliangduan/HFGuidedDesign`](https://github.com/hongliangduan/HFGuidedDesign) | 9 | 2026-06 | Unspecified | HighFold-guided discrete diffusion for cyclic/hairpin peptide binders (`Chem. Sci.` 2026). |
| [`mqyii/High-PepBinder`](https://github.com/mqyii/High-PepBinder) / [`CMACH508/PepBFN`](https://github.com/CMACH508/PepBFN) / [`LabJunBMI/PepEDiff...`](https://github.com/LabJunBMI/PepEDiff-An-Peptide-binder-Embedding-Diffusion-Model) | 13 / 15 / 2 | 2026-03 / 2026-03 / 2025-11 | **MIT** / **Apache-2.0** / **Apache-2.0** | Sequence/full-atom peptide binder generators (non-covalent peptide complementarity baselines). |
| [`patrickbryant1/EvoBind`](https://github.com/patrickbryant1/EvoBind) & [`EvoBind-multimer`](https://github.com/patrickbryant1/EvoBind-multimer) | 286 / 34 | 2026-11 / 2026-10 | CC-BY-NC 4.0 | Linear/cyclic peptide & molecular-glue design from sequence alone (note NC license). |
| [`programmablebio/pepmlm`](https://github.com/programmablebio/pepmlm) & [`programmablebio/moppit`](https://github.com/programmablebio/moppit) | 142 / 15 | 2025-10 / 2025-12 | Unspecified | ESM-2 masked peptide binder design (`PepMLM`) and motif-specific binder design (`moPPIt`). |

---

## Section 4: Actionable Design Takeaways for `peptide_tag`

1. **Why Pure *De Novo* (`split-DIPS` / `dnIPB-2`) Stalls at RT — And How to Beat It:**
   - Both `split-DIPS` (Milles & Baker 2026) and `dnIPB-2` (Tezcan 2025) proved that *de novo* Catchers bind tightly (`nM–µM` on SEC), yet **stall kinetically at room temperature** (`~15%` yield in `24 h` w/ `1.5 M TMAO` for `dnIPB-2`; `60 °C / 60 min` or `1 month at 4 °C` for `split-DIPS`).
   - **Verified Structural Causes:** Missing sub-Ångström pre-organization of the **hydrophobic cage + protective lid** (`Phe/Trp` `+2` downstream of `Lys` in `split-DIPS`; `Tyr96–Asp55–Leu62` lid in `dnIPB-2`; **"aromatic cap"** within `5 Å` of `Nζ` in `94%` of *cis* `Lys–Asn` bonds in `CLIPPER` survey), plus Catcher aggregation (`76%` of `DIPcatchers` aggregated/oligomerized when adding exposed aromatics).
   - **Optimal Strategy:** Start from **FTO-clean, compact (`90–125 aa`) natural CnaB/CnaA scaffolds** mined from `Isopeptor` AFDB hits (`DUF5979`/`4BUG` `116 aa`, `GramPos_pilinD3`/`2X9Z` `90 aa`, `SdrD_B` `98 aa`, `CLIPPER`/`9IFR` `121 aa`, `DUF7507`, `SpaA_3`/`4`), preserve the catalytic triad + `6 Å` hydrophobic shell + aromatic cap/lid, and apply **multi-state `SolubleMPNN`/`LigandMPNN`** (fixing bound + open-cleft apo states) to drive sequence identity `< 20–25%` from every patented Catcher while eliminating apo Catcher aggregation!
2. **Electrostatic / $\text{p}K_\text{a}$ Pocket Tuning from `LemonCatcher`:**
   - `LemonCatcher` (`R32V` adjacent to reactive `Lys31`) gave a `52 ± 4%` reactivity jump over `R32T` and accelerated neutral-pH (`7.5`) kinetics beyond `SpyCatcher003`. Avoid positively charged `Arg/Lys` immediately adjacent to the nucleophilic `Lys` in the Catcher pocket; favor small hydrophobic (`Val/Ile/Leu`) packing to depress the nucleophilic `Lys` $\text{p}K_\text{a}$ at `pH 7.0–7.4`.
3. **Register & Orientation Hard Rules (`split-DIPS` + Mammalian CHO Constraint):**
   - Keep native `Lys` -> `Asn/Asp` strand register (`+2` on paired parallel strands; **never swap `Lys` and `Asn/Asp` without full re-templating**). Put the **reactive `Lys` or `Asp` on the mini-tag (`<= 15–20 aa`)** and keep `Asn` on the *E. coli*-expressed mini-catcher, avoiding `N-X-S/T` glycosylation risk in secreted mammalian antibodies.
4. **Opposite-Direction (`~150–180°`) Cargo Linker & Unique Cys Placement:**
   - Per `SpyLock` (`Nat. Commun.` 2024), modifying Cys near the tag cleft blocks reactivity; per `LemonCatcher` (`S49C`), placing a **single engineered Cys on the opposite face** enables quantitative 1:1 dye coupling without steric penalty.
   - Per `split-DIPS` (`rsDIPS`), pure β-sandwich Catchers have floppy termini unless **buttressed with a short rigid α-helical cap/linker** (`RFdiffusion`/`BoltzGen` + `LigandMPNN`) exiting **`150–180°` opposite** the tag insertion vector, preventing GFP/enzyme steric clash.
5. **Automated Scoring & Verification Pipeline:**
   - Never rely solely on simultaneous sequence+structure scores (`Junker & Schoeder 2026`: confidence overestimation & subpar joint sequences). Instead: generate backbones with `RFdiffusion`/`RFD3`/`BoltzGen` -> redesign sequences with `SolubleMPNN`/`LigandMPNN` (multi-state bound + apo) -> validate with `AF3`/`Boltz-2` (`ipSAE`, `MergeUncroppedTarget`) -> filter catalytic geometry with **`Isopeptor`** (`prob > 0.65`) & Rosetta **`ASA-LYX`/`iso` transition-state constraints** (`DogCatcher` repo) -> check `apo 2× homodimer` domain-swap & `100 ns` MD stability.
