# Scout Brief: Google Antigravity Blog — "Gemini extends the reach of protein structure prediction"

- **Source URL:** `https://antigravity.google/blog/gemini-extends-protein-structure-prediction/` (fetched 2026-12-16; published Dec 15, 2026 by Pengfei Tian, Sukhdeep Singh, Lucy Colwell)
- **Code / Preprint / Repo Availability:** **None released.** There is no linked GitHub repository, arXiv/bioRxiv preprint, technical report PDF, or downloadable workflow/API in the post (only links to the Google Antigravity product download, the Nov 10, 2026 Gemini 4 Carbon + `/swarm` post, and `mailto:lcolwell@google.com`).

---

## 1. Method and Main Results

### Method: Agentic Upstream Data Curation & Subcomplex Assembly Around Unmodified AF3
The system does **not** modify AlphaFold 3 (`AF3`) neural weights (`"Without modifying AF3’s neural weights, an autonomous swarm of Gemini agents formulates biological and geometric hypotheses and iterates through modular Python scripts"`). Instead, a Gemini **Orchestrator Agent** diagnoses the bottleneck of each target and dispatches specialist agents in a closed loop (`Figure 3`):

1. **Part 1 — Evolutionary MSA Agents (3 specialized strategies):**
   - **Orphan Fold Bridging (`T1331`):** Mines specialized/petabase sequence archives (`Phaeoexplorer` brown-algal genomes + `Logan SRA`) to recover 9 rare relatives (lifting first-round AF3 to `pLDDT 92`), then uses `Foldseek` on AF3's predicted 3D structures against predicted-structure databases (`AFDB50`, `MGnify-ESM30`) plus anchored metagenomic sequence search to add `>500` distant homologs—fed back **strictly as aligned amino-acid sequences in the MSA (`"not as 3D folding templates"`)**.
   - **Full-Length MSA Curation (`T2421`, `T2417`, `T2406`):** Prunes short fragments (`30% → 0.3%` in `T2421`; `~96% → 47%` in `T2417`; `50% → 22%` in `T2406`), enriches full-span/high-coverage (`>=75%`) orthologs from environmental HMMs, full-BFD/UniRef90/MGnify, `Logan SRA` contigs, translated viral genomes, and six-frame genomic translations. Crucially, for oligomeric/two-domain targets (`T2421`, `T2406`), Gemini **explicitly withheld single-chain structural (`Foldseek`) hits** so monomers with different symmetries would not blur inter-chain or inter-domain interfaces. In `T2417`, it also updated template selection (`<= 2026-01-01`) to displace two unrelated linker-spanning template fragments (PDB `3OAI`, `5H5T`).
   - **Syntenic Clade Unmixing (`H2423`, `H2422`):** Uses biological knowledge that interacting `SLPL` and `SLPH` chains arise from a single precursor gene (`slpA`) before surface cleavage. Searches gut metagenomes and genomic catalogs for intact full-length precursors spanning the deleted `D2` region to lock in exact 1:1 cognate partner pairs (`53` pairs in `H2423`; `51` pairs in `H2422`), then prunes paralogs and rebalances severe depth asymmetry (`~25–30` `SLPL` vs `~15,000` `SLPH`, `~500:1`, pruned to `29` unique `SLPL` and `86` unique full-span `SLPH` in `H2422`) with **zero PDB templates**.
2. **Part 2 — Symmetric Assembly Agent (`T2404`, 17-chain 4,471-aa pore):**
   - Leaves the baseline MSA untouched. Tests smaller subcomplexes (`4`, `6`, `8` chains) and selects the **4-chain interior sector (`A4`)**, which gives the highest interface confidence (`ipTM 0.78`, vs `0.74` for 6-chain and `0.50` for 8-chain) while shielding two interior subunits from edge-boundary artifacts.
   - Measures the rigid-body screw transformation between interior subunits (`~20.0–21.2°` rotation vs ideal `360/17 = 21.18°`; `~64.5 Å` helical pitch < `~69.6 Å` subunit axial height → spiral would self-clash), concludes it forms a closed planar ring, masks flexible terminal loops (`pLDDT < 70`), and propagates the interior interface around the 17-fold axis.
3. **Step 3 — Closed-Loop Critique:**
   - Evaluates focal interface confidence, cross-seed consistency, disorder-aware sample ranking, and clash-free 3D geometry, iterating hypotheses if uncertainty remains.

### Benchmarks & Main Results
- Evaluated **post-submission** (after the CASP17 submission window; not formally entered) on **15 CASP17 targets** with experimental coordinates released as of November 29, 2026 (`Figure 1`: 4 monomers + 11 multimers; Baseline AF3 did not submit `H2424`), plus the blind 17-chain `T2404` (`Cap19`, 4,471 aa) without released ground truth.
- **6 highlighted Part 1 targets (Baseline AF3 → Agent + AF3, verified from text + video `aria-label`s):**
  - `T1331` (brown-algal terpene synthase 5AT, A1 273 aa): TM-score `0.40 → 0.98` (RMSD `14.9 Å → 1.0 Å`)
  - `T2421` (archaeal virus gp12 homotrimer A3, 178 aa/chain): TM-score `0.66 → 0.92` (RMSD `15.2 Å → 3.4 Å`)
  - `T2417` (archaeal arm-swapped homotrimer A3, 249 aa/chain): TM-score `0.64 → 0.97` (RMSD `19.0 Å → 1.6 Å`)
  - `H2423` (*C. difficile* R20291 `SlpA4del` A2B2): TM-score `0.39 → 0.97` (RMSD `25.8 Å → 2.2 Å`)
  - `H2422` (*C. difficile* Ox247 compact SlpA A2B2): TM-score `0.34 → 0.92` (RMSD `29.9 Å → 3.5 Å`)
  - `T2406` (*Bacteriovorax stolpii* two-domain homodimer A2, 479 aa/chain): TM-score `0.86 → 0.98` (RMSD `5.6 Å → 1.6 Å`)
- **Other targets visible in `Figure 1`:**
  - Already well-predicted by Baseline AF3 (`T1407`, `T1372`, `T1378`, `T2416o`, `T2393o`) remain comparable (`~0.90–0.98`).
  - `T2440o` moves slightly (`~0.67 → ~0.70`); `T2464v2o` (`~0.28 → ~0.24`) and `T2464v1o` (`~0.24 → ~0.32`) remain low; `H2424` (`C1D3`, Baseline `N/S`) reaches `~0.81`.
  - *(Note: External news summaries report mean TM-score `0.66 → 0.84` and `>= 0.90` count `5 → 10`, which are consistent with `Figure 1` visually, though not printed as text in the blog post itself.)*
- **Part 2 (`T2404`, blind 17-chain pore):** Direct 17-chain fold gave `pLDDT 71.2, ipTM 0.34` (distorted unclosed arc); assembled 17-chain symmetric ring reached `pLDDT 87.7`.

---

## 2. Natural Proteins Only, or ALSO De Novo Proteins?

- **Verdict: Natural proteins only in Part 1; only the geometric/critique workflow (Parts 2–3) is MSA-independent.**
- **Zero mentions of de novo or synthetic proteins:** The terms `"de novo"`, `"synthetic"`, and `"designed"` do **not** appear anywhere in the article. Every benchmarked target is a **natural** protein (including minor experimental truncations/tags such as `SlpA4del` in `H2423` or an 8-aa purification tag in `T2406`).
- **What "orphan" means in the post:** `T1331` is called an `"extreme evolutionary orphan"` solely because brown algae are poorly sampled in standard databases—not because it lacks evolutionary history. Its rescue still depended entirely on recovering **9 true evolutionary relatives** from `Phaeoexplorer`/`Logan SRA`, followed by `Foldseek` against `AFDB50`/`MGnify-ESM30`.
- **Why Part 1 fails to transfer directly to de novo sequences (zero natural MSA, e.g. `bb08_s1` Catcher+Tag):**
  1. Part 1 explicitly relies on evolutionary coevolution (`"AlphaFold uses Multiple Sequence Alignments (MSAs)—an evolutionary record showing which amino acids co-evolve across species..."`; `"focus on clean, full-length evolutionary signal"`). A true de novo scaffold like `bb08_s1` has **no evolutionary record, no natural orthologs in SRA/BFD, and no precursor gene synteny**.
  2. Even `Foldseek` fold-bridging (`T1331`) is **contraindicated for de novo interface validation**: the blog itself explicitly warns that single-chain structural search hits blur multimeric/inter-domain interfaces (`T2421`, `T2406`). Feeding natural fold-analog sequences into AF3's MSA for a de novo Catcher+Tag risks biasing AF3 toward natural backbone/loop consensus rather than testing whether the designed sequence folds and binds cleanly on its own.
- **What DOES apply to de novo proteins:**
  - **Part 3 (Closed-loop AF3 Critique):** Focal interface confidence, cross-seed consistency, disorder-aware ranking, and clash-free 3D geometry check (`unmodified AF3`).
  - **Part 2 (Subcomplex → Symmetric Assembly):** Purely geometric (`4`-chain sector → screw axis/pitch clash check → loop masking → symmetry propagation), requiring no evolutionary MSA—useful only for large symmetric homo-oligomers (`>= ~10+` chains) where direct AF3 saturates.

---

## 3. Can We Utilize It in `peptide_tag` Right Now?

### Can We Run It Now?
- **No turnkey code/API to drop in**, because Google did not release the scripts, agent prompts, or access to their internal petabase `Logan SRA` / `Phaeoexplorer` / `Foldseek` pipelines.
- **Yes in workflow pattern:** Our existing **Antigravity Gemini agents + unmodified official `AlphaFold 3 v3.0.1` on `work`** already build custom AF3 JSONs (`unpairedMsa`, `pairedMsa`, `templates`) and run multi-seed predictions + `OpenMM` / host-integrity checks. Thus we can implement the exact MSA-curation and AF3-critique patterns directly in Python scripts on `work`.

### Where It Adds Real Value vs. Does NOT Add Value in `peptide_tag`

| Target / Track in `peptide_tag` | Value of Blog Approach? | Concrete Action / Rationale |
|---|---|---|
| **Natural `PF01345` split-isopeptide homologs (`Sprint 2`, e.g. `A0A0P9DRC7_77`, `t5_r8`, natural controls)** | **HIGH (Part 1 pattern applies directly)** | Split Tag+Catcher pairs mirror **`H2423`/`H2422` (single-gene precursor cleavage + `500:1` chain depth imbalance)** and **`T2406` (fragment dilution)**: a ~100-aa `PF01345` Catcher pulls thousands of CnaB fragments while a ~13-aa Tag gets weak/unpaired hits. Curating **intact precursor-paired MSAs (`pairedMsa`)** + pruning short fragments (`>=75%` coverage) + capping paralogs (while withholding monomeric `Foldseek` hits) can directly improve AF3 complex fidelity—**with one caveat below for point mutants**. |
| **Natural host fusions (`sfGFP`, `MBP`, dimeric `1HZH IgG1 Fc H+K`) & blind `3:3 DLL4-ST + C3-SC` pre-flight check** | **MODERATE (MSA/template hygiene + Part 3 critique)** | Prune short chimeric fragments on host MSAs, audit/drop bad loop-spanning PDB templates (`T2417` lesson), balance `Fc H+K` / `DLL4+C3` MSA depths, and enforce cross-seed consistency + disorder-masked interface scoring (`pLDDT < 70` loop masking). (`DLL4-C3` at 6 chains / 2,238 aa fits direct AF3, so `T2404` subcomplex assembly is unnecessary.) |
| **De novo `bb08_s1` Catcher+Tag (`Sprint 1`: `res3`, `az32`, `az21`, `mpnn3`)** | **NONE / HARMFUL (for Part 1 MSA curation)** | Zero natural evolutionary MSA exists (`bb08_s1` is de novo). Searching SRA or forcing `Foldseek` fold-analog MSAs risks interface blurring (`T2421`/`T2406`) and false confidence. Keep de novo designs strictly **query-only `unpairedMsa`, `pairedMsa == ""`, `templates == []`**; use only **Part 3 critique** (multi-seed consistency + focal interface/host checks). |
| **Core Round 1 kinetic/catalytic/solubility gates (`k_chem`, `Kd`, `k_on`, `CamSol`, `3D-RISM`, `TI` MD)** | **NONE** | Blog method only fixes AF3 folding/docking failures caused by weak MSAs or giant ring stoichiometry. It does **not** predict active-site water exclusion, `pKa` shifts, proton-shuttle pre-organization, covalent barriers, or solubility/aggregation. |

### Key Caveats & Risks to Flag
1. **Point-mutant masking risk in `PF01345` (`Sprint 2`):** Deepening/strengthening a WT `PF01345` MSA can cause AF3 to ignore deleterious engineered mutations (e.g., `N88D`, `R15E`, rim charges) and hallucinate the WT fold. Always compare **query-only / shallow curated MSA** against **precursor-paired MSA** rather than trusting deep MSAs blindly on designed mutants.
2. **Cost & latency for funnel screening:** The blog explicitly notes that iterative petabase mining and custom searches are slow/expensive and `"not suitable for proteome-scale screening"`. Do **not** insert agentic MSA loops into high-throughput Stage-1 mutant funnels; reserve curated precursor-paired MSAs for specific natural orthologs/host fusions where standard AF3 shows seed disagreement or misorientation.
3. **Post-CASP17 evaluation context:** Performed after the CASP17 submission window (`not formally entered`); target-specific biological priors (e.g., knowing `slpA` precursor biology or planar ring closure) were leveraged by the agentic pipeline.
