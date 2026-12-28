# Pillar 2 SOTA Dossier: Fold-Breaking, Core-Melting & Destabilizing Mutations (`ΔΔG` / Absolute `ΔG` / Multi-Mutant Epistasis)

**Date:** `2026-12-15`  
**Author:** `sota-p2-ddg` (Pillar 2 SOTA Investigator, `gemini-4-neon-high`)  
**Scope:** Lab-wide Base-Stone **High-Throughput Pre-MD Failure-Mode Triage Architecture** — **Failure Mode #2: Fold-Breaking / Core-Melting / Destabilizing Mutations**  
**Project Anchor:** [`peptide_tag/AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) · [`unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md)

---

## 1. Executive Summary & Headline Architecture

1. **Two Distinct Stability Failure Modes Must Be Separated (Never Conflated):**
   - **Mode 2A — Relative Mutation Destabilization & Multi-Mutant Epistasis ($\Delta\Delta G_{\text{fold}}$ & $\Delta\Delta G_{\text{bind}}$):** Predicting whether point edits (e.g., single-Cys dye handles `D37C` vs `E61C`/`S50C`/`E60C`), localized clusters (`az21` β3/β4 lip retuning, `t5_r8` cleft-rim maturation, `Spy001_F75V/F92A`), or higher-order stacks (`11-mut QBAL` backside charge balancing, `7–10 mut` `R2_WT → R2CatcherB → DogCatcher`) destabilize a validated parent scaffold or break Tag binding.
   - **Mode 2B — Absolute Fold Stability Across Unrelated Scaffolds & Truncations ($\Delta G_{\text{unfold}}$):** Catching intrinsically under-stabilized or core-melting scaffolds (`mpnn3` `5/5` misfolding & `350 K` melting, `dnIPB-1` `88 aa` under-stabilized apo, `3kptN` & `3PHS` `100%` insoluble unfolded apo in *E. coli*) where **every relative $\Delta\Delta G$ predictor is mathematically blind**.
2. **2026 Paradigm Breakthrough for Mode 2B + Indels + Backbone-Relaxed Multi-Mutants:**
   - **Cho, Tsuboyama, Ovchinnikov & Rocklin (*bioRxiv* May 2026, DOI: `10.64898/2026.05.19.726285`)** trained **`SaProt_ΔG`** and **`ESM3_ΔG`** (`github.com/yehlincho/absolute-stability-predictor`) on **1.8 million** experimentally measured small domains (`60–80 aa`, generalizing cleanly to `~100 aa` *de novo* folds — directly matching our `84–116 aa` Catchers!). It predicts **absolute $\Delta G_{\text{unfold}}$** (`Spearman ρ ≈ 0.88`, `RMSE ≈ 0.8 kcal/mol`) AND scores **arbitrary multi-mutants and truncations/indels** via $\Delta G_{\text{unfold}}(\text{AF3}_{\text{mut}}) - \Delta G_{\text{unfold}}(\text{AF3}_{\text{WT}})$, capturing backbone relaxation that fixed-backbone $\Delta\Delta G$ models miss. **Select `SaProt_ΔG` (MIT base) over `ESM3_ΔG` (non-commercial ESM3-open base) for clean commercial/FTO hygiene.**
3. **Day-0 Hidden Gem ALREADY Installed on `work`:**
   - Verified via read-only `ssh work` audit: **`StaB-ddG`** (Trippe / Garcia / Thrun, Stanford, *ICML 2025*, `<DATA_ROOT>/pd/tools/StaB-ddG`, env `stabddg`) is **already installed with BOTH `stability_finetuned.pt` (MegaScale folding $\Delta\Delta G$) AND `stabddg.pt` (SKEMPI binding $\Delta\Delta G$)** alongside **`ThermoMPNN`** (`<DATA_ROOT>/pd/tools/ThermoMPNN`, `thermoMPNN_default.pt`), **`ThermoMPNN-D`** (`<DATA_ROOT>/pd/tools/ThermoMPNN-D`, 3-model ensembles `ThermoMPNN-ens1..3.ckpt` + `ThermoMPNN-D-ens1..3.ckpt`), **`ProteinMPNN` / `SolubleMPNN` / `LigandMPNN`** (all weights under `<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/`), and **`Rosetta`** (`/opt/soft/rosetta/`).
   - Direct inspection of `<DATA_ROOT>/pd/tools/StaB-ddG/stabddg/model.py` confirms `StaB-ddG` scores **arbitrary $k$-order multi-mutant sequences (`k = 1..20`, e.g., `11-mut QBAL`) natively in `~0.2 s`** using antithetic-variate full-sequence autoregressive decoding AND decouples monomer folding (`folding_ddG`) from Tag binding (`binding_ddG = complex - (catcher + tag)`).
4. **Verdict on `SA-MPNN` (Explicit Audit Requested):**
   - **`SA-MPNN` IS REAL (NOT hallucinated):** Zhang et al., corresponding author **Qi Ming Li** & **Ji Guo Su** (NVSI, Beijing), *J. Chem. Inf. Model.* Aug 29, 2026 (`10.1021/acs.jcim.6c01644`, paywalled; `github.com/zdf1122/SA-MPNN`). It fuses ESM-2 sequence embeddings with ThermoMPNN and had real wet-lab UNcle validation (`AtBgl1A` $\Delta T_m = +5.97\,^\circ\text{C}$).
   - **Verdict — DEMOTE / DO NOT ADOPT:** (i) Adding ESM-2 sequence embeddings introduces evolutionary noise on **zero-MSA *de novo* Catchers (`res3`, `az21`, `mpnn3`, `dnIPB`)**; (ii) **Yunan Luo's `SPURS`** (Georgia Tech, *Nature Communications* Dec 2025, MIT license) already executes the same ESM-2 + ProteinMPNN rewired fusion from a stronger ML lab with open access; (iii) `StaB-ddG` + `ThermoMPNN-D` + `SaProt_ΔG` + `Pythia` strictly dominate it without ESM-2 de novo bias or ACS paywall friction.
5. **Recommended Fast Orthogonal Pillar-2 Ensemble (`< 2 s` / design total, 100% Zero-MSA, Commercial-Clean):**
   - **Filter 2.1 (Already on `work`):** **`StaB-ddG` (`stability_finetuned.pt` + `stabddg.pt`) + `ThermoMPNN-D`** — MegaScale/SKEMPI inverse-folding GNN workhorse (native arbitrary multi-mutants + decoupled apo-fold vs holo-bind + millisecond single/double SSM).
   - **Filter 2.2 (Install ~5 min on `work`):** **`SaProt_ΔG`** (Rocklin / Ovchinnikov 2026) — 1.8M-domain Foldseek-3Di + AA PLM for **absolute $\Delta G_{\text{unfold}}$**, cross-scaffold core-melting triage, truncations, and AF3-relaxed multi-mutants.
   - **Filter 2.3 (Install ~2 min on `work`):** **`Pythia`** (Bian Wu, IMCAS, *The Innovation* 2025, `~50 ms` CPU/GPU, `S669 ρ ≈ 0.66`) — **100% zero-shot self-supervised 3D k-NN graph attention** with **zero MegaScale proteolysis bias** (or **`Stability Oracle`**, Ellington/Diaz, *Nat. Commun.* 2024, if explicit heavy-atom sidechain clash sensitivity is prioritized over speed/license simplicity).
   - **Tier-1.5 Finalist Tie-Breaker (`<= 15–20` wet-lab candidates only, already on `work`):** **`Rosetta Cartesian ddG`** (`ref2015_cart`) for explicit heavy-atom + local backbone relaxation (e.g., final choice among `D37C` vs `E61C` vs `S50C` or verifying `11-mut QBAL`).
6. **Mandatory 3-Zone Stability-Catalysis Masking Law:** Never apply $\Delta\Delta G$ as a veto at **Zone C (catalytic triad & first-shell pocket `<= 4.5 Å`)** — stability predictors systematically *reward* catalytic knockouts (`E77Q`, `E77D`) as stabilizing and *penalize* true catalytic triads (`K31`/`E77`/`D117`, `Y66`/`E87`/`K95`/`D13`). Enforce hard $\Delta\Delta G$ vetoes strictly in **Zone A (core/framework/backside/Cys-handle)** and decoupled `ΔΔG_fold + ΔΔG_bind` gating in **Zone B (β3/β4 lip & cleft rim)**.

---

## 2. Comprehensive 2024–2026 SOTA Landscape & Strict Credible-Lab Audit

Every candidate tool below was audited for **exact corresponding author / PI, lab, institution, venue, verified DOI, GitHub repository, license/FTO compatibility, `work` availability, multi-mutant capability, and zero-MSA *de novo* scaffold validity**. Tools from unvetted repos, missing corresponding-author provenance, or broken on zero-MSA *de novo* folds are explicitly demoted or rejected.

### 2.1 Master Credible-Lab & SOTA Audit Table (`20` Audited Tools)

| Tool | PI / Corresponding Author & Lab (Institution) | Venue, Year & Verified DOI (Access) | Architecture & Training Signal | Multi-Mutant & Absolute $\Delta G$? | Zero-MSA De Novo? | Speed (per design) | Repo & License | `work` Status (Verified `2026-12-15`) | Gate Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`StaB-ddG`** (`stability_finetuned` + `stabddg`) | **Brian L. Trippe**, **K. Christopher Garcia**, **Sebastian Thrun** — Stanford Univ. | *ICML 2025* (PMLR 267:13129–13151), `10.48550/arXiv.2507.05502` (**OA**) | Antithetic-variate ProteinMPNN fine-tuned on MegaScale ($\Delta\Delta G_{\text{fold}}$) + SKEMPI ($\Delta\Delta G_{\text{bind}}$ via `complex - A - B`) | **YES — arbitrary $k$-mut** natively; relative $\Delta\Delta G_{\text{fold}}$ & $\Delta\Delta G_{\text{bind}}$ | **YES** (pure 3D backbone, zero MSA) | `~0.2 s` (GPU) | `LDeng0205/StaB-ddG` (Open-source / MIT) | **INSTALLED** (`<DATA_ROOT>/pd/tools/StaB-ddG`, env `stabddg`, all 3 `.pt` ckpts) | **ACCEPT — PRIMARY (#2.1a)** |
| **`ThermoMPNN` & `ThermoMPNN-D`** | **Brian Kuhlman** (Henry Dieckhaus) — UNC Chapel Hill | *PNAS* 2024 `10.1073/pnas.2314853121` (**OA**); *Protein Sci.* 2025 `10.1002/pro.70003` (**Paywalled/Hybrid**) | Frozen ProteinMPNN encoder + attention/MLP (`ThermoMPNN`) + Siamese pairwise epistasis head (`ThermoMPNN-D`) on MegaScale | **1-mut & 2-mut** (`<=5 Å` pairs); additive fallback for $k>2$; no abs $\Delta G$ | **YES** (zero MSA; MegaScale includes *de novo* domains) | `<0.5 s` (1-mut); `<1 min` (all 2-mut) | `Kuhlman-Lab/ThermoMPNN` & `ThermoMPNN-D` (**MIT**) | **INSTALLED** (`<DATA_ROOT>/pd/tools/ThermoMPNN{,-D}`, env `thermompnn`, 3-ens ckpts) | **ACCEPT — PRIMARY (#2.1b)** |
| **`SaProt_ΔG` & `ESM3_ΔG`** (`absolute-stability-predictor`) | **Gabriel J. Rocklin** (Northwestern Univ.) & **Sergey Ovchinnikov** (MIT) (Yehlin Cho, Kotaro Tsuboyama) | *bioRxiv* May 2026 `10.64898/2026.05.19.726285` (**OA**) | LoRA-tuned SaProt (Foldseek 3Di + AA) or ESM3 on **1.8M** MGnify cDNA-proteolysis small domains (`60–80 aa`) | **YES — ABSOLUTE $\Delta G_{\text{unfold}}$** + **any $k$-mut & indels** via $\Delta G(\text{mut}) - \Delta G(\text{WT})$ | **YES** (structure tokens + sequence, zero MSA) | `~0.3–1.0 s` (GPU) | `yehlincho/absolute-stability-predictor` (HF `Yehlin/absolute-stability`; **SaProt=MIT**, ESM3=Non-Comm) | Not installed (fast pip + HF download; `/opt/soft/esm3` exists) | **ACCEPT — PRIMARY (#2.2, use `SaProt_ΔG`)** |
| **`Pythia` & `Pythia-PPI`** | **Bian Wu** (Jinyuan Sun, Fangting Tao, George Fu Gao) — IMCAS, Beijing | *The Innovation* Jan 2025 `10.1016/j.xinn.2024.100750` (**OA**); *Natl. Sci. Rev.* 2025 `10.1093/nsr/nwaf231` (**OA**) | **Zero-shot** self-supervised 3D k-NN graph attention on PDB (`Pythia`, `S669 ρ ≈ 0.66`); multi-task self-distilled PPI (`Pythia-PPI`) | 1-mut zero-shot log-odds (or differential on mutant structs); no abs $\Delta G$ | **YES** (pure 3D structure, zero MSA, zero MegaScale bias) | `~50 ms` (CPU/GPU) | `Wublab/pythia`, `Wublab/pythia_ppi` (Open-source) | Not installed (tiny lightweight PyTorch pkg) | **ACCEPT — PRIMARY (#2.3, Orthogonal Veto)** |
| **`Stability Oracle`** | **Andrew D. Ellington** & **Daniel J. Diaz** — UT Austin | *Nature Communications* Jul 2024 `10.1038/s41467-024-49780-y` (**OA**) | **Heavy-atom** masked-microenvironment graph-transformer + Thermodynamic Permutations on MutComputeX + MegaScale (`S669 ρ ≈ 0.52`) | 1-mut (all 380 perms per site); sequential/struct needed for multi-mut | **YES** (atomic 3D microenvironment, zero MSA) | `~1–3 s` (GPU) | `danny305/StabilityOracle` (check repo commercial notice) | Not installed | **ACCEPT — SECONDARY (Heavy-Atom Alt to #2.3)** |
| **`ProteinDPO`** | **Brian L. Hie** & **Rafael Rafailov** (Talal Widatalla) — Stanford Univ. / Arc Institute | *Nature Methods* Aug 2026 `10.1038/s41592-026-03137-3` (**OA, CC-BY-4.0**) | **ESM-IF1 (GVP-Transformer)** aligned directly to MegaScale folding stability via Direct Preference Optimization | **YES — arbitrary $k$-mut** sequence log-odds difference on backbone; zero-shot binding | **YES** (pure 3D inverse-folding, orthogonal to MPNN!) | `~0.5–1.5 s` (GPU) | `evo-design/protein-dpo` (**MIT**) | Not installed | **ACCEPT — SECONDARY (Orthogonal GVP-IF Backbone)** |
| **`ProteinMPNN` / `SolubleMPNN` / `LigandMPNN` + `ProteinMPNN-ddG`** | **David Baker** (UW IPD), **Bruno E. Correia** (EPFL, `SolubleMPNN`), **Peptone Ltd.** (Dutton, Bottaro, Tamiola — `ProteinMPNN-ddG`) | *Nature* 2024 `10.1038/s41586-024-07601-y` (**Paywalled**); *Nat. Methods* 2025 `10.1038/s41592-025-02626-1` (**Paywalled**); *NeurIPS 2024 MLSB* (**OA**) | Backbone / soluble-only / atomic-ligand inverse folding; `ProteinMPNN-ddG` uses tied decoding + single-res baseline subtraction | **YES** (full-seq NLL/res for cross-scaffold proxy; correlated with Filter 2.1!) | **YES** (zero MSA) | `~0.1 s` (GPU) | `dauparas/LigandMPNN` (**MIT**); `PeptoneLtd/proteinmpnn_ddg` (check license) | **INSTALLED** (`<DATA_ROOT>/pd/tools/{Protein,Ligand}MPNN`, ALL `solublempnn_v_48_*` ckpts) | **ACCEPT — AUXILIARY (Do NOT double-count w/ #2.1!)** |
| **`Rosetta Cartesian ddG`** | **Frank DiMaio**, **Hahnbeom Park**, **David Baker** — UW IPD | *JCTC* 2016 `10.1021/acs.jctc.6b00819` (**Paywalled**); *Front. Bioeng. Biotechnol.* 2020 `10.3389/fbioe.2020.558247` (**OA**) | Physics-based all-atom force field (`ref2015_cart`) with explicit local backbone + sidechain Cartesian relaxation | **YES** (explicit mutant relaxation for 1–15 muts; slow!) | **YES** (pure physics) | `2–15 min` (CPU/mutant) | RosettaCommons (**Academic free; Commercial PAID**) | **INSTALLED** (`/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle`) | **ACCEPT — TIER-1.5 FINALIST TIE-BREAKER ONLY** |
| **`MutateEverything`** | **Philipp Krähenbühl**, **Adam R. Klivans**, **Daniel J. Diaz** (J. Ouyang-Zhang) — UT Austin | *NeurIPS 2023*, `10.48550/arXiv.2310.12979` (**OA**) | Parallel-decoding head on AF2 (OpenFold) + ESM-2 representations trained on MegaScale (`S669 ρ ≈ 0.56`) | **YES — 1-mut, 2-mut & higher-order** in single forward pass | **MIXED** (AF2 branch yes; ESM-2 branch degrades on de novo) | `~1–5 s` (GPU; heavy OpenFold setup) | `jozhang97/MutateEverything` (OpenFold / research license) | Not installed | **ACCEPT — SECONDARY (Heavyweight vs `StaB-ddG` + `SaProt_ΔG`)** |
| **`SPURS`** | **Yunan Luo** (Ziang Li) — Georgia Tech | *Nature Communications* Dec 2025 `10.1038/s41467-025-67609-4` (**OA**) | Lightweight adapter rewiring **ESM-2 + ProteinMPNN** fine-tuned on MegaScale | **YES — 1-mut & multi-mut**; no abs $\Delta G$ | **MIXED** (strong on natural `PF01345`; ESM-2 noisy on de novo) | `~0.2 s` (GPU) | `luo-group/SPURS` (**MIT**) | Not installed | **ACCEPT — NATURAL-SPLIT BONUS (`t5_r8` / `PF01345` only)** |
| **`FoldX 5.0`** | **Luis Serrano** (Javier Delgado) — CRG Barcelona | *Bioinformatics* 2019 `10.1093/bioinformatics/btz184` (**OA**) | Empirical heavy-atom force field (vdW, H-bond, solvation, rotamer packing; requires `RepairPDB`) | **YES** (explicit multi-mut sidechain build, rigid backbone) | **YES** (pure physics; sensitive to AF3 clash noise) | `1–5 s` (CPU after `RepairPDB`) | FoldX Suite (**Academic free; Commercial PAID**) | Not installed | **SECONDARY / LICENSE-CAPPED** (use Rosetta or Pythia/Stability Oracle first) |
| **`KORPM`** | **Pablo Chacón** & **José Ramón López-Blanco** — CSIC Madrid | *Bioinformatics* 2023 `10.1093/bioinformatics/btad011` (**OA**) | Sidechain-independent 3D orientational statistical potential (12 weights, zero ML overfitting) | 1-mut (additive for multi-mut); no abs $\Delta G$ | **YES** (pure structural stats) | `~10 ms` (CPU) | `chaconlab/korpm` (Open academic/CC) | Not installed | **OPTIONAL ZERO-GPU SANITY CHECK** |
| **`ESM-MSR`** | **Subha Kalyaanamoorthy** (Shawn Reeves) — Univ. of Waterloo | *bioRxiv* Jun 2026 `10.64898/2026.06.04.730231` (**OA**) | LoRA on **ESM3** with dual-perspective inference on MegaScale + PTMUL + tunable stability-fitness $\sigma$ | **YES — multi-mut epistasis** | **YES** (structure-aware ESM3) | `~1–3 s` (GPU) | `SKTeamLab/esm-msr` (inherits **ESM3 Non-Comm**) | Not installed | **WATCHLIST** (unreviewed preprint + ESM3 non-commercial license) |
| **`GeoDDG` / `SPIRED-Stab`** | **Haipeng Gong** (Yunxin Xu, Di Liu) — Tsinghua Univ. | *Nat. Comput. Sci.* Nov 2024 `10.1038/s43588-024-00716-2` (**Paywalled**); *bioRxiv* 2024 (`SPIRED-Fitness`) | Geometric learning + GeoFitness pretraining (`GeoDDG`); end-to-end single-seq folding+stability (`SPIRED-Stab`) | **YES — 1-mut & multi-mut** | **MIXED** (`GeoDDG` needs structure/MSA; `SPIRED` single-seq) | `~1–5 s` (GPU) | `Gonglab-THU/SPIRED-Fitness` (Academic) | Not installed | **WATCHLIST / SUPERSEDED** by `SaProt_ΔG` + `StaB-ddG` |
| **`SA-MPNN`** *(Explicit Audit)* | **Qi Ming Li** & **Ji Guo Su** (X. Y. Zhang) — NVSI, Beijing | *J. Chem. Inf. Model.* Aug 2026 `10.1021/acs.jcim.6c01644` (**Paywalled ACS**) | Sequence-Aware ThermoMPNN: fuses **ESM-2** sequence features with ThermoMPNN (UNcle wet-lab validated on `AtBgl1A`) | 1-mut & multi-mut | **NO / WEAK** (ESM-2 bias on zero-MSA de novo) | `~0.5 s` (GPU) | `zdf1122/SA-MPNN` (`SJGLAB/SA-MPNN`) | Not installed | **DEMOTE / DO NOT ADOPT** (real, NOT hallucinated, but superseded by `SPURS` + `StaB-ddG` + `SaProt_ΔG`) |
| **`ProSST` / `VenusREM`** | **Liang Hong** (Yang Tan, Bingxin Zhou) — SJTU | *NeurIPS 2024* `10.1101/2024.04.15.589672` (**OA**); *Bioinformatics* 2025 `10.1093/bioinformatics/btaf189` (**OA**) | Quantized 3D structural tokens + disentangled attention (`ProSST`); + MSA homology RAG (`VenusREM`, #1 ProteinGym overall) | 1-mut zero-shot fitness/stability | **`ProSST` YES; `VenusREM` NO** (RAG requires MSA homologs!) | `~0.5–2 s` (GPU) | `ai4protein/ProSST`, `ai4protein/VenusREM` (MIT/Open) | Not installed | **DEMOTE FOR UNIVERSAL GATE** (`VenusREM` fails zero-MSA de novo; natural splits only) |
| **`SaProt` (base) / `ESM-2` / `ESM3` (zero-shot)** | **Fajie Yuan** (Westlake, *ICLR 2024*); **Meta FAIR / EvolutionaryScale** | *ICLR 2024 Spotlight* (**OA**); *Science* 2023/2025 | Masked language modeling (`ESM-2` seq-only; `SaProt`/`ESM3` seq+3D tokens) without stability calibration | Zero-shot log-odds only (uncalibrated) | **`ESM-2` NO**; `SaProt`/`ESM3` moderate | `~0.5–2 s` (GPU) | `westlake-repl/SaProt` (**MIT**); `evolutionaryscale/esm` | `/opt/soft/esm2` & `/opt/soft/esm3` exist | **SUPERSEDED** by MegaScale/MGnify-calibrated **`SaProt_ΔG`** |
| **`RaSP`** | **Kresten Lindorff-Larsen** (Lasse Blaabjerg) — Univ. of Copenhagen | *eLife* 2023 `10.7554/eLife.82593` (**OA**) | 3D CNN distilled from Rosetta Cartesian ddG | 1-mut only | **YES** (structure-only) | `<0.5 s` (GPU) | `KULL-Centre/_2022_ML-ddG-Blaabjerg` (MIT) | Not installed | **SUPERSEDED** (`S669 ρ ≈ 0.30–0.39` vs `0.50–0.66` in 2024–2026 SOTA) |
| **`StabilityArc`** | **Claus O. Wilke** & **Andrew D. Ellington** (Aaron L. Feller) — UT Austin | *arXiv* Oct 2026 `arXiv:2610.00742` (NeurIPS Workshop, **OA**) | Frozen **ESMC-600M** sequence embeddings + RoPE decoder + contact-aware residual (no 3D structure input) | **YES — multi-mut** | **NO** (sequence-only, blind to 3D cleft/core geometry) | `~0.5 s` (GPU) | `AaronFeller/StabilityArc` (Open) | Not installed | **REJECT FOR PILLAR 2** (credible lab, but sequence-only misses 3D split-catcher geometry) |
| **`DDGun3D` / `DDGemb`** | **Piero Fariselli** (U. Torino, *NAR* 2022 `10.1093/nar/gkac325`); **Rita Casadio** (U. Bologna, *Bioinformatics* 2025 `10.1093/bioinformatics/btaf019`) | Both **OA** | `DDGun3D`: untrained MSA + Bastolla potential; `DDGemb`: sequence-only ESM-2 transformer | Yes (multi-mut) | **NO** (MSA-dependent / sequence-only) | `~0.1–2 s` | `biofold/ddgun` (MIT/GPL) | Not installed | **REJECT FOR UNIVERSAL GATE** (fails zero-MSA de novo scaffolds) |

---

## 3. Deep Biophysical Evaluation for Split Catchers & De Novo Folds

### 3.1 Multi-Mutant Epistasis (`k = 1` vs `k = 2` vs `k = 5–15` Stacks like `11-mut QBAL` & `R2 → DogCatcher`)

Dieckhaus & Kuhlman (*Protein Science* 2025, `10.1002/pro.70003`) proved quantitatively that **standard single-mutant $\Delta\Delta G$ predictors fail to capture non-additive epistasis** whenever mutated residues interact in 3D space (typically $C_\alpha\text{–}C_\alpha \le 8\text{ Å}$). For `peptide_tag`, this breaks naive additive filtering across **all three** of our mutational regimes:

1. **Single-Point Edits (`k = 1`, e.g., Single-Cys Dye-Handle Scan: `D37C` vs `E61C` / `S50C` / `E60C`):**
   - Fixed-backbone single-mutant ensembles (**`ThermoMPNN`** 3-model ensemble + **`StaB-ddG`** `stability_finetuned.pt` + **`Pythia`**) are accurate (`~0.1–0.5 s`), **PROVIDED** we evaluate them across the **`N = 5` AF3 `apo1x` structural ensemble (`mean ± SD`)** rather than a single static snapshot (mitigating sidechain/rotamer sensitivity, especially for `Asp→Cys` or `Glu→Cys` surface-to-partially-buried substitutions that can break a local salt bridge or hydrogen-bond cap!).
   - *Specific Catcher Trap:* `D37C` vs `E61C`/`S50C`/`E60C` must ALSO be checked for **disulfide-free local geometry & backbone H-bond cap loss** (e.g., if `D37` or `S50` caps a β-turn or β-strand edge, `Pythia` + `Rosetta Cartesian ddG` catch the lost H-bond even when backbone-only MPNN under-penalizes it!).
2. **Tightly Coupled Pairs (`k = 2`, e.g., `az21` β3/β4 Lip Retuning, `t5_r8` Cleft-Rim Pairs, `Spy001_F75V/F92A`):**
   - **`ThermoMPNN-D`** (`--mode epistatic`, Siamese double-mutant head already on `work`) explicitly predicts pairwise epistasis for $C_\alpha\text{–}C_\alpha \le 5\text{–}8\text{ Å}$.
   - **Critical Limitation Documented in Literature:** `ThermoMPNN-D` was trained on MegaScale-D (heavily skewed to ultra-close pairs, mean `~3.7 Å`), shows Spearman drop on heterogeneous external PTMUL-D, and **mathematically stops at $k = 2$**.
3. **Higher-Order Multi-Mutant Stacks (`k = 3..15`, e.g., `11-mut QBAL` Backside Charge Balancing, `7-mut R2CatcherB`, `10-mut R2 → DogCatcher`, `Spy001 → Spy003`):**
   - **HARD BAN on Naive Additive Sums ($\sum_{i=1}^{11} \Delta\Delta G_i$):** On an `11-mut` backside charge-balancing stack (`QBAL`), electrostatic surface repulsions, charge-dipole compensations, and cooperative β-sheet packing changes are **strongly non-additive** (e.g., two nearby charge swaps that individually cost `+0.8 kcal/mol` can jointly neutralize a clash or cooperatively unravel a β-hairpin!).
   - **Our SOTA Two-Stage Multi-Mutant Stack Protocol:**
     1. *Stage A — Fast Pre-AF3 Autoregressive Screen (`~0.2 s`, already on `work`):* Run **`StaB-ddG`** (`stability_finetuned.pt` on `apo` + `stabddg.pt` on `holo`), which evaluates the **entire mutated sequence jointly** (`mut_dG - wt_dG` averaged over antithetic random decoding permutations), naturally conditioning each mutation on all other `k - 1` mutations simultaneously! Supplement with `ThermoMPNN-D` pairwise epistasis flags on every mutated pair within `<= 6 Å` to spot pairwise steric/charge bombs before folding.
     2. *Stage B — Post-AF3 Backbone-Relaxed Differential Screen (`~0.5 s`):* Fold the `k`-mutant in AF3 (`apo1x`, `5` seeds) and run **`SaProt_ΔG`** on **both** `WT_apo1x` and `Mut_apo1x`:
        $$\Delta\Delta G_{\text{relaxed}} = \Delta G_{\text{unfold}}^{\text{SaProt}}(\text{AF3}_{\text{mut}}) - \Delta G_{\text{unfold}}^{\text{SaProt}}(\text{AF3}_{\text{WT}})$$
        Because AF3 relaxes local backbone shifts, loop repacking, and strand fraying induced by `5–15` simultaneous edits, differential **`SaProt_ΔG`** breaks the **fixed-backbone blind spot** shared by `ThermoMPNN`, `StaB-ddG`, `Pythia`, `Stability Oracle`, and `FoldX`!
     3. *Stage C — Tier-1.5 Finalist Tie-Breaker (`<= 15–20` wet-lab candidates only):* Run **`Rosetta Cartesian ddG`** (`ref2015_cart`, already on `/opt/soft/rosetta/`) for explicit all-atom + local backbone relaxation before wet-lab ordering.

### 3.2 Zero-MSA *De Novo* Scaffolds (`res3`, `az21`, `mpnn3`, `dnIPB`) vs Natural Splits (`PF01345`, `t5_r8`, `Spy`, `Dog`, `3kptN`, `3PHS`)

| Model Family | Natural `PF01345` Splits (`Spy`, `Dog`, `Snoop`, `t5_r8`) | Zero-MSA *De Novo* Folds (`res3`, `az21`, `mpnn3`, `dnIPB-1/2`) | Pillar-2 Policy |
| :--- | :--- | :--- | :--- |
| **Pure 3D Structure + MegaScale/MGnify** (`StaB-ddG`, `ThermoMPNN-D`, `SaProt_ΔG`, `ProteinDPO`, `Stability Oracle`) | **STRONG** (learns universal packing, burial, H-bonds, secondary-structure propensities) | **STRONG** (MegaScale Tsuboyama 2023 explicitly contains ~140+ *de novo* Rocklin/Baker miniproteins; `SaProt_ΔG` generalizes to *de novo* domains ~60–100 aa!) | **UNIVERSAL HARD GATE** |
| **Pure 3D Zero-Shot Self-Supervised** (`Pythia`, `KORPM`, `Rosetta Cartesian ddG`) | **STRONG** (`Pythia` `S669 ρ ≈ 0.66`, zero MegaScale bias) | **STRONG** (zero sequence-homology dependence; purely local 3D atomic/residue packing) | **UNIVERSAL ORTHOGONAL VETO** |
| **Hybrid Sequence-ESM2 + Structure** (`SPURS`, `SA-MPNN`, `MutateEverything-ESM2`) | **VERY STRONG** (captures natural `PF01345` co-evolutionary conservation) | **BIASED / NOISY** (ESM-2 has zero evolutionary family for *de novo* Catchers and hallucinates conservation penalties) | **Natural-Split Diagnostic Only** (never cross-compare vs *de novo*!) |
| **MSA-Retrieval / Sequence-Only PLMs** (`VenusREM`, `DDGun3D`, `ESM-2`, `DDGemb`, `StabilityArc`) | High on natural families (`VenusREM` tops ProteinGym) | **BROKEN / DOA** (MSA depth = 1 collapses RAG/evolutionary likelihoods; sequence-only misses 3D cleft collapse) | **HARD BAN from Universal Pillar-2 Gate** |

### 3.3 The Stability–Catalysis Trade-Off: Mandatory 3-Zone Masking Law

Foundational biophysics (Shoichet et al. *PNAS* 1995; Tokuriki, Stricher, Serrano & Tawfik *PLoS Comput. Biol.* 2008) proves that **catalytic active sites are evolutionarily frustrated for stability**: burying polar/ionizable catalytic residues (`Lys31`, `Glu77`, `Asp117` in SpyCatcher; `Tyr66`, `Glu87`, `Lys95`, `Asp13` in our *de novo* Catchers) inside a low-dielectric hydrophobic cleft pays a **`+2 to +6 kcal/mol` folding penalty** specifically to shift triad $\text{p}K_a$ and enable spontaneous isopeptide chemistry.

Consequently, **every $\Delta\Delta G$ predictor (`ThermoMPNN`, `StaB-ddG`, `SaProt_ΔG`, `Pythia`, `FoldX`, `Rosetta`) exhibits a systematic active-site inversion bias**:
- Knocking out the catalytic general acid/base (`SpyCatcher003_E77Q`, `E77L`, `K31V`) removes a buried charge and is **falsely rewarded as strongly stabilizing (`ΔΔG < -1.0 kcal/mol`)**!
- Conversely, introducing or tuning a buried catalytic polar residue or oxyanion H-bond donor is **falsely flagged as core-destabilizing (`ΔΔG > +1.5 kcal/mol`)**!

**Mandatory 3-Zone Pillar-2 Enforcement Rule (Apply to ALL Catchers & Tag Engineering):**

| Structural Zone | Exact Residue Selection Rule | Pillar-2 Role | Exact Pass / Veto Logic |
| :--- | :--- | :--- | :--- |
| **Zone A — Framework, Core, Backside & Dye-Handle Sites** | All residues with heavy-atom distance **`> 6.0 Å`** from both the catalytic triad AND the bound Tag peptide (e.g., `11-mut QBAL` backside charge balancing, `D37C`/`E61C`/`S50C`/`E60C` Cys handles, hydrophobic core repacking, β-sheet turns) | **HARD VETO FILTER (ON)** | Require **consensus preservation of stability**: `StaB-ddG` `ΔΔG_fold <= +0.8 kcal/mol`, `ThermoMPNN(-D)` `<= +0.8 kcal/mol`, `Pythia` neutral/favorable, AND `SaProt_ΔG` `ΔG_unfold` above scaffold floor (zero core-melting drop!). |
| **Zone B — β3/β4 Lip, Cleft Rim & Tag-Interface Shell** | Residues within **`<= 6.0 Å` of bound Tag** (or on cleft-gating β3/β4 lip, e.g., `az21` lip retuning, `t5_r8` cleft-rim maturation, `Spy001_F75V/F92A`) AND **`> 4.5 Å` from reactive triad atoms** | **DECOUPLED DUAL-SCORE GATE** | **NEVER judge on `apo` monomer $\Delta\Delta G_{\text{fold}}$ alone!** Require **BOTH** (1) no apo collapse (`StaB-ddG` `ΔΔG_fold(apo) <= +1.0 kcal/mol` & `SaProt_ΔG(apo)` above floor) **AND** (2) intact/improved Tag binding (`StaB-ddG` `stabddg.pt` `ΔΔG_bind <= +0.5 kcal/mol`, cross-checked by `Pythia-PPI` / AF3 `ipSAE`). |
| **Zone C — Catalytic Triad & First-Shell Proton-Shuttle / Oxyanion Pocket** | Reactive `Lys`, `Asp`/`Asn`, `Glu`/`Asp`, `Tyr-OH` and any heavy atom **`<= 4.5 Å`** of reactive triad atoms (`NZ`, `CG`/`OD1`/`OD2`, `OE1`/`OE2`, `OH`) | **VETO DISABLED (Diagnostic Log Only)** | **DO NOT veto or optimize catalytic residues using $\Delta\Delta G$!** Log `ΔΔG_fold` solely to monitor whether outer-shell Zone-A stabilization is needed to buffer a catalytic cost; delegate catalytic pass/fail **100% to Pillar 4 (`pKa` / MLIP) and Tier 2 `TI` MD**. |

### 3.4 Commercial / FTO License Hygiene Check (Critical for Patent-Clean `peptide_tag`)

Because `peptide_tag` targets a **100% FTO-clean, commercially usable reagent platform** (`AGENTS.md` §1), software licensing of our permanent base-stone triage pipeline matters:
- **Commercial-Clean (MIT / Apache / Permissive):** `ThermoMPNN` & `ThermoMPNN-D` (MIT), `StaB-ddG` (MIT/open), **`SaProt_ΔG`** (MIT SaProt base + open LoRA weights), `ProteinMPNN` / `SolubleMPNN` / `LigandMPNN` (MIT), `ProteinDPO` (MIT code / CC-BY-4.0), `SPURS` (MIT), `Pythia` (open academic/permissive — verify `LICENSE` at clone).
- **Non-Commercial / Commercial-Paid Restrictions (Flagged Clearly):**
  - **`ESM3_ΔG` & `ESM-MSR`:** Inherit EvolutionaryScale's **ESM3-open Non-Commercial Cambrian Open License** -> **choose `SaProt_ΔG` over `ESM3_ΔG`** for production!
  - **`FoldX 5.0` & `Rosetta Cartesian ddG`:** Free for academic research, **paid commercial license required** for commercial deployment (acceptable for internal academic R&D tie-breaking on `work`, but should NOT be a mandatory bottleneck in a clean commercializable pipeline).

---

## 4. Recommended Fast SOTA Pillar-2 Ensemble Architecture

### 4.1 Orthogonal 3-Filter Design (Avoiding Correlated MPNN Self-Voting!)

A common trap in ML stability pipelines is stacking `ProteinMPNN + SolubleMPNN + ThermoMPNN + StaB-ddG` and calling it a "4-model ensemble" — in reality, **all four share the exact same ProteinMPNN backbone architecture** and fail on the same rigid-backbone blind spots.

Our recommended **Pillar-2 Ensemble** combines **THREE genuinely orthogonal model families** in **`< 2 seconds / design`** on `work` (`A100`) or `cloud` (`RTX 4090`):

```
Input: N = 5 AF3 apo1x + holo CIF/PDB models (mean ± SD — NEVER a single snapshot!)
   │
   ├──► Filter 2.1 [MPNN-Transfer Workhorse — ALREADY ON work] (~0.2–0.5 s)
   │      • StaB-ddG (stability_finetuned.pt): arbitrary k-mut ΔΔG_fold (apo)
   │      • StaB-ddG (stabddg.pt):             arbitrary k-mut ΔΔG_bind (holo - apo - tag)
   │      • ThermoMPNN-D (ens1–3):             fast single & pairwise (<=6 Å) epistatic SSM
   │
   ├──► Filter 2.2 [1.8M-Domain Absolute ΔG Oracle — SaProt_ΔG] (~0.5 s)
   │      • Absolute ΔG_unfold (kcal/mol) on apo1x (catches mpnn3 / dnIPB-1 / 3kptN / 3PHS!)
   │      • Backbone-relaxed ΔΔG = ΔG_unfold(AF3_mut) - ΔG_unfold(AF3_WT) for k-mut & indels!
   │
   ├──► Filter 2.3 [Zero-Shot Non-MegaScale Orthogonal Veto — Pythia] (~0.05 s)
   │      • Self-supervised 3D k-NN graph attention (ZERO MegaScale proteolysis bias; S669 ρ≈0.66)
   │      • Catches H-bond/packing artifacts where MegaScale-tuned models overfit proteolysis!
   │      • (Optional swap/supplement: Stability Oracle for explicit heavy-atom sidechain clashes,
   │         or ProteinDPO [ESM-IF1 GVP-Transformer] as an orthogonal inverse-folding check)
   │
   └──► Tier-1.5 Finalist Tie-Breaker (<= 15–20 Wet-Lab Candidates ONLY — ALREADY ON work)
          • Rosetta Cartesian ddG (ref2015_cart, /opt/soft/rosetta/, 2–15 min CPU/mutant)
          • Explicit heavy-atom + local backbone relaxation for Cys handles & final QBAL picks
```

*(Bonus Zero-Cost Diagnostic Already on `work`: `SolubleMPNN` `solublempnn_v_48_020.pt` mean NLL/residue on `apo1x` via `<DATA_ROOT>/pd/tools/LigandMPNN/score.py` — track as a Pillar-2/3 bridge metric for surface-vs-core compatibility, NEVER double-counted as an independent vote alongside Filter 2.1!)*

### 4.2 Exact Deployment Inventory & Setup on `work`

| Component | Exact Path / Env on `work` | Setup Effort | Estimated Runtime on `N = 22` Panel (`5` AF3 seeds = `110` structs) |
| :--- | :--- | :--- | :--- |
| **`StaB-ddG`** | `<DATA_ROOT>/pd/tools/StaB-ddG` · env `<DATA_ROOT>/miniforge3/envs/stabddg` · `model_ckpts/{stability_finetuned,stabddg}.pt` | **`0 min` (Ready Now)** | **`< 30 s`** (GPU) |
| **`ThermoMPNN` & `ThermoMPNN-D`** | `<DATA_ROOT>/pd/tools/ThermoMPNN{,-D}` · env `<DATA_ROOT>/miniforge3/envs/thermompnn` · `model_weights/ThermoMPNN{-D}-ens{1,2,3}.ckpt` | **`0 min` (Ready Now)** | **`< 60 s`** (GPU) |
| **`SolubleMPNN` / `LigandMPNN`** | `<DATA_ROOT>/pd/tools/LigandMPNN/score.py` · `<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt` | **`0 min` (Ready Now)** | **`< 20 s`** (GPU) |
| **`SaProt_ΔG`** | Clone `github.com/yehlincho/absolute-stability-predictor` under `<DATA_ROOT>/pd/tools/` + HF weights `Yehlin/absolute-stability` + Foldseek binary | **`~10 min` one-time setup** | **`~60–90 s`** (GPU) |
| **`Pythia`** | `pip install` / clone `github.com/Wublab/pythia` under `<DATA_ROOT>/pd/tools/` | **`~3 min` one-time setup** | **`< 15 s`** (CPU/GPU) |
| **`Rosetta Cartesian ddG`** | `/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle` | **`0 min` (Ready Now)** | Finalists only (`<= 20` variants) |

---

## 5. Cross-Validation Protocol on Our `N = 22` Unified Real Catcher/Tag Panel

Per the **Unified Real Catcher-Only Cross-Validation Law** (`AGENTS.md` & `unified_catcher_benchmark_plan_2026-12-15.md` — `21` pairs in `controls_v3_unified` + verified insoluble `3PHS` from Pröschel 2017 = **`N = 22` real published Catcher+Tag pairs**, ZERO arbitrary non-catcher proteins, ZERO cherry-picking), Pillar 2 must be cross-validated across **two official quantitative tracks** on the exact `N = 22` panel plus **one quarantined internal de novo stress check**:

### Track 1 — Absolute Fold Stability Across All `N = 22` Real Catchers (`apo1x`, `N = 5` AF3 Seeds = `110` Models)
- **Metrics Evaluated (`mean ± SD` over `5` AF3 seeds):**
  1. **`SaProt_ΔG`** predicted absolute $\Delta G_{\text{unfold}}$ (`kcal/mol`) on `apo1x` Catcher (and `holo` Catcher chain as diagnostic; note Catcher lengths `84–128 aa` — explicitly log length-correlation check vs Rocklin's `60–80 aa` core training window!).
  2. **`Pythia`** length-normalized wild-type structural log-likelihood (`mean_wt_ll` & `worst_10pct_res_ll` to spot localized destabilized loops/cores).
  3. **`SolubleMPNN`** (`solublempnn_v_48_020.pt`) mean per-residue negative log-likelihood (`NLL/res`) on `apo1x`.
- **Ground-Truth Contrast & Statistical Gate:**
  - **Binary Folding/Expression Separation:** Well-folded soluble Catchers (`Spy001`, `Spy001_dN1dC2`, `Spy003`, `Lemon`, `Dog`, `Snoop`, `dnIPB-2`) vs **Under-stabilized / Unfolded / Insoluble Apo Catchers** (`ctl_dnipb1_split` `88 aa` under-stabilized, `ctl_3kptN` `100%` insoluble unfolded apo, `ctl_3phs` `100%` insoluble, `ctl_r2` `0.6 mM` ppt).
  - **Quantitative $T_m$ Correlation:** Spearman $\rho$ against verified experimental apo $T_m$ subset (`Spy001 ~50 °C`, `Spy003 ~54 °C`, `Lemon 51.2–56.1 °C`, etc., plus literature Catcher $T_m$ values where verified).
  - **Hard Keep/Drop Rule:** Report `mean ± SD`, `AUROC`, and two-sided Mann–Whitney $U$ $p$-value; **KEEP ONLY Pillar-2 absolute-stability metrics achieving `AUROC >= 0.80` AND `p < 0.05`**, or explicitly verify complementarity with Tier 0 `CamSol_min7` (`AUROC = 0.89–0.92`) + `q7.4/pI` (`0.96`) on catching **core-folding failures (`dnIPB-1`, `3kptN`)** rather than surface-charge precipitation (`R2`)!

### Track 2 — Relative Multi-Mutant & Zone-Masking Contrast Ladders Inside `N = 22` (+ `R2CatcherB` Step)
Evaluate **`StaB-ddG` (`stability_finetuned.pt` + `stabddg.pt`)**, **`ThermoMPNN` / `ThermoMPNN-D`**, **`Pythia`**, and **`ΔSaProt_ΔG`** (`AF3_mut - AF3_WT`) on all **six** real paired mutational ladders embedded in our panel:

| Ladder | Mutation Order & Zone | Verified Wet-Lab Ground Truth | Expected Pillar-2 Pass Criterion |
| :--- | :--- | :--- | :--- |
| **1. `Spy001 → Spy001_F75V/F92A` (+ `Tag I3Y`)** | `2-mut` Catcher + `1-mut` Tag (**Zone B** pocket/core) | `0%` at `30 µM` (`14%` `4 °C`, cavity collapse; Liu 2017) | **POSITIVE DESTABILIZATION HIT:** Predicts strongly destabilizing $\Delta\Delta G_{\text{fold}} > +1.5\text{ kcal/mol}$ AND/OR $\Delta\Delta G_{\text{bind}} > +1.0\text{ kcal/mol}$ (`ThermoMPNN-D` + `StaB-ddG` + `Pythia`)! |
| **2. `Spy001 → Spy001_E77D` & `Spy003 → Spy003_E77Q`** | `1-mut` (**Zone C** catalytic acid knockout) | `<1%` (`E77D`) / `0%` (`E77Q`) covalent; **retains soluble fold & binding!** | **MANDATORY ZONE-C NEGATIVE CONTROL:** Confirms $\Delta\Delta G_{\text{fold}} \le 0$ (neutral or *falsely stabilizing*), quantitatively proving why Zone C MUST be masked from Pillar 2 and owned by Pillar 4! |
| **3. `Spy001 → Spy003`** | Multi-mutant maturation (**Zone A + B**) | `Tm 50 → 54 °C`, `+400×` $k_2$, `>1 mM` soluble | Predicts **neutral-to-stabilizing** $\Delta\Delta G_{\text{fold}} \le +0.5$ AND favorable $\Delta\Delta G_{\text{bind}} < 0$ (tests multi-mutant non-false-positive rate!). |
| **4. `Spy001 → Spy001_dN1dC2`** | N/C truncation (`116 → 84 aa`, **Indel**) | `99.8%` activity retention, minimal `9.1 kDa` crystal core (`4MLS`) | **`SaProt_ΔG` Indel Calibration:** Confirms `ΔG_unfold` preserved (`ΔΔG_relaxed <= +0.5 kcal/mol`) despite `32-aa` terminal truncation! |
| **5. `R2_WT → (R2CatcherB) → DogCatcher`** | `7-mut` (`R2B`) + `3-mut` (`Dog`) = **`10-mut` natural stack** (**Zone A + B**) | Precipitates `0.6 mM` → `>2 mM` soluble (`R2B`) → `k2 = 760` (`Dog`) | Tests **`10-mut` epistatic stack tolerance** (`StaB-ddG` + `ΔSaProt_ΔG` must NOT falsely veto this real `10-mut` rescue, unlike naive additive penalties!). |
| **6. `Sdy_WT_short → Sdy_DANG_short` (`I34A`) & `→ Sdy_DANG_long` (`+6 aa`)** | `1-mut` (**Zone B**) & `+6 aa` C-term β9 | `30% → 73%` (`I34A`); `73% → 26%` (autoinhibition) | `I34A` steric relief should stay fold-neutral (`ΔΔG_fold` tolerant) while `β9` extension tests `SaProt_ΔG` vs Pillar-5 autoinhibition boundary. |

### Track 3 — Quarantined Internal *De Novo* Stress Check (Strictly Outside Official `N = 22` AUROC!)
- Run the exact same calibrated 3-filter ensemble on our internal MD/design stress cases (tracked in a separate table so they never contaminate official `N = 22` literature AUROCs):
  1. **Core-melting check:** `mpnn3` (`5/5` misfolding & `350 K` MD melting) vs `res3` vs `az21` (`SaProt_ΔG` absolute $\Delta G_{\text{unfold}}$ + `Pythia` + `SolubleMPNN` NLL/res — verifies whether `SaProt_ΔG` catches `mpnn3` in `< 1 s` before spending a single second of `350 K` MD!).
  2. **11-mut stack check:** `az21` WT vs `11-mut QBAL` backside charge-balanced stack (`StaB-ddG` joint multi-mut + `ΔSaProt_ΔG` on AF3-relaxed structure + `ThermoMPNN-D` pairwise check).
  3. **Single-Cys handle scan:** `D37C` vs `E61C` / `S50C` / `E60C` across `N = 5` AF3 `apo1x` seeds (`ThermoMPNN` + `StaB-ddG` + `Pythia` + `Rosetta Cartesian ddG` tie-breaker).

---

## 6. Paywalled / Non-OA Papers Checklist for PI Download

Most 2024–2026 Pillar-2 SOTA papers (`ThermoMPNN`, `StaB-ddG`, `SaProt_ΔG`, `Stability Oracle`, `MutateEverything`, `ProteinDPO`, `Pythia`, `Pythia-PPI`, `SPURS`, `ESM-MSR`, `ProSST`, `VenusREM`, `RaSP`, `KORPM`, `DDGun3D`, `FoldX 5.0`, `Frenz 2020`) are **100% Open Access**. Only the following **6** peer-reviewed papers are paywalled/hybrid (listed in strict priority order for the PI):

| Priority | Citation & Exact Paper Title | Journal & Year | Exact DOI | Why Needed / Open Alternative |
| :--- | :--- | :--- | :--- | :--- |
| **P1 (Recommended)** | Dieckhaus, H., & Kuhlman, B. — *"Protein stability models fail to capture epistatic interactions of double point mutations."* | *Protein Science*, 34(1), e70003 (2025) | `10.1002/pro.70003` | Final peer-reviewed `ThermoMPNN-D` SI & PTMUL-D epistasis error analysis *(open bioRxiv preprint + Zenodo `13345274` already available)*. |
| **P2 (Optional)** | Dauparas, J., ..., & Baker, D. — *"Atomic context-conditioned protein sequence design using LigandMPNN."* | *Nature Methods* (2025) | `10.1038/s41592-025-02626-1` | Final peer-reviewed `LigandMPNN` SI for covalent-intermediate scoring *(open bioRxiv preprint available)*. |
| **P2 (Optional)** | Goverde, C. A., ..., Baker, D., Ovchinnikov, S., Vecchio, A. J., & Correia, B. E. — *"Computational design of soluble and functional membrane protein analogues."* (`SolubleMPNN`) | *Nature* (June 2024) | `10.1038/s41586-024-07601-y` | Full `SolubleMPNN` (`MPNNsol`) benchmark calibration tables *(weights already on `work`)*. |
| **P3 (Low)** | Park, H., Bradley, P., Greisen, P. Jr., ..., Baker, D., & DiMaio, F. — *"Simultaneous Optimization of Biomolecular Energy Functions on Features from Small Molecules and Macromolecules."* | *J. Chem. Theory Comput.*, 12(12), 6201–6212 (2016) | `10.1021/acs.jctc.6b00819` | Foundational `ref2015_cart` / Rosetta Cartesian ddG protocol *(Frenz et al. 2020 `10.3389/fbioe.2020.558247` is OA and covers the updated protocol)*. |
| **P3 (Low)** | Zhang, X. Y., ..., Li, Q. M., & Su, J. G. — *"SA-MPNN: A Sequence-Aware ThermoMPNN for Accurate Prediction of Mutational Effects on Protein Thermodynamic Stability."* | *J. Chem. Inf. Model.* (Aug 29, 2026) | `10.1021/acs.jcim.6c01644` | Only if PI wishes to inspect NVSI's wet-lab `AtBgl1A` UNcle validation *(demoted for `peptide_tag` due to ESM-2 de novo bias)*. |
| **P3 (Low)** | Xu, Y., Liu, D., & Gong, H. — *"Improving the prediction of protein stability changes upon mutations by geometric learning and a pre-training strategy."* (`GeoDDG`) | *Nature Computational Science*, 4, 840–850 (2024) | `10.1038/s43588-024-00716-2` | Only if PI adds `GeoDDG` to secondary benchmark *(superseded by `SaProt_ΔG` + `StaB-ddG`)*. |

---

## 7. Immediate Next Actions (Zero-Friction Execution Path)

1. **Day-0 Zero-Install Pilot (`< 2 min` on `work:0`):** Immediately run already-installed **`StaB-ddG`** (`stability_finetuned.pt` + `stabddg.pt`), **`ThermoMPNN-D`** (3-model ensemble), and **`SolubleMPNN`** (`score.py`) across all `N = 22` panel `apo1x`/`holo` models (`N = 5` AF3 seeds) + the `6` paired mutational ladders + quarantined `mpnn3`/`res3`/`az21`/`QBAL`/`Cys-handle` checks.
2. **Day-0 Lightweight Installs (`~15 min` total on `work`):** Install **`SaProt_ΔG`** (`yehlincho/absolute-stability-predictor` + HF `Yehlin/absolute-stability`) and **`Pythia`** (`Wublab/pythia`), then complete the full 3-filter orthogonal benchmark table (`pillar2_ddg_xval_stats.tsv`) with `mean ± SD`, `AUROC`, Mann–Whitney $p$, and Spearman $\rho$.
3. **Gate Decision:** Lock into the lab-wide base-stone pre-MD triage pipeline ONLY the Pillar-2 metrics that pass `AUROC >= 0.80, p < 0.05` on Track 1 / Track 2 while honoring the **3-Zone Stability-Catalysis Masking Law**.
