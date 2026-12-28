# Deep Scientific & Adversarial Review: *Efficient search brings accessible protein design to the laptop* (Fryer et al., Dec 2026)

- **Reviewed PDF:** [`<HOME>/Downloads/2026.12.06.771165v1.full.pdf`](file://<HOME>/Downloads/2026.12.06.771165v1.full.pdf) (23 pages, complete main manuscript + Figures 1–4 + References 1–65; Online Methods & Supplementary Tables S1–S5 are external files on bioRxiv/GitHub)
- **Citation:** Thomas J. Fryer, Lena Kiesewetter, Sergey Ovchinnikov, James J. Collins. *"Efficient search brings accessible protein design to the laptop."* bioRxiv `doi:10.64898/2026.12.06.771165`, posted December 9, 2026 (preprint text CC-BY 4.0).
- **Software & Repo Audited:** `iProteinStudio` v0.2.50 (`https://github.com/t-j-fryer/iProteinStudio`, audited `README.md`, `LICENSING.md`, `LICENSE`, `docs/reference/HEADLESS_INSTALL.md`).
- **Review Date:** `2026-12-16` | **Reviewer:** `Scientist` (`Neon High`, adversarial red-team against [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) & [`docs/HANDOFF.md`](file://<HOME>/protein-design/peptide_tag/docs/HANDOFF.md)).

---

## Executive Verdict

| Scope | Verdict | Summary |
| :--- | :--- | :--- |
| **`iProteinStudio` macOS App / Repo Code** | **HARD NO** | **No public source license** (`LICENSE`: *"No public licence is granted for the original iProteinStudio source code."*), **Apple-silicon macOS-only** (requires macOS 26.2+ for RFD4+ESMFold2), violates our Mac Login-Node rule, and lacks covalent catalysis / host-integrity / MD gates. |
| **Algorithm (`peptide_tag` Round 1)** | **HARD NO (Do Not Distract R1)** | Round 1 (`<= 20` genes) is gated by **catalytic physics** (`k_chem`: dry triad, `p_shuttle`, `pKAI`), **`k_on`/`Kd` separation**, solubility, and multi-host integrity — NOT raw `ipSAE >= 0.5` throughput. Tier 2 control MD (`114/142`) + Sprint 1/2 `v2` are already staged. |
| **Algorithm (`peptide_tag` Round 2 — Clean-Room CUDA)** | **CONDITIONAL YES** | Re-implement the **forward-pass multi-objective beam search** (`~150` lines of our own Python on `cloud` 4× RTX 4090 / `work` A100) for **Round 2 hard targets** (internal-loop complementation, `< 70 aa` ultra-mini universal catchers, sequence maturation of R1 winners) — **ONLY** with a physics-coupled reward (`Chai-1`/cross-validated predictor + catalytic triad geometry + `CamSol`/patch + `packstat`) and mandatory held-out `AF3` + `pKAI` + `3D-RISM` + `TI` MD gates. |
| **General Lab Stack (`cloud` 4× RTX 4090 + `work` A100)** | **YES (Clean-Room Algorithmic Upgrade)** | High-ROI upgrade for **hard targets** (trimers, nanobodies, flat/difficult epitopes where native sampling gets `< 5%` hit rate), **re-scoring discarded trajectories** from BindCraft/BoltzGen/RFD4, and embedding **non-differentiable physics/chemistry rewards** inside sequence–structure refinement on Linux CUDA. |

---

## 1. Core Method & Architecture — How Do They Actually Reach "Laptop" Speed?

**Critical Reality Check:** This paper introduces **ZERO new trained neural network weights, ZERO model distillation, ZERO quantization, and ZERO gradient backpropagation through structure predictors.**

Instead, "desktop/laptop protein design" comes from **three combined levers**:

1. **Downstream Forward-Pass Beam Search (`Sequence–Structure Co-Adaptation`, Fig. 1a & 2a):**
   - **Generate** starting backbones using existing models (`RFD4-Proteina`, `RFD3`, or `Boltz-2`/`ESMFold2` X-token hallucination).
   - **Iterate with branching (`B = 4` parents × `4` children/parent over `5–7` cycles for proteins, `13` cycles for small molecules):** At each cycle, inverse-fold the *newly predicted adapted structures* of the top 4 parents (using `SolubleMPNN`, `AbMPNN`, or `LASErMPNN`), refold all children with a fast forward-pass predictor (`ESMFold2-Full`, `Boltz-2`, or decoupled `ESMFold2-Fast -> NESSO`), and advance the top 4 distinct adapted structures.
   - **Open-node harvesting:** All scored proposals—not just the 4 retained parents—remain eligible as final outputs, giving **`2.8–3.1×`** more passing sequences at `ipSAE(min) >= 0.5` at **zero extra prediction cost** (p. 8).
   - **Arbitrary non-differentiable rewards:** Because no gradients are computed through the predictor, any Python scoring rule can guide selection (hotspot distance, peptide tag `pLDDT` + contact `PAE`, interface H-bond vs buried unsatisfied polar penalty, RDKit linker-exit geometry, or a separate affinity head like `NESSO`).
2. **Fast Predictor Substitution (`ESMFold2` Family Instead of Heavy Diffusion Fold/Hallucination):**
   - Replacing `Boltz-2` with `ESMFold2-Full` on identical Boltz X-token backbones boosted throughput **`2.7–4.1×`** on the same RTX 5090 (p. 5).
   - Across 4 benchmark proteins (`96–916 aa`), `ESMFold2-Fast` running on an **M4 Max MacBook Pro** was **`1.06–1.70×` faster** than `Boltz-2` running on an **NVIDIA RTX 5090** (p. 11) — proving **predictor architecture choice outweighed GPU hardware**.
3. **Apple Silicon MLX Ports + 64 GB Unified Memory (`iProteinStudio`):**
   - Packages MLX/Apple Silicon ports of existing engines (`RFD4`, `RFD3-MLX`, `ESMFold2-MLX`, `OpenFold3-MLX`, `Boltz-2`, `Protenix-v2`, `IntelliFold Full`, `MPNN`/`AbMPNN`/`LASErMPNN`, `NESSO`) inside a native macOS GUI + CLI (`studioctl`) + MCP server.
   - Exploits **64 GB unified memory** on an M4 Max MacBook Pro (not a standard 16 GB laptop) so memory-heavy predictors that OOM on a 32 GB RTX 5090 can finish locally.

### Reported Hardware, Wall-Clock Speeds, and Memory Footprints (Quote-Verified)
- **Workstation GPU benchmarks:** NVIDIA **RTX 5090 (32 GB VRAM)** (p. 5, 11).
- **Laptop benchmarks:** Apple **M4 Max MacBook Pro with 64 GB unified memory** (p. 11).
- **Single-structure prediction on M4 Max (models pre-loaded, p. 11, Fig. 3a):**
  - `SUMO (96 aa)` with `Protenix Mini`: **`0.72 s`**.
  - `Citrate synthase dimer (916 aa)`:
    - `ESMFold2Fast-600M`: **`39.1 s`**, peak **`19.5 GiB`**; with tuned low-memory settings: **`43.5 s`**, peak **`14.3 GiB`** (~1/3 of ESMFold2-Full, *"no observable difference in Cα RMSD"* across the 4 benchmark proteins).
    - `ESMFold2-Fast`: **`42.8 s`**, peak **`30.8 GiB`**.
    - `ESMFold2-Full`: **`81.7 s`**, peak **`42.8 GiB`**.
  - **Unified-memory OOM comparison (`916 aa` citrate synthase dimer, Fig. 1c & p. 11):** `IntelliFold Full` and `Protenix Constraint` completed **`5/5`** on the 64 GB M4 Max vs **`5/5` OOM** on the 32 GB RTX 5090 under matched settings (`IntelliFold Full` completed on RTX 5090 only with separately optimized CUDA settings; `Protenix Constraint` still failed).
- **Full laptop design campaigns on M4 Max (separate AF3 verification time EXCLUDED):**
  - `PD-L1` (`120 aa`, 50 RFD4 families): **`9.48 h`** -> `2,284` AF3-confirmed designs (`49/50` families) = **`240.9`/hr** (`1,498` at `>= 0.65` from `43` families) (p. 11).
  - `α-bungarotoxin` minibinders (`RFD4` beam): **`3.76 h`** -> `531` ESMFold2-Full passes (`18` families), **`290` AF3-confirmed** (`12` families); `74` at stricter `>= 0.65` in both (p. 12–13).
  - `α-bungarotoxin` nanobodies (`RFD4` beam): **`4.54 h`** -> `101` ESMFold2-Full passes, **`23` AF3-confirmed** (`4` families) (p. 13).
  - `Myc` peptide-tag binders (`RFD4` beam): **`3.55 h`** -> `1,194` ESMFold2-Full passes (`392` from `19` families at strict `pLDDT >= 70, PAE <= 5 Å`) (p. 13).

---

## 2. Quote-Verified Strengths (Pros)

1. **Large Sequence-Throughput Gains on Identical Hardware (RTX 5090, `120 aa` Minibinders, 4 Monomers: PD-L1, IL-7Rα, Insulin R, PDGFRβ):**
   - `RFD4 + SolubleMPNN + ESMFold2-Full beam search` achieved **`469–1,159` designs/GPU-hour** passing BOTH `ESMFold2-Full` (`ipSAE(min) >= 0.5` + hotspot contact) and held-out `AF3` (`3/5` seeds passing) (p. 8, Fig. 2d).
   - Geometric-mean AF3-confirmed throughput improvements: **`7.4×`** over native RFD4, **`23.5×`** over Proteina-Complexa native, **`374×`** over BindCraft2 native Accepted, **`457×`** over BoltzGen native passes (BoltzGen had AF3 passes on only 2/5 targets: PD-L1 `6.30/hr`, IL-7Rα `0.413/hr`) (p. 7–8).
   - **High backbone rescue:** **`88–100%`** of starting RFD4 backbones produced `>= 1` passing design under beam search, vs `43–71%` iterative and `15–49%` native (p. 7). Family-weighted mean `ipSAE(min)` across *all newly generated* designs (including discarded/off-target ones) rose from `0.198–0.361` (cycle 1) to `0.605–0.701` (cycle 7) in `88–98/100` families (p. 7).
2. **Genuine Hard-Target Rescue Where Native Sampling & Baselines Get Zero:**
   - **TNFα trimer (`120 aa` minibinders):** BindCraft2, BoltzGen, Proteina-Complexa, iterative RFD4, AND **RFD4's own native latent beam search** (`74` seqs from `25` trajectories) ALL yielded **`0`** AF3-confirmed designs. Downstream `RFD4 -> ESMFold2-Full beam` yielded **`18`** jointly confirmed designs (`1.23/GPU-hr`), and `RFD3 -> ESMFold2-Full beam` yielded **`87`** jointly confirmed designs (p. 8).
   - **α-bungarotoxin nanobody:** Native, fixed-backbone, and iterative all yielded **`0`**; beam search yielded **`23` AF3-confirmed** nanobodies (`4` families) in `4.54 h` (p. 13).
   - **Mal d 1 Epitope 2 (revised rigid-target RFD4):** Native and fixed-backbone yielded `0/100`; beam search yielded `98` passes (`4` families, `61` strict) (p. 14).
   - **Biotin small-molecule binders (M4 Max, `Boltz >= 1.7` + linker-exit geometry):** Fixed MPNN and 5-round iterative yielded **`0`**; RFD4 native latent beam yielded `1` (`1.56 h`); downstream Boltz-guided beam search from native RFD4 starts yielded **`205` passes (`11` families, `10.1/hr`, `15.9×` faster)** (p. 16).
3. **Retrospective Predictor Calibration (`N = 563` Previously Tested Designs, `85` Confirmed Binders):**
   - `ESMFold2-Full ipSAE(min)` achieved the highest pooled average precision (**`0.475`**) among `ipSAE`/`ipTM`/`ipDAE`, placing `27/50` confirmed binders in its top 50; `>= 0.5` gave `66%` recall / `42%` precision; `>= 0.65` gave `45%` recall / `51%` precision; `> 0.8` gave `5/5` (`100%` precision, `6%` recall) (p. 11).
4. **Decoupling Generation from Rigid Native Filters Recovers Lost Winners:**
   - Re-scoring ALL BindCraft2 PD-L1 designs with ESMFold2-Full instead of using only BindCraft2 `Accepted` jumped AF3-confirmed hits from `28` (of `33` Accepted) to **`179`** (`6.4×`!) (p. 6).
   - Re-screening all BoltzGen PD-L1 designs with ESMFold2-Full boosted AF3 confirmation from `7.5%` (`29/387` native passes) to **`29%`** (`31/108`), slightly increasing AF3 hits while cutting AF3 inference volume by `3.6×` (p. 6–7).
5. **Non-Differentiable Multi-Objective Chemistry & Linker-Exit Rewards Work:**
   - **Peptide tags (HA/Myc):** Combining `tag pLDDT + contact PAE` with **explicit interface chemistry** (peptide H-bonds + penalty on buried unsatisfied polar atoms, `Confidence + chemistry ×4`) outperformed confidence alone (`69` strict designs / `5` families vs `48` / `3` families across 10 shared families) and chemistry alone (`29` / `2`) (p. 13).
   - **Conjugated small molecules:** RDKit-based separation of core contacts, attachment-atom burial, solvent exposure, and **linker-exit channel geometry** (explicitly modeled on streptavidin–biotin where the attachment atom is buried yet the linker exits cleanly to solvent) (p. 16).
   - **Decoupled fast predictor + specialized scorer (`ESMFold2-Fast -> NESSO`):** Yielded `101` biotin designs (`15` families, `10.48/hr`), demonstrating clean plug-and-play scoring modularity (p. 16–17).

---

## 3. Adversarial Red-Team & Limitations (Cons & Blind Spots)

### (1) ZERO Wet-Lab Validation — 100% In-Silico Predictor-Agreement Preprint
- **Direct quote (p. 19):** *"The improvements we report here are computational and should be interpreted accordingly... agreement between structure predictors does not establish that a protein will bind its target or perform its intended function. To investigate how these computational improvements translate into experimental success, we have ordered 14,346 designs across 8 molecular targets... The experimental results will be reported in a subsequent version of this work."*
- Fig. 1d explicitly notes: *"Binding remains untested."*
- **Biophysical reality (`peptide_tag` cross-validation):** Static structure-predictor agreement (`ESMFold2`/`AF3`/`Boltz`) is blind to **expression yield, aggregation/solubility, `k_on`/`k_chem` kinetics, buried pocket waters, and active-site `pKa`**.

### (2) Severe Goodhart's Law / `ESMFold2-Full` Reward Hacking on Loops & Hard Targets
The authors' own held-out AF3 confirmation data expose steep predictor overfitting as conformational flexibility rises:
- **Monomeric helical minibinders (`RFD4`):** AF3 confirmation drops from **`62–88%`** (native RFD4) to **`50–71%`** (beam search) (p. 6, 8).
- **PD-L1 Nanobodies (CDR loops):** AF3 confirmation drops **`−24.8` percentage points** (`95%` family-bootstrap CI `−37.8` to `−9.1`) from **`63%`** (iterative) down to **`38%`** (beam search) (p. 9).
- **TNFα Nanobodies (hard target + loops):** **Catastrophic predictor hacking** — **`447`** designs passed `ESMFold2-Full`, yet **only `3` (`0.67%`) passed AF3**, and **`0/447`** passed the stricter cutoff in both predictors (p. 9)!
- **Glaring Missing AF3 Checks:** Held-out AF3 confirmation is **NOT reported at all** for HA/Myc peptide tags (Fig. 3d), Mal d 1 (Fig. 3e), or biotin/fluorescein/streptavidin motif scaffolding (Fig. 4) — in Fig. 4, `Boltz-2` both guided the search AND scored the final pass rates (`Boltz >= 1.7`, `apo RMSD <= 2.0 Å`), a classic circular self-consistency loop.

### (3) "Sequences/Hour" Inflates Sibling Copies While *Reducing* Backbone Diversity ("Families/Hour")
- Counting every open proposal across `4 parents × 4 children × 7 cycles` produces dense clusters of sequence-similar siblings from the same parent backbone.
- Consequently, on all 4 monomeric targets at `>= 0.5`, **native RFD4 sampling or simple iteration yielded MORE productive families per hour than beam search** (p. 8):
  - **PD-L1 nanobodies:** beam search gave **`9` productive families/hr** vs **`28` iterative** and **`46` native RFD4** (**`5.1×` lower scaffold diversity rate**, p. 9).
  - **PD-L1 on MacBook Pro:** beam search gave `240.9` seqs/hr but only **`5.2` productive families/hr** vs **`23.1` iterative** (**`4.4×` lower**, p. 12).
- Even "productive family" tracks *ancestry*, NOT structural/sequence diversity (authors admit p. 5, 19).
- **Operational takeaway:** Dense local sequence exploration helps if you screen **14,346 yeast-display clones**. For a **`<= 20`-gene boutique wet-lab order**, raw `sequences/hr` is a misleading vanity metric unless paired with strict per-family capping (`1–2` designs/family) and structural clustering!

### (4) Throughput Accounting & Apples-to-Oranges Baseline Inflation
- **Excluded AF3 verification cost:** Every headline throughput rate **excludes AF3 runtime** (Fig. 1c, 2, 3b). On the MacBook Pro PD-L1 run (`9.48 h`), `2,284` designs passed AF3 at `70.4%` confirmation -> requiring **5-seed AF3 on `~3,244` sequences (`~16,220` AF3 predictions!)** run off-laptop on MIT's HPC cluster (`ORCD Engaging`). That omitted AF3 bill completely dwarfs the `9.48 h` laptop search!
- **Unfiltered `ipSAE` vs Multi-Filtered `BindCraft2 Accepted`:** BindCraft2's `Accepted` set enforces strict Rosetta physics, packing, buried-unsat H-bonds, and developability filters (and achieved `80%` AF3 confirmation, p. 6), whereas beam search filtered ONLY on `ESMFold2-Full ipSAE(min) >= 0.5` + hotspot distance — **ZERO solubility, ZERO aggregation, ZERO apo stability, ZERO `apo 2×` homodimer domain-swap checks, ZERO Rosetta `packstat`/`dG`**. When BindCraft2's native filters were bypassed (screening all BindCraft2 designs with ESMFold2-Full), the Mac beam advantage shrank from **`25.8×` to `4.35×`** (p. 11–12).

### (5) Specific Red-Team Stress Test Against `peptide_tag` Requirements
- **(a) Sub-Ångström Catalytic Triad & Dry Pocket (`Lys–Asp + Glu` + `Y66` Oxyanion Hole):**
  - Their sole motif-scaffolding benchmark (Fig. 4f, 9-residue streptavidin biotin pocket) used a **loose `apo motif RMSD <= 2.0 Å`** cutoff and `6 Å` ligand contact cutoff, relied on **motif-template-guided Boltz** during refinement, and lacked AF3, MD, `3D-RISM` water-dryness, and `pKa` checks.
  - **`2.0 Å` RMSD is far too coarse for room-temperature covalent catalysis.** Our unified `N=23` Catcher cross-validation proves spontaneous PBS catalysis requires sub-Ångström sidechain pre-organization (`Lys NZ–Asp CG <= 3.8 Å`, `p_shuttle >= 50%`), bone-dry low-dielectric burial (`3D-RISM` & `2 ns` TI MD `waters_4A_nz <= 0.05`, `AUROC 0.90–1.00`), and shifted physiological `pKa` (`pKAI`, `AUROC 0.978`).
  - Their finding that *"holo binding reward alone outperformed apo+holo reward"* (`37` vs `16` passes, Fig. 4f) **does NOT transfer to Tag–Catcher catalysis:** streptavidin wants a rigid pre-formed cavity; a fast Catcher must stay **open/accessible in apo** (`k_on`, zero closed kinetic trap) yet **snap tightly closed and desolvate the triad** upon Tag binding (`k_chem`).
- **(b) Short Linear/Hairpin Peptide-in-Cleft Tag–Catcher Co-Design vs Globular Binders:**
  - Fig. 3d (HA/Myc) designs a **one-sided non-covalent binder against a fixed external epitope tag**, NOT a **co-designed covalent Tag–Catcher pair** with $\beta$-strand complementation, single universal backside cargo-exit geometry, and zero host perturbation.
  - No multi-host fusion checks (`sfGFP`, `MBP`, 2-chain dimeric `1HZH` Fc), no `nontag_ipSAE <= 0.05` anti-overfitting guard, and no 5-point local host-integrity gate were tested.
  - *Useful silver lining from Fig. 3d:* `tag pLDDT + contact PAE + explicit H-bond/anti-BUNS chemistry` clearly beat confidence alone (`69` vs `48` strict hits), and comparing flexible-tag vs structured-tag starts revealed target-dependent gains (HA needed flexible starts `9/500` vs `0/100`; Myc favored structured starts `11/100` vs `4/100`).

### (6) Licensing & Platform Lock-In Blockers (Repo-Verified)
- **All-Rights-Reserved Source License:** `https://github.com/t-j-fryer/iProteinStudio/blob/main/LICENSE` explicitly states:
  > *"No public licence is granted for the original iProteinStudio source code."*
  We **cannot** legally copy, modify, or integrate `iProteinStudio` code into our pipelines. (Underlying models keep their upstream licenses; AF3 weights are non-commercial and excluded.)
- **macOS-Only Lock-In:** Runs strictly on native Apple-silicon macOS (macOS 14+; **macOS 26.2+ required** for recommended RFD4 + ESMFold2 engines) — **zero Linux/CUDA support** for our `cloud` 4× RTX 4090s or `work` A100 80GB. And our Mac is strictly a **login node ONLY** per lab policy (`~/.gemini/GEMINI.md`).

---

## 4. Concrete Usage Recommendations

### A. For `peptide_tag` (`Round 1` vs `Round 2`)
1. **`iProteinStudio` Software:** **NO** (unlicensed source, macOS-only, violates login-node policy, no catalysis/MD gates).
2. **`peptide_tag` Round 1 (`<= 20` AA-only genes):** **HARD NO — do NOT add or swap into Round 1.**
   - Keep full focus on finishing Tier 2 Control MD (`114/142` -> `142/142`), locking AUROC cutoffs, running Sprint 1 & 2 `v2` (`30` de novo + `7` natural pairs), blind `DLL4-C3` pre-flight check, and `gemini-4-carbon-high` audit.
3. **`peptide_tag` Round 2 (Internal Loops, `< 70 aa` Ultra-Mini Universal Catchers, & R1 Winner Maturation):** **CONDITIONAL YES — build our own clean-room Linux/CUDA Physics-Guided Beam Search (`~150` lines Python) on `cloud` 4× RTX 4090s.**
   - **Exact Plug-In Stage:** Immediately **after `RFD4` backbone generation (or starting from Round 1 wet-lab winners)**, replacing single-pass fixed-backbone `LigandMPNN` on hard targets (internal-loop $\beta$-hairpin/cleft insertion, ultra-mini backside-exit Catchers, or `k_on`/`Kd` affinity maturation).
   - **Mandatory `peptide_tag` Modifications (Never Copy Naive `ipSAE`-Only Search):**
     - **Inverse Folder:** `LigandMPNN`/`SolubleMPNN` + `ThermoMPNN-D` (`AUROC 1.00`) with catalytic triad (`Lys`, `Asp`, `Glu`, oxyanion H-bond) locked.
     - **Fast Fold Engine (`cloud` 4× 4090):** Cached `Chai-1` (`4.6×` speedup, already cross-validated at `0.77` on our Catcher panel) — or `ESMFold2-Full` **only after** cross-validating it on our unified `N=23` Catcher panel and checking upstream weights license.
     - **Composite Non-Differentiable Beam Reward (using proven Option A winners):**
       `tag pLDDT + interface confidence` + **hard catalytic triad geometry (`Lys NZ–Asp CG <= 3.8 Å`, `Glu` shuttle `<= 3.5 Å`)** + **explicit interface H-bond / anti-BUNS** + **`CamSol` + `q7.4/pI` solubility guard (`AUROC 0.931`)** + **interface `packstat`/`sc_value` (`AUROC 0.918`)** + **`0` host-tail hijack**.
     - **Diversity Cap & Downstream Gate:** Retain only top `1–2` sequences per structurally clustered family (avoid sibling bloat), then run our full held-out gate: **5-seed `AF3` (multi-host N/C/internal-loop + 2-chain dimeric Fc + `apo 2×` homodimer) -> `pKAI` (`0.978`) -> `3D-RISM` (`0.90–1.00`) -> `2 ns`/`20 ns` covalent `TI` MD (`1.00`)**.

### B. For Our General Protein / Binder Design Lab Stack (`cloud` 4× RTX 4090s + `work` A100 80GB)
We can capture **100% of the paper's real algorithmic speedup legally on Linux CUDA** (where `work` A100 80GB has more dedicated HBM than a 64 GB Mac and `cloud` 4× RTX 4090s run 4 parallel workers for free):
1. **Adaptive Hybrid Search Policy (Best of Both Worlds):**
   - On **easy targets** (native RFD4 hit rate `>= 10%`): stick to wide native RFD4 + 1–2 round iterative refinement to maximize **structural family diversity per GPU-hour** (critical for `<= 20–96` gene wet-lab budgets).
   - On **hard targets** (trimers, nanobodies, flat/glycan epitopes where native hit rate `< 5%`, e.g. TNFα-class problems): switch to **clean-room `B=4 × 4` forward-pass beam search** (`5–7` cycles) to rescue families that single-pass generate-and-filter misses.
2. **Decouple Generation from Filtering Across Existing Pipelines:**
   - Stop letting strict upstream filters (BindCraft / BoltzGen native waterfalls) silently throw away `80%+` of viable backbones — re-score all generated trajectories with a fast calibrated predictor (`ESMFold2-Full` or cached `Chai-1`) before selecting diverse family leaders for `AF3`.
3. **Evaluate `ESMFold2-Full` / `ESMFold2Fast-600M` on `cloud` 4× RTX 4090 (24 GB VRAM):**
   - For standard `150–450 aa` binder complexes, `ESMFold2-Full` / `600M` fits easily inside 24 GB VRAM (`14–20 GiB` even at `916 aa` for `600M`) and runs in seconds — making it a strong candidate for a **Stage-1 fast filter / beam-search oracle** ahead of `Chai-1` and `AF3`, provided we always guard against loop overfitting (`-25%` to `-99%` AF3 drop) with held-out `AF3` confirmation and check upstream weights licensing before deployment.
