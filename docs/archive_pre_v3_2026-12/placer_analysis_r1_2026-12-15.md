# Deep Full-Text Biophysical Analysis of Baker Lab's **PLACER** for `peptide_tag` (Round 1)

**Date:** `2026-12-15`  
**Author:** `sci-placer-r1` (`Scientist` Specialist)  
**Source PDF Audited (Full 9 Pages + Figures 1–4 + Methods):**  
[`anishchenko-et-al-2025-modeling-protein-small-molecule-conformational-ensembles-with-placer.pdf`](file://<HOME>/Downloads/anishchenko-et-al-2025-modeling-protein-small-molecule-conformational-ensembles-with-placer.pdf)  
- **Full Citation:** Anishchenko, I., Kipnis, Y., Kalvet, I., Zhou, G., Krishna, R., Pellock, S. J., Lauko, A., Lee, G. R., An, L., Dauparas, J., DiMaio, F., & Baker, D. (2025). *Modeling protein–small molecule conformational ensembles with PLACER*. **PNAS**, Vol. 122, No. 45, `e2427161122` (published Nov 4, 2025; `https://doi.org/10.1073/pnas.2427161122`).  
- **Code & Weights:** `https://github.com/baker-laboratory/PLACER` (deposited Jan 28, 2025; Zenodo retroaldolase set `10.5281/zenodo.14591000`).  
- **IP Note (p. 1, Competing Interest Statement):** University of Washington filed provisional patent App. No. `63/535,404` covering the PLACER network (formerly `ChemNet`), licensed to Vilya (D.B. cofounder). This covers the neural network tool itself, not our `peptide_tag` protein sequences, though commercial deployment of PLACER weights in a proprietary pipeline should note licensing terms.

**Project Anchors Cross-Checked:**  
[`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) · [`unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md) · [`spec_xval_tier1_tier2_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/spec_xval_tier1_tier2_2026-12-15.md) · [`r3_three_way_calibration_report_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/r3_three_way_calibration_report_2026-12-12.md) · [`audit_synthesis_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/audit_synthesis_2026-12-15.md)

---

## 0. Executive Verdict

> **Strategic Classification: Category (ii) — Narrow Complementary Filter Only (DEFER during Round 1 Pre-Order Lock; Optional `< 30 min` Off-Peak Cross-Validation on `N = 22` Strictly for Round 2 Large-Library Pre-MD Triage)**

1. **PLACER is architecturally inapplicable to 3.5 of `peptide_tag`'s 4 core bottlenecks:**
   - **Cleft Opening / Self-Zipping (`5 Å ↔ 18 Å`):** **0% relevant** — PLACER clamps polypeptide backbone atoms (`N, CA, C`) outside the 8-hop crop center with only `σ = 0.1 Å` jitter (*Materials & Methods*, p. 7 col. 2) and explicitly *"does not predict protein backbone structure"* (*Conclusions*, p. 7 col. 1).
   - **Host-Fusion Steric Clearance / Arm-2 Ejection / `sfGFP` Tail Hijack / Dimeric `1HZH` Fc (`H+K`):** **0% relevant** — hard `600` heavy-atom crop ceiling (`~75` residues, `5–7.5×` too small for `sfGFP`/Fc fusions; p. 4 col. 1, p. 7 col. 2) plus fixed backbone.
   - **Colloidal Solubility / `apo2x` / Unbound *cis*-Proline (`t5_r8` `Ser8–Pro9`) Equilibrium:** **0% relevant** — trained strictly in vacuum with **all water molecules excluded** (p. 3–4, p. 7 col. 2), zero hydrogens/ions/pH, and fixed backbone.
   - **Catalytic Active Site (`Lys–Asx–Glu/Asp`, `Tyr66-OH`):** **Structurally blind to our #1 de novo catalytic killer (`waters_4A_nz`, e.g., `bb04_v04` `2.638` waters → `0.000` shuttle) AND guaranteed blind to `ctl_spy003_e77q` (isosteric `Gln` vs `Glu` with zero hydrogens/protonation chemistry).** It also **trails AlphaFold 3 (`51%` vs `58%` on PoseBusters, p. 5 col. 1) and physics-based Rosetta `GALigandDock` (`41.8%` vs `51.6%` on Astex, p. 4 col. 2) in the `< 1 Å` sub-Å high-precision regime** — right where `0.5 Å` H-bond shifts control isopeptide catalysis (p. 5 col. 1–2).
2. **Its ONE genuine niche — and why it MUST NOT disrupt Round 1:**
   - PLACER generates a `50`-model side-chain conformational ensemble in **`~1–2.5 min/complex` on 1 GPU (`~40–90×` faster than `5 ns × 3` explicit-solvent TI MD)**. In protein-only side-chain mode (`--no-use_sm --target_res`), it *could* provide a fast **Round 2 `Tier 1.5` pre-MD triage filter** (when screening `> 200–1,000` *de novo* Catcher+Tag variants) to catch side-chain rotamer flopping or local steric clashes missed by single-model AF3 (`ctl_spy001_e77d`, `ctl_sdy_wt_short`, `ctl_r2`, `ctl_dnipb2_split`) — **provided** a `< 30 min` off-peak cross-validation on our `N = 22` panel proves it beats `Tier 0 (PROPKA3) + Tier 1 (AF3)` by `ΔAUROC >= +0.05` **without relying on pre-2023 PDB crystal memorization (`4MLI`, `4MLS`, `2WW8`, `3KPT`, `3PHS` are all in PLACER's pre-Jan-2023 PDB training set!)**.
   - **Immediate Round 1 Decision:** **DO NOT insert PLACER into the Round 1 critical path** (`Tier 1 AF3/Chai-1` + `Tier 2` explicit-solvent MD are already running and cover our `<= 20`-gene Round 1 shortlist directly with true water/protonation physics). Run the optional `< 30 min` `N = 22` validation ONLY after Tier 1/Tier 2 finish, strictly to decide whether PLACER earns a Round 2 high-throughput screening slot.

---

## 1. Exact Architecture, Inputs, Clamping Rules & Quantitative Benchmarks (Quote-Verified)

### 1.1 Molecular Representation & What Is Omitted

| Component | Exact PLACER Specification | Quote-Verified Source (PDF Page / Section / Fig.) |
|---|---|---|
| **Graph Nodes** | **Heavy atoms ONLY** (non-hydrogen atoms uniform across protein, NA, small molecules, metals). **Hydrogen atoms are completely omitted.** | *"nodes representing individual heavy atoms (hydrogen atoms are not modeled to reduce computation cost)"* (p. 2 col. 1; Fig. 1C, p. 3; Methods, p. 7 col. 2) |
| **Graph Edges** | Chemical bonds from CCD (polymer + non-standard + small molecules) + inter-residue/covalent `struct_conn` edges from PDBx/mmCIF + **integer bond-separation** 2D pair feature. | *"Edges are added to connect subgraphs representing individual residues within a polymer chain... as well as are edges parsed from the `struct_conn` data records"* (p. 7 col. 2); bond separation ablation (p. 2 col. 2, Fig. 2B–C) |
| **Chirality** | Explicit `(O, A, B, C)` clockwise tetrahedral/pyramidal tuples enforced via type-1 SE(3) vector gradient bias $\vec{f}_{R/S} = \nabla_{\vec{r}}(V - V_{R/S})^2$, $V = \vec{e}_A \cdot (\vec{e}_B \times \vec{e}_C)$, $V_{R/S} = \mp \frac{4}{3\sqrt{3}}$. | p. 2 col. 1; Fig. 1C & 1E (p. 3) |
| **Explicit Water** | **EXCLUDED 100% from training & validation.** Zero water molecules modeled. | *"only water molecules were excluded"* (p. 4 col. 1); *"keeping all molecular content; only water molecules are excluded"* (Methods, p. 7 col. 2) |
| **pH / Protonation / Ions** | **NONE.** No hydrogens, no protonation states (`LYN`/`LYS`, `ASH`/`ASP`, `GLH`/`GLU`), no ionic strength (`150 mM NaCl`), no dielectric continuum. | Direct consequence of heavy-atom-only PDBx/mmCIF graph + water exclusion (p. 2 col. 1, p. 7 col. 2) |
| **Network Core** | 3-track (1D atom, 2D pair, 3D coords), **8 weight-shared iteration blocks**, 32-nearest-neighbor atom graph (16 spatial + 16 chemical-graph hops), `SE(3)-Transformer` + structure-biased 2D pair updates. | p. 2 col. 1–2; Fig. 1D (p. 3) |
| **Losses & Confidence Heads** | All-atom `FAPE_allatom` (aligned on every 3 bonded atoms `a,b,c`, clamped at `10 Å`, Fig. 1F) + bonded geometry losses (Stage 2). Outputs per-atom `pLDDT`, pair `pDE` (signed distance error), and per-atom variance $\sigma_i^2 \Rightarrow \text{pRMSD} = (\frac{1}{N}\sum \sigma_i^2)^{1/2}$ (Fig. 1G). | p. 2 col. 2; Fig. 1F–G (p. 3) |
| **Training Data** | **CSD v5.43** (`226,684` train / `7,116` val organic molecules, `3–80` heavy atoms, R-factor $\le 7.5\%$) + **PDB before Jan 12, 2023** (`112,828` train / `7,090` val X-ray/EM $\le 2.5\text{ \AA}$, `<10%` unresolved, `<20` non-standard residues, asymmetric units kept intact). | p. 2 col. 2, p. 4 col. 1; Methods, p. 7 col. 1–2 |

### 1.2 Exact Crop Size & Fixed vs. Flexible Atom Rules

From **Materials & Methods ("Training on the PDB", p. 7 col. 2)** — this is the single most important paragraph for evaluating PLACER against `peptide_tag`:

> *"PDB structures were **cropped to at most 600 heavy atoms** to fit the GPU memory. First, we split all atoms in the input structure into four classes (protein, NA, small molecule, and metal), then randomly choose one of these classes with ratios 1:1:5:1, and finally sample a random heavy atom from the selected class to be the center of the cropped region. ... Atom coordinates in the crop undergo corruption. First, we collect all atoms in the **8-hop neighborhood of the crop center** in the chemical graph and add them to the corruption set. **Backbone atoms in polypeptide (N, CA, and C)**, polyribo- and polydeoxyribonucleotide chains (O3′, C3′, C4′, C5′, O5′, and P) **which are not part of the corruption set are kept fixed with only a minor Gaussian noise ($\sigma = 0.1\text{ \AA}$)** added to the atom coordinates to make the network more robust to small displacements in atomic coordinates of the backbone atoms (43). **All the remaining nonbackbone atoms are included in the corruption set.** ... If a connected component has fixed backbone atoms, then the corrupted atoms in that component are initialized with the coordinates of the closest backbone atom in the graph... Finally, Gaussian noise with **$\sigma = 1.5\text{ \AA}$** is applied to all atoms in the corruption set."*

**Four Critical Architectural Consequences:**
1. **`600` Heavy-Atom Spatial Ceiling = Only `~75–77` Residues:** At `~7.8` heavy atoms/residue, PLACER sees ONLY a local `~12–15 Å` sphere around the active site — **smaller than even a single intact `SpyCatcher003 + SpyTag003` complex (`132 aa ≈ 1,030` heavy atoms)**, and `5–7.5×` smaller than `sfGFP`/Fc host fusions (`2,800–4,500` heavy atoms).
2. **Polypeptide Backbones Are Clamped Rigid (`σ = 0.1 Å`):** Outside 8 covalent hops of the crop center (and even `Lys:NZ → CA` is already `6` hops, so 8 hops reaches at most `1–2` immediately adjacent backbone atoms!), `N, CA, C` coordinates are **frozen to the input structure** (AF3 or crystal). PLACER explicitly *"does not predict protein backbone structure"* (p. 7 col. 1).
3. **Side Chains & Small Molecules Are Rebuilt From Scratch Every Draw:** Because side chains are collapsed to their backbone atom and noised (`σ = 1.5 Å`), repeating inference `N = 50` times generates a stochastic side-chain + ligand conformational ensemble **strictly conditioned on the fixed input backbone**.
4. **Covalent Modifications & Protein-Only CLI Modes (`baker-laboratory/PLACER`):**
   - Protein-only side-chain ensembles use `--no-use_sm --target_res <chain-resno>` (no small-molecule ligand required).
   - Covalent crosslinks can be supplied via PDBx/mmCIF `struct_conn` or CLI `--bonds` (e.g., `"A-42-ALA-CB:B-173-JRP-CL:<len>"`), and small-molecule bonding/hybridization via `--ligand_file LIG:ligand.sdf`. However, an **inter-chain sp3 tetrahedral intermediate (`TI`)** bridging `Catcher:Lys:NZ` and `Tag:Asx:CG` is **not** a standard CCD residue and requires custom mmCIF/topology + chiral-tuple engineering (see §3A).

### 1.3 Runtime Comparison: PLACER vs. OpenMM Explicit-Solvent MD

| Method | Hardware | Measured / Documented Runtime | Cost for Full `N = 22` Panel | What It Actually Samples |
|---|---|---|---|---|
| **PLACER (`50` models/complex)** | `1×` GPU (RTX 4090 / A100) | **`1–3 s/model`** (`~50–150 s`, i.e., **`~1–2.5 min/complex`**; CPU: `~1 min/model` on 8 cores, per `baker-laboratory/PLACER` docs) | **`~20–55 min`** (`1×` GPU; `< 30 min` on A100 / 2× 4090) | Heavy-atom side-chain rotamers in `<= 600`-atom vacuum crop on **fixed backbone** (`0` water, `0` H, `0` pH) |
| **Tier 0 (`PROPKA3` + SASA/SAP)** | `work` CPU | `< 1 s/structure` | **`< 5 min`** (`105` structures) | Static triad `pKa`, hydrophobic surface patches, net charge (`pI`) |
| **Tier 1 (`AF3` + `Chai-1`, `5` seeds)** | `work:0` A100 + `cloud:0` 4090 | `~2–4 min/complex` (`25` models) | **`~1.5–2.1 h`** (full holo + apo1x + apo2x + hosts) | Full-length protein + peptide backbone folding, binding, autoinhibition, host-loop integrity |
| **Tier 2A (`TI` MD, `5 ns × 3` reps)** | RTX 4090 / A100 | `~200–250 ns/day` (`dt=1 fs` TI core) → **`~30–35 min/traj`** (`~1.5 h/control` for `3` reps; `20 ns` = `~2 h/traj`) | **`~4–6 h`** parallel across `work:0 + cloud:0,1 + Colab A100` | Full explicit-solvent `ff19SB + OPC + 150 mM NaCl` dynamics: **`waters_4A_nz`**, proton-shuttle geometry (`p_dual_reach`, `p_shuttle`), oxyanion H-bonds (`Y66-OH` vs water), flexible backbone |
| **Tier 2B (`apo` MD, `10–20 ns × 3`)** | RTX 4090 | `~881 ns/day` (`dt=4 fs` HMR, verified on `4MLI`) → **`~16–32 min/traj`** | Bundled inside Tier 2 (`~4–6 h` fleet) | Cleft opening/zipping (`n_HB_b3b4`), `350 K` unfolding, dynamic `hyd_sasa_per_res_A2`, `cleft_ca_rmsf` |

**Speed Verdict:** PLACER is **`~40–90×` faster** than `5 ns × 3` explicit-solvent TI MD (`~1–2.5 min` vs `~90 min` per complex), **but** speed is worthless if the method is physically blind to the failure modes that kill our designs.

### 1.4 Author-Reported Benchmarks, Limitations & Hidden Biophysical Traps

1. **Sub-Å Accuracy Ceiling (`< 1 Å` Regime — Crucial for Catalysis!):**
   - **Astex Non-Native Docking (`65` targets, `1,112` structures, `1,000` models/pair; p. 4 col. 2, Fig. 3G):** PLACER (`pRMSD`) wins `< 2 Å` (**`82.4%`** vs Rosetta `GALigandDock` `73.6%`), **but loses by `-9.8%` at `< 1 Å` (`41.8%` vs `51.6%`)**. Adding physics-based Rosetta minimization + $\Delta G$ rescoring rescues `< 1 Å` by **`+7.3%`** (p. 4 col. 2, Fig. 3G).
   - **PoseBusters Unseen Subset (`118` complexes absent from PLACER train/val, `100` models/pair, given exact crystal backbone & site; p. 5 col. 1):** PLACER beats AF3 at `< 2 Å` (`84%` vs `77%`), **but AF3 STILL BEATS PLACER at `< 1 Å` (`58%` vs `51%`)**, even though AF3 solved full *de novo* folding + docking while PLACER was handed the crystal backbone!
   - **Why this matters:** The authors themselves emphasize on **p. 5 col. 1–2**: *"As **0.5 Å deviations in distance and 30-degree deviations in angle** can have large effects on hydrogen bonding energies, the level of accuracy in positioning required is quite high."* PLACER's weakest accuracy regime (`< 1 Å`) is precisely the regime needed to distinguish active `Spy001` from `-1 CH2` misaligned `Spy001_E77D`!
2. **Imperfect Scoring & High False-Positive Overlap on Designed Enzymes:**
   - **Fig. 3F caption (p. 5):** *"Scoring by pRMSD is however still not optimal (orange vs. gray dashed curve)"* (`~82%` selected vs `~92%` oracle best-sampled at `N = 1,000`).
   - **Retro-Aldolase Prospective Screen (`320` NTF2 designs, Fig. 4F, p. 6–8):** While PLACER enriched active hits (top hit `cnRA-50`, $k_{\text{cat}}/K_M = 11,000\text{ M}^{-1}\text{min}^{-1}$, Fig. 4G), **Fig. 4F visibly shows heavy overlap between `inactive` (pink) and `kcat/KM > 10³` (blue) distributions at low `side chain pRMSD` (`0.8–1.8 Å`)**! Furthermore, selecting designs required fitting a **supervised logistic regression model on a preliminary wet-lab active/inactive training batch** (Methods, p. 8 col. 1), and IVTT apparent activity confounded intrinsic catalysis with soluble expression (p. 8 col. 2).
   - **Why `RA95` showed dramatic Fig. 4B separation (`4.7 Å → 1.5 Å`):** In `RA95` steps 1–2, the active-site Lys is covalently tethered to a **bulky, freely rotatable bicyclic naphthyl substrate (`methodol`)** inside an open cavity (Fig. 4A, C, E) where poorly packed designs allow `3–5 Å` ring flips. By contrast, in `apo` `RA95` (no bulky small molecule — closer to a pure side-chain triad!), `pRMSD` only shifted modestly (`~1.7 Å` in `RA95.0` → `~0.9 Å` in `RA95.5-8FF112L`, Fig. 4B).
3. **CRITICAL HIDDEN CONFOUNDER — Pre-2023 PDB Data Leakage on Our `N = 22` Natural Controls:**
   - PLACER trained on **`112,828` PDB structures deposited before January 12, 2023** (p. 7 col. 1), parsing entire asymmetric units **including `struct_conn` covalent crosslinks** (p. 7 col. 2).
   - That training corpus **directly contains** the exact crystal structures of `SpyTag001/SpyCatcher001` (`4MLI`, `4MLS`, 2014), the `R2/Dog/Snoop` parent `RrgA` (`2WW8`, 2009), `3KPT` (2010), `3PHS` (2010), and CnaB homologs — all with **pre-formed covalent isopeptide bonds**!
   - Only post-2023 structures (`ctl_lemon` 2026, `ctl_dnipb1/2` `9MXW/9MXX` 2025, our *de novo* `bb08_s1`/`bb04_v04`) and point mutants (`ctl_spy001_e77d`, `ctl_spy003_e77q`, `ctl_spy001_f75v_f92a_i3y`) are genuinely outside PLACER's training memorization. Any `N = 22` benchmark of PLACER MUST explicitly audit this leakage split!
4. **Absence of Bulk Electrostatics, Solvent Competition, and Thermodynamic Entropy:**
   - Trained exclusively on cryogenic PDB/CSD crystal coordinates without water or hydrogens, PLACER learns **statistical vacuum packing preferences**, not room-temperature aqueous free energies, water-vs-protein H-bond competition, or `pH 5.5–8.0` $\text{p}K_a$ shifts.

---

## 2. Strict Evaluation Against ALL 4 Core `peptide_tag` Problems (`N = 22` Unified Panel)

### Summary Matrix

| `peptide_tag` Core Problem | Key Controls / Failure Modes | Can PLACER Solve or Improve On It? | Root Physical Reason | Existing Calibrated Tool in `peptide_tag` |
|---|---|---|---|---|
| **(A1) Active-Site Water Intrusion (`waters_4A_nz`)** | `bb04_v04` (`2.638` waters → `0.000` shuttle), `bb08_s2` (`0.471`), `res3` (`0.117`) vs `mpnn3` (`0.013`), `az21` (`0.000`), `Spy003` (`0.000`) | **HARD NO (0%)** | Water explicitly excluded from all `112,828` training PDBs (p. 7 col. 2); runs in vacuum. | **Tier 2A `ff19SB+OPC` `TI` MD** (indispensable) |
| **(A2) Catalytic Chemistry Knockout (`E77Q`) & pH `5.5–8.0` Protonation** | `ctl_spy003_e77q` (`0%` cov, intact binding), `Mechanism A` `q=0` (`pH 5.5–8.0`) | **HARD NO (0%)** | Zero H atoms, zero formal pKa/acid-base chemistry; isosteric `Gln` packs identically to `Glu`. | **Tier 0 `PROPKA3` + Tier 2A `TI` MD** (chemical acid check) |
| **(A3) Sub-Å Triad Preorganization / Steric Bulk / `-1 CH2` Misalignment** | `ctl_spy001_e77d` (`<1%`), `ctl_sdy_wt_short` (`I34` steric), `ctl_r2` (`F802` steric, `k2=3`), `ctl_dnipb2_split` (`~0.1`), `ctl_spy001_f75v_f92a_i3y` | **POSSIBLE NICHE (Unproven; Testable)** | Resamples side chains (`50` draws) on fixed holo backbone in `~1–2 min`; may expose rotamer flopping (`pRMSD`) or broken dual-reach, **but** risks failing at `< 1 Å` precision (`51%` PoseBusters) & `F75V/F92A/I3Y` is already killed by AF3 (`ipSAE 0.161`) + `PROPKA3` (`Glu pKa 5.38`). | Tier 1 `AF3` + `PROPKA3` (misses `e77d`, `r2`, `dnipb2`, `sdy_wt`) + **Tier 2A `TI` MD** |
| **(A4) Inter-Chain Covalent Tetrahedral Intermediate (`TI`)** | `Lys:NZ–Asx:CG(OH)(O⁻)` + `Y66-OH` oxyanion hole | **HIGH RISK / OOD** | Not a standard CCD residue; requires custom inter-chain `struct_conn`/chiral-tuple mmCIF; OOD for PDB training; zero H-bond donor orientation (`Y66:HH`, `OD1-H` vs `OD2-H`). | **Tier 2A `build_ti_openmm.py`** (already built & running) |
| **(B) Empty-Catcher Cleft Opening / Self-Zipping (`5 Å ↔ 18 Å`)** | `v43_bb03`, `res3`, `mpnn3`, `az21`, `Spy003`, `ctl_sdy_dang_long` (`β9` autoinhib) | **HARD NO (0%)** | Backbone `N, CA, C` clamped fixed (`σ = 0.1 Å`, p. 7 col. 2); cannot move β-strands `10–13 Å`. | Tier 1 `AF3`/`Chai-1` `apo1x` + **Tier 2B `apo` MD (`310/350 K`)** + Cond. Tier 3 `2D REUS PMF` |
| **(C) Host-Fusion Clearance / Arm-2 Ejection / `sfGFP` Hijack / Dimeric `1HZH` Fc** | `az21/az31 × sfGFP_stem20` (`a2–b4 = 16–23 Å`), `HaloTag7SS` (`Dog` `98%` vs `Spy003` `0%`), `1HZH H+K` (`~560 aa`) | **HARD NO (0%)** | `600` heavy-atom crop cap (`~75 aa`, `5–7.5×` too small) + fixed backbone cannot detect strand unzipping, ejection, or tail hijack. | **Tier 1 `AF3` (`AUROC=1.000` on loops) + 5-Point Local Host-Integrity Gate** |
| **(D) Colloidal Solubility / `apo2x` / *cis*-Proline (`t5_r8` `Ser8–Pro9`)** | `ctl_r2` (`0.6 mM`), `ctl_3kptN` (`100%` insol), `ctl_3phs` (`100%` insol), `t5_r8` `P9` (`ω = -2.5°..-11°`) | **HARD NO (0%)** | No water/ions/whole-surface view for solubility; `apo2x` needs `>1,600` atoms & backbone docking; cannot compute unbound aqueous *trans*↔*cis* Pro equilibrium (`~85–90%` *trans* penalty). | Tier 0 `SAP`/`CamSol`/`pI` + Tier 1 `AF3/Chai-1 apo2x` + **Tier 2B `apo` MD** + `|ω| > 150°` deterministic filter |

### 2.1 Detailed Biophysical Breakdown of Each Problem

#### (A) Catalytic Active-Site Pre-Organization, Michaelis Complex & Tetrahedral Intermediate
- **Non-Covalent Michaelis Complex (`MC`) Side-Chain Ensemble (Turnkey — The ONLY Valid Mode to Test First):**
  - Given an AF3 holo complex CIF, running PLACER with `--no-use_sm --target_res <Asx_or_Lys>` (`50` draws, `~1–2 min/complex`) holds both Catcher and Tag backbones fixed and rebuilds all side chains within the `<= 600`-atom sphere (`~75` residues) from scratch (`σ = 1.5 Å` noise).
  - **Where it could genuinely help:** In our Round 3 calibration (`r3_three_way_calibration_report_2026-12-12.md` §1.3), AF3 (`ipTM >= 0.80, ipSAE >= 0.70, d_lys_asx <= 4.1 Å`) let **4 key catalytic/steric underperformers slip through**: `ctl_spy001_e77d` (`<1%`, `ipSAE 0.672, dKA 2.64 Å`), `ctl_r2` (`k2 = 3.0`, `0.836, 2.71 Å`), `ctl_dnipb2_split` (`~0.1`, `0.782, 2.35 Å`), and `ctl_sdy_wt_short` (`30%`, steric `Ile34` vs `I34A` `73%`) — plus `ctl_spy001_sdytag` (`k2 = 1.0`, `0.735, 3.81 Å`). Because PLACER evaluates coupled multi-side-chain conformational entropy without the discrete rotamer approximation (p. 5 col. 2), its ensemble `pRMSD` and dual-reach occupancy (`d(Glu, Lys) <= 3.6 Å` & `d(Glu, Asx) <= 3.6 Å`) *might* flag `E77D` (`-1 CH2` reach gap), `Sdy_WT` (`I34` crowding), `R2` (`F802` steric crowding vs `DogCatcher F802I`), and `dnIPB-2` (loose de novo triad) in `~1–2 min` before Tier 2 MD.
  - **Where it is GUARANTEED to fail (and why MD stays mandatory):**
    1. **`waters_4A_nz` Water Flooding (`bb04_v04` `2.638` waters → `0.000` shuttle; `res3` `0.117` vs `mpnn3` `0.013` / `az21` `0.000` / `Spy003` `0.000`):** Because PLACER excludes all water molecules (p. 7 col. 2), it has **zero visibility into aqueous solvent intrusion** or water-vs-protein H-bond competition (`bb08_s2` `hb_OD1_water = 0.863`, `4MLI` exit-channel water). Note that `bb04_v04` ALREADY passed both AF3 and Chai-1 holo geometry (`d_KA = 3.63 Å, d_GK = 3.57 Å, d_GA = 2.76 Å`); only explicit-water MD caught its fatal cavity flooding!
    2. **`ctl_spy003_e77q` (`0%` covalent knockout):** Heavy-atom-only PLACER cannot distinguish `Gln` (`-C(=O)NH2`) from `Glu` (`-C(=O)OH`) as a general acid/base proton shuttle; `Q80` will pack into the exact same low-`pRMSD` rotamer as `E80`.
    3. **`ctl_spy001_f75v_f92a_i3y` (Zero Incremental Value):** While cavity deletion *might* raise PLACER `pRMSD`, Tier 1 AF3 (`ipSAE = 0.161, d_KA = 7.53 Å`) and Tier 0 `PROPKA3` (`Glu pKa = 5.38 < 6.5`) **already kill it decisively** (`< 1 s` CPU).
    4. **Inter-Chain Covalent `TI` Modeling (`Lys:NZ–Asx:CG` + `Tyr66-OH`):** Unlike `RA95`'s single-residue covalent Lys–methodol adduct, an inter-chain `sp3` carbinolamine tetrahedral intermediate has 4 heavy-atom substituents on `Asx:CG` (`CB, NZ, OD1, OD2/ND2`) with a prochiral `Re/Si` stereocenter that does **not** exist in the PDB CCD and is heavily OOD relative to PDB crystals (which only contain mature `sp2` isopeptide links). Even if hacked via custom mmCIF + `--bonds`, PLACER still omits the critical `4H` vs `3H` protonation states (`Mechanism A` `q=0` vs `q=-1`) and `Tyr66-OH` H-bond donor orientation. **Do NOT waste engineering time hacking covalent inter-chain `TI` topologies into PLACER unless vanilla non-covalent `MC` PLACER first clears the `N = 22` benchmark!**

#### (B) Empty-Catcher Cleft Opening / Self-Zipping (`5 Å ↔ 18 Å`)
- **Completely Out of Scope.** In `bb08_s1` (`res3`, `mpnn3`, `az21`, `v43_bb03`), cleft closure (`d_wall: 18 Å → 5 Å`) is a large-amplitude `14`-residue (`C_β3–C_β4`, res `75–88`) β-hairpin backbone zipping transition forming `4–6` cross-cleft backbone H-bonds; in `ctl_sdy_dang_long`, autoinhibition is C-terminal `β9` (`TLIVGD`) strand occlusion. Because PLACER freezes polypeptide `N, CA, C` coordinates (`σ = 0.1 Å`, p. 7 col. 2), an open starting backbone remains open and a closed starting backbone remains closed. PLACER cannot estimate `p_open`, `ΔG_open`, `ΔG‡_open`, or `350 K` open-state unfolding (`mpnn3` `3.11 Å` vs `res3` `1.31 Å`).

#### (C) Host-Fusion Steric Clearance / Arm-2 Ejection / `sfGFP` C-Tail Hijack / Dimeric `1HZH` Fc
- **Completely Out of Scope.** All five failure modes audited in our 5-Point Local Host-Integrity Gate (`host_core_rmsd`, `max_host_strand_CA_disp`, `flanking_CA_gap`, `native_HB`, `0` host-tail hijack), plus Arm-2 ejection (`az21`/`az31 × sfGFP_stem20`, `a2–b4 = 16.4–23.2 Å`) and dimeric `1HZH` Fc (`H+K` + glycans, `~4,500` heavy atoms), require multi-domain backbone prediction (`2,800–4,500` heavy atoms — `5–7.5×` above PLACER's `600`-atom limit!). `AF3` (`AUROC = 1.000` on `HaloTag7SS` & `sfGFP LoopA`) remains the sole valid gate.

#### (D) Colloidal Solubility / `apo2x` / *cis*-Proline (`t5_r8` `Ser8–Pro9`)
- **Colloidal Solubility & `apo2x`:** Completely out of scope. `R2` (`0.6 mM` precipitation), `3kptN`, and `3PHS` (`100%` insoluble) are locally foldable Ig-like barrels (even full-protein `AF3/Chai-1/Boltz-2` `apo1x pTM` failed with `AUROC = 0.125–0.333`, `r3_three_way_calibration_report_2026-12-12.md` §2.1); they fail due to whole-surface hydrophobic patches, neutral pI, and aqueous cleft fraying (`hyd_sasa_per_res_A2 = 16.29 Å²/res`, `cleft_ca_rmsf_max = 4.52 Å` in explicit-water `apo` MD). A `600`-atom vacuum side-chain denoiser cannot see either whole-surface hydrophobic aggregation or `apo2x` homodimerization.
- ***cis*-Proline (`t5_r8` `Ser8–Pro9`, `ω = -2.5° to -11.2°`):** Completely out of scope for the real biophysical bottleneck. The kinetic drag on `t5_r8` comes from **unbound Tag in aqueous solution populating `~85–90%` non-reactive *trans*-Pro9** (requiring slow *trans*→*cis* isomerization), while `P9A/S` substitution requires **backbone remodeling** of the obligate β-bulge. PLACER neither computes aqueous peptide *cis*/*trans* Boltzmann equilibria nor relaxes polypeptide backbones; meanwhile, our deterministic `|ω| > 150°` filter on AFDB/AF3 CIFs screens `PF01345` orthologs in `< 1 ms/protein` with 100% precision.

---

## 3. Concrete Strategic Recommendation & Falsifiable `N = 22` Cross-Validation Protocol

### 3.1 Immediate Action Policy (Zero Round 1 Delay)
1. **Round 1 (`<= 20` Genes Pre-Order Crunch — NOW):** **SKIP PLACER.** Do NOT install, debug, or insert PLACER into the Round 1 critical path. Our Round 1 shortlist is small (`< 30` candidates), and `Tier 1 (AF3 + Chai-1)` + `Tier 2 (N = 3 × 5–20 ns` explicit-solvent MD) are **already running** on `work:0`, `cloud:0,1`, and `Colab A100`, directly measuring the physical observables PLACER cannot see (`waters_4A_nz`, `p_shuttle`, `p_open`, `hyd_sasa`, `350 K` stability).
2. **Post-Tier-2 Off-Peak Evaluation (Strictly for Round 2 High-Throughput Scaling, `> 200–1,000` *De Novo* Designs):** Once Tier 1 & Tier 2 complete on the `N = 22` unified real Catcher/Tag panel, run **ONE `< 30 min`, zero-custom-hack benchmark** of vanilla PLACER (`--no-use_sm --target_res`, `50` models/complex) on the exact same `22` Tier 1 AF3 holo CIFs to test whether PLACER earns a **`Tier 1.5` Pre-MD Triage Filter** slot for Round 2.

### 3.2 Exact Falsifiable Hypothesis & `N = 22` Cross-Validation Spec

- **Falsifiable Hypothesis ($H_1$):** On the exact `N = 22` unified real Catcher/Tag panel (`controls_v3_unified.json` in [`spec_xval_tier1_tier2_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/spec_xval_tier1_tier2_2026-12-15.md)), PLACER non-covalent side-chain conformational ensemble metrics (`50` models/pair, `~1–2 min/pair` on `1×` GPU) capture **coupled active-site side-chain preorganization and local steric clash penalties missed by static `AF3 + PROPKA3`**, delivering statistically significant incremental catalytic discrimination over `Tier 0 + Tier 1` **without relying on pre-2023 PDB crystal memorization**.
- **Inputs & Execution (`<= 30–55 min` total on `1×` A100/RTX 4090):**
  - Input structures: Exact top-ranked Tier 1 AF3 holo CIF for each of the **`N = 22` real Catcher/Tag controls** (plus `3` **quarantined internal blind-spot probes** strictly excluded from `N = 22` AUROC: `bb04_v04` water-flooded killer, `bb08_s2` `E70`-locked killer, and `az21`/`w5c_mpnn3` dry active leads — specifically to confirm whether PLACER falsely passes water-flooded `bb04_v04`!).
  - Mode: Vanilla `baker-laboratory/PLACER` protein-only side-chain mode (`--no-use_sm --target_res <Asx_res_or_Lys_res> --nsamples 50`, `<= 600` heavy-atom crop centered on the catalytic triad). **Zero custom covalent-TI mmCIF hacking in this bake-off.**
- **Exact Quantitative Metrics to Score (`mean ± SD` across `50` models):**
  1. **`triad_sc_pRMSD` (Å):** Mean PLACER-predicted side-chain `pRMSD` over heavy side-chain atoms of `{Lys, Asx, Glu/Asp/Gln}` (matching Fig. 4B/F).
  2. **`triad_ens_RMSF` (Å):** Empirical coordinate RMSF of `{Lys:NZ, Asx:CG, Glu/Asp:OE1/2 or OD1/2}` across the `50` denoised models (guards against `pRMSD` miscalibration noted in Fig. 3F).
  3. **`p_placer_geom_cat`:** Fraction of `50` models simultaneously satisfying `d(Lys:NZ, Asx:CG) <= 3.8 Å`, `BD(NZ–CG=OD1) in [75°, 125°]`, `min_d(acid_O, Lys:NZ) <= 3.6 Å`, and `min_d(acid_O, Asx:OD2/ND2) <= 3.6 Å` (forced `0.0` only if chemistry-gated for non-acidic `GLN`/`NO_ELECTROPHILE`; report **both raw geometry-only** and **chemistry-gated** scores so `E77Q` blindness is exposed transparently!).

### 3.3 Hard Keep vs. Permanent-Drop Thresholds (Aligned with Option A Law)

PLACER earns a **`Tier 1.5` Round 2 Pre-MD Triage Slot** **ONLY IF IT PASSES ALL 4 GATES SIMULTANEOUSLY:**

1. **Global Catalytic Separation (`N = 22`):** **`AUROC >= 0.80`** AND two-sided Mann–Whitney **`p < 0.05`** (`Good` vs `Bad`), PLUS Spearman **`|ρ| >= 0.55` (`p < 0.01`)** vs `log10(k2)`.
2. **Non-Redundant Lift Over Cheaper Tiers (`Tier 0 + Tier 1`):** Achieves **`ΔAUROC >= +0.05`** over `Tier 1 AF3 (ipSAE, d_lys_asx) + Tier 0 PROPKA3` **AND** cleanly flags **`>= 2 / 4`** AF3-passing steric/kinetic failures (`ctl_spy001_e77d`, `ctl_sdy_wt_short`, `ctl_r2`, `ctl_dnipb2_split`).
3. **Anti-Leakage Generalization Guard (Pre-2023 PDB Audit):** Must separate **unseen / mutated pairs** not memorized from pre-Jan-2023 PDB crystals — specifically: `ctl_spy001_e77d` scores measurably worse than `ctl_spy001` WT (`>= 2×` ensemble SE), AND post-2023 `ctl_dnipb1/2` score worse than post-2023 `ctl_lemon` & `ctl_spy003`.
4. **Runtime Efficiency Gate:** End-to-end `50`-model ensemble runs in **`<= 2.5 min/complex`** (`>= 30×` faster than `5 ns × 3` Tier 2 MD).

- **Hard Kill Rule:** If PLACER fails **any** of Gates 1–3, **PERMANENTLY SKIP PLACER** for `peptide_tag` (do not build custom covalent-TI mmCIF wrappers).
- **Permanent Mandatory MD Coverage (Even If PLACER Passes All 4 Gates!):** PLACER can **NEVER replace** explicit-solvent OpenMM MD (`Tier 2A TI MD` + `Tier 2B apo MD`). Every Round 2 finalist surviving `Tier 1.5` PLACER MUST STILL pass explicit-solvent MD for all 4 permanent PLACER blind spots:
  1. **`waters_4A_nz` active-site water intrusion** (`bb04_v04`-type aqueous pocket flooding & water-vs-oxyanion competition);
  2. **Explicit protonation / pH `5.5–8.0` acid-base catalysis** (`E77Q`, `Mechanism A` `q=0` shuttle);
  3. **Backbone cleft opening/zipping (`5 Å ↔ 18 Å`) & `350 K` open-state stability** (`mpnn3` melt vs `res3` survival);
  4. **Colloidal surface hydrophobicity & dynamic cleft fraying** (`hyd_sasa_per_res_A2`, `cleft_ca_rmsf_max` catching `R2`/`3kptN`/`3PHS`).
