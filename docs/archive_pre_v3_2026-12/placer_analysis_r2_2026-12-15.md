# Deep Full-Text & Source-Code Biophysical Analysis of Baker Lab's **PLACER** for `peptide_tag` (Round 2 — Audit-Verified Revision)

**Date:** `2026-12-15`  
**Author:** `sci-placer-r2` (`Scientist`, `gemini-4-neon-high`)  
**Supersedes:** [`placer_analysis_r1_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/placer_analysis_r1_2026-12-15.md) (resolves all `7` defects raised by Fresh-Memory Auditor #1 `aud-placer-r1` on board `#125`)

**Primary Sources Audited Directly:**
1. **PNAS 2025 Full-Text PDF (9 pp., Figs. 1–4, Materials & Methods):** [`anishchenko-et-al-2025-modeling-protein-small-molecule-conformational-ensembles-with-placer.pdf`](file://<HOME>/Downloads/anishchenko-et-al-2025-modeling-protein-small-molecule-conformational-ensembles-with-placer.pdf)  
   - **Citation:** Anishchenko, I., Kipnis, Y., Kalvet, I., Zhou, G., Krishna, R., Pellock, S. J., Lauko, A., Lee, G. R., An, L., Dauparas, J., DiMaio, F., & Baker, D. (2025). *Modeling protein–small molecule conformational ensembles with PLACER*. **PNAS**, Vol. 122, No. 45, `e2427161122` (published Nov 4, 2025; `https://doi.org/10.1073/pnas.2427161122`).
2. **Official Source Code & Weights Repository (`github.com/baker-laboratory/PLACER`, `main` branch, deposited Jan 28, 2025):**  
   - Directly verified files: `LICENSE`, `README.md`, `run_PLACER.py`, `PLACER.py`, `modules/protocol.py`, `modules/dataloader.py`, `modules/pdbparser.py`, `modules/utils.py`, `examples/ligands/75I.json`.
   - **License & IP (Corrected):** Permissive **`BSD 3-Clause License`** (`LICENSE`: *"Copyright (c) 2025 University of Washington. Developed at the Institute for Protein Design by Ivan Anishchenko, Indrek Kalvet and Rohith Krishna. This copyright and license covers both the source code and the model weights."*). Separately, PNAS p. 1 (*Competing Interest Statement*) notes that the University of Washington filed provisional patent App. No. `63/535,404` covering the PLACER network (formerly `ChemNet`), licensed to Vilya (D.B. cofounder). The patent covers the neural network tool itself, not `peptide_tag` protein sequences, though commercial pipeline deployment should review patent terms independently of the BSD 3-Clause software/weight license.
3. **Live On-Disk `peptide_tag` Benchmark Data & Crystal Calibration:**  
   - [`controls_v3_unified.json`](file://<HOME>/protein-design/peptide_tag/scripts/controls_v3/controls_v3_unified.json) (`N = 22`) · [`spec_xval_tier1_tier2_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/spec_xval_tier1_tier2_2026-12-15.md) · [`tier0_metric_auroc_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier0_metric_auroc_summary.tsv) · [`tier0_surface_pka_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier0_surface_pka_panel.tsv) · [`tier1_af3_stats.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier1_af3/tier1_af3_stats.tsv) · [`tier1_af3_models.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier1_af3/tier1_af3_models.tsv) · RCSB `4MLI.pdb` & `2WW8.pdb`.

---

## 0. Executive Verdict (Unambiguous Round 1 & Round 2 Decisions)

> **Strategic Classification: Category (ii) — Narrow Complementary Active-Site Preorganization Filter Only**
> - **Round 1 Pre-Order Lock (`<= 20` Genes — NOW): HARD SKIP / DEFER.** Do **NOT** install, debug, or insert PLACER into the Round 1 critical path. Live `25`-model Tier 1 AF3 (`AUROC 0.61–0.72` on catalysis) is already complete, and Tier 2 (`5 ns × 3` explicit-solvent OpenMM `TI` + `apo` MD) is actively running to resolve the decisive physical bottlenecks PLACER is permanently blind to (`waters_4A_nz`, pH `5.5–8.0` $\Delta G_{\text{p}K_a}$, `5 ↔ 18 Å` cleft opening/self-zipping, dimeric `1HZH` Fc/host-fusion integrity, and colloidal solubility).
> - **Round 2 High-Throughput Scaling (`> 200–1,000+` *De Novo* Designs — Post-Tier-2 Off-Peak Pilot): YES, WORTH ONE TIME-BOXED (`<= 1 h` GPU) HEAD-TO-HEAD PILOT** comparing **both** (a) **Arm A: turnkey non-covalent side-chain mode** (`--no-use_sm --target_res`, `~20–30 min`) AND (b) **Arm B: covalent `sp3` tetrahedral intermediate (`TI`) mode** (`--residue_json` + `--bonds`, modeled directly on PLACER's validated *Science* 2025 serine-hydrolase `examples/ligands/75I.json`, `~30 min`) on `.pdb`-converted Tier 1 AF3 holo structures across our clean soluble catalytic panel (`n = 18` all-func / `n = 11` strict, excluding pure `BAD_Sol` `ctl_3kptN`/`ctl_3phs`).
> - **Permanent Non-Negotiable Rule:** Even if Arm A or Arm B clears our strict Round 2 adoption bar (`AUROC >= 0.80, p < 0.05`, `ΔAUROC >= +0.10` over live Tier 1 AF3/Tier 0 PROPKA3, anti-leakage pass), **PLACER can NEVER replace explicit-solvent `5 ns × 3` OpenMM MD** for `waters_4A_nz`, pH protonation thermodynamics, apo cleft opening, or colloidal stability.

### Summary of All 7 Round-1 Defects Resolved Here
1. **1D Protonation/Charge Features (`E77Q`):** Corrected from `modules/dataloader.py:69–78, 139–173, 485–505` — PLACER encodes per-atom `(element/period/group, formal charge, nhyd, hyb)`, so `GLN:NE2` (`Z=7, q=0, nhyd=2`) is **not** feature-identical to `GLU:OE2` (`Z=8, q=-1, nhyd=0`), and custom `LYN/ASH/GLH` states *can* be supplied via `--residue_json` SDFs. Still lacks 3D explicit H coordinates, pH-dependent $\Delta G_{\text{p}K_a}$, and proton-transfer barriers.
2. **CLI Attribution & Two Pipeline Bugs:** Strictly separated PNAS PDF facts from `baker-laboratory/PLACER` repo code; mandated **AF3 `.cif` → `.pdb` conversion** (`run_PLACER.py:237`, `modules/protocol.py:93–99`); documented that `--target_res` / `--no-use_sm` clamps **`100%` of backbones at `σ = 0.1 Å`** (`PLACER.py:279–302, 337–339`) and averages CSV `prmsd` over **all `L <= 600` crop atoms** (`PLACER.py:419–425`), requiring triad `pRMSD` extraction from per-atom B-factors (`pDEVs`) of `{prefix}_model.pdb` (`PLACER.py:455–456`, `modules/utils.py:110–120`).
3. **Validated Covalent `sp3` `TI` Mode:** Re-evaluated honestly using PDF p. 7 col. 1 Ref. 39 (Lauko et al., *Science* 2025), Fig. 4B (`RA95` covalent intermediates vs `apo`), and `examples/ligands/75I.json`. Upgraded from "OOD/do not test" to **Arm B** of the optional off-peak Round 2 pilot (noting `--bonds` alone in `PLACER.py:305–325` only decrements `nhyd` without changing `Asx:CG` from `sp2` to chiral `sp3`, so `--residue_json` + `--bonds` are both required, and covalent `TI` mode STILL misses `waters_4A_nz`, $\Delta G_{\text{p}K_a}$, and cleft opening).
4. **Short Flexible Peptide Segment as `HETATM` Graph:** Evaluated PDF p. 1–2 & Fig. 2D (`peptidic macrocycles > 50` heavy atoms) + `modules/pdbparser.py` / `--ligand_file`: viable for denoising a local `3–5 aa` (`~25–42` heavy-atom) reactive Tag core (`σ = 1.5 Å`), whereas full `13–27 aa` Tags (`~100–220` heavy atoms) exceed CSD's `3–80` heavy-atom cap (p. 7 col. 2) and consume `17–37%` of the `600`-atom crop.
5. **License:** Corrected to **`BSD 3-Clause`** explicitly covering both source code and model weights (`LICENSE`), alongside UW/Vilya provisional patent `63/535,404` (PDF p. 1).
6. **Live `N = 22` (`25`-Model) Numbers:** Reconciled `N = 21 → 22` (adding `ctl_3phs`), replaced all stale R3 2-seed numbers with live `tier1_af3_stats.tsv`, `tier1_af3_models.tsv`, and `tier0_metric_auroc_summary.tsv` values, and flagged the live **`ctl_snoop` / `ctl_snoopjr_snoopc` `c:E59 → c:E56` mis-indexing bug** currently being fixed upstream.
7. **Clean Catalytic Partition & Chemistry-Specific Geometry Thresholds:** Removed pure `BAD_Sol` apo-aggregation failures (`ctl_3kptN`, `ctl_3phs`) from active-site preorganization AUROC, defined explicit `NO_ELECTROPHILE` handling (`ctl_lemon_dead`, `ctl_snoopjr_dogc_nonreactive`), noted the `ctl_r2` vs `ctl_dog` unbound-hairpin confound, and replaced R1's broken uniform `d_GK <= 3.6 Å / BD [75°, 125°]` cutoff (which zeroed out `GOOD` `ctl_dog` and `ctl_spy001_dN1dC2`!) with **RCSB `4MLI`-calibrated (`Lys–Asp`) vs `2WW8`-calibrated (`Lys–Asn`) thresholds**.

---

## 1. Exact Architecture, Code-Verified Behavior & Benchmarks (Strict PDF vs. Repo Attribution)

### 1.1 Molecular Representation: What PLACER Encodes vs. What It Omits

| Component | Exact Specification | Verified Source (PDF vs. GitHub Repo) |
|---|---|---|
| **Graph Nodes (3D)** | **Heavy atoms ONLY** (uniform across protein, NA, small molecules, metals). **3D hydrogen coordinates are omitted.** | **PDF:** *"nodes representing individual heavy atoms (hydrogen atoms are not modeled to reduce computation cost)"* (p. 2 col. 1; Fig. 1C, p. 3; Methods, p. 7 col. 2). |
| **1D Atom Node Features (Code-Verified!)** | **9-tuple per heavy atom:** `(period, group, is_lanthanide, is_actinide, group_lan, group_act, charge, nhyd, hyb)`, one-hot encoded by `OneHotF1D_new`. Thus PLACER **does** see element identity, formal `charge`, attached hydrogen count `nhyd`, and hybridization `hyb` (e.g., `GLN:NE2` = `Z=7, q=0, nhyd=2, hyb=2` vs `GLU:OE2` = `Z=8, q=-1, nhyd=0, hyb=2`; `LYS:NZ` = `Z=7, q=+1, nhyd=3, hyb=3`). Custom protonation states (`LYN`, `ASH`, `GLH`) can be injected via `--residue_json` SDFs. | **Repo:** `modules/dataloader.py:69–78` (`dims1d`), `139–173` (`OneHotF1D_new`), `485–505` (`get_atom_features`); `README.md` FAQ #11 & `run_PLACER.py:266–270` (`--residue_json`). |
| **2D Bond & Graph Features** | Chemical bonds from internal CCD + polymer chain links + PDBx/mmCIF `struct_conn` covalent edges; 2D edge features = `(aromatic, in_ring, bond_order, integer bond_separation)`. | **PDF:** p. 2 col. 2 (Fig. 2B–C bond-separation ablation), p. 7 col. 2 (`struct_conn`). **Repo:** `modules/dataloader.py:509–522`. |
| **Chirality** | Explicit `(O, A, B, C)` clockwise tetrahedral/pyramidal tuples enforced via type-1 SE(3) vector gradient bias $\vec{f}_{R/S} = \nabla_{\vec{r}}(V - V_{R/S})^2$, $V = \vec{e}_A \cdot (\vec{e}_B \times \vec{e}_C)$, $V_{R/S} = \mp \frac{4}{3\sqrt{3}}$. | **PDF:** p. 2 col. 1; Fig. 1C & 1E (p. 3). |
| **Explicit Water** | **EXCLUDED 100% from all training and validation.** Runs strictly in vacuum (zero explicit solvent, zero water bridges). | **PDF:** *"only water molecules were excluded"* (p. 4 col. 1); *"keeping all molecular content; only water molecules are excluded"* (Methods, p. 7 col. 2). |
| **pH / $\Delta G_{\text{p}K_a}$ / Reaction Energetics** | **NONE.** No 3D H-bond donor orientation (`Tyr66:HH`, `OD1-H` vs `OD2-H`), no electrostatic/desolvation $\text{p}K_a$ prediction (must be fixed statically via CCD or `--residue_json`), no ionic strength (`150 mM NaCl`), no proton-transfer transition-state barriers. | Direct architectural consequence of heavy-atom-only vacuum denoising trained on crystal coordinates (PDF pp. 2, 4, 7; `dataloader.py`). |
| **Network Core & Confidence Heads** | 3-track (1D atom, 2D pair, 3D coords), **8 weight-shared iteration blocks**, 32-nearest-neighbor atom graph (16 spatial + 16 chemical-graph hops), `SE(3)-Transformer` + structure-biased 2D updates. Trained with `10 Å`-clamped `FAPE_allatom` (Fig. 1F) + Stage-2 bonded geometry losses. Predicts per-atom `pLDDT`, pair `pDE`, and per-atom positional deviation $\sigma_i$ (`pDEVs` → $\text{pRMSD} = (\frac{1}{N}\sum \sigma_i^2)^{1/2}$, Fig. 1G). | **PDF:** p. 2 col. 1–2; Fig. 1D–G (p. 3). **Repo:** `PLACER.py:405, 423–425, 455–456`. |
| **Training Corpus & Leakage Cutoff** | **CSD v5.43** (Nov 2021): `226,684` train / `7,116` val organic nonpolymeric small molecules, **`3–80` heavy atoms**, R-factor $\le 7.5\%$, `75%` Tanimoto split. **PDB before Jan 12, 2023**: `112,828` train / `7,090` val X-ray/EM $\le 2.5\text{ \AA}$, `<10%` unresolved, `<20` nonstandard residues, asymmetric units intact, `30%` seq-id split. | **PDF:** p. 2 col. 2, p. 4 col. 1; Methods, p. 7 col. 1–2. |

### 1.2 Exact Crop Size, Clamping Rules & Code-Verified CLI Gotchas

From **PDF Materials & Methods ("Training on the PDB", p. 7 col. 2)**:
> *"PDB structures were **cropped to at most 600 heavy atoms** to fit the GPU memory. First, we split all atoms in the input structure into four classes (protein, NA, small molecule, and metal), then randomly choose one of these classes with ratios 1:1:5:1... First, we collect all atoms in the **8-hop neighborhood** of the crop center in the chemical graph and add them to the corruption set. **Backbone atoms in polypeptide (N, CA, and C)**... which are not part of the corruption set are kept fixed with only a minor Gaussian noise (**$\sigma = 0.1\text{ \AA}$**)... **All the remaining nonbackbone atoms are included in the corruption set.** ... Finally, Gaussian noise with **$\sigma = 1.5\text{ \AA}$** is applied to all atoms in the corruption set."*

Checking the **actual inference code in `github.com/baker-laboratory/PLACER`** reveals **four critical implementation details** that differ from or refine the PDF text and **would break a naive `peptide_tag` wrapper**:

1. **Bug 2A — AF3 `.cif` Files Are Explicitly Broken in PLACER's CIF Parser:**
   - `run_PLACER.py:237`: `help='... Only mmCIF files from RCSB are correctly parsed.'`
   - `modules/protocol.py:93–99`:
     ```python
     if input_object.cif() is not None:
         chains,asmb,covale,meta = cifparser.parse(input_object.cif())
         # Currently only works with native RCSB CIF files
         # AF3 and Rosetta CIF files are not parsed correctly.
     ```
   - **Mandatory Fix:** Every Tier 1 AF3 `.cif` MUST be converted to a clean standard `.pdb` (`ATOM` records for polymer chains; `HETATM` only if intentionally running ligand/short-peptide mode) before calling `run_PLACER.py` or `PLACERinput.pdb(...)`.

2. **Bug 2B — `--target_res` / `--no-use_sm` Clamps `100%` of Polypeptide Backbones AND Dilutes CSV `prmsd` Over All `~600` Atoms:**
   - In `PLACER.py:278–302`:
     ```python
     cutoff = 20  # params['DATALOADER']['featurizer']['maskrad']
     if input_object.exclude_sm() == False and input_object.target_res() is None:
         H = G.subgraph(nx.single_source_shortest_path_length(G, center[0].name, cutoff=cutoff))
         ...
         nx.set_node_attributes(H, False, 'is_bb')
         ...
     else:
         corrupted = []
         H = None
     ```
   - **Consequence (i):** When running protein-only side-chain mode (`--no-use_sm` or `--target_res`), the local backbone unfreezing branch (`H`) is **completely bypassed** — so **`100%` of polypeptide backbone atoms in the crop stay clamped at `sigma_bb = 0.1 Å`** (`PLACER.py:337–339`, `modules/dataloader.py:342–346, 587`). PLACER explicitly *"does not predict protein backbone structure"* (PDF p. 7 col. 1).
   - **Consequence (ii):** In `PLACER.py:419–425`, when `exclude_sm() == True` or `target_res() is not None`, **`sel = torch.arange(L, device=self.device())`** — meaning the CSV column `prmsd` averages over **all `L <= 600` heavy atoms in the crop** (including ~250–300 clamped backbone atoms and distant spectator side chains!), completely washing out the active-site triad signal!
   - **Mandatory Fix:** Extract per-atom predicted deviations $\sigma_i$ (`pDEVs`) directly from the **B-factor column** of the multi-model output `{prefix}_model.pdb` (`PLACER.py:455–456`: `bfac = pDEVs[-1].detach().cpu(); output["model"] = utils.create_pdbmodel(G, X, bfac, sample+1)`; `modules/utils.py:110–120`: `devs: predicted rmsds (deviations) of the crop. Added as bfactors`), and compute exact triad side-chain `pRMSD` restricted strictly to the heavy side-chain atoms $S$ of `{Lys, Asx, Glu/Asp/Gln}` (plus optional oxyanion donor):
     $$\text{triad\_sc\_pRMSD} = \sqrt{\frac{1}{|S|} \sum_{i \in S} \text{bfac}_i^2}$$

3. **Code Detail 3 — `--bonds` Alone Does NOT Switch `sp2 → sp3` Hybridization or Chirality:**
   - In `PLACER.py:305–324`, `--bonds` ONLY decrements `nhyd` by 1 on each endpoint (`nhyd=max(a.nhyd-1,0)`) and appends a single `order=1` edge to `G`. It does **not** alter `hyb` (`2 → 3`) or add a tetrahedral chiral `(O, A, B, C)` tuple (`Fig. 1E`).
   - Therefore, modeling a covalent `sp3` tetrahedral intermediate (`TI_ASP_4H` / `TI_ASN_5H`) properly requires **combining `--residue_json`** (defining the custom `sp3` tetrahedral `Asx` residue with chiral V2000 SDF bonding, exactly like `examples/ligands/75I.json`) **with `--bonds`** (forming the inter-chain `Lys:NZ–Asx:CG` bond; note `PLACER.py:255–257` already loops `build_crop` until both bonded atoms lie inside the `600`-atom crop).

4. **Spatial Crop Ceiling (`<= 600` Heavy Atoms ≈ `75–77` Residues):**
   - At `~7.8` heavy atoms/residue, PLACER sees only a local `~12–15 Å` sphere around the active site — smaller than even an intact `SpyCatcher003 + SpyTag003` complex (`132 aa ≈ 1,030` heavy atoms) and `5–7.5×` smaller than `sfGFP`/dimeric `1HZH` Fc host fusions (`2,800–4,500` heavy atoms).

### 1.3 Runtime Comparison (Repo-Verified vs. Measured `peptide_tag` Fleet)

| Method | Hardware | Runtime per Complex | Cost for `N = 22` Panel | What It Actually Samples |
|---|---|---|---|---|
| **PLACER (`50` models/complex)** | `1×` GPU (RTX 4090 / A100) | **`1–3 s/model`** → **`~1–2.5 min/complex`** (`~1 min/model` on 8 CPU cores; **Repo `README.md` FAQ #12**) | **`~20–55 min`** (`1×` GPU; `< 30 min` on A100) per arm | Heavy-atom side-chain + optional covalent-`TI` / short-ligand conformers in `<= 600`-atom **vacuum** crop on **fixed backbone** (`0` water, `0` 3D H, `0` $\Delta G_{\text{p}K_a}$) |
| **Tier 0 (`PROPKA3` + SASA/SAP/CamSol/pI)** | `work` CPU | `< 1 s/structure` | **`< 5 min`** (`105` structures) | Static triad $\text{p}K_a$, surface hydrophobicity, `CamSol_min7`, net charge (`q7.4`, `pI`) |
| **Tier 1 (`AF3`, `5` seeds = `25` models)** | `work:0` A100 | `~2–4 min/complex` | **`~2.15 h`** (full holo + apo1x + apo2x + hosts) | Full-length protein + peptide backbone folding, docking, `apo2x`, 3-chain dimeric Fc/host integrity |
| **Tier 2A (`TI` MD, `5 ns × 3` reps)** | RTX 4090 / A100 | `~200–250 ns/day` (`dt = 1.5 fs`) → **`~30 min/traj`** (`~1.5 h/control`) | **`~4–6 h`** parallel (`4`-GPU fleet) | Explicit-solvent `ff19SB + OPC + 150 mM NaCl` dynamics: **`waters_4A_nz`**, `p_shuttle`, `p_dual_reach`, oxyanion H-bonds vs water, flexible backbone |
| **Tier 2B (`apo` MD, `5–20 ns × 3`)** | RTX 4090 | `~881 ns/day` (`dt = 4 fs` HMR) → **`~11–32 min/traj`** | Bundled inside Tier 2 (`~6–8 h` fleet) | Cleft opening/zipping, `350 K` stability, dynamic `hyd_sasa_per_res_A2`, `p_tail_self_occlude` |

### 1.4 Author-Reported Benchmarks, Validated Enzyme Successes & Critical Limitations (PDF-Verified)

1. **Sub-Å Accuracy Ceiling (`< 1 Å` Regime — Crucial for Isopeptide Catalysis):**
   - **Astex Non-Native Docking (`65` targets, `1,112` structures, `1,000` models/pair; PDF p. 4 col. 2, Fig. 3G):** PLACER (`pRMSD`) wins `< 2 Å` (**`82.4%`** vs Rosetta `GALigandDock` `73.6%`), **but trails by `-9.8%` at `< 1 Å` (`41.8%` vs `51.6%`)**. Adding Rosetta physics minimization + $\Delta G$ rescoring rescues `< 1 Å` by **`+7.3%`** (`49.1%`).
   - **PoseBusters Unseen Subset (`118` complexes absent from PLACER train/val, `100` models/pair, given exact crystal backbone & binding site; PDF p. 5 col. 1, p. 8 col. 1):** PLACER beats AF3 at `< 2 Å` (`84%` vs `77%`, RFAA `38%`), **but AF3 STILL BEATS PLACER at `< 1 Å` (`58%` vs `51%`)**, even though AF3 solved full *de novo* folding + docking while PLACER received the exact crystal backbone!
   - **Author Warning (PDF p. 5 col. 1–2):** *"As **0.5 Å deviations in distance and 30-degree deviations in angle** can have large effects on hydrogen bonding energies, the level of accuracy in positioning required is quite high."*
2. **Where PLACER Actually Shines in Enzyme Design — Covalent `sp3` Intermediates (Missed in R1!):**
   - **Retro-Aldolase `RA95` Series (PDF p. 6, Fig. 4B–C):** On **covalent Lys–methodol adducts (`step 1` & `step 2`)**, PLACER side-chain `pRMSD` drops dramatically from `~4.7 Å` (`RA95.0`, $0.19\text{ M}^{-1}\text{s}^{-1}$) to `~1.5 Å` (`RA95.5-8F_{F112L}`, $1.1 \times 10^5\text{ M}^{-1}\text{s}^{-1}$). By contrast, on **unliganded `apo` `RA95`** (pure protein side chains — analogous to vanilla non-covalent `MC` mode), `pRMSD` shifts much more modestly (`~1.7 Å → ~0.9 Å`, Fig. 4B).
   - **Prospective `320` NTF2 Retro-Aldolases (PDF pp. 6–8, Fig. 4F–G):** Enriched active designs (top hit `cnRA-50`, $k_{\text{cat}}/K_M = 11,000\text{ M}^{-1}\text{min}^{-1}$), **with two caveats:** (a) Fig. 4F still shows substantial overlap between `inactive` (pink) and `kcat/KM > 10³` (blue) at low `pRMSD` (`0.8–1.8 Å`), and (b) design selection used a **supervised logistic regression classifier trained on a preliminary wet-lab active/inactive batch** (Methods, p. 8 col. 1), with IVTT apparent activity confounding intrinsic catalysis and soluble expression (p. 8 col. 2).
   - **Multistep Serine Hydrolases & Metallohydrolases (PDF p. 7 col. 1, Refs. 39–40 + Repo `examples/ligands/75I.json`):** Explicitly cited in Conclusions (*"PLACER assessment of active site accuracy and preorganization considerably improves discovery success rates for multistep serine hydrolases (39) [Lauko et al., Science 388, eadu2454, 2025] and Zn-dependent metallohydrolases (40)"*), operationalized via `examples/ligands/75I.json` (`--mutate 128A:75I --residue_json ligands/75I.json --no-use_sm`) — a custom **covalent `sp3` tetrahedral oxyanion intermediate** (`C1A` chiral tetrahedral center bonded to `Ser:OG`, `OAC`, `O17`, `C18`) screening **oxyanion-hole (`Tyr/His/backbone NH`) preorganization**!
3. **CRITICAL CONFOUNDER — Pre-Jan-12-2023 PDB Data Leakage on `peptide_tag` Natural Controls:**
   - PLACER trained on `112,828` PDB asymmetric units deposited **before January 12, 2023** (PDF p. 7 col. 1), including `struct_conn` covalent crosslinks (p. 7 col. 2).
   - That training set **directly includes** `4MLI`/`4MLS` (`SpyTag001/SpyCatcher001`, 2014), `2WW8` (`RrgA` parent of `Dog`/`R2`/`Snoop`, 2009), `3KPT` (2010), and `3PHS` (2010) — all with mature covalent isopeptide bonds!
   - Only **post-2023 structures** (`ctl_lemon` 2026; `ctl_dnipb1/2` `9MXW/9MXX` 2025; our *de novo* leads `bb08_s1`/`az21`/`bb04_v04`) and **point/chimeric mutants** (`ctl_spy001_e77d`, `ctl_spy003_e77q`, `ctl_spy001_f75v_f92a_i3y`, `ctl_spy001_sdytag`, `ctl_sdy_*`) provide unmemorized tests. Any PLACER benchmark MUST enforce an explicit anti-leakage guard!

---

## 2. Live On-Disk `N = 22` Baseline (`Tier 0` + `Tier 1` `25`-Model AF3) & Critical Upstream Catch

### 2.1 Reconciliation of `N = 21 → N = 22` and Live Benchmark Performance

Our unified real Catcher/Tag control panel was upgraded from `N = 21` ([`unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md)) to **`N = 22`** ([`spec_xval_tier1_tier2_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/spec_xval_tier1_tier2_2026-12-15.md), [`controls_v3_unified.json`](file://<HOME>/protein-design/peptide_tag/scripts/controls_v3/controls_v3_unified.json)) by adding **`#22 ctl_3phs`** (`PDB 3PHS`, `c:K9–t:N9–c:E75`, oxyanion `c:T78 OG1`, `100%` insoluble in *E. coli*), giving `n = 3` distinct wet-lab insoluble/precipitating Catchers (`3kptN`, `3PHS`, `R2Catcher_WT`).

**Live Measured Performance on Disk (`results/xval_optionA/`):**
- **Tier 0 Static CPU (`tier0_metric_auroc_summary.tsv`, `N = 21` pre-`3phs`):**
  - **Solubility (`sol_strict_insol_uniq_catcher` `14` vs `2`; `all21` `18` vs `3`):** **`q7.4` & `pI` achieve `AUROC = 0.9643 (p = 0.046)`** (`0.9630, p = 0.013` on `all21`); **`CamSol_min7` achieves `AUROC = 0.9182 (p = 0.0097)`** on `sol_incl_lowyield_uniq_catcher` (`0.8889, p = 0.0064` on `all21`).
  - **Catalysis (`cat_active_vs_dead_all21`):** **`PROPKA3` FAILED global catalytic classification** (`pKa_Lys AUROC = 0.5960, p = 0.494, DROP`; `pKa_cat_acid = 0.6061, p = 0.447, DROP` [though Spearman `ρ = +0.603, p = 0.008`]; `pKa_Asx_tag (n=11) = 0.7857, p = 0.164, DROP`; `holo_mean_triad_rASA = 0.5960, DROP`; `d_NZ_CG_A = 0.7159, p = 0.129, DROP`).
- **Tier 1 `25`-Model AF3 (`tier1_af3/tier1_af3_stats.tsv`, `N = 22`, `5` seeds × `5` samples):**
  - **`Axis1A_StrictCat` (`n = 15`, `5 Good` vs `10 Bad`):** `holo_ipSAE AUROC = 0.620 [0.30–0.90] (MW p = 0.513, ρ = 0.220)`; `holo_ipTM = 0.720 [0.42–0.96] (p = 0.206, ρ = 0.317)`; `d_nz_cg_A (n=13) = 0.625 (p = 0.524, ρ = -0.176)`; `d_glu_asx_A (n=13) = 0.725 (p = 0.222)`; `d_glu_lys_A = 0.620 (p = 0.513)`; `ipsae_margin = 0.640 (p = 0.440)`.
  - **`Axis1B_AllFuncCat` (`n = 22`, `12` Good+Mid vs `10` Bad):** `holo_ipSAE = 0.6083 (p = 0.410)`; `holo_ipTM = 0.7083 (p = 0.106)`; `d_nz_cg_A (n=20) = 0.5104 (p = 0.970)`; `d_glu_lys_A = 0.6833 (p = 0.156)`; `d_glu_asx_A (n=20) = 0.5521 (p = 0.734)`; `ipsae_margin = 0.5417 (p = 0.767)`.
  - **`Axis2_Sol_n14` (`n = 14`, `11` sol vs `3` insol):** `apo_pTM = 0.8485` **inverted** (`lower_is_pos`, i.e., `0.1515` in expected `higher_is_pos` direction, `p = 0.088`); `apo_mean_pLDDT = 0.8485` **inverted** (`lower_is_pos`, `ρ = -0.549, p = 0.042`); `apo_vs_holo_core_rmsd_A = 0.7576 (p = 0.225)`; `apo2x_ipSAE = 0.5152 (p = 1.000)`.

**Key Takeaway From Live `Tier 0 + Tier 1` Data:** Static CPU (`q7.4`/`pI`/`CamSol_min7`) already dominates coarse solubility (`0.92–0.96`), while **BOTH Tier 0 (`PROPKA3`) AND Tier 1 (`25`-model AF3) are currently weak on catalytic discrimination (`AUROC 0.60–0.72`, `p > 0.10`)** — for two distinct reasons: (1) pure `BAD_Sol` controls (`ctl_3phs`, `ipSAE = 0.872, dKA = 2.79 Å`) pollute Axis-1 negatives, AND (2) AF3 lets multiple real catalytic/steric failures (`ctl_spy001_e77d`, `ctl_spy003_e77q`, `ctl_dnipb2_split`, `ctl_sdy_wt_short`, `ctl_r2`) pass with crystal-like holo geometry!

### 2.2 Live `25`-Model AF3 Holo Summary & Upstream `ctl_snoop` Bug Note

| Control ID | Class / Chem | Live `25`-Model AF3 `ipSAE` | `d(NZ,CG)` (Å) | `d(Glu,Lys)` (Å) | `d(Glu,Asx)` (Å) | `BD` (°) | Benchmark Role / Confound Note |
|---|---|---:|---:|---:|---:|---:|---|
| `ctl_lemon` | GOOD (`K–D`) | `0.682 ± 0.028` | `2.88 ± 0.33` | `3.56 ± 0.30` | `3.04 ± 0.93` | `101.7 ± 32.9` | Post-2023 (`k2 > 5.5e5`); anti-leakage anchor |
| `ctl_spy003` | GOOD (`K–D`) | `0.645 ± 0.035` | `2.92 ± 0.33` | `3.31 ± 0.25` | `3.71 ± 1.09` | `77.2 ± 30.4` | WT anchor (`k2 = 5.5e5`) |
| `ctl_spy001` | GOOD (`K–D`) | `0.709 ± 0.020` | `2.70 ± 0.25` | `3.56 ± 0.23` | `2.59 ± 0.33` | `82.6 ± 34.7` | Pre-2023 `4MLI` (`k2 = 1.55e3`) |
| `ctl_spy001_dN1dC2` | GOOD (`K–D`) | `0.880 ± 0.004` | `2.76 ± 0.03` | **`4.02 ± 0.05`** | `2.54 ± 0.02` | **`65.5 ± 2.3`** | Pre-2023 `4MLS`; killed by R1's uniform cutoff! |
| `ctl_dog` | GOOD (`K–N`) | `0.787 ± 0.011` | `2.73 ± 0.07` | **`4.40 ± 0.08`** | `2.92 ± 0.07` | **`58.1 ± 7.6`** | `2WW8`-type (`k2 = 760`); killed by R1's uniform cutoff! |
| `ctl_snoop` / `snoopjr_snoopc` | MID (`K–N`) | `0.802 / 0.809` | `2.92 / 2.91` | **`9.49 / 9.48`*** | **`6.38 / 6.35`*** | `36.4 / 34.2` | **\*UPSTREAM BUG:** `c:E59` (`RrgA E806`) → fix to **`c:E56`** (`RrgA E803`, aligns 1:1 with `Dog E73` in `DGKYRL[F/I]EN`) in progress! |
| `ctl_sdy_dang_short` | MID (`K–D`) | `0.472 ± 0.189` | `4.25 ± 1.24` | `3.64 ± 0.33` | `4.44 ± 1.88` | `103.3 ± 32.6` | Soluble-low (`k2 = 75`) |
| `ctl_dog_r2c` | MID (`K–N`) | `0.774 ± 0.018` | `2.68 ± 0.10` | `4.39 ± 0.10` | `2.82 ± 0.06` | `71.4 ± 11.0` | `R2Catcher + DogTag` (`k2 = 30`, `10×` faster than `ctl_r2`) |
| `ctl_sdy_wt_short` | MID (`K–D`) | `0.721 ± 0.042` | `3.93 ± 0.38` | `3.62 ± 0.40` | `4.19 ± 0.34` | `107.7 ± 25.1` | AF3-passing steric `I34` slowdown (`30%` vs `73%`) |
| `ctl_sdy_dang_long` | MID (`K–D`) | `0.166 ± 0.118` | `5.30 ± 2.27` | `3.28 ± 0.30` | `6.67 ± 3.25` | `99.8 ± 31.4` | C-term `β9` (`TLIVGD`) autoinhibition (backbone) |
| `ctl_spy001_sdytag` | MID (`K–D`) | `0.692 ± 0.030` | `3.84 ± 0.18` | `3.86 ± 0.21` | `4.60 ± 0.23` | `97.1 ± 16.7` | Rim `E34–D119` clash (`k2 = 1.0`, `7%` 40 min) |
| `ctl_spy001_e77d` | BAD_Cat (`K–D`) | `0.646 ± 0.022` | `2.71 ± 0.33` | `3.47 ± 0.27` | `3.19 ± 1.09` | `89.7 ± 31.0` | **AF3-blind** `-1 CH2` misalignment (`<1%`, mutant) |
| `ctl_spy003_e77q` | BAD_Cat (`K–D`) | `0.651 ± 0.035` | `2.69 ± 0.21` | `3.57 ± 0.19` | `2.67 ± 0.50` | `66.6 ± 23.4` | **AF3-blind** `Q80` acid knockout (`0%` cov, intact binding) |
| `ctl_spy001_f75v_f92a_i3y` | BAD_Cat (`K–D`) | **`0.027 ± 0.029`** | `4.07 ± 2.85` | `2.97 ± 0.56` | `5.04 ± 3.22` | `107.6 ± 27.2` | **Already killed by live Tier 1 AF3** (`ipSAE = 0.027`)! |
| `ctl_dnipb2_split` | BAD_Cat (`K–N`) | `0.723 ± 0.031` | `2.78 ± 0.45` | `3.09 ± 0.70` | `3.22 ± 0.16` | `59.6 ± 24.3` | **AF3-blind** post-2023 *de novo* (`k2 ~ 0.1`, PBS `~0%`) |
| `ctl_dnipb1_split` | BAD_Cat (`K–N`) | `0.722 ± 0.027` | `4.10 ± 0.70` | `2.75 ± 0.28` | `4.10 ± 1.86` | `69.8 ± 44.3` | Post-2023 *de novo* (`0%` split yield; loose triad + apo `pTM 0.416`) |
| `ctl_r2` | BAD_Sol/Slow (`K–N`) | `0.802 ± 0.027` | `2.78 ± 0.09` | `4.45 ± 0.10` | `2.74 ± 0.08` | `75.4 ± 13.1` | Confounded: `0.6 mM` precip + unbound `R2Tag` hairpin disorder (`k2 = 3.0`) |
| `ctl_lemon_dead` | BAD_Cat (`NO_ELEC`) | `0.077 ± 0.078` | `nan` | `2.97 ± 0.39` | `nan` | `nan` | `NO_ELECTROPHILE` (`Tag:A8`); killed by AF3 + chem gate |
| `ctl_snoopjr_dogc_nonreactive` | BAD_Cross (`NO_ELEC`) | `0.689 ± 0.019` | `nan` | `20.88 ± 0.70` | `nan` | `nan` | `NO_ELECTROPHILE` (`Catcher:K12`); killed by chem gate |
| `ctl_3kptN` | **BAD_Sol** (`K–N`) | `0.652 ± 0.047` | `6.62 ± 1.61` | `3.35 ± 0.47` | `9.04 ± 2.65` | `93.1 ± 24.4` | **Pure `BAD_Sol`** (`100%` insol apo) — exclude from catalytic AUROC |
| `ctl_3phs` | **BAD_Sol** (`K–N`) | **`0.872 ± 0.007`** | **`2.79 ± 0.04`** | `4.19 ± 0.28` | `2.65 ± 0.03` | `79.4 ± 6.7` | **Pure `BAD_Sol`** (`100%` insol apo, intact WT triad!) — exclude from catalytic AUROC |

*(Upstream bug verification: in `controls_v3_unified.json`, `ctl_snoop` Catcher residues `49–60` are `D49-G50-K51-Y52-R53-L54-F55-E56-N57-S58-E59-P60`, aligning 1:1 with `ctl_dog` `D66-G67-K68-Y69-R70-L71-I72-E73-N74-S75-E76-P77`. Thus `c:E56` is catalytic `RrgA Glu803`, whereas `c:E59` is solvent-exposed `Glu806`, explaining `AF3 d_GK = 9.49 Å` and `PROPKA pKa = 3.82`. Any PLACER pilot MUST use corrected `c:E56`!)*

---

## 3. Strict Evaluation Against ALL 4 Core `peptide_tag` Problems — Including Both Missed Capabilities

### 3.1 Master Capability Matrix

| `peptide_tag` Core Problem | Non-Covalent Side-Chain Mode (`--no-use_sm --target_res`) | Covalent `sp3` `TI` Mode (`--residue_json` + `--bonds`, `75I`-style) | Short `3–5 aa` Tag `HETATM` Mode (`--ligand_file`) | Root Physical Reason & Existing Calibrated Tool |
|---|---|---|---|---|
| **(A1) Active-Site Water Intrusion (`waters_4A_nz`)** (`bb04_v04` `2.638` → `0.000` shuttle) | **HARD NO (0%)** | **HARD NO (0%)** | **HARD NO (0%)** | `100%` of water molecules excluded from training (PDF p. 4, 7). **Must use Tier 2A `ff19SB+OPC` `TI` MD.** |
| **(A2) Acid–Base Chemistry (`E77Q`) & pH `5.5–8.0` $\Delta G_{\text{p}K_a}$** | **PARTIAL / INSUFFICIENT** (`Q80` has distinct `Z=7,q=0,nhyd=2` 1D features, NOT identical to `E80`, but no $\Delta G_{\text{p}K_a}$ or TS barrier) | **PARTIAL / INSUFFICIENT** (accepts custom `LYN/ASH/GLH`, still cannot predict pH-dependent population or amide shuttle failure) | **HARD NO** | No explicit 3D H coords, no electrostatic $\text{p}K_a$ solver, no QM/MD proton-transfer physics. **Must use chemical acid gate + `PROPKA3` + Tier 2A `TI` MD.** |
| **(A3) Active-Site Side-Chain Preorganization, Steric Crowding & Oxyanion-Hole (`Tyr66-OH`) Alignment** (`E77D`, `Sdy_WT`, `dnIPB-2`, `Spy_SdyTag`) | **TESTABLE NICHE (Arm A)** — fast (`~1–2 min`), but weaker signal on unliganded side chains (Fig. 4B `apo`) & `< 1 Å` ceiling (`51%`) | **STRONGEST VALIDATED PLACER NICHE (Arm B)** — directly matches *Science* 2025 `75I.json` serine hydrolase `sp3` oxyanion screening & Fig. 4B covalent `RA95` (`4.7 → 1.5 Å`)! | **SECONDARY LOCAL PROBE** — denoises `3–5 aa` (`25–42` heavy-atom) Tag core backbone + side chains (`σ = 1.5 Å`), checking local register stability | **Testable in `< 1 h` off-peak pilot** for Round 2 high-throughput (`> 200–1,000` designs) pre-MD triage. Still subject to `< 1 Å` ceiling & pre-2023 PDB leakage. |
| **(B) Apo Cleft Opening / Self-Zipping (`5 ↔ 18 Å`) & `Sdy_long` `β9` Autoinhibition** | **HARD NO (0%)** | **HARD NO (0%)** | **HARD NO (0%)** | Polypeptide backbones clamped at `σ = 0.1 Å` (`100%` clamped in `--target_res`/`--no-use_sm`, `PLACER.py:279–302`). **Must use Tier 1 `apo1x` + Tier 2B `apo` MD (+ cond. Tier 3 PMF).** |
| **(C) Host-Fusion Clearance / Arm-2 Ejection / `sfGFP` Tail Hijack / Dimeric `1HZH` Fc (`H+K`)** | **HARD NO (0%)** | **HARD NO (0%)** | **HARD NO (0%)** | `<= 600` heavy-atom crop (`~75 aa`, `5–7.5×` too small for `sfGFP`/Fc) + fixed backbone. **Must use Tier 1 `AF3` + 5 Hard Local Host-Integrity Gates.** |
| **(D) Colloidal Solubility (`3kptN`, `3PHS`, `R2`), `apo2x` & Unbound *cis*-Pro9 (`t5_r8`)** | **HARD NO (0%)** | **HARD NO (0%)** | **HARD NO (0%)** | No water/ions/whole-surface view; `apo2x` needs `>1,600` atoms; cannot compute unbound aqueous *trans*↔*cis* Pro9 equilibrium (`~85–90%` *trans*). **Must use Tier 0 `q7.4/pI/CamSol_min7` (`AUROC 0.92–0.96`) + Tier 2B `apo` MD + `|ω| > 150°` filter.** |

### 3.2 Deep Dive on Missed Capability #1: Validated Covalent `sp3` Tetrahedral Intermediate (`TI`) Mode (Arm B)

Round 1 prematurely dismissed covalent `sp3` `TI` modeling in PLACER as `"HIGH RISK / OOD"`. Direct inspection of **PDF p. 7 col. 1 (Ref. 39: Lauko et al., *Science* 388, eadu2454, 2025)**, **Fig. 4B**, and **`baker-laboratory/PLACER/examples/ligands/75I.json`** reverses that technical assessment:

1. **Why Covalent `sp3` `TI` Is *In-Distribution* and PLACER's Best-Validated Regime:**
   - `examples/ligands/75I.json` is literally a custom `sp3` tetrahedral oxyanion intermediate covalently attached to `Ser:OG` (`C1A` chiral tetrahedral carbon bonded to `OG`, `OAC`, `O17`, `C18`), passed via `--mutate 128A:75I --residue_json ligands/75I.json --no-use_sm` to screen *de novo* serine hydrolase oxyanion-hole preorganization in *Science* 2025.
   - Because PLACER operates on a **uniform atom-level graph** trained on `226,684` CSD organic molecules (`3–80` heavy atoms), `sp3` tetrahedral carbinolamine / hemiorthoamide oxyanion geometries (`C(sp3)(C)(N)(O)(O/N)`) are chemically **in-distribution** as local atom neighborhoods, and chirality is enforced explicitly via `(O, A, B, C)` tuples (Fig. 1E).
   - Crucially, in `RA95` (Fig. 4B), PLACER's discrimination between low-activity and evolved enzymes was **`~3×` wider on covalent reaction intermediates** (`4.7 → 1.5 Å` in step 1/2) than on unliganded `apo` side chains (`1.7 → 0.9 Å`).
2. **Exact Engineering Required for Our Inter-Chain `Lys–Asx` `TI`:**
   - Unlike `75I` (single-residue `Ser`-ester adduct on one chain), our `TI` bridges **two polypeptide chains** (`Catcher:Lys:NZ` ↔ `Tag:Asx:CG`).
   - Because `--bonds` alone (`PLACER.py:305–325`) only decrements `nhyd` and adds an `order=1` edge without changing `hyb` (`2 → 3`) or adding a chiral tuple, a valid covalent `TI` setup requires:
     1. Defining two custom `--residue_json` SDFs (`TIA` for `TI_ASP_4H` `sp3` carbinolamine `CG` with `hyb=3`, chiral configuration matching `build_ti_openmm.py`, `OD1` oxyanion `q=-1, nhyd=0` or `q=0, nhyd=1` matching `4H` neutral stoichiometry; `TIN` for `TI_ASN_5H` `sp3` `CG` with `OD1`/`ND2`), PLUS protonated neutral `LYN` (`NZ: q=0, nhyd=2`), `GLH` (`OE2: q=0, nhyd=1`), and `ASH` (`OD2: q=0, nhyd=1`);
     2. Mutating the triad via `--mutate` and adding the inter-chain bond via `--bonds "<chK>-<resK>-LYN-NZ:<chA>-<resA>-TIA-CG:1.50"`;
     3. Verifying in a `1`-model dry test that `cifutils` / `PLACER.py:255–257` retains both chains in the `<= 600`-atom crop, preserves tetrahedral `CG` chirality (`100%` chiral sign match across `50` models), and writes finite per-atom `pDEVs` to `{prefix}_model.pdb` B-factors.
3. **Honest Limits — Why Covalent `TI` PLACER STILL Cannot Replace OpenMM `TI` MD:**
   - Even with perfect `sp3` `TI_ASP_4H` / `TI_ASN_5H` encoding, PLACER **still runs in vacuum (`0` water molecules)** — so it will remain **blind to `waters_4A_nz` cavity flooding (`bb04_v04` `2.638` waters → `0.000` shuttle) and water-vs-oxyanion H-bond competition (`bb08_s2` `hb_OD1_water = 0.863`)**.
   - It **still cannot compute pH `5.5–8.0` $\Delta G_{\text{p}K_a}$** (it assumes the `4H`/`5H` protonation state you hand it is thermodynamically populated at pH 7.4) or evaluate **apo `5 ↔ 18 Å` cleft opening / `350 K` stability**.
   - Therefore, covalent `sp3` `TI` PLACER is strictly a **potential Round 2 `Tier 1.5` pre-MD triage accelerator (`~40–90×` faster than `5 ns × 3` MD)** for screening `> 200–1,000+` *de novo* Catcher+Tag variants (especially oxyanion-hole `Tyr66-OH` designs) **before** sending the top `20–50` survivors into mandatory explicit-solvent OpenMM MD.

### 3.3 Deep Dive on Missed Capability #2: Short Flexible Peptide Segment as `HETATM` Graph

- **PDF Evidence (p. 1 col. 2, p. 2 col. 1–2, Fig. 2D):** The authors explicitly target *"small molecules and peptides in isolation and in a protein binding site"* and demonstrate sub-Å accuracy on **peptidic macrocycles with `> 50` heavy atoms** (Fig. 2D top row, Ref. 18).
- **Repo Mechanism (`modules/pdbparser.py`, `modules/protocol.py:86–90`, `run_PLACER.py:271–273`):** Converting a short peptide into `HETATM` records (`nonpoly` chain) paired with `--ligand_file TAG:tag.sdf` puts all of its atoms (both backbone and side chains!) into the `σ = 1.5 Å` corruption set, so PLACER denoises the peptide's local backbone + side-chain conformation inside the fixed Catcher cleft.
- **Why It Works ONLY for a Local `3–5 aa` Core — and Fails for Full `13–27 aa` Tags:**
  - **Viable (`3–5 aa` reactive core, e.g., `M-V-D-A-Y` or `G-D-N-S-G`):** `~25–42` heavy atoms — squarely inside CSD's **`3–80` heavy-atom training cap** (PDF p. 7 col. 2) and only `4–7%` of the `600`-atom crop. Useful *only* as a secondary local register-stability probe (testing whether the Catcher pocket holds the reactive `Asx` turn/strand locally without trusting AF3's Tag backbone).
  - **Broken for full `13–27 aa` Tags (`SpyTag003` `16 aa ≈ 134` heavy atoms; `DogTag` `23 aa ≈ 178`; `dnIPB-2` `27 aa ≈ 215`):** Exceeds CSD's `3–80` heavy-atom nonpolymeric training cap by `1.7–2.7×`, consumes `22–36%` of the `600`-atom crop (evicting Catcher pocket residues), and lacks AF3's full-strand β-sheet zipping prior. Conversely, truncating a `13–27 aa` Tag down to `3–5 aa` deletes flanking β-strand zipping enthalpy and hairpin turn context (e.g., `R2Tag` vs `DogTag`), risking false detachment.
- **Decision:** Do **not** include `HETATM` peptide-docking mode in the primary `N = 22` pilot; keep it strictly as a niche follow-up only if Arm A/B show strong signal and we later want to probe `3–5 aa` local reactive-core register stability on *de novo* backbones.

---

## 4. Airtight Off-Peak `N = 22` Cross-Validation Protocol (Strictly Post-Round-1, `<= 1 h` GPU)

### 4.1 Execution Timing & Scope
- **Round 1 (`<= 20` Genes — NOW):** **DO NOT RUN PLACER.** Let Tier 1 (`AF3` + `Chai-1`) and Tier 2 (`5 ns × 3` OpenMM `TI` + `apo` MD) finish uninterrupted and lock our Round 1 wet-lab order.
- **Post-Tier-2 Off-Peak Pilot (For Round 2 `> 200–1,000+` Scaling):** Run ONE time-boxed (`<= 1 h` total on `1×` A100/RTX 4090) two-arm bake-off on `.pdb`-converted top-ranked Tier 1 AF3 holo structures (with corrected **`ctl_snoop` `c:E56`**!).

### 4.2 Clean Catalytic Benchmark Partition (Fixing R1 Defect #7)

To avoid confounding a `600`-atom holo active-site score with whole-protein apo insolubility or missing electrophiles, evaluate PLACER on **two clean, pre-registered catalytic partitions** (plus transparent reporting of full `N = 22` with chemistry gating):

1. **Primary Active-Site Preorganization Partition (`n = 18` Holo-Docked Catalytic-Triad-Present Controls; `StrictCat n = 11`):**
   - **Positives:** `5 Good` (`ctl_lemon`, `ctl_spy003`, `ctl_spy001`, `ctl_spy001_dN1dC2`, `ctl_dog`) for `StrictCat` (`n = 11`); `12 Good + Mid` (`#1–#12`, including corrected `ctl_snoop`/`ctl_snoopjr_snoopc` `c:E56`) for `AllFuncCat` (`n = 18`).
   - **Negatives (`n = 6` soluble/holo catalytic failures):** `ctl_spy001_e77d`, `ctl_spy003_e77q`, `ctl_spy001_f75v_f92a_i3y`, `ctl_dnipb2_split`, `ctl_dnipb1_split`, and `ctl_r2` *(also report **`n = 10` / `n = 17` excluding `ctl_r2`**, because `ctl_r2` shares the pre-2023 `2WW8` active site with `ctl_dog` and fails largely via `0.6 mM` precipitation + unbound `R2Tag` hairpin disorder — `DogTag` rescues `R2Catcher_WT` by `10×` to `30 M⁻¹ s⁻¹` — which fixed-backbone holo PLACER cannot see!)*.
   - **Explicitly Excluded From Active-Site Preorganization AUROC:**
     - **Pure `BAD_Sol` apo-aggregation failures (`ctl_3kptN`, `ctl_3phs`):** `ctl_3phs` has an intact WT catalytic triad (`AF3 ipSAE = 0.872, dKA = 2.79 Å`, crystal in pre-2023 PDB) and fails wet-lab solely from `100%` apo Catcher insolubility (already caught by Tier 0 `q7.4/pI`, `AUROC = 0.964`).
     - **`NO_ELECTROPHILE` controls (`ctl_lemon_dead` [`Tag:A8`], `ctl_snoopjr_dogc_nonreactive` [`Catcher:K12`]):** `triad_sc_pRMSD` and `triad_ens_RMSF` are strictly `NA`; in full-panel chemistry-gated `p_placer_cat`, both deterministically score `0.0` (0 GPU time wasted trying to build a nonexistent `Asx` TI).
2. **Quarantined Blind-Spot Diagnostic Probes (Strictly Excluded From `N = 22` AUROC):**
   - Run `bb04_v04` (water-flooded killer: `2.638` waters → `0.000` shuttle, AF3-passing), `bb08_s2` (`E70`-locked + `hb_OD1_water = 0.863`), and dry active *de novo* leads `az21` & `w5c_mpnn3` — explicitly verifying whether PLACER falsely passes water-flooded `bb04_v04`!

### 4.3 Two-Arm Head-to-Head Protocol & Chemistry-Specific Geometry Thresholds

**Input Preparation (Mandatory Bug-2A Fix):** Convert every top-ranked Tier 1 AF3 holo `.cif` to standard `.pdb` (`ATOM` records, canonical chain IDs `A` = Catcher, `B` = Tag) before running PLACER. Generate `N = 50` models/complex on `1×` GPU.

- **Arm A — Turnkey Non-Covalent Side-Chain Mode (`~20–30 min` GPU):**
  - Command: `python run_PLACER.py -f <holo>.pdb -o <out_A> --no-use_sm --target_res <Asx_chain>-<Asx_resno> -n 50`
  - **Metrics (Bug-2B Fix — NEVER use raw CSV `prmsd`!):**
    1. **`triad_sc_pRMSD_A` (Å):** Computed strictly from per-atom B-factors (`pDEVs`, `PLACER.py:455–456`) of `{prefix}_model.pdb` over heavy side-chain atoms of `{Lys, Asx, Glu/Asp/Gln}` (`mean ± SD` across `50` models).
    2. **`triad_ens_RMSF_A` (Å):** Empirical coordinate RMSF of `{Lys:NZ, Asx:CG, Glu/Asp/Gln:OE/OD/NE}` across `50` models (guards against `pRMSD` miscalibration noted in PDF Fig. 3F).
    3. **`p_placer_mc_geom` (Chemistry-Specific, Replacing R1's Broken Uniform Formula):**
       - *Why R1 failed:* In RCSB crystals, `4MLI` (`Lys–Asp`) has `d(Glu:O, Lys:NZ) = 3.68–3.94 Å, d(Glu:O, Asp:OD1) = 2.64–2.65 Å`, whereas `2WW8` (`Lys–Asn`) has `d(Glu:O, Lys:NZ) = 4.21 Å, d(Glu:O, Asn:OD1) = 2.81 Å`. In live `25`-model AF3, `GOOD` `ctl_dog` has `d_GK = 4.40 Å, BD = 58.1°` and `GOOD` `ctl_spy001_dN1dC2` has `d_GK = 4.02 Å, BD = 65.5°` — so R1's uniform `d_GK <= 3.6 Å & BD in [75°, 125°]` falsely scored **`0.00`** on both `GOOD` controls!
       - **`Lys–Asp` (`4MLI`-calibrated) criteria:** `d(Lys:NZ, Asp:CG) <= 3.8 Å`, `min_d(acid_O, Lys:NZ) <= 4.3 Å`, `min_d(acid_O, Asp:OD1/OD2) <= 3.6 Å`, and symmetry-aware `min(|∠NZ–CG–OD1 - 107°|, |∠NZ–CG–OD2 - 107°|) <= 45°` (`[62°, 152°]` on the closer carboxyl oxygen, eliminating arbitrary `OD1/OD2` swaps).
       - **`Lys–Asn` (`2WW8`-calibrated) criteria:** `d(Lys:NZ, Asn:CG) <= 3.8 Å`, **`min_d(acid_O, Lys:NZ) <= 4.8 Å`**, `min_d(acid_O, Asn:OD1/ND2) <= 3.4 Å`, and `∠NZ–CG–OD1 in [45°, 130°]`.
       - Report **both** `p_placer_mc_geom_raw` (geometry-only, exposing `E77Q` structural packing transparently) and `p_placer_mc_geom_chem` (requiring `acid ∈ {GLU, ASP}` and `Asx ∈ {ASP, ASN}`).

- **Arm B — Validated Covalent `sp3` `TI` Mode (`~30 min` GPU, Modeled on `examples/ligands/75I.json`):**
  - Setup: Custom `--residue_json` containing `TIA` (`TI_ASP_4H` `sp3` carbinolamine `CG`, chiral V2000 SDF), `TIN` (`TI_ASN_5H` `sp3` `CG`), `LYN`, `GLH`, and `ASH`; apply `--mutate` + `--bonds "<chK>-<resK>-LYN-NZ:<chA>-<resA>-<TIA/TIN>-CG:1.50"` + `--no-use_sm --target_res <Asx>` (`50` draws).
  - *Mandatory 1-Model Pre-Pilot Dry Check (`< 30 s`):* Verify on `ctl_spy001` (`TIA`) and `ctl_dog` (`TIN`) that `100%` of `50` models keep `d(NZ, CG) in [1.45, 1.58] Å`, `100%` match the intended tetrahedral chirality sign on `CG`, zero atoms are dropped from either chain, and B-factor `pDEVs` are finite.
  - **Metrics (`mean ± SD` over `50` models):**
    1. **`ti_triad_sc_pRMSD_A` (Å):** B-factor `pRMSD` over heavy side-chain atoms of `{LYN, TIA/TIN, GLH/ASH/GLN}` (+ oxyanion donor when present, e.g., `Tyr66` on *de novo* leads / `Thr78` on `3PHS`).
    2. **`ti_triad_ens_RMSF_A` (Å):** Empirical coordinate RMSF across `50` denoised `TI` models.
    3. **`p_placer_ti_preorg`:** Fraction of `50` models satisfying `min_d(acid_O, Asx_leaving_O/N) <= 3.5 Å` AND `min_d(acid_O, Lys:NZ) <= 4.0 Å` (`Lys–Asp`) or `<= 4.6 Å` (`Lys–Asn`) (report both raw and chemistry-gated `acid ∈ {GLU, ASP}`).

### 4.4 Hard Keep vs. Permanent-Drop Decision Gates (Aligned With Option A Law)

Either Arm A or Arm B earns a **Round 2 `Tier 1.5` Pre-MD Triage Slot** (`> 200–1,000+` *de novo* designs) **ONLY IF IT PASSES ALL 4 GATES SIMULTANEOUSLY:**

1. **Clean Catalytic Separation:** **`AUROC >= 0.80`** AND two-sided Mann–Whitney **`p < 0.05`** on the clean soluble catalytic partition (`StrictCat n = 11` and/or `AllFuncCat n = 18`, excluding pure `BAD_Sol` `3kptN`/`3phs`), PLUS Spearman **`|ρ| >= 0.55` (`p < 0.01`)** vs `log10(k2)` on the catalytic panel.
2. **Non-Redundant Lift Over Cheaper Tiers (`Tier 0 + Tier 1`):** Beats live `25`-model Tier 1 AF3 (`AUROC 0.62–0.72` on `Axis1A/1B`) + Tier 0 `PROPKA3` (`0.60–0.61`) by **`ΔAUROC >= +0.10`** on the **exact same clean partition**, AND cleanly flags **`>= 2 / 4`** AF3-passing steric/kinetic catalytic underperformers (`ctl_spy001_e77d`, `ctl_sdy_wt_short`, `ctl_dnipb2_split`, `ctl_spy001_sdytag` — evaluating `ctl_r2` separately due to its unbound-hairpin confound).
3. **Anti-Leakage Generalization Guard (Pre-2023 PDB Audit):** Must separate **unseen post-2023 structures and point mutants** not memorized from pre-Jan-2023 PDB crystals — specifically: `ctl_spy001_e77d` scores measurably worse than `ctl_spy001` WT (`>= 2×` ensemble SE), AND post-2023 `ctl_dnipb1/2` score worse than post-2023 `ctl_lemon` & `ctl_spy003`.
4. **Runtime Efficiency Gate:** End-to-end `50`-model ensemble runs in **`<= 2.5 min/complex`** (`>= 30×` faster than `5 ns × 3` Tier 2 OpenMM `TI` MD).

- **Hard Kill Rule:** If **both** Arm A (non-covalent side-chain) and Arm B (covalent `sp3` `TI`) fail any of Gates 1–3, **PERMANENTLY DROP PLACER** for `peptide_tag`.
- **Permanent Mandatory MD Coverage (Even If Arm A or Arm B Passes All 4 Gates!):** Every Round 2 finalist surviving `Tier 1.5` PLACER MUST STILL pass `Tier 2` explicit-solvent OpenMM MD for PLACER's **4 permanent physical blind spots**:
  1. **`waters_4A_nz` active-site water intrusion** (`bb04_v04`-type cavity flooding & water-vs-oxyanion H-bond competition);
  2. **pH `5.5–8.0` protonation thermodynamics ($\Delta G_{\text{p}K_a}$) & explicit acid-base shuttle energetics** (`E77Q`, `Mechanism A` `q = 0`);
  3. **Backbone apo cleft opening/self-zipping (`5 ↔ 18 Å`) & `350 K` open-state stability** (`mpnn3` melt vs `res3` survival, `Sdy_long` `β9` autoinhibition);
  4. **Colloidal surface hydrophobicity, host-fusion integrity (`1HZH` dimeric Fc / `sfGFP`), & dynamic cleft fraying** (`3kptN`/`3PHS`/`R2`).
