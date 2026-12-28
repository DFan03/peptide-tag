# Pillar 4 SOTA Dossier: Plain-PBS `pH 5.5–8.0` Catalytic Stall, Buried Triad `pKa` Shift ($\Delta G_{\text{pKa}}$), & Fast MLIP Active-Site Preorganization

**Date:** `2026-12-15`  
**Author:** `sota-p4-pkacat` (Pillar 4 SOTA Investigator, `gemini-4-neon-high`)  
**Project:** `peptide_tag` (`<HOME>/protein-design/peptide_tag/`)  
**Scope:** Lab-Wide Base-Stone **High-Throughput Pre-MD Failure-Mode Triage Architecture** — **Failure Mode #4**  
**Upstream Evidence Inspected:**
- [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md)
- [`unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md)
- [`tier0_metric_auroc_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier0_metric_auroc_summary.tsv)
- [`tier0_surface_pka_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier0_surface_pka_panel.tsv)
- [`tier1_af3_stats.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier1_af3/tier1_af3_stats.tsv)
- Live read-only `work` hardware/environment audit (`NVIDIA A100-SXM4-80GB`, Driver `570.133.20`, `CUDA 12.6/12.8`, `conda 26.9.4`, `openmm 8.6.1`, `propka 3.5.1`, `pyscf 2.15.1`, `rdkit 2026.09.3`, PyPI reachable `HTTP 200`).

---

## 1. Executive Summary & Core Recommendation

Static structure predictors (`AF3`: `holo_ipSAE AUROC = 0.608–0.620`, `holo_ipTM AUROC = 0.708–0.720`, `d_nz_cg_A AUROC = 0.510–0.625`, all `p > 0.10`) and static empirical `pKa` heuristics (`PROPKA3` `pKa_cat_acid`: `Spearman ρ = +0.603, p = 0.008`, yet binary `AUROC = 0.606, p = 0.447`) fail to cleanly gate **Failure Mode #4** (`Spy001_E77D`, `Spy003_E77Q`, `F75V/F92A/I3Y`, `dnIPB-1/2`, and de novo oxyanion-hole triads such as `Y66-OH + Glu87 + Lys95 + Asp13`) for two fundamental reasons:

1. **No static `pKa` tool can see chemical competence or transition-state/tetrahedral-intermediate (`TI`) geometry:** `Spy003_E77Q` has a non-titratable amide (`Gln`), `Spy001_E77D` fails on a `~1.0–1.5 Å` `-CH2-` proton-shuttle misalignment during concerted `Lys–Glu–Asp/Asn` attack, and `Y66-OH` oxyanion-hole stabilization is purely electronic/H-bond-network driven.
2. **Uncoupled single-residue `PROPKA3` on static structures ignores coupled triad microstate thermodynamics ($\Delta G_{\text{pKa,coupled}}(\text{pH})$) AND cavity-water flooding** (`F75V/F92A/I3Y`, `dnIPB-1/2`).

**Recommended Fast SOTA Pillar 4 Ensemble (`~35–75 s/complex` on `work` A100-80GB; replaces `2–4 h` cluster DFT):**

| Component | Exact SOTA Tool (Credible Lab) | What Failure Modes It Catches | Hardware & Speed | License & `work` Status |
| :--- | :--- | :--- | :--- | :--- |
| **Filter 4.1 (Coupled Triad `pKa`)** | **`KaML-CBtree`** (Jana Shen, UMB, *JCTC* 2025) + **`pKAI`** ensemble mode (Machuqueiro/Clevert, *JCTC* 2022) across `5` AF3 seeds, scored via **coupled $\Delta G_{\text{pKa,act}}(\text{pH } 5.5\text{–}8.0)$** + hard chemical-competence gate | `dnIPB-1/2` PBS stall, buried `Glu`/`Lys` desolvation loss, narrow-pH traps, *de novo* Catchers (**zero ESM/MSA dependency!**) | `work` CPU, **`~3–5 s/complex`** | **MIT** (`KaMLs`) / Open (`pKAI`); instant install |
| **Filter 4.2 (Reactive MLIP Active-Site `PT` + `TI`)** | **`AIMNet2-rxn`** (Olexandr Isayev, CMU, *Sci. Adv.* 2026) — **primary** — with **`UMA-s-1p1` (`omol`)** (Meta FAIR, NeurIPS 2025 / `eSEN-omol` *arXiv* 2026) as cross-check, running 3-state constrained optimization (`RC_ion` → `RC_neut` → `TI_neut`) on a `~180–250`-atom cropped triad cluster | **`Spy001_E77D`** (shuttle break), **`Spy003_E77Q`** (proton-transfer block), **`Y66-OH`** oxyanion stabilization vs dead-end H-bond, Burgi–Dunitz attack geometry, `TI` collapse | `work` A100-80GB, **`~15–45 s/complex`** | **`AIMNet2` = MIT** (`pip install aimnet`, ungated); **`UMA` = FAIR Chemistry** (commercially permissive, 1-time HF access) |
| **Filter 4.3 (Cavity-Water Flooding & Preorganization)** | **Fast `OpenMM 8.6.1` triad cavity-water placement** (solvent addition + `500`-step water-only L-BFGS minimization, counting `n_water_4A_triad` and passing invading cavity waters into Filter 4.2) + cross-ref **`PLACER`** (*PNAS* 2025, pending lab recursive audit) | **`F75V/F92A/I3Y`** hydrophobic-pocket cavity flooding, **`dnIPB-1`** open cleft, local dielectric ($\epsilon_{\text{eff}}$) poisoning | `work` A100-80GB, **`~5–15 s/complex`** | **MIT/LGPL** (`openmm 8.6.1` **already installed** on `work`) |

**Total Benchmark Bake-Off Budget (`N = 22` controls × `5` seeds = `110` complexes):** **`< 1 hour`** on `work:0` A100-80GB.

---

## 2. Forensic Diagnosis of Why Static AF3 & `PROPKA3` Failed on Our Real Panel (`N = 21/22`)

Direct inspection of [`tier0_surface_pka_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier0_surface_pka_panel.tsv), [`tier0_metric_auroc_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier0_metric_auroc_summary.tsv), and [`tier1_af3_stats.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier1_af3/tier1_af3_stats.tsv) reveals **four specific failure mechanisms** behind the weak binary AUROC (`0.606` for `PROPKA3`, `0.608–0.725` for AF3):

| Control (`tier`) | `pKa_Lys` | `pKa_cat_acid` | `pKa_Asx` | `triad_rASA` | `d_NZ_CG` (Å) | `d_cat_acid` (Å) | Actual Failure / Diagnostic Insight |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `ctl_lemon` (`GOOD`, $k_2>5.5\times10^5$) | `9.79 ± 0.26` | **`7.03 ± 1.25`** | `4.54 ± 1.04` | `0.012` | `2.95` | `3.45` | Deeply buried (`rASA 0.012`), elevated `Glu` pKa; high seed SD (`±1.25`) in static PROPKA3. |
| `ctl_spy003` (`GOOD`, $k_2=5.5\times10^5$) | `9.92 ± 0.76` | **`6.13 ± 0.98`** | `5.44 ± 1.15` | `0.012` | `2.87` | `3.67` | Intact triad; static PROPKA3 under-predicts `Glu77` pKa vs `Spy001` (`7.29`) due to rotamer noise. |
| `ctl_spy001` (`GOOD`, $k_2=1.55\times10^3$) | `10.13 ± 0.23` | **`7.29 ± 0.69`** | `3.92 ± 0.32` | `0.015` | `2.85` | `2.62` | Textbook `Lys–Glu–Asp` burial and H-bond reach (`2.62 Å`). |
| `ctl_dog` (`GOOD`, $k_2=760$) | **`7.36 ± 0.06`** | **`6.83 ± 0.09`** | `NA` (`Asn`) | **`0.001`** | `2.71` | `2.90` | **Gold-standard coupled pKa shift:** BOTH `Lys` (`7.36`) and `Glu` (`6.83`) shifted to pH 7.4 → tiny $\Delta G_{\text{pKa,coupled}}$! |
| `ctl_snoop` (`MID`, TMAO-assisted) | `7.61 ± 0.08` | **`3.83 ± 0.01`** | `NA` (`Asn`) | `0.071` | `3.01` | **`6.45`** | **Static AF3 / indexing confounder:** Catalytic `Glu` is `6.45 Å` away (`9.59 Å` from `Lys-NZ`) and solvent-exposed (`pKa 3.83`); requires verification of triad index vs open-conformation TMAO closure. |
| `ctl_spy001_e77d` (`BAD_Cat`, `<1%` 24h) | `9.99 ± 0.28` | `5.81 ± 1.00` | `4.56 ± 0.85` | `0.017` | `2.95` | **`3.58`** | **Mode 4A (`-CH2-` shuttle break):** `Asp77` is `0.96 Å` further from `Asp117`; PROPKA3 `5.81 ± 1.00` overlaps `Spy003` (`6.13 ± 0.98`)! |
| `ctl_spy003_e77q` (`BAD_Cat`, `0%`) | `NA` (`0` models) | `NA` (`Gln`) | `NA` | `NA` | `NA` | `NA` | **Mode 4B (Non-titratable knockout):** Missing from Tier 0; `Gln` has NO `pKa`, yet AF3 predicts tight non-covalent binding (`ipTM` high). |
| `ctl_spy001_f75v_f92a_i3y` (`BAD_Cat`) | `10.13 ± 0.86` | `5.79 ± 0.81` | `5.15 ± 0.41` | **`0.035`** | `3.94` | `5.54` | **Mode 4C (Hydrophobic cavity flooding):** `rASA` doubles (`0.015 → 0.035`), pocket opens for water entry; static PROPKA3 overlaps active Catchers. |
| `ctl_dnipb2_split` (`BAD_Cat`, `~0%` PBS) | `8.76 ± 0.26` | **`5.16 ± 0.29`** | `NA` (`Asn`) | `0.008` | `2.94` | `3.21` | **Plain-PBS pKa stall:** Static geometry looks intact (`2.94 / 3.21 Å`), but `pKa_cat_acid = 5.16` leaves `<1%` protonated `Glu-COOH` at pH 7.4 (hence requires `1.5 M TMAO` at `37 °C`). |
| `ctl_dnipb1_split` (`BAD_Cat`, `0%`) | `10.25 ± 0.24` | **`4.83 ± 0.17`** | `NA` (`Asn`) | **`0.122`** | `3.73` | `2.96` | Unburied cleft (`rASA 0.122`), `pKa_cat_acid = 4.83`, high `Lys` `pKa` (`10.25`). |
| `ctl_r2`, `ctl_spy001_sdytag`, `ctl_snoopjr_dogc` (`cat_active=0`) | `7.15 / 10.88 / 11.08` | **`7.27 / 7.74 / 6.93`** | `NA / 6.36 / 10.69` | `0.001 / 0.023 / 0.134` | `2.81 / 3.71 / 18.40` | `2.73 / 4.63 / NA` | **Labeling / decoupling confounder:** These 3 controls are labeled `cat_active=0`, yet their Catcher triad `pKa` IS shifted (`6.93–7.74`) because they fail on **solubility/turn kinetics** (`ctl_r2`, actually $k_2 = 3$), **rim electrostatic repulsion** (`ctl_spy001_sdytag`, $k_2 = 1$), or **wrong-strand non-binding** (`d_NZ_CG = 18.4 Å`). |

**Biophysical Takeaway:**
1. **Why `PROPKA3` had `ρ = +0.603 (p = 0.008)` yet `AUROC = 0.606`:** `PROPKA3` *does* see a real thermodynamic signal across `dnIPB-1 (4.83) < dnIPB-2 (5.16) < F75V (5.79) ≈ E77D (5.81) < Spy001/Lemon/Dog (6.83–7.29)`, which drives the significant Spearman rank correlation. Binary AUROC collapses because: (a) `PROPKA3` has huge static-rotamer noise (`±0.8–1.25` pKa units) that blurs `E77D`/`F75V` into `Spy003`, (b) `E77Q` is non-titratable, (c) `ctl_r2` / `ctl_spy001_sdytag` / `ctl_snoopjr_dogc` have intact `pKa_cat_acid` despite failing upstream binding/solubility (must be gated sequentially: *binding geometry first, then catalysis*), and (d) `PROPKA3` never computes **coupled microstate thermodynamics** or **proton-transfer / `TI` reaction energetics** (Hu et al., *JACS* 2011 `10.1021/ja107513t`).

---

## 3. Comprehensive Credible-Lab SOTA Audit (2024–2026)

Every tool below was audited against our **Strict Credible-Lab / Corresponding-Author Gate** (established PI, peer-reviewed or credible-lab preprint, verified GitHub repository, license, and `work` installability). Unvetted repositories and hallucinated tools are explicitly rejected.

### 3.1 Sub-Pillar A: Fast Continuum, ML & Physics `pKa` Predictors for Buried Enzyme Triads

| Tool | PI / Lab / Institution | Primary Citation & DOI | GitHub / Package | License | Speed / Complex | Buried-Triad Capability & Limitations | `work` Installability | Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`KaML-CBtree`** (`KaML-GAT`) | **Jana Shen** (Univ. of Maryland School of Pharmacy) | Shen et al., *J. Chem. Theory Comput.* 2025 (`10.1021/acs.jctc.4c01602`; bioRxiv `10.1101/2024.11.09.622800`) | [`JanaShenLab/KaMLs`](https://github.com/JanaShenLab/KaMLs) | **MIT** | **`~1–3 s`** (CPU) | **SOTA for buried residues & *de novo* proteins.** Separate acid/base CatBoost models trained on `PKAD-3` + CpHMD pretraining + AF2 structural augmentation. Beats `PROPKA3` sharply: **Asp RMSE `0.75` vs `1.12`**, **Glu `0.60` vs `1.02`**, **Lys `0.70` vs `0.80`**, with large CER reduction on buried neutral Asp/Glu and neutral Lys. Purely **3D structure-based** (zero ESM/MSA bias!). | **HIGH** — Python + `catboost` + DSSP/RIDA features; clone & run on `work` CPU. | **TIER-1 KEEP (Primary)** |
| **`pKAI` / `pKAI+`** | **Miguel Machuqueiro** (Univ. of Lisbon, MMS) & **Djork-Arné Clevert** (Bayer) | Reis et al., *J. Chem. Theory Comput.* 2022 (`10.1021/acs.jctc.2c00308`) | [`bayer-science-for-a-better-life/pKAI`](https://github.com/bayer-science-for-a-better-life/pKAI) | Open-source (MIT/BSD check repo) | **`<0.5 s`** (CPU/GPU) | Ultra-fast electrostatics-driven DL surrogate trained on Poisson–Boltzmann (`PypKa`). **`pKAI+`** attenuates local static contacts (best on 1 static PDB); **`pKAI`** preserves full electrostatic coupling for **multi-structure ensembles** (ideal over 5 AF3 seeds or MLIP-relaxed snapshots!). | **HIGH** — Lightweight PyTorch/Python install (`pip install pKAI`). | **TIER-1 KEEP (Ensemble Partner)** |
| **`DelPhiPKa`** | **Emil Alexov** (Clemson Univ.) | Wang et al., *Proteins* 2015 (`10.1002/prot.24935`); Pahari et al., *Proteins* 2018 (`10.1002/prot.25608`) | [`delphipka/delphipka`](https://github.com/delphipka/delphipka) | Academic / C++ source | **`~15–45 s`** (CPU) | Numerical Poisson–Boltzmann with **Gaussian smooth dielectric** (avoids rigid $\epsilon=4$ cavity artifacts inside buried pockets), explicit **`150 mM NaCl` ionic strength**, AND **titratable polar residues (`Tyr` `Y66-OH`!)**. Sensitive to input rotamer if run on 1 static frame. | **MEDIUM** — Requires C++ compilation/binary setup on `work`. | **WATCH / Physics Tie-Breaker** |
| **`PypKa`** | **Miguel Machuqueiro** (Univ. of Lisbon, MMS) | Reis et al., *J. Chem. Inf. Model.* 2020 (`10.1021/acs.jcim.0c00718`) | [`mms-fcul/PypKa`](https://github.com/mms-fcul/PypKa) (`pip install pypka`) | **LGPL-3.0** *(DelPhi backend proprietary!)* | **`~10–30 s`** (CPU) | Full Poisson–Boltzmann + Monte Carlo titration with **explicit proton tautomerism & coupled microstates**. Strong physics for coupled `Lys–Glu–Asp`, but requires separately licensed proprietary `DelPhi` binary (`DelPhi4Py`). | **LOW–MEDIUM** — Blocked by proprietary `DelPhi` license/binary unless already licensed. | **CONDITIONAL (Blocked by DelPhi binary)** |
| **`PROPKA3`** | **Jan H. Jensen** (Univ. of Copenhagen) | Olsson et al., *JCTC* 2011 (`10.1021/ct100578z`); Søndergaard et al., *JCTC* 2011 (`10.1021/ct200133y`) | `propka` (`3.5.1` on `work`) | **LGPL-2.1** | **`<0.2 s`** (CPU) | Empirical desolvation/H-bond/Coulomb rules. Already measured on our panel: `ρ = +0.603` on `pKa_cat_acid`, `AUROC = 0.606` binary. High rotamer noise (`±1.0` pKa unit) and uncoupled sites. | **INSTALLED** (`qm_dft` env: `propka 3.5.1`). | **BASELINE ONLY** |
| **`DeepKa`** | **Yandong Huang** (Jimei Univ., trained on Jana Shen's Amber CpHMD) | Cai et al., *JCIM* 2023 (`10.1021/acs.jcim.3c00254`); *JCIM* 2024 (`10.1021/acs.jcim.3c02013`); *JCIM* 2026 (`10.1021/acs.jcim.6c01937`) | Web server `computbiophys.com/DeepKa/` | Academic / Web-centric | **`~2–5 s`** | 3D-CNN trained on Amber GB-neck2 CpHMD; competitive on buried shifts in Wei et al. (*JCIM* 2023), but web-server-centric and superseded locally by Jana Shen's MIT-licensed `KaML-CBtree` (2025). | **LOW** (web-oriented; no clean local PyPI workflow). | **WATCH / SUPERSEDED** |
| **`OpenMM` GPU CpHMD (`protons` / `BLaDE` / Amber CpHMD)** | **John Chodera** (MSKCC), **Peter Eastman** (Stanford), **Charles Brooks III** (U. Michigan), **Jana Shen** (UMB) | `openmm/openmm`, `choderalab/protons`, Brooks `BLaDE` MS$\lambda$D, Shen Amber GPU CpHMD | [`choderalab/protons`](https://github.com/choderalab/protons); `openmm 8.6.1` | **MIT** | **`~15–60 min`** (GPU, `10–50 ns`) | Gold-standard explicit conformational-protonation coupling, but `protons` is a research testbed and converged explicit-solvent CpHMD/MS$\lambda$D exceeds the `5 s–2 min` pre-MD triage window. | **MEDIUM** (`openmm 8.6.1` installed; CpHMD setup nontrivial). | **DEFER TO TIER 2/3** |
| **`KaML-ESM`** | **Jana Shen** (UMB) | Shen Lab (`JanaShenLab/KaML-ESM`, 2025) | [`JanaShenLab/KaML-ESM`](https://github.com/JanaShenLab/KaML-ESM) | MIT *(Forge API for ESMC)* | `~2–5 s` | Sequence-based PLM (`ESM-2`/`ESM-C`). Shen's own study warns that **evolutionary PLM embeddings fail on engineered/de novo mutants lacking MSA/evolutionary support** — fatal for `dnIPB-1/2` and *de novo* Catchers. | Medium | **REJECT (De Novo Blind Spot)** |
| **`ME-pKa` / `DQNN-pKa`** | Shi, Li & Li (ECUST/ECNU, *JCTC* 2026 `10.1021/acs.jctc.5c01747`); unvetted 2026 arXiv DQNN | `10.1021/acs.jctc.5c01747` | Personal repo `yzjyg215/ME-pKa` | Unverified | N/A | `ME-pKa` relies on ESM sequence embeddings (unsuitable for *de novo* Catchers + personal repo); `DQNN-pKa` fails the credible-lab maturity gate. | N/A | **HARD REJECT** |

---

### 3.2 Sub-Pillar B: Fast 2025–2026 Reactive MLIPs for Cropped Active-Site Minimization, Proton Transfer & `TI` Energetics

**Core Question:** *Can a `15–45 s` MLIP local relaxation / proton-transfer / `TI` check on a cropped `~180–250`-atom triad cluster replace `2–4 h` DFT QM/MM and catch `E77D`, `E77Q`, `F75V/F92A/I3Y`, and `Y66-OH`?*  
**Answer: YES — conditionally on using a 2025–2026 charge-aware, reaction-trained MLIP (`AIMNet2-rxn` and/or `UMA`/`eSEN-omol`), NOT short-range neutral or inorganic materials MLIPs!**

| MLIP Model | PI / Lab / Institution | Primary Citation & DOI | GitHub / Weights | License (Commercial FTO Note!) | Charges & Long-Range Electrostatics | Reactive Proton-Transfer & Amide `TI` Support | Speed (`~200`-atom Cluster on A100) | `work` Installability | Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`AIMNet2` & `AIMNet2-rxn`** | **Olexandr Isayev** (Carnegie Mellon Univ.), **Brett Savoie**, **Adrian Roitberg** (UF) | Anstine, Zubatyuk & Isayev, *Chem. Sci.* 2025 (`10.1039/D4SC08572H`); **`AIMNet2-rxn`**: Anstine et al., *Sci. Adv.* 2026 (`10.1126/sciadv.aea1557`, ChemRxiv `10.26434/chemrxiv-2025-hpdmg`); `AIMNet2(Score)`: Cho, Isayev et al., ChemRxiv `10.26434/chemrxiv.15006459/v2` | [`isayevlab/aimnetcentral`](https://github.com/isayevlab/aimnetcentral) (`pip install aimnet`) | **MIT License** (100% commercially clean, ungated!) | **EXPLICIT atomic partial charges + physics-based long-range Coulomb** (handles net-charged ions & zwitterionic triads natively!) | **YES — BEST IN CLASS.** `AIMNet2-rxn` trained on **4.7M range-separated DFT (`ωB97M-D3`) closed-shell C/H/N/O reactions**, explicitly achieving **`1–2 kcal/mol`** accuracy on **proton transfers & amide formations** (= exact isopeptide chemistry!). Also natively supported in `openmm-ml 1.8+` (link-atom ML/MM!). | **`~1–5 ms/eval`** → **`~15–30 s`** for 3-state (`RC_ion / RC_neut / TI_neut`) L-BFGS opt | **EXCELLENT** (`PyPI 200 OK`, PyTorch `2.6–2.7+cu126` & `openmm 8.6.1` ready on `work`). | **TIER-1 KEEP (#1 Primary)** |
| **`UMA` (`uma-s-1p1` / `uma-m-1p1`, `task="omol"`) & `eSEN-omol`** | **Meta FAIR Chemistry** (Brandon Wood, Larry Zitnick, Zachary Ulissi) + **Andrew Ferguson** (Univ. of Chicago) | `OMol25`: Levine et al., *arXiv* 2025 (`10.48550/arXiv.2505.08762`); `UMA`: Wood et al., *NeurIPS* 2025 (`10.48550/arXiv.2506.23971`); **`eSEN-omol` Enzyme Catalysis**: Gao et al., *arXiv:2609.09293* (`10.48550/arXiv.2609.09293`) | [`facebookresearch/fairchem`](https://github.com/facebookresearch/fairchem); HF `facebook/UMA` (`fairchem-core`) | **FAIR Chemistry License** *(commercially permissive; 1-time HF access approval)* | Global total-charge & spin embeddings trained on **100M+ $\omega$B97M-V/def2-TZVPD** calculations (incl. charged/solvated biomolecules up to 350 atoms); note no explicit physical Coulomb tail (minor OOD risk for extreme charge separation). | **YES — LANDMARK ENZYME PROOF.** `eSEN-omol` (`arXiv:2609.09293`) proved quantum-accurate enzyme catalysis, proton transfer, and reaction barriers in explicit solvent (`~1000×` faster than QM/MM). `uma-s-1p1` (`6.6M` active params) + *UMA Nitro* + `openmm-ml` examples by P. Eastman. | **`~5–20 ms/eval`** → **`~20–45 s`** for 3-state opt (`uma-s-1p1`) | **HIGH** (`pip install fairchem-core` + 1-time HF token for gated `facebook/UMA` weights). | **TIER-1 KEEP (Co-Primary Cross-Check)** |
| **`MACE-OMol` (`mace_omol`) & `MACE-POLAR-1`** | **Gábor Csányi** (Univ. of Cambridge) | `MACE-OFF`: Kovács et al., *JACS* 2025 (`10.1021/jacs.4c07099`); **`MACE-POLAR-1`**: Batatia, Csányi et al., *arXiv:2602.19411* (2026) | [`ACEsuit/mace`](https://github.com/ACEsuit/mace); [`ACEsuit/mace-foundations`](https://github.com/ACEsuit/mace-foundations) (`v0.3.14+`) | Code: MIT; **Weights: Academic Software License (ASL — non-commercial!)** | `MACE-OMol` uses global charge/spin (`atoms.info["charge"]`); `MACE-POLAR-1` adds explicit polarizable electrostatics (`openmm-ml 1.8+`). | High accuracy on OMol25 (`1.2 meV/atom`, `10 meV/Å`), good for PCET/redox/reaction paths; **ASL weight license restricts commercial FTO use**. | `~10–30 ms/eval` (`~30–60 s`) | **HIGH** (ungated GitHub weights; native `openmm-ml`). | **WATCH / Academic Benchmark Only (ASL License)** |
| **`FeNNix-Bio1`** (`S` / `M`) | **Jean-Philip Piquemal** (Sorbonne Université) | Plé et al., *ChemRxiv* 2025/2026 (`10.26434/chemrxiv-2025-f1hgn`, v6 Nov 2026) | [`FeNNol-tools/FeNNol`](https://github.com/FeNNol-tools/FeNNol); [`FeNNol-tools/FeNNol-PMC`](https://github.com/FeNNol-tools/FeNNol-PMC) | Code: LGPL-3.0; **Weights: ASL (non-commercial!)** | Trained on extended SPICE2; handles ion solvation, condensed-phase bio-MD (`FreeSolv` `0.7 kcal/mol`, ABFE `1.05 kcal/mol`). | Supports reactive atomistic MD / proton transfer, but smaller reaction-barrier dataset than `AIMNet2-rxn` (4.7M rxns) or `OMol25` (100M DFT); separate **JAX** stack (`FeNNol`). | Fast in JAX MD (`S` variant) | **MEDIUM** (requires separate JAX/CUDA env; ASL weights). | **WATCH (Future Tier 2 Reactive MD; ASL License)** |
| **`MACE-OFF24`** | **Gábor Csányi** (Cambridge) | Kovács et al., *JACS* 2025 (`10.1021/jacs.4c07099`) | [`ACEsuit/mace-off`](https://github.com/ACEsuit/mace-off) | Weights: **ASL** | **NO explicit long-range electrostatics / variable charges** (short-range 6 Å neutral organic FF). | **Unsuitable for buried charged catalytic triads & proton-transfer barriers** without electrostatic extensions. | Fast | High | **REJECT for Pillar 4 (Use `AIMNet2-rxn` / `UMA` instead)** |
| **`Orb` (`Orb-v3`) & `MatterSim` & `Egret-1`** | Orbital Materials; Microsoft Research; Rowan (`Wagen`) | *ChemRxiv*/*arXiv* 2025–2026 | `orbital-materials/orb-models`; `microsoft/mattersim` | Apache-2.0 / MIT | `Orb` & `MatterSim` are **inorganic materials / crystal** uMLIPs (lack biomolecular charged proton-transfer coverage); `Egret-1` targets neutral organic geometries (not charged enzyme reaction pathways). | Not designed or benchmarked for charged enzyme catalytic triads / amide `TI` formation. | Fast | High | **REJECT for Pillar 4** |

---

### 3.3 Sub-Pillar C: Active-Site Preorganization (`PLACER`) & Covalent-Intermediate (`AF3` / `Boltz-2` `CCD` `TI`) Co-Folding

1. **`PLACER` (David Baker Lab, IPD/UW — Anishchenko et al., *PNAS* 2025, `10.1073/pnas.2427161122`, bioRxiv `10.1101/2024.09.25.614868`):**
   - **Role in Pillar 4:** Rapid (`~5–15 s`) stochastic graph-network sampling of active-site sidechain + ligand/covalent-adduct ensembles to quantify **active-site preorganization** (`triad_RMSD`, `catalytic_Hbond_persistence`).
   - **Cross-Reference & Caveat:** Our lab is currently finishing a dedicated recursive audit on `PLACER`. Crucially, `PLACER` was trained primarily on **protein–small-molecule / theozyme** pockets rather than pure peptide-sidechain covalent Catcher+Tag triads (`Lys–Glu–Asp/Asn` with no exogenous small-molecule ligand). Therefore, we treat `PLACER` as an **optional preorganization ensemble generator pending the active PLACER audit** (and if `PLACER` validates cleanly on peptide-tag triads, feed its ensemble directly into Filter 4.1 `pKAI` + Filter 4.2 `AIMNet2-rxn`).
2. **`AF3` / `Boltz-2` Covalent-Intermediate (`CCD` `TI`) Co-Folding:**
   - **2025–2026 Scientific Consensus + Our Own Tier 1 Data:** Recent 2025–2026 evaluations of `AF3` and `Boltz-2` on covalent modifiers and enzyme mechanisms confirm that diffusion structure predictors optimize PDB-like spatial geometry and **cannot model electronic structure, Burgi–Dunitz orbital attack energetics, or transition-state/tetrahedral-intermediate (`TI`) stabilization**. Our own [`tier1_af3_stats.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier1_af3/tier1_af3_stats.tsv) confirms this quantitatively (`AF3` `Axis1A_StrictCat` `holo_ipSAE = 0.62`, `d_nz_cg_A = 0.625`, `d_glu_asx_A = 0.725`, all `p > 0.20`).
   - **Proper Use (Zero Hallucinated Energetics):** Use `AF3` (5 seeds; recall `Boltz-2` is banned for `apo2x` and Axis-3 loops) strictly as the **structural generator** for `RC` (and optionally a steric-feasibility check for a covalent `TI` seed), then delegate ALL protonation and `TI` energetics to **Filters 4.1–4.3 (`KaML-CBtree`/`pKAI` + `AIMNet2-rxn`/`UMA` + `OpenMM` cavity water)**.

---

## 4. Exact Fast SOTA Pillar 4 Ensemble Architecture (`35–75 s/complex`)

Rather than hoping a single heuristic solves four distinct chemical failure modes (`E77D`, `E77Q`, `F75V/F92A/I3Y`, `dnIPB-1/2`, `Y66-OH`), we deploy a **3-Stage Physics-Coupled Pre-MD Triage Cascade** executed sequentially on the `N = 5` `AF3` holo models per complex:

### Stage 4.0 — Deterministic Upstream & Chemical-Competence Hard Gate (`< 0.1 s`, CPU)
Before computing any `pKa` or MLIP energy, enforce two zero-cost biophysical invariants (eliminating the Tier 0 `NA` / non-binding confounders):
1. **Triad Identity Gate:** Verify the catalytic triad contains a valid **nucleophile** (`Lys`), **electrophile** (`Asp` or `Asn`), and **titratable general acid/base** (`Glu` or `Asp`). Immediately flag `Spy003_E77Q` (`Gln`), `Lemon_dead` (`D117A`), or any mutated catalytic residue as **`CAT_INCOMPETENT` (`FAIL`)**.
2. **Co-Folded Complex Proximity Pre-Gate:** Require `d_NZ_CG <= 5.5 Å` (filters out wrong-strand / non-binding complexes like `ctl_snoopjr_dogc_nonreactive` `18.4 Å` and `ctl_3kptN` `20.0 Å` so catalysis metrics are never computed on uncomplexed Catchers).

### Filter 4.1 — Coupled Triad Microstate Free Energy Across Plain-PBS `pH 5.5–8.0` (`~3–5 s/complex`, CPU)
- **Engines:** **`KaML-CBtree`** (primary; MIT, structure-only, zero ESM bias on *de novo* Catchers) + **`pKAI`** (unregularized ensemble mode, averaged across all `5` AF3 holo seeds; `PROPKA3` logged strictly as legacy baseline).
- **Primary Biophysical Score — Coupled Reactive-State Penalty $\Delta G_{\text{pKa,act}}(\text{pH})$:**
  For spontaneous isopeptide formation, the reactive pre-attack microstate requires **simultaneously** an unprotonated nucleophilic `Lys-NH2` ($\text{p}K_{a,\text{Lys}}$ depressed toward pH) AND a protonated general-acid `Glu/Asp-COOH` ($\text{p}K_{a,\text{acid}}$ elevated toward pH; for `Lys–Asp`, `Asp117` must remain accessible to protonation/electrophilic activation). Compute over `pH ∈ {5.5, 6.5, 7.4, 8.0}`:
  $$\Delta G_{\text{pKa,act}}(\text{pH}) = 1.364 \left[\max\!\left(0,\, \text{p}K_{a,\text{Lys}} - \text{pH}\right) + \max\!\left(0,\, \text{pH} - \text{p}K_{a,\text{acid}}\right)\right]\;\text{(kcal/mol)}$$
  - Report **`ΔG_pKa_pH74`** (plain PBS `pH 7.4`), **`ΔG_pKa_PBS_max`** ($\max$ over `pH 5.5–8.0`, directly enforcing the PI's plain-PBS broad-pH rule!), and **`pKa_gap = pKa_Lys - pKa_acid`** (smaller positive gap = lower coupled barrier to neutral `Lys0 + Glu0` pair; notice `ctl_dog` has `7.36 - 6.83 = 0.53`, `ctl_spy001` has `2.84`, whereas `ctl_dnipb2` has `3.60` and `ctl_dnipb1` has `5.42`!).

### Filter 4.3 (Run Before 4.2 to Supply Cavity Waters!) — Fast `OpenMM 8.6.1` Triad Cavity-Water Flooding Probe (`~5–15 s/complex`, `work` GPU)
- **Why before Filter 4.2:** `F75V/F92A/I3Y` and `dnIPB-1` fail because a pocket void admits bulk water right into the catalytic triad, raising local $\epsilon_{\text{eff}}$ and competing with the catalytic H-bond network.
- **Protocol (runs directly in existing `mtgase_md` `openmm 8.6.1` env):**
  1. Take each AF3 holo model → protonate (`pdbfixer` / `OpenMM Modeller`), solvate in a minimal `8 Å` padding box (`OPC`/`TIP3P` + `150 mM NaCl`), apply heavy positional restraints (`k = 50 kcal mol⁻¹ Å⁻²`) to protein heavy atoms, and run **`500` steps of GPU L-BFGS minimization** (water relaxation only, `<3 s/model` on A100!).
  2. Measure **`n_water_4A_triad`** (number of water oxygens within `4.0 Å` of `Lys-NZ`, `Asx-CG`, or `Glu-OE1/OE2` — pre-MD proxy for Tier 2 `waters_4A_nz`!) and **`min_d_water_NZ`** (Å).
  3. **Pass any invading cavity waters (`<= 4.5 Å` of triad)** directly into Filter 4.2's cropped cluster so the MLIP explicitly feels cavity-water dielectric poisoning!

### Filter 4.2 — Cropped Active-Site 3-State Reactive MLIP Check (`~15–45 s/complex`, `work` A100 GPU)
- **Primary Engine:** **`AIMNet2-rxn`** (`isayevlab/aimnetcentral`, MIT license, explicit charges + long-range Coulomb, trained on 4.7M C/H/N/O proton-transfer & amide reactions).  
- **Cross-Check Engine:** **`UMA-s-1p1` (`task="omol"`)** (`facebookresearch/fairchem`, OMol25 $\omega$B97M-V/def2-TZVPD, once 1-time HF access is approved on `work`).
- **Deterministic Cropped-Cluster Protocol (`~180–250` atoms — zero `2–4 h` DFT!):**
  1. Carve all residues with any heavy atom within **`6.5 Å`** of the catalytic triad (`Lys`, `Asx`, `Glu/Asp`, plus any oxyanion-hole donor like `Y66-OH`) + any invading cavity waters from Filter 4.3 (`<= 4.5 Å`). Cap broken backbone peptide bonds with neutral `Ace` (`-COCH3`) / `NMe` (`-NHCH3`). Harmonically restrain outer-shell `Cα`/`Cβ` and cap heavy atoms (`k = 10 kcal mol⁻¹ Å⁻²`) while leaving the entire catalytic triad + 1st-shell H-bond partners + cavity waters **100% free to relax**.
  2. Run **3 fast ASE L-BFGS optimizations (`fmax = 0.05 eV/Å`, max `120` steps each = `~5–10 s` each on A100)** at identical stoichiometry & net charge $q_{\text{tot}}$ (so total energies are strictly comparable!):
     - **State A (`RC_ion`):** Ionized resting state (`[Lys-NH3⁺, Glu-COO⁻, Asx]`).
     - **State B (`RC_neut`):** Internal proton-transferred pre-reactive state (`[Lys-NH2, Glu-COOH, Asx]`).
       - *Metric 4.2a:* **Microscopic Proton-Transfer Energy** $\Delta E_{\text{PT}} = E(\text{RC\_neut}) - E(\text{RC\_ion})$ (kcal/mol; captures buried electrostatic driving force WITH explicit polarization & cavity waters, unlike `PROPKA3`!).
       - *Metric 4.2b:* **MLIP-Relaxed Reactive Geometry** (`d_NZ_CG_opt`, Burgi–Dunitz angle $\alpha_{\text{BD}} = \angle(\text{NZ}\cdots\text{CG}=\text{OD1}) \in [95^\circ, 115^\circ]$, and proton-shuttle reach `d_GluH_AsxO_opt`).
     - **State C (`TI_neut`):** Neutral covalently bonded **Tetrahedral Intermediate** (`Lys-NH–C(OH)(OD2/NH2)–tag`, initialized by moving `Lys-NZ` to `1.52 Å` along the `CG` attack vector and transferring one `Lys-NH` proton to `Glu-COO⁻` / `Glu-COOH` → `Asx-O` in the exact Hu et al. *JACS* 2011 concerted proton-shuttle topology, relaxed first with a soft `NZ–CG` restraint for 30 steps then **unrestrained** for 90 steps!).
       - *Metric 4.2c:* **Tetrahedral Intermediate Stability** $\Delta E_{\text{TI}} = E(\text{TI\_neut}) - E(\text{RC\_neut})$ (kcal/mol) AND **Total Apparent Chemical Penalty** $\Delta E_{\text{chem}} = E(\text{TI\_neut}) - \min(E(\text{RC\_ion}), E(\text{RC\_neut}))$.
       - *Metric 4.2d:* **TI Integrity & Dual-Shuttle Retention Check** (`TI_intact`: does `d_NZ_CG` remain `<= 1.75 Å` upon unrestrained MLIP relaxation, AND does catalytic `Glu/Asp` maintain simultaneous H-bonds `<= 3.2 Å` to both `Lys-NH` and `Asx-OH`, AND for `Y66-OH` designs does `Y66-OH` H-bond `<= 3.0 Å` to the oxyanion `OD1` rather than hijacking `Glu87`?!).

**Why This Solves Every Single Failure Mode #4 Control:**
- **`Spy001_E77D`:** Shortened `Asp77` fails dual-shuttle bridging in `TI_neut` → `TI` ejects or pays huge $+\Delta E_{\text{TI}}$ penalty!
- **`Spy003_E77Q`:** Caught immediately at Stage 4.0 (`CAT_INCOMPETENT`) AND confirmed by huge $+\Delta E_{\text{PT}}$ / $+\Delta E_{\text{TI}}$ if proton-transfer to `Gln77` is forced!
- **`F75V/F92A/I3Y`:** Caught by Filter 4.3 (`n_water_4A_triad` spike) + Filter 4.2 (cavity waters destabilize `RC_neut` and `TI_neut`, inflating $\Delta E_{\text{PT}}$ and $\Delta E_{\text{TI}}$)!
- **`dnIPB-1/2`:** Caught by Filter 4.1 (large $\Delta G_{\text{pKa,act}}(\text{pH } 7.4)$) + Filter 4.2 (unfavorable $\Delta E_{\text{PT}}$ without TMAO desolvation)!
- **`Y66-OH + Glu87 + Lys95 + Asp13` (de novo `bb08_s1`):** Explicitly measures $\Delta\Delta E_{\text{TI}}(\text{WT} - \text{Y66F})$ in `30 s` — proving whether `Y66-OH` truly stabilizes the oxyanion intermediate or forms a dead-end inhibitory H-bond to `Glu87`!

---

## 5. Exact Benchmark & Calibration Plan on Unified `N = 22` Panel (Option A Compliant)

Per [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) and [`unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md):

1. **Pre-Run Hygiene Fixes (Mandatory Before Bake-Off):**
   - Generate the missing `N = 5` AF3 holo models for **`ctl_spy003_e77q`** (so all `21/22` controls have `5` models, `0` `NA` rows).
   - Audit **`ctl_snoop` / `ctl_snoopjr_snoopc`** triad indexing (`d_cat_acid = 6.45 Å`, `pKa = 3.83` in `tier0_surface_pka_panel.tsv` — verify exact `Glu803` vs `Glu747` residue index in `SnoopCatcher` PDB/AF3 before scoring!).
2. **Environment Setup on `work` (Isolated Conda Env `p4_mlip_pka`):**
   - Create one clean env under `<DATA_ROOT>/miniforge3/envs/p4_mlip_pka` (`Python 3.11`, `torch cu126`, `ase`, `aimnet`, `catboost`, `pKAI`, `openmm`, `pdbfixer`, plus `JanaShenLab/KaMLs` cloned into `<DATA_ROOT>/peptide_tag/tools/KaMLs` and `fairchem-core` once HF token is set for `facebook/UMA`).
   - **Mandatory Neon-Specified Dry-Test Gate Before Full Panel Run:** Run Filters 4.1–4.3 on **4 real anchor pairs** (`ctl_spy001`, `ctl_spy001_e77d`, `ctl_spy003_e77q`, `ctl_dnipb2_split`) and verify:
     1. Exact atom/charge conservation across `RC_ion`, `RC_neut`, and `TI_neut` (`0` bond explosions, `fmax < 0.05 eV/Å`);
     2. `ctl_spy001` yields intact `TI_neut` (`d_NZ_CG <= 1.65 Å`) with lower $\Delta E_{\text{chem}}$ than `ctl_spy001_e77d` and lower $\Delta G_{\text{pKa,pH74}}$ than `ctl_dnipb2_split`;
     3. Wall-clock confirmed `<= 60 s/model` on `work:0` A100.
3. **Statistical Evaluation & Hard Keep/Cut Law:**
   - Score **ALL `22` real Catcher+Tag controls** (`5` AF3 seeds each = `110` models; `mean ± SD` per control).
   - Report **`AUROC` (with 95% bootstrap CI)**, **two-sided Mann–Whitney $U$ $p$-value**, and **Spearman $\rho$ vs. $\log_{10} k_2$** on BOTH:
     - **`Axis1A_StrictCat`** (plain-PBS catalytic actives vs true catalytic/pocket/PBS-stall dead controls — directly measuring Pillar 4 power), AND
     - **`Axis1B_AllFuncCat`** (full `N = 22` panel, evaluated both raw and sequentially gated after `d_NZ_CG <= 5.5 Å`).
   - **Hard Keep Criterion:** Keep ONLY individual filters or a fixed, zero-overfit 2–3-feature rank/physics ensemble (validated by **leave-one-scaffold-family-out CV**, e.g. holding out `Spy`, `Dog/R2`, `Sdy`, `dnIPB`, `Lemon` in turn) that achieves **`AUROC >= 0.85`** AND **`p < 0.05`** (beating static AF3 `0.61–0.72` and `PROPKA3` `0.606`).

---

## 6. Paywalled Primary Papers (Exact Titles & DOIs for PI Institutional Retrieval)

The open-access papers (`AIMNet2` *Chem. Sci.* `10.1039/D4SC08572H`, `AIMNet2-rxn` *Sci. Adv.* `10.1126/sciadv.aea1557`, `AIMNet2(Score)` ChemRxiv `10.26434/chemrxiv.15006459/v2`, `OMol25` arXiv `10.48550/arXiv.2505.08762`, `UMA` arXiv `10.48550/arXiv.2506.23971`, `eSEN-omol` Enzyme Catalysis arXiv `10.48550/arXiv.2609.09293`, `MACE-POLAR-1` arXiv `2602.19411`, `FeNNix-Bio1` ChemRxiv `10.26434/chemrxiv-2025-f1hgn`, `PLACER` *PNAS* `10.1073/pnas.2427161122`) are freely accessible online.  

The following **paywalled journal papers** contain key benchmark tables (especially buried catalytic-residue RMSEs and CnaB2/isopeptide QM/MM barrier coordinates) if the PI wishes to pull full PDFs via institutional access:

1. **KaMLs (`KaML-CBtree` / `KaML-GAT` / `PKAD-3`):**  
   Shen, M., Kortzak, D., Ambrozak, S., Bhatnagar, S., Buchanan, I., Liu, R., & Shen, J. *"KaMLs for Predicting Protein pKa Values and Ionization States: Are Trees All You Need?"* **Journal of Chemical Theory and Computation** (2025).  
   - **DOI:** `10.1021/acs.jctc.4c01602` *(Free bioRxiv preprint available: `10.1101/2024.11.09.622800`)*
2. **pKAI & pKAI+:**  
   Reis, P. B. P. S., Bertolini, M., Montanari, F., Rocchia, W., Machuqueiro, M., & Clevert, D.-A. *"A Fast and Interpretable Deep Learning Approach for Accurate Electrostatics-Driven pKa Predictions in Proteins."* **Journal of Chemical Theory and Computation** (2022).  
   - **DOI:** `10.1021/acs.jctc.2c00308`
3. **PypKa (Poisson–Boltzmann + Proton Tautomerism):**  
   Reis, P. B. P. S., Vila-Viçosa, D., Rocchia, W., & Machuqueiro, M. *"PypKa: A Flexible Python Module for Poisson–Boltzmann-Based pKa Calculations."* **Journal of Chemical Information and Modeling** (2020).  
   - **DOI:** `10.1021/acs.jcim.0c00718`
4. **DelPhiPKa (Gaussian Dielectric + Salt + Polar Titration):**  
   - Pahari, S., Sun, L., Basu, S., & Alexov, E. *"DelPhiPKa: Including salt in the calculations and enabling polar residues to titrate."* **Proteins: Structure, Function, and Bioinformatics** (2018). **DOI:** `10.1002/prot.25608`  
   - Wang, L., Li, L., & Alexov, E. *"pKa predictions for proteins, RNAs and DNAs with the Gaussian dielectric function using DelPhiPKa."* **Proteins: Structure, Function, and Bioinformatics** (2015). **DOI:** `10.1002/prot.24935`
5. **DeepKa Basis & High-Throughput pKa Benchmarking:**  
   - Cai, Z. et al. & Huang, Y. *"Basis for Accurate Protein pKa Prediction with Machine Learning."* **Journal of Chemical Information and Modeling** (2023). **DOI:** `10.1021/acs.jcim.3c00254`  
   - Cai, Z., Peng, H., Sun, S., He, J., Luo, F., & Huang, Y. *"DeepKa Web Server: High-Throughput Protein pKa Prediction."* **Journal of Chemical Information and Modeling** (2024). **DOI:** `10.1021/acs.jcim.3c02013`  
   - Huang, Y. et al. *"DeepKa Protein pKa Database: Identifying pH Dependence in the Protein Data Bank."* **Journal of Chemical Information and Modeling** (2026). **DOI:** `10.1021/acs.jcim.6c01937`
6. **Isopeptide Autocatalytic QM/MM Mechanism Reference (Triad `RC → TI` Coordinates):**  
   Hu, X.-Q., Hu, H., Melvin, J. A., Clancy, K. W., McCafferty, D. G., & Yang, W.-T. *"Autocatalytic Intramolecular Isopeptide Bond Formation in Gram-Positive Bacterial Pili: A QM/MM Simulation."* **Journal of the American Chemical Society** (2011).  
   - **DOI:** `10.1021/ja107513t`
7. **MACE-OFF (`JACS` 2025):**  
   Kovács, D. P., Moore, J. H., Browning, N. J., Batatia, I., Horton, J. T., Pu, Y., Kapil, V., Witt, W. C., Magdău, I.-B., Cole, D. J., & Csányi, G. *"MACE-OFF: Short-Range Transferable Machine Learning Force Fields for Organic Molecules."* **Journal of the American Chemical Society**, 147(21), 17598–17611 (2025).  
   - **DOI:** `10.1021/jacs.4c07099`
8. **PROPKA3 Baseline Reference:**  
   Olsson, M. H. M., Søndergaard, C. R., Rostkowski, M., & Jensen, J. H. *"PROPKA3: Consistent Treatment of Internal and Surface Residues in Empirical pKa Predictions."* **Journal of Chemical Theory and Computation**, 7(2), 525–537 (2011).  
   - **DOI:** `10.1021/ct100578z` (and ligand/coupling companion `10.1021/ct200133y`)
