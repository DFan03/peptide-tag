# Adversarial Verification Audit — Section 1 (`sec01_intro_and_circular_validation.txt`)

**Auditor:** `dr-sec-1` (`gemini-4-neon-high`)  
**Date:** `2026-12-17`  
**Scope:** Executive Intro (lines 1–5) & Section 1 — Circular Validation, Single-Oracle AF3, Directional `ipSAE` Ambiguity, Goodhart's Law, `SolubleMPNN`/`ThermoMPNN-D` Coupling & `K+E` Toxicity, and MSA-Regime Asymmetry (lines 7–27).  
**Evidence Sources Checked:** Codebase on `<CONTROL_HOST>` (`scripts/r2_calibration/run_af3_controls_r2.py`, `scripts/xval_optionA/{score_xval_tier1,run_tier2_md}.py`, `scripts/r1_final_sprints/{score_sprint1_stage1,score_v21_pipeline,build_wave7_af3_manifest,build_w8_unmined_af3_manifest,run_track3b_wave7_rfd4,run_sprint1_stage0_cpu,build_sprint2_t5r8}.py`), raw AF3 `confidences.json` / `summary_confidences.json` / `assembled_jsons`, raw `stage1_chai1/preds` on `work`, `ThermoMPNN-D/thermompnn/model/v2_model.py`, `xval_panel_n23.json`, `audit_dossier_for_deep_research.md`, and web verification of 2025–2026 literature (`[3, 6, 8, 9, 10, 11, 12, 14, 15, 18, 19, 20, 21, 22]`).

---

## Summary Scorecard

| # | Claim / Critique (Section 1 & Intro) | Verdict | Key Finding (Disk/Code/Lit Proof) |
| :-: | :--- | :--- | :--- |
| **0A** | `N = 23` collapses to 3 CnaB2 positive clusters & 0 non-Spy `Lys–Asp` positives; in-sample `AUROC=0.9917`/`LOSO=22/23` overstated | **CONFIRMED — ACTION REQUIRED** | Verified in `xval_panel_n23.json` (5/6 `GOOD` are Spy variants; 0 non-Spy `Lys–Asp` positives; detailed bootstrap audited in Sec 3). |
| **0B** | Track 2 Rosetta packing wall (`ia_packstat >= 0.675`, `sc >= 0.755`) & `91.7–98.4%` de novo catalysis attrition (`[6]`) | **PARTIALLY TRUE / NUANCED** | Packing wall is real (Sec 2), but `[6]` (Lauko et al., `PMC12288761`) hit `98.4%` failure only in R1 AF2-only multi-turnover; single-turnover covalent probe labeling jumped to `17%` (R2) and `84%` (`38/45`) with two-state preorganization filtering. |
| **0C** | Hold all Track 2 leads (`DN-LIN-98A/106B/104C`) while advancing `DN-HP-106A` (`res3`) closest to wet lab | **PARTIALLY TRUE / NUANCED** (Outdated snapshot) | Today's post-dossier MD flipped the relative ranking: `DN-LIN-106B` already failed `0/2` TI-MD (caught by us); `DN-LIN-98A` swept `3/3` TI-MD + `apo_310K` PASS; meanwhile `DN-HP-106A` (`res3`) failed post-patch `rep1` (`4.50 Å`), collapsed shut in `50 ns` apo MD (`p_open=0.0`), and **failed Chai-1 (`ipTM=0.242`)**. |
| **1.1** | Single-Oracle AF3 hallucination propagation after dropping Chai-1 (`[8, 9, 10]`) | **CONFIRMED — ACTION REQUIRED** (Worse than auditor knew!) | `Wave-7/8` & `exh_miner` are 100% AF3-only. **BOMBSHELL:** `Sprint 1` DID run Chai-1 (`37` dirs in `sprint1/stage1_chai1/preds/`), but `score_sprint1_stage1.py` silently ignored it! Scoring it reveals **Chai-1 rejects `DN-HP-106A` (`res3+T2_WT`: `ipTM=0.242`, `ipSAE_max=0.0177`, Tag shifted `16.21 Å` CA-RMSD despite `0.64 Å` Catcher RMSD!)**. |
| **1.2a** | Code uses unspecified `ipSAE_max` vs `ipSAE_min` and `d0` floor for `L < 27` (`[11]`) | **PARTIALLY TRUE / NUANCED** | `d0 = 1.0 Å` floor is ALREADY implemented (`run_af3_controls_r2.py:450`). **CONFIRMED:** every script computes `ipSAE_max = max(A->B, B->A)` (`run_af3_controls_r2.py:460`, `run_tier2_md.py:119`). |
| **1.2b** | Enforce `ipSAE_min > 0.61` from Overath `[3]` / Anthropic `[12]` on our `12–16 aa` Tags | **REFUTED / OVERSTATED BY AUDITOR** | **Mathematically impossible on `12–16 aa` peptides** (`d0=1.0 Å` requires `PAE < 0.80 Å`). Raw `work` recomputation proves `ipSAE_min > 0.61` rejects **100% (8/8) of real positive controls**: `ctl_spy003=0.2216`, `ctl_spy001=0.2869`, `ctl_snoop=0.3369`, `ctl_dog=0.3599` (leads: `0.25–0.47`). |
| **1.3** | Goodhart's Law in Spy003 motif-to-cutoff loop (`[14, 15]`) | **PARTIALLY TRUE / NUANCED** | Verbatim Spy003 triad injection into RFD4 (`run_track3b_wave7_rfd4.py:227-233`) & CnaB2-calibrated cutoffs are CONFIRMED; however `AIMNet2 ddE_PT` is soft (not a hard optimizer), no gradient hallucination occurs, and explicit-solvent TI-MD actively rejects AF3 high-scorers (`DN-LIN-106B` `ipSAE=0.910` failed `0/2` TI-MD). |
| **1.4** | `SolubleMPNN` ↔ `ThermoMPNN-D` coupling + low-T `K+E` enrichment / `Arg` depletion bacterial toxicity (`[18, 19, 20]`) | **CONFIRMED — ACTION REQUIRED** (Severe!) | `ThermoMPNN-D/v2_model.py` literally embeds via `get_protein_mpnn` (used in Sprint 1/2, absent in Track 2). `Wave-7/8` runs `SolubleMPNN` at `T=0.10`. **Direct sequence proof:** ALL 5 de novo leads have **`30.2–38.8% K+E`** (vs `13.3–15.5%` in all natural Catchers) and **4/5 have ZERO Arginines (`R=0`)**! |
| **1.5** | MSA-regime asymmetry (`21/23` controls with MSA vs `0-MSA` de novo; `[21, 22]`) | **CONFIRMED — ACTION REQUIRED** (Even worse: `23/23`!) | `xval_tier1/assembled_jsons/*holo*.json` shows **22/22** (+ `ctl_spy002` = **23/23**) ran WITH MSA — even Baker de novo `dnipb1` (`u=292`) & `dnipb2` (`u=390`)! Confirmed `ctl_3phs` (`u=2219`, `apo1x pTM=0.8654`) and `ctl_3kptN` (`u=11320`, `apo1x pTM=0.7715`). |

---

## Detailed Forensic Cross-Checks

### 0. Executive Intro Claims (Lines 3–5)

1. **Cluster Collapse on `N = 23` (`CONFIRMED — ACTION REQUIRED`, full bootstrap math deferred to Sec 3):**
   - Verified directly in `scripts/xval_optionA/xval_panel_n23.json`: of 6 `GOOD` controls, 5 (`ctl_spy001`, `ctl_spy001_dN1dC2`, `ctl_spy002`, `ctl_spy003`, `ctl_lemon`) are `Spy_CnaB2` variants and 1 is `ctl_dog` (`Lys–Asn`). Of 7 `MID` controls, 4 are `Sdy`/`Spy` homologs, 2 are `Snoop`, and 1 is `ctl_dog_r2c`. There are literally **0 independent `Lys–Asp` positive controls outside `Spy_CnaB2`/`Sdy`** and **0 non-CnaB2 positive controls** in the benchmark. Our dossier (`audit_dossier_for_deep_research.md:92`) already flagged in-sample cutoff leakage on `N = 23`; reporting cluster-collapsed (`N_clust = 8`) and LOCO metrics is mandatory before freezing v3.0 cutoffs.

2. **`91.7–98.4%` De Novo Catalysis Attrition (`[6]`) & Packing Wall (`PARTIALLY TRUE / NUANCED`):**
   - Literature check on `[6]` (Lauko et al., *Computational design of serine hydrolases*, `PMC12288761` / `PMC11384011`): The `98.4%` failure rate is REAL, but corresponds specifically to **Round 1 AF2-only filtering** for multi-turnover esterase activity (`2/129 = 1.6%` active; `3%` FP-probe labeling). When the authors added preorganization filtering (`ChemNet`/`PLACER`) in Round 2, single-turnover covalent FP-probe labeling jumped to **`17%`** (and `5.2%` catalytic turnover across 192 designs); in later two-state reaction-coordinate filtered rounds, **covalent probe labeling reached `84%` (`38/45`)**. Because our Tag–Catcher conjugation is a **single-turnover covalent bond formation** (mechanistically closer to FP-probe acylation than multi-turnover acyl-enzyme hydrolysis), citing `91.7–98.4%` without noting the `17% -> 84%` jump under multi-state preorganization filtering exaggerates expected failure rates if preorganization/MD gates are sound.
   - Track 2's `CATH 3.10.x` mismatch against `Work8` `CnaB2` Rosetta cutoffs (`ia_packstat >= 0.675`, `sc_value >= 0.755` in `scripts/r1_final_sprints/score_v21_pipeline.py:7`) is real (audited quantitatively in Sec 2).

3. **Portfolio Hold Recommendation vs Post-Dossier Reality (`PARTIALLY TRUE / NUANCED`):**
   - Deep Research operated on a pre-`2026-12-17` snapshot and recommended holding Track 2 leads while treating `DN-HP-106A` (`res3_D41S_K43E_0cys`) as closest to wet-lab readiness. Post-dossier `work` data overturns that ordering:
     - `DN-LIN-106B` (`w7_L106_H78F_S42V`) already **failed `0/2` TI-MD** on explicit water ingress (`wat4 = 0.625 / 0.475`) — our pipeline already caught it.
     - `DN-LIN-98A` (`w7_L98_310x_1_s4`) **swept `3/3` post-patch TI-MD + `apo_310K` PASS** (with an induced-fit `1–20` flap), making it our strongest catalytic de novo survivor (though still gated by orthogonal co-folding and `K+E = 38.8%` toxicity screening below).
     - `DN-HP-106A` (`res3`) and `DN-HP-106B` (`az21`) **failed** post-patch `rep1` TI-MD (`4.50 / 4.29 Å`), collapsed shut in `50 ns` apo MD (`<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage3_md/*apo_pH74_310K_50ns_summary.json`: `res3` `p_open=0.0, p_closed=0.998, mean_d_wall=7.23 Å, mean_n_HB_cross=3.46`; `az21` `p_open=0.0, p_closed=0.999, mean_d_wall=5.58 Å, mean_n_HB_cross=3.18`), AND `DN-HP-106A` was **rejected by Chai-1** (see §1.1).

---

### 1.1 Single-Oracle Hallucination Propagation (`CONFIRMED — ACTION REQUIRED` — Worse Than Auditor Knew!)

- **Literature Verification:**
  - `[9]` **ByteDance PXDesign** (`10.1101/2025.08.15.670450v2`): **VERIFIED VERBATIM.** Exact quote from preprint: *"On Cao data, the overlap between sequences retained by Protenix and AF2-IG is surprisingly small (Figure 1c). Each model captures different subsets of true positives, suggesting that their inductive biases are complementary."*
  - `[8]` **Pourbaghi, Elemento & Bradbury** (`10.64898/2026.08.07.743551`, Aug 2026 bioRxiv, *Scaffold-Constrained Generative Design Overcomes Failure Modes in Computational Protein Engineering*): **REAL PAPER**, documents AF2-Multimer false positives on DARPins and AF2-vs-AF3 cross-predictor discordance. *(Note: exact `27.6 ± 15.1 Å` / `46.9 Å` COM displacement figures were inside the full PDF and not independently verified from search snippets.)*
  - `[10]` **Fayetorbay, Timuçin & Timuçin** (`10.64898/2026.04.21.720042`, Apr 2026 bioRxiv, *Systematic Evaluation of AlphaFold2 and OpenFold3 on Protein–Peptide Complexes*): **REAL PAPER** on `N = 271` IDR/Non-IDR protein–peptide complexes showing AF2 vs OpenFold3 divergence and evaluating `ipSAE`/PAE proxies. *(Note: exact `r = 0.17–0.18` and `98%` PDF-body numbers were not directly echoed in snippet summaries, though the core discordance finding is verified.)*

- **Code & Disk Forensic Verification (BOMBSHELL FINDING):**
  - On `Track 2` (`Wave-7/8`) and `Track 3` (`exh_miner`), AF3 is indeed 100% the sole structure oracle (`0` Chai-1/Boltz-2/Protenix predictions).
  - **CRITICAL BUG MISSED BY BOTH DOSSIER AND AUDITOR:** On `Track 1` (`Sprint 1`, `bb08`), we DID run Chai-1 (`37` directories completed at `<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage1_chai1/preds/`, marker `.done_sprint1_stage1a_chai1`), **yet `scripts/r1_final_sprints/score_sprint1_stage1.py` has ZERO code reading `stage1_chai1/preds/`** (and `az21_dc3_E78Q_0cys` / `DN-HP-106B` was omitted from Chai-1 entirely).
  - Scoring the ignored `stage1_chai1/preds/res3_D41S_K43E_0cys__T2_WT__holo/seed-101/` (`DN-HP-106A`) right now exposes a **live single-oracle failure on our #1 hairpin lead**:
    - **AF3 (`0-MSA`):** `holo_ipSAE_max = 0.9052`, `ipSAE_min = 0.4635`, `d_nz_cg = 3.40 Å`.
    - **Chai-1 (`0-MSA`, 5/5 models):** `apo1x pTM = 0.8824`, `holo pTM = 0.8239` (Catcher folds cleanly — **Kabsch Catcher CA-RMSD vs AF3 = `0.64 Å`**), **YET `holo ipTM = 0.240–0.243`**, **`ipSAE_max = 0.0174–0.0181`**, **`ipSAE_min = 0.0112–0.0116`**, `mean_inter_PAE = 10.42 Å`, and **Tag CA-RMSD (after Catcher alignment) = `16.21 Å`** (`3.23 Å` COM shift — misregistered/flipped in cleft)!
    - Chai-1 is NOT globally blind on `0-MSA` `bb08`: across 30 `Sprint 1` holo dirs, `res3_D41S_K43E_T76V_0cys__T2_E8Q_Q14S_Q16K__holo` achieves `ptm = 0.854, iptm = 0.668` in Chai-1 (though at an alternative `15.30 Å` COM-shifted binding site, `21.57 Å` Tag CA-RMSD vs AF3).

- **Minimal Concrete Fix (`~1–2 GPU-h` on `work:0`/`cloud`):**
  1. Immediately score all `37` existing `Sprint 1` Chai-1 directories and run **Boltz-2 + Protenix** (3 seeds each, `0-MSA` for de novo / paired-MSA for Track 3) on all `<= 8` advancing leads + `N = 6–10` cluster-anchor controls (`ctl_spy003`, `ctl_dog`, `ctl_snoop`, `ctl_dnipb1`, `ctl_dnipb2`, `ctl_3phs`, `ctl_3kptN`).
  2. Require cross-model **Tag CA-RMSD `<= 2.5 Å`** (after Catcher alignment) and calibrated orthogonal interface confidence before ordering any de novo gene.

---

### 1.2 Directional `ipSAE` Ambiguity (`ipSAE_min` vs `ipSAE_max` & `d0` Floor)

- **Sub-Claim 1.2a — Code Formula & `d0` Floor (`PARTIALLY TRUE / NUANCED`):**
  - **`d0 = 1.0 Å` floor ALREADY IMPLEMENTED:** Confirmed in `scripts/r2_calibration/run_af3_controls_r2.py:450` (`d0 = max(1.0, 1.24 * ((n_i - 15) ** (1.0 / 3.0)) - 1.8) if n_i > 27 else 1.0`), `scripts/xval_optionA/score_xval_tier1.py:198`, and `scripts/xval_optionA/run_tier2_md.py:89,114`. No `d0 < 1.0` blowup exists.
  - **`ipSAE_max` CONFIRMED:** Every pipeline scorer (`run_af3_controls_r2.py:460`, `run_tier2_md.py:119`, `score_xval_tier1.py:390-391`, imported by `score_sprint1_stage1.py:547,568`) returns **`max(A->B, B->A)` (`ipSAE_max`)** — matching Dunbrack's default `ipSAE` definition (`[11]`, `DunbrackLab/IPSAE`), NOT `ipSAE_min`. The dossier omitted this specification.

- **Sub-Claim 1.2b — Importing `ipSAE_min > 0.61` from Overath `[3]` / Anthropic `[12]` (`REFUTED / OVERSTATED BY AUDITOR`):**
  - **Literature Verification:** `[3]` Overath et al. (`10.1101/2025.08.14.670059`, `N = 3,766` binders across 15 targets; max-F1 `AF3_ipSAE_min = 0.61`) and `[12]` Anthropic (`2026`, `N = 1,320` across 15 evaluable targets, `27%` hit rate, using `ipSAE_min`) are **REAL AND ACCURATELY CITED** — **for `50–100+ aa` folded miniprotein binders** where BOTH chains have `n_i > 27` (`d0 ≈ 2.5–4.5 Å`).
  - **Mathematical & Raw-Data Refutation for `12–16 aa` Peptide Tags:** When `src = Catcher` and `dst = Tag` (`L_tag = 12–16 aa`), `n_i <= 16 < 27` forces `d0 = 1.0 Å`. Passing `ipSAE_min > 0.61` algebraically requires `PAE < sqrt(0.39/0.61) = 0.80 Å` across the entire peptide — tighter than AF3 predicts for *any* real crystal Catcher–Tag complex. Direct recomputation from raw AF3 `confidences.json` on `work`:

| System | Chain Lengths `(C, T)` | Mean `PAE` `(C->T / T->C)` | `ipSAE_min` (`C->T`) | `ipSAE_max` (`T->C`) | Passes Auditor `ipSAE_min > 0.61`? |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`ctl_spy003` (10^5 M^-1 s^-1 gold std)** | `(116, 16)` | — | **`0.2216`** | `0.6498` | **FAIL** |
| **`ctl_spy002`** | `(116, 14)` | — | **`0.2842`** | `0.6680` | **FAIL** |
| **`ctl_spy001`** | `(116, 13)` | — | **`0.2869`** | `0.7106` | **FAIL** |
| **`ctl_lemon`** | `(116, 14)` | — | **`0.2729`** | `0.6842` | **FAIL** |
| **`ctl_snoop`** | `(113, 12)` | — | **`0.3369`** | `0.8025` | **FAIL** |
| **`ctl_r2`** | `(104, 23)` | — | **`0.3444`** | `0.8029` | **FAIL** |
| **`ctl_dog`** | `(107, 23)` | — | **`0.3599`** | `0.7873` | **FAIL** |
| **`ctl_spy001_dN1dC2`** | `(84, 13)` | — | **`0.4284`** | `0.8801` | **FAIL** |
| `DN-HP-106A` (`res3`) | `(106, 16)` | `1.12 / 1.21 Å` | **`0.4635`** | `0.9052` | **FAIL** |
| `DN-HP-106B` (`az21`) | `(106, 16)` | `1.11 / 1.20 Å` | **`0.4677`** | `0.9066` | **FAIL** |
| `DN-LIN-106B` (`w7_L106`) | `(106, 14)` | `1.38 / 1.18 Å` | **`0.4008`** | `0.9099` | **FAIL** |
| `DN-LIN-104C-WT` (`w8_L104`) | `(104, 14)` | `1.49 / 1.40 Å` | **`0.3876`** | `0.8752` | **FAIL** |
| `DN-LIN-98A` (`w7_L98`) | `(98, 14)` | `1.66 / 1.65 Å` | **`0.3444`** | `0.8235` | **FAIL** |
| `NAT-SPLIT-91B` (`E6MHV8_500`) | `(91, 14)` | `2.00 / 1.82 Å` | **`0.3034`** | `0.7815` | **FAIL** |
| `NAT-SPLIT-94A` (`A0A9X2H4H0_402`) | `(94, 14)` | `2.17 / 2.26 Å` | **`0.2485`** | `0.7138` | **FAIL** |
| `NAT-SPLIT-94A-Tsteer2` | `(94, 14)` | `2.59 / 2.67 Å` | **`0.1902`** | `0.6464` | **FAIL** |
| *Scrambled decoys (`scr_v2`)*: `DN-LIN-98A` / `NAT-94A` / `DN-HP-106A` | `(94–106, 14–16)` | — | `0.019 / 0.026 / 0.031` | `0.040 / 0.098 / 0.189` | — |

  - Notice that inter-chain PAE is **nearly symmetric** (`DN-LIN-98A`: `1.66` vs `1.65 Å`); the 2.4× score drop (`0.8235 -> 0.3444`) is purely the `d0 = 1.0 Å` kink. Adopting Section 5 Step 3's `ipSAE_min > 0.61` gate would **reject 8/8 (100%) of all real positive controls**!
  - **Minimal Concrete Fix (`0 GPU cost`, `15 min`):** Explicitly log `ipSAE_C2T` (`min`), `ipSAE_T2C` (`max`), and `ipSAE_d0dom` (symmetric footprint `d0`) in `compute_dunbrack_ipsae` (`run_af3_controls_r2.py:421`). Calibrate any `ipSAE_min` floor strictly to peptide controls (`ctl_spy003 = 0.22`, decoys `<= 0.04` -> floor `>= 0.22–0.25`, NEVER `0.61`).

---

### 1.3 Goodhart's Law in Motif-to-Cutoff Feedback Loops (`PARTIALLY TRUE / NUANCED`)

- **Code Verification:**
  - **CONFIRMED:** `scripts/r1_final_sprints/run_track3b_wave7_rfd4.py:227-233` injects verbatim `Spy003` Tag backbone (`N,CA,C,O`) + `ASP8 (CG,OD1,OD2)` + `LYS (CG,CD,CE,NZ)` + `GLU (CG,CD,OE1,OE2)` heavy-atom coordinates as `C_CRD` conditions into `RFdiffusion4`. `PROPKA3 cycA <= 3.8` (`score_v21_pipeline.py:10`) and covalent TI-MD cutoffs (`d_glu_leave <= 3.25 Å`, `score_v21_pipeline.py:16`) were tuned on the `Spy001–003`/`CnaB2` cohort.
  - **NUANCE / OVERSTATEMENT:**
    1. Unlike direct hallucination/MCMC pipelines (`[15]` AlphaDesign, Jendrusch et al., *Molecular Systems Biology* June 2025 — real paper, confirmed), our pipeline does **not** iteratively gradient-optimize sequences against AF3 confidence or `AIMNet2 ddE_PT`; furthermore `AIMNet2 Check B (ddE_PT vs Spy003)` is a **soft diagnostic**, not a hard gate (`AGENTS.md`, `score_v21_pipeline.py:14-15`).
    2. Explicit-solvent TI-MD genuinely breaks out of AF3/Spy003-tip mimicry: `DN-LIN-106B` (`w7_L106_H78F_S42V`) had higher AF3 `ipSAE_max = 0.9099` than `DN-LIN-98A` (`0.8235`), yet **failed `0/2` TI-MD** on water flooding (`wat4 = 0.625 / 0.475`); `DN-HP-106A/B` scored `ipSAE_max = 0.905–0.907` yet failed `rep1` post-patch TI-MD (`4.50 / 4.29 Å`) and `50 ns` apo MD.
- **Literature Verification:** `[14]` Cotet et al. (Adaptyv EGFR, `10.1101/2025.04.17.648362v2`, `N = 601` BLI-tested designs) and `[15]` Jendrusch et al. (*MSB* 2025, AlphaDesign) are **REAL PAPERS** supporting the qualitative Goodhart warning (exact Adaptyv Round 2 `40%->12%` and AUROC `0.72/0.66/0.64` sub-figures were not directly verified from snippets).
- **Minimal Concrete Fix:** Pair orthogonal co-folding (Boltz-2 + Protenix) with unbiased pre-reactive holo MD (checking catalytic NAC geometry without covalent/harmonic tethers) on finalists before gene ordering.

---

### 1.4 Inverse-Folding Coupling (`SolubleMPNN` ↔ `ThermoMPNN-D`) & `K+E` Toxicity (`CONFIRMED — ACTION REQUIRED` — Severe!)

- **Literature Verification:**
  - `[18]/[19]` **Setsu, Kiyokawa, ..., Tsuboyama** (`10.64898/2026.11.02.763507`, Nov 2026 bioRxiv, *Massively parallel quantification and prediction of monomeric protein yield in E. coli*): **VERIFIED.** Quantified `>39,000` proteins via barcoded SEC-MS; `SolubleMPNN` showed only modest/limited monomeric yield advantage over standard `ProteinMPNN`; released `ESMC-MonoYield` predictor on GitHub.
  - `[20]` **Chang, ..., Ellington, Wilke** (`10.64898/2026.12.04.771467`, Dec 2026 bioRxiv, *Designing de-novo proteins with low host-cell toxicity through protein language model screening*, **ToxSynFilter**): **VERIFIED.** Pooled *E. coli* assay of `6,759` QC-filtered de novo binders vs `28,183` metagenomic controls found **`~30%` toxic** (vs **`7.7%` natural**), directly tracing toxicity to low-temperature `ProteinMPNN` sampling with `Lys (K) + Glu (E)` enrichment and `Arg` depletion; released ESM-C `ToxSynFilter` on GitHub.

- **Code & Direct Sequence Proof (Severe Vulnerability Confirmed!):**
  1. **Model-family coupling CONFIRMED:** `<DATA_ROOT>/pd/tools/ThermoMPNN-D/thermompnn/model/v2_model.py` literally initializes `self.prot_mpnn = get_protein_mpnn(cfg)` to generate hidden node/edge embeddings from the exact same `ProteinMPNN` graph encoder family. *(Scope nuance: `ThermoMPNN-D` was only run in `Sprint 1` [`run_sprint1_stage0_cpu.py:110-124`] and `Sprint 2` [`build_sprint2_t5r8.py:288`] — Track 2 `Wave-7/8` does NOT run `ThermoMPNN-D` at all.)*
  2. **Low-temperature `SolubleMPNN` CONFIRMED:** `scripts/r1_final_sprints/build_wave7_af3_manifest.py:10,649` runs `SolubleMPNN` strictly at **`T = 0.10`** (`build_w8_unmined_af3_manifest.py:8`: 8 at `T = 0.10` + 4 at `T = 0.15`).
  3. **Direct measurement of `K+E %` & `Arg` across ALL advancing leads vs controls on `work`:**

| Construct (Catcher Chain A) | `L` | `K` | `E` | **`K + E %`** | **`R`** | **`R/(K+R)`** | `netQ` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`DN-LIN-98A`** (`w7_L98_310x_1_s4`) | 98 | 15 (15.3%) | 23 (23.5%) | **`38.8%`** | **`0` (0.0%)** | **`0.00`** | -12 |
| **`DN-LIN-106B`** (`w7_L106_H78F_S42V`) | 106 | 15 (14.2%) | 26 (24.5%) | **`38.7%`** | 4 (3.8%) | `0.21` | -8 |
| **`DN-HP-106A`** (`res3_D41S_K43E`) | 106 | 14 (13.2%) | 26 (24.5%) | **`37.7%`** | **`0` (0.0%)** | **`0.00`** | -17 |
| **`DN-LIN-104C-WT`** (`w8_L104_48_s5`) | 104 | 15 (14.4%) | 20 (19.2%) | **`33.7%`** | **`0` (0.0%)** | **`0.00`** | -9 |
| **`DN-HP-106B`** (`az21_dc3_E78Q`) | 106 | 18 (17.0%) | 14 (13.2%) | **`30.2%`** | **`0` (0.0%)** | **`0.00`** | -3 |
| *Natural Splits & Controls:* | | | | | | | |
| `NAT-SPLIT-94A` (`A0A9X2H4H0_402`) | 94 | 1 (1.1%) | 4 (4.3%) | `5.3%` | 2 (2.1%) | `0.67` | -12 |
| `NAT-SPLIT-91B` (`E6MHV8_500`) | 91 | 6 (6.6%) | 10 (11.0%) | `17.6%` | 6 (6.6%) | `0.50` | -2 |
| `ctl_spy003` / `ctl_dog` / `ctl_snoop` | 107–116 | 4.3–9.3% | 5.3–10.3% | **`13.3–15.0%`** | 2.6–4.7% | **`0.31–0.38`** | -15..0 |
| `ctl_dnipb2_split` (Baker de novo) | 128 | 11 (8.6%) | 20 (15.6%) | `24.2%` | 6 (4.7%) | `0.35` | -7 |

  - **ALL 5 de novo leads sit at `30.2–38.8% K+E` (`2.1–2.9×` above natural Catchers) and 4/5 contain ZERO Arginines (`R = 0`)!** This is textbook low-T MPNN toxicity/yield-risk signature.
- **Minimal Concrete Fix (`< 30 min`, `work:0`):**
  1. Install and run open-source **`ToxSynFilter`** (Wilke lab, ESM-C) + **`ESMC-MonoYield`** (Tsuboyama lab) on all advancing leads, surface-polished variants, and `N = 23` controls before any order.
  2. For `Wave-9` and `w7_L98`/`w8_L104` surface polishing, sample `SolubleMPNN` at `T = 0.20–0.30` (or add orthogonal sequence design / surface `K->R/Q/S/N` diversification), enforcing **`K+E <= 26%`** and **`R >= 2–3`** on non-cleft surface positions.

---

### 1.5 MSA-Regime Asymmetry Between Calibration and Production (`CONFIRMED — ACTION REQUIRED` — Even Worse: `23/23`!)

- **Code & Disk Verification:**
  - Deep Research understated the asymmetry: inspecting `<DATA_ROOT>/peptide_tag/xval_tier1/assembled_jsons/*holo*.json` and `*apo*.json` proves **22/22** controls in `assembled_jsons` (plus `ctl_spy002` = **23/23 = 100%**, not `21/23`!) ran **WITH Catcher evolutionary MSAs** — including the 2 Baker lab *de novo* controls (`ctl_dnipb1_split`: `u = 292` seqs; `ctl_dnipb2_split`: `u = 390` seqs)!
  - Verified exact `xval_tier1` `apo1x` `pTM` values for experimentally 100% insoluble natural splits:
    - `ctl_3phs` (`u = 2,219` MSA seqs): `apo1x pTM` **mean = `0.8654`**, best = `0.8700` (exact match to auditor's `0.866`).
    - `ctl_3kptN` (`u = 11,320` MSA seqs): `apo1x pTM` **mean = `0.7715`**, best = `0.7800` (exact match to auditor's `0.772`).
  - Meanwhile, all Track 1 (`bb08`) and Track 2 (`Wave-7/8`) de novo designs ran strictly at **`0-MSA` (`single_seq`)**. *(Partial mitigation already in place: `Pillar 0b` Apo-Cleft is restricted to `0-MSA` de novo only, so `ctl_3phs`/`ctl_3kptN` did not directly set `Pillar 0b` thresholds — but `holo_ipSAE`, `apo2x`, and `apo1x pTM` distributions remain uncalibrated across the `MSA -> 0-MSA` shift.)*
- **Literature Verification:**
  - `[21]` **Feldman & Skolnick** (*A Shortcut to Structure in AlphaFold 3*, arXiv Oct 2026): **VERIFIED.** Causal Pairformer interventions prove AF3 extracts global fold geometry from MSAs by block 9/48 as a shortcut; removing MSA preserves local α-helices while collapsing long-range contacts/β-topology (and swapping a same-fold foreign MSA rescues TM-score `0.44 -> 0.72`).
  - `[22]` **Listov & Fleishman** (*De novo enzyme design: Controlling structure to design function*, *Curr Opin Struct Biol* Vol. 98, June 2026, `103252`): **REAL REVIEW**, though Deep Research slightly stretches `[22]` by specifically attributing "`CATH 3.10.x` 0-MSA confidence inflation" to it rather than synthesizing `[21]` + `[22]`.
- **Minimal Concrete Fix (`~20 min`, `work:0`):**
  - Run `0-MSA` AF3 (`apo1x`, `holo`, `apo2x`) on `N = 6–10` cluster-anchor controls (`ctl_spy003`, `ctl_dog`, `ctl_snoop`, `ctl_dnipb1`, `ctl_dnipb2`, `ctl_3phs`, `ctl_3kptN`) to directly quantify the `MSA -> 0-MSA` calibration shift on `holo_ipSAE` (`min` & `max`), `apo1x pTM`, and `Pillar 0b` Apo-Cleft, and keep Track 3 (`paired-MSA`) and Tracks 1–2 (`0-MSA`) calibration regimes strictly separated.
