# Section 3 Adversarial Audit Verdict — Statistical Validity, Seed Variance, Calibration Debt & Specificity Controls

**Audited File:** [`sec03_statistical_validity.txt`](file://<CONTROL_ROOT>/peptide_tag/docs/deep_research_audit_2026-12-17/sec03_statistical_validity.txt)  
**Auditor:** `dr-sec-3` (`gemini-4-neon-high`, hostile evidence-first)  
**Date:** `2026-12-17`  
**Primary Disk Evidence Cross-Checked:**
- `work:<DATA_ROOT>/peptide_tag/results/xval_optionA/tier2/v21_net_reliability_k2.json`
- `work:<DATA_ROOT>/peptide_tag/runs/locked_audit_tables_2026-12-17.md` & `build_locked_audit_tables.py`
- `work:<DATA_ROOT>/peptide_tag/runs/exh_miner_batch2_af3_2026-12-17/af3_preds/A0A9X2H4H0_402_Tsteer2__holo_paired/`
- `work:<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/af3_preds/A0A9X2H4H0_402__sel_tag_scr_v2/`
- `work:<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/stage2_micro_md/*/*_summary.json`
- `work:<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/*/*_summary.json`
- `cloud:<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage3_md/*/*_summary.json`
- `work:<DATA_ROOT>/peptide_tag/results/xval_sota/{kd_proxy_n22_per_model,p2_ddg_summary,p2_ladders_probes,p3_solpatch_panel}.tsv`
- `work:<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/sprint1_stage1a_summary.tsv`
- [`scripts/r2_calibration/build_ti_openmm.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r2_calibration/build_ti_openmm.py) & [`scripts/r2_calibration/run_cloud_md_r2.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r2_calibration/run_cloud_md_r2.py) (`git show 94edf51`)
- [`scripts/r1_final_sprints/score_v21_pipeline.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r1_final_sprints/score_v21_pipeline.py) & [`docs/redteam_audit_round2_2026-12-16.md`](file://<CONTROL_ROOT>/peptide_tag/docs/redteam_audit_round2_2026-12-16.md)

---

## Executive Scorecard

| # | Section 3 Claim | Verdict | Core Evidence / Live Delta |
|---|---|---|---|
| **3.1a** | `N=23` collapses to `8` clusters (`Kish N_eff = 1.00–1.14` Lys–Asp, `2.00–2.14` GOOD6, `3.00–3.22` Work8) + `0/0` non-Spy Lys–Asp positives | **CONFIRMED — ACTION REQUIRED** | Exact match on disk (`v21_net_reliability_k2.json`). **Actually worse:** `Dog_R2` & `Snoop` share ONE parent fold (`RrgA D4`), so true parent-fold count = **6 lineages** (`Work8 N_eff = 2.00–2.25`, only `2` positive folds!). `ctl_lemon` verified as evolved SpyCatcher/SpyTag002 R121P (`2026.08.26.747387`). |
| **3.1b** | Non-Spy LOCO (`3/3` sens, `9/10` spec, `3/4` PPV) vs "row-level LOSO `22/23`" | **PARTIALLY TRUE / NUANCED** | Non-Spy LOCO numbers exact (`FP = ctl_r2`). Nuance: `v21_net_reliability_k2.json` ALREADY ran 6-lineage `loso_lineage_breakdown` (`loso_pca` dropped to `17/23`), NOT pure row-level LOSO; however, `v21` `22/23` used globally tuned cutoffs (not nested LOCO). |
| **3.1c** | 2,000-draw cluster-bootstrap across 8 clusters separates cross-scaffold signals from fragile metrics | **CONFIRMED — ACTION REQUIRED** | Independently replicated on `v21_net_reliability_k2.json`: `ti_wat4` `[0.769, 1.000]`, `rism` `[0.715, 1.000]`, `dG_sep` `[0.693, 1.000]` survive; `sc_value` `[0.316, 0.975]`, `ti_d_leave` `[0.417, 0.954]`, `packstat` `[0.500, 1.000]`, `pKa_acid` `[0.500, 1.000]` collapse to chance. |
| **3.2a** | Multiple-testing MC optimism (25 metrics on 2–3 pos clusters -> 99.3% / 81.3% null AUROC `>= 0.90`) | **PARTIALLY TRUE / NUANCED** | Math exact (replicated `99.5% / 82.0%`). Nuance: DR assumed unconstrained **two-sided** pure noise; our core physics metrics had pre-specified one-sided directions (inverted Axis-4 & naive `K-A` were cut). Still confirms severe cutoff-tuning optimism. |
| **3.2b** | Pillar 2 `BORDERLINE_REVIEW` (`dG in [-65,-55]`, `L_tag <= 13`) is post-hoc boundary carving | **CONFIRMED — ACTION REQUIRED** | **Direct hit.** `0` positives in `[-65,-55]`; our own `redteam_audit_round2_2026-12-16.md:18` proved `Spearman(dSASA, L_tag) = -0.042` and chose `L_tag <= 13` operationally to exclude `15-aa ctl_3kptN` (minor: `dens <= -3.3` already excluded `ctl_dog_r2c` at `-3.09`). |
| **3.2c** | Small internal panels (`DH150mM` `1/1`, `5/5`, `0/15`; patched `AIMNet2` `6/6`) have huge Clopper–Pearson CIs | **CONFIRMED — ACTION REQUIRED** | Binomial CIs exact (`[2.5%,100%]`, `[47.8%,100%]`, `[0%,21.8%]`, `[54.1%,100%]`). `N=1` clean de novo probe (`res3`) and `N=6` AIMNet2 controls with no negative AUROC are statistically thin. |
| **3.2d** | `ThermoMPNN-D` internal check (`N=9, p=0.0561`) fails `p<0.05` & overstates published benchmarks (`PTMULDouble 0.779`) | **PARTIALLY TRUE / NUANCED** | Both disk (`p2_ddg_summary.tsv`: `7 vs 2`, `mw_p=0.05601`) and literature (`PMC13458449` / UniStab: `0.779`) verified. Nuance: `ThermoMPNN-D` is a **soft rank monitor**, not a hard kill gate, and `ThermoMPNN_additive` (`N=14`) cleared `p=0.04396`. |
| **3.3a** | 3-seed AF3 variance: `NAT-SPLIT-94A-Tsteer2` 95% t-CI `[0.5456, 0.7404]` breaches `0.60` + Promera [23] | **PARTIALLY TRUE / NUANCED** | **Auditor made a math error (`1.77×` CI inflation)** by plugging the **15-model pooled SD (`0.0392`)** from `build_locked_audit_tables.py:165` into a `n=3 (df=2)` t-CI. **HOWEVER**, the TRUE 3-seed t-CI (`seed means [0.6398, 0.6664, 0.6227]`, `SD=0.0221`) is **`[0.5882, 0.6978]`** — STILL breaches `0.60` (and `ipSAE_min = 0.1887`)! Promera [23] is real (`1,605` complexes, `50%` vs `65%` on small-molecule ligands). |
| **3.3b** | `>= 2/3` MD binomial underpowering (`p=0.50 -> 50%`, `p=0.30 -> 21.6%`) + `DN-HP-106A/B` `1/2` fragility | **CONFIRMED — ACTION REQUIRED** | **Vindicated TODAY (`Dec 17 15:42–15:44`):** `bb08 res3/az21` post-patch `20 ns TI rep1` JUST FINISHED and **FAILED `0/2`** (`d_leave = 4.503 / 4.286 Å`, `chiral=1.0`), dropping `DN-HP-106A/B` to **`1/3` FAIL**! (`w7_L98` swept `3/3` TI + `apo310K` PASS; `w7_L106_H78F_S42V` failed `0/2` TI on `wat4=0.625/0.475`.) |
| **3.3c** | Commit `94edf51` pre- vs post-patch TI-MD calibration debt (`OD1--HD2` & `GLH.OE1--HE2` 1-4 LJ fix) | **CONFIRMED — ACTION REQUIRED** | **#1 URGENT BLOCKER.** Verified in `git show 94edf51` (`build_ti_openmm.py:1101–1112`, `run_cloud_md_r2.py:1642–1662`). Pre-patch `bb08` passed `6/6` (2 ns) + `2/2` (`rep2`, `2.95–2.97 Å`), yet post-patch `rep1` (`chiral=1.0`, no flip) failed `0/2` (`4.50/4.29 Å`). Pre/post-patch parity on controls is UNTESTED. |
| **3.3d** | Silent `4.0 amu` HMR (`hmr_amu=None`) in earlier apo MD runs | **CONFIRMED — ACTION REQUIRED** | Verified in `run_cloud_md_r2.py:1482–1485` & disk logs: `exh_miner` Batch-1 (`NAT-SPLIT-94A` & `BLOWOUT-1/2/3`) ran `hmr_amu=4.0` at `dt=2.0 fs`, and `tier2_apo` ran `dt=4.0 fs`. (`bb08` 50 ns apo & `w7_L98` 5 ns apo ran **no HMR**.) Creates real asymmetry for `NAT-SPLIT-94A`. |
| **3.3e** | Track 1 (`DN-HP-106A/B`) legacy unrelaxed single-model `packstat` (`0.655/0.604`, `SD=0.0334`, `27.5%/1.7%` prob) | **CONFIRMED — ACTION REQUIRED** | Exact on disk (`sprint1_stage1a_summary.tsv`; `kd_proxy_n22_per_model.tsv` mean per-control `SD = 0.0334`). Nuance: FastRelax often shifts `packstat` systematically (`+0.02` to `+0.05`), making 3-seed FastRelax + `-packstat::oversample 100` mandatory. |
| **3.4a** | `decoy_ipSAE` `[MISSING]` across all `N=23` controls **and** on `NAT-SPLIT-94A` WT | **PARTIALLY TRUE / NUANCED** | **CONFIRMED** on `N=23` controls (`0/23` have `scr_v2`). **REFUTED on `NAT-SPLIT-94A` WT:** `A0A9X2H4H0_402__sel_tag_scr_v2` ALREADY EXISTS on disk (`n=15` models) and **PASSES cleanly** (`mean=0.0882`, `max=0.2386`; omitted from dossier table). |
| **3.4b** | Same-model co-folding fails specificity (Smorodina 2026, Promera 2026, `PMC13437531`) | **PARTIALLY TRUE / NUANCED** | All 3 papers verified REAL (citation typo: DR cited `[37]` MindWalk Blog instead of `[38]` Smorodina `2026.03.02.709004v1`). Nuance: Track 1 ALREADY passed `myc16` (`0.155/0.245`), `spy003` (`0.055/0.087`), and `N=695` host-fusion `nontag_ipSAE=0.027`; nanobody CDR3 framework-inflation (`PMC13437531`) differs from 14-aa strands. Gap IS real for `DN-LIN-*` & `NAT-SPLIT-*`. |
| **3.4c** | Pillar 0 `DH150mM <= 600 Å²` screens wrong liability (negative patches vs hydrophobic PSH/SAP & electropositive PPC — TAP/PROPHET-Ab/VIBE1) | **PARTIALLY TRUE / NUANCED** | Literature verified REAL. **Overstated on hydrophobicity:** we ALREADY gate `CamSol_min7`, `dyn_hyd_sasa <= 23.0`, and `dyn_max_hyd_patch <= 800` (`score_v21_pipeline.py:801,855`). **CONFIRMED on PPC/static SAP:** `dh_max_pos_patch_A2` & `A3D_noncleft_max` were computed in `p3_solpatch_panel.tsv` (exposing `az21` at `366.1 Å²` DH / `1065.5 Å²` APBS positive patch!) but NEVER wired into `score_v21_pipeline.py`. |

---

## Detailed Claim-by-Claim Cross-Check

### 3.1 Effective Sample Size Collapse, LOCO, and Cluster-Bootstrap

1. **Cluster Collapse & Kish $N_{\text{eff}}$ — `CONFIRMED — ACTION REQUIRED` (Worse than DR claimed)**
   - **Disk proof (`v21_net_reliability_k2.json`):** DR's 8 clusters match disk identically: `Spy_CnaB2` (`n=10`: `5` Work8/GOOD positives including `ctl_lemon`, `5` negatives), `Dog_R2` (`n=4`: `1` pos, `3` neg), `Snoop` (`n=2`: `2` pos, `0` neg), `Sdy` (`n=3`: `0` pos, `3` neg), and `4` negative singletons (`ctl_3kptN`, `ctl_3phs`, `ctl_dnipb1_split`, `ctl_dnipb2_split`).
   - **Literature verification (`[62]`):** Hammerschmid et al. (*bioRxiv* `2026.08.26.747387`) confirms LemonTag is an R121P mutant of SpyTag002 paired with evolved SpyCatcher ("LemonCatcher"), so `ctl_lemon` unequivocally belongs to `Spy_CnaB2`.
   - **Kish $N_{\text{eff}} = \sum n_i / (1 + (n_i-1)\rho)$:** Independently verified to 3 decimals: Lys–Asp GOOD (`[5]`) = `1.136` ($\rho=0.85$) to `1.000` ($\rho=1.00$); GOOD6 (`[5,1]`) = `2.136–2.000`; Work8 (DR 8-cluster `[5,1,2]`) = `3.217–3.000`.
   - **Worse than DR noted:** `Dog_R2` and `Snoop` are C-terminal and N-terminal splits of the **exact same parent bacterial domain (`S. pneumoniae` RrgA D4)**. Our own `v21_net_reliability_k2.json` (`loso_lineage_breakdown`) collapses `N=23` into **6 lineages** (`FbaB_Spy`, `RrgA_D4`, `Sdy`, `BcpA_3KPT`, `GBS52_3PHS`, `dnIPB`), yielding only **2 positive parent folds** (`[5, 3]`) and `Work8 N_eff = 2.247` ($\rho=0.85$) to `2.000` ($\rho=1.00$).
   - **0/0 non-Spy Lys–Asp positive clusters:** 100% confirmed. All `5` active Lys–Asp positives are FbaB CnaB2 variants; the only non-Spy Lys–Asp cluster (`Sdy`) is weak/slow (`75 M^-1 s^-1`, `~1 mg/L`) and fails v2.1.

2. **Non-Spy LOCO vs `LOSO = 22/23` — `PARTIALLY TRUE / NUANCED`**
   - **Confirmed:** Holding out all `10` `Spy_CnaB2` rows leaves `n=13` non-Spy controls: `TP=3, FN=0` (sens `3/3`, Clopper–Pearson 95% CI `[29.2%, 100%]`), `TN=9, FP=1` (`ctl_r2`, spec `9/10`, CI `[55.5%, 99.7%]`), PPV `3/4 = 75.0%` (CI `[19.4%, 99.4%]`), `0/0` non-Spy Lys–Asp positives.
   - **Nuance missed by DR:** `v21_net_reliability_k2.json` already computed 6-lineage `loso_lineage_breakdown` (not just row-level LOSO), and our out-of-lineage refit `loso_pca` explicitly revealed the cross-lineage drop (`17/23`: `6/10` on `FbaB_Spy`, `4/6` on `RrgA_D4`). However, DR is right that the `v21` `22/23` headline used globally tuned cutoffs (leaking `Spy_CnaB2` into threshold choices).

3. **2,000-Draw Cluster-Bootstrap Re-Analysis — `CONFIRMED — ACTION REQUIRED`**
   - Independently executed on `v21_net_reliability_k2.json` (`Work8 vs Rest15`, 2,000 draws, both DR's 8-cluster and true 6-lineage definitions):

| Metric | Full N=23 AUROC | 8-Cluster Bootstrap 95% CI | 6-Lineage Bootstrap 95% CI | Status |
|---|---:|---|---|---|
| `ti_wat4_med` | `0.8667` | `[0.7692, 1.0000]` | `[0.7647, 0.9375]` | **Cross-scaffold robust** |
| `rism` | `0.8375` | `[0.7145, 1.0000]` | `[0.7048, 1.0000]` | **Cross-scaffold robust** |
| `dG_sep` | `0.8667` | `[0.6932, 1.0000]` | `[0.6933, 0.9722]` | **Cross-scaffold robust** |
| `S_bottleneck` (composite)* | `0.9917` | `[0.8571, 1.0000]` | `[0.9286, 1.0000]` | Robust (*caveat: in-sample cutoffs*) |
| `packstat` | `0.8500` | `[0.5000, 1.0000]` | `[0.7857, 0.9143]` | **Fragile under 8-clust** |
| `pKa_acid` | `0.8304` | `[0.5000, 1.0000]` | `[0.6678, 0.9200]` | **Fragile under 8-clust** |
| `dPKa` | `0.8393` | `[0.5789, 1.0000]` | `[0.5789, 1.0000]` | **Wide CI (near chance)** |
| `holo_ipsae` | `0.6917` | `[0.5476, 0.9796]` | `[0.5286, 0.9744]` | **Weak / near chance** |
| `ti_d_leave_med` | `0.8558` | `[0.4167, 0.9538]` | `[0.5556, 0.9667]` | **Fragile (unstratified Lys–Asp/Asn)** |
| `sc_value` | `0.8000` | `[0.3163, 0.9750]` | `[0.2500, 0.9867]` | **Collapses to chance** |

   - **Minimal Fix:** Replace unadjusted N=23 AUROCs with 6-lineage / 8-cluster bootstrap 95% CIs, freeze all v3.0 cutoffs **before** scoring Wave-9 (`1,024` backbones), and rely on multi-fold Round-1 portfolio diversification rather than single-scaffold `Spy` calibration (`0` GPU, ~10 min CPU).

---

### 3.2 Multiple-Testing Optimism, Post-Hoc Boundary Carving & Small Panels

4. **Monte Carlo Family-Wise Optimism — `PARTIALLY TRUE / NUANCED`**
   - **Math verified (5,000 trials, 25 independent $N(0,1)$ noise metrics, two-sided):** `GOOD6 (2 pos vs 5 neg)` median max AUROC = `1.000`, `P(>=0.90) = 99.5%`, `P(=1.00) = 91.6%` (DR: `99.3% / 92.0%`); `Work8 (3 pos vs 7 neg)` `P(>=0.90) = 82.0%`, `P(=1.00) = 33.0%` (DR: `81.3% / 34.2%`).
   - **Nuance overstated by DR:** DR's simulation allows **two-sided post-hoc sign flipping** on pure noise. Our physical gates (`ti_wat4`, `rism`, `dG_sep`, `pKa_acid`, `dPKa`) had pre-specified one-sided physical directions—and when metrics inverted sign (`Axis-4 p_cleft_open`, naive `K-A`), we **deleted** them rather than flipping them. Even so, iterative threshold tuning across >20 metrics on 6–8 clusters genuinely inflates apparent accuracy.

5. **Pillar 2 `BORDERLINE_REVIEW` (`dG in [-65,-55]`, `L_tag <= 13`) — `CONFIRMED — ACTION REQUIRED`**
   - **Disk proof (`v21_net_reliability_k2.json` & `docs/redteam_audit_round2_2026-12-16.md:18,77,89`):** Exactly `0` positive controls fall in `[-65, -55]`. The `4` controls in that band are all `MID`/`BAD`:
     - `ctl_dog_r2c` (`MID`, `L_T=23`, `dG=-61.17`, `dens=-3.09`, `pk=0.7132`, `sc=0.7816`) — minor note: DR missed that `dens <= -3.3` already excluded `ctl_dog_r2c`.
     - `ctl_3kptN` (`BAD_Sol`, `L_T=15`, `dG=-59.96`, `dens=-3.52`, `pk=0.6876`, `sc=0.7696`) — passes `dens/pk/sc`, excluded **solely** by `L_tag <= 13`!
     - `ctl_dnipb2_split` (`BAD_Cat`, `L_T=27`, `dG=-63.80`, `dens=-3.18`, `pk=0.6738`, `sc=0.7526`).
     - `ctl_spy001_f75v_f92a_i3y` (`BAD_Cat`, `L_T=13`, `dG=-55.87`, `dens=-2.59`, `pk=0.6564`, `sc=0.7034`).
   - Our own `redteam_audit_round2_2026-12-16.md:18` explicitly proved `Spearman(dSASA, L_tag) = -0.042` (`N=23`)—refuting the physical premise—yet adopted `L_tag <= 13` specifically because it gave `0/23 FP` by excluding `15-aa ctl_3kptN` while rescuing `13-aa t5_r8`. That is textbook post-hoc boundary carving.
   - **Minimal Fix:** Remove the `L_tag <= 13` `BORDERLINE_REVIEW` exception from `score_v21_pipeline.py` (keep uniform `dG <= -65.0`; log any manual exception explicitly as uncalibrated). Cost: `0` GPU, 5-line edit.

6. **Small-Panel Binomial CIs (`DH150mM`, Patched `AIMNet2`) — `CONFIRMED — ACTION REQUIRED`**
   - Exact Clopper–Pearson 95% CIs verified: `DH150mM` clean `1/1 -> [2.5%, 100%]`, sticky `5/5 -> [47.8%, 100%]`, external `0/15 -> [0.0%, 21.8%]` (all `23/23` natural controls have `DH150 <= 248.3 Å²`); patched `AIMNet2` `6/6 -> [54.1%, 100%]` with zero negative AUROC.
   - **Minimal Fix:** Treat `DH150mM <= 600 Å²` explicitly as an extreme super-acidic heuristic guard (not a validated specificity classifier), and run patched `AIMNet2` across at least `4` verified catalytic-dead/inactive controls (`ctl_spy001_e77d`, `ctl_sdy_dang_short`, `ctl_dnipb1_split`, `ctl_spy001_sdytag`) if keeping Check B for ranking (`~15 min` CPU/GPU).

7. **`ThermoMPNN-D` Internal Check (`N=9, p=0.0561`) vs Literature `[17]` — `PARTIALLY TRUE / NUANCED`**
   - **Confirmed:** `p2_ddg_summary.tsv` gives `ThermoMPNN_D_epistatic`: `n_pos=7, n_neg=2` (`N=9`), `AUROC=1.0000`, `mw_p=0.05601` (`> 0.05`, mathematically incapable of `< 0.05` at `7 vs 2`). Literature check (`PMC13458449` / UniStab comparative benchmark) confirms `PTMULDouble AUROC = 0.779` for ThermoMPNN-D.
   - **Nuance:** `ThermoMPNN-D` is strictly a **soft `ddG` rank/monitor** in Pillar 0 (never a hard kill gate), and `ThermoMPNN_additive` (`N=14`: `12 vs 2`) in the same file achieved `AUROC=0.9583, mw_p=0.04396`. Do not cite `AUROC=1.0000 (N=9)` as statistical validation.

---

### 3.3 Seed Variance, Replicate Underpowering & Unpaid Calibration Debt

8. **3-Seed AF3 Variance (`NAT-SPLIT-94A-Tsteer2`) & Promera `[23]` — `PARTIALLY TRUE / NUANCED`**
   - **Auditor Math Error Exposed (`A0A9X2H4H0_402_Tsteer2__holo_paired`):**
     - `build_locked_audit_tables.py:165` computes `sd = np.std(vals)` over **all 15 diffusion models** (`3 seeds × 5 samples`), yielding `0.6430 ± 0.0392` (`pop_SD=0.0392`, `samp_SD=0.0405`).
     - DR plugged that **15-model pooled SD (`0.0392`)** into a **3-seed `df=2` t-interval** (`0.6430 ± 4.3027 * 0.0392 / sqrt(3) = [0.5457, 0.7403]`), inflating CI half-width by **`1.77×`**!
     - **True per-seed values from disk:**
       - `seed-101`: `[0.7083, 0.6101, 0.6728, 0.6191, 0.5887]` -> mean **`0.6398`**
       - `seed-202`: `[0.6422, 0.6845, 0.6531, 0.6972, 0.6552]` -> mean **`0.6664`**
       - `seed-303`: `[0.6045, 0.6482, 0.6243, 0.6694, 0.5670]` -> mean **`0.6227`**
     - **True 3-seed 95% t-CI (`mean=0.6430, seed_SD=0.0221, df=2`):** **`[0.5882, 0.6978]`** — **STILL breaches `0.60`** (and `2/15` models are `< 0.60`: `0.5887`, `0.5670`, while `ipSAE_min = 0.1887`)!
   - **Literature check (`[23]`):** Jing et al. (*Promera*, *bioRxiv* `10.64898/2026.06.07.729267`, June 2026) is **REAL** (`N=1,605` unseen 2025 PDB complexes; protein–ligand LDDT>0.8 rises `46%` single-sample -> `65%` 25-sample oracle vs `50%` ranked), though that `50% vs 65%` benchmark is for **protein–small-molecule ligands**, not beta-strand tags.
   - **Minimal Fix:** Log both `seed_SD` and `model_SD`, and expand AF3 to **5 seeds** (`[101..505]`) for any borderline advancing lead with `holo_ipSAE < 0.72` (e.g., `NAT-SPLIT-94A-Tsteer2`, ~15 min GPU on `work`).

9. **`>= 2/3` MD Replicate Binomial Power & Live Track 1 Outcome — `CONFIRMED — ACTION REQUIRED`**
   - Binomial probabilities exact: $P(X \ge 2 \mid n=3, p=0.50) = 50.0\%$; $P(X \ge 2 \mid n=3, p=0.30) = 21.6\%$.
   - **CRITICAL POST-SNAPSHOT LIVE UPDATE (`2026-12-17 15:42–15:44` on `cloud` & `work`):**
     - `DN-HP-106A` (`res3_D41S_K43E_0cys__T2_WT`) post-patch `20 ns TI rep1` **FAILED**: `mean_d_glu_leave_A = 4.503 Å` (`> 3.25 Å`), `chiral_sign_match_frac = 1.0` (NO chiral flip!), `d_glu_lys = 3.025 Å`, `p_glu_near_leave_3p3 = 0.02`, `wat4 = 0.0`, `hbProt = 0.985`.
     - `DN-HP-106B` (`az21_dc3_E78Q_0cys__T2_WT`) post-patch `20 ns TI rep1` **FAILED**: `mean_d_glu_leave_A = 4.286 Å` (`> 3.25 Å`), `chiral_sign_match_frac = 1.0` (NO chiral flip!), `d_glu_lys = 2.951 Å`, `p_glu_near_leave_3p3 = 0.005`, `wat4 = 0.048`, `hbProt = 0.960`.
     - Both Track 1 leads now stand at **`1/3` FAIL** on Stage-3 20 ns TI-MD!
     - Conversely, `DN-LIN-98A` (`w7_L98_310x_1_s4`) swept **`3/3` post-patch 2 ns TI-MD PASS** (`d_leave = 3.222, 3.184, 3.249 Å`; `wat4 = 0.0`; `hbTri = 1.0, 1.0, 0.8`; `core_rmsd = 0.969, 0.900, 0.929 Å`) + `5 ns apo 310 K` PASS (`2.24 Å`, though `350 K = 3.763 Å > 3.5 Å`), whereas `DN-LIN-106B` (`w7_L106_H78F_S42V`) **FAILED `0/2`** post-patch 2 ns TI-MD on water ingress (`wat4 = 0.625, 0.475 > 0.20`; `rep2 d_leave = 3.606 Å`).
   - **Minimal Fix:** For final Round-1 synthesis nominees (~6–8 leads), run **`n=5` replicates (`>= 4/5` pass)** in Stage-3 TI-MD (`p=0.30` false-pass drops from `21.6%` to **`3.1%`**).

10. **Commit `94edf51` Pre- vs Post-Patch TI-MD Parity Debt — `CONFIRMED — ACTION REQUIRED` (#1 PRIORITY)**
    - **Code proof (`git show 94edf51`):**
      - `scripts/r2_calibration/build_ti_openmm.py:1101–1112`: extended intra-residue 1-4 attenuation (`SCEE=2.5, sig>=0.25 nm, eps>=0.15 kJ/mol`) from `TI_ASN` to `TI_ASP` (`OD1/CB -- HD2`).
      - `scripts/r2_calibration/run_cloud_md_r2.py:1642–1662`: added loop over `nb_f.getNumExceptions()` patching ALL `eps==0` protein-H 1-4 exceptions (`GLH.OE1--HE2`, `ASH.OD1--HD2`, etc.) to `sig>=0.20 nm, eps>=0.08 kJ/mol`.
    - **Smoking-Gun Live Consequence:** Pre-patch `bb08` passed `6/6` Stage-2 (2 ns) + `2/2` Stage-3 `rep2` (20 ns) at `d_leave = 2.89–2.97 Å`, yet **post-patch `bb08` Stage-3 `rep1` (`chiral=1.0`) just failed `0/2` at `4.503 / 4.286 Å`** with Glu parked on Lys (`2.95–3.03 Å`). Until we test post-patch parity on our anchor controls, we literally cannot tell whether (a) `94edf51` systematically increases `d_glu_leave` across all `Lys–Asp` systems (including `Spy003`, invalidating the pre-patch `<= 3.25 Å` cutoff!), OR (b) `bb08` `seed-101` is genuinely catalytically stalled while `seed-202` passes!
    - **Minimal Fix (RUN IMMEDIATELY):** Re-run `3 × 2 ns` **post-patch (`94edf51`)** TI-MD on `6–10` cluster-anchor controls (`ctl_spy003`, `ctl_spy001_e77d`, `ctl_dog`, `ctl_snoop`, `ctl_sdy_dang_short`, `ctl_dnipb2_split` + `bb08 res3 rep2` post-patch from the exact same `seed-202` input!). Cost: **`~2–3 GPU-hours`** on `cloud` (`~5–7 min`/run on RTX 4090).

11. **Silent `4.0 amu` HMR (`hmr_amu=None`) in Earlier Apo MD — `CONFIRMED — ACTION REQUIRED`**
    - **Code proof (`scripts/r2_calibration/run_cloud_md_r2.py:1482–1485`):** When `--hmr` is omitted (`hmr_amu=None`), `hmr_mass` silently defaults to `4.0 * unit.amu` for all `not is_ti` (`apo`) runs!
    - **Disk proof:** All 8 `exh_miner` Batch-1 apo runs (`A0A9X2H4H0_402` / `NAT-SPLIT-94A` + `BLOWOUT-1/2/3`, 310K & 350K) logged **`hmr_amu = 4.0, dt_fs = 2.0`**, and `tier2_apo_replicates.tsv` ran `dt_fs = 4.0` (implicit 4.0 amu HMR). By contrast, `bb08` 50 ns apo (`hmr=False, dt=2.0`) and `w7_L98` 5 ns apo (`hmr_amu=None, dt=2.0`) ran **without HMR**. While 4.0 amu HMR still let `BLOWOUT-1/2/3` explode (`4.75–11.19 Å`), it slows barrier-crossing kinetics and creates an unverified false-pass risk on `NAT-SPLIT-94A` (`5 ns` apo).
    - **Minimal Fix:** Change `run_cloud_md_r2.py:1485` default to `hmr_mass = None` (require explicit `--hmr`), and run `20–50 ns` **no-HMR** apo MD (`310 K` & `350 K`, `dt=2.0 fs`) on `NAT-SPLIT-94A` before synthesis (~1–2 h on 1 RTX 4090).

12. **Track 1 Legacy Single-Model Unrelaxed `packstat` (`0.655/0.604`, `SD=0.0334`) — `CONFIRMED — ACTION REQUIRED`**
    - **Disk proof:** `sprint1_stage1a_summary.tsv` confirms `DN-HP-106A` (`0.655`, `sc=0.763`, `dG=-83.16`) and `DN-HP-106B` (`0.604`, `sc=0.750`, `dG=-84.76`) came from a single unrelaxed AF3 model without `-packstat::oversample 100`. `kd_proxy_n22_per_model.tsv` (`n=22` controls, 110 models) confirms exact mean per-control `packstat` SD = **`0.0334`** (median `0.0320`, max `0.0598`), matching DR's `27.5%` and `1.7%` normal-tail numbers to 1 decimal. (Nuance: FastRelax often shifts `packstat` systematically by `+0.02–0.05`, so unrelaxed values are not even unbiased!)
    - **Minimal Fix:** Run 3-seed FastRelax + `InterfaceAnalyzerMover -packstat::oversample 100` on `DN-HP-106A` & `DN-HP-106B` (`0` GPU, ~10 min CPU on `work`).

---

### 3.4 Why Current Controls Do Not Rule Out Non-Specific Sticky Binding

13. **`decoy_ipSAE` Missing on `N=23` Controls & `NAT-SPLIT-94A` WT — `PARTIALLY TRUE / NUANCED`**
    - **Confirmed on `N=23` controls:** `0/23` benchmark controls have `scr_v2` / `decoy_ipSAE` on disk; the `< 0.30 / < 0.50` threshold is uncalibrated against `Spy003`, `Dog`, and `Snoop`.
    - **REFUTED on `NAT-SPLIT-94A` WT (`A0A9X2H4H0_402`):** DR copied `[MISSING]` from `locked_audit_tables_2026-12-17.md:105` (a dossier-builder omission). On disk, `work:<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/af3_preds/A0A9X2H4H0_402__sel_tag_scr_v2` **already completed (`n=15` models)** and **PASSES cleanly**: `mean = 0.0882`, `max = 0.2386` (margin `+0.6243` below holo `0.7125`!).
    - **Minimal Fix:** Run `scr_v2` on `N=8` cluster-anchor controls (`Spy003`, `Spy001`, `Lemon`, `Dog`, `Snoop`, `Sdy`, `R2`, `3kptN`) to establish empirical decoy baselines (~30 min GPU on `work`).

14. **Same-Model Co-Folding Specificity Limits (Smorodina 2026, Promera 2026, `PMC13437531`) — `PARTIALLY TRUE / NUANCED`**
    - **Literature verification:**
      - **Smorodina et al. (March 2026 *bioRxiv* `10.64898/2026.03.02.709004v1`):** **REAL** (*"Structural Plausibility Without Binding Specificity"*, 106 cognate nanobody–antigen vs 11,342 shuffled pairs across AF3/Boltz-2/Chai-1). **Citation-index bug in DR:** Section 3 cited `[37]` (`MindWalk Blog`) instead of `[38]` (`2026.03.02.709004v1`).
      - **Promera (`[23]`, June 2026):** **REAL**; baseline models score ~0.55–0.64 (incl. `0.56`) AUROC on shuffled nanobody/binder specificity decoys.
      - **`PMC13437531` (`[24]`, *Frontiers in Bioinformatics*):** **REAL**; progressive CDR3 alanine scanning paradoxically *raised* AF3 `ipSAE` because disrupted CDR3 pairs exceeded the PAE cutoff and dropped out of the denominator, leaving rigid framework contacts.
    - **Nuances missed by DR:** (a) Track 1 (`sprint1_stage1a_summary.tsv`) ALREADY passed orthogonal cross-tag decoys (`myc16_ipsae_mean = 0.1546/0.2454`, `spy003_ipsae_mean = 0.0552/0.0867`), and our `tier1_host_integrity.tsv` verified `mean_nontag_ipSAE = 0.027` across `N=695` host-fusion models (`sfGFP`, `MBP`, `IgG1`); (b) 13–16 aa beta-strand tags lack a separate rigid framework to produce the `PMC13437531` CDR3-dropout artifact.
    - **Confirmed gap:** `DN-LIN-*` and `NAT-SPLIT-*` leads have ONLY been checked with same-model AF3 `scr_v2`—never an orthogonal co-folder (`Boltz-2`/`Chai-1`) or cross-cognate/host off-target panel.
    - **Minimal Fix:** Run orthogonal `Boltz-2` or `Chai-1` + cross-cognate tags (`SpyTag003`, `DogTag`, `Myc16`) + `sfGFP`/`MBP` off-target check on final ~6–8 Round-1 nominees (~1–2 GPU-hours on `work`).

15. **Pillar 0 Electrostatic-Patch Gate (`DH150mM`) vs Hydrophobic (PSH/SAP) & Electropositive (PPC) Polyreactivity — `PARTIALLY TRUE / NUANCED`**
    - **Literature verification:** TAP (*PNAS* 2019), PROPHET-Ab (*mAbs* 2025, Ginkgo Bioworks, `N=246` mAbs), and VIBE1 (2025 *bioRxiv*) are all **REAL** and confirm that **hydrophobic patches (PSH/SAP)** and **electropositive patches (PPC)** dominate clinical mAb polyreactivity.
    - **Overstated by DR:** Claiming Pillar 0 screens *only* negative patches is false—we already gate hydrophobicity via `CamSol_min7`, `dyn_hyd_sasa <= 23.0 Å²/res`, and `dyn_max_hyd_patch <= 800 Å²` (`score_v21_pipeline.py:801,855`). Moreover, `DH150mM <= 600 Å²` specifically targets a real de novo artifact (`q = -19` to `-23` super-acidic traps binding cationic scrambled tags).
    - **Confirmed gap:** Our own `p3_solpatch_panel.tsv` ALREADY computed `dh_max_pos_patch_A2` (PPC), `apbs_max_pos_patch_A2`, `A3D_noncleft_max`, and `bindcraft_surf_hyd`—and revealed a nonzero positive patch on `az21` (`366.1 Å²` DH / `1065.5 Å²` APBS vs `0.0 Å²` on `Spy003` and `res3`)—yet **none** of those PPC/static-SAP metrics were ever wired into `score_v21_pipeline.py`!
    - **Minimal Fix:** Wire our already-implemented `dh_max_pos_patch_A2` (PPC) and static `A3D_noncleft_max` / `SAP` checks into `score_v21_pipeline.py` for all Round-1 nominees (`0` GPU, ~15 min CPU).

---

## Prioritized Minimal Fix List (Ordered by Decision Impact)

1. **[IMMEDIATE — `2–3` GPU-h on `cloud`]** Post-patch (`94edf51`) `3 × 2 ns` TI-MD parity audit on `6–10` cluster-anchor controls + `bb08 res3 rep2` post-patch restart (resolves why post-patch `bb08 rep1` failed at `4.50/4.29 Å` with `chiral=1.0`).
2. **[IMMEDIATE — `10` min CPU on `work`]** 3-seed FastRelax + `InterfaceAnalyzerMover -packstat::oversample 100` on `DN-HP-106A` & `DN-HP-106B` (closes Track 1 Rosetta parity debt).
3. **[IMMEDIATE — `5` min code edit]** Delete `L_tag <= 13` `BORDERLINE_REVIEW` carving in `score_v21_pipeline.py`; change `run_cloud_md_r2.py:1485` default from silent `4.0 amu` HMR to `hmr_mass = None`; wire existing `dh_max_pos_patch_A2` (PPC) + static `A3D`/`SAP` checks into Stage-1A.
4. **[PRE-SYNTHESIS — `2–4` GPU-h on `work`/`cloud`]** Run `20–50 ns` **no-HMR** apo MD on `NAT-SPLIT-94A`; run `5-seed` AF3 on borderline `NAT-SPLIT-94A-Tsteer2`; calibrate `scr_v2` on `N=8` anchor controls; run orthogonal `Chai-1`/`Boltz-2` + cross-cognate tags on final ~6–8 Round-1 nominees; expand final Stage-3 TI-MD on synthesis nominees to **`n=5` (`>= 4/5` pass)**.
5. **[PRE-WAVE-9 — `10` min CPU]** Freeze v3.0 cutoffs prospectively with 6-lineage / 8-cluster bootstrap CIs before scoring Wave-9 (`1,024` backbones).
