# Unified `N = 23` Catcher+Tag Benchmark: 5-Axis Mechanistic Experimental Ground Truth

**Date:** 2026-12-15  
**Scope:** All `22` controls in [`xval_panel_n22.tsv`](file://<CONTROL_ROOT>/peptide_tag/scripts/xval_optionA/xval_panel_n22.tsv) plus `ctl_spy002` (`SpyTag002 / SpyCatcher002`, Keeble et al., *Angew. Chem. Int. Ed.* 2017) = **`23` controls total**.  
**Machine-Readable Table:** `work:<DATA_ROOT>/peptide_tag/results/xval_optionA/xval_panel_n23_mechanistic_truth.tsv`  
> **Note (`2026-12-21`):** Primary-literature experimental ground-truth reference; active gate thresholds are governed strictly by `config/gates_v3_0_locked.yaml`.
**Anti-Hallucination Standard:** Every number is directly quote-verified from primary papers (local full-text XML/TXT/PDFs or primary web sources). Where a paper reported only bimolecular `k2` or fixed-timepoint `% yield` without separating `kon`, `Kd`/`koff`, or `kchem`, the unseparated axes are marked **`ND`** explicitly—never inferred or back-calculated.

---

## 1. Axis-by-Axis Experimental Coverage Summary (`N = 23`)

| Mechanistic Axis | Quantitative Measured (`N / 23`) | Verified `0` / Knockout (`N / 23`) | Qualitative / Fixed-Timepoint Only (`N / 23`) | `ND` (`N / 23`) | Key Measured Controls |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`k_on` (`M^-1 s^-1`)** | **2** | 0 | 0 | 21 | `ctl_spy003` (`6.2±0.5e5` WT; `6.8±0.5e5` DA), `ctl_spy002` (`4.2±0.5e5`) |
| **`Kd` (`nM`, non-covalent)** | **2** *(+1 non-cognate SC001-SpyDock)* | 0 | 1 (`ctl_lemon_dead` non-binding) | 20 *(or 19)* | `ctl_spy003` (`21±4 nM` SPR; `3 & 13 nM` kinetic est.), `ctl_spy001` (`200 nM` ITC on `D117A`; `750±50 nM` SpyDock); `ST002+SpyDock` = `73±13 nM` |
| **`k_off` (`s^-1`, non-covalent)** | **1** | 0 | 0 | 22 | `ctl_spy003` (`0.26±0.05` WT; `0.03±0.01` DA intercept / `0.009` & `0.002` chase) |
| **`k_chem` (`s^-1`, unimolecular)** | **1** | 4 *(+1 trace `E77D`)* | 2 (`ctl_lemon` `t<5m`, `ctl_spy001` `t1/2=74s @10uM`) | 16 *(15 if counting `E77D`)* | `ctl_spy003` (`kobs2 = 0.013–0.028 s^-1`, `kobs3 = 0.004 s^-1`); `0` in `E77Q`/`E77A`, `lemon_dead`, `dnipb1`, `snoopjr_dogc` |
| **`k_2` (`M^-1 s^-1`, overall covalent)** | **8** | 6 | 9 *(fixed-timepoint `%` or qualitative)* | 0 *(all 23 characterized)* | Fitted `k2`: `Spy003` (`5.5e5`), `Spy002` (`2.0e4`), `Spy001` (`1.4e3`–`1.7e3`), `Dog` (`760`; loop `850`–`1000`), `Sdy_DANG_short` (`75`), `Dog_R2C` (`30`), `R2` (`3`), `Spy001_SdyTag` (`1.0`) |
| **`Solubility / Expr / Tm / SEC`** | **14** *(with quantitative `Tm`, `mg/L`, `mM`/`mg/mL`, or `SEC/AUC`)* | 2 (`3kptN`, `3phs` = `0` soluble isolated Catcher) | 7 *(soluble qualitative only)* | 0 *(all 23 have expr/sol notes; `Tm` measured for 4 Catchers + 2 intact dnIPBs)* | DSC `Tm`: `Lemon` (`51.2–56.1 C` -> `105.3 C`), `Spy003` (`48.3 C` -> `95.2 C`, SEC-MALS `15.8 kDa`), `Spy002` (`48.4–49.9 C`), `Spy001` (`48.5–48.8 C`, `>110 mg/mL`); `Dog` (`1.8 mM`, `6–8 mg/L`), `R2` (`0.6 mM` ppt, `4 mg/L`), `Sdy` (`~1 mg/L`) |

> **Critical Provenance Correction vs. Prior Notes:**
> 1. **`ctl_spy001_f75v_f92a_i3y`:** Primary paper is **Liu et al., *Chem. Sci.* 2017** (`10.1039/c7sc02686b`, `PMC5627348`), NOT Li 2014 or Khairil Anuar 2019. It reports `14%` yield at `40 uM A_Y-GFP + 80 uM B_VA` (`4 C`, `5 h`, PBS pH 7.4) and `0%` in one-pot (`30/60 uM`), without a fitted `k2` value (`k2` marked `ND`).
> 2. **`ctl_spy001_dN1dC2`:** **Li et al., *J. Mol. Biol.* 2014** (`10.1016/j.jmb.2013.10.021`, `PMC3959856`) solved `ΔN1` (`PDB 4MLS`, crystallized at `34 mg/mL`) and tested `ΔN1ΔC2` (`84 aa`) via 1-min and 10-min reconstitution at `10 uM` (`-0.2%` at 1 min, `p=0.88`; `-10.4%` at 10 min, `p<0.005`), without fitting a separate `k2`.
> 3. **`ctl_spy003_e77q`:** In Keeble et al. *PNAS* 2019 (`Fig. 4B–D`), the tested non-reactive SpyCatcher003 mutant is `E77A` (`SpyCatcher003 EA`); `E77Q` was directly verified to abolish covalent reaction in `SpyCatcher001` (Zakeri 2012; Khairil Anuar 2019 `Fig. 2a`) and `SpyCatcher002` (Keeble 2017 `Fig. 3a`).

---

## 2. Sharpest Single-State Mechanistic Pairs (What Actually Causes Separation)

| Isolated State / Axis | Sharpest Pair(s) | Fixed / Controlled Variables | Perturbed Variable & Measured Shift | Primary Evidence Quote |
| :--- | :--- | :--- | :--- | :--- |
| **`k_chem` (Post-docking induced-fit & amidation)** | **`ctl_spy002` vs `ctl_spy003`** | Identical fold, `Tm` (`48.4` vs `48.3 °C`), and near-identical `k_on` (`4.2±0.5e5` vs `6.2±0.5e5 M^-1 s^-1`, only `1.5×`) | **`k2` jumps `27.5×`** (`2.0e4` -> `5.5e5 M^-1 s^-1`); `Spy003` rigidifies `>50` residues (HDX), narrows DSC FWHM (`13.1 -> 11.0 °C`), and accelerates slow coupled phases (`kobs2 = 0.013–0.028 s^-1`) | Keeble 2019 (`PMC6936558`): *"the faster 003 reaction mainly arises from improvements in the speed of conformational changes coupled to isopeptide bond formation, rather than simply improving how the Tag and Catcher dock in the first place."* |
| **`k_chem` (Triad proton-shuttle geometry)** | **`ctl_spy001` vs `ctl_spy001_e77d`**; **`ctl_spy003` vs `ctl_spy003_e77q`** | Identical fold, soluble expression, and intact binding pocket | **`Glu77 -> Asp77` (`-1 CH2`)** collapses `1.4e3 M^-1 s^-1` to a faint trace band only after `24 h`; **`E77Q`/`E77A`** eliminates proton transfer (`0`) | Khairil Anuar 2019 (`PMC6465384`, Fig. 2a); Keeble 2017 (`PMC5814910`, Fig. 3a); Keeble 2019 (`PMC6936558`, Fig. 4B–D) |
| **`k_chem` (Low-pH / cold catalysis)** | **`Spy003/Spy002` vs `ctl_lemon`** | Same CnaB2 fold & `Lys-Asp+Glu` triad; `apo Tm` `48.3–48.4` vs `51.2–56.1 °C` | `SC003+ST002` gives `6±1%` in `120 min` at `1 uM, pH 2.5, 0 °C`; **`Lemon`** gives **`>60%` in `<5 min`** (`pH 2.5–3.0, 0 °C`) and is even faster at `pH 7.5` | Hammerschmid 2026 (`10.64898/2026.08.26.747387`, Fig. 2b,f,h) |
| **`k_on` / Autoinhibition (C-tail occlusion)** | **`ctl_sdy_dang_long` vs `ctl_sdy_dang_short`** | Identical triad, `I34A` (`DANG`) interface, and `~1 mg/L` expression | Deleting 6 C-terminal `β9` residues (`TLIVGD`) jumps 40-min yield **`26%` -> `73%`** | Tan 2016 (`PMC5082641`, Fig. 2B–C): *"Yields of DANG short and long SdyCatcher constructs were 73 and 26% respectively... possibly via inhibition of SdyTag placement."* |
| **`Kd` / Interface sterics & cavity packing** | **`ctl_sdy_wt_short` vs `ctl_sdy_dang_short`**; **`ctl_spy001` vs `ctl_spy001_sdytag`**; **`ctl_spy001_f75v_f92a_i3y`** | Intact catalytic triad (`Lys-Asp+Glu`) & identical backbone | `I34A` removes clash with `SdyTag Glu119` (`30% -> 73%`); `SC001 Glu34` vs `SdyTag Asp119` causes `320×` selectivity (`322` vs `1.0 M^-1 s^-1`); `F75V/F92A+I3Y` creates cavity (`packing 0.683`, `14%` at 5 h `4 C`, `0%` one-pot) | Tan 2016 (`PMC5082641`, Table 2); Liu 2017 (`PMC5627348`, Fig. 3A, 5C) |
| **`Loop_Sterics` (Terminus vs internal loop)** | **`ctl_spy003` vs `ctl_dog`** | Both `>98%` completion at `25 °C` PBS pH 7.5 | Termini: `Spy003` (`5.5e5`) beats `Dog` (`760`) by `724×`. **Internal loops (`sfGFP Loop A` / `Gre2p Loop B`):** `Spy003` drops `6,000×` (`87`) / `3,500×` (`156`); **`Dog`** stays at **`1,000`** / **`850 M^-1 s^-1`** | Keeble 2022 (`PMC8878318`, Fig. 4–6) |
| **`Solubility / pI` (Colloidal precipitation)** | **`ctl_dog_r2c` vs `ctl_dog`** (`+ ctl_r2`) | Same `RrgA D4` β-hairpin fold + `DogTag` | `R2Catcher_WT` (`pI 6.6`) precipitates at **`0.6 mM`** (`4 mg/L`); negative surface charge (`R2CatcherB`) raises solubility to `>2 mM` (`DogCatcher 1.8 mM`, `6–8 mg/L`) & evolution lifts `k2` `25×` (`30 -> 760 M^-1 s^-1`) | Keeble 2022 (`PMC8878318`, Fig. 1D–E & Methods) |
| **`Kd` / Split pre-organization (Intact vs Split)** | **`ctl_dnipb1_split` & `ctl_dnipb2_split`** | Both intact folds express `>20 mg/L`, monomeric (AUC), `Tm ~85 / >100 °C`, quantitative intact IPB | Split `dnIPB-1` (88 aa, splayed tag) = **`0%`**; split `dnIPB-2` (128 aa, packed tag) = **`~15%`** after `24 h` at `15 uM` in **`1.5 M TMAO`** | Srisantitham & Tezcan 2025 (`10.1021/jacs.5c03319`, Fig. 2, 4, 7) |

---

## 3. Primary Source Inventory Used

1. **Hammerschmid et al., bioRxiv 2026** (`10.64898/2026.08.26.747387`) — local fulltext `10.64898_2026.08.26.747387.txt` (`peer_reviewed_preprint` / `preprint_fulltext`).
2. **Keeble et al., *PNAS* 2019** (`10.1073/pnas.1909653116`, `PMC6936558`) — local XML `Keeble2019_SpyTag003_PMC6936558.xml` (`peer_reviewed_fulltext`).
3. **Keeble et al., *Angew. Chem. Int. Ed.* 2017** (`10.1002/anie.201707623`, `PMC5814910`) — local fulltext `10.1002_anie.201707623.txt` (`peer_reviewed_fulltext`).
4. **Zakeri et al., *PNAS* 2012** (`10.1073/pnas.1115485109`, `PMC3311370`) — verified via `search_web` against PMC3311370 + cross-quoted in Keeble 2019 (`peer_reviewed_fulltext`).
5. **Li et al., *J. Mol. Biol.* 2014** (`10.1016/j.jmb.2013.10.021`, `PMC3959856`) — local fulltext `10.1016_j.jmb.2013.10.021.txt` (`peer_reviewed_fulltext`).
6. **Keeble et al., *Cell Chem. Biol.* 2022** (`10.1016/j.chembiol.2021.07.005`, `PMC8878318`) — local XML `Keeble2022_DogCatcher_PMC8878318.xml` (`peer_reviewed_fulltext`).
7. **Veggiani et al., *PNAS* 2016** (`10.1073/pnas.1519214113`, `PMC4747704`) — local HTML `veggiani_pmc.html` (`peer_reviewed_fulltext`).
8. **Buldun et al., *J. Am. Chem. Soc.* 2018** (`10.1021/jacs.7b13237`) — verified via `search_web` + `Keeble 2022` `Fig. S6` (`peer_reviewed_fulltext`).
9. **Tan et al., *PLOS ONE* 2016** (`10.1371/journal.pone.0165074`, `PMC5082641`) — local fulltext `10.1371_journal.pone.0165074.txt` (`peer_reviewed_fulltext`).
10. **Khairil Anuar et al., *Nat. Commun.* 2019** (`10.1038/s41467-019-09678-w`, `PMC6465384`) — verified via `search_web` against PMC6465384 (`peer_reviewed_fulltext`).
11. **Liu et al., *Chem. Sci.* 2017** (`10.1039/c7sc02686b`, `PMC5627348`) — local fulltext `10.1039_c7sc02686b.txt` (`peer_reviewed_fulltext`).
12. **Srisantitham & Tezcan, *J. Am. Chem. Soc.* 2025** (`10.1021/jacs.5c03319`) — local fulltext `10.1021_jacs.5c03319.txt` + `tezcan_pmc.html` (`peer_reviewed_fulltext`).
13. **Pröschel et al., *PLOS ONE* 2017** (`10.1371/journal.pone.0179740`, `PMC5487036`) — local fulltext `10.1371_journal.pone.0179740.txt` (`peer_reviewed_fulltext`).
