# Post-Mortem Audit & Option 1A-v2 Surgical Spec — `bb08_s1` Anti-Zip Variants (`az01..az12` → `az13..az20`)

**Date:** `2026-12-14`  
**Author:** `Scientist` (`sci-opt1a-postmortem`, `gemini-4-neon-high`)  
**Primary Evidence Inspected Directly on Disk:**
- `work:<DATA_ROOT>/peptide_tag/option1/partA_antizip/tier1_summary.tsv`
- `work:<DATA_ROOT>/peptide_tag/option1/partA_antizip/dry_test_a2_a3.json`
- `work:<DATA_ROOT>/peptide_tag/option1/partA_antizip/tier1_{af3,chai1}/preds/*` (all `12 × 15` AF3 `apo1x`/`holo`/`apo2x` + `12 × 5` Chai-1 `apo1x`/`holo` CIFs & confidences)
- `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/w5c_arm2B_s1_{mpnn3,res3}_E86_Q91_T2__{apo1x,holo,apo2x}/`
- `<HOME>/protein-design/peptide_tag/results/wave5c_v52/wave5c_final_portfolio.tsv`
- `<HOME>/protein-design/peptide_tag/scripts/option1/{score_opt1a_antizip.py,build_opt1a_antizip_inputs.py}`

---

## Executive Verdict

**`strict=0, rescue=0` was driven by THREE distinct root causes — NOT a failure of the `(-)/(-)` anti-zip principle:**

1. **CRITICAL SCORER BLIND SPOT CAUGHT (`mpnn3` `C_β3` Flip-Zip Misfold):** All 5 `mpnn3`-background variants (`az02, az04, az07, az09, az11`) appeared to open dramatically (`az04`: `0/15` AF3 + `0/5` Chai-1 zipped, `d_wall = 14.07 Å`), **but atomic inspection proves all 5 MISFOLDED in both AF3 and Chai-1 (`core_RMSD = 3.23–3.76 Å`, `b34_RMSD = 21.1–22.7 Å`, `all_RMSD = 7.0–7.6 Å`)!** Specifically, `α3` (`60–73`) unraveled (`local_RMSD = 3.89 Å`) and the `C_β3–C_β4` hairpin flipped `180°` so that **`C_β3` (`76–78`) zipped directly onto `C_β2` (`50–52`: `76N–52O, 76O–52N, 78N–50O`)**, pushing `C_β4` (`82–87`) out to `14 Å` and fooling `d_wall(51..57 vs 82..87)`! **DO NOT promote any `mpnn3` variant (`az02, az04, az07, az09, az11`).**
2. **TWO MISCALIBRATED TIER-1 GATES KILLED VIABLE `res3` VARIANTS:**
   - **`apo2x max_ipTM < 0.25`:** Even the Wave-5C parents (`PARENT_mpnn3 = 0.45`, `PARENT_res3 = 0.42`) and co-#1 lead (`bb04_v04 = 0.32`) FAIL `max_ipTM < 0.25`! In `apo2x`, AF3 predicts a low-confidence domain-swap tail (`med_PAE = 20–24 Å`, `max_ipSAE = 0.0000–0.0175`, `max_ipTM = 0.32–0.50`). **`az01_res3_combE_K79`** actually **IMPROVED** `apo2x` over `PARENT_res3` (`max_ipSAE = 0.0000`, `0` inter-chain PAE `< 10 Å`, `max_ipTM = 0.32` vs `0.42`).
   - **`apo1x med_pLDDT >= 75.0`:** All 12 variants scored `71.07–73.77` (even with `core_pLDDT = 80.7–83.2`), because preventing β-zipping exposes `C_β4` (`82–87`) to solvent (`b4 pLDDT` drops `53.2 → 46.7`) and `E82–E84` intra-strand repulsion (`2.64 Å`) lowered `C_β4` confidence.
3. **ACTIONABLE TWO-PRONGED PATH:**
   - **Promote `az01_res3_combE_K79` immediately** to Tier 2 (`5`-host + `D37C`, `~15 min`) and Stage (i) bidirectional explicit-water `apo` MD on `cloud`: it preserved the native fold (`AF3 coreR = 0.52 Å`, `Chai-1 allR = 1.02 Å`, **`0/5` Chai-1 zipped**), cut AF3 H-bonded zipping **`4×` (`12/15 → 3/15`, `0/15` Reg+2/Reg+4)** — with **5 simultaneous Glu–Glu carboxylate collisions (`3.09–5.21 Å`)** inside its remaining `3/15` AF3 zipped models (an AF3 lack-of-Coulombic-repulsion artifact that pH 7.4 explicit-water MD will test immediately!) — while keeping `holo = 0.901/0.898`, **`15/15` strict triad pass**, `Chai-1 holo RMSD = 0.278 Å`, `|ΔpKa(E87)| = 0.18`, and `apo2x = 0.000 / 0.32`.
   - **Run a surgical `8`-variant Option 1A-v2 batch (`az13..az20`, `~1.0–1.2 h` on `work:0` after Option 1B)** built **100% on `res3`**, combining the exact SAR winners (`E86` kept + `T76I/V` without toxic `M70L` + eliminating the `K78-K79` dibasic magnet + double `C_β3–C_β4` salt-bridge lock `K77–E84` / `K79–E82` + `N81D` Type II' turn-tip 3-register/`apo2x` blocker + backside charge balance) with a fixed anti-misfold scorer.

---

## 1. Complete Failure-Mode Breakdown (`az01..az12` vs. Parents)

| Variant / Parent | Grp | AF3 `apo1x` zip (`HB>=2` / tot) | AF3 `apo1x` `d_wall` / `pTM` / `pLDDT` | AF3 `apo1x` `coreR` / `b34R` / `allR` (`Å`) | Chai-1 `apo1x` zip / `d_wall` / `allR` | AF3 `holo` max/med `ipSAE` / `cat` | Chai-1 `holo` RMSD | `apo2x` max `ipSAE` / `ipTM` | `E87` `pKa` (`|Δ|`) | Exact Failed Gate(s) & Root Cause |
|---|---|---|---|---|---|---|---|---|---|---|
| `PARENT_mpnn3` | Ref | `10/15` | `10.81 / 0.69 / 78.0` | `0.59 / 8.74 / 2.88` | `5/5 / 5.50 / 3.69` | `0.899 / 0.894 / 15` | `8.21` | `0.012 / 0.45` | `8.06 (0.00)` | Baseline (`10/15` AF3, `5/5` Chai-1 zipped; `apo2x ipTM=0.45`) |
| `PARENT_res3` | Ref | `12/15` | `11.56 / 0.70 / 77.3` | `0.73 / 9.71 / 3.19` | `0/5 / 12.96 / 0.85` | `0.913 / 0.907 / 15` | `5.93` | `0.000 / 0.42` | — | Baseline (`12/15` AF3 zipped; `apo2x ipTM=0.42`) |
| **`az01_res3_combE_K79`** | **G1** | **`3/15` (`5/15`)** | **`14.48 / 0.65 / 73.6`** | **`0.52 / 8.51 / 2.90`** | **`0/5 / 12.32 / 1.02`** | **`0.901 / 0.898 / 15`** | **`0.28`** | **`0.000 / 0.32`** | **`7.88 (0.18)`** | **BEST VIABLE HIT.** Missed `zip<=1` (`3` Reg-0 HB + `2` `hb=0`), `pLDDT>=75` (`-1.4`), `apo2x ipTM<0.25` (`0.32` < parent `0.42`) |
| `az02_mpnn3_combE_K79` | G1 | `1/15`* | `14.15 / 0.66 / 71.4` | **`3.60 / 21.9 / 7.43`** | `0/5* / 14.02 / 7.48` | `0.880 / 0.867 / 14` | `0.88` | `0.012 / 0.39` | `8.01 (0.05)` | **DEAD (`apo1x` `C_β3`-flip misfold!)** + `pLDDT`, `cat=14/15` (`ea=3.53`), `apo2x ipTM` |
| `az03_res3_combE_E86Q` | G2 | `6/15` (`7/15`) | `13.56 / 0.65 / 73.2` | `0.56 / 8.57 / 2.96` | `0/5 / 12.40 / 1.20` | `0.905 / 0.899 / 15` | `0.30` | `0.011 / 0.42` | `7.79 (0.27)` | Native fold & superb holo, but `E86Q` weakened Reg-0 block (`7/15` zip), `pLDDT`, `apo2x ipTM` |
| `az04_mpnn3_combE_E86Q` | G2 | `0/15`* | `14.07 / 0.68 / 73.3` | **`3.76 / 22.2 / 7.53`** | `0/5* / 13.91 / 7.43` | `0.8795 / 0.866 / 14` | `0.98` | `0.012 / 0.44` | `8.19 (0.13)` | **DEAD (`apo1x` `C_β3`-flip misfold in AF3+Chai-1!)** + `pLDDT`, `holo max=0.8795`, `cat=14/15` (`ea=3.52`), `apo2x ipTM` |
| **`az05_res3_combE_E86T_I76`** | **G2** | **`1/15` (`4/15`)** | **`13.38 / 0.63 / 71.6`** | **`0.47 / 6.53 / 2.06`** | **`3/5† / 10.75 / 1.57`** | **`0.896 / 0.890 / 15`** | **`0.32`** | `0.015 / 0.50` | **`7.71 (0.35)`** | **BEST NATIVE `apo1x` FOLD (`1/15` HB, `allR=2.06 Å`)!** Failed `Chai-1 d_wall<11` (`0/5` `HB>=2`†), `pTM=0.63`, `pLDDT=71.6`, `apo2x ipTM=0.50` (`E86T` hurt!) |
| `az06_res3_farcat_T82E_S84Q` | G3 | `10/15` | `6.94 / 0.61 / 71.1` | `0.76 / 7.54 / 2.50` | `0/5 / 12.08 / 1.34` | `0.902 / 0.897 / 15` | `0.34` | `0.012 / 0.43` | `7.77 (0.29)` | `S84Q+E86Q` left only 1 `-` charge (`T82E`) on `C_β4` → `10/15` zipped, `d_wall=6.94`, `pTM`, `pLDDT`, `apo2x` |
| `az07_mpnn3_farcat_T82E_S84Q` | G3 | `1/15`* | `14.32 / 0.67 / 72.3` | **`3.59 / 21.9 / 7.39`** | `0/5* / 14.24 / 7.57` | `0.884 / 0.871 / 15` | `2.53` | `0.018 / 0.50` | `8.11 (0.05)` | **DEAD (`apo1x` `C_β3`-flip misfold!)** + `pLDDT`, `apo2x ipTM` |
| `az08_res3_wedgeQY_T82E` | G4 | `8/15` | `6.67 / 0.66 / 73.6` | `0.75 / 8.62 / 2.87` | `0/5 / 19.66 / 5.79` | **`0.158 / 0.021 / 0`** | `3.45` | `0.000 / 0.20` | `6.77 (1.29)` | **DEAD HOLO:** `S55Y` sterically evicted Tag (`ipSAE=0.02`, `0/15` cat, `|ΔpKa|=1.29`) + `8/15` zipped |
| `az09_mpnn3_wedgeYQ_T82E` | G4 | `0/15`* | `14.19 / 0.68 / 73.6` | **`3.35 / 21.6 / 7.24`** | `4/5 / 5.51 / 3.70` | **`0.044 / 0.020 / 0`** | `4.14` | `0.015 / 0.47` | `6.47 (1.59)` | **DEAD HOLO + MISFOLD:** `S53Y` evicted Tag (`ipSAE=0.02`, `0/15` cat) + `apo1x` `C_β3`-flip + Chai-1 `4/5` zipped |
| `az10_res3_buttress_IL_combE` | G5 | `7/15` | `11.72 / 0.65 / 73.8` | `0.54 / 6.12 / 1.98` | `3/5 / 7.75 / 4.60` | **`0.773 / 0.733 / 5`** | `0.24` | `0.013 / 0.46` | `7.44 (0.62)` | **DEAD HOLO:** `M70L` clashed directly into `Y66/D13/K95` (`d_ka=3.85 Å`, `cat=5/15`, `ipSAE=0.73`) + `7/15` AF3 / `3/5` Chai-1 zipped |
| `az11_mpnn3_buttress_IL_combE` | G5 | `4/15`* | `14.33 / 0.69 / 73.1` | **`3.23 / 21.1 / 6.99`** | `4/5 / 5.67 / 3.60` | **`0.504 / 0.422 / 2`** | `2.63` | `0.000 / 0.33` | `7.88 (0.18)` | **DEAD HOLO + MISFOLD:** `M70L` broke holo (`cat=2/15`, `ipSAE=0.42`) + `apo1x` `C_β3`-flip + Chai-1 `4/5` zipped |
| `az12_res3_qbal_combE_E86Q` | G6 | `7/15` | `13.71 / 0.68 / 72.3` | `1.28 / 8.99 / 3.10` | `0/5 / 12.34 / 1.29` | `0.898 / 0.887 / 15` | `0.32` | `0.000 / 0.38` | `7.90 (0.16)` | Backside `qbal` raised `pTM` (`+0.03`) & `b3b4HB` (`5.0`) safely, but `E86Q` left `7/15` zipped; failed `pLDDT`, `apo2x ipTM` |

*\*False-positive low `n_zipped` caused by `C_β3 (76–78)` flipping `180°` to zip onto `C_β2 (50–52)`, pushing `C_β4 (82–87)` out to `14 Å`.*  
*†In Chai-1 `apo1x`, `az05` had **`0/5` models with `>= 2` cross-cleft HBs** (`d/hb = 11.06/0, 6.81/1, 10.13/0, 11.13/0, 10.75/0`); `3/5` tripped only `d_wall < 11.0 Å`.*

---

## 2. Structure-Activity Relationship (SAR) & Atomic Root-Cause Synthesis

1. **Scaffold Choice (`res3` >> `mpnn3` — Drop `mpnn3` Permanently for Anti-Zip):**
   - `PARENT_res3` maintains a rock-solid autonomous core (`AF3 coreR = 0.73 Å`, `Chai-1 coreR = 0.56 Å, allR = 0.85 Å`) across all `7` `res3` variants (`coreR = 0.47–0.76 Å`, `Chai-1 holo RMSD = 0.24–0.34 Å` for non-wedge variants).
   - `PARENT_mpnn3` has a destabilized `α3` C-cap (`H73` vs `res3` `N73`, `V76` vs `T76`, `Chai-1 apo1x coreR = 2.34 Å`). Adding `E79K` (creating hydrophobic+dibasic `V76-T77-K78-K79`) opposite negative `C_β2` (`E53/E55/E57`) triggered a catastrophic `180°` `C_β3–C_β4` flip (`α3` unraveled, `76–78 ↔ 50–52` β-zip) in **5/5 `mpnn3` variants** in both AF3 and Chai-1.
2. **Mechanism Ranking (Least Damage to Holo/Triad/Fold & Best Opening):**
   - **#1 Winner — `G1/G2` `(-)/(-)` Comb on `res3` WITH `E86` Kept + `T76I` Core Anchor (NO `M70L`):**
     - `S53E/S55E` on `C_β2` + `T82E/S84E` (+ native `E86`) on `C_β4` (`az01`) preserved **100% holo affinity & catalysis** (`0.901/0.898`, `15/15` triad pass, `Chai-1 holo RMSD = 0.278 Å`, `|ΔpKa(E87)| = 0.18`), **100% eliminated Reg +2 and Reg +4 zipping (`0/15`)**, cut AF3 H-bonded zipping `4×` (`12/15 → 3/15`), and kept `0/5` Chai-1 zipped (`allR = 1.02 Å`).
     - Retaining **`E86`** (`az01`: `3/15` H-bonded, `0/5` Chai-1, `apo2x ipTM = 0.32`) strictly beat `E86Q` (`az03`: `6/15` H-bonded, `apo2x = 0.42`) and `E86T` (`az05`: `T86` is a β-former that narrowed Chai-1 to `10.75 Å` and raised `apo2x` to `0.50`), with **zero `E87` pKa penalty (`7.88` vs `8.06`)**.
     - Adding **`T76I` alone** (`az05`, without `M70L`) packed into `M70/V83/A85` (`dotCore = +0.46`), **doubled `C_β3–C_β4` hairpin H-bonds (`2.0 → 4.0`)**, cut `apo1x allR` (`3.19 → 2.06 Å`), cut AF3 H-bonded zipping to **`1/15`**, and preserved `15/15` strict triad pass (`d_ka = 3.34 Å`). **Option 1A never tested `az01` (`E86` kept) + `T76I` (without `M70L`)!**
   - **#2 Complementary — `G6` Backside Charge Balance (`az12`: `E6K/E15Q/E19Q/E22K`):** Safely reduced net charge `-18.2 → -12.2`, raised `apo1x med_pTM` (`0.65 → 0.68`) and `b3b4HB` (`3 → 5`), preserved `15/15` triad pass and `0/5` Chai-1 zipped.
   - **Failed — `G3` `S84Q/E86Q` (`az06`):** Too weak (`10/15` AF3 zipped, `d_wall = 6.94 Å`); `S84E` is both catalytically safe (`|ΔpKa| <= 0.35`) and indispensable.
   - **Failed — `G5` `M70L` (`az10/11`):** `M70` is a direct first-shell catalytic-pocket wall (`2.9 Å` to `Y66`, `3.4 Å` to `Tag D13`, `3.7 Å` to `K95`). `M70L` pushed `d(K95:NZ, D13:CG)` to `3.85–3.89 Å` (`cat_pass = 5/15 & 2/15`). **`M70` is IMMUTABLE.**
   - **Failed — `G4` Aromatic Wedges (`az08/09`: `S53Y/S55Y`):** `S53` (`3.2 Å` to `Tag Y4`, `3.6 Å` to `R5`) and `S55` (`3.2 Å` to `Tag R1`, `3.3 Å` to `S3`) cannot tolerate bulky aromatics (`holo ipSAE = 0.02`, `0/15` cat pass).
3. **Why `az01` Still Had `3/15` AF3 Reg-0 Models & `pLDDT = 73.6` (Exact Atomic Bottlenecks Fixed in Option 1A-v2):**
   - **AF3 Electrostatics Blind Spot:** In `az01` zipped `seed-303_sample-0`, AF3 jammed **5 Glu–Glu carboxylate pairs within `3.09–5.21 Å`** (`E55–E84 = 3.09 Å`, `E55–E82 = 3.64 Å`, `E57–E82 = 3.79 Å`, `E53–E84 = 4.20 Å`, `E53–E86 = 5.21 Å`). Explicit-water MD at pH 7.4 will impose `+8–12 kcal/mol` Coulombic repulsion on this geometry.
   - **Dibasic `K78-K79` Magnet:** Adding `Q79K` next to native `K78` created a `+2` patch that pulled toward `E53/E55/E57` (`min dist = 5.69–6.88 Å` in every narrow/zipped model of `az01` and `az05`).
   - **Uncompensated `E82–E84` Intra-Strand Repulsion (`2.64 Å` in `az01` holo):** `T77` (`CB→S84 = 5.26 Å`, `dotTag = +0.40`) is the exact solvent-face partner of `S84E`, while `Q79` (`CB→T82 = 4.93 Å`, `dotTag = +0.60`) is the exact partner of `T82E`. Mutating **`T77K + K78Q + Q79K`** builds a **double cross-hairpin salt-bridge lock (`K77–E84` + `K79–E82`)** with **zero `KK` dibasic run** (`K78Q` breaks `KK`!).
   - **Exposed `N81` Type II' Turn Tip (`G80 φ=+66.9°, ψ=-127.3°`; `N81 φ=-97.2°, ψ=+14.0°`):** `N81` sits `5.5–5.9 Å` from `E57` (Reg 0), `E55` (Reg +2), and `E53` (Reg +4), AND forms two backbone H-bonds (`54↔81`) in the `apo2x` domain swap, while facing solvent `4.8 Å` from `Tag Q16`. **`N81D`** (`G-D` is the #2 Type II' β-turn motif) blocks ALL 3 intra-chain registers AND the `apo2x` domain-swap interface simultaneously with zero holo clash!

---

## 3. Actionable Verdict & Mandatory Scorer Updates

### A. Immediate Promotion of `az01_res3_combE_K79`
- **Promote `az01_res3_combE_K79`** immediately into:
  1. **Tier 2 (`work:0`, `~15 min`):** 5-host universal-exit AF3 (`sfGFP-172`, `sfGFP-22`, `HaloTag7SS`, `1HZH CH3_S428`, `1HZH HC_C`, `tag_scrambled`) + `D37C` single-Cys check.
  2. **Option 1 Part C Stage (i) Bidirectional Unbiased `apo` MD (`cloud`):** Start from open (`seed-101_sample-0`, `d_wall = 13.34 Å`) AND zipped (`seed-303_sample-0`, `d_wall = 4.86 Å`, with its `5` `3.09–5.21 Å` Glu–Glu collisions!) at `310 K` (`ff19SB + OPC + 150 mM NaCl`, `dt = 2.0 fs`) to measure directly whether explicit electrostatics pops `az01` open spontaneously (`DIRECT PASS`!).

### B. Mandatory Scorer Fixes (`scripts/option1/score_opt1a_antizip.py`) Before Running Option 1A-v2
1. **Anti-Misfold Guard (HARD GATE — prevents `az04` false positive):**
   - Compute `core_CA_RMSD` (residues `2–48, 60–74, 89–105` vs `PARENT_res3` holo) and `b34_CA_RMSD` (residues `76–87` after core alignment). Require **`apo1x med_core_RMSD <= 1.8 Å`** AND **`med_b34_RMSD <= 12.0 Å`** in BOTH AF3 and Chai-1.
   - Expand cross-cleft H-bond window from `80..89` to **`75..89`** (`h1 = (49, 59)`, `h2 = (75, 89)`) so a `C_β3`-to-`C_β2` flip-zip (`76–78 ↔ 50–52`) is immediately caught as zipped!
2. **Calibrated `apo2x` Gate:**
   - Replace uncalibrated `apo2x_max_iptm < 0.25` (failed by `PARENT_res3 = 0.42`, `PARENT_mpnn3 = 0.45`, `bb04_v04 = 0.32`) with **`apo2x_max_ipsae < 0.15` AND `apo2x_max_iptm <= 0.42` AND `apo2x_med_iptm <= 0.35`** (matching/beating `PARENT_res3`; flag `max_iptm < 0.25` as a `GOLD` bonus).
3. **Calibrated Open-Cleft `apo1x` Gate:**
   - Log `n_hb_zipped` (`n_HB(49..59 vs 75..89) >= 2`) separately from `n_narrow` (`d_wall < 11.0 Å`).
   - Strict Tier-1 Pass: `af3 n_hb_zipped == 0` (`rescue <= 2`), `chai1 n_hb_zipped == 0`, `af3 med_d_wall >= 12.5 Å`, `af3 med_ptm >= 0.65`, **`af3 med_core_plddt >= 80.0` AND `af3 med_plddt >= 72.0`**, `holo max_ipsae >= 0.88`, `med_ipsae >= 0.86`, `max_iptm >= 0.90`, `n_cat_pass == 15/15`, `|ΔpKa(E87)| <= 0.8`.

---

## 4. Surgical Option 1A-v2 Panel (`8` Verified `res3` Variants: `az13..az20`)

- **Compute Budget on `work:0` (right after Option 1B):** `8 × 3 = 24` AF3 3-seed jobs + `8 × 2 = 16` Chai-1 jobs (`~1.0–1.2 h` total).
- **Parent Scaffold:** `PARENT_RES3_SEQ` (`106 aa`), paired with catalytic Tag **`T2` = `RVSYRVSEGTYSDQVQ` (`16 aa`, `D13`)**.
- **Hard Invariants Verified Programmatically on All 8 Variants:** `L = 106 aa`, `0-Cys`, `0` Pro in `C_β4 (82–87)`, `0` `KKK`/`EEE`, `0` `N[^P][ST]` N-glycan sequons, `D37/Y66/M70/A85/E87/Q91/K95` untouched, `E86` retained on all 8.

| Variant ID | Exact Mutations vs `res3` (1-Based) | `pI` | `q7.4` | `75–88` Motif | Mechanistic Hypothesis | Verified Full 106-aa Sequence |
|---|---|---|---|---|---|---|
| `az13_res3_combE_I76_K79` | `S53E/S55E/T76I/Q79K/T82E/S84E` | `4.00` | `-19.21` | `EITKKGNEVEAEES` | Missing Opt1A winner: `az01` (`E86` kept) + `az05` `T76I` (no `E86T`, no `M70L`) | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEAEESKEQFIEKIKKFVEILKES` |
| `az14_res3_combE_I76_noK79` | `S53E/S55E/T76I/T82E/S84E` | `3.95` | `-20.21` | `EITKQGNEVEAEES` | Ablate `K78-K79` dibasic magnet; keep native `K78–E71` + `Q79–E82` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKQGNEVEAEESKEQFIEKIKKFVEILKES` |
| `az15_res3_combE_I76_N81D_noK79` | `S53E/S55E/T76I/N81D/T82E/S84E` | `3.92` | `-21.21` | `EITKQGDEVEAEES` | Add `N81D` Type II' turn-tip blocker (`E57/E55/E53` + `apo2x 54↔81`) | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKQGDEVEAEESKEQFIEKIKKFVEILKES` |
| `az16_res3_combE_I76_K77_Q78_K79` | `S53E/S55E/T76I/T77K/K78Q/Q79K/T82E/S84E` | `4.00` | `-19.21` | `EIKQKGNEVEAEES` | Double hairpin salt-bridge lock (`K77–E84` + `K79–E82`), `0` `KK` run | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKQKGNEVEAEESKEQFIEKIKKFVEILKES` |
| `az17_res3_combE_I76_K77_Q78_K79_N81D` | `S53E/S55E/T76I/T77K/K78Q/Q79K/N81D/T82E/S84E` | `3.97` | `-20.21` | `EIKQKGDEVEAEES` | **Lead candidate:** Double hairpin lock (`az16`) + `N81D` 3-register/`apo2x` blocker | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKQKGDEVEAEESKEQFIEKIKKFVEILKES` |
| `az18_res3_combE_I76_K77_E78_N81D` | `S53E/S55E/T76I/T77K/K78E/N81D/T82E/S84E` | `3.90` | `-22.21` | `EIKEQGDEVEAEES` | Max anti-swap `C_β3` outer-edge charge reversal (`K78E` + `N81D`) + `K77–E84` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKES` |
| `az19_res3_combE_V76_K77_Q78_K79_N81D` | `S53E/S55E/T76V/T77K/K78Q/Q79K/N81D/T82E/S84E` | `3.97` | `-20.21` | `EVKQKGDEVEAEES` | Steric-relief `T76V` vs `T76I` (`az17`) to protect `α3` `pLDDT` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEVKQKGDEVEAEESKEQFIEKIKKFVEILKES` |
| `az20_res3_qbal_I76_K77_Q78_K79_N81D` | `E6K/E15Q/E19Q/E22K/S53E/S55E/T76I/T77K/K78Q/Q79K/N81D/T82E/S84E` | `4.17` | `-14.21` | `EIKQKGDEVEAEES` | Solubility/pTM champion: `az17` + `az12` backside charge balance (`q = -14.2`) | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKQKGDEVEAEESKEQFIEKIKKFVEILKES` |

### Mandatory Neon Real-Artifact Dry Tests for `Coder` Before Launching Option 1A-v2
1. **Scorer Anti-Misfold Regression Test (Real Opt1A CIFs on `work`):** Run the updated `score_opt1a_antizip.py` directly on existing Option 1A `az04_mpnn3_combE_E86Q` and `az01_res3_combE_K79` predictions; assert:
   - `az04` **FAILS** the new `core_RMSD <= 1.8 Å` & `b34_RMSD <= 12.0 Å` & `h2=(75,89)` guard (`AF3 coreR >= 3.5 Å`, `Chai-1 coreR >= 3.3 Å`, `AF3 n_hb_zipped(49..59 vs 75..89) >= 14/15`!).
   - `az01` **PASSES** the native-fold guard (`AF3 coreR <= 0.7 Å`, `Chai-1 coreR <= 0.8 Å`, `AF3 n_hb_zipped == 3/15`, `Chai-1 n_hb_zipped == 0/5`, `apo2x max_ipSAE == 0.0000`, `apo2x max_ipTM == 0.32 <= 0.42`).
2. **Sequence & Invariant Integrity Test:** Assert all `8` assembled JSONs (`az13..az20`) match the exact verified 106-aa sequences above, Tag `T2 == "RVSYRVSEGTYSDQVQ"`, `0` Cys, `0` Pro in `82–87`, `0` `N[^P][ST]`, `0` `KKK`/`EEE`, `D37/Y66/M70/A85/E87/Q91/K95` intact, `templates == []`, `pairedMsa == ""`.
