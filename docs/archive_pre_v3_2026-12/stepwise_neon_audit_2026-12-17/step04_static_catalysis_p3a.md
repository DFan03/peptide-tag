# Step 4 Hostile-Forensic Audit: Static Catalytic Pre-Screening (`Pillar 3A`)

**Auditor / Step Team-Leader:** `step4-catalysis` (`gemini-4-neon-high`)  
**Date:** `2026-12-17`  
**Scope:** Strictly Step 4 (`Pillar 3A`: `PROPKA3` 3-seed coupled dyad, `cycA`, `pKAI`, `3D-RISM`, and soft vacuum `AIMNet2`).  
**Reproducible Verification Suite:** [`tests/stepwise_audit_2026-12-17/test_step04_static_catalysis_p3a.py`](file://<CONTROL_ROOT>/peptide_tag/tests/stepwise_audit_2026-12-17/test_step04_static_catalysis_p3a.py)  
**Run Command (on `work` CPU, zero GPU touch):**  
`OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 <DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python <DATA_ROOT>/tmp/step4_pytest_audit/test_step04_static_catalysis_p3a.py`  
**Test Execution Summary:** **`7/7` real-artifact tests `PASSED`** (`T01–T05` verified in `68 s` with `OMP_NUM_THREADS=1`, `T06–T07` verified in `2 s`).  
**Primary Files Audited:**
- [`scripts/r1_final_sprints/score_v21_pipeline.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r1_final_sprints/score_v21_pipeline.py) (`:354–580`, `:587–785`, `:1029–1065`)
- [`scripts/r1_final_sprints/run_stage1a_v21_batch.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r1_final_sprints/run_stage1a_v21_batch.py) (`:128–158`, `:201–218`)
- [`scripts/xval_sota/run_p1_water_xval.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/xval_sota/run_p1_water_xval.py) (`:253–358`)
- [`scripts/xval_sota/run_p4_pka_mlip_xval.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/xval_sota/run_p4_pka_mlip_xval.py) (`:93–222`)
- `work:<DATA_ROOT>/miniforge3/envs/qm_dft/lib/python3.11/site-packages/propka/iterative.py` (`:56–203`)
- Real data on `work`: `v21_net_reliability_k2.tsv` (`N = 23`), `v21_propka_seq_aux_n23.json`, `p1_water_panel.tsv`, `p4_pka_panel.tsv`, `p4_aimnet_aimnet2.tsv`, `contenders_extra_metrics_2026-12-17.json`, `stage1a_v21_*.json`, and raw AF3 3-seed CIFs for all `23` controls & active finalists.

---

## Executive Verdict: **`NEEDS_FIX`** (`4` P0 Blocking Bugs, `3` P1 High Biophysical Upgrades, `2` P2 Cleanups)

> **Bottom Line:** Upgrading to `run_propka_3seed_v30` and demoting vacuum `AIMNet2` to a soft flag solved two real false-veto failures (`w8_L104_48_s5_Y66F` PROPKA3 label-swap and `A0A9X2H4H0_402` vacuum collapse), **but introduced/exposed 4 blocking code & scoring bugs**:
> 1. **Verified `DEAD/FAIL` mutant `ctl_spy001_e77d` now FALSELY PASSES `run_propka_3seed_v30`** (`pka_dyad_high_med = 6.569`, `dpka = 3.168 <= 3.5` -> `propka_v30_pass = True`) `[TEST-CONFIRMED]`.
> 2. **Unconditional `max(pKa_E, pKa_D)` lacks coupling/identity verification:** `_PROPKA_SUBPROC_CODE` (`:363–369`) & `check_cat_comp_v21` (`:555–580`) accept mis-indexed `LYS` as `asx_ref` (`ctl_snoopjr_dogc_bad` `pka_asx = 10.794`), and `max(pKa_E, pKa_D)` passes `Y66`-spectator-poisoned `w8_L104_310x_48_s5_WT` (`9.324`, `pka_acid_span = 5.927` fake unswapped span) `[TEST-CONFIRMED]`.
> 3. **Silent `AIMNet2` schema + OpenMP thrash bugs:** `run_aimnet2_v21` (`:756–762`) omits `"nh_ok"` so `run_stage1a_v21_batch.py:208` logs `am_nh_ok = False` on **100%** of candidates, AND omits `OMP_NUM_THREADS=1` (`:780–783`), causing **66-core (`6639%` CPU) OpenMP thrashing** (`>144 s` vs `58 s` single-threaded) `[TEST-CONFIRMED]`.
> 4. **`3D-RISM <= 0.65` and `pKAI` are 100% UNWIRED in `score_v21_pipeline.py` & `run_stage1a_v21_batch.py`**, allowing flooded `w8_L104_Y66F_pol_s4` (`3D-RISM = 1.46`) to pass Stage-1A `p3a_ok` `[TEST-CONFIRMED]`.

---

## 1. Benchmark & Finalist Evidence Table (`run_propka_3seed_v30`, Real 3-Seed `[101, 202, 303]` AF3)

*(Note: `ctl_dips_s2a` and `ctl_dnipb3_split` are NOT in the locked `N = 23` panel on `work` — `xval_tier1/af3_preds/` holds `af3_holo_dnipb1` and `af3_holo_dnipb2` only. `ctl_spy002` has no `af3_holo_spy002` dir under `xval_tier1/af3_preds/` and was scored via `v21_propka_seq_aux_n23.json`.)*

| System | Chem | Tier / Status | `dyad_hi` | `dyad_lo` | `pKa_E` (raw) | `pKa_K` | `intA` | `intE` | `cycA` | `dpka` (`K-hi`) | `span` (raw E) | `3D-RISM` | `pKAI_E` | `v30_ok` | `overb` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|
| **`ctl_spy003`** | Lys-Asp | GOOD (`5.5e5`) | `7.795` | `4.092` | `7.795` | `9.788` | `6.840` | `6.800` | `1.915` | `1.993` | `2.009` | `0.0000` | `5.320` | **True** | False |
| **`ctl_lemon`** | Lys-Asp | GOOD (fast) | `7.327` | `4.079` | `7.327` | `9.873` | `6.172` | `6.739` | `2.803` | `2.546` | `1.932` | `0.0000` | `5.882` | **True** | False |
| **`ctl_spy001`** | Lys-Asp | GOOD (`1.4e3`) | `7.813` | `3.935` | `7.813` | `9.831` | `6.608` | `6.791` | `2.273` | `2.018` | `0.201` | `0.0000` | `6.556` | **True** | False |
| **`ctl_spy001_dN1dC2`** | Lys-Asp | GOOD | `7.415` | `3.768` | `7.415` | `9.969` | `6.287` | `6.316` | `3.032` | `2.554` | `0.106` | `0.0000` | `6.520` | **True** | False |
| **`ctl_dog`** | Lys-Asn | GOOD (`760`) | `6.908` | `nan` | `6.908` | `7.383` | `nan` | `8.015` | `nan` | `0.475` | `0.221` | `0.0000` | `3.616` | **True** | False |
| **`ctl_snoop`** | Lys-Asn | MID (TMAO) | `7.185` | `nan` | `7.185` | `7.632` | `nan` | `8.279` | `nan` | `0.447` | `0.279` | `0.0000` | `4.584` | **True** | False |
| **`ctl_snoopjr_snoopc`** | Lys-Asn | MID | `7.217` | `nan` | `7.217` | `7.715` | `nan` | `8.112` | `nan` | `0.498` | `0.234` | `0.0000` | `4.518` | **True** | False |
| `ctl_sdy_dang_short` | Lys-Asp | SLOW (`75`) | `7.612` | **`5.519`** | `7.612` | `11.032` | `6.403` | `6.234` | `2.790` | `3.420` | `0.534` | `0.0275` | `7.078` | False | False |
| **`ctl_spy001_e77d`** | Lys-Asp | **DEAD/FAIL** | **`6.569`** | `4.706` | `6.569` | `9.737` | `6.196` | `5.872` | `2.749` | **`3.168`** | `1.624` | `0.0000` | **`4.072`** | **TRUE (FP!)** | False |
| `ctl_dnipb2_split` | Lys-Asn | BAD_Cat | `5.005` | `nan` | `5.005` | `8.730` | `nan` | `6.364` | `nan` | `3.725` | `1.201` | `0.1869` | `2.256` | False | False |
| `ctl_dnipb1_split` | Lys-Asn | BAD_Cat | `4.671` | `nan` | `4.671` | `10.041` | `nan` | `5.895` | `nan` | `5.370` | `0.323` | `2.4108` | `2.500` | False | False |
| `ctl_snoopjr_dogc_bad` | Lys-Asn | DEAD (A:12=K) | `7.332` | **`10.794`** | `7.332` | `10.964` | `7.942` | `7.278` | `nan` | `3.632` | `0.893` | `4.7209` | `2.480` | False | False |
| **`bb08_res3`** | Lys-Asp | Active (106aa) | `7.403` | `4.610` | `7.403` | `10.811` | `7.643` | `7.643` | `1.670` | `3.408` | `0.502` | `0.619*` | — | **True** | False |
| **`bb08_az21`** | Lys-Asp | Active (106aa) | `7.625` | `4.537` | `7.625` | `10.866` | `7.608` | `7.764` | `1.664` | `3.241` | `0.260` | `<0.52*` | — | **True** | False |
| **`A0A9X2H4H0_402`** | Lys-Asp | Active (Nat) | `7.172` | `3.953` | `7.172` | `10.379` | `6.480` | `7.056` | `2.335` | `3.207` | `0.320` | `0.125†` | — | **True** | False |
| **`A0A9X2_Tsteer2`** | Lys-Asp | Active (Nat) | `7.041` | `4.038` | `7.041` | `10.403` | `6.581` | `6.971` | `2.261` | `3.362` | `0.267` | `0.1251` | — | **True** | False |
| **`E6MHV8_500`** | Lys-Asn | Active (Nat) | **`5.907`** | `nan` | `5.907` | `7.656` | `nan` | `6.450` | `nan` | `1.749` | `0.065` | `2.9e-13` | — | **False** | False |
| **`w7_L98_310x_1_s4`** | Lys-Asp | Active (98aa) | **`9.785`** | `3.014` | `9.785` | `11.293` | `8.413` | `9.317` | **`-0.027`** | `1.508` | `4.564` | `6.5e-7` | — | **True** | **True** |
| **`w8_L104_48_s5_WT`** | Lys-Asp | WT (Y66) | **`9.324`** | `4.110` | `4.110` | `11.648` | `8.576` | `8.457` | **`0.482`** | `2.324` | `5.927` | `0.0591` | — | **True!** | **True** |
| **`w8_L104_48_s5_Y66F`** | Lys-Asp | Active (104aa) | **`9.137`** | `4.501` | `4.501` | `11.525` | `8.660` | `8.385` | **`0.390`** | `2.388` | `5.635` | `0.0624` | — | **True** | **True** |
| `w8_Y66F_pol_s4` | Lys-Asp | DROPPED (flood) | **`8.855`** | `4.425` | `4.425` | `12.137` | `8.527` | `8.334` | `0.753` | `3.282` | `4.520` | **`1.46`** | — | **True!** | **True** |

*\*Legacy `probe_w5c_res3 = 0.6193`, `probe_az21` pre-polish; `†A0A9X2_Tsteer2 = 0.1251`. Note `w7_L98` scored `9.785` (`s101=9.785, s202=7.880/5.416 swap, s303=9.980`) vs `coder-gpu-16`'s `#773` `8.057` because `#773` ran pre-fix `ranking_scores.csv` sample-0 fallback.*

---

## 2. Ruthless Forensic Answers to Questions 1–3

### Q1. Does `PROPKA3` 3-seed coupled-dyad `max(pKa_E, pKa_D)` accurately handle BOTH `Lys-Asp+Glu` and `Lys-Asn+Glu`? Any edge-case bugs?

- **`Lys-Asn+Glu` (`Asn` non-ionizable) — Mostly Clean `[TEST-CONFIRMED]`, with 2 Guard Gaps:**
  - Because `ASN` is non-ionizable, `PROPKA3` omits `gA` (`pka_asx = nan, intA = nan, cycA = nan`), so `run_propka_3seed_v30` (`:492–497, :529–533`) cleanly routes `pka_dyad_high = pka_acid`, skips `low_med`/`cycA`, and gates `acid_med >= e_min`, `shift_med >= 2.0`, `lys_med <= 8.5`, `dpka <= 2.5`. Verified on `ctl_dog` (`6.908/7.383`, PASS), `ctl_snoop` (`7.185/7.632`, PASS), `ctl_dnipb2_split` (`5.005/8.730`, FAIL), and `E6MHV8_500` (`5.907/7.656`, FAIL) (`T04`).
  - **Edge-Case Bug 1c (`_PROPKA_SUBPROC_CODE:363–369`, `check_cat_comp_v21:555–580`) `[TEST-CONFIRMED, T02]`:** Neither function validates that `lys_ref` is `LYS`, `asx_ref` is `ASP/ASN`, and `acid_ref` is `GLU/ASP`. On real `ctl_snoopjr_dogc_bad`, `asx_ref = ('A', 12)` is a `LYS`, yet `find_grp` matched it and returned **`pka_asx = 10.794, intA = 7.942`** (and `check_cat_comp_v21` accepted `LYS` as `asx` because `LYS` has atom `CG`!). On a `Lys-Asp` run with a mis-indexed `LYS`, `max(pKa_E, pKa_D)` would silently pass `10.794`!
  - **Dry-Test Bug (`score_v21_pipeline.py:1045, 1048`) `[TEST-CONFIRMED, T04]`:** `run_dry_tests()` hardcodes `ctl_dnipb2_split` as `"chem": "Lys-Asp", "asx": ("B", 13)` instead of `"Lys-Asn", ("B", 20)`.
- **`Lys-Asp+Glu` (Coupled Carboxylates) — Physically Motivated Mechanism, BUT `4` Concrete Bugs Found:**
  - **Mechanism verified in `propka/iterative.py:56–97`:** `add_iterative_acid_pair` compares `comp1` vs `comp2` and assigns `+(QQ + HB)` (`+3.1–3.5` pKa) to the winner and `-HB` (`-1.0 to -1.5` pKa) to the loser. When `intE ≈ intA` (as in `w8_L104_Y66F`: `intA = 8.52–8.69, intE = 8.37–8.44`), a `0.05` pKa perturbation flips which carboxylate receives the `~4.5–5.6` pKa splitting (`s101: A=9.137/E=4.501` vs `s202: A=4.618/E=10.024` vs `s303: A=8.949/E=4.389`). Thus taking `max(pKa_E, pKa_D)` across a **genuinely H-bonded/coupled** dyad IS physically justified for the macroscopic first-deprotonation `pKa_high` of the shared-proton pair.
  - **BUG 1a (`P0`, `ctl_spy001_e77d` False Pass) `[TEST-CONFIRMED, T01]`:** Switching from 5-seed mean (`pE = 5.806, dpka = 4.100 -> FAIL`) to 3-seed median `[101, 202, 303]` (`s101=6.898, s202=6.569, s303=5.274` -> `high_med = 6.569, low_med = 4.706, cycA = 2.749, dpka = 3.168 <= 3.5`) makes **verified `DEAD/FAIL` catalytic mutant `ctl_spy001_e77d` return `propka_v30_pass = True`**! (Meanwhile `pKAI` clearly flags it at `4.072` vs WT Spy `5.32–6.56`, and `TI-MD` catches its `0%` directional `HD2->OD2` reach.)
  - **BUG 1b (`P0`, Unconditional `max` Without Coupling Check & Fake `pka_acid_span`) `[TEST-CONFIRMED, T03]`:**
    1. `run_propka_3seed_v30:492–494` takes `max(pKa_E, pKa_D)` without verifying that `gE` and `gA` are actually coupled (`|W_EA| > 0.2` or `d(E_O, D_O) <= 4.0 Å`) and drops `shift_med >= 2.0` on `Lys-Asp` (`:520–527`). On `ctl_spy003` with `Glu80` displaced `+12 Å` into solvent (`T03a`), `pKa_E = 4.511` (`W_EA = 0`), yet `dyad_high` silently reads `Asp10 = 4.817` (and if `Asp10` were 85%-buried like `w8`, it would pass `propka_v30_pass = True` with a completely solvent-exposed `Glu`!).
    2. On `w8_L104_310x_48_s5_WT` (`T03b`), `TYR 66` H-bonds `Glu34` (`-0.48 to -0.85` pKa), pushing `Glu34` down to `4.11` (`s101`) and `3.40` (`s303`) while `Asp8` jumps to `8.88–9.38` — so `max(pKa_E, pKa_D)` now passes WT at `9.324` (`propka_v30_pass = True`), masking spectator perturbation on `Glu34`!
    3. `pka_acid_span` (`:515–516`) computes `max - min` on raw unswapped `pka_acid`, reporting fake `5.635` on `w8_L104_Y66F` (true `pka_dyad_high` span = `1.075`) and `4.564` on `w7_L98` (true `dyad_high` span = `2.100`).
  - **BUG 3 (`P1`, `PROPKA3` Double-Charge Inflation on `Lys` + `W_KA -> 0` Discontinuity in `cycA`) `[TEST-CONFIRMED, T07]`:**
    - In `propka/iterative.py:168–203`, `add_iterative_acid_base_pair` adds `+W_KA` and `+W_KE` to `Lys` whenever `pKa(acid) < pKa(Lys)`. On 100%-buried triads (`w8_L104_Y66F s101`: `pK = 11.525, intK = 6.104, pA = 9.137, pE = 4.501`), PROPKA3 adds **BOTH `W_KA = +2.735` AND `W_KE = +2.686` (`+5.42` pKa!)**, treating BOTH carboxylates as `-1` even though `pA = 9.14` is `>98%` neutral at pH 7.4!
    - Conversely, if any design ever has `pKa(Asp) > pKa(Lys)` (`comp1 > comp2` at `propka/iterative.py:168`), `add_term` flips to `False` and **`W_KA` discontinuously drops from `+2.8` to `0.0`**, creating an unphysical **`-2.8` pKa jump in `cycA = intK - intA + W_KA`**!
    - Also note `low_med <= 5.5` (`:523`) is uncalibrated: `ctl_sdy_dang_short` (`dpka = 3.420 <= 3.5`, `cycA = 2.790 <= 3.8`) fails `v30` solely by `0.019` pKa (`5.519 > 5.5`), while `ctl_spy003` itself spans `2.009` pKa across 3 seeds (`s303 = 5.838 < 6.5`!).

---

### Q2. What do `pka_overburied_flag` (`> 8.5` on `w8_L104_Y66F = 9.14` / `w7_L98 = 9.79`) and `E6MHV8_500 = 5.91 (< 6.5)` biophysically mean for PBS `pH 5.5–8.0` catalysis — do we need MD-ensemble `PROPKA3`?

1. **Over-Buried `Lys-Asp` (`w8_L104_Y66F = 9.137 [cycA=0.39]`, `w7_L98 = 9.785 [cycA=-0.03]`, `100.0%` PROPKA burial vs `49–63%` in `Spy003/A0A9X2`) `[TEST-CONFIRMED, T04, T07]`:**
   - **Why `pKa > 8.5` happens here:** Two mechanisms compound: (a) **PROPKA3 artifact** — linear burial desolvation saturates at `100.0%` (`intA = 8.4–8.7`, `intE = 8.4–9.7`, `intK = 5.5–6.4`), and adding `+W_EA ≈ +3.2–3.5` pushes `pka_dyad_high` to `9.1–10.0`; (b) **Real physical risk** — even after discounting PROPKA3's `~1–1.5` unit over-prediction at 100% burial, a truly over-buried general acid with `pKa_Glu ≈ 9.0–9.8` cannot act as an effective **general base / proton relay** in PBS `pH 5.5–8.0` ($\Delta G_{\text{ionize}}(\text{pH } 7.4) = 1.364 \times (9.5 - 7.4) = +2.9\text{ kcal/mol}$, slowing proton transfer by `~100×` and destabilizing the polar/zwitterionic TI + blocking exit of the leaving $\text{H}_2\text{O}$). All **`8/8` working natural controls** sit cleanly in **`[6.91, 7.81]`** (`0/8` flagged).
   - **Verdict:** Keep `pka_overburied_flag` (`> 8.5` OR `cycA < 1.0`) as a **SOFT escalation trigger** (NEVER a hard Stage-1A kill, because static AF3 burial over-predicts `pKa` by `~1–2` units vs thermally breathing holo MD).
2. **Under-Shifted `Lys-Asn` (`E6MHV8_500 = 5.907`, `span = 0.065`, `burial = 56.4–57.1%` vs `86–95%` in `Dog`/`Snoop`) `[TEST-CONFIRMED, T04]`:**
   - `E6MHV8_500` is **NOT seed noise** (`s101 = 5.907, s202 = 5.844, s303 = 5.909`). Its `Glu75` is only `56.4%` buried (`intE = 6.45` vs `8.02–8.28` in `Dog`/`Snoop`) and receives `-0.83` (`Asn10`) and `-0.55` (`Lys5`) shifts.
   - **Exact Henderson-Hasselbalch penalty in PBS `pH 5.5–8.0`:**
     - `pH 5.5`: $f_{\text{GLH}} = 71.9\%$ (active at acidic pH)
     - `pH 7.4`: $f_{\text{GLH}} = 1/(1 + 10^{7.4 - 5.907}) = \mathbf{3.1\%}$ ($\Delta G_{\text{prot}} = +2.04\text{ kcal/mol}$ on `Glu75` + `+0.35` on `Lys5` = **`+2.39 kcal/mol`**, `~30–40×` slower than `Dog`/`Snoop` at `24–38%` `f_GLH`)
     - `pH 8.0`: $f_{\text{GLH}} = \mathbf{0.80\%}$ (`~100×` slowdown — fails plain PBS `pH 5.5–8.0` breadth!)
   - **Verdict:** **ENFORCE `>= 6.5` hard reject on `E6MHV8_500` UNLESS MD-ensemble `PROPKA3` (`>= 25` frames of unbiased holo MD) lifts median `pKa_Glu >= 6.5`** via loop closure (increasing `Glu75` burial from `57%` to `>75%`).
3. **Do we need MD-ensemble `PROPKA3`?** **YES — MANDATORY pre-order gate (`~2 min` CPU/lead)** on all finalists (`w7_L98`, `w8_L104_Y66F`, `E6MHV8_500`, `bb08`, `A0A9X2`) sampled across `25–50` frames of unbiased non-covalent holo MD (already recommended by Step 5), paired with `10–20 ns` GBNeck2 CpHMD (`pH 5.5, 7.4, 8.0`) strictly for `pka_overburied_flag == True` or `E6MHV8_500`. Even `ctl_spy003` has a `2.009` pKa spread across 3 static AF3 seeds — proving single-snapshot static `PROPKA3` cannot adjudicate borderline `5.9` vs `6.5` or `8.9` vs `8.3` finalists.

---

### Q3. Are `3D-RISM <= 0.65` and demoting vacuum `AIMNet2` to a soft flag mathematically and physically right?

1. **`3D-RISM <= 0.65` — PHYSICALLY & MATHEMATICALLY RIGHT AS A HIGH-SPECIFICITY STATIC HARD FLOOR, BUT CURRENTLY UNWIRED & INSUFFICIENT ALONE `[TEST-CONFIRMED, T06]`:**
   - **Strengths:** One of only 3 cross-scaffold-robust metrics on `N = 23` (`AUROC = 0.8375`, 8-cluster bootstrap 95% CI `[0.715, 1.000]`). At `<= 0.65`: **`0/8 (0% FNR)`** false kills on working controls (`7/8 = 0.0000`, `max = 0.2163` on `ctl_spy002`) while killing gross static-cavity floods (`ctl_dnipb1 = 2.41`, `ctl_spy001_f75v = 1.64`, `ctl_snoopjr_dogc = 4.72`, `w8_pol_s4/s7 = 1.46/5.15`, `L96_11 = 2.52–4.51`).
   - **Critical limitations uncovered (`T06`):**
     1. **100% UNWIRED** in `score_v21_pipeline.py` and `run_stage1a_v21_batch.py` (`0` mentions of `rism`), so `w8_Y66F_pol_s4` (`1.46`) passes Stage-1A `p3a_ok`!
     2. **`72.7%` (`8/11`) dynamic-flood miss rate at `<= 0.65` on `N = 23`:** Rigid single-frame KH-closure `3D-RISM` (run with default `ff14SB` **charged `LYS+/ASP-/GLU-`**, `run_p1_water_xval.py:324–329`, unchecked returncode `:346`) misses `8/11` controls that flood in TI-MD (`wat4 > 0.20`): `ctl_sdy_dang_short (0.028)`, `ctl_sdy_wt_short (0.140)`, `ctl_sdy_dang_long (0.583)`, `ctl_spy001_sdytag (0.000)`, `ctl_dnipb2_split (0.187)`, `ctl_3kptN (0.456)`, `ctl_3phs (0.101)`, `ctl_lemon_dead (0.489)` — AND missed `w7_L106_H78F_S42V` (`0.383`, died `0/2` TI `wat4 = 0.625/0.475`).
     3. **Actionable improvement:** Wire `3D-RISM` (3-seed median, fail-closed on non-zero returncode) into Stage-1A: keep **`<= 0.65` hard reject** AND add **`> 0.35` soft yellow flag** (`0/8` FP on `Work8` since `max = 0.2163`; cuts flooded misses from `8/11` to `5/11` and flags `w7_L106_H78F_S42V = 0.383`). Never replace TI-MD `wat4 <= 0.20` with static `3D-RISM`.
2. **Demoting Vacuum `AIMNet2` Check A to Soft Flag — 100% PHYSICALLY & MATHEMATICALLY RIGHT `[TEST-CONFIRMED, T05, T07]`:**
   - **Physics:** `run_aimnet2_v21` optimizes a stripped sidechain cluster in **$\epsilon = 1$ vacuum** (`score_v21_pipeline.py:642, 701`), deleting all backbone amide/carbonyl oxyanion-hole H-bonds AND skipping `ARG`, `HIS`, `PRO`, `GLY` (deleting `HIS 84` in `w7_L98`!). In $\epsilon = 1$ gas phase, neutral `GLH-OH···LYN-NH2` is over-stabilized by `3–6 kcal/mol`, snapping `A0A9X2H4H0_402` to `d_ek = 2.614 Å, d_ehk = 1.595 Å` (`T05`) — a false veto on a bone-dry TI-MD passer (`syn 1.82 Å`). Meanwhile, Check B `dE_PT_kcal` swings by `25 kcal/mol` on a single `Y66F` mutation (`-13.14` WT -> `+11.85` Y66F) and was calibrated on `N = 6` controls with **0** negative AUROC (95% CI `[54.1%, 100%]`).
   - **Code Bugs Caught in `run_aimnet2_v21` (`T05`, `T07`):** (a) `"nh_ok"` is computed (`:755`) but omitted from the printed JSON (`:756–762`), making `run_stage1a_v21_batch.py:208` (`am_nh_ok`) silently **`False` for 100% of runs**; (b) `OMP_NUM_THREADS=1` / `MKL_NUM_THREADS=1` are omitted (`:780–783`), causing **66-core (`6639%` CPU) OpenMP thrashing** (`>144 s` -> `58 s` once pinned to `1` thread).

---

## 3. Concrete Prioritized Fix Plan (Ready for Master Fix Plan & v2 Deep Research Dossier)

| Priority | Target File & Lines | Exact Fix Specification | Falsifiable Pass Criterion |
|---|---|---|---|
| **P0-1** | `score_v21_pipeline.py:363–369, 491–534, 555–580` | (a) Enforce strict residue identity checks in `find_grp` (`K==LYS`, `A in (ASP,ASN)`, `E in (GLU,ASP)`) and `check_cat_comp_v21` (`rk.name=="LYS"`, `ra.name in ("ASP","ASN")`, `re_.name in ("GLU","ASP")`); (b) Gate `max(pKa_E, pKa_D)` ONLY when `Glu` and `Asp` are physically coupled (`abs(W_EA) + abs(W_AE) >= 0.25` AND `d_E_D <= 4.0 Å`; else use raw `pka_acid`); (c) Restore `shift_med >= 2.0` on `Lys-Asp` (`high_med - mod_hi >= 2.0`); (d) Log `pka_dyad_high_span` (true coupled span) + `n_dyad_swaps` separately from `pka_acid_span`. | `ctl_snoopjr_dogc_bad` (`A:12=LYS`) returns `pka_asx=nan, cat_comp_ok=False`; solvent-displaced `Glu80` returns `dyad_high=4.51, propka_v30_pass=False`; `w8_L104_Y66F` passes (`dyad_high_span=1.075`, `n_swaps=2`). |
| **P0-2** | `score_v21_pipeline.py:519–527` + `pKAI` integration | Close `ctl_spy001_e77d` (`DEAD/FAIL`) false pass: for **catalytic `Asp` (`mod_e < 4.1`)**, require **EITHER** `pKAI_acid >= 4.5` (if `Lys-Asp`) **OR** flag `cat_asp_requires_md = True` + run `5`-seed median / MD-ensemble PROPKA3 (do NOT let uncalibrated `e_min = 5.8` auto-pass `E77D`-type reach-shortened Asp mutants in Stage-1A). | `ctl_spy001_e77d` fails or flags `cat_asp_requires_md` (`pKAI = 4.072 < 4.5`) while all `8/8` `Work8` controls stay `PASS` (`0%` FNR). |
| **P0-3** | `score_v21_pipeline.py:756–762, 780–783` & `run_stage1a_v21_batch.py:208` | Add `"nh_ok": bool(nh_ok)` to `_AIMNET_RUN_CODE` JSON output; set `env["OMP_NUM_THREADS"] = "1"`, `env["MKL_NUM_THREADS"] = "1"`, `env["OPENBLAS_NUM_THREADS"] = "1"` in `run_aimnet2_v21` (and optionally skip `AIMNet2` in fast Stage-1A triage via `--run-aimnet` flag, running it only on finalists). | `am_nh_ok == True` on `A0A9X2H4H0_402` & `ctl_spy003`; single-call CPU stays `<= 150%` (not `6639%`) and wall-clock drops `>2.5×`. |
| **P0-4** | `score_v21_pipeline.py` + `run_stage1a_v21_batch.py` + `run_p1_water_xval.py:346` | Wire `run_3drism_v30` (3-seed median for finalists / top-1 for Stage-1A triage, **checking `rism3d.snglpnt` returncode fail-closed**!) directly into Stage-1A (`p3a_ok` requires `rism_Nwat_4A_nz <= 0.65`, soft yellow flag `rism_yellow_flag = rism > 0.35`), and wire `pKAI` soft ranking (`Lys-Asp+Glu` only). | `w8_L104_Y66F_pol_s4` (`1.46`) & `pol_s7` (`5.15`) are **hard-rejected** in Stage-1A (`p3a_ok == False`); `w7_L106_H78F_S42V` (`0.383`) triggers `rism_yellow_flag == True`; `8/8` `Work8` controls score `<= 0.22` (`0` hard rejects, `0` yellow flags). |
| **P1-1** | New pre-order script `scripts/r1_final_sprints/run_md_ensemble_propka.py` | Compute **MD-ensemble `PROPKA3` (25–50 frames of unbiased non-covalent holo MD)** on all Round-1 finalists (`w7_L98`, `w8_L104_Y66F`, `E6MHV8_500`, `bb08`, `A0A9X2`, `Tsteer2`) + `10–20 ns` GBNeck2 CpHMD (`pH 5.5, 7.4, 8.0`) for `pka_overburied_flag == True` or `E6MHV8_500`. | `E6MHV8_500` MUST lift MD-ensemble median `pKa_Glu >= 6.5` to qualify for Round-1 PBS ordering; `w7_L98` & `w8_L104_Y66F` must relax into `pKa_dyad_high ∈ [6.5, 8.5]` in MD/CpHMD or be capped as earn-only risk slots. |
| **P1-2** | `score_v21_pipeline.py:381–385, 523` | Fix `PROPKA3` double-charge `Lys` inflation & `W_KA -> 0` discontinuity: compute `cycA` using direct distance-dependent Coulomb+HB `W_KA` (independent of `add_term` titration-order cutoff) and audit `low_med <= 5.5` (consider `<= 5.8` or drop as hard cut since `ctl_sdy_dang_short` is `5.519` and fails TI-MD anyway). | Zero discontinuous jump in `cycA` when `pKa(Asp)` crosses `pKa(Lys)`; `cycA` AUROC on `N = 12` `Lys-Asp` stays `>= 0.90`. |
| **P1-3** | Pre-order barrier check (v3.1 / Finalists only) | Replace vacuum `AIMNet2` Check B (`±25 kcal/mol` noise) with condensed-phase **`AIMNet2-CPCM` (or `B3LYP-D3/MM`)** on `5` unbiased holo MD NAC frames (retaining backbone oxyanion hole & pocket `HIS`/`ARG`) for top `5–6` finalists vs `Spy003`. | Calibrated positive-vs-negative separation (`ctl_spy003` vs `ctl_spy001_e77d` & `ctl_dnipb2_split`) before any ranking weight is assigned. |
| **P2-1** | `score_v21_pipeline.py:1045–1048` | Fix `run_dry_tests()` `ctl_dnipb2_split` chemistry (`"Lys-Asn"`) and `asx` index (`("B", 20)`), and add `ctl_spy001_e77d` + `ctl_snoopjr_dogc_bad` negative-control regression assertions. | `score_v21_pipeline.py --dry-test` passes with `0` chemistry/index mismatches. |
| **P2-2** | `run_p1_water_xval.py:324–330` | Test neutral-triad (`LYN`/`ASH`/`GLH`) 3D-RISM vs charged `ff14SB` 3D-RISM on the `6` cluster anchors in Sprint C5 to verify whether neutral protonation improves dynamic-flood recall without hurting `0/8` FNR. | Report neutral vs charged 3D-RISM AUROC & FNR on `6` anchors before switching default `tleap` protonation. |
