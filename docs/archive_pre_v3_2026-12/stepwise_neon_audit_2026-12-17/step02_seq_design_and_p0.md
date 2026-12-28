# Step 2 Hostile-Forensic Audit: Sequence Design (`SolubleMPNN T=0.25/0.20`), `ToxSynFilter`, Sequence Hygiene, Solubility/Aggregation Proxies & FTO (`Pillar 0`)

- **Auditor / Step Team-Leader:** `step2-seq-p0` (`gemini-4-neon-high`) · **Date:** `2026-12-17`
- **Overall Verdict:** **`CRITICAL`** *(100% `hp16` deadlock in `Wave-9` + ~98–99% sequence-yield collapse at `T=0.25/0.20` + unmasked `Asp` triad neighbors + dead `A3D`/`CamSol` thresholds + `holo`-vs-`apo1x` `DH`/`PPC` inversion + `compute_fto_identities` length-dilution bug)*
- **Reproducible Verification Suite:** [`tests/stepwise_audit_2026-12-17/test_step02_seq_design_and_p0.py`](file://<HOME>/protein-design/peptide_tag/tests/stepwise_audit_2026-12-17/test_step02_seq_design_and_p0.py) — **`7/7 PASSED` on `work`** (`23 s`, `<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python`).

---

## Executive Summary Scorecard

| # | Defect / Audit Question | Severity | Tag | Exact `file:line` & Raw Measured Evidence |
|---|---|---|---|---|
| **B1** | **Wave-9B `hp16` 100% Mathematical Deadlock** | **P0 CRITICAL** | `[TEST-CONFIRMED]` | `build_wave9_af3_manifest.py:376` imports `_parse_mpnn_seqs` (`build_wave7_af3_manifest.py:446`: `tseq[7] != "D" or tseq[7:9] == "DG"`). On `hp16`, `B9` (`tseq[8]`) is fixed `'G'` and reactive `Asp` is at `B13` (`tseq[12]`). Live `SolubleMPNN T=0.25` on real `hp16` (`bb08`): **`32/32` valid (`B13=D, B9=G`), `_parse_mpnn_seqs` returned `0/32` (`0.0%`)**. |
| **B2** | **`T=0.25/0.20` + Missing Charge-Bias Causes ~98–99% Yield Collapse** | **P0 CRITICAL** | `[TEST-CONFIRMED]` | Live sweep across `3` real linear14 backbones (`48` seqs/T): `FULL_PASS` (`_parse` + `ToxSyn`) = `T=0.15: 1/48 (2.1%)`, `T=0.20: 0/48 (0.0%)`, `T=0.25: 1/48 (2.1%)`, `T=0.30: 2/48 (4.2%)` (`conf` drops `0.410 -> 0.304`). Existing `w8_unmined` `T=0.10/0.15`: `_parse=3.1%/3.6%` (`7/224`, `4/112`). `build_wave9_af3_manifest.py` only draws `16+16` seqs and dropped Wave-7's `--bias_AA_per_residue` fallback (`build_wave7_af3_manifest.py:506-535`). |
| **B3** | **`omit_per_res_yw.json` Omits Reactive `Asp B8/B13`** | **P0 HIGH** | `[TEST-CONFIRMED]` | `build_wave9_af3_manifest.py:92-97` & `build_w8_rescue_af3_manifest.py:61-66` compute `ke_pts` from `res_k` & `res_e` ONLY. Across `3` real `prep_pdbs`, **`5+` Catcher residues sit `2.53–3.22 Å` from `Asp B8` completely unmasked** (`A75 2.53 Å`, `A76 2.67 Å`, `A71 2.75 Å`, `A73 2.77 Å`, `A64 3.00 Å`, `A93 3.07 Å`, `A27 3.22 Å`), and `B9` was unmasked (causing `w8_L104` reactive **`D8-S9`**!). |
| **B4** | **`check_p0_seq_hygiene_v21` Drops N-Glycan, Furin, Reactive `DS` & Upstream `NGN`** | **P0 HIGH** | `[TEST-CONFIRMED]` | `score_v21_pipeline.py:66-92` checks ONLY `Cys`, Tag `NG`, reactive `DG`, and `st in (i0-1, i0, i0+1)` for `Lys-Asn` (`i0-1` can never match `NG`/`NS` when `seq[i0]=='N'`, missing upstream `i0-2` `NGN`/`NSN`). Returns `(True, [])` on canonical `NLT` N-glycan, `RKKR` furin, `w8_L104` reactive `DS` (`D8-S9`), and Catcher `NGN`! |
| **B5** | **Stage-1A Scores `DH`/`PPC` on `holo` Chain A (Not `apo1x`) & Never Enforces `DH <= 600`** | **P0 HIGH** | `[TEST-CONFIRMED]` | `run_stage1a_v21_batch.py:92-110,157` calls `_score_single_structure` on `holo` top-1 Chain A (while P3 xval was calibrated on `apo` at `run_p3_solpatch_xval.py:781`). On real CIFs: `bb08_res3` `DH_neg` flips from **`542.3 Å²` (`holo`, PASS) to `623.5 Å²` (`apo1x`, FAIL `>600`)**; `bb08_az21` `PPC` jumps **`329.5 -> 520.1 Å²`** (`+190.6 Å²`!). Also drops `q7_4`/`pI` and never enforces `DH <= 600` in `all_ok`. |
| **B6** | **`A3D_noncleft_max > 1.5`, `CamSol_min7 < -1.0`, `CamSol_struct_poor_frac` Are Mathematically Dead** | **P1 HIGH** | `[TEST-CONFIRMED]` | `run_p3_solpatch_xval.py:497` divides A3D sum by `sum(w_a3d)` and multiplies by `rASA_i` -> max across all `29` panel proteins is **`0.298`** (`0/29 > 1.5`, `bb08`/`w7_L98 = 0.000`). Hand-approx `CAMSOL_RES` (`[-1.25, +1.45]`, lines `71-76`, no gatekeeper/z-norm) gives `min = -0.714` (`0/29 < -1.0`) and `CamSol_struct_poor_frac = 0.0000` on **`29/29`** proteins (incl. all `BAD_Sol` controls). |
| **B7** | **`compute_fto_identities` Length-Dilution Bug & Incomplete Blacklist** | **P1 HIGH** | `[TEST-CONFIRMED]` | `sprint2_utils.py:160-163` -> `needleman_wunsch_identity` (`score_bakeoff_filters.py:145-176`) divides by `max(len1, len2)`. A **`100%` identical 100-aa fragment of `4MKM_Cpe0147` scores `0.2857 < 0.30` (PASS)** and an **`85-aa` exact fragment of `3B2M_Spy0128` scores `0.2881 < 0.30` (PASS)**! Also `build_wave9` omits `EP 2 534 484 B1 [0039]` SW 20-aa check and `run_stage1a_v21_batch.py` has `0` FTO checks. *(All 8 active finalists ARE FTO-clean under 20-aa checks: max `50%` ungapped, `40%` SW << `70%`.)* |

---

## Detailed Forensic Answers to the 3 Core Audit Questions

### Question 1: Does `SolubleMPNN T=0.25/0.20` + `ToxSynFilter` Produce Foldable, Monomeric, *E. coli*-Expressible Sequences Without Breaking Active-Site Packing? Is `T=0.25` Hurting Yield?

**Verdict: `CRITICAL` — `T=0.25` alone barely lowers `K+E%` (`35.1% -> 32.4%`) while tanking sequence confidence, AND the unpatched funnel collapses to `~1–2%` linear14 yield and `0.0%` `hp16` yield.**

1. **Empirical Temperature Sweep (`work` CPU, `3` real linear14 Wave-8 backbones × `16` seqs/T = `48` seqs/T, plus existing `w8_unmined` `N=336`):**

| Source / `T` | `N` Seqs | Mean `K+E %` | Mean `Arg %` | Raw `ToxSyn` (`K+E<30 & R>=2`) | `_parse_mpnn_seqs` Pass | **Full Pass (`parse`+`ToxSyn`)** | Mean `conf` (All / Pass) |
|---|---|---|---|---|---|---|---|
| `w8_unmined` `T=0.10` | 224 | 35.1% | 2.26% | 35/224 (15.6%) | **7/224 (3.1%)** | — | 0.357 / — |
| `w8_unmined` `T=0.15` | 112 | 34.9% | 2.39% | 24/112 (21.4%) | **4/112 (3.6%)** | — | 0.353 / — |
| Live sweep `T=0.15` | 48 | 34.4% | 2.25% | 4/48 (8.3%) | 5/48 (10.4%) | **1/48 (2.1%)** | 0.362 / 0.410 |
| Live sweep `T=0.20` | 48 | 33.3% | 2.41% | 10/48 (20.8%) | 2/48 (4.2%) | **0/48 (0.0%)** | 0.355 / `nan` |
| Live sweep `T=0.25` | 48 | 32.4% | 2.61% | 14/48 (29.2%) | 3/48 (6.2%) | **1/48 (2.1%)** | 0.346 / 0.348 |
| Live sweep `T=0.30` | 48 | 31.0% | 2.90% | 16/48 (33.3%) | 5/48 (10.4%) | **2/48 (4.2%)** | 0.335 / 0.304 |
| **Live `hp16` `T=0.25`** | **32** | — | — | **3/32 (9.4%)** | **0/32 (0.0%)** | **0/32 (0.0% DEADLOCK)** | — |

2. **Three compounding root causes `[TEST-CONFIRMED]`:**
   - **Deadlock on `hp16` (`build_wave9_af3_manifest.py:376` -> `build_wave7_af3_manifest.py:446`):** `_parse_mpnn_seqs` enforces `tseq[7] == 'D'` and `tseq[7:9] != 'DG'`. On `hp16`, `B9` (`tseq[8]`) is fixed `'G'` (`build_wave9_af3_manifest.py:341`), so `tseq[7]=='D'` immediately forms `'DG'` and is rejected. **100% of Wave-9B `hp16` backbones are silently killed.**
   - **Yield collapse (`1/96 = 1.0%` at `T=0.20 + T=0.25`) + missing charge steering:** `_parse_mpnn_seqs` rejects `~90–97%` of designs primarily because unbiased `SolubleMPNN` produces acidic Tags (`qT < 0`), failing `steer_ok` (`qC ∈ [-15,-2], qT ∈ [0,+5]`). `build_wave9_af3_manifest.py` deleted Wave-7's `--bias_AA_per_residue` Tag-flank steering fallback (`build_wave7_af3_manifest.py:506-535`) AND draws only `16+16` seqs/backbone — guaranteeing most Wave-9 backbones emit `0` sequences (matches `coder-gpu-16`'s own dry test `#773` item 5: `T=0.25: 0/8, T=0.20: 1/1`!).
   - **Unmasked `Asp` pocket (`build_wave9_af3_manifest.py:92-97`):** `omit_per_res_yw.json` masks only around `Lys` and `Glu` (`ke_pts`), leaving `5+` Catcher residues within `2.53–3.22 Å` of `Asp B8` completely unmasked (`bb1: A27 3.22 Å`; `bb2: A76 2.67 Å, A71 2.75 Å, A93 3.07 Å`; `bb3: A75 2.53 Å, A73 2.77 Å, A64 3.00 Å`), and leaves `B(idx_d+1)` unmasked for `G`/`S` (producing `w8_L104` reactive `D8-S9`).
   - **Biophysical diagnosis of `T=0.25` vs `--bias_AA`:** Raising `T` isotropically to `0.25–0.30` injects entropy into the hydrophobic core and active-site shell (`conf` drops `0.362 -> 0.335`) while still leaving `~70%` of sequences at `K+E >= 30%`. Using **LigandMPNN global `--bias_AA`** (`{"K": -0.6, "E": -0.6, "R": 0.6, "Q": 0.25, "N": 0.2, "T": 0.2, "D": 0.2}`) + Tag-flank `--bias_AA_per_residue` at **`T = 0.15–0.20`** (`batch_size = 32`) directly fixes `K+E%`/`Arg%` on the surface without perturbing core/triad packing!

---

### Question 2: Are Existing Finalists at Real Wet-Lab Expression/Toxicity/Aggregation Risk — and Should Any Get Surgical Non-Cleft Polishing?

**Verdict: `NEEDS_FIX` — All `4/4` active de novo Catchers fail `ToxSynFilter` (`K+E = 30.2–38.8%`, `Arg = 0%`), AND `bb08` carries real electrostatic patch liabilities (`res3` `apo1x DH_neg = 623.5 Å² > 600`; `az21` `apo1x PPC = 520.1 Å²`). Surgical non-cleft polishing is strongly warranted for `bb08_res3`, `bb08_az21`, and `w8_L104_Y66F`, and capacity-limited on `w7_L98`.**

#### Complete Measured Pillar 0 Audit Across All Active Finalists (`work`, `[TEST-CONFIRMED]`)

| Finalist | `L_c/L_T` | `K% / E% / K+E%` | `R% (n)` | `q7.4` / `pI` | `CamSol7` | `DH_neg` (`holoA` / `apo1x`, Å²) | `PPC` (`holoA` / `apo1x`, Å²) | Hygiene Flags (Hidden from `v21`) | Safe Non-Cleft `K / E` (`d_T>8, d_tri>10, rASA>=0.30`) |
|---|---|---|---|---|---|---|---|---|---|
| **`bb08_res3`** | 106/16 | 13.2 / 24.5 / **37.7%** | **0.0% (0)** | **-17.21** / 4.00 | -0.264 | 542.3 / **623.5 (FAIL)** | 0.0 / 0.0 | `C_NS@50`, `C_dib=1` | **3 K** (`K3,10,29`) + **9 E** (`E2,5,6,9,18,19,22,72,101`) |
| **`bb08_az21`** | 106/16 | 17.0 / 13.2 / **30.2%** | **0.0% (0)** | -3.22 / 4.83 | -0.264 | 185.9 / 113.8 | **329.5 / 520.1 (HIGH)** | `C_NS@50`, `C_dib=1` | **6 K** (`K3,6,10,22,29,104`) + **3 E** (`E18,72,101`) |
| **`w7_L98`** | 98/14 | 15.3 / 23.5 / **38.8%** | **0.0% (0)** | -12.14 / 4.31 | -0.293 | 332.8 / 192.7 | 0.0 / 0.0 | `C_DG@42`, `C_DS@12`, `T_dib=RK@9` | **4 K** (`K29,30,58,93`) + **3 E** (`E8,26,57`) |
| **`w8_L104_WT`** | 104/14 | 14.4 / 19.2 / **33.7%** | **0.0% (0)** | -9.22 / 4.30 | -0.507 | 30.9 / 69.1 | 0.0 / 0.0 | **`T_DS@8` (reactive!)**, `C_NG@13`, `T_dib=KK@2` | **2 K** (`K79,92`) + **6 E** (`E61,68,72,76,84,93`) |
| **`w8_L104_Y66F`** | 104/14 | 14.4 / 19.2 / **33.7%** | **0.0% (0)** | -9.22 / 4.30 | -0.507 | 53.7 / 63.7 | 0.0 / 0.0 | **`T_DS@8` (reactive!)**, `C_NG@13`, `T_dib=KK@2` | **2 K** (`K79,92`) + **6 E** (`E61,68,72,76,84,93`) |
| **`A0A9X2_WT`** | 94/14 | 1.1 / 4.3 / **5.3%** | 2.1% (2) | -12.20 / **3.45** | -0.450 | 171.0 / *N/A* | 0.0 / *N/A* | `C_DG@17,44` (non-reactive) | Natural (PASS `ToxSyn`) |
| **`A0A9X2_Tsteer2`** | 94/14 | 1.1 / 4.3 / **5.3%** | 2.1% (2) | -12.20 / **3.45** | -0.450 | 283.0 / *N/A* | 0.0 / *N/A* | `C_DG@17,44` (non-reactive) | Natural (PASS `ToxSyn`) |
| **`E6MHV8_500`** | 91/14 | 6.6 / 11.0 / **17.6%** | 6.6% (6) | -2.17 / 5.12 | -0.329 | 14.1 / *N/A* | 0.0 / *N/A* | `C_NG@28,80`, `C_DS@10,67` | Natural (PASS `ToxSyn`) |
| **`ctl_spy003`** | 113/16 | 4.4 / 10.6 / **15.0%** | 2.7% (3) | -15.09 / 3.99 | -0.287 | 440.5 / 348.1 | 0.0 / 0.0 | `C_DG@35,60,82,97,103`, `T_dib=KR@13` | Control benchmark |

#### Concrete Polishing Recommendations (Strictly Post-AF3 + `3D-RISM` + `apo1x DH/PPC` Verified)
1. **`bb08_res3` (`K+E=37.7%`, `R=0%`, `q=-17.2`, `apo1x DH_neg=623.5 Å² FAIL`):** **HIGH PRIORITY POLISH.** Has **`12` safe non-cleft surface `K/E`** (`3 K + 9 E` at `d_T > 8 Å, d_tri > 10 Å, rASA 0.35–0.63`). `K3R, K10R, K29R` + `6–7` backside `E->Q/N/T` (e.g., `E2, E5, E6, E9, E18, E72, E101`) simultaneously fixes `K+E` (`37.7% -> 28.3%`), `Arg` (`0% -> 2.8%`), `q7.4` (`-17.2 -> -10.2`), AND eliminates the `623.5 Å²` `apo1x` super-anionic patch! *(Note: execute only if Sprint C1 post-patch `syn` TI-MD + Boltz-2 C4 exonerate `bb08`.)*
2. **`bb08_az21` (`K+E=30.2%`, `R=0%`, `apo1x PPC=520.1 Å²`):** **HIGH PRIORITY POLISH.** Its `520.1 Å²` cationic patch sits directly on the N-terminal helix (`K3, K6, K10, K22, K29` all at `d_T > 8 Å, rASA 0.44–0.59`). Replacing `2–3` clustered cationic residues (`K6Q/T`, `K22Q/T` or `K6E`) + `K10R, K29R, K104R` (keeping net `q ~ -6`) crushes `PPC` from `520 Å² -> <100 Å²` while bringing `K+E` to `~25%` and `Arg` to `2.8%`!
3. **`w8_L104_Y66F` (`K+E=33.7%`, `R=0%`, reactive `Tag D8-S9`, `C_NG@13`):** **RECOMMENDED POLISH (Low Risk).** Has `8` safe non-cleft surface `K/E` (`K79, K92` + `E61, E68, E72, E76, E84, E93`, `rASA 0.38–0.77`). `K79R, K92R` + `3–4` `E->Q/T/N` reaches `K+E = 27.9%`, `Arg = 1.9–2.9%` with zero contact to the triad or Tag. Also evaluate a single-point `Tag S9A/S9V/S9T` variant (testing `D8-S9` isoAsp removal) and `N13Q/D` (`C_NG@13`) via post-AF3 + `3D-RISM`.
4. **`w7_L98` (`K+E=38.8%`, `R=0%`):** **CAPACITY-LIMITED.** Only `7` residues (`4 K + 3 E`) clear `d_T > 8 Å, d_tri > 10 Å, rASA >= 0.30`; mutating all `7` only drops `K+E` to `31/98 = 31.6%` (`still >= 30%`) unless touching residues `6–8 Å` from Tag. Order `1` unpolished vs `1` `K29R/K30R/K58R + E8Q/E26Q/E57Q` (`K+E=32.7%, R=3.1%`) only after `50 ns` apo MD clears the `1–20` flap (`350 K = 3.76 Å`).
5. **`A0A9X2_WT/Tsteer2` & `E6MHV8_500`:** Both pass `ToxSynFilter` (`K+E = 5.3% / 17.6%`, `R = 2.1% / 6.6%`) and `DH`/`PPC` cleanly; no `K+E` polish needed (note `A0A9X2` `pI = 3.45` is very acidic — verify soluble expression vs `Spy003` `pI = 3.99`).

---

### Question 3: Are There Code Bugs in `CamSol_min7`, `PPC`, `A3D`, `DG/NG` Hygiene, or FTO Sliding-Window Checks?

**YES — 4 distinct `[TEST-CONFIRMED]` bugs across Pillar 0 scoring and FTO:**

1. **`A3D_noncleft_max` & `CamSol` Dead Thresholds (`run_p3_solpatch_xval.py:71-76, 460-500`):**
   - **A3D bug (`:497`):** Computes a *normalized weighted average* (`sum(w*a3d) / sum(w)`) multiplied by `rASA_i`, instead of Aggrescan3D's *unnormalized spatial sum* (Zambrano *NAR* 2015). Result: `max(A3D_noncleft_max) = 0.2978` across all `29` panel proteins (`0/29 > 1.5`; `bb08` and `w7_L98` score `-0.000`). The `spec_v30:49` warning threshold `> 1.5` can **never trigger**.
   - **CamSol bug (`:71-76, 460-488`):** `CAMSOL_RES` is an uncalibrated lookup table (`[-1.25, +1.45]`) missing Sormanni's gatekeeper charge penalty, β-alternation term, and z-score scaling. Result: `min(CamSol_min7) = -0.714` (`0/29 < -1.0` — `spec_v30:46` warning threshold can never trigger), and `CamSol_struct_poor_frac = 0.0000` for **`29/29` proteins** (zero discrimination on `BAD_Sol` controls).
2. **`holo` Chain A vs `apo1x` Mismatch + Unenforced `DH <= 600` (`run_stage1a_v21_batch.py:90-110, 157`):**
   - Calls `_score_single_structure` on **`holo` top-1 Chain A** instead of **`apo1x`** (contravening P3 xval calibration on `apo`). Proven to flip `bb08_res3` `DH_neg` (`542.3 -> 623.5 Å²`) and understate `bb08_az21` `PPC` by `190.6 Å²` (`329.5 -> 520.1 Å²`).
   - Also swallows exceptions silently (`:109`), omits `q7_4` & `pI` from returned JSON/TSV (`:103-108`), and **never enforces `dh_max_neg_patch_A2 <= 600`** in `hyg_ok`/`all_ok` (`:157`).
3. **`check_p0_seq_hygiene_v21` Hygiene Gaps (`score_v21_pipeline.py:66-92`):**
   - Missing `N[^P][ST]` (N-glycan), `R.[KR]R` (canonical furin), terminal 6-aa `R..R`, soft `REACTIVE_DS` (`w8_L104` `D8-S9`), and soft `TAG_DIBASIC` (`[KR][KR]`).
   - Line `88`: `for st in (i0 - 1, i0, i0 + 1)` for `Lys-Asn` checks `seq[i0-1:i0+1]` (impossible to equal `"NG"`/`"NS"` when `seq[i0]=='N'`) instead of `st = i0 - 2` (`NGN`/`NSN`).
4. **FTO `compute_fto_identities` Length-Dilution & Coverage Gaps (`sprint2_utils.py:160-163`, `score_bakeoff_filters.py:88-176`, `build_wave9_af3_manifest.py:319-323`):**
   - **Length-dilution bug:** `needleman_wunsch_identity` divides matches by `max(len1, len2)`. Against `4MKM_Cpe0147` (`350 aa`) or `3B2M_Spy0128` (`295 aa`), **`100%` identical 100-aa / 85-aa fragments score `0.2857` / `0.2881` (`< 0.30` PASS!)**.
   - **Blacklist & pipeline gaps:** `BLACKLIST_CATCHERS` omits `EP 2 534 484 B1` `SEQ ID NO. 3/5/6` (`ACE19`, `Cna`, `FbaB WT`), `5MKC_JoIn_full`, `GvCatcher/GvTag`, `LagCatcher/LagTag`, `Rum2Tag`, `ReverseCatcher`, `L_plantarum_lp2578`, `EsterLigase`, `dnIPB-3`, `SpyDock`, `DoubleCatcher`. Neither `build_wave9_af3_manifest.py` nor `run_stage1a_v21_batch.py` runs `EP 2 534 484 B1 [0039]` Smith-Waterman 20-aa checks.
   - **Active Finalists FTO Clearance `[TEST-CONFIRMED]` across `116` patent+blacklist sequences (`EP 2 534 484 B1 [0039]` GCG BESTFIT SW + ungapped 20-aa):**

| Finalist | `compute_fto_id` (C / T) | Max Ungapped 20-aa (Catcher) | Max `EP [0039]` SW 20-aa (Catcher) | Max Ungapped 10-aa (Tag) | `EP [0039]` `<70%` Verdict |
|---|---|---|---|---|---|
| `bb08_res3` | 25.2% / 25.0% | 50.0% (`9N2Y_LM1843`) | 40.0% (`8/20`, `9N2Y_LM1843`) | 50.0% (`Spy0128`) | **CLEAR** *(note: `50% > 45%` legacy assert)* |
| `bb08_az21` | 23.1% / 25.0% | 50.0% (`9N2Y_LM1843`) | 40.0% (`8/20`, `9N2Y_LM1843`) | 50.0% (`Spy0128`) | **CLEAR** |
| `w7_L98` | 25.2% / 28.6% | 40.0% (`4MKM_Cpe0147`) | 30.0% (`6/20`, `9N2Y_LM1843`) | 60.0% (`lp2578`) | **CLEAR** |
| `w8_L104_WT` / `Y66F` | 25.8% / 25.0% | 40.0% (`LM1843`/`LM2363`) | 35.0% / 25.0% | 50.0% (`dnIPB1`) | **CLEAR** |
| `A0A9X2_WT` / `Tsteer2` | 26.7% / 31.2% | 40.0% (`2X9Z_NGCatcher`) | 30.0% (`6/20`, `lp2578`) | 50.0% (`LM1841`/`Silk`) | **CLEAR** *(sequence-only; EP Claim 1/2 blocked as natural split)* |
| `E6MHV8_500` | 25.2% / 28.6% | 40.0% (`SpyCatcher001`) | 30.0% (`6/20`, `SpyCatcher001`) | 50.0% (`Spy0128`) | **CLEAR** *(sequence-only; EP Claim 1/2 blocked as natural split)* |

---

## Concrete, Prioritized Fix Plan (For Master Fix Plan & v2 External Deep Research Dossier)

### P0 — Blocking Bugs (MUST Fix BEFORE Launching `Wave-9` Sequence Design or Production `Stage-1A v3.0`)

1. **Fix `hp16` 100% Deadlock + Tag-Aware Parser (`build_wave9_af3_manifest.py:376`, `build_wave7_af3_manifest.py:423-467`):**
   - Parameterize `_parse_mpnn_seqs(seqs_dir, uid, idx_d=8)` (replacing hardcoded `tseq[7]`/`tseq[7:9]` with `i0 = idx_d - 1`; check `tseq[i0] == "D"` and `tseq[i0:i0+2] != "DG"`).
   - **Pass criterion:** Live `SolubleMPNN` dry-run on `1` real `hp16` PDB yields `>= 10%` parsed survivors (up from `0/32`).
2. **Replace Brute-Force `T=0.25` with Compositional `--bias_AA` + Restored Tag-Charge Steering (`build_wave9_af3_manifest.py:352-377`, `build_w8_unmined_af3_manifest.py:95-120`):**
   - Run `SolubleMPNN` at **`T=0.15` (`1×32`) + `T=0.20` (`1×32`)** with global `--bias_AA '{"K": -0.6, "E": -0.6, "R": 0.6, "Q": 0.25, "N": 0.2, "T": 0.2, "D": 0.2}'` (or per-residue non-cleft surface bias) AND restore Tag-flank `--bias_AA_per_residue` (`B1..B3`, last 3 Tag residues: `{"K": 1.5, "R": 1.5, "D": -2.0, "E": -2.0}` excluding `omit_map` and `idx_d`).
   - **Pass criterion:** Across `3` real Wave-8 linear14 + `1` `hp16` PDBs, `FULL_PASS` (`_parse` + `ToxSynFilter`) rises from `1–2%` to **`>= 25%`**, with `mean_conf >= 0.36`, `100%` `K+E < 30%`, `100%` `Arg >= 2%`.
3. **Include Reactive `Asp B(idx_d)` in Triad-Shell Spectator Mask (`build_wave9_af3_manifest.py:92-120`, `build_w8_rescue_af3_manifest.py:61-88`):**
   - Add `Asp B(idx_d)` sidechain atoms `("CG", "OD1", "OD2")` to the triad point set for Catcher residues (`d_all < 5.5` or `d_CB < 6.8 & cos >= 0.50` -> ban `CHDEKRSNTQYW`), and explicitly add `G` (and optionally `S`) to `omit_map[f"B{idx_d+1}"]` to prevent reactive `DG`/`DS`.
   - **Pass criterion:** `0` unmasked Catcher residues `< 4.5 Å` from `Asp B(idx_d)` across all `3` test PDBs; `0%` reactive `DG`/`DS` in sampled Tags.
4. **Complete `check_p0_seq_hygiene_v21` (`score_v21_pipeline.py:66-92`):**
   - Add hard checks for `N[^P][ST]` (`HAS_NGLYCAN`), `R.[KR]R` (`HAS_FURIN`), and fix `Lys-Asn` window to `(i0 - 2, i0, i0 + 1)`. Log soft flags `REACTIVE_DS`, `TAG_DIBASIC`, `CATCHER_NG_DG`.
   - **Pass criterion:** `test_bug3` flips to `False` on `NLT`, `RKKR`, and Catcher `NGN`, and logs `REACTIVE_DS` on `w8_L104`.
5. **Fix `run_stage1a_v21_batch.py` (`:90-159`) to Score `apo1x` + Enforce `DH <= 600` + Log `q7_4`/`pI`:**
   - Pass `apo1x` top-1 CIF (falling back to `holo` Chain A ONLY if `apo1x` absent, with explicit `sol_source` field) into `_score_single_structure`; log `q7_4`, `pI`, and raise/log errors instead of silent `except Exception`; gate `dh_max_neg_patch_A2 <= 600.0` inside `all_ok` (and soft-flag `dh_max_pos_patch_A2 > 250.0`).
   - **Pass criterion:** `bb08_res3` logs `apo1x DH_neg = 623.5 Å²` (`dh_ok=False`), `bb08_az21` logs `apo1x PPC = 520.1 Å²` (`ppc_warn=True`), `ctl_spy003` passes (`348.1 Å²`, `PPC=0.0`).

### P1 — Biophysical & FTO Calibration Upgrades (Before Round 1 Gene Order Lock)

6. **Fix `A3D` Sum Formula & Replace Uncalibrated `CamSol` Proxy (`run_p3_solpatch_xval.py:71-76, 460-500`):**
   - Implement true unnormalized Aggrescan3D spatial sum (or standard SAP `sum_j (SASA_j / SASA_max_j) * H_j` over `R = 5 Å` and `10 Å` shells) and recalibrate thresholds on `N = 29` `p3_solpatch_panel` (so `AUROC` & threshold trigger rates are empirically non-zero!). For `CamSol_min7`, either implement Sormanni's full z-normalized intrinsic equation + gatekeeper/alternation terms or recalibrate the existing lookup-table warning cutoff empirically on `N = 29` (`< -0.55`, matching `sprint2_utils.py:71` `-0.53`!).
7. **Fix `compute_fto_identities` Length-Dilution & Unified Patent DB (`sprint2_utils.py:160-163`, `score_bakeoff_filters.py:88-209`, `run_stage1a_v21_batch.py`):**
   - Normalize global/semi-global identity by **`min(len(q), len(r))`** (or query length `len(q)`) AND add mandatory **`EP 2 534 484 B1 [0039]` 20-aa sliding-window + Smith-Waterman (`< 70%` hard cap, `< 55%` warning)** against a single consolidated JSON merging `EXTRA_BLACKLIST_CATCHERS` + `spy_patented_seqs.json` + `competitor_patented_seqs.json` (`116` seqs), wired into BOTH `build_wave9_af3_manifest.py` and `run_stage1a_v21_batch.py`.
   - **Pass criterion:** Exact 100-aa `4MKM_Cpe0147` and 85-aa `3B2M_Spy0128` fragments score `100.0%` (FAIL); all `8` active finalists pass `< 70%` `EP [0039]`.
8. **Surgical Non-Cleft Surface Polishing Sprint for Active De Novo Finalists:**
   - Run a small (`~15 min` CPU + `~20 min` AF3) non-cleft (`d_T > 8 Å, d_tri > 10 Å, rASA >= 0.30`) `K->R / E->Q,N,T` polish on **`w8_L104_Y66F`** (+ single-mut `Tag S9T/A` check for `D8-S9`) and (contingent on C1/C4 exoneration) **`bb08_res3` & `bb08_az21`**, validating every polished variant with `3-seed AF3` + `3D-RISM` + `apo1x DH/PPC` before Round 1 ordering.

### P2 — Nice-to-Have Hygiene
9. **Sync `check_sequence_hygiene` `win20 <= 0.45` (`build_sprint3_diversity.py:269`)** to `<= 0.55` (aligned with `EP [0039]` `70%` margin) so valid de novo leads like `bb08` (`50%` ungapped vs `9N2Y_LM1843`) aren't spuriously asserted out if re-screened through legacy helpers.
