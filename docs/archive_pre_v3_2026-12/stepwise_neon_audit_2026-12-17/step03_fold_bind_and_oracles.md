# Step 3 Hostile-Forensic Audit — Structure Prediction, Pre-Reactive Binding (`Kd`), Apo Cleft Retention & Orthogonal Oracle Validation

- **Step Team-Leader:** `step3-fold-bind` (`gemini-4-neon-high`)
- **Date:** `2026-12-17`
- **Scope (Step 3 of 6):** `AF3`, `Boltz-2`, `Chai-1`, `Rosetta InterfaceAnalyzer`, and `Pillar 0b / 1 / 2` across `scripts/r2_calibration/run_af3_controls_r2.py`, `scripts/r1_final_sprints/{score_sprint1_stage1,score_v21_pipeline,run_stage1a_v21_batch,run_boltz2_c4}.py` (at `HEAD 38d1011`), and real on-disk predictions (`N = 23` controls, `bb08`, `w7_L98`, `w8_L104`/`Y66F`, `A0A9X2`/`Tsteer2`, `E6MHV8_500`).
- **Overall Verdict:** **`CRITICAL`** — **6 `P0` blocking bugs**, **2 `P1` high-risk leaks**, and **2 `P2` hygiene/sampling upgrades** empirically verified (`8/8 PASSED`).
- **Reproducible Real-Artifact Verification Suite:** [`tests/stepwise_audit_2026-12-17/test_step03_fold_bind.py`](file://<CONTROL_ROOT>/peptide_tag/tests/stepwise_audit_2026-12-17/test_step03_fold_bind.py)
  - Command executed on `work`: `<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python <DATA_ROOT>/peptide_tag/tests/stepwise_audit_2026-12-17/test_step03_fold_bind.py` (`8/8 PASSED` in `32 s`, `0` mocks, `0` edits to production scripts).

---

## Executive Scorecard (`[TEST-CONFIRMED]` / `[TEST-REFUTED]`)

| ID | Finding & Location (`file:line`) | Priority | Verification Tag & Test | Raw Measured Proof (from `work`) |
|---|---|---|---|---|
| **F1** | `compute_pinc` (`run_af3_controls_r2.py:474–525`) is **NOT** Badonyi & Tóth-Petróczy (`PMC13488364`) sphere-intersection `Pinc`; uses invented `1/(1+(PAE/10)^2)` | **P0** | **`[TEST-CONFIRMED]`** `test_01` | Scrambled `scr_v2` decoys saturate at **`0.5350–0.8428`** (`bb08=0.6585`, `w7_L98=0.5350`, `A0A9X2=0.6272`, `w8_Y66F=0.8428`); `N=23` Work8 vs Rest15 `AUROC = 0.5667` (vs `0.6417` true sphere-intersection `Pinc`). |
| **F2** | `ipsae_min_best >= 0.22` (`run_stage1a_v21_batch.py:141–144`) gates a **`mean`-anchored cutoff on `best`** + `seed_sd` uses `ddof=0` (`score_sprint1_stage1.py:616`) | **P0** | **`[TEST-CONFIRMED]`** `test_02` | `ctl_spy003` has `ipsae_min_mean=0.2180` vs **`ipsae_min_best=0.3117`** (`min(Work8)=0.3117`); gating `best >= 0.22` leaks **`12/15` (80%)** non-Work8 controls (vs `9/15` on `mean`) while still killing `A0A9X2_Tsteer2` (`best=0.2130, mean=0.1887`). `ddof=0` understates 3-seed SD by `1.225×` (`0.0180` vs `0.0220`). |
| **F3** | `preformed_core_bb_hb >= 7` (`score_v21_pipeline.py:174,205,220`) uses `abs(i-j) >= 5`, **discarding all α-helical `i,i+4` H-bonds**; `HANDOFF.md:21`/`spec_v30:41` "`w8_Y66F = 29`" is false | **P0** | **`[TEST-CONFIRMED]`** `test_03` (`w8_Y66F=29` **`[TEST-REFUTED]`**) | `bb08_res3/az21` has only **`5`** holo `|>=5|` HBs (`55` helical `|==4|`) -> **mathematically unpassable** (`0/25`). `w7_L98` retains **`6/6` (100%)** holo `|>=5|` HBs AND **`43/43` (100%)** helical HBs across `15/15` apo1x models yet fails `>=7` (`0/15`). `w8_L104_Y66F` measures **`18.0`** (18/18 nonlocal, 32/33 helical), **NOT `29`**. |
| **F4** | `p2_denovo_triage` (`score_v21_pipeline.py:336`) omits the `spec_v30:54` `<25%` β-strand fold check; `bb08` fails Tier-1 in Sprint C2 Rosetta | **P0** | **`[TEST-CONFIRMED]`** `test_04` | Unconditional `dG<=-65, pack>=0.60, sc>=0.72` leaks **`2/15` β-sandwich negative controls** (`ctl_spy001_sdytag`, `ctl_3phs`). Sprint C2 3-seed `oversample=100` fails Tier-1 on BOTH `bb08` leads (`res3: -84.575/0.6203/0.7407`; `az21: -82.988/0.6210/0.7470`). |
| **F5** | Fail-open gates, missing Pillar 1/P0 hard gates (`run_stage1a_v21_batch.py:122–158`, `score_sprint1_stage1.py:170–184,655–668`), and `best_by_rank` under-reporting decoy `max(ipSAE)` | **P0** | **`[TEST-CONFIRMED]`** `test_05` | `p0b_ok=True` fails **OPEN** on missing `apo1x` (and runs on natural MSA splits); Pillar 1 (`exit_cone`, `cis-Pro`, `qC*qT<0`), `DH150<=600`, N-glycan, & furin are **unwired** in `run_stage1a_v21_batch.py`. `score_sprint1_stage1.py` fails **OPEN** on `NaN` `apo2x/scr_v2` & omits `oversample 100`. `best_by_rank` under-reports `true_max(scr_v2)` by `+0.1099` (`E6MHV8`: `0.0319` vs `0.1418`) and `+0.0463` (`res3`: `0.2660` vs `0.3123`). |
| **F6** | `bb08_res3` Sprint-1 Chai-1 fails **`5/5` models via 180° hairpin inversion** (`ipSAE_max=0.0174–0.0181`), silently ignored by `score_sprint1_stage1.py` | **P0** | **`[TEST-CONFIRMED]`** `test_06` | `5/5` models: Catcher `cRMSD=0.46–0.65 Å` (`ptm=0.824`), Tag `tagRMSD=16.19–16.29 Å`, **`cos(hairpin_axis) = -0.982 to -0.988`** (180° flipped), `iptm=0.240–0.243`, `ipMax=0.0174–0.0181`, `ipMin=0.0112–0.0116`. `az21` never finished (`37/77` jobs). |
| **F7** | `scr_v2` non-determinism across scripts + missing 3-scramble gate (`spec_v30:21`) + `0/23` controls calibrated on `scr_v2` | **P1** | **`[TEST-CONFIRMED]`** `test_07` | Same Tag `MKKITAIDSVIKEA` received **3 different scrambles**: `w8_WT` `KMKIDVIETIAAKS` (`0.1350/0.1654`), `w8_Y66F` amphipathic `SEDIAKAKVITMKI` (**`0.4230/0.5882 FAIL`**), `C4` `KKEIKTADMSAVII`. `0` 3-scramble AF3 runs exist on disk; `0/23` `xval_tier1` controls have `scr_v2`. |
| **F8** | `Boltz-2 C4` (`run_boltz2_c4.py` at `HEAD 38d1011`): self-cognate "decoys", unsplit `sfGFP` cargo Chain B, & massive Boltz-2 `apo` homomer false positives | **P1** | **`[TEST-CONFIRMED]`** `test_08` | Commit `38d1011` fixed `seed_202/303` drop (`[TEST-CONFIRMED]`), **but**: `ctl_spy003__decoy_spy003` & `ctl_dog__decoy_dogtag` run self-cognate Tags as decoys; `cargo_sfgfp_n/c` never computes `nontag_ipSAE` or `tag_ca_rmsd`; prior Boltz-2 monomeric controls gave **`apo2x ipTM = 0.8973 (Spy001), 0.8660 (Spy003), 0.8060 (Dog)`**; `ctl_dnipb2_split` flips to `zero_msa=True` vs `u=390` MSA in `xval_tier1`. |

---

## Detailed Forensic Answers to the 3 Step-3 Audit Questions

### Q1. Are `ipsae_min_best >= 0.22` + `Pinc` + `preformed_core_bb_hb >= 7` + `p2_denovo_triage` sound — or leaking FPs / killing hits?

**Verdict: `CRITICAL` — BOTH leaking false positives AND mathematically killing valid helical/mixed hits.**

1. **`compute_pinc` (`run_af3_controls_r2.py:474–525`) is an invalid substitute (`[TEST-CONFIRMED]`, `test_01`):**
   - Badonyi & Tóth-Petróczy (`PMC13488364`, *Protein Sci.* 2026) define residue-pair contact probability geometrically via the **volume intersection of an uncertainty sphere $S_u$ ($R_u = \text{PAE}$) and a contact sphere $S_c$ ($R_c$)** divided by $V(S_u)$.
   - Line `524` instead computes `mean(1.0 / (1.0 + (sym_pae / 10.0) ** 2))` — an invented `d0 = 10.0 Å` Lorentzian where even poor `PAE = 8.0 Å` yields `0.61`. Consequently, **4/4 real `scr_v2` scrambled decoys saturate at `0.535–0.843`**, and `N = 23` `AUROC(Work8 vs Rest15)` is only **`0.5667`** (the weakest AF3 metric; true sphere-intersection `Pinc` drops decoy scores by `0.17–0.19` and lifts `N=23` AUROC to `0.6417`).
2. **`ipsae_min_best >= 0.22` (`run_stage1a_v21_batch.py:141–144`) has a statistic/threshold mismatch (`[TEST-CONFIRMED]`, `test_02`):**
   - `spec_v30:35` anchored `0.22` to `ctl_spy003` **`ipsae_min_mean = 0.2180`**, yet `run_stage1a_v21_batch.py:141,144` gates **`ipsae_min_best`** (where `ctl_spy003 = 0.3117` and `min(Work8) = 0.3117`).
   - Result: `ipsae_min_best >= 0.22` leaks **`12/15` (80%)** negative/MID controls (`ctl_sdy_dang_short=0.3217`, `ctl_dnipb2_split=0.2276`, `ctl_3kptN=0.2576`, `ctl_3phs=0.4158`, `ctl_dnipb1_split=0.2726`, etc.), while still rejecting active lead **`A0A9X2_Tsteer2`** (`ipsae_min_best=0.2130`, `ipsae_min_mean=0.1887`). Meanwhile `AUROC(Work8 vs Rest15)` across all `23/23` controls (`ctl_spy002` included: `ipMinB=0.3377, ipMinM=0.2821, ipMaxB=0.7410`) is `0.7833` for `ipsae_min_best` vs `0.7333` for `ipsae_min_mean` / `ipsae_max_best` — confirming `ipsae_min` is useful, **if** threshold and statistic match (`ipsae_min_mean >= 0.21` or `ipsae_min_best >= 0.28`, calibrated separately on `0-MSA` via C3!).
   - Also confirmed: `score_sprint1_stage1.py:616` computes `seed_sd` with `ddof=0` instead of `ddof=1`, understating 3-seed sample SD by `sqrt(3/2) = 1.2247×` (`A0A9X2_Tsteer2`: `0.0180` vs true `0.0220`).
3. **`preformed_core_bb_hb >= 7` (`score_v21_pipeline.py:174,205,220`) is fold-broken (`[TEST-CONFIRMED]`, `test_03`):**
   - Restricting to `abs(i - j) >= 5` **deletes 100% of α-helical `i -> i+4` backbone H-bonds**.
   - On `bb08_res3` & `bb08_az21`, the **holo** core has `55` helical `|==4|` HBs and only **`5`** nonlocal `|>=5|` HBs (`4/5` retained in `apo1x`) — making `>= 7` **mathematically impossible** on any predominantly α-helical fold (`bb08`, `w7_L98`, and Wave-9 helical bundles)!
   - On `w7_L98`, the holo core has `43` helical HBs and **`6`** nonlocal HBs, and `apo1x` retains **`6/6 (100%)` nonlocal AND `43/43 (100%)` helical HBs across all `15/15` models** (`min=6, max=6`), yet `>= 7` forces `p0b = 0/15`.
   - **`[TEST-REFUTED]`** the `HANDOFF.md:21` & `spec_v30:41` claim that `w8_L104_Y66F` has `preformed_core_bb_hb = 29`: real measured value is **`18.0`** (`18/18` nonlocal `|>=5|`, `32/33` helical `|==4|`, `80/87` total `|>=3|`).
   - **MSA-regime asymmetry (`23/23` controls):** Across `N = 16` `xval_tier1` apo controls (all run WITH MSA), `ctl_3phs` (`u=2,219`, insoluble) scores `bb5=24.0, p0b=25/25`, `ctl_3kptN` (`u=11,320`, insoluble) scores `bb5=19.0, p0b=18/25`, and `ctl_dnipb2_split` (`u=390`, hexamer) scores `bb5=30.0, p0b=17/25`; only `ctl_dnipb1_split` fails (`bb5=2.0, p0b=0/25`). This confirms `Pillar 0b` MUST remain strictly restricted to `0-MSA` de novo designs (and C3 `0-MSA` anchor calibration is mandatory before freezing cutoffs).
4. **`p2_denovo_triage` (`score_v21_pipeline.py:336`) & Stage-1A wiring leaks (`[TEST-CONFIRMED]`, `test_04`–`test_05`):**
   - `p2_denovo_triage` (`dG <= -65, pack >= 0.60, sc >= 0.72`) omits the `spec_v30:54` `<25%` β-strand fold check, leaking **`2/15` β-sandwich negative controls** (`ctl_spy001_sdytag` `-69.51/0.695/0.7376`, `ctl_3phs` `-69.49/0.645/0.7718`) directly into `stage1a_v30_triage_pass`.
   - `run_stage1a_v21_batch.py:122–126` fails **OPEN** (`p0b_ok = True`) when `apo1x_dir` is absent, runs `Pillar 0b` on natural MSA splits whenever `apo1x_dir` exists, and **never gates** Pillar 1 (`score_exit_cone`, `cis-Pro |omega| < 90°`, `qC × qT < 0`), `DH150mM <= 600 Å²`, N-glycan (`N-X-[ST]`), or furin (`R-X-[KR]-R`).
   - `evaluate_af3_dir_metrics` (`score_sprint1_stage1.py:599–602,629`) reports `best_ipsae` from the highest-`ranking_score` model rather than `max(ipsae)` across all 15 models, under-reporting worst-case `scr_v2` / `apo2x` binding by up to `+0.1099` (`E6MHV8__scr_v2`: `0.0319` vs true max `0.1418`; `res3__scr_v2`: `0.2660` vs `0.3123`; `A0A9X2_Tsteer2__scr_v2`: `0.2957` vs `0.3170`).

---

### Q2. How severe are `w7_L98`'s `1–20` flap and `bb08`'s `Chai-1 = 0.018` disagreement?

1. **`w7_L98` `1–20` Induced-Fit Flap — `MODERATE-HIGH` Biophysical Risk (distinct from the `preformed_core_bb_hb = 6` code bug) (`[TEST-CONFIRMED]`, `test_03`):**
   - The `preformed_core_bb_hb = 6 < 7` failure itself is a **pure metric bug** (`6/6 = 100%` nonlocal + `43/43 = 100%` helical HBs retained in `15/15` apo1x models).
   - **However, the `1–20` flap is a REAL biophysical liability:** while core `21–98` is rock-solid (`apo1x core CA-RMSD = 0.41 Å`, `pLDDT = 88.8`, `dgap_core_p90 = +0.36 Å`; `5 ns` apo MD `core 21–98 = 0.96 Å` at `310 K` / `1.31 Å` at `350 K`), residues `1–20` supply **`15/44 (34%)` of the holo Tag-binding cleft wall** yet swing **`11.68 Å`** (range `3.83–14.33 Å`, `pLDDT = 52.0`) **OUTWARD** (`dgap_flap_p90 = +8.24 Å`, `mean = +1.43 Å`) in `apo1x` and drive whole-domain `350 K` `5 ns` apo MD RMSD to **`3.763 Å` (`max = 6.606 Å > 3.5 Å` FAIL)**.
   - **Kinetic impact:** Because the flap opens *outward* rather than collapsing shut, initial cleft access is unblocked — **but** productive binding requires **coupled folding-upon-binding of a 20-aa N-terminal lid** (`~8–15 kcal/mol` reorganization/entropic penalty -> elevated $K_d$, slower induced-fit $k_{\text{on}}$, and *E. coli* proteolytic/aggregation risk on the disordered 20-aa N-tail). Must gate `w7_L98` with `50 ns` `310 K` apo MD + `C4` Boltz-2 before wet-lab ordering; keep as a secondary shot, not primary workhorse.
2. **`bb08` (`res3` / `az21`) `Chai-1 = 0.018` + Sprint C2 Rosetta `pack = 0.620` — `HIGH / BLOCKING` Until `C4` Boltz-2 + `C1` Post-Patch TI Resolve It (`[TEST-CONFIRMED]`, `test_04`, `test_06`):**
   - Across **`5/5` Sprint-1 Chai-1 models** (`res3_D41S_K43E_0cys__T2_WT__holo`), Chai-1 folds the Catcher identically to AF3 (`cRMSD = 0.46–0.65 Å`, `ptm = 0.824`) **but docks the pseudo-symmetric β-hairpin `T2_WT` (`RVSYRVSEGTYSDQVQ`) flipped `180°` (`cos(hairpin_axis) = -0.982 to -0.988`, `tagRMSD = 16.19–16.29 Å`, `iptm = 0.240–0.243`, `ipSAE_max = 0.0174–0.0181`, `ipSAE_min = 0.0112–0.0116`)**!
   - Combined with Sprint C2 3-seed Rosetta Tier-1 failure (`res3: pack=0.6203, sc=0.7407`; `az21: pack=0.6210, sc=0.7470`), `0/25` `Pillar 0b` (`dgap_p10 = -6.66 / -7.80 Å`, `wHB = 3.0`), `50 ns` apo cleft collapse (`p_open = 0.0`), and `1/3` post-patch `20 ns` TI (`rep1` `4.50 / 4.29 Å`), an inverted non-productive hairpin basin (`Asp13` ~16 Å from `Lys95`/`Glu87`) is a classic dead-end trap. **`bb08` MUST PASS `C4` Boltz-2 (`Tag CA-RMSD <= 2.5 Å`, `cos(hairpin_axis) > +0.85`) AND `C1` pure-`syn` TI parity AND `1 × 20 ns` untethered pre-reactive holo MD before receiving `3` Round-1 gene slots.**

---

### Q3. Are `scr_v2` / 3-scramble counter-screens and `Boltz-2 C4` truly orthogonal and leak-free?

**Verdict: `NEEDS_FIX` (`P1`) — NOT yet leak-free or calibrated.**

1. **`scr_v2` / 3-Scramble Counter-Screen (`[TEST-CONFIRMED]`, `test_07`):**
   - **Non-deterministic scramble drift:** The exact same Tag (`MKKITAIDSVIKEA`) received **3 different scrambles** across `Wave-8` (`KMKIDVIETIAAKS`, `0.135/0.165`), `w8_rescue` (`SEDIAKAKVITMKI`, **`0.423/0.588 FAIL`** — an alternating amphipathic β-strand), and `C4` (`KKEIKTADMSAVII`).
   - **Unimplemented 3-scramble gate:** `spec_v30:21` mandated `3` independent scrambles (`seeds=[42, 137, 271]`, `<4` WT matches) whenever `scr_v2 >= 0.25`, yet **`0` 3-scramble runs exist on disk** for `w8_L104_48_s5_Y66F` and `run_stage1a_v21_batch.py` has **no multi-scramble parser/gate**.
   - **Zero control baseline:** `0/23` `xval_tier1` controls have `scr_v2` scores on disk (pending `C3`).
2. **`Boltz-2 C4` (`run_boltz2_c4.py` at `HEAD 38d1011`, `[TEST-CONFIRMED]`, `test_08`):**
   - **Already fixed in `38d1011`:** `seed_202/303` `boltz_results_msa_cached` drop and `{stem}_0.csv` fallback were properly replaced with `seed_101/{processed,msa}` symlinks (`[TEST-CONFIRMED]`).
   - **4 remaining leaks:**
     1. **Self-cognate "decoys" (`run_boltz2_c4.py:128–132`):** `ctl_spy003__decoy_spy003` and `ctl_dog__decoy_dogtag` feed each Catcher's **own cognate Tag** under `decoy_*` (and `ctl_spy001_e77d__decoy_spy003` feeds high-affinity cognate `SpyTag003`), corrupting any automated decoy summary unless filtered by cognate exclusion.
     2. **Cargo `sfGFP` host-hijack blind spot (`run_boltz2_c4.py:195–200,228`):** `cargo_sfgfp_n/c` scores `ipSAE` over the entire `260-aa` Chain B (`sfGFP+linker+Tag`), never separating `tag_ipSAE` vs `nontag_ipSAE <= 0.05` and never computing `tag_ca_rmsd_vs_af3` or `host_core_rmsd <= 1.5 Å` (`5-Point Host-Integrity Gate`).
     3. **Uncalibrated Boltz-2 `apo` homomer false positives (`controls_boltz2_all_summary.tsv`):** Prior Boltz-2 predictions on experimentally monomeric controls gave **`apo2x ipTM = 0.8973 (Spy001), 0.8660 (Spy003), 0.8060 (Dog)`** — proving `Boltz-2 apo4x/6x` cannot hard-reject leads without subtracting/referencing monomeric control baselines (`Spy003`/`Dog` in `C4`).
     4. **`MSA` mismatch & `n = 3` sample variance:** `ctl_dnipb2_split` runs `zero_msa=True` in `C4` vs `u=390` MSA in `xval_tier1` (intentional for de novo parity, but must NOT be compared directly to `xval_tier1` MSA scores), and `--diffusion_samples 1` across `3` seeds yields only `3` models total (use `--diffusion_samples 3` on final `6–8` Round-1 nominees for `n = 9` models).

---

## Concrete, Prioritized Fix Plan (For Master Fix Plan & v2 Deep Research Audit)

### P0 — Blocking Bugs (Fix Before Wave-9 Scoring & Round-1 Finalist Selection)

1. **Replace fake `compute_pinc` with exact Badonyi & Tóth-Petróczy (`PMC13488364`) sphere-intersection volume (`scripts/r2_calibration/run_af3_controls_r2.py:474–525`):**
   - *Logic:* For all inter-chain contact pairs (`d_CB <= 8.0 Å`), compute exact $P_{ij} = V(S_u(R_u=\text{PAE}_{ij}) \cap S_c(R_c=8.0\text{ Å})) / V(S_u)$ (symmetrized `0.5*(P_AB + P_BA)`), fallback `contact_probs >= 0.50` only if CIF absent.
   - *Falsifiable pass criterion:* On real `test_01` artifacts, `scr_v2` decoys (`bb08_res3`, `w7_L98`, `A0A9X2`) drop from `0.535–0.659` to `< 0.48`, and `N = 23` `Work8 vs Rest15` AUROC rises from `0.5667` to `>= 0.64`.
2. **Fix `ipsae_min` threshold-statistic alignment & `ddof=1` `seed_sd` (`scripts/r1_final_sprints/score_sprint1_stage1.py:616`, `run_stage1a_v21_batch.py:141–149`):**
   - *Logic:* (a) Change `np.std(seed_means)` -> `np.std(seed_means, ddof=1)` (`score_sprint1_stage1.py:616`). (b) Gate **`ipsae_min_mean >= 0.21`** (matched to `ctl_spy003 = 0.218`, cutting non-Work8 leakage from `12/15` -> `9/15`) OR **`ipsae_min_best >= 0.28`** (once calibrated on `C3 0-MSA` anchors — never mix `mean`-derived `0.22` with `best`!). Keep `A0A9X2_Tsteer2` (`mean=0.1887, best=0.2130`) explicitly flagged for `5-seed` AF3 + `C4` Boltz-2 adjudication rather than silent rescue. (c) In `evaluate_af3_dir_metrics`, add **`ipsae_max_all = max(m["ipsae"])`** and **`iptm_max_all = max(m["iptm"])`** and gate `apo2x` and `scr_v2` against `ipsae_max_all` (true worst-case across all 15 models), not `best_by_rank`.
   - *Falsifiable pass criterion:* `A0A9X2_Tsteer2` `seed_sd == 0.0220 ± 0.0005`; `E6MHV8__scr_v2` reports `scr_ipsae_max_all == 0.1418` (not `0.0319`); `8/8` Work8 controls pass the aligned `ipsae_min` gate.
3. **Replace fold-broken `preformed_core_bb_hb >= 7` (`|i-j| >= 5`) with fold-aware core retention (`scripts/r1_final_sprints/score_v21_pipeline.py:164–251`):**
   - *Logic:* Compute BOTH (i) **`preformed_core_hb_frac = |apo_hb4 & holo_hb4| / max(1, |holo_hb4|)`** using **`|i - j| >= 4`** (captures α-helices AND β-sheets; require `>= 0.75` and `|apo_hb4 & holo_hb4| >= 15`) AND (ii) **cleft-wall apo completeness (`frac_wall_plddt_ge75 >= 0.80` & `dgap_p90 <= 4.0 Å`)** to directly catch `w7_L98`-type disordered induced-fit flaps (`15/44` wall res at `pLDDT=52.0`, `dgap_p90=+8.24 Å`) without falsely killing intact helical cores! Restrict `Pillar 0b` strictly to `0-MSA` de novo (`is_denovo` flag) and **fail CLOSED** (`p0b_ok = False`) when `is_denovo=True` and `apo1x_dir` is missing (`run_stage1a_v21_batch.py:121–126`).
   - *Falsifiable pass criterion:* `w8_L104_Y66F` (`50/51 = 98%`, `pLDDT_wall=100%`) `PASS 15/15`; `ctl_dnipb1_split` (`3/20 = 15%`) `FAIL 0/25`; `w7_L98` core retention `PASS` (`49/49 = 100%`) while `flap_wall` explicitly flags `DISORDERED_FLAP (15/44 wall res pLDDT<75, dgap_p90=+8.24 Å)`.
4. **Enforce fold-stratified `p2_helical_triage` + wire missing Pillar 0/1 hard gates (`scripts/r1_final_sprints/score_v21_pipeline.py:66–92,336`, `run_stage1a_v21_batch.py:82–158`, `score_sprint1_stage1.py:170–184,655–668`):**
   - *Logic:*
     - Compute Catcher β-strand fraction (DSSP or `|i-j| >= 5` non-local BB-HB ratio) and restrict `p2_helical_triage` (`dG <= -65, pack >= 0.60, sc >= 0.72`) strictly to **de novo non-β-sandwich folds (`beta_frac < 0.25`)**, keeping β-sandwich Tier-1 (`pack >= 0.675, sc >= 0.755`).
     - Wire into `run_stage1a_v21_batch.py`: `score_exit_cone` (`exit_cone_pass`), `0` `cis-Pro` (`|omega| < 90°`), `qC * qT < 0`, `dh_max_neg_patch_A2 <= 600.0` (on `apo1x` Chain A per Step 2), and add N-glycan (`N[^P][ST]`) + furin (`R.[KR]R`) regexes to `check_p0_seq_hygiene_v21`.
     - Fix `score_sprint1_stage1.py` to fail **CLOSED** on `NaN` `apo2x`/`scr_v2` and add `-packstat::oversample 100` (or deprecate in favor of `run_stage1a_v21_batch.py`).
   - *Falsifiable pass criterion:* `ctl_spy001_sdytag` and `ctl_3phs` both return `p2_helical_triage == False` (`0/15` β-sandwich negative leakage); synthetic `N-glycan`/`furin`/`NaN-apo2x` inputs all return `False`.
5. **Adjudicate `bb08` (`res3`/`az21`) before Round-1 allocation:**
   - *Gate:* Require `C4` Boltz-2 (`Tag CA-RMSD <= 2.5 Å`, `cos(hairpin_axis) > +0.85`, `ipsae_min` beats decoys) + `C1` pure-`syn` TI parity (`>= 2/3`) + `1 × 20 ns` untethered pre-reactive holo MD before locking `bb08` genes.

### P1 — High-Priority Orthogonal Oracle & Counter-Screen Fixes (Pre-Order)

6. **Deterministic 3-scramble counter-screen (`scripts/r1_final_sprints/run_stage1a_v21_batch.py`, `build_wave9_af3_manifest.py`):**
   - *Logic:* Canonicalize one shared `make_asx_preserving_scrambles(tseq, asx_pos, seeds=(42, 137, 271))` helper (enforcing `< 4` positional WT matches and rejecting alternating-hydrophobic β-register mimicry unless checked across all 3 seeds); run `3` scrambles on `w8_L104_48_s5_Y66F` (and any finalist with single-scramble `scr_v2 >= 0.25`) requiring median `scr_ipsae_mean < 0.30` and `<= 1/3` scrambles `>= 0.50` max.
   - *Falsifiable pass criterion:* Same `tseq` produces identical deterministic scramble(s) across `Wave-8`, `w8_rescue`, `Wave-9`, `C3`, and `C4`; `w8_L104_48_s5_Y66F` gets an explicit 3-scramble specificity verdict (`PASS`/`FAIL`).
7. **Fix `Boltz-2 C4` post-processing & control scoring (`scripts/r1_final_sprints/run_boltz2_c4.py:128–245`):**
   - *Logic:* (a) Tag cognate pairs (`ctl_spy003__decoy_spy003`, `ctl_spy001_e77d__decoy_spy003`, `ctl_dog__decoy_dogtag`, `ctl_sdy_dang_short__decoy_spy003`) as `is_cognate_control=True` (or swap in non-cognate `Myc16` decoy) so decoy summary stats are uncontaminated. (b) For `cargo_sfgfp_n/c`, slice Chain B PAE into **`tag_ipSAE`** vs **`nontag_ipSAE`** (`<= 0.05` gate) and compute **Catcher-aligned `tag_ca_rmsd_vs_af3` (`<= 2.5 Å`)** + `sfgfp_core_rmsd` (`<= 1.5 Å`). (c) Interpret `apo4x`/`apo6x` strictly relative to `C4` monomeric controls (`ctl_spy003`, `ctl_dog`) rather than raw `ipTM < 0.58`.
   - *Falsifiable pass criterion:* Unit test on `C4` outputs verifies `0` self-cognate pairs inside decoy-max calculation, finite `nontag_ipSAE` & `tag_ca_rmsd` on all `cargo_sfgfp_n/c` rows, and calibrated `apo4x/6x` delta vs `ctl_spy003`/`ctl_dog`.

### P2 — Nice-to-Have / Statistical Rigor

8. **Upgrade `C4` final Round-1 nominees to `--diffusion_samples 3` (`9` models across `3` seeds) and freeze `C5` prospective v3.0 cutoffs with 6-lineage / 8-cluster bootstrap 95% CIs separated by `0-MSA` vs `paired-MSA` regime before scoring `Wave-9`.**
