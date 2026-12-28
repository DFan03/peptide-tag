# Step 6 Hostile-Forensic Biophysical & Strategic Audit: Pre-Order 5-Point Cargo Gate, FTO/IP Posture, Wet-Lab Failure Modes & Round-1 `<= 20`-Gene Portfolio

- **Auditor (Step 6 Team-Leader):** `step6-cargo-port` (`gemini-4-neon-high`)
- **Date:** `2026-12-17`
- **Overall Step-6 Verdict:** **`CRITICAL`** *(0 active finalists have passed — or even run — the 5-Point Multi-Host Terminal Cargo Gate; the existing 5-point gate script has a `96.7%` false-negative rate on `SpyCatcher003` plus a silent `NaN` bypass; `Boltz-2 C4` starves `sfGFP` of MSA; Wave-8 leads are missing from the FTO audit; and `6/6` active de novo Catchers violate `ToxSynFilter` while several finalists carry unmitigated catalytic/selectivity traps. Every defect is cleanly fixable BEFORE order lock.)*
- **Reproducible Verification Suite (`7 passed in 5.49s` on `work`):**
  - Script: [`tests/stepwise_audit_2026-12-17/test_step06_cargo_gate_and_portfolio.py`](file://<CONTROL_ROOT>/peptide_tag/tests/stepwise_audit_2026-12-17/test_step06_cargo_gate_and_portfolio.py)
  - Command: `STEP06_FTO_DIR=/tmp/step06_fto <DATA_ROOT>/miniforge3/envs/rfd4/bin/pytest -v -s /tmp/test_step06_cargo_gate_and_portfolio.py`

---

## 1. Forensic Audit of the 5-Point Multi-Host Terminal Cargo Gate & Script Readiness

### 1.1 `[TEST-CONFIRMED]` (`T01`) — ZERO Active Finalists Have Completed (or Even Run) the 5-Point Cargo Gate
- **Evidence:** `work:<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/` & `scripts/r1_final_sprints/build_sprint1_denovo.py:628-666`.
- **Measured Output (`T01`):**
  - `sprint1/.done_sprint1_stage1b_af3` exists as a **0-byte sentinel** (Dec 16 14:38), **YET `stage1b_af3/preds` contains `0` predictions and `sprint1_stage1b_host_summary.tsv` does not exist (`False`)**!
  - Even its `55` assembled JSONs (`stage1b_af3/stage1b_af3_jobs.json`) target ONLY the **eliminated Tag `T2_E8Q_Q14K_Q16K`** (`0/8` TI-MD FAIL), with **`0` jobs for `T2_WT`** and **`0` jobs for intact dimeric `1HZH Fc` (`H+K`)**.
  - Across ALL other active finalist roots (`track3b_wave7`, `track3b_wave8`, `w8_rescue_af3_2026-12-17`, `exh_miner_af3_2026-12-16`, `exh_miner_batch2_af3_2026-12-17`), there are **`0` terminal-host (`sfGFP`/`MBP`/`1HZH`) AF3 predictions on disk**.
  - **Missing generic script:** No unified pre-order Stage-1B builder exists that accepts arbitrary `0-MSA` de novo AND `MSA` natural Catcher+Tag pairs across `sfGFP_N`, `sfGFP_C`, `sfGFP_C_his6`, `MBP_N`, `MBP_C`, and intact dimeric `1HZH_Fc_dimer_HC_C` (`H+K`).

### 1.2 `[TEST-CONFIRMED]` (`T02a`, `T02b`) — Two Severe Code/Calibration Bugs Inside `score_xval_tier1.py:score_host_cif()`
- **Evidence:** [`scripts/xval_optionA/score_xval_tier1.py:216-469`](file://<CONTROL_ROOT>/peptide_tag/scripts/xval_optionA/score_xval_tier1.py#L216-L469) & `work:<DATA_ROOT>/peptide_tag/results/xval_2026-12-15/tier1_host_integrity.tsv`.
- **Bug A — Silent `NaN` Bypass on `nontag_ipSAE` (`score_xval_tier1.py:445`) `[TEST-CONFIRMED]` (`T02a`):**
  - Line `445` reads: `and (not math.isfinite(nontag_ipsae) or nontag_ipsae <= 0.05)`.
  - On real `af3_host_sfGFP_C_spy003/seed-202_sample-0`: calling `score_host_cif(..., conf_json=None)` produces `nontag_ipSAE = nan`, yet **`host_gate_all_pass = 1`**. Any missing/corrupt AF3 confidence JSON or Boltz-2 `.npz` mismatch silently passes Gate 5!
- **Bug B — `96.7%` False-Negative Catastrophe on Gold-Standard `SpyCatcher003` Terminal Controls (`T02b`):**
  - Across all `60` terminal-host AF3 models of **`ctl_spy003`** in `tier1_host_integrity.tsv` (`15` each of `sfGFP_N`, `sfGFP_C`, `MBP_N`, `1HZH_Fc_dimer_HC_C`): **`host_gate_all_pass = 2 / 60` (`3.3%`!)**, even though **`nontag_ipSAE == 0.000` on `60 / 60` (`100%`)**!
  - Breakdown across ALL `6` published positive controls (`Spy003`, `Spy001`, `Dog`, `Snoop`, `Lemon`, `R2`):
    - **`MBP_N` (`0/90` pass!):** `ctl_spy003` has `host_core_rmsd = 2.94–4.05 Å` (`> 1.5 Å`), `max_host_strand_CA_disp = 7.37–9.44 Å` (`> 2.0 Å`). **Root cause:** `1ANF.pdb` is **maltose-bound closed-clamshell MBP**, whereas apo AF3 predicts **open-clamshell apo MBP** (`~3.4 Å` inter-lobe hinge shift)! Comparing apo-AF3 MBP to closed `1ANF.pdb` guarantees `0%` pass rate.
    - **`sfGFP_N` (`0/90` pass!) & `sfGFP_C` (`6/90` pass):** `ctl_spy003` `sfGFP_N` hits `max_host_strand_CA_disp = 2.55–5.36 Å` (`sfGFP_C`: `0.83–12.88 Å`) because `score_host_cif:274-278` measures displacement on the **flexible disordered N/C leader tails** of `sfGFP` (`1–10` / `229–238`), AND raw unrelaxed AF3 models fail `host_heavy_clashes_2p2A == 0` in `6–10/15` samples.
    - **`1HZH_Fc_dimer_HC_C` (`0/45` pass!):** `ctl_spy003` hits `rmsd = 1.16–2.56 Å` (aglycosylated AF3 `CH2` hinge angle differs from glycosylated crystal `1HZH.pdb`) + `host_tail_hijack_hbs > 0` in `14/15` models.
  - **Strategic Consequence:** Running `score_host_cif()` unmodified on our finalists would reject every genuine `Spy003`-grade winner unless the crystal-vs-AF3 reference mismatch is fixed first!

### 1.3 `[TEST-CONFIRMED]` (`T03`) — Live `Boltz-2 C4` Cargo Bug (MSA Starvation of Natural `sfGFP` + Missing 5-Point Gate)
- **Evidence:** [`scripts/r1_final_sprints/run_boltz2_c4.py:43-45,79-87,128-145,160-245`](file://<CONTROL_ROOT>/peptide_tag/scripts/r1_final_sprints/run_boltz2_c4.py#L43-L245) (verified at latest `commit 38d1011`).
- **Measured Output (`T03`):**
  1. **`cargo_sfgfp_n` & `cargo_sfgfp_c` starve natural `sfGFP` of MSA:** `write_boltz_yaml()` writes `msa: empty` on **both Chain A AND Chain B (`empty_count = 2`)** whenever `zero_msa=True` (all `6` de novo targets). Natural 238-aa `sfGFP` must receive an MSA (chimeric parity), never `msa: empty`.
  2. **Linker & sequence drift:** Uses `GGGSGGGS` (8 aa) instead of canonical `GSG` (3 aa), and `SFGFP_SEQ` (`MSKGEELFT...`) has `3` mutations vs canonical `WT_SFGFP_238` (`2B3P`, `MRKGEELFT...`: `[(2, 'R', 'S'), (72, 'A', 'S'), (80, 'Q', 'R')]`).
  3. **Zero 5-Point Gate scoring & missing hosts:** `parse_boltz_outputs()` never calls `score_host_cif()`, omits `MBP_N/C` and dimeric `1HZH Fc` (`H+K`), and only logs `iptm`/`ipsae`/`ptm`/`plddt`.

### 1.4 `[TEST-CONFIRMED]` (`T04`) — Pillar-1 `score_exit_cone` Unwired in Stage-1A/Wave-9; Both Natural Splits Fail `< 90°` & `bb08_az21` Has a C-Term Pinch
- **Evidence:** `score_exit_cone` (`build_sprint3_diversity.py:419-495`) has **`0` calls** in `score_v21_pipeline.py`, `run_stage1a_v21_batch.py`, `build_wave9_af3_manifest.py`, and `build_w8_unmined_af3_manifest.py`.
- **Direct Measurement on Real Finalist Holo CIFs (`T04`):**

| Finalist / Control | `exit_cone_pass` | `catcher_exit_angle` | `tag_d_nc (Å)` | `hitsN / hitsC / hitsStem` | `min_clear_C (Å)` | Cargo Geometry Risk |
|---|---|---|---|---|---|---|
| `ctl_spy003` (Control) | `True` | `159.4°` | `44.5` | `0 / 0 / 0` | `14.15` | Clean universal backside exit |
| `ctl_dog` (Control) | `True` | `147.6°` | `17.9` | `0 / 0 / 0` | `17.04` | Clean backside exit |
| `bb08_res3` (`+ T2_WT`) | `True` | `155.6°` | `5.3` | `0 / 0 / 0` | `6.04` | Cleanest de novo exit geometry |
| **`bb08_az21` (`+ T2_WT`)** | `True` *(margin)* | `154.7°` | `5.4` | `0 / 3 / 1` | **`3.42`** | **C-term pinch (`3.42 Å`, `3` ray hits)** — test `sfGFP_C`/`MBP_C` |
| `w7_L98` | `True` *(margin)* | **`94.9°`** | `38.3` | `0 / 0 / 0` | `8.65` | Barely clears `90°` (equatorial) |
| `w8_L104` / `w8_L104_Y66F` | `True` | `126.1°` | `39.3 / 39.2` | `0 / 0 / 0` | `9.27 / 9.25` | Clean open linear termini |
| **`A0A9X2H4H0_402`** | **`False`** | **`88.6° < 90°`** | `43.5` | `0 / 0 / 0` | `8.63` | **Equatorial exit (`<90°`)** — verify optimal Catcher terminus |
| **`E6MHV8_500`** | **`False`** | **`88.1° < 90°`** | `36.6` | `0 / 0 / 0` | `12.72` | **Equatorial exit (`<90°`)** — verify optimal Catcher terminus |

### 1.5 `[TEST-CONFIRMED]` (`T07`) — `DLL4-C3` Blind Firewall Clean & Host MSA Caches Ready
- **`0` `DLL4` leaks** across all active `scripts/r1_final_sprints/*.py` (excluding dry-test assertions). Note: `scripts/dll4_c3_blind_viz/run_dll4_c3_af3.py:43` ran an earlier zero-leak visualization on legacy `res3_0cys` (`DAKVTK`), NOT `res3_D41S_K43E_0cys` (`SAEVTK`).
- **All `6/6` host assets already cached on `work`:** `WT_SFGFP_238` (`0731bc3a3850`), `WT_MBP_370` (`feb621d3b9bc`), `WT_1HZH_FC_217` (`daa5d68ca6cf`), plus `2B3P.pdb`, `1ANF.pdb`, `1HZH.pdb` — zero MSA generation wait to run Step-6 terminal cargo AF3!

---

## 2. FTO / IP Posture & `EP2534484B1` Compliance Audit

- **Verified Legal Architecture ([`fto_adversarial_verdict.md`](file://<CONTROL_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/fto_adversarial_verdict.md), [`ep2534484b1_pdf_deep_study.md`](file://<CONTROL_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/ep2534484b1_pdf_deep_study.md)):**
  - **Direct two-chain de novo (`bb08`, `Wave-7/8/9`) = `100% GLOBAL GREEN` (`US / EP / CN / JP`)** across all `16` claims of `EP2534484B1` (`[0018]` expressly excludes intermolecular-only systems with zero single-chain intramolecular parent) and all Spy001–003 / Snoop / Dog / competitor patents. **Hard Firewall:** NEVER design, fold, express, or describe an intact single-chain intramolecular precursor of any de novo lead.
  - **Natural splits (`A0A9X2H4H0_402`, `Tsteer2`, `E6MHV8_500`) = `US / CN / JP GREEN`, `EP RED/YELLOW` until `2031-02-11`** (`EP2534484B1` Claims 1–2; acceptable as PI-approved US/CN/JP workhorse + EU post-2031 backup).
  - **Downstream guardrails clear:** Our monovalent, `0-Cys`, single-pair soluble conjugation system clears Bio-Rad *SpyDisplay* (`US11453883B2`), *SpyLock* (`WO2024/231728A3`), OUI dual-orthogonal (`WO2016/193746A1`), *DoubleCatcher/SpyMask* (`WO2025/046229A1`), and VLP vaccine display patents.
- **`[TEST-CONFIRMED]` (`T05`) — Audit Coverage Gap Caught & 20-aa Sliding-Window Check Executed:**
  - **`w8_L104_310x_48_s5`, `w8_L104_48_s5_Y66F`, and `w8u_L106_260x_21_u4` (plus upcoming `Wave-9`) are MISSING from [`fto_alignment_summary.tsv`](file://<CONTROL_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/fto_alignment_summary.tsv)!**
  - Furthermore, `run_fto_alignment_audit.py:314-324` (`best_ungapped_window`) only runs full-short-sequence ungapped windows for `Tags <= 20 aa`, NOT the **`20-aa` sliding-window check against every Catcher** mandated by `ep2534484b1_pdf_deep_study.md:213` (Claim 2(b)(i) `>= 20 aa` fragment at `>= 70%`).
  - **Live Empirical `20-aa` Sliding-Window Result (`T05`, against all `73` verified patented/prior-art sequences):** ALL `8` active Catchers clear `< 70%` (`<= 13/20`) by `>= 20` percentage points (`bb08_res3/az21 = 50.0% [10/20]`, `w8u_L106 = 45.0% [9/20]`, `w7_L98 / w8_L104 / w8_L104_Y66F / E6MHV8_500 = 40.0% [8/20]`, `A0A9X2H4H0_402 = 35.0% [7/20]`). Still MUST run full `run_fto_alignment_audit.py` + `20-aa` Smith-Waterman + BLAST on every final ordered Wave-8/Wave-9 Catcher & Tag before order lock.

---

## 3. Top 3 Realistic Wet-Lab Failure Modes (*E. coli* Expression + Plain PBS `pH 5.5–8.0`)

### Rank 1 — Catalytic Arrest, Triad `pKa` Mis-Tuning, and Reactive-`Asp8` `DS` Isomerization `[TEST-CONFIRMED]` (`T06`)
1. **`bb08` (`res3` / `az21`) unresolved post-patch `Glu87` reach:** In `20 ns` TI-MD (`cloud:sprint1/stage3_md/`), both leads stand at **`1/3 PASS`**: post-patch (`94edf51`, `dt=1.0 fs`) `rep1` failed *without* chiral flip (`d_glu_leave = 4.503 / 4.286 Å > 3.25 Å`, `chiral = 1.0`), `rep3` flipped chirality (`4.732 / 4.766 Å`), and the only PASS (`rep2`, `2.969 / 2.948 Å`) ran pre-patch (`dt=1.5 fs`). Until pure-`syn` `C1` TI parity finishes (`>= 2/3` PASS), `bb08` faces real risk of stalling at a non-productive `Glu87–Lys95` ion pair (`p_glu_near_lys_3p3 = 0.93–0.99`).
2. **Triad `pKa` outliers vs natural window (`8/8` natural positive controls sit in `pKa_acid ∈ [6.85, 7.81]`):**
   - `w8_L104` WT: `pKa_acid = 4.11 < 6.5` (Tyr66 spectator suppresses catalytic `Glu` — **DOA catalytically** despite `3/3` forced-TI PASS!).
   - `E6MHV8_500`: `pKa_acid = 5.844 < 6.5` (violates our own catalytic `Glu` floor by `0.656` units; risks slow/dead catalysis at pH 7.4 unless MD-ensemble PROPKA3 / CpHMD elevates it `>= 6.5`).
   - `w7_L98` (`pKa_acid = 9.785`) & `w8_L104_Y66F` (coupled-dyad `pKa_high = 8.93–10.02`): extreme over-burial (`+2.0` pKa units above all natural controls) risks locking `GLH` protonated and inert across `pH 5.5–8.0` (and `w7_L98` has `d_glu_leave = 3.184–3.249 Å` razor-edge against `3.25 Å`).
   - `w8u_L106_260x_21_u4`: pre-AF3 `pKa_acid = 5.058`, `pKa_asx = 5.592` (`max = 5.592 < 6.5` — fails even coupled-dyad!).
3. **`w8_L104` / `w8_L104_Y66F` reactive-site `DS@8` succinimide/iso-Asp trap (`T06`):** Tag `MKKITAIDSVIKEA` puts **`D8–S9` (`DS`) directly on the reactive electrophile `Asp8`**. In an unstructured linear peptide Tag expressed in *E. coli* and stored/reacted in plain PBS `pH 7.4`, `Asp–Ser` undergoes spontaneous cyclic succinimide isomerization (`~75%` `iso-Asp` / `D-Asp`), irreversibly poisoning the reactive electrophile!

### Rank 2 — *E. coli* Expression Toxicity (`ToxSynFilter`), Solubility/Charge Traps, and Apo Conformational Collapse `[TEST-CONFIRMED]` (`T06`)
1. **`100%` (`6/6`) of active de novo Catchers violate `ToxSynFilter` (`K+E < 30%`, `Arg >= 2%`):**
   - `w7_L98`: **`38.8% K+E, 0.0% Arg, q7.4 = -12.4`** (highest toxicity risk in portfolio!).
   - `bb08_res3`: **`37.7% K+E, 0.0% Arg, q7.4 = -17.5 (pI 4.31)`** (extreme poly-anionic supercharging!).
   - `w8u_L106_260x_21_u4`: **`35.8% K+E, 1.9% Arg (< 2%)`**.
   - `w8_L104` / `w8_L104_Y66F`: **`33.7% K+E, 0.0% Arg`**.
   - `bb08_az21`: **`30.2% K+E, 0.0% Arg`** + cationic patch **`PPC = 366.1 Å²`** (`> 250 Å²` soft limit vs `0.0 Å²` in `Spy003`/`res3`).
   - *(Compare: `0/19` natural positive controls exceed `25% K+E`; all have `1.7–6.6% Arg`. Low-`T` SolubleMPNN `K/E` supercharging drives `~30%` E. coli fitness toxicity per `ToxSynFilter` Dec 2026.)*
2. **Apo thermal instability / cleft-closure kinetic drag:**
   - `w7_L98`: **`5 ns` apo `350 K` FAILED (`mean_core_rmsd = 3.763 Å > 3.5 Å`, `max = 6.61 Å`)**, `p0b = 6/15`, and **`preformed_core_bb_hb = 6 < 7`** (N-terminal `1–20` flap unzips at `350 K`; risks insoluble inclusion bodies or misfolded apo protein).
   - `bb08 res3` / `az21`: `50 ns` apo MD has **`p_open = 0.0` (`p_closed = 0.998–0.999`, `0` opening transitions in 50 ns)** — closed apo cleft may throttle $k_{\text{on}}$.
   - `A0A9X2H4H0_402`: **`GRAVY = +0.211`** (the ONLY hydrophobic Catcher in the portfolio; all others are `-0.64` to `-0.94`), `pI = 4.05`, `q7.4 = -12.4`, and its `5 ns` apo MD (`1.69 / 2.63 Å`) ran with silent **`HMR = 4.0 amu`** (needs unapproximated `no-HMR` `50 ns` apo check).
   - `E6MHV8_500`: **`0` apo MD completed** yet (and `2` `NG` deamidation sites `@28, @80` + `2` `DS` sites `@10, @67` on Catcher).

### Rank 3 — `k_on` Electrostatic Repulsion, Weak/Promiscuous `Kd`, and Unverified Orthogonal Folding / Cargo Sterics `[TEST-CONFIRMED]` (`T01, T03, T04, T06`)
1. **`w8_L104_48_s5_Y66F` FAILED `scr_v2` on a CLEAN `1/14`-match scramble (`T06`):** `SEDIAKAKVITMKI` shares only **`1/14`** residue positions (`I4`) with WT `MKKITAIDSVIKEA`, yet `Y66F` scored **`scr_ipsae_mean = 0.4230`, `scr_ipsae_best = 0.5882`** (FAILING `< 0.30 / < 0.50`!). Calling `Y66F` "EXONERATED" without clearing 3 independent scrambles + Boltz-2 decoys risks ordering a **non-specific hydrophobic sticky pocket** (`Y66->F66` promiscuity).
2. **Pillar-1 electrostatic steering failures (`T06`):**
   - `A0A9X2H4H0_402` WT (`HPSFSLTVTDTAET`): **`qC = -12.0, qT = -1.9 -> qC × qT = +22.8 > 0`** (**electrostatic REPULSION** at pH 7.4 — violates Pillar 1 and risks sluggish `10^1–10^2 M^-1 s^-1` `k_on` in PBS!).
   - `A0A9X2H4H0_402_Tsteer2` (`HPSFKLKVTDTAQR`): fixes steering (`qC × qT = -25.2`) and passes `scr_v2` (`0.2023 / 0.3170`), **BUT** drops `holo_ipSAE` to `0.6430` (`ipsae_min = 0.1887 < 0.22` Spy003 floor!), `packstat = 0.6277 < 0.675`, with `0` MD finished yet.
   - `bb08` + `T2_WT`: `qT = 0.0` (`qC × qT = 0.0`, zero net electrostatic steering), 3-seed Rosetta `oversample 100` `packstat = 0.6203 / 0.6210 < 0.675`, and Sprint-1 Chai-1 `ipSAE = 0.018` (`16.21 Å` Tag shift) remains **un-adjudicated** until `Boltz-2 C4` completes!
3. **Zero full-length terminal cargo verification (`T01, T04`):** `bb08_az21` (`3.42 Å` C-term pinch), `A0A9X2` (`88.6°`), `E6MHV8` (`88.1°`), and `w7_L98` (`94.9°`) have NEVER been tested on `sfGFP N/C`, `MBP N/C`, or dimeric `1HZH Fc`.

### Summary Finalist Readiness Matrix (`2026-12-17`)

| Finalist (Genes) | Global FTO | `K+E% / Arg%` | `qC × qT` | `pKa_acid` (Dyad) | `scr_v2` (`mean/best`) | TI-MD / Apo-MD Status | 5-Pt Cargo Gate | Current Readiness |
|---|---|---|---|---|---|---|---|---|
| `DogTag/DogCatcher` (2) | Control | Nat control | `< 0` | `6.85` | PASS | PASS | Control | **READY (Baseline)** |
| `bb08 res3` + `T2_WT` (2) | **GREEN** | **37.7% / 0%** | `0.0` (`-17×0`) | `~7.2` | PASS (`0.03`) | **1/3 20ns TI** (`C1` live); 50ns apo `p_open=0` | **MISSING** | **HOLD (`C1`+`C4`+Cargo+K/E)** |
| `bb08 az21` (+shared Tag, 1) | **GREEN** | **30.2% / 0%** | `0.0` (`-3×0`) | `~7.2` | PASS (`0.04`) | **1/3 20ns TI** (`C1` live); `PPC=366` | **MISSING** (`3.42Å` C-pinch) | **HOLD (`C1`+`C4`+Cargo)** |
| `w7_L98` (2) | **GREEN** | **38.8% / 0%** | `-11.8` | **`9.785`** | PASS | 3/3 2ns TI PASS; **apo350=3.76Å FAIL** | **MISSING** (`94.9°`) | **HIGH RISK (needs 50ns apo + K/E rescue or cut)** |
| `w8_L104` WT (0) | **MISSING** | **33.7% / 0%** | `-9.0` | **`4.11` FAIL** | PASS | 3/3 2ns TI PASS (forced!); apo live | **MISSING** | **DO NOT ORDER WT (pKa 4.11)** |
| `w8_L104_Y66F` (2) | **MISSING** | **33.7% / 0%** | `-9.0` | **`8.93–10.02`** | **FAIL (`0.42/0.59`)** | Stage-2 MD queued; **Tag `DS@8`!** | **MISSING** | **HOLD (3-scr + MD + FTO + `S9` check)** |
| `w8u_L106_260x_21_u4` (0) | **MISSING** | **35.8% / 1.9%** | `-13.8` | **`5.06/5.59` FAIL** | MISSING | 0 AF3 / 0 MD | **MISSING** | **DROP / DO NOT RESERVE SLOT** |
| `Wave-9` (`1,024` bb) | **GREEN** | **Gated `<30%/≥2%`** | `< 0` | Gated v3.0 | Gated v3.0 | Pending launch (`rfd4_out` not started) | **MISSING** | **PRIMARY DE NOVO FEEDER** |
| `A0A9X2H4H0_402` WT (2) | US/CN/JP | 5.3% / 2.1% | **`+22.8` FAIL** | `7.36` | **PASS (`0.088/0.239`)** | 2/3 2ns TI; 20ns live; `GRAVY=+0.211` | **MISSING** (`88.6°`) | **CONDITIONAL (prefer `Tsteer2` if MD passes)** |
| `A0A9X2_Tsteer2` (+1) | US/CN/JP | 5.3% / 2.1% | **`-25.2`** | `7.04` | **PASS (`0.202/0.317`)** | Stage-2 MD queued; `ipsae_min=0.189` | **MISSING** | **HOLD (MD + `C4` + Cargo)** |
| `E6MHV8_500` (2) | US/CN/JP | **17.6% / 6.6%** | `-1.9` | **`5.844` FAIL** | **PASS (`0.044/0.142`)** | rep1 TI PASS (`3.28Å`); **0 apo MD** | **MISSING** (`88.1°`) | **HOLD (apo MD + MD-PROPKA3 `>=6.5`)** |

---

## 4. Strategic Audit of the Round-1 `<= 20`-Gene Portfolio Allocation

**Core Strategic Verdict:** The proposed baseline (`Dog` [2] + `bb08` [3] + `w7_L98` [2] + `w8_L104 + Y66F` [3] + `w8u` [?] + `Wave-9` + `A0A9X2 WT + Tsteer2` [3] + `E6MHV8_500` [2]) has **four severe portfolio-allocation flaws** that waste `4–6` of our `20` AA-only genes on redundant or unmitigated DOA risks:
1. **Redundant / DOA Slot #1 — `w8_L104` WT (`1` Catcher gene wasted):** `w8_L104` WT (`pKa_acid = 4.11`) and `w8_L104_Y66F` (`max(pKa) = 8.93–10.02`) share the same scaffold and Tag. Spending `3` genes to order BOTH WT and `Y66F` wastes a Catcher slot on a catalytically dead `Tyr66` spectator (`pKa = 4.11`). **Order ONLY `Y66F` (or a `Y66L`/`Y66V` rescue with clean `scr_v2 < 0.25` AND mutated `S9A/T` if `DS@8` can be cleared — max `2` genes total, `0` if `3`-scramble or TI-MD fails).**
2. **Over-Risked Slot #2 — `w8u_L106_260x_21_u4` (`0` genes):** Pre-AF3 `pKa_acid = 5.058`, `pKa_asx = 5.592` (`< 6.5`), `K+E = 35.8%`, `Arg = 1.9%`, `0` AF3/MD completed. Do **NOT** reserve any Round-1 slot for it.
3. **Over-Risked Slot #3 — `w7_L98` (`2` genes at risk):** `K+E = 38.8%` (`0% Arg`), `pKa_acid = 9.785`, `apo 350 K = 3.763 Å` FAIL, `preformed_core_bb_hb = 6 < 7`. Per PI's `Solubility & Monomeric Expression > Size` rule ("matching Spy003 is already a win"), **demote `w7_L98` to earn-only (`0` genes if `Wave-9` yields cleaner `94–108 aa` `K+E < 30%, Arg >= 2%, core_bbhb >= 7` linear winners, or `2` genes ONLY after `50 ns` apo MD passes + surface `K/E->R/Q` polish clears AF3+TI).**
4. **Concentration / Redundancy Risk #4 — `bb08` (`3` genes) & `A0A9X2` (`3` genes):**
   - If `C1` pure-`syn` TI + `C4` Boltz-2 confirm `bb08`, keeping **`bb08` (`2` Catchers + `1` shared `T2_WT` = `3` genes)** is justified ONLY if at least `1` of the `2` Catchers receives a verified post-AF3 non-cleft surface `K/E -> R/Q/N` polish (`K+E < 30%, Arg >= 2%`, avoiding `res3`'s `-17.5` extreme charge and `az21`'s `366 Å²` PPC!). Ordering two unpolished `0%-Arg` `bb08` variants doubles down on a shared *E. coli* expression toxicity risk.
   - For **`A0A9X2H4H0_402`** (US/CN/JP safe-shot backup), ordering **both `Tag_WT` (`qC × qT = +22.8` repulsion!) AND `Tsteer2`** (`3` genes) is smart ONLY as a controlled `1`-extra-gene hedge (`1` Catcher + `2` Tags = `3` genes) because `Tag_WT` has stronger AF3 `holo_ipSAE = 0.7125` while `Tsteer2` fixes electrostatic repulsion (`-25.2`). Keep **`A0A9X2` (`3` genes) + `E6MHV8_500` (`2` genes) = `5` natural-split genes total** (`2` independent Pfam families: `PF19407` `Lys–Asp` + `PF05738` `Lys–Asn`), strictly gated by `E6MHV8_500` passing apo MD + MD-ensemble `pKa_Glu >= 6.5`.

### Recommended Maximally De-Risked `20`-Gene Round-1 Portfolio (`0-Cys`, AA-Only, Single Optimal Terminus)

| Bucket | Target Slots | Exact Composition (AA-Only Genes) | FTO | Required Pre-Lock Gate |
|---|---:|---|---|---|
| **0. Wet-Lab Benchmark Control** | **2** | `DogTag` + `DogCatcher` (`Spy003` in-house = `0`) | Control | Locked |
| **1. De Novo Hairpin (`bb08` + `Wave-9b` 2nd Hairpin)** | **5** | `bb08` (`2` Catchers [≥1 `ToxSyn`-polished] + `1` `T2_WT` = `3`) + **`Wave-9b` (`1` independent non-`bb08` hairpin pair = `2`)** | **Global GREEN** | `C1` pure-`syn` `>=2/3` TI + `C4` Boltz-2 `<=2.5Å` + Fixed 5-Pt Cargo |
| **2. De Novo Linear (`Wave-9a` `94–108 aa` Workhorses + 1 Earned Legacy)** | **8** | **`Wave-9a` (`3` fold-diverse `2.60.x`/`3.10.x`/`3.40.x` pairs = `6` genes, `K+E<30%`, `Arg>=2%`, `core_bbhb>=7`)** + **`1` earned legacy linear pair (`2` genes: `w8_L104_Y66F/V` [if `3`-scr & TI pass] OR `w7_L98` [only if 50ns apo + polish pass]; else 4th `Wave-9a` pair)** | **Global GREEN** | Full `v3.0` + `3D-RISM` + `3×2ns/20ns` TI + `50ns` apo + `C4` Boltz-2 + FTO `20-aa` + Fixed 5-Pt Cargo |
| **3. Natural Splits (US/CN/JP Safe-Shot Backup)** | **5** | `A0A9X2H4H0_402` (`1` Catcher + `Tag_WT` + `Tsteer2` = `3`) + `E6MHV8_500` (`1` Catcher + `1` Tag = `2`; swap to 5th `Wave-9` de novo pair if `E6MHV8` fails apo MD or MD-`pKa < 6.5`) | US/CN/JP GREEN *(EP post-2031)* | `20ns` TI + `no-HMR` apo MD + MD-`pKa >= 6.5` + `C4` Boltz-2 + Fixed 5-Pt Cargo |
| **TOTAL** | **`20`** | **`13` Global-FTO De Novo + `5` US/CN/JP Natural + `2` Control** (`0` Cys, `0` DNA, single optimal terminus) | — | **ZERO `DLL4-C3` until AFTER order lock** |

---

## 5. Missing Pre-Order Computational Scripts & Runs Checklist (Before Order Lock)

1. **MISSING SCRIPT + RUN — Unified Step-6 5-Point Multi-Host Terminal Cargo Pipeline (`scripts/r1_final_sprints/run_step6_terminal_cargo_gate.py`):**
   - Must support BOTH `0-MSA` de novo Catchers AND `MSA` natural Catchers across `6` terminal contexts using already-cached MSAs (`sfGFP_N`, `sfGFP_C`, `sfGFP_C_his6`, `MBP_N`, `MBP_C`, **`1HZH_Fc_dimer_HC_C` [`H+K`]**) with canonical `GSG` linkers, `3` AF3 seeds (`[101, 202, 303]`), junction hygiene (`0` Cys, `0` N-glycan, `0` furin), AND the **recalibrated 5-Point Gate** (fixed `NaN` bypass + matched AF3 WT-host reference so `ctl_spy003` passes `>= 80%`, NOT `3.3%`!).
2. **FIX + RUN — `run_boltz2_c4.py` Cargo MSA Parity (`C4`):**
   - Fix `write_boltz_yaml()` so natural `sfGFP` Chain B on de novo `cargo_sfgfp_n/c` jobs NEVER gets `msa: empty`, align `SFGFP_SEQ` to canonical `WT_SFGFP_238` (`2B3P`), use `GSG` linker, and wire `score_host_cif()` (fixed) on outputs.
3. **MISSING RUN — Complete FTO + `EP2534484B1` `20-aa` Sliding-Window + BLAST Audit on Wave-8 & Wave-9 Finalists:**
   - Extend `run_fto_alignment_audit.py` to include `w8_L104_Y66F`, all `Wave-9` finalists, and explicit `20-aa` sliding-window Smith-Waterman (`< 70%` across every `>= 20 aa` block against all patented + natural isopeptide proteins + `DIPS`/`dnIPB`).
4. **MISSING RUN — `3`-Scramble Specificity + `S9` `DS@8` Check on `w8_L104_48_s5_Y66F` (and `Y66L`/`Y66V`):**
   - Run `3` independent scrambles (`seeds=[42, 137, 271]`) + `C4` Boltz-2 decoys (`SpyTag003`, `DogTag`, `scr_v2`) to adjudicate `Y66F`'s `0.423 / 0.588` `scr_v2` failure; test `S9A`/`S9T` Tag variant to eliminate `DS@8` succinimide isomerization if `Y66F` survives.
5. **MISSING RUN — MD-Ensemble `PROPKA3` (`25` frames) & `no-HMR` `50 ns` Apo MD on All Order Finalists:**
   - Specifically adjudicate `E6MHV8_500` (`pKa = 5.844 < 6.5` + `0` apo MD), `A0A9X2H4H0_402` (`HMR=4.0` apo MD + `GRAVY=+0.211`), `w7_L98` (`pKa = 9.785` + `apo350 = 3.763 Å`), and `w8_L104_Y66F` (`pKa = 8.93–10.02`).
6. **POST-ORDER-LOCK ONLY (Firewall Preserved):** Blind `DLL4-C3` `3:3` homotrimer AF3 check (`scripts/dll4_c3_blind_viz/run_dll4_c3_af3.py` extended to ALL locked Round-1 order winners, swapping ONLY SpyTag/SpyCatcher verbatim) strictly **AFTER** the `<= 20`-gene order is frozen.

---

## 6. Concrete, Prioritized Fix Plan (For Master Fix Plan & v2 Deep Research Dossier)

| Priority | Defect / Upgrade | Exact Target File(s) & Lines | Proposed Logic Fix | Falsifiable Pass Criterion |
|---|---|---|---|---|
| **P0-1** | Silent `NaN` bypass + `96.7%` FN rate on `Spy003` in 5-Point Host Gate | `scripts/xval_optionA/score_xval_tier1.py:216-469` (esp. `:271-288`, `:438-452`) | (1) Change `:445` to `math.isfinite(nontag_ipsae) and nontag_ipsae <= 0.05` (fail-closed when `conf_json` missing). (2) Align fused hosts against **matched AF3 WT-host structures** (`sfGFP`, apo open-clamshell `MBP`, aglycosylated `1HZH` `H+K` dimer; or per-lobe MBP / per-domain `CH2`/`CH3`) and mask WT-disordered terminal tails (`pLDDT < 80`) from `max_host_strand_CA_disp`. (3) Allow `host_heavy_clashes_2p2A <= 2` on unrelaxed AF3 (or `== 0` post-minimization). | Re-scoring `tier1_host_integrity` controls yields **`>= 80%` (`>= 48/60`) PASS on `ctl_spy003`** across `sfGFP_N/C`, `MBP_N`, `1HZH_HC_C` (up from `2/60 = 3.3%`), **`0%` PASS when `conf_json=None`**, while still rejecting `R2 sfGFP_C` (`nontag_ipSAE = 0.473`) and loop-disrupting negatives (`HaloTag7SS`, `sfGFP LoopA`). |
| **P0-2** | Build & run Unified Step-6 Terminal Cargo AF3 Pipeline for ALL finalists | **New:** `scripts/r1_final_sprints/run_step6_terminal_cargo_gate.py` (reusing `build_xval_tier1_inputs.py` MSA caches + fixed `score_host_cif`) | Take a finalist manifest (de novo `0-MSA` OR natural `MSA` Catcher + Tag + triad indices), assemble `6` chimeric-MSA terminal AF3 jobs (`sfGFP_N`, `sfGFP_C`, `sfGFP_C_his6`, `MBP_N`, `MBP_C`, `1HZH_Fc_dimer_HC_C`) with canonical `GSG` linker + junction hygiene (`0` Cys/N-glycan/furin) + `3` seeds `[101, 202, 303]`, and score with fixed `score_host_cif()`. | Dry-test passes on `ctl_spy003` (`6/6` contexts) + `bb08_res3`; every ordered Round-1 finalist passes **`>= 2/3` seeds** on BOTH N- and C-term across `sfGFP` & `MBP` + `1HZH_Fc_dimer_HC_C` (`nontag_ipSAE <= 0.05`, `0` host-tail hijack, intact triad). |
| **P0-3** | `Boltz-2 C4` starves `sfGFP` of MSA & skips 5-Point Gate | `scripts/r1_final_sprints/run_boltz2_c4.py:43-45,79-87,128-145,160-245` | Support per-chain `zero_msa` tuples `[(cid, seq, use_msa)]` so `cargo_sfgfp_n/c` gives `msa: empty` ONLY to de novo Catcher Chain A while Chain B (`WT_SFGFP_238` + `GSG` + Tag) uses MSA; invoke fixed `score_host_cif()` in `parse_boltz_outputs()` (passing Boltz PAE `.npz` for `nontag_ipSAE`). | Dry-run YAML for `bb08_res3__cargo_sfgfp_n.yaml` has `msa: empty` ONLY on Chain A (`count == 1`), `0` residue mismatches vs `WT_SFGFP_238`, `GSG` linker, and finite `nontag_ipSAE` + `host_core_rmsd_A` in output JSON. |
| **P0-4** | Wire `score_exit_cone` into `Stage-1A v3.0` & `Wave-9` + add `20-aa` SW FTO gate | `scripts/r1_final_sprints/score_v21_pipeline.py`, `run_stage1a_v21_batch.py`, `build_wave9_af3_manifest.py`, `run_fto_alignment_audit.py` | (1) Call `score_exit_cone(holo_top1_cif)` inside `run_stage1a_v21_batch.py` (logging `exit_cone_pass`, `catcher_exit_angle_deg`, `min_term_clear_N/C_A`; gate `>= 90°` in `Wave-9`). (2) Add `max_20aa_window_id` against all patented + natural isopeptide proteins (`< 70%` hard fail) to `run_fto_alignment_audit.py` and run on ALL Wave-8/Wave-9 finalists. | Dry-test reproduces `ctl_spy003 = 159.4° (PASS)` and `A0A9X2 = 88.6° (FLAG)`; `100%` of ordered finalists appear in updated `fto_alignment_summary.tsv` with `max_20aa_win < 70%` and `0` Markush hits. |
| **P1-1** | `ToxSynFilter` surface rescue for legacy de novo finalists (`bb08`, `w7_L98`, `w8_L104_Y66F`) | `scripts/r1_final_sprints/build_wave9_af3_manifest.py` + small post-AF3 surface polish helper (`d_to_tag > 8 Å`, `d_to_triad > 10 Å`) | Replace `3–6` solvent-exposed non-cleft `K/E` -> `R/Q/N/T` to bring `K+E < 30%`, `Arg >= 2%`, `|q7.4| <= 12`, and `PPC <= 250 Å²`; re-verify with 3-seed AF3 + `3D-RISM <= 0.65` + `2 ns` TI-MD (never pre-AF3 interface polish). | At least `1` `bb08` Catcher (and any ordered `w7_L98`/`w8_L104` legacy lead) hits `K+E < 30%`, `Arg >= 2%`, `PPC <= 250 Å²`, `3D-RISM <= 0.65`, and `>= 2/3` TI PASS. |
| **P1-2** | Multi-scramble specificity + `DS@8` mitigation on `w8_L104_Y66F` & MD-`pKa` on `E6MHV8_500` / `w7_L98` | `scripts/r1_final_sprints/score_v21_pipeline.py` (3-scramble helper) + `25`-frame MD-cluster `PROPKA3` script | Evaluate `3` independent `< 4`-match scrambles on `w8_L104_Y66F` (+ test `S9A`/`S9T` Tag variant); run `25`-frame MD-ensemble `PROPKA3` on `E6MHV8_500`, `w7_L98`, `w8_L104_Y66F`. | `Y66F` retained ONLY if `>= 2/3` scrambles score `< 0.30 / < 0.50` AND `2/3` TI PASS; `E6MHV8_500` retained ONLY if MD-ensemble median `pKa_Glu >= 6.5` AND `no-HMR` apo MD `<= 3.0 Å`. |
| **P2-1** | Post-Order-Lock Blind `DLL4-C3` Trimer Pre-Flight Extension | `scripts/dll4_c3_blind_viz/run_dll4_c3_af3.py` | Parameterize `TRIAD_SPECS` to accept the frozen Round-1 order JSON (verbatim swap of SpyTag/SpyCatcher only) and run strictly **after** order lock. | Zero `DLL4` references in design scripts; `>= 2/3` arms docked (`d_nz_cg <= 10 Å, ipTM >= 0.50`) reported transparently alongside `Spy001` baseline. |
