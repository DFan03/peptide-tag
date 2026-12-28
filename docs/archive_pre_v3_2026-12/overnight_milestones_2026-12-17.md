# Overnight Milestones & Gate-2 Verdicts (`2026-12-17T13:41Z UTC`)

- **Timestamp:** `2026-12-17T13:41Z UTC`
- **Source:** Verified Gate-2 verdicts (`#920`, `#925`)
- **Anchors:** [`docs/HANDOFF.md`](file://<CONTROL_ROOT>/peptide_tag/docs/HANDOFF.md) · [`runs/resume_state.json`](file://<CONTROL_ROOT>/peptide_tag/runs/resume_state.json)

## 1. `w8_L104_48_s5_Y66F__ti_2ns` — `3/3` TI STRONGEST PASS
- **Gate-2 Verdict:** **`3/3` TI STRONGEST PASS**
  - `wat4 = 0.000`
  - `d_lv = 3.004 ± 0.088 Å`
  - `hbTri = 0.967 ± 0.014`
  - `core_rmsd = 0.859 ± 0.104 Å`
  - `spectator = 0.0`
- **Active Follow-Up MD:** `apo_310K` running on Colab `pt-md-1` and `apo_350K` running on `cloud:0` (`pt-cloud-colab-overflow.service`, `PID 1021002`).

## 2. `A0A9X2H4H0_402` — TI PASS, `50 ns` Apo `pH 7.4` FAIL (Downgraded)
- **Stage-3 `20 ns` TI Verdict:** **`3/3` PASS** (`wat4 = 0.000`, `d_lv = 3.177 ± 0.033 Å`, `hbTri = 0.946 ± 0.024`, `core_rmsd = 1.589 Å`).
- **`50 ns` `no-HMR` `apo_pH74_310K` Verdict:** **FAIL_APO_SOLUBILITY_AND_CORE_DRIFT**
  - `dyn_hyd_sasa = 29.377 Å²/res` (`> 23.0` limit)
  - `dyn_max_hyd_patch = 908.21 Å²` (`> 800` limit)
  - Core (`7..88`) drifts to `4.35 Å` at `40–50 ns` (max `5.78 Å` / full `6.18 Å`), driven by cleft walls `69–77` & `8–17`.
- **Portfolio Action:** Downgraded to **risk-capped / conditional** pending `apo_pH55_310K` (finishing on `cloud:1`), `Tsteer2`, and `b1_holo_neut`.

## 3. `C3` (`26/26` `0-MSA` vs `MSA` AF3 Benchmark) — Calibration Verdict
- **Artifact Root (`work`):** `<DATA_ROOT>/peptide_tag/runs/compact_parity_sprint_2026-12-17/c3_af3_0msa_preds`
- **Measured `0-MSA` vs `MSA` Control Behavior:**
  - `ctl_spy003`: passes all 4 gates at `0-MSA` (`holo core_RMSD = 0.82 Å`, `ipSAE 0.675 -> 0.732`, `apo1x RMSD = 0.39 Å`, `pTM = 0.670`).
  - `ctl_spy001_e77d`: `2.39 Å`, `ipSAE = 0.666`.
  - `ctl_sdy_dang_short`: `ipSAE 0.551 -> 0.234`, `scr = 0.440`.
  - `ctl_dnipb2_split`: `apo1x 0.64 Å`, `pTM = 0.677`; `holo 7.39 Å`, `ipSAE 0.777 -> 0.191`.
  - `ctl_dog`: `holo 16.62 Å`, `ipSAE 0.802 -> 0.019`.
  - `ctl_snoop`: `apo1x 17.17 Å`; `holo 15.72 Å`, `ipSAE 0.835 -> 0.004`.
  - `ctl_3kptN` / `ctl_3phs`: `apo1x 4.86 / 4.35 Å`.
- **Calibration Verdict:** Natural splits require MSA in AF3; our `0-MSA` de novo bar (`apo1x pTM >= 0.65`, `holo ipSAE >= 0.60`) is strictly harder than `Dog`, `Snoop`, `Sdy`, and `dnIPB2` at `0-MSA`, matching `Spy003`.

## 4. `w8_L104_48_s5_Y66F` (`104-aa` `100% GLOBAL GREEN` FTO Linear De Novo) — `5/5` GRAND SLAM (`2026-12-17T14:34Z UTC`, `#934`)
- **Gate-2 Verdict:** **`5/5` GRAND SLAM (`#934`)** across all Stage-2 TI and `apo` stability gates:
  - **`3/3` TI PASS:** `wat4 = 0.000`, `d_lv = 3.004 ± 0.088 Å`, `hbTri = 0.967 ± 0.014`, `core_rmsd = 0.859 Å`.
  - **`apo_pH74_310K` PASS:** `dyn_hyd_sasa = 20.691 <= 23.0`, `patch = 522.84 <= 800`, `98-res core = 1.828 Å`, `p_bridging_water = 0.0`.
  - **`apo_pH74_350K` PASS:** `dyn_hyd_sasa = 21.075 <= 23.0`, `patch = 562.85 <= 800`, `98-res core = 1.430 Å` (`max 2.227 Å`), `p_bridging_water = 0.0`.
- **Surgical Polish AF3 Staged (`Gate-1 #943` + `Gate-2 #940` ACCEPTED):** 8-variant surgical polish AF3 manifest (`48` `0-MSA` `[101, 202, 303]` JSONs: `tS9T/A`, `cN13Q/S`, `tox5`, combos + variant-matched `scr_v2`) staged on `work:<DATA_ROOT>/peptide_tag/runs/y66f_surgical_polish_af3_2026-12-17/inputs/`.
- **WT Stage-3 MD Enqueued:** `4` jobs (`priority_score = 310`: `3 × 20 ns` `ho_sigma = 0.04` `no-HMR` TI + `50 ns` `no-HMR` `apo_pH74_310K`) enqueued atomically into shared Colab+Cloud MD queue.

## 5. `2026-12-17T15:30Z–15:44Z UTC` — WT `A0A9X2` `HARD CUT`, `a0a9x2_resurf` Staged & `Wave-9` AF3 + `post_wave9_chain` Live
- **WT `A0A9X2H4H0_402` Catcher = `HARD CUT` (`3/3` Apo MD Fails, `#949`/`#960`):**
  - `A0A9X2_Tsteer2`: `2/3` Stage-2 TI PASS (`wat4 = 0.0`, `d_lv = 3.170 ± 0.091 Å`, `hbTri = 0.967`), BUT `apo_pH74_310K` FAILED (`dyn_hyd_sasa = 27.721 > 23.0`, `last_half patch = 862.45 > 800`), reproducing WT `A0A9X2` (`67.5%` = non-cleft backside inter-domain scar).
  - `A0A9X2H4H0_402_apo_pH55_310K` (`50 ns`, `no-HMR`, `cloud:1`): **HARD FAIL** (`dyn_hyd_sasa = 30.012 > 23.0`, `patch = 1,086.05 Å²`, `max 2,084.5`, trimmed core `40–50 ns = 5.551 Å`, `max 7.654 Å`, catalytic `d(E64–K5) = 9.38 Å`, `end 12.10 Å`).
  - **Surgical 4-Variant Backside-Only Resurfacing Panel (`rs6`, `rs7_F56K`, `rs8_noF56`, `rs9_full` + `Tsteer2` Tag; `K5/V63/E64/I65/D10` protected, `P74Q` patch-breaker):** `24/24` paired-MSA (`n_paired = 115`, `n_cat = 345`, `0` WT-tag leakage on `scr_v2`) AF3 JSONs built & validated on `work:<DATA_ROOT>/peptide_tag/runs/a0a9x2_resurf_af3_2026-12-17/inputs/` (`Gate-1 #963` + `Gate-2 #962` ACCEPTED; strict `50 ns` apo gate required for any resurfaced winner).
- **Live Overnight Fleet (`2026-12-17T15:44Z UTC`, ALL 4 GPUs at 100%):**
  - `work:0` A100: `Wave-9 RFD4` (`1,040` CIFs) + `build_wave9_af3_manifest.py` (`v3.1-LOCKED`, `10` diverse `TM < 0.55` Catchers, `40/40 Input.from_json PASS`) FINISHED -> `PID 2447199` now running **`Wave-9` AF3**. Chained immediately behind it: **`PID 3640568`** (`run_work0_post_wave9_chain.sh`, log `<DATA_ROOT>/peptide_tag/logs/r1_final_sprints/post_wave9_chain.log`, `Gate-1 #969` + `Gate-2 #968` ACCEPTED) -> Step 1 `y66f_surgical_polish_af3` (`48` `0-MSA` JSONs) -> Step 2 `a0a9x2_resurf_af3` (`24` paired-MSA JSONs) -> Step 3 `P5` explicit PME-CpHMD (`ctl_spy003`, `ctl_dog`, `w8_L104_48_s5_Y66F`, `w7_L98_310x_1_s4`).
  - `cloud:0,1` RTX 4090s (`cloud:2,3` untouched): BOTH 4090s actively draining shared Colab+Cloud MD queue (`pt-cloud-colab-overflow.service` `PID 1083301`; pending reload onto Gate-1-accepted `1ec6626` `rsync -az --partial, 3600s, 3x` before `20 ns`/`50 ns` jobs) — `az21_rep1` done, `cloud:0` running `az21_rep3`, `cloud:1` running `az21_rep2`.
  - Colab `L4` (`pt-option1-colab-pool.service`, `PID 703080`, keep-warm ON, `60 s` retry): running `A0A9X2_Tsteer2_apo_pH74_350K` on `pt-md-1` (`pending ~40`, `done >= 44`, `failed = 0`).

## 6. `2026-12-17T16:41Z–16:52Z UTC` — `C1` `0.04 nm` `HO` Parity, `Wave-9` AF3 Harvest & WT `A0A9X2` Closure (`#975`, `#979`)
- **`C1` `0.04 nm` `HO` Parity (`8/24` landed, `8/8` protocol PASS, `#979`):**
  - **`bb08_res3` (`3/3` STRONGEST PASS — `100% LOCKED`):** `core_rmsd = 0.846 ± 0.031 Å`, `d_lv = 2.889 ± 0.046 Å` (`-0.08 Å` tighter than `0.14 nm`), `wat4 = 0.000`, `hbTot = 1.000`, `dir_HE2->OD2 = 1.000 / 0.975 / 1.000` (`157°`, `syn = 1.000`).
  - **`bb08_az21` (`3/3` STRONGEST PASS — `100% LOCKED`):** `core_rmsd = 0.810 ± 0.052 Å`, `d_lv = 2.916 ± 0.016 Å`, `wat4 = 0.000`, `hbTot = 1.000`, `dir_HE2->OD2 = 0.950 / 0.950 / 0.950` (`156°`, `syn = 1.000`).
  - **`ctl_dnipb2_split` (`TI_ASN`, `1/2` so far):** `0.04 nm` unlocked `hbTri` (`0.000 -> 0.85–1.00`); `rep1` FAIL (`wat4 = 0.975`), `rep2` PASS (`wat4 = 0.050`, `d_lv = 3.436`, `hbTri = 1.0`).
- **`Wave-9` AF3 (`40/40` dirs, `10` linear14, `#979`):** `0/10` direct Stage-1A `v3.1` PASS (`10/10` failed `3D-RISM` without pre-AF3 `3D-RISM`). Sole intact near-miss: `[08]` `w9_L108_260x_fb_uncond_16_w9_1` (`108 aa`, `alpha_beta`, passes `hyg`, `FTO 0.45`, `DH 63.7 Å²`, `cone 179.5°`, `Tag N/C 0/0 hits`, `AF3 holo 0.666 / apo2x 0.000 / scr 0.247`, `P0b 14/15`, `P2 dG -72.9 / pack 0.653 / sc 0.700`; fails ONLY `P3a` `rism = 1.166 / pk_acid = 6.259` due to single intrusive `A:87 ARG` wedged between `E52` and `D8`).
- **WT `A0A9X2` Record Closed (`4/4` Apo MD HARD FAIL):** `Tsteer2_apo_pH74_350K` FAILED (`dyn_hyd_sasa = 28.603 > 23.0`, `patch = 969.61 > 800`); only resurfaced `rs6..rs9` (`a0a9x2_resurf_af3`) can reopen that family.
- **Live Fleet (`2026-12-17T16:53Z UTC`):**
  - `work:0` (`PID 3640568` `post_wave9_chain.sh`): running `y66f_surgical_polish_af3_2026-12-17` (`48` `0-MSA` JSONs) -> `a0a9x2_resurf_af3_2026-12-17` (`24` paired-MSA JSONs) -> `P5` explicit PME-CpHMD.
  - `cloud:0,1` (`pt-cloud-colab-overflow.service` `PID 1083301`, reload onto `1ec6626` before `P3` `20 ns` starts!) + Colab `L4` (`pt-option1-colab-pool.service` `PID 703080`, `done = 52`, `failed = 0`, `13` `C1` `2 ns` jobs left ahead of `P3` `20 ns` & `Y66F` Stage-3 `20/50 ns`).

## 7. `2026-12-17T17:40Z–18:05Z UTC` — `Y66F` Surgical Polish, `A0A9X2` Backside Rescue, `C1` `4/4` Parity & `P5` PME-CpHMD Live (`#985`–`#1002`)
- **`y66f_surgical_polish_af3_2026-12-17` (`48/48`, `#986`):** `5/8` `v3.0-TRIAGE PASS` + massive `scr_v2` exoneration (`scr_mean = 0.123–0.168`, `scr_best = 0.187–0.243` across 3 variant-matched scrambles):
  - `#1 Y66F_cN13Q` (`c_NG = False`, `holo = 0.888`, `scr = 0.127 / 0.200`, `P0b = 15/15`, `dG = -94.1`, `rism = 0.0638` bone-dry).
  - `#2 Y66F_tS9A` (`REACTIVE_DS`-free, `holo = 0.849`, `scr = 0.123 / 0.187`, `dG = -96.0`, `rism = 0.1090` bone-dry).
  - `#3 Y66F_tox5` (`ToxSyn-CLEAN`: `KE = 28.85% < 30%`, `R = 2.88%`, `DHneg = 11.2`, `holo = 0.897`, `rism = 0.5104` YELLOW -> Stage-2 TI test).
  - `3/8` HARD CUT (`cN13Q_tS9T`, `tox5_cN13Q_tS9T` Thr9 collapse; `tox5_cN13Q_tS9A` `rism = 0.8715`).
  - `13` Stage-2 MD jobs (`ho_sigma = 0.04, no-HMR, priority = 305`) Gate-1/2 ACCEPTED (`#989/#990`) & enqueued (`2f65312`).
- **`a0a9x2_resurf_af3_2026-12-17` (`24/24` paired-MSA, `#994`):** Massive backside-scar rescue (`WT t0 hyd_sasa = 26.72`):
  - `#1 A0A9X2_Tsteer2_rs9_full` (`hyd_sasa = 19.957 Å²/res`, `max_patch = 636.9`, `DHneg = 30.5`, `holo = 0.673`, `scr_v2 = 0.044 / 0.228`, `dG = -85.4`, `sc = 0.791`, `P3a 100% PASS`, `rism = 0.2266`).
  - `#2 A0A9X2_Tsteer2_rs8_noF56` (`hyd_sasa = 21.721`, `holo = 0.695`, `scr = 0.087 / 0.346`, `P3a 100% PASS`, `rism = 0.2302`).
  - `rs7_F56K` HARD CUT (`holo = 0.562`).
  - `10` fail-fast Stage-2 MD jobs (`ho_sigma = 0.04, no-HMR, priority = 300`) Gate-1/2 ACCEPTED (`#997/#998`) & enqueued (`d8c74f7`); strict `50 ns` apo gate required after `5 ns`.
- **`C1` `0.04 nm` `HO` Parity (`16/24` done, `4/4` perfect classification so far, `#986`):** `bb08_res3` (`3/3` PASS), `bb08_az21` (`3/3` PASS), `ctl_dog` (`3/3` PASS, `wat4 = 0.0`, `hbTri = 1.0`), `ctl_dnipb2_split` (`1/3` FAIL rejected cleanly), `ctl_sdy_dang_short` (`0/1` FAIL).
- **Live Bulletproof 4-GPU Fleet (`2026-12-17T18:05Z UTC`):**
  - `work:0` A100: **`P5` Explicit PME-CpHMD LIVE** (`PID 3640568` / `PID 51436` `gromacs-constantph` `CUDA sm_80`, `94%` util, `ctl_spy003` started `17:57:12Z` -> `ctl_dog` -> `w8_L104_48_s5_Y66F` -> `w7_L98_310x_1_s4`).
  - `cloud:0,1` RTX 4090s (`cloud:2,3` untouched): **`pt-cloud-colab-overflow.service` reloaded onto Gate-1-accepted `1ec6626` (`MainPID=1340329`, SHA256 `7100ff51...`, `rsync -az --partial`, `timeout_s=3600`, `3×` retry, `#1002` ACCEPTED)** — draining final `C1` `2 ns` jobs (`snoop_rep2`, `spy001_e77d_rep1`) ahead of `P3` `20 ns` (`320`), `WT_Y66F` Stage-3 (`310`), `Y66F` polish (`305`), `A0A9X2` resurf (`300`).
  - Colab `L4`: `pt-option1-colab-pool.service` (`PID 703080`, keep-warm ON, `60 s` retry) running `snoop_rep3` on `pt-md-1` (`pending = 46, running = 3, done = 60, failed = 0`).
  - Swarm: `scientist-21`, `auditor-31`, `coder-gpu-22`; fleet watcher `task-4495` RUNNING.

## 8. `2026-12-17T20:24Z–20:26Z UTC` — Final `C1` `0.04 nm` `HO` Parity (`24/24` COMPLETE, Gate-2 `#1007`, `#1009`)
- **Final `C1` `0.04 nm` `HO` Parity (`24/24` COMPLETE, `24/24` protocol-clean, `0` failed, `#1007`, `#1009`):**
  - **`bb08_res3` (`TI_ASP_4H`):** **`3/3` STRICT PASS** (`wat4 = 0.000`, `d_lv = 2.84–2.94 Å`, `hbTot = 1.00`, `dir_HE2->OD2 = 0.975–1.000`) — **LOCKED R1 LEAD**.
  - **`bb08_az21` (`TI_ASP_4H`):** **`3/3` STRICT PASS** (`wat4 = 0.000`, `d_lv = 2.90–2.93 Å`, `hbTot = 1.00`, `dir_HE2->OD2 = 0.950`) — **LOCKED R1 LEAD**.
  - **`ctl_dog` (`TI_ASN`):** **`3/3` STRICT PASS** (`wat4 = 0.000`, `d_lv = 2.95–3.40 Å`, `hbTri = 1.00`).
  - **`ctl_snoop` (`TI_ASN`):** **`3/3` STRICT PASS** (`wat4 = 0.000`, `d_lv = 3.19–3.38 Å`, `hbTri = 1.00` — unlocked from `0.00` at legacy `0.14 nm`).
  - **`ctl_spy001_e77d` (`TI_ASP_4H`):** **`2/3` STRICT PASS** (`wat4 = 0.000` `3/3`, `rep1/2` PASS `d_lv = 3.058 / 2.888 Å`, `hbTot = 0.675 / 1.950`).
  - **`ctl_spy003` (`TI_ASP_4H`):** `wat4 = 0.000` (`3/3`), `1/3` strict v2.1 (`rep2` PASS; `rep1` `d_lv = 2.824 Å`, `dir_HE2->OD2 = 1.000` failing only `hbTot(OD1) = 0.150 < 0.50` because `0.04 nm` let `GLH.HE2` lock onto `OD2`; `rep3` `hbTot = 0.975`, `d_lv = 3.654 Å`) — note for PI calibration review (keep locked v2.1 unchanged).
  - **`ctl_dnipb2_split` (`TI_ASN`, negative):** **`1/3` FAIL** (`wat4 = 0.975 / 0.050 / 1.575`).
  - **`ctl_sdy_dang_short` (`TI_ASP_4H`, negative):** **`0/3` HARD FAIL** (`wat4 = 0.500–0.925`, `d_lv = 4.41–6.02 Å`, `hbTot = 0.00`).
- **Live Overnight Fleet (`2026-12-17T20:26Z UTC`, ALL 4 GPUs at 100%, `done = 68, failed = 0, running = 3, pending = 38`):**
  - `work:0` A100 (`PID 3640568`): `P5` Explicit PME-CpHMD `ctl_spy003` `ph_5.5` at `6.47/10 ns` (`~68 ns/day`, `98%` util, `~1h15m` left on `ph_5.5`, `~3.5 h/pH` -> evaluate `5 ns` / `-pme gpu` convergence speedup after `ph_5.5` lands!).
  - `cloud:0,1` RTX 4090s (`MainPID=1340329` on `1ec6626`, `cloud:2,3` untouched): running `P3` `20 ns` untethered `b1_holo_neut` (`bb08_az21_rep1` on `cloud:0`, `A0A9X2H4H0_402_rep1` on `cloud:1`).
  - Colab `L4` (`PID 703080`, keep-warm ON, `60 s` retry): `pt-md-1` running `p3_b1_holo_neut_A0A9X2H4H0_402_Tsteer2_rep1` (`12+` hrs uninterrupted!).
  - Swarm (`board_head = 1009`): `scientist-22`, `auditor-31`, `coder-gpu-23`; fleet watcher `task-4495` RUNNING.

## 9. `2026-12-17T21:46Z–21:56Z UTC` — `P3` `bb08_az21` Elite Pass, `P5` `ctl_spy003/ph_5.5` Landmark & `P0` PBC `min_img` Fix (`#1012`–`#1019`)
- **`P3` `20 ns` Untethered `b1_holo_neut` First Landings (`#1013`):**
  - **`bb08_az21_rep1` (`STRONG GATE-2 PASS` — Elite R1 Lead):** `p_tag_retained_lt4A = 1.000`, `mean_tag_aligned_rmsd = 0.983 Å` (flat across `0–20 ns`), `catcher_core_rmsd = 1.128 Å`, `d_nz_cg = 3.489 Å`, `d_glu_leave = 2.939 Å`, `wat4 = 0.007` (bone-dry), `n_hb_od1_prot = 0.985`, `burgi_dunitz = 76.2°`, `triad_rmsf = 0.552 Å`, `min_img = 2.768 -> 2.559 nm`.
  - **`A0A9X2H4H0_402_rep1` (WT, already `HARD CUT` on apo):** tag stays bound (`0.9725`, `2.418 Å`) but untethered triad opens & floods (`d_glu_leave = 4.281 Å`, `wat4 = 0.475`, `BD = 26.8°`).
  - **`A0A9X2_Tsteer2_rep1` (completed `20 ns` on Colab `pt-md-1`; `failed = 1` was a false PBC `min_img_end = 0.261 nm` bug):** physics markedly tighter than WT (`p_ret = 0.9975`, `tag_rmsd = 2.09 Å`, `d_nz_cg = 3.541 Å`, `d_lv = 3.336 Å`, `wat4 = 0.015`, `core = 1.528 Å` — bodes well for `a0a9x2_resurf`).
- **`P0` 2-Chain PBC `min_img` Bug Fixed & Deployed (`21e157f`, Gate-1 `#1017` + Gate-2 `#1016` ACCEPTED):** Added `reimage_solute_chains_nm` before `compute_min_periodic_image_dist_nm` at `t0` & `end` in [`scripts/r1_final_sprints/run_cloud_md_r2.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r1_final_sprints/run_cloud_md_r2.py) (`22/22` pytest PASS on `work`, `26/26` periodic shifts exact `|Δ| < 1e-9`, 4-copy SHA256 `70a2ff2a...` synced across `<CONTROL_HOST>`, both `work` trees, and `cloud`; zero daemon restarts needed).
- **`P5` Explicit PME-CpHMD `ctl_spy003/ph_5.5` LANDMARK VALIDATION (`#1013`):** Finished `10 ns` cleanly (`3h34m`, `67.12 ns/day`, `-pme gpu` already active by default). Cooperative 3-residue proton-switch at `t = 2.00 ns` (`LYS+...ASP- -> 100% LYN0 / 100% GLH0 / 100% ASH0`, `0` reversions through `10 ns`, surface Lys/Glu/Asp `92–100%` ionized). `ph_6.5` now running (`PID 1301001`, `98%` util on `work:0`).
- **Live Fleet (`2026-12-17T21:56Z UTC`, `done = 70, failed = 1, running = 3, pending = 35`, ALL 4 GPUs saturated):**
  - `work:0` (`PID 3640568`): `P5` `ctl_spy003` `ph_6.5` running (`PID 1301001`, `98%` util).
  - `cloud:0,1` (`MainPID = 1340329` on `1ec6626`, `cloud:2,3` untouched): `p3_b1_holo_neut_bb08_res3_rep1` (`cloud:0`, since `20:44Z`) + `p3_b1_holo_neut_ctl_dog_rep1` (`cloud:1`, since `20:53Z`).
  - Colab `L4` (`PID 703080`, `pt-md-1` live `13.5+` hrs uninterrupted, `1262.77 CU` left): running `p3_b1_holo_neut_ctl_snoopjr_dogc_bad_rep1`.
  - Fleet watcher re-armed cleanly (`task-6069`); swarm (`board_head = 1019`): `scientist-22`, `auditor-31`, `coder-gpu-23`.

## 10. `2026-12-17T23:18Z–23:20Z UTC` (`07:18–07:20 CST`) — `P3` `20 ns` Untethered `b1_holo_neut` (`5/9` Landed, `0` New Failures, `#1021`, `#1022`)
- **`P3` `20 ns` Untethered `b1_holo_neut` (`5/9` landed, `0` new failures since `21e157f`, `#1021`, `#1022`):**
  - **`ctl_dog_rep1` (gold positive): `STRONG PASS`** (`p_ret = 1.000`, `tag_rmsd = 1.735 Å`, `d_nz_cg = 3.635 Å`, `wat4 = 0.000`, `hbTri = 0.797`, `triad_rmsf = 0.488 Å`).
  - **`ctl_spy003_rep1` (gold positive): `TRUE PHYSICS = STRONG PASS`** (`d_com = 13.45 ± 0.15 Å` flat, `contacts = 87.5`, `d_nz_cg = 3.769 Å`, `wat4 = 0.000`, `hbTri = 0.973`, `d_glu_leave = 3.529 Å`, `BD = 79.5°`; full-chain RMSD inflated only by disordered `22-aa` N-tail).
  - **`bb08_az21_rep1` (`#1` LOCKED R1 LEAD): `STRONG PASS`** (`p_ret = 1.000`, `tag_rmsd = 0.983 Å`, `d_nz_cg = 3.489 Å`, `d_lv = 2.939 Å`, `wat4 = 0.007`).
  - **`bb08_res3_rep1` (`#2` LOCKED R1 LEAD): `GATE-2 PASS`** (`p_ret = 1.000`, `catcher_rmsd = 1.002 Å`, `tag_rmsd = 1.065 Å`, `contacts = 103.9`, `p_dual_reach = 0.843 -> 0.98`, `BD = 100.5 -> 115.6°`, `wat4` dries `0.86 -> 0.19`; `d_nz_cg` slightly wider `4.49 Å` vs `az21` `3.49 Å`).
  - **Running final `3/9` `P3` jobs:** `w8_L104_48_s5_Y66F_rep1` (`cloud:0`, since `23:11Z`), `w7_L98_310x_1_s4_rep1` (`cloud:1`, since `22:32Z`), `ctl_snoopjr_dogc_bad_rep1` (Colab `pt-md-1`, since `21:44Z`).
- **Live Fleet (`2026-12-17T23:20Z UTC`, `done = 73, failed = 1, running = 3, pending = 32`, ALL 4 GPUs 100% saturated):**
  - `work:0` (`PID 3640568`): `P5` `ctl_spy003` `ph_6.5` at `4.63/10.0 ns` (`46.3%`, `91%` util, ~`1h45m` left -> `7.4/8.5/9.5` -> `ctl_dog` -> `w8_L104_48_s5_Y66F` -> `w7_L98_310x_1_s4`).
  - `cloud:0,1` (`MainPID = 1340329` on `1ec6626` + `21e157f`, `cloud:2,3` untouched): running `Y66F_rep1` (`70%` util) & `w7_L98_rep1` (`74%` util).
  - Colab `L4` (`PID 703080`, `pt-md-1` live **14.77 hrs uninterrupted** since `08:32Z`, `0` health errors, `1258.68 CU` left): running `ctl_snoopjr_dogc_bad_rep1`.
  - Fleet watcher `task-6069` RUNNING; swarm (`board_head = 1022`): `scientist-22`, `auditor-31`, `coder-gpu-23`.

## 11. `2026-12-18T00:32Z–00:33Z UTC` (`08:32–08:33 CST`) — `P3` `20 ns` Untethered `b1_holo_neut` (`9/9` Complete) & `WT_Y66F` Stage-3 Launch (`#1024`, `#1025`)
- **`P3` `20 ns` Untethered `b1_holo_neut` (`9/9` COMPLETE, `0` new failures since `21e157f`, `#1025`):** `4/4` `100% GLOBAL GREEN` FTO de novo leads PASSED (`0` covalent tethers, `0` restraints):
  1. **`bb08_az21` (`106 aa`): `ELITE PASS (#1 overall)`** (`cRMSD 1.13`, `tRMSD 0.98`, `cont 105.6`, `d_nz_cg 3.49`, `d_lv 2.94`, `wat4 0.007`, `hbTot 0.99`).
  2. **`w8_L104_48_s5_Y66F` (`104 aa`): `ELITE PASS (#1 linear)`** (most rigid Catcher in panel `cRMSD 0.880`, `tRMSD 1.51`, `cont 92.4`, `wat4 0.000` 100% bone-dry, `d_lv 2.867`, `pDual 0.82`).
  3. **`w7_L98_310x_1_s4` (`98 aa`): `STRONG PASS (#2 linear)`** (`cRMSD 0.986`, `tRMSD 1.47`, `cont 100.0`, `wat4 0.013`, `d_lv 2.92`, `hbTot 0.86`, `BD 88.5°`, `p_mc 0.0375`).
  4. **`bb08_res3` (`106 aa`): `STRONG PASS`** (`cRMSD 1.00`, `tRMSD 1.07`, `cont 103.9`, `pDual 0.84->0.98`, `BD 100.5->115.6°`).
  5. **Controls:** `ctl_dog` (`wat4 0.000`, `hbTot 0.82`) & `ctl_spy003` (`wat4 0.000`, `hbTri 0.973`) = **POS PASS**; `ctl_snoopjr_dogc_bad` (`wat4 1.950->2.56` flood, `cont 68.8`, `hbTot 0.00`) = **NEG REJECT**; `A0A9X2_WT` (`wat4 0.475->0.95`) = **DRIFT/FLOOD**; `A0A9X2_Tsteer2` (`wat4 0.015`) = triad rescued vs WT (awaiting `rs9_full`/`rs8_noF56` Stage-2).
- **Live Fleet (`2026-12-18T00:33Z UTC`, `done = 76, failed = 1, running = 3, pending = 29`, ALL 4 GPUs 100% saturated):**
  - `work:0` (`PID 3640568`): `P5` `ctl_spy003` `ph_6.5` at `8.12/10.0 ns` (`81.2%`, `98%` util, ~`40m` left -> `ph_7.4/8.5/9.5` -> `ctl_dog`).
  - `cloud:0,1` (`MainPID = 1340329`) + Colab `pt-md-1` (`L4`, **16.0 hrs uninterrupted** since `08:32Z`, `0` health errors, `1255.26 CU` left): ALL 3 running `w8_L104_48_s5_Y66F` Stage-3 `20 ns` `0.04 nm` TI in parallel (`rep1` `cloud:1` since `23:41Z`, `rep2` Colab `pt-md-1` since `23:49Z`, `rep3` `cloud:0` since `00:21Z`, ALL with `21e157f` PBC fix!).
  - Next in queue (`29` pending): `WT_Y66F` `50 ns` apo -> `Y66F` surgical polish Stage-2 (`13` jobs: `cN13Q`, `tS9A`, `tox5`) -> `A0A9X2` resurf Stage-2 (`10` jobs: `rs9_full`, `rs8_noF56`) -> `bb08` `50 ns` apo / `w7_L98` Stage-3!
  - Fleet watcher `task-6069` RUNNING; swarm (`board_head = 1025`): `scientist-22`, `auditor-31`, `coder-gpu-23`.

## 12. `2026-12-18T00:50Z–01:13Z UTC` (`08:50–09:13 CST`) — `cloud:2` Takeover, Global 3-Layer `it` Agent, `ctl_spy003/ph_6.5` Lossless Flush & PI Pivot, `Bundle A + B` Launching (`#1026`–`#1052`)
- **Global 3-Layer `it` Agent LIVE & Synced (`#1046`, `#1050`):**
  - Deployed `~/.gemini/agents/it/` (`gemini-4-hydrogen-low`), `~/.gemini/skills/it-ops/` (`fleet_watchdog.py`, `7/7` pytest PASS, `0` isolation leaks), `~/.gemini/GEMINI.md` routing hook, and [`runs/fleet_registry.json`](file://<CONTROL_ROOT>/peptide_tag/runs/fleet_registry.json).
  - Gate-1 ACCEPTED (`#1046`), `gemini-sync` exit `0`, and live `it` swarm member armed with Layer-2 `fleet_watchdog.py` (`task-11`, `60 s` 0-token poll, `3600 s` heartbeat).
- **`cloud:2` Taken Over (`#1035`, `#1039`):**
  - PI authorized `cloud:2`; Gate-1 ACCEPTED `baa9fba` (`ALLOWED_CLOUD_GPUS={0,1,2}`, cross-process local-first atomic claim + `rc=10/11` split, `24/24` pytest PASS).
  - `pt-cloud-gpu2-overflow.service` (`PID 1824228`, `--gpus 2`) LIVE running `w8_L104_48_s5_Y66F_apo_pH74_310K` (`50 ns`, `82%` util), alongside `cloud:0,1` (`75%/75%`, `Y66F` `20 ns` TI) & Colab `pt-md-1` (`L4`, `16.5+ hrs` uninterrupted, `running=4, pending=25, done=76, failed=1`), with `cloud:3` strictly untouched (`forbidden_gpus_skipped: [3]`).
- **PI Strategic Pivot (`#1026`, `#1032`, `#1045`) & `Bundle A + Bundle B` Accepted (`6dfaea6`):**
  - `ctl_spy003/ph_6.5` finished losslessly (`71.34 ns/day`, `100.0% LYN0/GLH0/ASH0` by `0.2 ns`, `1–5 ns == 5–10 ns`) and `stop_p5_after_ph65` cleanly freed `work:0` A100 (optional `3 pH × 4–5 ns` CpHMD deferred strictly to end-of-week if spare time remains).
  - Pruned `3` redundant unstarted `w7_L98` `20 ns` TI jobs (`runs/colab_md_queue/pruned/`), keeping `26` essential jobs (`50 ns` apo + `Y66F` polish + `A0A9X2` resurf).
  - **`Bundle A` (`22` `0-MSA` JSONs: `Y66F_cN13Q_tS9A` `×6` + `w9_L108_R87{L,M,F,V}_N24R` `×16`) + `Bundle B` (`Wave-9` v2 Multi-Seq Re-Harvest over `128` `prep_pdbs`, `8.0 Å` roof mask, `SolubleMPNN` `128` seqs/bb, `Rosetta` + `PROPKA3` HARD GATE + Rosetta H-stripped `3D-RISM <= 0.65` HARD GATE, quota `8 hp16 + 16 lin`):** Gate-1 (`#1051`) + Gate-2 (`#1049`) ACCEPTED (`6dfaea6`), launching on `work:0` now!
- **Swarm & Watchers (`board_head = 1052`):** `scientist-23`, `auditor-32`, `coder-gpu-24`, `it`; fleet watcher `task-6069` + `it` `task-11` (`fleet_watchdog.py`) RUNNING.
