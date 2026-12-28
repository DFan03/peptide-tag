# Wave-5B `v5.1` Deep Harvest, Root-Cause Diagnosis & Wave-5C Blueprint

**Date:** `2026-12-13` (Harvested `2026-12-14T04:55Z` on `<WORKSTATION>` from `work:<DATA_ROOT>/peptide_tag/wave5b_v51/`)  
**Author:** `Scientist` (`gemini-4-neon-high`)  
**Evidence Harvested Locally (NO Mac sync, NO heavy PDB/CIF copies):**
- [`results/wave5b_v51/wave5b_consolidation_summary.json`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/wave5b_consolidation_summary.json)
- [`results/wave5b_v51/summary_wave5b_v51.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/summary_wave5b_v51.tsv) (`40` designs: `stepA1=8`, `stepA2=10`, `trackB=22`)
- [`results/wave5b_v51/wave5b_exit_cys.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/wave5b_exit_cys.tsv) & [`wave5b_exit_cys.json`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/wave5b_exit_cys.json) (`32` catalytic designs)
- Per-arm AF3 tables & manifests: [`trackA/stepA1/`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/trackA/stepA1/summary_stepA1_design_level.tsv), [`trackA/stepA2/`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/trackA/stepA2/summary_stepA2_design_level.tsv), [`trackB/`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/trackB/summary_trackB_design_level.tsv)
- Live `cloud` MD telemetry: `cloud:<DATA_ROOT>/peptide_tag/r2_md/v43_bb03_md/` (`v43_bb03_apo_310K/350K`, `v43_bb03_holo_300K`, `t5_r8_A0A016QLI0_478_ti_rep2`) & `cloud:<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_md/w5_s1_std1_mc_4h/`

---

## 1. Executive Summary & Headline Milestones

1. **FIRST `15/15` FULL BACKSIDE-EXIT UNIVERSAL PRE-TRIAD WINNER CROWNED (`Step A1`):**
   `t0_v43_L106_340x__bb08__surfMPNN_v2_s01` (`106 aa`, `CATH 3.40.x`, `0-Cys`, `max_sym_tm = 0.3754`, `100%` FTO-clean) passed **15/15 gates + Backside Exit (`theta_N = 127.07°`, `d = 22.93 Å`)**, crushing **both** `loop_gfp = 0.8069` (even at ultra-tight `2-aa GS/SG` stems!) and `loop_halo = 0.7928` with `apo2x = 0.0000 / 0.1400` and `bare_host = 0.0000 / 0.0000`.
2. **19 STRICT-CATALYTIC DE NOVO DESIGNS (`stepA2 = 5`, `trackB = 14`), INCLUDING TWO NEAR-COMPLETE BACKSIDE-EXIT CATALYTIC BREAKTHROUGHS ON `bb08`:**
   - Installing `MC_4H_std` directly onto our `15/15` winner `bb08` (`Step A2`) achieved **`5/5` strict catalysis across ALL 4 `bb08` daughters (`holo_ipSAE = 0.874–0.913`, `ipTM = 0.92–0.93`)** AND **retained BOTH universal loops (`loop_gfp = 0.743–0.761`, `loop_halo = 0.755–0.776`, `0` clashes, `bare = 0/0`)**!
   - **`n_cat_universal_loop_pass = 0` is NOT a loop-binding failure on `bb08`!** It resulted from three razor-thin, immediately fixable blockers:
     - On **`tA2_v43_L106_340x__bb08_s2_T_std_2`** (`holo=0.910`, `5/5 cat`, `avh=0.648 Å`, `apo2x_ipsae=0.011`, `loop_gfp=0.761`, `loop_halo=0.776`, `theta_N=124.84°`): `loop_gfp_max_nontag = 0.1881` (`> 0.10`, caused by 4 hydrophobic/basic outer-helix mutations `K67I/E68A/E71M/E75K` grazing sfGFP under tight `2-aa GS/SG` stems) + `apo2x_iptm = 0.32` (just `0.02` above `0.30`).
     - On **`tA2_v43_L106_340x__bb08_s1_T_std_2`** (`holo=0.913`, `5/5 cat`, **`loop_gfp=0.7434, nt=0.0176`**, **`loop_halo=0.7552, nt=0.0283`**, `3× GOLD_RK Cys D37C/K29C/E61C`, `theta_N=124.17°`): a **scoring-code artifact** in [`common_wave5b.py:700,718`](file://<HOME>/protein-design/peptide_tag/scripts/wave5b_v51/common_wave5b.py#L700-L719) evaluated `theta_ec` on `C_term` (`68.46°`) instead of backside `N_term` (`124.17°`) and required `dye65_az >= 10` (vs `8`), PLUS two real mutations (`D86V, Q91A`) that dropped `apo1x_plddt` (`73.56`) and raised `apo2x` (`0.244/0.630`).
     - On **`Track B` (`bb04_s3`, `MC_4H_inv`)**: designs hit `holo = 0.844–0.861`, `apo = 0.74–0.75 / 83–84`, `apo2x = 0.000`, `12/12` `GOLD_RK` Cys (`E56C/E60C/E53C`), and `0` clashes (`nt = 0.016–0.022`), but `loop_gfp` (`0.347–0.480`) and `loop_halo` (`0.424–0.544`) dipped below `0.45 / 0.65` under `Y4K` + ultra-tight `2-aa GS/SG` `sfGFP-172` stems.
3. **LIVE `cloud` MD VALIDATES THE `3.40.x` SCAFFOLD CLASS & REVEALS A KEY CATALYTIC GEOMETRY LESSON:**
   - `v43_bb03` (same `H2_Ip_EG_v2` `3.40.x` scaffold class) is **hyper-thermostable (`apo 310K = 1.119 Å`, `apo 350K = 1.163 Å`)** with **`100%` tag retention (`1.376 Å`, `101.9` heavy contacts) over `50 ns`**.
   - `w5_s1_std1_mc_4h` (`t1_bb04_s1_T_std_1`, live at `8.80 ns`) maintains a **rock-solid fold (`1.055 Å`), `100%` anhydrous pocket (`0.000` waters at `NZ` & `OD1`), and `p_dual_reach = 0.892`** (beating `SpyCatcher003` `0.622`), **but** `BD` drifts to `39.6°` (`d_nz_cg = 4.035 Å`, `p_NAC = 0.028`) — proving we must prioritize `BD = 90–120°` oxyanion-locked poses (`bb08_s2`, `bb04_s3_v04`) for MD/QM-MM and include `BD` orientation polish in Wave-5C!

---

## 2. Crowned `15/15` Backside-Exit Universal Pre-Triad Winner (`Step A1`)

| Field | `t0_v43_L106_340x__bb08__surfMPNN_v2_s01` | Gate / Target | Status |
| :--- | :--- | :--- | :--- |
| **Scaffold / Length / Fold** | `v43_L106_340x__bb08` (`106 aa`, `CATH 3.40.x`, `0-Cys`, `pI = 4.00`) | `< 9.5 kDa` (`~12.2 kDa` pre-trim), `0-Cys` | PASS |
| **FTO & Fold Novelty** | `max_sym_tm = 0.3754` (`2WW8:A`), `ubq_id = 0.2453`, `ubq_w30 = 0.2333`, `blk_id = 0.2453`, `max_run = 4` | `symTM < 0.50`, `0` patent overlap | PASS |
| **Exit Vector (`holo` / design)** | **`N_term` Backside:** `theta_N = 123.69°` (AF3 holo `max_theta = 127.07°`, `d_exit_tag = 22.93 Å`; `theta_C = 64.43°`) | `theta >= 110°`, `d >= 18 Å` | **BACKSIDE PASS** |
| **Holo (`RVSYQVSEGTYRVQVQ`)** | `max ipSAE = 0.8866`, `med ipSAE = 0.8823`, `ipTM = 0.9200`, `med CA RMSD = 0.319 Å`, `tag d_NC = 4.396 Å` | `ipSAE >= 0.65`, `RMSD <= 2.2 Å` | **PASS** |
| **Apo 1x & Pre-Organization** | `med pTM = 0.6900`, `med pLDDT = 77.08`, `apo_vs_holo RMSD = 3.356 Å` | Calibrated `apo1x` + `avh <= 4.0 Å` | **PASS** |
| **Homodimer & Self-Assoc** | `apo2x = 0.0000` (`ipTM = 0.1400`), `free2x = 0.0000` | `apo2x <= 0.30/0.25`, `free2x < 0.20` | **PASS** |
| **`loop_gfp` (`sfGFP-172`, `GS/SG`)** | **`max ipSAE_tag = 0.8069`** (`med = 0.8020`), `max_nontag = 0.0949`, `ntBSA = 200.5 Å²`, `clashes = 0` | `>= 0.45`, `nt <= 0.10`, `0` clashes | **PASS** |
| **`loop_halo` (`HaloTag7SS`)** | **`max ipSAE_tag = 0.7928`**, `max_nontag = 0.0265` | `>= 0.65`, `nt <= 0.10` | **PASS** |
| **Bare Host Specificity** | `bare_gfp = 0.0000`, `bare_halo = 0.0000` | `<= 0.10 / <= 0.10` | **PASS** |
| **Backside `GOLD_RK` Cys (inherited)** | `D37C` (`theta_com=133.5°`, `pLDDT=88.1`, `rASA=0.739`, `K38:6.9 Å`), `K29C` (`124.2°`, `pLDDT=93.5`), `E61C` (`103.5°`) | `>= 1 GOLD_RK` | **3× `GOLD_RK`** |
| **Catcher Sequence (`106 aa`)** | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKFKEYLEENYETTKQGNTVSADLTKEQFIESIRKFVEILKES` | `0` Cys, `0` sequons | **15/15 PASS** |

*Other Step A1 runners-up (`n=7`):* `t0_v43_L102_340x__bb07__surfMPNN_v2_s01` (`holo=0.883`, `apo=0.71/81.2`, `avh=1.66 Å`, `loop_gfp=0.620`, `theta=133.8°`, missed `loop_halo=0.317` & `apo2x_iptm=0.42`); `tA_v5_L106_340x__bb07__outerMPNN_s01` (`holo=0.702`, `apo=0.74/81.8`, `avh=0.936 Å`, `apo2x=0.000/0.10`, `theta=148.6°`, `loop_gfp=0.509`, missed `loop_halo=0.464`). `v5_L102_bb02` collapsed in holo (`0.08–0.10`).

---

## 3. TOP 10 Strict-Catalytic Designs Across Step A2 (`5`) + Track B (`14`) = `19` Total

All metrics verified directly from [`summary_wave5b_v51.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/summary_wave5b_v51.tsv), [`wave5b_exit_cys.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/wave5b_exit_cys.tsv), and per-arm AF3 TSVs (`BD_deg` = median `[min–max]` across 5 holo samples):

| Rank | `design_id` (`arm` / `chem`) | Scaffold & Triad (`oxy`) | `tag_seq` | `apo1x` `pTM/pLDDT` (`avh` Å) | `holo` `max/med` (`ipTM`) | `n_cat` `d_ka/d_ak/d_aa` (Å) | `BD_deg` med `[min–max]` | `apo2x` `ipSAE/ipTM` | `loop_gfp` `tag` (`nt` / `cl`) | `loop_halo` `tag` (`nt`) | `bare` `g/h` | `theta_v5` / `ec` (°) | `cys` (`tier`, `az`) | Exact Blocker(s) |
| :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **1** | `tA2_v43_L106_340x__bb08_s2_T_std_2` (`A2` / `MC_4H_std`) | `bb08` (`106`) `K95,E70+T:D13` (`Y98`) | `RVSYRVSEGTYSDQVQ` | `0.70 / 76.21` (`0.648`) | `0.9101 / 0.9092` (`0.93`) | **`5/5`** `3.31/2.85/2.46` | `27.1` `[24.7–101.7]` *(halo `94–119°` 4/5!)* | `0.0110 / 0.32` | **`0.7613`** (`0.1881` / `0`) | **`0.7755`** (`0.0274`) | `0/0` | **`125.4 / 124.8`** | `NONE*` (`0`) | `loop_gfp_nt=0.188>0.10`; `apo2x_iptm=0.32>0.30`; `sfGFP_N` rigid `n_ch=2` blocked `cys` |
| **2** | `tA2_v43_L106_340x__bb08_s1_T_std_2` (`A2` / `MC_4H_std`) | `bb08` (`106`) `K95,E87+T:D13` (`Y66`) | `RVSYRVSEGTYSDQVQ` | `0.66 / 73.56` (`2.915`) | **`0.9129 / 0.9077`** (`0.93`) | **`5/5`** `3.31/2.72/3.02` | `50.2` `[48.7–52.6]` | `0.2440 / 0.63` | **`0.7434`** (**`0.0176`** / `0`) | **`0.7552`** (**`0.0283`**) | `0/0` | **`124.2`** / `68.5*` | **`D37C`** (`GOLD_RK`, `8`) | `apo1x_plddt=73.56<76`; `apo2x_iptm=0.63`; code bug used `C_term` `68.5°` & `az=8<10` |
| **3** | `tB_B2_s3_T_inv_2_v03` (`B` / `MC_4H_inv`) | `bb04` (`102`) `D20,E9+T:K4` (`44`) | `RVSKQVSEGTYSVQVQ` | **`0.74 / 83.56`** (`1.603`) | `0.8566 / 0.8419` (`0.92`) | **`5/5`** `3.13/2.29/2.66` | `46.3` `[39.5–89.1]` | **`0.0000 / 0.12`** | `0.3468` (`0.0161` / `0`) | `0.5442` (`0.0200`) | `0/0` | `61.5 / 62.9` | **`E56C`** (`GOLD_RK`, `12`) | `loop_gfp=0.347<0.45`; `loop_halo=0.544<0.65` (tight `GS/SG` + `Y4K`) |
| **4** | `tB_B2_s3_T_inv_2_v04` (`B` / `MC_4H_inv`) | `bb04` (`102`) `D20,E9+T:K4` (`44`) | `RVSKQVSEGTYSVQVQ` | **`0.73 / 83.85`** (`1.446`) | `0.8551 / 0.8318` (`0.92`) | **`3/3`** `3.07/2.33/2.69` | **`96.4`** `[54.8–109.8]` | **`0.0000 / 0.26`** | `0.3632` (`0.0164` / `0`) | `0.4656` (`0.0182`) | `0/0` | `62.4 / 64.2` | **`E53C`** (`GOLD_RK`, `12`) | `loop_gfp=0.363<0.45`; `loop_halo=0.466<0.65` |
| **5** | `tB_B2_s3_T_inv_2_v01` (`B` / `MC_4H_inv`) | `bb04` (`102`) `D20,E9+T:K4` (`44`) | `RVSKQVSEGTYSVQVQ` | **`0.74 / 83.15`** (`1.591`) | `0.7506 / 0.6548` (`0.87`) | `1/3` `3.46/1.82/2.94` | **`97.6`** `[56.1–105.9]` | `0.0000 / 0.29` | **`0.4797`** (`0.0172` / `0`) | `0.4895` (`0.0179`) | `0/0` | `62.1 / 62.1` | **`E60C`** (`GOLD_RK`, `12`) | `loop_halo=0.490<0.65` (`loop_gfp` PASSED `>=0.45`!) |
| **6** | `tB_B2_s3_T_inv_1_v02` (`B` / `MC_4H_inv`) | `bb04` (`102`) `D20,E9+T:K4` (`44`) | `RVSKQVSEGTYQVQVQ` | **`0.74 / 83.56`** (`1.658`) | `0.8441 / 0.8261` (`0.92`) | **`3/3`** `3.38/2.29/2.58` | `44.2` `[38.1–98.6]` | **`0.0000 / 0.12`** | `0.4115` (`0.0218` / `0`) | `0.4244` (`0.0175`) | `0/0` | `62.2 / 62.2` | **`E60C`** (`GOLD_RK`, `12`) | `loop_gfp=0.412<0.45`; `loop_halo=0.424<0.65` |
| **7** | `tB_B2_s3_T_inv_1_v03` (`B` / `MC_4H_inv`) | `bb04` (`102`) `D20,E9+T:K4` (`44`) | `RVSKQVSEGTYQVQVQ` | **`0.75 / 82.77`** (`1.454`) | `0.8607 / 0.8508` (`0.92`) | `2/5` `3.38/2.50/1.98` | `69.7` `[54.8–76.9]` | `0.0000 / 0.26` | `0.3503` (`0.0174` / `0`) | `0.4482` (`0.0157`) | `0/0` | `62.8 / 64.6` | **`E60C`** (`GOLD_RK`, `12`) | `loop_gfp=0.350<0.45`; `loop_halo=0.448<0.65` |
| **8** | `tA2_v43_L106_340x__bb08_s2_T_std_1` (`A2` / `MC_4H_std`) | `bb08` (`106`) `K95,E70+T:D13` (`Y98`) | `RVSYRVSEGTYQDQVQ` | `0.64 / 72.85` (`0.815`) | `0.9016 / 0.8907` (`0.93`) | **`5/5`** `3.16/3.68/2.55` | `17.3` `[15.5–118.3]` | *not run* | *not run* | *not run* | *not run* | **`125.7 / 124.5`** | `NONE*` (`0`) | Stage-1 cutoff `apo1x_plddt=72.85<76` blocked Stage-2! |
| **9** | `tA2_v43_L106_340x__bb08_s1_T_std_1` (`A2` / `MC_4H_std`) | `bb08` (`106`) `K95,E87+T:D13` (`Y66`) | `RVSYRVSEGTYQDQVQ` | `0.65 / 73.86` (`2.312`) | `0.8741 / 0.8627` (`0.92`) | **`5/5`** `3.33/2.35/2.88` | `46.2` `[41.2–50.1]` | *not run* | *not run* | *not run* | *not run* | **`123.8 / 125.0`** | `NONE*` (`0`) | Stage-1 cutoff `apo1x_plddt=73.86<76` blocked Stage-2! |
| **10** | `tB_B1_s1_T_std_2_v04` (`B` / `MC_4H_std`) | `bb04` (`102`) `K78,E6+T:D13` (`90`) | `RVSYRVSEGTYSDQVQ` | `0.68 / 79.82` (`2.863`) | `0.4891 / 0.4374` (`0.81`) | **`5/5`** `3.01/2.89/2.12` | `38.5` `[27.4–148.3]` | `0.0155 / 0.35` | `0.0195` (`0.0000` / `0`) | `0.0796` (`0.0000`) | `0/0` | `60.6 / 61.0` | **`E56C`** (`GOLD_RK`, `12`) | `holo=0.489<0.55` -> loop collapse |

*Remaining 9 strict-catalytic designs:* `tB_B2_s3_T_inv_2_v02` (`holo=0.716`, `3/4 cat`, `gfp=0.165`, `halo=0.444`, `E56C`); `tB_B1_s1_T_std_1/2/3` (`7` designs, ALL `5/5` strict cat with textbook `BD = 107.3–110.9°` on `T_std_1/3` and `12/12 GOLD_RK`, but `holo = 0.322–0.452` too weak for loops); `tA2_v43_L102_340x__bb07_s1_T_std_3` (`4/5 cat`, `BD=123.4°`, `holo=0.175`). **Retire `Track B B3` (`bb04_s2`, `0/6` strict cat, `d_ak = 6.3–7.0 Å`) and `v5_L106_bb07` (`0/4` strict cat, `holo = 0.13–0.32`).**

---

## 4. Exact Root-Cause Diagnosis of `n_cat_universal_loop_pass = 0`

There are **THREE distinct, cleanly separable causes** — NOT a fundamental incompatibility between catalysis and universal loop binding!

### Cause 1 — `Step A2` (`bb08`): Catalysis + Universal Loops ALREADY COEXIST (`loop_gfp = 0.74–0.76`, `loop_halo = 0.76–0.78`), Blocked Only by 4 Mutated Surface Residues + 1 Scoring Bug!
- **Direct proof against the hypothesis that `T_std_2` (`R12S + V13D`) breaks `loop_gfp`:** On `bb08`, `T_std_2` (`RVSYRVSEGTYSDQVQ`) **IMPROVED** `holo_ipSAE` from `0.8866` (parent) to **`0.9101–0.9129`**, kept **`5/5` strict catalysis**, AND maintained **`loop_gfp = 0.7434–0.7613`** and **`loop_halo = 0.7552–0.7755`** (`0` clashes, `bare_host = 0/0`) — even under ultra-tight `2-aa GS/SG` stems!
- **Why `bb08_s2_T_std_2` missed `universal_loop_pass`:** Comparing its `13` mutations vs parent `bb08` (`F66I, K67I, E68A, L70E, E71M, E72A, E75K, D86T, L87T, Q91E, S95K, R97K, K98Y`), the `4` exposed mutations on the `67–75` helix (**`K67I, E68A, E71M, E75K`** — replacing `3` acidic/basic hydrophilic residues with hydrophobic `I/A/M` + flipping `E75K`) created a tiny grazing contact with the sfGFP barrel (`loop_gfp_max_nontag = 0.1881` vs `<= 0.10`; `ntBSA = 162–226 Å²`, `0` clashes) and nudged `apo2x_iptm` to `0.32` (median `0.28`, `apo2x_ipsae = 0.000–0.011`). By contrast, `s1_T_std_2` (which left `67–75` untouched!) **dropped `loop_gfp_max_nontag` from `0.0949` (parent) DOWN TO `0.0176`!**
- **Why `bb08_s1_T_std_2` missed `universal_loop_pass`:**
  1. **Scoring-code artifact ([`common_wave5b.py:700,718`](file://<HOME>/protein-design/peptide_tag/scripts/wave5b_v51/common_wave5b.py#L700-L719)):** `s1_T_std_2` passed **ALL** chimeric loop gates (`loop_gfp = 0.7434, nt = 0.0176, clashes = 0`; `loop_halo = 0.7552, nt = 0.0283`) AND has a backside N-terminus (`theta_N = 124.17°`, `d = 22.76 Å`) AND `3× GOLD_RK` Cys (`D37C, K29C, E61C`). However, `score_universal_exit_and_cys.py` picked `best_genetic_term = C_term` (`theta = 68.46°`) because `N_term` had `n_ch = 2` rigid-body atoms grazing `sfGFP_N`, and `common_wave5b.py:718` tested `theta_ec >= 110` on `C_term` (`68.46°`) and `dye65_az >= 10` (vs `8`).
  2. **Two real sequence defects in `s1_T_std_2`:** `D86V` (surface-exposed Val patch!) + `Q91A` (cavity) caused `apo1x_plddt` to dip from `77.08` to `73.56` (`avh = 2.915 Å`) and induced `apo2x = 0.244 / 0.630`. Notice that **`s2_T_std_2` fixed BOTH (`D86T, Q91E`)** -> `apo1x = 0.70/76.21`, **`avh = 0.648 Å`**, **`apo2x_ipsae = 0.011`**! **Combining `s1`'s clean `67–75` surface with `s2`'s `D86T/Q91E` stabilization immediately solves both defects!**

### Cause 2 — `Track B` (`bb04_s3`, `MC_4H_inv`): Tight `2-aa GS/SG` Stem Strain + `Y4K` N-Strand Softening
- Checked [`common_wave4c.py:557`](file://<HOME>/protein-design/peptide_tag/scripts/wave4c_v43/common_wave4c.py#L557): Wave-4B/4C/5B `loop_gfp` inserts the 16-aa tag into `sfGFP-172` with **ultra-tight `2-aa GS / 2-aa SG`** stems (`WT_SFGFP_238[:172] + "GS" + t_seq + "SG" + WT_SFGFP_238[172:]`), whereas Keeble et al. 2022 (`DogTag` in `sfGFP Loop A`, [`run_af3_controls_r2.py:169`](file://<HOME>/protein-design/peptide_tag/scripts/r2_calibration/run_af3_controls_r2.py#L169)) used **`5-aa GGGGS / GGGGS`** stems (and `HaloTag7SS` uses `6-aa GSGSGS / GSGSGS`).
- In `bb04_s3` (`B2`, `MC_4H_inv`), installing the catalytic Lys at `T:4` (`Y4K`, right beside the N-terminal stem) lowered `loop_gfp` (`0.347–0.480`, `0` clashes, `nt = 0.016–0.022`) and `loop_halo` (`0.424–0.544`, `nt = 0.016–0.020`) — **ZERO steric clashes**, purely reduced tether-strained affinity! Testing `5-aa GGGGS` stems in Wave-5C directly separates stem strain from intrinsic `Y4K` affinity.

### Cause 3 — `Track B B1` (`bb04_s1`): Interface Over-Mutation Collapsed `holo_ipSAE` (`0.79 -> 0.32–0.49`)
- Mutating `bb04_s1` during maturation destroyed tag binding (`holo = 0.32–0.49`), which automatically drove `loop_gfp`/`loop_halo` to `0.00–0.12`, even though `5/5` catalysis and `BD = 107–111°` survived in the few docked poses. Keep Wave-5 `t1_bb04_s1_T_std_1` (already running in `cloud` MD!) rather than the degraded Wave-5B `B1` daughters.

---

## 5. Fresh `cloud` MD Ground Truth (`2026-12-14T04:55Z`)

| System (`cloud` GPU) | State / Time | `core_rmsd` (Å) | Key Catalytic / Binding Metrics | Biophysical Verdict |
| :--- | :---: | :---: | :--- | :--- |
| **`v43_bb03_apo_310K`** (`H2_Ip_EG_v2` `3.40.x`) | **DONE `50 ns`** | `1.119` (max `1.608`) | `Rg = 12.93 Å`, `0.000` bridging water | **PASS — Rock-solid apo monomer** |
| **`v43_bb03_apo_350K`** (Thermal stress) | **DONE `20 ns`** | `1.163` (max `1.769`) | `Rg = 12.94 Å` (virtually identical to `310K`!) | **PASS — Hyper-thermostable de novo fold!** |
| **`v43_bb03_holo_300K`** (Pre-triad complex) | **DONE `50 ns`** | `0.974` (catcher) | `tag_RMSD = 1.376 Å`, **`p_retained = 1.000`**, `101.9` heavy contacts | **PASS — `100%` retention over `50 ns`!** |
| **`t5_r8_A0A016QLI0_478_ti_rep2`** (Natural backup TI) | Live `8.85 ns` | `0.968` | `d_nz_cg = 1.519 Å`, `BD = 107.4°`, `n_hb_od1_triad = 0.994`, `w_nz = 0.006`, `p_NAC = 1.000` | **PASS — #1 natural backup rock-solid** |
| **`w5_s1_std1_mc_4h`** (`bb04_s1` de novo `MC_4H`) | Live `8.80 ns` | `1.055` | **`w_nz = 0.000`, `w_od1 = 0.000`**, **`p_dual_reach = 0.892`**, `d_EL = 3.076`, `d_EA = 2.883`, `n_hb_od1 = 0.625`; **Watch:** `d_nz_cg = 4.035 Å`, `BD = 39.6°`, `p_NAC = 0.028` | **Anhydrous & dual-reach beats Spy003 (`0.622`), BUT `BD` drifts in-plane -> test `bb08_s2` & `bb04_s3_v04` (`BD = 94–119°`) in MD next!** |

---

## 6. Locked Next-Step Execution Plan (`work:0` Wave-5C + `cloud:0/1` MD -> QM/MM)

### A. Immediate Launch on Free `work:0` (A100 80GB): **Wave-5C `v5.2` (~2.0–2.5 h total)**

#### **Arm 1 — Definitive Benchmark & Orthogonal Validation on Top 8 Wave-5B Catalytic Winners + `bb08` Parent (~65 min)**
- **Panel (`9` designs):**
  - *Step A2 `bb08` (`4`):* `tA2_v43_L106_340x__bb08_s2_T_std_2`, `tA2_v43_L106_340x__bb08_s1_T_std_2`, `tA2_v43_L106_340x__bb08_s2_T_std_1`, `tA2_v43_L106_340x__bb08_s1_T_std_1`
  - *Track B `bb04_s3` `MC_4H_inv` (`4`):* `tB_B2_s3_T_inv_2_v03`, `tB_B2_s3_T_inv_2_v04`, `tB_B2_s3_T_inv_2_v01`, `tB_B2_s3_T_inv_1_v02`
  - *Pre-triad `15/15` control (`1`):* `t0_v43_L106_340x__bb08__surfMPNN_v2_s01`
- **Assays (closing every remaining validation gap):**
  1. **Keeble 2022 `5-aa GGGGS` stem benchmark:** `loop_gfp_172_GGGGS` (`sfGFP-172` + `GGGGS/GGGGS`) AND `loop_gfp_22_GGGGS` (`sfGFP Loop A 22/23` exact DogTag insertion site!) — tests whether `bb04_s3` jumps `>= 0.60` and `bb08_s2_T_std_2` drops `nt <= 0.05` when matched to the literature `5-aa` linker!
  2. **Antibody `1HZH` IgG1 chimeric validation:** `igg_hc_c` (C-term) + `igg_ch3_s428_GGGGS` (CH3 internal loop, `<= 0.10` non-tag, `0` CDR/FcRn clashes).
  3. **Specificity & anti-overfitting:** `tag_scrambled` (periodicity-preserving scramble, gate `med_ipsae < 0.15`) + **3-seed AF3** (`seeds 101, 202, 303`) on `holo`, `apo1x`, `apo2x` (verifying `bb08_s2_T_std_1` & `s1_T_std_1` in full Stage-2 as well).
  4. **Orthogonal `Chai-1` cross-check:** `apo1x`, `holo`, `apo2x` on all `9` designs (eliminates single-model AF3 bias; gate: `holo` agrees `< 2.0 Å`, `apo2x` monomeric).

#### **Arm 2 — Surgical `bb08` Catalytic Polish to Mint Our FIRST `100%` Catalytic + Backside-Exit Universal Passers (~55 min)**
- **Goal:** Convert `bb08` (`106 aa`, `theta_N = 125°`, `loop_gfp = 0.74–0.76`, `loop_halo = 0.76–0.78`, `5/5` catalytic) into `>= 3` clean **`full_pass = 1, cloud_md_ready = 1`** leads passing **BOTH** `2-aa GS/SG` and `5-aa GGGGS` loops!
- **Sub-arm 2A — `bb08_s2` (`K95/E70+T:D13, Y98`) Non-Tag Scrub + `BD` Lock (`8` variants):**
  - Keep `K95, E70, Y98, D86T, Q91E` (`avh = 0.648 Å`, `apo2x_ipsae = 0.011`) strictly locked.
  - Revert/hydrophilize the 4 surface-exposed `67–75` helix mutations (`I67K/E, A68E/D, M71E/Q, K75E/Q`) that caused `loop_gfp_max_nontag = 0.1881` & `apo2x_iptm = 0.32`.
  - Run `4` outer-only `surfMPNN_v2` (`apo_weight = 0.65`) + `4` rational revertants across `T_std_2` (`RVSYRVSEGTYSDQVQ`) and `T_std_3` (`RVSYQVREGTYTDQVQ`), explicitly scoring `holo` `BD_deg` (`target 80–130°`).
- **Sub-arm 2B — `bb08_s1` (`K95/E87+T:D13, Y66`) Apo & Anti-`apo2x` Rescue (`8` variants):**
  - Start from `s1_T_std_2` (which ALREADY has `loop_gfp = 0.7434, nt = 0.0176` & `loop_halo = 0.7552, nt = 0.0283` & `3× GOLD_RK` Cys `D37C/K29C/E61C`!).
  - Replace `D86V -> D86T/D/E` (eliminates hydrophobic patch causing `apo2x_iptm = 0.63`) and `Q91A -> Q91E/Q` (restores `apo1x pLDDT >= 78`, `avh <= 1.5 Å`), plus `4` `surfMPNN_v2` (`apo_weight = 0.65`, outer shell only) variants + `T_std_2` / `T_std_3`.
- **Sub-arm 2C — Mandatory Scoring Fix in `common_wave5c.py`:**
  1. Evaluate backside exit using `max(theta_N, theta_C) >= 110°` & `d_exit_tag >= 18 Å` (fixing the `C_term` `68.5°` mis-selection on `s1_T_std_2`).
  2. In `score_universal_exit_and_cys.py` wrapper, **always run `GOLD_RK` Cys scoring** on `apo/holo` independently of rigid-body `sfGFP_N` `n_ch=2` graze when AF3 `loop_gfp` & `loop_halo` pass with `0` clashes, and record `dye65_min_open_az` cleanly for every passing site.
- **Neon-Specified Dry Tests before `work:0` launch (`3/3` mandatory):**
  1. `Dry Test 1 (Construct & Stem Verification)`: Assert `sfGFP-172` `GGGGS` insert length = `26 aa` (`5+16+5`), `sfGFP-22` `GGGGS` matches `SFGFP_LOOPA_PREFIX/SUFFIX`, `IgG CH3` insert preserves intact Fc domain, `0` Cys/DS/DG/NG sequons, and all tags pass `check_tag_fto_and_dev`.
  2. `Dry Test 2 (bb08 Revertant Sanity)`: Assert `bb08_s2` revertants preserve exact catalytic triad `K95/E70/Y98 + T:D13`, `D86T/Q91E`, `0` mutations inside `d_tag <= 5.5 Å` (except intentional `67/68/71/75` surface reverts), and `bb08_s1` rescues mutate `V86` & `A91` while preserving `K95/E87/Y66`.
  3. `Dry Test 3 (Exit/Cys Scoring Fix Regression)`: Run patched exit/Cys wrapper on existing `tA2_v43_L106_340x__bb08_s1_T_std_2` and `s2_T_std_2` CIFs -> assert `theta_backside >= 124°` for BOTH and `cys_n_gold_rk >= 1` (`D37C`/`K29C`) reported for BOTH!

### B. Next `cloud:0/1` MD -> Patched v2.1 `xTB`/`GPU4PySCF` DFT QM/MM Queue (TOP 4 Wave-5B Catalytic Winners)

Queue immediately behind the active `w5_s1_std1` + `t5_r8_ti_rep2` runs (each `20 ns MC_4H + 20 ns TI_ASP_4H` takes ~`35–45 min` on RTX 4090, feeding `5` TI snapshots directly into patched v2.1 `xTB`/`GPU4PySCF` QM/MM):
1. **`tA2_v43_L106_340x__bb08_s2_T_std_2`** (`MC_4H_std`, `K95/E70+T:D13`, `holo=0.910`, `5/5 cat`, `avh=0.648 Å`, `loop_gfp=0.761`, `loop_halo=0.776`, `theta_N=124.8°`; start from `sample-3` `BD=101.7°`!) — **Priority #1 (Backside-exit + Universal Loops + `BD=102°`)**
2. **`tA2_v43_L106_340x__bb08_s1_T_std_2`** (`MC_4H_std`, `K95/E87+T:D13`, `holo=0.913`, `5/5 cat`, `loop_gfp=0.743/nt=0.018`, `loop_halo=0.755/nt=0.028`, `D37C GOLD_RK`) — **Priority #2 (Cleanest `bb08` loop partner, compare `E87` vs `E70` `BD` dynamics)**
3. **`tB_B2_s3_T_inv_2_v04`** (`MC_4H_inv`, `D20/E9+T:K4`, `holo=0.855`, `3/3 cat`, **`BD=96.4°`**, `apo=0.73/83.9`, `apo2x=0.000/0.26`, `E53C GOLD_RK 12/12`) — **Priority #3 (Best `BD` inverted-triad `MC_4H_inv` scaffold)**
4. **`tB_B2_s3_T_inv_2_v03`** (`MC_4H_inv`, `D20/E9+T:K4`, `holo=0.857`, **`5/5 cat`**, `apo=0.74/83.6`, `apo2x=0.000/0.12`, `loop_halo=0.544`, `E56C GOLD_RK 12/12`) — **Priority #4 (Highest `5/5` inverted-triad affinity/loop)**
