# Engineering & Validation Specification: `Spy003`-in-One-Shot Round 1 Sprints + MD Speedup Policy + `N = 23` Mechanistic Cross-Validation

**Date:** `2026-12-15`  
**Author:** `sci-r1-spy003` (Scientist)  
**Target Architecture:** Expi293F-secreted `DLL4(1–405)-GS-Tag-6xHis` (`UniProt Q9NR61`, `0` cryptic `N-X-S/T` in Tag/junction) + *E. coli* `C3-GS-Catcher` (`0 Cys` default for homotrimer genetic fusion; `E61C` / `S50C` single-Cys validated separately for 1:1 maleimide dye labeling).  
**Round 1 Goal:** Achieve **`Spy003`-class (`10^5+ M^-1 s^-1`)** spontaneous covalent kinetics at physiological PBS (`pH 5.5–8.0`, `4–37 °C`, `150 mM NaCl`) in **one shot** across `k_on` · `Kd` · `k_chem` + monomeric solubility, with `Spy003` removed from the `<= 20`-gene Round 1 wet-lab order (wet lab already benchmarks `Spy` on `DLL4`/`C3`, freeing `+2` slots).

---

## Decision 1 — MD Speedup Dry-Test Audit (`D1–D3`) & Production Physics Policy

### 1.1 Forensic Audit of `d1_d2_d3_results.json` (`work:<DATA_ROOT>/peptide_tag/scratch/md_speedup_drytest/`)

| Test | System (`L`, `D_sphere`) | Box (`width_nm`) | Atoms / Waters | `hmr` / `dt` / `direct` | `min_img_t0 -> end` (nm) | `core_RMSD` (Å) | `waters_4A_nz` | `p_shuttle` / `p_dual` | `d_NZ_CG` (Å) | `ns/day` | Audit Verdict |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `d1_spy_cube` | `t2_ctl_spy003_cat` (`9.602 nm`) | `cube` | `211,906` / `52,414` | `None / 1.5 fs / F` | `5.801 -> 6.127` | `2.869` | `0.000` | `0.048 / 0.095` | `1.526 ± 0.033` | `46.6` | Reference baseline |
| `d1_spy_dodec` | `t2_ctl_spy003_cat` (`9.602 nm`) | `dodec (10.802)` | `114,140` / `28,006` | `None / 1.5 fs / F` | `4.362 -> 4.039` | `2.457` | `0.000` | `0.286 / 0.286` | `1.518 ± 0.031` | `66.2` (`1.42×`) | Geometry/dryness intact; padding under-specified |
| `d2_spy_opt` | `t2_ctl_spy003_cat` (`9.602 nm`) | `dodec (10.802)` | `114,144` / `28,007` | `3.0 / 3.0 fs / T` | `4.362 -> 3.936` | `2.555` | `0.000` | `0.450 / 0.450` | `1.529 ± 0.035` | `127.1` (`2.73×`) | `T=300.3K`, `chiral=1.0`, `ω=36.9°` (vs `37.1°`) PASS; fix padding |
| `d3_w1+w2` | `t2_ctl_spy003_cat` (`0.2 ns` ×2) | `dodec (10.802)` | `114,148` each | `3.0 / 3.0 fs / T` | `3.219 / 4.077` | `1.81 / 2.10` | `0.0 / 0.0` | `0.0 / 0.0` *(4 frames)* | `1.514 / 1.503` | **`160.0` agg** (`80+80`) | **PASS** (ran concurrently even while `shard_work0` active!) |
| `d1_bb04_cube` | `w5b_bb04_v04` (`118 aa`) | `cube` | `22,899` | `None / 1.5 fs / F` | — | — | — | — | — | — | **CRASH (`NaN` in `1.0M` NPT eq)** -> add `eq_dt=0.5 fs` retry |
| `d1_bb04_dodec` | `w5b_bb04_v04` (`4.431 nm`) | `dodec (5.631)` | `14,649` / `3,211` | `None / 1.5 fs / F` | `1.452 -> 1.306` | `0.873` | `1.905` | `0.000 / 0.048` | `1.525 ± 0.026` | `108.4` | **FAIL PADDING (`< 1.8 nm`)** |
| `d2_bb04_opt` | `w5b_bb04_v04` (`4.431 nm`) | `dodec (5.631)` | `14,657` / `3,213` | `3.0 / 3.0 fs / T` | `1.452 ->` **`0.958`** | `1.142` | `1.100` | `0.750 / 0.850` | `1.531 ± 0.036` | `172.6` | **FAIL PME CUTOFF (`0.958 < 1.0 nm`!)** |

### 1.2 Geometric Root Cause & Exact Dodecahedron Padding Fix
In `scripts/r2_calibration/run_cloud_md_r2.py:1517`, `box_width_nm = max(sphere_diam_nm + 1.2, 2.4)` added `1.2 nm` to the **diameter** (`0.6 nm` per side, NOT `1.2 nm` per side). Because the nearest periodic image center-to-center distance of a rhombic dodecahedron is `d = box_width_nm`, worst-case rotational minimum image separation is `d - sphere_diam_nm`. After NPT box contraction (`126.26 -> 112.0 nm³`, `-4%` linear = `-0.22 nm`) plus normal loop breathing, `min_img_dist_end` collapsed to **`0.958 nm`** (`< 1.0 nm` PME real-space cutoff).

- **MANDATORY CODE FIX (`run_cloud_md_r2.py:1517`):**
  ```python
  box_width_nm = max(sphere_diam_nm + 2.4, 4.4)  # 1.2 nm pad PER SIDE (2 * 1.2 nm)
  ```
- **Guaranteed Margin:** Even after 5% NPT linear shrinkage and arbitrary 360° solute tumbling, `min_img_dist >= 0.95 * (D + 2.4) - D >= 1.85–2.10 nm` (`~2×` the `1.0 nm` PME cutoff):
  - `bb04_v04` (`D = 4.431 nm`): `box_width_nm = 6.831 nm` (`V ≈ 225 nm³`, `~27k` atoms; `min_img >= 2.0 nm`).
  - `spy003_cat` (`D = 9.602 nm`): `box_width_nm = 12.002 nm` (`V ≈ 1,222 nm³`, still `25.3%` smaller than cube `1,636 nm³`, AND safe even if tails align along a lattice vector).
- **Hard Runtime Invariants:** Raise error / mark `BOX_VIOLATION` if `min_img_dist_t0_nm < 2.0` or `min_img_dist_end_nm < 1.8`. Add `1` automatic retry with `eq_dt_fs = 0.5` if NPT equilibration raises `Particle coordinate is NaN` (fixing `d1_bb04_cube_orig`).

### 1.3 Production Physics Policy (Two Strictly Separated Regimes)

| Regime | Scope | Box & Padding | HMR & Timestep | Equilibration | Integrator & Packing |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Policy A — Benchmark Uniformity** | **Ongoing & queued Tier 2 `N = 23` controls** (including newly added `ctl_spy002`) | **Running/completed:** do NOT touch.<br>**Unstarted queued only:** `dodecahedron` with `sphere_diam + 2.4 nm` (`min_img >= 1.8 nm`) | **`hmr = None`, `dt = 1.5 fs` (100% UNIFORM — NO HMR!)** | `standard` (keep identical across `N = 23` ROC set) | `direct_step = True` (zero physics change — only drops no-op `k_bb = 0` force); `1` or `2` workers/GPU |
| **Policy B — Production Screening** | **Sprint 1 + Sprint 2 MD** (`2 ns` micro-MD + `20 ns × 3` finalist MD) | `dodecahedron` with **`sphere_diam + 2.4 nm`** (`max(..., 4.4)`) | **`hmr = 3.0 amu`:**<br>• `TI_COVALENT`: **`dt = 3.0 fs`** (NEVER `4.0 fs`)<br>• Standard unpatched `apo`: **`dt = 4.0 fs`** | `fast233k` (`100k NVT + 133k NPT`, `eq_dt = 1.0 fs`, auto-retry `0.5 fs` on NaN) | `direct_step = True` + **2-way GPU packing** (`2` workers/GPU on `work` A100 & `cloud:0/1` 4090 for `<= 120k`-atom systems) |

### 1.4 Mandatory Neon-Specified Dry Test (`D2-FIX`) Before Any Sprint 1/2 MD Launch
Coder MUST run these **3 real-artifact dry tests** on `work` after applying `sphere_diam + 2.4` and return raw measured numbers before launching any production Sprint 1/2 MD:
1. **`bb04_v04` (`TI_ASP_4H`, `1.0 ns`, `dodec diam+2.4`, `hmr=3.0`, `dt=3.0 fs`, `fast233k`, `direct_step=True`):**
   - **PASS:** `box_width_nm` in `[6.75, 6.95]`, `min_img_dist_t0_nm >= 2.20`, **`min_img_dist_end_nm >= 1.80`**, `mean_temp_K` in `[298.5, 301.5]`, `d_nz_cg_mean_A` in `[1.48, 1.57]`, `chiral_sign_match_frac == 1.0`, `mean_waters_4A_nz >= 1.0` (wet negative control preserved).
2. **`t2_ctl_spy003_cat` (`TI_ASP_4H`, `1.0 ns`, `dodec diam+2.4`, `hmr=3.0`, `dt=3.0 fs`, `fast233k`, `direct_step=True`):**
   - **PASS:** `box_width_nm` in `[11.9, 12.1]`, `min_img_dist_end_nm >= 3.00`, `mean_waters_4A_nz <= 0.05`, `mean_temp_K` in `[298.5, 301.5]`, `d_nz_cg_mean_A` in `[1.48, 1.57]`, `chiral_sign_match_frac == 1.0`, `max_ca_step_A <= 4.5`.
3. **`res3_0cys` (`apo`, `1.0 ns`, `dodec diam+2.4`, `hmr=3.0`, `dt=4.0 fs`, `fast233k`, `direct_step=True`):**
   - **PASS:** `min_img_dist_end_nm >= 1.80`, `mean_temp_K` in `[298.5, 301.5]`, `mean_core_rmsd_A <= 2.5`, `max_ca_step_A <= 4.5`, `0` NaNs.
4. **HMR + TI Mass-Conservation Unit Assertion (on real patched `t2_ctl_spy003_cat` XML/System):**
   - **PASS:** All `TI` heavy atoms (`NZ`, `CG`, `OD1`, `OD2`, `CE`, `CB`) have `mass >= 8.0 amu` (never negative or zeroed); `abs(total_mass_hmr - total_mass_nohmr) < 1e-3 amu`; `abs(total_system_charge_e) < 1e-5`.

---

## Decision 2 — Upgraded `Spy003`-in-One-Shot Sprint 1 De Novo Panel (`k_on` · `Kd` · `k_chem`)

### 2.1 Structural Root-Cause Diagnosis (`az21` Sticky Patch & `mpnn3` Elite Catalysis)
Direct 3D atomic audit of the AF3 holo structures on `work` (`az21_az18_qbal14__holo` & `w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo`; catalytic triad = Catcher **`K95`**, Tag **`D13`**, Catcher **`E87`** [`d(E87-K95) = 2.88 Å`, `d(E87-D13) = 4.12 Å`, `nb5A = 20–21` buried]):
1. **Why all 5 mild `az21` trims failed `dh_max_neg <= 580 Å²` (`738.8–962.7 Å²`):** `az21` stripped distributed α1/α2 acids (`+13` charge shift -> `+406 Å²` positive patch) and concentrated `6` new acids onto `β2/β3/β4` (`S53E, S55E, K78E, N81D, T82E, S84E`) next to native `E57, E75, E86`. **`E82` & `E84` sit `4.0 Å` apart** and act as the percolating hub (`E82` bridges `D81 [5.3 Å]`, `E78 [6.2 Å]`, `E53 [8.7 Å]`; `E84` bridges `E82 [4.0 Å]`, `E86 [6.7 Å]`, `E53 [6.8 Å]`, `E78 [7.4 Å]`, linking to `E75 [7.7 Å]`). Because none of the 5 previous trims removed **`E84`**, the `β2–β3–β4` super-patch stayed fused (`>= 738.8 Å²`) AND electrostatically frustrated `E87` (`p_shuttle` drop) + flipped `sfGFP_Nterm_stem20` (`d_K95_D13 = 29.0 Å`).
2. **Why `mpnn3` beats `res3` on BOTH `Kd` and `k_chem` (`80.2%` `p_shuttle`, `0.013` waters):** On `res3`, Tag **`R1`** sits `4.2 Å` from **`K43`** (`+ / +` clash!). On `mpnn3`, position 43 is **`E43` (`3.9 Å` direct salt bridge to Tag `R1`!)**, paired with `E57` (`3.0 Å` to `R1`) and `D47` (`3.2 Å` to `R5`). `mpnn3`'s ONLY flaw is `q = -23` on its distant α1/α2 backside (`E2, E3, E6, E9, E13, E22, E29, D37, E105`, all `d_tag >= 10.5 Å` and `d_K95 >= 12.4 Å`).
3. **Why `T2` Tag `E8` is an easy `+3` `SpyTag003` win:** On both `res3` and `mpnn3`, Tag `E8` contacts ONLY `Asn50` (`3.1–3.4 Å`). **`E8Q`** preserves the H-bond to `Asn50` while removing `-1` internal electrostatic drag, letting **`T2_E8Q_Q14K_Q16K` / `T2_E8Q_Q14R_Q16K`** match `SpyTag003`'s **`+3` charge** (`q7.4 = +2.8`, Arm-1 `+2` [`R1, R5`] + Arm-2 `+1` [`D13, K14/R14, K16`], **`0` Cys, `0` `N-X-S/T`**).

### 2.2 Dual-Cys Construct Rule (`C3-GS-Catcher` + Optional Dye Handle)
- **Primary screening & `C3-GS-Catcher` genetic fusion default:** **`0 Cys`** (`E61` intact) — prevents intermolecular disulfide cross-linking across the `C3` homotrimer.
- **Parallel dye-handle verification:** Every Stage 1A-passing Catcher MUST ALSO be verified with **`E61C`** (`1 Cys`, identical `AF3` + `apo2x` + `ThermoMPNN-D ddG <= +0.5` + `dh_max_neg <= 580 Å²`) so wet lab has BOTH a verified `0 Cys` genetic `C3` fusion AND a verified `E61C` 1:1 maleimide dye handle.

### 2.3 Upgraded Sprint 1 Catcher Panel (`11` Core Variants, `L = 106 aa`, `0 Cys` Default + `E61C` Mirror)

| Catcher ID (`0 Cys` default) | Parent & Exact Mutations | `net q` | Target Mechanism (`k_on` · `Kd` · `k_chem` · `Sol`) | Exact `0 Cys` Sequence (`L = 106`, `Y66/E87/K95` verified) |
| :--- | :--- | :---: | :--- | :--- |
| **`res3_0cys`** | `res3` WT | `-16` | Baseline (`dh = 501.7 Å²` PASS, `Spy003`-like distributed α1/α2 charge) | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES` |
| **`res3_K43E_0cys`** | `res3` + `K43E` | `-18` | Transplants `mpnn3` `E43–R1` (`3.9 Å`) salt bridge onto `res3` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES` |
| **`az32_0cys`** | `az32` WT (`E6K,E15Q,E19Q,E22K,E33K,T76I,N81D`) | `-9` | Ultra-clean low-stickiness leader (`dh = 80.6 Å²`) | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES` |
| **`az32_K43E_0cys`** | `az32` + `K43E` | `-11` | `az32` ultra-clean surface + `E43–R1` (`3.9 Å`) `Kd`/`k_on` upgrade | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES` |
| **`az21_dc1_0cys`** | `az21` + `E84S, E86Q` | `-6` | Severs `E84–E86–E75` bridge & frees catalytic `E87` (`p_shuttle` rescue); keeps `I76-K77-E78` + `D81/E82` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVSAQESKEQFIEKIKKFVEILKQS` |
| **`az21_dc2_0cys`** | `az21` + `E55S, E82T, E84S` | `-5` | Severs `β4` bridge (`E82/E84`) + splits `β2` strip (`E55S`); keeps `I76-K77-E78` + `E53` + `D81` (`>11 Å` apart!) | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELSIEVSQEIADKYKEYMEENFEIKEQGDTVSAEESKEQFIEKIKKFVEILKQS` |
| **`az21_dc3_0cys`** | `az21` + `E53S, E55S, E82T, E84S` | `-4` | Full `β2/β4` neutral revert while keeping `I76-K77-E78` (`gnm = 0.44`) + `D81` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKEQGDTVSAEESKEQFIEKIKKFVEILKQS` |
| **`az21_dist_0cys`** | `az21_dc2` + `Q9E, Q15E, Q26E, K43E` | `-10` | **`Spy003` distributed-charge mimic:** de-clustered `β2/β4` + distributed α1/α2 funnel + `E43–R1` clamp | `DQKLQKILEKLENAETIEQYYKAFQELAKYLLKQFPDKVKDAEVTKDDENSVELSIEVSQEIADKYKEYMEENFEIKEQGDTVSAEESKEQFIEKIKKFVEILKQS` |
| **`mpnn3_0cys_ctrl`** | `mpnn3` WT | `-23` | Unmodified positive catalytic reference (`p_shuttle = 80.2%`, `0.013` waters) | `DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKES` |
| **`mpnn3_cb1_0cys`** | `mpnn3` + `E2Q,E3K,E6K,E9Q,E13N,E22K,E29K,E105Q` | **`-11`** | **Primary `mpnn3` charge-balance rescue:** mutates ONLY distant α1/α2/C-tail hyper-acids (`d_tag >= 10.5 Å`, `d_K95 >= 12.4 Å`) to `res3`/`az32`-proven residues; preserves `E43/E45/D47/H73/V76/E79/R97` | `DQKLEKILQKLENAETIEEYEKAFKELAKYLLKEFPDLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKQS` |
| **`mpnn3_cb2_0cys`** | `mpnn3_cb1` + `D37N, E75Q` | **`-9`** | Milder charge-balance rescue (`q = -9`, further lowers `dh_max_neg` by neutralizing exposed `D37 [nb=0]` + `E75 [nb=0]`) | `DQKLEKILQKLENAETIEEYEKAFKELAKYLLKEFPNLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFQVTKEGNTVSAEESKEQFIEKIRKFVEILKQS` |

- **Mandatory `ThermoMPNN-D` Gate for `mpnn3_tm_cb`:** Before GPU Stage 1, Coder runs `ThermoMPNN-D` on `mpnn3` (`holo` + `apo`) over all non-core surface acids (`d_tag > 6.0 Å`, `d_K95 > 8.0 Å`, outside Zone C `{51..57, 66, 76..87, 95}` -> candidate pool `{D1, E2, E3, E5, E6, E9, E12, E13, E15, E18, E19, E22, E26, E29, E34, D37, E49, E61, E68, E72, E75, E90, E101, E105}`). Verify every mutation in `mpnn3_cb1`/`mpnn3_cb2` has **`ThermoMPNN-D ddG <= +0.5 kcal/mol`**; if any single mutation exceeds `+0.5 kcal/mol`, swap it with the lowest-`ddG` (`<= +0.5`) surface acid mutation from the pool to emit **`mpnn3_tm_cb_opt`** targeting **`q7.4 in [-12, -10]` and `dh_max_neg_patch_A2 <= 450 Å²`**.
- **Stage 0 Hard Filter on All Catchers:** `dh_max_neg_patch_A2 <= 500 Å²` (hard cap `<= 580 Å²`; `mpnn3_0cys_ctrl` retained ONLY as benchmark control), `dh_tot_neg_patch_A2 <= 850 Å²`, `CamSol_min7 >= -0.40`, `CamSol_intrinsic >= +0.25`, `ThermoMPNN-D ddG <= +0.5 kcal/mol`, `0` `N-X-S/T`, `fto_max_id <= 0.30`. **Drop** any `az21` trim that still fails `dh_max_neg <= 580 Å²` in Stage 0 before spending GPU!

### 2.4 Upgraded `T2_asym` Tag Panel (`6` Tags, `L = 16 aa`, `0 Cys`, `0 N-X-S/T` in `DLL4` Junction)

| Tag ID | Exact Sequence (`L = 16`) | `q7.4` | Arm-1 / Arm-2 `q` | `N-X-S/T` (`VDRGS-Tag-6xHis`) | Design Rationale |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **`T2_WT`** | `RVSYRVSEGTYSDQVQ` | `-0.2` | `+1 / -1` | `0` | Baseline control |
| **`T2_Q14K_Q16K`** | `RVSYRVSEGTYSDKVK` | `+1.8` | `+1 / +1` | `0` | `+2` dual-end clamp (`K14->82/84`, `K16->81/82`) |
| **`T2_Q14R_Q16K`** | `RVSYRVSEGTYSDRVK` | `+1.8` | `+1 / +1` | `0` | `+2` bidentate `R14` + `K16` (`SpyTag003` `KRYK` mimic) |
| **`T2_E8Q_Q14K_Q16K`** | `RVSYRVSQGTYSDKVK` | **`+2.8`** | **`+2 / +1`** | `0` | **`+3` `SpyTag003`-charge-matched** (`E8Q` keeps `N50` H-bond) |
| **`T2_E8Q_Q14R_Q16K`** | `RVSYRVSQGTYSDRVK` | **`+2.8`** | **`+2 / +1`** | `0` | **`+3` `SpyTag003`-charge-matched** + bidentate `R14` |
| **`T2_R5Q_E8Q_Q14K_Q16K`** | `RVSYQVSQGTYSDKVK` | `+1.8` | `+1 / +1` | `0` | Anti-flip dipole variant (`R1` + `K14/K16`, neutralizes `R5`) |

### 2.5 Stage 1A/1B Screening, `DLL4(EGF5)-GS-Tag-6xHis` Host Check, and Fast `Kd` Proxy Suite
1. **Stage 1A (Fast Pair Screening — `Chai-1` + `AF3` `N = 5` seeds):**
   - `holo`, `apo1x`, `apo2x`, + `3` selectivity decoys (`tag_scr_v2`, `Myc_16`, `SpyTag003`).
   - **Pass Gates:** `holo ipSAE >= 0.72` (both `AF3` & `Chai-1`), `d(K95_NZ - D13_CG) <= 4.3 Å` (all `5/5` seeds, `0` register flip!), `apo1x pTM >= 0.80` & `apo_vs_holo_rmsd <= 2.0 Å`, **`apo2x ipSAE < 0.30 & ipTM < 0.25`**, all `3` decoys `ipSAE < 0.25`.
2. **Stage 1B (5-Host Multi-End Anti-Overfitting + Real Wet-Lab `DLL4` Target, chimeric MSA `n_msa >= 400`, `N = 5` seeds):**
   - **`DLL4(EGF5 362–405)-GS-Tag-6xHis`** (verified `UniProt Q9NR61` `362–405` = `STLSCADSPCFNGGSCRERNQGANYACECPPNFTGSNCEKKVDR`, `44 aa`, `6` Cys = `3` intact EGF5 disulfides, `0` unpaired Cys!): full construct `STLSCADSPCFNGGSCRERNQGANYACECPPNFTGSNCEKKVDRGS-<Tag>-HHHHHH`. **Pass:** `5/5` seeds correct orientation (`d_K95_D13 <= 4.3 Å`), `nontag_ipSAE <= 0.05` (zero `EGF5` or `6xHis` stickiness!), `EGF5` 3 disulfides intact (`host_core_rmsd <= 1.5 Å`), AND **Catcher N-term (`D1`) exit clearance `>= 8.0 Å`** from `DLL4(EGF5)` + `6xHis` (for clash-free `C3-GS-Catcher` attachment!).
   - **`sfGFP-GSG-Tag`** (C-term), **`Tag-GSG-sfGFP`** (N-term), **`MBP-GSG-Tag`** (C-term), **`Tag-GSG-MBP`** (N-term): **5-Point Host Integrity Gate** (`host_core_rmsd <= 1.5 Å`, `max_host_strand_CA_disp <= 2.0 Å`, `native_HB >= 90%`, `nontag_ipSAE <= 0.05`, `0` flip, `0` host-tail hijack).
3. **Explicit Fast `Kd` Packing / Interface Energy Proxy Suite (Fixing the `AF3`/`Chai-1` `Spy001 200 nM -> Spy003 3–21 nM` Blind Spot):**
   Because `AF3`/`Chai-1` `ipTM`/`ipSAE` saturate at `0.85–0.92` and fail to separate `Spy001` (`200 nM`) from `Spy003` (`3–21 nM`), compute TWO complementary physics `Kd` proxies on relaxed holo structures (`< 15 s/structure` on `work`) and **cross-validate FIRST on `Spy001 -> Spy002 -> Spy003` + `N = 23` `Kd` controls**:
   - **Proxy 1 — Packing & Buried Interface (`PyRosetta InterfaceAnalyzerMover` `ref2015` after backbone-restrained `FastRelax`, OR fallback `FreeSASA + KVFinder_interface_void` if PyRosetta unavailable):**
     - `dG_separated` (`REU`), `dG_separated / dSASA_int` (`REU/Å²`), **`sc_value`** (target `>= 0.72`), **`packstat`** (target `>= 0.65`, catches Liu 2017 `F75V/F92A` `0.683` cavity failure!), **`delta_unsatHbonds`** (`<= 2`), `dSASA_hphobic`.
   - **Proxy 2 — Salt-Screened Electrostatic + Hydrophobic Binding (`OpenMM ff19SB + GBn2`, `150 mM` salt, `10` snapshots from `2 ns` micro-MD or energy-minimized holo):**
     - `dG_MMGBSA_total`, `dG_MMGBSA_elec + dG_GB` (captures `Spy001 -> Spy002 -> Spy003` salt-bridge gain `Q97D/K108E + R1/R13/K16`!), `dG_MMGBSA_vdW + dG_SA`, plus `RMSF_interface_loop_A` (captures `Spy003` `A89P` / HDX rigidification).
   - **Kill Switch for `Kd` Proxy Retention:** Promote ONLY metrics that (a) strictly order `Spy003` (`3–21 nM`) `<` `Spy002` (`~73 nM` SpyDock) `<` `Spy001` (`200 nM`) `<` `Spy001_F75V_F92A_I3Y` & `Spy001_SdyTag` & `Lemon_dead`, AND (b) achieve **`AUROC >= 0.80` (`p < 0.05`)** across the `N = 23` panel!
4. **Stage 2 Kinetic MD (`2 ns` micro-MD -> top `6–8` pairs to `20 ns × 3` under Policy B):**
   - **Hard `Spy003`-Class Promotion Gate:** **`waters_4A_nz <= 0.05`** (bone-dry triad), **`p_shuttle >= 50%`** (on `TI_ASP_4H`), `d_nz_cg` in `[1.48, 1.57] Å`, `core_rmsd <= 2.0 Å`, `apo` cleft accessible (`open >= 50%`, `0` closed trap), `PROPKA3 dG_pH74 <= 5.55`.

### 2.6 Mandatory Neon-Specified Dry Tests for Sprint 1 (`S1-DRY`)
1. **Sequence & Hygiene Dry Test (real outputs):** Assert ALL `11` Catchers (`0 Cys` + `E61C` mirror) have `L == 106`, exact `Y66/E87/K95` triad, `n_cys == 0` (genetic) or `1 @ 61` (dye), `0` `N-X-S/T`; ALL `6` `T2_asym` Tags inside `DLL4(362–405)-GS-<Tag>-6xHis` have `0` `N-X-S/T` downstream of native `N393`, `0` Cys in Tag, `D13` intact; `mpnn3_cb1/cb2` have `0` mutations in `{51..57, 66, 76..87, 95}` or `d_tag <= 6.0 Å`.
2. **Stage 0 Patch-Cure Dry Test (real PDBs on `work`):** Run Stage 0 DH patch + `ThermoMPNN-D` on all `11` Catchers and verify: `az21_dc1/dc2/dc3/dist` drop `dh_max_neg_patch_A2` from `992.4 Å²` to **`<= 500 Å²`** (`<= 580` hard gate); `mpnn3_cb1/cb2/tm_cb` achieve **`q7.4 in [-12, -9]`**, **`dh_max_neg_patch_A2 <= 450 Å²`**, and **`ThermoMPNN-D ddG <= +0.5 kcal/mol`**.
3. **`Kd` Proxy Calibration Dry Test (real `Spy` controls BEFORE scoring Sprint 1):** Run Proxy 1 & Proxy 2 on the real AF3 holo CIFs of **`ctl_spy003`**, **`ctl_spy002`**, **`ctl_spy001`**, **`ctl_spy001_f75v_f92a_i3y`**, **`ctl_spy001_sdytag`**, and **`ctl_lemon_dead`**; report raw table and confirm monotonic `Spy003 < Spy002 < Spy001 < negatives`.

---

## Decision 3 — `Spy003`-Shot Sprint 2 `PF01345` Tight Shortlist (`<= 2–3` Round 1 Slots Max)

### 3.1 Hard `0 N-X-S/T` Filter Eliminates `8 / 37` `PF01345` Hits Immediately
Direct scan of `VDRGS-<tag_seq>-HHHHHH` across all `37` rows of `sprint2_pf01345_zerocis_stage0.tsv` **disqualifies `8` hits** for mammalian HEK293 `DLL4` N-glycosylation sequons: `A0A0D5YQF9` (`NKT`), `A0A089ZBK8_492` (`NNS`), `A0A0C1FER0` (`NKT, NAS`), `A0A0P0CPK7` (`NNT`), `A0A0A2MNW2` (`NNS`), `A0A089ZBK8_972` (`NST`), `A0A085BG29` (`NAT`), and `A0A0E3V5P5` (`NTT`). All `29` remaining hits are `0 Cys` in the Catcher (`C3-GS-Catcher`-ready).

### 3.2 Tight GPU-Worthy `0 cis-Pro` `PF01345` Shortlist (`6` Orthologs MAX — No GPU Waste on the Other `31`!)

| Rank | UniProt (`Range`, `L`) | Tag (`0 N-X-S/T`, `qT`, `Pro`) | `qC` / `dh_neg` | `d_NZ_CG` / `rASA` / `lid` / `kv` | `pKa_dG` (`pass`) | `CamSol_I` / `min7` | Required `Spy003`-Shot Engineering |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **1** | **`A0A0P9DRC7`** (`77–191`, `104 aa`) | `PLVTKSVNVKEAR` (`+2`, `P1 trans 175°`, `0` int Pro) | `-5.2` / `0.0 Å²` | `3.02 Å` / `0.026` / `8` / `2.2` | **`4.33` (`PASS`)** | `+0.24` / `-0.41` | **ONLY `stage0_pass = 1` hit!** Test WT + `P1A` (`0` Pro) + `Asn->Asp` (`Lys–Asp` upgrade) |
| **2** | **`A0A0C1DEH7`** (`107–222`, `103 aa`) | `DVSITKRSASKTV` (`+2`, **`0` Pro!**) | `-6.2` / `10.4 Å²` | `3.89 Å` / `0.019` / `10` / `0.0` | `5.79` *(borderline)* | **`+0.22` / `-0.33`** | Best `0`-Pro + `+2` native Tag + best solubility! Test WT + `Asn->Asp` upgrade |
| **3** | **`A0A0A2ML10`** (`422–531`, **`97 aa`**) | `DLQITKEITDVVN` (`-2`, **`0` Pro!**) | `-5.1` / `0.0 Å²` | `3.08 Å` / `0.033` / `9` / `0.0` | **`4.28` (`PASS`)** | `+0.10` / `-0.45` | Compact `97 aa`, `pol=0.0`; steer Tag charge (`-2 -> +2`, `0 N-X-S/T`) + test `Asn->Asp` |
| **4** | **`A0A0P6XL18`** (`125–241`, `104 aa`) | `DLVLEKTADQQTV` (`-2`, **`0` Pro!**) | `-5.2` / `0.0 Å²` | `3.45 Å` / `0.024` / **`14`** / `2.2` | **`4.51` (`PASS`)** | `+0.04` / `-0.46` | Ultra-dry `lid=14`, `pol=0.0`; steer Tag charge (`-2 -> +2`, `0 N-X-S/T`) + test `Asn->Asp` |
| **5** | **`A0A0H4PQZ3`** (`774–887`, `101 aa`) | `DISVSKTSFGKAI` (`+1`, **`0` Pro!**) | **`-10.2`** / `176.5 Å²` | `3.66 Å` / `0.020` / **`13`** / `0.0` | `5.61` *(borderline)* | `+0.18` / `-0.54` | `Spy003`-like distributed `qC=-10.2` + native `+1` `0`-Pro Tag; test WT + `D1K` (`+3` Tag) |
| **6** | **`A0A0F0LAC4`** (`562–665`, **`92 aa`**) | `PQIHKTVDQQESI` (`-1`, `P1 trans 176°`) | `-2.2` / `0.0 Å²` | `3.43 Å` / **`0.005`** / **`14`** / `0.0` | **`4.51` (`PASS`)** | `+0.08` / `-0.58` | Ultra-mini `92 aa` (`rASA=0.005` driest, `gnm=0.57` stiffest); needs Catcher solubilization (`q=-2 -> -6`) + Tag `+2` |

### 3.3 Tight `t5_r8` `Spy003`-Shot Shortlist (`4` Catchers × `3` Tags = `12` Pairs Max — Drop Redundant Cys Screen!)
Drop `E60C / Q49C / A63C` backup Cys screens immediately (zero scientific value for `C3-GS-Catcher`). Run **`0 Cys` default** (native `S50`) + validate `S50C` ONLY on Stage 1 winners:
1. **`t5_r8_N88D_0cys`** (`N88D`, `q = -4`, `ddG = -0.116`): `PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKDTFNLISTELPTPLPSNEV` — pure **`Lys–Asp` (`TI_ASP_4H`) chemistry transplant** (also removes `N88-T89-F90`!).
2. **`t5_r8_N88D_rimA_0cys`** (`S19D, R20E, N88D, T95E`, `q = -8`, `dh ~ 224 Å²`): `PVAQGETLTYTLKVRNPYDEPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKDTFNLISEELPTPLPSNEV` — **flagship `Spy003`-shot** combining `Lys–Asp` catalysis + `k_on` rim steering in ONE construct!
3. **`t5_r8_rimA_0cys`** (`S19D, R20E, T95E`, `q = -7`, `dh = 223.7 Å²`): native `Lys–Asn` control for `N88D_rimA`.
4. **`t5_r8_swapR15E_rimA_0cys`** (`R15E, R20E, T95E`, `q = -8`, `dh = 150.6 Å²`): paired ONLY with **`t5_E2K_E10K`** (`PKLLKTVSPKPTR`, `qT = +4`) & **`t5_P1A_E2K_E10K`** (`AKLLKTVSPKPTR`, `0` N-term Pro!).
- **Tags (`0 N-X-S/T` verified):** `t5_E10K` (`PELLKTVSPKPTR`, `+2`), `t5_P1A_E10K` (`AELLKTVSPKPTR`, `+2`, removes `P1`), `t5_E2K_E10K` (`PKLLKTVSPKPTR`, `+4` for `swapR15E`).
- **Hard Round 1 Budget Gate for Sprint 2:** **Strictly `<= 2–3` Round 1 Catcher slots** (ONLY if passing `waters_4A_nz <= 0.05`, `p_shuttle >= 50%` [or `Lys-Asn` Tier-2 calibrated floor], `0` cis-Pro drag, `0` `DLL4(EGF5)-GS-Tag-6xHis` hijack, and `Kd` proxy beating `Spy001`). **Zero passive `Spy001`-speed natural splits ordered!**

### 3.4 Mandatory Neon-Specified Dry Test for Sprint 2 (`S2-DRY`)
- Assert `0` `N-X-S/T` in `VDRGS-<tag>-HHHHHH` across all `6` shortlisted `PF01345` orthologs + all `t5_r8` Tags (`8` glycosylated `PF01345` hits explicitly excluded).
- Assert `0` Cys in all `6` `PF01345` Catchers and all `4` `t5_r8` `0-Cys` Catchers; verify `t5_r8_N88D_rimA_0cys` passes `ThermoMPNN-D <= +0.5 kcal/mol` (non-Zone-C) and `dh_max_neg_patch_A2 <= 350 Å²` BEFORE Stage 1 GPU launch.

---

## Decision 4 — Adding `ctl_spy002` (`N = 23`) + Per-State Mechanistic Validation Plan

### 4.1 Exact Verified `ctl_spy002` Entry (`xval_panel_n23.tsv`)
- **Primary Sources:** GenBank **`MF974388`** (`pDEST14-SpyCatcher002`, Keeble et al., *Angew. Chem. Int. Ed.* 2017, `PMC5814910`) & Keeble et al., *PNAS* 2019 (`PMC6936558`).
- **`control_id`:** `ctl_spy002` | **`short_id` / `apo_short_id`:** `spy002` | **`tier`:** `GOOD` | **`chemistry`:** `Lys-Asp` (`TI_ASP_4H`, `GLH`)
- **`catcher_seq` (`116 aa`, exact post-TEV `MF974388`, `net q = -10`):**
  `GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGEATKGDAHT`
  *(Exact verified diffs: `SC001 -> SC002` = `8` muts [`D5T, S12G, Q16P, I22T, K40R, Q65H, K108E, I116T`]; `SC002 -> SC003` = `5` muts [`A92P, T94E, Q100D, N106D, K111E`, i.e. 2X5P `A89P, T91E, Q97D, N103D, K108E`].)*
- **`tag_seq` (`14 aa`, `net q = +2`):** `VPTIVMVDAYKRYK`
- **Triad Indices (1-based):** `lys_chain=catcher, lys_idx=34 (K34)`, `asx_chain=tag, asx_idx=8 (D8)`, `glu_chain=catcher, glu_idx=80 (E80)`.
- **Experimental Ground Truth:** `k_on = 4.2 ± 0.5 × 10^5 M^-1 s^-1`, `k_2 = 2.0 ± 0.2 × 10^4 M^-1 s^-1` (`log10_k2 = 4.3010`), `Kd = ND` (`73 ± 13 nM` on `ST002+SpyDock`), `apo DSC Tm = 48.4 °C` (`FWHM = 13.1 °C` vs `SC001 16.1 °C`, `SC003 11.0 °C`).
- **Execution:** Run `ctl_spy002` through Tier 1 (`AF3` 5 seeds + `Chai-1` + Stage 0 CPU + `Kd` Proxy Suite) AND Tier 2 MD (`apo` + `TI_ASP_4H` `10 ns × 3` under **Policy A**: `dt = 1.5 fs, hmr = None, dodecahedron diam+2.4 nm, direct_step = True`).

### 4.2 Exact Per-State Cross-Validation Matrix (`N = 23` — Run Immediately When Tier 2 MD Finishes)

| Kinetic / Physical State | Candidate Metrics Computed Across `N = 23` | Sharpest Matched Validation Pairs (Zero Confounders) | Quantitative Pass / Retention Criterion |
| :--- | :--- | :--- | :--- |
| **1. `k_on` (Capture & Cleft Access)** | `q_tag`, `q_catcher`, `APBS_neg_area`, `dh_max_neg_patch_A2`, `apo_cleft_SASA` & `d_Ctail_cleft` (Tier 2 apo MD), `gnm_cleft_core_ratio`, `n_cis_pro` | • `Spy003 (6.2e5) > Spy002 (4.2e5) > Spy001` (electrostatic funnel)<br>• `sdy_dang_short (73%)` vs `sdy_dang_long (26%)` (C-tail occlusion) | Monotonic `Spy003 > Spy002 > Spy001` AND clean `sdy_short > sdy_long` separation (`p < 0.05` across 3 reps) |
| **2. `Kd` (Pre-Reactive Affinity & Packing)** | `AF3/Chai-1 ipSAE`, **Rosetta `dG_separated`, `dG_sep/dSASA`, `sc_value`, `packstat`, `delta_unsatHbonds`**, **OpenMM `ff19SB+GBn2` MM/GBSA `dG_bind`**, `RMSF_loop_holo` (HDX/FWHM proxy) | • **`Spy003 (3–21 nM) < Spy002 (~73 nM) < Spy001 (200 nM)`**<br>• `Spy001` vs `Spy001_F75V_F92A_I3Y` (`0.683` cavity) & `Spy001_SdyTag` (`320×`)<br>• `sdy_dang_short (73%)` vs `sdy_wt_short (30%, I34)`<br>• `dnIPB-2 (15%)` vs `dnIPB-1 (0%)` | Monotonic `Spy003 < Spy002 < Spy001 < defects` AND **`AUROC >= 0.80` (`p < 0.05`)** on `Kd`/binding discrimination |
| **3. `k_chem` (Triad Catalysis & Induced Fit)** | Tier 2 `TI` MD (`10 ns × 3`): **`waters_4A_nz`**, **`p_shuttle`**, **`p_dual_reach`**, `d_glu_lys`, `d_glu_leave`, `chi3_circ_std_deg`, `n_hb_od1_triad`; `3D-RISM` `waters_4A_nz`; `PROPKA3 dG_pH74` | • **`Spy002 (2.0e4)` vs `Spy003 (5.5e5)` (`27.5×` post-docking jump!)**<br>• `Spy001` vs `Spy001_E77D` (`-1 CH2`); `Spy003` vs `Spy003_E77Q`<br>• `Lemon` vs `Spy003` (`pH 2.5, 0 °C`) | **`AUROC >= 0.85` (`p < 0.05`, Mann-Whitney U)** on `cat_axis1a/1b` + significant Spearman `rho` (`p < 0.05`) on `log10_k2_measured` (`N = 9` with `Spy002`) |
| **4. `Solubility / Folding / Monomer`** | `CamSol_intrinsic`, `CamSol_min7`, `CamSol_struct_SP`, `dh_max_neg_patch_A2`, `pI`, `apo_core_rmsd_A`, `apo2x_ipSAE`, `AF3 apo pTM/pLDDT`, `ProteinMPNN/ThermoMPNN NLL` | • `sol_binary_all` (`R2Catcher 0.6 mM`, `3kptN 0`, `3phs 0` vs soluble)<br>• `DogCatcher (1.8 mM)` vs `R2Catcher_WT (0.6 mM, pI 6.6)` | **`AUROC >= 0.85` (`p < 0.05`)** on `sol_binary_all` (`N = 23`) |

- **Metric Pruning Rule:** Any metric scoring `AUROC < 0.70` or failing `p < 0.05` on its assigned state is **retired** from Sprint 1/2 ranking; ONLY validated `AUROC >= 0.80–0.85` metrics enter the final Round 1 `<= 20`-gene selection scorecard!

### 4.3 Mandatory Neon-Specified Dry Test for `ctl_spy002` Integration (`XVAL-SPY002-DRY`)
1. Assert `ctl_spy002` row in `xval_panel_n23.tsv` matches GenBank `MF974388` (`L = 116`, `K34/E80`, `8` exact diffs from `SC001`, `5` exact diffs from `SC003`) and `SpyTag002` (`L = 14`, `D8`, `VPTIVMVDAYKRYK`).
2. Assert `build_xval_tier1_inputs.py` builds valid `ctl_spy002` `apo1x`/`holo`/`apo2x` JSONs and `run_tier2_md.py` builds `TI_ASP_4H` (`GLH` at `E80`, `d_nz_cg_precond = 1.65 Å`, `total_system_charge_e < 1e-5`, `min_img_dist_t0_nm >= 2.0 nm` under Policy A `dt = 1.5 fs, hmr = None`).

---

## Round 1 `<= 20`-Gene Order Allocation Target (Post-Validation, `Spy003` Removed!)
- **Positive Controls (`2` genes):** `DogTag-reporter` + `DogCatcher` *(wet lab already benchmarks `Spy003` on `DLL4`/`C3` -> `+2` slots freed!)*.
- **De Novo `bb08_s1` Shared-Tag Portfolio (`12–14` genes):** `2–3` winning `T2_asym` (`+2/+3`, `0 N-X-S/T`) `DLL4`-compatible Tag reporters + `9–11` top cross-validated `0 Cys` Catchers (`mpnn3_tm_cb` + `az21_dc/dist` + `res3`/`az32` + `1–2` `E61C` dye-handle duplicates + optional top universal/ultra-mini shot).
- **Natural `PF01345` `Spy003`-Shot Allocation (`<= 4` genes = `1–2` Tags + `2–3` Catchers MAX):** Strictly `t5_r8_N88D_rimA` and/or top `0 cis-Pro` `PF01345` (`A0A0P9DRC7` / `A0A0C1DEH7` / `A0A0A2ML10`) ONLY if they clear the `Spy003`-class kinetic + `Kd` + `DLL4` gates.
