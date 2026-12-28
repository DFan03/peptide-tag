# X-Val Reliable Subset Accuracy & Boundary Shift Analysis (2026-12-20)

- **Source:** `work:<DATA_ROOT>/peptide_tag/runs/locked13_audit_2026-12-18/xval_4axis_master.json` (`23` published controls: `6` Fast Pos, `7` Int/Slow, `10` Neg; plus `2` internal physics failures kept separate)
- **Tier Mapping (`docs/xval_reliability_tier_classification_2026-12-20.md`):**
  - **Tier A (Commercial / Gold Multi-Lab, n=4):** `ctl_spy003`, `ctl_spy002`, `ctl_spy001` (Fast, n=3) + `ctl_snoop` (Int, n=1)
  - **Tier B (Independently Multi-Lab Replicated, n=3):** `ctl_dog` (Fast, n=1) + `ctl_sdy_dang_short`, `ctl_sdy_dang_long` (Slow/Int `<1e2`, n=2)
  - **Tier C (Single-Lab Only — removed in reliable sensitivity test, n=6):** `ctl_lemon`, `ctl_spy001_dN1dC2`, `ctl_snoopjr_snoopc`, `ctl_dog_r2c`, `ctl_sdy_wt_short`, `ctl_spy001_sdytag`
  - **Published Negatives (n=10):** all 10 negative controls in `xval_4axis_master.json` (only `ctl_r2` passes P3 MD `2/3` as a slow hairpin)
  - **Internal Physics Failures (separate, n=2):** `w9v2_L106_41_v2_8` (`TI 0/3` triad flood + `hyd_patch_350`), `A0A9X2_Tsteer2_rs8_noF56` (`apo 310K` blowout `hyd_sasa=23.121`, `hyd_patch=1015.4`, `packstat=0.6537`). Both are rejected by composite gates.

---

## 1. Composite Multi-Pillar Gate Performance Across Subsets

| Gate Stack | Full N=23 All13 (13v10) | Full N=23 Fast6 (6v10) | Tier A+B All7 (7v10) | Tier A+B Fast4 (4v10) | Tier A All4 (4v10) | Tier A Spy3 (3v10) |
|---|---:|---:|---:|---:|---:|---:|
| **P3 MD only (`ti_n_reps >= 2/3`)** | Sens 0.69 / Spec 0.90 / BA 0.80 | **1.00 / 0.90 / 0.95** | 0.71 / 0.90 / 0.81 | **1.00 / 0.90 / 0.95** | **1.00 / 0.90 / 0.95** | **1.00 / 0.90 / 0.95** |
| **P3 CPU + P3 MD (`k_chem`)** | 0.69 / 0.90 / 0.80 | **1.00 / 0.90 / 0.95** | 0.71 / 0.90 / 0.81 | **1.00 / 0.90 / 0.95** | **1.00 / 0.90 / 0.95** | **1.00 / 0.90 / 0.95** |
| **P2 + P3 CPU + P3 MD** | 0.62 / 0.90 / 0.76 | **1.00 / 0.90 / 0.95** | 0.71 / 0.90 / 0.81 | **1.00 / 0.90 / 0.95** | **1.00 / 0.90 / 0.95** | **1.00 / 0.90 / 0.95** |
| **P0 + P2 + P3 CPU + P3 MD** | 0.46 / 0.90 / 0.68 | 0.67 / 0.90 / 0.78 | 0.57 / 0.90 / 0.74 | 0.75 / 0.90 / 0.82 | 0.75 / 0.90 / 0.82 | 0.67 / 0.90 / 0.78 |
| **Full P0 + P1(`qC×qT`, `cisP`) + P2 + P3** | 0.38 / 0.90 / 0.64 | 0.50 / 0.90 / 0.70 | 0.43 / 0.90 / 0.66 | 0.50 / 0.90 / 0.70 | 0.75 / 0.90 / 0.82 | 0.67 / 0.90 / 0.78 |

- **Sole FP across all composite stacks:** `ctl_r2` (slow hairpin `SLOW/STALLED <1e2`, `ti_n_reps_pass=2/3`, `d_leave=3.670 Å` vs `<=3.70 Å` KN cutoff).
- **Why `P0`/`P1` drop Fast4 sensitivity:** `ctl_spy001` fails `apo2x` (`0.4944 / 0.67`), and `ctl_dog` fails `qC×qT < 0` (`+2.55`). Both `ctl_sdy_dang_short` and `ctl_sdy_dang_long` fail across nearly all pillars (`TI 0/3`, `wat4 0.87/0.75`, `d_leave 4.482/4.394 Å`, `dPKa 3.889/4.019`, `dG_sep -51.27/-40.39`, `sc_value 0.722/0.711`, `holo_ipSAE 0.523/0.265`, `qC×qT +15.77/+17.97`).

---

## 2. Per-Metric Accuracy & AUROC (Key Active Gates)

| Pillar | Metric (v2.1 Cutoff) | N23 All13 (BA / AUC) | N23 Fast6 (BA / AUC) | A+B All7 (BA / AUC) | A+B Fast4 (BA / AUC) | Tier A All4 (BA / AUC) | Tier A Spy3 (BA / AUC) |
|---|---|---:|---:|---:|---:|---:|---:|
| P0 | `DH150mM` (`<=600 Å²`) | 0.50 / 0.481 | 0.50 / 0.350 | 0.50 / 0.471 | 0.50 / 0.412 | 0.50 / 0.412 | 0.50 / 0.267 |
| P0 | `apo2x_ipsae` (`<0.30`) | 0.40 / 0.458 | 0.38 / 0.383 | 0.41 / 0.414 | 0.42 / 0.388 | 0.42 / 0.588 | 0.38 / 0.467 |
| P0 | `apo2x_iptm` (`<0.58`) | 0.40 / 0.446 | 0.38 / 0.383 | 0.41 / 0.400 | 0.42 / 0.425 | 0.42 / 0.600 | 0.38 / 0.500 |
| P0 | `CamSol_min7` (`>=-0.50` soft) | 0.43 / 0.358 | 0.62 / 0.608 | 0.41 / 0.357 | 0.57 / 0.562 | 0.57 / 0.500 | 0.70 / 0.650 |
| P0 | `apo310_core_rmsd` (`<=3.0 Å`) | 0.57 / 0.546 | 0.65 / 0.600 | 0.57 / 0.492 | 0.65 / 0.550 | 0.65 / 0.567 | 0.65 / 0.450 |
| P0 | `dyn_hyd_sasa_350` (`<=23.0`) | 0.45 / 0.458 | 0.57 / 0.686 | 0.40 / 0.393 | 0.57 / 0.643 | 0.57 / 0.571 | 0.57 / 0.786 |
| P0 | `dyn_max_patch_350` (`<=800`) | 0.52 / 0.411 | 0.64 / 0.571 | 0.48 / 0.393 | 0.64 / 0.595 | 0.64 / 0.571 | 0.64 / 0.714 |
| P1 | `qC_x_qT` (`<0.0`) | 0.41 / 0.304 | 0.52 / 0.533 | 0.39 / 0.343 | 0.47 / 0.550 | 0.60 / 0.600 | 0.60 / 0.733 |
| P1 | `apo1x_ptm_mean` (`>=0.65`) | 0.57 / 0.623 | 0.57 / 0.571 | 0.57 / 0.571 | 0.57 / 0.500 | 0.57 / 0.500 | 0.57 / 0.381 |
| P2 | `holo_ipSAE_mean` (`>=0.60`) | 0.52 / 0.608 | 0.60 / 0.600 | 0.46 / 0.471 | 0.60 / 0.500 | 0.60 / 0.525 | 0.60 / 0.400 |
| P2 | `ros_leg_dG_sep` (`<=-65.0`) | 0.65 / 0.638 | **0.80 / 0.767** | 0.66 / 0.614 | **0.80 / 0.775** | **0.80 / 0.875** | **0.80 / 0.833** |
| P2 | `ros_leg_packstat` (`>=0.675`) | 0.72 / 0.800 | **0.80 / 0.833** | 0.73 / 0.729 | **0.80 / 0.750** | **0.80 / 0.850** | **0.80 / 0.800** |
| P2 | `ros_leg_sc_value` (`>=0.755`) | 0.55 / 0.600 | 0.70 / **0.867** | 0.56 / 0.543 | 0.70 / **0.800** | 0.70 / 0.725 | 0.70 / **0.833** |
| P2 | `ros_leg_dens` (`<=-3.0`) | 0.56 / 0.615 | 0.60 / 0.700 | 0.53 / 0.571 | 0.60 / 0.650 | 0.60 / 0.750 | 0.60 / 0.667 |
| P3a | `pKa_Acid` (`>=6.5`) | **0.91 / 0.906** | **0.94 / 0.926** | **0.87 / 0.889** | **0.94 / 0.917** | **0.94 / 0.917** | **0.94 / 0.926** |
| P3a | `dPKa` (`<=3.5 KD / <=2.5 KN`) | **0.83 / 0.812** | **0.94 / 0.852** | **0.80 / 0.794** | **0.94 / 0.833** | **0.94 / 0.833** | **0.94 / 0.815** |
| P3a | `rism_leg_ion` (`<=0.65`) | 0.65 / 0.785 | 0.65 / **0.833** | 0.65 / 0.743 | 0.65 / **0.800** | 0.65 / **0.800** | 0.65 / 0.767 |
| P3b | `ti_n_reps_pass` (`>=2/3`) | **0.80 / 0.819** | **0.95 / 0.992** | **0.81 / 0.836** | **0.95 / 0.988** | **0.95 / 0.988** | **0.95 / 0.983** |
| P3b | `ti_wat4_med` (`<=0.20 / <=0.15`) | 0.70 / 0.773 | **0.85 / 0.850** | 0.71 / 0.779 | **0.85 / 0.850** | **0.85 / 0.850** | **0.85 / 0.850** |
| P3b | `ti_d_leave_med` (`<=3.25 / <=3.70`) | 0.47 / 0.567 | 0.62 / **0.833** | 0.48 / 0.518 | 0.62 / 0.750 | 0.62 / 0.750 | 0.62 / **0.875** |
| P3b | `ti_hb_tot_med` (`>=0.50` KD) | 0.45 / 0.450 | 0.60 / 0.700 | 0.46 / 0.436 | 0.60 / 0.650 | 0.60 / 0.650 | 0.60 / **0.817** |

Partial-coverage metrics (consistent with above): `aimnet2_v21_chkA` (`1.00 / 1.000`, n=4/1), `b1_holo_wat4` (`1.00 / 1.000`, n=2/1), `intA` (`AUC 1.000` on Fast4/Spy3, n=3/3), `cycA` (`AUC 0.944` on Fast4/Spy3, n=3/3), `scr_v2_0msa_mean` (n=2–4/2), `exit_cone_deg` (n=1–3/0), `n_cis_pro` (all 0). Note: `A3D_noncleft` had 0 failures (all `<=0.298`).

---

## 3. Boundary Shift Analysis: Did Any Tier C Paper Stretch v2.1 Cutoffs?

**Verdict: NO locked v2.1 cutoff was stretched by any Tier C single-lab paper.** Removing all 6 Tier C controls makes every active boundary either **identical** or **tighter/cleaner**:

| Metric (Cutoff) | Tier A+B Fast4 `[min, max]` | Tier A+B All7 `[min, max]` | Tier C (n=6) `[min, max]` | Neg10 `[min, max]` | Boundary Anchor |
|---|---|---|---|---|---|
| `apo2x_ipsae` (`<0.30`) | `[0.032, 0.494]` | `[0.000, 0.541]` | `[0.000, 0.695]` | `[0.000, 0.579]` | Not stretched (`ctl_spy001`=0.494 fails; `dN1dC2`=0.695 worse) |
| `dG_sep` (`<=-65.0`) | `[-76.985, -65.362]` | `[-90.671, -40.392]` | `[-89.074, -53.294]` | `[-77.837, -40.300]` | **Tier B `ctl_dog` = -65.362** (`dog_r2c`=-61.167 rejected) |
| `packstat` (`>=0.675`) | `[0.677, 0.696]` | `[0.659, 0.721]` | `[0.655, 0.727]` | `[0.594, 0.700]` | **Tier B `ctl_dog` = 0.677** (`spy001`=0.679) |
| `sc_value` (`>=0.755`) | `[0.770, 0.783]` | `[0.711, 0.783]` | `[0.738, 0.795]` | `[0.703, 0.783]` | **Tier A `ctl_snoop` = 0.758** (clean margin over Fast4 `>=0.770`) |
| `holo_ipSAE` (`>=0.60`) | `[0.665, 0.794]` | `[0.265, 0.816]` | `[0.711, 0.885]` | `[0.055, 0.879]` | Clean margin (`spy002`=0.665; `sdy_dang` fail) |
| `pKa_Acid` (`>=6.5`) | `[6.852, 7.806]` | `[6.238, 7.806]` | `[7.082, 7.649]` | `[4.683, 7.257]` | Clean margin (`ctl_dog`=6.852, `spy003`=6.962) |
| `dPKa` (`<=3.5 KD / <=2.5 KN`) | `[0.538, 3.037]` | `[0.413, 4.019]` | `[0.099, 3.935]` | `[-0.085, 5.558]` | **Tier A `ctl_spy003` = 3.037** (`snoop`=0.413, `dog`=0.538) |
| `ti_wat4` (`<=0.20 / <=0.15`) | `[0.000, 0.000]` | `[0.000, 0.870]` | `[0.000, 0.920]` | `[0.000, 5.340]` | **Bone-dry 0.000** across ALL Tier A+B Fast4 + `snoop` |
| `ti_d_leave` (`<=3.25 / <=3.70`) | `[2.966, 3.611]` | `[2.966, 4.482]` | `[3.018, 5.666]` | `[3.128, 13.237]` | **Tier A `ctl_spy003` = 3.173** (KD); **Tier B `ctl_dog` = 3.611** (KN) |
| `ti_n_reps_pass` (`>=2/3`) | `[2, 3]` | `[0, 3]` | `[0, 3]` | `[0, 2]` | **Tier A `ctl_spy003` = 2/3**; `spy001/002/dog/snoop` = 3/3 |

### Key Control Placements (`ctl_dog` & `ctl_sdy_dang_*` vs `Spy001–003` & `Snoop`)
- **`ctl_dog` (Tier B, hairpin `Lys-Asn`):** Sits at the tight edge of `dG_sep` (`-65.362`), `packstat` (`0.677`), and `ti_d_leave` (`3.611 Å`), has bone-dry `wat4=0.000`, `ti_n_reps=3/3`, `pKa_Acid=6.852`, `dPKa=0.538`, and is the sole Fast4 positive with `qC×qT=+2.55`.
- **`ctl_snoop` (Tier A, linear `Lys-Asn`):** Passes P0, P1, P2, P3a, P3b cleanly (`dG_sep=-90.671`, `packstat=0.721`, `sc=0.758`, `wat4=0.000`, `d_leave=3.542 Å`, `3/3` reps, `dPKa=0.413`, `qC×qT=-0.11`).
- **`ctl_sdy_dang_short` / `ctl_sdy_dang_long` (Tier B slow `<1e2`, `Lys-Asp`):** Both fail decisively (`TI 0/3`, `wat4=0.87/0.75`, `d_leave=4.482/4.394 Å`, `dPKa=3.889/4.019`, `dG_sep=-51.27/-40.39`, `sc=0.722/0.711`, `holo_ipSAE=0.523/0.265`, `qC×qT=+15.77/+17.97`), separating cleanly from every competent Tier A+B system.
