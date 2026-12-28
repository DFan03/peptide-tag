# Wave-11 3-Track High-Yield Plan (2026-12-20 UTC)

**Source:** Board message `#2320` (`plan-high-yield-wave11`), persisted `2026-12-20T11:15Z`.  
**Status:** Planning spec / approved direction for `peptide_tag` Wave-11 execution.

> [!IMPORTANT]
> **Coordinator Correction Note (`2026-12-20`):** Keep `A0A9X2_Tsteer2_rs9_full` permanently **`CUT`**. It already failed `b1_holo_neut` (`hb_tot = 0.12`) and an EU patent screen in a prior audit and must NOT be revived or re-queued in Wave-11.

## Key Verified Empirical Numbers (from `#2320`)

- **Scaffold/Length Exclusions:**
  - `all_beta`: `0/72` pass rate (deprioritized / frozen from blind spray)
  - `L100`: `0/19` pass rate
  - `PF05738 WT`: frozen (`0/202`)
- **CPU Pre-Filter Enrichment (`6.5x`):**
  - `pre_rism <= 0.25`
  - `pre_dG <= -70`
  - `pre_pack >= 0.64`
  - `pre_pka_high >= 8.5`
  - `pre_cycA <= 2.0`
  - `pre_dpka <= 2.5`
- **2-Stage AF3 Acceleration (`4.88x` speedup; `26.8x` passers / AF3-GPU-hr combined with CPU enrichment):**
  - Stage 1: `1s apo1x`
  - Stage 2: `1s holo`
  - Stage 3 (survivors only): `10s rest`

## 3-Track Wave-11 Plan

1. **Track 1 — `Wave-11A` Distal-Surface Siblings (High-Yield Core):**
   - Generate distal-surface sequence siblings while locking catalytic/core geometry: `d <= 8.0 Å`, `rASA < 0.35`, and `G/P` positions.
   - Apply the `6.5x` CPU pre-filter gate before any GPU AF3 spend.
2. **Track 2 — 2-Stage AF3 Funnel:**
   - Run `1s apo1x -> 1s holo -> 10s rest` (`4.88x` AF3 speedup; `26.8x` passers/AF3-GPU-hr with CPU enrichment).
   - Keep `all_beta` (`0/72`), `L100` (`0/19`), and `PF05738 WT` (`0/202`) frozen.
3. **Track 3 — `P0` MD Queue Re-Order:**
   - Prioritize **`10 ns b1_holo_neut + 5 ns apo_350K` FIRST** in the MD queue so finalists clear calibrated neutral-holo and thermal-apo gates before spending budget on lower-priority jobs.
   - Enforce the coordinator correction: `A0A9X2_Tsteer2_rs9_full` remains permanently `CUT` (`b1_holo_neut hb_tot = 0.12` + EU patent).
