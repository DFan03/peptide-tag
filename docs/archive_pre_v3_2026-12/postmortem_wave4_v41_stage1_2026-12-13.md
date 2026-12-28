# Forensic Post-Mortem: Wave-4 (`v4.1`) Stage-1 AF3 Failure (`0/20` Passes)

**Date:** 2026-12-13  
**Author:** Scientist (`gemini-4-neon-high`, `sci-r9-wave4-diag`)  
**Scope:** Root-cause audit of Wave-4 `v4.1` Stage-1 AF3 (`0/20` passes, `max_ipSAE <= 0.2548`), Arm-2 ColabDesign 2-traj gate (`0/2` passes), Stage-2 `loop_gfp`/`loop_halo` cross-check, mandatory `W11-48` 4-point RFD4-Proteina audit, direct comparison with Wave-2B (`bb06` / `bb04`), and Wave-4B fix + dry-test gate specification.  
**Evidence Inspected:**
- [summary_wave4_stage1_af3.tsv](file://<HOME>/protein-design/peptide_tag/results/wave4_v40/summary_wave4_stage1_af3.tsv) (`220` rows), [wave4_stage1_cleft_qc.json](file://<HOME>/protein-design/peptide_tag/results/wave4_v40/wave4_stage1_cleft_qc.json), [arm1_top20.json](file://<HOME>/protein-design/peptide_tag/results/wave4_v40/arm1_top20.json), [arm2_gate_2traj_result.json](file://<HOME>/protein-design/peptide_tag/results/wave4_v40/arm2_gate_2traj_result.json), [wave4_manifest.json](file://<HOME>/protein-design/peptide_tag/results/wave4_v40/wave4_manifest.json), [wave4_stage2_survivors.json](file://<HOME>/protein-design/peptide_tag/results/wave4_v40/wave4_stage2_survivors.json)
- [build_wave4_sfgfp_targets.py](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/build_wave4_sfgfp_targets.py), [arm1_rfd4_insitu.py](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/arm1_rfd4_insitu.py), [install_triad_on_binder.py](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/install_triad_on_binder.py), [arm2_colabdesign_insitu.py](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/arm2_colabdesign_insitu.py), [run_wave4_funnel.py](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/run_wave4_funnel.py)
- Remote `work` artifacts (read-only inspection, 0 GPU compute): `<DATA_ROOT>/peptide_tag/wave4_v40/{targets/sfgfp_T1..T4.pdb, arm1_rfd4/arm1_backbones_scored.json, arm1_rfd4/rfd4/*_generated.cif, af3_stage1/preds/, af3_stage2/preds/, arm2_colabdesign/}`, `<DATA_ROOT>/peptide_tag/wave2B_v31/summary_wave2B_stage{1,2}_af3.tsv`, and official RFD4-Proteina repo `<DATA_ROOT>/pd/tools/rfd4_proteina/docs/{how-to/binder-in-10-lines.md, how-to/run-the-model.md, concepts/conditioning.md, how-to/input_prep/examples/condition_spec_ppi.yaml}`.

---

## Executive Verdict

**Pre-triad binders ALREADY FAILED (`0/4`, `max_ipSAE = 0.013–0.269`) — `install_triad_on_binder.py` did NOT kill working binders.**  
Moreover, **pinning the Tag in `sfGFP Loop A` (Stage-2 `loop_gfp`) DID NOT rescue the #1 Stage-1 candidate** (`rfd4_T3_L102_cath__bb04_t1__s01`: Stage-1 `ipSAE = 0.2548, ipTM = 0.640` -> Stage-2 `loop_gfp` **`ipSAE_tag = 0.0189, ipTM = 0.340`**; all 4 completed Stage-2 `loop_gfp`/`loop_halo` runs scored `0.0000–0.0189`).

The failure is caused by **five verified, compounding defects** — led by a **corrupted non-β target hairpin** and **three `W11-48` RFD4-Proteina misconfigurations**:

1. **Primary Root Cause #1 (FATAL TARGET DEFECT): `sfgfp_T1..T4.pdb` are NOT β-hairpins — they are synthetic non-H-bonded coils!**  
   `_build_canonical_uhairpin()` optimized only `d_CA(k, n-1-k)` with zero cross-strand `N-H···O` H-bond or β-twist terms. Measured DSSP & H-bonds on `sfgfp_T1..T4.pdb`:
   - `T1` (16 aa): `ss = CCCCCCCCCCCCCCCC` (**`0/16` β-sheet, `1` intra-hairpin H-bond**)
   - `T2` (16 aa): `ss = CCCCCCCCCCCCCCCC` (**`0/16` β-sheet, `1` intra-hairpin H-bond**)
   - `T3` (18 aa): `ss = CCCCCCCECCECCCCCCC` (**`2/18` β-sheet, `3` intra-hairpin H-bonds**)
   - `T4` (18 aa): `ss = CCCCCCCECCECCCCCCC` (**`2/18` β-sheet, `3` intra-hairpin H-bonds**)  
   We froze these unphysical coils into RFD4 (`C_CRDGRP`) and ColabDesign. In AF3, the free Tag unfolds into a **`35–56 Å` extended linear rod** (`RMSD(T) = 9.9–16.7 Å`) in **8/10** post-triad designs (and `bb06__pretriad`), while in sfGFP-pinned Stage-2 `loop_gfp`, `bb04`'s Tag (`pLDDT = 38.7–42.2`) deviates **`2.67–3.90 Å`** from the synthetic `T3` coil and fails to bind (`ipSAE_tag = 0.0189`).
2. **Primary Root Cause #2 (`W11-48` RFD4 Misconfiguration #1 — Off-Distribution `C_HOT`):** Official `conditioning.md` explicitly warns that `C_HOT` was trained on a sparse `geometric(p=0.2)` count (mean `~5` sidechain atoms) and that *"marking every exposed atom as a hotspot instead of a sparse interface patch moves you off the distribution."* `arm1_rfd4_insitu.py` marked **`20` `[CA,CB]` atoms across ALL 10 consecutive apical residues on BOTH faces (`4×` training mean)**, degrading Catcher foldability (`ge14 = 26–38` vs Wave-2B's `41–52`; `badCN = 1–2` chain breaks in `bb03` & `bb02`; `7/10` post-triad Catchers had `apo pTM <= 0.75`).
3. **Primary Root Cause #3 (`W11-48` RFD4 Misconfiguration #2 — Wrong `recycle_strategy`):** Used `medium/midpeak` (150 passes, enzyme/SM preset) instead of official PPI binder preset **`medium/front_loaded`** (180 passes, front-loaded `[[5,6],[10,5],...]`).
4. **Primary Root Cause #4 (Discarded RFD4 Co-Designed Sequence + Over-Acidified MPNN + Stripped Tag Hydrophobics):** `arm1_rfd4_insitu.py` falsely assumed RFD4 outputs *"poly-Gly"* backbones. In reality, RFD4-Proteina outputs full-atom co-designed sequences (`728–802` heavy atoms, 15–18 AA types). Replacing 36–53% of RFD4's co-designed sequence with SolubleMPNN (`D/E +0.45, K/R -0.35`) drove Catcher `DE` to `25–29%` (`pI = 3.81–4.21`) and `joint_tag_codesign` stripped Tag hydrophobic anchors (`n_hyd` down to `3`, `GRAVY` to `-1.16`).
5. **Primary Root Cause #5 (Pipeline Bugs Halving Effective Budget & Dropping Core Packing):**
   - **Bug A (50% duplicate waste):** Stage-2 SolubleMPNN in `install_triad_on_binder.py` did not deduplicate `(c_seq, t_seq)` across `packed_X_1.pdb` / `packed_X_2.pdb` sidechain packs -> **all 20 Wave-4 designs are only 10 unique sequences (`s01 == s02`)**.
   - **Bug B (Zero backbone core/chain-break QC):** Unlike Wave-2B (`bad_cn == 0`, `ge14 >= 20`, `Rg <= 13.8`), Wave-4 accepted chain breaks (`bb03` `badCN=1`, `bb02` `badCN=2`), high `Rg` (`14.39 Å`), and one-strand-only H-bond contacts (`bb04`: `hb(S1=8,S2=0)`, `bb02`: `hb(S1=0,S2=6)`).

---

## 1. Pre-Triad vs. Post-Triad Side-by-Side Audit (`summary_wave4_stage1_af3.tsv`)

### 1A. All 4 Pre-Triad Parents (SolubleMPNN on RFD4 Backbones, Fixed `T1..T4` Template Tag)

| Pre-Triad Parent | `max_ipSAE` | `med_ipSAE` | `max_ipTM` | `max_pTM` | `pLDDT (C / T)` | `RMSD (C / T / Tdock) Å` | `d_NC (ref->pred) Å` | `BSA_design (hyd%)` | `bb_hbs` |
| --- | ---: | ---: | ---: | ---: | :---: | :---: | :---: | :---: | ---: |
| `rfd4_T1_L102__bb05__pretriad` | **0.0130** | 0.0125 | 0.240 | 0.290 | 48.5 / 47.6 | 16.05 / 1.72 / 25.05 | 5.2 -> 8.9 | 1930 (45.8%) | 9 |
| `rfd4_T1_L94__bb06__pretriad` | **0.2694** | 0.0258 | 0.550 | 0.790 | 93.2 / 80.8 | 3.50 / **14.13** / 20.78 | 5.2 -> **48.6** | 1765 (49.8%) | 8 |
| `rfd4_T3_L102__bb03__pretriad` | **0.0167** | 0.0163 | 0.350 | 0.580 | 70.7 / 53.6 | 5.58 / 2.16 / 8.09 | 5.6 -> 4.5 | 2383 (54.4%) | 14 |
| `rfd4_T3_L102_cath__bb02__pretriad` | **0.1971** | 0.1583 | 0.560 | 0.670 | 82.8 / 74.7 | 4.63 / 4.06 / 18.58 | 5.8 -> 7.8 | 2000 (54.7%) | 9 |

*Finding:* **3/4 pre-triad Catchers did not even fold accurately (`RMSD(C) = 4.63–16.05 Å`, `pTM = 0.29–0.67`)**, and the single folded pre-triad Catcher (`bb06`, `pTM = 0.79`) had its free `T1_v2` Tag unfold from `d_NC = 5.2 Å` to **`48.6 Å` (`RMSD(T) = 14.13 Å`)**.

### 1B. All 10 Unique Post-Triad Designs (`s01 == s02` Identical Duplicate Pairs!)

| Design (`s01`; `s02` identical) | `pre_ipSAE` | `post_ipSAE` (`Δ`) | `ipTM` | `apo_pTM` / `pLDDT` | `RMSD (C / T / Tdock) Å` | `d_NC (ref->pred) Å` | `min_dKA Å` | `tag_BSA` / `bb_hbs` | `cleft_rmsd` (`ok`) | Stage-2 `loop_gfp` `ipSAE_tag` |
| --- | ---: | :---: | ---: | :---: | :---: | :---: | ---: | :---: | :---: | :---: |
| `rfd4_T3_L102__bb03_t1` | 0.0167 | **0.0202** (`+0.004`) | 0.270 | 0.59 / 62.5 | 6.09 / 10.98 / 22.67 | 5.8 -> **40.0** | 9.4 | 2399 / 16 | 0.20 (0) | **0.0000** (`ipTM=0.27`) |
| `rfd4_T1_L94__bb06_t1` | 0.2694 | **0.2481** (`-0.021`) | 0.540 | 0.73 / 83.1 | 2.40 / 14.30 / 25.95 | 5.2 -> **46.7** | 20.9 | 1767 / 8 | 0.54 (1) | *(dropped by S2 rank)* |
| `rfd4_T2_L94_cath__bb03_t1` | — | **0.0499** | 0.400 | 0.59 / 70.1 | 3.76 / 12.54 / 19.53 | 5.5 -> **44.7** | 23.0 | 1463 / 8 | 1.11 (1) | *(pending)* |
| `rfd4_T3_L94_cath__bb10_t1` | — | **0.0500** | 0.470 | 0.73 / 83.9 | 1.82 / 13.48 / 19.36 | 5.1 -> **44.7** | 14.0 | 1742 / 8 | 1.20 (1) | *(pending)* |
| `rfd4_T4_L94_cath__bb06_t1` | — | **0.0836** | 0.390 | 0.60 / 70.0 | 3.77 / 16.68 / 20.94 | 5.3 -> **55.9** | 10.7 | 1618 / 6 | 0.77 (0) | *(pending)* |
| `rfd4_T2_L94__bb08_t1` | — | **0.0151** | 0.300 | 0.80 / 87.2 | 3.47 / 9.94 / 14.40 | 5.4 -> **35.1** | 3.4 | 1949 / 11 | 0.69 (0) | **0.0000** (`ipTM=0.23`) |
| `rfd4_T3_L102_cath__bb04_t1` | — | **0.2548** | **0.640** | 0.75 / 84.8 | **0.78** / 14.41 / 23.20 | 6.1 -> **52.2** | **4.0** | 1831 / 10 | 2.52 (0) | **0.0189** (`ipTM=0.34`) |
| `rfd4_T2_L102_cath__bb02_t1` | — | **0.0130** | 0.290 | 0.69 / 78.6 | 2.76 / 5.96 / 15.89 | 5.6 -> **17.7** | 14.7 | 1889 / 8 | 2.29 (0) | **0.0000** (`ipTM=0.16`) |
| `rfd4_T4_L102__bb05_t1` | — | **0.2344** | 0.620 | **0.80** / 85.6 | 2.50 / 15.86 / 35.99 | 5.6 -> **54.1** | 9.8 | 1625 / 6 | 0.65 (1) | *(pending)* |
| `rfd4_T3_L94_cath__bb08_t1` | — | **0.2146** | **0.630** | 0.68 / 73.1 | 1.75 / **2.15** / 7.81 | 6.1 -> **4.9** | 13.1 | 2020 / 9 | 0.60 (0) | *(pending)* |

*Key Diagnostic Observations:*
- **Triad installation was NOT the killer:** On `bb06`, `ΔipSAE = -0.021` (`0.269 -> 0.248`); on `bb03`, `ΔipSAE = +0.004` (`0.017 -> 0.020`).
- **8/10 designs unfolded the free Tag (`d_NC = 35.1–55.9 Å`):** Even on `bb04` where the Catcher folded to `RMSD = 0.78 Å, pLDDT = 94.0`, the Tag stretched to `52.2 Å` (`RMSD(T) = 14.41 Å`).
- **Stage-2 `loop_gfp` ruled out "free-Tag-only artifact":** Pinning `bb04`'s Tag inside sfGFP Loop A forced `d_NC = 3.9–4.5 Å`, yet `tag_pLDDT` collapsed to `38.7–42.2`, Tag RMSD vs synthetic `T3` was `2.67–3.90 Å`, and **`ipSAE_tag` dropped to `0.0189`** (and `0.0000` on `bb02`, `bb08`, `bb03` across both `loop_gfp` and `loop_halo`!). Note also `bb02` failed `apo2x` homodimer (`ipTM = 0.570, ipSAE = 0.224`).

---

## 2. `W11-48` 4-Point RFD4-Proteina Audit & Wave-2B (`bb06`) Comparison

### 2A. Official RFD4-Proteina Binder Benchmark Diff (`W11-48`)

| Parameter | Official RFD4-Proteina PPI Binder Spec (`binder-in-10-lines.md`, `run-the-model.md`, `conditioning.md`) | Wave-4 `v4.1` (`arm1_rfd4_insitu.py`) | Impact |
| --- | --- | --- | --- |
| **Target hairpin quality** | Native crystal PDB secondary structure | Synthetic coil (`T1/T2`: `0/16 E, 1 HB`; `T3/T4`: `2/18 E, 3 HBs`) | **FATAL:** RFD4 & AF3 disagree by `2.7–3.9 Å` even when pinned; free Tag unfolds to `35–56 Å`. |
| **`C_HOT` selection** | **Sparse sidechain tip atoms**, `geometric(p=0.2)` count (mean `~5` atoms; e.g. 3 res × 2 tip atoms `[CG,OH]`) | **`20` `[CA,CB]` atoms** across all 10 apical residues (both faces!) | **SEVERE:** Explicitly warned as *off-distribution* in `conditioning.md`; produced low-core folds (`ge14 = 26–38`, `badCN = 1–2`). |
| **`recycle_strategy`** | **`medium/front_loaded`** (180 trunk passes, `6->5->4` recycles early) | **`medium/midpeak`** (150 passes, `1->2->2` early; enzyme/SM preset) | **HIGH:** Under-recycled coarse fold & docking steps, yielding `10/160` `prod_pass` (`98/160` `< 6` HBs, `93/160` `symTM >= 0.40`). |
| **Sequence co-design** | RFD4-Proteina is **all-atom sequence+structure co-design** (NOT poly-Gly) | Falsely treated as poly-Gly; overwrote `36–53%` with over-acidic SolubleMPNN (`DE=25–29%`, `pI=3.8–4.2`) + Tag-stripping LigandMPNN | **HIGH:** Destroyed hydrophobic packing (`hyd` down to `0.23`, `STNQ` up to `0.40`, Tag `n_hyd` down to `3`). |
| **Input prevalidation** | `prevalidate_inputs=true` (passed, but logged `Expandable segment sentinel` warning) | Zero check on target DSSP/HBs or AF3 self-consistency of target before diffusion | Allowed deformed target coils into 160-backbone production rollout. |

### 2B. Why Wave-2B RFD4 (`bb06` / `bb04`) Hit `ipSAE = 0.565–0.608` vs. Wave-4 `<= 0.255`

| Property | Wave-2B Top RFD4 Hits (`armA_bb04`, `armC_bb06`, `armA_bb03`) | Wave-4 `v4.1` Arm-1 Top 10 | Why It Mattered |
| --- | --- | --- | --- |
| **Stage-1 `ipSAE` / `ipTM`** | **`0.445–0.608`** / **`0.680–0.820`** | `0.013–0.255` / `0.270–0.640` | Wave-2B folded & bound cleanly in free-Tag AF3. |
| **Catcher `apo1x pTM / pLDDT`** | **`0.77–0.89`** / **`82.4–92.3`** | `0.59–0.80` / `62.5–87.2` (`7/10 <= 0.75`) | Wave-4 Catchers barely folded! |
| **Core Packing `ge14` / `Rg` / `badCN`** | **`ge14 = 41–52`**, `Rg = 11.9–13.1 Å`, **`badCN = 0`** | `ge14 = 26–38` (1 at 41 w/ `badCN=1`), `Rg = 12.8–14.4 Å`, **`badCN = 1–2`** | Wave-2B enforced `pre_mpnn_topo_pass`; Wave-4 dropped core & chain-break gates! |
| **Catcher Composition (`hyd` / `STNQ`)** | **`hyd = 0.30–0.38`**, `STNQ = 0.07–0.20` | `hyd = 0.23–0.36`, `STNQ = 0.11–0.40` (`bb08` 40% polar!) | Wave-4 SolubleMPNN + `pI` bias hollowed out hydrophobic cores. |
| **Target Motif & Strand Contacts** | Rigid 14-aa helix/tight-U; no 20-atom `C_HOT` | Deformed 16–18 aa coil; 5/11 backbones H-bond **only 1 strand** (`bb04`: `S1=8,S2=0`; `bb02`: `S1=0,S2=6`) | One-strand edge docking lets the free hairpin peel open into a 52 Å rod. |
| **Stage-2 `loop_gfp` / `loop_halo`** | **`0.000`** (designed *ex-situ*, clashed with host) | **`0.000–0.019`** (designed *in-situ*, but on a broken coil) | Wave-4's *in-situ* sfGFP host concept is right — only the target hairpin & RFD4 recipe were broken. |

*Additional Wave-4 Pipeline Bugs Found:*
- `install_triad_on_binder.py` lines 1202–1331: did not deduplicate `(catcher_seq, tag_seq)` across Stage-2 packing replicates (`_X_1.pdb`, `_X_2.pdb`), wasting **50% of Stage-1 & Stage-2 AF3 GPU budget** on identical sequences.
- `install_triad_on_binder.py` placed `cat_tag_res = 2` on `bb04` (at the extreme N-terminal base stem!) and `13` on `bb02/bb03` because `excl_t` excluded only `{1, N}` + turn, not stem residues `{1, 2, N-1, N}`.
- `arm1_rfd4_insitu.py`: `160` RFD4 backbones produced only **`10` `prod_pass`** (`98/160` failed `bb_hbs < 6`; `93/160` failed `symTM >= 0.40` — note `symTM < 0.40` is tighter than our `0.38` post-AF3 FTO gate ONLY if `1ubq` is excluded, yet `58%` of RFD4 outputs collided with the blacklist folds!). `6/16` selected backbones had `0` valid triad sites, leaving only 10 backbones.
- `run_wave4_funnel.py`: `pre1[:4]` only included 2 parents that overlapped with `post_triad`, and `_select_stage2_survivors` penalized `min_dka` (`-0.05*20 = -1.0`), dropping `T1_L94__bb06` (`ipSAE=0.248, cleft_ok=1`) while advancing `T2_L102_cath__bb02` (`ipSAE=0.013, apo2x=0.57`).

---

## 3. Arm-2 ColabDesign Diagnosis (`cd_T3_L94_r1`) & Zero-Tool-Bias `BoltzGen` Assessment

### 3A. Why `cd_T3_L94_r1` Turned α+β (`sheet=0.277, helix=0.043`) Yet Stalled at `i_pae = 0.6726`
- **Why `_get_helix_loss` worked:** In ColabDesign `loss.py`, `_get_con_loss(cutoff=6.0, binary=True)` returns `-log P(d < 6.0 Å)` (near `0` for α-helices, large for extended β-strands). Weight `-0.30` maximized `i,i+3` distance across `binder_mask_2d`, collapsing `helix_frac` (`0.862 -> 0.043`) and creating β-sheet (`0.277`) on `T3` (which had `3` intra-hairpin HBs vs `1` on `T1`, where `T1` stayed `0.862` helical!).
- **Why `i_pae` could not drop below `0.45` (`af2_plddt = 0.4604, af2_iptm = 0.1858, loss_end = 6.83`):**
  1. **Deformed synthetic target `T1/T3`** (`1–3` intra-HBs, `ss = C...C`) prevented AF2-Multimer from forming a clean β-sheet interface.
  2. **Broken 2-phase schedule + `17.5×` `host_rep` shock:** `design_3stage(soft_iters=55, temp_iters=0, hard_iters=0)` skipped temperature annealing completely, then `design_soft(30)` slammed `host_rep` from `0.04 -> 0.70` (`17.5×`) while `plddt = 0.1` (`25×` weaker than Wave-2B Arm-B's `2.5`) and `i_ptm = 0.0` (vs `2.5`). AF2 never reached a folded Catcher (`pLDDT = 0.46`).
  3. **Excessive global `helix = -0.30`:** Penalizing EVERY `i,i+3` pair across the entire 94-aa binder suppressed β-turns and backing α-helices needed for a compact α+β core; `-0.12` (or BindCraft's `helix = -0.15` + `plddt = 0.5, i_pae = 1.0, i_ptm = 1.0`) is required so AF2 maintains `pLDDT > 0.85`.

### 3B. Should We Benchmark `BoltzGen v0.3.2` Pure Binder Mode? **YES (Zero Tool Bias + `W11-48`)**
- `BoltzGen v0.3.2` (`<DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen`) was quarantined in Round 5C strictly for **3-island catalytic motif scaffolding** — NOT pure binder design.
- In our Wave-4 binder-first architecture, Stage 1 is **pure protein/peptide binder design on an intact `sfGFP + β-hairpin` target with hotspots and zero catalytic motif pins** — which is `BoltzGen`'s exact SOTA-benchmarked strength (`boltzgen run ... --protocol protein-anything`).
- Benchmarking **Fixed RFD4-PPI** vs. **BoltzGen Pure-Binder** vs. **Fixed ColabDesign** side-by-side on the SAME AF3-verified β-hairpin target removes all tool bias and identifies the highest pass-rate engine before spending GPU hours on triad installation.

---

## 4. Razor-Sharp Wave-4B Fix Plan & Mandatory Dry-Test Gate

### Step 0 — Target Repair & AF3 Self-Consistency Gate (PREREQUISITE — 10 min)
1. **Replace `_build_canonical_uhairpin()` synthetic coils with real PDB-derived, autonomous β-hairpin backbones** (e.g., 2 high-resolution natural 14–16 aa Type I' / Type II' β-hairpin backbones — such as GB1-hairpin / ubiquitin-hairpin / FTO-clean PDB hairpins stripped & redesigned for our `0-Cys/0-Pro/0-Trp`, `q_int = +1`, `GRAVY in [-0.55, -0.15]` amphipathic sequence rules — grafted radially onto intact 2B3P sfGFP Loop A with `>= 6` intra-hairpin `N-H···O` H-bonds and `>= 75%` `E` DSSP).
2. **Mandatory Pre-Design AF3 Self-Consistency Gate (ZERO design runs until target passes!):**
   - Run `AF3_1seq` on **free Tag** AND `AF3 Chimeric-MSA` on **bare `sfGFP + Tag`**.
   - **PASS ASSERTIONS:** Both free Tag AND sfGFP-pinned Tag MUST fold to the designed β-hairpin with `d_NC <= 5.5 Å`, `CA-RMSD <= 1.5 Å` to the grafted target PDB, `>= 5` intra-hairpin H-bonds, and `tag_pLDDT >= 75` (`sfGFP` core RMSD `<= 1.0 Å`).

### Step 1 — 3-Way Pre-Triad Dry-Test Benchmark (1 GPU-hour on `work:0`, BEFORE Triad Installation or Scaling)
Run **only** on the AF3-verified target(s) `T_real1` (+ `T_real2`), evaluating **pre-triad binding FIRST** (`AF3_1seq holo` + `apo1x` + `Chimeric-MSA loop_gfp`):

1. **Track A — Fixed RFD4-PPI (`W11-48` Official Recipe):**
   - `recycle_strategy=medium/front_loaded` (180 passes), **sparse 5-atom Face-A `C_HOT`** (3–4 Face-A residues spanning BOTH Strand 1 and Strand 2, sidechain tip atoms only), `16` backbones (`8` uncond + `8` CATH `3.30.x/3.10.x`), `L_c = 96–104`.
   - Enforce Wave-2B core QC **before** AF3: `bad_cn == 0`, `Rg in [11.0, 13.5] Å`, `count_nCA10_ge14 >= 35`, `sfgfp_bsa == 0.0`, `d_min_gfp >= 4.5 Å`, `bb_hbs >= 6` with **contacts on BOTH Strand 1 & Strand 2 (`>= 3` contacts each)**.
   - Test **top 4 RAW RFD4 co-designed sequences directly** (zero MPNN overwrite!) PLUS **top 4 deduplicated SolubleMPNN (`temp=0.10`, fixed Tag, gentle surface `D/E +0.15` cap so `pI >= 4.5`)** — empirically settling whether RFD4's native co-designed sequence beats SolubleMPNN!
2. **Track B — BoltzGen v0.3.2 Pure-Binder (`protein-anything`):**
   - `16` designs against intact `sfGFP + T_real1`, binding site = same 3–4 Face-A residues across S1+S2, binder `92..106 aa` (0-Cys), same geometry + `0`-sfGFP-contact filter -> top 4 to AF3.
3. **Track C — Fixed ColabDesign (`BindCraft`-Fixed Schedule):**
   - `4` trajectories (`L_c = 96`), `design_3stage(soft_iters=65, temp_iters=45, hard_iters=10, ramp_recycles=True)` with `plddt=0.5, pae=0.4, i_pae=1.0, i_ptm=1.0, con=1.0, i_con=1.0, rg=0.3, helix=-0.12`, gradual `host_rep` (`0.05` soft -> `0.35` temp/hard) -> top 2 to AF3.

### Mandatory Dry-Test Gate (MUST PASS Before Scaling or Triad Installation!)
- **HARD PASS ASSERTION (Pre-Triad):** A generator advances to Wave-4B production + triad installation **ONLY IF** it produces `>= 1` pre-triad candidate passing ALL of:
  - `AF3_1seq holo` (free Tag): **`ipSAE >= 0.55`**, `ipTM >= 0.70`, `RMSD(C) <= 1.5 Å`, `d_NC(pred) <= 6.5 Å`;
  - `AF3_1seq apo1x`: **`pTM >= 0.80`**, `pLDDT >= 85.0`;
  - `AF3 Chimeric-MSA loop_gfp`: **`ipSAE_tag >= 0.50`**, `ipsae_nontag_cargo <= 0.05`, `nontag_bsa <= 150 Å²`.

### Step 2 — Minimal Fixes to `install_triad_on_binder.py` & `run_wave4_funnel.py` (Only After Step 1 Passes)
1. **Deduplicate `(catcher_seq, tag_seq)`** in Stage-2 SolubleMPNN (`install_triad_on_binder.py` line 1203) so `s01 != s02` (100% unique sequences).
2. **Exclude stem positions `{1, 2, N-1, N}`** from `cat_tag_res` (prevents `bb04`-like `cat_tag_res = 2` placement).
3. **Preserve `>= 5` Tag Face-A hydrophobic anchors** during joint Tag co-design (raise `post_triad` `n_hyd >= 5` floor, `GRAVY in [-0.65, -0.15]`, keep Turn + base staple + hairpin-stabilizing Face-A core locked) and cap Catcher SolubleMPNN surface D/E bias (`+0.15`, target `pI 4.5–5.5`).
4. **Match `pre_triad` parents 1-to-1** with `post_triad` backbones (so every post-triad candidate has an exact `ΔipSAE_triad` baseline).
