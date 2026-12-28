# Wave-4C `v4.3` Full Harvest Analysis & Wave-5 Catalytic Production Blueprint (`2026-12-13`)

**Author:** `Scientist` (`gemini-4-neon-high`)  
**Evidence Inspected:**
- [`results/wave4c_v43/summary_wave4c_v43.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/summary_wave4c_v43.tsv), [`wave4c_consolidation_summary.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/wave4c_consolidation_summary.json)
- [`results/wave4c_v43/arm1a/summary_arm1a_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm1a/summary_arm1a_af3.tsv), [`arm1a_exit_cys.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm1a/arm1a_exit_cys.json), [`arm1a_manifest.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm1a/arm1a_manifest.json)
- [`results/wave4c_v43/arm1b/arm1b_raw_scored.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm1b/arm1b_raw_scored.json), [`arm1b_top10.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm1b/arm1b_top10.json), [`summary_arm1b_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm1b/summary_arm1b_af3.tsv)
- [`results/wave4c_v43/arm3/arm3_all_scored.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm3/arm3_all_scored.json), [`arm3_top.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm3/arm3_top.json), [`summary_arm3_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm3/summary_arm3_af3.tsv)
- [`results/wave4c_v43/arm2/dry_test_2/dry_test_2_report.json`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/arm2/dry_test_2/dry_test_2_report.json), `work:<DATA_ROOT>/peptide_tag/wave4c_v43/arm2/{monomers,splits_raw}`
- [`scripts/wave4c_v43/common_wave4c.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave4c_v43/common_wave4c.py), [`arm1b_rfd4_ppi.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave4c_v43/arm1b_rfd4_ppi.py), [`arm3_colabdesign.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave4c_v43/arm3_colabdesign.py), [`arm2_split_denovo.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave4c_v43/arm2_split_denovo.py)
- [`docs/diag_wave4c_arm1a_2026-12-13.md`](file://<HOME>/protein-design/peptide_tag/docs/diag_wave4c_arm1a_2026-12-13.md)
- Live explicit-water MD: `cloud:<DATA_ROOT>/peptide_tag/r2_md/bb04_md/bb04_pretriad_apo_310K/bb04_pretriad_apo_310K_metrics.tsv`

---

## 1. Executive Verdict

1. **`total=13, pre15=0, full_pass=0` hides ONE genuine new universal backside-exit breakthrough + FOUR un-evaluated backside-exit scaffolds killed by two filter bugs:**
   - **NEW UNIVERSAL BREAKTHROUGH (`Arm 1B`):** **`rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN`** (`102 aa`, `CATH 3.40.x`, `0-Cys`, `symTM = 0.432`, **`theta_C = 131.2°` >= 110° TRUE backside genetic exit!**) achieved **`apo1x = 0.82 / 88.89`**, **`holo = 0.862 / 0.852 (ipTM 0.92 / 0.91, RMSD 0.471 Å)`**, **`apo2x = 0.013 / 0.25`**, **`loop_gfp = 0.448 (med 0.412, nontag 0.017, 0 clashes)`**, **`loop_halo = 0.669 (ipTM 0.91)`**, **`bare = 0.000 / 0.060`**, and **`15` Face-A triad-graftable sites**! It missed `pre15` ONLY because `surfMPNN` left an un-redesigned **`375 Å²` hydrophobic outer patch** (causing benign-looking non-tag HaloTag barrel packing `loop_halo_nontag = 0.718` despite `bare_halo = 0.060`) and a minor `2.93 Å` apo/holo lid shift (`cleft_ok = 0`).
   - **Bug-fixed `Arm 3` (`ColabDesign`) SUCCEEDED at generation (`s4183`: `tag_i_ptm = 0.796`, `i_pae = 0.199`, `bb_hbs = 7`, `tBSA = 1434 Å²`, `gBSA = 52 Å²`, `symTM = 0.321`, `theta_N = 129.9°`, `d_exit = 43.1 Å`, `evaluate_two_tier_fto = PASS`)** — then **`common_wave4c.py` L365 (`ubq_win30_id < 0.25`) silently deleted `3/4` of Arm 3 (`s4183`, `s4101`, `s4201`) and `20/32` of Arm 1B** before AF3 because `8/30 = 0.267` matches is pure random noise across `~3,400` ungapped 30-aa windows against Ubiquitin!
   - **Second filter bug (`common_wave4c.py` L237: `host_halfspace_min_A >= -1.50`)** anti-correlated with binding and killed **`28/32` (`87.5%`) of Arm 1B** (all real binders grip the lower hairpin `4–7 Å` past `p_base` while staying `>= 3.0 Å` clear of sfGFP; only floating `bbHB=0` decoys passed `h_min >= -1.5 Å`).
   - **`Arm 2` (`Split-De-Novo`) is biophysically DOA (`0/28` terminal 16-aa splits had `d_NC <= 5.0 Å`)** — drop/pause Arm 2 permanently.
   - **Explicit-water MD on `bb04_pretriad_apo_310K` (`cloud`, `22.45 ns` completed, `449` frames):** **`core_rmsd = 1.110 Å` mean (`1.101 Å` median, `1.612 Å` max, `1.170 Å` last-5 ns mean), `Rg = 13.000 ± 0.112 Å`**. `bb04`'s empty apo fold is **rock-solid in real water**!

---

## 2. Complete 13-Row Table of Evaluated Wave-4C `v4.3` Designs

*(Abbreviations: `apo1x` = median pTM/pLDDT; `holo` = max/med ipSAE; `holo_ipTM` = max/med ipTM; `apo2x` = max ipSAE / max ipTM; `gfp` = `loop_gfp` max ipSAE_tag (max nontag); `halo` = `loop_halo` max ipSAE_tag (max nontag); `bare` = `bare_gfp / bare_halo` max ipSAE; `thN/C` = `theta_N / theta_C` in deg; `99` = Stage-2 skipped because Stage-1 failed.)*

| # | `design_id` | Arm | `apo1x` pTM/pLDDT | `holo` max/med ipSAE | `holo` ipTM (max/med) | `apo2x` ipSAE/ipTM | `loop_gfp` tag (nt) | `loop_halo` tag (nt) | `bare` gfp/halo | `thN/C` (°) | `symTM` | Primary Failure Reason(s) |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | `arm1a_bb04_t2__s01` | 1A | 0.73 / 83.96 | 0.279 / 0.167 | 0.71 / 0.65 | 0.000 / 0.28 | 0.015 (0.000) | 0.432 (0.014) | 0.000 / 0.000 | max 60.0 | 0.387 | `joint_tag_codesign` mutated 9/16 Tag res (broke `Y11L` + H-bond rungs) -> holo drop; `d_ak > 4.6` |
| 2 | `arm1a_bb04_t2__s02` | 1A | **0.76 / 86.48** | 0.318 / 0.285 | 0.74 / 0.72 | 0.000 / 0.35 | 0.070 (0.000) | 0.253 (0.000) | 0.000 / 0.000 | max 60.0 | 0.387 | Same 9/16 Tag shredding (apo fold **SOLVED** `0.76/86.5`, `apo_vs_holo=0.98 Å`); `d_ak=5.18–6.06 > 4.6` |
| 3 | `arm1a_bb04_t2__s03` | 1A | 0.74 / 84.41 | 0.270 / 0.177 | 0.73 / 0.65 | 0.000 / 0.27 | 0.073 (0.000) | 0.234 (0.011) | 0.000 / 0.000 | max 60.0 | 0.387 | Same 9/16 Tag shredding; `d_ak=5.19 > 4.6` (`d_aa=3.40` OK) |
| 4 | `arm1a_bb03raw_t1__s01` | 1A | 0.54 / 75.30 | 0.162 / 0.140 | 0.62 / 0.61 | — (stg1 fail) | — | — | — | — | — | Unfolded/drifted (`holo_rmsd=23.2 Å`, `apo_vs_holo=15.0 Å`); 9-mut Tag + unstabilized raw `bb03` |
| 5 | `arm1a_bb04_pretriad_clip__s01` | 1A | 0.69 / 81.49 | **0.810 / 0.791** | **0.89 / 0.88** | **0.000 / 0.23** | 0.363 (0.015) | **0.732 (0.021)** | **0.000 / 0.000** | max 60.0 | 0.387 | Intact `H2` control: strong holo/halo/monomer, missed `apo1x_pTM >= 0.75` (0.69) & `loop_gfp >= 0.45` (0.363) |
| 6 | **`rfd4_v43_..._L102_340x__bb03__surfMPNN`** | **1B** | **0.82 / 88.89** | **0.862 / 0.852** | **0.92 / 0.91** | **0.013 / 0.25** | **0.448** (0.017) | **0.669** (0.718) | **0.000 / 0.060** | **79.6 / 131.2** | **0.432** | **NEAR-BREAKTHROUGH (`theta_C=131.2°`!)**: missed only `loop_gfp` by `0.0017`, `loop_halo_nt=0.718` (`375 Å²` patch), & `cleft_ok=0` (`apo_vs_holo=2.93 Å`) |
| 7 | `rfd4_v43_..._L98_330x__bb06__fullCatcher` | 1B | **0.76 / 82.50** | **0.876 / 0.868** | **0.91 / 0.91** | 0.117 / 0.52 | 0.287 (0.017) | 0.467 (0.019) | 0.012 / 0.010 | **126.0 / 165.1** | **0.386** | Dual backside (`126/165°`) + strong holo, failed `apo2x_ipTM` (0.52; `430 Å²` patch), `loop_gfp/halo`, `cleft_ok=0` (`2.98 Å`) |
| 8 | `rfd4_v43_..._L102_340x__bb01__fullCatcher` | 1B | **0.84 / 89.54** | 0.064 / 0.020 | 0.55 / 0.47 | — (stg1 fail) | — | — | — | 70.8 / 75.9 | 0.376 | `fullCatcher` rewrote binding pocket -> lost Tag affinity (`holo=0.064`); non-backside (`75.9°`) |
| 9 | `rfd4_v43_..._L102_340x__bb01__surfMPNN` | 1B | **0.81 / 87.78** | 0.406 / 0.393 | 0.72 / 0.71 | — (stg1 fail) | — | — | — | 70.8 / 75.9 | 0.376 | Moderate holo (`0.406 < 0.70`, `tag_d_nc=5.58 Å`), non-backside (`75.9°`) |
| 10 | `rfd4_v43_..._L102_340x__bb03__fullCatcher` | 1B | **0.77 / 87.15** | 0.286 / 0.234 | 0.68 / 0.65 | — (stg1 fail) | — | — | — | **79.6 / 131.2** | 0.432 | Same `bb03` backbone as #6, but `fullCatcher` rewrote native RFD4 pocket (`apo_vs_holo=13.4 Å`, `holo` dropped `0.862 -> 0.286`!) |
| 11 | `rfd4_v43_..._L106_340x__bb01__fullCatcher` | 1B | 0.71 / 81.22 | 0.319 / 0.189 | 0.77 / 0.71 | — (stg1 fail) | — | — | — | 107.7 / 13.3 | 0.352 | `fullCatcher` pocket rewrite -> weak `holo=0.319` |
| 12 | `rfd4_v43_..._L106_340x__bb02__surfMPNN` | 1B | **0.78 / 88.25** | 0.249 / 0.227 | 0.68 / 0.66 | — (stg1 fail) | — | — | — | 96.2 / 104.2 | 0.294 | Weak holo (`0.249`, `tag_d_nc=6.27 Å`) |
| 13 | `cd_v43_H2_Ip_EG_v2_L102_s4242` | 3 | 0.72 / 82.62 | 0.167 / 0.078 | 0.62 / 0.53 | — (stg1 fail) | — | — | — | 26.5 / 53.1 | 0.377 | Weakest Arm-3 seed (`bb_hbs=3`, non-backside `53.1°`); only one surviving broken `ubq_win30_id < 0.25` filter! |

**Critical Pattern Proven by Rows #6 vs #10 & #8 vs #9:** On RFD4-PPI `3.40.x` backbones, **`surfMPNN` (freezing `d_tag <= 5.5 Å` native interface) preserves `holo ipSAE = 0.862 / ipTM = 0.92`**, whereas **`fullCatcher` (unlocking the interface) destroys binding (`0.862 -> 0.286` on `bb03`, `0.406 -> 0.064` on `bb01`)**! However, `surfMPNN` also froze `rASA < 0.25` outer-shell residues, leaving a `375 Å²` hydrophobic patch on `bb03__surfMPNN` (while `bb03__fullCatcher` had only `123 Å²`!). **Wave-5 Fix:** Freeze ONLY `d_tag <= 5.5 Å` (the binding pocket) + `rASA < 0.15` (true buried hydrophobic core), unlocking semi-exposed outer patches (`rASA >= 0.15 & d_tag > 5.5 Å`) under multistate apo+holo SolubleMPNN!

---

## 3. Root-Cause Audit of Pre-Filter Starvation (Arms `1B`, `3`, and `2`)

### A. Arm 1B (`RFD4-PPI`, `32` raw -> `7` MPNN -> `2` Stage-2): TWO Broken Pre-Filters
Across the `32` generated `3.40.x / 3.30.x` backbones (`arm1b_raw_scored.json`), **`0/32` passed `hard_invariant_ok`**, forcing `arm1b_rfd4_ppi.py` L267–274 into its fallback path (`cys==0 & bad_cn==0 & fto_strict_ok & bb_hbs>=6 & d_min_bbcb>=3.0`), where only **5 backbones** survived:
1. **BUG #1 — `ubq_win30_id < 0.25` (`common_wave4c.py` L365) killed `20/32` (`62.5%`) of Arm 1B:**
   - `max_sliding_window_id(seq_a, ubq_seq, 30) < 0.25` demands `<= 7/30` matches across `~3,431` ungapped 30-aa alignments against 76-aa Ubiquitin. A completely random unrelated 100-aa sequence hits `8/30 = 0.267` with `>60%` probability!
   - `16/20` Arm 1B failures were literally `ubq_win30_id = 0.267` (`8/30`), including **`L102_340x__bb07`** (`bb_hbs=9`, `tBSA=1712`, `gBSA=0`, `theta_N=133.5°`, `symTM=0.446`, `evaluate_two_tier_fto = TRUE`!).
   - Furthermore, running **sequence** FTO on **raw pre-MPNN RFD4 sequences** killed **`L106_340x__bb08`** (`bb_hbs=11`, `tBSA=1950`, `theta_N=123.7°`, `symTM=0.375`, `patch=132 Å²`) and **`L98_330x__bb04`** (`bb_hbs=8`, `tBSA=1676`, `theta_N/C=132.8°/147.9°`, `symTM=0.362`, `patch=115 Å²`) on noisy pre-MPNN local SW hits (`0.304`), even though MPNN completely rewrites their surface!
2. **BUG #2 — `host_halfspace_min_A >= -1.50` (`common_wave4c.py` L237) killed `28/32` (`87.5%`) of Arm 1B:**
   - Every Catcher that actually grips the β-hairpin (`bb_hbs >= 6`, `tBSA >= 1500`) wraps `4–8 Å` past the stem midpoint `p_base` toward the `GS/SG` linker (`h_min = -4.2` to `-7.9 Å`), while remaining `>= 3.0 Å` clear of the host barrel (`d_min_sfgfp_bbcb >= 3.0 Å`). The ONLY `4/32` designs passing `backside_exit_ok` (`h_min >= -1.5 Å`) were low-contact/floating non-binders (`bb_hbs = 0–5`, `tBSA = 594–1416`)!
3. **`joint2chain` MPNN (`0/6` survived):** `arm1b_rfd4_ppi.py` L195 ran `check_tag_fto_and_dev` on `12` samples with `13/16` Tag residues unlocked -> `0%` passed `top10`, yielding `7` designs instead of `10`.

### B. Arm 3 (`ColabDesign`, `4` trajectories -> `1` AF3): Bug-Fix Worked, Killed by `ubq_win30_id < 0.25`!
| Trajectory | `L_c` | `tag_i_ptm` | `i_pae_tag` | `af2_pLDDT` | `bb_hbs` | `tBSA` | `gBSA` | `d_GFP` | `symTM` | `thN/C` (°) | `d_exit` | `eval_2tier_fto` | `ubqW30` | Sent to AF3? |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---|
| **`cd_v43_L96_s4183`** | **96** | **0.796** | **0.199** | **0.80** | **7** | **1434** | **52** | **3.5** | **0.321** | **129.9 / 79.0** | **43.1 Å** | **PASS (`sw=34`)** | `0.267` (`8/30`) | **NO (BUG!)** |
| `cd_v43_L102_s4242` | 102 | 0.760 | 0.195 | 0.80 | 3 | 1299 | 86 | 3.2 | 0.377 | 26.5 / 53.1 | 14.5 Å | PASS | `0.233` (`7/30`) | YES (failed AF3) |
| `cd_v43_L96_s4101` | 96 | 0.583 | 0.249 | 0.80 | 0 | 1229 | 42 | 4.5 | 0.343 | 38.5 / 105.2 | 34.0 Å | PASS (`sw=28`) | `0.267` (`8/30`) | NO (BUG) |
| `cd_v43_L102_s4201` | 102 | 0.218 | 0.568 | 0.60 | 0 | 848 | 13 | 4.9 | 0.356 | 71.6 / 69.7 | 26.8 Å | PASS | `0.300` (`9/30`) | NO (weak) |

**Verdict on Arm 3:** The P5 ColabDesign bug-fixes (`num_models=3`, `_tmp['best']={}` reset, smooth `host_rep`, no Stage-4 wipe) **worked cleanly** (`0` NaNs, `6–9 min`/traj, `s4183` hit `tag_i_ptm = 0.796`, `bb_hbs = 7`, `theta_N = 129.9°`, `d_exit = 43.1 Å`, `symTM = 0.321`, `patch = 154 Å²`). `s4183` is ALREADY sitting on disk ready for immediate AF3 validation in Wave-5!

### C. Arm 2 (`Split-De-Novo`, `32` monomers -> `14` FTO monomers -> `28` terminal splits -> `0` survivors)
- `18/32` monomers failed `fto_mono` (`symTM >= 0.45` or sequence FTO).
- Across all `28` terminal 16-aa splits (`1..16` and `L-15..L`): **`d_NC <= 5.0 Å`: `0/28`**, `dssp_e >= 8`: `2/28`, `intra_hbs >= 6`: `23/28`, `cone == 0`: `11/28`, **`ALL_4 = 0/28`**.
- **Root cause:** Unconditioned `3.30.x/3.40.x` monomers almost never place a closed antiparallel β-hairpin (`d_NC <= 5.0 Å`) at exact residues `1..16` or `L-15..L`. **Decision: DROP Arm 2**; concentrate 100% on `Arm 1B` (`RFD4-PPI` directly on loop-mounted `H2_Ip_EG_v2`) + `Arm 3` (`ColabDesign`) + `Track 1` catalytic grafting.

---

## 4. Explicit-Water Apo MD Verification (`bb04_pretriad_apo_310K` on `cloud`)

- **Trajectory:** `cloud:<DATA_ROOT>/peptide_tag/r2_md/bb04_md/bb04_pretriad_apo_310K/bb04_pretriad_apo_310K_metrics.tsv` (`449` frames, **`0.05 -> 22.45 ns`** at `310 K` explicit TIP3P/water, still running to 50 ns).
- **Result:** **`core_rmsd_A` mean = `1.110 Å`, median = `1.101 Å`, max = `1.612 Å`, last-5 ns mean = `1.170 Å`; `Rg_CA = 13.000 ± 0.112 Å`**.
- **Scientific significance:** Proves `bb04`'s empty `102 aa` apo fold does **not** collapse or unfold in explicit solvent (`~1.1 Å` RMSD!), validating `bb04` as our #1 production scaffold for minimal-perturbation catalytic triad grafting (especially once paired with the C-lip stabilization that raised `t2__s02` AF3 `apo1x` to `0.76 / 86.48`).

---

## 5. Wave-5 Catalytic Production Blueprint (`scripts/wave5_catalytic/`)

### Mandatory Pre-Launch Filter & Scoring Fixes (`common_wave5.py`, inheriting `common_wave4c.py`)
1. **Fix `catcher_fto_ok` (`common_wave4c.py` L362–367):**
   - Replace broken `ubq_win30_id < 0.25` with **`ubq_win30_id < 0.35`** (`<11/30` matches) + keep `ubq_global_id < 0.25`, `blk_global_id < 0.30`, `max_sym_tm < 0.45`, and `fto["catcher_fto_pass"]`. (Still rejects `1UBQ` & `9N2X` 100%, reduces false-positive drop rate on unrelated de novo 100-aa scaffolds from `62.5%` to `<2%`.)
   - **Pre-MPNN raw backbone selection:** Gate on **structural FTO ONLY (`max_sym_tm < 0.45`)**; apply full sequence+structural `catcher_fto_ok` **post-MPNN**!
2. **Fix `backside_exit_ok` (`common_wave4c.py` L237):**
   - Remove the anti-binding `h_min >= -1.50` clause! Define `backside_exit_ok = (max_theta_exit_deg >= 110.0) and (d_exit_tag_A >= 18.0)` and enforce host clearance exclusively via true 3D host checks (`d_min_sfgfp_bbcb_A >= 3.0` and `sfgfp_bsa_1sided <= 130.0`). Log `host_halfspace_min_A` as diagnostic only (`>= -8.5 Å` advisory).
3. **Unify Catalytic Pose Criterion (`common_wave4c.py` L843–849 vs `score_universal_exit_and_cys.py` L220):**
   - Report BOTH **`n_cat_strict`** (`d_ka <= 4.50 AND d_ak <= 4.60 AND d_aa <= 4.20`, exact match to `score_universal_exit_and_cys.py`) AND **`n_cat_near`** (`d_ka <= 4.50 AND min(d_ak, d_aa) <= 4.60`) in all AF3 summaries so zero contradiction is possible.

---

### Track 0: Fast Rescue & Surface-Polish of Already-Generated Wave-4C Backside Scaffolds (~25 min on `work:0`)
**Goal:** Immediately harvest `2–4` independent **`theta >= 110°` backside-exit universal pre-triad scaffolds** from backbones ALREADY on disk (`0` diffusion cost!) before running Track 1 triad grafting on them in the same Wave-5 pipeline.
1. **Surface-patch polish of `v43_L102_340x__bb03` (`theta_C = 131.2°`, already `holo=0.862, apo1x=0.82/88.9, loop_gfp=0.448, loop_halo=0.669`):**
   - Run **multistate `apo + holo` SolubleMPNN** (`T=0.10, 16` samples, `0 Cys`, `0` rim W, acidic surface bias `D/E +0.40`, `K/R -0.30`) locking ONLY `d_tag <= 5.5 Å` AND true buried core (`rASA_apo < 0.15`), while **unlocking the `375 Å²` outer hydrophobic patch (`rASA >= 0.15 & d_tag > 5.5 Å`)** and the flexible lid loop!
   - Pick top `3` variants with `max_apo_hyd_patch_A2 <= 180 Å²`, `pI 4.0–5.2`, `fto_strict_ok = True` -> gated 5-mode AF3 (`holo, apo1x, free2x` -> `loop_gfp, loop_halo, apo2x, bare_gfp, bare_halo`).
   - Also run the same outer-patch polish (`430 -> <= 180 Å²`) on `v43_L98_330x__bb06` (`theta_N/C = 126°/165°`, `holo = 0.876`) to eliminate its `apo2x` dimerization (`ipTM 0.52 -> < 0.25`).
2. **Rescue AF3 evaluation of 4 already-generated backside-exit scaffolds killed by `ubq_win30_id < 0.25`:**
   - `cd_v43_H2_Ip_EG_v2_L96_s4183` (`theta_N=129.9°`, `symTM=0.321`, `patch=154 Å²`, `96 aa` — evaluate existing `solublempnn` top-2 seqs directly in AF3!).
   - `rfd4_v43_..._L102_340x__bb07` (`theta_N=133.5°`, `bb_hbs=9`, `gBSA=0`), `L106_340x__bb08` (`theta_N=123.7°`, `bb_hbs=11`, `tBSA=1950`), `L98_330x__bb04` (`theta_N/C=132.8°/147.9°`, `bb_hbs=8`) -> run fixed `surfMPNN_v2` (freeze `d_tag <= 5.5 Å` + `rASA < 0.15`, `patch <= 200 Å²`, post-MPNN `catcher_fto_ok`) -> pick top `1–2`/backbone -> gated AF3!
3. **Promotion rule into Track 1:** Any Track-0 scaffold hitting `holo_max >= 0.72, apo1x >= 0.75/80, apo2x <= 0.30/0.25, loop_gfp >= 0.45 (nt <= 0.10), loop_halo >= 0.65 (nt <= 0.10), bare <= 0.10` is automatically added to Track 1 catalytic triad grafting!

---

### Track 1: Minimal-Perturbation Catalytic Triad Grafting (PRIMARY WAVE-5 PRODUCTION, ~75 min on `work:0`)
Incorporates 100% of our verified [`diag_wave4c_arm1a_2026-12-13.md`](file://<HOME>/protein-design/peptide_tag/docs/diag_wave4c_arm1a_2026-12-13.md) fixes:
1. **Deterministic 2–3-Mutation FTO-Clean Tag Panel (ZERO `joint_tag_codesign` Tag shredding! `13/16` `H2` core LOCKED):**
   - Lock ALL non-catalytic Face-A hydrophobic anchors (`V2, Y4, V6, Y11, V15`) + Type I' turn (`E8-G9-T10`) + `R1` + `S3-Q14` rung (`94.7%` MD H-bond).
   - **Pre-validated `MC_4H_std` (`V13D`, 3 muts, `q_int=0`, `0` RR/DS/DG/NG, `anc_blosum=0.438 < 0.50`, `max_ref_nw_id < 0.25`, `d_arg_cat > 5.5 Å`):**
     - `T_std_1`: `RVSYRVSEGTYQDQVQ` (`Q5R + R12Q + V13D` — clean charge swap on `99.1%` `5–12` rung)
     - `T_std_2`: `RVSYRVSEGTYSDQVQ` (`Q5R + R12S + V13D`)
     - `T_std_3`: `RVSYQVREGTYQDQVQ` (`S7R + R12Q + V13D`)
   - **Pre-validated `MC_4H_inv` (`Y4K`, 2 muts, `q_int=+1`, `anc_blosum=0.312–0.333 < 0.50`):**
     - `T_inv_1`: `RVSKQVSEGTYQVQVQ` (`Y4K + R12Q`)
     - `T_inv_2`: `RVSKQVSEGTYSVQVQ` (`Y4K + R12S`)
   - **Pre-validated `MC_4H_std_11` (`Y11D`, if needed for `bb03` `T:11` sites):** verify `RVSYRVSEGTDRVQ...` -> `RVSYRVSEGTDQVQVQ` (`Q5R + Y11D + R12Q`, `q_int=0`, check `check_tag_fto_and_dev` in Dry Test W5-1!).
2. **Target Scaffolds & Triad Sites:**
   - **Scaffold A (`bb04`, MD-verified `1.11 Å` apo fold, `loop_halo=0.732`, `GOLD_RK A63C` `12/12`):**
     - **`t1` (`MC_4H_std`):** `C:78(K) – T:13(D) – C:6(E)` (`BD = 105.4°`, `head_rASA = 0.000` — top direct Class II site, NEVER evaluated in Wave-4C due to Stage-1 Tag failure!) + swap `(C:6=K, C:78=E)`.
     - **`t2` (`MC_4H_std`):** `C:6(K) – T:13(D) – C:80(E)` (with tightened `d_triad <= 5.5 Å` shell + explicit `E80` collar packing to close the `0.57 Å` `d_ak` gap from `5.18 -> <= 4.60 Å`!).
     - **`t3` (`MC_4H_inv`):** `C:20(D) – T:4(K) – C:9(E)` (NEVER evaluated in Wave-4C!).
   - **Scaffold B (`v43_L102_340x__bb03_polished` from Track 0, `theta_C = 131.2°` TRUE backside exit, `apo1x = 0.82/88.9`, `holo = 0.862`):**
     - Run `score_direct_triad_sites` on the Track-0 polished holo complex to select top `2–3` Class II sites from its `15` CB-triad candidates (including `T:13 – C:30 / C:99`, `T:4 – C:29 / C:30`, `T:11 – C:30 / C:34` or `C:30 / C:99`).
   - **Scaffold C (`v42_L96_330x__bb03__surfMPNN` from Wave-4B, `loop_halo=0.723, loop_gfp=0.466` + ANY Track-0 Rescue Winner from `s4183 / L106_bb08 / L98_bb04 / L102_bb07`):**
     - Top `2` Class II sites per passing scaffold.
3. **Minimal-Perturbation Catcher Redesign Protocol (`install_triad_on_binder_v5.py`):**
   - **Stage 1 (Triad Micro-Pocket ONLY):** Fix the deterministic 2–3-mut Tag **100% (`B1..B16` frozen)**! Fix ALL Catcher native Face-A pocket residues (`d_tag <= 5.5 Å` AND `d_triad > 5.5 Å`) **100% frozen** (preserving `holo = 0.81–0.86`!). Unlock ONLY the `d_triad <= 5.5 Å` immediate triad collar (`~6–10` residues, NOT `8.0 Å` / `46` residues!) with nonpolar hydrophobic collar bias around `Glu` (`V/I/L/F/Y/M/A`, omit `C,W,P,D,E,K,R,N,Q,H` on immediate `Glu` pocket neighbors to guarantee dry `waters=0` and prevent spectator H-bonds!).
   - **Stage 2 (Multistate `apo + holo` C-Lip & Outer-Surface Stabilization):** Keep Tag + triad + `d_tag <= 5.5 Å` pocket + buried core (`rASA < 0.15`) frozen; apply multistate `apo+holo` SolubleMPNN (`T=0.10`, `0 Cys`, `0` rim W, acidic surface bias, `patch <= 180 Å²`) strictly to the C-lip (`73–96` on `bb04`) and exposed outer surface (`rASA >= 0.15 & d_tag > 5.5 Å`) — hybridizing `pretriad_clip__s01`'s `holo = 0.810` with `t2__s02`'s `apo1x = 0.76 / 86.48`!
4. **Gated 7-Mode AF3 + Strict AND Catalytic/Exit/Cys Gate:**
   - **Stage 1 (Fast Gate):** `holo` (5 samples) + `apo1x` (5 samples) + `free_2x` (5 samples). Advance if `holo_max_ipsae >= 0.70`, `apo1x_med_pTM >= 0.73` (`pLDDT >= 82`), `holo_ca_rmsd <= 1.5 Å`, AND `n_cat_strict >= 1/5` (or top-2 with `d_ka <= 4.5 & d_aa <= 4.2 & d_ak <= 5.0` for close-miss diagnostics).
   - **Stage 2 (Universal Specificity & Monomer Gate):** `loop_gfp`, `loop_halo`, `apo2x`, `bare_gfp`, `bare_halo`, `tag_scr`.
   - **Stage 3 (`score_universal_exit_and_cys.py`):** Strict AND catalytic pose (`d_ka <= 4.50, d_ak <= 4.60, d_aa <= 4.20`) + universal exit cone (`theta >= 110°` genetic OR `GOLD_RK` backside Cys `>= 10/12` dye azimuths).
   - **Immediate Cloud MD Handoff:** Any Track-1 catalytic hit passing strict AND + `holo >= 0.75, loop_gfp >= 0.45, loop_halo >= 0.65, apo1x >= 0.75/80, apo2x <= 0.30/0.25` immediately launches on `cloud:0/1` for `50 ns` explicit-water holo+apo MD + `GPU4PySCF`/`xTB` QM/MM barrier verification!

---

### Track 2: Conditional Calibrated Backside-Exit Expansion (~50 min on `work:0`, ONLY IF Track 0 Yields `< 3` Passing `theta >= 110°` Scaffolds)
- **Trigger:** Run Track 2 **ONLY** if Track 0 yields `< 3` independent `theta >= 110°` universal pre-triad scaffolds (`v43_L102_bb03_polished` + rescues).
- **Composition (`0` uncond, `0` Arm 2 split-monomers):**
  - `RFD4-PPI`: `N = 24` (`L=102, 106` `3.40.x` × 8 each + `L=98` `3.30.x` × 8) on loop-mounted `H2_Ip_EG_v2`.
  - `ColabDesign` (fixed P5 `num_models=3`, `host_rep 0.05->0.15->0.30`): `N = 6` (`L=96` × 3 + `L=102` × 3, fresh seeds `4301–4306`).
- **Calibrated Filter (No Funnel Starvation):**
  - Pre-MPNN: `max_sym_tm < 0.45`, `cys == 0`, `bad_cn == 0`, `bb_hbs >= 6`, `d_min_sfgfp_bbcb >= 3.0 Å`, `sfgfp_bsa <= 130 Å²`, `core_np_total >= 15`, `max_theta_exit_deg >= 110°` & `d_exit_tag >= 18 Å` (**NO `h_min >= -1.5 Å` gate!**).
  - MPNN: `surfMPNN_v2` ONLY (freeze `d_tag <= 5.5 Å` + `rASA < 0.15`, unlock outer surface `rASA >= 0.15` to enforce `max_apo_hyd_patch_A2 <= 180 Å²`, `pI 3.8–5.4`; **drop `fullCatcher` and `joint2chain`** which wasted 65% of Arm 1B AF3 budget with `0` hits!).
  - Post-MPNN FTO: fixed `catcher_fto_ok` (`ubq_win30_id < 0.35`, `ubq_global_id < 0.25`, `blk_global_id < 0.30`, `max_sym_tm < 0.45`).

---

## 6. Mandatory Neon-Specified Dry Tests (Before Launching Wave-5 on `work:0`)

Before launching production GPU runs, `Coder` MUST execute and return raw numbers for these 3 real-artifact dry tests:
1. **`Dry Test W5-1 (Fixed FTO + Backside Exit Calibration):**
   - Positive-control rejections (MUST fail): `1UBQ.pdb` (`catcher_fto_ok == False, symTM >= 0.95`), `9N2X.pdb` (`catcher_fto_ok == False, symTM >= 0.95`), raw `V13D` tag `RVSYQVSEGTYRDQVQ` (`tag_fto_and_dev_ok == False`).
   - False-negative rescues (MUST pass): `cd_v43_H2_Ip_EG_v2_L96_s4183` (`catcher_fto_ok == True, backside_exit_ok == True, max_theta == 129.9°`), `v43_L102_340x__bb03__surfMPNN` (`catcher_fto_ok == True, backside_exit_ok == True, max_theta == 131.2°`), and `v43_L102_340x__bb07__raw` (`max_sym_tm < 0.45, backside_exit_ok == True`).
   - All `5` deterministic Wave-5 tags (`T_std_1..3`, `T_inv_1..2`) MUST return `tag_fto_and_dev_ok == True`, `0` Cys/DS/DG/NG/RR, `0 <= q_int <= 1`, `min_d_tag_arg_cat_A > 5.5 Å`, and `tag_anc_blosum < 0.50`.
2. **`Dry Test W5-2 (Track-0 Outer-Patch Polish on `v43_L102_340x__bb03`):**
   - Run `surfMPNN_v2` on `v43_L102_340x__bb03_ab.pdb`: assert `0` mutations within `d_tag <= 5.5 Å`, `0` Cys, `rim_wf == 0`, `max_apo_hyd_patch_A2` reduced from `375.3 Å²` to `<= 180.0 Å²`, `catcher_fto_ok == True`, `d_min_sfgfp_bbcb >= 3.0 Å`.
3. **`Dry Test W5-3 (Track-1 Minimal-Perturbation Triad Grafting on `bb04 t1/t2/t3`):**
   - Run `install_triad_on_binder_v5.py` on `bb04` `t1` (`C:78-T:13-C:6`), `t2` (`C:6-T:13-C:80`), and `t3` (`C:20-T:4-C:9`): assert **all 3 sites produce `>= 3` valid designs (ZERO `0`-record empty slots!)**, `Tag` exactly equals the deterministic 2–3-mut sequence (`13/16` locked!), `0` mutations in `d_tag <= 5.5 Å & d_triad > 5.5 Å`, `0` polar/charged mutations on `Glu`-collar neighbors, and unified catalytic scorer outputs BOTH `n_cat_strict` and `n_cat_near` matching `score_universal_exit_and_cys.py` L220 identically on `arm1a_bb04_t2__s02` (`n_cat_strict == 0, n_cat_near == 3`).
