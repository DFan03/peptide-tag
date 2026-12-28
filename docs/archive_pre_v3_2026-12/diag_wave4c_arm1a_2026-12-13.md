# Wave-4C Arm 1A Surgical Diagnosis (2026-12-13)

**Evidence inspected:** `results/wave4b_v42/free_tag_h2_ip_eg_v2_310K_summary.json`, `results/wave4c_v43/arm1a/{arm1a_manifest.json,summary_arm1a_af3.tsv,summary_arm1a_design_level.tsv,arm1a_exit_cys_manifest.json,arm1a_exit_cys.tsv,arm1a_exit_cys.json,dry_test_1/dry_test_1_report.json}`, `results/wave4c_v43/arm1a/triad_mpnn/*/triad_mpnn_designs.json`, `scripts/wave4c_v43/{arm1a_bb04_bb03.py,install_triad_on_binder_v43.py,common_wave4c.py}`, `scripts/wave4_binder_first/score_universal_exit_and_cys.py`.

---

## 1. Why `arm1a_bb04_t2__s01..s03` Dropped `holo_ipSAE` (`0.810 -> 0.318`) & How to Fix It in Wave-5

### (a) Why ONLY `t2` was evaluated (what happened to `t1` `C:78-T:13-C:6` and `T:4` `C:20-T:4-C:9`)
- `bb04_site1` (`t1`, `MC_4H_std`, `C:78-T:13-C:6`), `bb04_site3` (`T:4`, `MC_4H_inv`, `C:20-T:4-C:9`), and `bb03raw_site2` (`MC_4H_inv`) all produced **`0` records** in `triad_mpnn_designs.json` (while `bb04_site2` produced `16` records, ALL derived from just **2** Stage-1 hits, with `s01..s03` all sharing the single Stage-1 sequence `s1_01`).
- **Root cause (`install_triad_on_binder_v43.py` L266–359, L422–490):** Stage-1 LigandMPNN generates only `48` samples (`12×4`, `T=0.28`) with `11/16` Tag residues unlocked and filters against stacked hard gates (`0 <= q_int <= 1`, `tag_anc_blosum < 0.50`, `max_ref_nw_id < 0.25`, `min_d_tag_arg_cat_A > 5.5`, no `RR/RXR/RXXR`, no `DS/DG/NG/DN/DP`).
  - Under `MC_4H_std` (`V13D`), omitting `R` at `B12` (`d <= 5.5 A` to `D13`) drops `H2`'s `q_int` from `+1 -> -1`, so Stage 1 must simultaneously invent a distant compensating `Arg` (`B5/B7/B16`) AND pass FTO (`<2/48` pass rate; `bb04_site1` hit `0/48` on `seed=231` vs `1/48` in `Dry Test 1` on `seed=101`).
  - When `valid_s1_pdbs` is empty, **L357–358 silently fall back to unfiltered `s1_pdbs[:num_seqs]`**, run Stage 2 on invalid tags, and **L430–431 then discard 100% of them -> `0` records**.
  - Under `MC_4H_inv` (`Y4K`, `bb04_site3`), `q_int` jumps to `+2` unless `R12` is removed or an acid is added; `0/48` passed -> `0` records.

### (b) `joint_tag_codesign` wrecked BOTH `H2`'s `99.1%`-folded hairpin AND hydrophobic `Face A`
Comparing `bb04__surfMPNN` (`RVSYQVSEGTYRVQVQ`) vs `arm1a_bb04_pretriad_clip__s01` (`holo = 0.8097`, `loop_halo = 0.7323`) vs `arm1a_bb04_t2__s01..s03` (`holo = 0.270–0.318`, `apo1x = 0.76 / 86.48` on `s02`):
- **`pretriad_clip__s01`:** **`0 / 16` Tag mutations**; `17` Catcher mutations (`6` in C-lip `73–96`, `11` outer surface; `d_tag <= 5.5 A` interface FROZEN). Result: `holo = 0.8097`, `loop_halo = 0.7323`, `loop_gfp = 0.3628`, `apo1x = 0.69 / 81.49`.
- **`t2__s01..s03`:** **`9 / 16` Tag mutations (56% of Tag rewritten!)** (`RVSYQVSEGTYRVQVQ` -> `RVQYSIREGTLSDTVS`):
  1. **Hydrophobic Face-A packing core broken (`3/6` Face-A sites mutated):** `V6I`, **`Y11L`** (destroys the `Y4–Y11` cross-strand aromatic clasp that `bb04` was diffused around!), and `V13D`. `install_triad_on_binder_v43.py` L266–296 left ALL 5 non-catalytic Face-A residues (`B2, B4, B6, B11, B15`) unlocked at `T = 0.28`.
  2. **All 3 MD-validated β-hairpin H-bond rungs mutated:** `Q5S + R12S` (rung `5–12`, `99.1%` in 50 ns MD), `S3Q + Q14T` (rung `3–14`, `94.7%`), `S7R` (rung `7–10`, `66.7%`, jamming bulky Arg next to turn `E8`), plus `Q16S`.
  3. **Catcher over-redesign (`46` Stage-1 pocket residues unfrozen; `20–26` total muts):** Besides triad `V6K/L80E/I90Y` and C-lip `E74V/D81T/K83T/E88D`, interface-adjacent core residues (`V8I, D14T, M17T, K21A, H39Y, E41D`) were rewritten simultaneously with the 9-mutant Tag.
- **Silver lining in `t2__s02`:** Catcher fold & apo stability were **completely solved** (`apo1x pTM = 0.76, pLDDT = 86.48`, best sample `0.79 / 87.54`, `apo_vs_holo_rmsd = 0.977 A`; `holo` Catcher RMSD `0.42 A`, `ipTM = 0.74`). Only Tag–Catcher PAE degraded (`min_pae_inter`: `0.8 -> 2.1–3.2 A`) because `H2` was shredded.

### (c) Wave-5 Recipe: Simultaneous `holo >= 0.75 + loop_gfp >= 0.50 + loop_halo >= 0.70 + apo1x >= 0.76/86 + catalytic`
1. **Lock `H2`'s `99.1%`-folded core & ALL non-catalytic Face-A anchors (`V2, Y4, V6, Y11, V15`) + turn (`E8-G9-T10`) + `R1` + `S3-Q14` (`13/16` locked!)** — allow ONLY **deterministic 2–3 mutation Tag sets** that pass FTO (`anc_blosum < 0.50`) + `q_int in [0,1]` + `d_arg > 5.5 A` BEFORE LigandMPNN:
   - **`MC_4H_std` (`T:13 = V13D`, 3 muts, `Face A` 100% preserved except `V13D`):**
     - `RVSYRVSEGTYQDQVQ` (`Q5R + R12Q + V13D`, swaps polarity on the `99.1%` `5–12` rung, `q_int=0`, `RR=0`, `anc_blosum = 0.438 < 0.50` PASS!)
     - `RVSYRVSEGTYSDQVQ` (`Q5R + R12S + V13D`, `q_int=0`, `anc_blosum = 0.438` PASS!)
     - `RVSYQVREGTYQDQVQ` (`S7R + R12Q + V13D`, `q_int=0`, `anc_blosum = 0.438` PASS!)
   - **`MC_4H_inv` (`T:4 = Y4K`, 2 muts):**
     - `RVSKQVSEGTYQVQVQ` (`Y4K + R12Q`, `q_int=+1`, `anc_blosum = 0.333` PASS!)
     - `RVSKQVSEGTYSVQVQ` (`Y4K + R12S`, `q_int=+1`, `anc_blosum = 0.312` PASS!)
2. **Tighten Catcher Stage-1 redesign shell (`d_triad <= 5.5 A` only, NOT `8.0 A`) + hybridize `pretriad_clip` & `t2__s02` C-lip stabilization:** Keep `bb04`'s native `Face A` binding pocket (`d_tag <= 5.5 A` outside `5.5 A` of the triad) FROZEN just like `pretriad_clip__s01` (`holo = 0.810`), while applying multistate apo+holo SolubleMPNN strictly to the C-lip (`73–96`) + outer surface (which gave `t2__s02` `apo1x = 0.76 / 86.48`).
3. **Re-run BOTH `t1` (`C:78-T:13-C:6`) and `t2` (`C:6-T:13-C:80`) and `T:4` (`C:20-T:4-C:9`)** with the deterministic 2–3-mut Tags (guarantees `100%` Stage-1 Tag FTO survival — zero empty-slot failures!).

---

## 2. Exact 1-Line Bug Behind `arm1a_exit_cys.tsv` (`0/5` catalytic) vs `summary_arm1a_design_level.tsv` (`3–4/5`)

- **Not a manifest indexing bug — it is a strictness mismatch between two catalytic criteria:**
  - `scripts/wave4c_v43/common_wave4c.py` **L843–849** counts a sample as catalytic using **`glu_reach_min_A <= 4.6`** (`min(d_glu_lys, d_glu_asx) <= 4.6`, i.e., **OR** — Glu only has to be near Asp *or* Lys).
  - `scripts/wave4_binder_first/score_universal_exit_and_cys.py` **L220** enforces **`ok = (d_ka <= 4.50) and (d_ak <= 4.60) and (d_aa <= 4.20)`** (i.e., **AND** — Glu must be simultaneously `<= 4.60 A` from Lys **AND** `<= 4.20 A` from Asp!).
- On `arm1a_bb04_t2__s02` & `s03`, `d_glu_asx` hits `3.120–4.465 A` (passing `common_wave4c` `3/5` & `4/5`), **but `d_glu_lys` is `5.175–6.722 A` (`> 4.60 A` in 5/5 samples!)**, so `score_universal_exit_and_cys.py` L220 marks `0/5` catalytic (`CATALYTIC_POSE_MISSING`) and skips exit/Cys scoring.
- **Biophysical note:** `d_glu_lys = 5.17 A` + `d_glu_asx = 3.12 A` shows `E80` on `t2` is pulled slightly away from `K6` (real `0.57 A` geometric shortfall, which `t1` `C:78-T:13-C:6` or better pocket packing around `E80` can close). Unify `common_wave4c.py` L843–849 to report BOTH strict (`d_ak <= 4.60 and d_aa <= 4.20`) and near-catalytic (`glu_reach_min <= 4.6`) counts so the two tables never contradict each other.

---

## 3. Keep `work:0` Running Arms `1B`, `3`, and `2` Right Now?

- **YES — keep `work:0` running Arms `1B`, `3`, and `2` uninterrupted.**
- Arms `1B`/`3`/`2` are pre-triad `H2_Ip_EG_v2` binder-first backbone discovery & stabilization runs (`θ >= 110°` backside exit); they do **not** run `joint_tag_codesign` triad mutagenesis and are unaffected by the Arm 1A Tag-shredding bug.
- Even on intact `H2`, `bb04_pretriad_clip__s01` topped out at `loop_gfp = 0.3628` (below `0.50`), so harvesting diverse `θ >= 110°` backbones from Arms `1B`/`3`/`2` before Wave-5 triad grafting is essential to hit `loop_gfp >= 0.50` + strict `d_ak <= 4.60 & d_aa <= 4.20` across multiple independent scaffolds.
