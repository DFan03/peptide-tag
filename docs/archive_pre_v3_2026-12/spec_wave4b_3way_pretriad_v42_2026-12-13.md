# Wave-4B (`v4.2`) 3-Way Pre-Triad Benchmark Specification

**Date:** 2026-12-13  
**Author:** Scientist (`gemini-4-neon-high`, `sci-r9c-wave4b`)  
**Status:** Production-ready specification resolving 100% of Round 9B blocking patches (`1–7`) from [audit_round9b_wave4b_carbon_2026-12-13.txt](file://<HOME>/protein-design/peptide_tag/docs/audit_round9b_wave4b_carbon_2026-12-13.txt) and [postmortem_wave4_v41_stage1_2026-12-13.md](file://<HOME>/protein-design/peptide_tag/docs/postmortem_wave4_v41_stage1_2026-12-13.md).  
**Work Root:** `work:<DATA_ROOT>/peptide_tag/wave4b_v42/`  
**Repo Scripts Target:** `<HOME>/protein-design/peptide_tag/scripts/wave4b_v42/` (plus global 1UBQ skip-bug deletion in `scripts/wave4_binder_first/{arm1_rfd4_insitu,arm2_colabdesign_insitu}.py`).

---

## 0. Executive Summary & Completed Wave-4 `v4.1` Stage-2 Check

### Wave-4 `v4.1` Stage-2 Status (Verified Directly on `work` `af3_stage2/preds/`)
- All 24 Stage-2 AF3 control fold jobs finished (`wave4_v41_stage2.log: Done running 24 fold jobs.`; `run_wave4_funnel.py` PID `1940023` is finishing final TSV aggregation, so `summary_wave4_stage2_af3.tsv` is not yet flushed to disk; all raw `summary_confidences.json` were inspected directly).
- **`rfd4_T3_L94_cath__bb08_t1__s01` is the sole Stage-2 Tag-binding signal:** mechanical end-pinning inside unseen `HaloTag7SS` (`loop_halo`) jumped binding to **`ipTM = 0.800`**, **`max_ipSAE_tag = 0.4006`** (`med = 0.3784`, `ipSAE_nontag = 0.0148`) vs bare-host negatives (`bare_host_halo ipTM = 0.240`, `bare_host_gfp ipTM = 0.210`), with `loop_gfp` reaching `ipTM = 0.610` (`ipSAE_tag = 0.1167`, `nontag = 0.0000`). However, it still fails specificity (`tag_scrambled ipTM = 0.470`), `apo2x` (`ipTM = 0.300`), and `apo1x` stability due to Wave-4's synthetic coil target + whole-chain MPNN core overwrite.
- **All 7 other unique Stage-2 survivors failed (`0/7`):** `loop_gfp ipTM = 0.160–0.340` and `loop_halo ipTM = 0.120–0.430` across `bb02`, `T2_bb08`, `bb03`, `bb04`, `bb10`, `bb05`, `bb06`; moreover, `bb04` (`tag_scrambled ipTM = 0.590`) and `bb10` (`tag_scrambled ipTM = 0.510`) bound scrambled Tag better than native `T3`, and `bb02`/`bb05` collapsed into `apo2x` homodimers (`ipTM = 0.570`/`0.670`).

### Wave-4B `v4.2` Objective
Execute a **strictly fair, zero-tool-bias, pre-triad 3-way binder bake-off** (**Track A: Fixed `RFD4-Proteina` PPI** vs **Track B: `BoltzGen v0.3.2` Pure Binder** vs **Track C: Fixed `ColabDesign` BindCraft 3-Stage + Stage-4 PSSM Semigreedy**) on an **AF3-verified, crystal-backbone, hygiene-clean autonomous 16-aa β-hairpin** grafted radially onto intact `sfGFP` Loop A (`Glu172–Asp173`, 2-aa `GS`/`SG` stems). **ZERO triad installation and ZERO production scaling** occur until at least one generator passes the locked Step-1 Pre-Triad Gate (`holo + apo1x + matched-GS/SG loop_gfp + apo2x + unseen loop_halo`).

---

## 1. Step 0 — Crystal Type I'/II' β-Hairpin Templates, Strict Hygiene, Outward `+Face-A` Grafting & 3-Mode AF3 Self-Consistency Gate

### 1.1 Crystal `[N,CA,C,O]` Backbone Extraction & Coordinate Verification
**Source PDB (verified on `work`):** `<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb` (Chain `A`, high-resolution `sfGFP`).

Direct coordinate and dihedral inspection of `2B3P.pdb` confirms **two textbook 16-aa 2:2 β-hairpin `[N,CA,C,O]` backbones** with 8 crystal cross-strand `N–H···O` H-bonds (`(1,16), (3,14), (5,12), (7,10)`), `d_NC <= 4.3 Å`, and exact symmetric 3+3 alternating `+Face-A` parity:

| Backbone ID | Source Span (`2B3P:A`) | Hairpin Class | `L` | Crystal `d_NC` / `d_CA` | Crystal Cross-Strand HBs | Turn `pos 8, 9` (`φ, ψ`) | Verified `+Face A` (`dot(CB-CA, +n_sheet) > 0`) | Verified `-Face B` (`dot < 0`, H-bond rungs) |
| --- | --- | --- | ---: | :---: | ---: | --- | --- | --- |
| **`BB_Ip`** | `16–31` | **2:2 Type I'** | 16 | `3.84 Å` / `4.71 Å` | **8** | `(+50.4°, +36.8°)`, `(+91.9°, -8.4°)` | **`{2, 4, 6}` (S1) + `{11, 13, 15}` (S2)** | **`{1, 3, 5, 7}` + `{10, 12, 14, 16}`** |
| **`BB_IIp`** | `109–124` | **2:2 Type II'** | 16 | `4.27 Å` / `5.45 Å` | **8** | `(+75.9°, -131.8°)`, `(-94.9°, +4.1°)` | **`{2, 4, 6}` (S1) + `{11, 13, 15}` (S2)** | **`{1, 3, 5, 7}` + `{10, 12, 14, 16}`** |

> **Coordinate Audit Note on `2B3P:A:151–164` (`L = 14`):** Direct dihedral measurement of `2B3P:A:151–164` shows `pos 6–9` has `(φ,ψ) = (-49°,-48°), (-53°,-45°), (-95°,+8°), (+51°,+42°)` (a 4-residue `αR-αR-αL` loop with a `pos 4` β-bulge breaking alternating `+Face A/-Face B` parity). Therefore `2B3P:A:151–164` is **NOT used**; **`2B3P:A:16–31` (Type I' 2:2)** and **`2B3P:A:109–124` (Type II' 2:2)** are locked as our crystal `[N,CA,C,O]` backbones.

### 1.2 Hard Bans & Strict Pre-Triad Tag Sequence Rules
- **HARD-BANNED Coordinates & Sequences:**
  1. **`1UBQ` (`1UBQ:1-16`, Ubiquitin):** FTO blacklist + BoltzGen/AF3 memorization magnet — NEVER use coordinates or sequence.
  2. **`CLN025`, `TrpZip1/2/4`, unmutated WT `1PGB` (`GB1` `W43`)**: Violate non-sticky aromatic & charge rules.
  3. **Unmutated WT `2B3P` sequences** (`VELDGDVNGHKFSVRG`, `RAEVKFEGDTLVNRIE`): Tandem repeat inside `sfGFP` causes co-translational strand-swapping and Chimeric-MSA leakage. Enforce **`< 25%` aligned seqID** (`<= 3/16` matches) against `2B3P:16-31`, `2B3P:109-124`, `1UBQ:1-16`, `1PGB:41-56`, AND `< 35%` against all blacklisted Catcher/Tag sequences.
- **HARD-BANNED Residues & Motifs (Pre-Triad Tag):**
  - **`0` `K` (Lys) in pre-triad Tags!** *(Explicit fix of Round 9B's `RVTYEVTQGTYKVQVE`: replaced `K12 -> R12` -> `RVTYEVTQGTYRVQVE` so zero non-catalytic Lys amine can ever compete for Stage-2 spontaneous isopeptide crosslinking!)*
  - **`0` `C` (Cys), `0` `W` (Trp), `0` `P` (Pro), `Y + F <= 2`**, `0` contiguous `[VILFYM]{2,}` hydrophobic runs.
  - **Zero `check_tag_hygiene()` regex violations** (`scripts/denovo_bakeoff_v21/score_bakeoff_filters.py:502-545`):
    - Deamidation/isomerization: `NG|NS|NT|NA|NH|DG|DS|DN|DP`
    - Glycation / SUMO: `GK|KG|[HDK]K|K[HDK]|[IVLFYM]K.[ED]`
    - Dibasic / furin: `RR|RK|KR|KK|R.R|R..R`
    - N-glycan sequon: `N[^P][STC]`
    - Cis-Pro / C-term cleavage: `[YFW]P|PP|DP|([KR]|AA|VA|LA|IA)$`
  - **Physicochemical bounds:** `KD GRAVY <= -0.40` (and `>= -0.90` to retain `+Face-A` binding grip), `max_win5 <= +0.60`, internal net charge `q_int = R - (D + E) in [0, +1]`.
  - **Turn chemistry matched to crystal dihedral class:** `Q8–G9` or `E8–G9` for Type I' (`2B3P:A:16-31`); `G8–T9` or `G8–S9` for Type II' (`2B3P:A:109-124`).

### 1.3 Concrete Verified 16-aa Candidate Step-0 Sequences (`100%` Hygiene-Verified)
All 3 primary candidates (plus optional 4th `H4_IIp_GS`) were programmatically verified against `check_tag_hygiene(..., "track1b")`, `0 K`, `q_int in [0, +1]`, and `< 25%` seqID to all reference hairpins:

| Template ID | Crystal `[N,CA,C,O]` Backbone | 16-aa Sequence (`1..16`) | Turn (`8–9`) | `+Face A` (`2,4,6` / `11,13,15`) | `-Face B` (`1,3,5,7` / `10,12,14,16`) | `K` | `q_int` | `GRAVY` | `max_win5` | Max Ref seqID (`16-31`/`109-124`/`1UBQ`/`1PGB`) |
| --- | --- | --- | :---: | :---: | :---: | ---: | ---: | ---: | ---: | :---: |
| **`H1_Ip_QG`** | `2B3P:A:16–31` (Type I') | **`RVTYEVTQGTYRVQVE`** | `Q–G` | `V2,Y4,V6` / `Y11,V13,V15` | `R1–E16`, `E5–R12`, `T3,T7,T10,Q14` | **0** | `0` | `-0.706` | `+0.580` | `18.8%` (`6.2 / 18.8 / 12.5 / 6.2%`) |
| **`H2_Ip_EG`** | `2B3P:A:16–31` (Type I') | **`RITYRVTEGTYEVQVQ`** | `E–G` | `I2,Y4,V6` / `Y11,V13,V15` | `R5–E12`, `R1–Q16`, `T3,T7,T10,Q14` | **0** | `0` | `-0.688` | `+0.440` | `12.5%` (`6.2 / 12.5 / 6.2 / 0.0%`) |
| **`H3_IIp_GT`** | `2B3P:A:109–124` (Type II') | **`RVTYEVTGTTYRIQVQ`** | `G–T` | `V2,Y4,V6` / `Y11,I13,V15` | `E5–R12`, `R1–Q16`, `T3,T7,T10,Q14` | **0** | `+1` | `-0.512` | `+0.580` | `18.8%` (`0.0 / 18.8 / 18.8 / 6.2%`) |
| *`H4_IIp_GS` (opt.)* | `2B3P:A:109–124` (Type II') | **`RVTYEVTGSTYRVQVQ`** | `G–S` | `V2,Y4,V6` / `Y11,V13,V15` | `E5–R12`, `R1–Q16`, `T3,T7,T10,Q14` | **0** | `+1` | `-0.537` | `+0.580` | `18.8%` (`0.0 / 18.8 / 6.2 / 0.0%`) |

**Mandatory Programmatic Assertions in `build_wave4b_crystal_targets.py`:**
1. `assert check_tag_hygiene(seq, "track1b")["tag_hygiene_pass"] is True`
2. `assert all(aa not in seq for aa in ("K", "C", "W", "P"))` and `seq.count("Y") + seq.count("F") <= 2`
3. Verify `sign(dot(CB_i - CA_i, +n_sheet)) > 0` for all `i in {2, 4, 6, 11, 13, 15}` on the extracted crystal backbone (where `+n_sheet = normalize(cross(CA_6 - CA_1, CA_16 - CA_1))`); flip `+n_sheet -> -n_sheet` if needed so `v_FaceA` is unambiguously the unit normal pointing out of `{2,4,6,11,13,15}`.

### 1.4 Grafting Fix: Outward `+Face-A` Azimuthal Orientation (`Patch 2`)
In `build_wave4b_crystal_targets.py`, replace `_build_canonical_uhairpin()` with crystal `[N,CA,C,O]` extraction from `2B3P.pdb`, graft onto `sfGFP` Loop A (`Glu172–Asp173`) with **matched 2-aa `GS` (N-stem) and `SG` (C-stem)** (`total_len = 238 + 2 + 16 + 2 = 258 aa`, Tag at 1-based positions **`175..190`**), and fix `_graft_uhairpin_on_sfgfp`:
- Sweep `az0` in `range(0, 360, 15)` (24 angles).
- **Hard Azimuthal Orientation Constraint (reject any `az0` failing this before scoring `best_score`):**
  1. `hits_14A(cent_Tag + 5.0 * v_FaceA) == 0` (ZERO `sfGFP` heavy atoms within `14.0 Å` of the `+Face-A` binding hemisphere center).
  2. **`dmin_sfGFP(cent_Tag + 8.0 * v_FaceA) >= dmin_sfGFP(cent_Tag - 8.0 * v_FaceA) + 1.5 Å`** (`+Face A` strictly faces further away from the `sfGFP` barrel than `-Face B`, eliminating Wave-4's inward-tilted `+Face A` bug!).
- **OpenMM Sidechain/Linker Relaxation (`amber14-all.xml`, `k = 600` on crystal Tag `[N,CA,C,O]`, `k = 50000` on `sfGFP` barrel):** Because the input Tag backbone is now a genuine 8-H-bond crystal hairpin, `k = 600` preserves the exact crystal H-bond ladder while relaxing sidechains and `GS`/`SG` stems.
- **Input-PDB Preflight Assertions (ALL mandatory before Step-0 AF3):**
  - `clashes_lt2p4 == 0`, `d_NC <= 5.0 Å`, `axis_tilt_deg <= 15.0°`, `d_min_tag_sfgfp >= 5.5 Å`, `d_min_apical_sfgfp >= 12.0 Å`, **`intra_tag_bb_hbs >= 7`** (`N..O <= 3.5 Å`, `|i-j| >= 3`), `dssp_E_count >= 12 / 16` (`>= 75%`), `hits_14A(+FaceA) == 0`, and `dmin8(+FaceA) - dmin8(-FaceA) >= 1.5 Å`.

### 1.5 Mandatory Pre-Design 3-Mode AF3 Self-Consistency Gate (`~6 min` on `work:0`)
Run AF3 on all 3 (or 4) candidates (`9–12` AF3 jobs total, `seed=101`, 5 samples each) **BEFORE launching ANY binder generator**:
1. **`sfGFP-LoopA` (`Chimeric-MSA`, WT `sfGFP` MSA + single-seq `GS+Tag+SG` insert, `258 aa`):**
   - Tag `CA-RMSD <= 1.5 Å` to grafted crystal template (`median` over 5 samples)
   - `d_NC <= 5.5 Å` (`N(175)–C(190)`)
   - `>= 5` intra-tag cross-strand backbone H-bonds (`N..O <= 3.5 Å`)
   - `>= 75%` DSSP `E` (or `>= 10/14` strand residues in β H-bond ladder)
   - Mean Tag `CA pLDDT >= 75.0` (read strictly from `_atom_site.B_iso_or_equiv`)
   - `sfGFP` barrel core `CA-RMSD <= 1.0 Å`
2. **`Free-Tag 1×` (`AF3_1seq`, `16 aa` monomer):**
   - Median `CA-RMSD <= 1.8 Å` AND best-of-5 `CA-RMSD <= 1.5 Å` to crystal template
   - Median `d_NC <= 6.0 Å`
   - `>= 4` cross-strand backbone H-bonds
   - `0` α-helical residues
   - Mean Tag `CA pLDDT >= 62.0` (calibrated so non-sticky 16-aa hairpins are not deadlocked by single-chain terminal breathing)
3. **`Free-Tag 2×` (`AF3_1seq`, `16+16 aa` homodimer anti-amyloid control):**
   - **`max_ipSAE < 0.20`** AND **`max_ipTM < 0.30`**

**Template Lock Rule:** If `>= 1` candidate passes all 3 modes, lock the **#1 ranked passer** (`H_win`, ranked by highest `sfGFP-LoopA` Tag pLDDT + lowest `Free-Tag 1×` median RMSD) as the **single common target** for Tracks A, B, and C so the 3-way bake-off is 100% controlled. *(If `0/4` pass Step 0, STOP immediately and escalate to Scientist — do NOT launch Step 1 on a broken target!)*

---

## 2. Step 1 — Equalized 3-Way Pre-Triad Benchmark (`5 + 5 + 5 = 15` Unique Designs)

All three tracks target the **exact same `sfgfp_Hwin.pdb` / `sfgfp_Hwin.cif`** (`258 aa`, Chain `A`, Tag at `175..190`, `GS` at `173..174`, `SG` at `191..192`) and share the **exact same bilateral `+Face-A` hotspot residues**:
- **Strand 1 `+Face-A` hotspots:** Tag `pos 4 (Tyr)` = Chain `A` res **`178`** AND Tag `pos 6 (Val)` = Chain `A` res **`180`**
- **Strand 2 `+Face-A` hotspots:** Tag `pos 11 (Tyr)` = Chain `A` res **`185`** AND Tag `pos 13 (Val/Ile)` = Chain `A` res **`187`**
*(Exact 1-based Chain `A` indices `[178, 180, 185, 187]` — 2 on S1 + 2 on S2, strictly `+Face A`, zero `-Face B`, zero turn, zero stem!)*

### 2.1 Unified Pre-AF3 Geometry, Core, Symmetry & FTO Filter (ALL 3 Tracks)
**CRITICAL GLOBAL FTO FIX (`Patch 4`):** Delete `if "1ubq" in rp.stem.lower(): continue` in `scripts/wave4_binder_first/arm1_rfd4_insitu.py:252` and `scripts/wave4_binder_first/arm2_colabdesign_insitu.py:260`, and enforce the following identical pre-AF3 filter across Tracks A, B, and C:
- **Length:** `L_c in [94, 104]` (strictly above 73–76 aa Ubiquitin memorization regime).
- **Zero Cys:** `"C" not in catcher_seq` (hard filter before AF3).
- **Backbone & Core Quality (Wave-2B Parity):** `bad_cn == 0` (`C(i)–N(i+1) <= 1.60 Å`), `Rg in [11.0, 13.5] Å`, `count_nCA10_ge14 >= 35` (real folded hydrophobic core!).
- **Zero `sfGFP` Host Collision:** `sfgfp_bsa_1sided == 0.0 Å²` AND `d_min_sfgfp_heavy >= 5.0 Å`.
- **Bilateral Tag Engagement:** `tag_bsa_2sided in [1450, 2600] Å²`, `bb_hbs >= 6` (or `>= 5` for ColabDesign before semigreedy), AND **bilateral contacts on BOTH Strand 1 (`175..181`) AND Strand 2 (`184..190`)**: `n_contacts_S1(<=4.5 Å) >= 3` AND `n_contacts_S2(<=4.5 Å) >= 3` (prevents Wave-4's single-strand clamping!).
- **Strict FTO & Anti-Ubiquitin Memorization Gate:**
  - `max_sym_tm < 0.45` against **ALL** PDBs in `<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs/` **INCLUDING `1UBQ.pdb`** (`1UBQ`, `2WW8`, `2X5P`, `4MLI`, `7A02`, `8BDW`, `9N2X`).
  - `< 25%` global AND 30-aa sliding-window seqID to `1UBQ`.
  - `< 30%` global seqID to all blacklisted Catcher sequences (`SpyCatcher`, `DogCatcher`, `SnoopCatcher`, `R2Catcher`, `split-DIPS`).
- **Strict Sequence Deduplication (`Patch 6`):** Deduplicate by `(catcher_seq, tag_seq)` SHA-1 hash across ALL candidates; assert **`15` unique sequences (`0` duplicate pairs)** before submitting to AF3.

---

### 2.2 Track A — Fixed `RFD4-Proteina` PPI Mode (`16` Backbones -> `5` Unique AF3 Candidates)

- **Environment & Binary:** `<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate` (`HF_HOME=<DATA_ROOT>/hf_cache`, `HF_HUB_OFFLINE=1`).
- **Backbone Rollout (`16` total across 4 YAMLs × `num_replicates=4`, `batch_size=4`):**
  - `L_c = 96`, Unconditional (`C_CATH` omitted): `4` backbones
  - `L_c = 102`, Unconditional (`C_CATH` omitted): `4` backbones
  - `L_c = 96`, `C_CATH = "3.30.x"` (2-layer α+β sandwich): `4` backbones
  - `L_c = 102`, `C_CATH = "3.40.x"` (3-layer αβα sandwich): `4` backbones
  - **CRITICAL (`Patch 3`):** NEVER pass `"3.30"` or `"3.40"` (`condition_resolution.py:149-151` requires 3-level `"3.30.x"` / `"3.40.x"` or omission!).
- **Exact Official PPI YAML Specification:**
  ```yaml
  rfd4_Hwin_L96_uncond:
    input: <DATA_ROOT>/peptide_tag/wave4b_v42/targets/sfgfp_Hwin.cif
    input_as_annotated_cif: false
    contig: "E1:96-96, /0, A1-258"
    conditions:
      C_CRDGRP:
        0:
          - select: "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"
      C_SEQ:
        true:
          - select: "sel('A/*/*/*')"
      C_HOT:
        true:
          - select: "sel('A/*/178/[CE1,OH]') or sel('A/*/180/CG1') or sel('A/*/185/[CE1,OH]') or sel('A/*/187/CG1')"
      C_SEQ_PROB_CYS:
        0.0:
          - select: "sel('*/E1')"
  ```
  *(Note: Exactly **6 sparse `+Face-A` sidechain tip atoms** split symmetrically 3 on S1 `[178:CE1,OH; 180:CG1]` + 3 on S2 `[185:CE1,OH; 187:CG1]`; **0 `CA` atoms**, **0 `-Face-B` atoms**. Matches official `geometric(p=0.2)` mean `~5` atoms. If `pos 13 (187)` is `Ile` (`H3_IIp_GT`), use `CG1` or `CD1` — verify atom name exists in CIF before running!)*
- **Exact CLI Flags (Official PPI Preset):**
  ```bash
  <DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate \
    inputs=<yaml> \
    recycle_strategy=medium/front_loaded \
    num_replicates=4 \
    batch_size=4 \
    prevalidate_inputs=true \
    compile_lengths=null \
    out_dir=<out_dir> \
    ~metrics
  ```
- **5-Slot Sequence Allocation (Empirically Comparing Raw RFD4 vs Core+Pocket-Frozen Surface-Only SolubleMPNN):**
  1. **Raw RFD4 Co-Designed (`seq 1` — `3` AF3 slots):** Take the top 3 passing backbones (ranked by bilateral contacts + `tag_bsa_2sided` + `ge14` + `bb_hbs`) that satisfy **`0 Cys`** and `pI in [3.6, 6.5]`. Use RFD4's native all-atom co-designed sequence **completely untouched** (`0%` overwrite!). *(If a top-3 backbone has exactly 1 non-interface `Cys`, allow single-site `C -> A/S` repair only as fallback when fewer than 3 native `0-Cys` backbones pass.)*
  2. **Core + Pocket-Frozen Surface-Only SolubleMPNN (`seq 2` — `2` AF3 slots):** On the top 2 passing backbones, compute `rASA_apo` on Chain A alone and `d_heavy_Tag` against Chain B:
     - **FREEZE (`fixed_positions`)**: ALL Catcher core residues (`rASA_apo < 0.20`) **AND** ALL Tag-pocket residues (`d_heavy_Tag <= 5.0 Å`, plus any residue with `rASA_apo < 0.25` OR `d_heavy_Tag <= 5.5 Å`).
     - **REDESIGN ONLY outer non-interface surface residues** (`rASA_apo >= 0.25` AND `d_heavy_Tag > 5.5 Å`) using `SolubleMPNN` (`solublempnn_v_48_020.pt`, **`temp = 0.10`**, **`omit_AA = "CW"`**, **`0.0` D/E bias** — ZERO acidifying bias!).
     - Assert `seq 2 != seq 1` and `0 Cys` -> `3 raw + 2 surface-polished = 5` unique Track A candidates.

---

### 2.3 Track B — `BoltzGen v0.3.2` Pure-Binder Mode (`16` Designs -> `5` Unique AF3 Candidates)

- **Environment & Binary:** `<DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen` (`--cache <DATA_ROOT>/pd/weights/boltzgen`).
- **Exact Pure-Binder YAML (`boltzgen_Hwin_binder.yaml` — ZERO catalytic motif pins):**
  ```yaml
  entities:
    - protein:
        id: B
        sequence: 94..104
    - file:
        path: <DATA_ROOT>/peptide_tag/wave4b_v42/targets/sfgfp_Hwin.cif
        include:
          - chain:
              id: A
        binding_types:
          - chain:
              id: A
              binding: 178,180,185,187
              not_binding: 1..172,193..258
  ```
  *(Coder MUST run `boltzgen check boltzgen_Hwin_binder.yaml` first to verify `0` schema/index errors and confirm `binding_types` resolves strictly to Tag `+Face A` `[178, 180, 185, 187]` and `not_binding` covers the entire `sfGFP` barrel `1..172, 193..258`!)*
- **Exact CLI Flags (`Patch 4` — Hard 0-Cys Mask + Filter):**
  ```bash
  CUDA_VISIBLE_DEVICES=0 <DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen run \
    boltzgen_Hwin_binder.yaml \
    --output <DATA_ROOT>/peptide_tag/wave4b_v42/trackB_boltzgen \
    --protocol protein-anything \
    --num_designs 16 \
    --budget 8 \
    --inverse_fold_avoid C \
    --additional_filters filter_cysteine=true \
    --devices 1 \
    --cache <DATA_ROOT>/pd/weights/boltzgen
  ```
- **Post-Filtering -> Top `5` Unique Candidates:** Parse all BoltzGen final/intermediate designed CIFs (`chain B = Catcher`, `chain A = sfGFP+Tag`), apply the **exact unified Section 2.1 filter** (`0 Cys`, `L in [94, 104]`, `bad_cn == 0`, `ge14 >= 35`, `sfgfp_bsa == 0.0`, `d_min_sfgfp >= 5.0 Å`, bilateral S1+S2 contacts `>= 3` each, **`symTM < 0.45` INCLUDING `1UBQ.pdb`**, `< 25%` seqID to `1UBQ`, deduplicated), rank by BoltzGen affinity/refolding + `tag_bsa_2sided` + `bb_hbs`, and select the **top `5` unique designs** for Step-1 AF3.

---

### 2.4 Track C — Fixed `ColabDesign` Official BindCraft 3-Stage + Stage-4 PSSM Semigreedy (`6` Trajs -> `5` Unique AF3 Candidates)

- **Environment & Tool:** `<DATA_ROOT>/pd/tools/ColabDesign` with `<DATA_ROOT>/pd/weights/af2` (`use_multimer=True, use_templates=True`, hoisted `mk_afdesign_model` per `(target_len=258, L_c)` bucket).
- **Rollout (`6` Trajectories):** `3` seeds at `L_c = 96` (`seeds 4101, 4142, 4183`) + `3` seeds at `L_c = 102` (`seeds 4201, 4242, 4283`). **NO rigid Kabsch seed pre-docking** (AF2 discovers natural poses seeded strictly by `opt["hotspot"] = [178, 180, 185, 187]`!).
- **Exact P0-Fixed Loss Function (`Patch 5`):**
  1. **Keep built-in unsliced `weights["i_ptm"] = 0.0`** (prevents `238-aa` `sfGFP` barrel magnet pull!).
  2. **Add Tag-Sliced `tag_i_ptm` Loss (`weight = 1.0`) in `_make_insitu_loss_callback`:**
     ```python
     from colabdesign.af.alphafold.common import confidence
     # residue_weights = 1.0 ONLY on Tag (175..190) + 2-aa GS/SG stems (173..174, 191..192) + Catcher; 0.0 on all 238 sfGFP barrel residues!
     tag_binder_mask = jnp.clip(tag_mask + linker_mask + binder_mask, 0.0, 1.0)
     tag_i_ptm_score = confidence.predicted_tm_score(
         logits=outputs["predicted_aligned_error"]["logits"],
         breaks=outputs["predicted_aligned_error"]["breaks"],
         residue_weights=tag_binder_mask,
         asym_id=inputs["asym_id"],
         use_jnp=True,
     )
     tag_i_ptm_loss = 1.0 - tag_i_ptm_score  # minimized -> maximizes Tag<->Catcher ipTM!
     ```
  3. **Full Loss Weights:**
     - `i_ptm = 0.0` (built-in unsliced — DISABLED!)
     - `tag_i_ptm = 1.0` (custom Tag-sliced `1 - ipTM`)
     - `i_pae = 1.0` (custom Catcher↔Tag sliced PAE)
     - `plddt = 0.5` (5× stronger than Wave-4's `0.1` so Catcher folds cleanly!)
     - `pae = 0.4`, `con = 1.0`, `i_con = 1.0`, `rg = 0.3`
     - `helix = -0.12` (binder-sliced `_get_helix_loss`, relaxed from Wave-4's destructive `-0.30` so α+β backing helices & β-turns survive!)
     - `host_rep` (C1-smooth `CB–CB < 9.0 Å` vs `sfGFP` `1..172, 193..258`): **gradual ramp `0.05` (Stage-1 soft) -> `0.35` (Stage-2/3 temp+hard & Stage-4 semigreedy)** (eliminates Wave-4's `17.5×` shock!).
- **Exact BindCraft 3-Stage + Stage-4 PSSM Semigreedy Schedule:**
  - `bias[:, AA_IDX["C"]] = -1e6` AND `rm_aa = "C"` (hard 0-Cys enforcement across all stages!).
  - **Stage 1 (Soft, `host_rep = 0.05`):** `model.design_3stage(soft_iters=65, temp_iters=0, hard_iters=0, ramp_recycles=True, models=[0,1,2], save_best=False)`
  - **Stage 2 + 3 (Temp + Hard, `host_rep = 0.35`):** `model.set_weights(host_rep=0.35)` -> `model.design_soft(45, temp=1.0, e_temp=0.01, models=[0,1,2], save_best=False)` -> `model.design_hard(10, temp=0.01, models=[0,1,2], save_best=True)` *(or `design_3stage(soft_iters=65, temp_iters=45, hard_iters=10, ramp_recycles=True)` with a stage hook bumping `host_rep` from `0.05 -> 0.35` at `iter 65`!)*.
  - **Stage 4 (Official BindCraft PSSM Semigreedy):** `model._tmp["best"] = {}` -> `model.design_pssm_semigreedy(soft_iters=0, hard_iters=32, tries=1, e_tries=1, models=[0,1,2], ramp_models=True, save_best=True)` with `rm_aa="C"` enforced in `prep_inputs(..., rm_aa="C")` + `bias[:, C] = -1e6`.
- **Selection -> Top `5` Unique Candidates:** Apply the unified Section 2.1 filter (`0 Cys`, `bad_cn == 0`, `d_min_sfgfp >= 5.0 Å`, `symTM < 0.45` incl `1UBQ`, deduplicated), rank by `tag_i_ptm - i_pae_tag`, and select the **top `5` unique designs** for Step-1 AF3.

---

## 3. Step-1 Orthogonal AF3 Evaluation & Locked Pre-Triad Pass Gate (`Patch 6`)

### 3.1 Core Bake-Off Evaluation (`15` Designs × `3` Assays = `45` AF3 Jobs, `seed=101`, 5 samples each)
Every one of the `5 (Track A) + 5 (Track B) + 5 (Track C) = 15` unique deduplicated pre-triad designs runs:
1. **`holo` (`AF3_1seq`, 2 chains: Catcher + free 16-aa `H_win` Tag):** Tests intrinsic Tag binding without host scaffolding.
2. **`apo1x` (`AF3_1seq`, 1 chain: Catcher alone):** Tests autonomous monomeric foldability and pre-organized cleft geometry.
3. **`loop_gfp` (`Chimeric-MSA`, WT `sfGFP` MSA on barrel + single-seq `GS+H_win+SG` insert + single-seq Catcher, **exact matched 2-aa `GS/SG` stems**!):**
   - Construct: `_WT_SFGFP_238[:172] + "GS" + H_win_seq + "SG" + _WT_SFGFP_238[172:]` (`258 aa` — **100% matched to the design input**, fixing Wave-4's `GGGGS` 5-aa stem mismatch!).

### 3.2 Locked Pre-Triad Hard Pass Gate (MUST Pass ALL Core Criteria)
A generator earns advancement to Wave-4B scaling + Stage-2 Triad Installation **ONLY IF** it produces **`>= 1` pre-triad design** passing **ALL** of:
- **`holo` (free Tag, `AF3_1seq`):** **`max_ipSAE >= 0.55` AND `med_ipSAE >= 0.45`**, Catcher `holo-vs-design CA-RMSD <= 2.0 Å`, predicted Tag `d_NC <= 6.5 Å`.
- **`apo1x` (`AF3_1seq`):** **`med_pTM >= 0.75`**, **`med_pLDDT >= 80.0`**, `apo-vs-holo Catcher CA-RMSD <= 2.0 Å`.
- **`loop_gfp` (matched 2-aa `GS/SG`, `Chimeric-MSA`):** **`max_ipSAE_tag >= 0.50` AND `med_ipSAE_tag >= 0.40`**, **`max_ipSAE_nontag_cargo < 0.15`**, **`nontag_bsa_1sided <= 250 Å²`**.

### 3.3 Mandatory Immediate Winner Verification (`+2` Fast AF3 Jobs per Core Passer, `~35 s`/winner)
For EVERY design passing Section 3.2 (and at least the #1 design per track for diagnostic completeness if `0` pass), immediately chain:
4. **`apo2x` (`AF3_1seq`, 2× Catcher homodimer, `~11 s`):** **HARD PASS `max_ipSAE < 0.25`** (and `max_ipTM < 0.30`; prevents domain-swap dimers before triad work).
5. **`loop_halo` (UNSEEN `HaloTag7SS` Chimeric-MSA + `H_win` Tag, `~25 s`):** **Generalization gate `max_ipSAE_tag >= 0.45`**, **`max_ipSAE_nontag_cargo < 0.15`** (proves host-independent loop recognition beyond `sfGFP`!).

---

## 4. Compute Allocation & Wall-Clock Plan (`Patch 7` — Zero `cloud` Interference)

Because `cloud:0` and `cloud:1` are **BOTH currently running MD (`73–76%` utilization)**, Wave-4B `v4.2` executes **cleanly and sequentially on `work:0` (A100 80 GB)** with **ZERO interference with `cloud`**:

| Stage | Device | Workload | Estimated Wall-Clock (`work:0` A100) | Hard Stop / Gate |
| --- | :---: | --- | ---: | --- |
| **Step 0** | `work:0` | Build `H1..H3` (`+H4` opt.) crystal `sfGFP` PDBs/CIFs + OpenMM + `9–12` AF3 jobs (`sfGFP-LoopA`, `Free-Tag 1×`, `Free-Tag 2×`) | **~6 min** | **HARD GATE:** `>= 1` template passes all 3 modes -> lock `H_win` |
| **Track A** | `work:0` | `RFD4-Proteina` PPI (`16 bb`, `medium/front_loaded`, `compile_lengths=null`) + core/FTO QC + frozen-pocket `SolubleMPNN` (`seq 2`) | **~25–30 min** | Top `5` unique `0-Cys`, `symTM<0.45` (incl `1UBQ`) |
| **Track B** | `work:0` | `BoltzGen v0.3.2` (`protein-anything`, `16` designs, `--inverse_fold_avoid C`, `filter_cysteine=true`) + unified QC/FTO | **~20–25 min** | Top `5` unique `0-Cys`, `symTM<0.45` (incl `1UBQ`) |
| **Track C** | `work:0` | `ColabDesign` (`6` hoisted trajs: `3×L96, 3×L102`, `tag_i_ptm=1.0`, `65/45/10 + 32 semigreedy`) + unified QC/FTO | **~30–35 min** | Top `5` unique `0-Cys`, `symTM<0.45` (incl `1UBQ`) |
| **Step-1 AF3** | `work:0` | `15` unique designs × (`holo`, `apo1x`, matched `GS/SG loop_gfp`) = `45` AF3 jobs + `apo2x` & `loop_halo` on passers/top-3 | **~15–18 min** | **HARD GATE:** `>= 1` passes `holo + apo1x + loop_gfp + apo2x + loop_halo` |
| **TOTAL** | **`work:0` only** | **Full End-to-End 3-Way Pre-Triad Benchmark** | **~1.6–1.9 GPU-hr (~100–110 min)** | **Zero `cloud` contention** |

*(Optional Opportunistic Speedup: If `cloud:0`/`cloud:1` MD finishes and becomes `< 5%` util before Track C starts, Track C's 6 trajectories can be split across `cloud:0+1` in parallel with Tracks A+B on `work:0`, reducing wall-clock to `~55 min` — strictly optional, never preempting active MD!)*

---

## 5. Neon-Specified Non-Trivial Real-Artifact Dry Tests (Mandatory Before Production Launch)

Before launching the `~1.7 GPU-hr` Step-1 rollout, `Coder` MUST execute these exact real-artifact dry tests on `work` and return raw measured numbers:
1. **Step-0 Crystal Target Dry Test (CPU + Step-0 AF3):**
   - Run `build_wave4b_crystal_targets.py` on `2B3P.pdb` for `H1_Ip_QG`, `H2_Ip_EG`, `H3_IIp_GT`.
   - Assert programmatically on raw output PDBs: `intra_tag_bb_hbs >= 7`, `d_NC <= 5.0 Å`, `dssp_E >= 12/16`, `hits_14A(+FaceA) == 0`, `dmin8(+FaceA) - dmin8(-FaceA) >= 1.5 Å`, `check_tag_hygiene() == True`, `K == 0`, `max_ref_seqID < 0.25`.
   - Pass Step-0 3-Mode AF3 gate on `>= 1` template (`H_win`).
2. **Global `1UBQ` FTO Positive-Control Dry Test (CPU, `< 5 s`):**
   - Feed `1UBQ.pdb` itself into the unified FTO filter function used by Tracks A, B, and C.
   - Assert `max_sym_tm >= 0.98` and **`fto_pass == False`** (mechanically proving the `if "1ubq" in rp.stem.lower(): continue` bug is dead across all 3 tracks!).
3. **Track A / B / C 1-Sample Schema & Loss Dry Tests (`~4 min` total on `work:0`):**
   - **Track A:** Run `rfd4-generate` `num_replicates=1` on `L=96, C_CATH="3.30.x"` with `compile_lengths=null, prevalidate_inputs=true`; assert `exit 0`, `0` ValueErrors, `0` warnings on `C_HOT`, output CIF has Chain A (`96 aa`) + Chain B (`258 aa`).
   - **Track B:** Run `boltzgen check boltzgen_Hwin_binder.yaml`; assert `exit 0` and confirm `binding` residues map strictly to `178, 180, 185, 187`.
   - **Track C:** Run `1` 5-step JAX forward+backward smoke step on `sfgfp_Hwin.pdb` (`L_c=96`); assert `weights["i_ptm"] == 0.0`, `tag_i_ptm` is finite in `[0, 1]`, `d(tag_i_ptm)/d(seq)` is non-zero, `host_rep` is finite, and `0` NaNs.

---

## 6. Post-Step-1 Guardrails (Deferred Until Step 1 Passes)
Only AFTER a generator passes the Section 3.2/3.3 Pre-Triad Gate do we unlock Wave-4B Stage 2 (scaling the winning engine(s) + triad installation) with the 4 already-logged pipeline fixes:
1. Deduplicate `(catcher_seq, tag_seq)` across `packed_*_1/_2.pdb` (`0` duplicate pairs).
2. Exclude stem residues `{1, 2, 15, 16}` + turn `{8, 9}` from `cat_tag_res`.
3. Lock `+Face-A` hydrophobic floor (`n_hyd >= 5`, `GRAVY in [-0.75, -0.40]`, `0` non-catalytic `K`) and freeze core + pocket during surface SolubleMPNN (`0.0` D/E bias).
4. Pair every post-triad candidate 1-to-1 with its exact pre-triad parent (`ΔipSAE_triad` exact attribution).
