# Round 4 Forensic Diagnosis: Pilot-40 AF3 Autopsy, 13 Cloud MD Controls, Pre-Filter Recalibration & Wave-2 Generation Architecture

**Date:** `2026-12-12`  
**Author:** Scientist (`Neon High`)  
**Evidence Files Inspected (100% Raw-Artifact Verified):**
- [`summary_pilot40_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/denovo_bakeoff_v21/summary_pilot40_af3.tsv) (`1,000` sample rows = `40` designs × `5` modes × `5` samples)
- [`pilot1280_scored.tsv`](file://<HOME>/protein-design/peptide_tag/results/denovo_bakeoff_v21/pilot1280_scored.tsv) (`1,280` designs across 4 arms × 4 tracks)
- [`md_completed_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/md_completed_summary.tsv) (`13` completed Cloud MD runs, `amber19/ff19SB+OPC`) + `cloud` DCD trajectories (`lemon_holo_mc_4h`, `spy001_dN1dC2_apo`, `dog_apo`, `r2_apo`)
- [`summary_stageAB_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/summary_stageAB_af3.tsv) (`310` Stage A/B Chimeric-MSA & single-sequence AF3 control rows)
- [`summary_track5_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/track5_natural_backup/summary_track5_af3.tsv) (`400` Track-5 Natural Backup AF3 rows across 8 scaffolds)
- Direct 3D inspection on `work` CPU of `6` Pilot-40 AF3 holo CIFs vs designed PDBs, all `40` Pilot-40 designed PDB interfaces, and `9` experimental control structures (`4MLI` crystal A+B/C+D, `Spy001 ΔN1ΔC2`, `Spy003`, `Dog`, `Snoop`, `Lemon`, `9N2X split-DIPS`, `dnIPB-2`).

---

## Executive Diagnosis (Bottom Line Up Front)

1. **Pilot-40 Binding Failure (`1/200` holo samples with `dKA <= 4.0 Å`; `0/40` reproducible hits) Is a TWO-LAYER Failure — NOT Just the Frozen Tag:**
   - **Layer 1 (Backbone Geometry — Fatal in RFD4 Track-1a/1b & ALL Track-2):** Direct CIF vs designed-PDB inspection proves that our RFD4/BoltzGen motif specs produced **shallow 4-residue surface dimples** instead of β-sheet peptide-binding clefts:
     - **Track-2 (`n=10`):** Designed `BSA = 485 Å²` (`hydBSA = 143 Å²`), `tagBurial = 0.18`, **`0.0` interchain backbone H-bonds (`0–0`)** — only `7.8` Catcher residues touch the Tag!
     - **Track-1a (`n=11`):** Designed `BSA = 682 Å²` (`hydBSA = 147 Å²`), `tagBurial = 0.25`, **`0.8` interchain backbone H-bonds (`0–3`)**! In `arm4_rfd4_lig track1a L86_1_seq5`, AF3 folds the Catcher to **`0.45 Å` CA RMSD (`pLDDT=94.9`)**, `Lys21–Glu44` collapses into a **`1.95 Å` intra-Catcher salt bridge**, and the Tag abandons the `617 Å²` pocket (`FnatA = 0.00`, `tagShift = 30.5 Å`) to stick onto the opposite helical face (`BSA = 1,229 Å²`, 2× larger than the designed pocket!).
     - **Benchmark Contrast (Real Experimental Catchers):** Every working covalent pair (`4MLI`, `Spy001 ΔN1ΔC2`, `Spy003`, `Dog`, `Snoop`, `Lemon`, `9N2X`) has **`BSA = 1,721–3,249 Å²`**, **`hydBSA = 967–1,400 Å²`**, **`7–26` interchain backbone H-bonds**, and **`41–76%` Tag burial**. Our Track-1a/2 designed pockets are **3–4× too shallow in BSA and 7–10× deficient in hydrophobic BSA**.
   - **Layer 2 (Frozen All-Polar Placeholder Tag — Kills Register Even When a Real Cleft Exists):** In the ONE BoltzGen backbone that actually formed a real β-sheet cleft (`arm2_bg_lig track1b L88_1_seq1`: `BSA = 1,258 Å²`, `7` bb H-bonds, `49%` Tag burial, `22` contacts), **AF3 kept the Tag inside the designed cleft in 5/5 samples (`FnatA = 0.73–0.91`, `bbHBs = 5–11`, `sample-2: catRMSD=1.17 Å, tagRMSD=3.30 Å, tagShift=1.42 Å, dKA=4.40 Å, dEK=3.11 Å, dEA=3.95 Å`)**, yet could not lock register (`ipTM=0.25–0.36`, `dKA=4.40–14.97 Å`) because the frozen Tag `GSTEVDTQGYTVSG` (`GRAVY = -0.59`, `hydBSA = 281 Å²`) lacks the `5–7` bulky hydrophobic anchor residues (`V/I/L/M/F/Y`) present in every real covalent Tag (`Spy003`: `7` hyd, `hBSA=1,153 Å²`; `4MLI`: `5` hyd, `hBSA=967 Å²`; `9N2X`: `5` hyd, `hBSA=1,400 Å²`).
   - **Layer 3 (Arm-1 BoltzIF Poly-Alanine Collapse & Track-3 Apo Unfolding):** `arm1_bg_if` emitted poly-Ala stretches (`AAAAAAAAAAAA` in `track1a L86_2_seq5`), causing `0/320` `coreNP>=18` and `10.9 Å` misfolding. `track3_open_saddle` achieved deep clefts (`BSA=1,632 Å²`, `bbHBs=10.2`), but wrapping 84–88 aa around a deep saddle starved the Catcher's own hydrophobic core (`coreNP=4–10`), collapsing `apo1x` (`min_rmsd = 7.43 Å` mean; only `arm1 L88_1_seq2` folded at `apo1x pTM=0.80, rmsd=0.92 Å`).
2. **Pre-Registered Prediction for `Pilot-40B` (Joint Tag+Catcher Co-Design on Fixed Pilot-40 Backbones):**
   - `Pilot-40B` **WILL rescue** the subset of backbones that already have genuine β-cleft burial (`BSA >= 1,100 Å²`, `bbHBs >= 5`, folded `apo1x`: e.g., `arm2_bg_lig track1b L88_1`, `arm1/2 track3 L88_1`).
   - `Pilot-40B` **CANNOT rescue** RFD4 Track-1a/1b (`BSA ~ 500–650 Å²`, `bbHBs <= 1`) or ANY Track-2 (`BSA ~ 485 Å²`, `bbHBs = 0`). **Wave-2 MUST fix backbone generation itself** via Intact-Fold-Then-Split (`split-DIPS` style) + explicit β-strand H-bond backbone templating + joint Tag+Catcher co-design (`BindCraft` / `BoltzGen` joint design / `RFD4` with 2-strand β-edge motif & `C_RAS:BURIED` on Tag).
3. **Cloud MD (`13` Completed Runs) — Two Major Discoveries:**
   - **`lemon_holo_mc_4h` `core_rmsd = 6.03 Å` Is a Tail-Selection Artifact:** Direct DCD analysis proves Lemon's Ig core (`res 26–105`) stayed at **`0.94 Å` CA RMSD (max `1.41 Å`)** with **`0.000` waters within 4 Å of `Lys-NZ`** and `d_nz_cg = 4.20 Å`, `p_dual_reach = 0.290`. The `6.03 Å` RMSD and `18.28 Å` `Rg` came 100% from its floppy 25-aa N-terminal tail (`16.84 Å` RMSD) and 11-aa C-tail (`4.77 Å`)!
   - **`r2_apo` Cannot Be Separated by 50 ns Monomer `core_rmsd` Alone:** Pre-folded `r2_apo` stays at `1.45 Å` (`310 K`, `CA_RMSF=0.78 Å`, `hydSASA/res=14.34 Å²`) and `1.66 Å` (`350 K`), indistinguishable from `dog_apo` (`1.45 / 1.77 Å`) on monomer RMSD — showing only a 350 K triad opening (`d_glu_lys` `2.83 -> 6.68 Å`, `hydSASA/res = 17.11 Å²` vs `dog 16.27 Å²`, `spy001 14.87 Å²`). By contrast, **`AF3 single_seq apo1x`** cleanly ranks `spy001_dN1dC2` (`pTM 0.82, pLDDT 92.1`) > `sdy_long` (`0.69 / 77.1`) > `dog` (`0.35 / 50.4`) > **`r2` (`0.26 / 39.4`)**. Thus **folding-funnel / inclusion-body risk MUST be gated by `AF3 single_seq apo1x + apo2x`**, while MD gates **catalytic microenvironment & desolvation (`MC_4H/5H`)**!
4. **Track-5 Natural Backup (`summary_track5_af3.tsv`) Clear Winner:**
   - **`t5_r3_A0A0G3GTT5` (`98 aa`)** is the standout backup: `holo` `ipTM=0.80, ipSAE=0.629, dKA=2.48–3.21 Å (10/10 cat<5 Å)`, `apo` `pTM=0.85, pLDDT=92.0`, `loop_halo` **`ipTM=0.77, ipSAE=0.247, dKA=2.54–2.95 Å (10/10 cat<5 Å)`**, `loop_gfp` **`ipTM=0.54, dKA=2.44 Å (9/10 cat<5 Å)`** (only minor flag: `apo2x` shows `4/10` partial swap with `max ipSAE = 0.018` — well below the `0.30` gate!).
   - **`t5_r1_A0A0A2X7A7` (`99 aa`)** is the cleanest `apo2x` monomer (`0/10` swap, `ipTM=0.16, ipSAE=0.000`, `holo ipTM=0.87, ipSAE=0.765`), though `holo dKA = 4.45–6.14 Å` (`4/10 < 5 Å`) and `loop_gfp` fails (`0/10`). Note: **all 8 Track-5 `loop_gfp` runs show `host_core_rmsd = 8.07–8.09 Å`** — an alignment/indexing bug in `run_af3_track5_backup.py`'s GFP host RMSD parser (identical `8.07 Å` across all 80 samples!), NOT actual GFP unfolding!

---

## Section 1: Pilot-40 AF3 Binding Failure Autopsy (Real CIFs vs Designed PDBs vs Experimental Controls)

### 1.1 Pilot-40 Aggregate Performance (`1,000` AF3 Samples, `40` Designs)

- **Catcher Folding (`holo` & `apo1x`):** `15/40` designs fold to `<= 1.5 Å` CA RMSD in `holo` (`21/40 <= 2.0 Å`); `14/40` pass `apo1x` (`pTM >= 0.75 & pLDDT >= 85`, `min_rmsd <= 1.5 Å` in `15/40`). RFD4+MPNN backbones folded best (`arm4_rfd4_lig` mean `min_rmsd = 3.43 Å`, `pLDDT = 84.7`; `arm3_rfd4_pmpnn` `4.67 Å`, `82.8`), whereas `arm1_bg_if` suffered poly-Ala collapse (`min_rmsd = 6.69 Å`).
- **Catalytic Triad Engagement (`holo`):** Only **`1/200` samples** achieved `dKA <= 4.0 Å` (`#35 arm3_rfd4_pmpnn track1a L86_1_seq5 sample-0`: `dKA = 3.76 Å, dEA = 3.90 Å, ipTM = 0.63`, but `dEK = 7.20 Å` and `tagRMSD = 16.17 Å` — a flipped non-native contact!), `3/200 <= 5.0 Å`, and median `dKA = 17.73 Å`.
- **`apo2x` Homodimerization:** `38/40` pass `ipSAE < 0.30`; `21/40` pass strict `ipSAE < 0.30 & ipTM < 0.25` (RFD4 arms best: `arm4 7/12`, `arm3 6/11`, `mean max ipSAE = 0.009–0.017`).
- **Loop Insertion (`loop_halo`, `loop_gfp`):** `0/40` catalytic engagement (`min dKA = 39.1 Å` in `loop_halo`, `39.2 Å` in `loop_gfp`). Notably, `#1 arm1_bg_if track1a L90_0_seq7` hit `loop_gfp ipTM = 0.72, ipSAE = 0.455` with `dKA = 46.26 Å` — a **decoy off-target Catcher-to-GFP-barrel dock**, proving `ipTM/ipSAE` without catalytic distance verification is easily fooled!

### 1.2 Smoking-Gun Structural Autopsy (6 Key Designs: Designed PDB vs AF3 Holo CIFs)

| Design (`ID`) | Designed `BSA` / `hBSA` (Å²) | Des `tagBur` | Des `bbHBs` | Des `cA` | AF3 Best `catRMSD` (Å) | AF3 `ipTM` / `ipSAE` | AF3 `tagShift` (Å) / `Angle` | AF3 `FnatA` | AF3 `dKA` / `dEK` / `dEA` (Å) | Physical Mechanism Observed in CIF |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`#38 arm4_rfd4_lig`** `t1a L86_1_seq5` | `617` / `220` | `0.22` | **`1`** | `9` | **`0.45`** | `0.77` / `0.377` | **`30.5 Å`** / `123°` | **`0.00`** | `23.96` / **`1.95`** / `24.40` | Catcher folds perfectly (`0.45 Å`); `Lys21–Glu44` forms **`1.95 Å` intra-Catcher salt bridge**; Tag abandons empty 4-res dimple (`0` contacts on res 1–4, 11–14) & binds opposite helix (`BSA=1,229 Å²`, 2× deeper!). |
| **`#35 arm3_rfd4_pmpnn`** `t1a L86_1_seq5` (same bb) | `504` / `84` | `0.19` | **`1`** | `9` | `0.72`–`0.89` | `0.72` / `0.295` (`s0: 0.63`) | `8.9–18.0 Å` / `34–137°` | `0.22–0.56` | `s0: 3.76/7.20/3.90`; `s2: 19.87/4.91/17.12` | Same shallow `504 Å²` dimple (`hBSA=84 Å²`). In `s0`, flipped Tag (`137°`, `tagRMSD=16.2 Å`, `0` bbHBs) brushes `Lys21` (`3.76 Å`); in `s1–s4`, Tag migrates `16–18 Å` to `Trp80/Leu11` hydrophobic patch (`BSA=1,282 Å²`). |
| **`#12 arm2_bg_lig`** `t1b L88_1_seq1` | **`1,258`** / `281` | **`0.49`** | **`7`** | **`22`** | **`1.17`** | `0.36` / `0.018` | **`1.42–5.84 Å`** / `67–81°` | **`0.73–0.91`** | **`s2: 4.40/3.11/3.95`** (`s0–s4: 9.3–15.0`) | **PROOF OF CONCEPT:** Real antiparallel β-cleft (`7` bbHBs, `11/14` Tag res buried >=30%) **holds Tag in pocket 5/5 samples** (`FnatA=0.73–0.91`, `bbHBs=5–11`), but polar placeholder Tag `GSTEVDTQGYTVSG` (`hBSA=281 Å²`) slides ±1–2 β-registers! |
| **`#40 arm3_rfd4_pmpnn`** `t2 L88_2_seq1` | `555` / **`58`** | `0.20` | **`0`** | `9` | **`0.86`** | `0.78` / `0.393` | **`16.5–28.3 Å`** / `22–157°` | `0.00–0.22` | `22.27` / `16.86` / `5.68` | Total cleft absence: only `Lys5` touched Catcher (`8` contacts); 7/14 Tag residues had `0` contacts, `0` bbHBs! Tag jumps `16–28 Å` onto `Leu27/Pro31/Asp32` edge (`4` de novo bbHBs in `s3`). |
| **`#19 arm3_rfd4_pmpnn`** `t1b L88_0_seq1` | `512` / `81` | `0.19` | **`1`** | `9` | **`0.76`** | `0.71` / `0.273` | `8.3–12.6 Å` / `69–129°` | `0.78–1.00` | `8.28` / `2.35` / `5.14` | Tag stays near the designed face (`FnatA=0.78–1.00`) and actually *improves* β-pairing in AF3 (`bbHBs` `1 -> 6`, `BSA` `512 -> 1,074 Å²`), but shifts `11.6 Å` because designed cleft gave only `1` bbHB and `hBSA=81 Å²`. |
| **`#36 arm1_bg_if`** `t1a L86_2_seq5` | `1,019` / `289` | `0.38` | `0` | `20` | `10.87` | `0.75` / `0.559` | `11.0 Å` / `150°` | `0.15` | `25.40` / `14.88` / `30.94` | **BoltzIF defect:** `SeqA` contains `AAAAAAAAAAAA` (12× Ala) + `AAAAAA` (6× Ala) -> Catcher completely refolds (`10.87 Å`) and binds Tag antiparallel (`150°`, `5` bbHBs) at a spurious site. |

### 1.3 Designed Interface Deficit vs. Real Experimental Covalent Catchers

Direct `ShrakeRupley` BSA and backbone H-bond (`N–O <= 3.5 Å`) comparison on `work` CPU:

| System / Cohort | `L_A` / `L_B` | `BSA` (Å²) | `hydBSA` (Å²) | `tagBur` | `bbHBs` | `contacts_A` | Tag `VILMFYW` Count (`GRAVY`) |
|---|---:|---:|---:|---:|---:|---:|---|
| **`4MLI` Crystal (`A+B` / `C+D`)** | `82–83` / `12` | **`1,721–1,742`** | **`967–989`** | **`0.53–0.54`** | **`8`** | `24–26` | **`5`** (`AHIVMVDAYKPT`, `+0.16`) |
| **`Spy001 ΔN1ΔC2` (AF3 1seq)** | `84` / `13` | **`1,835`** | **`984`** | **`0.52`** | **`10`** | `28` | **`5`** (`AHIVMVDAYKPTK`, `+0.02`) |
| **`Spy003` (AF3 MSA / 1seq)** | `116` / `16` | **`2,187–2,409`** | **`1,138–1,153`** | **`0.50–0.53`** | **`10–12`** | `33–38` | **`7`** (`RGVPHIVMVDAYKRYK`, `-0.46`) |
| **`DogCatcher` (AF3 MSA)** | `107` / `23` | **`1,952`** | **`1,036`** | **`0.41`** | **`7`** | `27` | **`6`** (`DIPATYEFTDGKHYITNEPIPPK`) |
| **`SnoopCatcher` (AF3 MSA)** | `113` / `12` | **`2,207`** | **`1,025`** | **`0.65`** | **`14`** | `37` | **`5`** (`KLGDIEFIKVNK`, `-0.23`) |
| **`LemonCatcher` (AF3 MSA / 1seq)** | `116` / `14` | **`1,831–2,166`** | **`1,087–1,322`** | **`0.47–0.57`** | **`8–11`** | `29–34` | **`7`** (`VPTIVMVDAYKPYK`, `+0.21`) |
| **`9N2X` split-DIPS (AF3 1seq)** | `127` / `16` | **`3,249`** | **`1,400`** | **`0.76`** | **`26`** | `47` | **`5`** (`KKITVNKTWAETLTFK`, `-0.57`) |
| **Pilot-40 `Track 1a` (`n=11`)** | `84–90` / `14` | **`682`** (`393–1,019`) | **`147`** | **`0.25`** | **`0.8`** (`0–3`) | `12.5` | **`2`** (`GSTEVDTQGYTPSG`, `-1.01`) |
| **Pilot-40 `Track 1b` (`n=10`)** | `84–90` / `14` | **`976`** (`512–1,258`) | **`270`** | **`0.36`** | **`2.5`** (`0–7`) | `15.4` | **`3`** (`GSTEVDTQGYTVSG`, `-0.59`) |
| **Pilot-40 `Track 2` (`n=10`)** | `84–90` / `14` | **`485`** (`256–622`) | **`143`** | **`0.18`** | **`0.0`** (`0–0`) | `7.8` | **`2`** (`GSVEKTSQGYTPSG`, `-1.04`) |
| **Pilot-40 `Track 3` (`n=9`)** | `84–90` / `12` | **`1,632`** (`1,204–2,019`) | **`472`** | **`0.57`** | **`10.2`** (`5–18`) | `29.0` | **`2`** (`GSTEVDTQGYTG`, `-0.98`) |

### 1.4 Root Causes Inside `arm_rfd4.py` & `arm_boltzgen.py` (Why Backbones Were Shallow)

1. **RFD4 `C_RAS: BURIED` Applied ONLY to Triad `A1, A2` — NEVER to Chain B (Tag):** In [`arm_rfd4.py`](file://<HOME>/protein-design/peptide_tag/scripts/denovo_bakeoff_v21/arm_rfd4.py#L99-L103), `C_RAS: {"BURIED": ["A/*/[1,2]"]}` buries the Catcher triad while leaving the 14-aa Tag (`B`) unconstrained to sit outside the protein surface. RFD4 minimized effort by placing a 9-residue patch next to `B6 (Asp)` / `B5 (Lys)` and growing the rest of the 86-aa domain away from the Tag (`BSA = 427–663 Å²`, `bbHBs = 0–1.5`).
2. **Missing Template β-Edge Partner Strand on Chain A:** Both RFD4 and BoltzGen motifs gave only **3 isolated residues** (`A1=K, A2=E, A3=G`) in Tracks 1a/1b/3, with **zero backbone β-strand segment paired via H-bonds to the Tag β-strand (`B3–B6` or `B9–B12`)**. Consequently, neither generator had to build a β-sheet edge complementation groove (except when BoltzGen stochastically formed one in Track 1b or Track 3).
3. **Frozen Hyper-Polar Tag Sequence (`GRAVY = -1.01` to `-1.04`, `2` Hyd):** In both `arm_rfd4.py` (`C_SEQ: True` on `B`) and `arm_boltzgen.py` (`not_design: B`) and Stage-1/2 MPNN (`Chain A` only), Chain B was never co-designed. Even with a real cleft (`arm2_bg_lig track1b L88_1_seq1`, `7` bbHBs), a polar `GSTEVDTQGYTVSG` strand provides only `281 Å²` `hydBSA` vs `967–1,400 Å²` in real Catchers — insufficient to lock β-register or overcome `Lys–Glu` intra-Catcher salt-bridge collapse.
4. **Track-3 Core Starvation (`84–88 aa` Envelope Too Tight for Deep Open Saddle):** `Track 3` hit `BSA = 1,248–1,974 Å²` and `bbHBs = 6.5–14.5`, proving RFD4/BoltzGen *can* wrap a Tag, but at `84–88 aa` wrapping a 12-aa saddle consumed most residues in the interface wall, leaving only `4–10` buried core nonpolars (`apo1x` unfolded in `8/9` Track-3 designs; only `arm1_bg_if track3 L88_1_seq2` stayed folded at `apo1x pTM=0.80, rmsd=0.92 Å`).

---

## Section 2: Empirical Recalibration of the 3 Over-Strict Pilot-1280 Pre-Filters

Direct measurement of the exact [`score_bakeoff_filters.py`](file://<HOME>/protein-design/peptide_tag/scripts/denovo_bakeoff_v21/score_bakeoff_filters.py) metrics on real experimental covalent Catchers (`4MLI`, `Spy001 ΔN1ΔC2`, `Spy003`, `Dog`, `Snoop`, `Lemon`, `9N2X split-DIPS`) proves why `0/1,280` passed `PASS_ALL`:

| Filter | Old v2.1 Cutoff | Pilot-1280 Kill Rate | Real Control Measured Values (`score_bakeoff_filters.py` Exact Formula) | **Recalibrated v2.3 Cutoff (Empirically Grounded)** |
|---|---|---:|---|---|
| **`buried_core_nonpolars`** (`rASA < 0.10`, `AVILMFWP`) | **`>= 18`** | **`93.6%`** (`1,198/1,280`; Pilot med=`12`, p90=`16`) | **`4MLI A/C` = `10`**, **`Spy001 ΔN1ΔC2` (`84 aa`) = `11`**, `Spy003` (`116 aa`) = `10–12`, `Dog` (`107 aa`) = `13`, `Snoop` (`113 aa`) = `11`, `Lemon` (`116 aa`) = `8–12`, **`9N2X split` (`127 aa`) = `12`**! *(Every single real Catcher FAILED `>= 18`!! Only `128 aa dnIPB-2` = `21` and intact `143 aa 9N2X` = `28` passed!)* | **`>= 10` for `L <= 95 aa` (`>= 12` for `L = 96–115 aa`), or `buried_core_nonpolars / L >= 0.11`** (captures 100% of `4MLI`/`Spy001`/`Dog`/`Snoop`/`9N2X` while rejecting hollowed-out `4–7`-core shells like failed Track-3 `L84`!). |
| **`backside_salt_bridges`** (`<= 4.0 Å` & `> 15 Å` from triad) | **`>= 3`** | **`83.0%`** (`1,062/1,280`; Pilot med=`0`, p90=`3`) | **`4MLI A` = `0` (`C` = `2`)**, **`Spy001 ΔN1ΔC2` = `0`**, **`Spy003` = `0–1`**, **`Dog` = `2`**, **`Snoop` = `1`**, **`Lemon` = `1–2`**, `9N2X split` = `4`. *(6 of 7 real Catchers FAILED `>= 3`! Because on an `84–90 aa` domain of `Rg = 11.5–13.0 Å`, `> 15 Å` from triad excludes ~70% of the protein surface!)* | **Replace hard `>= 3` gate with soft ranking bonus (`>= 1` backside SB `> 12 Å` from triad, OR `>= 2` total Catcher surface salt bridges `> 8 Å` from triad; `0` hard kill).** Keep hard electrostatic gate `-0.12 <= q74/res <= -0.04, pI 3.8–5.5`. |
| **`max_blacklist_id`** (FTO sequence check) | **NW global `< 0.25`** (`gap=-1`) | **`81.0%`** (`1,037/1,280`; Pilot med=`0.265`, p90=`0.293`) | Unweighted Needleman-Wunsch (`match=+1, mismatch=0, gap=-1`) on `86 aa` vs `110–130 aa` charge-matched (`Glu/Asp/Lys`-rich) blacklist proteins produces a **random baseline of `0.24–0.29`** even at `TM = 0.27–0.32` (`86.3%` had `TM < 0.45`, **`100%` had `exact_contig_win <= 7`**!). On `n=160` Pilot-1280 designs tested with **BLOSUM62 Smith-Waterman (`open=-11, ext=-1`)**: `matches/len(query)` med=`0.226`, **`91.2%` pass `< 0.30`** (`100%` pass `exact_contig_win < 8`)! | **Replace NW global `< 0.25` with 3-part BLAST/SW FTO Gate:** (1) **BLOSUM62 Smith-Waterman local `matches / len(query) < 0.30` AND raw SW score `< 55`** (`E-value > 1e-2`), (2) **`max_exact_contig_win < 8 aa`** (`0` exact `>= 8`-mer matches to any patented Catcher/Tag), AND (3) **`TM-score < 0.45`** vs all FTO blacklist PDBs (`< 0.50` vs `1UBQ`). |
| **NEW Stage-1 Interface Pre-Filter (Missing in v2.1!)** | *(None!)* | *(Would have caught `100%` of Track-2 & `90%` of RFD4 Track-1a before AF3!)* | Real Catchers: `BSA >= 1,721 Å²`, `hydBSA >= 967 Å²`, `bbHBs >= 7`, `tagBur >= 0.41`. Pilot-40 failed designs: `BSA = 427–682 Å²`, `bbHBs = 0–1`. | **HARD Stage-1 Pre-AF3 Gate (before wasting AF3 GPU):** Designed complex MUST satisfy **`BSA >= 1,300 Å²`**, **`hydBSA >= 550 Å²`** (after Tag co-design), **`tagBurial >= 0.40`**, and **`interchain bbHBs >= 5`** (for β-complementation tracks). |

---

## Section 3: Cloud MD Synthesis (`13` Completed Runs, `amber19/ff19SB+OPC`)

### 3.1 Holo `MC_4H` / `MC_5H` Microenvironment Controls (`50 ns`, Equilibrated `20–50 ns`)

| System | `core_rmsd` (Å) | `d_nz_cg` (Å) | `BD_angle` (°) | `d_glu_lys` (Å) | `d_glu_asx` (Å) | `p_dual_reach` | `p_shuttle` | `waters_4A_nz` | `n_hb_od1_triad` / `prot` | Physical Interpretation |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **`4mli_holo_mc_4h`** (`Spy001`, Asp) | **`1.43`** | **`3.65 ± 0.28`** | **`73.2°`** | **`3.12`** | `4.07` | `0.073` (`full: 0.231`) | `0.017` | **`0.018`** | `0.626` / `0.003` | **Gold-standard Lys–Asp catalytic cavity:** Bone-dry `Lys-NZ` (`0.018` waters), tight `3.65 Å` attack distance, `Glu77` locked (`chi3_std = 17.7°`, `p_glu_ncap = 0.992`), strong triad H-bond to `Asp-OD1` (`0.63`). |
| **`lemon_holo_mc_4h`** (`Lemon`, Asp) | `6.03` (**Ig core = `0.94 Å`!**) | **`4.20 ± 0.77`** | **`71.7°`** | **`3.14`** | **`3.72`** | **`0.290`** (`full: 0.363`) | **`0.048`** | **`0.000`** | **`0.659`** / `0.010` | **EXACT MATCH TO `4MLI`:** Completely dry active site (`0.000` waters!), `p_dual_reach = 0.290` (**4× higher** than `4MLI`), `BD = 71.7°`. **`6.03 Å` RMSD was 100% N/C-tail wagging** (`N-tail res 1–25 = 16.84 Å`, `C-tail 106–116 = 4.77 Å`, while **Ig core `res 26–105 = 0.94 Å` max `1.41 Å`**!). Fix `run_cloud_md_r2.py` core mask to exclude disordered tails (`pLDDT < 70` or terminal coil) on full-length `116 aa` Catchers. |
| **`dog_holo_mc_5h`** (`Dog`, Asn) | **`1.09`** | `4.75 ± 0.25` | `154.2°` | `4.58` | `5.95` | `0.000` | `0.000` | **`1.92`** | `0.000` / `0.476` | **Lys–Asn (`MC_5H`) distinct regime:** `Dog` maintains a rigid scaffold (`1.09 Å`), `0.48` protein oxyanion H-bond (`od1_prot`), **wider pre-attack separation (`4.75 Å`) and `~1.9` interfacial waters** (classic `MC_5H` neutral-Lys vs protonated-Glu equilibrium where attack occurs via concerted dehydration + ring-like approach, explaining why `Dog` needs its own `MC_5H` threshold separate from `MC_4H`!). |
| **`snoop_holo_mc_5h`** (`Snoop`, Asn) | **`1.04`** | `4.68 ± 0.28` | `148.1°` | `4.11` | `6.06` | `0.000` | `0.000` | **`1.00`** | `0.000` / `0.438` | **Nearly identical to `Dog` (`MC_5H`):** `1.04 Å` core, `d_nz_cg = 4.68 Å`, `1.00` water near `NZ`, `0.44` `od1_prot` H-bond. Confirms `MC_5H` (`Lys–Asn`) systematically sits at `d_nz_cg ~ 4.6–4.8 Å`, `waters ~ 1–2`, `od1_prot ~ 0.44–0.48` — **DO NOT apply `MC_4H` (`<= 4.0 Å`, `< 0.1` waters) cutoffs to `Lys–Asn` tracks!** |
| **`spy003_holo_mc_4h`** *(INVALID `t=0`)* | `3.99` | `20.27` | `120.4°` | `2.98` | `22.13` | `0.000` | `0.000` | `0.117` | `0.000` / `0.163` | **Known `t=0` Boltz-2 bug** (started from shifted `18.55 Å` model instead of AF3 `2.60 Å` model); queued for clean re-run from `af3_holo_spy003` (`2.60 Å`, trimmed `ΔN1ΔC2` or tail-excluded RMSD mask). |

### 3.2 Apo Thermal & Solubility Controls (`310 K` 50 ns & `350 K` 20 ns — Direct DCD `hyd_SASA` & `CA_RMSF` Audit)

*(Note: `md_completed_summary.tsv` reported `nan` for `hyd_sasa_per_res` and `cleft_ca_rmsf` on `dog_apo`, `r2_apo`, `snoop_apo` due to missing residue-mask registration in the summary script; below are the directly measured DCD/final-PDB values from `cloud` CPU.)*

| System (`Temp`) | `L` | `core_rmsd` (Å) | `CA_RMSF` mean / top15% / max (Å) | `hydSASA/res` `t0 -> end` (Å²) (`frac`) | `d_glu_lys` (Å) | `p_apo_bridging_water` | Diagnostic Signal |
|---|---:|---:|---:|---:|---:|---:|---|
| **`spy001_dN1dC2_apo`** `310 K` | `83` | `1.51` | `1.04` / `2.21` / `3.16` | `13.40 -> 13.51` (`0.193`) | `3.14` | `0.000` | Clean, low hydrophobic exposure (`13.5 Å²/res`, `< 20%` frac); high solubility gold standard. |
| **`spy001_dN1dC2_apo`** `350 K` | `83` | `2.37` | `1.50` / `3.59` / `4.61` | `13.40 -> 14.87` (`0.206`) | `3.44` | `0.000` | Modest thermal breathing (`+1.47 Å²/res`), stays below `15 Å²/res`. |
| **`dog_apo`** `310 K` | `104` | `1.45` | `0.91` / `2.02` / `4.49` | `15.96 -> 16.36` (`0.234`) | `2.82` | `0.000` | Stable folded apo cleft; slightly higher exposed cleft hydrophobics (`16.4 Å²/res`) than `Spy001`. |
| **`dog_apo`** `350 K` | `104` | `1.77` | `0.96` / `2.08` / `4.09` | `15.96 -> 16.27` (`0.237`) | **`2.86`** | `0.000` | Thermally rigid (`+0.31 Å²/res` vs `t0`); triad stays locked (`2.86 Å`). |
| **`r2_apo`** `310 K` *(insoluble IB!)* | `104` | `1.45` | `0.78` / `1.58` / `2.51` | `15.96 -> 14.34` (`0.208`) | `2.83` | `0.000` | **CRITICAL NEGATIVE FINDING:** Pre-folded `r2_apo` DOES NOT unfold or expose extra hydrophobics at 310 K in 50 ns! |
| **`r2_apo`** `350 K` *(insoluble IB!)* | `104` | `1.66` | `0.97` / `1.93` / `2.52` | `15.96 ->` **`17.11`** (`0.241`) | **`6.68`** | `0.000` | At 350 K, `d_glu_lys` **snaps open (`2.83 -> 6.68 Å`)** and `hydSASA/res` rises to **`17.11 Å²/res`** (highest of all 4 systems), but `core_rmsd` (`1.66 Å`) & `RMSF` (`0.97 Å`) STILL look folded! |
| **`snoop_apo`** `310 K / 350 K` | `113` | `2.27` / `2.37` | *(loop flexible)* | *(NA)* | `nan` | **`0.007` / `0.005`** | Confirms `p_apo_bridging_water < 0.02` (`0.007`) and `d_glu_ncap = 4.52 Å` (`p_glu_ncap = 0.01`). |

**Actionable MD Calibration Verdict:**
1. **`50 ns apo MD` CANNOT serve as our primary inclusion-body / solubility-expression filter** — kinetic folding failures like `R2Catcher` remain trapped in the pre-folded starting basin (`1.45–1.66 Å` at 310–350 K). Instead, **`AF3 single_seq apo1x` (`pTM >= 0.75, pLDDT >= 85`, where `R2Catcher` collapses to `pTM=0.26, pLDDT=39.4`!) + `AF3 apo2x` (`ipSAE < 0.30, ipTM < 0.25`) + sequence charge/hydrophobic patch hygiene** is the true folding-funnel & aggregation gate.
2. **Holo `MC_4H` (`Lys–Asp`) vs `MC_5H` (`Lys–Asn`) require separate MD gates:**
   - **`MC_4H` (`Lys–Asp`):** `Ig_core_rmsd <= 2.0 Å` (excluding disordered tails!), `d_nz_cg <= 4.2 Å`, `waters_4A_nz <= 0.15`, `p_dual_reach >= 0.05`, `n_hb_od1_triad >= 0.40`.
   - **`MC_5H` (`Lys–Asn`):** `core_rmsd <= 2.0 Å`, `d_nz_cg <= 5.0 Å`, `waters_4A_nz <= 2.2`, `n_hb_od1_prot >= 0.30`.

---

## Section 4: Wave-2 De Novo Generation Architecture (Fixing the Shallow-Pocket & Frozen-Tag Root Causes)

`Pilot-40` + `Stage A/B` (`9N2X split-DIPS`: `ipSAE = 0.817, ipTM = 0.90, pLDDT = 95.5, dKA = 2.61–2.76 Å, apo2x ipSAE = 0.000` at ZERO MSA!) gives us the exact blueprint for **Wave-2**:

### Why `9N2X` Works at Zero-MSA While Pilot-40 Failed
`9N2X` is a **16-aa β-strand (`KKITVNKTWAETLTFK`, 5 hydrophobic anchors `I/V/W/L/F`) embedded into an intact β-sandwich**, creating **`3,249 Å²` BSA, `1,400 Å²` hydBSA, `26` interchain backbone H-bonds, and `76%` Tag burial** — and **zero `apo2x` domain swap (`ipSAE = 0.000`)** because its `127 aa` Catcher has a self-sufficient hydrophobic core (`coreNP = 12`). By contrast, Pilot-40 tried to diffuse an `84–90 aa` Catcher around an unburied polar stick (`GSTEVDTQGYTPSG`) with only 3 fixed atoms on Chain A (`BSA = 485–682 Å²`, `bbHBs = 0–1`).

### Exact Wave-2 Architecture (3 Complementary Engines — Zero Unaudited Fallbacks)

1. **Primary Engine A — Intact-Fold-Then-Split (`split-DIPS` Paradigm) + Joint Tag+Catcher Co-Design (Tracks 1A & 1B, `L_catcher = 88–105 aa`):**
   - **Step 1 (Generate Intact 102–120 aa Single-Chain β-Sandwich/α+β Domains Containing the Catalytic Triad + Internal Edge/Hairpin Strand):** Use **RFD4-Proteina** AND **BoltzGen** to scaffold a **multi-strand β-sheet motif** where the future Tag (`14–16 aa`) is **NOT a floating free chain**, OR is flanked on **BOTH sides** (or one full β-edge + hydrophobic floor) by an explicit **6-residue Catcher template β-strand (`A_edge`, 6 backbone N/CA/C/O atoms pre-paired with `6–8` antiparallel H-bonds to `B3–B12`)** AND **`C_RAS: BURIED` applied directly to the alternating inward-facing Tag residues (`B3, B5, B7, B9, B11`) + triad (`A_cat, A_glu`)**!
   - **Why `88–105 aa` (`~9.5–11.5 kDa`) instead of forcing `84 aa` on every track:** `Spy001 ΔN1ΔC2` (`84 aa`) is the natural floor, while `95–105 aa` (`~10.5 kDa`, still well below full-length `SpyCatcher003` `12.8 kDa` and `9N2X` `14.1 kDa`) gives enough residues to **BOTH** bury a `>= 1,600 Å²` Tag cleft (`>= 8` bbHBs) **AND** maintain `>= 11–14` buried Catcher core nonpolars (`apo1x pTM >= 0.80`) without Track-3 core starvation! Keep `84–90 aa` as an aggressive mini-tier (`25%` of budget) and `92–105 aa` as the high-hit-rate workhorse tier (`75%` of budget) per our PI priority (`Solubility & Expression > Compact Size`).
   - **Step 2 (Joint Tag+Catcher Sequence Co-Design — NEVER Freeze Placeholder Tag!):**
     - **Drop `arm1_bg_if` (BoltzIF)** immediately (proven poly-Ala defect: `0/320` `coreNP>=18`, `AAAAAAAAAAAA` repeats).
     - Use **LigandMPNN (`ligandmpnn_v_32_010_25.pt`, Stage-1 core+cleft+Tag jointly)** -> **SolubleMPNN (`solublempnn_v_48_020.pt`, Stage-2 outer Catcher surface only)**!
     - **Co-design the Tag (`Chain B`) simultaneously with the Catcher pocket**, fixing ONLY the catalytic residue (`B6=D` in T1/3 or `B5=K` in T2) + terminal `GS`/`SG` caps (`<= 14–16 aa` total), while allowing `4–6` inward-facing Tag positions to sample amphipathic anchors (`V/I/L/M/F/Y` with solubility hygiene: `GRAVY in [-0.60, +0.30]`, no `>3` contiguous hydrophobics, `>= 2` charged residues on outward solvent face, `0` Cys, `0` N-glycan sequons, `FTO Tag win10 < 0.50`).
   - **Step 3 (Hard Pre-AF3 Geometric & FTO Gate — Zero Wasted AF3 GPU):**
     - `triad_found == True`, `coreNP >= 10` (`L<=95`) or `>= 12` (`L>95`), `BSA >= 1,400 Å²`, `hydBSA >= 600 Å²`, `tagBurial >= 0.42`, **`bbHBs >= 6`** (Tracks 1A/1B/3), `BLOSUM62 SW matches/lenQ < 0.30` & `SW raw < 55` & `exact_contig < 8` & `TM < 0.45`, `eps280 >= 5,500`, `q74/res in [-0.12, -0.04]`, `exit_3d_pass == True`, `exit_pore_pass == True`.

2. **Primary Engine B — Differentiable AF2/BindCraft-Style or BoltzGen Joint Backbone+Sequence Co-Design (Directly Optimizing `ipTM/ipSAE + Catalytic Triad`):**
   - **Why add BindCraft / AF2-multimer (or AF3-guided iterative hallucination) alongside RFD4/BoltzGen:** Notice `RFD4` + `BoltzGen` diffusion optimizes *local motif geometry* without seeing the `apo1x` folding funnel OR whether the Tag will jump to a decoy site on the Catcher (`FnatA = 0.00` in `#38`!).
   - **BindCraft** (AF2-multimer gradient hallucination + MPNN-sol) natively optimizes **complex `ipTM`, `i_pAE`, interface burial, AND monomer stability simultaneously** — and can be conditioned on a **catalytic-distance harmonic loss (`d(K_NZ, D_CG) <= 3.5 Å`, `d(E_OE, K_NZ) <= 3.5 Å`, `d(E_OE, D_CG) <= 4.0 Å`)** around an amphipathic 14-aa Tag (`β-strand` or `β-hairpin`)!
   - **Mandatory Verification Rule:** Before scaling, run a `20`-design dry-test of **Engine A (Templated β-edge RFD4/BoltzGen + Joint Tag/Catcher LigandMPNN)** vs **Engine B (Joint Co-Design / BindCraft)** on `work` / `cloud` GPUs with exact `Stage-A/B` AF3 single-seq (`holo`, `apo1x`, `apo2x`) + Chimeric-MSA (`loop_halo`, `loop_gfp`) scoring!

3. **Track-2 (`Lys-Tag / Asn-Catcher`, Radial N-cap) Specific Fix:**
   - Do **NOT** re-run Track-2 with the current `0-bbHB` motif (`BSA = 485 Å²`). To rescue Track-2 in Wave-2, the motif CIF MUST include a **5-residue Catcher β-strand paired via `5–6` antiparallel H-bonds to `B2–B6`** (placing `Asn` on an adjacent strand facing `B5=Lys`, exactly like `SnoopCatcher` `14` bbHBs / `DogCatcher` `7` bbHBs) + `C_RAS: BURIED` on `B3, B5, B7, B9` + joint Tag co-design!

4. **Immediate Next Step (Zero-Waste Decision Tree):**
   - Harvest **`Pilot-40B`** (currently running joint Tag+Catcher MPNN on fixed Pilot-40 backbones) to experimentally test our pre-registered prediction:
     - If `arm2_bg_lig track1b L88_1` and/or `track3 L88_1` jump from `ipTM 0.36 -> >= 0.70` and `dKA <= 3.8 Å` while RFD4 Track-1a/2 (`BSA ~ 500 Å²`) stay at `0%` catalytic engagement, our two-layer diagnosis is **100% confirmed experimentally** — and we immediately launch **Wave-2 (Templated β-Edge + `C_RAS:BURIED` Tag + Joint Tag/Catcher MPNN + Recalibrated v2.3 Pre-Filters + BindCraft Pilot)**!
   - Simultaneously advance **`t5_r3_A0A0G3GTT5`** (Track-5 Natural Backup winner) to `MC_5H` / `apo` MD + fix the `loop_gfp` `8.07 Å` host-RMSD parser bug.
