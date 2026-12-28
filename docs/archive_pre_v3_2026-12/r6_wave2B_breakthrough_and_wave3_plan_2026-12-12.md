# Round 6 Atomic Forensics of Wave-2B v3.1 Breakthrough Leads & Wave-3 Lead-Optimization / Loop-Cracking Blueprint

**Date:** `2026-12-12`
**Author:** Scientist (`gemini-4-neon-high`)
**Project:** `peptide_tag` (`<HOME>/protein-design/peptide_tag/`)
**Primary Evidence Files Audited:**
- [`summary_wave2B_stage1_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/summary_wave2B_stage1_af3.tsv) (`360` rows = `36` designs × `[holo, apo1x]` × `5` AF3 samples)
- [`summary_wave2B_stage2_af3.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/summary_wave2B_stage2_af3.tsv) (`120` rows = `8` Stage-2 survivors × `[apo2x, loop_halo, loop_gfp]` × `5` AF3 samples)
- [`armA_top12.json`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/armA_top12.json), [`armB_top12.json`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/armB_top12.json), [`armC_top12.json`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/armC_top12.json), [`armB_trajectories_screened.json`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/armB_trajectories_screened.json), [`wave2B_stage2_survivors.json`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/wave2B_stage2_survivors.json)
- Direct CPU atomic CIF/PAE inspection on `work` (`CUDA_VISIBLE_DEVICES=''`) across designed PDBs + AF3 `holo`, `apo1x`, `apo2x`, `loop_halo`, and `loop_gfp` structures for `armC_c1_h1_cath__bb06__s03`, `armC_c1_h1_cath__bb06__s04`, `armA_a1_std_cath__bb02__s01`, and `armB_19_gluFirst_MC_4H_inv_L96__B-MPNN__s01`.
- Calibrated benchmarks: [`round4c_calibrations.json`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/round4c_calibrations.json) (`HaloTag7SS` floor `ipSAE_tag >= 0.3781`, `sfGFP LoopA` floor `>= 0.2500`; `4MLI` `P_NAC = 0.779 / 0.546`) & [`gpu4pyscf_ti_4mli_4h_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/gpu4pyscf_ti_4mli_4h_summary.tsv) (`4MLI` `GPU4PySCF ωB97X-D3BJ/def2-TZVP` `dE_dag_eff = 23.84 kcal/mol`, `dE_rxn = -12.81 kcal/mol`).

---

## 1. Executive Verdict & Wave-2B v3.1 Quantitative Scorecard

Wave-2B v3.1 delivered our **first three genuine *de novo* breakthrough leads** spanning all three generator arms, proving for the first time that *de novo* FTO-clean mini-catchers (`84–102 aa`, `symTM = 0.339–0.403`) can simultaneously achieve:
1. **5/5 sub-3.8 Å AF3 catalytic holo convergence + monomeric `apo1x`/`apo2x` stability (`Arm C1`, `armC_c1_h1_cath__bb06__s03`)**,
2. **High-affinity `holo ipSAE = 0.764 / ipTM = 0.880` with 5/5 sub-3.8 Å `dKA` (`Arm B`, `armB_19_gluFirst_MC_4H_inv_L96__B-MPNN__s01`)**, and
3. **5/5 sub-3.8 Å (`min 3.24 Å`) catalytic docking directly inside an intact host protein loop (`sfGFP Loop A`) with `0` heavy clashes and a `2.86 Å` backbone oxyanion hole (`Arm A`, `armA_a1_std_cath__bb02__s01`)**.

### Stage-1 & Stage-2 Funnel Breakdown by Arm (`N = 36` designs)

| Arm | Designs | `apo1x pTM >= 0.70` | `holo dKA <= 5.0 Å` | `holo dKA <= 4.0 Å` | Stage-2 (`both`) | `holo ipSAE >= 0.50` | Key Breakthrough / Root Bottleneck |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Arm A (`RFD4` Minimal-Triad)** | `12` | `10/12 (83%)` | `2/12 (17%)` | `2/12 (17%)` | `2/12 (17%)` | `1/12` | `bb02__s01` hit **5/5 `loop_gfp dKA = 3.24–3.71 Å`**; unbound Tag C-arm (`EEVSE`) limits `ipSAE_tag = 0.018` |
| **Arm B (`ColabDesign` AF2-M v3)** | `12` | `3/12 (25%)` | `4/12 (33%)` | `3/12 (25%)` | `1/12 (8%)` | `1/12` | `armB_19` hit **`holo ipSAE = 0.764 / ipTM = 0.880` (5/5 `dKA <= 3.73 Å`)**; `0/20` apo prescreen + `L_Glu` weight starved `22.5×` |
| **Arm C1 (`RFD4` Schellman U-Latch)** | `12` | **`12/12 (100%)`** | **`5/12 (42%)`** | `3/12 (25%)` | **`5/12 (42%)`** | `1/12` | `bb06__s03` hit **5/5 `holo dKA = 3.10–3.75 Å, dEK = 2.44 Å, ipSAE = 0.565, apo1x = 0.83, apo2x = 0.013, symTM = 0.339`**; sticky rim hijacked onto Host surface in `loop_halo`/`loop_gfp` |

---

## 2. Atomic-Resolution Autopsy of Lead 1: `armC_c1_h1_cath__bb06__s03` (and Sibling `s04`)

### 2.1 Measured Atomic Structure (Design vs. AF3 `holo`, `apo1x`, `apo2x`)
- **Identity:** `L = 102`, `MC_4H_std` (`A16LYS`, `A77GLU`, `B6ASP`, `B9GLY` Schellman turn), `Tag = TTAEDDLTGVTPEE`, `symTM = 0.339` (`4MLI:A`, **100% FTO-clean**), `0 Cys`, `0 N-glycan`, `pI = 4.65`, `q7.4/res = -0.070`, `ε280 = 15,930`.
- **Apo Monomer & Anti-Swap (`apo1x` / `apo2x`):**
  - `s03`: `apo1x pTM = 0.830, pLDDT = 89.7, cRMSD = 0.94 Å`; `apo2x max_ipSAE = 0.0128, max_ipTM = 0.360, rg_ratio = 0.988, max_cRMSD = 0.92 Å` (**zero domain swap or homodimerization**).
  - `s04`: `apo1x pTM = 0.840, pLDDT = 91.2, cRMSD = 0.50 Å`; `apo2x max_ipSAE = 0.0247, max_cRMSD = 1.14 Å`.
- **AF3 `holo` Convergence (`5/5` sub-3.8 Å!):**
  - `s03`: `s0–s4` give `ipTM = 0.690–0.820`, `cRMSD = 0.97–1.07 Å`, `tRMSD = 1.28–1.70 Å`, `holoRMSD = 1.13–1.32 Å`, `d_KA = 3.10–3.75 Å`, `d_EK = 2.32–3.44 Å`, `d_E_OD1 = 3.51–3.81 Å`, `d_E_OD2 = 3.20–3.75 Å`.
  - Best sample `s3` (`ipTM = 0.820`, `ipSAE = 0.5648`, `minPAE_TC = 1.80 Å`, `medPAE_TC = 4.30 Å`):
    - **Schellman $\alpha_L$-Gly Turn 100% Preserved:** Tag SS = `CHHHHHHHaECCCC` with `B9=GLY (φ = +80°, ψ = +13°)` matching design `(+82°, +10°)`. `Tag CA pLDDT = 83.4–95.5` across `B1–B12` (`B13=81.1, B14=73.8`).
    - **`d(Tag_N, Tag_C)` Stayed U-Bent (Did NOT Straighten):** Design `d_NC_CA = 5.97 Å` (`u_dot = 0.767, hs_max = -1.09 Å, com_dot = -0.789`) -> AF3 `holo` `d_NC_CA = 7.47 Å` (`s2`), `7.76 Å` (`s0`), `9.39 Å` (`s3`), `9.85 Å` (`s4`), `10.07 Å` (`s1`), maintaining `u_dot = 0.684–0.983` and `com_dot = -0.531 to -0.714`. By contrast, sibling `s04` (`B8T -> R`) pushed `d_NC` wider to `12.47–15.54 Å` and broke `E77–D6` reach (`4.9–7.0 Å`), confirming `B8T` (or compact polar) is strictly superior to `B8R`.
    - **Catalytic Triad & Novel Dual-Tyr Oxyanion Hole (`s03` holo `s3`):**
      - `A16K.NZ – B6D.CG = 3.10 Å` (`π* = 0.681`, `d(NZ–OD2) = 2.39 Å`, `d(NZ–OD1) = 3.60 Å`),
      - `A77E.OE2 – A16K.NZ = 2.44 Å`, `A77E.OE2 – B6D.OD1 = 3.67 Å`, `A77E.OE2 – B6D.OD2 = 3.75 Å` (dual-reach proton shuttle),
      - **Oxyanion stabilization:** Closest Catcher backbone amide `N` (`A56L.N`) is `6.71 Å` away, so instead **two Catcher Tyr hydroxyls** form a direct dual-H-bond oxyanion cradle: **`A20TYR.OH – B6D.OD2 = 2.44 Å`** and **`A73TYR.OH – B6D.OD1 = 3.05 Å` (`OD2 = 3.13 Å`)**, embedded inside a 5-residue hydrophobic desolvation shell (`A20Y, A37L, A56L, A70W, A73Y` within `3.7–4.5 Å`).
    - **Two Critical Catalytic Watch-Items Identified on `s03`:**
      1. **`A74LYS.NZ` Electrostatic Competitor (`3.60 Å` to `B6D.OD1`):** A nearby cationic `K74` could over-stabilize the unreactive deprotonated `Asp6-` carboxylate or compete with `K16` — must be tested directly in QM/MM AND mutated (`A74Q/M/L`) in Wave-3A.
      2. **Tight CAVER Water-Exit Pore (`0.814 Å` from `OD2`, `0.668 Å` from `OD1`, cavity vol `1.55 Å³`):** Below our static `1.25 Å` CAVER gate; `50 ns MC_4H` + `20 ns TI_ASP_4H` MD will measure whether thermal breathing opens a transient `>= 1.25 Å` water escape channel or traps the leaving `H2O`.

### 2.2 Why `armC_c1_h1_cath__bb06__s03` Failed `loop_halo` (`dKA = 64–69 Å`) & `loop_gfp` (`dKA = 55–59 Å`)

**Critical Fact-Check First:** Our Chimeric-MSA `loop_halo` (`HaloTag7SS`: `...IRPIPTWD-[GSGSGS]-TAG-[GSGSGS]-EWPEFARE...`, WT `5UY1 D139–E140` `CA gap = 3.84 Å`) and `loop_gfp` (`sfGFP LoopA`: `...LVELDGDV-[GGGGS]-TAG-[GGGGS]-NGHKFSVR...`, WT `2B3P V22–N23` `CA gap = 3.81 Å`) assays **ALREADY include `6-aa (GSGSGS)` and `5-aa (GGGGS)` flexible flanking linkers on BOTH sides of the Tag!**

Direct virtual rigid-body grafting of `s03` AF3 holo (`s3`, `d_NC = 9.39 Å` and `s2`, `d_NC = 7.47 Å`) onto WT `5UY1` (`D139–E140`) and `2B3P` (`V22–N23`) yields a decisive geometric proof:

| `s03` Holo Pose -> Host | `0-aa` (`lift = 3.5 Å`) | `+2-aa GS` (`lift = 7.0 Å`) | `+3-aa GGS` (`lift = 9.5 Å`) | `+5-aa GGGGS` (`lift = 13.0 Å`) | Clashing Catcher Residues at `0-aa` |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `s3` (`d_NC = 9.39 Å`) -> `HaloTag7SS` | `19` (`<2.5 Å`) / `70` (`<3.5 Å`) | **`0 / 0`** | **`0 / 0`** | **`0 / 0`** | `A26D (0.53 Å), A27H (1.86 Å), A28L (1.64 Å), A29A (1.25 Å)` |
| `s3` (`d_NC = 9.39 Å`) -> `sfGFP LoopA` | `26` (`<2.5 Å`) / `61` (`<3.5 Å`) | **`0 / 0`** | **`0 / 0`** | **`0 / 0`** | `A26D (2.11 Å), A27H (0.82 Å), A28L (1.96 Å), A30D (2.87 Å)` |
| `s2` (`d_NC = 7.47 Å`) -> `HaloTag7SS` | `1` (`<2.5 Å`) / `10` (`<3.5 Å`) | **`0 / 0`** | **`0 / 0`** | **`0 / 0`** | `A27H (2.20 Å)` only |
| `s2` (`d_NC = 7.47 Å`) -> `sfGFP LoopA` | `13` (`<2.5 Å`) / `41` (`<3.5 Å`) | **`0 / 0`** | **`0 / 0`** | **`0 / 0`** | `A24G (2.16 Å), A27H (1.09 Å), A28L (2.35 Å)` |

**Root Cause (Proven Directly in `loop_halo` & `loop_gfp` CIFs):**
1. **It is NOT steric incompatibility at `+2–6 aa` linker length (`0` clashes at `>= 2-aa GS`!)** — at `0-aa`, ONLY a tiny 4-residue surface rim turn (`A26D–A27H–A28L–A29A`, `hs_max = +3.41 Å` at `A27H`) touches the host.
2. **It IS Off-Target Host-Surface Hijacking Driven by Competitive Interface Energy + Floppy `5–6 aa` Linker Entropy:**
   - In `loop_halo` (`s0, s2`), `s03` made **`0` contacts with the Tag** (`Tag pLDDT = 28.8`, `Tag d_NC = 13.9 Å`, `PAE(Tag->C) = 30.9–31.4 Å`), while using its **exact Tag-binding pocket + hydrophobic rim (`A20Y, A25Y, A27H, A28L, A33E, A36R, A37L, A40R, A55G`)** to dock onto HaloTag's native surface (`H11-Y12-V13-E14-L16-G17-E18-Y22-L75-R84`: `25–26` contacts, `nontag_bsa = 728 Å²` 1-sided / `1455 Å²` total, `ipSAE_nontag = 0.397`, `minPAE_nontag = 5.20 Å`).
   - In `loop_gfp` (`s0, s2`), `s03` again made **`0` contacts with the Tag** (`Tag pLDDT = 41.6`, `Tag d_NC = 13.8–15.1 Å`, `PAE(Tag->C) = 29.2–31.2 Å`), docking the **same sticky pocket rim (`A25Y, A27H, A28L, A33E, A36R, A40R, A49D, A51A, A52A`)** onto sfGFP's β-barrel face (`N63, K65, R97, Y167, N168, N170, S171, N173, Y175, R192, N194, V200`: `28–32` contacts, `nontag_bsa = 1039 Å²` 1-sided / `2078 Å²` total).
   - **Mechanism:** `s03`'s Tag complex buries only `~578 Å²` 1-sided (`1156 Å²` total, `holo ipSAE = 0.565`), and the `5–6 aa` floppy `GS` linkers + zero-MSA gap on the Tag create a large conformational entropy penalty (`d_NC` floats open to `14–15 Å`). Against that modest Tag affinity, the exposed aromatic/hydrophobic rim (`A25Y/A27H/A28L/A37L`) gains `728–1039 Å²` 1-sided BSA by plastering onto the deep-MSA folded host protein!
3. **Exact 3-Part Fix:** (i) **Affinity-mature `holo ipSAE` from `0.565 -> >= 0.78–0.85`** (expanding Tag return-arm `B10–B14` contacts — `B13E` currently makes `0` contacts — and boosting `BSA` to `1450–1850 Å²`), (ii) **`RFD4` partial-diffusion rim shaving on `A22–A33` + rim polarization (`A25Y/A27H/A28L`)** to simultaneously clear `0-aa` host clashes (`hs_max <= 0.0 Å`) AND destroy the sticky non-specific host-binding patch, and (iii) **evaluate `0-aa` AND `+2-aa (GS)` alongside standard `5–6 aa` linkers** so host tethering entropically pre-organizes the Schellman U-turn rather than letting it flop open to `15 Å`.

---

## 3. Atomic-Resolution Autopsy of Lead 3: `armA_a1_std_cath__bb02__s01`

### 3.1 Verdict: 100% Genuine, Reproducible (`5/5`) Catalytic Loop-Binding Pose!
`armA_a1_std_cath__bb02__s01` (`L = 84`, `MC_4H_std`, `A19LYS`, `A45GLU`, `A66GLY` oxyanion, `Tag = SSYFSDITEEVSES`, `apo1x pTM = 0.770, pLDDT = 86.3, cRMSD = 0.74 Å`) is **NOT a lucky random contact** — it is our **first reproducible (`5/5` AF3 samples) *de novo* catalytic loop-docked complex inside an intact host protein (`sfGFP Loop A`)**:

| `loop_gfp` Sample | `ipTM` | `ipSAE_tag` | `vsDesign RMSD` | `d_KA (Å)` | `d_EK / d_E_OD2 (Å)` | `π*` / `BD (°)` | `Oxyanion N (Å)` | Tag / NonTag Contacts (`<3.8 Å`) | `nontag BSA (Å²)` | Clashes |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `s0` | `0.510` | `0.0150` | `3.47 Å` | `3.49` | `3.39 / 4.59` | `0.578 / 110°` | `66G.N` | `37 / 6` | `331.8` | `0` |
| `s1` | `0.530` | `0.0183` | `2.51 Å` | **`3.24`** | **`3.64 / 4.12`** | `0.609 / 124°` | **`66G.N = 2.86 Å`** | **`30 / 7`** | **`145.3`** | **`0`** |
| `s2` | `0.510` | `0.0147` | `3.52 Å` | `3.61` | `5.48 / 4.70` | `0.625 / 130°` | `66G.N` | `37 / 7` | `248.4` | `0` |
| `s3` | `0.540` | `0.0144` | `3.69 Å` | `3.51` | `3.28 / 4.39` | `0.373 / 124°` | `66G.N` | `26 / 6` | `149.3` | `0` |
| `s4` | `0.530` | `0.0141` | **`1.58 Å`** | `3.71` | `4.48 / 4.75` | `0.511 / 132°` | `66G.N` | `35 / 7` | **`61.1`** | `0` |

- **Remarkable Entropic Pre-Organization Effect:** In free `holo`, only `1/5` samples (`s0`) bound catalytically (`d_KA = 3.90 Å`), while `4/5` samples slipped/straightened (`d_NC = 37–42 Å`, `d_KA = 10.3–11.4 Å`). Grafting into `sfGFP LoopA` tethered the Tag ends (`d_NC = 7.63 Å` in `s4`, `12.38 Å` in `s1`), **boosting catalytic convergence from `1/5` to `5/5` with `0` clashes, `0.86–0.88 Å` host RMSD, `ipSAE_nontag = 0.0000`, and a textbook `2.86 Å` `A66GLY.N -> D6.OD1` backbone oxyanion hole (+ `A47TYR.OH = 3.40 Å`)!**

### 3.2 Why `ipSAE_tag = 0.0183` Despite `ipTM = 0.53`, `5/5` Convergence, & `d_KA = 3.24 Å`
1. **Unbound C-Arm (`B9–B13: EEVSE`) Cuts Affinity in Half:**
   - The 7-residue N-arm (`B1–B7: SSYFSDI`) makes **`28/30` Tag contacts** (`B3Y, B4F, B5S, B6D, B7I` dock cleanly as an edge $\beta$-strand with `pLDDT = 58.7–69.8`).
   - The 6-residue C-arm (`B9–B13: EEVSE`) is poly-anionic and makes **`0` Catcher contacts** (`pLDDT = 33.7–39.8`, flapping in solvent; only `B8T` and `B14S` have 1 contact each).
2. **Exact PAE-to-ipSAE Math:** Because only half the Tag (`~7 aa`) is anchored, `PAE(Tag->C)` bottoms out at **`6.00 Å`** (`p10 = 10.8–11.5 Å`, `med = 18.0 Å`, `48–70 / 1176` pairs `< 10 Å`). In Dunbrack `ipSAE` (`cutoff = 10.0 Å`), small `n_res < 15` floors `d0 = 1.0 Å`, so `PAE = 6.0–8.5 Å` maps to `1 / (1 + (6.0/1.0)^2) = 0.027`, collapsing `ipSAE_tag` to `0.014–0.018`!
3. **Three Fixable Secondary Defects on `armA_bb02`:**
   - **HaloTag off-target sticking (`loop_halo` `d_KA = 53 Å`, `ipSAE_nontag = 0.554`):** Catcher's hydrophobic β-edge (`22K, 25Y, 27V, 46L, 70A`) docks onto HaloTag's exposed hydrophobic patch (`F168, P198, M199, V201, V202, P204, L205`) because the single-arm Tag (`holo ipSAE = 0.205`) cannot outcompete it.
   - **Partial `apo2x` domain swap in `2/5` samples (`s1, s4`):** `cRMSD = 7.87–10.80 Å`, `ipTM = 0.37–0.40` (`45–49` inter-chain CA contacts between `46–50` and `70–78`, vs `5` in `s0`).
   - **Marginal FTO (`symTM = 0.403` to `9N2X:A`, `0.023` above our `0.38` cap) & Design Rim Overhang (`hs_max = +10.61 Å` at `A54–A57`):** Both are solved simultaneously by `RFD4` partial diffusion (`T = 0.25–0.35`) trimming `A52–A59` and sculpting a C-arm cradle (`B9–B13`)!

---

## 4. Atomic-Resolution Autopsy of Lead 2 (`armB_19`) & Root Fix for `Arm B` (`0/20` `apo1x`)

### 4.1 Atomic Diagnosis of `armB_19_gluFirst_MC_4H_inv_L96__B-MPNN__s01`
- **What Worked:** Highest holo affinity in the entire project — **`5/5` samples `d_KA = 3.63–3.73 Å`**, **`holo ipSAE = 0.7643`**, **`holo ipTM = 0.880`**, `symTM = 0.372` (`2WW8:A`, FTO-clean Catcher), `MC_4H_inv` (`A65ASP`, `A21GLU`, `B5LYS`), `gluFirst` FTO-inverted topology.
- **Why `apo1x` Collapsed (`pTM = 0.43–0.51`, `cRMSD = 4.65–14.84 Å`, `Rg = 19.6–23.2 Å`):**
  - `armB_19` is an **obligate 2-helix coiled-coil hairpin** (`H1 = 4–35`, short turn `36–39`, `H2/H3 = 40–94`; `core_np_total = 6`, `core_np_percolating = 1`, `max_apo_hyd_patch = 402.5 Å²`).
  - Its Tag (`GESVKEEALEELTG`) straightened into a **12-residue α-helix (`CHHHHHHHHHHHCC`, `d_NC = 19.3 Å`)** that supplies the **missing 3rd helix** of a 3-helix coiled-coil bundle! Removing the Tag exposes the hydrophobic coiled-coil stripe so `apo1x` flops open (`Rg = 23 Å`).
- **Why `d_Glu` Drifted to `13.66–14.14 Å` (and Failed in `20/20` Arm B Trajectories: `d_glu_k = 11.2–25.6 Å`!):**
  1. **Code-Level Loss-Weight Starvation in [`armB_colabdesign_v31.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave2B_v31/armB_colabdesign_v31.py#L270-L300):** `cat_geom = 0.25 * (5.0 * L_KA + 1.5 * L_oop + 0.5 * L_Glu + ...)` with `weights["cat_geom"] = 1.2` and `L_Glu` `scale = 1.5` gave `L_Glu` an effective gradient **`22.5×` weaker than `L_KA`** (`0.15 / 1.5` vs `1.5 / 1.0`) and drowned beneath `plddt=2.5, con_c=2.5, i_con=2.0, i_pae=2.0, i_ptm=2.5`. Thus `AF2-Multimer` converged `L_KA` (`3.05 Å`) while completely ignoring `L_Glu` (`13.5–25.6 Å`) in **20/20 trajectories**!
  2. **Coiled-Coil Register Mismatch in `armB_19`:** `A21GLU` (`H1`) and `A65ASP` (`H3`) ended up `17.16 Å` (`CA–CA`) apart, while **`A66GLU` (`5.36 Å`) and `A69GLU` (`5.72 Å`)** on `H3` sit directly beside the `D65–K5` midpoint!
  3. **No Oxyanion Hole (`top3_oxy_N` = `A66E.N` at `3.69 Å`, intra-helix `i+1`)** because `L_oxy` (`0.25 * 0.35 * 1.2 = 0.105`) was similarly starved!

### 4.2 Why `0/20` Arm B Trajectories Passed `apo1x` Prescreen — and the Exact `Arm B v3.2` Dual-Objective Root Fix
In [`armB_trajectories_screened.json`](file://<HOME>/protein-design/peptide_tag/results/wave2B_v31/armB_trajectories_screened.json), ALL `20/20` trajectories stalled at `af2_ptm = 0.24–0.40` (`af2_plddt = 0.40–0.64`, `loss_end = 40–88`) because:
- **`"ptm"` was completely omitted from `base_weights`** ([`armB_colabdesign_v31.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave2B_v31/armB_colabdesign_v31.py#L511-L524))!
- **Zero explicit `apo1x` monomer fold term** allowed `AF2-Multimer` to cheat with obligate Tag-dependent 2-helix rods (`Rg = 15–22 Å`).
- **`L_Glu` (`0.15`), `L_U_close` (`0.75`), `L_halfspace` (`0.30`), and `L_Rg` (`0.60`) were all starved** against `plddt + con_c + i_con + i_pae + i_ptm = 10.0`.

**Root Architectural Upgrade (`Arm B v3.2` — Coupled Dual-Objective `Holo + Apo` Differentiable Backprop):**
1. **Shared-Logit Dual Forward Pass (`AF2-Multimer-v3` Holo + `AF2-Monomer` Apo):**
   - At every optimization step, pass the full sequence logits `seq_logits[:L_c + L_t]` through `AF2-Multimer-v3` (`holo`) AND slice `seq_logits[:L_c]` through `AF2-Monomer` (`model_1_ptm`/`model_2_ptm`, `apo1x`, `~0.25 s/step` on A100) summing gradients onto the shared Catcher logits `seq_logits[:L_c]`.
   - Explicit `L_apo` loss: `2.5*(1 - apo_ptm) + 2.0*apo_plddt_loss + 1.5*apo_pae + 2.0*L_apo_holo_rmsd(CA_apo, CA_holo_A) + 2.5*L_Rg(rg_apo <= 13.0 Å)` + explicit `"ptm": 2.0` on holo!
2. **10× Tighter `L_Glu` + Early `CA(E)–CA(cat)` Funnel + Stronger U-Tag/Halfspace Weights:**
   - Re-weight `cat_geom`: `L_KA (w=4.0, scale=1.0)`, **`L_Glu (w=4.5, scale=1.0)` + `L_CA_E_cat` (`relu(d_CA(E,cat) - 8.5)^2`, `w=1.5`)**, `L_oop (w=2.0)`, `L_oxy (w=1.5, scale=1.0)`, `L_burial (w=0.6)`, `L_water_exit (w=0.6)`.
   - Re-weight `loop_geom`: **`L_U_close (w=4.0, d_NC in [4.5, 6.5] Å)`**, `L_co_dir (w=2.0)`, **`L_halfspace (w=3.0, halfspace_max <= 0.5 Å)`**, `L_cone (w=1.5)`.
3. **Two-Phase Curriculum (`150` steps, `num_recycles: 1 -> 2`):**
   - **Phase 1 (`60` logit steps, `recycles=1`):** Fold globular `apo1x` (`pTM >= 0.72, Rg <= 13.5 Å`) + pull catalytic triad (`d_KA, d_EK, d_ED <= 4.0 Å`) + U-tag (`d_NC <= 7.0 Å`) into basin.
   - **Phase 2 (`70` annealed soft steps `T: 1.0 -> 0.2`, `recycles=2`) + `16` semigreedy steps (with joint `apo + holo` acceptance):** Lock `apo1x pTM >= 0.80`, `apo_holo_rmsd <= 1.2 Å`, `d_KA <= 3.2 Å`, `d_Glu <= 3.0 Å`, `π* >= 0.75`, `d_NC <= 7.0 Å`.

---

## 5. Concrete Wave-3 Execution Plan (`work:0` A100 + `cloud:0,1` RTX 4090)

### 5.1 Wave-3A: Immediate Lead Maturation & First De Novo QM/MM Barrier Validation (`~1.5–2.0 h` on `work:0` + parallel `cloud:0,1`)

1. **Track 3A-1 — Lead 1 (`armC_c1_h1_cath__bb06`) Maturation + Rim Shaving (`work:0`, `~35 min`):**
   - **3A-1a (`mpnn_deep`):** `64` `multistate_mpnn_v31` sequences on `bb06` (`T = 0.15, 0.25`) with explicit bias sweeps: (i) **neutralize `A74K -> Q/M/E/L`** (eliminate electrostatic competitor at `3.60 Å`), (ii) **polarize sticky rim `A25Y/A27H/A28L -> D/E/S/T/N/Q`** (kill Halo/GFP off-target surface binding), and (iii) **optimize return-arm `B10–B14` + pocket contacts** to push `BSA >= 1400 Å²` & `holo ipSAE >= 0.78`.
   - **3A-1b (`rfd4_rim_shave`):** `16` `RFD4` partial-diffusion backbones (`T = 0.25–0.35`) redesigning **ONLY rim segment `A22–A33`** (fixing catalytic core `A1–A21, A34–A102` + Schellman Tag `B1–B14`) to drive `hs_max <= 0.0 Å` (`0` clashes at `0-aa`!) and open CAVER water exit `>= 1.25 Å`, followed by `multistate_mpnn_v31`.
   - **3A-1c (`cd_maturation`):** `8` `ColabDesign` `fixbb`/partial-hallucination trajectories seeded from `s03` holo `s3` under our coupled `holo + apo` loss (locking `A16K, A77E, A20Y, A73Y, B6D, B9G`, mutating `A74 != K/R`, polarizing `A25–A29`), targeting `holo ipSAE >= 0.80, d_NC <= 7.5 Å, apo1x pTM >= 0.85`.
2. **Track 3A-2 — Lead 3 (`armA_a1_std_cath__bb02`) C-Arm Completion + Rim Shaving + Anti-Swap (`work:0`, `~35 min`):**
   - **3A-2a (`mpnn_deep` + `cd_carm`):** Fix proven catalytic N-arm (`B1–B7: SSYFSDI`) + triad (`A19K, A45E, A66G` oxyanion hole); redesign **`B8–B13`** (replacing non-binding poly-anionic `EEVSE`!) + opposing Catcher pocket; polarize the `25Y/27V/46L` Halo-sticking β-edge; add negative-design gatekeepers on `45–50` & `70–78` to eliminate the `2/5` `apo2x` domain swap.
   - **3A-2b (`rfd4_rim_shave`):** `16` `RFD4` partial-diffusion backbones modifying **`A52–A59`** (`hs_max +10.6 Å -> <= 1.0 Å`) AND sculpting a C-arm pocket around `B9–B13`, with hard pre-AF3 FTO filter **`symTM < 0.36`** (clearing `9N2X:A` `0.403 -> < 0.36`).
3. **Track 3A-3 — Lead 2 (`armB_19`) Apo-Core Rescaffolding + `E69`/H4 Catalytic Rescue (`work:0`, `~20 min`):**
   - `16` `RFD4` partial-scaffolding backbones keeping `armB_19`'s high-affinity `D65–K5` interface while scaffolding a 3rd/4th backing Catcher helix (`L = 96–108, Rg <= 13.0 Å, core_np_percolating >= 12`), placing catalytic `Glu` at `d_E_K/D <= 3.0 Å` (either on `H3` `i+4` or backing `H4`), and bending the Tag into a `d_NC <= 7.5 Å` U-latch.
4. **Track 3A-4 — Multi-Linker Chimeric-MSA AF3 + `apo2x` + `Chai-1` Cross-Check (`work:0`, `~45 min`):**
   - Top `24` matured candidates (`10` from `bb06`, `10` from `armA_bb02`, `4` from `armB_19`) -> Stage-1 AF3 (`apo1x + holo`).
   - Advance all Stage-1 passers (`apo1x pTM >= 0.75, holo ipSAE >= 0.65, d_KA <= 3.6 Å, d_Glu <= 3.8 Å`) to Stage-2 AF3 testing:
     - **`apo2x`** (`ipSAE < 0.30, ipTM < 0.25, rg_ratio <= 1.15, max_cRMSD < 2.0 Å`),
     - **THREE loop-linker formats on BOTH `HaloTag7SS` & `sfGFP LoopA`:** (a) **`0-aa` direct graft** (maximum entropic U-turn pre-organization), (b) **`+2-aa (GS)` flanked graft** (our proven `0`-clash virtual-graft sweet spot), and (c) **standard `5–6 aa (GSGSGS/GGGGS)` Chimeric-MSA** (direct comparison vs `round4c` floors `0.3781` Halo / `0.2500` GFP),
     - **`Chai-1` orthogonal cross-check** on Top `6` loop-passing candidates (`d_KA <= 4.0 Å, d_Glu <= 4.0 Å` agreement between AF3 and Chai-1).
5. **Track 3A-5 — FIRST De Novo Calibrated MD + TI + `GPU4PySCF` QM/MM Reaction-Barrier Run on `armC_c1_h1_cath__bb06__s03` (`cloud:0,1` + `work:0`, runs in parallel!):**
   - Launch immediately on `cloud` (`50 ns MC_4H` holo MD + `50 ns apo` MD at `300 K` & `350 K` + `20 ns TI_ASP_4H` DFT-IPolQ MD) starting from `s03` AF3 holo `s3` (and pair with `s03_A74Q` once Wave-3A confirms `A74Q` preserves `holo ipSAE >= 0.65`):
     - Quantify `P_NAC`, `waters_4A_nz`, `A20Y/A73Y` oxyanion H-bond occupancy, `A74K` salt-bridge trapping, `p_dual_reach` (vs `4MLI = 0.573`), `shuttle_count` (vs `4MLI = 40`), and dynamic CAVER water-exit opening (`exit_r_min >= 1.25 Å`).
     - Extract `6` equilibrated TI snapshots -> `xtb` scan -> **`GPU4PySCF ωB97X-D3BJ/def2-TZVP` QM/MM** (exact protocol calibrated on `4MLI = 23.84 kcal/mol`, `dE_rxn = -12.81 kcal/mol`, with `A16K, B6D, A77E, A20Y, A73Y` in QM region; test `A74K` sensitivity!).

### 5.2 Wave-3B: Scaled De Novo Generation (`Arm C1` + `Arm A` Dual-Arm + Fixed `Arm B v3.2`, `~3–4 h` on `work:0`)
Once Wave-3A confirms loop-cracking (`ipSAE_tag >= 0.50` on `HaloTag7SS` or `sfGFP LoopA`), scale fresh backbone diversity for a rock-solid multi-scaffold wet-lab portfolio:
- **Scaled `Arm C1` (`64` RFD4 backbones: `32` `h1_cath`, `16` `h0_cath`, `16` `h1_free`):** Enforce `hs_max <= 0.0 Å`, `exit_r_min >= 1.25 Å`, `BSA >= 1350 Å²`, `max_apo_hyd_patch <= 250 Å²`, `symTM < 0.38`, and ban `K/R` within `4.5 Å` of `B6D` (except catalytic `K16`) during MPNN!
- **Scaled `Arm A` (`32` RFD4 backbones: `16` `A1_std`, `16` `A2_inv`):** Add mandatory **Dual-Arm Contact Gate** in pre-AF3 scoring (`>= 3` Catcher contacts on `B1–B6` AND `>= 3` on `B9–B13`, preventing unbound C-arms like `bb02`'s `EEVSE`) + `hs_max <= 1.0 Å` + `symTM < 0.38`.
- **Fixed Dual-Objective `Arm B v3.2` (`24` trajectories: `12` `gluFirst`, `12` `catFirst`; `50% MC_4H_std / 50% MC_4H_inv`):** Coupled `AF2-Multimer (holo) + AF2-Monomer (apo)` backprop + `10×` `L_Glu` + `3×` `L_U_close`/`L_halfspace` + `150`-step 2-phase curriculum.

### 5.3 Mandatory Neon-Specified Dry-Test Gate Before Any Wave-3 GPU Production Launch
Per lab law, `Coder` (`flash`) MUST execute these exact real-artifact dry tests and return raw measured numbers before launching Wave-3A or Wave-3B production runs:
1. **Dry Test 1 (Wave-3A `s03` Rim-Shave + MPNN Bias Invariance):** Verify `RFD4` partial-diffusion output on `armC_c1_h1_cath__bb06__s03` maintains `cRMSD(fixed core A1-21,A34-102) <= 0.5 Å`, `C–N` stitch bonds in `[1.25, 1.42] Å`, `hs_max <= 0.5 Å`, `0` clashes `< 2.4 Å`, and `LigandMPNN` `--single_aa_score 1 --use_sequence 1` drift `< 1e-6` nats.
2. **Dry Test 2 (Wave-3A `s03` MD/TI System Setup on `work` CPU):** Verify `MC_4H` protonation (`A16K = LYN` neutral, `B6D = ASH` or `ASP` per `MC_4H` standard, `A77E = GLH/GLU` matching `4MLI` protocol), `0` broken bonds, `0` clashes, and exact `100 ps` NPT stability (`RMSD < 2.0 Å`, `d_KA < 4.5 Å`) before launching `50 ns` / `20 ns TI`.
3. **Dry Test 3 (Wave-3A Multi-Linker Chimeric-MSA Assembly):** Verify `0-aa`, `+2-aa (GS)`, and `5–6 aa` HaloTag7SS/sfGFP LoopA JSONs have exact `insert_range`, zero MSA leaks on Tag+linker tokens, and `WT` host MSA alignment parity (`length == len(host_seq)`).
4. **Dry Test 4 (Wave-3B `Arm B v3.2` Dual-Objective Single-Trajectory Gate):** Run `1` trajectory (`L_c = 96, MC_4H_inv, gluFirst`) and assert ALL SIX physical invariants before scaling to `24` trajectories: (i) step-0 catalytic atom masks `== 1`, (ii) `apo1x_af2_ptm >= 0.75` and `apo_holo_rmsd <= 1.8 Å`, (iii) `d_KA <= 3.5 Å`, (iv) **`d_glu_k <= 3.5 Å` AND `d_glu_od2 <= 3.8 Å`** (directly proving `L_Glu` starvation is fixed!), (v) `d_NC <= 7.0 Å`, (vi) `halfspace_max <= 1.5 Å` and `Rg_apo <= 13.5 Å`.

---

## 6. Hard Exit Criteria for Wave-3 -> Wet-Lab Candidate Lock
- **Structural & Monomeric Gate:** `apo1x pTM >= 0.80, pLDDT >= 88`; `apo2x ipSAE < 0.25, ipTM < 0.25, rg_ratio <= 1.15, max_cRMSD < 2.0 Å`; `0 Cys`, `0 N-glycan`, `pI 4.0–5.3`.
- **FTO Hard Gate:** Catcher `symTM < 0.38` against full patent blacklist, `0` protected scaffold ancestry; Tag `max_exact_run <= 3`, `win10_id <= 0.30`.
- **Catalytic Holo + Orthogonal Cross-Check:** `holo ipSAE >= 0.75, ipTM >= 0.85, d_KA <= 3.5 Å, d_Glu <= 3.5 Å, π* >= 0.65`, corroborated by `Chai-1` (`d_KA <= 4.0 Å, d_Glu <= 4.0 Å`).
- **Universal Loop-Cracking Gate:** **`HaloTag7SS` AND `sfGFP LoopA` `ipSAE_tag >= 0.50`** (beating `round4c` `0.3781 / 0.2500` floors with margin), `d_KA <= 4.0 Å`, `0` heavy clashes, `host_core_rmsd <= 1.5 Å`, `ipSAE_nontag < 0.15` (on `0-aa` or `+2-aa GS` or standard `5–6 aa` linker).
- **Calibrated Kinetic / QM/MM Gate:** `50 ns MC_4H` `P_NAC >= 0.30` & `waters_4A_nz <= 0.10`, `20 ns TI` `p_dual_reach >= 0.25`, and `GPU4PySCF ωB97X-D3BJ/def2-TZVP` `dE_dag_eff <= 25.0 kcal/mol` (within `~1.2 kcal/mol` of calibrated `4MLI = 23.84 kcal/mol`).
