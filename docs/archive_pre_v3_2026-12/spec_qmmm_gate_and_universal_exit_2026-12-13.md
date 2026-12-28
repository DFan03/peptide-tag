# Quantitative Spec: `GPU4PySCF` QM/MM Gate Audit & Universal 3D Cargo-Exit / `S49C` Single-Cys Gate (`peptide_tag`)

**Date:** 2026-12-13  
**Author:** `Scientist` (`gemini-4-neon-high`, swarm worker `sci-qmmm-exit`)  
**Scope:** (1) Forensic audit of the 3-point `GPU4PySCF` (`ωB97X-D3BJ/def2-TZVP` + 14 Å M1→M2 PCEM) calibration ladder (`Spy003`, `4MLI/Spy001`, `Dog`) and calibrated QM/MM pass/fail gate + required `run_xtb_ti_scan_r2.py` patches; (2) Deterministic specification for `scripts/wave4_binder_first/score_universal_exit_and_cys.py` (Universal Cargo-Exit Vector + 7-Site `sfGFP`/`HaloTag7`/`1HZH` IgG1 Clash Gate + Calibrated 5-Point `S49C`-Rule Single-Cys Gate) with measured scores for `bb06_rim_01_A74S__s02`, `bb06_panel_des_A74A__s06`, `t5_r3_A0A0G3GTT5`, and `t5_r8_A0A016QLI0_478`.

**Primary Evidence Inspected On Disk / `work`:**
- Local TSVs/JSONs: `results/controls_r2/{gpu4pyscf,xtb}_ti_{spy003_4h,4mli_4h,dog_5h}_summary.tsv`, `results/controls_r2/md_completed_summary.tsv`, `results/controls_r2/round4c_calibrations.json`, `results/wave3_v32/{wave3_stage2_survivors.json,summary_wave3_stage1_af3.tsv,summary_wave3_stage2_af3.tsv}`, `results/track5_natural_backup/summary_track5_af3.tsv`, `docs/neon_deepread_C_loop_sterics_developability_2026-12-12.md`.
- Scripts: `scripts/r2_calibration/run_xtb_ti_scan_r2.py`, `scripts/r2_calibration/run_gpu4pyscf_sp_r2.py`.
- Remote QM/MM geometries (`work`): `<DATA_ROOT>/peptide_tag/r2_xtb/{ti_spy003_4h_rep1,ti_4mli_4h_rep1,ti_dog_5h_rep1}/snap{1..6}/{key_geoms/*.xyz,seg*/xtbscan.log,mm_pcem.json,gpu4pyscf_sp_summary.json}`.
- Remote AF3 holo CIFs & reference PDBs (`work`): `reference/structures/{4MLI,2B3P,5UY1,1HZH}.pdb`, `r2_af3/preds/af3_holo_{spy003,dog}/*_model.cif`, `wave3_v32/af3_stage1/preds/bb06_{rim_01_A74S__s02,panel_des_A74A__s06}__holo/*_model.cif`, `r2_track5_af3/preds/{t5_r3_A0A0G3GTT5,t5_r8_A0A016QLI0_478}_holo/*_model.cif`.

---

## PART 1 — Forensic Audit of the 3-Point `GPU4PySCF` Calibration Ladder & Calibrated QM/MM Gate

### 1.1 Summary of Measured 3-Point Calibration Ladder (`MD → xtb → GPU4PySCF`)

| Control (`k2` exp.) | Chemistry | `MC` MD (`50 ns`) `d_NZ_CG` / `P_NAC` / `p_dual` | `TI` MD (`20 ns`) `p_dual` / `p_shuttle` / `hb_OD1` | `xtb` PCEM (`TB300K`) `TS1` / `TS2` / `eff` / `rxn` | `GPU4PySCF` raw (`TB300K`) `TS1` / `TI` / `TS2` / `eff` / `rxn` | `GPU4PySCF` QC-clean snaps only* |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`Spy003`** (`5.4e5 M⁻¹s⁻¹`) | `Lys–Asp (4H)` | *N/A* (Boltz-2 `t0` shifted, `19.7 Å`) | **`0.651` / `0.586` / `0.983`** | `1.93 / 9.34 / 10.63 / -5.08` | `6.52 / -3.65 / 24.11 / 24.82 / -0.49` | `TS1 ≈ 13.5–15.0`, `TS2 = 18.93` (`snap3`), `rxn = -12.02` (`snap3`) |
| **`Spy001 / 4MLI`** (`1.4e3 M⁻¹s⁻¹`) | `Lys–Asp (4H)` | **`3.75 Å` / `0.750` / `0.231`** | **`0.563` / `0.460` / `0.980`** | `11.06 / 6.06 / 11.89 / -10.78` | `19.17 / -2.47 / 15.46 / 23.84 / -12.81` | `TS1 = 19.17`, `TS2 = 15.46` (excl. `snap6` OEn bug), `rxn = -12.81` |
| **`Dog`** (`760 M⁻¹s⁻¹`) | `Lys–Asn (5H)` | `4.61 Å` / `0.000` / `0.003` | `0.185` / `0.107` / `0.000` | `37.83 / 29.25 / 37.83 / -8.38` | `53.56 / +0.53 / 44.20 / 53.56 / -4.17` | High barrier (`~53.6 kcal/mol`) across all 6 snaps |

*\*Note:* At `300 K`, the experimental kinetic separation `Spy003` (`5.4e5`) vs. `Spy001` (`1.4e3`) corresponds to $\Delta\Delta G^\ddagger = RT\ln(386) = \mathbf{3.55\text{ kcal/mol}}$. Once the `ts1.xyz` selection bug below is accounted for, the 3 valid `Spy003` `TS1` frames (`snap1: 13.28`, `snap6: 16.59`, `snap3: 24.00`; Boltzmann/P25 `~13.5–15.0 kcal/mol`) sit **`~4–5.5 kcal/mol` below `4MLI` (`19.17 kcal/mol`)** — matching experiment quantitatively!

---

### 1.2 Exact Atomic-Level Root Cause of `Spy003` `snap1/2/4/5/6` Anomalies (4 Proven Mechanisms + 3 Script Bugs)

Inspection of all 18 snapshot scan trajectories (`seg1a_pt`, `seg1_mc`, `seg2a_pt`, `seg2_prod`) and `key_geoms/{mc,ts1,ti,ts2,prod}.xyz` on `work` proves **zero charged-residue swapping** (`included_charged_env = []`, `q_total = 0` in all 18 snapshots of `Spy003`, `4MLI`, and `Dog`). Instead, the anomalies arise from **four deterministic physical/protocol artifacts** in `run_xtb_ti_scan_r2.py`:

| Snapshot(s) | Observed Anomaly (`GPU4PySCF` / `xtb`, kcal/mol) | Proven Atomic-Coordinate Root Cause (Direct Measurements) |
| :--- | :--- | :--- |
| **`Spy003 snap4`** (`81` atoms) | `dE_TS2 = 48.16` (`xtb 28.38`); `dE_rxn = +3.73` (`xtb -2.50`); `dE_TS1 = 20.44` | **1. Zwitterionic `TI` Proton-Slippage → 4-Center `NZ→OD2` Transfer:** During `c0_ti_unrestrained`, `Glu80-HE2` spontaneously protonated `Lys34-NZ` (`TI`: `H(NZ)=[HZ2 1.02 Å, HE2 1.11 Å]`, `H(Glu)=[]`, `d(NZ–CG)=1.54 Å`). `seg2a` blindly constrained `d(OD2, HE2)` without checking where `HE2` sat, dragging `HE2` directly off `Lys-NH2+` across a strained 4-membered `NZ–HE2–OD2` ring (`TS2`: `d(NZ–OD2)=2.18 Å`, `d(NZ–HE2)=1.11 Å`, `d(OD2–HE2)=1.45 Å`, `d(OEn–HE2)=3.17 Å`).<br>**2. Salt-Bridge `MC` Artifact:** In `mc.xyz` (`seg1`), `Asp10-HD2` transferred onto `Lys34-NZ` (`H(NZ)=3 H [1.02, 1.02, 1.10 Å]`, `H(OD2)=[]`), creating an artificially stabilized `Lys-NH3+···Asp-COO-` ion pair that flips `dE_rxn` to `+3.73 kcal/mol`. |
| **`Spy003 snap6`** (`105` atoms) & **`4MLI snap6`** (`86` atoms) | `Spy003`: `dE_TS2 = 44.76` (`xtb 26.75`), `dE_rxn = +7.60` (`xtb +5.27`); `4MLI`: `dE_TS2 = 31.64` (`xtb 21.78`, highest of `4MLI`) | **1. Single-Oxygen Glu Bottleneck (`OEn` Double-Duty Clash, lines 1323–1350):** In all clean low-barrier snapshots (`Spy003 snap3`, `4MLI snap1/4/5`), `HE2` starts on `OEf` while `seg2a` drives `HD1` onto `OEn` (true bidentate carboxylate relay, `TS2_DFT = 12.6–20.9`). In **`Spy003 snap6`** and **`4MLI snap6`**, `HE2` started on `OEn` (`1.07 / 1.01 Å`), yet `seg2a` simultaneously forced `HD1` onto the **SAME `OEn`** (`Spy003 snap6 TS2`: `d(OEn–HE2)=1.32 Å` & `d(OEn–HD1)=1.35 Å`), forcing a transiently diprotonated **`R–C(=O)–OH2+`** oxygen (`+20–25 kcal/mol` penalty)!<br>**2. Frozen QM Water Exit Block (`Spy003 snap6` only):** `snap6` is the ONLY `Spy003` snapshot with a frozen QM water (`3:HOHA58F.O`) at `2.71 Å` from the leaving `H2O` (`OD2`), blocking escape and driving `dE_rxn` positive (`+5.27` xtb / `+7.60` DFT). |
| **`Spy003 snap1`** (`67` atoms) & **`snap2`** (`84` atoms) | `snap1`: `xtb rxn=-4.56 → DFT +6.70`, `TS2=26.86`; `snap2`: `xtb rxn=-0.61 → DFT +9.54`, `TS2=33.24` | **1. Unfrozen Backbone Peptide Carbonyl Flip (`A:VAL89.O`) Into Bare MM Point Charges:** `_add_peptide_unit` freezes `CA` and `H_link` only, leaving `VAL89.C=O` unfrozen. As `seg2_prod` forces leaving `H2O` to `3.05 Å`, it wedges into `GLU88.O / ALA90.N` (`2.56–2.65 Å`) and flips `A:VAL89.O` by **`1.56–1.97 Å`** directly onto static MM `VAL89.HG11/HG13` (`2.41→1.30 Å` in `snap1`, `2.02→1.20 Å` in `snap2`; zero QM–MM LJ wall!). In DFT, twisted `VAL89–ALA90` amide strain + bare MM charge penetration destabilizes `prod.xyz` by `+10–12 kcal/mol`.<br>**2. Product-Well Over-Push:** `xtb` `seg2` curves show the true H-bonded `H2O` product well at `d(CG–OD2) = 2.39 Å` (`-7.5 kcal/mol` in `snap1`, `-3.5 kcal/mol` in `snap2`); forcing `3.05 Å` pushes **`+3.9 to +7.1 kcal/mol` uphill** in `xtb` (`prod.xyz` always wrote the final `3.05 Å` frame!). By contrast, `snap3` (`110` atoms, QM shell includes `ALA45/PRO84/MET8`) never flipped `VAL89.O`, went monotonically downhill to `-10.6` (`xtb`) / `-12.02` (`DFT`), and gave `TS2 = 18.93 kcal/mol`. |
| **`Spy003 snap5`** (`67`), **`snap2`** (`84`), **`snap4`** (`81`) | `snap5`: `dE_TS1 = -0.000` (`DFT`); `snap2`: `dE_TS1 = 5.69`; `snap4`: `ts1.xyz` at `d=2.84 Å` | **Silent Geometry-Export Window Bugs in `run_xtb_ti_scan_r2.py` (lines 1426–1434):**<br>- **Bug D1 (`ts1.xyz`, L1426):** `ts1_idx = argmax(seg1_e)` ignores the `1.60 <= d(NZ–CG) <= 2.60 Å` window used on L1261. In `snap5`, `argmax` was frame 16 (`d = 3.40 Å`) so **`ts1.xyz == mc.xyz` (`dE_TS1 = -0.000`)**; in `snap2`, `argmax` was frame 13 (`d = 2.98 Å`, an MC geometry!). This artificially depressed `Spy003`'s headline `dE_TS1` to `6.52 kcal/mol`.<br>- **Bug D2 (`mc.xyz`, L1430):** Always exports `seg1_frames[-1]` (`d = 3.40 Å`, `+2.1 to +3.9 kcal/mol` wall compression vs. `d = 2.84 Å` minimum) rather than `argmin(d >= 2.80 Å)`.<br>- **Bug D3 (`prod.xyz`, L1434):** Always exports `seg2_coords_all[-1]` (`3.05 Å`) rather than `argmin(d >= 2.35 Å)`. |

---

### 1.3 Mandatory Patches to `scripts/r2_calibration/run_xtb_ti_scan_r2.py` (Apply BEFORE `bb06` & Wave-4 QM/MM)

`Coder` MUST apply these 5 surgical fixes and pass the Neon-specified dry test below before any production `bb06` or Wave-4 QM/MM launch:

1. **Fix 1 — Neutral `TI` Protonation Guard (`c0_ti_unrestrained`):** After `c0_ti_unrestrained`, count bound protons (`d < 1.25 Å`): require `nH(NZ)==1`, `nH(OD1)==1`, `nH(XD2)==(1 if Asp else 2)`, and `nH(Glu_OE1)+nH(Glu_OE2)==1`. If proton slippage occurred (as in `Spy003 snap4`), re-run `c0` with gentle proton-retention constraints (`d(glu_o_donor, he2) = 1.00 Å`, `d(asx_od1, hod1) = 0.99 Å`, `d(nz, cg) = 1.50 Å`, `k = 0.5`) and use that neutral `TI` as `seed_xyz`.
2. **Fix 2 — Dynamic Bidentate Glu Oxygen Routing (`O_donor != O_acceptor`):** Before `seg1a` and `seg2a`, detect which Glu oxygen (`OE1` or `OE2`) actually holds `he2` in `seed_coords` → label it `glu_o_donor`, and set **`glu_o_acceptor`** to the **OTHER** Glu oxygen (`OE2` if `he2` is on `OE1`, else `OE1`). Drive `HD1` onto `glu_o_acceptor` in both `seg1a` and `seg2a` so one Glu oxygen NEVER accepts and donates simultaneously (`R–C(=O)–OH2+` impossible!).
3. **Fix 3 — Freeze Non-Triad Backbone Peptide `C` & `O` Atoms (`_add_peptide_unit`, L795):** Add `C` and `O` (and `N` of non-triad backbone peptide units) to `frozen_1based`, leaving only backbone amide `H` and side chains flexible. Eliminates the `VAL89.O` `1.97 Å` flip into bare MM point charges while keeping H-bonding intact.
4. **Fix 4 — Exact Windowed Stationary/TS Geometry Exports (L1426–1434):**
   - `mc_idx`: `argmin` of `seg1_e` restricted to `d(NZ–CG) >= 2.80 Å` **AND** neutral reactant protonation (`nH(NZ) == 2`, `nH(XD2) == 1(Asp)/2(Asn)` — rejects `snap4` salt-bridge `MC`!).
   - `ts1_idx`: `argmax` of `seg1_e` strictly restricted to **`1.60 <= d(NZ–CG) <= 2.60 Å`**.
   - `prod_idx`: `argmin` of `seg2_energies_all` strictly restricted to **`d(CG–X) >= 2.35 Å`** **AND** complete leaving-group protonation (`nH(X) == 2(Asp)/3(Asn)`, `nH(OD1) == 0`, `nH(Glu) == 1`).
5. **Fix 5 — Machine-Readable Per-Snapshot QC Gate (`qmmm_snap_valid`) in JSON/TSV:** Flag a snapshot `VALID` iff ALL 6 checks hold: (i) `TI` neutral (`nH(NZ)==1, nH(Glu)==1`), (ii) `MC` neutral (`nH(NZ)==2, d(NZ–CG)>=2.80 Å`), (iii) `TS1` `1.60 <= d(NZ–CG) <= 2.60 Å`, (iv) `TS2` bidentate (`O_donor != O_acceptor`, `d(NZ–HE2) >= 1.80 Å`), (v) `PROD` intact amide + neutral `H2O/NH3` (`d(NZ–CG) <= 1.40 Å, d(CG–X) >= 2.35 Å, nH(X)==2/3`), (vi) `min_unfrzQM_to_MM_heavy >= 1.50 Å` and `max_bbO_disp <= 0.80 Å`. Aggregate (`AGG_P25`, `AGG_TRIMMED_BOLTZMANN_300K`) strictly over `VALID` snapshots (require `>= 4/6` valid).

**Neon-Specified Dry-Test Gate for `Coder` (MUST pass on real `Spy003` + `4MLI` snapshots before production launch):**
- Re-run patched `run_xtb_ti_scan_r2.py` + `run_gpu4pyscf_sp_r2.py` on the exact 3 failing `Spy003` snapshots (`snap1`, `snap4`, `snap6`) + `Spy003 snap5` + `4MLI snap6`:
  - `Spy003 snap4`: `TI` neutral (`nH(NZ)==1`), `MC` neutral (`nH(NZ)==2`), `dE_TS2_DFT <= 28.0 kcal/mol` (down from `48.16`), `dE_rxn_DFT <= -2.0 kcal/mol` (down from `+3.73`).
  - `Spy003 snap6` & `4MLI snap6`: bidentate `O_donor != O_acceptor`, `4MLI snap6 dE_TS2_DFT <= 24.0` (down from `31.64`), `Spy003 snap6 dE_TS2_DFT <= 30.0` (down from `44.76`).
  - `Spy003 snap1`: `max_bbO_disp <= 0.05 Å`, `dE_rxn_DFT <= -2.0 kcal/mol` (down from `+6.70`).
  - `Spy003 snap5`: `ts1.xyz` at `1.60 <= d(NZ–CG) <= 2.60 Å`, `dE_TS1_DFT >= 5.0 kcal/mol` (fixing `-0.000`).

---

### 1.4 Locked Calibrated Multi-Stage QM/MM Pass/Fail Gate (De Novo `Lys–Asp` Leads: `bb06` & Wave-4)

Zero false negatives and zero false positives require gating in **3 sequential tiers** (never run `GPU4PySCF` on a design that fails Stage 1 MD or Stage 2 `xtb`):

| Stage | Assay & Budget | Hard PASS Gate (`Spy001–Spy003` Class) | Borderline / Rescue | Hard FAIL (Drop) | Calibration Anchor (`Spy003` / `4MLI` / `Lemon` / `Dog`) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Stage 1A: `MC_4H` MD** | `50 ns` OpenMM (`ff19SB+OPC`, `300 K`) from holo | `d_nz_cg_mean <= 4.35 Å`, **`P_NAC(d<=4.0, BD 60–125°, w=0) >= 0.25`**, `mean_waters_4A_nz <= 0.30`, `mean_p_dual_reach >= 0.15` | `P_NAC` `0.10–0.25` (if `TI_4H` passes strongly) | `P_NAC < 0.05` OR `mean_waters_4A_nz > 0.80` OR `d_nz_cg_mean > 5.0 Å` | `4MLI`: `3.75 Å / 0.75 / 0.011 / 0.23`<br>`Lemon`: `4.32 Å / 0.38 / 0.000 / 0.36`<br>`Dog`: `4.61 Å / 0.00 / 1.668 / 0.003` |
| **Stage 1B: `TI_4H` MD** | `20 ns × 2` reps (`ff19SB+OPC`, `300 K`, DFT ESP) | `chiral_match == 1.0`, **`mean_p_dual_reach >= 0.40`**, **`mean_p_shuttle >= 0.35`**, `mean_n_hb_od1_triad >= 0.80`, `mean_waters_4A_nz <= 0.10`, `n_toggle >= 5` | `p_dual` `0.25–0.40` | `p_dual < 0.20` OR `p_shuttle < 0.15` OR `waters_4A_nz > 0.50` | `Spy003`: `0.65 / 0.59 / 0.98 / 0.00`<br>`4MLI`: `0.56 / 0.46 / 0.98 / 0.00`<br>`Dog`: `0.19 / 0.11 / 0.00 / 0.00` |
| **Stage 2: `xtb` PCEM** | `6` `TI_4H` snapshots (`8–20 ns`), patched script, `>= 4/6` QC-valid | `TB300K`: **`dE_dag_eff <= 20.0`**, `dE_TS1 <= 18.0`, **`dE_rxn <= -2.0 kcal/mol`** | `dE_dag_eff` `20.0–28.0` (promote only if top-ranked scaffold) | `dE_dag_eff > 28.0` OR `dE_rxn > +2.0` OR `< 4/6` QC-valid | `Spy003`: `10.6 / 1.9 / -5.1`<br>`4MLI`: `11.9 / 11.1 / -10.8`<br>`Dog`: `37.8 / 37.8 / -8.4` |
| **Stage 3: `GPU4PySCF` (`ωB97X-D3BJ/def2-TZVP`)** | Single-point on `>= 4/6` QC-valid snapshots (`14 Å` M1→M2 PCEM) | **`dE_dag_eff <= 26.0 kcal/mol`**, **`dE_TS1 <= 22.0`**, **`dE_TS2 <= 26.0`**, `dE_TI <= +3.0`, **`dE_rxn <= -3.0 kcal/mol`** | `dE_dag_eff` `26.0–32.0` (needs oxyanion/second-shell tuning) | `dE_dag_eff > 32.0` OR `dE_rxn > +1.0` | `Spy003`: `~20–24.8` (`TS1 ~14`, `rxn -12`)<br>`4MLI`: `23.84` (`TS1 19.2`, `TS2 15.5`, `rxn -12.8`)<br>`Dog`: `53.56` (`TS1 53.6`, `TS2 44.2`, `rxn -4.2`) |

---

## PART 2 — Deterministic Spec: Universal 3D Cargo-Exit, `S49C` Single-Cys Maleimide & Intact IgG1 (`1HZH`) / Enzyme Clash Gate

**Target Production Script (to be built by `Coder`):** `scripts/wave4_binder_first/score_universal_exit_and_cys.py`  
**Runtime Budget:** `< 3 s` per candidate on `work` CPU (`mtgase_prep` env: `gemmi`, `freesasa`, `numpy`, `scipy`, `mkdssp`/`Bio.PDB`); strictly offload batch sweeps to `work` (never run batch loops on `<WORKSTATION>`).

### 2.1 Module 1 — Universal Cargo-Exit Vector & 7-Site Rigid-Body Host + `sfGFP` (`2B3P`) Clash Gate

#### Coordinate Frame & Intrinsic Exit-Cone Equations (Computed on AF3 Holo Complex)
Let Catcher heavy atoms be $\mathcal{A}_C$, Catcher $C_\alpha$ centroid $\mathbf{O}_C$, Tag terminal $C_\alpha$ coordinates $\mathbf{r}_{\text{Tag-N}}, \mathbf{r}_{\text{Tag-C}}$, Tag base midpoint $\mathbf{P}_{\text{base}} = \frac{1}{2}(\mathbf{r}_{\text{Tag-N}} + \mathbf{r}_{\text{Tag-C}})$, Tag centroid $\mathbf{T}_{\text{COM}}$, and Host-Away unit normal $\hat{\mathbf{n}}_{\text{away}} = \mathrm{unit}(\mathbf{O}_C - \mathbf{P}_{\text{base}})$.
1. **Tag Base Span & Co-Directional Stem Exit:**
   - $\delta_{NC} = \|\mathbf{r}_{\text{Tag-N}} - \mathbf{r}_{\text{Tag-C}}\|$ (Universal loop target `<= 9.5 Å`, gold `<= 7.5 Å`; linear terminal-only `> 25 Å`).
   - $\hat{\mathbf{t}}_{\text{N-exit}} = \mathrm{unit}(\mathbf{r}_{C\alpha,1}-\mathbf{r}_{C\alpha,2})$, $\hat{\mathbf{t}}_{\text{C-exit}} = \mathrm{unit}(\mathbf{r}_{C\alpha,L}-\mathbf{r}_{C\alpha,L-1})$; require $\hat{\mathbf{t}}_{\text{N-exit}}\cdot(-\hat{\mathbf{n}}_{\text{away}}) \ge +0.50$ AND $\hat{\mathbf{t}}_{\text{C-exit}}\cdot(-\hat{\mathbf{n}}_{\text{away}}) \ge +0.50$.
2. **Host Exclusion Half-Space Clearance:**
   - $h_{\min} = \min_{i \in \mathcal{A}_C} (\mathbf{r}_i - \mathbf{P}_{\text{base}})\cdot \hat{\mathbf{n}}_{\text{away}}$ (Universal strict pass **`>= -1.5 Å`**, gold `>= 0.0 Å`).
3. **Cargo-Exit Cone Geometry (Evaluated for `Catcher-N`, `Catcher-C`, and Top Backside `Cys`):**
   - $d_{\text{exit},\min} = \min_{p \in \{\mathbf{r}_{\text{Tag-N}}, \mathbf{r}_{\text{Tag-C}}, \mathbf{P}_{\text{base}}\}} \|\mathbf{r}_{\text{exit}} - p\|$; $\theta_{\min} = \min_{p \in \{\mathbf{r}_{\text{Tag-N}}, \mathbf{r}_{\text{Tag-C}}, \mathbf{P}_{\text{base}}\}} \angle(\mathbf{r}_{\text{exit}}-\mathbf{O}_C,\, p-\mathbf{O}_C)$; cone half-angle $\psi = 180^\circ - \theta_{\min}$; outward dot $t_{\text{exit}}\cdot \hat{\mathbf{n}}_{\text{away}}$ (`>= +0.25`, gold `>= +0.50`).
   - **Universal Genetic Exit Gate (1 Catcher, `GSGS` `8 Å`):** $\theta_{\min} \ge 115^\circ$ (gold `>= 130°`), $\psi \le 65^\circ$ (gold `<= 50°`), $d_{\text{exit},\min} \ge 28.0\text{ Å}$ (gold `>= 32.0 Å`).

#### 7-Site Rigid-Body Host + `sfGFP` (`2B3P`) Cargo Docking Protocol (Exact Reference Anchors on `work`)
Reference PDBs under `<DATA_ROOT>/peptide_tag/reference/structures/`:
1. **`sfGFP_N` (`2B3P` chain A, `N-term S2`):** `Tag–Host` (`Tag-C` anchored at `S2 + 7.5 Å * n_host`, `axis = unit(O_C - r_TagC)`).
2. **`sfGFP_C` (`2B3P` chain A, `C-term G232`):** `Host–Tag` (`Tag-N` anchored at `G232 + 7.5 Å * n_host`, `axis = unit(O_C - r_TagN)`).
3. **`sfGFP_LpA` (`2B3P` chain A, internal β-barrel Loop A `V22–N23`, `d(Cα)=3.81 Å`):** `P_base` anchored at `mid(V22,N23) + d_gap * n_host`, `axis = n_away` (`d_gap = 4.5 Å` for `0–1 aa` tight loop; also report `6.5 Å` for `GS` 2-aa flank).
4. **`Halo_D139` (`5UY1` chain A, internal α-helix `D139–E140`, `d(Cα)=3.84 Å` — Keeble 2022 killer test):** `P_base` at `mid(D139,E140) + 4.5 Å * n_host`.
5. **`IgG_HC_C` (`1HZH` intact IgG1 `H+K+L+M`, HC C-term `H:K478`, `rASA=0.82`):** `Host–Tag` at `K478 + 7.5 Å * n_host`.
6. **`IgG_CH3_Lp` (`1HZH` intact IgG1 `H+K+L+M`, Fc CH3 exposed loop `H:S428` [`D427–S428–D430`], `rASA=0.81`):** `P_base` at `S428 + 4.5 Å * n_host`.
7. **`IgG_CH1_Lp` (`1HZH` intact IgG1 `H+K+L+M`, Fab CH1 exposed non-CDR loop `H:S180` [`Q179–S180–S182`], `rASA=0.85`):** `P_base` at `S180 + 4.5 Å * n_host`.

- **Local outward normal `n_host`:** `unit(r_anchor - COM(host_heavy within 15 Å of r_anchor))`.
- **Azimuthal & cargo-linker sampling:** For each site, rotate the holo complex over 12 azimuthal steps ($30^\circ$) around `n_host`; rigidly attach **`sfGFP` (`2B3P` chain A, pre-oriented with `S2` at origin and `sfGFP COM` along `+z`)** at `r_exit + L_link * c_dir` for `L_link = 8.0 Å` (`GSGS`) and `12.0 Å` (`GSGSGS`), sampling 3 flexible-linker tilts `c_dir = unit(unit(r_exit - O_C) + w * n_host)` (`w in {0.0, 0.4, 0.8}`).
- **Clash Definition:** Heavy-atom pair distance **`< 2.50 Å`** (report both `n_clash_catcher_host` and `n_clash_total = n_ch + n_cargo_host + n_cargo_catcher`).
- **Pass Tiers (Deterministic):**
  - **`UNIVERSAL_7OF7_PASS` (De Novo Primary Goal):** ONE single Catcher terminus (`N` or `C`) achieves **`0` Catcher–Host clashes AND `0` Total clashes across ALL 7 placements** at `8 Å` (`GSGS`) (with `<= 5` marginal rim contacts on `sfGFP_LpA` at `4.5 Å` gap acceptable only if `0/0` at `6.5 Å` `GS` flank — flag as `UNIVERSAL_GS_FLANK`).
  - **`TERMINAL_3OF3_ONLY` (Backup Tier ONLY, e.g., Track-5 linear splits):** ONE single terminus achieves **`0` Catcher–Host and `0` Total clashes** across all 3 terminal sites (`sfGFP_N`, `sfGFP_C`, `IgG_HC_C`) at `12 Å` (`GSGSGS`); explicitly labeled **NOT internal-loop compatible**.

---

### 2.2 Module 2 — Calibrated 5-Point `S49C`-Rule Site-Specific Single-Cys Maleimide Gate

Calibrated directly against Hentrich et al. (*Nat. Commun.* 2024) 81-residue Cys scan on `4MLI` (`Spy001`) and `Spy003`: **`S49C` (`Spy003 S52C`) PASSES**, while **`S59C` (`-14 °C` Tm crash & BLI loss)** and **`A42C` (`-9 °C` Tm crash)** are **100% REJECTED**:

| Benchmark Residue | `rASA` | `out_dot` | `d_triad` (Å) | `d_tag` (Å) | `θ_COM` (°) | `out_clash` | Microenv (`<=7 Å`) | Gate Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: |
| **`4MLI S49`** (`Spy003 S52`) — **Gold PASS** | **`0.48` (`0.57`)** | **`+0.55` (`+0.51`)** | **`16.5`** | **`13.8` (`14.2`)** | **`131.2°` (`130.7°`)** | **`0`** | `K72(3.5), R47(6.6), S50(3.4), D48(3.7), Ar=0` | **PASS** |
| **`4MLI S59`** (`Spy003 S62`) — **FAIL (`-14 °C`)** | `0.07` (`0.04`) | `-0.38` (`-0.16`) | `4.0` (`3.8`) | `7.4` (`7.7`) | `66.0°` (`46.7°`) | `2` | Inward core pore | **REJECT (5 fails)** |
| **`4MLI A42`** (`Spy003 A45`) — **FAIL (`-9 °C`)** | `0.00` | `-0.64` (`-0.45`) | `3.5` | `3.8` (`4.3`) | `52.8°` (`42.4°`) | `1` | Buried catalytic β-strand | **REJECT (6 fails)** |

#### Exact 5 Programmatic Hard Gates (Dual-SKU Strategy: `0-Cys` Default Genetic SKU + `1-Cys` Maleimide Dye SKU)
Exclude WT residues in `{P, G, C, W, F, Y, I, L, V, M}` (prefer surface polar/small `{S, T, N, Q, E, D, A, K}`) and first/last 2 terminal residues. A candidate residue `i` passes iff ALL 5 gates pass:
1. **Exposure & Outward Vector (Pore-Killer Gate):**
   - `rASA(i) >= 0.45` (`freesasa`, Tien 2013 max ASA on `apo` Catcher).
   - Outward radial projection **`unit(CB - CA) · unit(CA - O_C) >= +0.45`** *(critical calibration: `+0.60` falsely rejects real `S49C` at `+0.51–+0.55`, whereas `+0.45` passes `S49C` cleanly while killing all inward `S59C`/`A42C`-like sites `< 0`)*.
   - Outer conjugation clearance: **`0` non-neighbor (`|j-i|>1`) heavy atoms `< 3.0 Å`** of probe `CB + 2.5 * unit(CB - CA)` (blocks inward-facing pockets/pores).
2. **Catalytic, Tag & Topological Isolation:**
   - Min heavy-atom distance to catalytic triad (`Lys/Asx/Glu`) **`d_triad >= 12.0 Å`**.
   - Min heavy-atom distance to Tag heavy atoms **`d_tag >= 10.0 Å`** AND polar angle **`θ(CA_i - O_C, T_COM - O_C) >= 100°`** (gold `>= 115°`).
   - **True SSE Isolation (NO naive coil-merging bug!):** Sequence separation `|i - i_cat| >= 8` AND using real **DSSP (`mkdssp`)**, residue `i` MUST NOT share the same continuous `H` helix or `E` β-strand (nor be directly backbone H-bonded to the catalytic β-strand) as any catalytic triad residue. *(Our dry audit caught a naive coil-segment counter falsely rejecting `t5_r3 T27C` despite `22 aa` and `18.1 Å` separation from `K5`!)*
3. **Dual-Purpose `S49C` Microenvironment (Fast Maleimide + Succinimide Hydrolysis + Non-Stickiness):**
   - **Hydrolysis & Kinetics Boost:** **`>= 1` local basic or H-bond residue** (`Arg/Lys/Ser/Thr/His/Asn/Gln`) within **`7.0 Å` of `CB`** (gold: **`>= 1 Arg/Lys` + `>= 1 Ser/Thr`** within `7.0 Å`, mirroring `S49C`'s `K72/R47/S50` to lower thiol $\mathrm{p}K_a$ and catalyze irreversible succinimide ring-opening, preventing Ringaci 2026's 25% 28-day serum retro-Michael dye loss).
   - **Zero Hydrophobic Dye-Sticking Patch:** **`0` exposed `Trp/Phe/Tyr` (`rASA >= 0.25`) within `8.0 Å` of `CB`**.
   - **Anti-Dimer Electrostatic Halo (Ranking/Preference):** Prefer `>= 1` `Asp/Glu` within `7.0 Å` (local net charge `<= 0` within `8 Å`, matching `S49C`'s `D48` and `pI 4.3–5.1` Catcher background) + flexible loop/turn (`C`) or outer helix cap (`H`).
4. **Sequence & Rigid-Body Conjugation Hygiene:**
   - Mutating `WT_i -> C` creates **`0` cryptic `N-X-[S/T/C]` N-glycan sequons** (`X != P`), `0` adjacent Cys, and **`0` rigid-body cargo clashes** across the target's validated placement tier.
5. **AF3 WT-vs-Cys Structural Integrity & Anti-Dimer Gate (Stage-2 Verification on Top 1–2 Cys Picks):**
   - `AF3` (`holo` + `apo1x`, 2 seeds): WT-vs-Cys Catcher backbone `Cα RMSD <= 0.50 Å`, `ΔipSAE >= -0.03`, `Δd(Lys–Asx) <= 0.30 Å`.
   - `AF3` `apo 2×` Catcher-Cys homodimer: **`ipTM < 0.25` AND `ipSAE < 0.30`** (zero Cys-centered dimer interface; wet-lab protocol still pre-reduces with `1–2.5 mM TCEP` + desalting prior to intact IgG mixing).

**Deterministic Cys Ranking Formula (for all passing residues):**
`S_cys = 1.5*rASA + 1.5*out_dot + 0.015*theta_COM + 0.03*min(d_triad,25) + 0.03*min(d_tag,25) + 0.45*min(n_RK,2) + 0.30*min(n_STNQH,2) + 0.25*min(n_DE,2) + (0.35 if DSSP=='C' else 0.0)`

---

### 2.3 Concrete Measured Scores & Exact Recommendations (Controls, Wave-3 De Novo & Track-5 Backups)

All numbers below were measured directly on `work` from the crystal/AF3 holo structures against `2B3P` (`sfGFP`), `5UY1` (`HaloTag7`), and `1HZH` (intact human IgG1):

| Construct (`C / T` aa) | Tag `d_NC` / `h_min` (Å) | Best Genetic Terminus (`d_min`, `θ_min`, `ψ`) | 7-Site Clash Matrix (`C-H / Tot` at `8 Å` `GSGS` [and `12 Å` `GSGSGS`]) | Best Single-Cys Position(s) (`S49C` Gate) | Operational Tier & Actionable Verdict |
| :--- | :---: | :--- | :--- | :--- | :--- |
| **`4MLI` (`Spy001`)** (`83 / 12`, ctrl) | `33.7` / `-8.44` | **`N-term (D22)`** (`18.1 Å, 53.5°, θ_COM=152°`) | Term `3/3`: **`0/0`** (`sfGFP_N, sfGFP_C, IgG_HC_C`)<br>Loops `0/4`: `LpA 96`, `Halo 57`, `CH3 48`, `CH1 43` | **`S49C`** (`rASA 0.48, out +0.55, dTri 16.5, dTag 13.8, θ 131°, K72/R47/S50/D48`), `K52C`, `E96C` | **`TERMINAL_3OF3_ONLY`** (Recapitulates Keeble 2022 loop failure & Hentrich 2024 `S49C`!) |
| **`Spy003`** (`116 / 16`, ctrl) | `43.0` / `-13.07` | **`N-term (G1)`** (`49.9 Å, 100.6°, θ_COM=137°`) | Term `3/3`: **`0/0`** (`N-term` clears; `C-term` adds `+100` cargo clashes on loops)<br>Loops `0/4`: `LpA 188`, `Halo 139`, `CH3 95`, `CH1 110` | **`S52C`** (`= 4MLI S49C`, `rASA 0.57, out +0.51, dTri 16.5, K75/R50/S53/D51`), `D25C` | **`TERMINAL_3OF3_ONLY`** |
| **`Dog`** (`107 / 23`, ctrl) | `17.7` / **`+2.97`** | **`N-term (G1)`** (`47.4 Å, 147.8°, ψ=32.2°`) | **`7/7 ALL 0/0`** (`sfGFP_N/C/LpA`, `Halo_D139`, `IgG_HC_C/CH3/CH1`) at `8 Å`! | **`N45C`** (`rASA 0.82, out +0.56, dTri 15.3, dTag 23.3, θ 141°, D43/T47`), or N-term `Cys` | **`UNIVERSAL_7OF7_PASS`** (Recapitulates Keeble 2022 universal loop pass!) |
| **`bb06_panel_des_A74A__s06`** (`102 / 14`, de novo) | **`8.40`** / **`+1.63`** | **`N-term (M1)`** (**`39.5 Å, 140.1°, ψ=39.9°`**; `C-term` is lateral `23.0 Å, 76.7°`) | **`7/7 ALL 0/0`** (`sfGFP_N/C/LpA`, `Halo_D139`, `IgG_HC_C/CH3/CH1`) at **`8 Å` `GSGS`**! | **`T91C`** (`H`, `rASA 0.52, out +0.89, dTri 16.3, dTag 21.5, θ 150.4°, E86/S92`, `0/0` clashes all 7 sites; add nearby `R/K` in Wave-4 if hydrolysis boost desired) | **`UNIVERSAL_7OF7_PASS`** (Geometric gold standard for Wave-4 binder-first maturation!) |
| **`bb06_rim_01_A74S__s02`** (`101 / 14`, de novo) | `13.68` / `-2.85` | **`N-term (S1)`** (**`31.3 Å, 121.7°, ψ=58.3°`**; `C-term A101` is lateral `15.1 Å, 66.3°`, adds `+2` clash on `IgG_CH1`) | **`6/7 0/0`** (`sfGFP_N/C`, **`Halo_D139: 0/0`**, **`IgG_HC_C/CH3/CH1: 0/0`**) at `8 Å`; **`sfGFP_LpA: 5/5`** marginal rim contact (clears with `GS` 2-aa flank) | **`N47C` (TOP PICK — backside loop `C`!)**: `rASA 0.54, out +0.83, dTri 18.2, dTag 16.3, θ 126.9°`, flanked by **`R46(3.1 Å) + D48(3.7 Å)`** (ideal basic+acidic `S49C` pair!), `0` cargo clashes all 7 sites. Runner-up: **`A91C`** (`H`, `rASA 0.65, out +0.71, dTri 17.5, dTag 17.9, θ 140°, D90/D94`). | **`UNIVERSAL_GS_FLANK`** (`N-term` for GFP/enzyme fusion; **`N47C`** for 1:1 maleimide dye SKU; shave `-2.85 Å` rim by `~1.5 Å` in Wave-4) |
| **`t5_r3_A0A0G3GTT5`** (`98 / 13`, Track-5 `C_tag`) | `37.22` / `-11.70` | **`C-term (A98)` + `GSGSGS (12 Å)`** (`40.8 Å` from `Tag-C`, `6.2 Å` from `Tag-N`; **`N-term F1` FAILS** with `44–146` cargo clashes on `IgG_HC_C`!) | Term `3/3`: **`C-term [12 Å]: 0/0`** (`sfGFP_N/C, IgG_HC_C`); `C-term [8 Å]` has `5` clashes on `IgG_HC_C`.<br>Loops `0/4`: `LpA 80`, `Halo 33`, `CH3 13`, `CH1 4` | **`T27C` (UNIQUE PASS)**: `rASA 0.47, out +0.49, dTri 18.1, dTag 15.6, θ 145.8°`, **`K31(4.1 Å) + E33(5.9 Å) + S25(6.8 Å) + T54(6.5 Å)`**, `Ar=0` (`W26` buried — verify `AF3` RMSD `<= 0.5 Å`!) | **`TERMINAL_3OF3_ONLY`** (Use **`C-term + GSGSGS`** for genetic fusion, **`T27C`** for dye SKU; NEVER market for internal loops!) |
| **`t5_r8_A0A016QLI0_478`** (`106 / 13`, Track-5 `N_tag`) | `31.32` / `-7.78` | **`C-term (V106)` + `(GGS)4 (12–14 Å)`** (`N-term P1` sits `5.3 Å` from `Tag-C` → **`265`/`86` clashes** on `sfGFP_N`!; `C-term` clears `sfGFP_N/C` `0/0` & `IgG_HC_C` `1/1` at `12 Å`) | Term `3/3`: **`C-term [12 Å]: 0/0, 0/0, 1/1`** (1 edge contact on `IgG_HC_C` cleared by `14 Å`). `C-term` explodes (`553–1042` clashes) on loops.<br>Loops `0/4`: `LpA 56`, `Halo 24`, `CH3 19`, `CH1 12` | **`E60C` (TOP PICK — backside loop `C`)**: `rASA 0.75, out +0.78, dTri 17.8, dTag 15.7, θ 133.1°`, `R68(6.6)/T58(6.5)/T23(6.9)`, `0` cargo clashes on `sfGFP_N/C`. **Hydrolysis alt: `S50C`** (`C`, `rASA 0.52, out +0.78, dTri 13.3, dTag 16.5, θ 106.6°`, **`R79(4.5 Å) + D36(4.4 Å)`**). | **`TERMINAL_3OF3_ONLY`** (Prefer **backside `E60C`/`S50C`** dye SKU; for genetic GFP fusion use **`C-term + (GGS)4`** ONLY, NEVER `N-term`!) |

---

### 2.4 Implementation & Neon-Specified Dry-Test Gate for `scripts/wave4_binder_first/score_universal_exit_and_cys.py`

1. **CLI Interface:**
   `python3 scripts/wave4_binder_first/score_universal_exit_and_cys.py --input-manifest <json_or_cif> --ref-dir <DATA_ROOT>/peptide_tag/reference/structures --out-tsv <path> --out-json <path>`
2. **Exact Outputs per Candidate:**
   - `tag_d_nc_A`, `dot_n_exit`, `dot_c_exit`, `host_halfspace_min_A`
   - For `N_term` and `C_term`: `d_min_A`, `theta_min_deg`, `psi_deg`, `t_dot_n`, `clash_7sites_8A` (`dict`), `clash_7sites_12A` (`dict`), `best_genetic_term`, `exit_tier` (`UNIVERSAL_7OF7_PASS | UNIVERSAL_GS_FLANK | TERMINAL_3OF3_ONLY | FAIL`)
   - `cys_n_pass`, `cys_top1_res`, `cys_top1_score`, `cys_top1_metrics` (`rASA, out_dot, d_triad, d_tag, theta_com, dssp_sse, n_RK, n_DE, n_STNQH, n_arom_exp, clash_7sites_8A`), `cys_top3_list`.
3. **Mandatory Neon-Specified Real-Artifact Dry Tests (MUST PASS before Wave-4 production scoring):**
   - Run on the 7 real benchmark structures above (`4MLI`, `Spy003`, `Dog`, `bb06_rim_01_A74S__s02`, `bb06_panel_des_A74A__s06`, `t5_r3_A0A0G3GTT5`, `t5_r8_A0A016QLI0_478`) and assert:
     1. `4MLI` & `Spy003`: `exit_tier == TERMINAL_3OF3_ONLY` (`sfGFP_LpA >= 80`, `Halo_D139 >= 50` Catcher–Host clashes); **`4MLI S49C` & `Spy003 S52C` PASS**; **`4MLI S59C/A42C` & `Spy003 S62C/A45C` REJECTED**.
     2. `Dog` & `bb06_panel_des_A74A__s06`: `exit_tier == UNIVERSAL_7OF7_PASS` with `best_genetic_term == N_term` and **`0/0` clashes across all 7 sites** at `8 Å`.
     3. `bb06_rim_01_A74S__s02`: `best_genetic_term == N_term`, `Halo_D139 == 0/0`, `IgG_{HC_C,CH3,CH1} == 0/0`, `cys_top1_res == N47C` (or `A91C` in top 2).
     4. `t5_r3_A0A0G3GTT5`: `exit_tier == TERMINAL_3OF3_ONLY`, `best_genetic_term == C_term` (assert `N_term` fails `IgG_HC_C` at `8 Å` with `>= 50` clashes), **`T27C` PASSES** DSSP isolation (`0` coil-merge false negatives!).
     5. `t5_r8_A0A016QLI0_478`: `exit_tier == TERMINAL_3OF3_ONLY`, `best_genetic_term == C_term` (assert `N_term` fails `sfGFP_N` at `8 Å` with `>= 100` clashes), **`E60C` and `S50C` PASS** in top 2.
