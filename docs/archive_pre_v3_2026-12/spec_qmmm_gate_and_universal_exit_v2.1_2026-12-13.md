# Quantitative Spec v2.1 (LOCKED): `GPU4PySCF` QM/MM Gate & Universal 3D Cargo-Exit / `S49C` Single-Cys Gate (`peptide_tag`)

**Date:** 2026-12-13  
**Version:** `v2.1` (Standalone, self-contained specification resolving all 5 surgical blocking patches from Round 7E Convergence Audit `docs/audit_round7e_qmmm_exit_convergence_2026-12-13.txt` on top of `v2.0`)  
**Author:** `Scientist` (`gemini-4-neon-high`, swarm worker `sci-qmmm-exit-r3`)  
**Scope:**
1. **Part 1 (QM/MM):** Forensic audit of the `Lys–Asp (4H)` (`Spy003`, `4MLI/Spy001`, `Lemon`) vs. uncalibrated `Lys–Asn (5H)` (`Dog`) QM/MM ladder, mandatory surgical patches to `scripts/r2_calibration/run_xtb_ti_scan_r2.py` (compatible with `xtb 6.5.1` global `force constant=` parser), Neon-specified dry-test gate, and locked `Lys–Asp (4H)` 3-tier QM/MM pass/fail criteria.
2. **Part 2 (Universal Exit & Single-Cys):** Deterministic, self-contained specification for `scripts/wave4_binder_first/score_universal_exit_and_cys.py` (explicit `(lys, asx, acid_base)` triad manifest supporting `GLU` or `ASP`, unrounded `ranking_scores.csv` catalytic-pose selection, intrinsic hairpin stem gate, chemically valid N-to-C `2B3P` cargo docking against full `Catcher+Tag` holo atoms with WLC standoffs `7.0 / 9.5 / 12.0 / 14.0 Å` & `f_open >= 3/12`, `1HZH` Fc N297 glycans + CDR/FcRn/Protein A functional exclusion masks, and sidechain-headgroup `S49C` Single-Cys Gate with explicit `apo`/`holo` split, electrostatic thiol-pKa guard, and `>= 3/12` open-azimuth `6.0 Å` dye-sphere clearance), verified directly on all 7 real benchmark structures.

**Primary Evidence Independently Verified On Disk & `work`:**
- Local scripts & data: `scripts/r2_calibration/run_xtb_ti_scan_r2.py` (1548 lines), `scripts/r2_calibration/run_gpu4pyscf_sp_r2.py` (259 lines), `results/controls_r2/{gpu4pyscf,xtb}_ti_{spy003_4h,4mli_4h,dog_5h}_summary.tsv`, `results/controls_r2/md_completed_summary.tsv`, `results/controls_r2/round4c_calibrations.json`, `results/wave3_v32/summary_wave3_stage{1,2}_af3.tsv`, `results/track5_natural_backup/summary_track5_af3.tsv`, `docs/audit_round7d_qmmm_exit_carbon_2026-12-13.txt`, `docs/audit_round7e_qmmm_exit_convergence_2026-12-13.txt`.
- Remote `work` QM/MM snapshots & binary: `/opt/soft/schrodinger2024/run xtb` (`v6.5.1`), all 18 snapshots `<DATA_ROOT>/peptide_tag/r2_xtb/ti_{spy003_4h,4mli_4h,dog_5h}_rep1/snap{1..6}/{mm_pcem.json,cluster_init.xyz,key_geoms/*.xyz,xtb_scan_*_summary.json}`.
- Remote `work` reference & AF3 structures: `reference/structures/{4MLI,2B3P,5UY1,1HZH}.pdb`, `r2_af3/preds/af3_{holo,apo}_{spy003,dog}/`, `wave3_v32/af3_stage1/preds/bb06_{panel_des_A74A__s06,rim_01_A74S__s02}__{holo,apo1x}/`, `r2_track5_af3/preds/{t5_r3_A0A0G3GTT5,t5_r8_A0A016QLI0_478}_{holo,apo}/`.

---

## PART 1 — `GPU4PySCF` QM/MM Calibration Audit, Surgical Script Patches & Locked `Lys–Asp (4H)` Gate

### 1.1 Chemistry Separation: Calibrated `Lys–Asp (4H)` vs. Uncalibrated `Lys–Asn (5H)` (`Dog`)

**HARD RULE:** **`Lys–Asp (4H)` and `Lys–Asn (5H)` MUST NOT be pooled into a single calibration ladder.** The locked Stage 2/3 QM/MM gate in Section 1.4 applies **strictly to `Lys–Asp (4H)` designs** (`bb06` and Wave-4) until `TI_ASN_5H` is patched and re-calibrated on `Dog`/`Snoop`.

- **Why `Dog 53.56 kcal/mol` (`xtb 37.83 kcal/mol`) is NOT physical chemistry:** Experimentally `DogTag/DogCatcher` reacts at $k_2 \approx 760\text{ M}^{-1}\text{s}^{-1}$ ($\Delta G^\ddagger_{\text{eff}} \approx 13.5\text{–}19\text{ kcal/mol}$ at $300\text{ K}$); a real `53.6 kcal/mol` barrier would have $t_{1/2} \sim 10^{18}$ years.
- **Proven Atomic Root Cause Across All 6 `Dog` Snapshots (`ti_dog_5h_rep1/snap1..6`):**
  1. **Outward `anti (E)` Carboxylic Acid (`Glu830-HE2`) Conformer in `6/6` Seeds:** Direct measurement on `ti.xyz` proves that in all 11 neutral `Spy003`/`4MLI` `4H` seeds, `Glu-HE2` sits in the **`syn (Z)`** triad-facing conformer (`d(O_other, HE2) = 2.26–2.45 Å`, `min(d(NZ,HE2), d(OD2,HE2)) = 1.55–1.79 Å`). By contrast, in **`6/6` `Dog` `5H` seeds**, `run_xtb_ti_scan_r2.py` (L329–332) blindly inherited `Glu830-HE2` in the outward **`anti (E)`** conformer (`d(O_other, HE2) = 3.05–3.06 Å`, `d(NZ, HE2) = 4.60–5.05 Å`, `d(ND2, HE2) = 3.67–3.93 Å`). Concerted 8-step scanning (`k=0.5`) ripped `HE2` linearly across `4.6 Å` through its own oxygen without rotating `C–O–H`, spiking by `+41.6–61.5 kcal/mol` before snapping discontinuously (`max_step_jump_kcal = 31.97–44.60 kcal/mol` in `6/6` snaps, violating L1504's `<= 15.0 kcal/mol` assertion in every single `Dog` snapshot).
  2. **`OEn` Double-Duty Diprotonation in `4/6` Snaps (`snap3–6`):** `HE2` started on `OEn` (`0.99–1.01 Å`) while `seg1a`/`seg2a` simultaneously drove `HD1` onto `OEn` (`4.00–4.37 Å` away).
  3. **Leaving-Group Bare-MM Coulomb Collapses:** Pushing `NH3` to `3.10 Å` drove unfrozen QM `B:ASN854.ND2` to **`0.74 Å`** from bare MM `A:PRO807.HD3` (`q=+0.039`, `snap3`), and drove `A:GLU830.OE1` to **`0.97 Å`** + `QM H` to **`1.07 Å`** from negative MM (`snap4`).

#### Measured Calibration Summary (`MD` on Locked Equilibrated Windows + Raw `xtb`/`GPU4PySCF`)

| Control (`k2` exp.) | Chemistry | `MC` MD (`equil_20_50ns`, `P_NAC` `>10ns`) `d_NZ_CG` / `P_NAC` / `w_4A` / `p_dual` | `TI` MD (`equil_8_20ns`) `p_dual` / `p_shuttle` / `hb_OD1` / `w_4A` | `xtb` PCEM (`TB300K`) `TS1` / `TS2` / `eff` / `rxn` (max jump) | `GPU4PySCF` raw (`TB300K`) `TS1` / `TI` / `TS2` / `eff` / `rxn` | Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`Spy003`** (`5.4e5 M⁻¹s⁻¹`) | `Lys–Asp (4H)` | *N/A* (Boltz-2 `t0` shifted, `20.27 Å`) | **`0.643` / `0.569` / `0.983` / `0.000`** | `1.93 / 9.34 / 10.63 / -5.08` (`6.39–15.24`) | `6.52 / -3.65 / 24.11 / 24.82 / -0.49` *(clean `snap3`: `24.00 / +2.62 / 18.93 / 24.00 / -12.02`)* | **Active `4H` anchor** (re-run 6/6 patched snaps before final Stage 3 lock) |
| **`Spy001 / 4MLI`** (`1.4e3 M⁻¹s⁻¹`) | `Lys–Asp (4H)` | **`3.65 Å` / `0.779` / `0.018` / `0.0732`** | **`0.573` / `0.456` / `0.971` / `0.000`** *(rep2: `0.569 / 0.481 / 0.992`)* | `11.06 / 6.06 / 11.89 / -10.78` (`8.61–15.70`) | `19.17 / -2.47 / 15.46 / 23.84 / -12.81` *(4/6 snaps `TS1 = 23.57–30.99`)* | **Active `4H` anchor** (re-run 6/6 patched snaps) |
| **`Lemon`** (`~1e3 M⁻¹s⁻¹`) | `Lys–Asp (4H)` | **`4.20 Å` / `0.386` / `0.000` / `0.2895`** | *Not yet run* | *Not yet run* | *Not yet run* | **Active `4H` `MC` anchor** |
| **`Spy001/SdyTag`** | `Lys–Asp (4H)` | **`3.77 Å` / *N/A* / `0.000` / `0.3195`** | *Not yet run* | *Not yet run* | *Not yet run* | **Active `4H` `MC` anchor** |
| **`Dog`** (`760 M⁻¹s⁻¹`) | `Lys–Asn (5H)` | `4.75 Å` / `0.000` / `1.919` / `0.000` *(5H)* | `0.195` / `0.112` / `0.000` / `0.000` *(rep2: `0.154 / 0.062`)* | `37.83 / 29.25 / 37.83 / -8.38` (**`31.97–44.60` CORRUPT**) | `53.56 / +0.53 / 44.20 / 53.56 / -4.17` (**SCAN ARTIFACT**) | **EXCLUDED from `4H` gate**; mandatory dry-test control for `syn-COOH` `5H` fix |

---

### 1.2 Complete 18-Snapshot Atomic Forensic Table (Verifying Dual MM Clash Gate on `key_geoms` & All Artifacts)

Direct recomputation across all 18 snapshots × 5 exported key geometries (`mc, ts1, ti, ts2, prod`) on `work` verifies `q_total == 0`, `included_charged_env == []` everywhere, and establishes exact thresholds for every artifact:

| System / Snap | `min(uHv, ANY_MM)` (Å) [5 `key_geoms`] | `min(uH, MM[q<-0.1])` (Å) [5 `key_geoms`] | `TI` `d(OEn/OEf, HE2)` (Å) | `TI` `d(NZ/X, HE2)` (Å) | `TI` `d(OEn/OEf, OD1)` (Å) | `max_jump` (kcal) | Proven Failure Mode(s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Spy003 snap1` | **`1.30` (FAIL)** `[prod, VAL89.O, +0.079]` | `1.74` | `2.43 / 1.05` (`syn`) | `1.61 / 2.38` | `2.71 / 3.59` | `6.39` | `VAL89.O` `1.65 Å` flip into MM `VAL89.HG`; `prod` `3.05 Å` over-push |
| `Spy003 snap2` | **`1.20` (FAIL)** `[prod, VAL89.O, +0.079]` | `2.22` | `2.42 / 1.04` (`syn`) | `1.72 / 2.32` | `2.80 / 3.65` | `7.08` | `VAL89.O` `1.97 Å` flip into MM `VAL89.HG`; `ts1.xyz` bug (`d=2.98 Å`); `prod` over-push |
| `Spy003 snap3` | `1.54` `[prod, GLU88.O, -0.001]` | `2.01` | `2.32 / 1.01` (`syn`) | `3.11 / 1.68` | `3.21 / 3.39` | `15.22` | Clean chemistry (`TS2=18.93, rxn=-12.02`), but `GLU88.O` still flipped `1.67 Å` (benign only because `q_MM=-0.001`) |
| `Spy003 snap4` | `1.82` | `1.77` | **`2.88 / 1.55` (SLIP)** | **`1.11` (on NZ!)** | `2.72 / 3.32` | `15.24` | `c0` zwitterionic `TI` proton slip (`HE2->NZ`) -> 4-center `TS2=48.16`; salt-bridge `MC` (`rxn=+3.73`); `ts1.xyz` bug (`2.84 Å`) |
| `Spy003 snap5` | `1.46` `[prod, VAL89.O, +0.079]` | `2.00` | `2.38 / 1.02` (`syn`) | `1.79 / 2.47` | `2.86 / 3.74` | `8.82` | `VAL89.O` `1.39 Å` flip; `ts1.xyz == mc.xyz` bug (`d=3.40 Å`, `dE_TS1=-0.000`) |
| `Spy003 snap6` | `1.99` | `1.90` | **`1.07 / 2.45` (OEn!)** | `1.62 / 2.71` | `3.63 / 2.95` | `14.67` | `OEn` double-duty (`R-C(=O)-OH2+`, `TS2=44.76`); frozen exit-cone QM water `3:A58F.O` (`d_XD2=3.31 Å`, `d_OD1=5.13 Å`, `d_OEn=5.85 Å`, `rxn=+7.60`) |
| **`4MLI snap1–5`** | **`1.47–2.22` (ALL PASS)** *(`snap4 = 1.563`)* | **`1.50–1.97` (ALL PASS)** | `2.26–2.42 / 1.00–1.03` (`syn`) | `2.46–2.95 / 1.55–1.71` | `snap2: 4.41/3.04` (monodent.) | `8.61–15.70` | `snap1/3/4/5` clean bidentate (`snap4` non-bridging exit water `3:1187` `d_XD2=3.49, d_OD1=5.25 Å`); **`snap2` monodentate Glu** (`d(OEn,OD1)=4.41 Å, d(OEf,OD1)=3.04 Å`, `dE_TI=+17.58`) |
| `4MLI snap6` | `1.45` **(PASS)** | `1.65` **(PASS)** | **`1.01 / 2.38` (OEn!)** | `3.00 / 1.69` | `3.18 / 2.82` | `13.40` | `OEn` double-duty (`TS2=31.64`, highest of `4MLI`) |
| `Dog snap1–2` | `1.81 / 1.89` | `1.74 / 1.47` | **`3.06 / 0.99–1.00` (`anti`!)** | **`4.60–5.05 / 3.77–3.93`** | `3.13–3.21 / 3.83–4.37` | **`32.27 / 32.43`** | `anti-COOH` inversion snap discontinuity |
| `Dog snap3` | **`0.74` (FAIL)** `[prod, ND2, +0.039]` | `1.77` | **`1.01 / 3.06` (`anti`+`OEn`)** | **`4.64 / 3.78`** | **`4.24` / `3.57`** | **`31.97`** | `anti-COOH` + `OEn` double-duty + `ND2 -> MM PRO807.HD3 (0.74 Å)` bare-MM clash |
| `Dog snap4` | **`0.97` (FAIL)** `[ts1, OE1, +0.079]` | **`1.07` (FAIL)** `[prod, HD2, -0.568]` | **`1.00 / 3.05` (`anti`+`OEn`)** | **`4.76 / 3.79`** | **`4.19` / `3.51`** | **`44.60`** | `anti-COOH` + `OEn` double-duty + dual bare-MM Coulomb collapse |
| `Dog snap5–6` | `1.86 / 1.55` | `1.69 / 1.77` | **`0.99 / 3.06` (`anti`+`OEn`)** | **`4.65–5.00 / 3.67–3.91`** | **`4.00–4.37` / `3.26–3.34`** | **`41.17 / 39.61`** | `anti-COOH` inversion snap + `OEn` double-duty + monodentate `OEn` |

---

### 1.3 Mandatory Patches to `scripts/r2_calibration/run_xtb_ti_scan_r2.py` (All 6 Fixes Required BEFORE Production Launch)

1. **Fix 1 — Strictly CONDITIONAL `syn-COOH` Pre-Orientation & Neutral `TI` Protonation Guard (L328–336, L1153–1186):**
   - **Pre-`c0` CONDITIONAL `syn-COOH` check (L328–336):** Inspect the MD-inherited `Glu-HE2` (if present). Identify which Glu oxygen holds `HE2` (`O_host = argmin_{OE1,OE2} d(O, HE2)`) and the other Glu oxygen (`O_other`). Compute `d_syn = d(O_other, HE2)` and `d_reach = min(d(NZ, HE2), d(XD2, HE2))`.
     - **IF `HE2` is present AND `d_syn <= 2.65 Å` AND `d_reach <= 2.80 Å`:** **KEEP MD `HE2` UNTOUCHED** *(touches `0/11` clean `4H` seeds, preserving `4MLI snap2`'s `syn` `OEf` `HE2` at `d(OEf,HE2)=0.96, d(OEn,HE2)=2.23 Å` so Fix 2 Case B fires properly!)*.
     - **ONLY IF `HE2` is missing OR `d_syn > 2.65 Å` OR `d_reach > 2.80 Å`** *(fires on `6/6` outward-`anti` `Dog` seeds)*: delete any misplaced `HE2` and re-place `HE2` on the Glu oxygen closer to `NZ`/`XD2` (`glu_o_donor`) at `0.98 Å` in the **`syn (Z)`** plane (`d(O_other, HE2) ≈ 2.12–2.45 Å`) aimed toward the midpoint of `NZ` and `XD2` (and verify `TI` input MD frames come from `dual_reach == 1` equilibrated frames).
   - **Post-`c0` neutral & `syn` guard (L1175–1186):** After `c0_ti_unrestrained`, verify ALL of: `nH(NZ)==1`, `nH(OD1)==1`, `nH(XD2)==(1 if Asp else 2)`, `nH(Glu_OE1)+nH(Glu_OE2)==1`, `d(O_other, HE2) <= 2.65 Å`, and `min(d(NZ, HE2), d(XD2, HE2)) <= 2.80 Å`. If proton slippage (e.g., `Spy003 snap4`) OR `anti`-flip occurred, re-run `c0` with gentle proton-retention constraints (`force constant=0.5`, `d(O_donor, HE2)=1.00 Å`, `d(OD1, HD1)=0.99 Å`, `d(NZ, CG)=1.50 Å`, plus `d(nearest_target_NZ_or_XD2, HE2)=2.15 Å` if `anti`) and use that neutral `syn` `TI` as `seed_xyz`.
2. **Fix 2 — Dynamic Bidentate Glu Routing + Guarded Monodentate Sequential 2-Substep Fallback (L1191–1244, L1319–1386):**
   - In `seed_coords`, detect which Glu oxygen actually holds `HE2` (`d < 1.25 Å`) → `O_donor`, and set `O_other` to the other Glu oxygen.
   - **Case A — Bidentate pocket (`d(O_other, OD1) <= 3.80 Å`):** Drive `HD1 -> O_other` (`1.05 Å`) concertedly with `HE2 -> NZ` (`seg1a`) or `HE2 -> XD2` (`seg2a`). Guarantees `O_donor != O_other` (`R–C(=O)–OH2+` impossible; fixes `Spy003 snap6` and `4MLI snap6`).
   - **Case B — Guarded Monodentate / asymmetric pocket (`d(O_other, OD1) > 3.80 Å` AND `d(O_donor, OD1) <= 3.80 Å`, e.g., `4MLI snap2` `4.41 / 3.04 Å` and `Dog snap3–6` `4.00–4.37 / 3.26–3.57 Å`):** Do NOT drag `HD1` `> 4.0 Å` onto an unreachable oxygen or diprotonate `O_donor`. Instead execute a **sequential 2-substep relay**:
     - *Substep `a1` (6 steps, `force constant=0.5`):* Deliver `HE2` from `O_donor` onto `NZ` (`seg1`) or `XD2` (`seg2`) (`d -> 1.05 Å`) while gently stretching `NZ–CG -> 1.85 Å` (`seg1`) or `CG–X -> 1.65 Å` (`seg2`), keeping `d(OD1, HD1) = 0.99 Å` restrained -> vacates `O_donor` as a free carboxylate oxygen.
     - *Substep `a2` (6 steps, `force constant=0.5`):* Transfer `HD1` from `OD1` onto the now-vacant **`O_donor`** (`d -> 1.05 Å`) while completing `NZ–CG -> 2.15 Å` (`seg1`) or `CG–X -> 1.85 Å` (`seg2`) with `HE2` locked at `1.02–1.04 Å`, then proceed to `seg1b`/`seg2_prod` with `O_donor` holding `HD1`.
   - **Case C (`d(O_other, OD1) > 3.80 Å` AND `d(O_donor, OD1) > 3.80 Å`):** Record `glu_routing_mode = "MONODENTATE_UNREACHABLE"` and mark `qmmm_snap_valid = False` (no valid carboxylate H-bond partner for `OD1`).
3. **Fix 3 — Freeze ALL `_add_peptide_unit` Heavy Atoms + Unfreeze Non-Bridging Exit-Cone QM Waters (ZERO Water `$constrain` Lines!) + `2.85 Å` `seg2_prod` Cap & Exit-Vector Carving (L788–800, L821–880, L910–936, L1331):**
   - **Peptide-unit heavy freeze (L788–800 & L910–934):** Track all heavy atoms (`CA, C, O, N`) added by `_add_peptide_unit` — **explicitly including triad-flanking peptide units** (`ASP10.N`, `ASP117.N`, `ASN854.N`, `GLU88.C/O`, `VAL89.C/O`) — and add ALL of them to `frozen_1based`, leaving backbone amide `H` and side chains free to polarize. Eliminates both `VAL89.O` (`snap1/2/5`) and `GLU88.O` (`snap3`) flips completely.
   - **Exit-cone QM water handling (`xtb 6.5.1`-safe, L874–880 & L934–935):** Because `xtb 6.5.1` parses **ONLY the first `force constant=` directive in `$constrain`** as a single global scalar for every distance constraint in the job, **NEVER add any water `distance:` or `force constant=` line to `$constrain`**. Instead, for every carved QM water `O` (`water_o_old_idxs`):
     - If the water is a **non-bridging exit-cone water** — defined as `min(d(W_O, XD2), d(W_O, OEn)) <= 4.5 Å` **AND** `d(W_O, OD1) > 4.0 Å` **AND** `min(d(W_O, Glu_OE1), d(W_O, Glu_OE2)) > 4.0 Å` *(catches `Spy003 snap6` `3:A58F` [`d_XD2=3.31, d_OD1=5.13, d_OEn=5.85 Å`] and `4MLI snap4` `3:1187` [`d_XD2=3.49, d_OD1=5.25, d_OEn=6.85 Å`])* — simply **OMIT `W_O` from `frozen_1based` (`$fix`)** with **ZERO** water lines in `$constrain`. This leaves `$scan` 1-based indices and `force constant=0.50` 100% untouched while allowing the exit-mouth water to step smoothly aside and H-bond to leaving `H2O`/`NH3`.
     - Keep all other carved QM waters (non-exit or catalytic-bridging) rigidly frozen in `frozen_1based`.
   - **Leaving-group exit carving & `2.85 Å` cap (L821–860 & L1331):** Cap `seg2_prod` target `x_cg_target` at **`2.85 Å`** (both `4H` and `5H`, instead of `3.05/3.10 Å`) AND include any neutral MM side chains with heavy atoms within `3.5 Å` of the leaving-group exit probe `r_XD2 + 1.0 * unit(r_XD2 - r_CG)` into the QM shell *(verified across all 18 snapshots: adds only `PRO807` in `Dog s3`, `ALA90` in `Spy003 s6`, and `ALA87` in `4MLI s2`, keeping all 18 clusters within `67–127` atoms `<= 165` limit and eliminating `Dog s3`'s `0.74 Å` `ND2 -> PRO807.HD3` collision)*.
4. **Fix 4 — Exact Windowed Stationary/TS Geometry Exports (L1406–1435 & L1495/1500/1504):**
   - `mc_idx`: `argmin(seg1_e)` over frames with `d(NZ–CG) >= 2.80 Å` **AND** neutral reactant protonation (`nH(NZ)==2`, `nH(XD2)==1(Asp)/2(Asn)`).
   - `ts1_idx`: `argmax(seg1_e)` strictly over **`1.60 <= d(NZ–CG) <= 2.60 Å`**.
   - `prod_idx`: `argmin(seg2_energies_all)` over frames with **`d(CG–X) >= 2.35 Å`** **AND** complete leaving-group protonation (`nH(X)==2(Asp)/3(Asn)`, `nH(OD1)==0`, `nH(Glu)==1`).
   - Export `key_geoms/{mc,ts1,ti,ts2,prod}.xyz` strictly from `[mc_idx, ts1_idx, seed_coords, ts2_idx, prod_idx]` (and compute endpoint diagnostics `d_mc_*`, `d_prod_*` on those exact exported `mc`/`prod` frames).
   - Update `assert_dry_test_7_points` L1495 (`mc_end_d_nz_cg_A >= 2.80`), L1500 (`prod_end_d_cg_xd2_A >= 2.35`), and L1504 (`max_step_jump_kcal <= 18.0`, passing clean `Spy003 snap3 = 15.22` and `4MLI snap4 = 15.70` while rejecting `Dog 31.97–44.60`).
5. **Fix 5 — Persist `mm_elems` in `mm_pcem.json` & Dual Bare-MM Coulomb Clash Gate Scoped to 5 `key_geoms` (L578–608):**
   - Store `mm_elems`, `mm_names`, and `mm_res_uids` alongside `coords_A` and `charges` in `mm_pcem.json` (zero `mm_pcem` element blindness).
   - Replace broken `min_unfrzQM_to_MM_heavy >= 1.50 Å` (caught `0/5` collapses) with the dual bare-MM clearance gate evaluated **strictly over the 5 exported `key_geoms` (`mc, ts1, ti, ts2, prod`)**:
     - **`min_dist_key5(unfrozen_QM_heavy, ANY_MM_charge) >= 1.40 Å`** AND
     - **`min_dist_key5(unfrozen_QM_H, MM_charge[q < -0.10]) >= 1.30 Å`**
     *(Verified across all 18 snaps in Table 1.2: catches `Spy003 snap1 [1.30]`, `snap2 [1.20]`, `Dog snap3 [0.74]`, `snap4 [0.97 / H: 1.07]` while passing `6/6` `4MLI` snaps `[1.45–2.22 Å / H: 1.50–1.97 Å]`, including clean `4MLI snap4 = 1.563 Å` on `key_geoms` without falsely failing intermediate scan frame `seg1_mc f7 = 1.252 Å`!)*
6. **Fix 6 — Machine-Readable 7-Point Per-Snapshot QC Gate (`qmmm_snap_valid`) in JSON/TSV:**
   A snapshot is `VALID` iff ALL 7 hold:
   (i) `TI` neutral & `syn` (`nH(NZ)==1, nH(Glu)==1, d(O_other,HE2)<=2.65 Å`);
   (ii) `MC` neutral (`nH(NZ)==2, d(NZ–CG)>=2.80 Å`);
   (iii) `TS1` windowed (`1.60 <= d(NZ–CG) <= 2.60 Å`);
   (iv) `TS2` clean relay (Case A bidentate `O_donor != O_other` OR Case B guarded monodentate `d(O_donor,OD1)<=3.80 Å`; `d(NZ–HE2) >= 1.80 Å`);
   (v) `PROD` intact amide + neutral leaving group (`d(NZ–CG) <= 1.40 Å, d(CG–X) >= 2.35 Å, nH(X)==2/3, nH(OD1)==0, nH(Glu)==1`);
   (vi) Dual bare-MM clearance over the **5 exported `key_geoms`** (`min_key5(uHv, ANY_MM) >= 1.40 Å` AND `min_key5(uH, MM[q<-0.10]) >= 1.30 Å`) AND `max_anchor_disp <= 0.02 Å` AND `max_bbO_disp <= 0.15 Å` over all scan frames (since anchors and peptide `C/O/N` are in `$fix`);
   (vii) Smooth scan **`max_step_jump_kcal <= 18.0 kcal/mol`**.
   Compute `AGG_P25` and `AGG_TRIMMED_BOLTZMANN_300K` strictly over `VALID` snapshots (require `>= 4/6` valid).

#### Mandatory Neon-Specified Real-Artifact Dry-Test Suite for `Coder` (MUST PASS BEFORE Production `bb06`/Wave-4 QM/MM)
Re-run patched `run_xtb_ti_scan_r2.py` + `run_gpu4pyscf_sp_r2.py` on **all 6 snapshots of `Spy003`, all 6 snapshots of `4MLI`, AND all 6 snapshots of `Dog`** (`18` total — ~40 min on `work` A100) and assert:
1. **`Spy003` (`6/6` valid):** `snap1/2/3/5`: `max_bbO_disp <= 0.05 Å`, `min_key5(uHv, ANY_MM) >= 1.40 Å`, `dE_rxn_DFT <= -2.0 kcal/mol`; `snap4`: `TI` neutral (`nH(NZ)==1`), `MC` neutral (`nH(NZ)==2`), `dE_TS2_DFT <= 28.0 kcal/mol` (down from `48.16`), `dE_rxn_DFT <= -2.0`; `snap5`: `ts1.xyz` at `1.60 <= d(NZ–CG) <= 2.60 Å`, `dE_TS1_DFT >= 5.0` (fixing `-0.000`); `snap6`: bidentate `O_donor != O_other`, non-bridging exit water `3:A58F.O` omitted from `frozen_1based` with ZERO water lines in `$constrain`, `dE_TS2_DFT <= 30.0` (down from `44.76`), `dE_rxn_DFT <= -2.0` (down from `+7.60`).
2. **`4MLI` (`>= 5/6` valid):** `0/6` `4MLI` seeds have MD `HE2` re-placed (`he2_replaced == False` for all 6); **`snap2` triggers Fix 2 Case B guarded monodentate sequential fallback** (`glu_routing_mode == "MONODENTATE_SEQ"`, `d(O_other,OD1)=4.41 > 3.80, d(O_donor,OD1)=3.04 <= 3.80`), eliminating the `+17.58 kcal/mol` `dE_TI` spike; `snap4` passes `min_key5(uHv, ANY_MM) >= 1.40 Å` (`~1.56 Å`) with non-bridging exit water `3:1187.O` omitted from `frozen_1based`; `snap6` bidentate fix drops `dE_TS2_DFT <= 24.0` (down from `31.64`); `TB300K`: `Spy003 dE_dag_eff_DFT <= 4MLI dE_dag_eff_DFT` (preserving experimental `Spy003 > 4MLI` kinetic ordering).
3. **`Dog` (`5H` scan-fix verification, `>= 5/6` valid):** Conditional `syn-COOH` pre-orientation fires on `6/6` `Dog` seeds (`he2_replaced == True`, `d(O_other,HE2) <= 2.65 Å`) + guarded monodentate fallback (`snap3–6`) + `2.85 Å` cap eliminates the `32–45 kcal/mol` discontinuity (`max_step_jump_kcal <= 18.0` in `>= 5/6` snaps), fixes `snap3` `0.74 Å` and `snap4` `0.97 Å` clashes (`min_key5(uHv, ANY_MM) >= 1.40 Å`, `min_key5(uH, MM[q<-0.10]) >= 1.30 Å`), and drops `Dog dE_dag_eff_DFT` from artifactual `53.56 kcal/mol` into a physical `~20–32 kcal/mol` range.

---

### 1.4 Locked Calibrated Multi-Stage QM/MM Pass/Fail Gate (**`Lys–Asp (4H)` ONLY**)

> **SCOPE LOCK:** Table 1.4 governs **`Lys–Asp (4H)` designs ONLY** (`bb06`, Wave-4). **`Lys–Asn (5H)` remains UNLOCKED** until the patched 6-snap `Dog`/`Snoop` dry test above completes. **Stage 3 `GPU4PySCF` thresholds are PROVISIONAL** and will be re-confirmed/tightened by `<= 1–2 kcal/mol` only if the patched 12-snap `Spy003`/`4MLI` re-run shifts `TB300K` by `> 1 kcal/mol`.

| Stage | Assay, Window & Budget | Hard PASS Gate (`Spy001–Spy003` Class) | Borderline / Rescue | Hard FAIL (Drop) | Verified `4H` Control Anchors |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Stage 1A: `MC_4H` MD** | `50 ns` OpenMM (`ff19SB+OPC`, `300 K`). **Locked window:** `equil_20_50ns` (`601` frames; `P_NAC` over `prod_gt10ns`, `800` frames) | `d_nz_cg_mean <= 4.35 Å`, **`P_NAC(d<=4.0, BD 60–125°, w=0) >= 0.25`**, `mean_waters_4A_nz <= 0.30`, **`mean_p_dual_reach >= 0.05`** *(recalibrated from `0.15` so equilibrated `4MLI` at `0.0732` passes cleanly!)* | `P_NAC` `0.10–0.25` (promote only if Stage 1B `TI_4H` passes strongly) | `P_NAC < 0.05` OR `mean_waters_4A_nz > 0.80` OR `d_nz_cg_mean > 5.0 Å` | `4MLI (20–50ns)`: `3.65 Å / 0.779 / 0.018 / 0.0732`<br>`Lemon (20–50ns)`: `4.20 Å / 0.386 / 0.000 / 0.2895`<br>`Spy001/Sdy (20–50ns)`: `3.77 Å / N/A / 0.000 / 0.3195` |
| **Stage 1B: `TI_4H` MD** | `20 ns × 2` reps (`ff19SB+OPC`, `300 K`, DFT ESP). **Locked window:** `equil_8_20ns` (`241` frames/rep) | `chiral_match == 1.0`, **`mean_p_dual_reach >= 0.40`**, **`mean_p_shuttle >= 0.35`**, `mean_n_hb_od1_triad >= 0.80`, `mean_waters_4A_nz <= 0.10`, `n_toggle >= 5` | `p_dual` `0.25–0.40` | `p_dual < 0.20` OR `p_shuttle < 0.15` OR `waters_4A_nz > 0.50` | `Spy003 (8–20ns)`: `0.643 / 0.569 / 0.983 / 0.000`<br>`4MLI rep1/2 (8–20ns)`: `0.573/0.569 / 0.456/0.481 / 0.971/0.992 / 0.000` |
| **Stage 2: `xtb` PCEM** | `6` `dual_reach==1` `TI_4H` snapshots (`8–20 ns`), patched script, **`>= 4/6` `qmmm_snap_valid`** | `TB300K`: **`dE_dag_eff <= 20.0`**, `dE_TS1 <= 18.0`, **`dE_rxn <= -2.0 kcal/mol`** | `dE_dag_eff` `20.0–26.0` (promote only if top scaffold) | `dE_dag_eff > 26.0` OR `dE_rxn > +2.0` OR `< 4/6` QC-valid | `Spy003`: `10.63 / 1.93 / -5.08`<br>`4MLI`: `11.89 / 11.06 / -10.78` |
| **Stage 3: `GPU4PySCF`** *(PROVISIONAL until 12-snap re-run)* | `ωB97X-D3BJ/def2-TZVP` + `14 Å` M1→M2 PCEM on **`>= 4/6` `qmmm_snap_valid`** | `TB300K`: **`dE_dag_eff <= 26.0 kcal/mol`**, **`dE_TS1 <= 25.0`** *(recalibrated from `22.0` for xtb→DFT C–N TS1 shift so `Spy003 snap3 = 24.00` passes!)*, **`dE_TS2 <= 26.0`**, `dE_TI <= +3.0`, **`dE_rxn <= -3.0 kcal/mol`** | `dE_dag_eff` `26.0–30.0` (needs oxyanion/second-shell tuning) | `dE_dag_eff > 30.0` OR `dE_rxn > +1.0` OR `< 4/6` QC-valid | `Spy003 snap3`: `24.00 (TS1 24.00, TS2 18.93, rxn -12.02)`<br>`4MLI TB300K`: `23.84 (TS1 19.17, TS2 15.46, rxn -12.81)` |

---

## PART 2 — Deterministic Spec: Universal 3D Cargo-Exit, `1HZH` IgG1 Functional Masks & Sidechain-Headgroup `S49C` Single-Cys Gate

**Target Production Script (to be built by `Coder`):** `scripts/wave4_binder_first/score_universal_exit_and_cys.py`  
**Runtime & Offload:** `< 4 s` per candidate on `work` CPU (`<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python`: `gemmi`, `freesasa`, `numpy`, `scipy`; pure-Python Kabsch-Sander backbone H-bond DSSP so there is ZERO external `mkdssp` binary dependency). Strictly offload batch sweeps to `work`.

### 2.1 Mandatory Input Manifest, Explicit Triad Schema & Deterministic Sample Selection

Every entry in `--input-manifest <json>` MUST supply:
- `id`: unique construct identifier
- `holo_path`: AF3 `holo` job directory (containing `seed-*_sample-*/*model.cif` + `<job>_ranking_scores.csv`) OR explicit CIF/PDB file path (e.g., crystal `4MLI.pdb`)
- `apo_path`: explicit top-level AF3 `apo` CIF **`<job>_model.cif`** (or an `apo` job directory from which the script MUST load ONLY the top-level `<job>_model.cif`, i.e., AF3's unrounded rank-1 winner — NEVER tie-break over rounded `summary_confidences.json` in sample subfolders!). For crystal `4MLI`, set `apo_path: null` (Catcher chain `C` stripped of Tag chain `D` serves as `apo` with `pLDDT = 100.0`).
- `catcher_chain` (default `"A"`), `tag_chain` (default `"B"`)
- **`triad`** (REQUIRED — NEVER auto-guess catalytic residues, because non-catalytic nearby carboxylates such as `bb06_panel` `A:37 GLU` hijack heuristic search!):
  ```json
  "triad": {
    "lys": ["A", 16],
    "asx": ["B", 6],
    "acid_base": ["A", 77]
  }
  ```
  - Supports **both** `GLU` (`{OE1, OE2}`) **and** `ASP` (`{OD1, OD2}`) for `acid_base` (required for `t5_r8_A0A016QLI0_478`, which uses `A:29 ASP`), and **both** `ASP` (`{OD1, OD2}`) **and** `ASN` (`{OD1, ND2}`) for `asx`, regardless of which chain (`catcher_chain` or `tag_chain`) holds `lys` vs. `asx` (e.g., `t5_r8` has `lys = B:5`, `asx = A:88`, `acid_base = A:29`).
- Optional `af3_chimeric_loop_status`: passthrough tag (default `"NOT_RUN"` unless provided from Stage-2 chimeric `Halo_D139` / `sfGFP_LpA` `ipsae_tag` against `round4c_calibrations.json` locked floors `0.3781` / `0.2500`).

#### Catalytic-Pose Selection Rule (NEVER Score Slipped-Register Dead Decoys!)
Given an AF3 `holo` job directory, read full floating-point unrounded `ranking_score` from **`<job>_ranking_scores.csv`** (falling back to per-sample `summary_confidences.json` ONLY if no `*ranking_scores.csv` exists). Filter `seed-*_sample-*` models to samples satisfying **ALL THREE** criteria on the manifest-specified `triad`:
1. **`d(Lys.NZ, Asx.CG) <= 4.50 Å`**,
2. **`d(Acid_O, Lys.NZ) <= 4.60 Å`** *(where `Acid_O` is `{OE1, OE2}` for `GLU` or `{OD1, OD2}` for `ASP`; verified to pass `10/10` `Dog` samples at `4.288–4.494 Å`)*, AND
3. **`d(Acid_O, Asx_O/N) <= 4.20 Å`** *(where `Asx_O/N` is `{OD1, OD2}` for `ASP` or `{OD1, ND2}` for `ASN`; verified to reject all non-catalytic `bb06_panel` decoys including `sample-4` `4.311 Å` and all `bb06_rim` decoys)*.

Select the highest unrounded `ranking_score` sample passing all three criteria (deterministic lexical tie-break on sample directory name only if exact floating-point tie). If `0` samples qualify, abort candidate with **`exit_tier = CATALYTIC_POSE_MISSING`** (no rigid-body docking on dead decoys!).

- **Strict Separation of 3 Orthogonal Loop-Readiness Axes:** Every output row MUST report separately: (1) `intrinsic_stem_pass`, (2) `exit_tier` (rigid-body 7-site docking), and (3) `af3_chimeric_loop_status`. A candidate is a validated universal loop lead ONLY when **ALL THREE** pass; otherwise it is explicitly labeled **`N/C-TERM_ONLY_UNTIL_LOOP_AF3_PASS`**.

---

### 2.2 Module 1 — Intrinsic Stem Gate + Chemically Valid 7-Site Rigid-Body Host & `sfGFP` (`2B3P`) Cargo Gate

#### Coordinate Frame & Mandatory Intrinsic Loop-Stem Prerequisites
Let Catcher polymer heavy atoms be $\mathcal{A}_C$, Tag polymer heavy atoms be $\mathcal{A}_T$, full holo heavy atoms $\mathcal{A}_{\text{holo}} = \mathcal{A}_C \cup \mathcal{A}_T$, Catcher $C_\alpha$ centroid $\mathbf{O}_C$, Tag terminal $C_\alpha$ coordinates $\mathbf{r}_{\text{Tag-N}}, \mathbf{r}_{\text{Tag-C}}$, Tag base midpoint $\mathbf{P}_{\text{base}} = \frac{1}{2}(\mathbf{r}_{\text{Tag-N}} + \mathbf{r}_{\text{Tag-C}})$, and Host-Away unit normal $\hat{\mathbf{n}}_{\text{away}} = \mathrm{unit}(\mathbf{O}_C - \mathbf{P}_{\text{base}})$.
1. **Tag Base Span & Hairpin Pinch:**
   - $\delta_{NC} = \|\mathbf{r}_{\text{Tag-N}} - \mathbf{r}_{\text{Tag-C}}\|$ and $\delta_{\text{pinch}} = \min_{i \in [0,\min(4,\lfloor L/3\rfloor-1)],\, j \in [\max(L-5,\lceil 2L/3\rceil), L-1]} \|\mathbf{r}_{C\alpha,i} - \mathbf{r}_{C\alpha,j}\|$.
   - **Mandatory Intrinsic Stem Prerequisite for `UNIVERSAL_7OF7_PASS`:**
     - Short de novo tags (`L <= 16 aa`): **`d_NC <= 9.5 Å`** (gold `<= 7.5 Å`) **AND** `d_pinch <= 8.5 Å`.
     - Flexible-tail hairpins (`L > 16 aa`, e.g., `DogTag 23 aa` with `d_NC = 17.71 Å, d_pinch = 8.10 Å`): **`d_pinch <= 9.0 Å`**.
   - **Co-Directional Stem Exit:** $\hat{\mathbf{t}}_{\text{N-exit}} = \mathrm{unit}(\mathbf{r}_{C\alpha,1}-\mathbf{r}_{C\alpha,2})$, $\hat{\mathbf{t}}_{\text{C-exit}} = \mathrm{unit}(\mathbf{r}_{C\alpha,L}-\mathbf{r}_{C\alpha,L-1})$; require **`dot_N = t_Nexit · (-n_away) >= +0.50` AND `dot_C = t_Cexit · (-n_away) >= +0.50`**.
   - **Host Half-Space Clearance:** $h_{\min} = \min_{i \in \mathcal{A}_C} (\mathbf{r}_i - \mathbf{P}_{\text{base}})\cdot \hat{\mathbf{n}}_{\text{away}}$ **`>= -1.50 Å`** (gold `>= 0.0 Å`).
2. **Cargo-Exit Cone Geometry (`Catcher-N`, `Catcher-C`):**
   - $d_{\text{exit},\min} = \min_{p \in \{\mathbf{r}_{\text{Tag-N}}, \mathbf{r}_{\text{Tag-C}}, \mathbf{P}_{\text{base}}\}} \|\mathbf{r}_{\text{exit}} - p\|$, $\theta_{\min} = \min_p \angle(\mathbf{r}_{\text{exit}}-\mathbf{O}_C,\, p-\mathbf{O}_C)$, $\psi = 180^\circ - \theta_{\min}$, $t_{\text{exit}}\cdot \hat{\mathbf{n}}_{\text{away}}$ (where $\hat{\mathbf{t}}_{\text{exit}} = \mathrm{unit}(\mathbf{r}_{C\alpha,1}-\mathbf{r}_{C\alpha,2})$ for `N_term` and $\mathrm{unit}(\mathbf{r}_{C\alpha,L_C}-\mathbf{r}_{C\alpha,L_C-1})$ for `C_term`). Target for backside genetic exit: $\theta_{\min} \ge 115^\circ$, $\psi \le 65^\circ$, $d_{\text{exit},\min} \ge 28.0\text{ Å}$, $t_{\text{exit}}\cdot \hat{\mathbf{n}}_{\text{away}} \ge +0.25$.

#### Host & Cargo Atom-Loading Hygiene, Local Outward Normal `n_host`, `1HZH` Masks & `Catcher+Tag` Clash Counting
- **Strict Reference Atom-Loading Hygiene (ZERO Buffer/Ion Artifacts):** Load **non-hydrogen heavy atoms (first altloc per atom name)** strictly from:
  - Polymer amino-acid residues (`gemmi.find_tabulated_residue(res.name).is_amino_acid()`), **PLUS**
  - `2B3P.pdb` chain `A` chromophore **`CRO`** (`1804` total heavy atoms; **explicitly strip** crystallization buffer HETATMs `CD` 808–809, `ACY` 701–707, ions, and waters), **PLUS**
  - `1HZH.pdb` Fc N297 (`1HZH N314`) biantennary glycan residues (`NAG, MAN, FUC, GAL, BMA, NDG, SIA`) on chains **`A` & `B`** (`221` glycan heavy atoms; `10576` total heavy atoms across `H+K+L+M+A+B`; strip all waters, ions, and buffer ligands).
  - `5UY1.pdb` chain `A`: polymer protein heavy atoms only (`2328` heavy atoms).
- **Local Host Outward Unit Normal `n_host` (Mandatory 15.0 Å Local COM Formula):**
  For every host anchor coordinate $\mathbf{r}_{\text{anchor}}$ (single anchor $C_\alpha$ for terminal/single-residue sites, or midpoint of the two flanking $C_\alpha$ atoms for two-residue loops), compute the local outward normal strictly from host heavy atoms within `15.0 Å`:
  $$\hat{\mathbf{n}}_{\text{host}} = \mathrm{unit}\!\Big(\mathbf{r}_{\text{anchor}} - \mathrm{COM}\big(\{\mathbf{r}_a \in \mathcal{A}_{\text{host}} : \|\mathbf{r}_a - \mathbf{r}_{\text{anchor}}\| \le 15.0\text{ Å}\}\big)\Big)$$
- **Reference Hosts (`<DATA_ROOT>/peptide_tag/reference/structures/`):**
  1. `sfGFP_N` (`2B3P` chain A, `N-term S2`): `Tag–Host` (`p_ref = r_TagC`, target `S2 + gap_term * n_host`, `axis = unit(O_C - r_TagC)`).
  2. `sfGFP_C` (`2B3P` chain A, `C-term G232`): `Host–Tag` (`p_ref = r_TagN`, target `G232 + gap_term * n_host`, `axis = unit(O_C - r_TagN)`).
  3. `sfGFP_LpA` (`2B3P` chain A, internal β-barrel `V22–N23`): `p_ref = P_base`, target `mid(V22,N23) + gap_loop * n_host`, `axis = n_away`.
  4. `Halo_D139` (`5UY1` chain A, internal α-helix `D139–E140`): `p_ref = P_base`, target `mid(D139,E140) + gap_loop * n_host`, `axis = n_away`.
  5. `IgG_HC_C` (`1HZH` chains **`H+K+L+M+A+B`**, HC C-term `H:K478`): `Host–Tag` (`p_ref = r_TagN`, target `K478 + gap_term * n_host`, `axis = unit(O_C - r_TagN)`).
  6. `IgG_CH3` (`1HZH` chains **`H+K+L+M+A+B`**, Fc CH3 loop `H:S428`): `p_ref = P_base`, target `S428 + gap_loop * n_host`, `axis = n_away`.
  7. `IgG_CH1` (`1HZH` chains **`H+K+L+M+A+B`**, Fab CH1 loop `H:S180`): `p_ref = P_base`, target `S180 + gap_loop * n_host`, `axis = n_away`.
- **Host–Tag Spacers (Locked):**
  - Terminal sites (`sfGFP_N`, `sfGFP_C`, `IgG_HC_C`): **`gap_term = 9.5 Å`** (standard `4-aa GSGS` terminal spacer; also report `7.5 Å` minimal `GS` spacer for diagnostics).
  - Internal loop sites (`sfGFP_LpA`, `Halo_D139`, `IgG_CH3`, `IgG_CH1`): **`gap_loop = 4.5 Å`** (`0–1 aa` tight loop; also report `6.5 Å` `GS` flank).
- **Mandatory `1HZH` Fc Glycan + Functional-Epitope Exclusion Masks:**
  - On all 3 `1HZH` sites, a clash-free orientation is **functionally valid** iff **both Catcher AND docked `sfGFP` cargo** maintain **`>= 10.0 Å` minimum heavy-atom distance** to:
    - **Kabat CDRs** (`1108` heavy atoms): `H/K: 31–35, 50–65, 95–102` (incl. insertion codes `100A–100J`) and `L/M: 24–34, 50–56, 89–97`; AND
    - **FcRn / Protein A binding footprint** (`284` heavy atoms): `H/K: 265–269` (`MISRT`), `329–333` (`HQDWL`), `462–467` (`ALHNHY`).
- **Chemically Valid N-to-C `sfGFP` (`2B3P`) Attachment (NO N-to-N Topology!):**
  - **For `Catcher-N` (`sfGFP–Linker–Catcher`):** Pre-orient `2B3P` chain A (`1804` heavy atoms) with **`C-term G232` `CA`** at origin and `unit(COM_gfp - r_G232)` along `+z`.
  - **For `Catcher-C` (`Catcher–Linker–sfGFP`):** Pre-orient `2B3P` chain A (`1804` heavy atoms) with **`N-term S2` `CA`** at origin and `unit(COM_gfp - r_S2)` along `+z`.
- **Rigid-Body Transform, WLC-Calibrated Cargo Linker Standoffs & Full `Catcher+Tag` Clash Counting:**
  - Align `axis` to `n_host` via minimal Rodrigues rotation $\mathbf{R}_0 = \mathrm{R\_align}(\text{axis}, \hat{\mathbf{n}}_{\text{host}})$ and translate `p_ref` to `target = r_anchor + gap * n_host`.
  - Sample 12 azimuthal steps $\mathbf{R}_k = \mathrm{Rot}(\hat{\mathbf{n}}_{\text{host}}, k\cdot 30^\circ)\,\mathbf{R}_0$ ($k \in \{0,\dots,11\}$) × 3 flexible-linker tilts `c_dir = unit(unit(r_exit_rot - O_C_rot) + w * n_host)` (`w in {0.0, 0.4, 0.8}`), placing pre-oriented cargo with `+z` aligned to `c_dir` and origin at `r_exit_rot + L_link * c_dir`.
  - Evaluate 4 WLC-calibrated RMS standoffs: **`L_link = 7.0 Å` (`4-aa GSGS`)**, **`9.5 Å` (`6-aa GSGSGS`)**, **`12.0 Å` (`9-aa (GGS)3`)**, and **`14.0 Å` (`12-aa (GGS)4` extended flexible linker)**.
  - **Clash Cutoff (`< 2.50 Å` heavy-atom pair, INCLUDING Bound Tag!):**
    - `n_ch = count(dist(Catcher_rot, Host) < 2.50 Å)`
    - `n_cargo_host = count(dist(Cargo_rot, Host) < 2.50 Å)`
    - **`n_cargo_holo = count(dist(Cargo_rot, Catcher_rot ∪ Tag_rot) < 2.50 Å)`** *(MUST include bound Tag heavy atoms — cargo cannot physically interpenetrate the covalently bound Tag!)*
    - `n_clash_total = n_ch + n_cargo_host + n_cargo_holo`.
  - **Conformational-Fraction Gate (`f_open`):** An azimuth $k \in \{0,\dots,11\}$ is *open* iff $\exists w \in \{0.0, 0.4, 0.8\}$ giving `n_clash_total == 0` **AND** (on `1HZH` sites) `d_CDR >= 10.0 Å` and `d_FcRn >= 10.0 Å`. Require **`f_open_func = n_open_func / 12 >= 0.25` (`>= 3/12` open azimuths)** on every required site (prevents `+2.1 kcal/mol` rotational confinement / `35×` `k_on` penalty).
- **Deterministic Exit Tier Definitions (Zero Contradictions):**
  - **`UNIVERSAL_7OF7_PASS`:** Intrinsic loop-stem prerequisite PASSES **AND** ONE single Catcher terminus (`N_term` or `C_term`) achieves **`0/0` clashes AND `f_open_func >= 3/12`** across **ALL 7 sites** at **`L_link = 7.0 Å` (`GSGS`)** (or `9.5 Å` `GSGSGS`, flagged `UNIVERSAL_7OF7_GSGSGS`). *(Still requires Stage-2 AF3 chimeric loop binding pass before claiming wet-lab loop readiness!)*
  - **`RIGID_GEOM_ONLY_STEM_FAIL`:** Achieves `0/0` clashes & `f_open_func >= 3/12` across all 7 sites at `7.0–9.5 Å`, **BUT** fails the intrinsic loop-stem prerequisite (`d_NC > 9.5 Å` for `L <= 16 aa`, `dot_N/C < +0.50`, or `h_min < -1.5 Å`). Operational tier = **N/C-terminal ONLY** until stem geometry & AF3 loop binding are fixed.
  - **`TERMINAL_3OF3_ONLY`:** Fails `>= 1` internal loop site, **AND** ONE single terminus achieves **`0/0` clashes AND `f_open_func >= 3/12`** across **ALL 3 terminal sites** (`sfGFP_N`, `sfGFP_C`, `IgG_HC_C`) at `gap_term = 9.5 Å` and **`L_link <= 12.0 Å` (`(GGS)3`)**. Explicitly labeled **NOT internal-loop compatible**.
  - **`TERMINAL_3OF3_GGS4`:** Fails standard `L_link <= 12.0 Å` terminal gate, **BUT** ONE single terminus achieves **`0/0` clashes AND `f_open_func >= 3/12`** across **ALL 3 terminal sites** at `gap_term = 9.5 Å` and **`L_link = 14.0 Å` (`12-aa (GGS)4`)**. Explicitly flagged as requiring an extended `12-aa (GGS)4` cargo linker and NOT internal-loop compatible.
  - **`FAIL`:** Fails even the 3 terminal sites at `gap_term = 9.5 Å, L_link = 14.0 Å`.
  - **Best Genetic Terminus Tie-Breaking:** Pick the terminus qualifying at the shortest passing `L_link` (`7.0 < 9.5 < 12.0 < 14.0`); if both `N_term` and `C_term` qualify at the same `L_link`, prefer higher minimum `f_open_func` across required sites, then higher sum of `f_open_func`, then larger `theta_min_deg`, then `N_term`.

---

### 2.3 Module 2 — Calibrated Sidechain-Headgroup `S49C`-Rule Single-Cys Maleimide Gate

Calibrated strictly against Hentrich et al. (*Nat. Commun.* 2024) on `4MLI` (`Spy001`) & `Spy003`, using **side-chain functional headgroup atoms ONLY**, an **electrostatic thiol-pKa guard**, and a strictly locked **`apo` vs. `holo` data-source split**:

- **Explicit `apo` vs. `holo` Data-Source Split (MANDATORY):**
  - **`apo` structure** (top-level `<job>_model.cif`, or `4MLI` chain `C` stripped of chain `D` with `pLDDT = 100.0`) supplies: **`rASA(i)`** (`freesasa`, Tien 2013 max ASA), **`pLDDT(i)`**, and **Kabsch-Sander DSSP SSE** (determining first/last structured `H/E` interior bounds, catalytic SSE segment / β-strand H-bond isolation, exposed `W/F/Y` `rASA >= 0.25` mask, and `DSSP == 'C'` loop bonus).
  - **Selected catalytic `holo` structure** supplies all **3D vectors and interatomic distances**: `O_C`, `T_COM`, `u_out = unit(CB - CA)`, `SG_mod = CB + 1.81 * u_out`, `out_dot`, neck clearance probe `CB + 2.5 * u_out`, `d_triad`, `d_tag`, `theta_COM`, sidechain headgroup distances (`d_cb` to `RK/RKH/DE/STNQ` & exposed `W/F/Y`), and chemical-dye probe `r_dye = CB + 6.5 * u_out` (transformed rigidly into each host frame).
- **Functional Side-Chain Headgroup Atom Set (NEVER include backbone `N, CA, C, O` or aliphatic carbons; first altloc per atom name):**
  - Cationic (`RK` / `RKH`): `ARG: {NE, CZ, NH1, NH2}`, `LYS: {NZ}`, `HIS: {ND1, NE2}`.
  - Acidic (`DE`): `ASP: {CG, OD1, OD2}`, `GLU: {CD, OE1, OE2}`.
  - Polar H-bond (`STNQ`): `SER: {OG}`, `THR: {OG1}`, `ASN: {OD1, ND2}`, `GLN: {OE1, NE2}`.
- **WT Pre-Gate:** Require **`n_native_cys_catcher == 0` AND `n_native_cys_tag == 0`** (aborts with `NATIVE_CYS_PRESENT` otherwise — zero disulfide scrambling or double labeling).
- **Candidate Residue Eligibility:** Exclude WT `{P, G, C, W, F, Y, I, L, V, M}` (prefer `{S, T, N, Q, A, K, R, E, D}` with `-0.35` penalty on `D/E -> C`). Define modeled Cys outward sidechain atoms `cys_sc = {CB, SG_mod}`.

#### Exact 6 Programmatic Hard Gates (ALL 6 MUST PASS)
1. **Structured-Core Interior & Confidence (`apo` Floppy-Tail Killer):**
   - Residue index `i` (0-based in Catcher chain) lies strictly **between the first and last structured `H/E` SSE** (Kabsch-Sander DSSP on `apo` Catcher) **AND** `>= 4` residues from both N- and C-termini (`4 <= i <= L_C - 5`).
   - True **`apo` `pLDDT(i) >= 75.0`** (`100.0` for crystal `4MLI`).
2. **True `apo` Exposure & `holo` Outward Vector (Pore-Killer Gate):**
   - True **`apo` `rASA(i) >= 0.45`** (`freesasa`, Tien 2013 max ASA on top-level `apo` `<job>_model.cif` — NEVER holo-stripped).
   - Outward radial projection **`u_out · unit(CA - O_C) >= +0.45`** (on `holo`).
   - Outer conjugation neck clearance: **`0` non-neighbor (`|j-i|>1`) Catcher heavy atoms `< 3.0 Å`** of probe `CB + 2.5 * u_out`.
3. **Catalytic, Tag & SSE Isolation (Measured from `{CB, SG_mod}` on `holo`, SSE from `apo`):**
   - `d_triad = min_dist({CB, SG_mod}, triad_heavy) >= 12.0 Å` *(where `triad_heavy` is all heavy atoms of the 3 manifest triad residues `lys, asx, acid_base`)*.
   - `d_tag = min_dist({CB, SG_mod}, Tag_heavy) >= 10.0 Å` AND **`θ(CA_i - O_C, T_COM - O_C) >= 100°`** (gold `>= 115°`).
   - Sequence separation `|i - i_cat| >= 8` from all Catcher-chain catalytic triad residues, NOT sharing any continuous `H` or `E` SSE segment (`apo` Kabsch-Sander DSSP) with a Catcher catalytic residue, AND NOT directly backbone H-bonded to a Catcher catalytic β-strand.
4. **Sidechain-Headgroup Microenvironment & Electrostatic Thiol-pKa Guard:**
   - Measure `d_cb` on `holo` from `CB_i` strictly to functional headgroup atoms of Catcher residues `j != i`: count `n_RK` (`R/K` headgroup `<= 7.5 Å`), `n_RKH` (`R/K/H` `<= 7.5 Å`), `n_DE` (`D/E` headgroup `<= 7.0 Å`, matched to physiological `7.8 Å` Debye length), and `n_STNQ` (`S/T/N/Q` `<= 7.0 Å`).
   - **Hard Acidic-pKa Guard:** **`n_RK >= n_DE`** (strictly bans uncompensated `D/E` within `7.0 Å`, which shifts Cys $\mathrm{p}K_a \to 9.5\text{–}10.5$ and cuts pH 7.0–7.4 maleimide labeling `10–100×`).
   - **Hard Microenvironment Requirement (2 Tiers):**
     - **`GOLD_RK` (True `S49C` Hydrolysis Tier):** `n_RKH >= 1` **AND** `n_RK >= n_DE` (reduces thiol $\mathrm{p}K_a$ and catalyzes irreversible succinimide ring-opening!).
     - **`SILVER_NEUT` (Clean Neutral Backup Tier):** `n_DE == 0` **AND** `n_STNQ >= 1` (zero acidic retardation, neutral H-bond pocket; ranked strictly below all `GOLD_RK` picks).
   - **Zero Hydrophobic Dye-Sticking Patch:** **`0` exposed `Trp/Phe/Tyr` (`apo rASA >= 0.25`) with any heavy atom within `8.0 Å` of `CB_i`**.
5. **Sequence Hygiene & Calibrated `>= 3/12` Open-Azimuth `6.0 Å` Chemical-Dye Sphere:**
   - Mutating `WT_i -> C` creates **`0` cryptic `N-X-[S/T/C]` sequons** (`X != P`).
   - **Chemical-Dye Probe** at `r_dye = CB + 6.5 * u_out` (representing a ~1.2 kDa sulfonated maleimide fluorophore):
     - **`min_dist(r_dye, Tag_heavy) >= 6.0 Å`**,
     - **`min_dist(r_dye, non-neighbor Catcher_heavy [|j-i|>1]) >= 4.0 Å`** *(calibrated directly on real `Spy003 S52C = 4.5 Å` and `4MLI S49C = 5.9 Å`, while killing buried `S59C = 2.3 Å` and `A42C = 2.5 Å`)*, AND
     - **Open-Azimuth Host Dye Clearance (`>= 3/12` rule):** On **every validated placement site** (all **7 sites** for `UNIVERSAL_7OF7_*`; the **3 terminal sites** `sfGFP_N, sfGFP_C, IgG_HC_C` for `TERMINAL_3OF3_*`, `RIGID_GEOM_ONLY_STEM_FAIL`, or `FAIL`), require **`>= 3/12` valid Catcher–Host azimuths** (`n_ch == 0`, plus Catcher `d_CDR >= 10.0 Å` and `d_FcRn >= 10.0 Å` on `1HZH` sites) to simultaneously satisfy **`min_dist(r_dye_rot, Host_heavy) >= 6.0 Å`** *(evaluated on Catcher–Host azimuths directly, independent of genetic `sfGFP` cargo, because chemical dye conjugation does not carry a genetic `sfGFP` domain)*.
6. **AF3 WT-vs-Cys Integrity & Anti-Dimer Verification (Stage-2 Check on Top 1–2 Picks):**
   - `AF3` (`holo` + `apo1x`, 2 seeds): WT-vs-Cys Catcher `Cα RMSD <= 0.50 Å`, `ΔipSAE >= -0.03`, `Δd(Lys–Asx) <= 0.30 Å`.
   - `AF3` `apo 2×` Catcher-Cys homodimer: **`ipTM < 0.25` AND `ipSAE < 0.30`**.

**Deterministic Ranking Formula (Rank `GOLD_RK` strictly ahead of `SILVER_NEUT`):**
`S_cys = 1.5*rASA_apo + 1.5*out_dot + 0.015*theta_COM + 0.03*min(d_triad,25) + 0.03*min(d_tag,25) + 0.60*min(n_RK,2) + 0.30*min(n_STNQ,2) + (0.25*min(n_DE,2) if n_RK >= 1 else 0.0) - (0.35 if WT in {D,E} else 0.0) + (0.35 if DSSP_apo=='C' else 0.0)`

---

### 2.4 Re-Verified Benchmark Scores Across All 7 Real Structures (100% v2.1 Rules Active)

All numbers below were independently recomputed on `work` with every v2.1 fix active (explicit triad manifest, unrounded `ranking_scores.csv` selection, `d(Acid_O, Lys.NZ) <= 4.60 Å`, `n_host` 15 Å local COM, stripped `2B3P` `CD`/`ACY` keeping protein+`CRO`, `1HZH H+K+L+M+A+B` + CDR/FcRn `>= 10.0 Å` masks, full `Catcher+Tag` `n_cargo_holo`, `L = 7.0 / 9.5 / 12.0 / 14.0 Å`, top-level `apo` `<job>_model.cif`, and sidechain headgroups ONLY):

| Construct (`C/T` aa), Manifest Triad & Rank-1 Catalytic Pose | Triad `d(K-A)` / `d(Ac-K)` / `d(Ac-A)` | Intrinsic Stem `d_NC` (`pinch`) / `dot_N,C` / `h_min` | Best Genetic Term & 7-Site Docking (`C-H/Tot [f_open_func]`, `n_cargo_holo = C+T`) | True Headgroup `S49C` Single-Cys Result (`n_pass`, Top Picks, Headgroups) | Operational Tier, AF3 Loop Status & Honest Flags |
| :--- | :---: | :---: | :--- | :--- | :--- |
| **`4MLI` (`Spy001`)** (`83/12`, `C:31K/D:117D/C:77E`, crystal C/D) | `1.34` (cov) / `3.68` / `2.64` | `33.72` (`15.71`) / `-0.72, +0.84` / `-8.44` | **`N_term (D22)` [`L=7.0 Å`]:** Term `3/3` **`0/0 [12/12]`**; Loops `0/4` (`41–96` C–H clashes) | **`4 PASS`:** **`S49C`** (`GOLD_RK`, `K72, D48, S50`, `rA 0.59, out +0.55, dT 16.5, dC 5.9`), `S50C`, `K52C`, `E96C`. **`S59C` & `A42C` REJECTED!** | **`TERMINAL_3OF3_ONLY`** (Control: reproduces Keeble 2022 loop fail + Hentrich 2024 `S49C` pass / `S59C, A42C` fail) |
| **`Spy003`** (`116/16`, `A:34K/B:10D/A:80E`, `s202_0` `rs=0.9462` + top `apo`) | `2.60` / `3.59` / `2.48` | `42.96` (`22.37`) / `-0.48, -0.72` / `-13.07` | **`N_term (G1)` [`L=7.0 Å`]:** Term `3/3` **`0/0 [12/12]`**; Loops `0/4` (`99–188` C–H clashes) | **`1 PASS` (UNIQUE!):** **`S52C`** (`= 4MLI S49C`, `GOLD_RK`, `K75 7.0, D51 4.6, S53 6.6`, `rA 0.60, pL 97, out +0.51, dT 16.5, dC 4.5`). **`S62C` & `A45C` REJECTED!** | **`TERMINAL_3OF3_ONLY`** (Gold control: `S52C` is literally the sole passing Cys out of 116 residues!) |
| **`Dog`** (`107/23`, `A:12K/B:17N/A:73E`, `s202_4` `rs=0.9712` + top `apo`) | `2.83` / `4.47` / `2.85` *(10/10 pass `<=4.60`)* | `17.71` (**`8.10`**) / **`+0.96, +0.74`** / **`+2.97`** | **`N_term (G1)` [`L=7.0 Å`]:** **`7/7 ALL 0/0`** (`sfGFP_N/C/LpA, Halo, HC_C: 12/12`; `CH3: 8/12`; `CH1: 10/12`) | **`1 PASS` (UNIQUE!):** **`D95C`** (`GOLD_RK`, `K4 4.6, R99 6.4, D66 4.8, E97 6.5`, `rA 0.49, pL 96, out +0.77, dT 26.5, dC 7.6`). *(`N45C` rejected: acidic `D43` w/ `0 R/K`!)* | **`UNIVERSAL_7OF7_PASS`** (Gold universal loop positive control!) |
| **`bb06_panel_des_A74A__s06`** (`102/14`, `A:16K/B:6D/A:77E`, **`s101_1`** `rs=0.6199` + top `apo1x`) | **`3.19`** / `3.28` / `3.58` *(unique `1/5` pass; rejects `s3` `7.39` & `s4` `dEA=4.31`!)* | `12.44` (`6.82`) / **`+0.71, +0.93`** / **`+3.50`** *(fails `d_NC<=9.5`)* | **`N_term (M1)` / `C_term` [`L=7.0 Å`]:** **`7/7 ALL 0/0`** (`sfGFP_N/C/LpA, Halo, HC_C: 12/12`; `CH3: 7–8/12`; `CH1: 6/12`) | **`0 WT PASS`:** `T91C` (`rA 0.50, out +0.88`) fails acidic pKa guard (`E86 6.67 Å`, `0 R/K`); `S92C` `rA 0.41 < 0.45`; `E6C` shares helix H1 with `K16`. **Wave-4 Fix:** mutate `E86 -> K/R`! | **`RIGID_GEOM_ONLY_STEM_FAIL`** + **`AF3_LOOP_FAIL` (`ipsae_tag=0.000`, `0/10`)** → **N/C-term lead ONLY** until Wave-4 closes `d_NC <= 9.5 Å`, passes chimeric AF3 loops, & installs backside `R/K`! |
| **`bb06_rim_01_A74S__s02`** (`101/14`, `A:16K/B:6D/A:76E`, **`s101_2`** `rs=0.6277` + top `apo1x`) | **`3.07`** / `3.37` / `3.86` *(unique `1/5` pass; rejects `s3` `9.28`!)* | `9.86` (`5.48`) / `+0.90, +0.36` / **`+1.37`** *(fails `d_NC` & `dot_C`)* | **`N_term (S1)` [`L=7.0 Å`]:** **`7/7 ALL 0/0`** (`sfGFP_N/C, Halo, HC_C: 12/12`; `LpA: 11/12`; `CH3: 4/12`; `CH1: 8/12`) | **`0 WT PASS`:** `N47C` has **ZERO** polar/basic headgroups `<=7.5 Å` (`R46` is `9.35 Å`, `D48` `7.22 Å`) & `rA 0.449`; `A91C` `rA 0.447` + uncompensated `D90 (6.60 Å)`. **Wave-4 Fix:** engineer `R/K+S/T` pair at pos 47/91. | **`RIGID_GEOM_ONLY_STEM_FAIL`** + **`AF3_LOOP_FAIL` (`ipsae_tag=0.000`, `0/10`)** → **N/C-term lead ONLY** until Wave-4 loop maturation & Cys pocket engineering! |
| **`t5_r3_A0A0G3GTT5`** (`98/13`, `A:5K/B:9N/A:60E`, **`s202_0`** `rs=0.8596` + top `apo`) | `2.60` / `2.64` / `2.61` *(10/10 pass)* | `37.22` (`19.17`) / `+0.60, +0.48` / `-11.70` | **`C_term` [`gap=9.5, L=12.0`]:** Term `3/3` **`0/0`** (`sfGFP_N 12/12, sfGFP_C 8/12, IgG_HC_C 5/12`). **`N_term` FAILS** `sfGFP_N` (`0/2 [0/12]` at `L=12.0`). Loops `0/4` (`4–80` C–H) | **`0 WT PASS`:** `T27C` fails `apo rASA = 0.448 < 0.45` (on top-level `apo_model.cif`) and has `0 R/K` (only `N32: 3.4 Å`). | **`TERMINAL_3OF3_ONLY`** + **RED FLAGS:** **FAILS global `apo2x` domain-swap gate** (`ipTM` up to `0.38`, `4/10` domain-swap) & high CnaB `max_sym_TM = 0.741` (`3B2M`). Secondary backup ONLY pending monomerization! |
| **`t5_r8_A0A016QLI0_478`** (`106/13`, **`B:5K/A:88N/A:29D`**, **`s202_4`** `rs=0.8698` + top `apo`) | `2.83` / `2.43` / `2.39` *(10/10 pass; `ASP 29`!)* | `31.32` (`15.31`) / `-0.57, -0.11` / `-7.78` | **At `L=12.0 Å` (`C+T`): BOTH FAIL** (`C_term` `IgG_HC_C 1/12 < 3/12` due to Tag clash; `N_term` `sfGFP_N 0/2 [0/12]`). **At `L=14.0 Å` (`(GGS)4`):** **`C_term` PASSES `3/3` `0/0`** (`sfGFP_N 9/12, sfGFP_C 8/12, IgG_HC_C 5/12`; `N_term` still fails `sfGFP_N 2/12`). Loops `0/4` (`12–56` C–H) | **`3 PASS` (`2 GOLD_RK`):** **`E60C`** (`GOLD_RK`, `R68 6.6`, `DE=[]`, `rA 0.741, pL 96.7, out +0.78, dT 17.8, dC 10.0`), **`S50C`** (**PREFERRED charge-neutral `S->C` on `q_net=-3`**, `GOLD_RK`, `R79 4.5, D36 4.4, Q53 5.4`, `rA 0.463, pL 95.1, out +0.78, dT 13.3, dC 6.5`), `Q49C` (`SILVER_NEUT`). | **`TERMINAL_3OF3_GGS4`** + **RED FLAGS:** **FAILS global `apo2x` domain-swap gate** (`ipTM = 0.28`, `1/10` domain-swap) & high CnaB `max_sym_TM = 0.765` (`2X9Z`). Prefer `S50C` dye SKU or `C_term + (GGS)4` ONLY if monomerized! |

---

### 2.5 Implementation & Neon-Specified Real-Artifact Dry-Test Gate for `score_universal_exit_and_cys.py`

1. **CLI Interface (Requires Explicit Triad + BOTH `holo` AND `apo`):**
   `python3 scripts/wave4_binder_first/score_universal_exit_and_cys.py --input-manifest <json_with_holo_apo_and_triad> --ref-dir <DATA_ROOT>/peptide_tag/reference/structures --out-tsv <path> --out-json <path>`
2. **Required Output Fields per Candidate:**
   - Catalytic selection: `selected_holo_sample`, `selected_ranking_score`, `catalytic_pose_ok`, `d_lys_asx_A`, `d_acid_lys_A`, `d_acid_asx_A`, `acid_base_resname`
   - Intrinsic stem: `tag_d_nc_A`, `tag_d_pinch_A`, `dot_n_exit`, `dot_c_exit`, `host_halfspace_min_A`, `intrinsic_stem_pass`
   - Genetic exit (`N_term` & `C_term` using `G232` for `N_term` & `S2` for `C_term`, `2B3P` stripped of `CD`/`ACY`, `1HZH H+K+L+M+A+B` + CDR/FcRn masks, `n_cargo_holo = Catcher+Tag`): `d_min_A`, `theta_min_deg`, `psi_deg`, `t_dot_n`, `dock_7sites_L7p0`, `dock_7sites_L9p5`, `dock_7sites_L12p0`, `dock_7sites_L14p0` (each storing `n_ch`, `n_tot`, `f_open`, `f_open_func`, `min_d_cdr`, `min_d_fcrn`), `best_genetic_term`, `best_passing_L_A`, `exit_tier`, `af3_chimeric_loop_status`
   - Single-Cys (`apo` `<job>_model.cif` for `rASA/pLDDT/DSSP`, selected `holo` for 3D vectors/distances, headgroups ONLY, `>= 3/12` open-azimuth `6.0 Å` dye-host clearance): `wt_n_cys_catcher`, `wt_n_cys_tag`, `cys_n_pass`, `cys_n_gold_rk`, `cys_top1_res`, `cys_top1_tier`, `cys_top1_score`, `cys_top1_metrics` (`rASA_apo, pLDDT_apo, out_dot, d_triad_cys, d_tag_cys, theta_com, dssp_sse_apo, rk_headgroups, de_headgroups, stnq_headgroups, dye65_d_self, dye65_min_d_host, dye65_min_open_az`), `cys_top3_list`.
3. **Mandatory Neon-Specified Real-Artifact Dry-Test Assertions (ALL 6 MUST PASS on `work` before Wave-4 production scoring):**
   1. **`4MLI` (`C:31K/D:117D/C:77E`) & `Spy003` (`A:34K/B:10D/A:80E`):** `exit_tier == "TERMINAL_3OF3_ONLY"`, `best_genetic_term == "N_term"` (`3/3` terminal `0/0 [12/12]` at `L = 7.0 Å`, `4/4` loops `>= 40` C–H clashes); **`4MLI S49C` PASSES (`GOLD_RK`)**, **`Spy003 S52C` is the UNIQUE PASS (`cys_n_pass == 1`, `cys_top1_res == "S52C"`)**; **`4MLI S59C/A42C` & `Spy003 S62C/A45C` REJECTED**.
   2. **`Dog` (`A:12K/B:17N/A:73E`):** `10/10` AF3 samples pass catalytic triad filter (`d_acid_lys_A <= 4.60 Å`), selects `seed-202_sample-4` (`d_KA = 2.83, d_AK = 4.47, d_AA = 2.85`); `intrinsic_stem_pass == True` (`d_pinch == 8.10 <= 9.0`), `exit_tier == "UNIVERSAL_7OF7_PASS"`, `best_genetic_term == "N_term"` (`7/7` `0/0`, `IgG_CH3 f_open_func == 8/12`, `IgG_CH1 f_open_func == 10/12` at `L = 7.0 Å`), **`cys_n_pass == 1`, `cys_top1_res == "D95C"` (`GOLD_RK`)** and **`N45C` REJECTED** (acidic pKa guard).
   3. **`bb06_panel_des_A74A__s06` (`A:16K/B:6D/A:77E`):** Must automatically reject dead `seed-101_sample-3` (`d_KA = 7.39 Å`) AND non-catalytic `seed-101_sample-4` (`d(E77, D6) = 4.31 Å > 4.20`) and select unique catalytic **`seed-101_sample-1`** (`d_KA = 3.19, d_AK = 3.28, d_AA = 3.58 Å`); `7/7` rigid-body `0/0 [>= 6/12]` at `L = 7.0 Å`, `intrinsic_stem_pass == False` (`d_NC = 12.44 > 9.5`), `exit_tier == "RIGID_GEOM_ONLY_STEM_FAIL"`; **`cys_n_pass == 0`** (`T91C` rejected by `E86 6.67 Å` acidic pKa guard; `E6C` rejected by catalytic helix H1 SSE isolation).
   4. **`bb06_rim_01_A74S__s02` (`A:16K/B:6D/A:76E`):** Must reject dead `sample-0/1/3/4` and select unique catalytic **`seed-101_sample-2`** (`d_KA = 3.07, d_AK = 3.37, d_AA = 3.86 Å`); `7/7` rigid-body `0/0 [>= 4/12]` at `L = 7.0 Å` (`N_term`), `intrinsic_stem_pass == False` (`d_NC = 9.86, dot_C = +0.36`), `exit_tier == "RIGID_GEOM_ONLY_STEM_FAIL"`; **`cys_n_pass == 0`** (`N47C` rejected for `0` polar/basic headgroups; `A91C` rejected for `apo rASA = 0.447 < 0.45` & `D90 6.60 Å`).
   5. **`t5_r3_A0A0G3GTT5` (`A:5K/B:9N/A:60E`):** Must select unrounded rank-1 **`seed-202_sample-0`** (`rs = 0.8596`, `d_KA = 2.60, d_AK = 2.64, d_AA = 2.61 Å`); `exit_tier == "TERMINAL_3OF3_ONLY"`, **`best_genetic_term == "C_term"`** (`3/3` terminal `0/0` at `gap_term = 9.5 Å, L = 12.0 Å`: `sfGFP_N == 12/12, sfGFP_C == 8/12, IgG_HC_C == 5/12`; assert `N_term` fails `sfGFP_N` with `f_open_func == 0/12` at `L = 12.0 Å`, and `4/4` loops fail `0/12`); **`cys_n_pass == 0`** (`T27C` rejected for `apo rASA = 0.448 < 0.45` on top-level `t5_r3_A0A0G3GTT5_apo_model.cif` and `0 R/K`).
   6. **`t5_r8_A0A016QLI0_478` (`B:5K/A:88N/A:29D` — verifies `ASP` acid/base + Tag-Lys support!):** Must select unrounded rank-1 **`seed-202_sample-4`** (`rs = 0.8698`, `d_KA = 2.83, d_AK = 2.43, d_AA = 2.39 Å`); with full `Catcher+Tag` `n_cargo_holo`, assert at **`L = 12.0 Å`** that **`C_term` FAILS `IgG_HC_C` (`f_open_func == 1/12 < 3/12`)** AND **`N_term` FAILS `sfGFP_N` (`f_open_func == 0/12`)**; assert at **`L = 14.0 Å` (`(GGS)4`)** that **`exit_tier == "TERMINAL_3OF3_GGS4"`**, **`best_genetic_term == "C_term"`** (`sfGFP_N == 9/12, sfGFP_C == 8/12, IgG_HC_C == 5/12`, while `N_term` still fails `sfGFP_N == 2/12 < 3/12`); assert **`S50C` and `E60C` BOTH PASS as `GOLD_RK`** (`cys_n_gold_rk == 2`, `cys_n_pass == 3` with `Q49C` `SILVER_NEUT`).
