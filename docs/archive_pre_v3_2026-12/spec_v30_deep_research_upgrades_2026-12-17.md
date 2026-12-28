# Specification — Deep Research v3.0 Pipeline Upgrades & Pre-Order Parity Sprint (`2026-12-17`)

**Author:** `scientist-16` (`gemini-4-neon-high`)  
**Basis:** Audited Deep Research verdicts [`verdict_sec01..05.md`](file://<CONTROL_ROOT>/peptide_tag/docs/deep_research_audit_2026-12-17/) + `w8_rescue_af3` Gate-2 forensics (`#750`) + PI `GO` directive (`#751`).  
**Governance:** All code edits implemented by `coder` MUST pass **Section 4 Neon-Specified Real-Artifact Dry Tests** AND Gate-1 (`auditor`) + Gate-2 (`scientist`) before launching `Wave-9` (`1,024` backbones) or production Stage-1A v3.0.

---

## 1. `Wave-9` Sequence Design Upgrades (`build_w8_unmined_af3_manifest.py` & `build_wave9_af3_manifest.py`)

Target files: `scripts/r1_final_sprints/build_w8_unmined_af3_manifest.py` (for any re-runs / template) and new `scripts/r1_final_sprints/build_wave9_af3_manifest.py` (do NOT alter `run_track3b_wave9_rfd4.py` backbone diffusion geometry).

1. **`SolubleMPNN` Sampling Temperature -> `T = 0.25`:**
   - Replace `T = 0.10` (`8@0.10 + 4@0.15` at `build_w8_unmined_af3_manifest.py:96–98`) with **`T = 0.25`** (e.g., `2` batches × `16` at `T = 0.25`, or `8@T=0.25 + 4@T=0.20`). Rationale: `T = 0.10` drove `30.2–38.8% K+E` and `0.0% Arg` across `5/5` active de novo leads (`ToxSynFilter` ~30% *E. coli* toxicity regime vs `13.3–15.0% K+E, 1.7–4.7% Arg` in natural Catchers).
2. **`ToxSynFilter` Compositional Gate (Catcher Chain A, Pre-AF3 Hard Filter):**
   - **Hard reject before Rosetta/AF3:** `ke_pct = 100 * (cseq.count("K") + cseq.count("E")) / len(cseq) >= 30.0` OR `arg_pct = 100 * cseq.count("R") / len(cseq) < 2.0`.
   - **Ranking preference target:** prioritize **`ke_pct <= 26.0%`** and **`arg_count >= 2`** (`arg_pct >= 2.0%`), alongside existing `5.5 / 6.8 Å` forward `CB`-cone `CHDEKRSNTQYW` triad-spectator ban (`build_w8_rescue_af3_manifest.py:54–89`), `0-Cys`, `0` N-glycan, `0` furin, `0` `DG@Asp`, `0` `NG@Tag`, `qC * qT < 0`, and FTO `< 30%` Catcher / `< 35%` Tag.
3. **Ban Unverified Pre-AF3 Fixed-Backbone Interface Packing Polish:**
   - Per `#750` (`pol_s4`/`pol_s7` flooded `3D-RISM = 1.46 / 5.15` and broke `AIMNet2`/catalytic geometry post-AF3), do **NOT** run multi-mutation interface-only Rosetta packing polish without full post-AF3 `3D-RISM` + `AIMNet2` re-gating. Reserve sequence polishing for non-cleft solvent-exposed surface residues (`d_to_tag > 8.0 Å`, `d_to_triad > 10.0 Å`) to fix `K+E%` / `Arg%` (`K->R`, `E->Q/N/T/D`).
4. **Multi-Scramble Decoy Hygiene:**
   - Keep deterministic `sel_tag_scr_v2` in Stage-1A, and for any finalist with `scr_v2 >= 0.25` (like `w8_L104_48_s5_Y66F` on `SEDIAKAKVITMKI`), evaluate `3` independent scrambles (`seeds=[42, 137, 271]`, rejecting scrambles with `>= 4` identical positions to WT Tag) before making a specificity verdict.

---

## 2. `Stage-1A v3.0` Scoring & Gating Upgrades

Target files: `scripts/r2_calibration/run_af3_controls_r2.py`, `scripts/r1_final_sprints/score_sprint1_stage1.py`, `scripts/r1_final_sprints/score_v21_pipeline.py`, `scripts/r1_final_sprints/run_stage1a_v21_batch.py`, `scripts/r2_calibration/run_cloud_md_r2.py`.

### 2.1 Directional `ipSAE` + Size-Invariant `Pinc` (`run_af3_controls_r2.py:421–461`, `score_sprint1_stage1.py`, `run_stage1a_v21_batch.py`)
- Add `compute_dunbrack_ipsae_directional(pae, token_chain_ids, cutoff=10.0) -> dict[str, float]` returning:
  - `ipsae_C2T` (`A -> B`, Catcher-to-Tag), `ipsae_T2C` (`B -> A`, Tag-to-Catcher),
  - `ipsae_min = min(ipsae_C2T, ipsae_T2C)`, `ipsae_max = max(ipsae_C2T, ipsae_T2C)`.
- Keep existing `compute_dunbrack_ipsae(...)` returning `ipsae_max` for backwards compatibility while logging all 4 fields + `seed_sd` (SD across the `3` seed means, separate from `model_sd` across all `15` models) in `evaluate_af3_dir_metrics` and `run_stage1a_v21_batch.py`.
- Add `compute_pinc(conf_json_path, model_cif_path)` implementing **Badonyi & Toth-Petroczy (`PMC13488364`, *Protein Sci.* 2026)** size-invariant `Pinc` from AF3 `pae` / `contact_probs` over predicted interface residue pairs (`d_CB <= 8.0 Å` or `contact_probs >= 0.50`, calibrated on `N = 23` controls before any hard cutoff).
- **Calibrated `ipSAE_min` Floor (CRITICAL):** Set **`ipsae_min >= 0.22`** (anchored to `ctl_spy003 = 0.217–0.222`, decoys `<= 0.04`) alongside `ipsae_max >= 0.60`. **NEVER** use `ipSAE_min > 0.61` (refuted in `verdict_sec01/02/04/05`: `d0 = 1.0 Å` clamp for `L_tag < 27` yields `0/8 = 0%` sensitivity on all real published Catcher controls!).

### 2.2 Pillar 0b Upgrade — `preformed_core_bb_hb >= 7` (`score_v21_pipeline.py:164–245`)
- Inside `compute_pillar0b_apo1x_deltagap(apo1x_pred_dir, holo_top1_cif, triad_catcher_res)`:
  - Define `holo_nonlocal_hb = {(i, j) in _backbone_hb_pairs(holo_top1_cif, "A", core_res) | abs(i - j) >= 5}` (backbone `N–O <= 3.5 Å`, `|i - j| >= 5`, both residues in `holo pLDDT >= 75.0`).
  - For each `apo1x` model `mc`: let `apo_hi_res = {r for r, pl in plddt.items() if pl >= 75.0}`, compute `apo_nonlocal_hb = {(i, j) in _backbone_hb_pairs(mc, "A", apo_hi_res) | abs(i - j) >= 5}`, and record **`preformed_core_bb_hb = len(apo_nonlocal_hb & holo_nonlocal_hb)`**.
  - Return `preformed_core_bb_hb_med` (median across all `apo1x` models) and require **`preformed_core_bb_hb >= 7`** inside `ok_m` (for `0-MSA` de novo designs — separates rock-solid cores like `Spy003` / `w8_L104_Y66F` [`29`] from thin-core/flap designs like `w7_L98` [`6`]). Log as `p0b_core_bbhb_med` in `run_stage1a_v21_batch.py`.

### 2.3 Pillar 0 Developability Wiring (`score_v21_pipeline.py` & `run_stage1a_v21_batch.py`)
- Import and reuse already-implemented helpers from `scripts/xval_sota/run_p3_solpatch_xval.py` (`compute_camsol_min7`, `_score_single_structure` on `holo` top-1 Chain A + cleft mask from `get_cleft_resseqs`, with `apbs=False` fast DH-only mode so runtime stays `< 2 s`/catcher CPU):
  - **`ke_pct` & `arg_pct`** (Catcher Chain A): hard gate (`ke_pct < 30.0` & `arg_pct >= 2.0`) for Wave-9 (`--strict-toxsyn`), soft flag (`toxsyn_flag`) for legacy leads (`bb08`, `w7_L98`, `w8_L104_Y66F`).
  - **`CamSol_min7`** (currently `null` on all leads — log unconditionally; soft warning if `< -1.0`).
  - **`dh_max_neg_patch_A2`** (keep `<= 600 Å²` super-acidic guard).
  - **`dh_max_pos_patch_A2` (PPC)** (log unconditionally; soft warning if `> 250 Å²`, catching cationic patches like `az21 = 366.1 Å²` vs `Spy003/res3 = 0.0 Å²`).
  - **`A3D_noncleft_max` / static `SAP`** (log unconditionally; soft warning if `A3D_noncleft_max > 1.5`).

### 2.4 Pillar 2 Rosetta Cleanup (`score_v21_pipeline.py:328–339`)
- **DELETE** the post-hoc `L_tag <= 13` borderline carving at `score_v21_pipeline.py:329` (`borderline_review` -> always `False` / removed; `0` positive controls in `[-65, -55]`, `Spearman(dSASA, L_tag) = -0.042`).
- Keep uniform β-sandwich Tier-1 (`tier1_pass`: `dG_separated <= -65.0`, `ia_packstat >= 0.675`, `sc_value >= 0.755`).
- Add explicit fold-stratified Stage-1A Pareto triage flag **`p2_helical_triage`** for α-helical de novo Catchers (CATH `3.10.x` / `< 25%` DSSP β-strand): `dG_separated <= -65.0`, `ia_packstat >= 0.60`, `sc_value >= 0.72` — strictly gated downstream by `3D-RISM <= 0.65` AND explicit-solvent TI-MD `wat4 <= 0.20` (so `w7_L98`-class dry winners pass Stage-1A while `w7_L106`-class wet cavities still fail `3D-RISM`/TI-MD).

### 2.5 Pillar 3a — 3-Seed Averaged `PROPKA3` + Coupled `Lys–Asp` Dyad + Over-Burial Flag (`score_v21_pipeline.py:382–437`)
- Add `run_propka_3seed_v30(holo_pred_dir, lys_ref, asx_ref, acid_ref, chem, tmp_dir, uid, seeds=(101, 202, 303))`:
  - Run `run_propka_v21` on the best-ranked CIF of each of the `3` AF3 seeds (`seed-101/202/303`), matching `run_rosetta_ia_3seed_v21`.
  - **Coupled `Lys–Asp` Dyad Fix (resolving `#750` PROPKA3 label-swap artifact):** On each seed for `chem == "Lys-Asp"`, compute `pka_dyad_high = max(pka_acid, pka_asx)` and `pka_dyad_low = min(pka_acid, pka_asx)` (because PROPKA3 arbitrarily swaps `*`-coupled `GLU`/`ASP` proton assignment by `~5.5 pKa` units on `0.2 Å` coordinate shifts, proven on `w8_L104_48_s5_Y66F` `s101/s303` vs `s202` and `Y66V`).
  - Aggregate via **3-seed median** (`pka_dyad_high_med`, `pka_dyad_low_med`, `pka_acid_med`, `pka_lys_med`, `intA_med`, `cycA_med`, plus `pka_acid_span = max - min` across seeds).
  - **Gate (`Lys–Asp`):** `pka_dyad_high_med >= 6.5` (Glu) / `5.8` (Asp), `pka_dyad_low_med <= 5.5` (confirming single protonation across PBS `pH 5.5–8.0`), `cycA_med <= 3.8`, `intA_med >= 5.5`, and `pka_lys_med - pka_dyad_high_med <= 3.5`. (`Lys–Asn` unchanged: 3-seed median `pka_acid_med >= 6.5/5.8`, `shift >= +2.0`, `pka_lys_med <= 8.5`, `dpka <= 2.5`.)
  - **Over-Burial Escalation Flag (`pka_overburied_flag`, SOFT):** Set `True` whenever `pka_dyad_high_med > 8.5` OR `int_pka_acid_med > 8.5` OR (`chem == "Lys-Asp"` and `cycA_med < 1.0`). Does NOT hard-kill Stage-1A, but mandates MD-ensemble PROPKA3 / CpHMD check on finalists before Round 1 ordering (all `8/8` natural positive controls sit in `[6.85, 7.81]`).

### 2.6 Demote Vacuum `AIMNet2 Check A` to Soft Diagnostic (`run_stage1a_v21_batch.py:113`)
- Change `p3a_ok = bool(pk.get("propka_v21_pass", False) and am.get("checkA_pass", False) and cc.get("cat_comp_ok", False))` to:
  - **`p3a_ok = bool(pk.get("propka_v30_pass", False) and cc.get("cat_comp_ok", False))`**
- Continue running `run_aimnet2_v21` and logging `am_ok`, `am_d_ek`, `am_d_ehk`, `am_dE_PT` as **soft diagnostic flags** (`aimnet_soft_flag`), eliminating false vetoes on MD-passing hits (`A0A9X2H4H0_402` `d_ek = 2.615 Å`).

### 2.7 Remove Silent `4.0 amu` Apo HMR Default (`run_cloud_md_r2.py:1550–1556`)
- Change line `1555` from `hmr_mass = None if is_ti else 4.0 * unit.amu` to **`hmr_mass = None`** (requiring explicit `--hmr 4.0`), and line `1550` default `prod_dt_fs = 1.0 if is_ti else 2.0` when `hmr_mass is None`.

---

## 3. Compact Pre-Order Parity & Orthogonal Validation Sprint

Standard **6 Cluster Anchors** (covering all 6 independent fold/chemistry lineages in `N = 23`):
1. `ctl_spy003` (`FbaB/Spy`, `Lys–Asp`, GOOD `5.5e5 M^-1 s^-1`)
2. `ctl_spy001_e77d` (`FbaB/Spy`, `Lys–Asp`, BAD_Cat)
3. `ctl_dog` (`RrgA D4`, `Lys–Asn`, GOOD)
4. `ctl_snoop` (`RrgA D4`, `Lys–Asn`, MID)
5. `ctl_sdy_dang_short` (`Sdy`, `Lys–Asp`, MID/weak)
6. `ctl_dnipb2_split` (Baker de novo, `Lys–Asn` / `Lys–Asp` BAD_Cat + hexamer)

*(Plus `ctl_3phs` & `ctl_3kptN` `apo1x` ONLY in Sprint C3 for `0-MSA` solubility calibration.)*

| Sprint | Hardware & Est. Cost | Exact Scope | Pass / Go-No-Go Criterion |
|---|---|---|---|
| **C1. Post-Patch (`94edf51` + pure-`syn` `GLH.HE2`) `2 ns` TI Parity** | **Colab `L4` fleet** (or `cloud:0,1`), `24` runs (~`2.5 GPU-h`) | `3 × 2 ns` (`dt=1.0 fs`, no-HMR, pure-`syn` `GLH.HE2`) on the `6` anchors (`18` runs) + **`bb08 res3` & `az21` `rep1/2/3`** (`6` runs) | `|Δd_glu_leave| <= 0.30 Å` vs pre-patch on `ctl_spy003`/`ctl_dog`/`ctl_snoop`; `0` binary verdict flips across `6` anchors; `>= 2/3` PASS (`d_leave <= 3.25 Å, wat4 <= 0.20`) on `bb08 res3` & `az21`. |
| **C2. Track 1 Rosetta Parity** | `work` CPU (`~10 min`) | `run_rosetta_ia_3seed_v21` (`FastRelax` + `-packstat::oversample 100`) on `bb08 res3_D41S_K43E_0cys` & `az21_dc3_E78Q_0cys` | Record apples-to-apples 3-seed `dG`, `packstat`, `sc_value` alongside Tracks 2–3. |
| **C3. `0-MSA` AF3 Anchor Calibration** | `work:0` A100 (`~15–20 min`) | `0-MSA` 3-seed AF3 (`holo`, `apo1x`, `apo2x`, `sel_tag_scr_v2`) on the `6` anchors + `apo1x` on `ctl_3phs`, `ctl_3kptN` (`26` tiny JSONs) | Quantify exact `MSA -> 0-MSA` shift on `ipsae_min`, `ipsae_max`, `Pinc`, `p0b_core_bbhb`, and `scr_v2` decoy baselines; keep `0-MSA` and `paired-MSA` regimes separated. |
| **C4. Orthogonal `Boltz-2` Co-Folding Gate** | `work:0` A100 (`~2–3 GPU-h`) | Installed `Boltz-2` (`<DATA_ROOT>/pd/{tools,weights}/boltz2`, 3 seeds, `0-MSA` de novo / `MSA` natural) on `6` anchors + all Round 1 finalists (`bb08 res3/az21`, `w7_L98`, `w8_L104_Y66F`, `A0A9X2H4H0_402`, `E6MHV8_500`, Wave-9 winners): cognate `holo` + `3` decoys (`scr_v2`, `SpyTag003`, `DogTag`) + `sfGFP` N/C cargo + `apo4x/6x` oligomer check | **Catcher-aligned Tag CA-RMSD vs AF3 `<= 2.5 Å`** AND Boltz-2 `ipsae_min` / `ipTM` cleanly beats decoys (explicitly adjudicating `Sprint 1` Chai-1's `16.21 Å` Tag shift on `bb08 res3`!). |
| **C5. Prospective v3.0 Statistical Freeze** | `work` CPU (`~10 min`) | 6-lineage & 8-cluster 2,000-draw bootstrap 95% CIs + LOCO on `N = 23` (`v21_net_reliability_k2.json` + new `ipsae_min`/`Pinc`/`pka_dyad`) | Commit frozen `v3.0` thresholds to git **before** scoring `Wave-9` (`1,024` backbones). |

---

## 4. Mandatory Neon-Specified Real-Artifact Dry Tests (Required Before Production Launch)

`Coder` MUST execute these exact tests on real on-disk artifacts on `work` and return raw measured numbers to `auditor` + `scientist` **before** merging or running Wave-9 / Stage-1A v3.0:

1. **Directional `ipSAE` & `Pinc` (`run_af3_controls_r2.py` + `score_sprint1_stage1.py`):**
   - Run on real `xval_tier1/af3_preds/af3_holo_spy003` (`116/16`) and `runs/w8_rescue_af3_2026-12-17/af3_preds/w8_l104_48_s5_y66f__holo` (`104/14`).
   - **Pass assertions:**
     - `ctl_spy003`: `0.20 <= ipsae_min <= 0.25`, `0.62 <= ipsae_max <= 0.68`, `ipsae_min < ipsae_max`, `pinc` finite in `(0, 1]`.
     - `w8_L104_48_s5_Y66F`: `0.38 <= ipsae_min <= 0.43`, `0.86 <= ipsae_max <= 0.91`, `seed_sd` finite & `<= model_sd` (or exact 3-seed SD reported cleanly).
2. **`preformed_core_bb_hb` (`score_v21_pipeline.py`):**
   - Run `compute_pillar0b_apo1x_deltagap` on real `w7_L98_310x_1_s4` (`apo1x` vs `holo`) and `w8_L104_48_s5_Y66F` (`apo1x` vs `holo`).
   - **Pass assertions:** `w8_L104_48_s5_Y66F` `preformed_core_bb_hb_med >= 20` (`PASS >= 7`); `w7_L98_310x_1_s4` `preformed_core_bb_hb_med` reported accurately (verifying flap-sensitive low count vs rigid core).
3. **3-Seed `PROPKA3` Coupled Dyad + Over-Burial Flag (`score_v21_pipeline.py`):**
   - Run `run_propka_3seed_v30` on real `ctl_spy003`, `w8_L104_48_s5_Y66F`, and `w7_L98_310x_1_s4`.
   - **Pass assertions:**
     - `ctl_spy003`: `6.5 <= pka_dyad_high_med <= 7.8`, `propka_v30_pass == True`, **`pka_overburied_flag == False`**.
     - `w8_L104_48_s5_Y66F`: **`pka_dyad_high_med >= 8.5`** (fixing the `4.501` single-seed label-swap bug!), `pka_dyad_low_med <= 5.0`, `propka_v30_pass == True`, **`pka_overburied_flag == True`**.
     - `w7_L98_310x_1_s4`: `pka_dyad_high_med >= 8.5`, **`pka_overburied_flag == True`**.
4. **Pillar 0 Developability + `L_tag <= 13` Removal + Soft `AIMNet2` (`score_v21_pipeline.py` + `run_stage1a_v21_batch.py`):**
   - Run on real `bb08_az21`, `ctl_spy003`, `A0A9X2H4H0_402`, and synthetic `L_tag = 13, dG = -60.0` input:
   - **Pass assertions:**
     - `ctl_spy003`: `ke_pct < 20.0`, `arg_pct >= 2.0`, `CamSol_min7` finite (non-null!), `dh_max_pos_patch_A2 < 50.0`.
     - `bb08_az21`: `ke_pct > 30.0`, `arg_pct == 0.0`, `dh_max_pos_patch_A2 >= 250.0` (catches positive patch!).
     - `A0A9X2H4H0_402`: `p3a_ok == True` even when `am_ok == False` (`aimnet_soft_flag == True`).
     - `L_tag = 13, dG = -60.0, sc = 0.78, pack = 0.70`: `tier1_pass == False` AND no `borderline_review` bypass (`p2_ok == False`).
5. **Wave-9 `SolubleMPNN` `T = 0.25` + `ToxSynFilter` Gate (`build_wave9_af3_manifest.py`):**
   - Dry-run on `1` real Wave-8 backbone (`prep_pdbs` CIF): assert `100%` of retained designs satisfy `ke_pct < 30.0` and `arg_pct >= 2.0`, `0-Cys`, `0` triad-shell `CHDEKRSNTQYW` spectators, and `>= 1` valid sequence passes at `T = 0.25`.
6. **Apo HMR Default Guard (`run_cloud_md_r2.py`):**
   - Dry-run `parse_args` / setup check for an `apo` spec with `--hmr` omitted: assert `hmr_mass is None` and `prod_dt_fs == 2.0`.
