# Sprint 3 Multi-Scaffold De Novo Diversity Specification & Fast Screening Funnel

**Date:** `2026-12-16`  
**Author:** `scientist-3` (`gemini-4-neon-high`)  
**Trigger:** PI Directive (`#105` / `#109`): eliminate single-fold `bb08` monoculture risk, replace premature Stage 1B `sfGFP`/`MBP` host-fusion screening with a `<0.01 s` CPU geometric exit-cone clash filter (moving multi-host `AF3` strictly to the Final Pre-Order Gate), and pair Track 3A rescue + Track 3B fresh linear-strand/ultra-mini de novo generation with exhaustive CPU-mined natural `Lys–Asp` splits.  
**Upstream Authorities:** [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) · [`sprint1_2_v2_biophysical_spec_2026-12-16.md`](file://<HOME>/protein-design/peptide_tag/docs/sprint1_2_v2_biophysical_spec_2026-12-16.md) · [`tier1_host_integrity.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_optionA/tier1_af3/tier1_host_integrity.tsv) · [`summary_wave5b_v51.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave5b_v51/summary_wave5b_v51.tsv) · [`summary_wave4c_v43.tsv`](file://<HOME>/protein-design/peptide_tag/results/wave4c_v43/summary_wave4c_v43.tsv).

---

## 0. Hard Project Guardrails (Non-Negotiable Across All Sprint 3 Code)

1. **`100%` `0-Cys` General Tag–Catcher:** `cys_count == 0` on 100% of Catchers and Tags. Zero engineered Cys dye-handles (`C_SEQ_PROB_CYS: 0.0` in all `RFD4` YAMLs; `omit_AA: "C"` in all `SolubleMPNN`/`LigandMPNN` calls).
2. **`0-DLL4` Blind Firewall:** Zero references to `DLL4`, `C3`, or trimer hosts anywhere in `scripts/r1_final_sprints/sprint3_*`.
3. **Sequence Hygiene Invariants:** `0` `N-X-[ST]` (`X != P`), `0` canonical furin `R.[KR]R`, `0` linker-junction `R..R` (`±6 aa`), mandatory `GSG` spacer before any `HHHHHH` (`...GSGHHHHHH`), FTO `< 30%` global & `< 45%` 20-aa sliding-window identity against all known/patented Catchers (`Spy/CnaB2`, `Snoop/RrgA`, `Dog`, `Sdy`, `R2`, `Lemon`, `Jo/In`, `SpaA/FctB/BcpA`).
4. **Lean Funnel Law (`#88` + `#104`/`#109`):**
   - **ZERO `Chai-1`** in Stage 1 screening (`#88`).
   - **ZERO premature `sfGFP`/`MBP` Stage 1B AF3** during screening — replace with the `<0.01 s` CPU geometric exit-cone filter (Section 1) and run calibrated multi-host `sfGFP`/`MBP`/`C_his6` AF3 **ONLY** on the final `top ~10–15` Stage 2/3 finalists before wet-lab ordering.
   - **ZERO Rosetta `BUNS`/`delta_unsatHbonds`** in any score output (`PackStat`, `sc_value`, `dG_sep_dSASAx100`, `dSASA_hphobic_frac`, `DH150mM` interface electrostatics ONLY).
5. **Compute Lane Split:**
   - **`RFD4` (`rfd4-generate`) & `SolubleMPNN`/`LigandMPNN`:** `work:0` A100 (`<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate`, `<DATA_ROOT>/pd/tools/LigandMPNN/run.py`) once Sprint 1 finishes (~`15:05 CST`).
   - **`AF3` & `OpenMM` MD:** `cloud` `4× RTX 4090` + `work:0` A100 + Colab `G4`/`A100` (ZERO Colab `L4`, `T4`, `H100`; ZERO compute on `<WORKSTATION>`).
   - **CPU Triage / Physics (`192` vCPUs):** `work` CPU ONLY (`CUDA_VISIBLE_DEVICES=""`).

---

## 1. `<0.01 s` CPU Geometric Exit-Cone Clash Filter & Calibrated Final Host Gate

### 1.1 Fast Screening Exit-Cone Filter (Runs on Every Bare `AF3` Holo CIF in Stage 1)
Computed directly from Chain A (`Catcher`) and Chain B (`Tag`) heavy-atom coordinates (`<0.01 s` per CIF):

1. **Tag N-term & C-term Termini Exit Cones (Linear-Strand & Hairpin Termini Compatibility):**
   - Let $p_N = \text{CA}(B_1)$, $p_C = \text{CA}(B_{L_T})$, and $O_C = \text{mean}(\text{CA}(\text{Chain A}))$ (Catcher centroid).
   - Define local outward exit directions:
     - **N-terminal exit vector:** $\hat{u}_N = \text{unit}\big(0.6 \cdot \text{unit}(\text{CA}(B_1) - \text{CA}(B_2)) + 0.4 \cdot \text{unit}(p_N - O_C)\big)$ (for linear strands, aligned with the N-terminal chain extension away from the Catcher core).
     - **C-terminal exit vector:** $\hat{u}_C = \text{unit}\big(0.6 \cdot \text{unit}(\text{CA}(B_{L_T}) - \text{CA}(B_{L_T-1})) + 0.4 \cdot \text{unit}(p_C - O_C)\big)$.
     - **Dual-stem hairpin exit vector (if $d(\text{N}_1, \text{C}_{L_T}) \le 6.5\text{ Å}$):** $\hat{u}_{\text{stem}} = \text{unit}(\tfrac{1}{2}(p_N + p_C) - O_C)$.
   - **Cone Clearance Metric (`cone_hits_N`, `cone_hits_C`):** Count Catcher heavy atoms $x_i \in \text{Chain A}$ satisfying projection $t = (x_i - p_{\text{term}}) \cdot \hat{u} \in (1.5, 18.0]\text{ Å}$ and half-angle $\arccos(t / \|x_i - p_{\text{term}}\|) \le 45^\circ$.
   - **Steric Clearance Sphere (`min_term_clear_A`):** Minimum distance from $p_{\text{term}} + 4.5\,\hat{u}$ (virtual first cargo residue $\text{C}\alpha$ after a `GSG` spacer) to any Catcher heavy atom.
   - **Stage 1 PASS Gate (Termini-Ready):**
     - At least ONE terminus (`N` or `C`) MUST satisfy `cone_hits == 0` AND `min_term_clear_A >= 5.0 Å` (for **single optimal Round 1 terminus**);
     - **Preferred Dual-Terminus Bonus (`dual_end_clear == True`):** BOTH `cone_hits_N <= 2` AND `cone_hits_C <= 2` AND both `min_term_clear_A >= 4.5 Å` (guarantees N-term AND C-term compatibility without folding a single `MBP`!).
     - **Catcher Cargo-Exit Backside Vector (`catcher_exit_angle_deg`):** Angle between Catcher N/C-terminus vector $\text{unit}(p_{C\text{-exit}} - O_C)$ and Tag centroid vector $\text{unit}(O_T - O_C)$ MUST be `>= 90°` (at least one Catcher terminus on the backside/radial face opposite the Tag cleft so ONE universal Catcher supports cargo fusion without steric clash!).

### 1.2 Final Pre-Order Multi-Host `AF3` Gate (Top `~10–15` Finalists ONLY — After Stage 2/3 MD)
- Run `sfGFP_N`, `sfGFP_C`, `sfGFP_C_his6`, `MBP_N`, `MBP_C` (`3–5` seeds) **strictly on the final `10–15` Stage 2/3 MD survivors** to catch non-geometric failure modes (`nontag_ipSAE <= 0.05` sticky host hijack, Arm-2 ejection / register shift, `GSG-HHHHHH` rim curl-back).
- **Required Calibration Fix to `score_host_cif` (from `#107` audit of `tier1_host_integrity.tsv`):** `ctl_spy003` itself gets `host_core_rmsd_A = 4.05 Å` on `MBP_N` due to MBP inter-domain hinge breathing (`N-lobe` res `1–109, 264–309` vs `C-lobe` res `114–258, 316–370`) and `max_host_strand_CA_disp_A = 5.36–12.88 Å` on flexible terminal residues (`sfGFP` `1–4` / `230–238`). Therefore, for terminal fusions:
  - Compute `host_core_rmsd_A` over the **structured globular core (or MBP lobe-aligned per-domain core)** excluding the 5 terminal flexible residues (`<= 1.5 Å`),
  - Keep `nontag_ipSAE <= 0.05`, preserved catalytic triad (`d_nz_cg <= 4.0 Å`), `0` Tag register shift / Arm-2 ejection, and `0` His6-to-triad intrusion (`d(His6, triad) >= 8.0 Å`) as the hard Final Pre-Order gates.

---

## 2. Track 3A — Immediate Rescue of 3 Verified Non-`bb08` De Novo Folds on Disk (`<2 h`)

All 3 scaffolds below are **already `0-Cys`, `0-Nglyc`, balanced charge (`q = -10` to `-13`), with verified CIFs on `work`**, and represent independent backbones/folds from `bb08` (`106 aa` `3.40.x` `MC_4H_std`):

### 2.1 Fold 1: `bb04` (`L = 102 aa`, Independent RFD4 Backbone + **INVERTED `MC_4H_inv` Chemistry: Tag-Lys / Catcher-Asp+Glu**)
- **Verified Disk Sources (`work`):**
  - `bb04_inv_2_v03`: `<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/af3_stage1/preds/tB_B2_s3_T_inv_2_v03__holo/seed-101_sample-0/tB_B2_s3_T_inv_2_v03__holo_seed-101_sample-0_model.cif` (`holo_ipsae = 0.857`, `apo1x_pTM = 0.74`, `apo2x = 0.000`)
  - `bb04_inv_2_v04`: `<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/af3_stage1/preds/tB_B2_s3_T_inv_2_v04__holo/seed-101_sample-2/tB_B2_s3_T_inv_2_v04__holo_seed-101_sample-2_model.cif` (`holo_ipsae = 0.855`, `apo1x_pTM = 0.73`, `apo2x = 0.000`)
  - `bb04_inv_1_v03`: `<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/af3_stage1/preds/tB_B2_s3_T_inv_1_v03__holo/seed-101_sample-0/tB_B2_s3_T_inv_1_v03__holo_seed-101_sample-0_model.cif` (`holo_ipsae = 0.861`, `apo1x_pTM = 0.75`, `apo2x = 0.000`)
- **Verified Sequences & 3D Catalytic Triad (`bb04_inv_2_v03`):**
  - Catcher (`L = 102, q = -10, 0 Cys, 0 Nglyc`): `SLYVPVIVEADLTSLSMEADQKVLQEIFDAAGIKADITHTETSNSYDVVVDEEQLEKLKEAAAKKGAKVVAVPVGVSFSLDLKATTVDGITAEIEAAVKEAQ`
  - Tag (`L = 16, q = +1, 0 Cys, 0 Nglyc`): `RVSKQVSEGTYSVQVQ`
  - **Exact Triad (`MC_4H_inv`):** **`Tag B:K4`** (`NZ`) — **`Catcher A:D20`** (`CG`, `3.24 Å` in `v03`) — **`Catcher A:E9`** (`CD`, `4.55 Å` in `v03`, `3.54 Å` in `v04`), with pocket **`A:Y46`** (`4.92 Å` in `v04`, candidate oxyanion H-bond donor) and hydrophobic gasket `{A:V6, A:I7, A:V8, A:L15, A:L24}`.
- **Root-Cause Diagnosis of Previous `0.415` MC Water Leak & Exact Rational Rescue (`8` Catcher × `3` Tag variants -> Stage 0 CPU -> top `8–10` pairs into bare AF3):**
  - Direct 3D inspection revealed polar lid residues **`A:S14` (`4.34 Å` to `B:K4.NZ`)**, **`A:T13` (`1_v03` has `F13`!)**, **`A:S16`**, and **`A:Q21` (`v03` `Q21` vs `v04` `A21`)** directly bordering the `K4–D20–E9` pocket.
  - **Exact Targeted Catcher Variants (all `0-Cys`, `0-Nglyc`, preserving `A:E9, A:D20, A:Y46`):**
    1. `bb04_v03_WT` (baseline into covalent `TI_ASP_4H` MD — never tested in `TI_ASP_4H` before!)
    2. `bb04_v03_S14V` (direct polar-lid hydrophobic seal at `4.34 Å` from `K4.NZ`)
    3. `bb04_v03_S14I` (tighter β-branched hydrophobic lid seal)
    4. `bb04_v03_T13F_S14V` (combines `1_v03`'s `F13` aromatic lid + `S14V` desolvation seal)
    5. `bb04_v03_T13V_S14V_Q21A` (full dry gasket across lid + `v04`-matched `A21`)
    6. `bb04_v03_S14V_S16A` (removes secondary polar hydroxyl on lid helix)
    7. `bb04_v04_S14V` (`v04` tighter `E9` rotamer `3.54 Å` + `S14V` seal)
    8. `bb04_v04_T13F_S14V` (`v04` + `F13/V14` aromatic-aliphatic lid)
  - **Exact `k_on`-Steered `MC_4H_inv` Tags (all `16 aa`, preserving `K4`, `0 Cys`, `0 Nglyc`, `0` furin):**
    1. `T_inv_WT`: `RVSKQVSEGTYSVQVQ` (`q = +1`, baseline)
    2. `T_inv_E8Q_Q14K_Q16K`: `RVSKQVSQGTYSVKVK` (`q = +4`? Check: `R1,K4,K14,K16` = `+4` -> keep `+3` with `T_inv_E8Q_Q16K`: **`RVSKQVSQGTYSVQVK`**, `q = +3`, exact `Spy003`-charge matched!)
    3. `T_inv_Q14K_Q16K`: `RVSKQVSEGTYSVKVK` (`q = +3`, retains `E8` while adding `K14/K16` C-terminal clamp!)
    *(Assert `0` `N-X-[ST]` and `0` `R.[KR]R` on every Tag!)*

### 2.2 Fold 2: `bb06` (`L = 98 aa`, **Distinct CATH `3.30.x` 2-Layer Sandwich**, Pre-Triad `holo = 0.876`)
- **Verified Disk Source (`work`):** `<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b/af3_stage1/preds/rfd4_v43_H2_Ip_EG_v2_L98_330x__bb06__fullCatcher__holo/seed-101_sample-0/rfd4_v43_H2_Ip_EG_v2_L98_330x__bb06__fullCatcher__holo_seed-101_sample-0_model.cif`
- **Verified Sequences:**
  - Catcher (`L = 98, q = -13, 0 Cys, 0 Nglyc`): `LSAEERARIAAEVLGWMIAAIEHNTLDYSAIRATAEEYAALLAPLLEQVRPDESVSADIPITPGGELLSAEATLDFEAGTADVTFTTTTGEVHETLRF`
  - Tag (`L = 16, q = +1`): `RVSYQVSEGTYRVQVQ`
- **Triad Installation Protocol (Reusing Proven `install_triad_on_binder_v5.py` + Local `SolubleMPNN`/`LigandMPNN` Repacking):**
  - Run `scan_triads_union()` on the `bb06` holo PDB for BOTH `MC_4H_std` (Catcher `Lys+Glu` / Tag `Asp`) AND `MC_4H_inv` (Tag `Lys` / Catcher `Asp+Glu`), selecting the top `3` deeply buried interface sites (`triad_rASA <= 0.08`, `d_nz_cg <= 3.8 Å`, `d_glu_asx <= 4.2 Å`).
  - For each site, run `SolubleMPNN` (`T = 0.1`, `omit_AA = "C"`) redesigning ONLY the local second-shell neighborhood (`4.0–7.5 Å` around triad, keeping catalytic triad + Tag anchor residues fixed, ensuring hydrophobic gasket & `q7.4 in [-14, -4]`) + `LigandMPNN` sidechain packing (`4` designs/site = `12` candidates -> Stage 0 CPU triage -> top `6` into bare `AF3`).

### 2.3 Fold 3: `bb03` (`L = 102 aa`, `50 ns` Apo `1.12 Å` + `50 ns` Holo `1.04 Å` MD-Proven Backbone, Pre-Triad `holo = 0.862`)
- **Verified Disk Source (`work`):** `<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b/af3_stage1/preds/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__holo/seed-101_sample-0/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__holo_seed-101_sample-0_model.cif`
- **Verified Sequences:**
  - Catcher (`L = 102, q = -10, 0 Cys, 0 Nglyc`): `SSYSESWDMPVDANDPESVARAVAFGLSVALAHIAAEHPGATVTLTIDSAMLDTSLSVEGDAVVVTVGDATLRVPIPEGLTVVGSSSKAGGASKTEITLTIE`
  - Tag (`L = 16, q = +1`): `RVSYQVSEGTYRVQVQ`
- **Triad Installation Protocol:** Identical `scan_triads_union()` (`MC_4H_std` + `MC_4H_inv`, top `3` buried sites) + local `4.0–7.5 Å` `SolubleMPNN` (`omit_AA="C"`) + `LigandMPNN` repacking (fixing the Wave 5 omission where naive grafting without second-shell repacking capped `bb03` at `ipsae = 0.679`) -> top `6` into bare `AF3`.

---

## 3. Track 3B — Fresh Multi-Topology Linear-Strand & Ultra-Mini De Novo (`72–92 aa`, `~7.8–10.0 kDa`)

Track 3B breaks TWO limitations of our current portfolio simultaneously: (1) eliminates the β-hairpin-only monoculture by creating **termini-ready linear extended β-strand Catchers**, and (2) directly targets our core **`<< 9.5 kDa` Catcher miniaturization differentiator** (`72–92 aa` vs `bb08`'s `106 aa` / `12.4 kDa`).

### 3.1 Arm 3B-1 — Linear-Strand Split-De-Novo (`RFD4` Intact Monomer -> Edge β-Strand Split -> Triad Install, `N = 96` Backbones)
- **Why Split-De-Novo Works for Linear Strands:** Just as natural `PF01345`/`SpyCatcher` is a cleaved β-sandwich where a terminal edge β-strand forms a linear peptide tag, generating intact `88–108 aa` `0-Cys` de novo α+β / β-sandwich domains and cleaving an **edge terminal β-strand (`13–16 aa` linear Tag)** guarantees native β-augmentation geometry, deep hydrophobic packing, and **`72–92 aa` ultra-compact Catchers**!
- **`RFD4` Generation Spec (`work:0` A100, `~15 min`, `C_SEQ_PROB_CYS: 0.0`):**
  - Generate `96` intact monomers (`batch_size = 8`) spanning **`3` distinct CATH folds** (all `0-Cys`):
    1. **`2.60.x` (β-sandwich, Spy/CnaB-class geometry, FTO `< 30%` de novo):** `L_tot = 90` (`16` bbs) + `L_tot = 100` (`16` bbs) -> cleaved `L_c = 74–86 aa`.
    2. **`3.30.x` (2-layer α+β sandwich, β-edge cleft):** `L_tot = 92` (`16` bbs) + `L_tot = 102` (`16` bbs) -> cleaved `L_c = 76–88 aa`.
    3. **`3.10.x` (β-grasp / ubiquitin-like roll, ultra-mini β-edge!):** `L_tot = 88` (`16` bbs) + `L_tot = 96` (`16` bbs) -> cleaved `L_c = 72–82 aa`.
- **Automated Edge-Strand Cleavage & Cut-Scar Hard Pre-Filter (CPU, `<30 s`):**
  - For each generated monomer, evaluate **N-terminal split** (`Tag = res 1..L_T`, `Catcher = res (L_T+3)..L_tot` dropping a `2-aa` turn) AND **C-terminal split** (`Catcher = res 1..(L_tot-L_T-2)`, `Tag = res (L_tot-L_T+1)..L_tot`) for `L_T in (13, 14, 15, 16)`:
    1. **Linear Extended β-Strand Tag:** `tag_d_nc_A >= 24.0 Å` (strictly extended linear strand, NOT hairpin!), Kabsch-Sander `tag_dssp_e >= 6`, inter-chain backbone H-bonds between Tag and Catcher `>= 5`.
    2. **Ultra-Compact Catcher:** `L_c in [70, 94]` (`~7.7–10.3 kDa`).
    3. **Goldilocks Interface & ZERO Hydrophobic Cut-Scar (`AGENTS.md` Hard Gate):** `BSA_int in [1200, 2200] Å²` (`600–1100 Å²` per partner) AND Catcher newly exposed buried core hydrophobics (`ΔHyd_SASA` outside the structured β-edge cleft or core-collapse check) flagged + gated by `apo1x` AF3 (`apo1x_pTM >= 0.75`, `apo_vs_holo_core_rmsd <= 2.0 Å`, `apo2x_ipsae <= 0.15` — proving the cleaved Catcher stays folded & monomeric without collapsing or domain-swapping!).
    4. **Pass `<0.01 s` Exit-Cone Clash Filter** (Section 1.1: `dual_end_clear == True` preferred, at least 1 unobstructed terminus + Catcher backside exit angle `>= 90°`).
- **Two-Stage Sequence & Catalytic Triad Installation (Top `24` Cleaved Backbones Across All 3 CATH Folds):**
  - Run `SolubleMPNN` (`T = 0.1`, `omit_AA = "C"`) on the intact fold (tied across Tag+Catcher interface, `3` seqs/bb) -> install `Lys–Asp + Glu` (`scan_triads_union`, BOTH `MC_4H_std` and `MC_4H_inv`, preferring sites with a proximal `Y/N/bb-NH` oxyanion donor `<= 3.8 Å` and `triad_rASA <= 0.06`) -> local `4.0–7.5 Å` `SolubleMPNN` (`omit_AA = "C"`) + `LigandMPNN` sidechain packing -> Stage 0 CPU triage (`CamSol >= 0.0`, `q7.4 in [-14, -2]`, `pI <= 5.8`, `0 Cys`, `0 Nglyc`, `0` furin, `FTO < 30%`, `Tag net charge +2 to +3` via `k_on` rim/tail steering) -> **top `40–48` designs (balanced across `2.60.x`, `3.30.x`, `3.10.x`) into bare `AF3`**.

### 3.2 Arm 3B-2 — `RFD4` PPI Binder-First on Extended Linear β-Strand & Ultra-Mini Hairpin (`L_c = 76–90 aa`, `N = 64` Backbones)
- **Why Add Binder-First Alongside Split-De-Novo:** In `Wave 4B/4C`, `RFD4` PPI Binder-First (`C_CRDGRP:1` + sparse `C_HOT`) achieved our highest de novo hit rates (`bb08`, `bb04`, `bb03`, `bb06`), because `RFD4` builds an inherently autonomous, stably folded `apo` Catcher that does not rely on the Tag for core stability!
- **`RFD4` Generation Spec (`work:0` A100, `~12 min`, `C_SEQ_PROB_CYS: 0.0`):**
  1. **Linear Extended β-Strand Target (`L_T = 14 aa`, `32` bbs across `3.30.x` & `3.10.x`, `L_c = 78–90 aa`):** Condition `RFD4` PPI mode (`C_CRDGRP:1`) against a de novo extended β-strand template (`14 aa`, alternating hydrophobic anchor face `V2-I4-V6-Y8-V10-I12` targeted by `C_HOT` so the Catcher forms an antiparallel/parallel β-augmentation cleft while leaving both termini 100% open).
  2. **Ultra-Mini Non-`bb08` Hairpin Target (`L_c = 76–88 aa`, `32` bbs in `3.10.x` & `3.30.x`):** Same `H2_Ip_EG_v2` hairpin target, explicitly constrained to **compact `76–88 aa` (`~8.3–9.6 kDa`)** and **non-`3.40.x` folds** (`3.10.x` / `3.30.x`) for ultra-mini diversity.
- **Triad Install & Funnel:** Top `16` binders (`SolubleMPNN` + `0.01 s` exit-cone pass -> quick `3`-seed bare `AF3` pre-triad check keeping `holo_ipsae >= 0.70, apo1x_pTM >= 0.75, apo2x <= 0.15`) -> `scan_triads_union` (`MC_4H_std` + `MC_4H_inv`) + local `LigandMPNN` repacking -> **top `24–32` triad-installed designs into Stage 1 bare `AF3`**.

### 3.3 Unified Lean Sprint 3 Screening Funnel (Zero Bloat — Wall-Clock `~2.5–3 h`)
1. **Stage 0 (CPU, `work`, `~5 min`):** `0-Cys`, `0-Nglyc`, `0-furin`, `FTO < 30%`, `CamSol_min7 >= -0.8`, `q7.4 in [-16, -2]`, `pI <= 5.8`, `DH150mM` max negative patch `<= 580 Å²`, `triad_rASA <= 0.08`.
2. **Stage 1 Bare `AF3` + `<0.01 s` Exit-Cone (`cloud` 4090s + `work:0`, `~45–60 min`, `0` Chai-1, `0` Stage 1B `MBP`/`sfGFP`):**
   - `holo` (`3` seeds triage -> `5` seeds for passing hits), `apo1x` (`3` seeds), `apo2x` (`3` seeds), `tag_scr_v2` selectivity (`3` seeds).
   - Hard Stage 1 gates: `holo_max_ipsae >= 0.72` (`>= 0.70` for ultra-mini `<85 aa`), `d_nz_cg <= 4.0 Å`, `d_glu_asx <= 4.5 Å`, `apo1x_pTM >= 0.72`, `apo2x_ipsae <= 0.25`, `tag_scr_v2_ipsae <= 0.25`, **`0.01 s` exit-cone PASS**.
3. **Stage 1 Physics (`work` `192` vCPUs, `~10 min`):** `pKAI` + `PROPKA3` (`pKa` window calibrated on Tier 0), `3D-RISM` (`rism_Nwat_4A_nz <= 0.58`), Rosetta `FastRelax + InterfaceAnalyzer` (`packstat >= 0.67`, `sc_value >= 0.75`, `dG_sep_dSASAx100 <= -3.10`, `dSASA_hphobic_frac >= 0.54`, **`0` BUNS**), `DH150mM` interface electrostatics `< 0.0`.
4. **Stage 2 & 3 MD (`cloud` + Colab `G4`/`A100`):** Exact cutoffs locked from our **`142/142` Tier 2 real-control AUROC lock** (`2 ns` TI + `apo` triage -> `20 ns × 3` finalist validation, non-binary `p_shuttle`, `Y66`/oxyanion tracking).
5. **Final Pre-Order Multi-Host `AF3` Gate (Top `~10–15` Winners ONLY, `~15 min`):** Calibrated `sfGFP_N`, `sfGFP_C`, `sfGFP_C_his6`, `MBP_N`, `MBP_C` (`nontag_ipSAE <= 0.05`, `0` Arm-2 ejection, `0` His6 triad intrusion) + blind `DLL4-C3` `3:3` pre-flight check strictly at the very end.

---

## 4. Mandatory Neon-Specified Real-Artifact Dry-Test Gate (`work` CPU, `CUDA_VISIBLE_DEVICES=""`)

`@coder-3` MUST run ALL `5` real-artifact dry tests below (`0` mocks, `0` skipped assertions) and return exact raw stdout/JSON for `@auditor-5` (Gate 1) + `@scientist-3` (Gate 2) sign-off BEFORE launching Sprint 3 GPU compute:

- **`S3.1` — `<0.01 s` Geometric Exit-Cone Filter Real-Control Separation:**
  - Run the new `score_exit_cone(cif_path)` function on `3` real holo CIFs on disk:
    1. `ctl_spy003` holo CIF (linear strand, both termini unobstructed) -> assert runtime `< 0.05 s`, `tag_d_nc_A >= 24.0 Å`, `cone_hits_N <= 2` AND `cone_hits_C <= 2`, `exit_cone_pass == True`, `catcher_exit_angle_deg >= 90°`.
    2. `bb04_inv_2_v03` holo CIF (verified path in §2.1, hairpin) -> assert `tag_d_nc_A <= 6.5 Å`, `exit_cone_pass == True`, `catcher_exit_angle_deg >= 90°`.
    3. **Synthetic negative control** (real `ctl_spy003` CIF with a 20-atom blocker sphere placed `6.0 Å` directly along BOTH $\hat{u}_N$ and $\hat{u}_C$) -> assert `cone_hits_N >= 10`, `cone_hits_C >= 10`, `exit_cone_pass == False`.
- **`S3.2` — Track 3A `bb04` `MC_4H_inv` Hygiene, Pocket-Seal Verification & `100-step` `TI_ASP_4H` CPU MD:**
  - Verify all `8` `bb04` Catcher variants and `3` `T_inv` Tags satisfy `cys_count == 0`, `nglyc == 0`, `furin == 0`, `0` `DLL4` hits in `scripts/r1_final_sprints/sprint3_*`.
  - Verify `bb04_v03_T13F_S14V` mutates ONLY positions `13` and `14`, preserves `A:E9 == "E"`, `A:D20 == "D"`, `A:Y46 == "Y"`, `B:K4 == "K"`, and passes `100-step` OpenMM `TI_ASP_4H` (inverted polarity: `lys=("B", "4")`, `asx=("A", "20")`, `glu=("A", "9")`, `oxyanion_donor=("A", "46", "OH")`) on CPU with `1.45 <= d_nz_cg_mean_A <= 1.60` and finite negative PE.
- **`S3.3` — Track 3A `bb06` (`98 aa`, `3.30.x`) & `bb03` (`102 aa`) Triad Scanner Real-Artifact Check:**
  - Run `scan_triads_union()` on the verified `bb06_fullCatcher` and `bb03_surfMPNN` CIFs on `work`; assert `>= 2` valid buried catalytic sites (`triad_rASA <= 0.10`, `d_nz_cg <= 4.0 Å`) are discovered on EACH backbone without mutating `Cys` (`0 Cys` after local `SolubleMPNN` smoke test).
- **`S3.4` — Track 3B Arm 3B-1 Linear Split-De-Novo Cleavage & Cut-Scar Guard:**
  - Test the automated edge-strand cleaver on a real intact β-sandwich / CnaB PDB (`A0A0P9DRC7` AFDB PDB) AND a real non-terminal core-strand negative control:
    - Positive (`A0A0P9DRC7`): cleaver finds the true terminal edge β-strand (`tag_d_nc_A >= 24.0 Å`, `tag_dssp_e >= 6`, `inter_bb_hb >= 5`, `exit_cone_pass == True`).
    - Negative (synthetic cut in the middle of the β-sheet exposing `>= 4` buried core hydrophobics / `ΔHyd_SASA > 250 Å²`): REJECTED by `CUT_SCAR_GUARD`.
- **`S3.5` — `RFD4` YAML `0-Cys` + CATH + Lane-Guard Dry Check:**
  - Assert every generated `RFD4` YAML in Arm 3B-1 (`2.60.x`, `3.30.x`, `3.10.x`) and Arm 3B-2 contains `C_SEQ_PROB_CYS: {0.0: ...}`, valid `input` CIF existing on `work`, and `0` `Chai-1` / `0` premature Stage 1B `MBP`/`sfGFP` calls in Sprint 3 runner scripts.

---

## 5. Target Round 1 Portfolio Diversity Budget (`<= 20` AA-Only Genes — Zero Single-Fold Risk)

Per `AGENTS.md` (single optimal unobstructed terminus per Tag family in Round 1 wet lab; shared-tag efficiency; **`<= 20` total AA-only genes**; **NO single fold holds `> 3` Catcher slots**):

| Portfolio Arm | Fold / Topology & Chemistry | Tag Geometry | Catcher Size | Tag Reporter Genes | Catcher Genes | Subtotal Genes |
|---|---|---|---:|---:|---:|---:|
| **Positive Controls** | `SpyTag003/SpyCatcher003` + `DogTag/DogCatcher` *(note 1)* | Linear + Hairpin | `104–113 aa` | `1–2` | `1–2` | **`2–4`** |
| **Family A (Sprint 1)** | De novo `bb08_s1` (`3.40.x`, `MC_4H_std` Catcher-Lys) | Hairpin (`T2` opt) | `106 aa` | `1` | `2–3` | **`3–4`** |
| **Family B (Sprint 3A Rescue)** | De novo **`bb04`** (`MC_4H_inv` **Tag-Lys!**) + **`bb06`** (`3.30.x`) / **`bb03`** (`50 ns` MD) | Hairpin (`T_inv` + `T2`) | `98–102 aa` | `1` *(shared `T2` for `bb06/03` + `1` `T_inv` for `bb04`)* | `3` (`<= 2` per fold) | **`4–5`** |
| **Family C (Sprint 3B Fresh)** | Fresh De Novo **Linear-Strand Ultra-Mini** (`2.60.x` / `3.30.x` / `3.10.x`) | **Linear β-Strand** | **`72–92 aa`** (`~8–10 kDa`) | `2` | `3–4` (`<= 2` per fold) | **`5–6`** |
| **Family D (Exhaustive Natural)** | Exhaustive CPU-mined `PF01345`/`PF24346`/`PF19407` **native `Lys–Asp`, `0 cis-Pro`** (`<30%` FTO) + `t5_r8_N88D` only if superior | **Linear β-Strand** | **`70–98 aa`** | `1–2` | `2` (`<= 1–2` per fold) | **`3–4`** |
| **TOTAL** | **`6–7` genuinely independent folds · BOTH linear & hairpin · BOTH `std` & `inv` polarity** | Mixed | `70–106 aa` | `6–7` | `11–13` | **`<= 20` AA-Only Genes** |

*(Note 1: Exact control gene count = `2` genes if ordering `1` positive control pair [`DogTag`+`DogCatcher` when `Spy003` is already in-house per `HANDOFF.md`], or `4` genes if ordering BOTH `Spy003` + `Dog` fresh — in either case total ordered genes stay strictly **`<= 20`**, and **`max <= 3` Catchers per fold** is strictly enforced! Final exact gene allocation will be locked jointly after Sprint 1, Sprint 2/Exhaustive Mining, and Sprint 3 finish Tier-2-calibrated MD + Final Pre-Order multi-host `AF3` + blind `DLL4-C3` pre-flight check.)*
