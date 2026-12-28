# Adversarial Verdict — Section 5: 5-Step Recalibration Protocol, Portfolio Triage & Works Cited

- **Auditor:** `dr-sec-5` (`gemini-4-neon-high`, hostile evidence-first)
- **Target:** [`sec05_recalibration_and_works_cited.txt`](file://<CONTROL_ROOT>/peptide_tag/docs/deep_research_audit_2026-12-17/sec05_recalibration_and_works_cited.txt) (lines 1–105; [`full_audit.txt`](file://<CONTROL_ROOT>/peptide_tag/docs/deep_research_audit_2026-12-17/full_audit.txt) lines 122–227)
- **Date:** `2026-12-17`
- **Cross-Checked Against:** Live `2026-12-17` MD/AF3 outputs on `work` and `cloud`, git commit `94edf51`, `run_af3_controls_r2.py:421-461`, `locked_audit_tables_2026-12-17.md`, `xval_tier1`/`xval_tier2` raw JSONs, `ep2534484b1_pdf_deep_study.md`, and web-verified 2025–2026 literature.

---

## Executive Verdict Summary

| Audit Domain | Verdict | One-Line Evidence |
|---|---|---|
| **Step 1: Post-Patch (`94edf51`) TI-MD Parity Audit** | **`CONFIRMED — ACTION REQUIRED` (P0 BLOCKER)** | ALL `63` `xval_tier2` TI controls ran **pre-`94edf51`** (`dt=1.5 fs`); TODAY's post-patch `bb08 rep1` jumped to `4.503/4.286 Å` FAIL vs pre-patch `rep2` `2.969/2.948 Å` PASS. (Note: auditor truncated its own Step 1 Pass Criterion to `` ` ``.) |
| **Step 2: Track 1 Rosetta Parity & `ipSAE_min` Logging** | **`CONFIRMED — ACTION REQUIRED`** | Confirmed `bb08` Rosetta is single-model unrelaxed (`no oversample 100`), AND `compute_dunbrack_ipsae` (`run_af3_controls_r2.py:460`) takes `max(C→T, T→C)`, hiding a **`+0.41 to +0.51`** directional gap across all 8 leads and 8 controls. |
| **Step 3: Orthogonal Co-Folder (`Boltz-2`/`Protenix`), Decoys & Dev.** | **`PARTIALLY TRUE / NUANCED`** | Single-oracle AF3 + missing WT/control `scr_v2` + `ToxSynFilter`/`SAP`/`PPC` are **REAL**; **HOWEVER**, literal **`ipSAE_min > 0.61` is REFUTED** — it kills **`8/8` (`100%`)** of published Work8 controls (`Spy003 = 0.2166`, `Dog = 0.3631`) and `8/8` leads! `3,240`-prediction scope is also bloated; `Protenix` is not installed. |
| **Step 4: Pre-Reactive NAC, `CpHMD`, `50 ns` Apo & `AIMNet2-CPCM`/`EMLE-MACE`** | **`PARTIALLY TRUE / NUANCED`** | Short unbiased pre-reactive holo MD (for `bb08` `rep1/rep3`), `50 ns` apo MD (for `w7_L98`), and ensemble/CpHMD pKa check (`pKa=9.0–9.8`) are **VALID**; **`EMLE-MACE` & `AIMNet2-CPCM` barrier scans are REFUTED / MISQUOTED** (not drop-in covalent TS calculators). |
| **Step 5: Cluster-Stratified (`N_clust=7–8`) Bootstrap & LOCO Freeze** | **`CONFIRMED — ACTION REQUIRED`** | Confirmed `10/23` rows are FbaB/Spy (`5/5` `Work8` `Lys-Asp` positives = 100% Spy family; **zero non-Spy `Lys-Asp` positive**), `6/23` are RrgA D4 (`Dog/R2/Snoop`). Zero-GPU fix before Wave-9 (`1,024` bb). |
| **Immediate Portfolio Triage (8 Leads)** | **`PARTIALLY TRUE / OVERTURNED BY LIVE DATA`** | Live `2026-12-17` results **demote `bb08` (`1/3` TI)**, **KILL `DN-LIN-106B` (`0/2` TI water flood `0.625/0.475`)**, and **UPGRADE `DN-LIN-98A` (`3/3` post-patch TI + `310 K` apo PASS)**; auditor also missed the `EP2534484B1` EU FTO wall on `NAT-SPLIT-94A` and Round 1's terminal-only scope. |
| **Works Cited (87 Refs Spot-Check)** | **`PARTIALLY TRUE / NUANCED`** | **0/16** spot-checked 2025–2026 DOIs/IDs were fabricated (real preprints!), **BUT** contains broken `[2]` (`unknown_url`), 4 duplicate pairs, ~8 scraped blog/search/unrelated refs (`[26]` RNA aptamer!), and 3 critical method-scope overclaims (`[3]`, `[48]`, `[49]`). |

---

## 1. Forensic Audit of the 5-Step Pre-Synthesis Recalibration Protocol

### Step 1 — Post-Patch (`94edf51`) TI-MD Parity Audit
- **Verdict:** **`CONFIRMED — ACTION REQUIRED` (HIGHEST-PRIORITY P0 BLOCKER; auditor's own Pass cell is corrupted)**
- **Code & Disk Proof:**
  1. Commit `94edf51` (`2026-12-17 04:18 UTC`) modified **two active-site physics terms** affecting `TI_ASP_4H` (`Lys–Asp`):
     - `scripts/r2_calibration/build_ti_openmm.py:1101-1112`: extended intra-residue 1-4 attenuation (`OD1/CB -- HD2`, `SCEE=2.5`, `sig >= 0.25 nm`, `eps >= 0.15 kJ/mol`) from `TI_ASN`-only to `TI_ASP_4H`.
     - `scripts/r2_calibration/run_cloud_md_r2.py:1652-1662`: added 1-4 `NonbondedForce` exception LJ rescue (`sig >= 0.20 nm`, `eps >= 0.08 kJ/mol`) for ALL `eps=0` protein hydroxyl/carboxyl hydrogens (`ASH.HD2`, `GLH.HE2`, `SER.HG`, `THR.HG1`, `TYR.HH`).
  2. All `63` catalytic TI-MD runs in `<DATA_ROOT>/peptide_tag/xval_tier2/` ran **pre-`94edf51`**: `29` `TI_ASP_4H` at `dt=1.5 fs`, `3` at `dt=4.0 fs`, `2` at `dt=1.0 fs`, and `23` `TI_ASN` at `dt=1.5 fs`. Moreover, `72/79` `xval_tier2` `apo` runs used `dt=4.0 fs` (HMR), whereas current candidates (`bb08`, `w7_L98`, `NAT-SPLIT-94A`) run `apo` at `dt=2.0 fs` (no-HMR).
  3. **Live Smoking Gun (`2026-12-17 15:42–15:44 CST` on `cloud`):** Post-patch `94edf51` `20 ns` TI `rep1` (`dt=1.0 fs`, `chiral_sign_match=1.0`, NO chiral flip) JUST finished on `bb08`:
     - `res3_D41S_K43E_0cys__T2_WT__ti_4h_20ns_rep1`: **`mean_d_glu_leave_A = 4.503 Å` FAIL** (`p_glu_near_leave_3p3 = 0.020`, `mean_d_glu_lys_A = 3.025 Å`, `wat4 = 0.000`, `hbProt = 0.985`) vs pre-patch `rep2` (`dt=1.5 fs`): **`2.969 Å` PASS** (`p_glu_near_leave_3p3 = 0.965`).
     - `az21_dc3_E78Q_0cys__T2_WT__ti_4h_20ns_rep1`: **`mean_d_glu_leave_A = 4.286 Å` FAIL** (`p_glu_near_leave_3p3 = 0.005`, `mean_d_glu_lys_A = 2.951 Å`, `wat4 = 0.048`, `hbProt = 0.960`) vs pre-patch `rep2` (`dt=1.5 fs`): **`2.948 Å` PASS**.
     - Without Step 1, it is **impossible** to tell whether `bb08 rep1`'s `4.50/4.29 Å` drift is a genuine `bb08` catalytic failure or a `94edf51` `GLH.HE2/ASH.HD2` 1-4 steric shift!
  4. **Auditor Defect:** In `sec05_recalibration_and_works_cited.txt:7` (`full_audit.txt:128`), the Pass/Go-No-Go Criterion column was literally truncated to a lone backtick (`` ` ``). Also, `NAT-SPLIT-94A` post-patch `20 ns` TI-MD is ALREADY live on `cloud:0,1` (`rep1` at `0.75 ns`, `rep2` at `0.35 ns`).
- **Concrete Minimal Fix & Cost:** Run `3 × 2 ns` post-patch (`94edf51`, `dt=1.0 fs`, no-HMR) TI-MD on `6` minimal high-leverage anchors (`ctl_spy003`, `ctl_spy001`, `ctl_spy001_e77d`, `ctl_sdy_dang_short`, `ctl_dog`, `ctl_dnipb2_split`) **plus** re-run `res3_D41S_K43E_0cys` `rep2` starting coordinates post-patch (`2 ns`, `dt=1.0 fs`) as a direct A/B control (`~20` short `2 ns` runs = **`~2.5 GPU-hours` total on `cloud:0,1`**, `~1.25 h` wall-clock on 2× RTX 4090). **Explicit Pass Criterion:** `|Δd_glu_leave| <= 0.30 Å` on `ctl_spy003`/`ctl_spy001`/`ctl_dog`, `0` binary verdict flips across the 6 anchors, and `res3 rep2` post-patch stays `<= 3.25 Å` (if `ctl_spy003` drifts `> 3.5 Å`, roll back/re-tune the `run_cloud_md_r2.py:1652` `sig>=0.20 nm` floor on `GLH.HE2`/`ASH.HD2`).

### Step 2 — Track 1 Rosetta Parity & `ipSAE_min` Audit
- **Verdict:** **`CONFIRMED — ACTION REQUIRED`** (Rosetta parity + logging `ipSAE(C→T)`, `ipSAE(T→C)`, `Pinc`)
- **Code & Disk Proof:**
  1. **Rosetta parity debt confirmed:** `locked_audit_tables_2026-12-17.md` Section 4.2 confirms `DN-HP-106A` (`res3`: `packstat=0.655, sc=0.763`) and `DN-HP-106B` (`az21`: `packstat=0.604, sc=0.750`) used `nstruct=1` single unrelaxed AF3 models without `-packstat::oversample 100`, unlike 3-seed `FastRelax` + `oversample 100` in Tracks 2–3.
  2. **Directional `ipSAE` asymmetry empirically confirmed on our real AF3 `confidences.json` files (`work`):** `scripts/r2_calibration/run_af3_controls_r2.py:460` (`compute_dunbrack_ipsae`) computes `max(_dir_ipsae(C→T), _dir_ipsae(T→C))`. Direct measurement across all 8 advancing leads and 8 published controls (15 models each, `cutoff=10 Å`, `d0=1.0 Å` for `n<=27`):

| System | `L_C / L_T` | `ipSAE(C→T)` = **`ipSAE_min`** | `ipSAE(T→C)` = **`ipSAE_max`** | Inflation `Δ(max − min)` |
|---|---:|---:|---:|---:|
| **`ctl_spy003`** (`5.5×10^5 M^-1 s^-1` GOLD) | 116 / 16 | **0.2166** | 0.6424 | +0.4257 |
| **`ctl_lemon`** (GOOD) | 116 / 14 | **0.2772** | 0.6867 | +0.4095 |
| **`ctl_spy001`** (`1.4×10^3`, GOOD) | 116 / 13 | **0.2821** | 0.7081 | +0.4260 |
| **`ctl_snoop`** (MID) | 113 / 12 | **0.3367** | 0.8063 | +0.4697 |
| **`ctl_snoopjr_snoopc`** (MID) | 113 / 12 | **0.3547** | 0.8140 | +0.4593 |
| **`ctl_dog`** (`760`, GOOD) | 107 / 23 | **0.3631** | 0.7895 | +0.4265 |
| **`ctl_spy001_dN1dC2`** (GOOD) | 84 / 13 | **0.4274** | 0.8797 | +0.4523 |
| `ctl_snoopjr_dogc_bad` (BAD_Cross) | 107 / 12 | 0.3271 | 0.6996 | +0.3725 |
| `DN-HP-106A` (`res3`) | 106 / 16 | **0.4613** | 0.9046 | +0.4433 |
| `DN-HP-106B` (`az21`) | 106 / 16 | **0.4686** | 0.9068 | +0.4382 |
| `DN-LIN-106B` (`w7_L106`) | 106 / 14 | **0.4001** | 0.9095 | +0.5094 |
| `DN-LIN-104C-WT` (`w8_L104`) | 104 / 14 | **0.3871** | 0.8747 | +0.4876 |
| `DN-LIN-98A` (`w7_L98`) | 98 / 14 | **0.3438** | 0.8230 | +0.4792 |
| `NAT-SPLIT-91B` (`E6MHV8_500`) | 91 / 14 | **0.3030** | 0.7806 | +0.4776 |
| `NAT-SPLIT-94A` (`A0A9X2H4H0_402`) | 94 / 14 | **0.2474** | 0.7125 | +0.4652 |
| `NAT-SPLIT-94A-Tsteer2` | 94 / 14 | **0.1887** | 0.6430 | +0.4543 |

  - Notice two critical insights: (a) Our reported `0.82–0.91` `holo_ipSAE` is strictly `T→C` (`d0 ≈ 3.5 Å`), whereas `C→T` (`d0 = 1.0 Å`) is `0.19–0.47` (`+0.41 to +0.51` gap); (b) `NAT-SPLIT-94A-Tsteer2` (`0.1887`) actually falls **below** `Spy003` (`0.2166`) on `ipSAE_min`, while `DN-HP-106A/B` (`0.461/0.469`) and `DN-LIN-98A` (`0.344`) beat `Spy003`/`Spy001`.
- **Concrete Minimal Fix & Cost:** (1) Run 3-seed `FastRelax` (`ref15_cst`) + `InterfaceAnalyzer` (`-packstat::oversample 100`) on `DN-HP-106A/B` (**`~20 min` CPU on `work`**); (2) Add a `< 2 min` zero-GPU script logging `ipSAE_C2T`, `ipSAE_T2C`, `ipSAE_min`, and `Pinc` across all `N=23` controls + advancing leads.

### Step 3 — Orthogonal Co-Folder & Decoy Baseline + Developability
- **Verdict:** **`PARTIALLY TRUE / NUANCED`** (Single-oracle AF3, missing decoy baselines, and `ToxSynFilter`/`SAP`/`PPC` are **CONFIRMED**; literal **`ipSAE_min > 0.61` cutoff is REFUTED**; `3,240`-run scope is bloated)
- **What is REFUTED:**
  1. **Literal `cross-model ipSAE_min > 0.61` cutoff (`sec05:9`) is catastrophically miscalibrated for `12–23 aa` peptide tags.** As proven in the table above, because `C→T` has `n <= 23 < 27` (`d0 = 1.0 Å`), even sub-1.5 Å PAE caps `ipSAE(C→T)` at `~0.22–0.47`. Applying `ipSAE_min > 0.61` rejects **`8/8` (`100%`) of published Work8 positive controls** (`Spy003 = 0.2166`, `Lemon = 0.2772`, `Spy001 = 0.2821`, `Snoop = 0.3367`, `Dog = 0.3631`) and **`8/8` (`100%`) of our advancing leads**! Deep Research blindly transplanted Overath et al.'s `[3]` miniprotein-binder cutoff (`L_binder ≈ 60–100 aa`, where both chains have `d0 > 2.5 Å`) onto 12–16 aa peptide tags.
  2. **Over-scoped compute & uninstalled tool:** `Protenix-v1/v2` is NOT installed on `work` (whereas **`Boltz-2` and `Chai-1` ARE already installed** at `<DATA_ROOT>/pd/{tools,weights}/{boltz2,chai1}` with prior calibration scripts in `scripts/r2_calibration/build_three_way_table.py`). Running 2 models × 5 seeds × 18 complexes × 18 systems (`3,240` diffusion predictions) violates compute-bounded pre-synthesis discipline.
- **What is CONFIRMED:**
  1. Single-oracle AF3 dependency is real after dropping `Chai-1`.
  2. `NAT-SPLIT-94A` (WT) has **`scr_v2 = [MISSING]`**, AND all `N=23` controls lack `scr_v2` scores (`locked_audit_tables_2026-12-17.md:73`), so our `<0.30 / <0.50` decoy cutoff has never been empirically specificity-calibrated on the real Catcher panel.
  3. **`ToxSynFilter` / `K+E%` (`[20]`, verified real Dec 2026 bioRxiv)**, **amyloid propensity (`[79]`)**, and **TAP-style `SAP`/`PPC` (positive-charge patches)** address real blind spots (`DH150mM` only checks negative patches, missing cationic polyreactivity and low-T MPNN `K+E` bacterial toxicity).
- **Concrete Minimal Fix & Cost:** (1) Run already-installed **`Boltz-2`** (3 seeds, cognate + 3 scrambled + 2 cross-cognate + `sfGFP` fusion) on `8` cluster anchors + `5–6` surviving leads (**`~3–4 GPU-hours` on `work:0`**), calibrating `ipSAE_min` empirically on our `12–23 aa` controls (`>= 0.22–0.25`) alongside size-invariant **`Pinc`** (re-calibrated on `N=23`, not unverified `>= 0.45`) and pose RMSD `<= 2.0 Å`; (2) Run AF3 `scr_v2` on `NAT-SPLIT-94A` WT + `N=8` anchors (**`~1.5 GPU-hours`**); (3) `< 5 min` CPU pass scoring `K+E%`, `SAP`, `PPC`, and amyloid propensity on all finalists.

### Step 4 — Pre-Reactive NAC, `CpHMD`, `50 ns` Apo MD, & `AIMNet2-CPCM` / `EMLE-MACE`
- **Verdict:** **`PARTIALLY TRUE / NUANCED`** (Pre-reactive MD, `50 ns` apo MD on linear leads, and pKa over-burial check are **CONFIRMED**; **`EMLE-MACE` and `AIMNet2-CPCM` barrier scans are REFUTED / MISQUOTED**)
- **What is REFUTED / OVERSTATED:**
  1. **`EMLE-MACE` (`[49]`, Kantin et al. Oct 2026, `10.26434/chemrxiv.15010047`) is NOT a drop-in pretrained enzyme barrier scanner.** Web verification confirms it is a **reaction-specific active-learned ML/MM scheme trained on `~1,500 M06-2X/def2-TZVP` QM calculations specifically for RNA phosphoryl transfer in water**. Running "EMLE-MACE barrier scans on 5 NAC frames" for Lys–Asp isopeptide formation would require generating a bespoke `~1,500`-point DFT/MM active-learning dataset first — totally non-bounded for pre-synthesis triage.
  2. **`AIMNet2-CPCM` (`[48]`, `10.26434/chemrxiv.15006459`) was developed for non-covalent protein–ligand conformational strain and desolvation (`AIMNet2(Score)`), NOT covalent enzyme transition-state barriers (`ΔΔG‡ <= +2.5 kcal/mol` vs `Spy003`).** Continuum `CPCM` cannot replace explicit protein active-site electrostatics for zwitterionic/proton-shuttle TS barriers.
  3. **Inconsistent apo gate vs `bb08` reality:** `bb08` (`DN-HP-106A/B`) ALREADY has `50 ns` no-HMR apo MD at pH 7.4 and pH 5.5 (`mean_core_rmsd = 1.21–1.45 Å`), AND it exhibits **`p_open = 0.0, p_closed = 0.999, mean_d_wall_A = 5.58 Å`** (`az21_dc3_E78Q_0cys_apo_pH74_310K_50ns_summary.json`). Thus Step 4's literal `"apo core_rmsd <= 2.5 Å with open cleft"` would immediately disqualify `bb08` — the exact candidate Section 5 promotes in the very next paragraph!
  4. **Compute bloat:** `3 × 50 ns` holo + `3 × 50 ns × 2 T` apo = `450 ns` per lead (`~3.1 µs` across 7 leads = `~150–200 GPU-hours` on 4090s) is far from "minimal compute-bounded".
- **What is CONFIRMED:**
  1. **Unbiased pre-reactive holo MD** (`3 × 20 ns`, not `50 ns`) is genuinely needed on `bb08` (`DN-HP-106A/B`) after today's `rep1` (`4.50/4.29 Å`) + `rep3` (chiral-flip) failures, to check whether `Lys.NZ` attacks `Asp.CG` from the productive `Re/Si` face and `GLH` remains proximal without covalent-TI bias.
  2. **`50 ns` no-HMR apo MD** (`310 K` + `350 K`) is genuinely needed on `DN-LIN-98A` (whose `5 ns` `350 K` apo MD just hit `3.763 Å`, `max 6.606 Å` > `3.5 Å` guard) and any passing `DN-LIN-104C-Y66F*` / `NAT-SPLIT-91B` finalists.
  3. **Extreme `PROPKA3 pKa_acid = 9.0–9.8` over-burial hazard** on `DN-LIN-98A` (`9.785`) and `DN-LIN-104C-Y66F*` (`8.96–9.20`) is a real biophysical risk (a buried `Glu` with `pKa ~ 9.8` may fail to act as a general base/proton shuttle at pH 7.4). Note `AGENTS.md` closes control MD recalibration, so run `10 ns` OpenMM `ConstantPH` titration (or ensemble PROPKA3 on holo MD frames) strictly on the **top 2–3 de novo finalists** (`+ ctl_spy003` anchor only if needed).
- **Concrete Minimal Fix & Cost:** Drop `EMLE-MACE`/`AIMNet2-CPCM` TS scans; run `3 × 20 ns` unbiased pre-reactive holo MD on `bb08 res3` + `w7_L98` + `NAT-SPLIT-94A` (`180 ns` = **`~9 GPU-hours` overnight on `cloud:0,1`**), `1 × 50 ns` `310 K` + `1 × 20 ns` `350 K` no-HMR apo MD on `w7_L98` + `E6MHV8_500` (`~7 GPU-hours` overnight), and ensemble-MD PROPKA3 (`< 5 min` CPU) + optional `10 ns` CpHMD strictly on `pKa > 8.5` finalists.

### Step 5 — Cluster-Stratified Validation (`N_clust = 8`) & Prospective Freeze
- **Verdict:** **`CONFIRMED — ACTION REQUIRED` (ZERO GPU COST, HIGH SCIENTIFIC RIGOR)**
- **Disk Proof (`locked_audit_tables_2026-12-17.md` Section 4.1):**
  - Exact cluster breakdown of `N = 23`:
    - **Spy / Lemon (FbaB, `Lys–Asp`): `10/23` rows** (`ctl_spy003`, `ctl_spy002`, `ctl_spy001`, `ctl_spy001_dN1dC2`, `ctl_lemon`, `ctl_spy001_sdytag`, `ctl_spy003_e77q`, `ctl_spy001_e77d`, `ctl_spy001_f75v_f92a_i3y`, `ctl_lemon_dead`).
    - **Dog / R2 / Snoop (RrgA D4, `Lys–Asn`): `6/23` rows** (Deep Research counts `Dog/R2` and `Snoop` as 2 clusters -> `N_clust = 8`; strictly by parent fold, BOTH derive from *S. pneumoniae* RrgA D4, making **`N_parent = 7`** — even more concentrated!).
    - **Sdy (FbaB homolog, `Lys–Asp`): `3/23` rows** (`ctl_sdy_dang_short`, `ctl_sdy_wt_short`, `ctl_sdy_dang_long` — all labeled `MID`, all scored `FAIL` by v2.1).
    - **4 Singletons (`Lys–Asn`):** `ctl_dnipb2_split`, `ctl_dnipb1_split`, `ctl_3kptN`, `ctl_3phs` (all `BAD`).
  - **Zero non-Spy `Lys–Asp` positive gap CONFIRMED:** `5/5` (`100%`) of `Work8` `Lys–Asp` positives are FbaB/Spy-family variants (`LemonCatcher` is engineered directly from `SpyCatcher003`, `[62]`). Row-level `N=23` AUROC `0.9917` and row-level LOSO `22/23` genuinely inflate confidence by leaking Spy/RrgA family identity across train/test splits.
- **Concrete Minimal Fix & Cost:** `< 10 min` CPU Python script on `work` reporting `N_clust = 7` (parent-domain) and `N_clust = 8` (split-mode) cluster-collapsed AUROC, 2,000-draw cluster-bootstrap 95% CIs, and LOCO AUROC; lock v3.0 thresholds in git **before** scoring `Wave-9` (`1,024` backbones).

---

## 2. Immediate Portfolio Triage Audit (Auditor Snapshot vs Live `2026-12-17` Reality)

| Anonymized ID (Real ID) | Auditor Triage (`sec05:15`) | Live `2026-12-17` Disk Reality + Project Policy | Verdict & Updated Action |
|---|---|---|---|
| **`NAT-SPLIT-94A`** (`A0A9X2H4H0_402`) | **#1 closest to Wave-1** (after decoy + post-patch TI) | Pre-patch 2 ns TI `2/3` PASS (`3.77/3.18/3.11 Å`, `wat4=0`), `5 ns` apo PASS (`1.69/2.63 Å`), `pKa=7.36`. Post-patch `20 ns` TI **LIVE on `cloud:0,1`** (`rep1` early `3.4–3.9 Å`, `rep2` `2.8–3.3 Å`); `ipSAE_min = 0.2474` (`> Spy003 0.217`). **Missed by auditor:** `EP2534484B1` blocks ALL natural splits in EU until `2031-02-11` (`US/CN/JP` backup only); WT `scr_v2` still `[MISSING]`. | **`PARTIALLY TRUE / NUANCED`** — Top **US/CN/JP natural safe-shot**, NOT global primary lead. Finish live `20 ns` TI + run WT `scr_v2` + `Boltz-2`. |
| **`DN-HP-106A`** (`res3_D41S_K43E_0cys`) | **#2 closest to Wave-1** (cites `>6,000-fold` loop advantage `[2]`) | **OVERTURNED TODAY:** Post-patch `94edf51` `20 ns` TI **`rep1` FAILED (`4.503 Å`, `p_leave=0.020`)** despite `chiral=1.0` -> now **`1/3` PASS** (`rep2` pre-patch `2.969 Å`; `rep3` chiral-flip `4.732 Å`). `50 ns` apo MD has `p_open=0.0, p_closed=0.999` (`d_wall=5.58 Å`). `ipSAE_min=0.4613` (strongest!), global EU+US+CN+JP FTO-clean. **Missed by auditor:** Round 1 is **terminal-only** (`AGENTS.md`), so `>6,000-fold` internal-loop collapse applies to Round 2, not Wave-1. | **`PARTIALLY REFUTED / DEMOTED PENDING STEP 1`** — Hold Wave-1 sign-off until Step 1 (`94edf51` parity) + `3×20 ns` pre-reactive MD + 3-seed Rosetta resolve `rep1` (`4.50 Å`) & closed apo cleft. |
| **`DN-HP-106B`** (`az21_dc3_E78Q_0cys`) | Secondary to `DN-HP-106A` (hold) | Identical live hit today: post-patch `20 ns` TI **`rep1` FAILED (`4.286 Å`, `p_leave=0.005`, `wat4=0.048`)** -> **`1/3` PASS**; `50 ns` apo `p_closed=0.999` (`5.58 Å`); `ipSAE_min=0.4686`. | **`CONFIRMED HOLD`** — Strictly behind `res3` pending Step 1 + 3-seed Rosetta. |
| **`DN-LIN-98A`** (`w7_L98_310x_1_s4`) | **Strictly gated / hold** (`pKa=9.79`, no apo MD, `P0b=6/15`) | **UPGRADED TODAY:** Swept **`3/3` post-patch `94edf51` TI-MD PASS** (`3.222 / 3.184 / 3.249 Å`, **`wat4 = 0.000`** on 3/3, `hbTri = 1.00 / 1.00 / 0.80`, `chiral = 1.0`, `rmsd = 0.90–0.97 Å`), **`310 K` `5 ns` apo PASS (`2.240 Å`)** with induced-fit `1-20` flap, `ipSAE_min = 0.3438` (`> Spy003`), global FTO-clean! **Remaining real risks:** `350 K` `5 ns` apo **`3.763 Å` (`max 6.606 Å` > `3.5 Å` guard)**, `pKa_acid = 9.785`, and PI's `#717` short β-zip flag. | **`PARTIALLY OVERTURNED — PROMOTE TO #1 LINEAR DE NOVO`** — Clear `50 ns` apo MD, ensemble/`CpHMD` pKa check, β-zip check, and `Boltz-2` cargo fusion before Wave-1 lock. |
| **`DN-LIN-106B`** (`w7_L106_H78F_S42V`) | Strictly gated / hold | **KILLED TODAY:** Failed **`0/2` post-patch TI-MD** on active-site water flooding (`rep1`: `dL=3.116`, **`wat4=0.625`**; `rep2`: `dL=3.606`, **`wat4=0.475`**; cutoff `<= 0.20`). | **`CONFIRMED & SUPERSEDED -> DROP`** — Eliminate from Wave-1; do not spend Step 3/4 compute on it. |
| **`DN-LIN-104C-Y66F*`** (`w8_L104_48_s5_Y66F*`) | Strictly gated / hold (`pKa=8.96–9.20`) | `w8_rescue` AF3 still `0` completed predictions on disk (`work:0` active); pre-AF3 `pKa_acid=8.96–9.20` unverified post-AF3. | **`CONFIRMED HOLD`** — Gate on AF3 + post-patch TI + apo + pKa burial check. |
| **`NAT-SPLIT-94A-Tsteer2`** | Secondary backup (`95% CI < 0.60`) | Confirmed AND worsened by our live check: `ipSAE_max = 0.6430 ± 0.0392` (`95% CI` crosses `0.60`), **`ipSAE_min = 0.1887`** (lowest of all 8 leads, below `Spy003 0.2166`); `EP2534484B1` EU-restricted; `0` TI-MD. | **`CONFIRMED SECONDARY BACKUP`** — Deprioritize behind parent `NAT-SPLIT-94A`. |
| **`NAT-SPLIT-91B`** (`E6MHV8_500`) | Secondary backup (`pKa=5.844`, `0` MD) | Confirmed: `0` MD (queued on `work:0`), `pKa_acid = 5.844` (`< 6.5` catalytic Glu floor), `EP2534484B1` EU-restricted; positives: `ipSAE_min = 0.3030`, `AIMNet2 PASS`, `rism = 2.9e-13`, `scr_v2 = 0.044`. | **`CONFIRMED SECONDARY BACKUP`** — Advance only if queued TI + apo MD both pass cleanly. |

---

## 3. Forensic Spot-Check of the 87 Works Cited (`sec05:19–105`)

**Global Finding:** Unlike fabricated LLM bibliographies, **16/16 spot-checked 2025–2026 DOIs, bioRxiv (`10.64898/`), arXiv, ChemRxiv, and PMC identifiers resolve to REAL papers** (confirming Deep Research ran live web retrieval). However, the bibliography exhibits **poor curation hygiene** (1 broken Google Docs link cited in Section 5 prose, 4 duplicate pairs, ~8 blog/search-page/irrelevant scrapes) and **3 substantive method-scope misquotations** that directly corrupt Section 5's protocol cutoffs.

| Ref # | Citation / Identifier | Verification Status | Exact Finding |
|---|---|---|---|
| **`[2]`** | `[unknown_url](http://docs.google.com/unknown_url)` | **BROKEN / DEFECT** | Cited directly in `sec05:15` (`SpyTag0032`) for the `>6,000-fold` internal-loop collapse. Real source is Keeble et al. 2021 (`[84]`/`[85]`: `5.5×10^5` terminal vs `87 M^-1 s^-1` sfGFP Loop A = `6,322-fold`). |
| **`[3]`** | Overath et al., bioRxiv Aug 2025 (`10.1101/2025.08.14.670059`) | **REAL — OVEREXTENDED** | Real meta-analysis of 3,766 de novo binders validating AF3 `ipSAE_min`. **Overextended in Step 3:** its `ipSAE_min > 0.61` cutoff applies to miniprotein binders (`L>50`), NOT `12–16 aa` tags (`d0=1.0 Å`), where it gives `0/8` sensitivity on Work8 controls. |
| **`[7]`** | Zhang et al., `arXiv:2610.24437` | **REAL — ACCURATE** | *"Do in-silico metrics filter designed enzymes for catalysis?"* (evaluates 33 computational enzyme-filtering metrics). |
| **`[8]`** | Pourbaghi et al., `10.64898/2026.08.07.743551` | **REAL — ACCURATE** | *"Scaffold-Constrained Generative Design..."* (`DARPinMPNN`, Weill Cornell). |
| **`[10]`** | Fayetörbay et al., `10.64898/2026.04.21.720042` | **REAL — ACCURATE** | *"Systematic Evaluation of AlphaFold2 and OpenFold3 on Protein–Peptide Complexes"* (Apr 2026). |
| **`[11]`** | Dunbrack, Nov 2026 (`10.64898/2026.11.02.763449`) | **REAL — ACCURATE** | *"Rēs ipSAE adhūc loquuntur: What the directionality of predicted aligned error in cofolding models can tell us..."* — directly supports Step 2 directional logging. |
| **`[18]`/`[19]`** | `10.64898/2026.11.02.763507` (RG + bioRxiv) | **REAL — DUPLICATE PAIR** | *"Massively parallel quantification and prediction of monomeric protein yield in E. coli"* (`ESMC-MonoYield`, 39k variants). Listed twice (`[18]` = ResearchGate, `[19]` = bioRxiv). |
| **`[20]`** | Chang et al., Dec 2026 (`10.64898/2026.12.04.771467`) | **REAL — ACCURATE** | *"Designing de-novo proteins with low host-cell toxicity through protein language model screening"* (`ToxSynFilter`, ~30% toxic in ~7k library, low-T MPNN hazard). |
| **`[24]`** | *Front. Bioinform.* 2026 (`PMC13437531`) | **REAL — ACCURATE** | *"Analysing open-source protein folding models for nanobody binding prediction"* (`10.3389/fbinf.2026.1858891`). |
| **`[25]`** | Badonyi & Toth-Petroczy (`PMC13488364`) | **REAL — ACCURATE** | Introduces `Pinc` (*Probability of interface native contacts*) from PAE matrices (size-invariant alternative to `ipSAE_min`). |
| **`[26]`** | `PMC2590953` | **IRRELEVANT SCRAPE** | *"Crystal structure of an RNA aptamer bound to thrombin"* (2008) — completely unrelated to covalent peptide tags or protein binder design. |
| **`[47]`** | `huggingface.co/papers?q=machine+dynamics` | **JUNK URL** | Live search-query results page, not a paper. Also non-peer-reviewed/index junk: `[4]` (`hesuantech.com` summary instead of BindCraft *Nature* 2025), `[29]` (Medium blog), `[37]` (MindWalk blog homepage), `[67]` (APS homepage), `[80]` (DiMaio pub list), `[86]` (MSc thesis). |
| **`[48]`** | `10.26434/chemrxiv.15006459` | **REAL — MISQUOTED IN STEP 4** | *AIMNet2(Score)* uses `AIMNet2-CPCM` for **non-covalent protein–ligand conformational strain & desolvation**, NOT enzyme covalent TS barrier (`ΔΔG‡`) scanning. |
| **`[49]`** | Kantin et al., Oct 2026 (`10.26434/chemrxiv.15010047`) | **REAL — MISQUOTED IN STEP 4** | *"Improved electrostatic machine learning embedding ML/MM scheme for a phosphoryl transfer reaction"* — bespoke active-learned model (~1,500 DFT single points for RNA cleavage), NOT a pretrained drop-in isopeptide barrier scanner. |
| **`[51]`/`[62]`/`[66]`/`[75]`/`[76]`/`[78]`** | *ACS Catal.* `6c06759`; LemonCatcher `747387`; RFD4-Proteina `766037`; Bits to Binders `709355`; PDB `9MXX`; `arXiv:2611.04287` | **ALL 6 REAL** | All verified real 2025–2026 publications/structures (`[62]`=`[63]`, `[82]`=`[83]`, `[84]`=`[85]` are additional exact duplicate pairs). |

---

## 4. Recommended Minimal Pre-Synthesis Action Plan (Replaces Bloated 5-Step Protocol)

1. **P0 Emergency (`~2.5 GPU-h` on `cloud:0,1`, tonight):** Execute **Step 1-lite** (`6` anchors + `res3 rep2` A/B post-patch `94edf51` `2 ns` TI-MD) to resolve `bb08 rep1` (`4.50/4.29 Å`) vs `94edf51` immediately.
2. **P0 Zero-GPU (`< 30 min` CPU on `work`, today):** Execute **Step 2** (3-seed `FastRelax` + `oversample 100` on `bb08`; log `ipSAE_C2T`/`ipSAE_T2C`/`Pinc` across `N=23` + leads) + **Step 5** (`N_clust=7/8` bootstrap CIs + LOCO + prospective v3.0 freeze before Wave-9) + CPU `K+E%`/`SAP`/`PPC`/amyloid screen.
3. **P1 Bounded Orthogonal & Decoy Gate (`~5 GPU-h` on `work:0`):** Run `NAT-SPLIT-94A` WT + `8`-anchor AF3 `scr_v2`, plus already-installed **`Boltz-2`** (3 seeds, cognate + decoys + `sfGFP` cargo) using **empirically calibrated `ipSAE_min >= 0.22–0.25` + `Pinc`** (NEVER `> 0.61`!).
4. **P1 Targeted MD (`~16 GPU-h` overnight on `cloud:0,1`):** **DROP `DN-LIN-106B`** (`0/2` TI water flood); run `3 × 20 ns` unbiased pre-reactive holo MD on `bb08 res3`, `w7_L98`, `NAT-SPLIT-94A`, plus `50 ns` `310 K` / `20 ns` `350 K` apo MD + ensemble-MD PROPKA3/`10 ns` CpHMD strictly on `w7_L98` (`pKa=9.79`, `350 K` `3.76 Å`) and any `w8_rescue` / `E6MHV8_500` survivors. **Skip `EMLE-MACE` and `AIMNet2-CPCM` TS scans.**
