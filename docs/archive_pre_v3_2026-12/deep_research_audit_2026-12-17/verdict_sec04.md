# Adversarial Section Audit Verdict — Section 4 (`sec04_biophysical_failure_modes.txt`)

- **Auditor:** `dr-sec-4` (`gemini-4-neon-high`) · **Date:** `2026-12-17`
- **Target:** `<CONTROL_ROOT>/peptide_tag/docs/deep_research_audit_2026-12-17/sec04_biophysical_failure_modes.txt` (Top 3 Biophysical Failure Modes Ranked by Experimental Probability)
- **Primary Evidence Cross-Checked:** `scripts/r2_calibration/build_ti_openmm.py`, `scripts/r2_calibration/run_cloud_md_r2.py` (incl. commit `94edf51`), `scripts/r2_calibration/run_af3_controls_r2.py`, `scripts/xval_optionA/score_xval_tier1.py`, `docs/fto_patent_audit_2026-12-17/our_candidates_catalog.json`, `work:<DATA_ROOT>/peptide_tag/runs/{locked_audit_tables_2026-12-17.md,anonymized_id_map_internal.json,contenders_extra_metrics_2026-12-17.json}`, live `work`/`cloud` TI-MD & apo-MD `_summary.json`s, `xval_tier1` AF3 PAE matrices, and 2024–2026 primary literature via web search.

---

## Executive Summary Scorecard

| # | Section 4 Claim / Proposed Fix | Verdict | Core Evidence Summary |
|---|---|---|---|
| **1.1** | 2025–2026 *de novo* catalytic attrition benchmarks (`arXiv:2610.24437`, Lauko *Science* 2025, RFD4-Proteina Nov 2026, `dnIPB` *JACS* 2025, Eyring `158×`/`4,624×`, Hu *JACS* 2011) | **`PARTIALLY TRUE / NUANCED`** | All 6 papers & Eyring math verified real/exact, but multi-turnover hydrolase/ligase attrition slightly overstates single-turnover isopeptide risk; still confirms catalysis is Risk #1. |
| **1.2** | `build_ti_openmm.py` models chirally locked zwitterionic `TI_ASP_4H` (missing neutral-TI $\text{H}_2\text{O}$ elimination $\Delta G^\ddagger \approx 24.4\text{ kcal/mol}$ & NAC attack) | **`CONFIRMED — ACTION REQUIRED`** | Verified verbatim at `build_ti_openmm.py:3,872-1029` (`k_chiral=83.68`, `TI_ASP_4H` zwitterion, zero barrier/NAC sampling). |
| **1.3** | `DN-HP-106A/B` (`bb08 res3`/`az21`) bifurcated `rep2`/`rep3` may reflect a real dead Michaelis basin (`Keeble` *PNAS* 2019, `Braun` *Nature* 2025) | **`CONFIRMED — ACTION REQUIRED`** *(Worse than auditor knew!)* | Today's post-patch (`94edf51`, `dt=1.0 fs`) `20 ns` `rep1` **FAILED WITHOUT chiral flip** (`chiral=1.0`, `d_glu_leave = 4.503 / 4.286 Å`, `p_glu_near_lys_3p3 = 0.93–0.99`). Both `bb08` leads are now **`1/3 PASS`** (`rep2` was pre-patch `dt=1.5 fs`!). |
| **1.4** | Triad `pKa` mis-tuning (`DN-LIN-98A=9.785`, `DN-LIN-106B=9.008`, `DN-LIN-104C-WT=4.11`, `NAT-SPLIT-91B=5.844 < 6.5`); add `6.5 <= pKa_Glu <= 8.3` + MD-ensemble PROPKA3/RISM + CpHMD | **`CONFIRMED — ACTION REQUIRED`** *(Upper bound as soft flag)* | **8/8 working natural controls** sit strictly in `pKa_acid ∈ [6.85, 7.81]`. `DN-LIN-98A` (`9.785`) shows `0.65–0.94` Glu-spectator H-bond; `DN-LIN-106B` (`9.008`) already died `0/2` TI today; `NAT-SPLIT-91B` (`5.844`) violates our own `>=6.5` Glu floor. |
| **2.1** | High *de novo* toxicity/aggregation (`ToxSynFilter` `30%` of `6,759`, `K+E < 30%`, Arg preservation; `Bits to Binders` `43.2%`; `dnIPB-3` random coil; `dnIPB-2` `9MXX` hexamer; Bozkurt 2026 amyloid) | **`CONFIRMED — ACTION REQUIRED`** *(Massive blind spot!)* | **5/5 (100%) active de novo Catchers violate `K+E < 30%` (`30.2–38.8%`) and 4/5 have `0.0% Arg`** (vs `0/19` natural controls `>25%` `K+E`, `1.7–6.6%` Arg). *(Minor citation slip: BioEmu is **Science** 2025, not Nature Methods.)* |
| **2.2** | Zero apo MD on `DN-LIN-98A`/`106B`/`104C-Y66F*`/`NAT-SPLIT-91B`; `5 ns` apo MD `AUROC = 0.21–0.33` (`0/3` spec) on insoluble kinetic traps | **`PARTIALLY TRUE / NUANCED`** | Stale on `DN-LIN-98A` (now `3/3` TI PASS + `5 ns` apo `310 K = 2.24 Å`, though **`350 K = 3.763 Å > 3.5 Å`**, `max = 6.61 Å` on `1-20` flap) & `DN-LIN-106B` (already dead `0/2` TI). **Confirmed** on `5 ns` apo MD `AUROC = 0.212–0.325` (`0/3` spec). |
| **3.1** | Linear-tag conformational entropy penalty (`BoltzGen` `300 µM` linear vs `88%` cyclic; `Pomplun` BindCraft `0/10` PD-1/PD-L1; Rose `PNAS` 2006 `4.8–11.2 kcal/mol` hairpin advantage) | **`PARTIALLY TRUE / NUANCED`** | Lit & math verified real/exact, but overstated for $\beta$-strand-complementation Catchers (`SpyTag003` is a 16-aa linear strand at `5.5×10^5 M^-1 s^-1`) and overestimates uncyclized linear $\beta$-hairpin (`T2_WT`) pre-organization. |
| **3.2** | Cargo-fusion steric arrest (`Keeble` 2021 `>6,000×` sfGFP Loop A collapse to `87 M^-1 s^-1`), `NAT-SPLIT-94A-Tsteer2` CI straddling `0.60`, missing WT decoy screen, same-model AF3 decoys | **`PARTIALLY TRUE / NUANCED`** *(Action required on terminal cargo + orthogonal decoys)* | `Keeble` 2021's `>6,000×` drop is **internal-loop** (Round 2 scope; Round 1 is N/C termini ONLY per `AGENTS.md`). **Confirmed** that full-length terminal cargo (`score_xval_tier1.py`) & `NAT-SPLIT-94A` WT/orthogonal decoys MUST run pre-order. |
| **3.3** | Rank 3 Fix #1: Enforce **`ipSAE_min > 0.61`** + `ipSAE_min*(dG/dSASA) < -1.5` + `Pinc >= 0.45` + 3-predictor co-folding (`AF3+Boltz-2+Protenix`) + relaxed Rosetta (`sc>=0.65, pack>=0.60`) | **`REFUTED / OVERSTATED BY AUDITOR`** *(on `ipSAE_min > 0.61`!)* | **MATHEMATICALLY BROKEN on 12–23 aa Tags:** `C->T` clamps `d0(n_i)=1.0 Å`, killing **7/7 (0% sensitivity!) real positive controls** (`Spy003 = 0.218`, `Spy001 = 0.285`, `Lemon = 0.271`, `Dog = 0.360`, `Snoop = 0.336`) and **8/8 leads** (`0.189–0.467`). Keep orthogonal co-folding & `Pinc`; NEVER use `ipSAE_min > 0.61`! |

---

## Detailed Claim-by-Claim Cross-Check

### Rank 1: Catalytic Arrest ($\Delta G^\ddagger$, Electrostatic Mis-Tuning, Diastereomeric Bifurcation)

#### 1.1 Literature Attrition Benchmarks & Eyring Energetics — **`PARTIALLY TRUE / NUANCED`**
- **Literature verification (all 6 citations REAL and accurately represented):**
  - `arXiv:2610.24437` (Zhang et al., Oct 2026, *"Do in-silico metrics filter designed enzymes for catalysis?"*): real benchmark of 33 metrics showing vast majority of filter-passing metallohydrolases (192 tested) lacked kinetic activity.
  - Lauko et al., *Science* 2025 (`PMC12288761`): real; Round 1 esterase hit rate `1.6%` (`2` active) rose to `5.2%` (`10` active) in Round 2 using PLACER ensemble preorganization.
  - RFD4-Proteina (`10.64898/2026.11.12.766037`, Nov 2026): real IPD/NVIDIA preprint covering phosphotriesterases and enantioselective amide-forming ligases.
  - Srisantitham et al., *JACS* 2025 (`PMC12065602`): real (`dnIPB-1/2/3`, RrgA-derived isopeptide design; `dnIPB-3` random coil; `dnIPB-2` PDB `9MXX`).
  - Hu et al., *JACS* 2011 (`PMC3081525`): real QM/MM-MFEP on Spy0128 (`~7–7.5 kcal/mol` catalyzed electrostatic/PT effect vs `~50–54 kcal/mol` uncatalyzed/unassisted routes).
  - **Eyring arithmetic verified exact:** At $T=298.15\text{ K}$, $RT = 0.59248\text{ kcal/mol}$; $\exp(3.0/RT) = 158.1\times$ and $\exp(5.0/RT) = 4,624.5\times$.
- **Nuance:** Multi-turnover enzyme benchmarks (hydrolases/ligases requiring substrate entry, multi-step TS stabilization, and product release) slightly overstate failure rates for irreversible single-turnover isopeptide ligation. Moreover, `ctl_dnipb1_split` (`wat4=1.25`, `apo=4.04/4.61 Å`) and `ctl_dnipb2_split` (`wat4=1.09`, `pKa=5.10`) fail our existing TI-MD gate (`locked_audit_tables_2026-12-17.md:83,86`), whereas static AF2/AF3 filters missed them. Nonetheless, catalytic arrest remains the #1 physical failure mode for de novo leads.

#### 1.2 Classical Zwitterionic `TI_ASP_4H` vs. Rate-Limiting Neutral-TI Dehydration ($\Delta G^\ddagger$) — **`CONFIRMED — ACTION REQUIRED`**
- **Code verification:** `scripts/r2_calibration/build_ti_openmm.py:3,651-869,872-1029` explicitly constructs a **covalent zwitterionic** `TI_ASP_4H` (`N.4` ammonium `NZ` + `-0.88e` oxyanion `OD1`), pre-pyramidalizes `CG-NZ` to `1.65 Å` at `t=0`, and locks chirality with `CustomTorsionForce` (`k_chiral = 83.68 kJ/mol/rad^2`, `theta0 = ±0.6154 rad`, `lines 1020-1028`).
- **Biophysical blind spot confirmed:** As established by Hagan et al. (2010) and Reddington & Howarth (*Curr. Opin. Chem. Biol.* 2015, ref 53), rate-limiting $\text{H}_2\text{O}$ elimination (`102 kJ/mol ≈ 24.4 kcal/mol`) proceeds from the **neutral** gem-diol/hemiaminal TI via Glu77-mediated proton shuttling. Our classical TI-MD verifies *geometric competence & dryness of a forced zwitterionic intermediate*, NOT nucleophilic-attack NAC formation or neutral-TI dehydration $\Delta G^\ddagger$.
- **Concrete minimal fix & cost:**
  1. Run `3 × 20–50 ns` **unbiased non-covalent pre-reactive holo MD** (`amber19/ff19SB+OPC`, `no-HMR`, evaluating neutral `LYN/ASH/GLH` and canonical `LYS+/ASP-/GLU-`) on Round 1 finalists (`~1.5–3 hr/lead` on `cloud` RTX 4090 / Colab `L4`) to quantify NAC (`d(NZ–CG) ≤ 3.5 Å`, Bürgi–Dunitz `107 ± 15°`) and Re/Si attack face.
  2. Run **condensed-phase `AIMNet2-CPCM` or `B3LYP-D3/MM` / `EMLE-MACE` barrier scans** on `5` NAC frames for top `3–5` finalists only vs `Spy003` (`~1–2 hr` total on `work:0` A100).

#### 1.3 `DN-HP-106A/B` (`bb08 res3`/`az21`) Diastereomeric Bifurcation & Post-Patch `rep1` Collapse — **`CONFIRMED — ACTION REQUIRED` (ESCALATED)**
- **New disk evidence makes this MUCH MORE URGENT than Section 4 realized:**
  - Today (`2026-12-17 15:42–15:44 CST`), both `20 ns` post-patch (`94edf51`, `dt=1.0 fs`) `rep1` trajectories finished on `cloud` (`<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage3_md/`):
    - **`DN-HP-106A` (`res3_D41S_K43E_0cys`) `rep1`:** `chiral = 1.0` (`omega = -36.96°`), `wat4 = 0.000`, `hbProt = 0.985`, `core_rmsd = 0.940 Å`, **YET `mean_d_glu_leave_A = 4.503 Å` (`> 3.25 Å` FAIL; `p_glu_near_leave_3p5 = 0.0375`, `p_glu_near_lys_3p3 = 0.9325`, `d_glu_lys = 3.025 Å`)**.
    - **`DN-HP-106B` (`az21_dc3_E78Q_0cys`) `rep1`:** `chiral = 1.0` (`omega = -36.33°`), `wat4 = 0.048`, `hbProt = 0.960`, `core_rmsd = 1.133 Å`, **YET `mean_d_glu_leave_A = 4.286 Å` (`> 3.25 Å` FAIL; `p_glu_near_leave_3p5 = 0.0225`, `p_glu_near_lys_3p3 = 0.990`, `d_glu_lys = 2.951 Å`)**.
  - **Both `DN-HP-106A` and `DN-HP-106B` now stand at `1/3 PASS` in 20 ns TI-MD** (failing our own `>= 2/3` gate!). Crucially, **`rep1` failed WITHOUT a chiral flip** — `Glu` remained locked in a tight salt-bridge/H-bond with `Lys` (`93–99%` frames) and failed to reach leaving `OD2` (`2–4%` frames).
  - **Pre-patch confound uncovered (`git show 94edf51`):** The ONLY passing 20-ns rep (`rep2`, `d_leave = 2.969 / 2.948 Å`) ran **pre-patch at `dt=1.5 fs`** (before commit `94edf51` fixed `OD1/CB--HD2` `1-4` attenuation and `prot_h_idx` zero-LJ `1-4` singularities in `build_ti_openmm.py:1101-1112` & `run_cloud_md_r2.py:1645-1662`), as did `bb08`'s `6/6` Stage-2 2-ns reps! Thus `rep2` may have been artificially pulled tight by unpatched `1-4` electrostatics.
  - **Cross-lead chirality split:** `w7_L98_310x_1_s4` (`rep1/2: -37.35°/-37.02°` vs `rep3: +36.75°`) and `w7_L106_H78F_S42V` (`rep1: +37.46°` vs `rep2: -37.36°`) also patch opposite diastereomers across AF3 seeds.
  - **Literature check:** Keeble et al. (*PNAS* 2019, ref 71) genuinely showed `>= 2` non-covalent complex conformations via stopped-flow FRET (with `~80%` primary amplitude in follow-up FRET kinetics); Braun et al. (*Nature* 2025, ref 73) genuinely required MD+EVB to resolve 180°-inverted binding modes.
- **Concrete minimal fix & cost:** Re-run `bb08 res3/az21 rep2` **post-patch (`94edf51`, `dt=1.0 fs`, `20 ns`)** (`~2.1 hr` on `cloud:0,1`) immediately alongside unbiased pre-reactive holo MD (`3 × 50 ns`, `~4 hr`) to decide whether `bb08` stays primary workhorse or must be demoted/re-engineered around `Glu87` reach.

#### 1.4 Triad `pKa` Mis-Tuning & Two-Sided `6.5 <= pKa_Glu <= 8.3` Gate — **`CONFIRMED — ACTION REQUIRED` (Nuanced Cutoff)**
- **Controls proof (`locked_audit_tables_2026-12-17.md:69-76`):** Every single one of our **8/8 working natural controls** falls in a remarkably narrow band of `PROPKA3 pKa_acid ∈ [6.852, 7.806]` (`ctl_dog=6.852`, `ctl_spy003=6.962`, `ctl_lemon=7.182`, `ctl_snoopjr=7.183`, `ctl_spy002=7.235`, `ctl_snoop=7.239`, `ctl_spy001_dN1dC2=7.392`, `ctl_spy001=7.806`). Zero working controls exceed `8.0`!
- **Lead audit against disk:**
  - `DN-LIN-98A` (`w7_L98_310x_1_s4`): `pKa_acid = 9.785` — and its new TI-MD (`rep1–3`) reveals a persistent **Glu-spectator H-bond (`mean_n_hb_glu_spectator = 0.65–0.875` in TI, `0.93–0.94` in apo)** plus razor-edge `d_glu_leave = 3.184–3.249 Å` (vs `3.25 Å` cutoff).
  - `DN-LIN-106B` (`w7_L106_H78F_S42V`): `pKa_acid = 9.008` — **already failed `0/2` TI-MD today** (`wat4 = 0.625 / 0.475`, `rep2 d_leave = 3.606 Å`), matching its prior `AIMNet2 Check A = False`.
  - `DN-LIN-104C-Y66F*`: pre-AF3 `pKa_acid = 8.959–9.197` (WT `4.11` due to Tyr66 spectator).
  - `NAT-SPLIT-91B` (`E6MHV8_500`): `pKa_acid = 5.844` — **confirmed violation of our own `AGENTS.md` `>= 6.5` catalytic Glu floor** (`5.8` is for catalytic `Asp`, not `Glu`).
- **Nuance & minimal fix:** Static single-snapshot PROPKA3 has `±1.0–1.5` pKa noise on buried hydrophobic cores; therefore enforce **`pKa_Glu > 8.3` as a mandatory escalation trigger (NOT blind single-frame hard kill)** requiring **25-frame MD-cluster PROPKA3 + 3D-RISM** (`~5 min` CPU/lead) and **10–20 ns GBNeck2 CpHMD across pH 5.5–8.0** (`~1–2 hr` GPU/lead on top `3–5` finalists). Enforce `< 6.5` Glu floor strictly on `E6MHV8_500` unless MD-ensemble PROPKA3/CpHMD lifts `pKa_Glu >= 6.5`.

---

### Rank 2: Apo Misfolding, Kinetic-Trap Aggregation, Cleft Collapse, and *E. coli* Toxicity

#### 2.1 *E. coli* Toxicity (`K+E` Bias, Zero Arg), Amyloid Propensity, and Higher-Order Oligomerization — **`CONFIRMED — ACTION REQUIRED`**
- **Literature verification:**
  - `ToxSynFilter` (`2026.12.04.771467`, Dec 2026): **REAL** — confirms `~30%` of `~6,759` designed binders showed *E. coli* fitness/toxicity burden linked to MPNN compositional bias.
  - `Bits to Binders` (Kosonocky et al., `2026.03.03.709355`, Mar 2026): **REAL** — `12,000` AI CAR-T designs benchmarked.
  - `dnIPB-3` random coil (`PMC12065602`, *JACS* 2025) & `dnIPB-2` homo-hexamer (`PDB 9MXX`): **REAL**.
  - Bozkurt 2026 (`10.64898/2026.04.13.718094`, *"Beyond Structure and Affinity"*): **REAL** — identifies whole-sequence amyloid propensity as a transferable developability signal across CAR-T/EGFR benchmarks.
  - **Minor citation error caught:** Section 4 cites **BioEmu** as *Nature Methods* 2025 (ref 77); the primary BioEmu paper (Lewis et al., Microsoft Research) was published in ***Science*** (Aug 2025, `10.1126/science.adv9817`), while *Nature Methods* (`22, 2008`, 2025) only published a Research Highlight commentary.
- **Devastating disk verification on our own Catcher sequences (`docs/fto_patent_audit_2026-12-17/our_candidates_catalog.json`, `w8_L104` AF3 JSON, `xval_tier1` controls):**

| System | Type | Length | `K+E %` | `K %` | `E %` | `Arg %` | Net `q` | Status vs `ToxSynFilter` (`K+E < 30%`, Arg) |
|---|---|---|---|---|---|---|---|---|
| `DN-HP-106A` (`res3_D41S_K43E_0cys`) | De novo | 106 | **37.7%** | 13.2% | 24.5% | **0.0%** | `-17` | **FAIL** (`K+E` high, `0` Arg, extreme `-17`) |
| `DN-HP-106B` (`az21_dc3_E78Q_0cys`) | De novo | 106 | **30.2%** | 17.0% | 13.2% | **0.0%** | `-3` | **BORDERLINE/FAIL** (`0` Arg) |
| `DN-LIN-98A` (`w7_L98_310x_1_s4`) | De novo | 98 | **38.8%** | 15.3% | 23.5% | **0.0%** | `-12` | **FAIL** (`K+E` high, `0` Arg) |
| `DN-LIN-106B` (`w7_L106_H78F_S42V`) | De novo | 106 | **38.7%** | 14.2% | 24.5% | 3.8% | `-8` | **FAIL** (`K+E` high; also dead `0/2` TI) |
| `DN-LIN-104C-WT` (`w8_L104_310x_48_s5`) | De novo | 104 | **33.7%** | 14.4% | 19.2% | **0.0%** | `-9` | **FAIL** (`K+E` high, `0` Arg) |
| `NAT-SPLIT-94A` (`A0A9X2H4H0_402`) | Natural | 94 | 5.3% | 1.1% | 4.3% | 2.1% | `-12` | PASS |
| `NAT-SPLIT-91B` (`E6MHV8_500`) | Natural | 91 | 17.6% | 6.6% | 11.0% | 6.6% | `-2` | PASS |
| `SpyCatcher003` / `Dog` / `Snoop` / `Lemon` | Controls | 107–116 | **13.3–15.0%** | 4.3–9.3% | 5.3–10.3% | **1.7–4.7%** | — | **0/19 natural controls exceed `25%` `K+E`** |

  - **100% (5/5) of our de novo leads exceed `30% K+E` and 4/5 contain ZERO arginines** — textbook low-temperature SolubleMPNN `K/E` supercharging!
  - **Extra hidden apo risk found on disk (`bb08` 50 ns apo MD):** `res3_D41S_K43E_0cys` and `az21_dc3_E78Q_0cys` have rock-solid `core_rmsd = 1.30 / 1.23 Å`, **yet `p_open = 0.0` (`p_closed = 0.998–0.999`, `mean_d_wall = 7.23 / 5.58 Å`, `mean_n_HB_cross = 3.46 / 3.18`, `0` opening transitions in 50 ns)** — confirming cleft-collapse kinetic drag is non-trivial even in Track 1 (though natural controls also sample closed clefts in short apo MD).
- **Concrete minimal fix & cost:**
  1. Immediately score all finalists (and gate Wave-9 MPNN) with **`ToxSynFilter` / `K+E < 30%` + `Arg >= 2%`** (resample non-interface surfaces at `T = 0.3–0.5`), **amyloid aggregation** (Aggrescan/Waltz/TANGO), and **SAP + PPC** (`~10 min` CPU/GPU; **keep `DH150mM` alongside SAP+PPC** rather than dropping it, since `DH150mM` catches poly-anionic sticky traps).
  2. Run **`apo4x` / `apo6x` AF3/Boltz-2 oligomer screens** on top `6` finalists (`~15–20 min` on `work:0`) to catch `dnIPB-2`-style homo-hexamers invisible to `apo2x`.

#### 2.2 Missing Apo MD & `5 ns` Apo MD `AUROC = 0.21–0.33` — **`PARTIALLY TRUE / NUANCED`**
- **Stale vs. current disk state:**
  - `DN-LIN-98A` (`w7_L98_310x_1_s4`) **now has completed Stage-2 MD** (`work:<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/`): `3/3` TI-MD PASS (`dL = 3.222 / 3.184 / 3.249 Å`, `wat4 = 0.000`, `hbTri = 1.0/1.0/0.8`), `5 ns` apo `310 K` PASS (`mean_core_rmsd = 2.240 Å <= 3.0`, `max = 3.093 Å`), **HOWEVER `5 ns` apo `350 K` FAILED raw threshold (`mean_core_rmsd = 3.763 Å > 3.5 Å`, `max = 6.606 Å`)** due to N-terminal `1-20` flap motion — validating the need for the `50 ns` `310 K` apo MD already queued in Colab Priority 2!
  - `DN-LIN-106B` (`w7_L106_H78F_S42V`) already failed `0/2` TI-MD (`wat4 = 0.625 / 0.475`) and is eliminated.
  - `NAT-SPLIT-91B` (`E6MHV8_500`) & `w8_L104_310x_48_s5` are already in Colab Priority 1 MD queue; `DN-LIN-104C-Y66F*` still awaits AF3 -> MD.
- **Confirmed:** `5 ns` apo MD truly has `AUROC = 0.2121–0.3250` (`0/3` specificity on `ctl_3kptN`, `ctl_3phs`, `ctl_r2`; `locked_audit_tables_2026-12-17.md:62`). As `AGENTS.md` already recognizes, `5 ns` apo MD is strictly a barrierless blowout guard (which successfully caught `3/4` Batch-1 natural splits at `4.75–11.19 Å`), NOT a kinetic-trap solubility classifier. Add `50 ns` apo MD (and optional `BioEmu` 1,000-sample ensemble, `~5 min/lead` GPU) on Round 1 finalists.

---

### Rank 3: Weak $K_d$ (Linear-Tag Entropy), Cargo-Fusion Sterics, and Off-Target Promiscuity

#### 3.1 Linear-Tag Conformational Entropy Handicap — **`PARTIALLY TRUE / NUANCED`**
- **Literature & math verified:**
  - `BoltzGen` (`2025.11.20.689494`, Nov 2025): **REAL** (Peptide 23 linear SPR $K_D = 300\ \mu\text{M}$ vs higher confirmation for cyclic peptides).
  - Pomplun et al. (*ACS Chem. Biol.* 2025, `20(12):2991–2998`): **REAL** — MDM2 `7/15` (`65–165 nM`), WDR5 WBM `6/9` (`219–650 nM`, `39 nM` hydrocarbon-stapled), `0` detectable on PD-1/PD-L1.
  - Rose et al. (*PNAS* 2006) `~1 kcal/mol/res` backbone restriction & arithmetic (`4.8–11.2 kcal/mol` = `3.3×10^3` to `1.6×10^8×` $K_d$ factor) are exact.
- **Why overstated for Catcher/Tag systems:**
  1. `BoltzGen`/`BindCraft` linear peptide failures occurred on flat surfaces (`PD-1/PD-L1`) or shallow small pockets (`RagA:RagC`), whereas Catcher clefts bury a linear $\beta$-strand with `8–12` cooperative backbone H-bonds + hydrophobic core intercalation — proven by **linear 16-aa `SpyTag003`** achieving `k_2 = 5.5 × 10^5 M^-1 s^-1` and sub-$\mu$M/nM non-covalent affinity (`Spy003_E77Q`).
  2. The auditor's `4.8–11.2 kcal/mol` relative advantage assumes an uncyclized 16-aa linear $\beta$-hairpin (`T2_WT`, zero disulfide/staple) is `~60%` pre-organized in solution, whereas short linear hairpins in water are typically only `5–30%` folded unless explicitly verified.
- **Concrete minimal fix & cost:** Run `50–100 ns` free-peptide explicit-solvent MD (`ff19SB+OPC`, tiny `~5k`-atom boxes, **`~20–30 min` total** for all `5–8` finalist Tags on 1 GPU) to reject Tags with hydrophobic self-collapse or helical traps and directly measure `T2_WT` hairpin pre-organization.

#### 3.2 Full-Length Cargo Steric Arrest & Orthogonal Decoy Screening — **`PARTIALLY TRUE / NUANCED` (Action Required on Terminal Cargo + Decoys)**
- **Scope refutation (`Keeble` *Cell Chem. Biol.* 2021):** The cited `>6,000-fold` rate drop (`5.5×10^5` -> `87 ± 8 M^-1 s^-1` in sfGFP Loop A) and HaloTag7 insolubility are **internal-loop insertion** results (verified). Per `AGENTS.md` (PI Directive `2026-12-14/15`), **Round 1 tests ONLY unobstructed N/C termini**, with internal loops deferred to Round 2 winners. Citing internal-loop collapse as a Round 1 failure probability conflates Round 1 and Round 2 scope.
- **Confirmed action items:**
  1. **Promote our existing 5-Point Full-Length Terminal Cargo Gate** (`scripts/xval_optionA/score_xval_tier1.py:376-468`: `sfGFP` N/C, `MBP` N/C, dimeric `1HZH Fc`, `nontag_ipSAE <= 0.05`, `host_core_rmsd <= 1.5 Å`, `0` host-tail hijack) ahead of Round 1 gene ordering (`~1–2 hr` on `work:0` for top `6–8` finalists).
  2. **Close decoy gaps verified on disk (`locked_audit_tables_2026-12-17.md:105-106`):** `NAT-SPLIT-94A` WT currently has `scr_v2 = [MISSING]`, and `NAT-SPLIT-94A-Tsteer2` has `holo_ipSAE = 0.6430 ± 0.0392` (95% CI straddling `0.60`). Run `scr_v2` on `NAT-SPLIT-94A` WT + orthogonal **Boltz-2** decoy check (`5–10` scrambled + `4–5` cross-cognate tags + bare `sfGFP`, `~45 min` on `work:0`) before ordering.

#### 3.3 Rank 3 Fix #1: `ipSAE_min > 0.61` & `ipSAE_min × (dG/dSASA) < -1.5` — **`REFUTED / OVERSTATED BY AUDITOR` (Broken on Short Tags!)**
- **Irrefutable disk & code proof (`scripts/r2_calibration/run_af3_controls_r2.py:429-451` & `work:<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/`):**
  - Dunbrack's `ipSAE` defines `d0(n_i) = max(1.0, 1.24*(n_i - 15)^(1/3) - 1.8) if n_i > 27 else 1.0`.
  - In direction **`C -> T`**, the target chain is a `12–23 aa` peptide Tag (`n_i <= L_T < 27`), which **clamps `d0 = 1.0 Å`** (vs `~3.4 Å` for `T -> C`). Even at `1.0 Å` PAE, `1/(1 + (1.0/1.0)^2) = 0.50`!
  - **Direct measurement across ALL 7 real published positive controls (`N = 25` AF3 models each) & our advancing leads:**

| System | `N` models | `ipSAE (C->T)` = **`ipSAE_min`** | `ipSAE (T->C)` = `ipSAE_max` | Verdict under Auditor's `ipSAE_min > 0.61` |
|---|---|---|---|---|
| `ctl_spy003` (SpyCatcher003 / SpyTag003) | 25 | **0.2180** | 0.6453 | **KILLED (FN)** |
| `ctl_spy001` (SpyCatcher001 / SpyTag001) | 25 | **0.2847** | 0.7088 | **KILLED (FN)** |
| `ctl_spy001_dN1dC2` | 25 | **0.4278** | 0.8798 | **KILLED (FN)** |
| `ctl_lemon` (LemonCatcher / LemonTag) | 25 | **0.2708** | 0.6818 | **KILLED (FN)** |
| `ctl_dog` (DogCatcher / DogTag) | 25 | **0.3598** | 0.7874 | **KILLED (FN)** |
| `ctl_snoop` (SnoopCatcher / SnoopTag) | 25 | **0.3363** | 0.8023 | **KILLED (FN)** |
| `ctl_snoopjr_snoopc` | 25 | **0.3517** | 0.8092 | **KILLED (FN)** |
| `DN-HP-106A` / `DN-HP-106B` | 25 | **0.4626 / 0.4673** | 0.9050 / 0.9065 | **KILLED** |
| `DN-LIN-98A` / `DN-LIN-106B` / `DN-LIN-104C-WT` | 15 | **0.3438 / 0.4001 / 0.3871** | 0.8230 / 0.9095 / 0.8747 | **KILLED** |
| `NAT-SPLIT-94A` / `Tsteer2` / `NAT-SPLIT-91B` | 15 | **0.2474 / 0.1887 / 0.3030** | 0.7125 / 0.6430 / 0.7806 | **KILLED** |

  - **Sensitivity on real positive controls = `0/7 (0.0%)`!** Overath et al. (`2025.08.14.670059`, ref 3) calibrated `ipSAE_min > 0.61` on **miniprotein binders (`L >= 50` on both chains)** where `d0` is never clamped to `1.0 Å`. Remarkably, the auditor even mentioned `L < 27 d0 distortion` (ref 25) in the same sentence while uncritically importing `0.61`!
  - **What to KEEP from Fix #1:** Run **Boltz-2 (+ Chai-1/Protenix)** orthogonal co-folding (`interface RMSD <= 2.0 Å`, `~1 hr` on `work:0` for top `6–8` finalists) and report `Pinc` (size-invariant) alongside **calibrated** `ipSAE_min >= 0.22` (anchored to `Spy003 = 0.218`) — NEVER `> 0.61`.
  - **Nuance on Rosetta relaxation:** `packstat` (`AUROC=0.850`, `p=0.0053`) and `sc_value` (`AUROC=0.800`, `p=0.0194`) DO have validated power on `N=23` controls, so relaxing Stage-1A triage slightly for de novo $\alpha$-helical backbones (`packstat >= 0.60`, `sc >= 0.72`) is sensible, while `sc >= 0.65` is unnecessarily loose (all `8/8` working controls are `>= 0.758`, and all `5` de novo leads are `>= 0.725`).

---

## Prioritized Minimal Action List Before Round 1 Gene Order

1. **Immediate (`~2 hr`, `cloud:0,1`):** Re-run `bb08` (`res3`/`az21`) `rep2` **post-patch (`94edf51`, `dt=1.0 fs`, `20 ns`)** to resolve whether `rep2` PASS was a pre-patch artifact vs `rep1` (`4.50/4.29 Å`, `chiral=1.0`) failure.
2. **Immediate (`~10 min` CPU + Wave-9 config):** Add **`ToxSynFilter` (`K+E < 30%`, `Arg >= 2%`, SolubleMPNN `T=0.3–0.5`) + amyloid + SAP/PPC** to surface-rescue `bb08`/`w7_L98`/`w8_L104` (currently `30.2–38.8% K+E`, `0% Arg`!) and gate Wave-9 before launch.
3. **Pre-Order Finalist Gate (`~4–6 hr` GPU total across top `5–6` finalists):**
   - `3 × 20–50 ns` **unbiased non-covalent pre-reactive holo MD** (NAC + Re/Si face + 25-frame MD-cluster PROPKA3/3D-RISM) + **CpHMD (`10–20 ns`)** for `pKa_Glu > 8.3` or `< 6.5` (`w7_L98`, `w8_L104_Y66F*`, `E6MHV8_500`).
   - **5-snapshot `AIMNet2-CPCM` / ML-MM barrier check** vs `Spy003` + **`50–100 ns` free-peptide MD** (`ff19SB+OPC`, `~30 min` total).
   - **Orthogonal Boltz-2 co-folding + decoys + `apo4x/6x` oligomer check** + **5-point terminal cargo gate** (`sfGFP` N/C, `MBP` N/C, dimeric `1HZH Fc`, `nontag_ipSAE <= 0.05`) using `Pinc` and `Spy003`-calibrated `ipSAE_min >= 0.22` (NEVER `> 0.61`).
