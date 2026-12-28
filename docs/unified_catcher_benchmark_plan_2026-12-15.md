# Unified Catcher/Tag Benchmark & Compute-ROI Calibration Plan (`peptide_tag`)

**Date:** `2026-12-15`  
**Author:** `Researcher` (Literature & Benchmark Specification)  
**Target Repo:** `<CONTROL_ROOT>/peptide_tag/`  
**Upstream Authority:** [`AGENTS.md`](file://<CONTROL_ROOT>/peptide_tag/AGENTS.md) · [`config/gates_v3_0_locked.yaml`](file://<CONTROL_ROOT>/peptide_tag/config/gates_v3_0_locked.yaml) · [`controls_v2_manifest.tsv`](file://<CONTROL_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_manifest.tsv) · [`controls_v2_verified.json`](file://<CONTROL_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json)  
> **Note (`2026-12-21`):** Literature panel provenance remains active; operational gate thresholds and host-AF3 scope are governed strictly by `config/gates_v3_0_locked.yaml` and `AGENTS.md` (no `sfGFP`/`MBP` host AF3; `Fc + DLL4-C3` deferred).

---

## 1. Executive Mandate & Anti-Cherry-Picking Law

1. **ONE Unified Real Catcher/Tag Panel (`N = 21` Verified Pairs):**
   - **Zero arbitrary non-catcher proteins** and **zero un-assayed computational designs** (`v43_bb03`, `bb04_v04`, and unlabeled `9N2X` proxy are excluded from quantitative benchmark AUROC/Spearman statistics and tracked separately as internal MD checks).
   - Every control is a **real published spontaneous covalent Catcher+Tag pair (or published single/multi-point mutant)** with verified wet-lab ground truth ($k_2$, solubility/expression, termini vs. internal-loop outcome, and primary-literature failure mechanism).
   - **Identical Panel Across Every Tier:** Tier 0, Tier 1, Tier 2, and (if triggered) Tier 3 MUST evaluate the **exact same 21-control panel** with zero per-task cherry-picking.
2. **Statistical Rigor Law:** Every benchmarked metric MUST report **`mean ± SD`** over explicit replicates (`N = 5` models in Tier 0; `N = 5` seeds = `25` models/pair in Tier 1; `N = 3` independent `10–20 ns` MD trajectories in Tier 2), **`AUROC`**, **Spearman $\rho$** vs. $\log_{10} k_2$, and **two-sided Mann–Whitney $U$ $p$-value** across `Good` vs `Mid` vs `Bad`.
3. **Cheapest-Accurate-First ROI & Explicit Round 1 Cuts:**
   - Run **Tier 0 (`< 5 min`, CPU) → Tier 1 (`~1.5–2 h`, `work:0`) → Tier 2 (`~4–6 h`, `work:0`/Colab A100) → Conditional Tier 3 (`6–10 h` hard kill switch)**.
   - **EXPLICITLY CUT for Round 1:** **Stage 3 `FFS`** and **`Y66` cluster DFT** (`OXYANION_YOH_3H q=-1` and `Mech-A q=0`) are **cut as Round 1 hard-gating killers**.
4. **3D Visual Audit Host-Integrity & Dimeric Fc Correction:**
   - Enforce the **5 Hard Local Host-Integrity Gates** on every host-context model (`sfGFP`, `MBP`, `HaloTag7SS`, `1HZH`), AND **retract monomeric `1HZH_CH3_S428` `PASS`** in favor of **mandatory 2-chain dimeric `1HZH` Fc (`H+K`, with `A+B` N297 glycans)**.

---

## 2. Unified Real Catcher/Tag Benchmark Panel (`N = 21`)

**Provenance Key:**
- **`ON_DISK`:** Exact sequences and triad indices verified in [`controls_v2_manifest.tsv`](file://<CONTROL_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_manifest.tsv) / [`controls_v2_verified.json`](file://<CONTROL_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json) / [`run_af3_controls_r2.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r2_calibration/run_af3_controls_r2.py).
- **`NEW_LIT`:** Newly added control whose exact mutation is verified from primary literature via targeted `search_web` and constructed deterministically from an `ON_DISK` wild-type sequence.

### 2.1 Master Panel Table (`5` Good · `7` Mid · `9` Bad = `21` Real Pairs)

| Tier | `control_id` | Catcher (`len`) + Tag (`len`) | Chem | Provenance | Verified Wet-Lab Ground Truth ($k_2$, Solubility, Loop, Failure Mode) | Primary Citation / DOI |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **GOOD** | `ctl_lemon` | `LemonCatcher` (`116`) + `LemonTag` (`14`) | `Lys–Asp` | `ON_DISK` | **$k_2 > 5.5\times 10^5\text{ M}^{-1}\text{s}^{-1}$** (`>SC003/ST002` at pH 7.5; `>60%` `<5 min` pH 2.5, `0 °C`); monomeric soluble (`Tm apo 51.2–56.1 → holo 98.4–105.3 °C`). | Hammerschmid 2026 (`10.64898/2026.08.26.747387`) |
| **GOOD** | `ctl_spy003` | `SpyCatcher003` (`116` GAM / `113` core) + `SpyTag003` (`16`) | `Lys–Asp` | `ON_DISK` | **Termini:** **$k_2 = 5.5 \pm 0.6\times 10^5$**; soluble `>1 mM` (`15–30+ mg/L`, `Tm 54 → >95 °C`). **Axis-3 Loop FAIL:** `HaloTag7SS` = **`0%` soluble**; `sfGFP LoopA` = **`87 ± 8 M^-1 s^-1`** (`-6,320×` crash). | Keeble 2019 (`10.1073/pnas.1909653116`); Keeble 2022 (`10.1016/j.chembiol.2021.07.005`) |
| **GOOD** | `ctl_spy001` | `SpyCatcher001` (`116`) + `SpyTag001` (`13`) | `Lys–Asp` | `ON_DISK` | **$k_2 = 1.4\text{–}1.7\times 10^3\text{ M}^{-1}\text{s}^{-1}$** (`322` EGFP); soluble **`>110 mg/mL`** (`~7 mM` monomeric, `Tm ~50 → >95 °C`); terminal-only baseline floor. | Zakeri 2012 (`10.1073/pnas.1115485109`); Li 2014 (`4MLI`) |
| **GOOD** | `ctl_spy001_dN1dC2` | `SpyCatcher001 ΔN1ΔC2` (`84`) + `SpyTag001` (`13`) | `Lys–Asp` | `ON_DISK` (`run_af3_controls_r2.py`) | **$k_2 \approx 1.4\times 10^3\text{ M}^{-1}\text{s}^{-1}$** (`99.8%` 1-min retention vs WT); minimal `9.1 kDa` monomeric soluble crystal core (`4MLS` RMSD `0.88 Å`). | Li 2014 (`10.1016/j.jmb.2013.10.021`) |
| **GOOD** | `ctl_dog` | `DogCatcher` (`107` GAM / `104` core) + `DogTag` (`23`) | `Lys–Asn` | `ON_DISK` | **$k_2 = 760 \pm 20\text{ M}^{-1}\text{s}^{-1}$** (term); **`1,000 ± 80`** (`sfGFP LoopA`); **`HaloTag7SS` `98%` pass**; soluble `1.8 mM` (`6–8 mg/L`, `pI 5.67`). | Keeble 2022 (`10.1016/j.chembiol.2021.07.005`, `MZ365292`/`MZ365294`) |
| **MID** | `ctl_snoop` | `SnoopCatcher` (`113`) + `SnoopTag` (`12`) | `Lys–Asn` | `ON_DISK` | **Qualitative RT `<760 M^-1 s^-1`** (slower than `Dog`; optimal requires **`1.5 M TMAO`**, `10 µM 32 min`); soluble (`pI 7.17`, `GRAVY -0.753`); termini-only linear tag. | Veggiani 2016 (`10.1073/pnas.1519214113`); Keeble 2022 |
| **MID** | `ctl_snoopjr_snoopc` | `SnoopCatcher` (`113`) + `SnoopTagJr` (`12`) | `Lys–Asn` | `ON_DISK` | **Qualitative RT active** (cognate `D737S` N-strand pair with `SnoopCatcher`; slower/TMAO-assisted). | Buldun 2018 (`10.1021/jacs.7b13237`); Keeble 2022 Fig. S6 |
| **MID** | `ctl_sdy_dang_short` | `SdyCatcher_DANG_short` (`99`, `I34A ΔC6`) + `SdyTag` (`13`) | `Lys–Asp` | `ON_DISK` | **$k_2 = 75 \pm 10\text{ M}^{-1}\text{s}^{-1}$** (`73%` yield in 40 min pH 7, `25 °C`); **low expression `~1 mg/L`**. | Tan 2016 (`10.1371/journal.pone.0165074`, Table 2, Fig. 2C) |
| **MID** | `ctl_dog_r2c` | `R2Catcher_WT` (`104`) + `DogTag` (`23`) | `Lys–Asn` | `ON_DISK` | **$k_2 = 30 \pm 2\text{ M}^{-1}\text{s}^{-1}$** (`10×` faster than `R2Tag` via Tag hairpin optimization); **Catcher precipitates at `0.6 mM` (`4 mg/L`)**. | Keeble 2022 (`10.1016/j.chembiol.2021.07.005`, Fig. 1D) |
| **MID** | `ctl_sdy_wt_short` | `SdyCatcher_WT_short` (`99`, `Ile34 ΔC6`) + `SdyTag` (`13`) | `Lys–Asp` | `ON_DISK` | **`30%` yield** in 40 min (`~1 mg/L`; intact triad, **steric bulk of WT `Ile34`** slows rate vs `I34A` `73%`). | Tan 2016 (`10.1371/journal.pone.0165074`, Fig. 2A–C) |
| **MID** | `ctl_sdy_dang_long` | `SdyCatcher_DANG_long` (`105`, `+TLIVGD`) + `SdyTag` (`13`) | `Lys–Asp` | `ON_DISK` | **`26%` yield** in 40 min (`~1 mg/L`; **C-terminal `β9` `TLIVGD` autoinhibition** & dimer/self-occluding risk vs `ΔC6` `73%`). | Tan 2016 (`10.1371/journal.pone.0165074`, Fig. 2B–C) |
| **MID** | `ctl_spy001_sdytag` | `SpyCatcher001` (`116`) + `SdyTag` (`13`) | `Lys–Asp` | `ON_DISK` (`run_af3_controls_r2.py`) | **$k_2 = 1.0 \pm 0.17\text{ M}^{-1}\text{s}^{-1}$** (`7%` 40 min; **`-320×` cross-pair crash** from `Glu34–Asp119` rim electrostatic repulsion). | Tan 2016 (`10.1371/journal.pone.0165074`, Table 2) |
| **BAD (Cat)** | `ctl_spy001_e77d` | `SpyCatcher001_E77D` (`116`) + `SpyTag001` (`13`) | `Lys–Asp` | `ON_DISK` + **Verified** | **`<1%` / trace band only after `24 h`** (1-carbon `-CH2-` proton-shuttle misalignment; soluble, intact binding). | Khairil Anuar 2019 (`10.1038/s41467-019-09678-w`: *"still showed a small amount of reaction"*) |
| **BAD (Cat)** | `ctl_spy003_e77q` | `SpyCatcher003_E77Q` (`116`, `E80Q` GAM) + `SpyTag003` (`16`) | `Lys–Asp` | **`NEW_LIT`** (from `ctl_spy003`) | **`0%` covalent bond** (`SpyCatcher003EQ` catalytic general-acid/base knockout; retains tight non-covalent binding). | Keeble 2019 (`10.1073/pnas.1909653116`) |
| **BAD (Cat)** | `ctl_spy001_f75v_f92a_i3y` | `SpyCatcher001_F75V/F92A` (`116`) + `SpyTag001_I3Y` (`13`) | `Lys–Asp` | `ON_DISK` (`run_af3_controls_r2.py`) | **`14%` at `40:80 µM, 5 h, 4 °C`** (`0%` at `30:30 µM`), inverse T-dependence (**hydrophobic pocket cavity disruption**). | Liu 2017 (`10.1039/c7sc02686b`, Fig. 3A–B) |
| **BAD (Cat)** | `ctl_dnipb2_split` | `dnIPB-2_catcher` (`128`) + `dnIPB-2_tag` (`27`) | `Lys–Asn` | `ON_DISK` | **`~0.1 M^-1 s^-1`** (`~15%` at `15 µM, 24 h` **ONLY in `1.5 M TMAO, 37 °C`**; `~0%` in PBS; slow de novo split). | Srisantitham & Tezcan 2025 (`10.1021/jacs.5c03319`, `9MXX`) |
| **BAD (Cat)** | `ctl_dnipb1_split` | `dnIPB-1_catcher` (`88`) + `dnIPB-1_tag` (`23`) | `Lys–Asn` | `ON_DISK` | **`0%` split yield** even in `1.5 M TMAO, 37 °C, 24 h` (**under-stabilized `88-aa` Catcher; Tag splays away**). | Srisantitham & Tezcan 2025 (`10.1021/jacs.5c03319`, `9MXW`) |
| **BAD (Cat)** | `ctl_lemon_dead` | `LemonCatcher` (`116`) + `LemonTag_M115P/D117A` (`14`) | `Dead-Ala` | `ON_DISK` | **`0%` binding & `0%` covalent** even in whole *E. coli* lysate (electrophile removal + β-strand breaker). | Hammerschmid 2026 (`10.64898/2026.08.26.747387`) |
| **BAD (Sol/Slow)** | `ctl_r2` | `R2Catcher_WT` (`104`) + `R2Tag_WT` (`23`) | `Lys–Asn` | `ON_DISK` | **Precipitates at `0.6 mM`**, `4 mg/L` yield **AND ultra-slow $k_2 = 3 \pm 0.1\text{ M}^{-1}\text{s}^{-1}$** (neutral `pI` / exposed hydrophobics + unoptimized turn/`F802`). | Keeble 2022 (`10.1016/j.chembiol.2021.07.005`, `2WW8`) |
| **BAD (Sol)** | `ctl_3kptN` | `3kptN_catcher` (`92`) + `3kptN_tag` (`15`) | `Lys–Asn` | `ON_DISK` | **`100%` insoluble in *E. coli*** (zero soluble Catcher expression; unfolded apo Catcher despite `200 ns` *holo* MD stability). | Pröschel 2017 (`10.1371/journal.pone.0179740`, Table 1, `3KPT`) |
| **BAD (Cross)** | `ctl_snoopjr_dogc_nonreactive` | `DogCatcher` (`107`) + `SnoopTagJr` (`12`) | `Lys–Asn` | `ON_DISK` | **`0%` reactivity** (non-cognate wrong-strand clash: both carry N-terminal `Lys742` strand). | Keeble 2022 (`10.1016/j.chembiol.2021.07.005`, Fig. S6B) |

### 2.2 Newly Verified Literature Sequence (`ctl_spy003_e77q`) & Gated-SI Watchlist

- **Exact Sequence for `ctl_spy003_e77q` (`NEW_LIT`):**
  - Derived deterministically from `ON_DISK` `ctl_spy003` (`116 aa`, GAM-numbered `K34 / E80`; `pos80` = `E` → `Q`):
    - **Catcher (`SpyCatcher003_E77Q`, `116 aa`):** `GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVQTAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT`
    - **Tag (`SpyTag003`, `16 aa`):** `RGVPHIVMVDAYKRYK`
    - **Triad:** `catcher:K34-tag:D10-catcher:Q80` (`0%` covalent bond per Keeble et al. *PNAS* 2019).
- **Host-Steric / Loop Contrast Pair (Same Panel Controls `ctl_spy003` vs `ctl_dog`):**
  - `HaloTag7SS (D139–E140)–SpyTag003` (`323 aa`, **`0%` soluble**, `ON_DISK`) vs `HaloTag7SS–DogTag` (`330 aa`, **`98%` covalent**, `ON_DISK`).
  - `sfGFP_LoopA–SpyTag003` (`264 aa`, **`87 ± 8 M^-1 s^-1`**, `ON_DISK`) vs `sfGFP_LoopA–DogTag` (`271 aa`, **`1,000 ± 80 M^-1 s^-1`**, `ON_DISK`).
  - **2-Chain Dimeric `1HZH` Fc (`H+K` + `A+B` glycans):** Evaluated on `ctl_spy003` and `ctl_dog` alongside production candidates (`CH3_S428` loop + `HC_C`).
- **Additional Published Failures Identified in Literature Audit (Optional / Pending-SI Watchlist):**
  - **`3phs` (`Pröschel 2017`, `10.1371/journal.pone.0179740` Table 1):** *S. agalactiae* GBS52 N2 (`PDB 3PHS` residues `152–245` Catcher / `248–263` Tag) — verified **`100%` insoluble in *E. coli*** alongside `3kptN`. Can be added programmatically from RCSB `3PHS` in Step 0 (`work`) if an extra insoluble natural split is desired; **`4oq1` (`146–240`/`246–259`)** and **`3kptC` (`409–500`/`505–518`)** are slow (`24 h` at `15 µM`) functional splits in the same paper.
  - **`R2CatcherB` (`Keeble 2022`, `10.1016/j.chembiol.2021.07.005`):** `R2Catcher_WT` + `D737E/N744D/N746T/N780D/K792T/A808P/N825D` — rescues solubility from `0.6 mM` precipitation to **`>2 mM` soluble** prior to adding `F802I/A820S/Q822R` (`DogCatcher`), providing a clean 3-step `R2_WT → R2CatcherB → DogCatcher` solubility-vs-kinetics ladder if desired.
  - **Strictly Pending Unreleased SI (`DO NOT FABRICATE`):** `sDIP01–03` (RT-stall requiring `60 °C / 1 h`) & `sDIP_agg` (`76%` SEC aggregation, Milles & Baker 2026 `10.64898/2026.08.13.744004`), and `dnIPB-3` (`118 aa` `pLDDT > 93` random coil vs `dnIPB-3_-8aa` rescue, Tezcan 2025 `10.1021/jacs.5c03319`) remain gated in unreleased Zenodo / Cloudflare-blocked SI PDFs ([`controls_v2_pending_si.tsv`](file://<CONTROL_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_pending_si.tsv)). Keep `9N2X` (`ctl_9n2x_proxy`) quarantined outside the 21-control statistical panel until exact SI sequences are unlocked.

---

## 3. Cheapest-Accurate-First ROI Benchmark Schedule

| Tier | Method & Scope (Same `N = 21` Panel) | Hardware & Wall-Clock | Replicates & Statistics | Hard Keep / Demote / Cut Rule |
| :--- | :--- | :--- | :--- | :--- |
| **Tier 0** | Sequence + `apo`/`holo` static physics: `SAP` / `SAP_rim`, `max_hyd_patch_A2`, `apolar_sasa` (`hyd_sasa_per_res_A2`, `hyd_sasa_frac`, `ΔSASA_hyd`), `CamSol` (intrinsic + structural), `q7.4`/`pI`, **`PROPKA3` triad pKa** (`pKa_Lys`, `pKa_Glu`, `pKa_Asx`, `ΔG_inv`) | `work` CPU, **`< 5 min`** | `N = 5` replicate models/pair (`mean ± SD`, `AUROC`, Spearman $\rho$, Mann–Whitney $p$) | **KEEP ONLY metrics with `p < 0.05` AND `AUROC >= 0.80`** separating soluble vs insoluble (`ctl_r2`, `ctl_dog_r2c`, `ctl_3kptN`) and active vs catalytic/pocket-dead; drop all non-significant descriptors! |
| **Tier 1** | **`AF3` + `Chai-1`** across `holo`, `apo1x`, `apo2x` (with `ipSAE_margin` & conditioned `Rg_ratio > 1.10 & ipSAE >= 0.20`), PLUS **chimeric-MSA host-context panel** (`sfGFP` N/C, `MBP` N/C, `sfGFP-172`, `HaloTag7SS`, **2-chain dimeric `1HZH` Fc `H+K`** + `A+B` glycans) | `work:0` (A100 80GB), **`~1.5–2 h`** | **`N = 5` seeds × 5 samples = `25` models/pair** (`mean ± SD`, `AUROC`, Spearman $\rho$, Mann–Whitney $p$) | Enforce all **5 Hard Local Host-Integrity Gates** (§4). **Boltz-2 banned** from `apo2x` & Axis-3 loops (diagnostic `d_lys_asx` only). Retract monomeric `1HZH_CH3_S428` `PASS`. |
| **Tier 2** | Explicit-solvent `ff19SB + OPC + 150 mM NaCl`: (a) Unbiased **`TI` catalytic MD** (`TI_ASP_4H` / `TI_ASN`, `300 K`: `waters_4A_nz`, `p_dual_reach`, `p_shuttle`, `hb_od1_prot`, `hb_od1_triad`); (b) Short **`apo` `310 K` & `350 K` MD** (`core_rmsd`, `cleft_ca_rmsf`, `hyd_sasa_per_res_A2`, `p_open`, `n_HB_b3b4`) | `work:0` + Colab A100, **`~4–6 h`** | **`N = 3` independent `10–20 ns` replicates/control** (`63` TI + `63` apo trajs; `mean ± SD`, `AUROC`, Mann–Whitney $p$) | Verify **`Good > Mid > Bad`** (`mean ± SD`, **`p < 0.05`**, **`AUROC >= 0.85`**) on catalytic hydration/shuttle AND `apo` stability/hydrophobicity (`3kptN`/`R2` vs `Spy`/`Dog`). |
| **Tier 3** *(Conditional)* | **`2D REUS PMF`** (`40` windows, `ff19SB + OPC`, PyMBAR `fwd+rev`) on `Spy003` (finishing on `cloud`) vs `Spy001`, `Dog`, `Sdy_long`, `R2` | `cloud:0,1` (RTX 4090), **`6–10 h` hard cap** | `fwd` + `rev` MBAR (`ΔG_open`, `ΔG‡_open`, `|fwd-rev| <= 1.0`, overlap `>= 10%`) | **Conditional ONLY if Tier 0–2 fail** to separate opening/autoinhibition (`Sdy_long`). **HARD KILL SWITCH (`6–10 h`):** Demote immediately if it fails to separate real controls! |
| **CUT (R1)** | **Stage 3 `FFS`** & **`Y66` Cluster DFT** (`OXYANION_YOH_3H q=-1` & `Mech-A q=0`) | **CUT (`0 h` in R1)** | N/A | **CUT as Round 1 hard killers / gating bottlenecks** (never block or delay Round 1 candidate ranking on FFS or cluster DFT). |

---

## 4. Mandatory 5 Hard Local Host-Integrity Gates & Dimeric Fc Rule (PI 3D Visual Audit)

Every host-context prediction (`sfGFP` N/C-term, `MBP` N/C-term, `sfGFP-172` internal loop, `HaloTag7SS` D139–E140, and **2-chain dimeric `1HZH` Fc `H+K`**) MUST pass ALL FIVE local host-integrity gates alongside `nontag_ipSAE <= 0.05` and `0` heavy clashes (`< 2.2 Å`):

1. **`host_core_rmsd <= 1.5 Å`:** Sequence-aligned (`_nw_align_pairs`) Cα RMSD of the host core (excluding inserted Tag + spacer flanks `±2` aa) relative to crystal WT (`2B3P` / `1ANF`/`MBP` / `5Y2Y` / `1HZH H+K`).
2. **`max_host_strand_CA_disp <= 2.0 Å`:** Maximum Cα displacement of the host β-strands / α-helices immediately flanking the insertion site after alignment (catches local barrel unzipping or helix distortion missed by global core RMSD).
3. **`flanking_CA_gap <= 7.5 Å`:** Cα–Cα distance between the host's N-flank anchor residue (`ins_lo - 1`) and C-flank anchor residue (`ins_hi + 1`) at internal loop/terminus junctions (ensures the inserted Tag+spacer returns to a native-compatible loop span without prying the host apart).
4. **`native_HB >= 90%`:** Retention of native WT host backbone H-bonds in the insertion-adjacent secondary-structure shell (`>= 90%` of crystal H-bonds preserved).
5. **`0` Host-Tail Hijack:** Zero non-native antiparallel/parallel β-sheet H-bonds or Catcher-cleft capture involving the host's own terminal/loop backbone strands outside the engineered Tag (`0` host-strand invasion into `C_β2`/`C_β4`, and `nontag_ipSAE <= 0.05`).
6. **Mandatory 2-Chain Dimeric `1HZH` Fc (`H+K` + `A+B` Glycans):**
   - **Retract monomeric `1HZH_CH3_S428` `PASS`** (`az21_az18_qbal14__1HZH_CH3_S428_loop22` in `Spec D Part D1` modeled only a single `217-aa` `H` chain, missing homodimer CH3–CH3 interface sterics and partner-chain clash).
   - All `1HZH` Fc evaluations (`CH3_S428` loop and `HC_C`) MUST model the **2-chain Fc homodimer (`H` `217 aa` + `K` `214 aa`)**, verify joint `(A+B → 1HZH H+K)` dimer Cα RMSD `<= 2.5 Å`, zero clashes against partner chain `K` and `A+B` N297 glycan / FcRn coordinates, AND satisfy all 5 local host-integrity gates above.

---

## 5. Exact Step-by-Step Execution Order (Tier 0 → Tier 3)

1. **Step 0 — Freeze Unified 21-Control Manifest (`~5 min`, CPU):**
   - Extend [`controls_v2_verified.json`](file://<CONTROL_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json) into `controls_v3_unified.json` containing the exact **21 verified Catcher+Tag pairs** (`5` Good, `7` Mid, `9` Bad, adding `ctl_spy003_e77q`, `ctl_spy001_dN1dC2`, `ctl_spy001_f75v_f92a_i3y`, `ctl_spy001_sdytag` into one single JSON/TSV with SHA-12 sequence checksums and zero non-catcher/unlabeled entries).
2. **Step 1 — Run Tier 0 CPU Filter Bake-Off (`< 5 min`, `work` CPU):**
   - Compute `SAP`/`SAP_rim`, `max_hyd_patch_A2`, `apolar_sasa`, `CamSol`, `q7.4`/`pI`, and `PROPKA3` triad $\text{p}K_a$ across `N = 5` replicate models per control (`105` structures).
   - Output `tier0_metrics_stats.tsv` (`mean ± SD`, `AUROC`, Spearman $\rho$, Mann–Whitney $p$) and **prune every Tier 0 metric failing `p < 0.05` or `AUROC < 0.80`**.
3. **Step 2 — Run Tier 1 `AF3` + `Chai-1` (`N = 5` seeds = `25` models/pair) + Host Integrity (`~1.5–2 h`, `work:0`):**
   - Run `N = 5` seeds (`25` models/pair) on `holo`, `apo1x`, `apo2x` for all `21` controls (reusing cached WT MSAs where applicable) + `sfGFP` N/C, `MBP` N/C, `sfGFP-172`, `HaloTag7SS`, and **2-chain dimeric `1HZH` Fc (`H+K`)** scored with the **5 Hard Local Host-Integrity Gates**.
   - Output `tier1_structure_stats.tsv` (`mean ± SD`, `AUROC`, Spearman $\rho$, Mann–Whitney $p$).
4. **Step 3 — Run Tier 2 Replicate Short MD (`~4–6 h`, `work:0` + Colab A100):**
   - Run **`N = 3` independent `10–20 ns` replicates** of `TI` catalytic MD (`300 K`) and `apo` MD (`310 K` & `350 K`) across all `21` controls (`ff19SB + OPC + 150 mM NaCl`).
   - Verify `Good > Mid > Bad` separation (`mean ± SD`, `p < 0.05`, `AUROC >= 0.85`). Output `tier2_md_stats.tsv`.
5. **Step 4 — Conditional Tier 3 Kill-Switch Gate (`6–10 h` max on `cloud`):**
   - Trigger `2D REUS PMF` (`Spy003` vs `Spy001`, `Dog`, `Sdy_long`, `R2`) **ONLY** if Tier 0–2 fail to separate opening/autoinhibition (`Sdy_long` vs `Sdy_dC6` or `Spy003` vs `R2`). Enforce the **`6–10 h` hard kill switch** and immediately demote `2D REUS PMF` if it fails statistical separation.
   - Keep **Stage 3 `FFS`** and **`Y66` cluster DFT** permanently **CUT** from Round 1 gating.
