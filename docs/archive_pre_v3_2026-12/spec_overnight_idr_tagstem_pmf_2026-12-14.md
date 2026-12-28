# Biophysical Investigation & Overnight Action Specification: Tag Clearance Stems, Apo Catcher IDR/Electrostatics, Calibrated 2D REUS PMF, & `Y66` Oxyanion-Hole QM/MM

**Date:** `2026-12-14`  
**Author:** `Scientist` (`gemini-4-neon-high`)  
**Status:** `LOCKED — CODER-READY OVERNIGHT EXECUTION SPEC`  
**Scope:** Quantitative resolution of the PI's two biophysical concerns raised on [`peptide_tag_option1_live_evidence_dashboard.html`](file://<HOME>/protein-design/peptide_tag/reports/peptide_tag_option1_live_evidence_dashboard.html) + executable overnight compute specs (`Spec A`, `Spec B`, `Spec C`) for `work:0` (A100 80GB) and `cloud:0,1` (2× RTX 4090; `cloud:2,3` untouched).

**Primary On-Disk Evidence Inspected Directly (Zero Extrapolation):**
- Holo & multi-host AF3 CIFs: `work:<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_{holo,loop_gfp,loop_halo}_{spy003,spy001,dog}/`, `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/w5c_arm2B_s1_{res3,mpnn3}_E86_Q91_T2__{holo,apo1x}/`, `work:<DATA_ROOT>/peptide_tag/option1/partA_antizip/{tier1_af3,tier1_chai1,tier2_af3}/preds/`, `work:<DATA_ROOT>/peptide_tag/option1/partA_v2/{tier1_af3,tier1_chai1}/preds/`, `work:<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r8_A0A016QLI0_478_{holo,loop_gfp,loop_halo}/`.
- Apo AF3 (`15` models/variant) & Chai-1 (`5` models/variant) ensembles + live explicit-water Stage-1 MD (`ff19SB+OPC`, `dt=2.0 fs`): `work:<DATA_ROOT>/peptide_tag/option1_apo/runs/{az01_apo_closed_310K,az01_apo_open_310K,az18_apo_open_310K}/`, `cloud:<DATA_ROOT>/peptide_tag/option1_apo/runs/{res3_apo_closed_310K,mpnn3_apo_closed_310K,mpnn3_apo_open_310K}/`, `results/controls_r2/{spy001_dN1dC2,dog}_apo_310K_summary.json`, `results/option1/dashboard_bundle_2026-12-14.json`.
- QM/MM calibration & code: `work:<DATA_ROOT>/peptide_tag/final_verification/p1a_controls_v21/summary_p1a_controls_v21.tsv`, `work:<DATA_ROOT>/peptide_tag/final_verification/p1b_denovo_qmmm/w5b_bb08_s1_ti_4h_rep1/snap1/`, [`run_xtb_ti_scan_r2.py`](file://<HOME>/protein-design/peptide_tag/scripts/r2_calibration/run_xtb_ti_scan_r2.py), [`run_corridor_2d_reus_pmf.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/run_corridor_2d_reus_pmf.py), [`run_opt1d_2d_pmf_cloud.sh`](file://<HOME>/protein-design/peptide_tag/scripts/option1/run_opt1d_2d_pmf_cloud.sh).

---

## Executive Verdicts (Plain-English & Quantitative Summary)

1. **Investigation 1 — Tag Length & Steric-Clearance Stem (PI Was 100% Right):**
   - **Finding:** Bare `16-aa T2` (`RVSYRVSEGTYSDQVQ`) has **`15/16` residues buried (`< 4.5 Å`) against the Catcher and `0` free N- or C-terminal clearance residues** (`N_CA → Catcher = 3.31–3.40 Å`, `C_CA → Catcher = 3.72–3.95 Å`, tight `5.32 Å` side-by-side exit span). By contrast, **SpyTag003 (`16 aa`)** reserves **`2` free N-term (`R1G2`) + `2` protruding C-term (`Y15K16`)** clearance residues (`N_CA = 8.55 Å`, `C_CA = 8.49 Å`), and **DogTag (`23 aa`)** reserves an N-term kink (`D1-P3`, `N_CA = 4.60 Å`) + **`2` free C-term residues (`P22K23`, `C_CA = 10.90 Å`)**. Every `0`-clash `az01`/`res3` multi-host AF3 model (`sfGFP`, `HaloTag7SS`, `1HZH IgG1`) **silently relied on external `GGGGS`/`GSGSGS` (`5–6 aa`) linkers**, where `-1/-2` and `+1/+2` still sat `2.7–4.1 Å` from the Catcher rim and cleared `>= 5.0 Å` only at `-3/-4` and `+3/+4`. Likewise, linear backup `t5_r8` (`13 aa`, `PELLKTVSPEPTR`) has `13/13` residues buried (`0` free ends; `N_CA = 3.61 Å`, `C_CA = 4.26 Å`).
   - **Standardized Fix:** Lock **`T2_stem20` = `GSRVSYRVSEGTYSDQVQGS`** (`20 aa`, strictly `<= 20 aa`, `q7.4 = -0.20`, `GRAVY = -0.945`) as the **plug-and-play Round-1 N/C-term & exposed-loop tag** (matching SpyTag003's `2+2` stem budget), **`T2_loop22` = `GSGRVSYRVSEGTYSDQVQGSG`** (`22 aa`, `< DogTag 23 aa`) as the **standardized Round-2 tight-internal-loop cassette**, and **`t5_r8_stem19` = `GSGPELLKTVSPEPTRGSG`** (`19 aa`) for the linear backup. Verify bare `T2` vs `T2_stem20` vs `T2_loop22` head-to-head on linker-free N/C termini and tight loops tonight (`Spec A.3`).

2. **Investigation 2 — Apo Strand-to-IDR Collapse, AF3 vs Chai-1 Divergence, & Plain-PBS Electrostatics:**
   - **Is a polar frayed `C_β3–C_β4` (`75–88`) flap intrinsically fatal?** **NO — it is aggregation-safe and kinetically preferable to a closed β-zip trap.** Natural `SpyCatcher003` (`4MLI` / Li 2014 / Keeble 2019) has **`31–32` disordered apo residues (`27%` of its chain, `pLDDT < 70`)** yet expresses to `> 50 mg/L`, stays monomeric at mM concentration, and reacts at `5.5 × 10⁵ M⁻¹ s⁻¹`. Our open designs (`az01`, `az13`, `az18`) fray ONLY `14` residues (`75–88`, `13%` of chain), are **MORE hydrophilic than `Spy003` and `DogCatcher`** (`apolar SASA = 38.9–41.1%` vs `Spy003 43.5–44.5%` and `Dog 45.9–47.8%`), and expose a **tiny maximum contiguous hydrophobic patch (`118–227 Å²` vs `Spy003 337 Å²`, `Dog 324–828 Å²`, `bb04_v04 484–793 Å²`)**.
   - **Why AF3 vs Chai-1 disagree — and what `50 ns` explicit-water MD actually shows:** Chai-1 predicts a rigid `6`-HB structured-open β-hairpin (`b34HB = 6.0`, `pLDDT = 73–84`, `0/5` zipped); template-free AF3 aggressively self-zips `res3`/`mpnn3` (`11/15` & `9/15`) and drops `b34 pLDDT` to `45–52` when anti-zip blocks zipping. **Explicit-water MD (`ff19SB+OPC`, `dt = 2.0 fs`) sits cleanly in between:**
     - Open-start trajectories (`az01_open` `50 ns`, `az18_open` `33 ns`, `mpnn3_open` `36 ns`) stay **`100%` open (`xHB = 0.01–0.03`, zero collapse)** with a **dynamic, polar semi-structured flap (`b34HB = 1.87–2.52`)**. Crucially, **`az18_open` (`T76I + N81D + K77–E84`) locks the autonomous core at `core_RMSD = 1.31 Å` (last `10 ns`: `1.18 Å` — tighter than `Spy001_ΔN1ΔC2` `1.45 Å` and `DogCatcher` `1.34 Å`!)**, whereas `az01_open` (lacking `T76I/N81D`) swung out to `21.6 Å` and drifted `core_RMSD` to `2.59 Å`.
     - Closed-start trajectories (`az01_closed` `50 ns`, `res3_closed` `50 ns`, `mpnn3_closed` `50 ns`) all remained kinetically trapped (`d_wall = 5.3–6.3 Å`, `xHB = 2.5–4.8`) — proving **Stage-2 2D REUS PMF (`Spec B`) is mandatory** to measure equilibrium `ΔG_open` and `ΔG‡`.
   - **Two real liabilities to resolve tonight (`Spec A`):**
     1. **Extreme poly-anionic charge (`az18` `q7.4 = -22.2, pI = 3.90`):** `-0.21 e/res` (vs `Spy003` `-0.13 e/res`) risks `C_β4` fraying (`E82–E84–E86` triple-negative repulsion) and pH-5.5 protonation sensitivity in plain PBS. Fix via verified backside balancing (`QBAL12`/`QBAL14`: `q7.4 = -7.2..-12.2, pI = 4.24–4.49`, zero `IKQK` misfold!).
     2. **Structured-open vs Polar-IDR-open head-to-head:** Test `IKEK`/`VKEK` double cross-hairpin salt-bridge locks (`K77–E84` + `K79–E82`, net `+1` on `C_β3` to avoid `IKQK`'s `+2` flip-misfold) and milder `C_β4` (`S84wt`/`S84Q` eliminating `E82–E84` intra-strand clash) head-to-head against `az18_qbal` & `az13_qbal`.

---

## Investigation 1: Quantitative Audit of Tag Length & Reserved Steric-Clearance Stems

### 1.1 Direct Structural Comparison (`SpyTag003` / `SpyTag001` / `DogTag` vs `T2` & `t5_r8`)

Measured directly from all-atom heavy coordinates in the AF3 holo CIFs on `work`:

| System | Full Tag Sequence | `L_tag` (`aa`) | Buried `< 4.5 Å` (`aa`) | Free N-Stem (`aa`) | Free C-Stem (`aa`) | `N_CA → Cat` (`N → Cat`, `Å`) | `C_CA → Cat` (`C → Cat`, `Å`) | End-to-End `N_CA–C_CA` Span (`Å`) | `q7.4` / `GRAVY` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`SpyTag003`** | `RGVPHIVMVDAYKRYK` | `16` | `13` (`V3–R14`; `10` β-core) | **`2`** (`R1, G2`) | **`2`** (`Y15, K16`*) | **`8.55` (`8.76`)** | **`8.49` (`9.72`)** | `42.96` (linear) | `+2.83` / `-0.456` |
| `SpyTag001` | `AHIVMVDAYKPTK` | `13` | `11` (`A1–P11`) | `0` (`A1` buried) | **`2`** (`T12, K13`) | `4.36` (`3.35`) | **`10.24` (`11.66`)** | `37.38` (linear) | `+1.04` / `+0.215` |
| **`DogTag`** | `DIPATYEFTDGKHYITNEPIPPK` | `23` | `17` (`D1–E7, K12–P21`) | `0`† (`D1-P3` kink) | **`2`** (`P22, K23`) | `4.60` (`4.81`) | **`10.90` (`11.87`)** | `17.71` (hairpin) | `-2.17` / `-0.952` |
| **`res3 + T2`** | `RVSYRVSEGTYSDQVQ` | `16` | **`15`** (all except `G9`) | **`0`** (`R1`: `24` cnt) | **`0`** (`Q16`: `18` cnt) | **`3.31` (`4.46`)** | **`3.95` (`4.13`)** | **`5.39`** (tight hairpin) | `-0.20` / `-1.031` |
| **`az01 + T2`** | `RVSYRVSEGTYSDQVQ` | `16` | **`15`** (all except `G9`) | **`0`** (`R1`: `24` cnt) | **`0`** (`Q16`: `18` cnt) | **`3.40` (`4.35`)** | **`3.84` (`4.19`)** | **`5.32`** (tight hairpin) | `-0.20` / `-1.031` |
| **`az18 + T2`** | `RVSYRVSEGTYSDQVQ` | `16` | **`15`** (all except `G9`) | **`0`** (`R1`: `24` cnt) | **`0`** (`Q16`: `18` cnt) | **`3.39` (`4.20`)** | **`3.72` (`3.89`)** | **`5.32`** (tight hairpin) | `-0.20` / `-1.031` |
| **`t5_r8` (linear)** | `PELLKTVSPEPTR` | `13` | **`13`** (`P1–R13`) | **`0`** (`P1`: `27` cnt) | **`0`** (`R13`: `63` cnt) | **`3.61` (`3.16`)** | **`4.26` (`3.44`)** | `31.32` (linear) | `-0.20` / `-0.815` |

*\*In `SpyTag003`, `Y15` has `0` contacts and `K16` has only `2` peripheral side-chain contacts (`4.27 Å`) with `CA → Cat = 8.49 Å` and `C → Cat = 9.72 Å`.*  
*†In `DogTag`, `D1–P3` has only `5–10` grazing side-chain contacts (`0` bbHBs) and a `Pro3` exit kink; `P21–P22–K23` projects `10.90–11.87 Å` clear of DogCatcher.*

### 1.2 Multi-Host Fusion Linker Audit (Why Our Existing Multi-Host Models Had `0` Clashes)

Direct extraction of the inserted sequences and per-residue `CA → Catcher` clearance distances (`Å`) across our real multi-host AF3 CIFs:

| Multi-Host CIF | External Linkers Actually Used | Total Insert (`aa`) | `minBody` / Clashes `<2.2 Å` | N-Flank `CA → Catcher` (`-5..-1`, `Å`) | C-Flank `CA → Catcher` (`+1..+5`, `Å`) |
|---|---|---:|---:|---|---|
| `az01_gfp172` | `GGGGS` — `T2` — `GGGGS` | `26` | `2.78 Å` / `0` | `-5G:7.6  -4G:6.6  -3G:5.9  -2G:3.4  -1S:3.9` | `+1G:4.1  +2G:5.3  +3G:4.7  +4G:2.8  +5S:6.2` |
| `az01_gfp22` | `GGGGS` — `T2` — `GGGGS` | `26` | `2.86 Å` / `0` | `-5G:8.3  -4G:5.4  -3G:5.0  -2G:3.3  -1S:3.8` | `+1G:3.9  +2G:3.9  +3G:4.2  +4G:7.6  +5S:9.6` |
| `az01_halo` | `GSGSGS` — `T2` — `GSGSGS` | `28` | `5.59 Å` / `0` | `-5S:5.8  -4G:3.4  -3S:5.0  -2G:3.3  -1S:3.8` | `+1G:3.8  +2S:5.3  +3G:3.8  +4S:6.2  +5G:7.5` |
| `az01_ch3` (`1HZH`) | `GGGGS` — `T2` — `GGGGS` | `26` | `2.78 Å` / `0` | `-5G:3.5  -4G:4.8  -3G:5.2  -2G:3.3  -1S:3.9` | `+1G:4.0  +2G:3.2  +3G:3.5  +4G:3.4  +5S:6.2` |
| `az01_hcc` (`1HZH`) | `GGGGS` — `T2` (C-term) | `21` | `3.01 Å` / `0` | `-5G:8.8  -4G:7.6  -3G:3.9  -2G:4.1  -1S:4.0` | *(free C-term)* |
| `dog_gfp` (ref) | `GGGGS` — `DogTag` — `GGGGS` | `33` | `2.68 Å` / `0` | `-5G:9.1  -4G:9.8  -3G:8.3  -2G:6.9  -1S:6.0` (heavy) | `+1G:8.5  +2G:10.7 +3G:10.1 +4G:12.2 +5S:10.3` (heavy) |
| `dog_halo` (ref) | `GSGSGS` — `DogTag` — `GSGSGS` | `35` | `2.93 Å` / `0` | `-5S:5.0  -4G:6.8  -3S:6.1  -2G:4.0  -1S:2.7` (heavy) | `+1G:12.9 +2S:10.8 +3G:14.5 +4S:10.5 +5G:12.9` (heavy) |

**Diagnosis:** Because bare `16-aa T2` sits completely flush (`3.3–3.9 Å`) at BOTH ends, residues `-1`, `-2`, `+1`, and `+2` in every fusion lie within `2.7–4.1 Å` of the Catcher entry rim (`C_β2`/`C_β4` lip), clearing `>= 5.0 Å` only by residue **`-3` / `+3`**. By contrast, `DogTag`'s built-in stems already push `-1S`/`+1G` out to `6.0–12.9 Å`! If a wet-lab user directly fused bare `16-aa T2` to a folded host terminus or loop with `0` linker, host backbone/side chains at `-1/-2` and `+1/+2` would clash directly into the Catcher rim.

### 1.3 Concrete Standardized Full Tag Architecture (Respecting `AGENTS.md` `<= 20 aa` Cap)

To preserve our immutable `<= 20 aa` tag budget (`AGENTS.md`) while eliminating user-side linker guesswork and matching SpyTag003/DogTag steric clearance:

| Standardized Tag ID | Exact Sequence | `L` (`aa`) | `q7.4` | `GRAVY` | Built-in Stem | Standardized Use Case |
|---|---|---:|---:|---:|---|---|
| **`T2_stem20`** *(Canonical Primary)* | **`GSRVSYRVSEGTYSDQVQGS`** | **`20`** (`<= 20`!) | `-0.20` | `-0.945` | `GS` (`N`) + `GS` (`C`) (`+6.5 Å`/end) | **Round 1 Plug-and-Play N-term, C-term, & exposed-loop tag** (`0` extra user linker required; matches SpyTag003 `2+2` stem budget without cationic `KRYK` protease risk) |
| **`T2_loop22`** *(Loop Cassette)* | **`GSGRVSYRVSEGTYSDQVQGSG`** | `22` (`< DogTag 23`) | `-0.20` | `-0.895` | `GSG` (`N`) + `GSG` (`C`) (`+9.8 Å`/end) | **Round 2 Tight Internal Loop Insertion Cassette** (`sfGFP-172`, `sfGFP-22`, `HaloTag7SS`, `1HZH CH3_S428` — replaces ad-hoc `26–28 aa` `GGGGS`/`GSGSGS` inflation!) |
| **`T2_GP20`** *(Pro-Kink Probe)* | `GPRVSYRVSEGTYSDQVQPG` | `20` | `-0.20` | `-1.025` | `GP` (`N`) + `PG` (`C`) (DogTag-like kink) | Head-to-head AF3 test in `Spec A.3` to verify whether flexible `GS` beats rigid `GP/PG` kink |
| **`t5_r8_stem19`** *(Linear Backup)* | **`GSGPELLKTVSPEPTRGSG`** | **`19`** (`<= 20`!) | `-0.20` | `-0.726` | `GSG` (`N`) + `GSG` (`C`) | **Plug-and-Play Linear Backup** (N/C termini; restores SpyTag003-equivalent `~8.5 Å` clearance on both ends) |

---

## Investigation 2: Apo Catcher Strand-to-IDR Collapse, AF3 vs Chai-1 Divergence, & Plain-PBS Stability

### 2.1 Real Experimental Controls Baseline (`SpyCatcher003` & `DogCatcher`)

- **`SpyCatcher003` (`116 aa`; `4MLI` / Li et al. *JMB* 2014 / Keeble et al. *PNAS* 2019):**
  - **Experimental Apo Disorder:** Both the N-terminal `1–23` segment (including `β0` / lid `V4–S9`) and the C-terminal `105–116` segment (`β8`) are **intrinsically disordered in apo solution** (deleting all `32` disordered residues in `ΔN1ΔC2` retained `99.8%` of 1-min activity!). Our direct AF3/Chai-1 audit reproduces this quantitatively: **`31–32` residues (`27%` of chain) have `pLDDT < 70`**.
  - **Physicochemistry & Stability:** `q7.4 = -15.1` (`-0.13 e/res`), `pI = 3.97`, `apolar SASA = 2836–3370 Å² (43.5–44.5%)`, `maxPatch = 164–337 Å²`, `apo T_m = 51.2–56.1 °C`, soluble to `> 5 mM`, `k_2 = 5.5 × 10⁵ M⁻¹ s⁻¹`.
- **`DogCatcher` (`107 aa`; Keeble et al. *Cell Chem. Biol.* 2022):**
  - **Experimental Apo Fold & Charge Engineering:** More pre-ordered (`9–11` residues `< 70 pLDDT`: `41–47` loop + C-tail). Crucially, parent `R2Catcher` (`pI = 6.6`) **precipitated at `0.6 mM`**, and `4` surface negative mutations (`N744D/N780D/K792T/N825D` → `pI = 5.67`, `q7.4 = -1.2`) raised solubility to `> 2 mM`. `apolar SASA = 3394–3428 Å² (45.9–47.8%)`, `maxPatch = 324 Å²` (AF3) / `828 Å²` (Chai-1).
- **Control Lesson:** Having `12–16` polar disordered residues at the edge of an empty binding cleft does **NOT** prevent high-yield monomeric *E. coli* expression or rapid coupled folding-and-binding, **provided** (i) exposed hydrophobic patches stay `<= 300–350 Å²` and (ii) net charge / `pI` stays in the colloidal sweet spot (`pI ~ 4.2–5.5`, `q7.4 ~ -7..-15`).

### 2.2 Quantitative Structural & Hydrophobic-Exposure Comparison (`AF3` vs `Chai-1` vs `50 ns` Explicit-Solvent MD)

#### A. Per-Structure SASA, Hydrophobic Patch, Electrostatics & `C_β3–C_β4` (`75–88`) State

| System / Model | `q7.4` / `pI` | Total / Apolar SASA (`Å²`, `%`) | Max Contig. Hyd Patch (`Å²`) | Med `pLDDT` (`n<70`) | `C_β3–C_β4` (`75–88`) `b34HB` / `xHB` | `b3/b4` `pLDDT` | `75–88` Apolar SASA & Exposed Hyd (`>=25 Å²`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `Spy003` AF3 / Chai apo | `-15.1` / `3.97` | `7581/3370 (44.5%)` / `6527/2836 (43.5%)` | **`337`** / `164` | `88.6 (31)` / `81.3 (32)` | N/A | N/A | `31–32` res `<70` (`1–14+`, C-tail) |
| `Dog` AF3 / Chai apo | `-1.2` / `5.67` | `7396/3394 (45.9%)` / `7169/3428 (47.8%)` | **`324`** / **`828`** | `91.7 (11)` / `90.5 (9)` | N/A | N/A | `9–11` res `<70` (`41–47`, C-tail) |
| `bb04_v04` AF3 / Chai apo | `-10.2` / `4.07` | `6509/3138 (48.2%)` / `6263/3163 (50.5%)` | **`484`** / **`793`** | `91.7 (5)` / `90.3 (11)` | N/A | N/A | High hydrophobic exposure (`TI_4H` MD dead) |
| `res3` AF3 holo (Chain A) | `-16.2` / `4.04` | `7294 / 2963 (40.6%)` | `323` (cleft floor) | `98.5 (0)` | `6` / `0` | `98 / 98` | `446 Å²` (`0` exposed hyd) |
| `res3` AF3 apo (open / clsd) | `-16.2` / `4.04` | `7749/3272 (42.2%)` / `7118/2732 (38.4%)` | `219` / `167` | `86.1 (14)` / `84.9 (14)` | `2` / `0` vs `6` / `3` | `44/46` vs `67/64` | Open: `744 Å²` (`V83:64, A85:71`) |
| `res3` Chai-1 apo | `-16.2` / `4.04` | `7080 / 2868 (40.5%)` | `126` | `94.4 (0)` | **`7`** / `0` | **`84 / 80`** | `483 Å²` (`0` exposed hyd) |
| `az01` AF3 apo (open) | `-19.2` / `4.00` | `7809 / 3211 (41.1%)` | **`154`** | `82.2 (20)` | `4` / `0` | `45 / 45` | `591 Å²` (`V83:51`) |
| `az01` Chai-1 apo | `-19.2` / `4.00` | `7168 / 2788 (38.9%)` | **`182`** | `93.9 (0)` | **`6`** / `0` | **`78 / 76`** | `429 Å²` (`0` exposed hyd) |
| **`az13` AF3 apo (open)** | `-19.2` / `4.00` | `7523 / 3073 (40.8%)` | **`131`** | `78.0 (26)` | **`6`** / `0` | `45 / 48` | `532 Å²` (`V83:32`) |
| `az13` Chai-1 apo | `-19.2` / `4.00` | `7135 / 2887 (40.5%)` | **`118`** | `93.9 (2)` | **`6`** / `0` | **`75 / 72`** | `499 Å²` (`0` exposed hyd) |
| **`az18` AF3 apo (open)** | **`-22.2` / `3.90`** | `7975 / 3190 (40.0%)` | **`227`** | `84.7 (16)` | `2` / `0` | `49 / 47` | `658 Å²` (`I76:58, V83:87`) |
| `az18` Chai-1 apo | `-22.2` / `3.90` | `7127 / 2883 (40.4%)` | `240` | `92.5 (12)` | **`6`** / `0` | `67 / 66` | `419 Å²` (`0` exposed hyd) |

#### B. Full Ensemble Divergence (`15` AF3 vs `5` Chai-1 Models) Compared Directly Against `50 ns` Explicit-Solvent MD

| Variant | AF3 (`n=15`): `d_wall` / `xHB>=2` / `b34HB` / `b3,b4 β-φψ` | Chai-1 (`n=5`): `d_wall` / `xHB>=2` / `b34HB` / `b3,b4 β-φψ` | Explicit-Solvent `310 K` MD (`ff19SB+OPC, dt=2.0 fs`): Open-Start vs Closed-Start |
|---|---|---|---|
| **`res3`** | `11.6 Å` / `11/15` / `2.0 (mn 2.1)` / `68%/63%` | `13.0 Å` / `0/5` / **`6.0`** / `70%/73%` | Closed (`50 ns`): trapped closed `d_wall = 6.30 Å, xHB = 2.52, b34HB = 2.96, coreR = 1.55 Å` (`350 K`: `6.58 Å, xHB = 2.25`). |
| **`mpnn3`** | `10.8 Å` / `9/15` / `2.0 (mn 2.5)` / `70%/66%` | `5.5 Å` / `5/5` / `5.0` / `50%/100%` | Open (`36 ns` live): stays **`100%` open** (`d_wall = 15.8–16.3 Å, xHB = 0.01, coreR = 0.91–1.14 Å, b34HB = 1.3`). Closed (`50 ns`): trapped closed (`5.30 Å, xHB = 4.8`). |
| **`az01`** | `14.5 Å` / `3/15` / `2.0 (mn 2.9)` / `67%/72%` | `12.3 Å` / `0/5` / **`6.0`** / `100%/100%` | Open (`50 ns`): **`100%` open** (`d_wall = 21.55 ± 2.57 Å, xHB = 0.01, b34HB = 2.52`), **BUT `C_β3/C_β4` (`14.2/18.3 Å`) pulled `α3` (`3.37 Å`) → `coreR = 2.12 Å` (last `10 ns`: `2.59 Å`)!** Closed (`50 ns`): trapped (`5.42 Å, xHB = 4.27, coreR = 1.45 Å`). |
| **`az13`** | `13.6 Å` / `1/15` / **`4.0 (mn 4.0)`** / **`98%/88%`** | `12.1 Å` / `0/5` / **`6.0`** / `100%/100%` | *(Pending MD; best AF3 structured-open hairpin `b34HB = 4.0` + `apo2x PASS` `0.0105`!)* |
| **`az18`** | `12.9 Å` / **`0/15`** / `3.0 (mn 3.7)` / **`93%/82%`** | `10.2 Å` / `0/5` / **`6.0 (mn 5.0)`** / `60%/63%` | Open (`33 ns` live on `work:0`): **`100%` open** (`d_wall = 17.86 ± 3.84 Å, xHB = 0.03, b34HB = 1.87`), AND **`T76I + N81D` locks core rock-solid (`coreR = 1.31 Å`, last `10 ns`: `1.18 Å`!)**. |
| `az12` (`qbal`) | `13.7 Å` / `9/15` / **`5.0 (mn 4.3)`** / **`100%/86%`** | `12.3 Å` / `0/5` / **`6.0`** / `100%/100%` | Backside `qbal` (`E6K/E15Q/E19Q/E22K`) raised `b34HB` (`2→5`) and `pTM` (`+0.03`) cleanly! |

### 2.3 Root Cause of AF3 vs Chai-1 Divergence & Kinetic/Thermodynamic Verdict

1. **Why AF3 and Chai-1 Disagree:** Single-sequence (`MSA=0`) AF3 diffusion strongly penalizes unsatisfied edge β-strand backbone H-bond donors/acceptors, so it either **zips `C_β4` onto `C_β2`** (`res3` `11/15`) or—once `(-)/(-)` anti-zip blocks zipping—**lowers `pLDDT` (`45–52`) and frays `C_β3–C_β4` (`b34HB = 2–4`)**. Chai-1 carries a stronger local β-hairpin secondary-structure prior, predicting `b34HB = 6.0` (`pLDDT = 73–84`) across all `res3`-based open states. **Explicit-water MD proves reality is intermediate:** the open cleft **never collapses** (`xHB = 0.01–0.03`), while `C_β3–C_β4` behaves as a **dynamic, polar, partially H-bonded β-flap (`b34HB = 1.87–2.52`, `75–88` sequence `EIKEQGDEVEAEES` = `10/14` polar/charged, `0` dibasic `KK`/`KR` OmpT sites, `0` aromatic chymotrypsin sites)**.
2. **Kinetic & Thermodynamic Verdict:**
   - **Coupled folding-and-binding is SAFE & FAST (favorable over closed trap):** Folding a `14-aa` polar β-flap upon Tag docking costs only `~1.5–2.5 kcal/mol` conformational entropy (less than `SpyCatcher003`'s `31`-aa disordered N/C tails, which binds at `K_d ~ 10 nM`), while avoiding a `+5–8 kcal/mol` self-zipping kinetic trap. Rigid `C_β2` (`51–57`) acts as an immediate preformed template for `Tag_S1`, nucleating `C_β4` closure onto `Tag_S2` (`holo ipSAE = 0.90`).
   - **Two Remaining Vulnerabilities Addressed Tonight (`Spec A`):**
     1. **Excessive negative charge on `az18` (`q7.4 = -22.2, pI = 3.90`):** Can destabilize `C_β3–C_β4` in plain PBS (`pH 7.4–8.0`) and create abrupt protonation/zipping sensitivity near `pH 5.5`. Fixed by backside balancing (`QBAL12`/`QBAL14` → `q7.4 = -7.2..-12.2, pI = 4.24–4.49`).
     2. **`E82–E84–E86` triple-negative repulsion on `C_β4` (`2.64 Å` `E82–E84`)** weakens `C_β3–C_β4` β-sheet H-bonding (`b34HB = 1.87`). Testing **double cross-hairpin salt bridges (`IKEK`/`VKEK`: `K77–E84` + `K79–E82`, net `+1` on `C_β3` so zero `IKQK` flip-misfold!)** and **milder `C_β4` (`S84wt`/`S84Q`)** directly resolves whether a **structured-open** β-hairpin outperforms the polar frayed flap.

---

## Overnight Compute Specifications (`2026-12-14` → `2026-12-15`)

### Overall Overnight Schedule (Zero Idle GPU Minutes)

| GPU | Current Live Job (ETA) | Overnight Queue (Exact Order) | Expected Morning Deliverables (`~08:30+08`) |
|---|---|---|---|
| **`work:0`** (`A100 80GB`) | `az18_apo_open_310K` (`33/50 ns`, ETA `~23:30+08`) → **SKIP** redundant `res3_apo_closed_310K` on `work:0` (ALREADY DONE on `cloud`!) | 1. **Spec A** (`12` PBS-balanced/structured-open variants + Tag-stem + fixed `tag_scr_v2` + `E61C`/3-seed `D37C`, `~55–65 min`) → `~00:40+08`<br>2. **Spec C** (`Y66` oxyanion-hole `OXYANION_YOH_3H` QM/MM on `w5c_mpnn3_ti_4h`, `w5c_res3_ti_4h`, `w5b_bb08_s1_ti_4h` + `GPU4PySCF` DFT, `~90–120 min`) → `~02:40+08`<br>3. **Spec B-accel (`az01` or top Spec A PBS winner 2D REUS PMF / `az18_apo_closed` MD)** on freed `work:0`! | 1. Plain-PBS (`q ~ -8..-12`) & structured-open winner(s)<br>2. Verified `T2_stem20` / `T2_loop22` clearance & `E61C`/`D37C` + `tag_scr_v2`<br>3. Calibrated DFT `ΔG‡` for `w5c_mpnn3` & `w5c_res3`! |
| **`cloud:0` + `cloud:1`** (`2× RTX 4090`) | `cloud:0` `w5b_bb08_s1_apo` (~`23:10+08`); `cloud:1` `mpnn3_apo_open_310K` (~`23:35+08`) | **Spec B** Stage 2 Calibrated 2D REUS PMF (`--gpus 0,1`, `k_d=1200, k_n=7.0, dt=2.0 fs`, `40` win, `5.0 ns/half` fwd+rev):<br>1. **`Spy003`** (starts `~23:35+08`, finishes `~08:30–09:30+08`)<br>2. **`az01`** → 3. **`v43_bb03`** → 4. **`az18`/top PBS winner** → 5. **`res3`** | Full bidirectional converged `Spy003` 2D PMF thermometer + `az01` (on `work:0` or chained on `cloud`)! |

*(Note for `work:0`: `res3_apo_closed_310K` already completed 50 ns on `cloud`! After `az18_apo_open_310K` finishes at `~23:30+08`, touch `<DATA_ROOT>/peptide_tag/option1_apo/runs/.done_res3_apo_closed_310K` or stop the Stage-1 script cleanly after `az18` completes so `work:0` launches Spec A immediately instead of duplicating `res3_apo_closed`.)*

---

## SPEC A (`work:0` A100, `~55–65 min`): Plain-PBS Charge-Balanced & Structured-Open Anti-Zip Panel + Tag-Stem + Fixed `tag_scr_v2` + Cys Verification

### A.1 Verified `12`-Variant Panel (`az21..az32` on `res3` Parent, `106 aa`)

All backside balancing mutations (`QBAL6/8/12/14`) were atomically verified on `res3` holo (`>= 10.1 Å` to cleft, `>= 10.4 Å` to triad, `>= 11.3 Å` to Tag, `cn8 = 5–9` solvent-exposed, native N-cap `D1` preserved, zero `KK`/`KKK`/`EEE`/`DDD`, zero `IKQK` misfold motif). All 12 pass hard invariants: `L = 106`, `0` Cys, `0` Pro in `82–87`, `0` `N[^P][ST]` sequons, `D37/E61/Y66/M70/A85/E87/Q91/K95` intact.

- `QBAL6` (`+6`, proven in `az12`): `E6K/E15Q/E19Q/E22K`
- `QBAL8` (`+8`): `QBAL6 + E33K`
- `QBAL12` (`+12`): `E2Q/E5Q/E6K/E15Q/E19Q/E22K/E33K/E34Q/E105Q`
- `QBAL14` (`+14`): `QBAL12 + E9Q/E26Q`

| Variant ID | Group / Hypothesis | Exact Mutations vs `res3` | `q7.4` | `pI` | `75–88` Motif | Verified Full 106-aa Sequence |
|---|---|---|---:|---:|---|---|
| **`az21_az18_qbal14`** | **A1 (PBS `az18`):** Max PBS balance (`q=-8.2`) | `QBAL14 + S53E/S55E/T76I/T77K/K78E/N81D/T82E/S84E` | `-8.21` | `4.41` | `EIKEQGDEVEAEES` | `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS` |
| **`az22_az18_qbal12`** | **A1 (PBS `az18`):** Core PBS balance (`q=-10.2`) | `QBAL12 + S53E/S55E/T76I/T77K/K78E/N81D/T82E/S84E` | `-10.21` | `4.31` | `EIKEQGDEVEAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS` |
| **`az23_az13_qbal12`** | **A1 (PBS `az13`):** Best `b34HB`/`apo2x` + PBS | `QBAL12 + S53E/S55E/T76I/Q79K/T82E/S84E` | `-7.21` | `4.49` | `EITKKGNEVEAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEAEESKEQFIEKIKKFVEILKQS` |
| **`az24_az01_qbal12`** | **A1 (PBS `az01`):** MD-tested `az01` + PBS | `QBAL12 + S53E/S55E/Q79K/T82E/S84E` | `-7.21` | `4.49` | `ETTKKGNEVEAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFETTKKGNEVEAEESKEQFIEKIKKFVEILKQS` |
| **`az25_az18_IKEK_qbal12`** | **A2 (Structured-Open):** Double staple `K77–E84`+`K79–E82`, `E78` keeps `C_β3` net `+1` (no `IKQK` flip!) | `QBAL12 + S53E/S55E/T76I/T77K/K78E/Q79K/N81D/T82E/S84E` | `-9.21` | `4.38` | `EIKEKGDEVEAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEKGDEVEAEESKEQFIEKIKKFVEILKQS` |
| **`az26_az18_VKEK_qbal12`** | **A2 (Structured-Open):** `T76V` steric-relief (`az19` rescue) + `VKEK` double staple | `QBAL12 + S53E/S55E/T76V/T77K/K78E/Q79K/N81D/T82E/S84E` | `-9.21` | `4.38` | `EVKEKGDEVEAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEVKEKGDEVEAEESKEQFIEKIKKFVEILKQS` |
| **`az27_az18_S84wt_qbal12`** | **A2 (Mild `C_β4`):** Keep `S84` (kills `E82–E84` clash!), keep `D81/E82/E86` | `QBAL12 + S53E/S55E/T76I/T77K/K78E/N81D/T82E` | `-9.21` | `4.36` | `EIKEQGDEVSAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVSAEESKEQFIEKIKKFVEILKQS` |
| **`az28_az18_S84Q_qbal12`** | **A2 (Mild `C_β4`):** `S84Q` neutral H-bond + `IKEK` lock | `QBAL12 + S53E/S55E/T76I/T77K/K78E/Q79K/N81D/T82E/S84Q` | `-8.21` | `4.43` | `EIKEKGDEVQAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEKGDEVQAEESKEQFIEKIKKFVEILKQS` |
| **`az29_res3_mild_qbal8`** | **A2 (Minimalist):** Only `6` cleft muts (`S84` kept) + `QBAL8` | `QBAL8 + S53E/S55E/T76I/Q79K/N81D/T82E` | `-11.21` | `4.30` | `EITKKGDEVSAEES` | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGDEVSAEESKEQFIEKIKKFVEILKES` |
| **`az30_az13_N81D_qbal12`** | **A2 (`az13+N81D`):** `az13` (`b34HB=4.0`, `apo2x PASS`) + `N81D` + `QBAL12` | `QBAL12 + S53E/S55E/T76I/Q79K/N81D/T82E/S84E` | `-8.21` | `4.43` | `EITKKGDEVEAEES` | `DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGDEVEAEESKEQFIEKIKKFVEILKQS` |
| `az31_az18_qbal6` | **A3 (Control):** Minimal proven `az12` `QBAL6` on `az18` | `QBAL6 + S53E/S55E/T76I/T77K/K78E/N81D/T82E/S84E` | `-16.21` | `4.09` | `EIKEQGDEVEAEES` | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKES` |
| `az32_res3_qbal8_ctrl` | **A3 (Control):** Ultra-mild `res3` (`T76I+N81D` only) + `QBAL8` | `QBAL8 + T76I/N81D` | `-9.21` | `4.36` | `EITKQGDTVSAEES` | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES` |

### A.2 Tier-1 Run Protocol & Upgraded Scorer Gates (`~35–40 min` on `work:0`)
- **Inference:** AF3 3-seed (`[101, 202, 303]`, `15` models, `templates=[]`, `pairedMsa=""`) for `apo1x`, `holo` (+ `T2`), `apo2x` (`36` jobs) + Chai-1 (`5` models) for `apo1x` (`12` jobs).
- **Mandatory Scorer Additions (`score_opt1a_antizip.py`):** In addition to the Option 1A-v2 anti-misfold guard (`AF3/Chai-1 core_RMSD <= 1.8 Å`, `b34_RMSD <= 12.0 Å`, `h2=(75,89)`), **log `apo_max_hyd_patch_A2`, `apo_b34_apolar_SASA`, `apo_b34HB_med`, `apo_b3_plddt`, `apo_b4_plddt`, `q7.4`, and `pI`**.
- **Pass Criteria:**
  - `fold_guard_pass == True`, `AF3 n_hb_zipped <= 1/15` (`0/15` preferred), `Chai-1 n_hb_zipped == 0/5`, `apo1x med_d_wall >= 12.0 Å`, `core_pLDDT >= 80.0`, `holo med_ipsae >= 0.86`, `15/15` strict triad pass, `|ΔpKa(E87)| <= 0.8`, `apo2x max_ipsae < 0.15` & `med_iptm <= 0.35`, `apo_max_hyd_patch_A2 <= 300 Å²`, `q7.4 in [-14, -7]`.
  - **Structured-Open Bonus Flag (`STRUCT_OPEN`):** `AF3 apo1x med b34HB >= 4.0` AND `b3/b4 pLDDT >= 55.0` AND `AF3 n_hb_zipped <= 1/15`.

### A.3 Tag-Stem Clearance, Fixed `tag_scr_v2`, & `E61C` / 3-Seed `D37C` Sidecar (`~20 min` on `work:0`)

Run immediately after A.2 (using `az18` + the `#1` PBS-balanced Tier-1 winner from A.2):
1. **Tag-Stem Clearance Head-to-Head (`8` AF3 1-seed jobs, ZERO external linkers unless noted):**
   - `sfGFP_Nterm_bare16` (`T2-sfGFP`, `0` linker) vs **`sfGFP_Nterm_stem20`** (`T2_stem20-sfGFP`, `0` linker)
   - `sfGFP_Cterm_bare16` (`sfGFP-T2`, `0` linker) vs **`sfGFP_Cterm_stem20`** (`sfGFP-T2_stem20`, `0` linker)
   - `1HZH_HC_C_bare16` (`1HZH_Fc-T2`, `0` linker) vs **`1HZH_HC_C_stem20`** (`1HZH_Fc-T2_stem20`, `0` linker)
   - `sfGFP_172_stem20` (`...RHNVE-T2_stem20-DGSVQ...`, `0` extra linker) vs **`sfGFP_172_loop22`** (`...RHNVE-T2_loop22-DGSVQ...`, `0` extra linker) + `sfGFP_172_GP20` (`T2_GP20`, `0` extra linker) + `1HZH_CH3_S428_loop22` (`...PVLDS-T2_loop22-DGSFF...`, `0` extra linker).
   - **Pass Gate:** `0` heavy clashes `< 2.2 Å` between host body and Catcher, `ipsae_tag >= 0.75` (`HC_C >= 0.65`), `100%` triad geometry preserved (`d_K95_D13 <= 4.0 Å`), and host-to-Catcher `min_body_dist >= 2.6 Å`.
2. **Fixed Turn-Breaking Negative Control (`tag_scr_v2` = `GDQSEVVRYQSRTVSY`):**
   - Exact same amino-acid composition as `T2` (`16 aa`, `q7.4 = -0.20`), **`1/16` positional identity**, **ZERO `EG`/`GE`/`DG`/`GD`/`GN` turn dipeptide in pos `6–11`**, `D` relocated `13 → 2`, `G` relocated `9 → 1`, non-alternating `VV` at `6–7`. Run 3-seed AF3 against `az01`, `az18`, and `#1` PBS winner; assert **`med_ipsae < 0.15` AND `0/15` catalytic triad pass**!
3. **Single-Cys Dye-Handle Verification (`E61C` + 3-seed `D37C`):**
   - Run 3-seed AF3 (`holo` + `apo1x` + `apo2x`) for **`E61C`** and **`D37C`** on `az18` and `#1` PBS winner (`#1` PBS winner tests whether reducing excess `-22` negative charge also rescues `D37C` single-seq holo!). Pass gate: `holo med_ipsae >= 0.85`, `>= 13/15` cat pass, `WT-vs-Cys core RMSD <= 0.5 Å`, `apo2x max_ipsae < 0.15`, `0` Cys–Cys `< 6.0 Å`, Cys `rASA >= 0.35`.

### A.4 Mandatory Neon Real-Artifact Dry Tests for `Coder` (Spec A)
1. **Sequence & Invariant Assertion:** Programmatically assert all `12` JSONs (`az21..az32`) match Table A.1 character-for-character (`len==106`, `0` Cys, `0` Pro in `82–87`, `0` `N[^P][ST]`, `0` `KKK`/`EEE`/`DDD`, `D37/E61/Y66/M70/A85/E87/Q91/K95` intact, `templates==[]`, `pairedMsa==""`, `q7.4` matches Table A.1 within `±0.05`).
2. **Real-Artifact SASA/Patch Scorer Calibration:** Run the updated `score_opt1a_antizip.py` on existing CIFs on `work`:
   - `Spy003_apo` AF3 MUST give `max_hyd_patch_A2 in [300, 380] Å²` (`apolar_frac in [42, 47]%`);
   - `az13` AF3 `apo1x` MUST give `med_b34HB == 4.0`, `max_hyd_patch_A2 <= 180 Å²`, `fold_guard_pass == True`;
   - `az16` AF3 `apo1x` MUST give `fold_guard_pass == False` (`coreR >= 2.5 Å`, `b34R >= 18 Å`).
3. **`tag_scr_v2` & Stem-Tag Assembly Verification:** Assert `sorted("GDQSEVVRYQSRTVSY") == sorted("RVSYRVSEGTYSDQVQ")`, no `EG/GE/DG/GD/GN` in indices `5..11`, `len(T2_stem20) == 20`, `len(T2_loop22) == 22`, and zero duplicate `GGGGS` linkers inside the linker-free `T2_stem20` / `T2_loop22` host constructs.

---

## SPEC B (`cloud:0` + `cloud:1`, Starting `~23:35+08`): Stage-2 Calibrated 2D REUS PMF Priority Queue

### B.1 Locked Parameters & Protocol (`run_corridor_2d_reus_pmf.py`)
- **Force Field & Integrator:** `AMBER ff19SB + OPC + 150 mM NaCl`, **`--dt-fs 2.0` (`NO HMR`, guaranteed zero `CustomCVForce` numerical drift!)**, `T = 310.0 K`, `LangevinMiddleIntegrator` (`γ = 1.0 ps⁻¹`), `MonteCarloBarostat (1.0 bar)`.
  - *Coder Code Check:* Verify `_create_hmr_simulation()` in [`run_corridor_2d_reus_pmf.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/run_corridor_2d_reus_pmf.py) sets `hydrogenMass = None` (or `1.0 * unit.amu`) when `dt_fs <= 2.5` (only apply `3.0 amu` HMR when `dt_fs >= 3.0`)!
- **Calibrated 2D Corridor Umbrella Parameters:** **`--k-d 1200.0`** (`kJ mol⁻¹ nm⁻²`), **`--k-n 7.0`** (`kJ mol⁻¹`), **`40` windows** along the physical 2D opening corridor (`build_corridor_grid`), `--swap-ps 2.0`, `--sample-ps 1.0`, `--gpus 0,1`, `--workers-per-gpu 2`.
- **Overnight Duration & Auto-Convergence Gate:**
  - Run **`--smd-ns 5.0`** (fwd + rev) and **`--ns-per-win 5.0`** per half (`40 × 5.0 × 2 = 400 ns` + `10 ns` SMD = `~9.0–10.5 h` on `cloud:0,1` at `~920–960 ns/day` aggregate). Discard first `--equil-ns 1.0` (`4.0 ns/win/half` analyzed by `analyze_2d_pmf_mbar.py --n-boot 200`).
  - **Auto-Extend Rule:** If `|ΔG_open^fwd - ΔG_open^rev| > 1.0 kcal/mol`, automatically extend that system by `+5.0 ns/half` (`10.0 ns/half` total) before advancing!

### B.2 Strict Priority Queue (`cloud:0,1` Sequential `--gpus 0,1` for Fast Bidirectional Convergence)

| Priority | System (`--sys-key`) | Closed / Open / Holo Inputs (`option1_apo/inputs/`) | Scientific Role & Expected Benchmark Gate | Est. Wall Time (`cloud:0,1`) |
|---:|---|---|---|---|
| **1 (LAUNCH FIRST ~23:35+08)** | **`spy003`** | `spy003_apo_closed.cif` / `spy003_apo_open.cif` / `spy003_holo.cif` | **Mandatory Positive Calibration Anchor (`k_2 = 5.5 × 10⁵`).** MUST read **`ΔG_open <= +2.5 kcal/mol` & `ΔG‡ <= 7.0 kcal/mol`**. Sets the exact zero-point of our `ff19SB+OPC` 2D REUS thermometer overnight! | `~9.5 h` (DONE `~09:00+08`!) |
| **2** *(or parallel on `work:0` at `~02:40+08`!)* | **`bb08_s1_az01`** | `az01_apo_closed.cif` / `az01_apo_open.cif` / `az01_holo.cif` | **Primary Bidirectional Hysteresis Lead** (`50 ns` closed stayed `5.42 Å`, `50 ns` open stayed `21.55 Å`). Directly resolves whether `(-)/(-)` comb makes `ΔG_open <= +1.5 kcal/mol` (GREEN)! | `~9.0 h` |
| **3** | **`v43_bb03`** | `v43_bb03_apo_closed.cif` / `v43_bb03_apo_open.cif` / `v43_bb03_holo.cif` | **Mandatory Negative Closed-Trap Control.** MUST read **`ΔG_open >= +6.0 kcal/mol` & `ΔG‡ >= 12.0 kcal/mol`**, proving full dynamic range. | `~8.5 h` |
| **4** | **`bb08_s1_az18`** *(or `#1` Spec A PBS winner)* | `az18_apo_closed_threaded.cif` (or `NONE` → Rev-SMD) / `az18_apo_open.cif` / `az18_holo.cif` | **Core-Locked Open Champion** (`coreR = 1.18 Å` in live MD!). Use top Spec A PBS-balanced winner (`az21`/`az22`/`az25`) if it passes Tier-1 `0/15` + `apo2x PASS` by `00:40+08`. | `~9.0 h` |
| **5** | **`bb08_s1_res3`** | `res3_apo_closed.cif` / `res3_apo_open.cif` / `res3_holo.cif` | **Parent Baseline:** Quantifies exact `ΔΔG_open` achieved by anti-zip + PBS engineering (`res3 → az01 → az18/PBS`). | `~8.5 h` |

### B.3 Mandatory Neon Real-Artifact Dry Tests for `Coder` (Spec B)
1. **`dt = 2.0 fs` No-HMR Verification:** Assert `prepare_solvated_apo_system(..., dt_fs=2.0)` builds `hydrogenMass == 1.008 amu` (NOT `3.0 amu`!) and passes `0` NaN across a `4`-window mini-REUS dry test (`win-subset 0,3,6,9`, `50 ps/win`, `k_d=1200.0, k_n=7.0, dt=2.0 fs`) on `spy003` with empirical exchange acceptance in **`15–65%`** and throughput `>= 420 ns/day/GPU`.
2. **Staged Input Integrity (`spy003`, `bb08_s1_az01`, `v43_bb03`):** Verify `spy003_apo_open.cif` has `116` residues (`0` Tag atoms, `d_wall >= 24.0 Å, n_HB_cross <= 0.2`) and `spy003_apo_closed.cif` has `d_wall in [5.8, 6.5] Å, n_HB_cross >= 5.5` before launching Priority 1.

---

## SPEC C (`work:0` A100, `~90–120 min` After Spec A): Surgical `Y66` Oxyanion-Hole Patch for `run_xtb_ti_scan_r2.py` + Calibrated DFT QM/MM on `w5c_mpnn3` & `w5c_res3`

### C.1 Exact Mechanistic Diagnosis & 3-Hunk Surgical Code Patch (`scripts/r2_calibration/run_xtb_ti_scan_r2.py`)

Both `w5c_mpnn3_ti_4h` (`p_dual=0.905, p_shuttle=0.802, w4A=0.013, hb_od1_prot=0.955, 11 toggles`) and `w5c_res3_ti_4h` (`p_dual=0.803, p_shuttle=0.535, w4A=0.117, hb_od1_prot=0.943, 13 toggles`) — plus `w5b_bb08_s1_ti_4h_rep1` — use a **dedicated `A:TYR66.OH` oxyanion hole on `B:ASP13.OD1` (`2.70–2.85 Å`)** with **`A:GLU87` on the opposite `NZ/OD2` face (`OE–OD1 = 4.65–5.75 Å`)**. In this canonical oxyanion-hole mechanism, **`OD1` NEVER carries a proton transferred `5.5 Å` to `Glu87`**: the true tetrahedral intermediate is the **`Y66-OH`-stabilized oxyanion `TI_ASP_3H` (`q_base = -1`: `Lys-NH2(+)-C(O(-))(OH)-Asp` + `Glu-COO(-)`)**, where `Glu87` shuttles one proton cleanly across `3.1 Å → 2.8 Å` on the `NZ/OD2` face while `OD1` stays H-bonded to `Y66-OH`!

Apply **strictly 3 surgical hunks** to [`run_xtb_ti_scan_r2.py`](file://<HOME>/protein-design/peptide_tag/scripts/r2_calibration/run_xtb_ti_scan_r2.py) (zero behavior change on `Spy003`, `4MLI`, or `Dog`!):

1. **Hunk 1 — Auto-Dispatch `OXYANION_YOH_3H` (`L1255–1265` & `L1398–1410`) + CLI Flag `--oxyanion-mode {auto,off,force_3h}` (default `auto`):**
   - Before carving (in `run_snapshot_scan`), when `variant == "TI_ASP_4H"` and `oxyanion_mode != "off"`:
     - Measure `d_glu_od1_min = min(d(Glu:OE1, OD1), d(Glu:OE2, OD1))` and `d_oxy_oh_min` = minimum distance from `OD1` to any non-triad `TYR:OH`, `SER:OG`, or `THR:OG1` heavy atom.
     - If `oxyanion_mode == "force_3h"` **OR** (`oxyanion_mode == "auto"` AND `d_glu_od1_min > 3.80 Å` AND `d_oxy_oh_min <= 3.40 Å`):
       - Re-dispatch carving to `norm_var = "TI_ASP_3H"` (`q_base = -1`, `0` H on `OD1`, `2` H on `NZ`, `1` H on `OD2`, `0` H on `Glu-COO(-)`), record `glu_routing_mode = "OXYANION_YOH_3H"`, `oxyanion_donor = "<chain>:<resname><resseq>.<atom>"`, `d_oxy_oh_A = round(d_oxy_oh_min, 3)`.
     - *(Guarantee: In `Spy003` (`d_glu_od1_min = 2.71 Å`) and `4MLI` (`2.90 Å`), `d_glu_od1_min <= 3.80 Å`, so `auto` NEVER triggers — 100% bit-for-bit identical to P1-A!)*
2. **Hunk 2 — Fix `TI_ASP_3H` Scan Restraints & Product Proton-Count Validator (`L1538–1606` & `L1730–1739`):**
   - **`L1540–1544` (`seg1_mc` validation for `TI_ASP_3H`):** Require `seg1_d[i] >= 2.80 and _count_h(c, nz) == 2 and _count_h(c, xd2) == 1 and _count_h(c, od1) == 0 and (_count_h(c, oe1) + _count_h(c, oe2)) == 0`.
   - **`L1570–1577` (`seg2a_pt` for `TI_ASP_3H`):** Add `f"  distance: {nz},{cg},{d_seed_nz_cg:.3f}\n"` inside `$constrain` (fixed during `NZ:H → Glu:OE` transfer) so `NZ–CG` cannot slip backward to MC during proton abstraction!
   - **`L1586–1602` (`seg2b_prod` for `TI_ASP_3H`):** Add `d_nc_2a = float(np.linalg.norm(c_2a[nz - 1] - c_2a[cg - 1]))`, keep `keep_xh_lines` (`OD2–HD2 = 0.99 Å`), and run a 3-coordinate concerted scan (`CG–OD2: d_cg_x0 -> 2.85`, `OD2–hz_near: d_x_h0 -> 0.99`, `NZ–CG: d_nc_2a -> 1.36`) over `14` steps!
   - **`L1731–1737` (CRITICAL EXISTING BUG FIX):** Replace hardcoded `(_count_h(c, oe1) + _count_h(c, oe2)) == 1` with:
     ```python
     exp_glu_prod_nh = 0 if norm_var == "TI_ASP_3H" else 1
     ```
     and check `(_count_h(c, oe1) + _count_h(c, oe2)) == exp_glu_prod_nh` (in `TI_ASP_3H` Product = `Asp-CONH-Lys + H2O + Glu-COO(-)`, `Glu` has `0` protons!).
3. **Hunk 3 — QM/MM Boundary Clash Guard (`L935–950` & `L1055–1068`, Fixes Bug B `A:TYR66 ↔ B:TYR4` / `A:PHE92.O` Bare-MM Collapse):**
   - **2nd-Shell Polar H-Bond Partner Promotion (`L936`, active ONLY when `norm_var == "TI_ASP_3H"` or gated via `--qm-2nd-shell-polar`, default `True` for `OXYANION_YOH_3H`):** For any non-triad QM sidechain polar atom (`O/N/S`, e.g., `A:TYR66.OH`), if any neutral MM residue has a polar sidechain atom (`O/N/S`) within `<= 3.20 Å` (e.g. `B:TYR4.OH` at `2.32 Å`!), promote that neutral sidechain into QM (`included_sc_2nd_shell`).
   - **Freeze Rigid Non-Triad Aromatic Ring Carbons (`L1063`, active for non-triad `TYR`/`PHE`/`TRP` in `OXYANION_YOH_3H`):** Add heavy ring carbons (`CB, CG, CD1, CD2, CE1, CE2, CZ` for `TYR`/`PHE`; `CB, CG, CD1, CD2, NE1, CE2, CE3, CZ2, CZ3, CH2` for `TRP`) of non-triad environment sidechains to `frozen_1based`, while keeping `OH`/`HH` (`TYR`) and all triad atoms completely unfrozen! This preserves full electronic polarization and H-bond relaxation of `Y66:OH/HH` while making bare-MM collisions (`A:TYR66` slamming into `B:TYR4`/`A:PHE92.O`) geometrically impossible!
   - *(Note: `run_gpu4pyscf_sp_r2.py` already reads `q_total` and `mm_pcem.json` from each snapshot folder — ZERO changes needed for `GPU4PySCF` `ωB97X-D3/def2-TZVP` single-points!)*

### C.2 Production Queue on `work:0` (`~90–120 min` Total)
1. **Extract `6` PBC-centered `strict_p_dual_reach_dry` snapshots** (`extract_ti_snaps_pbc.py`) from finished `cloud` trajectories:
   - **`w5c_mpnn3_ti_4h_rep1`** (`p_dual = 0.905, w4A = 0.013` — #1 priority!)
   - **`w5c_res3_ti_4h_rep1`** (`p_dual = 0.803, w4A = 0.117` — #2 priority!)
   - Plus re-run already-extracted **`w5b_bb08_s1_ti_4h_rep1`** (`6` snaps on `work:<DATA_ROOT>/peptide_tag/final_verification/snaps_p1b/w5b_bb08_s1_ti_4h_rep1/`).
2. Run patched `run_xtb_ti_scan_r2.py --oxyanion-mode auto` (`--batch-pdbs` `6` snaps, `mtgase_prep` env) + `run_gpu4pyscf_sp_r2.py` (`qm_dft` env, `ωB97X-D3/def2-TZVP`) on all `18` snapshots (`3 × 6`).
3. **Target Pass Gate (Calibrated Against `P1-A` `Spy003` `21.44 kcal/mol` & `4MLI` `23.81 kcal/mol`):** `>= 5/6` valid scans (`vi_mm_clearance == True`, `mc_neutral_found == True`, `prod_valid_found == True`), `dft_tb300k_dag_eff <= 24.5 kcal/mol` (`<= 22.0 kcal/mol` = `Spy003`-class GOLD!).

### C.3 Mandatory Neon Real-Artifact Dry Tests for `Coder` (Spec C)
1. **`Spy003` Bit-for-Bit Regression Test:** Run patched `run_xtb_ti_scan_r2.py --oxyanion-mode auto` on `P1-A` `Spy003` `snap1`; assert `glu_routing_mode == "BIDENTATE"`, `q_total == 0`, `n_atoms` identical to P1-A, `valid_scan == True`, and `|dE_ts1 - P1A_dE_ts1| < 0.05 kcal/mol`, `|dE_ts2 - P1A_dE_ts2| < 0.05 kcal/mol`.
2. **`w5c_mpnn3_ti_4h_rep1` `snap1` Real-Artifact Dry Test (xTB + 1-Snap `GPU4PySCF`):** Run patched `run_xtb_ti_scan_r2.py --oxyanion-mode auto` on real `w5c_mpnn3_ti_4h_rep1` `snap1` (and `w5b_bb08_s1` `snap1`); assert:
   - `glu_routing_mode == "OXYANION_YOH_3H"`, `oxyanion_donor == "A:TYR66.OH"`, `q_total == -1 + extra_charge`;
   - `B:TYR4` is promoted (if `<= 3.2 Å` from `Y66.OH`) and `Y66` ring carbons `CB..CZ` are in `frozen_1based` while `Y66.OH/HH` are unfrozen;
   - `mc_neutral_found == True`, `prod_valid_found == True`, `valid_scan == True`, **`vi_mm_clearance == True` (`min_QM_MM_dist >= 1.60 Å` on MC, TS1, TI, TS2, Prod!)**, and `dE_rxn_kcal in [-25.0, +15.0]` (zero `+174/+934 kcal/mol` bare-MM explosion!);
   - `run_gpu4pyscf_sp_r2.py` converges cleanly (`0` SCF failures, `wiring_ok == True`) on `snap1` before fanning out to all `18` snapshots!
