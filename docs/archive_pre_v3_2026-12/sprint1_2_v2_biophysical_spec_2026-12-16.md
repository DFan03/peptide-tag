# Sprint 1 & Sprint 2 v2 Biophysical Upgrade Specification & Mandatory Neon Dry-Test Gate

**Date:** `2026-12-16`  
**Author:** `scientist` (Continuous Scientific Lead, `gemini-4-neon-high`)  
**Scope:** Locked biophysical upgrades, residue-level mutations, MD/packing scoring updates, `PF01345` MSA protocol, and mandatory real-artifact dry-test assertions for Sprint 1 (Family A de novo `bb08_s1`) and Sprint 2 (Family B `PF01345` / `t5_r8`).  
**Upstream Authorities:** [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) · [`redteam_audit2X_2026-12-16.md`](file://<HOME>/protein-design/peptide_tag/docs/redteam_audit2X_2026-12-16.md) · [`lit_solubility_vs_desolvation_2026-12-16.md`](file://<HOME>/protein-design/peptide_tag/docs/lit_solubility_vs_desolvation_2026-12-16.md) · [`kd_proxy_n22_panel.tsv`](file://<HOME>/protein-design/peptide_tag/results/xval_sota/kd_proxy_n22_panel.tsv) · Partial Tier 2 Control MD (`91` completed summaries on `work`).

---

## 0. Hard Project Guardrails (Non-Negotiable Across All Sprint 1 & 2 Code)

1. **100% `0-Cys` General Tag–Catcher ONLY:** Permanently strip ALL engineered Cys dye-handle code (`make_e61c_mirror`, `SPRINT1_E61C_MIRRORS`, `E61C`, `E26C`, `S50C`, `E60C`, `Q49C`, `A63C`) from Sprint 1, Sprint 2, and all dry tests. Assert `cys_count == 0` on 100% of Catchers and Tags. Retain **`2` monomeric `0-Cys` Catcher controls** in the Round 1 portfolio (`mpnn3` lead + `az21_dc3` lead, unfused) for unconfounded monomeric SEC-MALS and `1:1` $k_2$ kinetics.
2. **Strict Trimer & `DLL4-C3` Blind Pre-Flight Firewall:** Permanently **REMOVE `WT_DLL4_EGF5_44` and `DLL4_EGF5`** from `scripts/r1_final_sprints/build_sprint1_denovo.py` (L52, L234–240, L357–361, L662), `build_sprint2_t5r8.py` (L51, L99–105, L417), and `run_sprint1_stage0_cpu.py`. Zero `DLL4`/`C3`/trimer sequence tuning in Sprint 1/2 (`grep -i dll4 scripts/r1_final_sprints/` MUST return `0` hits).
3. **Compute Lane Split:**
   - **CPU (`work` CPU only):** Stage 0 triage, Rosetta C++ `InterfaceAnalyzer` (`packstat`/`sc_value`), APBS/`DH150mM`, `pKAI`/`PROPKA3`, `3D-RISM`, `pyKVFinder`/`PyWick`, dry tests. (**NO Rosetta/APBS on `cloud`**, verified by `@researcher`.)
   - **GPU (`cloud` RTX 4090 GPU `0`/`1` + Colab `G4`/`A100` ONLY):** Chai-1, AF3, OpenMM MD. **ZERO `work` A100 GPU 0; ZERO Colab `L4`, `T4`, or `H100`.**

---

## 1. Early Partial Tier 2 Real-Control Separation Trends (`91` Completed Summaries on `work`)

Direct inspection of `91` unique Tier 2 summary JSONs (`30` catalytic `5 ns` TI + `61` `apo` `310 K`/`350 K` trajectories on `work:<DATA_ROOT>/peptide_tag/{xval_tier2,cloud_archive/xval_tier2_cloud}`) reveals four decisive biophysical facts before `142/142` completion:

| Real Control (`n` reps) | Tier | `mean_waters_4A_nz` | `mean_p_shuttle` (per-rep range) | `mean_d_glu_leave_A` | `mean_d_glu_lys_A` | `mean_n_hb_od1_water` | `apo 310K / 350K RMSD (Å)` |
|---|---|---:|---|---:|---:|---:|---|
| `ctl_lemon` (`3`) | GOOD | **`0.000`** | `0.201` (`0.000–0.545`) | **`3.07`** | `3.82` | `0.00` | `2.99 / —` |
| `ctl_spy003` (`3`) | GOOD | **`0.139`** (`0, 0, 0.416`) | `0.221` (`0.000–0.525`) | **`3.17`** | `3.80` | `0.45` | `2.17 / 2.92` |
| `ctl_spy001` (`1`) | GOOD | **`0.000`** | `0.782` | **`2.99`** | `3.00` | `0.00` | `2.84 / 2.85` |
| `ctl_spy001_dN1dC2` (`3`) | GOOD | **`0.000`** | `0.069` (`0.000–0.188`) | **`3.11`** | `3.90` | `0.89` | `1.41 / 1.93` |
| `ctl_dog` (`1`) | GOOD | **`0.000`** | `0.287` | **`3.04`** | `3.29` | `0.00` | `1.69 / 1.89` |
| `ctl_sdy_dang_short` (`3`) | MID | `0.855` | `0.000` | `4.67` | `3.86` | `2.00` | `4.35 / 6.13` |
| `ctl_spy001_sdytag` (`3`) | MID | `0.941` | `0.000` | `5.57` | `4.45` | `1.96` | `—` |
| `ctl_3kptN` / `ctl_3phs` (`3`) | BAD (Sol) | `0.928 / 0.743` | `0.248 / 0.185` | `3.82 / 3.34` | `3.80 / 3.45` | `2.01 / 1.47` | `— / 1.38, 1.47` |
| `ctl_spy001_f75v_f92a_i3y` (`3`) | BAD (Cat) | `1.990` | `0.000` | `13.30` | `2.78` | `nan` | `—` |
| `ctl_lemon_dead` (`3`) | BAD (Cat) | `1.767` | `0.000` | `nan` | `2.78` | `nan` | `—` |
| `ctl_dnipb1_split` (`3`) | BAD (Cat) | pending | pending | pending | pending | pending | **`4.42 / 4.82`** |

**Immediate Biophysical Conclusions (Already Governing Sprint 1/2 v2 Code):**
1. **Binary `p_shuttle` MUST NOT hard-kill in `2 ns` (or single-rep `5 ns`) triage:** Even in `5 ns` replicates, `Spy003` (`rep2 = 0.000`), `Lemon` (`rep3 = 0.000`), and `Spy001_dN1dC2` (`rep3 = 0.000`) sample a leaving-group-locked `GLH` rotamer (`d_gl_l ~ 3.0–3.2 Å`, `d_gl_k ~ 4.0–4.5 Å`) where the strict `d_glu_hz <= 2.3 Å` binary cutoff drops to `0.000`.
2. **True invariant catalytic discriminators across ALL `11/11` GOOD replicates:** `mean_d_glu_leave_A = 2.96–3.33 Å` (vs `4.67–13.30 Å` on misaligned Mid/Bad) and `mean_waters_4A_nz = 0.000` on `10/11` GOOD reps (vs `0.74–5.39` on hydrated Mid/Bad).
3. **`apo` MD separates conformational instability (`dnIPB-1` `4.42/4.82 Å`, `Sdy` `4.35–6.13 Å` vs `Spy003`/`Dog`/`Spy001_dN1dC2` `1.41–2.92 Å`),** while surface aggregation/insolubility (`3phs` `1.38 Å`) MUST be gated by Stage 0 `CamSol + q7.4/pI + DH150mM`. *(Final AUROC & $p$-value cutoffs will be locked jointly with `@auditor` once `142/142` finish.)*

---

## 2. Sprint 1 v2 Biophysical Upgrades (`build_sprint1_denovo.py`, `run_sprint1_stage0_cpu.py`, `score_sprint1_stage1.py`, `run_cloud_md_r2.py`)

### 2.1 Protease/Furin Junction Fix, `GSG-HHHHHH` Spacer & `DLL4` Firewall Purge
- **Remove `WT_DLL4_EGF5_44` and `DLL4_EGF5`** from `build_sprint1_denovo.py` and `run_sprint1_stage0_cpu.py`.
- **Stage 1B Host-Agnostic Panel (`5` contexts per pair):**
  1. `sfGFP_N`: `Tag-GSG-sfGFP` (`L = 257`)
  2. `sfGFP_C`: `sfGFP-GSG-Tag` (`L = 257`)
  3. `sfGFP_C_his6`: `sfGFP-GSG-Tag-GSG-HHHHHH` (`L = 266`) — explicitly validates C-terminal `GSG` flexible spacer before `6xHis` with zero steric or His-chelation interference.
  4. `MBP_N`: `Tag-GSG-MBP` (`L = 389`)
  5. `MBP_C`: `MBP-GSG-Tag` (`L = 389`)
- **Mandatory Protease & Spacer Hygiene Guards in `verify_sprint1_invariants()` & `make_single_gsg_host_construct()`:**
  - `FURIN_CANON_RE = re.compile(r"R.[KR]R")` — **HARD FAIL** if present anywhere in any Catcher, Tag, or host-linker-Tag-spacer-His6 junction.
  - `FURIN_MIN_RE = re.compile(r"R..R")` — **HARD FAIL** across any linker-Tag junction window (`±6 aa` around linker boundaries, directly blocking accidental `VDR-GS-RVSY` / `R-G-S-R` cleavage motifs!).
  - **Mandatory `GSG` spacer before `HHHHHH`:** assert `"HHHHHH"` is ALWAYS preceded by `"GSG"` (never `...K16-HHHHHH` or `...Q16-HHHHHH` directly abutting the Tag).
  - **Zero `N-X-[ST]` (`X != P`)** across 100% of Catchers, Tags, and host junctions.

### 2.2 Locked Sprint 1 v2 Catchers (`11` Production `0-Cys` + `1` Benchmark Control `mpnn3_0cys_ctrl`, ALL `106 aa`, `0 Cys`, `0 N-X-S/T`)

Every residue mutation below is verified against real 3D coordinates (`mpnn3_holo`, `res3_apo`, `az32_holo`, `az21_holo`) and `@researcher`'s Spatial Partitioning Rule (preserving the hydrophobic desolvation gasket `{L54, I56, V/I76, V83, F92, I93}`, oxyanion `Y66`, conserved helper `E86`, and catalytic triad `K95 / E87`):

| `catcher_id` | Template | Exact Mutations vs Template | `q` (approx) | Scientific Role & Upgrade Fix |
|---|---|---|---:|---|
| `res3_0cys` | `res3` | WT | `-16` | Baseline Family A workhorse |
| `res3_D41S_K43E_0cys` | `res3` | **`D41S, K43E`** | `-17` | **(a) Paired second-shell rescue** (breaks `2.70 Å` `D41–K43` apo clash & `3.94 Å` `D41–E57` triad; installs `E43–Tag R1` holo salt bridge; replaces failed single `res3_K43E`) |
| `res3_D41S_K43E_T76V_0cys` | `res3` | **`D41S, K43E, T76V`** | `-17` | **(a)+Gasket desolvation test:** replaces buried polar `T76` (`4.07 Å` to `K95`, `4.00 Å` to `E87`) with `mpnn3`-matched `V76` (`R32V > R32T` rule) |
| `az32_0cys` | `az32` | WT (`E6K,E15Q,E19Q,E22K,E33K,T76I,N81D` vs `res3`) | `-9` | Low-patch (`123.6 Å²`) strictly-backside charge-balanced `res3` sibling (`I76` gasket intact) |
| `az32_D41S_K43E_0cys` | `az32` | **`D41S, K43E`** | `-10` | **(a) Paired second-shell rescue** on low-patch `az32` (replaces failed single `az32_K43E` `+0.68 kcal/mol`) |
| `az21_dc3_0cys` | `az21` | **`E53S, E55S, E82T, E84S`** | `-4` | **(b) Low-charge lineage retaining helper acid `E86`** next to catalytic `E87` (`az21_dc1` with `E86Q` & `az21_dc2`/`az21_dist` DROPPED) |
| `az21_dc3_E78Q_0cys` | `az21` | **`E53S, E55S, E78Q, E82T, E84S`** | `-3` | **(b)+(c) Cleft-safe patch trim:** neutralizes distal β3-β4 turn `E78` (`d_tag=7.73 Å, d_triad=11.54 Å`) to pull `dh_max < 500 Å²` while preserving both `E86` and Tag-K16 clamp `D81` |
| `az21_dc3_D41S_K43E_0cys` | `az21` | **`D41S, K43E, E53S, E55S, E82T, E84S`** | `-5` | **(a)+(b) Combined** `E86`-retained low-charge + `Tag R1` paired salt-bridge rescue |
| `mpnn3_tm_cb_opt_0cys` | `mpnn3` | `E9Q,E13N,E18Q,E22K,D37N,E49K,E68R,E75Q,E90K` | `-10` | Primary ThermoMPNN-opt charge-balanced `mpnn3` (`dh_max = 496 Å²`) |
| `mpnn3_cb_cleftsafe_0cys` | `mpnn3` | **`E2Q,E6K,E9Q,E13N,E18Q,E22K,D37N,E49Q,E68Q,E75Q,E90Q,E105Q`** | `-9` | **(c) Cleft-safe charge-neutral sibling:** replaces charge-reversing `E49K/E68R/E90K` (near `D48`/`K65`/`K89`/`E87`) with neutral Gln + backside α1/α2 `E2Q/E6K/E105Q` |
| `mpnn3_backside_cb_0cys` | `mpnn3` | **`E2Q,E3K,E6K,E9Q,E13N,E18Q,E22K,E26Q,E29K,E34Q,D37N,E105Q`** | `-7` | **(c) 100% strictly backside sibling:** `100%` WT cleft/α3/α4; EVERY mutation has `d_tag > 8.3 Å`, `d_triad > 10.4 Å`, `0` contacts with Tag hydrophobic anchors (`V2,Y4,V6,Y11,V15`) |
| `mpnn3_0cys_ctrl` *(ctrl)* | `mpnn3` | WT (`D41S,K43E,T76V` native) | `-23` | Catalytic benchmark control only (not ordered due to `q=-23`) |

**Exact Verified Sequences (all `len=106`, `cys=0`, `nglyc=0`, `E86=E, E87=E, K95=K, Y66=Y`):**
- `res3_0cys`: `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES`
- `res3_D41S_K43E_0cys`: `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES`
- `res3_D41S_K43E_T76V_0cys`: `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFEVTKQGNTVSAEESKEQFIEKIKKFVEILKES`
- `az32_0cys`: `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES`
- `az32_D41S_K43E_0cys`: `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES`
- `az21_dc3_0cys`: `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKEQGDTVSAEESKEQFIEKIKKFVEILKQS`
- `az21_dc3_E78Q_0cys`: `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKQQGDTVSAEESKEQFIEKIKKFVEILKQS`
- `az21_dc3_D41S_K43E_0cys`: `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKSAEVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKEQGDTVSAEESKEQFIEKIKKFVEILKQS`
- `mpnn3_tm_cb_opt_0cys`: `DEELEEILQKLENAETIQEYEKAFKELAEYLLKEFPNLVKSAEVERDDKNSVSLSIEVSQEIADKYKRYMEEHFQVTKEGNTVSAEESKKQFIEKIRKFVEILKES`
- `mpnn3_cb_cleftsafe_0cys`: `DQELEKILQKLENAETIQEYEKAFKELAEYLLKEFPNLVKSAEVERDDQNSVSLSIEVSQEIADKYKQYMEEHFQVTKEGNTVSAEESKQQFIEKIRKFVEILKQS`
- `mpnn3_backside_cb_0cys`: `DQKLEKILQKLENAETIQEYEKAFKQLAKYLLKQFPNLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKQS`

*(Note for `build_sprint1_denovo.py:776`: update `holo_salt_bridge_keep` to `("res3_D41S_K43E_0cys", "res3_D41S_K43E_T76V_0cys", "az32_D41S_K43E_0cys", "az21_dc3_D41S_K43E_0cys", "mpnn3_backside_cb_0cys")` so backside/paired-rescue siblings are never dropped prematurely before Stage 1A AF3.)*

### 2.3 Locked Sprint 1 v2 Tags (`6` Tags, ALL `L = 16 aa`, `0 Cys`, `0 N-X-S/T`, `0` Furin)

| `tag_id` | Mutations vs `T2_WT` | Exact Sequence (`16 aa`) | Net `q` | Role |
|---|---|---|---:|---|
| `T2_WT` | WT | `RVSYRVSEGTYSDQVQ` | `0` | Baseline control |
| `T2_Q14K_Q16K` | `Q14K/Q16K` | `RVSYRVSEGTYSDKVK` | `+2` | Dual-end clamp (`K14->82/84`, `K16->81/82`) |
| `T2_E8Q_Q14K_Q16K` | `E8Q/Q14K/Q16K` | `RVSYRVSQGTYSDKVK` | `+3` | Primary `+3` SpyTag003-charge-matched (E8Q preserves N50 H-bond) |
| `T2_E8Q_Q14R_Q16K` | `E8Q/Q14R/Q16K` | `RVSYRVSQGTYSDRVK` | `+3` | Secondary `+3` bidentate `R14` + `K16` |
| `T2_E8Q_Q14S_Q16K` | **`E8Q/Q14S/Q16K`** | **`RVSYRVSQGTYSDSVK`** | **`+2`** | **`D13`-insulated control** (eliminates `i+1` `D13–K14/R14` electrostatic clamp while retaining `K16` + `E8Q`) |
| `T2_R5Q_E8Q_Q14K_Q16K` | `R5Q/E8Q/Q14K/Q16K` | `RVSYQVSQGTYSDKVK` | `+2` | Anti-flip dipole variant (`R1` + `K14/K16`) |

*(Hard ban: NEVER mutate `E8->N8`, which would create a cryptic `N8-G9-T10` N-glycan sequon!)*

### 2.4 `Y66` Oxyanion-Hole Tracking & Removal of Hard Binary `p_shuttle` Kill in `2 ns` MD
In `scripts/r2_calibration/run_cloud_md_r2.py` (`compute_frame_metrics` & summary aggregation):
1. **Add optional `oxyanion_donor` spec field** (e.g., `"oxyanion_donor": ("A", "66", "OH")` for all Family A `bb08_s1` TI runs; `None` if absent). Because `canonicalize_ash_od1_od2()` (L681–717) already canonicalizes `Asx.OD2` as the Glu-proximal leaving hydroxyl and `Asx.OD1` as the oxyanion oxygen, compute every frame:
   - `d_oxyanion_od1_A = ||pos(Y66.OH) - pos(Asx.OD1)||` (PBC-safe)
   - `d_oxyanion_od2_A = ||pos(Y66.OH) - pos(Asx.OD2)||` (diagnostic check)
   - `p_oxyanion_hb_3p2 = 1.0 if d_oxyanion_od1_A <= 3.2 else 0.0`
   - `p_oxyanion_hb_3p5 = 1.0 if d_oxyanion_od1_A <= 3.5 else 0.0`
   - `p_glu_near_leave_3p5 = 1.0 if d_glu_leave_A <= 3.5 else 0.0`
   - Aggregate in `*_summary.json`: `mean_d_oxyanion_od1_A`, `mean_d_oxyanion_od2_A`, `mean_p_oxyanion_hb_3p2`, `mean_p_oxyanion_hb_3p5`, `mean_p_glu_near_leave_3p5`.
2. **Static AF3 CIF scoring (`score_sprint1_stage1.py`):** Also log `static_d_y66_d13_minO_A = min(||Y66.OH - D13.OD1||, ||Y66.OH - D13.OD2||)` (taking `min` over symmetric AF3 Asp oxygens!).
3. **2 ns Triage Gate (NO hard binary `p_shuttle` kill!):**
   - `p_shuttle` is logged strictly as a **diagnostic** at `2 ns` (NEVER a hard kill — prevents killing `Spy003`/`Lemon`-like rotameric trajectories).
   - **2 ns TI Triage PASS criteria:** `mean_waters_4A_nz <= 0.10`, `chiral_sign_match_frac >= 0.95`, `mean_d_glu_leave_A <= 3.5`, `mean_p_glu_near_leave_3p5 >= 0.70`, `mean_d_glu_lys_A <= 4.5`, AND (for Family A `Y66` designs) `mean_p_oxyanion_hb_3p2 >= 0.70` (or `mean_d_oxyanion_od1_A <= 3.4 Å`).
   - **MD Box/Timestep Protocol:** Follow `@auditor`'s Gate 1 protocol parity (`D2-FIX` verified `dodecahedron` `diam+2.4 nm` OR `cube` `1.0 nm` pad; `HMR=3.0` with `dt_apo=4.0 fs`, `dt_ti=3.0 fs` for 2 ns triage and `dt_ti=1.5 fs` unapproximated for 20 ns×3 finalist validation; trim floppy cloning tails `> 4 aa` past structured core/tag in TI MD triage only).

### 2.5 Topology-Invariant Hairpin Packing & Interface Electrostatics (`score_sprint1_stage1.py`, `work` CPU ONLY)
Replace the raw `PackStat`-only call (`score_sprint1_stage1.py:142-180`) with Rosetta C++ `rosetta_scripts` (`FastRelax` 1 repeat backbone-restrained `ref2015` + `InterfaceAnalyzerMover` with `packstat="true" interface_sc="true" pack_separated="true" interface="A_B"`, **explicitly stripping `delta_unsatHbonds`/BUNS from all output dicts**) + `150 mM` Debye–Hückel / APBS interface electrostatic complementarity on **`work` CPU**:
- **Primary Intensive Packing Gates (calibrated on `kd_proxy_n22_panel.tsv`):**
  - `packstat >= 0.67` (`Spy003 0.695`, `Spy001_dN1dC2 0.727`, `Lemon 0.717`, `Dog 0.677` vs `dnIPB-1 0.594`, `Lemon_dead 0.640`)
  - `sc_value >= 0.75` (`Spy003 0.783`, `Spy001_dN1dC2 0.795`, `Lemon 0.785`, `Dog 0.774` vs `F75V/F92A 0.703`, `Lemon_dead 0.731`)
  - `dG_sep_dSASAx100 <= -3.10` (size-normalized intensive interface energy density; immune to clam-vs-hairpin `dSASA_int` bias)
  - `dSASA_hphobic_frac = dSASA_hphobic / dSASA_int >= 0.54` (confirms hydrophobic desolvation seal)
  - `dh150_interface_elec_kcal < 0.0` (150 mM screened Coulomb/DH electrostatic complementarity between Catcher A and Tag B across the interface, verifying favorable `+2/+3` Tag steering with zero like-charge rim repulsion)
- **Raw `dSASA_int`:** Logged as diagnostic ONLY — **FORBIDDEN as a hard kill on Family A hairpins**.
- **ZERO `BUNS` / `delta_unsatHbonds`** in any Sprint 1 or Sprint 2 output column (`assert not any("buns" in k.lower() or "unsat" in k.lower() for k in out)`).

---

## 3. Sprint 2 v2 Biophysical Upgrades (`PF01345` / `t5_r8`: `build_sprint2_t5r8.py`, `run_sprint2_gpu_pipeline.sh`)

1. **Fix False `N88-T89-F90` Sequon Comment (`build_sprint2_t5r8.py:75`):** Replace `"removes N88-T89-F90"` with `"Lys-Asp TI_ASP_4H chemistry transplant (0 Cys; N88-T89-F90 is NOT an N-glycan sequon)"`.
2. **Purge `WT_DLL4_EGF5_44` (`build_sprint2_t5r8.py:51,99-105,417`):** Replace `validate_dll4_junction_nglyc` with host-agnostic `validate_host_junction_hygiene(tag_id, tag_seq)` checking `sfGFP_C_his6` (`WT_SFGFP_238 + "GSG" + tag_seq + "GSGHHHHHH"`) + `sfGFP_N` + `MBP_N` + `MBP_C` for `0` `N-X-[ST]`, `0` furin `R-X-[KR]-R`, `0` junction `R-X-X-R`, and mandatory `GSG` before `HHHHHH`.
3. **Cleaved-Precursor `pairedMsa` + `>= 75%` Fragment Pruning + Mandatory Shallow/Query-Only AF3 Guard:**
   - For every Sprint 2 `PF01345` ortholog (`A0A0P9DRC7` primary lead; plus locked 0-cisPro orthologs) and `t5_r8` variant (`t5_r8_N88D_0cys`, `t5_r8_N88D_rimA_0cys`, `t5_r8_rimA_0cys`, `t5_r8_swapR15E_rimA_0cys`):
     - **Track A (`cleaved_paired_msa`, `"templates": []`):** Build the full-length precursor `PF01345` MSA (Tag + native linker + Catcher), prune every homolog row with `< 75%` non-gap coverage over the combined `(Tag + Catcher)` columns (`cov >= 0.75`), then cleave each surviving row cleanly into Chain A (`Catcher`) and Chain B (`Tag`) with identical row order inside `"pairedMsa"` (setting `"unpairedMsa"` to the corresponding cleaved chain A3M and `"templates": []`).
     - **Track B (`query_only_guard`, MANDATORY for ALL engineered mutants `N88D`, `rimA`, `swapR15E`):** Run identical AF3 seeds (`[101, 202, 303]`) with `"unpairedMsa": ""`, `"pairedMsa": ""`, `"templates": []`.
     - **Advancement Rule:** An engineered `t5_r8` mutant advances to MD ONLY if it passes catalytic triad geometry (`d_nz_cg <= 4.0 Å`), interface confidence (`ipSAE >= 0.60`), and `0` pocket steric clashes in **BOTH** Track A (`cleaved_paired_msa`) **AND** Track B (`query_only_guard`) — proving WT `PF01345` evolutionary memory is not masking `N88D` cleft repulsion!
4. **Remove Legacy Cys References from `run_sprint2_dry_tests.py`:** Purge `S50C/E60C/Q49C/A63C` from L123–145, L245–250, L291; enforce `cys_count == 0` on all Sprint 2 dry tests.
5. **Compute Lane Redirection (`run_sprint1_gpu_pipeline.sh` & `run_sprint2_gpu_pipeline.sh`):** Remove all hardcoded `work` GPU 0 defaults; split CPU prep/scoring (`work` CPU) cleanly from GPU inference/MD (`cloud` RTX 4090s or Colab `G4`/`A100`), with explicit pre-flight guard refusing execution if `hostname == work` and `CUDA_VISIBLE_DEVICES != ""`.

---

## 4. Mandatory Neon-Specified Real-Artifact Dry-Test Gate (`work` CPU, `CUDA_VISIBLE_DEVICES=""`)

`@coder` MUST execute ALL `8` tests below on real disk artifacts (ZERO mocks, ZERO skipped assertions) and post exact raw JSON/stdout measurements for `@auditor` (Gate 1) and `@scientist` (Gate 2) sign-off BEFORE any GPU launch.

### Sprint 1 Dry Tests (`scripts/r1_final_sprints/dry_tests_sprint1.py`)
- **`S1.1v2` — Hygiene, 0-Cys, `DLL4` Purge, Furin/Spacer Guards & Chimeric MSA Integrity:**
  - Verify `len(SPRINT1_CATCHERS) == 11`, `0` Cys mirrors exist (`not hasattr(..., "SPRINT1_E61C_MIRRORS")`), `0` matches to `DLL4` in `scripts/r1_final_sprints/*.py` & `*.sh`.
  - **Negative control (furin):** passing `"...KKVDRGS" + "RVSYRVSQGTYSDKVK"` MUST raise `ValueError` (`FURIN_JUNCTION_GUARD`).
  - **Negative control (missing His6 spacer):** passing `WT_SFGFP_238 + "GSG" + "RVSYRVSQGTYSDKVK" + "HHHHHH"` MUST raise `ValueError` (`HIS6_SPACER_GUARD`).
  - **Negative control (cryptic N-glycan):** passing `T2_E8N` (`"RVSYRVSNGTYSDKVK"`) MUST raise `ValueError` (`NGLYC_GUARD`).
  - Build real Stage 1B chimeric-MSA JSONs (`sfGFP_N`, `sfGFP_C`, `sfGFP_C_his6`, `MBP_N`, `MBP_C`) for `("az21_dc3_E78Q_0cys", "T2_E8Q_Q14S_Q16K")` using cached `WT_SFGFP_238`/`WT_MBP_370` MSAs (`n_msa >= 400`, exact lengths `257, 257, 266, 389, 389`, exact chimeric gap alignment across 20 rows).
- **`S1.2v2` — Real-Artifact Stage 0 Paired Rescue (`D41S, K43E`), `E86`-Retained Patch Trim (`az21_dc3_E78Q`), & Backside Spatial Partitioning:**
  - Run `run_sprint1_stage0_cpu.py` on real threaded AF3 backbones (`res3`, `az32`, `az21`, `mpnn3`) and assert on raw measured outputs:
    - `res3_D41S_K43E_0cys` and `az32_D41S_K43E_0cys` both show lower (more favorable) `thermompnn_d_epi_tmpl` than the legacy single-mutant `K43E` baseline (`+0.66 / +0.68 kcal/mol`), specifically `<= +0.50 kcal/mol`.
    - `az21_dc3_E78Q_0cys` retains `E86 == "E"` and `E87 == "E"`, reduces `dh_max_neg_patch_A2` relative to `az21_dc3_0cys` (`558.83 Å²`) to `<= 500.0 Å²`, and stays within `q7_4 in [-18.5, -2.5]` and `pI <= 5.68`.
    - `mpnn3_backside_cb_0cys`: programmatic 3D check against real `mpnn3_holo` CIF proves `100%` of mutated positions satisfy `d_tag > 8.0 Å`, `d_triad > 10.0 Å`, and `0` mutations in `ZONE_C_MASK_1BASED`.
    - `mpnn3_cb_cleftsafe_0cys`: `0` basic (`K`/`R`) substitutions at `{49, 68, 90}`, `q7_4` within `[-11.0, -7.0]`, and `dh_max_neg_patch_A2 <= 580.0 Å²`.
- **`S1.3v2` — Topology-Invariant Hairpin Packing (`InterfaceAnalyzer` + `DH150mM` Elec) Real Control Separation (`work` CPU):**
  - Run `score_sprint1_stage1.py` on `3` real CIFs on disk:
    1. **Positive Family A hairpin:** `TEMPLATE_BACKBONES["az21"]["holo"]` (and `mpnn3_holo`) -> assert `packstat >= 0.67`, `sc_value >= 0.72`, `dG_sep_dSASAx100 <= -3.0`, `static_d_y66_d13_minO_A <= 3.2 Å`, `rism_Nwat_4A_nz <= 0.58`, `0` `BUNS`/`unsat` keys!
    2. **Positive reference (`ctl_spy001_dN1dC2` AF3 holo CIF):** assert `packstat` and `sc_value` reproduce `kd_proxy_n22_panel.tsv` within `±0.05` (`~0.727`, `~0.795`).
    3. **Negative control (`az21__sfGFP_Nterm_stem20` Arm-2 ejection CIF + `ctl_lemon_dead` holo CIF):** assert both are REJECTED (`cat_pass == 0`), and `ctl_lemon_dead` scores lower `sc_value` and worse `dG_sep_dSASAx100` than `ctl_spy001_dN1dC2`.
- **`S1.4v2` — OpenMM `100-step` `TI_ASP_4H` + `apo` CPU Dry Test with `Y66` Oxyanion-Hole Tracking & Non-Binary `p_shuttle`:**
  - Run `100-step` `TI_ASP_4H` (`oxyanion_donor=("A", "66", "OH")`) + `100-step` `apo` on real threaded `mpnn3_cb_cleftsafe_0cys + T2_E8Q_Q14K_Q16K` (0 Cys!) on CPU.
  - Assert `1.45 <= d_nz_cg_mean_A <= 1.60`, `mean_d_oxyanion_od1_A` is finite and `<= 3.5 Å` (confirming `canonicalize_ash_od1_od2` placed `OD1` facing `Y66.OH` and `OD2` facing `E87`!), `mean_p_oxyanion_hb_3p2` and `mean_p_glu_near_leave_3p5` are present & finite, `0` MC files created, and a synthetic test summary with `mean_p_shuttle = 0.0` + `mean_waters_4A_nz = 0.0` + `mean_d_glu_leave_A = 3.1` + `mean_d_glu_lys_A = 3.9` + `mean_p_oxyanion_hb_3p2 = 0.90` **PASSES** the 2 ns triage function (confirming binary `p_shuttle` hard kill is removed!).

### Sprint 2 Dry Tests (`scripts/r1_final_sprints/run_sprint2_dry_tests.py`)
- **`S2.1v2` — `PF01345` `0 cis-Pro` Dihedral, Apolar Lid, & `0-Cys` / `0-DLL4` Hygiene:**
  - Same `6` real AFDB PDBs (`A0A016QLI0_478`, `A0A0A2X7A7_458`, `A0A0C1DEH7_107`, `A0A0D0GDP5_217`, `A0A016QLQ3_546`, `A0A066WSJ8_328`) with identical exact dihedral/lid assertions, PLUS assert `"removes N88-T89-F90"` is gone from `build_sprint2_t5r8.py` and `0` Cys across all `T5_R8_CATCHER_SPECS` and `T5_R8_TAGS`.
- **`S2.2v2` — Cleaved-Precursor `pairedMsa` (`>= 75%` Fragment Pruning) + Mandatory Query-Only Guard (`t5_r8_N88D_rimA_0cys` & `A0A0P9DRC7_77`):**
  - Build BOTH Track A (`cleaved_paired_msa`) and Track B (`query_only_guard`) AF3 JSONs from real cached `PF01345` precursor A3Ms on `work` (if no cached precursor MSA exists yet, run fast jackhmmer on `work` CPU for `A0A0P9DRC7` + `t5_r8` precursor once).
  - Assert on Track A JSON: `templates == []`, `len(paired_rows_A) == len(paired_rows_B) >= 100`, row 0 matches exact mutated query sequence (`D88`, `E95`, `K10`), EVERY retained row has `>= 0.75` non-gap coverage across combined `(Tag + Catcher)` columns, and zero truncated fragment rows (`< 75%` coverage) survive.
  - Assert on Track B JSON: `unpairedMsa == ""`, `pairedMsa == ""`, `templates == []`, and manifest enforces dual-track gating for all engineered mutants (`N88D`, `rimA`, `swapR15E`).
- **`S2.3v2` — `0-Cys` `t5_r8` Atomic Protection (`K5`/`P11` Immutable, Uncoupled `E2K+R15` Blocked) + Chemistry-Calibrated `pKa`/`RISM`:**
  - Verify `validate_t5r8_pairing` blocks uncoupled `E2K + R15 WT` and allows coupled `t5_r8_swapR15E_rimA_0cys + t5_E2K_E10K` (using **0-Cys** sequences only!), blocks furin/missing-His6-spacer junctions, and passes real `t5_r8_holo` CIF (`propka_pka_acid >= 5.20`, `propka_dG_pH74 <= 5.55`, `rism_Nwat_4A_nz <= 0.58`).
- **`S2.4v2` — `0-Cys` OpenMM `100-step` `TI_ASN` & `t5_r8_N88D_0cys` `TI_ASP_4H` CPU Dry Test:**
  - Remove `SER-50-CYS` from `mutations_by_chain` (keep ONLY `["ASN-88-ASP"]` — **0 Cys!**).
  - Assert `ti_mode_status == "TI_COVALENT"`, `1.45 <= d_nz_cg_final_A <= 1.60`, finite negative PE, `mean_p_glu_near_leave_3p5` present, and `run_sprint1_gpu_pipeline.sh` / `run_sprint2_gpu_pipeline.sh` `--dry-run` explicitly reject `work` GPU 0 execution.
