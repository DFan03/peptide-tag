# Round 2 GPU Saturation & Calibration Specification (`peptide_tag`)

**Date:** `2026-12-12`  
**Author:** Lead Biophysical Scientist (`Gemini 4 Neon High`)  
**Status:** LOCKED FOR IMMEDIATE `Coder` EXECUTION (aligned with Round 1C `AGREED` Convergence Verdict)  
**Upstream Anchors:** [`audit_round1c_carbon_high_convergence_2026-12-11.txt`](audit_round1c_carbon_high_convergence_2026-12-11.txt) · [`r1_control_validation_matrix_2026-12-11.md`](r1_control_validation_matrix_2026-12-11.md) · [`controls_v2_manifest.tsv`](../scripts/controls_v2/controls_v2_manifest.tsv) · [`compute_env_inventory_2026-12-11.md`](compute_env_inventory_2026-12-11.md)  
**Compute Policy:** Zero sustained compute on `<WORKSTATION>` or `Mac`. Saturate **`work:0` (`A100 80GB`)**, **`work` CPUs**, and **`cloud:0,1` (`2× RTX 4090`; NEVER touch `cloud:2,3`)** in parallel with stage-resumable `.done_<stage>` markers.

---

## 0. Parallel Hardware Saturation Schedule (Zero Idle GPUs)

| Hardware | Primary Queue | Secondary / Follow-On Queue | Est. Wall-Clock | Output Root |
| :--- | :--- | :--- | :--- | :--- |
| **`work` CPU** (`4×8` cores) | **Workstream A Step 1:** AF3 `--norun_inference` MSA cache (`25` unique chains) | **Workstream C:** `xtb 6.5.1` 2-segment TI-seeded QM scans (starts immediately after first `4MLI`/`Dog`/`E77D` TI MD finishes) | `~1.0 h` (MSA) + `~2.5 h` (`xtb`) | `<DATA_ROOT>/peptide_tag/r2_af3/` & `<DATA_ROOT>/peptide_tag/r2_xtb/` |
| **`work:0` (`A100 80GB`)** | **Workstream A Step 2:** AF3 `--norun_data_pipeline --run_inference` (`40` template-free jobs, 3 seeds × 5 samples) | Ready for Round 2 *de novo* generation / Boltz-2 / `GPU4PySCF` | `~45–60 min` GPU inference | `<DATA_ROOT>/peptide_tag/r2_af3/` |
| **`cloud:0` (`RTX 4090`)** | **Workstream B2 Priority (`Lys-Asp` TI MD):** `4MLI`, `E77D`, `Spy003`, `Lemon` (`20 ns × 2` each, `OPC`) | **Workstream B1 (`Lys-Asp` + `Sdy` Michaelis/Apo `50 ns` MD, `OPC`)** | `~6 h` (B2) + `~7 h` (B1) | `<DATA_ROOT>/peptide_tag/r2_md/gpu0/` |
| **`cloud:1` (`RTX 4090`)** | **Workstream B2 Priority (`Lys-Asn` TI MD):** `Dog`, `R2`, `Snoop`, `dnIPB-1` (`20 ns × 2` each, `OPC`) | **Workstream B1 (`Lys-Asn` + `3kptN` Michaelis/Apo `50 ns` MD, `OPC`)** | `~6 h` (B2) + `~5 h` (B1) | `<DATA_ROOT>/peptide_tag/r2_md/gpu1/` |

> **Critical Scheduling Rule:** Run **Workstream B2 (`4MLI`, `E77D`, `Dog` TI MD)** FIRST on `cloud:0,1` (immediately after quick `2 ns` equilibrated `OPC` Michaelis pre-seeding or directly from Batch-1 `4mli_holo`/`dog_holo` equilibrated frames), so **Workstream C (`xtb 6.5.1`)** can start saturating `work` CPUs within `~1.5 hours`!

---

## 1. Workstream A (`work:0` A100 80GB): Orthogonal AF3 Control Cross-Check

### 1.1 Environment, Anti-Leakage & MSA-Caching Architecture
- **Executable:** `/opt/soft/anaconda3/envs/af3/bin/python /opt/soft/alphafold3/run_alphafold.py`
- **Weights & DBs:** `--model_dir=/opt/soft/alphafold3/models` · `--db_dir=/opt/soft/alphafold3/public_databases` · `--jax_compilation_cache_dir=<DATA_ROOT>/peptide_tag/af3_jax_cache`
- **Two-Stage Architecture (Eliminates A100 MSA Stalls & PDB Template Leakage):**
  1. **Stage A1 (CPU MSA Cache, `--run_data_pipeline=true --norun_inference`):** Run the AF3 data pipeline **ONCE per unique protein sequence** (`25` unique sequences across all 40 jobs, 4 concurrent workers on `work` CPU), saving each single-chain `*_data.json` to `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/<seq_sha12>/`.
  2. **Stage A2 (Template-Free JSON Assembly):** Assemble all `40` complex/monomer/dimer input JSONs (`dialect: "alphafold3"`, `version: 2`, `modelSeeds: [101, 202, 303]`) by splicing each chain's cached `unpairedMsa` and setting **`"pairedMsa": ""`** and **`"templates": []`**!
     - *Scientific rationale:* `4MLI`, `2WW8`, `9MXW`, `9MXX`, and `3KPT` exist in `mmcif_files`. Clearing `"templates": []` eliminates crystal template memorization so AF3 calibration mirrors true template-free *de novo* screening.
     - *Homodimer chain IDs:* For `apo 2×`, assign distinct chain IDs `["A", "B"]` with identical `sequence` and identical cached `unpairedMsa`, `"pairedMsa": ""`, `"templates": []`.
  3. **Stage A3 (Single-Batch GPU Inference on `work:0`):** Run ONE `--input_dir=<DATA_ROOT>/peptide_tag/r2_af3/assembled_jsons --norun_data_pipeline --run_inference --num_diffusion_samples=5` invocation on `work:0` (`3 seeds × 5 samples = 15` models/job; reuses compiled JAX kernels across buckets with ~100% A100 utilization).

### 1.2 Exact 40-Job High-Signal Control Subset (Verbatim from `controls_v2_verified.json`)

#### Axis 1 — `holo` Michaelis Geometry & Binding Confidence (`14` jobs; Chain `A` = Catcher, Chain `B` = Tag)
| # | Job ID | `control_id` | Chemistry | Triad (`A`=Catcher, `B`=Tag) | Ground-Truth Contrast |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | `af3_holo_spy003` | `ctl_spy003` | `Lys-Asp` | `A:K34 - B:D10 - A:E80` | `+ctl` gold std (`5.5e5 M^-1 s^-1`) |
| 2 | `af3_holo_spy001` | `ctl_spy001` | `Lys-Asp` | `A:K34 - B:D7 - A:E80` | `+ctl` baseline (`1.4–1.7e3 M^-1 s^-1`) |
| 3 | `af3_holo_spy001_e77d` | `ctl_spy001_e77d` | `Lys-Asp` | `A:K34 - B:D7 - A:D80` | `-ctl` 1-CH2 shuttle crash (`>100×` drop) |
| 4 | `af3_holo_lemon` | `ctl_lemon` | `Lys-Asp` | `A:K34 - B:D8 - A:E80` | `+ctl` acidophilic superfast (`>5.5e5`) |
| 5 | `af3_holo_lemon_dead` | `ctl_lemon_dead` | `Dead-Ala` | `A:K34 - B:A8 - A:E80` | Sanity null (`0%` binding, `0%` covalent) |
| 6 | `af3_holo_sdy_dC6` | `ctl_sdy_dang_short` | `Lys-Asp` | `A:K26 - B:D7 - A:E72` | `+ctl` independent CnaB (`75 M^-1 s^-1`, `73%`) |
| 7 | `af3_holo_sdy_long` | `ctl_sdy_dang_long` | `Lys-Asp` | `A:K26 - B:D7 - A:E72` | `-ctl` `TLIVGD` C-tail autoinhibition (`26%`) |
| 8 | `af3_holo_dog` | `ctl_dog` | `Lys-Asn` | `A:K12 - B:N17 - A:E73` | `+ctl` hairpin soluble (`760 M^-1 s^-1`) |
| 9 | `af3_holo_r2` | `ctl_r2` | `Lys-Asn` | `A:K9 - B:N17 - A:E70` | `-ctl` 10-mut slow match (`3 M^-1 s^-1`) |
| 10 | `af3_holo_snoop` | `ctl_snoop` | `Lys-Asn` | `B:K9 - A:N107 - A:E59` | `+ctl` linear `Lys-Asn` (slower than Dog) |
| 11 | `af3_holo_snoopjr_snoopc` | `ctl_snoopjr_snoopc` | `Lys-Asn` | `B:K9 - A:N107 - A:E59` | `+ctl` cognate `SnoopTagJr + SnoopCatcher` |
| 12 | `af3_holo_snoopjr_dogc_bad` | `ctl_snoopjr_dogc_nonreactive` | `Lys-Asn` | `B:K9 - A:K12 - A:E73` | Sanity wrong-partner (`0%`, Keeble 2022 p.490) |
| 13 | `af3_holo_dnipb1` | `ctl_dnipb1_split` | `Lys-Asn` | `A:K35 - B:N16 - A:E62` | `-ctl` `88 aa` split (`0%` even in TMAO) |
| 14 | `af3_holo_dnipb2` | `ctl_dnipb2_split` | `Lys-Asn` | `A:K53 - B:N20 - A:E89` | `-ctl` `128 aa` split (`~15%` TMAO only) |

#### Axis 2 — `apo` Monomer (`9` jobs) + `apo 2×` Homodimer Domain-Swap (`9` jobs) = `18` jobs
Run BOTH `af3_apo_<id>` (1 chain `A`) AND `af3_apo2x_<id>` (2 identical chains `A, B`) for these **9 Catchers**:
1. `ctl_dog` (`DogCatcher`, `107 aa`, soluble `1.8 mM`) vs. 2. `ctl_r2` (`R2Catcher_WT`, `104 aa`, precipitates `0.6 mM`)
3. `ctl_sdy_dang_short` (`SdyCatcher_DANG_short`, `99 aa`, `73%`) vs. 4. `ctl_sdy_dang_long` (`SdyCatcher_DANG_long`, `105 aa`, `TLIVGD` C-tail autoinhibition)
5. `ctl_spy003` (`SpyCatcher003`, `116 aa`, soluble monomer) · 6. `ctl_lemon` (`LemonCatcher`, `116 aa`, soluble monomer)
7. `ctl_3kptN` (`3kptN_catcher`, `92 aa`, `100%` insoluble in *E. coli*)
8. `ctl_dnipb1_split` (`dnIPB-1_catcher`, `88 aa`, `0%` split) · 9. `ctl_dnipb2_split` (`dnIPB-2_catcher`, `128 aa`, `~15%` TMAO)

#### Axis 3 — Intact Internal-Loop Insertion Clash (`8` jobs; Chain `A` = Cognate Catcher, Chain `B` = Host–Loop–Tag)
Use the **exact host scaffolds from `controls_v2_verified.json`** (preserving `GSGSGS` flanks in `HaloTag7SS` at `D139–E140` and `GGGGS` flanks in `sfGFP LoopA`):
- `HaloTag7SS_prefix` (`145 aa`): `EIGTGFPFDPHYVEVLGERMHYVDVGPRDGTPVLFLHGNPTSSYVWRNIIPHVAPTHRSIAPDLIGMGKSDKPDLGYFFDDHVRFMDAFIEALGLEEVVLVIHDWGSALGFHWAKRNPERVKGIAFMEFIRPIPTWDGSGSGS`
- `HaloTag7SS_suffix` (`162 aa`): `GSGSGSEWPEFARETFQAFRTTDVGRKLIIDQNVFIEGTLPMGVVRPLTEVEMDHYREPFLNPVDREPLWRFPNELPIAGEPANIVALVEEYMDWLHQSPVPKLLFWGTPGVLIPPAEAARLAKSLPNSKAVDIGPGLNLLQEDNPDLIGSEIARWLSTLEISG`
- `sfGFP_LoopA_prefix` (`27 aa`): `MRKGEELFTGVVPILVELDGDVGGGGS`
- `sfGFP_LoopA_suffix` (`221 aa`): `GGGGSNGHKFSVRGEGEGDATNGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFARYPDHMKQHDFFKSAMPEGYVQERTISFKDDGTYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNFNSHNVYITADKQKNGIKANFKIRHNVEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSVLSKDPNEKRDHMVLLEFVTAAGITHGMDELYK`

| # | Job ID | Chain `A` (Cognate Catcher) | Chain `B` (`Host + Tag`) | Experimental Ground Truth |
| :--- | :--- | :--- | :--- | :--- |
| 1 | `af3_loop_halo_spy003` | `SpyCatcher003` | `HaloTag7SS(SpyTag003)` (`323 aa`) | **FAIL** (`0%` soluble) |
| 2 | `af3_loop_halo_dog` | `DogCatcher` | `HaloTag7SS(DogTag)` (`330 aa`) | **PASS** (`98%` covalent) |
| 3 | `af3_loop_halo_snoop` | `SnoopCatcher` | `HaloTag7SS(SnoopTag)` (`319 aa`) | Linear `Lys-Asn` loop comparator |
| 4 | `af3_loop_halo_snoopjr` | `SnoopCatcher` | `HaloTag7SS(SnoopTagJr)` (`319 aa`) | Linear `Lys-Asn` `D737S` comparator |
| 5 | `af3_loop_gfp_spy003` | `SpyCatcher003` | `sfGFP_LoopA(SpyTag003)` (`264 aa`) | **FAIL/CRASH** (`87 M^-1 s^-1`, `6000×` drop) |
| 6 | `af3_loop_gfp_dog` | `DogCatcher` | `sfGFP_LoopA(DogTag)` (`271 aa`) | **PASS** (`1,000 M^-1 s^-1`) |
| 7 | `af3_loop_gfp_snoop` | `SnoopCatcher` | `sfGFP_LoopA(SnoopTag)` (`260 aa`) | Linear `Lys-Asn` loop comparator |
| 8 | `af3_loop_gfp_snoopjr` | `SnoopCatcher` | `sfGFP_LoopA(SnoopTagJr)` (`260 aa`) | Linear `Lys-Asn` `D737S` comparator |

*(Note: `SnoopTag` and `SnoopTagJr` MUST pair strictly with **`SnoopCatcher`**, never `DogCatcher`, per Keeble 2022 p.490!)*

### 1.3 Required AF3 Parser Metrics (`r2_af3_summary.tsv`)
For every model (`15` per job), parse `summary_confidences.json`, `confidences.json`, and `model.cif` to compute:
- `ptm`, `iptm`, `ranking_score`, `fraction_disordered`, `has_clash`, `mean_plddt`, `min_pae_inter`
- **Dunbrack `ipSAE` (10 Å cutoff):** For residue $i \in \text{Chain } A$, let $S_i = \{j \in \text{Chain } B \mid \text{PAE}_{ij} < 10.0\text{ Å}\}$, $n_i = |S_i|$, $d_0(n_i) = \max\big(1.0,\; 1.24\,(n_i - 15)^{1/3} - 1.8\big)$ (for $n_i \le 27$, $d_0 = 1.0$), and $\text{ipSAE}_{A\to B} = \max_i \frac{1}{n_i} \sum_{j \in S_i} \frac{1}{1 + (\text{PAE}_{ij}/d_0(n_i))^2}$; report `ipsae = max(ipSAE_{A->B}, ipSAE_{B->A})` (0.0 if empty). Also report `apo2x` domain-swap flag (`ipsae >= 0.30 or iptm >= 0.25` per global hard gate).
- **Axis 1 & 3 geometry:** `d_lys_asx_A` (`Lys.NZ–Asx.CG`), `d_glu_asx_A` (`min(Glu.OE1/2 – Asx.OD1/OD2/ND2)`), `burgi_dunitz_deg` ($\angle(\text{N}\zeta\text{–C}\gamma\text{–O}\delta 1)$), `n_cat_lt5A`, plus for Axis 3: `host_core_rmsd_A` (Cα RMSD of host excluding inserted loop vs crystal `5Y2Y`/`2B3P`) and `heavy_clashes_lt2p2A` (inter-chain heavy-atom pairs `< 2.2 Å` outside the Tag insert).

### 1.4 Neon-Specified Dry-Test Gate for Workstream A (MANDATORY BEFORE FULL 40-JOB LAUNCH)
Run **1-control end-to-end smoke test** on **`af3_holo_spy001`** (`SpyCatcher001` + `SpyTag001`, 1 seed `[101]`, `--num_diffusion_samples=5`) verifying ALL 6 assertions:
1. **JSON schema & anti-leakage:** Assembled `af3_holo_spy001_data.json` loads cleanly under AF3 v2 schema, `len(unpairedMsa) > 500` chars for Chain A, and `templates == []` for BOTH chains.
2. **Exit status & outputs:** AF3 exits `0`, producing `model.cif`, `summary_confidences.json`, and `confidences.json` with `pae` matrix shape `(129, 129)` (`116 + 13`).
3. **Non-trivial confidence:** Top model satisfies `iptm >= 0.70`, `ipsae >= 0.65`, `ptm >= 0.75` (all finite floats, non-zero).
4. **Physical triad placement:** Top model satisfies `d(A:K34.NZ – B:D7.CG) <= 5.5 Å` and `d(A:E80.OE1/2 – B:D7.OD1/OD2) <= 5.0 Å`.
5. **Negative-axis parser sanity:** Run parser unit check confirming `ipsae` returns `0.0` on a synthetic `PAE = 25.0 Å` matrix and `> 0.70` on `af3_holo_spy001`.
6. **Clean GPU release:** `nvidia-smi` returns to baseline VRAM after smoke test exits.

---

## 2. Workstream B (`cloud:0` & `cloud:1` RTX 4090s): Batch 2 Michaelis/Apo MD (B1) + Covalent Zwitterionic TI MD (B2)

### 2.1 Shared Simulation Engine Upgrade (`AMBER ff14SB + 4-Point OPC Water`)
- **Python Env on `cloud`:** `/data/miniforge3/envs/mtgase_md/bin/python` (verified: **`OpenMM 8.6.1`**, **`ParmEd 4.3.1`**, **`AmberTools` `antechamber`/`sqm`/`parmchk2`**, `pdbfixer`, `freesasa`, `Bio 1.88`).
- **Force Field XMLs:** `openmm.app.ForceField("amber14/protein.ff14SB.xml", "amber14/opc.xml")` (both verified present on `cloud`).
- **CRITICAL OpenMM 8.6 OPC Solvation Rule:** Do **NOT** call `PDBFixer.addSolvent()` (it adds 3-site water missing the `M` virtual site and crashes `opc.xml`). Use **`openmm.app.Modeller(fixer.topology, fixer.positions)`** -> **`modeller.addHydrogens(ff, pH=7.4, variants=variants)`** -> **`modeller.addSolvent(ff, model="tip4pew", padding=1.0*unit.nanometer, ionicStrength=0.15*unit.molar, positiveIon="Na+", negativeIon="Cl-")`** (`"tip4pew"` is the verified OpenMM 8.6 4-site geometry string required for `amber14/opc.xml`).
- **Equilibration Protocol (all B1 & B2 runs):** Steepest-descent/L-BFGS minimization (`2000` steps) -> `200 ps` NVT heating (`100 -> 300 K`) with `5.0 kcal/(mol·Å²)` heavy-atom backbone restraints -> `800 ps` NPT equilibration (`300 K`, `1.0 bar`, `MonteCarloBarostat`) with restraints stepped `5.0 -> 1.0 -> 0.0 kcal/(mol·Å²)` -> unrestrained NPT production.

---

### 2.2 Workstream B1 — Next-Wave Michaelis & Apo `50 ns` MD (`OPC`, Round 1C Reactive Protonation)

**Exact Chemistry-Specific Reactive Protonation States (`Modeller.addHydrogens(ff, pH=7.4, variants=...)`):**
- **`Lys–Asp` Michaelis (`MC_ASP`, 3-proton general-base manifold, net active-site charge `-1`):** Catalytic `Lys` -> **`LYN`** (`-NH2`, neutral), substrate `Asp` -> **`ASH`** (`-COOH`, neutral), catalytic `Glu` -> **`GLU`** (`-COO-`, `-1`; or **`ASP`** `-1` for `E77D`).
- **`Lys–Asn` Michaelis (`MC_ASN`, 5-proton neutral manifold, net active-site charge `0`):** Catalytic `Lys` -> **`LYN`** (`-NH2`, neutral), substrate `Asn` -> **`ASN`** (`-CONH2`, neutral), catalytic `Glu` -> **`GLH`** (`-COOH`, neutral).
- **`apo` Catchers:** Standard `pH 7.4` protonation (`variants=None`).
- **Integrator:** `LangevinMiddleIntegrator(300 K, 1/ps, 4.0 fs)` with `constraints=app.HBonds`, `hydrogenMass=4.0*unit.amu` (HMR), `50 ps` save interval (`1000` frames per `50 ns`).

#### Ranked Batch 2 MD Queue (`8` Core `50 ns` Runs + `2` Short `30 ns` OPC Parity Anchors)

| Rank | GPU | System ID | Len | State & Protonation (`variants`) | Exact Starting Structure Provenance (No Unverified Coords) | Scientific Contrast Tested |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **0a** | `cloud:0` | `4mli_holo_mc_opc` | `30 ns` | `holo` `MC_ASP`: `C:K31=LYN`, `D:D117=ASH`, `C:E77=GLU` | PDB **`4MLI`** (`C:22–104` + `D:111–122`, isopeptide stripped) | `OPC` reactive anchor matching `E77D` & `Spy003` (seeds B2 `4MLI` TI) |
| **0b** | `cloud:1` | `dog_holo_mc_opc` | `30 ns` | `holo` `MC_ASN`: `A:K742=LYN`, `B:N854=ASN`, `A:E803=GLH` | PDB **`2WW8`** (`A:734–837` + `B:838–860`) + 10 DogCatcher & 3 DogTag muts | `OPC` reactive anchor matching `Snoop` & `dnIPB-1` (seeds B2 `Dog` TI) |
| **1** | `cloud:0` | `spy001_e77d_holo_mc` | `50 ns` | `holo` `MC_ASP`: `C:K31=LYN`, `D:D117=ASH`, `C:D77=ASP` | PDB **`4MLI`** (`C:22–104` + `D:111–122`) + **`GLU-77-ASP`** on Chain C | **#1 Sharpest kinetic contrast:** exact 1-CH2 mutant of `4MLI` (`>100×` rate crash) |
| **2** | `cloud:0` | `spy003_holo_mc` | `50 ns` | `holo` `MC_ASP`: `A:K34=LYN`, `B:D10=ASH`, `A:E80=GLU` | Top `controls_v1` Boltz-2 (or AF3) `ctl_spy003` holo model (`d_KA < 4.5 Å`) | Upper kinetic ceiling (`5.5e5 M^-1 s^-1`) |
| **3** | `cloud:0` | `lemon_holo_mc` | `50 ns` | `holo` `MC_ASP`: `A:K34=LYN`, `B:D8=ASH`, `A:E80=GLU` | Top `controls_v1` Boltz-2 (or AF3) `ctl_lemon` holo model (`R32V` seal) | Acidophilic superfast water exclusion (`R32V–V114/V116`) |
| **4** | `cloud:1` | `snoop_holo_mc` | `50 ns` | `holo` `MC_ASN`: `B:K742=LYN`, `A:N854=ASN`, `A:E803=GLH` | PDB **`2WW8`** split `A:749–860` (`GLY-842-THR`) + `B:734–745` (WT, isopeptide stripped) | Linear `Lys-Asn` comparator (slower than `Dog`, TMAO-boosted) |
| **5** | `cloud:1` | `dnipb1_holo_mc` | `50 ns` | `holo` `MC_ASN`: `A:K35=LYN`, `B:N104=ASN`, `A:E62=GLH` | PDB **`9MXW`** split `A:1–88` + `B:89–111` (isopeptide stripped) | `88 aa` split `0%` covalent negative (tests Tag splaying + wet pocket) |
| **6** | `cloud:1` | `3kptN_apo` | `50 ns` | `apo` pH 7.4 standard | PDB **`3KPT`** `A:164–255` (`MSE -> MET` via `PDBFixer`) | `100%` insoluble in *E. coli* despite `200 ns` *holo* stability |
| **7** | `cloud:0` | `sdy_dC6_apo` | `50 ns` | `apo` pH 7.4 standard | Top `controls_v2` Boltz-2 (or AF3) `ctl_sdy_dang_short` `apo` (`99 aa`) | Matched soluble/fast positive (`73%` yield, `75 M^-1 s^-1`) |
| **8** | `cloud:0` | `sdy_long_apo` | `50 ns` | `apo` pH 7.4 standard | Top `controls_v2` Boltz-2 (or AF3) `ctl_sdy_dang_long` `apo` (`105 aa`) | Matched C-tail autoinhibition (`26%` yield): tests `TLIVGD` groove plugging |

**Required B1 Observables (computed per frame into `<sys>_metrics.tsv`):**
- `d_lys_asx_A` (`Lys.NZ–Asx.CG`), `burgi_dunitz_deg` ($\angle(\text{N}\zeta\text{–C}\gamma\text{–O}\delta 1)$), `d_glu_lys_A` (`min(Glu.OE/Asp.OD – Lys.NZ)`), `d_glu_leave_A` (`min(Glu.OE/Asp.OD – Asx.OD2/ND2)`), `n_hb_od1` (protein H-bonds to `Asx.OD1`, `d <= 3.2 Å`, angle `>= 135°`), `waters_4A_lys` (`OPC` `O` within `4.0 Å` of `Lys.NZ`), `waters_4p5A_triad`, `nac_strict` (`d_KA <= 3.6 Å` & `95 <= BD <= 120°` & `d_glu_leave <= 3.3 Å` & `waters_4A_lys == 0`), plus for `apo`: `core_rmsd_A`, `dssp_beta_frac`, `rg_A`, `sasa_hyd_A2` (`freesasa`), and for `sdy_long_apo`: `min_dist(TLIVGD, K26.NZ)`.

---

### 2.3 Workstream B2 — Covalent Zwitterionic Tetrahedral Intermediate MD (`20 ns × 2` Replicates per Control)

#### A. Exact Chemical & Stoichiometric Specification (Zero Proton-Count Bugs!)
Every `TI` simulation represents the **zwitterionic `sp3` tetrahedral intermediate** with an intact covalent `Lys.Nζ—Asx.Cγ` bond (`net TI di-residue charge = 0.0000e`), preserving BOTH the `-0.85e` oxyanion `Oδ1` (testing the oxyanion hole) AND the `+0.80e` `NζH2+` ammonium / leaving-group dipole (testing the concerted `Glu` shuttle):

| TI Variant | Covalent Di-Residue Chemical Formula (Net `0`) | Paired Catalytic Acid | Active-Site Proton Count & Net Charge | Target Systems |
| :--- | :--- | :--- | :--- | :--- |
| **`TI_ASN`** | `Lys–CεH2–NζH2(+) — Cγ(Oδ1(-))(Nδ2H2)–CβH2–Asn` | **Neutral `GLH` (`Glu–COOH`)** *(mandatory per Round 1C Fix 4)* | **`5` protons, net `0`** *(exact match to `MC_ASN`: `LYN+ASN+GLH`)* | `Dog`, `R2`, `Snoop`, `dnIPB-1` |
| **`TI_ASP_3H`** *(Primary pH 7.4)* | `Lys–CεH2–NζH2(+) — Cγ(Oδ1(-))(Oδ2H)–CβH2–Asp` | **Anionic `GLU` (`Glu–COO-`)** / `ASP` for `E77D` *(Round 1C Fix 4)* | **`3` protons, net `-1`** *(exact match to `MC_ASP`: `LYN+ASH+GLU`)* | `4MLI` (`Spy001`), `E77D`, `Spy003`, `Lemon` |
| **`TI_ASP_4H`** *(Acidophilic X-check)* | `Lys–CεH2–NζH2(+) — Cγ(Oδ1(-))(Oδ2H)–CβH2–Asp` | **Neutral `GLH` (`Glu–COOH`)** | **`4` protons, net `0`** *(acidophilic / low-pH concerted manifold)* | `Lemon` (and `4MLI` cross-check) |

> **Why `TI_ASP_3H` (`+ GLU-`) is Primary and `TI_ASP_4H` (`+ GLH`) is Acidophilic Cross-Check:** `TI_ASP` (`Lys-NζH2+ — Cγ(Oδ1-)(OH)`) carries `3` exchangeable protons (`net 0`). Pairing it with `GLU-` (`0` protons, `-1`) conserves the exact `3`-proton / `-1` stoichiometry of `MC_ASP` (`LYN + ASH + GLU`, Round 1C `Deterministic_fix_4`) so Workstream C Segment 1 (`TI -> MC`) relaxes cleanly back to `MC_ASP`. Pairing `TI_ASP` with neutral `GLH` (`1` proton, `0`) yields the `4`-proton / `0` manifold (`LYN + ASH + GLH`), which is physically relevant to acidophilic `LemonCatcher` (pH 2.5) and is run as an explicit comparison track.

#### B. Exact Parameterization Route (Cleanest Native OpenMM 8.6 + Amber14 Surgical Patch — Zero `tleap` Fragility)
**Key Structural Insight:** Standard Amber14 templates **`LYN + ASN`** (for `TI_ASN`) and **`LYN + ASH`** (for `TI_ASP`) contain the **EXACT SAME ATOM LIST** as the covalent zwitterionic tetrahedral intermediates — zero atoms added, zero atoms removed! Therefore, build the solvated system natively with `amber14/protein.ff14SB.xml` + `amber14/opc.xml`, then apply a deterministic, unit-tested **OpenMM `System` Force/Exception Patch** backed by one-time **AM1-BCC (`antechamber`) partial charges**:

1. **Stage B2-0 — One-Time Capped-Model Charge Derivation (run once on `work`/`cloud` -> save `ti_asn_params.json` & `ti_asp_params.json`):**
   - Build two capped cross-linked neutral model compounds:
     - `model_ti_asn.pdb`: `ACE–Lys(TI)–NME` bonded (`Nζ–Cγ = 1.52 Å`) to `ACE–Asn(TI)–NME` (net charge `0`, closed shell).
     - `model_ti_asp.pdb`: `ACE–Lys(TI)–NME` bonded (`Nζ–Cγ = 1.52 Å`) to `ACE–Asp(TI)–NME` (net charge `0`, closed shell).
   - Optimize each model in **`xtb 6.5.1`** (`/opt/soft/schrodinger2024/run xtb model.xyz --gfn 2 --alpb water --chrg 0 --uhf 0 --opt normal`) with `d(NZ–CG) = 1.52 Å` restrained (`$constrain force constant=0.5; distance: NZ,CG,1.52`).
   - Run **`antechamber -i model_opt.pdb -fi pdb -o model_bcc.mol2 -fo mol2 -c bcc -nc 0 -at gaff2`** (using verified `/data/miniforge3/envs/mtgase_md/bin/antechamber` + `sqm`) to obtain AM1-BCC charges on the **reactive side-chain block**:
     - `Lys` modified block: `{CE, HE2, HE3, NZ, HZ2, HZ3}` (keep `ff14SB` charges on backbone + `CB..CD` untouched).
     - `Asx` modified block: `{CB, HB2, HB3, CG, OD1, ND2, HD21, HD22}` (`TI_ASN`) or `{CB, HB2, HB3, CG, OD1, OD2, HD2}` (`TI_ASP`) (keep `ff14SB` charges on backbone `N, H, CA, HA, C, O` untouched).
   - **Exact Charge Conservation Lock:** Let $Q_{\text{ref}}$ be the exact sum of original `ff14SB` charges on the two modified blocks (`Q_ref = sum(q_ff14SB[block])`). Shift the `antechamber` charges on `Lys.CE` and `Asx.CB` equally by $\delta = (Q_{\text{ref}} - \sum q_{\text{BCC}}[\text{block}]) / 2$ (assert $|\delta| < 0.05e$) so `sum(q_TI[block]) == Q_ref` to `1e-6 e`. Also verify physical polarity: `q(OD1) ∈ [-0.95, -0.70]`, `q(CG) ∈ [+0.55, +0.95]`, `q(NZ) ∈ [-0.20, +0.35]` with `q(HZ2/3) ∈ [+0.25, +0.45]` (net ammonium group `NZ+HZ2+HZ3 >= +0.45e`).

2. **Stage B2-1 — Chirality (`R/S`) & `OD1` Oxyanion-Hole Pre-Conditioning (BEFORE `createSystem`):**
   - **Verify `OD1` vs `OD2` identity in `ASH` (`TI_ASP`):** Compute `d_od1_glu = min_dist(OD1, Glu.OE1/2)` and `d_od2_glu = min_dist(OD2, Glu.OE1/2)` and count backbone/protein H-bond donors `< 3.5 Å` of `OD1` vs `OD2`. `OD1` MUST be the retained oxyanion oxygen (in `4MLI`, crystal `OD1` already sits in the oxyanion hole while `PDBFixer`-rebuilt `OD2–HD2` faces `Glu77`!). If a predicted Boltz-2/AF3 structure has `OD1` facing `Glu` and `OD2` in the oxyanion hole, swap `OD1`/`OD2` coordinates (and place `HD2` on the `Glu`-facing `OD2`) BEFORE building `TI_ASP`, logging `od1_swapped: true/false`.
   - **Enforce physical attack-face stereochemistry (`R/S`):** From the starting Michaelis pose, compute the signed improper dihedral $\omega_0 = \text{dihedral}(\text{CB}, \text{OD1}, X_{\delta 2}, \text{NZ})$ (where $X_{\delta 2} = \text{ND2}$ or $\text{OD2}$). Record `chiral_sign = +1 if omega_0 >= 0 else -1` (target tetrahedral improper angle $\omega_{\text{target}} = \text{chiral\_sign} \times 35.26^\circ$).
   - **Gentle Pre-Minimization Pyramidalization (prevents `OD1` flip during minimization):** Displace `Asx.CG` by `0.25 Å` toward `Lys.NZ` and shift `OD1` and `Xδ2` by `0.20 Å` away from `Lys.NZ` along the `CG -> NZ` axis (keeping `OD1` facing its oxyanion-hole donor!), and move `Lys.NZ` along the `NZ -> CG` vector to `d(NZ–CG) = 1.65 Å` before energy minimization.

3. **Stage B2-2 — OpenMM `System` Force & Exception Surgery (on `ff.createSystem(modeller.topology, ...)`):**
   - **`HarmonicBondForce` (units: `nm`, `kJ/(mol·nm²)`):**
     - Add `NZ–CG`: `r0 = 0.1520 nm`, `k = 267776 kJ/(mol·nm²)` (`320 kcal/(mol·Å²)`).
     - Update `CG–OD1`: `r0 = 0.1300 nm`, `k = 376560 kJ/(mol·nm²)` (`450 kcal/(mol·Å²)`).
     - Update `CG–ND2` (`TI_ASN`): `r0 = 0.1460 nm`, `k = 284512 kJ/(mol·nm²)` (`340 kcal/(mol·Å²)`).
     - Update `CG–OD2` (`TI_ASP`): `r0 = 0.1430 nm`, `k = 267776 kJ/(mol·nm²)` (`320 kcal/(mol·Å²)`).
     - Update `CG–CB`: `r0 = 0.1530 nm`, `k = 259408 kJ/(mol·nm²)` (`310 kcal/(mol·Å²)`).
     - Update `NZ–CE`: `r0 = 0.1490 nm`, `k = 282002 kJ/(mol·nm²)` (`337 kcal/(mol·Å²)`).
   - **`HarmonicAngleForce` (units: `rad`, `kJ/(mol·rad²)`):**
     - Remove all existing angles centered on `Asx.CG` or `Lys.NZ` (zero out `k=0` or rebuild force), then add all 6 `sp3` angles at `CG` (`k = 585.8 kJ/(mol·rad²)` [`70 kcal/(mol·rad²)`]: `CB–CG–OD1 = 110.5°`, `CB–CG–Xδ2 = 108.5°`, `CB–CG–NZ = 108.5°`, `OD1–CG–Xδ2 = 112.0°`, `OD1–CG–NZ = 109.5°`, `Xδ2–CG–NZ = 107.5°`) and all 6 `sp3` angles at `NZ` (`CE–NZ–CG = 113.5°`, `CG–NZ–HZ2/3 = 109.5°`, `CE–NZ–HZ2/3 = 109.5°`, `HZ2–NZ–HZ3 = 107.5°`; `k = 418.4 kJ/(mol·rad²)` [`50 kcal/(mol·rad²)`]).
     - Also soften `ND2` angles in `TI_ASN` from `120°` (`sp2` amide) to tetrahedral pyramidal `109.5°` (`CG–ND2–HD21/22 = 109.5°`, `HD21–ND2–HD22 = 107.0°`, `k = 334.7 kJ/(mol·rad²)`).
   - **`PeriodicTorsionForce` & Chiral-Lock `CustomTorsionForce`:**
     - **CRITICAL:** Zero out (`k = 0`) EVERY existing `PeriodicTorsionForce` entry containing `(CG, OD1)` or `(CG, ND2)` improper/amide-planarity terms (`CB–ND2–CG–OD1`, `CB–OD2–CG–OD1`, `CG–HD21–ND2–HD22`, `Oδ1–Cγ–Nδ2–HD21/22`) — leaving sp2 amide planarity active would flatten the TI and fight the tetrahedral angles!
     - Add standard GAFF2 `sp3` 3-fold proper torsions (`n = 3`, `phase = 0`, `k = 0.65 kJ/mol`) across `CE–NZ–CG–{CB,OD1,Xδ2}` and `HZ2/3–NZ–CG–{CB,OD1,Xδ2}`.
     - Add a single chiral-retention `CustomTorsionForce("0.5*k_chiral*(theta - theta0)^2")` on `(CB, OD1, Xδ2, NZ)` with `k_chiral = 83.68 kJ/(mol·rad²)` (`20 kcal/(mol·rad²)`) and `theta0 = chiral_sign * 0.6154 rad` (`±35.26°`) so `CG` stays strictly in the physical attack-face stereoisomer.
   - **`NonbondedForce` (Charges, `sp3` LJ, and BFS `1-2`/`1-3`/`1-4` Exceptions):**
     - Set modified partial charges from `ti_asn_params.json` / `ti_asp_params.json` and update `sp3` LJ (`GAFF2`: `CG` -> `σ=0.33997 nm, ε=0.45773 kJ/mol`; `OD1` oxyanion -> `σ=0.29599 nm, ε=0.87864 kJ/mol`; `NZ` -> `σ=0.32500 nm, ε=0.71128 kJ/mol`).
     - Compute shortest-path distances on the **patched bond graph** (existing `topology.bonds()` + `(Lys.NZ, Asx.CG)`) for all cross-residue atom pairs `(u ∈ Lys, v ∈ Asx)`:
       - Distance `1` (`1-2`, `1` pair) & Distance `2` (`1-3`, `6` pairs): `nb.addException(u, v, 0.0, 0.1, 0.0, replace=True)`.
       - Distance `3` (`1-4`, `17` pairs for `TI_ASN`, `16` pairs for `TI_ASP`): `nb.addException(u, v, (q_u*q_v)/1.2, 0.5*(sig_u+sig_v), 0.5*sqrt(eps_u*eps_v), replace=True)`.
   - **Integrator for TI MD:** Use **`dt = 2.0 fs`** (`HBonds` constraints, **no HMR** at the covalent TI junction for rock-solid numerical stability; `20 ns` takes `~35–45 min` per replicate on RTX 4090).

#### C. Production TI MD Panel (`20 ns × 2` Replicates = `40 ns` per Control, 8 Controls = `320 ns` Total)
- **`cloud:0` (`Lys-Asp` `TI_ASP_3H` + `Lemon` `4H` cross-check):**
  1. `ti_4mli` (`Spy001`, `TI_ASP_3H`) — **PRIORITY 1** (immediately unlocks Workstream C!)
  2. `ti_spy001_e77d` (`Spy001_E77D`, `TI_ASP_3H`) — **PRIORITY 2** (immediately unlocks Workstream C `E77D` contrast!)
  3. `ti_spy003` (`Spy003`, `TI_ASP_3H`)
  4. `ti_lemon_3h` (`Lemon`, `TI_ASP_3H`) + `ti_lemon_4h` (`Lemon`, `TI_ASP_4H` neutral `GLH` cross-check)
- **`cloud:1` (`Lys-Asn` `TI_ASN` + neutral `GLH`):**
  1. `ti_dog` (`Dog`, `TI_ASN`) — **PRIORITY 1** (immediately unlocks Workstream C!)
  2. `ti_r2` (`R2_WT`, `TI_ASN`, `3 M^-1 s^-1` 10-mut slow match to `Dog`)
  3. `ti_snoop` (`Snoop`, `TI_ASN`)
  4. `ti_dnipb1` (`dnIPB-1`, `TI_ASN`, `0%` split negative)

**Required B2 Observables (computed per frame into `<sys>_ti_metrics.tsv`):**
- `d_nz_cg_A`, `d_cg_od1_A`, `d_cg_xleave_A`, `chiral_omega_deg` (`dihedral(CB,OD1,Xδ2,NZ)`)
- **`n_hb_od1_prot`** (non-water protein H-bonds to `Oδ1` `<= 3.2 Å`, `>= 135°`, split `backbone_NH` vs `sidechain`)
- **`p_shuttle`** (concerted `Glu` shuttle fraction: `min(Glu.OE – Lys.HZ2/3) <= 2.3 Å` AND `min(Glu.OE – Xδ2) <= 3.2 Å` simultaneously)
- **`waters_4A_nz`** (`OPC` `O <= 4.0 Å` of `Lys.NZ`), `waters_4A_od1`, `leave_clearance_A` (min non-triad heavy-atom distance to `Xδ2`)
- **`scaffold_strain_rmsd_A`** (heavy-atom RMSD of `i-2..i+2` catalytic strands in `TI` vs `MC` reference).

#### D. EXACT Neon-Specified Dry-Test Gate & Pass Assertions for B2 (MANDATORY BEFORE PRODUCTION TI MD!)
`Coder` MUST run a `100 ps` NPT dry-test on **BOTH** real crystal systems — **`ti_4mli` (`4MLI`, `TI_ASP_3H`)** AND **`ti_dog` (`2WW8->Dog`, `TI_ASN`)** — and return the raw measured numbers passing **ALL 9 HARD ASSERTIONS** before launching any `20 ns` production run:

| # | Invariant / Check | Pass Assertion (BOTH `ti_4mli` AND `ti_dog`) |
| :--- | :--- | :--- |
| **1** | **Net system charge** | `abs(sum(q_i for all atoms) - round(sum(q_i))) < 1e-4` AND `round(sum(q_i)) == 0` (exact neutral box after Na+/Cl-) |
| **2** | **Cross-link `NonbondedForce` exceptions** | Exact exception delta: `+23` (`1 + 6 + 16`) for `ti_4mli` (`TI_ASP`); `+24` (`1 + 6 + 17`) for `ti_dog` (`TI_ASN`) |
| **3** | **Minimized potential energy** | Finite negative `E_min < 0 kJ/mol`, zero `NaN`/`Inf`, zero atom overlap warnings |
| **4** | **Covalent bond length (`100 ps` mean ± SD)** | `d(Lys.NZ – Asx.CG) ∈ [1.48, 1.56] Å` (`SD <= 0.05 Å`); `d(CG – OD1) ∈ [1.26, 1.35] Å` |
| **5** | **Tetrahedral geometry (`100 ps` mean)** | All 6 `sp3` angles around `Asx.CG` (`CB/OD1/Xδ2/NZ`) within **`[104.0°, 115.0°]`** |
| **6** | **Chirality / attack-face retention** | `sign(omega_100ps) == chiral_sign` across **`100%`** of frames, with `|omega_mean| ∈ [25°, 45°]` (zero inversion!) |
| **7** | **Oxyanion-hole `OD1` placement & H-bond retention** | `OD1` points into protein oxyanion hole (not swapped onto `Glu`), retaining **`mean n_hb_od1_prot >= 0.8`** (`>= 1` H-bond in `>= 80%` of `100 ps` frames) |
| **8** | **`100 ps` NPT thermodynamic stability** | Zero `NaN`/`Inf`; `mean_tail_T ∈ [290, 310] K`; box density `∈ [0.95, 1.08] g/cm³`; backbone core `RMSD < 2.0 Å` |
| **9** | **No sp2 planar residual fight** | `PeriodicTorsionForce` energy on `Asx.CG` improper `== 0.0` (verified programmatically before MD starts) |

---

## 3. Workstream C (`work` CPU): `xtb 6.5.1` (`75–95`-Atom `< 3.5 Å` First-Shell QM) 2-Segment TI-Seeded Scan Protocol

### 3.1 Binary, Solvent Model & Anti-Collapse Rule
- **Executable:** `/opt/soft/schrodinger2024/run xtb` (verified `xtb 6.5.1` on `work`)
- **QM Level & Continuum:** **`--gfn 2 --alpb ether --uhf 0`** (`ε = 4.24`, canonical buried protein interior dielectric matching Round 1C coupled-PB `ε_in = 4`).
- **STRICT BAN ON `--pcem` IN STANDALONE `xtb` (Round 1C `Deterministic_fix_5`):** Do **NOT** pass external bare MM point charges (`--pcem`) to `xtb` — standalone `xtb --pcem` applies zero Pauli/LJ repulsion and suffers severe electron/geometry collapse `< 3.0 Å`. Instead, include ALL `< 3.5 Å` first-shell contacting side chains, oxyanion-hole amides, and cavity waters explicitly inside the QM region!

### 3.2 Deterministic Cluster-Carving & Link-H Rules (`75–95` Atoms, Hard Bounds `[65, 115]`)
From an equilibrated B2 TI MD snapshot (`dcd` frame):
1. **Define Moving Triad Center Set `S_triad`:** `{Lys.CE, Lys.NZ, Asx.CG, Asx.OD1, Asx.OD2/ND2, Glu.CD, Glu.OE1, Glu.OE2}` (for `E77D`: `Asp77.CG, OD1, OD2`).
2. **Core Triad Inclusion (always included):**
   - `Lys`: `CB` through `NZ, HZ2, HZ3` (cut `CA–CB`, cap `CB` with `H_link`, **freeze `CB` + `H_link`**).
   - `Asx`: `CB` through `CG, OD1, OD2/ND2, H...` (cut `CA–CB`, cap `CB` with `H_link`, **freeze `CB` + `H_link`**; if `Asx` backbone `NH` is an oxyanion donor, include `C(i-1)-O-N-H-CA`).
   - `Glu` (or `Asp77`): `CB` through `CD, OE1, OE2[, HE2]` (or `CB` through `CG, OD1, OD2` for `E77D`; cut `CA–CB`, cap `CB` with `H_link`, **freeze `CB` + `H_link`**).
3. **First-Shell Environment Inclusion (`<= 3.5 Å` heavy-atom cutoff from ANY atom in `S_triad`):**
   - **Side-chain contact:** Include residue side chain from `CB` onward (cut `CA–CB`, cap `CB` with `H_link`, **freeze `CB` + `H_link`**).
   - **Backbone `N` or `O` contact (e.g., oxyanion-hole amide `NH`):** Include minimal peptide unit `CA(i-1)–C(=O)–N(H)–CA(i)` (replace each `CA`'s remaining severed heavy bonds with `H_link` to form `CH3` caps; **freeze both `CA` atoms + their `H_link` atoms**).
   - **Non-triad charged side chains (`Arg/Lys/Asp/Glu`):** Exclude unless a polar heavy atom is `<= 3.2 Å` from a polar triad atom; if included, add its exact integer formal charge to `Q_total` (never silently drop or neutralize!).
   - **Explicit cavity waters (`OPC` `HOH`):** Include EVERY water whose oxygen `O` is `<= 3.5 Å` from ANY atom in `S_triad` (include `O, H1, H2` ONLY — **strip the `M` virtual site!** — unfrozen, charge `0`).
4. **Link-Hydrogen Placement Formula:** For every severed covalent bond `A_kept — B_discarded`, place `H_link` at:
   $$\mathbf{r}_{\text{H\_link}} = \mathbf{r}_{A} + 1.09\text{ Å} \cdot \frac{\mathbf{r}_{B} - \mathbf{r}_{A}}{\|\mathbf{r}_{B} - \mathbf{r}_{A}\|}$$
5. **Charge, Multiplicity & Automated Even-Electron Gate:**
   - Multiplicity: always closed-shell singlet (`--uhf 0`).
   - Total cluster charge `Q_total`:
     - **`Lys–Asp` (`TI_ASP_3H + GLU-`/`ASP-`):** `Q_total = -1 + sum(q_charged_env)` *(for `TI_ASP_4H + GLH`: `Q_total = 0 + sum(q_charged_env)`)*
     - **`Lys–Asn` (`TI_ASN + GLH`):** `Q_total = 0 + sum(q_charged_env)`
   - **Pre-launch assertion:** Assert `(sum(atomic_number_i) - Q_total) % 2 == 0` AND `65 <= n_atoms <= 115` AND `0` virtual sites (`M`) present.

### 3.3 Exact 2-Segment TI-Seeded `xtb` Scan Coordinates (`$constrain` + `$scan`)
All scans use `$fix` on every boundary anchor (`CB`/`CA` + `H_link` atoms) and `$constrain\n  force constant=0.5` (`Eh/Bohr²`), run with `-P 4` threads per job (`~4–8` snapshots in parallel across `work` CPUs):

1. **Step C0 — Converged `TI_opt` Seed:**
   - First optimize with `distance: <NZ>,<CG>,1.52` restrained (`--opt normal`), then run a short unrestrained `TI` optimization (`--opt normal`, keeping boundary `$fix` anchors). If unrestrained `TI` relaxes directly to `MC` or `Product`, use the `1.52 Å`-restrained `TI_opt` geometry as the bifurcation seed for Segments 1 & 2 and record its energy `E_TI`.
2. **Segment 1 — Nucleophilic Cleavage (`TI -> MC`, backward scan):**
   - Seeded from `TI_opt`. Single-coordinate `$scan` elongating the forming isopeptide bond:
     ```text
     $constrain
       force constant=0.5
       distance: <NZ>,<CG>,1.52
     $scan
       1: 1.52, 3.40, 18
     $end
     ```
   - Extracts `E_MC = min(E[d >= 2.80 Å])`, `E_TS1 = max(E[1.60 <= d <= 2.60 Å])`, and $\Delta E^\ddagger_{\text{TS1}} = (E_{\text{TS1}} - E_{\text{MC}}) \times 627.5095\text{ kcal/mol}$.
3. **Segment 2 — Leaving-Group Departure + `Glu` Proton Shuttle (`TI -> Product`, forward scan):**
   - Seeded from the SAME `TI_opt` geometry:
   - **For `Lys–Asp` (`TI_ASP_3H + Glu-COO-`, `Q = -1`):** Two clean sequential sub-scans (eliminating `OH⁻` high-energy departure artifacts):
     - **Sub-scan 2a (General-base proton transfer `Lys.HNz -> Glu.OE_near`):** Identify the `Lys` `HZ2/HZ3` and `Glu.OE1/OE2` (or `Asp77.OD1/OD2`) pair with shortest `d_0 = d(OE, HNz)`. Scan `distance: <OE_near>,<HNz_near>` from `d_0` down to **`1.02 Å`** in **`8` steps** -> produces neutral `TI_neut + Glu-COOH` (`E_2a`).
     - **Sub-scan 2b (Concerted `H2O` departure + proton delivery `Glu.HOE -> Asp.OD2`):** Seeded from the final frame of `2a`, run a `14`-step **`mode=concerted`** 2-coordinate scan:
       - Coord 1: `distance: <CG>,<OD2>` from `d_init` (`~1.43 Å`) to **`3.05 Å`** (`14` steps)
       - Coord 2: `distance: <OD2>,<HNz_transferred>` from `d_init` to **`0.99 Å`** (`14` steps)
   - **For `Lys–Asn` (`TI_ASN + Glu-COOH`, `Q = 0`):** Single **`16`-step `mode=concerted`** 2-coordinate scan (seeded directly from `TI_opt`, since `Glu-COOH` already holds `HE2`):
     - Coord 1: `distance: <CG>,<ND2>` from `d_init` (`~1.46 Å`) to **`3.10 Å`** (`16` steps)
     - Coord 2: `distance: <ND2>,<Glu_HE2>` from `d_init` to **`1.04 Å`** (`16` steps)
   - Extracts `E_TS2 = max(E_seg2)`, `E_Prod = min(E_seg2[last 3 steps])`, $\Delta E^\ddagger_{\text{TS2}} = (E_{\text{TS2}} - E_{\text{MC}}) \times 627.5095\text{ kcal/mol}$, and **effective chemical barrier** $\Delta E^\ddagger_{\text{eff}} = \max(\Delta E^\ddagger_{\text{TS1}}, \Delta E^\ddagger_{\text{TS2}})$.
4. **Production Batch & Aggregation:**
   - Extract **`6` evenly spaced snapshots** (`t = 5, 8, 11, 14, 17, 20 ns`) from each control's `20 ns` B2 TI MD (Phase 1 priority: **`4MLI` vs `E77D` vs `Dog`**, then **`Spy003`, `Lemon`, `R2`, `Snoop`, `dnIPB-1`**).
   - Aggregate per control using **25th-percentile $\Delta E^\ddagger_{\text{eff}}$** AND **trimmed Boltzmann-weighted barrier** ($-RT \ln \frac{1}{N_{\text{trim}}}\sum e^{-\Delta E^\ddagger_i / RT}$ dropping min/max outlier) — NEVER raw arithmetic mean!

### 3.4 EXACT Neon-Specified Dry-Test Gate for Workstream C (1 Snapshot of `4MLI` BEFORE Batching!)
`Coder` MUST execute the full C0 + Segment 1 + Segment 2a/2b pipeline on **1 equilibrated `ti_4mli` snapshot** and pass **ALL 7 HARD ASSERTIONS** before launching batch runs on `4MLI` vs `Dog` vs `E77D`:

| # | Invariant / Check | Pass Assertion (`4MLI` 1-Snapshot Dry-Test) |
| :--- | :--- | :--- |
| **1** | **Cluster composition & charge parity** | `65 <= n_atoms <= 115`; `0` virtual sites (`M`); `Q_total == -1` (plus any `<3.2 Å` charged env); `(sum(Z) - Q) % 2 == 0` |
| **2** | **Boundary anchor immobility** | Max displacement of ALL frozen anchor (`CB`/`CA` + `H_link`) atoms across all scan steps **`<= 0.02 Å`** |
| **3** | **SCF & opt convergence** | `xtb` exits `0` on C0, Seg 1 (`18` pts), Seg 2a (`8` pts), and Seg 2b (`14` pts) with `0` SCF failures / `NaN` energies |
| **4** | **Segment 1 endpoint (`MC`) physics** | Final Seg 1 frame has `d(NZ–CG) >= 3.25 Å`, intact `Asp-COOH` (`d(CG–OD1) <= 1.28 Å`, `d(CG–OD2) <= 1.40 Å`), and intact neutral `Lys-NH2` (`2` N–H bonds `<= 1.08 Å`, `0` spurious C–C/C–H bond breaks) |
| **5** | **Segment 2 endpoint (`Product`) physics** | Final Seg 2b frame has covalent isopeptide bond **`d(NZ–CG) <= 1.40 Å`**, departed neutral **`H2O`** (`d(CG–OD2) >= 2.80 Å`, `2` O–H bonds `<= 1.08 Å`), and regenerated `Glu-COO-` |
| **6** | **Thermodynamic sanity (no artificial explosion)** | `5.0 <= dE_dag_eff <= 45.0 kcal/mol`, no single-step energy discontinuity `> 15.0 kcal/mol`, and exothermic/near-thermoneutral `dE_rxn = E_Prod - E_MC <= +5.0 kcal/mol` |
| **7** | **Wall-clock budget** | Full 1-snapshot 2-segment scan completes in **`<= 15 min`** on `4` CPU cores of `work` |

---

## 4. Handoff & Write-Through Deliverables Expected from `Coder`
1. **Workstream A (`scripts/controls_v2/run_af3_r2.py`):** Dry-test JSON/summary -> full 40-job `r2_af3_summary.tsv` under `<DATA_ROOT>/peptide_tag/r2_af3/`.
2. **Workstream B (`scripts/controls_v2/build_ti_params.py`, `openmm_r2_md.py`, `openmm_ti_md.py`):** Saved `ti_asn_params.json` / `ti_asp_params.json` -> dry-test JSONs for `ti_4mli` & `ti_dog` -> production B2 (`320 ns`) + B1 (`460 ns`) summaries under `<DATA_ROOT>/peptide_tag/r2_md/`.
3. **Workstream C (`scripts/controls_v2/run_xtb_ti_scan.py`):** Dry-test JSON + XYZ trajectory for 1 `4MLI` snapshot -> batch `r2_xtb_summary.tsv` (`4MLI` vs `E77D` vs `Dog` first, then full panel) under `<DATA_ROOT>/peptide_tag/r2_xtb/`.
