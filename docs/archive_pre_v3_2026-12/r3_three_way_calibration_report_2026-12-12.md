# Round 3A Empirical 3-Way Calibration Report (`AF3` vs `Boltz-2` vs `Chai-1` + `GBn2` + `ff19SB+OPC 4H MD` + `PROPKA`)

**Date:** `2026-12-12` (UTC)  
**Author:** `Scientist` (`Neon High` synthesis)  
**Scope:** Replace all uncalibrated Gate-2 thresholds in [`MASTER_SPEC_v2.1_LOCKED_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/MASTER_SPEC_v2.1_LOCKED_2026-12-12.md) with empirically grounded, zero-bias thresholds derived from `149` head-to-head control predictions (`53` AF3 + `63` Boltz-2 + `33` Chai-1; `1,010` total models), `0.15 M` salt `GBn2` MM-GBSA across all three predictors' `apo2x` models, the first `50 ns` `amber19/ff19SB+OPC` Hagan 2010 neutral `4 H+` MD run (`4mli_holo_mc_4h`), and `PROPKA 3.5.1`.

**Primary Verified Evidence Files:**
- [`three_way_calibration_af3_boltz2_chai1.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/three_way_calibration_af3_boltz2_chai1.tsv)
- [`three_way_metrics_summary.json`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/three_way_metrics_summary.json)
- [`af3_apo2x_gbn2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/af3_apo2x_gbn2_summary.tsv) · [`boltz2_v2_apo2x_gbn2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/boltz2_v2_apo2x_gbn2_summary.tsv) · [`chai1_apo2x_gbn2_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/chai1_apo2x_gbn2_summary.tsv)
- [`4mli_holo_mc_4h_summary.json`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/4mli_holo_mc_4h_summary.json) · [`md_completed_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/md_completed_summary.tsv) · [`4mli_holo_mc_4h_metrics.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/4mli_holo_mc_4h_metrics.tsv)
- [`propka_4h_md_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/propka_4h_md_summary.tsv) · [`af3_propka_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/af3_propka_summary.tsv)
- R1 Charged-MD & Apo-MD Baselines: [`controls_md_r1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/controls_md_r1_summary.tsv) · [`propka_triad_r1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r1/propka_triad_r1_summary.tsv)

---

## 0. Executive Verdict & Protocol Transparency

### 0.1 Prediction Inventory & MSA-Mode Accounting
| Predictor | Jobs | Samples / Job | Total Models | Mode Run in R2 Controls | Known Output / Coverage Notes |
|---|---:|---:|---:|---|---|
| **AlphaFold 3 (`AF3`)** | `53` | `10` (`2 seeds × 5`) | `530` | `48` template-free MSA (`18` holo, `11` apo1x, `11` apo2x, `8` loop) + `5` strict single-seq `apo2x` | Emits `ipTM`, `ipSAE`, `pTM`, PAE; `sfGFP_LoopA` `host_core_rmsd_A` has a fixed `8.06 Å` indexing bug |
| **Boltz-2 (`Boltz-2`)** | `63` | `5` | `315` | Template-free MSA (patched v2) across Axis 1, 2, 3 | `ipSAE` = `NaN` (PAE matrix export not enabled in runner); `12/12` `apo2x` monomer FPs |
| **Chai-1 (`Chai-1`)** | `33` | `5` | `165` | Strictly offline **single-sequence** (`ESM2` embeddings, zero MSA, zero templates) | `13` holo, `9` apo1x, `7` apo2x, `4` loop; collapses on MSA-dependent `Spy003`, `R2`, `HaloTag7SS` |
| **Total** | **`149`** | — | **`1,010`** | — | **Gap flagged:** `AF3 single-seq` holo/loop + `4` published `split-DIPS` controls remain to be added |

> [!IMPORTANT]
> **MSA-vs-Single-Sequence Transparency:** Our `90%` *de novo* production designs have `N_eff = 1` (zero natural MSA). In R2, `AF3` (`48/53`) and `Boltz-2` (`63/63`) used MSA on natural controls while `Chai-1` (`33/33`) ran strictly single-sequence. Importantly, on trimmed `84-aa Spy001 dN1dC2`, `AF3 single-seq apo2x` (`ipTM 0.84, ipSAE 0.6745, Rg_ratio 1.000`) reproduced `AF3 MSA apo2x` (`0.83, 0.6427, 1.003`) almost identically, proving compact single-domain cleft behavior is preserved without MSA. Conversely, `AF3 single-seq` underfolded natural `sdy_long` (`pLDDT 62.9, ipSAE 0.000` vs MSA `85.3, 0.5411`). Before scoring the `3,200` de novo bake-off designs, `AF3 single-seq` holo + `4` Baker `split-DIPS` controls must be run so single-seq thresholds are verified on genuine de novo isopeptide folds.

### 0.2 Head-to-Head Role Assignment (Zero Familiarity Bias)
1. **Primary Gate-2 Predictor (Axes 1, 2-autoinhibition, & 3-loops): `AlphaFold 3 (AF3)`** — wins Axis 1 all-18 AUROC (`0.815` `ipTM`, `0.803` `ipSAE`), catches `sdy_long` autoinhibition (`ipSAE_margin = -0.147`), and achieves perfect **`AUROC = 1.000`** on intact `HaloTag7SS` and `sfGFP LoopA` insertions.
2. **Orthogonal Single-Sequence Cross-Check (Axes 1 & 2-monomer): `Chai-1`** — wins Axis 1 common-13 `ipSAE` AUROC (`0.833` activity, `0.857` binding) with the lowest false-positive rate (`1/6`), achieves **`0/6` monomer false positives** at `apo2x ipSAE < 0.35` (`0/3` domain swaps), and rescues compact `84-aa Spy001 dN1dC2` (`Chai-1 apo2x ipSAE = 0.295` vs `AF3 0.643`). **BANNED from Axis 3** (`HaloTag7SS` total collapse: `Dog ipTM 0.203, dKA 35.0 Å`).
3. **Diagnostic Triad-Geometry Co-Scorer ONLY (Axis 1): `Boltz-2`** — yields the highest correlation between active-site closure and experimental rate (`Spearman(log10 k2, -d_lys_asx) = +0.661` common-9 / `+0.596` all-10), useful as an orthogonal geometry cross-check in Axis 1. **PERMANENTLY BANNED from Axis 2 (`apo2x` `12/12` false-positive catastrophe, `8/12` domain swaps) and DEMOTED on Axis 3 (`sfGFP LoopA` `Spy003` false-positive `ipTM = 0.866`)**.
4. **Demoted to Diagnostic Only: `GBn2` `apo2x` MM-GBSA** — fails across AF3 (`R2 -63.3` vs `Dog -64.7`, `3kptN -31.1`) and inverts on Chai-1 (`R2 -24.9` vs `Dog -72.8`), while hallucinated domain swaps generate phantom `-160 to -220 kcal/mol` energies on verified soluble monomers (`Spy003`, `Lemon`, `Snoop`).
5. **Mandatory Physics Tiers (`MC_0` / `TI` MD + `PROPKA` + `GPU4PySCF`):** Proven indispensable for BOTH `k_chem` (all 3 predictors give `Spearman(log10 k2, ipTM) <= 0.268`) AND colloidal solubility (all 3 predictors fail `apo1x pTM` on `R2`/`3kptN` with `AUROC = 0.125–0.333`, whereas explicit-water `apo1x` MD separates soluble `4mli_apo` from insoluble `r2_apo` cleanly).

---

## 1. Axis 1 — Holo Binding, Triad Geometry & Kinetic Limitations

### 1.1 Measured Benchmark Metrics (Common `n=13` vs All Available)
| Metric | AF3 (Common `13`) | Boltz-2 (Common `13`) | Chai-1 (Common `13`) | AF3 (All `18`) | Boltz-2 (All `18`) |
|---|---:|---:|---:|---:|---:|
| Activity AUROC (`ipTM`) | **`0.7976`** | `0.5476` | `0.7857` | **`0.8148`** | `0.6296` |
| Activity AUROC (`ipSAE`) | `0.6905` | `NaN` | **`0.8333`** | **`0.8025`** | `NaN` |
| Activity AUROC (`-d_lys_asx`) | `0.6667` | `0.6571` | **`0.8333`** | `0.6667` | `0.6667` |
| Binding AUROC (`ipTM`, `n=12/14`) | `0.7571` | `0.6000` | **`0.8286`** | **`0.8000`** | `0.6444` |
| Binding AUROC (`ipSAE`, `n=12/14`) | `0.6286` | `NaN` | **`0.8571`** | `0.6889` | `NaN` |
| Spearman `log10(k2)` vs `ipTM` (`n=9/11/10`) | `0.2092` | `0.2678` | `0.2678` | `0.1279` | `0.1155` |
| Spearman `log10(k2)` vs `ipSAE` | `-0.0921` | `NaN` | `0.3598` | `-0.0364` | `NaN` |
| Spearman `log10(k2)` vs `-d_lys_asx` | `0.3515` | **`0.6611`** | `0.4603` | `0.3417` | **`0.5957`** |

### 1.2 Per-Control Axis 1 Breakdown (All 18 Labeled Controls + 1 Unlabeled Proxy)
| Control | Chem | GT | `k2` (`M^-1s^-1`) | AF3 `ipTM` | AF3 `ipSAE` | AF3 `dKA` (Å) | B2 `ipTM` | B2 `dKA` (Å) | C1 `ipTM` | C1 `ipSAE` | C1 `dKA` (Å) | AF3 PROPKA `Lys`/`Glu`/`Asp` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `ctl_lemon` | K–D | `1` | `6.0e5` | `0.840` | `0.751` | `2.65` | `0.947` | `2.87` | `0.730` | `0.795` | `2.67` | `9.87 / 7.33 / 3.57` |
| `ctl_spy003` | K–D | `1` | `5.5e5` | `0.800` | `0.701` | `2.60` | `0.948` | `3.20` | **`0.267`** | **`0.022`** | **`17.35`** | `9.79 / 7.80 / 4.09` |
| `ctl_spy001` | K–D | `1` | `1.55e3` | `0.830` | `0.749` | `2.66` | `0.939` | `2.29` | `0.713` | `0.736` | `2.63` | `9.83 / 7.79 / 3.85` |
| `ctl_spy001_dN1dC2` | K–D | `1` | `1.55e3` | `0.900` | `0.887` | `2.74` | `0.908` | `2.45` | `0.857` | `0.827` | `2.62` | `10.00 / 7.28 / 3.70` |
| `ctl_dog` | K–N | `1` | `760` | `0.890` | `0.807` | `2.77` | `0.953` | `3.56` | `0.819` | `0.798` | `2.98` | `7.29 / 6.95 / —` |
| `ctl_snoop` | K–N | `1` | qual+ | `0.900` | `0.869` | `2.93` | `0.974` | `3.99` | `0.863` | `0.854` | `3.26` | `7.60 / 3.78 / —` |
| `ctl_snoopjr_snoopc` | K–N | `1` | qual+ | `0.900` | `0.872` | `2.91` | `0.976` | `3.90` | — | — | — | `7.72 / 3.77 / —` |
| `ctl_sdy_dang_short` | K–D | `1` | `75` | `0.850` | `0.706` | `4.02` | `0.945` | `3.22` | `0.683` | `0.570` | `2.75` | `11.03 / 7.21 / 5.52` |
| `ctl_dog_r2c` | K–N | `1` | `30` | `0.870` | `0.810` | `2.68` | `0.956` | `3.02` | — | — | — | `7.20 / 6.92 / —` |
| `ctl_sdy_dang_long` | K–D | `0` | autoinh | `0.750` | `0.394` | `4.30` | `0.951` | `3.10` | `0.729` | `0.660` | `2.67` | `10.79 / 7.87 / 6.33` |
| `ctl_sdy_wt_short` | K–D | `0` | steric | — | — | — | `0.948` | `3.50` | — | — | — | — |
| `ctl_spy001_e77d` | K–D | `0` | `<1%` | `0.810` | `0.672` | `2.64` | `0.946` | `3.32` | — | — | — | `9.64 / 6.90* / 3.82` |
| `ctl_spy001_f75v_f92a_i3y` | K–D | `0` | weak | `0.580` | `0.161` | `7.53` | — | — | — | — | — | `9.57 / 5.38 / 4.76` |
| `ctl_spy001_sdytag` | K–D | `0` | `1.0` | `0.880` | `0.735` | `3.81` | — | — | — | — | — | `10.78 / 7.61 / 6.08` |
| `ctl_r2` | K–N | `0` | `3.0` | `0.870` | `0.836` | `2.71` | `0.962` | `2.97` | **`0.162`** | **`0.013`** | **`29.51`** | `7.14 / 7.03 / —` |
| `ctl_dnipb2_split` | K–N | `0` | `~0.1` | `0.820` | `0.782` | `2.35` | `0.862` | `3.25` | `0.493` | `0.299` | `3.64` | `8.73 / 5.01 / —` |
| `ctl_dnipb1_split` | K–N | `0` | `0` | `0.790` | `0.744` | `3.68` | `0.933` | `3.85` | `0.718` | `0.616` | `4.24` | `10.04 / 4.73 / —` |
| `ctl_3kptN` | K–N | `0` | `0` | — | — | — | `0.933` | `19.70` | — | — | — | — |
| `ctl_lemon_dead` | Dead | `0` | `0` | `0.610` | `0.235` | `2.82` | **`0.921`** | `3.78` | `0.277` | `0.022` | `10.46` | `9.74 / 5.05 / —` |
| `ctl_snoopjr_dogc_nonreactive` | K–N | `0` | `0` | `0.850` | `0.717` | `18.58` | `0.964` | `NaN` | `0.440` | `0.167` | `20.06` | `10.72 / 7.39 / —` |

*\*Note: `ctl_spy001_e77d` mutates catalytic `Glu77` to `Asp77` (`pKa 6.90`), shortening the proton-shuttle arm by one `-CH2-` unit (`>100x` kinetic crash) without breaking binding.*

### 1.3 Quantitative Proof That Structure Predictors Cannot Replace `MC_0`/`TI` MD + `GPU4PySCF`
1. **Zero Predictive Power Over `k2` Across All Three Predictors:** On the `9` common quantitative-rate controls (`0` to `6.0e5 M^-1 s^-1`), `Spearman(log10 k2, ipTM)` is `0.209` (AF3), `0.268` (Boltz-2), and `0.268` (Chai-1); `Spearman(log10 k2, ipSAE)` is `-0.092` (AF3) and `+0.360` (Chai-1). Even on all `11` AF3 rate controls, `Spearman(log10 k2, ipTM) = +0.128` and `ipSAE = -0.036`.
2. **Catalytically Dead or Stalled Tight-Binders Pass Structure Gates Unscathed:** At `AF3 ipTM >= 0.80 & ipSAE >= 0.70 & d_lys_asx <= 4.1 Å`, **9/9 actives pass**, but **3/9 negatives still pass** (`ctl_r2` at `0.870/0.836/2.71 Å`, `ctl_dnipb2_split` at `0.820/0.782/2.35 Å`, `ctl_spy001_sdytag` at `0.880/0.735/3.81 Å`), and `ctl_spy001_e77d` sits right at the boundary (`0.810/0.672/2.64 Å`). Meanwhile, Boltz-2 compresses nearly every complex into `ipTM = 0.86–0.98`, passing **6/9 negatives** at `ipTM >= 0.90 & d_lys_asx <= 4.0 Å` (including completely dead `ctl_lemon_dead` at `ipTM 0.921, dKA 3.78 Å`!).
3. **Why Complementarity + Cheap `PROPKA` + Physics Tiers Work Together:**
   - **AF3 (`ipTM >= 0.80`, `ipSAE >= 0.70`, `d_lys_asx <= 3.5 Å` [strict] / `<= 4.0 Å` [soft])** eliminates non-binders and mis-registered complexes (`ctl_lemon_dead` `0.235`, `ctl_spy001_f75v_f92a_i3y` `0.161`, `ctl_sdy_dang_long` `0.394`, `ctl_snoopjr_dogc_nonreactive` `dKA 18.58 Å`).
   - **Boltz-2 (`d_lys_asx <= 3.6 Å`, `d_glu_asx <= 4.5 Å`)** adds orthogonal triad-closure ranking (`Spearman = +0.661` with `log10 k2`, catching `ctl_dnipb1_split` `3.85 Å`, `ctl_3kptN` `19.70 Å`, `ctl_snoopjr_dogc` `NaN`).
   - **Chai-1 (`ipSAE >= 0.50`, `d_lys_asx <= 3.5 Å`)** is the sharpest single-sequence binding/geometry discriminator (`6/7` TP, only `1/6` FP — rejects `dnIPB-2` `0.299`, `dnIPB-1` `dKA 4.24 Å`, `Lemon_dead` `0.022`, `SnoopJr+DogC` `0.167`, `R2` `0.013`). **Critical Caveat:** Chai-1's single-sequence collapse on natural `Spy003` (`ipTM 0.267, ipSAE 0.022, dKA 17.35 Å`) and `R2` (`0.162/0.013/29.51 Å`) proves Chai-1 must be used as a **2-of-3 consensus co-gate (or strict single-seq filter for *de novo* backbones designed without MSA)**, NEVER as a solo hard kill on MSA-dependent natural Track 5 splits!
   - **Bonus Cheap Micro-Environment Filter (`PROPKA 3.5.1` on AF3 Holo, `< 1 s/design`):**
     - *Lys–Asp:* Active fast controls (`Spy003`, `Lemon`, `Spy001`, `Spy001_dN1dC2`, `Sdy_dC6`) ALL show elevated `Glu pKa = 7.21–7.80` (`+2.71 to +3.30` shift), whereas pocket-impaired `F75V/F92A/I3Y` (`5.38`) and `Lemon_dead` (`5.05`) collapse below `6.0`. Gate: **`Glu pKa >= 6.5` AND `Lys pKa <= 10.5`** (also flags sluggish `Sdy`/`Spy+SdyTag` at `Lys pKa 10.78–11.03`).
     - *Lys–Asn:* Fast `Dog` (`Lys pKa 7.29`), `Dog_R2C` (`7.20`), `Snoop` (`7.60`), `SnoopJr+SnoopC` (`7.72`) all achieve strong hydrophobic `Lys` desolvation (`buried 83–90%`, `pKa <= 8.0`), whereas stalled `dnIPB-1` (`10.04`) and `dnIPB-2` (`8.73`) fail to desolvate `Lys`. Gate: **`Lys pKa <= 8.5` (target `<= 8.0`)**.
   - **True Catalytic Rate (`k_chem`):** Only `ff19SB+OPC` `MC_0`/`TI` MD + `GPU4PySCF` `wB97X-D3BJ` QM/MM can separate `Spy001` (`1,550 M^-1 s^-1`) from `Spy001_E77D` (`<1%`), `R2` (`3 M^-1 s^-1`), and `dnIPB-2` (`0.1 M^-1 s^-1`).

---

## 2. Axis 2 — Monomericity, Autoinhibition, Solubility & `GBn2` Post-Mortem

### 2.1 Four Massive Empirical Discoveries

| Control | Sol GT | AF3 `1x pTM` | AF3 `2x ipTM` | AF3 `2x ipSAE` | AF3 `ipSAE mrg` | AF3 `Rg_rat` | AF3 `GBn2` | B2 `1x pTM` | B2 `2x ipTM` | B2 `Rg_rat` | B2 `GBn2` | C1 `1x pTM` | C1 `2x ipTM` | C1 `2x ipSAE` | C1 `Rg_rat` | C1 `GBn2` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `spy001_dN1dC2` (84aa) | `1` | `0.840` | `0.830` | **`0.643`** | **`+0.244`** | `1.003` | `-101.9` | `0.890` | `0.766` | `1.010` | `-66.1` | `0.873` | `0.631` | **`0.295`** | `0.994` | `-79.3` |
| `spy001_dN1dC2` (1seq) | `1` | `0.840` | `0.840` | **`0.675`** | **`+0.213`** | `1.000` | `-95.0` | — | — | — | — | — | — | — | — | — |
| `spy001` | `1` | — | — | — | — | — | — | `0.805` | `0.897` | **`1.272`** | `-156.3` | — | `0.381` | `0.035` | — | `-153.6` |
| `spy003` | `1` | `0.720` | `0.400` | `0.027` | `+0.674` | **`1.669`** | `-168.9` | `0.821` | `0.866` | **`1.299`** | `-174.2` | `0.746` | — | — | — | — |
| `dog` | `1` | `0.790` | `0.530` | `0.218` | `+0.590` | `1.017` | `-64.7` | `0.866` | `0.806` | `1.010` | `-68.7` | `0.822` | `0.326` | `0.030` | `0.998` | `-72.8` |
| `lemon` | `1` | `0.730` | `0.420` | `0.028` | `+0.723` | **`1.423`** | `-166.4` | `0.830` | `0.862` | **`1.247`** | `-219.5` | `0.752` | `0.270` | `0.011` | `1.088` | `-102.9` |
| `snoop` | `1` | `0.810` | `0.180` | `0.000` | `+0.869` | **`1.254`** | `-211.4` | `0.830` | `0.850` | `0.997` | `-17.5` | `0.708` | — | — | — | — |
| `sdy_dang_short` | `1` | `0.740` | `0.550` | `0.171` | `+0.535` | `0.991` | `-166.6` | `0.777` | `0.703` | **`1.391`** | `-136.2` | `0.743` | — | — | — | — |
| `sdy_dang_long` (autoinh) | `1*` | `0.750` | `0.670` | **`0.541`** | **`-0.147`** | `1.001` | `-88.4` | `0.749` | `0.667` | **`1.352`** | `-110.2` | `0.752` | — | — | — | — |
| `sdy_wt_short` | `1` | — | — | — | — | — | — | `0.785` | `0.651` | **`1.374`** | `-142.0` | — | — | — | — | — |
| `dnipb1_split` | `1` | `0.420` | `0.450` | `0.039` | `+0.704` | **`1.111`** | `-160.8` | `0.685` | `0.919` | **`1.212`** | `-83.2` | — | `0.142` | `0.000` | — | `-32.7` |
| `dnipb2_split` | `1` | `0.780` | `0.180` | `0.000` | `+0.782` | `0.986` | `-71.4` | `0.765` | `0.794` | `1.026` | `-34.0` | — | `0.100` | `0.000` | — | `-18.2` |
| `spy001_e77d` | `1` | — | — | — | — | — | — | `0.805` | `0.906` | **`1.300`** | `-207.8` | — | — | — | — | — |
| `r2` (precipitates `0.6 mM`) | `0` | **`0.800`** | `0.340` | `0.014` | `+0.822` | `1.011` | **`-63.3`** | **`0.882`** | `0.920` | `1.028` | `-89.0` | **`0.811`** | `0.153` | `0.000` | `1.003` | **`-24.9`** |
| `3kptN` (`100%` insol.) | `0` | **`0.770`** | `0.290` | `0.010` | — | `1.023` | **`-31.1`** | **`0.863`** | `0.745` | `1.134` | `-177.0` | **`0.789`** | — | — | — | — |

**Discovery 1 — Catastrophic Boltz-2 `apo2x` Hallucination -> HARD BAN:**
Boltz-2 predicts high-confidence homodimers (`ipTM = 0.651–0.919`) for **`12/12` (`100%`)** of verified soluble monomeric controls and hallucinates 3D domain swaps (`Rg_ratio = 1.21–1.39`) on **`8/12` (`67%`)** of them (`Spy001`, `Spy003`, `Lemon`, `Sdy_short`, `Sdy_long`, `Sdy_WT`, `dnIPB-1`, `Spy001_E77D`). Using raw Boltz-2 `apo2x` would reject virtually our entire soluble design space. **Action: Permanently BAN Boltz-2 from Axis-2 `apo2x` gating.**

**Discovery 2 — Universal Failure of `apo1x pTM` to Detect Colloidal Insolubility -> Mandatory `apo1x` MD + Sequence Physics:**
All three predictors assign **higher** `apo1x pTM` to precipitating `R2` (`AF3 0.800`, `Boltz-2 0.882`, `Chai-1 0.811`) and `100%` insoluble `3kptN` (`AF3 0.770`, `Boltz-2 0.863`, `Chai-1 0.789`) than to soluble monomers like `Spy003` (`AF3 0.720`) and `Lemon` (`AF3 0.730`), producing inverted `AUROC = 0.333` (AF3), `0.125` (Boltz-2), and `0.286` (Chai-1). Why? Because `R2` and `3kptN` are *locally foldable* Ig-like barrels whose insolubility stems from **exposed surface hydrophobicity, low colloidal net charge, and cleft-loop instability** — NOT backbone misfolding. Our R1 explicit-water `apo1x` MD (`controls_md_r1_summary.tsv`, `20–50 ns`) proves what actually catches `R2`:
- Soluble `4mli_apo` (`84 aa`): `hydrophobic_sasa = 1114.2 Å²` (`13.26 Å²/res`, `19.8%` of `5637 Å²`), `cleft_ca_rmsf_max = 2.47 Å`.
- Insoluble `r2_apo` (`104 aa`): `hydrophobic_sasa = 1694.1 Å²` (`16.29 Å²/res`, `23.4%` of `7241 Å²`; **`+52%` total / `+23%` per-residue hydrophobic surface**), `cleft_ca_rmsf_max = 4.52 Å` (**`+83%` cleft instability**).

**Discovery 3 — Dual False-Kill Trap in Uncalibrated `MASTER_SPEC_v2.1` Gate M-A & M-C:**
1. **The `84-aa Spy001 dN1dC2` Rigid-Cleft Trap:** A stripped compact `84-aa` crystal monomer exposes a clean $\beta$-strand cleft that docks rigidly face-to-face in `AF3 apo2x` (`ipTM = 0.830`, `ipSAE = 0.6427`, `Rg_ratio = 1.003`; single-seq `0.840 / 0.6745 / 1.000`). A naive absolute `AF3 apo2x ipSAE < 0.30` gate kills `84-aa Spy001 dN1dC2`! Yet TWO orthogonal signals rescue it cleanly while STILL catching autoinhibited `sdy_long`:
   - **`AF3 ipSAE_margin = ipSAE(holo) - ipSAE(apo2x)`:** `84-aa Spy001 dN1dC2` stays comfortably positive (**`+0.2444`** MSA, **`+0.2126`** single-seq), whereas autoinhibited `sdy_long` goes negative (**`-0.1467`** vs active `sdy_dC6` **`+0.5352`**)!
   - **`Chai-1 apo2x ipSAE`:** `84-aa Spy001 dN1dC2` drops to **`0.2949`** (`Chai-1 ipSAE_margin = +0.5317`), and ALL `6/6` tested soluble monomers pass `Chai-1 apo2x ipSAE < 0.35` (`0/6` false positives)!
2. **The Unconditioned `AF3 Rg_ratio <= 1.10` False-Kill Trap (`4/9` Monomers):** Look at `MASTER_SPEC_v2.1` Gate M-A (`Rg_ratio <= 1.10` across all `apo2x` samples). In `AF3 MSA apo2x`, **`4/9` (`44%`)** of verified soluble monomers (`Spy003 1.669`, `Lemon 1.423`, `Snoop 1.254`, `dnIPB-1 1.111`) exceeded `Rg_ratio = 1.10` — **NOT** because they are real domain-swapped dimers, but because AF3 forced their disordered tails into **zero-confidence entangled poses (`ipSAE = 0.0000 to 0.0392`)**! Conditioning the domain-swap kill on confident interaction (**`Rg_ratio > 1.10 AND apo2x_ipSAE >= 0.20`**) eliminates **`100%` (`4/4`)** of those false kills while keeping hard protection against true high-confidence domain swaps! (And enforcing `<= 3 aa` terminal tails in de novo designs keeps even unconditioned `Rg_ratio` near `1.00`, as confirmed by `84-aa Spy001 dN1dC2` at `1.003` and `Dog` at `1.017`.)

**Discovery 4 — Root-Cause Post-Mortem of `GBn2` `apo2x` MM-GBSA (Why It Must Be Demoted):**
Why did `GBn2` `apo2x` MM-GBSA separate `R2` (`-89.0`) from `Dog` (`-68.7`) by `-20.3 kcal/mol` on Boltz-2, yet **tie** on AF3 (`R2 -63.3` vs `Dog -64.7`, `+1.4 kcal/mol` wrong sign; `3kptN -31.1`, weakest of all 11!) and **invert by `+47.9 kcal/mol`** on Chai-1 (`R2 -24.9` vs `Dog -72.8`)?
1. **Swapped-Core Phantom Energy (`-160 to -220 kcal/mol`):** Single-trajectory `E_complex - E_A - E_B` on any domain-swapped pose (`Rg_ratio > 1.10`) computes the energy of ripping two interpenetrated hydrophobic cores apart *without* refolding monomers A and B. That produces absurd `-166 to -220 kcal/mol` artifacts on verified monomers (`AF3 Snoop -211.4`, `AF3 Spy003 -168.9`, `AF3 Lemon -166.4`, `B2 Lemon -219.5`, `B2 Spy003 -174.2`), completely dwarfing real insoluble `R2` (`-63.3` AF3 / `-89.0` B2)!
2. **Garbage-In-Garbage-Out Pose Dependence:** When AF3 or Chai-1 outputs a barely touching `apo2x` pose for an insoluble protein (`Chai-1 R2`: `ipTM 0.153, 0` contacts, `dG = -24.9 kcal/mol`; `AF3 3kptN`: `ipTM 0.290, dG = -31.1 kcal/mol`), `GBn2` faithfully reports near-zero binding energy.
3. **Wrong Physical Observable for Colloidal Precipitation:** `R2` and `3kptN` aggregate via non-specific hydrophobic surface patching and folding-nucleus collapse, not a single specific rigid 1:1 dimer interface; static `GBn2` also omits `-TΔS` (`~15–30 kcal/mol`) and salting-out.
- **Ruthlessly Honest Decision:** **DEMOTE `GBn2` `apo2x` MM-GBSA from hard Gate M-C to diagnostic-only** (logged ONLY for confident non-swapped dimers with `Rg_ratio <= 1.10` and `apo2x_ipSAE >= 0.25`). Do NOT gate designs on `GBn2` `apo2x` $\Delta G_{\text{bind}}$.

---

## 3. Axis 3 — Intact Loop Insertions (`HaloTag7SS` & `sfGFP LoopA`)

### 3.1 Measured Axis 3 Benchmark Table
| Host Loop | Control | Exp GT | AF3 `ipTM` | AF3 `ipSAE` | AF3 `dKA` (Å) | AF3 Host RMSD (Å) | AF3 Clash | B2 `ipTM` | B2 `dKA` (Å) | C1 `ipTM` | C1 `ipSAE` | C1 `dKA` (Å) | C1 Clash |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `HaloTag7SS` | `ctl_dog` | `1` (`98%`) | **`0.890`** | **`0.684`** | `2.81` | `0.523` | `0` | `0.881` | `2.82` | **`0.203`** | **`0.000`** | **`35.04`** | `3` |
| `HaloTag7SS` | `ctl_spy003` | `0` (`0%` sol) | `0.690` | `0.374` | `2.63` | `1.762` | `1` | `0.686` | `4.13` | `0.253` | `0.000` | `32.68` | `0` |
| `HaloTag7SS` | `ctl_snoop` | lin | `0.570` | `0.015` | `3.01` | `6.249` | `0` | — | — | — | — | — | — |
| `HaloTag7SS` | `ctl_snoopjr` | lin | `0.680` | `0.131` | `3.11` | `5.873` | `0` | — | — | — | — | — | — |
| `sfGFP LoopA` | `ctl_dog` | `1` (`1e3`) | **`0.870`** | **`0.664`** | `2.86` | `8.061*` | `0` | `0.887` | `2.81` | `0.699` | `0.434` | `2.84` | `0` |
| `sfGFP LoopA` | `ctl_spy003` | `0` (`87`) | `0.570` | `0.136` | `2.67` | `8.057*` | `0` | **`0.866`** | `25.07` | `0.125` | `0.000` | `21.96` | `1` |
| `sfGFP LoopA` | `ctl_snoop` | lin | `0.490` | `0.013` | `3.04` | `8.078*` | `5` | — | — | — | — | — | — |
| `sfGFP LoopA` | `ctl_snoopjr` | lin | `0.440` | `0.000` | `3.02` | `8.068*` | `0` | — | — | — | — | — | — |

*\*Bug Caught: `af3_host_core_rmsd_A` is identically `8.057–8.078 Å` across all 4 `sfGFP LoopA` models (and `20.27–20.96 Å` in Chai-1) due to a fixed residue-numbering offset after tag insertion in the RMSD script (not host unfolding; `HaloTag7SS` properly resolves `0.523 Å` for `Dog` vs `1.762–6.249 Å` for linear tags). Must patch the RMSD alignment script to map residues via sequence alignment before production.*

### 3.2 Axis 3 Verdict
- **AF3 is the indisputable gold-standard Axis-3 loop gate (`AUROC = 1.000` on BOTH `ipTM` and `ipSAE`):** It opens a massive **`+0.310` `ipSAE` gap** on `HaloTag7SS` (`Dog 0.684` vs `Spy003 0.374`) and a **`+0.528` `ipSAE` gap** on `sfGFP LoopA` (`Dog 0.664` vs `Spy003 0.136`), while cleanly separating `Snoop`/`SnoopJr` (`0.000–0.131`) and resolving `HaloTag7SS` host distortion (`0.523 Å` vs `1.762–6.249 Å`) and steric clashes (`0` vs `1–5`). Note that `AF3 d_lys_asx` alone has `AUROC = 0.0` on Axis 3 because AF3 still brings the triad close (`2.63–2.67 Å`) inside distorted, low-`ipSAE` `Spy003` poses — so `ipSAE` + `clash` + `host_RMSD` are the true discriminators.
- **Boltz-2 Axis-3 Failure:** On `sfGFP LoopA`, Boltz-2 assigned `Spy003` a catastrophic false-positive **`ipTM = 0.8661`** (virtually tied with `Dog 0.8873`, margin `0.021`), even though `Spy003` docked non-catalytically (`d_lys_asx = 25.07 Å`)! Boltz-2 `ipTM` cannot be trusted on loop insertions; at most Boltz-2 `d_lys_asx <= 3.5 Å` can serve as a secondary tie-breaker.
- **Chai-1 Axis-3 Failure:** Chai-1 collapsed completely on `HaloTag7SS` for BOTH `Dog` (`ipTM 0.203, ipSAE 0.000, dKA 35.04 Å, 3 clashes`) and `Spy003` (`0.253, 0.000, 32.68 Å`), giving `AUROC = 0.75` overall (`0.0` on `HaloTag7SS`). **BANNED from Axis-3 loop gating.**

---

## 4. First `amber19/ff19SB+OPC` Hagan 2010 `4 H+` MD + `PROPKA` Proof (`4mli_holo_mc_4h`)

### 4.1 Dramatic Shift: R1 Charged MD (`ff14SB+TIP3P`) vs R2 Neutral `4H` MD (`ff19SB+OPC`)
| Observable | R1 Charged `4mli_holo` (`20–50 ns` equil) | R2 Neutral `4H` `4mli_holo_mc_4h` (`0–50 ns` full) | R2 Neutral `4H` `4mli_holo_mc_4h` (`20–50 ns` equil) | Physical Verdict |
|---|---:|---:|---:|---|
| `waters_4A_nz` (R1: `4.5 Å` center) | `2.023` (`4.168` triad) | **`0.011`** (`184×` drop) | **`0.018`** (`111×` drop) | **Massive desolvation validated** (`<= 1` target smashed) |
| `d_nz_cg_mean_A` | `3.889 ± 0.238 Å` | `3.750 ± 0.327 Å` | **`3.652 ± 0.285 Å`** (`48.8% <= 3.6 Å`) | Closer reactive approach (`-0.237 Å`) |
| `burgi_dunitz_mean_deg` | `29.59 ± 10.27°` (`0%` `95–120°`) | **`75.79°`** (`+46.2°`) | **`73.19°`** (`+43.6°`) | Dramatic shift toward attack cone, **but peaks at `~75°`, NOT `90–125°`!** |
| `p_mc_approach` (`d<=3.6, BD 90–125°`) | `0.000` | **`0.019`** (`1.9%`) | **`0.025`** (`2.5%`) | **FAILS v2.1 `>= 0.05`!** (`BD >= 80°` = `5.8%`; `BD >= 70°` = `16.5%`) |
| `PROPKA Lys31 pKa` (`5` snaps) | `11.50` (`11.43–11.59`, `+1.00`) | **`10.22`** (`10.07–10.45`, **`-0.28`**) | `10.23` (`20–50 ns`) | **Sign flip (`-1.28` pKa units)** matching AF3 (`9.83–10.00`) & desolvation |
| `PROPKA Asp117 pKa` (`5` snaps) | `4.07` (`3.33–5.15`) | `4.76` (`3.89–6.48`) | `4.33` (`3.89–5.34`) | Confirms `Asp-COOH` protonation accessibility (`up to 6.48`) |
| `mean_n_hb_glu_spectator` | — | **`0.930`** (`chi3_std = 17.55°`) | **`0.935`** | Passes `<= 1.0` (`Hu 2011` anti-over-locking); zero bidentate clamp |
| `mean_p_dual_reach` (`<=3.3 Å` both) | — | `0.231` | **`0.073`** (`0.072` `>20 ns`) | **Drops `6.5×` after `20 ns` — see §4.2!** |
| `core_rmsd_mean_A` / `max` | `1.271 Å` (bb) | `1.341 Å` / `1.903 Å` | `1.429 Å` / `1.903 Å` | Stable (`881 ns/day` on RTX 4090) |

### 4.2 Root-Cause Time-Course Analysis: Why `p_dual_reach` Dropped from `0.470` (`0–20 ns`) to `0.072` (`20–50 ns`)
Inspecting [`4mli_holo_mc_4h_metrics.tsv`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/4mli_holo_mc_4h_metrics.tsv) in `10 ns` blocks reveals the exact atomic mechanism:

| Window | `d_nz_cg` (Å) | `BD` (°) | `d_glu_lys` (Å) | `d_glu_leave` (Å) | `d_glu_asx_cg` (Å) | `n_hb_od1_triad` | `n_hb_od1_water` | `waters_4A_od1` | `waters_4A_nz` | `p_dual_reach` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0–10 ns` | `3.938` | `79.74` | `3.238` | `3.110` | `3.531` | `0.935` | `0.000` | `0.000` | `0.000` | **`0.500`** |
| `10–20 ns` | `3.857` | `79.68` | `3.198` | `3.246` | `3.586` | `0.990` | `0.000` | `0.000` | `0.000` | **`0.440`** |
| `20–30 ns` | `3.748` | `74.03` | `3.113` | **`3.914`** | `3.798` | `1.000` | `0.000` | `0.010` | `0.000` | **`0.155`** |
| `30–40 ns` | `3.677` | `77.39` | `3.158` | **`3.985`** | `3.824` | `0.850` | `0.090` | `0.130` | `0.000` | **`0.055`** |
| `40–50 ns` | `3.530` | `68.13` | `3.086` | **`4.579`** | `4.582` | **`0.025`** | **`0.795`** | **`1.400`** | `0.055` | **`0.005`** |

**Mechanistic Diagnosis (Two Mandatory `MASTER_SPEC_v2.1` Corrections):**
1. **`p_dual_reach >= 0.20` MUST Be Evaluated Strictly on Covalent `TI` MD, NOT Equilibrated `MC_0` MD:** Throughout `0–50 ns`, `Glu77` remains locked onto `Lys31` (`d_glu_lys = 3.09–3.24 Å`, `P(<=3.3 Å) = 0.795` in `20–50 ns`, `n_hb_glu_spectator = 0.935`, `d_glu_ncap = 2.93 Å`). What moved was **untethered `sp2` `Asp117-COOH`**: at `20–30 ns`, its free `Cβ–Cγ` torsion rotated its leaving `-OH` away from `Glu77` (`d_glu_leave: 3.25 -> 3.91 Å`) while `OD1` remained H-bonded to `Glu77` (`n_hb_od1_triad = 1.000`); then at `40–50 ns`, an exit-channel water entered the `OD1` mouth (`waters_4A_od1: 0.00 -> 1.40`, `n_hb_od1_water: 0.00 -> 0.795`, `r(d_glu_leave, n_hb_od1_water) = +0.599`) while `Lys31` stayed completely dry (`waters_4A_nz = 0.055`) and `d_nz_cg` actually tightened (`3.530 Å`). Once `Asp117 Cγ` is covalently bonded to `Lys31 Nζ` (`1.52 Å`) in **`TI` MD**, `Cγ` cannot swing `4.6 Å` away from `Glu77` — confirming `MASTER_SPEC_v2.1` §2.2 was right to assign `p_dual_reach >= 0.20` to **covalent `TI` MD**, and proving we must **NOT** apply `p_dual_reach >= 0.20` to `MC_0` MD! (In `MC_0`, gate `d_glu_lys <= 3.5 Å` occupancy `>= 0.50` and `waters_4A_nz <= 0.50` instead.)
2. **Calibrate `MC_0` `p_mc_approach` Threshold (Wild-Type `4MLI` Fails `v2.1`'s `>= 0.05` at `90–125°`!):** Even for experimentally active `SpyTag001/SpyCatcher001` (`4MLI`, `k2 = 1,550 M^-1 s^-1`), non-covalent `MC_0` (`4H`) averages `BD = 75.79°` (`73.19°` equil), giving `P(d <= 3.6 Å & BD in [90°, 125°]) = 0.019` full / `0.025` equil — which **FAILS `MASTER_SPEC_v2.1` §1.2 (`>= 0.05`)**! Relaxing the non-covalent `MC_0` cone to **`P(d_nz_cg <= 3.6 Å & BD in [75°, 125°]) >= 0.05`** (or `BD in [80°, 125°] >= 0.04`, where `4MLI` scores `0.058` equil, and `BD >= 70°` = `0.165` equil) — OR keeping `90–125°` strictly as `>= 0.015` paired with umbrella contraction work $W(3.8 \to 2.0\text{ \AA}) \le 6.0\text{ kcal/mol}$ — prevents falsely killing wild-type-grade `Lys–Asp` designs!

---

## 5. Master Calibration Diff Table (`MASTER_SPEC_v2.1` Theoretical -> `v2.2` Empirically Calibrated)

| Gate / Axis | `MASTER_SPEC_v2.1` (Theoretical) | **Empirically Calibrated `v2.2` Gate** | Empirical Control Justification |
|---|---|---|---|
| **Axis 1 Holo (Primary)** | Generic AF3/Chai-1 `d_cat <= 3.5 Å` | **AF3:** `ipTM >= 0.80`, `ipSAE >= 0.70`, `d_lys_asx <= 3.5 Å` (`<= 4.0 Å` soft) | `9/9` actives pass `ipTM/ipSAE`; AF3 all-18 AUROC `0.815`/`0.803`; rejects `Lemon_dead`, `F75V/F92A/I3Y`, `Sdy_long`, `SnoopJr+DogC` |
| **Axis 1 Orthogonal Co-Gates** | Chai-1 + ESMFold; Boltz-2 diagnostic | **De novo:** Chai-1 `ipSAE >= 0.50`, `d_lys_asx <= 3.5 Å` + Boltz-2 diagnostic `d_lys_asx <= 3.6 Å` (Track 5 natural splits exempt from Chai-1 solo kill) | Chai-1 common-13 AUROC `0.833/0.857` (`1/6` FP), but collapses single-seq on `Spy003`/`R2`; Boltz-2 `-d_lys_asx` Spearman `+0.661` |
| **Axis 1 PROPKA Pre-MD Filter** | None specified | **AF3 Holo PROPKA 3.5.1:** `Lys–Asp`: `Glu pKa >= 6.5` & `Lys pKa <= 10.5`; `Lys–Asn`: `Lys pKa <= 8.5` | Catches `F75V/F92A/I3Y` (`Glu 5.38`), `Lemon_dead` (`5.05`), `dnIPB-1/2` (`Lys 10.04/8.73`), and sluggish `Sdy` (`Lys 10.78–11.03`) in `<1 s` |
| **Axis 2 `Boltz-2 apo2x`** | Consensus `ipTM` margin incl. Boltz-2 | **PERMANENTLY BANNED** from Axis-2 `apo2x` gating | `12/12` (`100%`) monomer FPs (`ipTM 0.65–0.92`); `8/12` (`67%`) hallucinated domain swaps |
| **Axis 2 Gate M-A (Domain Swap)** | Unconditioned `Rg_ratio <= 1.10` across all `apo2x` | **Conditioned:** Kill if (`Rg_ratio > 1.10` **AND** `apo2x_ipSAE >= 0.20`) in AF3 or Chai-1 (plus `<= 3 aa` tails in de novo) | Unconditioned AF3 `Rg_ratio <= 1.10` falsely kills `4/9` soluble monomers (`Spy003`, `Lemon`, `Snoop`, `dnIPB-1`, all `ipSAE <= 0.039`) |
| **Axis 2 Gate M-C (Autoinhibition / Cleft)** | `ipSAE_margin >= +0.18–0.25` + `GBn2` hard kill | **Composite:** `AF3 (ipSAE_holo - ipSAE_apo2x) >= +0.20` **AND** `Chai-1 apo2x ipSAE < 0.35`; **`GBn2` DEMOTED to diagnostic-only** | Rescues `84-aa Spy001 dN1dC2` (`AF3 margin +0.244/+0.213`, `Chai-1 2x ipSAE 0.295`), kills `sdy_long` (`-0.147`); `GBn2` fails on AF3 (`R2 -63` vs `Dog -65`, `3kptN -31`) & inverts on Chai-1 (`R2 -25` vs `Dog -73`) |
| **Axis 2 Gate M-D (Colloidal Solubility)** | `apo1x pTM` + `apo1x` MD | `apo1x pTM >= 0.75` (foldability ONLY) + **MANDATORY** `pI 4.5–5.2` + `310 K` `apo1x` MD (`hyd_SASA/res <= 14.0 Å²`, `cleft_RMSF_max <= 2.8 Å`) + `350 K` survival | All 3 predictors fail `apo1x pTM` on `R2`/`3kptN` (`AUROC 0.125–0.333`); explicit MD cleanly separates `4mli_apo` (`13.26 Å²/res, 2.47 Å`) vs `r2_apo` (`16.29 Å²/res, 4.52 Å`) |
| **Axis 3 Intact Loops** | AF3/Chai-1 loop check | **AF3 ONLY Primary:** `ipSAE >= 0.55` (target `>= 0.60`), `ipTM >= 0.78`, `d_lys_asx <= 3.5 Å`, `clash == 0`, `host_RMSD <= 1.2 Å` (post-bugfix); **Chai-1 BANNED**, Boltz-2 `ipTM` BANNED | AF3 `AUROC = 1.000` on `HaloTag7SS` & `sfGFP LoopA`; Boltz-2 `sfGFP Spy003` FP `ipTM = 0.866`; Chai-1 `HaloTag7SS Dog` collapse `0.203` |
| **Tier-B `MC_0` & `TI` MD** | `MC_0 p_mc_approach (90–125°) >= 0.05`; `p_dual_reach >= 0.20` | **`MC_0`:** `waters_4A_nz <= 0.50`, `n_hb_glu_spectator <= 1.05`, `P(d<=3.6 & BD 80–125°) >= 0.04` (or `90–125° >= 0.015` + umbrella `<= 6 kcal/mol`); **`TI` MD ONLY:** `p_dual_reach >= 0.20` (or toggle) | Wild-type `4MLI` `4H MC_0` scores `waters_4A_nz = 0.011`, `n_hb_spectator = 0.935`, `p_mc_approach(90–125°) = 0.019–0.025` (would fail `0.05`!), and `p_dual_reach` drops `0.470 -> 0.072` in `20–50 ns` due to untethered `Asp` rotation |

---

## 6. Immediate Action Items Before De Novo Production Scaling
1. **Patch `sfGFP LoopA` `host_core_rmsd_A` evaluator** to use sequence-aligned host-residue mapping (fixing the constant `8.06 Å` offset across all 4 `sfGFP` controls).
2. **Run missing single-seq de novo calibration controls:** `AF3 single-seq` holo + loop on the key positive/negative controls AND `4` published Baker `split-DIPS` controls (`2` monodisperse RT-stalled vs `2` aggregated homodimers) once SI sequences are parsed.
3. **Complete R2 `TI` MD (`4mli_holo_ti_4h`, `spy003_ti_4h`, `dog_ti_5h`, `r2_ti_5h`) + `350 K` `apo1x` MD (`4mli`, `dog`, `r2`, `3kptN`)** to empirically verify `p_dual_reach >= 0.20` in covalent `TI` MD and calibrate the `350 K` thermal-stress threshold before Tier-B bake-off triage.
4. **Submit [`audit_round3_calibration_evidence_2026-12-12.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round3_calibration_evidence_2026-12-12.txt)** to a fresh-memory `gemini-4-carbon-high` auditor to lock `MASTER_SPEC_v2.2`.
