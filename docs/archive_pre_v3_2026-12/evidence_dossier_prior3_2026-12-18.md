# Evidence Dossier B — 3 Prior Locked Finalists (`2026-12-18`)

**Scope:** Raw-file-verified dossier for (4) `Y66F_tox5_cN13Q` & `Y66F_tox5` (both paired with `WT_Tag = MKKITAIDSVIKEA`), (5) `A0A9X2_Tsteer2_rs9_full`, and (6) `bb08_az21` (`az21_dc3_E78Q_0cys + T2_WT`), queried directly from `work:<DATA_ROOT>/peptide_tag/` and `<CONTROL_HOST>:<CONTROL_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/`. Unexecuted checks are marked **`MISSING / NOT YET RUN`**.

## 0. Authoritative Source Paths on `work` (and `<CONTROL_HOST>` FTO)

| Candidate | Primary Traces, Stage-1A & AF3 Paths on `work` | MD & FTO Paths on `work` / `<CONTROL_HOST>` |
| --- | --- | --- |
| **`Y66F_tox5_cN13Q`** (`+ WT_Tag`) | `.../runs/fasttrack_b1_af3_2026-12-18/fasttrack_b1_stage1a_v21.json` (`.tsv`) · `.../af3_preds/Y66F_tox5_cN13Q_WT_Tag__*` · `.../runs/fasttrack_b2_scr_af3_2026-12-18/af3_preds/Y66F_tox5_cN13Q_WT_Tag__scr_*` | Holo/TI MD: `.../runs/y66f_tox5_cn13q_wt_tag_stage2_md_2026-12-18/` · Apo MD (identical Catcher `Y66F_tox5_cN13Q`): `.../runs/y66f_tox5_cn13q_ts9a_stage2_md_2026-12-18/` & `..._stage3_finalist_2026-12-18/` |
| **`Y66F_tox5`** (`+ WT_Tag`) | `.../runs/locked13_audit_2026-12-18/traces/04_Y66F_polish_family.json` · `.../runs/y66f_surgical_polish_af3_2026-12-17/af3_preds/Y66F_tox5_*` | MD: `.../runs/y66f_surgical_polish_stage2_md_2026-12-17/` & `.../runs/y66f_polish_stage3_finalist_2026-12-18/` |
| **`A0A9X2_Tsteer2_rs9_full`** | `.../runs/locked13_audit_2026-12-18/traces/06_A0A9X2_rs9_full.json` · `.../runs/a0a9x2_resurf_af3_2026-12-17/af3_preds/A0A9X2_Tsteer2_rs9_full_*` · `.../locked13_audit_2026-12-18/xval_4axis_master.json` | MD: `.../runs/a0a9x2_resurf_stage2_md_2026-12-17/` & `.../runs/a0a9x2_rs9_stage3_finalist_2026-12-18/` · FTO: `work:<DATA_ROOT>/protein-design/peptide_tag/deliverables/reports/fto_patent_audit_2026-12-17.md` |
| **`bb08_az21`** (`az21_dc3_E78Q_0cys + T2_WT`) | `.../runs/locked13_audit_2026-12-18/traces/01_bb08_az21.json` · `<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/sprint1_stage1a_summary.tsv` · `.../results/r1_final_sprints/sprint_c2_bb08_rosetta_3seed.json` | MD: `.../r1_final_sprints/sprint1/stage2_micro_md/` & `stage3_md/` · `.../runs/b1_holo_neut_2026-12-17/b1_holo_neut_bb08_az21_rep1/` · `.../runs/fasttrack_b1_md_2026-12-18/bb08_az21_apo_pH74_310K/` · FTO: `<CONTROL_HOST>:docs/fto_patent_audit_2026-12-17/fto_alignment_summary.tsv` |

---

## 1. Sequences, Catalytic Triad, Sequence Motifs & Static Solubility

**Exact AA Sequences:**
- **`Y66F_tox5_cN13Q`** (`104 aa`, `alpha_beta`, `Lys-Asp`, Triad `K53(A) / E34(A) / D8(B)`):
  - **Catcher:** `MTYKITLKIYDEQGNLIDEKELSASSLEELLELEFEYLKPYLESMRPGEIFVKVINYDDSEINKKFLELVKEKLPQYLRSLGFELLSEEENRQKGEYTMTYKKL`
  - **`WT_Tag` (`14 aa`):** `MKKITAIDSVIKEA`
- **`Y66F_tox5`** (`104 aa`, `alpha_beta`, `Lys-Asp`, Triad `K53(A) / E34(A) / D8(B)`):
  - **Catcher:** `MTYKITLKIYDENGNLIDEKELSASSLEELLELEFEYLKPYLESMRPGEIFVKVINYDDSEINKKFLELVKEKLPQYLRSLGFELLSEEENRQKGEYTMTYKKL` (differs from `cN13Q` only at `N13` vs `Q13`)
  - **`WT_Tag` (`14 aa`):** `MKKITAIDSVIKEA`
- **`A0A9X2_Tsteer2_rs9_full`** (`94 aa`, natural split `PF19407`, `Lys-Asp + Glu`, Triad `K5(A) / E64(A) / D10(B)`):
  - **Catcher:** `FSVAKELSGVDAKDLADGTAFQVRYTAQEPGGTTATGTLTLNPDGTPASPKDDFPQGTRVTLVEIAPSDDVLPQELAWTDVTWSGDTTFVIDAT` (`90.43%` ID to WT `A0A9X2H4H0_402`)
  - **`Tsteer2` Tag (`14 aa`):** `HPSFKLKVTDTAQR`
- **`bb08_az21`** (`az21_dc3_E78Q_0cys`, `106 aa`, `3.40.x` de novo hairpin, `Lys-Asp + Glu`, Triad `K95(A) / E87(A) / D13(B)` [plus helper `E86`, oxyanion `Y66`]):
  - **Catcher:** `DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEIKQQGDTVSAEESKEQFIEKIKKFVEILKQS`
  - **`T2_WT` Tag (`16 aa`):** `RVSYRVSEGTYSDQVQ`

| Metric (Catcher / Tag) | `Y66F_tox5_cN13Q + WT_Tag` | `Y66F_tox5 + WT_Tag` | `A0A9X2_Tsteer2_rs9_full` | `bb08_az21` (`T2_WT`) |
| --- | --- | --- | --- | --- |
| `L_c / L_T` | `104 / 14` | `104 / 14` | `94 / 14` | `106 / 16` |
| `q7.4_C / q7.4_T` | `-7.22 / +0.80` | `-7.22 / +0.80` | `-10.20 / +1.84` | `-3.22 / -0.20` |
| `pI_C / pI_T` | `4.41 / 9.00` | `4.41 / 9.00` | `3.71 / 10.49` | `4.83 / 6.19` |
| `KE% / Arg%` (Catcher) | `28.85% / 2.88%` | `28.85% / 2.88%` | `7.45% / 2.13%` | `30.19% / 0.00%` (`FAIL_TOXSYN`) |
| `His` (C / T) | `0 / 0` | `0 / 0` | `0 / 1 (H1)` | `0 / 0` |
| `Cys / N-glycan / Furin` | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) |
| `NG / NS / DG / DS` (C / T) | `C: DS@59` · `T: DS@8` | `C: NG@13, DS@59` · `T: DS@8` | `C: DG@17,44` · `T: none` | `C: NS@50` · `T: none` |
| `Dibasic` (C / T) | `C: KK@64, KK@102` · `T: KK@2` | `C: KK@64, KK@102` · `T: KK@2` | `0 / 0` | `C: KK@97` · `T: none` |
| `A3D_noncleft_max` | `0.3777` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` |
| `CamSol_min7` (C) | `-0.5071` | `-0.507` | `-0.45` | `-0.2643` |
| `DH150mM` max neg (`Å²`) | `0.0` | `11.2` | `30.5` | `493.86` (stage0 `apo1x`) |
| `ThermoMPNN-D` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `d_epi_res3=0.3135, add_res3=-0.0440` (`tmpl=0.0000`) |

---

## 2. AF3 (`3-Seed` / `15`-Model `0-MSA`, or `5-Seed` / `25`-Model for `bb08_az21`)

| Metric | `Y66F_tox5_cN13Q + WT_Tag` (`15` models) | `Y66F_tox5 + WT_Tag` (`15` models) | `A0A9X2_Tsteer2_rs9_full` (`15` models) | `bb08_az21` (`25` models, `5` seeds) |
| --- | --- | --- | --- | --- |
| `holo_ipSAE` (`mean / C2T_min / max`) | `0.8907 / 0.4030 / 0.8960` | `0.8907 / 0.4017 / 0.8971` | `0.6675 / 0.2105 / 0.7182` | `0.9065 / 0.4673 / 0.9104` |
| `holo_ipTM` (`mean / min / max`) | `0.9000 / 0.9000 / 0.9000` | `0.9007 / 0.9000 / 0.9100` | `0.7907 / 0.7700 / 0.8100` | `0.9264 / 0.9200 / 0.9300` |
| `triad_CA_pLDDT` (`mean/min/max`; `all`) | `98.70 / 98.63 / 98.74` (`96.51`) | `98.68 / 98.61 / 98.71` (`96.45`) | `96.79 / 95.46 / 97.53` (`93.66`) | `98.41 / 98.29 / 98.47` (`96.50`) |
| `d(Lys_NZ, Asp_CG)` (`mean / min / max Å`) | `3.005 / 2.921 / 3.094` | `3.006 / 2.937 / 3.083` | `2.778 / 2.528 / 2.930` | `3.320 / 3.209 / 3.470` |
| `apo1x pTM` (`mean / med / min / max`) | `0.7013 / 0.7000 / 0.69 / 0.71` | `0.7033 / 0.7000 / 0.70 / 0.71` | `0.8140 / 0.8100 / 0.81 / 0.82` | `0.6716 / 0.6700 / 0.64 / 0.72` |
| `Pillar 0b` (`dgap / wHB / core_nnHB`) | `-0.004 Å / 0.0 / 0.0` (`15/15 PASS`) | `+0.066 Å / 0.0 / 0.0` (`15/15 PASS`) | `-0.066 Å / 0.0 / 0.0` (`0/15 FAIL`) | `-2.541 Å / 3.0 / 4.0` (`0/25 FAIL`) |
| `apo2x` (`ipSAE_best / ipTM_best`) | `0.0000 / 0.1000` | `0.0000 / 0.1000` | `0.015 / 0.34` | `0.0130 / 0.38` |
| `sel_tag_scr_v2` (`mean / best`) | `0.1580 / 0.2505` (`3` scr: `0.1306/0.1894/0.1541`) | `0.168 / 0.243` (`3` scr: `0.170/0.175/0.157`) | `0.044 / 0.228` (`3` scr: `0.045/0.057/0.030`) | `0.1686 / 0.3529` (`1` scr only) |

---

## 3. Pillar 1 (`k_on`), Pillar 2 (`Kd` 3-Seed Rosetta) & Pillar 3A (`PROPKA3`, `3D-RISM`, `AIMNet2`)

| Metric | `Y66F_tox5_cN13Q + WT_Tag` | `Y66F_tox5 + WT_Tag` | `A0A9X2_Tsteer2_rs9_full` | `bb08_az21` (`T2_WT`) |
| --- | --- | --- | --- | --- |
| `qC × qT` & `cis-Pro` | `-5.776` · `0` | `-5.776` · `0` | `-18.77` · `0` | `+0.656` (`wrong sign`) · `0` |
| Exit cone (`deg`) & `min_term_dist` | `129.83°` · `N=8.156 / C=9.416 Å` | `126.7°` · `N/C: MISSING in v31 JSON` | `88.4°` · `N/C: MISSING in v31 JSON` | `157.41°` · `N=4.937 / C=4.826 Å` |
| 3-seed Rosetta `dG_sep / pack / sc / dens` | `-83.967 / 0.639 / 0.7503 / -3.549` | `-96.139 / 0.607 / 0.7423 / -4.052` | `-85.407 / 0.6667 / 0.7913 / -4.161` | `-82.988 / 0.621 / 0.747 / -4.104` |
| `PROPKA3` `pKa_Lys` / `pk_acid` / `dyad_low` | `11.533 / 8.781 / 4.611` | `pk_hi=9.126 / pk_lo=4.480` (`pKa_Lys: MISSING`) | `pk_hi=7.620 / pk_lo=3.888` (`pKa_Lys: MISSING`) | `10.866 / 7.625 (E) / 4.537 (D)` |
| `PROPKA3` `dpka / cycA / intA` | `2.752 / 0.565 / 8.532` | `cycA=0.352 / intA=8.65` (`dpka: MISSING`) | `cycA=1.762 / intA=6.745` (`dpka: MISSING`) | `3.241 / 1.664 / 7.608` |
| `pKAI` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `4.16` (legacy single-model) |
| `3D-RISM` `Nwat_4A_nz` (`ion / neut`) | `0.1700 / 0.1805` | `0.5104` (`ion`) / `neut: MISSING` | `0.2266` (`v31`) / `neut: MISSING` | `0.5877` (legacy unrelaxed `ion`) / `neut: MISSING` |
| `AIMNet2` Check A & Check B (`ΔΔE_PT`) | `d(E,K)=4.515, d(HE2,NZ)=4.171, nh_ok=True, ΔΔE_PT=10.586` | `MISSING / NOT YET RUN` | **`FAIL`** (`d_ek=2.622, d_ehk=1.645, ΔΔE_PT=6.808`) | `PASS (2/1/1)` on `T2_E8Q_Q14R_Q16K`; `T2_WT`: `MISSING` |

---

## 4. Stage-2 / Stage-3 MD (`*_summary.json` on `work`)

| Run | `Y66F_tox5_cN13Q + WT_Tag` | `Y66F_tox5 + WT_Tag` | `A0A9X2_Tsteer2_rs9_full` | `bb08_az21` (`T2_WT`) |
| --- | --- | --- | --- | --- |
| **`ti_2ns_rep1`** (`d_leave / wat4 / hbTri / hbTot / p33 / chiral / rmsd`) | `2.762 / 0.0 / 1.0 / 1.0 / 1.0 / 1.0 / 0.734` (**PASS**) | `2.910 / 0.0 / 1.0 / 1.0 / 0.950 / 1.0 / 0.875` (**PASS**) | `2.879 / 0.0 / 1.0 / 1.0 / 0.900 / 1.0 / 0.972` (**PASS**) | `2.915 / 0.0 / 0.0 / 0.975 / 1.0 / 1.0 / 0.849` (**PASS**) |
| **`ti_2ns_rep2`** (`d_leave / wat4 / hbTri / hbTot / p33 / chiral / rmsd`) | `2.830 / 0.0 / 1.0 / 1.0 / 0.975 / 1.0 / 0.746` (**PASS**) | `2.731 / 0.0 / 1.0 / 1.0 / 1.0 / 1.0 / 0.868` (**PASS**) | `3.127 / 0.0 / 0.975 / 0.975 / 0.825 / 1.0 / 1.053` (**PASS**) | `2.941 / 0.0 / 0.0 / 0.925 / 1.0 / 1.0 / 0.949` (**PASS**) |
| **`ti_2ns_rep3`** (`d_leave / wat4 / hbTri / hbTot / p33 / chiral / rmsd`) | `MISSING / NOT YET RUN` | `2.865 / 0.0 / 0.975 / 0.975 / 0.925 / 1.0 / 0.791` (**PASS**) | `3.416 / 0.0 / 1.0 / 1.0 / 0.350 / 1.0 / 1.396` (**FAIL** `>3.25`) | `2.892 / 0.0 / 0.0 / 0.925 / 1.0 / 1.0 / 0.917` (**PASS**) *(Stage3 20ns: 1/3 pass)* |
| **`b1_holo_neut`** (`10 ns`, `20 ns` for `bb08`: `d_leave / d_nz_cg / wat4 / hbTri / hbProt / rmsd`) | `2.968 / 4.193 / 0.0 / 0.810 / 0.0 / 0.786` (**PASS**, `10 ns`) | `2.957 / 4.334 / 0.0 / 0.485 / 0.0 / 0.922` (**PASS**, `10 ns`) | `2.947 / 3.541 / 0.0 / 0.120 / 0.0 / 1.402` (**PASS**, `10 ns`) | `2.939 / 3.489 / 0.007 / 0.0 / 0.985 / 1.108` (**PASS**, `20 ns`) |
| **`apo_310K` `5 ns`** (`core_rmsd / d_EK`) | `1.812 / 2.950 Å` *(shared `cN13Q` Catcher)* | `1.988 / 2.821 Å` | `2.220 / 2.878 Å` | `1.204 / 3.956 Å` (`fasttrack_b1`; sprint1 `1.106 Å` 0B DCD) |
| **`apo_350K` `5 ns`** (`core_rmsd / d_EK`) | `1.919 / 2.890 Å` *(shared `cN13Q` Catcher)* | `2.098 / 2.840 Å` | `3.014 / 9.408 Å` | `1.537 Å` (0-byte `.dcd`) |
| **`apo_pH55` (`5 ns` / `50 ns`)** | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `2.193 Å (max 2.671), d_EK=3.644 Å` (`5 ns`) | `1.451 Å` (`50 ns` cloud only, 0-byte `.dcd`) |
| **`apo_50ns` `pH 7.4`** (`core_rmsd / d_EK`) | `2.161 (max 3.865) / 2.925 Å` *(shared `cN13Q`)* | `2.066 (max 3.180) / 2.961 Å` | **`INCOMPLETE / PARTIAL`** (`.claim_*` + empty `partial_46ns` dir) | `1.228 Å` (0-byte `.dcd`) |
| **`dyn_hyd_sasa` / `dyn_max_hyd_patch` / cleft-ext** | `MISSING / NOT YET RUN` *(no raw JSON on disk)* | `MISSING / NOT YET RUN` | `310K: 20.133 / 785.46 Å²` · `350K: 21.411 / 722.76 Å²` (`cleft-ext: MISSING`) | `MISSING / NOT YET RUN` (0-byte `.dcd`) |

---

## 5. Critical Gaps Check (Prior 3)

| Check | `Y66F_tox5_cN13Q + WT_Tag` | `Y66F_tox5 + WT_Tag` | `A0A9X2_Tsteer2_rs9_full` | `bb08_az21` (`T2_WT`) |
| --- | --- | --- | --- | --- |
| **Multi-host N/C-term AF3 (`sfGFP` / `MBP` / `IgG1`)** | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** (`stage1b_af3/preds` missing) |
| **FTO / Patent Check** | `fto_alignment_summary.tsv` row **`MISSING`** (`stage1a_v21 max_win20=0.35`, `max_cat_id=0.0577`) | `fto_alignment_summary.tsv` row **`MISSING`** (`v31 max_win20=0.35`, `max_cat_id=0.0526`) | WT+Tsteer2 in TSV: **US/CN/JP GREEN; EU RED/YELLOW (`EP2534484B1` until `2031-02-11`)**; `rs9_full` TSV row `MISSING` (`max_cat_id=0.058`) | **DONE in TSV:** `GLOBAL_GREEN` (`Catcher 23.58%` vs Spy001, `37.5%` vs Isopeptag; `T2_WT 37.5%` vs Spy0128) |
| **`apo_pH55`** | **`MISSING / NOT YET RUN`** | **`MISSING / NOT YET RUN`** | **DONE (`5 ns`):** `2.193 Å / d_EK=3.644 Å` | **`1.451 Å` (`50 ns` cloud only, 0-byte `.dcd`)** |
| **Other Key Gaps** | `ti_rep3`, `dyn_hyd_sasa`/`patch`, `ThermoMPNN-D`, `pKAI` (`MISSING`) | `AIMNet2`, `neut 3D-RISM`, `A3D`, `ThermoMPNN-D`, `pKAI`, `NG@13` deamidation motif | `AIMNet2` Check A **FAIL**, `apo_50ns` incomplete, `neut 3D-RISM`, `ThermoMPNN-D`, `pKAI` (`MISSING`) | `0-byte` apo `.dcd`s, `Pillar 0b` FAIL, `KE=30.2%/Arg=0%` `ToxSyn`, `NS@50`, `1/3` `20ns` TI pass, `1` `scr_v2` only |
