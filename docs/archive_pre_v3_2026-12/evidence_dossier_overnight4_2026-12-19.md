# Evidence Dossier — 4 Overnight MD-Tested Finalists + `Y66F_tox5_cN13Q` Update (`2026-12-19`)

**Scope:** 100% raw-file-verified dossier queried directly from `work:<DATA_ROOT>/peptide_tag/` and `work:<DATA_ROOT>/protein-design/peptide_tag/` for the 4 newly MD-tested finalists (`L104_216_M23L_T5V_tL14Q`, `E6MHV8_500`, `A0A133XWA0_1096`, `A0A2S0L6E8`) plus the `ti_2ns_rep3` & dimeric `1HZH IgG1 Fc [H+K]` update for `Y66F_tox5_cN13Q + WT_Tag`. Unexecuted metrics are marked **`MISSING / NOT YET RUN`**.

## 0. Authoritative Source Paths on `work`

| Candidate | Stage-1A `v2.1` & Core AF3 Paths | Multi-Host, Fc Dimer & MD Paths |
| --- | --- | --- |
| **`L104_216_M23L_T5V_tL14Q`** | `<DATA_ROOT>/peptide_tag/runs/l104_216_t5v_l14q_core_af3_2026-12-18/t5v_l14q_stage1a_v21.json` (`.tsv`) · `t5v_l14q_core_af3_manifest.json` · `af3_preds/L104_216_M23L_T5V_tL14Q__*` | Multi-host (`L104_216_M23L_T5V_L14Q`, identical seq): `.../runs/multihost_atomic_rescue_2026-12-18/{rescue_multihost_5pt_results.tsv,af3_preds}` · Fc: `.../runs/mega113_af3_2026-12-18/stage1a_v21/igg1_fc_dimer_scored.json` · MD: `.../runs/t5v_tl14q_stage2_md_2026-12-18/` |
| **`E6MHV8_500`** | `<DATA_ROOT>/peptide_tag/runs/natsplit_batch2_complete_af3_2026-12-18/natsplit_stage1a_v21.json` (`.tsv`) · `natsplit_stage1a_manifest.json` · `af3_preds/E6MHV8_500__*` | Multi-host: `.../runs/multihost_atomic_rescue_2026-12-18/{rescue_multihost_5pt_results.tsv,af3_preds}` · Fc: `.../runs/mega113_af3_2026-12-18/stage1a_v21/igg1_fc_dimer_scored.json` · MD: `<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/` |
| **`A0A133XWA0_1096`** | `<DATA_ROOT>/peptide_tag/runs/natsplit_batch2_complete_af3_2026-12-18/natsplit_stage1a_v21.json` (`.tsv`) · `natsplit_stage1a_manifest.json` · `af3_preds/A0A133XWA0_1096__*` | Multi-host: `.../runs/multihost_atomic_rescue_2026-12-18/{rescue_multihost_5pt_results.tsv,af3_preds}` · Fc: `.../runs/mega113_af3_2026-12-18/stage1a_v21/igg1_fc_dimer_scored.json` · MD: `.../runs/a0a133_stage2_md_2026-12-18/` |
| **`A0A2S0L6E8`** | `<DATA_ROOT>/peptide_tag/runs/natsplit_batch3_af3_2026-12-18/ns3_stage1a_v21.json` (`.tsv`) · `natsplit_batch3_fto_clean_manifest.json` · `af3_preds/A0A2S0L6E8__*` | Multi-host: `.../runs/natsplit_batch3_af3_2026-12-18/af3_preds/A0A2S0L6E8__{sfGFP_N,sfGFP_C,MBP_N,MBP_C}` · Fc: `.../runs/mega113_af3_2026-12-18/stage1a_v21/igg1_fc_dimer_scored.json` · MD: `.../runs/a0a2s0_stage2_md_2026-12-18/` |
| **`Y66F_tox5_cN13Q + WT_Tag`** | `<DATA_ROOT>/peptide_tag/runs/fasttrack_b1_af3_2026-12-18/fasttrack_b1_stage1a_v21.json` | Fc: `.../runs/mega113_af3_2026-12-18/stage1a_v21/igg1_fc_dimer_scored.json` · MD (`rep3` + `10ns`): `.../runs/y66f_tox5_cn13q_wt_tag_stage2_md_2026-12-18/` |

---

## 1. Sequences, Triad, Motifs & FTO (`64` Patented/Prior-Art Seqs + Markush)

**Exact AA Sequences & 1-Based Triad Indices (`(A)=Catcher`, `(B)=Tag`):**
- **`L104_216_M23L_T5V_tL14Q`** (`104 aa` de novo `all_alpha`, `Lys-Asp`, Triad `K57(A) / E39(A) / D8(B)`):
  - **Catcher:** `SEKQRIIDELLEHGKGTISAELLVELIKRYGVKGLAEFEAEIALEVLRREPDAVFVKVFPDTSKASPEVQAIMKQIRDEFIAIMRAKGYKVTQVSDTEVEITYR`
  - **Tag (`14 aa`):** `MKVYVLIDALIKKQ`
- **`E6MHV8_500`** (`91 aa` natural split `PF05738`, `Lys-Asn`, Triad `K5(A) / E75(A) / N10(B)`):
  - **Catcher:** `ITVEKKWEGDSESNRPANIRFRLYRIKNGDTEHKEPYRDAQGNTIFTLNAGNWRKTFEGLIAKSGTDSYTYEVEEISVPNGYVVSYSESTG`
  - **Tag (`14 aa`):** `QSGTTLTIKNEMKT`
- **`A0A133XWA0_1096`** (`91 aa` natural split `PF05738`, `Lys-Asn`, Triad `K5(A) / E70(A) / N10(B)`):
  - **Catcher:** `VKVTKTWHNHAGEKIAGPVASVDVELYKNGVATGTRLTLNAANNWAGEFKSLPVYESAQNPTSFEYSVKEVGEDKAQVTLAGTVFEVSYTG`
  - **Tag (`14 aa`):** `DMATGFIITNKEKP`
- **`A0A2S0L6E8`** (`76 aa` ultra-mini natural split, `Lys-Asn`, Triad `K5(A) / E65(A) / N10(B)`):
  - **Catcher:** `IPVEKVWVNDNSVISSRPNKIHVKLYANDEMIEERDIKAADNWKHTFANLPKYKGGKEIKYAIKEDAVGGYTTKVT`
  - **Tag (`14 aa`):** `GDSAGFVITNTYEP`

*(FTO `effective_identity_pct` computed via `<DATA_ROOT>/protein-design/peptide_tag/scripts/r1_final_sprints/run_fto_alignment_audit.py` against all `64` deduplicated sequences in `<DATA_ROOT>/protein-design/peptide_tag/docs/fto_patent_audit_2026-12-17/{spy,competitor}_patented_seqs.json`; `E6MHV8_500` & `A0A133XWA0_1096` also match `<CONTROL_HOST>:docs/fto_patent_audit_2026-12-17/fto_alignment_summary.tsv`. `pI_T` via `sprint2_utils.compute_pi`.)*

| Metric (Catcher / Tag) | `L104_216_M23L_T5V_tL14Q` | `E6MHV8_500` | `A0A133XWA0_1096` | `A0A2S0L6E8` |
| --- | --- | --- | --- | --- |
| `L_c / L_T` & Class | `104 / 14` (`de novo`) | `91 / 14` (`nat split`) | `91 / 14` (`nat split`) | `76 / 14` (`nat split`) |
| `q7.4_C / q7.4_T` (`stage1a_v21`) | `-3.17 / +1.80` | `-2.17 / +0.80` | `-2.13 / -0.20` | `+1.86 / -2.20` |
| `pI_C` (`stage1a_v21`) / `pI_T` | `4.97 / 9.91` | `5.12 / 9.09` | `5.43 / 6.20` | `9.24 / 3.55` |
| `KE% / Arg%` (Catcher) | `22.12% / 6.73%` (`7 Arg`) | `17.58% / 6.59%` (`6 Arg`) | `16.48% / 1.10%` (`1 Arg`) | `22.37% / 2.63%` (`2 Arg`) |
| `His` pos (1-idx, C / T) | `1` (`H13`) / `0` | `1` (`H33`) / `0` | `2` (`H8, H10`) / `0` | `2` (`H22, H45`) / `0` |
| `Cys / N-glycan / Furin` | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) | `0 / 0 / 0` (both) |
| `NG / NS / DG / DS` (C / T) | `0 / 0 / 0 / 0` (both) | `C: NG@28,80; DS@10,67` · `T: 0` | `C: NG@29` · `T: 0` | `C: NS@11` · `T: DS@2` |
| `Dibasic` & `ToxSyn` flag | `C: KR@28,RR@48; T: KK@12` · `False` | `C: KK@5,RK@54; T: 0` · `False` | `0 / 0` · **`True`** (`Arg 1.10% < 1.5%`) | `0 / 0` · `False` |
| **FTO Catcher `eff_id` (`64` pat)** | **`33.33%`** (`SnoopTag`, cross-role); **`32.20%`** same-role (`SpyStapler`); `0` Markush | **`33.33%`** (`SnoopTag`, cross-role); **`32.20%`** same-role (`SpyStapler`); `0` Markush *(EU `EP2534484B1` Cl.1–2)* | **`34.07%`** (`SilkCatcher_8BDW`); `0` Markush *(EU `EP2534484B1` Cl.1–2)* | **`32.89%`** (`ReverseCatcher`); `0` Markush *(EU `EP2534484B1` Cl.1–2)* |
| **FTO Tag `eff_id` (`64` pat)** | **`42.86%`** (`SilkCatcher_8BDW`, `uq=42.86%`); `0` Markush | **`50.00%`** cross-role (`Snoop/Sdy/R2Catcher`, `uq=28.57%`); **`42.86%`** same-role (`lp2578`; `35.71%` `R2Tag`); `0` Markush | **`42.86%`** (`Spy0128`, `uq=28.57%`); `0` Markush | **`50.00%`** (`R2Tag`, `g_b62/loc=50%`, `uq=28.57%`); `0` Markush |

---

## 2. Stage-1A `v2.1` Metrics (`*_stage1a_v21.json` + 15-Model AF3 `af3_preds/`)

| Metric | `L104_216_M23L_T5V_tL14Q` | `E6MHV8_500` | `A0A133XWA0_1096` | `A0A2S0L6E8` |
| --- | --- | --- | --- | --- |
| `holo_ipsae` (`mean / best / C2T_min`) | `0.8895 / 0.9007 / 0.3488` | `0.7806 / 0.7948 / 0.3030` | `0.5932 / 0.6184 / 0.1744` | `0.6591 / 0.7417 / 0.1603` |
| `holo_ipTM` (`15`-model `mean [min,max]`) | `0.9000 [0.89, 0.91]` | `0.8300 [0.81, 0.84]` | `0.8053 [0.78, 0.82]` | `0.8033 [0.74, 0.83]` |
| `d(NZ,CG)` `15`-model (`mean [min,max] Å`) | `2.959 [2.878, 3.046]` | `2.860 [2.799, 2.902]` | `2.733 [2.507, 2.801]` | `2.735 [2.095, 3.230]` |
| `scr_ipsae` (`mean / best`) | `0.0314 / 0.0983` | `0.0296 / 0.0902` | `0.0342 / 0.0872` | `0.0454 / 0.1280` |
| `apo2x` (`ipSAE_best / ipTM_best`) | `0.0000 / 0.26` | `0.0728 / 0.52` | `0.0107 / 0.35` | `0.1629 / 0.52` |
| `apo1x pTM` (`mean / med [min,max]`) | `0.7073 / 0.71 [0.70, 0.73]` | `0.8040 / 0.80 [0.80, 0.81]` | `0.8300 / 0.83 [0.83, 0.83]` | `0.7987 / 0.80 [0.79, 0.80]` |
| `p0b` (`ok / n_pass / dgap_med / wHB / bbHB`) | `False / 0/15 / -0.708 / 0.0 / 47.0` | `True / 12/15 / +0.026 / 0.0 / 15.0` | `True / 15/15 / -0.167 / 0.0 / 19.0` | `False / 0/15 / +0.043 / 0.0 / 14.0` |
| `exit_cone_deg` (`min_term N/C Å`) | `126.59°` (`10.949 / 9.806`) | `88.10°` (`9.599 / 12.719`) | `95.64°` (`7.411 / 8.800`) | `84.66°` (`10.853 / 10.196`) |
| `Rosetta` (`ros_dG / pack / sc / dens`) | `-69.447 / 0.6267 / 0.7610 / -3.280` | `-74.247 / 0.6813 / 0.7927 / -3.357` | `-67.287 / 0.7310 / 0.7570 / -3.137` | `-59.724 / 0.6410 / 0.7687 / -3.254` |
| `PROPKA3` (`pKa_Lys / pk_acid / dpka`) | `10.900 / 9.996 / 0.904` (`low=3.984`) | `7.703 / 5.884 / 1.819` | `7.355 / 5.921 / 1.434` | `7.795 / 5.444 / 2.351` |
| `PROPKA3` (`cycA / intA / pk_ok`) | `0.440 / 8.240 / True` | `NaN / NaN / False` | `NaN / NaN / False` | `NaN / NaN / False` |
| `3D-RISM` `Nwat_4A_nz` (`ion / neut`) | `0.0345 / 0.0024` | `0.0000 / 0.0176` | `0.0000 / 0.0000` | `0.0000 / 0.0000` |
| `AIMNet2` (`am_ok / dE_PT / d_ek / d_ehk`) | `True / 0.834 / 3.802 / 3.616` | `True / -4.115 / 4.443 / 4.391` | `True / -3.292 / 4.584 / 6.565` | `True / -14.919 / 5.056 / 4.399` |
| `A3D_noncleft_max` / `CamSol_min7` | `0.1273 / -0.5929` (`camsol_warn=True`) | `0.0545 / -0.3286` | `0.1806 / -0.3214` | `-0.0041 / -0.3000` |

---

## 3. Multi-Host (`4/4`: `sfGFP_N/C + MBP_N/C`) & Dimeric `1HZH IgG1 Fc [H+K]`

*(Multi-host per-seed `d_min(NZ,CG)`, `tag_ipSAE`, `nontag_ipSAE` evaluated via `score_hosts_and_fc.py` [`score_host_cif` + `min_nz_cg_tag`] directly over all `15` models in `multihost_atomic_rescue_2026-12-18/af3_preds/` & `natsplit_batch3_af3_2026-12-18/af3_preds/`; Fc dimer verbatim from `igg1_fc_dimer_scored.json`.)*

| Host Context | `L104_216_M23L_T5V_tL14Q` (`_L14Q`) | `E6MHV8_500` | `A0A133XWA0_1096` | `A0A2S0L6E8` |
| --- | --- | --- | --- | --- |
| **`sfGFP_N`** (`d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `max_nontag`) | `10.246 / 2.700 / 2.732`; `0.000 / 0.263 / 0.309`; `nontag=0.000` (`rmsd=1.247, disp=4.982, hij=0`) | `2.298 / 2.338 / 2.342`; `0.257 / 0.235 / 0.274`; `nontag=0.000` (`rmsd=0.856, disp=4.684, hij=0`) | `2.393 / 2.405 / 2.371`; `0.387 / 0.350 / 0.463`; `nontag=0.000` (`rmsd=0.915, disp=5.617, hij=0`) | `2.266 / 2.163 / 2.177`; `0.486 / 0.461 / 0.477`; `nontag=0.000` (`rmsd=1.594, disp=5.353, hij=1`) |
| **`sfGFP_C`** (`d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `max_nontag`) | `2.750 / 9.831 / 2.783`; `0.491 / 0.016 / 0.496`; `nontag=0.000` (`rmsd=0.839, disp=1.137, hij=0`) | `2.353 / 2.422 / 2.464`; `0.213 / 0.227 / 0.276`; `nontag=0.000` (`rmsd=0.889, disp=4.488, hij=0`) | `2.375 / 2.366 / 2.376`; `0.225 / 0.303 / 0.279`; `nontag=0.000` (`rmsd=1.279, disp=12.010, hij=0`) | `2.216 / 2.141 / 2.240`; `0.208 / 0.217 / 0.200`; `nontag=0.000` (`rmsd=0.848, disp=1.094, hij=0`) |
| **`MBP_N`** (`d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `max_nontag`) | `2.695 / 2.709 / 2.689`; `0.432 / 0.286 / 0.311`; `nontag=0.000` (`rmsd=3.383, disp=8.090, hij=0`) | `2.318 / 2.071 / 2.039`; `0.310 / 0.244 / 0.367`; `nontag=0.000` (`rmsd=3.705, disp=8.597, hij=2`) | `2.366 / 2.387 / 2.383`; `0.379 / 0.348 / 0.323`; `nontag=0.000` (`rmsd=3.537, disp=8.382, hij=0`) | `2.174 / 2.126 / 2.279`; `0.337 / 0.263 / 0.342`; `nontag=0.000` (`rmsd=3.519, disp=8.435, hij=1`) |
| **`MBP_C`** (`d(NZ,CG)` s101/202/303; `tag_ipSAE` s101/202/303; `max_nontag`) | `2.741 / 2.738 / 2.730`; `0.387 / 0.273 / 0.232`; `nontag=0.000` (`rmsd=3.552, disp=2.672, hij=0`) | `2.409 / 2.323 / 2.378`; `0.356 / 0.249 / 0.328`; `nontag=0.000` (`rmsd=3.795, disp=2.734, hij=1`) | `2.455 / 2.394 / 2.548`; `0.282 / 0.303 / 0.258`; `nontag=0.000` (`rmsd=3.675, disp=3.462, hij=0`) | `2.210 / 2.216 / 2.104`; `0.357 / 0.264 / 0.213`; `nontag=0.0103` (`rmsd=4.072, disp=2.776, hij=0`) |
| **`1HZH IgG1 Fc [H+K]`** (`igg1_fc_dimer_scored.json`) | `pass_5pt=False` · `d=2.739` (`2.739/2.758/2.753`); `tag=0.400` (`0.257/0.376/0.400`); `nontag=0.000`; `rmsd=1.637, disp=1.882, hij=0, fc_rmsd=2.4265` | `pass_5pt=False` · `d=2.174` (`2.174/2.258/2.227`); `tag=0.195` (`0.192/0.195/0.160`); `nontag=0.000`; `rmsd=1.626, disp=6.099, hij=3, fc_rmsd=2.2435` | `pass_5pt=False` · `d=2.190` (`2.325/2.190/2.410`); `tag=0.126` (`0.126/0.018/0.106`); `nontag=0.000`; `rmsd=1.671, disp=1.494, hij=1, fc_rmsd=2.3579` | `pass_5pt=False` · `d=2.102` (`2.185/2.117/2.102`); `tag=0.054` (`0.015/0.010/0.054`); `nontag=0.000`; `rmsd=2.493, disp=3.067, hij=0, fc_rmsd=2.0317` |

*(Note: `rescue_multihost_5pt_results.tsv` reports 15-model means — e.g., `L104_216_M23L_T5V_L14Q__sfGFP_N` `tag_ipSAE_mean=0.1286, d_nz_cg_mean=7.05` because `seed-101` is undocked while `2/3` seeds dock cleanly at `2.700/2.732 Å`.)*

---

## 4. Stage-2 & Finalist Lock MD (`*_summary.json` on `work`)

| MD Run (`metrics`) | `L104_216_M23L_T5V_tL14Q` | `E6MHV8_500` | `A0A133XWA0_1096` | `A0A2S0L6E8` |
| --- | --- | --- | --- | --- |
| **`ti_2ns_rep1`** (`wat4 / d_glu_leave / hbTri / hbProt / core_rmsd`) | `0.0 / 3.067 / 0.975 / 0.0 / 0.931` (`max=1.044`, **PASS**) | `0.0 / 3.282 / 0.925 / 0.0 / 1.235` (`max=1.425`, **PASS**) | `0.0 / 3.007 / 1.000 / 0.0 / 1.148` (`max=1.416`, **PASS**) | `0.0 / 3.117 / 0.875 / 0.975 / 1.225` (`max=1.660`, **PASS**) |
| **`ti_2ns_rep2`** (`wat4 / d_glu_leave / hbTri / hbProt / core_rmsd`) | `0.0 / 3.108 / 0.925 / 0.0 / 0.951` (`max=1.101`, **PASS**) | `0.0 / 3.463 / 0.975 / 0.0 / 1.287` (`max=1.610`, **PASS**) | `0.0 / 3.256 / 1.000 / 0.0 / 1.158` (`max=1.791`, **PASS**) | `0.0 / 3.171 / 1.000 / 0.0 / 1.635` (`max=2.354`, **PASS**) |
| **`ti_2ns_rep3`** (`wat4 / d_glu_leave / hbTri / hbProt / core_rmsd`) | `MISSING / NOT YET RUN` (`2/2` pass) | `0.0 / 3.452 / 1.000 / 0.0 / 1.166` (`max=1.364`, **PASS**) | `MISSING / NOT YET RUN` (`2/2` pass) | `MISSING / NOT YET RUN` (`2/2` pass) |
| **`b1_holo_neut_10ns`** (`wat4 / d_nz_cg / d_glu_leave / hbTri / hbProt / p_ret / rmsd / triad_rmsf`) | `0.0 / 3.6331 / 2.734 / 0.845 / 0.0 / 1.000 / 0.946 / 0.5887` (`catcher=0.897`) | `0.020 / 3.7404 / 2.894 / 0.980 / 0.0 / 0.995 / 1.439 / 0.5971` (`catcher=1.169`) | `0.0 / 5.2217 / 3.226 / 0.975 / 0.0 / 0.990 / 1.392 / 0.6698` (`catcher=1.372`) | `0.025 / 3.7008 / 5.045 / 0.005 / 0.650 / 0.995 / 1.726 / 0.9073` (`catcher=1.381`, **`hbTri=0.005, d_leave=5.045`**) |
| **`apo_pH74_310K` `5 ns`** (`core_rmsd / max / d_EK`) | `1.269 / 1.571 / 2.808 Å` | `3.575 / 5.373 / 3.459 Å` (**FAIL** `>3.0`) | `1.657 / 2.449 / 2.868 Å` | `2.643 / 4.269 / 3.654 Å` |
| **`apo_pH74_350K` `5 ns`** (`core_rmsd / max / d_EK`) | `1.734 / 2.223 / 2.827 Å` | `5.453 / 8.553 / 3.166 Å` (**FAIL** `>3.5`) | `2.251 / 4.859 / 2.988 Å` | `2.957 / 4.099 / 3.407 Å` |
| **`apo_pH55_310K` `5 ns`** (`core_rmsd / max / d_EK`) | `1.825 / 2.594 / 2.981 Å` | `2.969 / 4.474 / 4.353 Å` | `1.720 / 2.354 / 2.773 Å` | `1.613 / 2.170 / 3.394 Å` |
| **`dyn_hyd_sasa` / `dyn_max_hyd_patch` / cleft-ext / `apo_50ns`** | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` | `MISSING / NOT YET RUN` |

---

## 5. Update Block — `Y66F_tox5_cN13Q + WT_Tag` (`ti_2ns_rep3` + Dimeric `1HZH IgG1 Fc [H+K]`)

- **Newly Completed `ti_2ns_rep3`** (`<DATA_ROOT>/peptide_tag/runs/y66f_tox5_cn13q_wt_tag_stage2_md_2026-12-18/Y66F_tox5_cN13Q_WT_Tag__ti_2ns_rep3/Y66F_tox5_cN13Q_WT_Tag__ti_2ns_rep3_summary.json`):
  - **`wat4 = 0.0`**, **`d_glu_leave = 2.776 Å`** (`p_glu_near_leave_3p3 = 0.975`, `3p5 = 1.0`), **`hb_triad = 1.000`**, **`hb_prot = 0.0`**, **`core_rmsd = 0.802 Å`** (`max = 0.901 Å`), `chiral = 1.0`, `d_nz_cg = 1.5254 Å`.
  - **Full `3/3` TI + `10 ns` Neutral Summary** (`y66f_tox5_cn13q_wt_tag_stage2_md_2026-12-18/`):
    - `ti_2ns_rep1`: `wat4=0.0, d_leave=2.762, hbTri=1.0, hbProt=0.0, rmsd=0.734` (**PASS**)
    - `ti_2ns_rep2`: `wat4=0.0, d_leave=2.830, hbTri=1.0, hbProt=0.0, rmsd=0.746` (**PASS**)
    - `ti_2ns_rep3`: `wat4=0.0, d_leave=2.776, hbTri=1.0, hbProt=0.0, rmsd=0.802` (**PASS**)
    - `b1_holo_neut_10ns_rep1`: `wat4=0.0, d_nz_cg=4.1932, d_leave=2.968, hbTri=0.810, hbProt=0.0, p_ret=1.000, rmsd=0.786` (`catcher=0.717`), `triad_rmsf=0.7329` (**PASS**)
- **Dimeric `1HZH IgG1 Fc [H+K]`** (`<DATA_ROOT>/peptide_tag/runs/mega113_af3_2026-12-18/stage1a_v21/igg1_fc_dimer_scored.json`, `Y66F_tox5_cN13Q__1HZH_Fc_dimer_HC_C`):
  - **`pass_5pt_core = False`** (`host_core_rmsd_A = 1.454 Å`, `max_strand_disp_A = 2.594 Å > 2.0`, `hijack_hbs = 0`, `nontag_ipSAE = 0.0`, `fc_dimer_rmsd_A = 2.4786 Å`).
  - **Per-seed docking (`1/3` docked):** `d_nz_cg_best = 2.592 Å` (`seed-101: 34.816 Å`, `seed-202: 32.074 Å`, `seed-303: 2.592 Å`); `tag_ipSAE = 0.381` (`seed-101: 0.0`, `seed-202: 0.0`, `seed-303: 0.381`).
