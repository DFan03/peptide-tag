# Tier 1 + Tier 2 Control Cross-Validation Implementation & Neon Dry-Test Spec (`peptide_tag`)

**Date:** `2026-12-15`  
**Author:** `Scientist` (`scientist-xvalspec`)  
**Target Repo:** `<HOME>/protein-design/peptide_tag/`  
**Upstream Authority:** [`unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md) · [`controls_v2_verified.json`](file://<HOME>/protein-design/peptide_tag/scripts/controls_v2/controls_v2_verified.json) · [`run_af3_controls_r2.py`](file://<HOME>/protein-design/peptide_tag/scripts/r2_calibration/run_af3_controls_r2.py) · [`run_chai1_controls_r2.py`](file://<HOME>/protein-design/peptide_tag/scripts/r2_calibration/run_chai1_controls_r2.py) · [`run_cloud_md_r2.py`](file://<HOME>/protein-design/peptide_tag/scripts/r2_calibration/run_cloud_md_r2.py) · [`build_ti_openmm.py`](file://<HOME>/protein-design/peptide_tag/scripts/r2_calibration/build_ti_openmm.py) · [`build_specD_partD1_inputs.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/build_specD_partD1_inputs.py)

---

## 0. Executive Summary & Pre-Flight Critical Fixes Caught on Disk

Before launching any GPU job, `Coder` MUST implement **6 concrete bug fixes** identified by inspecting the live codebase and disk state on `work` and `cloud`:

1. **Upgrade Panel `N = 21 → N = 22` by Adding `ctl_3phs` (`#22`):** Verified directly from RCSB `3PHS` (*S. agalactiae* GBS52 N2, Pröschel 2017 Table 1, **`100%` insoluble in *E. coli***, crystal `LINK K160:NZ–N256:CG = 1.329 Å`). Without `3PHS`, `Bad-Solubility` has only `n = 2` distinct Catchers (`3kptN`, `R2Catcher_WT`; min Mann–Whitney $p = 0.0256$, broken by a single tie). Adding `ctl_3phs` gives **`n = 3` distinct wet-lab insoluble/precipitating Catchers (`3kptN`, `3PHS`, `R2Catcher_WT`)** vs `11` soluble/low-yield unique Catchers (`min p = 0.0055`, `4.7×` better statistical power for `+3 min` Tier 1 and `+20 min` Tier 2).
2. **`run_cloud_md_r2.py` Bug #1 (`ctl_spy003_e77q`, `GLN` catalytic knockout):** `build_variants_list` currently applies `glu_var="GLH"` unconditionally → **crashes OpenMM `addHydrogens` on `GLN`**; furthermore, `compute_frame_metrics` treats `GLN.OE1` as a carboxylate acid → **falsely computes non-zero `p_shuttle`/`p_dual_reach` on a dead knockout!** Fix in §3.1.
3. **`run_cloud_md_r2.py` Bug #2 (`ctl_spy001_e77d`, `ASP` catalytic acid):** Passing `glu_var="GLH"` on `ASP` **crashes `addHydrogens`**. Must set `glu_var="ASH"` (neutral protonated Asp, 4H stoichiometry).
4. **`run_cloud_md_r2.py` Bug #3 (`ctl_lemon_dead` `Tag:A8` & `ctl_snoopjr_dogc_nonreactive` `Catcher:K12`):** Neither has an `ASP/ASN` electrophile (`CG/OD1/OD2`) → calling `precondition_ti_geometry`/`patch_system_for_ti` **crashes with `KeyError`**. Route both to **`NO_ELECTROPHILE` untethered `b1_holo` (`300 K`, `dt = 4.0 fs` HMR)**; force `p_shuttle = 0.0`, `p_dual_reach = 0.0`, `d_nz_cg_mean_A = nan` (ranked worst in AUROC), and measure physical `waters_4A_nz` around Lys `NZ`.
5. **`run_cloud_md_r2.py` Bug #4 (Replicate Collision & Missing Velocity Seed):** `b1_apo` ignores `--replicate` in `run_tag` (`SKIP` collision on reps 2–3!) and `setVelocitiesToTemperature(100.0*K)` passes **no explicit random seed**. Fix `run_tag` to include `_rep{replicate}` and pass deterministic per-replicate seeds to BOTH `integrator.setRandomNumberSeed(vel_seed)` and `setVelocitiesToTemperature(100.0*K, vel_seed)`.
6. **`run_chai1_controls_r2.py` Bug #5 (`shutil.rmtree(job_dir)`):** Existing `r2_chai1/preds/<jid>/` (`33` jobs × `seed=101`) would be **wiped** if rerun in place. Write new seeds into `preds/<jid>/seed-<seed>/` and read existing top-level `pred.model_idx_*.cif` as `seed-101`.

**Live Hardware Audit (`2026-12-15`):**
- **`work:0` (`A100-SXM4-80GB`):** `0%` utilized — ready immediately for Tier 1 AF3 (`~2.1 h`), then rolls straight into Tier 2 MD (`T+2.1 h`).
- **`cloud:0` & `cloud:1` (`2× RTX 4090`):** `0` compute processes running — ready immediately for parallel Chai-1 (`cloud:0`, `~1 h`) and Tier 2 MD (`cloud:1` at `T=0`, `cloud:0` at `T+1 h`).
- **`cloud:2` & `cloud:3`:** Actively running colleague `qianxi` GROMACS jobs (`gmx`). **HARD LAW: NEVER TOUCH `cloud:2,3` (`CUDA_VISIBLE_DEVICES=0` or `1` ONLY)!**
- **`Colab [pt-md-1]` (`colab_option1_pool.py --max-vms 2 --tiers G4,A100`):** Daemon active on `<WORKSTATION>`; queue Tier 2 Shard D onto `A100`/`G4` (`NEVER H100/T4/L4`).

---

## 1. Audited `N = 22` Unified Real Catcher/Tag Manifest (`controls_v3_unified.json`)

Freeze `<HOME>/protein-design/peptide_tag/scripts/controls_v3/controls_v3_unified.json` (and copy to `work:<DATA_ROOT>/peptide_tag/scripts/controls_v3/controls_v3_unified.json`). All `22` entries below were **programmatically verified 100%** for exact residue identity at every 1-based triad index (`Lys == K`, `Asx == asx_expected`, `Glu/Asp/Gln == glu_expected`). `ctl_9n2x_proxy` remains quarantined outside the `N = 22` statistical panel.

### 1.1 Master Verified Table (`5 Good` · `7 Mid` · `10 Bad` = `22` Pairs; `17` Unique Catchers)

| # | `control_id` | Tier | `L_c` / `L_t` | Catcher `sha12` | Verified Triad (1-based `c`=Catcher `A`, `t`=Tag `B`) | Oxyanion Donor (if crystal-verified) | TI Chem & `glu_var` | Wet-Lab Ground Truth (`log10_k2` for Spearman; Sol label) |
| :-: | :--- | :---: | :---: | :---: | :--- | :--- | :--- | :--- |
| 1 | `ctl_lemon` | **GOOD** | `116 / 14` | `d46b8ad56f9d` | `c:K34 – t:D8 – c:E80` | `c:E80` / `c:M69/Q` pocket (`Spy003`-like) | `TI_ASP_4H` (`GLH`) | `k2 > 5.5e5` (`5.90` rank); **Soluble** (`Tm 51–56→98–105 °C`) |
| 2 | `ctl_spy003` | **GOOD** | `116 / 16` | `6a27c2223635` | `c:K34 – t:D10 – c:E80` | `c:E80` (`4MLI`-type, no `<3.2 Å` bb NH) | `TI_ASP_4H` (`GLH`) | `k2 = 5.5e5` (`5.74`); **Soluble** (`>1 mM`); **Loop FAIL** (`Halo 0%`, `GFP-A 87`) |
| 3 | `ctl_spy001` | **GOOD** | `116 / 13` | `e1161711f93e` | `c:K34 – t:D7 – c:E80` | `c:E80` (`4MLI` `C:E77`) | `TI_ASP_4H` (`GLH`) | `k2 = 1.55e3` (`3.19`); **Soluble** (`>110 mg/mL`) |
| 4 | `ctl_spy001_dN1dC2` | **GOOD** | `84 / 13` | `1e9a52aab9cd` | `c:K11 – t:D7 – c:E57` | `c:E57` (`4MLS` `C:E77`) | `TI_ASP_4H` (`GLH`) | `k2 = 1.40e3` (`3.15`); **Soluble** (`9.1 kDa` core) |
| 5 | `ctl_dog` | **GOOD** | `107 / 23` | `5abcd9835921` | `c:K12 – t:N17 – c:E73` | `c:E73` / `c:H` (`2WW8`-type) | `TI_ASN_5H` (`GLH`) | `k2 = 760` (`2.88`); **Soluble** (`1.8 mM`); **Loop PASS** (`Halo 98%`, `GFP-A 1000`) |
| 6 | `ctl_snoop` | **MID** | `113 / 12` | `638b87684b28` | `t:K9 – c:N107 – c:E59` | `c:E59` (`2WW8`) | `TI_ASN_5H` (`GLH`) | `~200` qual `<Dog` (`2.30` ord; TMAO opt); **Soluble** |
| 7 | `ctl_snoopjr_snoopc` | **MID** | `113 / 12` | `638b87684b28` | `t:K9 – c:N107 – c:E59` | `c:E59` (`2WW8`) | `TI_ASN_5H` (`GLH`) | `~200` qual active (`2.30` ord); **Soluble** (shared Catcher `#6`) |
| 8 | `ctl_sdy_dang_short` | **MID** | `99 / 13` | `a1e34f3abbbd` | `c:K26 – t:D7 – c:E72` | `c:E72` (CnaB) | `TI_ASP_4H` (`GLH`) | `k2 = 75` (`1.88`; `73%` 40 min); **Soluble_low** (`~1 mg/L`) |
| 9 | `ctl_dog_r2c` | **MID** | `104 / 23` | `8c599f65fe18` | `c:K9 – t:N17 – c:E70` | `c:E70` (`2WW8`) | `TI_ASN_5H` (`GLH`) | `k2 = 30` (`1.48`); **Insol_Precip** (`0.6 mM`, shared Catcher `#19`) |
| 10 | `ctl_sdy_wt_short` | **MID** | `99 / 13` | `b48ce143a88c` | `c:K26 – t:D7 – c:E72` | `c:E72` (CnaB, steric `I34`) | `TI_ASP_4H` (`GLH`) | `~18` est (`1.26` ord; `30%` 40 min); **Soluble_low** (`~1 mg/L`) |
| 11 | `ctl_sdy_dang_long` | **MID** | `105 / 13` | `f19584d4101e` | `c:K26 – t:D7 – c:E72` | `c:E72` (CnaB, `β9 TLIVGD` autoinhib) | `TI_ASP_4H` (`GLH`) | `~15` est (`1.18` ord; `26%` 40 min); **Soluble_low** (`~1 mg/L`) |
| 12 | `ctl_spy001_sdytag` | **MID** | `116 / 13` | `e1161711f93e` | `c:K34 – t:D7 – c:E80` | `c:E80` (rim `E34–D119` clash) | `TI_ASP_4H` (`GLH`) | `k2 = 1.0` (`0.00`; `7%` 40 min); **Soluble** (shared Catcher `#3`) |
| 13 | `ctl_spy001_e77d` | **BAD (Cat)** | `116 / 13` | `deab65f4aa3d` | `c:K34 – t:D7 – c:D80` | `c:D80` (`-1 CH2` shuttle break) | `TI_ASP_4H` (**`ASH`**) | `<0.1` trace 24 h (`-1.50` ord); **Soluble** |
| 14 | `ctl_spy003_e77q` | **BAD (Cat)** | `116 / 16` | `e9ba0df19585` | `c:K34 – t:D10 – c:Q80` | `NONE` (`Q80` amide knockout) | `TI_ASP_4H` (**`None`** / `GLN`) | `0%` covalent (`-3.00` ord; binds non-cov); **Soluble** |
| 15 | `ctl_spy001_f75v_f92a_i3y` | **BAD (Cat)** | `116 / 13` | `b2338cc88f0b` | `c:K34 – t:D7 – c:E80` | `c:E80` (cavity waterflood) | `TI_ASP_4H` (`GLH`) | `~0.1` (`14%` 5 h 4 °C, `0%` 30 µM; `-1.00`); **Soluble** |
| 16 | `ctl_dnipb2_split` | **BAD (Cat)** | `128 / 27` | `5692b32c307e` | `c:K53 – t:N20 – c:E89` | `c:E89` (`9MXX`) | `TI_ASN_5H` (`GLH`) | `k2 ~ 0.1` (`-1.00`, TMAO only; `~0%` PBS); **Soluble** (intact) |
| 17 | `ctl_dnipb1_split` | **BAD (Cat)** | `88 / 23` | `652bc5644c70` | `c:K35 – t:N16 – c:E62` | `c:E62` (`9MXW`, under-stabilized) | `TI_ASN_5H` (`GLH`) | `0%` split yield (`-3.00`); **Soluble** (intact) |
| 18 | `ctl_lemon_dead` | **BAD (Cat)** | `116 / 14` | `d46b8ad56f9d` | `c:K34 – t:A8 – c:E80` | `NONE` (`M115P/D117A` null) | **`NO_ELECTROPHILE`** | `0%` binding & cov (`-3.00`); **Soluble** (shared Catcher `#1`) |
| 19 | `ctl_r2` | **BAD (Sol/Cat)** | `104 / 23` | `8c599f65fe18` | `c:K9 – t:N17 – c:E70` | `c:E70` (`2WW8`) | `TI_ASN_5H` (`GLH`) | `k2 = 3.0` (`0.48`); **Insol_Precip** (`0.6 mM`, `4 mg/L`) |
| 20 | `ctl_3kptN` | **BAD (Sol)** | `92 / 15` | `6e3fefbf3478` | `c:K11 – t:N8 – c:E60` | `c:E60` (`3KPT`) | `TI_ASN_5H` (`GLH`) | `0%` (unfolded apo; `-3.00`); **`100%` Insoluble** |
| 21 | `ctl_snoopjr_dogc_nonreactive` | **BAD (Cross)** | `107 / 12` | `5abcd9835921` | `t:K9 – c:K12 – c:E73` | `NONE` (wrong N-strand clash) | **`NO_ELECTROPHILE`** | `0%` non-cognate (`-3.00`); **Soluble** (shared Catcher `#5`) |
| 22 | `ctl_3phs` *(NEW `#22`)* | **BAD (Sol)** | `94 / 16` | `compute_on_build` | `c:K9 – t:N9 – c:E75` | **`c:T78 OG1`** (`2.93 Å` to `N256:OD1` in `3PHS`) | `TI_ASN_5H` (`GLH`) | `0%` (insol apo; `-3.00`); **`100%` Insoluble** (Pröschel 2017 Table 1) |

### 1.2 Verbatim Sequences for Derived/Added Entries (`#4, #12, #14, #15, #22`)

*(All other 17 entries copy verbatim from `controls_v2_verified.json`.)*
- **`ctl_spy001_dN1dC2` (`84 / 13`):** Catcher = `EDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG`, Tag = `AHIVMVDAYKPTK`
- **`ctl_spy001_sdytag` (`116 / 13`):** Catcher = `ctl_spy001` Catcher, Tag = `DPIVMIDNDKPIT`
- **`ctl_spy003_e77q` (`116 / 16`):** Catcher = `GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVQTAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT`, Tag = `RGVPHIVMVDAYKRYK`
- **`ctl_spy001_f75v_f92a_i3y` (`116 / 13`):** Catcher = `ctl_spy001` Catcher with `0-based[77]='V'` (`F75V`) and `0-based[94]='A'` (`F92A`), Tag = `AHYVMVDAYKPTK`
- **`ctl_3phs` (`94 / 16`, PDB `3PHS` Chain `A` `152–245` / `248–263`):**
  - Catcher (`94 aa`): `STGELDLLKVGVDGDTKKPLAGVVFELYEKNGRTPIRVKNGVHSQDIDAAKHLETDSSGHIRISGLIHGDYVLKEIETQSGYQIGQAETAVTIE`
  - Tag (`16 aa`): `KTVTVTIENKKVPTPK`

---

## 2. Tier 1 Executable Spec (`work:0` A100 + Parallel Chai-1 on `cloud:0`, `~2.1 h`, `N = 5` Seeds)

### 2.1 Zero-Recomputation Reuse & Exact Missing Job Matrix

#### A. AlphaFold 3 (`work:0` A100, Template-Free `templates: []`, `pairedMsa: ""`, `5` Seeds `[101, 202, 303, 404, 505]` × `5` Samples = `25` Models/Job)

All existing directories in `work:<DATA_ROOT>/peptide_tag/r2_af3/preds/` already contain **completed `seed-101` and `seed-202` (`10` samples each)**. **REUSE 100%** — assemble JSONs with `modelSeeds: [303, 404, 505]` for existing directories and `[101, 202, 303, 404, 505]` ONLY for missing directories (output into `<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/` with read-through symlinks to `r2_af3/preds/<dir>/seed-101_*` and `seed-202_*` so `r2_af3/` is never mutated!).

| Category | Existing on `work` (`2` seeds done → add `[303, 404, 505]`) | Missing (`0` seeds → run `[101, 202, 303, 404, 505]`) | New AF3 Seed-Runs | Est. A100 Time |
| :--- | :--- | :--- | :---: | :---: |
| **`holo` (`22` pairs)** | `18` pairs (`spy003, spy001, spy001_dN1dC2, spy001_e77d, spy001_f75v_f92a_i3y, spy001_sdytag, lemon, lemon_dead, sdy_dC6, sdy_long, dog, r2, dog_r2c, snoop, snoopjr_snoopc, snoopjr_dogc_bad, dnipb1, dnipb2`) → `18 × 3 = 54` | `4` pairs (`ctl_3kptN`, `ctl_sdy_wt_short`, `ctl_spy003_e77q`, `ctl_3phs`) → `4 × 5 = 20` | **`74`** | `~17 min` |
| **`apo1x` (`17` unique Catchers)** | `11` Catchers (`spy003, spy001_dN1dC2, lemon, dog, r2, snoop, sdy_dC6, sdy_long, 3kptN, dnipb1, dnipb2`) → `11 × 3 = 33` | `6` Catchers (`spy001, spy001_e77d, spy001_f75v_f92a, spy003_e77q, sdy_wt_short, 3phs`) → `6 × 5 = 30` | **`63`** | `~11 min` |
| **`apo2x` (`17` unique Catchers)** | Same `11` Catchers (`af3_apo2x_*`) → `11 × 3 = 33` | Same `6` Catchers → `6 × 5 = 30` | **`63`** | `~19 min` |
| **Host Loop Top-Up (`8` jobs)** | `8` jobs (`HaloTag7SS` & `sfGFP_LoopA` × `spy003, dog, snoop, snoopjr_snoopc`) → `8 × 3 = 24` | `0` | **`24`** | `~16 min` |
| **New Chimeric Host-Context (`33` jobs, `3` seeds `[101, 202, 303]`)** | `0` | `6` anchors (`spy003, dog, lemon, snoop, spy001, r2`) × `4` contexts (`sfGFP_N`, `sfGFP_C`, `MBP_N`, `sfGFP_172`) = `24` jobs; **PLUS `HaloTag7SS` + `sfGFP_LoopA`** on `lemon` (`2` jobs); **PLUS 2-chain dimeric `1HZH` Fc (`H+K`)** at `CH3_S428` (`4` jobs: `spy003, dog, lemon, snoop`) & `HC_C` (`3` jobs: `spy003, dog, lemon`) = `33` jobs × `3` seeds | **`99`** | `~66 min` |
| **TOTAL AF3 TIER 1 (`work:0`)** | `48` existing dirs reused (`480` models) | — | **`323` seed-runs** (`1,615` new models) | **`~2.15 h`** |

#### B. Chai-1 Single-Sequence Orthogonal Check (`cloud:0` RTX 4090, Parallel with AF3, `5` Seeds `[101, 202, 303, 404, 505]`)

Reuse all `33` completed `seed-101` jobs in `cloud:<DATA_ROOT>/peptide_tag/r2_chai1/preds/` (`165` models, read-only!). Write all new seed outputs to `<DATA_ROOT>/peptide_tag/xval_tier1/chai1_preds/<jid>/seed-<seed>/` using `<DATA_ROOT>/miniforge3/envs/chai1/bin/python` (`CUDA_VISIBLE_DEVICES=0`, `use_msa_server=False`, `use_templates_server=False`, `use_esm_embeddings=True`, `num_diffn_samples=5`).
- **Scope (`60` jobs = `22 holo` + `17 unique apo1x` + `17 unique apo2x` + `4` LoopA/Halo `spy003`/`dog`):**
  - Top-up `33` existing jobs by `+4` seeds (`202, 303, 404, 505`) = `132` seed-runs.
  - Run `27` missing jobs (`9 holo`, `8 apo1x`, `10 apo2x` — note: standardize `snoop` apo on full `113-aa` manifest `catcher_seq`!) × `5` seeds = `135` seed-runs.
  - **Total Chai-1:** `267` seed-runs × `~14 s` on `cloud:0` RTX 4090 = **`~62 min` wall-clock** (runs in parallel with AF3 on `work:0`, adding **`0 min`** to critical path; sync `summary_chai1_xval.tsv` back to `work`!).

### 2.2 Exact Cached MSA Paths on `work` & Pre-AF3 `n_msa >= 400` Guard

**Only `4` new `jackhmmer` MSAs are needed (`< 2 min` total on `work` CPU with `--jackhmmer_n_cpu 8`):**
1. `ctl_sdy_wt_short` (`99 aa`, `sha=b48ce143a88c`)
2. `ctl_spy003_e77q` (`116 aa`, `sha=e9ba0df19585`)
3. `ctl_3phs` (`94 aa`, `3PHS 152–245`)
4. `WT_MBP_370` (`1ANF` Chain `A` `1–370`, `370 aa`, `sha=feb621d3b9bc`, starts `KIEEGKLVIWINGDKGYNGLAEVGKKFEKD...ASGRQTVDEALKDAQTRITK` — download `1ANF.pdb` into `<DATA_ROOT>/peptide_tag/reference/structures/1ANF.pdb` once!)

**Verified Existing Cached WT Host MSAs on `work` (`0 s` jackhmmer — use directly for `build_chimeric_a3m`):**
- **`WT_SFGFP_238`** (`238 aa`, `n_msa = 463`): `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/0731bc3a3850/msa_0731bc3a3850/msa_0731bc3a3850_data.json`
- **`WT_HALO_295`** (`295 aa`, `n_msa = 19,729`): `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/009ba7367e11/msa_009ba7367e11/msa_009ba7367e11_data.json`
- **`WT_1HZH_FC_217`** (`217 aa`, `n_msa = 8,971`): `<DATA_ROOT>/peptide_tag/wave5c_v52/msa_cache/daa5d68ca6cf/msa_daa5d68ca6cf/msa_daa5d68ca6cf_data.json`
- **`WT_1HZH_FC_214` (Partner Chain `K`, `214 aa`):** Exact N-terminal `214-aa` prefix of `WT_1HZH_FC_217` (`A244–S475`, missing only `PGK` C-term); build its MSA in `0 s` via `build_chimeric_a3m` slicing columns `0..214` from `WT_1HZH_FC_217` (`n_msa = 8,971`)!
- **All `14` other unique Catcher MSAs:** Directly in `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/<sha12>/msa_<sha12>/msa_<sha12>_data.json` (`n_msa = 2,340–11,320` for natural Catchers; `292` for *de novo* `dnIPB-1`; `390` for *de novo* `dnIPB-2`).

**Hard Pre-AF3 Guard (Abort Before GPU Launch if Violated):**
- Every chimeric host chain (`sfGFP`, `MBP`, `HaloTag7SS`, `1HZH Fc H`, `1HZH Fc K`) MUST satisfy **`count_a3m_seqs(unpairedMsa) >= 400`** AND exact sequence match (`query_seq == chain_seq`, zero unaligned length mismatch).
- Every natural Catcher chain MUST satisfy **`count_a3m_seqs(unpairedMsa) >= 400`**.
- **Explicit *De Novo* Split Whitelist:** `ctl_dnipb1_split` (`n_msa >= 200`, measured `292`) and `ctl_dnipb2_split` (`n_msa >= 300`, measured `390`) are *de novo* Tezcan proteins — assert their exact cached depths (`292` and `390`) instead of crashing on `>= 400`.
- All short Tag chains (`12–27 aa`) use `unpairedMsa = ""`, `pairedMsa = ""`, `templates = []` (matching `r2_af3`).

### 2.3 Exact Chimeric Host-Fusion Constructs & Mandatory 5 Hard Local Host-Integrity Gates

| Host Context | Chain(s) in AF3 JSON | Reference Crystal | Exact Host Insertion / Fusion Rule |
| :--- | :--- | :--- | :--- |
| **`sfGFP_N`** | `A = Catcher`, `B = Tag + GGGGS + WT_SFGFP_238` | `2B3P` (`A`) | Tag at N-term, `5-aa` `GGGGS` spacer; `flanking_CA_gap` = N/A (terminal) |
| **`sfGFP_C`** | `A = Catcher`, `B = WT_SFGFP_238 + GGGGS + Tag` | `2B3P` (`A`) | Tag at C-term, `5-aa` `GGGGS` spacer; `flanking_CA_gap` = N/A (terminal) |
| **`MBP_N`** | `A = Catcher`, `B = Tag + GGGGS + WT_MBP_370` | `1ANF` (`A`) | Tag at N-term, `5-aa` `GGGGS` spacer (`MBP` `370 aa`) |
| **`sfGFP_172`** | `A = Catcher`, `B = WT_SFGFP_238[:172] + GGGGS + Tag + GGGGS + WT_SFGFP_238[172:]` | `2B3P` (`A`) | Internal loop `E172–D173`; flanks = `172` & `173` |
| **`sfGFP_LoopA`** | `A = Catcher`, `B = SFGFP_LOOPA_PREFIX + Tag + SFGFP_LOOPA_SUFFIX` | `2B3P` (`A`) | Keeble 2022 LoopA (`D22–N23`, `GGGGS` flanks) |
| **`HaloTag7SS`** | `A = Catcher`, `B = HALOTAG7SS_PREFIX + Tag + HALOTAG7SS_SUFFIX` | `5Y2Y` (`A`) | Keeble 2022 (`D139–E140`, `GSGSGS` flanks) |
| **`1HZH_Fc_dimer_CH3_S428`** | **`A = Catcher`, `B = WT_1HZH_FC_217[:170] + GGGGS + Tag + GGGGS + WT_1HZH_FC_217[170:]`, `C = WT_1HZH_FC_214`** | **`1HZH` (`H+K` + glycans `A+B`)** | **Mandatory 2-chain Fc homodimer!** Align `(B_host + C → 1HZH H+K)` |
| **`1HZH_Fc_dimer_HC_C`** | **`A = Catcher`, `B = WT_1HZH_FC_217 + GGGGS + Tag`, `C = WT_1HZH_FC_214`** | **`1HZH` (`H+K` + glycans `A+B`)** | **Mandatory 2-chain Fc homodimer!** Align `(B_host + C → 1HZH H+K)` |

**Mandatory Scoring Gates on EVERY Host-Context Sample (`score_xval_tier1.py`, ALL 5 + Dimeric Fc Enforced):**
1. **`host_core_rmsd_A <= 1.5 Å`:** `_nw_align_pairs` Kabsch Cα RMSD of host core (excluding inserted Tag + spacers + `±2` aa junction residues) vs WT crystal (`2B3P`, `1ANF`, `5Y2Y`, `1HZH H`).
2. **`max_host_strand_CA_disp_A <= 2.0 Å`:** After global host-core alignment, max per-residue Cα displacement across the `8` host residues immediately N-ward (`ins_lo - 10 .. ins_lo - 3`) and `8` residues C-ward (`ins_hi + 3 .. ins_hi + 10`) of the insertion site (or terminal `8` residues for N/C fusions).
3. **`flanking_CA_gap_A <= 7.5 Å`:** Euclidean Cα–Cα distance between host anchor `ins_lo - 1` (last native host residue before N-spacer) and `ins_hi + 1` (first native host residue after C-spacer) for all internal loops (`sfGFP_172`, `sfGFP_LoopA`, `HaloTag7SS`, `1HZH_CH3_S428`).
4. **`native_HB_retention >= 0.90` (`>= 90%`):** Compute exact Kabsch–Sander (`E < -0.5 kcal/mol`) backbone H-bonds in the reference crystal involving any residue within `12 Å` (Cα) of the insertion site (local secondary-structure shell); measure fraction preserved in the AF3 model.
5. **`host_tail_hijack_hbs == 0` AND `nontag_ipSAE <= 0.05` AND `host_heavy_clashes_2p2A == 0`:** Count inter-chain Kabsch–Sander backbone H-bonds between Catcher (`A`) and any non-Tag host residue (`B_host` or `C`) → MUST be `0`; compute `nontag_ipSAE` (Dunbrack `10 Å` PAE cutoff restricted to `A × B_host` and `A × C`) → `<= 0.05`; heavy-atom clashes `< 2.2 Å` between `A` and `B_host` → `0`.
6. **Dimeric `1HZH` Fc Extras (`1HZH_Fc_dimer_*` ONLY):**
   - `fc_dimer_rmsd_A <= 2.5 Å` (joint Kabsch Cα RMSD of `B_host + C` onto `1HZH H+K`).
   - `partner_K_clashes_2p2A == 0` (heavy atoms of Catcher `A` + Tag insert vs partner chain `C` `< 2.2 Å`).
   - `glycan_AB_clashes_2p2A == 0` (after superimposing `B_host + C → 1HZH H+K`, heavy atoms of Catcher `A` + Tag vs crystal `1HZH` `HETATM` N297 glycan chains `A` & `B` `< 2.2 Å`).

**Mandatory Tier 1 `apo2x` Metrics (`holo`/`apo1x`/`apo2x` summary TSV):**
- `holo`: `ipSAE`, `ipTM`, `pTM`, `min_pae_inter`, `d_nz_cg_A`, `d_glu_lys_A`, `d_glu_asx_A`, `burgi_dunitz_deg`, `tag_d_nc_A`.
- `apo1x`: `apo_pTM`, `apo_mean_pLDDT`, `apo_core_pLDDT`, `apo_Rg_CA_A`, `apo_vs_holo_core_rmsd_A` (backbone drift of Catcher from holo to apo — catches `3kptN` / `3PHS` / `dnIPB-1` apo collapse!).
- `apo2x`: `apo2x_ipSAE`, `apo2x_ipTM`, `ipsae_margin = holo_ipSAE - apo2x_ipSAE`, `Rg_ratio = apo2x_chain_Rg / apo1x_Rg`, **`domain_swap_flag = (Rg_ratio > 1.10) & (apo2x_ipSAE >= 0.20)`** (conditioned flag per unified plan!).

### 2.4 Neon Real-Artifact Dry Tests for Tier 1 (`T1.1–T1.3`) — MUST PASS BEFORE GPU LAUNCH

`Coder` MUST run `dry_tests_xval_tier1.py` on `work` and paste raw measured outputs before launching production AF3/Chai-1:

- **`T1.1` (Manifest, SHA, & MSA-Depth Guard on Real `work` Caches — CPU, `< 10 s`):**
  - Load `controls_v3_unified.json` and assert: `len == 22`, `17` unique Catchers, `0` occurrence of `ctl_9n2x_proxy`, exact `1-based` residue identity check (`K`, `D/N/A/K`, `E/D/Q`) passes on `22/22`.
  - Assemble all `323` AF3 JSONs (`--dry-assemble-only`): assert `n_msa >= 400` on `100%` of chimeric host chains (`WT_SFGFP_238=463`, `WT_HALO_295=19729`, `WT_1HZH_FC_217=8971`, `WT_1HZH_FC_214=8971`, `WT_MBP_370>=400`) and `100%` of natural Catchers (`>= 400`), `dnIPB-1 == 292`, `dnIPB-2 == 390`, `templates == []`, `pairedMsa == ""`, and `0` existing `seed-101/202` runs duplicated!
- **`T1.2` (Real-CIF Positive & Negative Control Host-Integrity Gate Check — CPU, `< 15 s`):**
  - Run `score_xval_tier1.py` on **existing real AF3 CIFs on `work`**:
    - **Positive control:** `r2_af3/preds/af3_loop_halo_dog/seed-101_sample-0/..._model.cif` (`Dog` in `HaloTag7SS`) → assert finite `host_core_rmsd_A <= 1.5`, `max_host_strand_CA_disp_A <= 2.0`, `flanking_CA_gap_A <= 7.5`, `native_HB_retention >= 0.90`, `host_tail_hijack_hbs == 0`, `host_heavy_clashes_2p2A == 0`.
    - **Negative / distortion control:** `r2_af3/preds/af3_loop_halo_spy003/seed-101_sample-0/..._model.cif` (`Spy003` in `HaloTag7SS`) AND `option1/specD_partD1/tag_stem_af3/preds/az21_az18_qbal14__sfGFP_172_loop22/..._model.cif` (known unzipped `sfGFP-172` from PI visual audit!) → assert scorer **detects distortion** (`flanking_CA_gap_A > 7.5` OR `max_host_strand_CA_disp_A > 2.0` OR `native_HB_retention < 0.90` OR `host_heavy_clashes > 0`) on at least one known-bad CIF (proving the 5 gates are non-trivial and catch real unzipping!).
- **`T1.3` (1-Seed Smoke GPU Test on Dimeric `1HZH` Fc + `ctl_3phs` — `work:0`, `~90 s`):**
  - Run `seed-101` ONLY (`1` seed × `5` samples) on `af3_host_1HZH_CH3_S428_dog` (`3` chains: `A=DogCatcher`, `B=tagged H`, `C=partner K`) and `af3_holo_3phs`.
  - Assert: `0` OOM/JAX error; `1HZH` Fc model has `3` chains (`len(A)=107`, `len(B)=250`, `len(C)=214`), `fc_dimer_rmsd_A <= 2.5 Å`, finite `partner_K_clashes_2p2A` and `glycan_AB_clashes_2p2A`; `af3_holo_3phs` parses `d_nz_cg_A < 6.0 Å` and `ipSAE > 0.50` (`3PHS` is an intact natural split whose failure is **apo unfolding/insolubility**, NOT holo complex failure!).

---

## 3. Tier 2 Executable Spec (`cloud:0,1` + `work:0` + `Colab [pt-md-1]`, `~6–8 h` Parallel)

### 3.1 Track 2A: Replicate `TI` Catalytic MD (`N = 3 × 5.0 ns` = `15 ns/control`, `300 K`, `dt = 1.5 fs`, `ff19SB + OPC + 150 mM NaCl`)

Create a clean wrapper `scripts/xval_tier2/run_tier2_md.py` (importing core OpenMM + TI builders from `run_cloud_md_r2.py` & `build_ti_openmm.py` without breaking legacy R2 scripts!) that implements ALL of the following exact physics & edge-case rules:

1. **Exact Variant & Protonation Routing by Control Chemistry:**
   - **`TI_ASP_4H` (`11` controls):** `lys_var = "LYN"`, `asx_var = "ASH"`, `glu_var` dispatched strictly by actual residue name at `glu_loc`:
     - `GLU` (`9` controls: `lemon, spy003, spy001, spy001_dN1dC2, sdy_dang_short, sdy_wt_short, sdy_dang_long, spy001_sdytag, spy001_f75v_f92a_i3y`) → `glu_var = "GLH"` (neutral protonated Glu).
     - **`ASP` (`ctl_spy001_e77d`)** → **`glu_var = "ASH"`** (neutral protonated Asp, 4H stoichiometry!).
     - **`GLN` (`ctl_spy003_e77q`)** → **`glu_var = None`** (neutral `GLN` amide — **DO NOT pass `"GLH"`!**).
   - **`TI_ASN_5H` (`9` controls):** `lys_var = "LYN"`, `asx_var = None` (`ASN`), `glu_var = "GLH"` (`dog, snoop, snoopjr_snoopc, dog_r2c, dnipb2_split, dnipb1_split, r2, 3kptN, 3phs`).
   - **`NO_ELECTROPHILE` (`2` controls: `ctl_lemon_dead` [`Tag:A8`] & `ctl_snoopjr_dogc_nonreactive` [`Catcher:K12`]):**
     - **NEVER call `canonicalize_ash_od1_od2`, `precondition_ti_geometry`, or `patch_system_for_ti`!**
     - Run untethered **`b1_holo` (`300 K`, `dt = 4.0 fs` with `4.0 amu` HMR, standard pH 7.4 protonation)** for `N = 3 × 5.0 ns` starting from Tier 1 AF3 best holo CIF.
     - Log `tag_aligned_rmsd_A`, `d_com_tag_catcher_A`, `n_inter_heavy_contacts_4p5A`, AND measure `waters_4A_nz` around the Lys `NZ` atom (`c:K34` for `lemon_dead`; `t:K9` for `snoopjr_dogc`).
     - Record **`p_shuttle = 0.0`**, **`p_dual_reach = 0.0`**, **`d_nz_cg_mean_A = nan`** (and `d_nz_cg_rank_A = 99.0` for AUROC ranking), **`ti_mode_status = "NO_ELECTROPHILE_UNTETHERED"`**.

2. **Exact Dead-Mutant Scoring Guard (`ctl_spy003_e77q` `GLN` & `d_nz_cg_t0 > 6.5 Å` Docking-Fail Guard):**
   - **In `precondition_ti_geometry` (`build_ti_openmm.py`):** When `glu_res.name == "GLN"`, `glu_ox_names` cleanly resolves to `["OE1"]` (already exists on `GLN`, zero crash!). Keep `OD1/OD2` canonicalization using `GLN.OE1` so `OD2-HD2` still points toward the `Q80` side-chain site physically.
   - **In `compute_frame_metrics` (`run_tier2_md.py`):**
     ```python
     glu_is_acid = triad.get("glu_res_name") in ("GLU", "GLH", "ASP", "ASH")
     if glu_is_acid and glu_o_idx:
         d_glu_hz = min(float(np.linalg.norm(pos_A[g] - pos_A[h])) for g in glu_o_idx for h in hz_idx)
         p_shuttle = 1.0 if (d_glu_hz <= 2.3 and d_glu_leave <= 3.2) else 0.0
         p_dual_reach = 1.0 if (d_glu_lys <= 3.3 and d_glu_leave <= 3.3) else 0.0
     else:
         # Non-acidic mutant (e.g., E77Q GLN): zero proton-shuttle competence!
         p_shuttle = 0.0
         p_dual_reach = 0.0
     ```
     Still record raw `d_glu_lys_A`, `d_glu_leave_A`, `waters_4A_nz`, `d_nz_cg_A`, `n_hb_od1_prot/triad/water` so we can verify `Q80` stays geometrically close while scoring **`p_shuttle = 0.0`** and **`p_dual_reach = 0.0`** cleanly!
   - **Pre-TI Docking Guard (`d_nz_cg_t0 > 6.5 Å`):** Before calling `precondition_ti_geometry`, measure `d_nz_cg_t0` on the best Tier 1 AF3 holo CIF (selected among all `25` models as highest `ipSAE` with minimum `d_nz_cg` tie-break). If `d_nz_cg_t0 > 6.5 Å` (e.g., splayed `ctl_dnipb1_split`), **DO NOT force a covalent bond across `> 6.5 Å`** — switch cleanly to `ti_mode_status = "DOCKING_FAIL_UNTETHERED"` (`b1_holo` `300 K`, `5.0 ns`), measure `waters_4A_nz` and `d_nz_cg_mean_A` freely, and force `p_shuttle = 0.0`, `p_dual_reach = 0.0`!

3. **Deterministic Replicate Seeds & Reuse of Completed `cloud` TI Runs:**
   - For every replicate `r ∈ {1, 2, 3}`: `vel_seed = 10000 + 1000 * r + (zlib.crc32(sys_name.encode()) % 997)`. Call BOTH `integrator.setRandomNumberSeed(vel_seed)` and `sim.context.setVelocitiesToTemperature(100.0 * unit.kelvin, vel_seed)`.
   - **Reuse `6` already-finished `20 ns` TI trajectories on `cloud:<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/`:**
     - `ti_4mli_4h_rep1/2` (`ctl_spy001`), `ti_dog_5h_rep1/2` (`ctl_dog`), `ti_snoop_5h_rep1/2` (`ctl_snoop`) → slice `0–5.0 ns` (`100` frames at `50 ps`) as `rep1` & `rep2` (and also report `20 ns` drift sensitivity!). Run **ONLY `rep3` (`5.0 ns`)** started from Tier 1 AF3 best holo CIF (simultaneously checking AF3-start vs crystal-start parity!).
   - **DO NOT reuse incomplete `ti_spy003_4h_rep1/2`** (`2.4 / 3.0 ns`, no `.done_*`) — run all `3` clean `5.0 ns` reps for `ctl_spy003` from Tier 1 AF3 best holo CIF!
   - **Total New Track 2A Trajectories:** `54` TI (`1.5 fs`, `5.0 ns`, `~0.50 h` each) + `6` untethered (`4.0 fs`, `5.0 ns`, `~0.18 h` each) = **`60` trajs (`~28.1 GPU-h`)**.

### 3.2 Track 2B: Replicate Short `Apo` Stability & Cleft MD (`N = 3 × 5.0 ns` @ `310 K` + `350 K`, `dt = 4.0 fs` HMR)

- **Scope:** All `17` unique Catchers (with **Phase 2B-Core = `14` distinct-fold Catchers** launched first, and `3` Spy point-mutant Catchers `spy001_e77d`, `spy001_f75v_f92a`, `spy003_e77q` queued in the tail).
- **Zero-Recomputation Reuse (`14` Finished Trajectories on `cloud:<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo/`):**
  - `spy001_dN1dC2`, `dog`, `r2`, `snoop`, `sdy_dC6`, `sdy_long`, `3kptN` ALREADY have completed `50 ns` (`310 K`) + `20 ns` (`350 K`) runs with `.done_*` markers!
  - Reuse all `14` as **`rep1`** (analyze `0–5.0 ns` slice for apples-to-apples `mean ± SD` across 3 reps, PLUS full `50 ns / 20 ns` stability check!).
  - Run **ONLY `rep2` & `rep3` (`5.0 ns`)** at `310 K` & `350 K` for those `7` Catchers (`28` trajs), PLUS all `3` reps (`310 K` & `350 K`) for the `7` remaining distinct-fold Catchers (`spy003, spy001, lemon, sdy_wt_short, dnipb1, dnipb2, 3phs` = `42` trajs) + `3` point-mutant Catchers at `310 K` (`9` trajs; `350 K` optional `9` trajs) = **`79` core trajs (`88` full) × `~0.18 h` = `14.2–15.8 GPU-h`**!
- **Mandatory Post-MD Dynamic Apo Analyzer (`scripts/xval_tier2/analyze_tier2_md.py`, CPU `< 2 s/traj`):**
  Reads `_solvated.pdb` + `.dcd` (`100` frames per `5.0 ns` at `50 ps`) and computes `mean ± SD` over `N = 3` replicates for:
  1. **Dynamic Surface / Solubility Metrics (head-to-head vs static Tier 0):** `dyn_hyd_sasa_per_res_A2` (mean & 90th-pct hydrophobic SASA/res across frames via Shrake–Rupley), `dyn_max_hyd_patch_A2`, `dyn_sap_rim` (solvent-exposed hydrophobic clustering around cleft rim), `delta_hyd_sasa_350_310` (hydrophobic core exposure upon heating `310→350 K` — targets `3kptN`, `3PHS`, `R2`!).
  2. **Dynamic Stability Metrics:** `core_rmsd_310K_A`, `core_rmsd_350K_A`, `delta_rmsd_350_310_A`, `core_ca_rmsf_310K_A`, `native_beta_hb_frac_310K` / `_350K` (Kabsch–Sander β-sheet retention).
  3. **Dynamic Cleft & Autoinhibition Metrics (targets `Sdy_long` vs `Sdy_dC6`!):**
     - `cleft_ca_rmsf_A`: Cα RMSF of residues within `8 Å` of the Tag binding groove (defined from Tier 1 holo reference).
     - `cleft_width_drift_A`: mean absolute shift of groove-wall Cα–Cα distance vs holo reference (`p_cleft_open`: fraction of frames within `±2.0 Å` of holo width AND zero tail occlusion).
     - **`p_tail_self_occlude`**: fraction of frames where any C-terminal tail residue (last `8` residues of Catcher) forms `>= 2` heavy-atom contacts (`< 4.5 Å`) with the catalytic Lys residue or cleft-floor hydrophobic residues (directly tests whether `Sdy_long` `TLIVGD` occludes its own groove in `5 ns` unbiased apo MD!).

### 3.3 Exact Multi-GPU Sharding Plan (`cloud:0`, `cloud:1`, `work:0`, `Colab [pt-md-1]` — `~6.5–8.0 h` Wall-Clock!)

**Zero-Overlap Sentinel Protocol:** Every single trajectory writes to `<run_root>/<run_tag>/` and atomically touches `.done_<run_tag>` ONLY after `_summary.json` is written and verified finite. Each GPU shard reads a static disjoint manifest (`shard_{cloud0,cloud1,work0,colab1}.json` — **zero shared tasks, zero race conditions!**). All completed `cloud` and `Colab` outputs MUST be synced back to permanent storage `work:<DATA_ROOT>/peptide_tag/xval_tier2/` (per Permanent Storage Policy).

| GPU Worker | Timeline & Device Guard | Assigned Disjoint Workload | Est. Wall-Clock |
| :--- | :--- | :--- | :---: |
| **`work:0` (`A100 80 GB`)** | `T = 0 → 2.15 h`: Tier 1 AF3 (`323` seeds).<br>`T = 2.15 → 8.0 h`: **Tier 2 Shard C** (`CUDA_VISIBLE_DEVICES=0`) | **Phase 1 (`0–2.15 h`):** All Tier 1 AF3 (`holo/apo1x/apo2x/host`).<br>**Phase 2 (`2.15–8.0 h`):** `10` TI trajectories (`ctl_3phs ×3`, `ctl_3kptN ×3`, `ctl_sdy_wt_short ×3`, `ctl_spy001 rep3`) [`~4.5 h`] + `9` Apo trajs (`3phs 310/350K ×3`, `sdy_wt_short 310K ×3`) [`~1.5 h`] | **`~8.1 h` total** |
| **`cloud:0` (`RTX 4090`)** | `T = 0 → 1.0 h`: Tier 1 Chai-1 (`267` seeds).<br>`T = 1.0 → 8.0 h`: **Tier 2 Shard A** (`CUDA_VISIBLE_DEVICES=0` **ONLY!**) | **Phase 1 (`0–1.0 h`):** All Tier 1 Chai-1 top-up (`267` seeds).<br>**Phase 2 (`1.0–8.0 h`):** `12` TI trajs (`ctl_spy003 ×3`, `ctl_spy003_e77q ×3`, `ctl_spy001_e77d ×3`, `ctl_lemon ×3`) [`~5.5 h`] + `9` Apo trajs (`spy003 310/350K ×3`, `lemon 310K ×3`) [`~1.5 h`] | **`~8.0 h` total** |
| **`cloud:1` (`RTX 4090`)** | `T = 0.25 → 8.0 h`: **Tier 2 Shard B** (`CUDA_VISIBLE_DEVICES=1` **ONLY!** — **NEVER touch `cloud:2,3`!**) | `14` TI trajs (`ctl_spy001_dN1dC2 ×3`, `ctl_spy001_f75v_f92a_i3y ×3`, `ctl_spy001_sdytag ×3`, `ctl_sdy_dang_short ×3`, `ctl_dog rep3`, `ctl_snoop rep3`) [`~6.4 h`] + `6` untethered (`ctl_lemon_dead ×3`, `ctl_snoopjr_dogc ×3`) [`~1.1 h`] | **`~7.5 h` total** |
| **`Colab [pt-md-1]` (`A100` / `G4` via `colab_option1_pool.py`)** | `T = 0.25 → 8.0 h`: **Tier 2 Shard D** (if `pt-md-2` opens, split Shard D in half → `~5.5 h`!) | `18` TI trajs (`ctl_sdy_dang_long ×3`, `ctl_snoopjr_snoopc ×3`, `ctl_dog_r2c ×3`, `ctl_r2 ×3`, `ctl_dnipb1_split ×3`, `ctl_dnipb2_split ×3`) [`~8.0 h` on 1× A100, or `~4.0 h` on 2× A100/G4] | **`~8.0 h` (1 VM) / `~4.5 h` (2 VMs)** |
| **Tail Queue (First Free GPU among `cloud:0,1`/`work:0`/`Colab`)** | `T = 6.5 → 9.0 h` (auto-drained) | Remaining `61` short `5 ns` Apo trajectories (`rep2,3` for `7` reused `gpu0_apo` Catchers = `28`, plus `spy001`, `dnipb1`, `dnipb2`, `lemon 350K`, `sdy_wt_short 350K`, and `3` point-mutant Catchers = `33`) [`~11 GPU-h` ÷ `4` GPUs = `~2.7 h`] | **`+2.5 h` parallel** |

*(Tip: Because `cloud:0,1` & `Colab` start Tier 2 immediately using existing `r2_af3` best holo CIFs for the `18` controls that ALREADY have `10` AF3 models on `work`, they do NOT even need to wait `2.15 h` for Tier 1 AF3 to finish! The `4` newly modeled controls — `ctl_3kptN`, `ctl_sdy_wt_short`, `ctl_spy003_e77q`, `ctl_3phs` — are scheduled on `work:0` and late `cloud:0` AFTER Tier 1 AF3 completes at `T+2.15 h`!)*

### 3.4 Neon Real-Artifact Dry Tests for Tier 2 (`T2.1–T2.3`) — MUST PASS BEFORE OVERNIGHT LAUNCH

`Coder` MUST execute these `3` real-artifact dry tests (`--dry-test --dry-steps 2000`, `~3 ps` production each, `< 3 min` total on `cloud:1` or `work:0`) and return raw JSON invariants BEFORE launching any Tier 2 shard:

- **`T2.1` (`ctl_spy003_e77q` `GLN` Mutant + `ctl_spy001_e77d` `ASP` Acid — TI Crash & Zero-Shuttle Verification):**
  - Run `ti_spy003_e77q` (`TI_ASP_4H`, `glu_res=GLN`, `glu_var=None`, built by mutating real `af3_holo_spy003` CIF `A:80 E→Q` via PDBFixer/SCWRL or Tier 1 `T1.3` CIF) AND `ti_spy001_e77d` (`TI_ASP_4H`, `glu_res=ASP`, `glu_var="ASH"`, real `r2_af3/preds/af3_holo_spy001_e77d` CIF).
  - **Hard Assertions:**
    1. Zero `KeyError`/`ValueError` in `Modeller.addHydrogens`, `precondition_ti_geometry`, or `patch_system_for_ti`.
    2. `abs(total_system_charge_e) < 1e-4`, `e_min_kj_mol < 0.0`, `max_cg_sp2_k == 0.0`, `1.48 <= d_nz_cg_mean_A <= 1.56`, `chiral_sign_match_frac == 1.0`.
    3. On **`ctl_spy003_e77q`**: **`mean_p_shuttle == 0.0` AND `mean_p_dual_reach == 0.0`** (strictly zero despite `d_glu_lys_A` & `d_glu_leave_A` being finite numeric values!).
    4. On **`ctl_spy001_e77d`**: `d_glu_lys_A` & `d_glu_leave_A` measured cleanly from `ASP` `OD1/OD2` (finite, non-NaN) and `mean_p_shuttle` computed without error.
- **`T2.2` (`ctl_lemon_dead` `NO_ELECTROPHILE` + `ctl_3phs` `TI_ASN_5H` — Edge-Chemistry Verification):**
  - Run `ctl_lemon_dead` (real `r2_af3/preds/af3_holo_lemon_dead` CIF) and `ctl_3phs` (real `T1.3` `af3_holo_3phs` CIF or `3PHS` split PDB).
  - **Hard Assertions:**
    1. `ctl_lemon_dead`: routes cleanly to `ti_mode_status == "NO_ELECTROPHILE_UNTETHERED"` (zero `patch_system_for_ti` call!), finishes finite `e_min < 0`, reports `mean_p_shuttle == 0.0`, `mean_p_dual_reach == 0.0`, `d_nz_cg_mean_A is None/NaN`, AND finite **`mean_waters_4A_nz > 0.0`**.
    2. `ctl_3phs`: builds `TI_ASN_5H` cleanly (`exc_delta == 24`, `total_system_charge_e == 0.0`, `1.48 <= d_nz_cg_mean_A <= 1.56`, `chiral_sign_match_frac == 1.0`, `e_min < 0`).
- **`T2.3` (Deterministic Replicate Seed Independence + Dynamic Apo Analyzer Check):**
  - Run `3kptN_apo_310K_rep2` and `3kptN_apo_310K_rep3` for `2,000` steps each (`--dry-test`) + run `analyze_tier2_md.py` on existing `cloud:<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo/sdy_long_apo_310K/` and `sdy_dC6_apo_310K/`.
  - **Hard Assertions:**
    1. `rep2` and `rep3` write to distinct directories (`..._rep2`, `..._rep3`), log distinct `vel_seed` integers (`vel_seed_2 != vel_seed_3`), and produce distinct non-identical trajectories (`|pe_rep2 - pe_rep3| > 1.0 kJ/mol`).
    2. `analyze_tier2_md.py` finishes in `< 5 s/traj` and outputs finite `dyn_hyd_sasa_per_res_A2`, `dyn_max_hyd_patch_A2`, `cleft_ca_rmsf_A`, `p_cleft_open`, and `p_tail_self_occlude` (`0.0 <= p <= 1.0`) for both `sdy_long` and `sdy_dC6`.

---

## 4. Statistical Decision Table (`AUROC`, `Spearman ρ`, `Mann–Whitney U p`, `Bootstrap 95% CI`)

Every metric across Tier 0, Tier 1, and Tier 2 MUST be evaluated by one unified statistical script (`scripts/xval_tier2/compute_xval_stats.py`) using **`N = 10,000` stratified bootstrap resamples** for 95% CIs, exact two-sided **Mann–Whitney $U$ $p$-values**, **Spearman $\rho$**, and **ROC-AUC** on the exact same `N = 22` panel (`17` unique Catchers for apo solubility, deduplicated to `14` distinct-fold Catchers so identical WT sequences are NEVER double-counted!).

### 4.1 Exact Ground-Truth Label Partitions (Zero Leakage, Zero Double-Counting)

| Benchmark Axis | Positive Class (`Y = 1`) | Negative Class (`Y = 0`) | Continuous / Ordinal Target (Spearman $\rho$) |
| :--- | :--- | :--- | :--- |
| **Axis 1A: Catalysis (Strict Active vs Bad)** | `5` Good (`lemon, spy003, spy001, spy001_dN1dC2, dog`) | `10` Bad (`e77d, e77q, f75v_f92a_i3y, dnipb2, dnipb1, lemon_dead, r2, 3kptN, snoopjr_dogc, 3phs`) | `log10_k2` across all `22` pairs (and strictly measured-`k2` subset `n = 11`: `lemon, spy003, spy001, spy001_dN1dC2, dog, sdy_dang_short, dog_r2c, r2, spy001_sdytag, dnipb2, dnipb1/e77q/lemon_dead`) |
| **Axis 1B: Catalysis (All Functional vs Dead/Slow)** | `12` Good + Mid (`#1–#12`) | `10` Bad (`#13–#22`) | Same `log10_k2` |
| **Axis 2: Catcher Solubility / Apo Foldability (Deduplicated Unique Catchers, `n = 14`)** | `11` Soluble / Low-yield distinct Catchers (`lemon, spy003, spy001, spy001_dN1dC2, dog, snoop, sdy_dang_short, sdy_wt_short, sdy_dang_long, dnipb1, dnipb2`) *(also report strict `>1 mM` `n = 6` vs `3` insol!)* | **`3` Wet-Lab Insoluble / Precipitating Catchers (`3kptN`, `3PHS`, `R2Catcher_WT`)** | Ordinal solubility tier (`3 = >1 mM`, `2 = ~1 mg/L soluble`, `0 = precip/100% insol`) |
| **Axis 3: Loop & Host-Integrity** | `Dog` (`HaloTag7SS 98%`, `sfGFP_LoopA 1000`) + Termini anchors (`Spy003/Dog/Lemon/Spy001` N/C `sfGFP` & `MBP`) | `Spy003` (`HaloTag7SS 0%`, `sfGFP_LoopA 87`) + distorted/clashing internal loops | Binary `PASS / FAIL` across `5` Hard Local Host-Integrity Gates |
| **Axis 4: Autoinhibition Contrast** | `ctl_sdy_dang_short` (`73%` 40 min) | `ctl_sdy_dang_long` (`26%` 40 min, `+TLIVGD`) | Matched-pair `Δmetric` (`mean ± SD` over `N = 3` reps / `5` seeds; Welch $t$-test $p < 0.05$) |

### 4.2 Hard Go / Demote / Kill Thresholds for Round 1 Gating & Tier 3 Trigger

| Tier & Candidate Metric Family | **SURVIVE AS HARD R1 GATE (GO)** | **SOFT / RANKING TIE-BREAKER ONLY (DEMOTE)** | **PRUNE / DROP FROM R1 PIPELINE (KILL)** |
| :--- | :--- | :--- | :--- |
| **Tier 0 Static CPU** (`SAP`, `SAP_rim`, `max_hyd_patch_A2`, `hyd_sasa_per_res`, `CamSol`, `q7.4`/`pI`, `PROPKA3` triad $\text{p}K_a$/$\Delta G_{\text{inv}}$) | **`AUROC >= 0.80`** (`95% CI lo >= 0.60`) **AND `MW p < 0.05`** (or `|Spearman ρ| >= 0.60, p < 0.05` on `log10_k2`) | `0.70 <= AUROC < 0.80` with `p < 0.10` (keep as tie-breaker only if orthogonal to Tier 1/2) | **`AUROC < 0.70` OR `p >= 0.10`** → **DELETE from Round 1 filters** |
| **Tier 1 Structure (`AF3` / `Chai-1`, `N = 5` seeds)** (`holo ipSAE`, `d_nz_cg`, `apo_pTM`, `apo_vs_holo_rmsd`, `apo2x ipSAE`, `ipsae_margin`, conditioned `domain_swap_flag`, **5 Host-Integrity Gates**) | **`AUROC >= 0.85`** (`95% CI lo >= 0.65`) **AND `MW p < 0.01`** on Axis 1A/1B or Axis 2; **Host Gates:** `100%` separation of `Dog` vs `Spy003` on `HaloTag7SS`/`sfGFP_LoopA` (`>= 12/15` pass vs `<= 3/15` pass) | `0.75 <= AUROC < 0.85` & `p < 0.05` (retain `Chai-1` ONLY if it adds `ΔAUROC >= +0.03` or catches `>= 1` AF3 false positive; otherwise drop Chai-1 from R1 loop!) | **`AUROC < 0.75` OR `p >= 0.05`**; drop `Chai-1` if `ΔAUROC < +0.02` vs AF3 alone |
| **Tier 2A Replicate `TI` MD (`N = 3 × 5 ns`)** (`waters_4A_nz`, `p_shuttle`, `p_dual_reach`, `n_hb_od1_triad`, `d_nz_cg_sd`, `composite_cat_score`) | **`AUROC >= 0.85`** (`95% CI lo >= 0.65`) **AND `MW p < 0.01`** on Axis 1A (`Good > Mid > Bad` monotonic, **`|Spearman ρ| >= 0.65, p < 0.005`**), **AND catches `>= 2/3` AF3-blind catalytic killers** (`e77d`, `e77q`, `f75v_f92a_i3y`) | `0.75 <= AUROC < 0.85` OR fails to beat Tier 1 static `d_nz_cg`/`PROPKA3` by `ΔAUROC >= +0.05` (use only on final top-10 candidates, not bulk screening) | **`AUROC < 0.75` OR `p >= 0.05`** OR fails to beat Tier 1 on `e77d`/`e77q`/`f75v_f92a_i3y` → **KILL Tier 2A TI MD** |
| **Tier 2B Replicate `Apo` MD (`N = 3 × 5 ns` @ `310/350 K`)** (`dyn_hyd_sasa_per_res`, `delta_rmsd_350_310`, `cleft_ca_rmsf`, `p_cleft_open`, `p_tail_self_occlude`) | **`AUROC >= 0.85` & `MW p < 0.05`** on Axis 2 (`3` insol vs `11` sol) **AND beats best static Tier 0 metric by `ΔAUROC >= +0.05`**; OR separates `Sdy_long` vs `Sdy_dC6` (`p < 0.05`, `Δp_tail_self_occlude >= 0.20`) | Ties Tier 0 (`|ΔAUROC| < 0.05`) on Axis 2 → **use cheaper Tier 0 static filter for bulk triage**, reserve `5 ns` Apo MD for final order QC only | **`AUROC < 0.75` OR `p >= 0.10`** on BOTH Axis 2 & Axis 4 → **KILL Tier 2B Apo MD** |
| **Tier 3 `2D REUS PMF` (`cloud:0,1`, `6–10 h` Hard Kill Switch)** | **TRIGGER ONLY IF ALL THREE HOLD:** (1) Tier 0, Tier 1 (`apo/apo2x`), AND Tier 2B (`p_cleft_open` / `p_tail_self_occlude`) ALL fail (`p >= 0.05` or `Δ < 0.15`) to separate `Sdy_long` vs `Sdy_dC6` (or `R2` vs `Spy003`), (2) existing `Spy003` PMF converges (`|fwd-rev| <= 1.0 kcal/mol`, overlap `>= 10%`), AND (3) `<= 10 h` total budget. | **SKIP TIER 3 COMPLETELY** if Tier 0–2 already achieve `AUROC >= 0.85` (`p < 0.05`) on Axis 1–2 AND separate `Sdy_long` vs `Sdy_dC6`! | **HARD KILL:** If triggered and `2D REUS PMF` fails to separate `Sdy_long` vs `Sdy_dC6` / `R2` vs `Spy003` by `>= 2.0 kcal/mol` within `6–10 h` → **PERMANENTLY DEMOTE PMF from Round 1!** |

### 4.3 Exact Deliverable Files Expected From `Coder` After Execution

1. `<HOME>/protein-design/peptide_tag/scripts/controls_v3/controls_v3_unified.json` (+ `.tsv`, `N = 22` verified).
2. `<HOME>/protein-design/peptide_tag/results/xval_2026-12-15/tier1_af3_models.tsv` & `tier1_chai1_models.tsv` & `tier1_host_integrity.tsv`.
3. `<HOME>/protein-design/peptide_tag/results/xval_2026-12-15/tier2_ti_replicates.tsv` & `tier2_apo_replicates.tsv`.
4. `<HOME>/protein-design/peptide_tag/results/xval_2026-12-15/xval_master_stats.tsv` & `xval_master_stats.json` (containing exact `mean ± SD`, `AUROC [95% CI]`, `Spearman ρ [p]`, `Mann–Whitney U p`, and `GO / DEMOTE / KILL` verdict for every Tier 0 / Tier 1 / Tier 2 metric, ready for `Auditor` Gate B audit!).
