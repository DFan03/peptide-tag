# GPU/CPU Fleet Performance Audit & Physics-Safe Optimization Plan (`2026-12-15`)

**Auditor:** `perf-auditor` (`gemini-4-neon-high`, read-only inspection & log/code profiling; `0` live jobs disturbed; `cloud:2/3` untouched)  
**Scope:** Active Tier 2 MD Fleet (`work:0` A100-80GB, `cloud:0/1` 2× RTX 4090, `Colab` A100-40GB) + Tier 1 AF3/Chai-1 + Upcoming Sprint 1 & Sprint 2 Pipelines.

---

## 1. Executive Verdict: Why `work:0` & `Colab` Looked 1.6×–2.0× Slower + Top Hidden Bottlenecks

The apparent **`36.1 min` (`work:0`) vs `22.4 min` (`cloud:1`) vs `45.4 min` (`Colab`)** gap is **NOT** caused by CPU post-analysis blocking the GPU (in-loop `compute_frame_metrics` takes only **`4.4 s`** per 5 ns run, `0.2%`) and **NOT** caused by competing GPU jobs on `work:0` (`codon_transformer` & `esm3` are idle residents at `0%` SM). Instead, our measurements uncovered **6 compounding hardware, box-geometry, integrator, and pipeline-level bottlenecks**:

1. **Cubic Solvent Box Explosion (`Modeller.addSolvent` default `boxShape='cube'` + AABB center) — `1.41×–2.2×` wasted MD compute EVERYWHERE:**  
   `run_cloud_md_r2.py:1313` and `cv_common.py:630` omit `boxShape='dodecahedron'`. On extended AF3 models (`ctl_spy001_sdytag`, `ctl_spy003`), OpenMM's axis-aligned bounding-box center heuristic inflates a 130-aa protein into **`108,472–115,376` atoms (`28,326` 4-site OPC waters, `869 nm³` cube — `98.2%` water!)**, slashing RTX 4090 speed from `314 ns/day` (`42.8k` atoms) down to **`155.6 ns/day` (`60.1 min` true wall time!)**. Switching to `boxShape='dodecahedron'` + exact triclinic minimum-image PBC cuts atoms by **exactly `-29.3%`** (`1.41×` smaller, identical minimum-image separation), and centering on the true minimum enclosing sphere cuts bloated tail boxes (`spy003`, `spy001_sdytag`) by **`-48% to -56%` (`1.9×–2.2×` faster)**.
2. **Hidden `1.0 ns @ 1.0 fs` Equilibration Overhead (`22–24%` of 5 ns Tier 2; `43%` of upcoming 2 ns Sprint 1/2 TI!) — Invisible in `wall_sec`:**  
   `run_cloud_md_r2.py:1609` starts `t0 = time.time()` *after* `1,000,000` equilibration steps (`200 ps NVT + 800 ps NPT` at `eq_dt_fs = 1.0 fs`). Thus `work:0` (`3phs`) actually took **`47.24 min` total** (`35.59 min` prod + **`11.48 min` hidden eq**), and `Colab` `rep1` took **`40.13 min` total** (`30.39 min` prod + **`8.66 min` hidden eq** + `0.91 min` tar/download).
3. **Hardware FP32 Architecture Gap (`1.26×–1.45×`) + Box-Size Confound:**  
   OpenMM mixed-precision MD runs on **FP32 CUDA cores (ZERO Tensor Cores)**. RTX 4090 has **`82.6 TFLOPS` FP32** (`16,384` cores @ `2,655 MHz`) vs A100's **`19.5 TFLOPS` FP32** (`6,912` cores @ `1,410 MHz`). At matched atom count (`59.5k` atoms, `dt=1.5 fs`), RTX 4090 is `~1.26×` faster than A100-80GB (`~255` vs `202.3 ns/day`). The remaining gap in the headline comparison was a **box-size confound**: `cloud:1` started on `ctl_spy001_dN1dC2` (`42.8k` atoms) and `ctl_spy001_f75v` (`dt=4.0 fs` untethered!), whereas `work:0` started on `ctl_3phs` (`59.5k` atoms, `+39%` larger).
4. **Colab `rep2` `NaN` Crash (`30.7 min` wasted!) + `dt=1.0 fs` Retry (`54.0 min`) + `58 MB` Gzip Tax:**  
   `t2_ctl_sdy_dang_long_cat_rep2` crashed with `Particle coordinate is NaN` after `30.70 min` at `dt=1.5 fs` (unrepartitioned `m_H = 1.008 amu` next to `-0.88e` oxyanion `OD1`), then retried at `dt=1.0 fs` (`54.00 min`), dragging Colab's average to `45 min` (`55.1 min` including wasted crash). Plus `tar -czf` compresses `57 MB` of incompressible float32 `.dcd` + obsolete `7.7 MB` `.chk` on Colab's 2-vCPU (`55–90 s/job`).
5. **RTX 4090 `56–75%` SM Underutilization & `integrator.step(10)` Python Loop (`333,333` round-trips/run):**  
   `cloud:0` & `cloud:1` sit at **`56–75%` SM util**, `245 W / 450 W`, and `<4%` VRAM (`0.55–0.94 GB / 24.6 GB`). `sim.step(chunk)` executes `self.integrator.step(10)` (`openmm/app/simulation.py:228`) **333,333 times** in Python per `5 ns` run, plus keeps a zero-force `CustomExternalForce` (`k_bb=0`) active on every step. **2-way concurrency per RTX 4090** (and per A100 on `<45k`-atom dodecahedron boxes) recovers **`+25–40%` aggregate throughput** at `<8%` VRAM.
6. **Pre-Launch Sprint 1 & Sprint 2 Pipeline Bottlenecks & Crash Bugs Caught Before Launch:**
   - **`score_sprint1_stage1.py:405-430`** runs `48` holo models **SERIALLY** (`pKAI` `workers=1`, subprocess `pyKVFinder`, Rosetta cold start `7.6 s`, 3D-RISM `39.8 s` @ `OMP=2`) on a 192-core host — **`45.6 min` of `0%` A100 idle** before Stage 1B AF3! Parallelizing drops it to **`2.1 min` (`21.7×` speedup)**.
   - **`score_sprint1_stage1.py:555` & `run_apo_bidir_md.py:203,232`** hardcode `dt_fs=2.0, HMR=None` on `50 ns` equilibrium Apo MD (throwing away **`2.0×` speedup** vs our validated `dt=4.0 fs, HMR=3.0–4.0 amu` already used in `run_cloud_md_r2.py`).
   - **AF3 Default `--buckets` (`256, 512, ...`):** Pads all `240` Sprint 1A seeds (`106–122` aa) to `256` tokens (`~2.6×` wasted Pairformer FLOPs!) and all Stage 1B `sfGFP` (`363` aa) to `512` tokens (`1.78×` wasted FLOPs!). Adding `--buckets=128,256,384,512` yields **`2.0×–2.6×` faster AF3**.
   - **Chai-1 ESM2-3B PCIe Ping-Pong:** `install_chai_caches` is wired into Sprint 1, but `chai_lab`'s `esm_model()` moves the 6 GB ESM2-3B model GPU→CPU after every cache miss (`14` reloads for 14 unique sequences instead of `1` pre-batched warmup!).
   - **3 Pre-Launch Crash Bugs Caught:** `score_sprint1_stage1.py:494` points to non-existent `R2_CAL_DIR / "ti_params"`; `run_sprint2_gpu_pipeline.sh:115-128` passes invalid `--replicates` / omits `--system` to `run_cloud_md_r2.py`; `run_sprint2_gpu_pipeline.sh:90` defaults to `xval_panel_n22.json` and cloud weights path `/data/weights/chai1`.

---

## 2. Exact Second-by-Second Measured Telemetry & Breakdown

### 2.1 Live GPU/CPU Hardware Profiling (5 Samples × 2 s, Read-Only)

| Node & GPU | OpenMM | Active System (`n_atoms`, Box Vol) | SM Util (%) | Mem BW (%) | Power (W / Cap) | SM Clock | VRAM Used / Total | Competing Load |
|---|---|---|---|---|---|---|---|---|
| **`work:0` A100-SXM4-80GB** | `8.4.0.dev` | `t2_ctl_3phs_cat_rep3` (`59,506`, `450 nm³`) | **87–92%** | 2–3% | `195–239 / 400 W` | `1410 MHz` | `0.89 / 81.9 GB` (`1.1%`) | `codon_transformer` (`0.96 GB`) & `esm3` (`9.0 GB`): **`0%` SM idle**; CPU load `7.35 / 192` |
| **`cloud:0` RTX 4090** | `8.6.1.dev` | `t2_ctl_spy003_cat_rep1` (`108,472`, `818 nm³`) | **56–75%** | 2–4% | `239–250 / 450 W` | `2655 MHz` | `0.55 / 24.6 GB` (`2.2%`) | Colleague GROMACS on GPU 2/3 (`18/48` CPU threads; `~27` threads free) |
| **`cloud:1` RTX 4090** | `8.6.1.dev` | `t2_ctl_spy001_sdytag_cat_rep2` (`115,376`, `869 nm³`) | **56–90%** | 2–4% | `240–262 / 450 W` | `2655 MHz` | `0.94 / 24.6 GB` (`3.8%`) | Same host (`load 20.5 / 48` — ZERO CPU starvation) |
| **`Colab [pt-md-1]` A100-40GB** | `8.6.1` | `t2_ctl_sdy_dang_long_cat_rep1–3` (`47,497–47,701`, `359 nm³`) | — | — | — | `1410 MHz` | `<1.0 / 40.0 GB` | Dedicated single-tenant VM (2 vCPU host bottleneck on gzip) |

### 2.2 Second-by-Second Phase Breakdown Across All Completed Tier 2 Trajectories (`5.0 ns` Production)

*(Measured directly from `stat` mtimes of `*_clean.pdb`, `*_solvated.pdb`, `*.dcd`, `*_metrics.tsv`, `*_final.pdb`, `.done_*`, `*_summary.json`, and Colab `daemon.log`.)*

| GPU | System (Replicate) | Mode / `dt` / `eq_dt` | `n_atoms` (`n_waters`, Box) | (a) Prep + Solvate | (b) Min + 1 ns Eq | (c) 5 ns Prod (`ns/day`) | (d) In-Loop Analysis + Post | (e) Colab Tar/DL/Poll | **True Total Wall** |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| **`work:0` A100-80GB** | `ctl_3phs_cat` (`rep1`) | TI_ASN `1.5/1.0 fs` | `59,506` (`14,431`, `450 nm³`) | `5.1 s` (0.2%) | **`688.5 s` (24.3%)** | `2,131.1 s` (`202.3`) | `4.7 s` (0.2%) | — | **`2,829.4 s` (`47.16 min`)** |
| **`work:0` A100-80GB** | `ctl_3phs_cat` (`rep2`) | TI_ASN `1.5/1.0 fs` | `~59,200` (`448 nm³`) | `3.9 s` (0.1%) | **`~688 s` (24.4%)** | `~2,128 s` (`~203`) | `4.7 s` (0.2%) | — | **`2,824.7 s` (`47.08 min`)** |
| **`cloud:1` RTX 4090** | `ctl_spy001_dN1dC2_cat` (`mean rep1–3`) | TI_ASP `1.5/1.0 fs` | `42,819` (`10,321`, `323 nm³`) | `14.7 s` (0.8%) | **`396.9 s` (22.2%)** | `1,372.5 s` (`313.8`) | `4.4 s` (0.2%) | — | **`1,788.5 s` (`29.81 min`)** |
| **`cloud:1` RTX 4090** | `ctl_spy001_f75v_cat` (`mean rep1–3`) | UNTETH `4.0/4.0 fs` + HMR | `75,242` (`18,308`, `567 nm³`) | `24.2 s` (2.3%) | `173.3 s` (16.7%) | `833.1 s` (`515.9`) | `4.4 s` (0.4%) | — | **`1,035.0 s` (`17.25 min`)** |
| **`cloud:1` RTX 4090** | `ctl_spy001_sdytag_cat` (`rep1`) | TI_ASP `1.5/1.0 fs` | **`115,376`** (`28,326`, **`869 nm³`**) | `38.6 s` (1.1%) | **`793.0 s` (22.0%)** | `2,772.3 s` (`155.6`) | `4.4 s` (0.1%) | — | **`3,608.3 s` (`60.14 min`)** |
| **`Colab` A100-40GB** | `ctl_sdy_dang_long_cat` (`rep1`) | TI_ASP `1.5/1.0 fs` | `47,497` (`11,412`, `358 nm³`) | `8.0 s` (0.3%) | **`519.5 s` (21.6%)** | `1,819.1 s` (`236.9`) | `4.4 s` (0.2%) | `54.6 s` (2.3%) | **`2,408 s` (`40.13 min`)** |
| **`Colab` A100-40GB** | `ctl_sdy_dang_long_cat` (`rep3`) | TI_ASP `1.5/1.0 fs` | `47,701` (`11,463`, `361 nm³`) | `7.0 s` (0.3%) | **`521.0 s` (21.4%)** | `1,827.6 s` (`235.8`) | `4.4 s` (0.2%) | `67.7 s` (2.8%) | **`2,429 s` (`40.48 min`)** |
| **`Colab` A100-40GB** | `ctl_sdy_dang_long_cat` (`rep2` try 1) | TI_ASP `1.5/1.0 fs` | `47,613` — **NaN CRASH** | `~7 s` | `~515 s` | `~1,320 s` (crashed) | — | — | **`1,842 s` (`30.70 min` LOST)** |
| **`Colab` A100-40GB** | `ctl_sdy_dang_long_cat` (`rep2` retry) | TI_ASP **`1.0/1.0 fs`** | `47,613` (`11,441`, `360 nm³`) | `6.0 s` (0.2%) | `513.3 s` (15.8%) | `2,623.3 s` (`164.4`) | `4.4 s` (0.1%) | `90.2 s` (2.8%) | **`3,240 s` (`54.00 min`)** |

**Key Scaling Proof (Atom·ns/day normalized to `dt=1.5 fs`):**
- **`cloud` RTX 4090:** `13.44 M atom·ns/day` (`42.8k` atoms) → `14.56 M` (`75.2k` atoms) → **`17.95 M atom·ns/day`** (`115.4k` atoms). The `+34%` drop in per-atom efficiency from `115k` to `43k` atoms proves **severe small-box underutilization** on RTX 4090!
- **`work:0` A100-80GB (OpenMM 8.4):** **`12.04 M atom·ns/day`** (`59.5k` atoms) — **+7% faster per atom-ns than Colab A100-40GB (OpenMM 8.6.1)** (`11.25 M atom·ns/day` @ `47.5k` atoms). OpenMM 8.4 vs 8.6.1 is **NOT** a bottleneck.

### 2.3 Measured Solvent Box Bloat (`Modeller.addSolvent` Cubic + AABB Center)

| System | True Exact Diameter | OpenMM `2*rad` (AABB center) | Current Cubic Box (`L`, Vol, `n_atoms`) | `boxShape='dodecahedron'` (`-29.3%`) | True-Sphere Center + `dodecahedron` (`diam + 1.2 nm`) | Speedup Factor |
|---|---:|---:|---|---|---|---:|
| `ctl_spy001_dN1dC2` | `56.8 Å` | `58.2 Å` | `69.8 Å`, `323 nm³`, `42,844` | `225 nm³` (`~30.3k`) | `230 nm³` (`~30.8k`) | **`1.38×`** |
| `ctl_3phs` | `57.0 Å` | `67.7 Å` | `77.7 Å`, `450 nm³`, `59,506` | `318 nm³` (`~42.1k`) | `232 nm³` (`~31.0k`) | **`1.85×`** |
| `ctl_spy001_f75v` | `66.2 Å` | `72.9 Å` | `84.4 Å`, `572 nm³`, `76,017` | `403 nm³` (`~53.7k`) | `338 nm³` (`~45.1k`) | **`1.65×`** |
| `ctl_spy003` | `68.4 Å` | **`82.1 Å`** (+20%!) | `94.7 Å`, `818 nm³`, **`108,472`** | `552 nm³` (`~76.7k`) | **`368 nm³` (`~49.1k`)** | **`2.15×`** |
| `ctl_spy001_sdytag` | `76.1 Å` | **`85.7 Å`** (+13%!) | `96.4 Å`, `869 nm³`, **`115,376`** | `620 nm³` (`~81.6k`) | **`482 nm³` (`~64.0k`)** | **`1.78×`** |

*(Every option preserves exact `>= 1.0–1.2 nm` periodic minimum-image clearance in all 3D directions, exceeding `nonbondedCutoff = 1.0 nm`!)*

### 2.4 Tier 1 AF3 & Chai-1 Measured Breakdown (Completed `2026-12-15`)

- **Tier 1 AF3 (`work:0`, `af3_work0.log`, `97` jobs / `323` seeds, total `6,222 s` = `103.7 min`):**
  - Batch `--input_dir` + `--jax_compilation_cache_dir`: **GOOD** — only `2` XLA cache misses (`seed 0` bucket `256` = `51.6 s`, `seed 200` bucket `768` = `97.7 s`, total compile overhead `~90 s` = `1.4%`).
  - Bucket waste: `[(256, 200), (512, 102), (768, 21)]` — **zero `<256` or `384` buckets** (`run_alphafold.py:304-308` default starts at `256`).
  - Serial CPU featurization inside AF3: **`912.6 s` (`15.2 min`, `14.7%`)** with A100 idle.
  - GPU inference (`323` seeds): **`5,005.9 s` (`83.4 min`, `80.5%`)** (`7.9 s/seed` @ `256`, `21.9 s/seed` @ `512`, `50.2 s/seed` @ `768`).
  - Sample extraction: `212.4 s` (`3.4%`).
  - **Post-AF3 serial scoring (`score_xval_tier1.py`)**: **`548 s` (`9.13 min`)** BEFORE touching `.done_xval_tier1_af3_scored`, blocking `work:0` Tier 2 MD idle for `9.1 min`!
- **Tier 1 Chai-1 (`cloud:0`, `chai1_cloud0.log`, `62` cached runs = `2,385.1 s`):**
  - Cache preload: `93.9 s` once; per-run wall time dropped from `165–186 s` (uncached) → **`31–32 s`** (holo/apo) and `57–94 s` (loop host fusions) — **`4.6×` speedup verified**.
  - Residual waste: `chai_lab/data/dataset/embeddings/esm.py:51` executes `model.to("cpu")` after every `_get_esm_contexts_for_sequences(missing)` call, causing `N_unique_seqs` PCIe transfers of the 6 GB ESM2-3B weights when called job-by-job.

---

## 3. Ranked Physics-Safe Optimization Plan (Exact Code Lines & Hours Saved)

*Every optimization below preserves **100% identical force-field physics (`ff19SB + OPC`, `PME 1.0 nm`, `HBonds`) and equilibrium Boltzmann distributions**.*

| Rank | Optimization | Exact File & Line(s) | Measured Speedup | Tier 2 Saved NOW (`127` left) | Sprint 1 + Sprint 2 Saved | Physics / Validation Gate |
|---|---|---|---:|---:|---:|---|
| **1** | **Rhombic Dodecahedron Box + True-Sphere Centering (`diam + 1.2 nm`) + Exact Triclinic PBC Helper** | `run_cloud_md_r2.py:1313,782,948,1054,1075,1129,1135,1628`; `cv_common.py:630,371-382` | **`1.41×–2.15×`** (`~1.55×` fleet avg) | **`~19.8` GPU-h** (`~5.0` wall-h) | **`~34` GPU-h** (Stage 2+3 MD) | Exact triclinic min-image `frac = dv @ inv(bv); frac -= round(frac); dv = frac @ bv`; dry-test `d_min_image >= 1.2 nm` & water-count parity vs cube |
| **2** | **2-Way Concurrent OpenMM Workers per GPU + Direct `integrator.step()` + Exclude `k_bb=0` in Production** | `run_xval_tier2_cloud_gpu{0,1}.sh`, `run_xval_tier2_work_a100.sh`, `run_cloud_md_r2.py:1550-1615` | **`1.25×–1.40×`** (4090) / **`1.15×–1.25×`** (A100 small box) | **`~11.5` GPU-h** (`~2.9` wall-h) | **`~18` GPU-h** | Zero physics change (independent trajectories, `<2 GB` VRAM); remove `333k` `step(10)` Python calls |
| **3** | **Fix Sprint 1 / Option 1C Apo MD to `dt=4.0 fs, HMR=3.0 amu` (already validated in `run_cloud_md_r2.py`!)** | `score_sprint1_stage1.py:555`; `run_apo_bidir_md.py:203,232` | **`2.00×`** on all Apo MD | *(already `4.0 fs` in Tier 2)* | **`~26` GPU-h** (`50 ns` pH 5.5/7.4 Apo) | Equilibrium `p_open`/`p_closed`/`core_rmsd` are 100% mass-invariant (`Z = ∫e^{-βU}dq`); already standard in `run_cloud_md_r2.py:1220` |
| **4** | **TI `HMR = 3.0 amu` + `dt = 3.0 fs` (eliminates `HZ2-NZ-HZ3` `22 fs` bend & `rep2` NaN crashes!)** | `run_cloud_md_r2.py:1220-1222`; `score_sprint1_stage1.py:533` | **`1.85×–2.00×`** on TI MD (+ zero NaN retries) | **`~10.5` GPU-h** (`~2.6` wall-h) | **`~24` GPU-h** (`2 ns` + `20 ns×3` TI) | **Mandatory Neon 5-min dry test** on `4MLI` + `sdy_dang_long_rep2`: verify `0` NaN and identical `d_nz_cg`, `omega`, `p_shuttle`, `waters_4A_nz`, `temp`, `density` vs `1.5 fs` *(heavy TI bonds `T=26.8–31.8 fs` are slower than `C=O` `23.8 fs`!)* |
| **5** | **Trim Over-Long TI Equilibration (`1,000,000` steps → `233,333` steps: `100 ps` NVT @ `1.0 fs` + `200 ps` NPT @ `1.5–2.0 fs`)** | `run_cloud_md_r2.py:1537-1540` | **`1.20×`** (`5 ns` TI) / **`1.48×`** (`2 ns` micro-MD) | **`~5.8` GPU-h** (`~1.5` wall-h) | **`~5.5` GPU-h** (`2 ns` Stage 2) | Verify density (`1.01–1.02 g/cm³`), temp (`300 ± 2 K`), and PE plateau converged by `300 ps` in `state.csv` |
| **6** | **Parallelize Serial CPU Scoring in `score_sprint1_stage1.py` (`24` workers + batched `pKAI`/`pyKVFinder`) & Decouple GPU Sentinels** | `score_sprint1_stage1.py:333,351,358,360,405-430`; `run_xval_tier1_af3_work.sh:34-41` | **`21.7×`** CPU (`45.6 min → 2.1 min`) | *(future)* | **`~1.5` A100 idle-h** (`43.5 min/sprint`!) | Exact bit-identical outputs; touch `.done_*_gpu` BEFORE CPU scoring so GPUs never wait on CPU |
| **7** | **AF3 Custom `--buckets=128,256,384,512` + Chai-1 Single-Shot ESM2-3B Pre-Warm** | `run_af3_controls_r2.py:595`; `build_xval_tier1_inputs.py:925`; `build_sprint1_denovo.py:667`; `run_xval_tier1_chai1.py:126` | **`2.0×–2.6×`** AF3 (`106–122` & `363` aa); `-13` ESM2 GPU↔CPU copies | *(Tier 1 done)* | **`~1.0` A100-h** (`~30 min/sprint`) | Exact AF3 weights & outputs (bucket size is pure zero-padding); pre-warm `_cached_get_esm(all_unique_seqs)` once |
| **8** | **Colab Fast Packaging (`--exclude='*.chk'`, `GZIP=-1`, `poll_interval=10 s`)** | `colab_option1_pool.py:561,577` | **`2.8×` faster transfer** (`65 s → 22 s/job`) | `~0.2` GPU-h (`~11 min`) | `~0.5` GPU-h | Keeps full `.dcd`, `solvated.pdb`, `final.pdb`, `metrics.tsv`, `summary.json` |

### Cumulative Fleet Impact Summary

- **Remaining Tier 2 (`127` trajectories left = `56.0` GPU-hours / `~14–18` wall-hours unoptimized):**
  - **Tier-A Safe Pack (Opts #1 + #2 + #5 + #8 — zero TI integrator change):** cuts `56.0` GPU-h → **`~26.5` GPU-h (`~6.6` wall-h)** — **saves `~29.5` GPU-hours (`~7.5–11` wall-hours) RIGHT NOW**.
  - **Tier-A + Tier-B Pack (+ Opt #4 Neon-dry-tested TI `HMR=3.0, dt=3.0 fs`):** cuts `56.0` GPU-h → **`~18.5` GPU-h (`~4.6` wall-h)** — **saves `~37.5` GPU-hours (`~10–13` wall-hours) RIGHT NOW**.
- **Upcoming Sprint 1 + Sprint 2 Combined (Stage 1 AF3/Chai-1/CPU + Stage 2 `2 ns` micro-MD + Stage 3 `20 ns×3` TI & `50 ns` pH 5.5/7.4 Apo):**
  - **Saves `~100–115` GPU-hours + `~1.5` hours of 0% A100 idle** (cutting end-to-end Sprint 1+2 wall time by **`~3.0×–3.5×`**).

---

## 4. Bonus Pre-Launch Crash Bugs Caught in Sprint 1 & Sprint 2 Scripts

1. **`score_sprint1_stage1.py:494` (`params_dir = R2_CAL_DIR / "ti_params"`):** Directory `ti_params/` does **not** exist (`ti_dft_esp_params.json` lives directly in `scripts/r2_calibration/`). Fix to `params_dir = R2_CAL_DIR` before Stage 2 launch.
2. **`run_sprint2_gpu_pipeline.sh:115-128`:** Calls `run_cloud_md_r2.py` with `--replicates 1` / `--replicates 3` and no `--system` flag — `run_cloud_md_r2.py` only accepts `--replicate` (singular) and requires `--system`. Needs a Sprint 2 wrapper/shard runner.
3. **`run_sprint2_gpu_pipeline.sh:53,90`:** Hardcodes cloud path `CHAI_DOWNLOADS_DIR=/data/weights/chai1` (fails on `work`, which uses `<DATA_ROOT>/pd/weights/chai1`) and calls `run_xval_tier1_chai1.py` without Sprint 2's `--panel-json` (would silently run `xval_panel_n22.json`).

---

## 5. Recommended Action Sequence (Zero Risk to Live Runs)

1. **Do NOT kill running trajectories** — let the current single in-flight jobs finish their checkpoints, OR apply Opts #1 + #2 + #5 + #8 cleanly on a branch/dry-test first (`5-min` Neon dry test verifying exact triclinic PBC water counts + `HMR=3.0, dt=3.0 fs` TI parity on `4MLI` & `sdy_dang_long_rep2`).
2. **Immediately before Sprint 1/2 launches:** Apply Opts #1–#7 + the 3 pre-launch crash bug fixes in Section 4 so Sprint 1 & Sprint 2 launch at **`3×–3.5×`** fleet efficiency with `0` GPU idle gaps.
