# Complete AGY-to-AGY <WORKSTATION> Migration & `peptide_tag` Handover (`2026-12-15T03:30Z`)

**Purpose:** Self-contained handover document for migrating the Antigravity (AGY) workstation environment and the `peptide_tag` project from `<WORKSTATION>` (`<USER>@<HOST>`) to a new machine without losing unpushed repositories, live Colab/GPU sessions, machine-local configs/keys, or verified scientific state.

> **SECURITY NOTICE:** Zero secret values, API keys, private keys, or OAuth tokens are printed in this document. Copy secret files directly via encrypted channel (`scp`/`rsync` over SSH or physical media) and verify permissions immediately.

---

## Section 1: Executive Readiness & Critical Pre-Kill Warnings

1. **Unpushed / Remote-Less Repositories on `<WORKSTATION>` (DO NOT WIPE `<WORKSTATION>` BEFORE COPYING):**
   - `~/protein-design/peptide_tag/` (`2.3 GB`): **`NO_UPSTREAM` (NO git remote configured)** — exists **ONLY** on `<WORKSTATION>`! Includes untracked high-value directories such as [`results/option1_apo/`](file://<HOME>/protein-design/peptide_tag/results/option1_apo) (`1.1 GB`) and [`runs/colab_md_queue/`](file://<HOME>/protein-design/peptide_tag/runs/colab_md_queue) (`776 KB` / queue + state).
   - `~/protein-design/mTGase/` (`1.9 GB`): **`NO_UPSTREAM` (NO git remote configured)** — exists **ONLY** on `<WORKSTATION>`!
   - `~/protein-design/factorC-binder/` (`76 GB`): Has `22` unpushed commits + `9` uncommitted entries — do **NOT** rely on remote clone alone.
2. **Global Config Sync Status (`~/.gemini-sync`):**
   - `~/.gemini-sync` (`DFan03/gemini-global.git`) is **`100%` clean & pushed** (`0` uncommitted, `0` unpushed). Running `gemini-sync` on the new machine restores synced global files (`GEMINI.md`, `skills/`, `agents/`, `config/config.json`, `mcp_config.json`, `hooks.json`).
3. **Permanent Storage vs. Ephemeral Compute Policy (`work:<DATA_ROOT>/` vs. `cloud` — PI Directive `2026-12-15`):**
   - **`work:<DATA_ROOT>/`** (`14 TB` free, `18%` used) is the **safe, permanent storage server** for all projects (and also serves as an intermediate staging mirror for `<WORKSTATION> -> new_device` migration).
   - **`cloud` is an external, ephemeral compute service** (NOT safe long-term storage): keep active data on `cloud` ONLY while needed for active compute efficiency, and **sync/archive useful completed `cloud` MD/PMF runs (`w5c_res3`, `w5c_mpnn3`, `res3_apo`, `mpnn3_apo`, `t5_r8`, and each completed `option1_pmf` run) to `work:<DATA_ROOT>/peptide_tag/cloud_archive/`** — strictly **without disturbing active `cloud:0,1` jobs**! Archive all relevant project data onto `work:<DATA_ROOT>/peptide_tag/` upon project finalization.
4. **CRITICAL Live `<WORKSTATION>`-Hosted Services (Must Migrate/Adopt OR Cleanly Stop Before Killing `<WORKSTATION>`):**
   - **`pt-option1-colab-pool.service` (`PID 654703`, transient systemd user service on `<WORKSTATION>`):**
     - Manages live Colab **A100-40GB** slot `[pt-md-1]` (`session_id=f3786519-38ca2b274802ab437c813fbe`, `endpoint=gpu-a100-s-usc1f0-vb8b701m4sqm`, `9.59 CU/hr`, `balance_cu=1491.46` at `2026-12-15T00:39:50Z` / `1492.25` prior poll), currently executing `opt1c_spy003_open_310K` (`done=6, running=1, pending=4, failed=0` per [`pool_status.json`](file://<HOME>/protein-design/peptide_tag/runs/colab_md_queue/pool_status.json)).
   - **Sibling Service:** `sumo-v2-colab-maxspeed.service` also runs actively on `<WORKSTATION>`.
   - **Mandatory Action Before `<WORKSTATION>` Shutdown:** Either:
     - **(A) Seamless Adoption:** Stop `pt-option1-colab-pool.service` on `<WORKSTATION>` (`systemctl --user stop pt-option1-colab-pool.service`), copy `~/.config/colab-cli/`, `~/.config/rclone/`, [`runs/colab_md_queue/`](file://<HOME>/protein-design/peptide_tag/runs/colab_md_queue), and [`results/option1_apo/`](file://<HOME>/protein-design/peptide_tag/results/option1_apo) (`1.1 GB`) to the new device, and immediately recreate `pt-option1-colab-pool.service` on the new device so `[pt-md-1]` is adopted without losing work; **OR**
     - **(B) Clean Harvest & Terminate:** Harvest `[pt-md-1]` outputs (`opt1c_spy003_open_310K`), stop `pt-option1-colab-pool.service` (and handle `sumo-v2-colab-maxspeed.service`), and cleanly terminate `[pt-md-1]` via `colab` CLI before shutting down `<WORKSTATION>` so live Colab sessions do **not** burn orphaned Compute Units!

---

## Section 2: Exact New-Device AGY Copy & Bootstrap Checklist (Zero Secrets Printed)

### 2.1 Project Directories under `~/protein-design/`
Copy the full `~/protein-design/` hub intact (do **NOT** use `git clone`, which misses `NO_UPSTREAM` repos and untracked `results/`/`runs/`):
- `~/protein-design/peptide_tag/` (`2.3 GB` — includes untracked [`results/option1_apo/`](file://<HOME>/protein-design/peptide_tag/results/option1_apo) `1.1G` and [`runs/colab_md_queue/`](file://<HOME>/protein-design/peptide_tag/runs/colab_md_queue))
- `~/protein-design/factorC-binder/` (`76 GB`)
- `~/protein-design/mTGase/` (`1.9 GB`)
- `~/protein-design/Test/` (`257 MB`)
- `~/protein-design/scripts/` (`144 KB`)
- `~/protein-design/AGENTS.md` (and `glyco_binders/` if referenced)

### 2.2 Machine-Local Non-Synced Files to Copy Directly from `<WORKSTATION>`
1. **`~/.ssh/`** (copy entire directory, preserve filenames, fix permissions):
   - `config` (defines SSH host aliases: `wsl`, `db`, `<WORKSTATION>`, `<WORKSTATION>`, `work`, `cloud`, `<WORKSTATION>`, `mac`, `github-gemini-sync`)
   - Keypairs & trust files: `id_ed25519*`, `id_ed25519_ccbox_df*`, `id_ed25519_gemini_global*`, `id_ed25519_work*`, `id_rsa_hpc*`, `google_compute_engine*`, `authorized_keys`, `known_hosts`, `google_compute_known_hosts`
   - Permissions on new device:
     ```bash
     chmod 700 ~/.ssh && chmod 600 ~/.ssh/id_* ~/.ssh/google_compute_engine ~/.ssh/config ~/.ssh/authorized_keys ~/.ssh/known_hosts
     ```
2. **`~/.gemini/` Local Files & Global Sync:**
   - Copy machine-local secrets directly: `~/.gemini/config/deepseek.env`, `~/.gemini/config/imessage.env` (plus `~/.gemini/antigravity-cli/` auth/history if desired).
   - Restore synced global config (`~/.gemini/GEMINI.md`, `skills/`, `agents/`, `config/config.json`, `mcp_config.json`, `hooks.json`) via `~/.local/bin/gemini-sync` (or clone `DFan03/gemini-global.git` into `~/.gemini-sync` using `github-gemini-sync` SSH alias).
3. **`~/.config/colab-cli/` & `~/.config/rclone/`:**
   - Copy `~/.config/colab-cli/` (`sessions.json`, `settings.json`, `colab.log`, `history/`) for seamless adoption of live Colab A100 `[pt-md-1]`.
   - Copy `~/.config/rclone/rclone.conf` (needed by [`colab_option1_pool.py`](file://<HOME>/protein-design/peptide_tag/scripts/option1/colab_option1_pool.py) to pull `openmm_cuda_env` tarballs from `gdrive:af3_colab_cache`).
4. **`~/.config/systemd/user/` & Transient Service Recreation:**
   - Copy unit files: `agy-bridge.service`, `jump-agent.service`, `gemini-sync.path`, `gemini-sync.service`, `gemini-sync.timer`, `gpu-cluster-scheduler.service`, `linker-bisect.service`, `wave15-colab-pool.service`, `wave15-tpu-v6e1.service`.
   - Note: `pt-option1-colab-pool.service` is a **transient** systemd user unit (`/run/user/1000/systemd/transient/pt-option1-colab-pool.service`). Recreate it on the new device after stopping it on `<WORKSTATION>` and copying `colab-cli/` + `runs/colab_md_queue/`:
     ```bash
     systemd-run --user --unit=pt-option1-colab-pool \
       --description="Peptide Tag Option 1 Colab Pool (G4->A100 ONLY)" \
       --working-directory="$HOME/protein-design/peptide_tag" \
       --property="PYTHONUNBUFFERED=1" \
       --property="Restart=on-failure" \
       --property="RestartSec=15s" \
       --property="StandardOutput=append:$HOME/protein-design/peptide_tag/runs/colab_md_queue/daemon.log" \
       --property="StandardError=append:$HOME/protein-design/peptide_tag/runs/colab_md_queue/daemon.log" \
       "$HOME/.venv-pd/bin/python" -u "$HOME/protein-design/peptide_tag/scripts/option1/colab_option1_pool.py" \
       daemon --max-vms 2 --tiers G4,A100 --poll-interval 20
     ```
5. **Toolchains to Reinstall / Sync:**
   - `uv` (`google-colab-cli`, `scihub-cli`)
   - Python virtualenvs: `~/.venv-pd`, `~/.venv-lr`
   - `micromamba` (`pymol` environment for headless `.pse` rendering)
   - `agy` (Antigravity CLI), `rclone`, `node`

---

## Section 3: Surviving Remote GPU Jobs (Survive `<WORKSTATION>` Shutdown Automatically!)

These remote jobs run independently on `work`, `cloud`, and the remote Colab VM container, and survive `<WORKSTATION>` reboot/shutdown (though Colab result harvesting & next-job dispatch require migrating `pt-option1-colab-pool.service`):

1. **`work:0` (`PID 528069` `run_spec_d_work.sh`, child `665869`):**
   - **Active Job:** `az21_ti_4h` (`9.65 / 20.0 ns` reached, ETA `~01:29Z`), followed automatically by `az18_ti_4h` (`20 ns`), then D2-C overflow (`az31` pH 7.4 / pH 5.5, `az31_ti_4h`, `az21_apo_zip`).
   - **Remote Output:** `work:<DATA_ROOT>/peptide_tag/option1/specD_partD2/`
   - **Remote Log:** `work:<DATA_ROOT>/peptide_tag/option1/specD_partD1/run_spec_d_work.log`
2. **`cloud:0,1` (`PID 2735705` `run_opt1d_pmf_cloud_queue.sh`, child `2735710`, `GPU 2,3` strictly untouched!):**
   - **Active Job:** `spy003` 2D REUS PMF (`k_d=1200, k_n=7.0, dt=2.0 fs`, `40` windows; `reus_fwd` at `4.698 / 5.000 ns` = `94.0%`, `~31 min` left -> `reus_rev` `5.0 ns`), then queued `az01 -> v43_bb03 -> az18 -> res3`.
   - **Remote Output:** `cloud:<DATA_ROOT>/peptide_tag/option1_pmf/`
3. **`Colab` (`[pt-md-1]` `NVIDIA A100-SXM4-40GB`, `session_id=f3786519-38ca2b274802ab437c813fbe`, endpoint `gpu-a100-s-usc1f0-vb8b701m4sqm`):**
   - **Active Job:** `opt1c_spy003_open_310K` running remotely inside `/content/pt_jobs/opt1c_spy003_open_310K` (`done=6, running=1, pending=4, failed=0` as of `2026-12-15T00:39:41Z`).
   - **Pending Queue in [`runs/colab_md_queue/pending/`](file://<HOME>/protein-design/peptide_tag/runs/colab_md_queue/pending):** `opt1c_az01_closed_350K`, `opt1c_bb04_v04_open_310K`, `opt1c_bb04_v04_open_350K`, `opt1c_res3_open_310K`.

---

## Section 4: Complete `peptide_tag` Scientific State & Overnight Verified Results (Through `2026-12-15T03:25Z`)

### 4.1 Locked Governance & Design Rules ([`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md))
- **Core Mission:** FTO-clean, de-novo-first spontaneous covalent mini-tag (`<= 15–20 aa`) + **single universal compact Catcher** (`<< 9.5 kDa`) with clash-free backside/universal cargo exit geometry (`SpyTag003/SpyCatcher003` & `DogTag/DogCatcher` = baseline floor/exclusion benchmarks; HaloTag out of scope).
- **Plain Physiological PBS Gate (`2026-12-14`):** ZERO special buffers, cosolvents, or additives. Designs must work across **`PBS pH 5.5–8.0`, `4–37 °C`, `150 mM NaCl`** with balanced net charge / pI.
- **Optimization Priority:** **`Solubility & High-Yield Monomeric Expression > Compact Catcher Size`**, with RT spontaneous covalent reactivity as Pass/Fail threshold gate.
- **Round 1 Wet-Lab Strategy (`2026-12-14` -> `2026-12-15`):** Cap **`<= 20` total constructs/genes** (including `2` positive controls: `SpyTag003/SpyCatcher003` and `DogTag/DogCatcher`, simple cytoplasmic *E. coli* BL21(DE3)), tested **N/C-termini only** in Round 1 -> Round 1 winners advance to Round 2 (internal loops + directed evolution). **AA-only** gene orders (`0` Mac sync).
- **Round 1 Low-Risk Majority Mandate (`>= 10 / 20` "Beat-Spy at Termini" Workhorses — PI Directive `2026-12-15`):** Because Round 1 tests ONLY on protein termini and prioritizes wet-lab success first, **at least `10` of the `<= 20` ordered genes MUST be low-risk, high-expression, high-probability workhorses designed specifically to beat SpyTag/SpyCatcher at termini** (conservative compact Spy-like linear-tag Catchers such as `PF01345`/`t5_r8` family + our most rock-solid, highest-stability validated `bb08_s1` termini Catchers like `res3`, `az21`, `mpnn3`), with remaining slots allocated to the `2` positive controls (`Spy003`, `Dog`) and a smaller bounded set of higher-upside universal/anti-zip/ultra-mini shots.
- **Round 1 Single Optimal Terminus + In-Silico Anti-Overfitting Rule (`2026-12-15` Addendum):** Override the `5` dual-termini reporter layout with simple single-tag reporters on **ONE optimal unobstructed terminus per family** (`2` ctrl Catchers + `2` ctrl reporters + `3–4` single-tag experimental reporters + `12–13` Catchers [`>= 10` workhorses + `2–3` upside] = `20` genes), while still computationally verifying every ordered Tag+Catcher on **both N- & C-termini across `>= 2` unrelated hosts (`sfGFP`, `MBP`/`IgG1`, `nontag_ipSAE <= 0.05`)** to prevent overfitting.
- **Unified Real Catcher-Only Cross-Validation Law (Option A — PI Directive `2026-12-15`):** Every computational gate MUST be cross-validated on ONE unified panel of **`N = 21` real published Catcher+Tag pairs** ([`unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md) — ZERO arbitrary non-catcher proteins, ZERO per-task cherry-picking) with statistical replicates (`N >= 5` AF3 seeds, `N = 3` independent short MD replicates; keep ONLY metrics achieving `p < 0.05` & `AUROC >= 0.80–0.85`). **Stage 3 `FFS` and `Y66` cluster DFT are CUT as Round 1 hard killers**; `2D REUS PMF` is strictly conditional behind a `6–10 h` real-control separation kill switch.
- **5-Point Local Host-Integrity & True-Oligomer Gate (PI 3D Visual Audit `2026-12-15`):** Whole-domain `pLDDT >= 80` is insufficient. Every host-fusion prediction MUST pass: (1) `host_core_rmsd <= 1.5 Å`, (2) `max_host_strand_CA_disp <= 2.0 Å`, (3) internal-loop `flanking_CA_gap <= 7.5 Å`, (4) `native_HB >= 90%`, and (5) `0` host-tail hijack + **mandatory intact 2-chain dimeric Fc (`H+K`)** — monomeric `1HZH_CH3_S428` `PASS` is **RETRACTED**.

### 4.2 Verified Overnight Breakthroughs (`2026-12-14` -> `2026-12-15T00:40Z`)
1. **Plain-PBS `pH 7.4` & `pH 5.5` Explicit-Solvent MD Proof (`az21_az18_qbal14`, `L_c=106 aa`, `q7.4=-8.21`, `pI=4.41`):**
   - `30 ns` explicit-solvent `amber19/ff19SB+OPC+150 mM NaCl` (`dt=2.0 fs`, `310 K`, `0` HMR):
   - **`pH 7.4`** ([`az21_apo_open_pH74_310K_summary.json`](file://<HOME>/protein-design/peptide_tag/results/option1/specD_partD2/az21_apo_open_pH74_310K/az21_apo_open_pH74_310K_summary.json)): `p_open=0.8333`, `p_closed=0.0`, `mean_d_wall_A=12.49`, `mean_n_HB_cross=0.031`, `mean_core_rmsd_A=0.975`, `mean_n_HB_b3b4=2.89` (`457.8 ns/day`).
   - **`pH 5.5` (`PROPKA3`: `A:GLU53->GLH`, `A:GLU82->GLH`, `net_q=-6.0`)** ([`az21_apo_open_pH55_310K_summary.json`](file://<HOME>/protein-design/peptide_tag/results/option1/specD_partD2/az21_apo_open_pH55_310K/az21_apo_open_pH55_310K_summary.json)): `p_open=0.8617`, `p_closed=0.0`, `mean_d_wall_A=11.68`, `mean_n_HB_cross=0.058`, `mean_core_rmsd_A=1.092`, `mean_n_HB_b3b4=4.51` (`461.5 ns/day`).
2. **Tag-Stem Clearance (`Spec D Part D1`, `12/12` folded `host_body_med_pLDDT=89.0–91.7`, [`specD_tag_stem_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/specD_partD1/specD_tag_stem_summary.tsv)):**
   - Standardized tags defined in [`spec_overnight_idr_tagstem_pmf_2026-12-14.md`](file://<HOME>/protein-design/peptide_tag/docs/spec_overnight_idr_tagstem_pmf_2026-12-14.md): `T2_stem20` (`GSRVSYRVSEGTYSDQVQGS`, `20 aa`), `T2_loop22` (`GSGRVSYRVSEGTYSDQVQGSG`, `22 aa`), and linear backup `t5_r8_stem19` (`GSGPELLKTVSPEPTRGSG`, `19 aa`).
   - `az21_az18_qbal14__1HZH_CH3_S428_loop22` had initial monomeric `Spec D Part D1` metrics (`best_ipsae_tag=0.7759`, `med=0.7797`, `0` clashes, `d_K95_D13=3.277 Å`) — **NOTE: this monomeric `1HZH_CH3_S428` `PASS` is RETRACTED (`2026-12-15` PI 3D Visual Audit)** because it modeled only a single `H` chain, missing homodimer `H+K` sterics; all `1HZH` checks now require intact 2-chain dimeric Fc (`H+K`) + all 5 local host-integrity gates. Meanwhile `sfGFP_172_loop22` reached `best_ipsae_tag=0.7279` (`0` clashes, `3.227 Å` triad) and `sfGFP_172_GP20` reached `0.7837` (`0` clashes, `3.229 Å` triad, `core_rmsd=0.897 Å`; `stem_pass=0` only due to `med_ipsae` vs strict `0.75` floor).
3. **Calibrated Selectivity Panel (`Spec D Part D1`, `42` rows, [`specD_selectivity_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/specD_partD1/specD_selectivity_summary.tsv)):**
   - All 4 leads (`res3, az18, az21, az31`) cleanly reject `SpyTag003` (`med_ipsae=0.0264–0.0830` vs `DogCatcher` cross-hit `0.7135`), `FLAG_2x` (`0.0000–0.0210`), `HA_16` (`0.0227–0.1251`), `Myc_16` (`0.1995–0.3599`), and `GS_linker16` (`0.0155–0.0250`).
   - `res3` shows ultra-clean scramble selectivity (`tag_scr_v2 med_ipsae=0.1933` vs cognate `T2 0.9079`), while `az18/az21/az31` bind Arg-rich `tag_scr_v2` non-catalytically (`0/10` catalytic pass, `med_ipsae=0.6121–0.6894`) along the `E53/E55` β3 edge (`TUNE_B3_R2` flag).
4. **Locked Dye-Conjugation Handle ([`sidecar_single_cys_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/sidecar_single_cys_summary.tsv)):**
   - **`E61C` LOCKED:** `az21_az18_qbal14__E61C` (`holo_med_ipsae=0.8845`, `15/15` catalytic, `apo2x_max_ipsae=0.0000`, `apo2x_min_cys_cys=3.788 Å`, `apo1x_med_cys_rasa=0.454`) and `az18__E61C` (`0.8727`, `15/15` catalytic, `apo2x=0.0130`).
   - **`D37C` PERMANENTLY DISQUALIFIED** (constitutive disulfide homodimer `min_cys_cys ~1.98–2.11 Å`, kills `az18` catalysis `0/15`).
5. **`Y66` Oxyanion-Hole DFT QM/MM (`Spec C`, `ωB97X-D3BJ/def2-TZVP`, [`summary_spec_c_qmmm.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/spec_c_qmmm/summary_spec_c_qmmm.tsv)) — NOW CUT AS R1 HARD KILLER:**
   - `w5c_mpnn3_ti_4h_rep1`: `6/6` valid (`dft_tb300k_dag_eff=13.78`, `dft_med_rxn=-10.15 kcal/mol`); `w5c_res3_ti_4h_rep1`: `6/6` valid (`dft_tb300k_dag_eff=2.13`, `TS2=1.45`, `dft_med_rxn=-9.08 kcal/mol`); `w5b_bb08_s1_ti_4h_rep1`: `5/6` valid (`dft_tb300k_dag_eff=0.40`, `dft_med_rxn=-21.84 kcal/mol`).
   - **Option A Decision (`2026-12-15`):** Both Stage 3 `FFS` and `Y66` cluster DFT are **CUT as hard Round 1 killers / gating bottlenecks**.
6. **Colab Stage-1 Apo MD Controls ([`results/option1_apo/`](file://<HOME>/protein-design/peptide_tag/results/option1_apo)):**
   - `v43_bb03_apo_open_310K` (`50 ns`): collapsed (`p_open=0.034`, `mean_d_wall_A=10.93`, `33.0` rigid-tag clashes), cleanly separating from `az01_apo_open_310K` (`p_open=1.0`, `21.55 Å`), `az18_apo_open_310K` (`p_open=0.929`), `az21` (`p_open=0.833–0.862`, `core_rmsd=0.98–1.09 Å`), and `mpnn3_apo_open_310K` (`p_open=0.997`).
   - `spy003_apo_closed_310K` (`50 ns`): remained locked closed (`p_closed=1.0`, `mean_d_wall_A=6.54 Å`, `n_HB_cross=6.43`).
7. **Completed `az21_ti_4h_rep1` (`work:0`, `20.0 ns`) & PI Human Visual Audit HTML (`2026-12-15`):**
   - `az21_ti_4h_rep1` completed `20.0 ns` explicit-solvent TI catalytic MD ([`az21_ti_4h_rep1_metrics.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/specD_partD2/az21_ti_4h_rep1/az21_ti_4h_rep1_metrics.tsv)): **`waters=0.0, Y66=95.3%, dual_reach=64.6%, p_shuttle=16.2%, core_rmsd=1.182 Å`**.
   - **PI Human Physical-Intuition Visual Audit HTML:** [`reports/peptide_tag_human_audit_2026-12-15.html`](file://<HOME>/protein-design/peptide_tag/reports/peptide_tag_human_audit_2026-12-15.html) (`48` structures, `12` movies) alongside live dashboard [`reports/peptide_tag_option1_live_evidence_dashboard.html`](file://<HOME>/protein-design/peptide_tag/reports/peptide_tag_option1_live_evidence_dashboard.html) (`argon_audit ACCEPTED issues=0`). **Important Retraction Note:** The `az21_1HZH_CH3_S428_loop22` caption (`az21 + IgG1 Fc Loop S428 (0 clashes, 3.28 Å)`) in `peptide_tag_human_audit_2026-12-15.html` reflects the **retracted** monomeric `1HZH` model and is superseded by the mandatory 2-chain dimeric `1HZH` Fc (`H+K`) + 5-point local host-integrity gate.

---

## Section 5: Immediate Next Steps for the New-Device AGY (Resume Order — Option A Locked)

> **LOCKED OPTION A EXECUTION & PRE-ORDER ROADMAP (`2026-12-15` PI Audit):**
> 1. **Option A Cross-Validation First ([`docs/unified_catcher_benchmark_plan_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/unified_catcher_benchmark_plan_2026-12-15.md)):** Before locking or gating final candidates, cross-validate all gates on **ONE unified `N = 21` real Catcher+Tag panel** (`Tier 0` CPU `<5 min` -> `Tier 1` `AF3+Chai-1` `N >= 5` seeds + 5-point host integrity + 2-chain `1HZH H+K` -> `Tier 2` `N = 3` short `ff19SB+OPC` MD; keep ONLY `p < 0.05` & `AUROC >= 0.80–0.85`). **Stage 3 `FFS` and `Y66` cluster DFT are CUT**; `cloud` `2D REUS PMF` is strictly conditional behind a **`6–10 h` real-control separation kill switch**; **monomeric `1HZH_CH3_S428` `PASS` is RETRACTED**.
> 2. **Only Two Concrete Design Fixes (Strictly Metric-Gated):** After Option A locks the validated metrics, execute ONLY: (a) **`T2 Q14K/Q16K` Arm-2 cure** (`T2_opt` + single-sided `GSG` spacer + `D81N/S55Q` + `az32`, never `E84S` re-zipping) and (b) **`0 cis-Pro` `PF01345` widening** (`t5_r8` atomic rules: native `Ser8–Pro9` *cis*-Pro, buried `P11`, `E2–R15` salt bridge, safe `E10K/R`, `0` *cis*-Pro hard filter). Retain **HARD REJECT `mpnn3_qbal`**, **HARD NO on R1 `< 9.5 kDa` truncation**, and **`20`-gene single-optimal-terminus AA-only split** (`>= 10 / 20` low-risk beat-Spy termini workhorses + in-silico N+C multi-host `nontag_ipSAE <= 0.05`).

1. **Migration Hygiene — Connectivity, Colab `[pt-md-1]`, `cloud -> work` Archiving, & Overnight Harvest:**
   - Test `ssh work` and `ssh work "ssh cloud"`. Adopt/re-attach live Colab A100 `[pt-md-1]` (`pt-option1-colab-pool.service`) if still active, and harvest finished `work:0` (`az21_ti_4h_rep1`, `az18_ti_4h`, D2-C) and `cloud:0,1` (`spy003` 2D REUS PMF `fwd+rev` MBAR). Apply the **`6–10 h` fast-exit kill switch** to `cloud` `2D REUS PMF` if it fails to separate real controls.
   - **Archive Ephemeral `cloud` Runs to Permanent `work`:** Because `work:<DATA_ROOT>/` is permanent storage and `cloud` is ephemeral, archive finished useful `cloud` MD runs (`w5c_res3`, `w5c_mpnn3`, `res3_apo`, `mpnn3_apo`, `t5_r8`, and each completed `option1_pmf` run) to `work:<DATA_ROOT>/peptide_tag/cloud_archive/` without disturbing active `cloud:0,1` jobs.
2. **STEP 1 (Primary Scientific Gate) — Execute `docs/unified_catcher_benchmark_plan_2026-12-15.md` (Option A):**
   - Run **Tier 0** (`<5 min`, `work` CPU, `N=5` models/pair across all `N=21` real Catcher+Tag pairs) -> **Tier 1** (`~1.5–2 h`, `work:0`, `N=5` seeds `AF3+Chai-1` + 5-point local host-integrity gate + intact 2-chain dimeric `1HZH` Fc `H+K`, monomeric `1HZH_CH3_S428` retracted) -> **Tier 2** (`~4–6 h`, `work:0` + Colab A100, `N=3` independent short explicit-solvent `TI` + `apo` MD replicates). Keep ONLY metrics achieving **`p < 0.05` & `AUROC >= 0.80–0.85`** (Stage 3 `FFS` & `Y66` DFT remain **CUT**).
3. **STEP 2 — Execute Only the Two Concrete Design Fixes (Gated Strictly by Validated Option A Metrics):**
   - **(Fix 1) `T2 Q14K/Q16K` Arm-2 Cure:** Apply `T2 Q14K/Q16K` + single-sided host `GSG` spacer + `D81N/S55Q` / `az32` on `res3`/`az21`/`az32` and verify exclusively against Option A validated metrics + 5-point host integrity + 2-chain `1HZH H+K`.
   - **(Fix 2) `0 cis-Pro` `PF01345` Widening:** Run `PF01345`-only dry-pocket linear-catcher widening (`0` *cis*-Pro hard filter, `triad_rasa <= 0.05`, `>= 4` apolar lid contacts, `0 Cys`, `FTO < 0.30`) + atomic-safe `t5_r8` variants so `>= 10 / 20` low-risk beat-Spy termini workhorses are backed by both `PF01345`/`t5_r8` and validated `bb08_s1` leads (`res3`, `az21`, `mpnn3`, `az18`).
4. **STEP 3 — Fresh-Memory `gemini-4-carbon-high` Audit & Visual Refresh:**
   - Run a fresh-memory `gemini-4-carbon-high` audit on the Option A calibrated rankings (with `Y66` DFT & `FFS` cut) and refresh the live dashboard + PyMOL `.pse` inspection files (updating any retracted monomeric `1HZH` visuals/captions to 2-chain dimeric `1HZH H+K`).
5. **STEP 4 — Lock Final 20 AA-Only Single-Optimal-Terminus Genes with PI:**
   - Present the final `<= 20` AA-only single-optimal-terminus portfolio (`2` ctrl Catchers + `2` ctrl reporters + `3–4` single-tag experimental reporters + `12–13` Catchers with `>= 10` low-risk beat-Spy termini workhorses, simple cytoplasmic *E. coli* BL21(DE3)) for PI sign-off.
