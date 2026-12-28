# `peptide_tag` — Workflow Audit & Engineering Handover (`2026-12-21`)

**Purpose:** Zero-hunting master handover for the incoming AGY workflow-audit team. Already-approved `Wave-12A` + `Wave-12B2` runs keep GPUs greedily saturated; **NEW expensive workflow/design decisions** require `Carbon High` pre-execution approval.

---

## 1. New PI Governance & Mandatory `Carbon High` Pre-Audit Policy (`2026-12-21`)
Defined in [`AGENTS.md`](file://<CONTROL_ROOT>/peptide_tag/AGENTS.md):
- **Main Orchestrator:** `Gemini Neon (High)` (`gemini-4-neon-high`).
- **Mandatory `Carbon High` Pre-Execution Audit:** **ALL expensive decisions** — new design waves, major GPU MD/AF3/RFD4 launches, scoring/workflow revisions, or wet-lab order locks — **MUST** pass a **`Gemini Carbon (High)`** (`gemini-4-carbon-high`) adversarial audit beforehand. That `Carbon High` auditor has **full permission to spawn unlimited `Helium` helpers** to verify raw disk artifacts and search scientific literature (*tokens are never more expensive than big-run compute or wet-lab cost*).
- **Fast Routine Checks & Execution:** `Gemini Neon (High)` remains available for fast routine code/MD checks; routine coding/ops/docs use explicit `Gemini Helium (Low/Medium/High)` (NEVER pass `Model="flash"` or `Model="pro"`).
- **Frozen PI Bans (`AGENTS.md` top block):** NO `sfGFP`/`MBP` host AF3; `Fc + DLL4-C3` optional/deferred to end; `50 ns` apo MD cut (`310K/350K 5 ns` apo, `5 ns pH 5.5` only for buried `His`/borderline `pI`); `0-Cys`, AA-only orders, plain PBS `pH 5.5–8.0`; mandatory pre-filter FastRelax; ZERO ad-hoc Stage-1A waivers; `Spy003`/`Dog` benchmark cap on audits.

---

## 2. Newly Generated 1M-Context External Workflow Audit Brief
Identical full-content `.md` and `.txt` dossiers (biosafety-verified `0` trigger matches; uses `eh5` alias for `tox5` series in external copy):
- **Canonical FOR-PI home (`work`):**
  - `work:<DATA_ROOT>/protein-design/peptide_tag/deliverables/briefs/peptide_tag_external_workflow_audit_2026-12-21.md`
  - `work:<DATA_ROOT>/protein-design/peptide_tag/deliverables/briefs/peptide_tag_external_workflow_audit_2026-12-21.txt`
- **PI Windows Desktop copy (`<WORKSTATION>` via `vmhgfs-fuse`):**
  - `<WORKSTATION>:/mnt/hgfs/Desktop/peptide_tag_external_workflow_audit_2026-12-21.md`
  - `<WORKSTATION>:/mnt/hgfs/Desktop/peptide_tag_external_workflow_audit_2026-12-21.txt`
- **Mistakes & Hallucinations Log:**
  - `~/.gemini/MISTAKES_AND_HALLUCINATIONS_LOG.md`
  - `work:<DATA_ROOT>/protein-design/peptide_tag/deliverables/reports/MISTAKES_AND_HALLUCINATIONS_LOG_2026-12-21.md`
  - `<WORKSTATION>:/mnt/hgfs/Desktop/MISTAKES_AND_HALLUCINATIONS_LOG_2026-12-21.md`

*(Internal-to-external alias map: `Y66F_eh5_cN13Q` = `Y66F_tox5_cN13Q`, `Y66F_eh5_cN13Q_w11av2_31` = `Y66F_tox5_cN13Q_w11av2_31`, `eh_ke_arg_flag` = `toxsyn_flag`.)*

---

## 3. Machine Topology, GPU Policy & Active Services

| Machine | Role & Root Paths | Hardware / Envs | Hard Rules |
|---|---|---|---|
| **`<CONTROL_HOST>`** | Control plane ONLY: `<CONTROL_ROOT>/peptide_tag/` (`AGENTS.md`, `scripts/`, `docs/`, `runs/colab_md_queue/`) | Login/orchestration only (`50 GB` disk) | **STRICTLY NON-COMPUTE** (no scoring/ML/MD/heavy I/O) |
| **`work`** | Heavy data, CPU compute, canonical deliverables: `<DATA_ROOT>/peptide_tag/` & `<DATA_ROOT>/protein-design/peptide_tag/deliverables/` | `192` CPUs, `1.0 TiB` RAM, `A100-80GB`; envs `<DATA_ROOT>/miniforge3/envs/{mtgase_prep,qm_dft,torch,rfd4,mpnn,thermompnn,...}`; Rosetta `/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle` | Historically `work:0` untouched (Dec 18–20); **PI override `2026-12-21 01:19Z`: ALL GPU bans REMOVED — greedy `work:0` A100-80GB authorized** |
| **`cloud`** | Primary GPU compute: `<DATA_ROOT>/peptide_tag/runs/` | `48` CPUs, `377 GiB` RAM, `4× RTX 4090`; envs `/data/miniforge3/envs/{af3,rfd4,openmm,mpnn,chai1}`; AF3 `/data/weights/af3/af3.bin`; RFD4 `/data/cache/hf/hub/models--nvidia--RFD4-Proteina/snapshots/a06e2509c7033b010fc43614e9fd840303588502/model.safetensors` | **Greedy GPU takeover across ALL GPUs (`work:0` A100 80GB, `cloud:0,1,2,3` 4× RTX 4090, Colab `L4`):** invade/co-run on ANY GPU (including `cloud:2/3` shared with `qianxi`) for max ns/hour yield and take over GPU 2/3 immediately when external jobs finish (`FORBIDDEN_GPUS=frozenset()`, `ALLOWED_CLOUD_GPUS={0,1,2,3}`, `pt-cloud-gpu2-greedy.service` + `pt-cloud-gpu3-greedy.service` active); `cloud2` retired |
| **Colab `pt-md-1`** | Overflow MD worker (`endpoint gpu-l4-s-ut-ase1b0-1ofjaq5qfar2w`) | `NVIDIA L4` (`STANDARD`) | Managed via `pt-option1-colab-pool.service` |
| **`<WORKSTATION>`** | PI Linux client (`user df`) | SSHFS `~/mnt/work/protein-design/peptide_tag/deliverables/` | Never auto-rsync unless PI asks |

**Active `systemd --user` Services on `<CONTROL_HOST>`:**
- `pt-cloud-gpu01-slots2.service` (`active/running`) — `cloud:0,1` 2-slot MD overflow
- `pt-cloud-gpu2-greedy.service` (`active/running`) — `cloud:2` greedy MD overflow
- `pt-cloud-gpu3-greedy.service` (`active/running`) — `cloud:3` greedy MD overflow
- `pt-option1-colab-pool.service` (`active/running`) — Colab `L4` daemon (`colab_option1_pool.py`)
- *(Failed/retired legacy units `pt-cloud2-*`, `pt-cloud-colab-overflow`, `pt-cloud-gpu2-overflow` are inactive relics of retired `cloud2`.)*

---

## 4. Live Status of In-Flight Jobs (`2026-12-21T01:37Z`)
1. **`Wave-12B2` Stage-1A v2.1 (`work`):** **COMPLETED at `01:13 UTC`** (`473.1 s`, `workers=4`) -> Full funnel: `7,022` scanned -> `927` strict catalytic-stability pre-filter -> `43` CPU passers (`42` unique across `14` folds) -> `17/42` (`40.5%`) S1 `apo1x` -> `17/17` (`100%`) S2 `holo` -> S3 `af3_ok=9/17, p0b_ok=10/17, both_ok=4/17` -> **Stage-1A v2.1: `v21_pass=0/4 | triage_pass=0/4`!**
   - **Smoking-Gun `dpka` vs `cycA` Contradiction:** `L104_48_w12b2_11` (`holo=0.795, p0b=14/15, dG=-94.7, pack=0.663, sc=0.735, pKa_Acid=7.68, pKa_Lys=11.88, cycA=1.37, intA=7.71, RISM=0.217/0.090, AIMNet2=True, Track-C=11.44`) & `L104_48_w12b2_6` (`holo=0.828, p0b=13/15, dG=-104.6, pack=0.669, sc=0.721, pKa_Acid=7.93, pKa_Lys=11.86, cycA=1.19, intA=7.79, RISM=0.000/0.000, Track-C=9.55`) were BOTH rejected SOLELY by `dpka=4.21/3.93 > 3.7` despite bone-dry `RISM` and clean `cycA`! Meanwhile `L104_132_w12b2_1` (`d_E_D=4.77 Å, RISM=1.056`) & `L108_120_w12b2_12` (`d_E_D=5.88 Å, RISM=1.380, pack=0.577`) suffered AF3 triad drift.
   - Output: `work:<DATA_ROOT>/peptide_tag/runs/wave12b2_stage1a_v21_2026-12-21/{wave12b2_stage1a.json,wave12b2_stage1a.tsv,wave12b2_stage1a_with_trackc.json,w12b2_cloud_af3_metrics.json,run_w12b2_stage1a_v21.log}`
2. **`Wave-12A` Arm B RFD4 Detached 5-GPU Greedy Fleet (`01:37Z`, all surviving session kill):**
   - `cloud:0` Shard 4 (`PID 1064555`, `rfd4_out_B_gpu0_s4`, seeds `12451..12454`)
   - `cloud:1` Shard 2 (`PID 1054765`, `rfd4_out_B_gpu1`, seeds `12251..12254`)
   - `cloud:2` Shard 5 (`PID 1076011`, `rfd4_out_B_gpu2_s5`, seeds `12551..12554`, co-running w/ `qianxi`)
   - `cloud:3` Shard 6 (`PID 1077885`, `rfd4_out_B_gpu3_s6`, seeds `12651..12654`, co-running w/ `qianxi`)
   - `work:0` A100 Shard 3 (`PID 764502`, `rfd4_out_B_work0`, seeds `12351..12354`, `bs=16`)
   - `work` CPU: Shard 1 (`600/600` CIFs synced to `work:<DATA_ROOT>/peptide_tag/runs/wave12a_rfd4_hmid_2026-12-20/`) `filter_wave10_buried.py` finishing -> ready for `track_c_catalytic_geom.py` + `Wave-12B2` Two-Zone MPNN.
3. **Greedy Saturation Policy:** GPUs stay saturated greedily on already-approved `Wave-12A` + `Wave-12B2`; **NEW** expensive workflow/design decisions pass `Carbon High` pre-audit with unlimited `Helium` helpers.

---

## 5. Authoritative Pipeline Script Index (`<CONTROL_HOST>` & `work`)

| Stage | Script Path | Notes |
|---|---|---|
| **Step 0 (RFD4)** | `<CONTROL_HOST>:scripts/r1_final_sprints/run_wave12a_rfd4.py` | Arm A (`L104_216` H_mid stub) & Arm B (`spy003_planar_csec_helix`, `C_SEC=HELIX`) |
| **Step 0 (RFD4 Legacy)** | `<CONTROL_HOST>:scripts/r1_final_sprints/run_wave10_rfd4.py`, `filter_wave10_buried.py` | Wave-10 RFD4 + burial roof (`pre_mean_rasa<=0.08, k_rasa<=0.05`) |
| **Step 0 (Track-C)** | `work:<DATA_ROOT>/peptide_tag/runs/wave12b2_polar_reharvest_2026-12-20/track_c_catalytic_geom.py` | `PREFILTER_DEFAULTS` & `track_c_score` |
| **Step 1 (MPNN)** | `work:<DATA_ROOT>/peptide_tag/runs/wave12b2_polar_reharvest_2026-12-20/run_wave12b2_preaf3.py` | Two-Zone omit/bias + pre-AF3 Rosetta/PROPKA3/3D-RISM + `_select_diverse_w12b2` |
| **Step 1 (Buggy Ref)** | `work:<DATA_ROOT>/peptide_tag/runs/wave11d_deep_mpnn56_2026-12-20/run_wave11d.py` | Contains `_compute_distal_locks` pocket-unlock bug (`L155–L188`) |
| **Step 1 (Sibling)** | `work:<DATA_ROOT>/peptide_tag/runs/wave12b1_l104_326_siblings_2026-12-20/run_wave12b1.py` | Pocket-locked polar siblings |
| **Step 2 (Stage-1A)** | `<CONTROL_HOST>:scripts/r1_final_sprints/score_v21_pipeline.py`, `run_stage1a_v21_batch.py`, `run_fto_alignment_audit.py` | Canonical `Stage-1A v2.1/v3.0`, `_APO_FREESASA_CODE`, `evaluate_md_pillar3b_v21`, FTO (`64` seqs) |
| **Step 3 (2-Stage AF3)** | `work:<DATA_ROOT>/peptide_tag/runs/wave11b_2stage_2026-12-20/run_wave11b_2stage_af3.py` | `1s apo1x (check_core_nnhb=False proxy) -> 1s holo -> 10s rest` |
| **Step 4 (MD Runner)** | `<CONTROL_HOST>:scripts/r2_calibration/run_cloud_md_r2.py` (commit **`9f2f5e5`**) | Calibrated `b1_holo_neut_gate_pass`, OpenMM `8.6.1` `ff19SB+OPC`, dodecahedron |
| **Step 4 (TI Builder)** | `<CONTROL_HOST>:scripts/r2_calibration/build_ti_openmm.py` | Covalent TI bonds/angles/torsions + `xtb` + `ti_dft_esp_params.json` |
| **Step 4 (MD Queue)** | `<CONTROL_HOST>:scripts/r1_final_sprints/run_cloud_colab_overflow.py` (`584b2a5`), `enqueue_colab_stage_md.py`, `scripts/option1/colab_option1_pool.py` | Queue dir: `<CONTROL_HOST>:runs/colab_md_queue/{pending,running,done,failed,logs}/` |
| **Monitoring** | `<CONTROL_HOST>:scripts/watch_fleet_events.py`, `.agents/scripts/post_compact_guard.py` | Event watchdog & post-compact restore guard |

---

## 6. Master Control Datasets & Evidence Dossiers

- **Master 4-Axis Control Panel (`N=23` + `1` lit extra + `2` internal failures):**
  - `work:<DATA_ROOT>/peptide_tag/runs/locked13_audit_2026-12-18/xval_4axis_master.json`
  - `work:<DATA_ROOT>/peptide_tag/runs/locked13_audit_2026-12-18/xval_4axis_clean_maps_fp_fn.json`
- **Tier-1 / Tier-2 Cross-Validation & `b1_holo_neut` / `C1` Parity Controls:**
  - `work:<DATA_ROOT>/peptide_tag/results/xval_optionA/tier2/{tier2_xval_stats.json,tier2_ti_replicates.tsv,tier2_apo_replicates.tsv,v21_net_reliability_k2.json}`
  - `work:<DATA_ROOT>/peptide_tag/results/xval_2026-12-15/{tier1_af3_stats.json,tier1_chai1_stats.json}`
  - `work:<DATA_ROOT>/peptide_tag/runs/b1_holo_neut_2026-12-17/b1_holo_neut_ctl_*/*_summary.json` (`ctl_spy003`, `ctl_dog`, `ctl_snoopjr_dogc_bad`)
  - `work:<DATA_ROOT>/peptide_tag/runs/compact_parity_sprint_2026-12-17/c1_ti_md/c1_parity_*/*_summary.json`
  - `<CONTROL_HOST>:docs/{xval_reliability_tier_classification_2026-12-20.md,xval_reliable_subset_accuracy_2026-12-20.md,xval_n23_mechanistic_ground_truth_2026-12-15.md,perf_audit_gpu_fleet_2026-12-15.md,token_burn_forensic_audit_2026-12-20.md}`
- **FTO Patent Sequence Registry (`64` seqs):** `work:<DATA_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/{spy,competitor}_patented_seqs.json`

---

## 7. All `8` ORDER-LOCKED Genes — Exact Artifact Paths on `work` & `<CONTROL_HOST>`

| Locked Portfolio Group (Genes) | Evidence Dossier (`<CONTROL_HOST>`) | Stage-1A JSON (`work:<DATA_ROOT>/peptide_tag/runs/...`) | Stage-2 MD Dir (`work:<DATA_ROOT>/peptide_tag/runs/...`) |
|---|---|---|---|
| **`DogTag / DogCatcher`** (`2`) | `docs/xval_reliability_tier_classification_2026-12-20.md` | `locked13_audit_2026-12-18/xval_4axis_master.json` (`ctl_dog`) | `b1_holo_neut_2026-12-17/b1_holo_neut_ctl_dog_rep1/` & `compact_parity_sprint_2026-12-17/c1_ti_md/c1_parity_ctl_dog*` |
| **`L104_216_M23L_T5V_tL14Q`** (`+ shared Tag`) | `docs/evidence_dossier_overnight4_2026-12-19.md` | `l104_216_t5v_l14q_core_af3_2026-12-18/t5v_l14q_stage1a_v21.json` | `t5v_tl14q_stage2_md_2026-12-18/` |
| **`L104_216_M23L_T5V_tL14Q_sib_3`** (`3` w/ above + Tag) | `docs/evidence_dossier_overnight3_2026-12-20.md` | `mega64_af3_2026-12-18/stage1a_v21/flagship_siblings.json` | `t5v_sib3_stage2_md_2026-12-18/` |
| **`Y66F_tox5_cN13Q`** (`+ shared WT_Tag`) | `docs/evidence_dossier_prior3_2026-12-18.md` & `overnight4_2026-12-19.md` | `fasttrack_b1_af3_2026-12-18/fasttrack_b1_stage1a_v21.json` | `y66f_tox5_cn13q_wt_tag_stage2_md_2026-12-18/` (apo: `y66f_tox5_cn13q_ts9a_stage2_md_2026-12-18/`) |
| **`Y66F_tox5_cN13Q_w11av2_31`** (`3` w/ above + Tag) | `docs/HANDOFF.md` (`auditor-5 ACCEPTED`) | `wave11a_v2_polar_siblings_2026-12-20/assembled_jsons/Y66F_tox5_cN13Q_w11av2_31__holo.json` & `wave11a_v2_stage1a_v21_2026-12-20/` | `wave11a_v2_stage2_md_2026-12-20/` & `colab_overflow/colab_s3_Y66F_tox5_cN13Q_w11av2_31__b1_holo_neut_10ns/` |

---

## 8. Recent Wave Run Directories (`Wave-10` .. `Wave-12` on `work` & `cloud`)
- **Wave-10 (`work`):** `wave10{b..s}_reharvest_2026-12-{18,19,20}/`, `wave10{o,p,q,r,s}_stage1a_v21_2026-12-20/`, `wave10{d,f,g,o,p,q,r}_stage2_md_2026-12-{18,20}/`; raw RFD4 backfills on `cloud:<DATA_ROOT>/peptide_tag/runs/wave10_L104_L108_backfill_2026-12-18/` (`50,867` CIFs) & `work:.../wave10_cloud2_backfill_2026-12-18/` (`20,835` CIFs).
- **Wave-11 (`work`):** `wave11a_{distal,v2_polar}_siblings_2026-12-20/`, `wave11b_2stage_2026-12-20/`, `wave11b_r{1,2}_{stage1a_v21,stage2_md}_2026-12-20/`, `wave11c_l108_167_resurface_2026-12-20/`, `wave11c_stage2_md_2026-12-20/`, `wave11d_deep_mpnn56_2026-12-20/`, `wave11d_s{1,2,3}_stage1a_v21_2026-12-20/`, `wave11d_s{2,3}_stage2_md_2026-12-20/`, `wave11e_{stage1a_v21,stage2_md}_2026-12-20/`.
- **Wave-12 (`work` & `cloud`):** `wave12b1_l104_326_siblings_2026-12-20/`, `wave12b1_{stage1a_v21,stage2_md}_2026-12-20/`, `wave12b2_polar_reharvest_2026-12-20/`, `wave12b2_stage1a_v21_2026-12-21/`, `cloud:.../cloud_af3_burst_w12b2_42_2026-12-21/`, `cloud:.../wave12a_rfd4_hmid_2026-12-20/`.
- **Critical Tool Guard:** ALWAYS pass canonical `*_solvated.pdb` (NEVER `*_clean.pdb`) to `_APO_FREESASA_CODE`.
