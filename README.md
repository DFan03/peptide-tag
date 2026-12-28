# `peptide_tag` — FTO-Clean `0-Cys` Spontaneous Covalent Tag–Catcher Pipeline

> De novo design of patent-free, cysteine-free (`0-Cys`) `14-aa` peptide tags and `92–108 aa` universal Catchers forming spontaneous isopeptide bonds in standard PBS (`pH 5.5–8.0`, `4–37 °C`), with bare `+0 aa` fusion clearance.

---

## The Problem

Existing spontaneous covalent peptide-tag systems (`SpyTag/SpyCatcher`, `DogTag/DogCatcher`, `SnoopTag/SnoopCatcher`) face patent-estate constraints and often rely on multi-domain or legacy scaffolds. Designing a **clean-room, de novo, `0-Cys` tag–catcher pair** from scratch requires simultaneously optimizing four coupled constraints:

1. **Spontaneous catalysis:** Correct `Lys–Asp/Asn–Glu` triad geometry, elevated catalytic acid `pKa` (`>= 6.2`), and low active-site water occupancy so nucleophilic addition proceeds in bulk PBS (`pH 5.5–8.0`).
2. **Apo groove openness:** De novo beta-sandwich/helical Catchers frequently pass holo co-folding yet pinch their binding groove shut in the `apo` state—blocking tag entry.
3. **Fusion geometry (`+0 aa` drop-in):** Tag termini must exit cleanly (`exit cone >= 60.0°`, `min_term_dist >= 6.0 Å`) without steric clashes against cargo proteins.
4. **High throughput without wasted burst GPU spend:** Exhaustive explicit-solvent MD across thousands of backbones quickly saturates GPUs unless CPU pre-filtering and Zone-2 replicate triage prune failures early.

---

## How This Pipeline Solves It (`v3.1.1`)

- **Pre-Computed CPU Step 1:** `RFD4` backbones are deduplicated (`0.01 Å` CA hash + TM clustering), redesigned with `SolubleMPNN` (`0 Cys`, `0 N-X-S/T`, `0` furin sites), relaxed with Rosetta `FastRelax`, and scored with `PROPKA3` (`pKa >= 6.2`) on local CPUs before any burst GPU allocation.
- **Calibrated Multi-Seed AF3 + Layer-B Logit (`Stage-1A`):** `7`-seed AF3 (`3 holo + 1 apo1x + 1 apo2x + 2 scrambled-tag controls`) paired with a `6`-family Leave-One-Family-Out (`LOFamO`) calibrated logit (`tau_s2_lock >= 0.0618`) ranks candidates monotonically.
- **Depth-First `1 -> 3` Zone-2 MD Funnel (`Stage-2`):** `Stage-2A` (`10 ns` `b1_holo_neut`) runs `1` pilot replicate per parent backbone, auto-prunes clear misses (`p_dnz < 0.65` or `fitcore_rmsd > 4.5 Å`), and triggers `2` additional replicates only for Zone-2 contenders—followed by `Stage-2B` (`3×2 ns` TI-restrained catalytic geometry) and `Stage-2C` (`5 ns` `apo 310K/350K` FreeSASA stability).
- **5-Method `APO` Cleft-Collapse Stress Test:** Cross-checks finalists across `AF3`, `Boltz-2`, `Chai-1`, `AF2 Free`, and `AF2 Initial Guess` (MSA-free & template-free) to flag hidden inward groove pinches before wet-lab synthesis.

---

## Workflow Overview

```mermaid
flowchart TD
    S0["Step 0: RFD4 Backbones + 0.01 A CA Dedup & FTO Screen"] --> S1["Step 1 (CPU): SolubleMPNN + Rosetta FastRelax + PROPKA3"]
    S1 --> P0["Step 2: Pillar 0b Multi-Seed AF3"]
    P0 --> S1A["Step 3: Stage-1A 7-Seed AF3 + Layer-B Logit"]
    S1A --> S2A["Stage-2A: 10 ns b1_holo_neut MD (1 -> 3 Zone-2 Reps)"]
    S2A --> S2B["Stage-2B: 3x2 ns TI Catalytic Geometry MD"]
    S2B --> S2C["Stage-2C: 5 ns apo 310K/350K + FreeSASA + Exit Cone"]
    S2C --> APO["5-Method APO Cleft-Collapse Stress Test"]
    APO --> ORD["Locked AA-Only Blinded Wet-Lab Order"]
```

<p align="center">
  <img src="docs/img/peptide_tag_3d_gallery.png" alt="peptide_tag 3D Structural Workflow Gallery" width="88%" />
</p>
<p align="center"><em>End-to-end 3D design stages: domain split, apo vs. holo groove engagement, SolubleMPNN hydrophobic-to-hydrophilic resurfacing, and RFD4 co-design.</em></p>

---

## What Makes It Different

1. **Zero-Waste Burst GPU Architecture:** Pre-computing CPU Step 1 on local servers (`work`, 192 cores) and co-locating `4.6 GB` AF3 jobs alongside dual-slot OpenMM MD on `RTX 4090`s (`1.76–1.99×` slot concurrency) drove `99.3%` burst credit utilization (`4m 17s` safety margin before cutoff).
2. **Fail-Closed Gate Authority (`v3.1.1`):** All thresholds are frozen in [`config/gates_v3_1_1_locked.yaml`](config/gates_v3_1_1_locked.yaml) (`sha256: 183776b2fa0c`) with zero ad-hoc waivers and full `pytest` control-symmetry parity.
3. **Prospective `APO` Cleft Audit:** Caught `-1.30` to `-1.78 Å` inward groove pinches missed by global `core_rmsd` across 5 independent predictors.

---

## Results & Efficiency

### `v3.1.1` Pure-Production Compute & Hardware Breakdown (`2026-12-14` to `12-23` UTC)

Sources: `deliverables/html/compute_consumption_report_zh_2026-12-23.html` & `deliverables/reports/round1_final_handover_2026-12-23.md` (`work`)

| Hardware Tier | Role in `v3.1.1` | Completed Units | Physical GPU-h | Slot-h (Concurrency) | Notes |
|---|---|---:|---:|---:|---|
| **`work:0` (A100 80GB)** | `RFD4` (`6,000` CIFs) + `AF3` 7-seed batches | `40` RFD4 + `70` AF3 | `10.12 h` | `10.12 h` (`1.0×`) | `9.64 h` RFD4 + `0.48 h` AF3 |
| **`cloud1` (`4× RTX 4090`)** | `Stage-2` OpenMM MD (`b1` / `ti` / `apo`) | `271` MDs | `121.86 h` | `213.87 h` (`1.76×`) | Dual-slot 4090 MD |
| **`cloud2` (`5× RTX 4090`)** | Co-located `AF3` (`51` batches) + `Stage-2` MD (`122`) | `51` AF3 + `122` MD | `47.7–68.17 h` | `96.09 h` MD (`1.99×`) | Deduped union physical hours; `99.3%` burn (`9.70 cr/h`) |
| **Colab `NVIDIA L4`** | `Stage-2` OpenMM MD (`b1` / `ti` / `apo`) | `35` MDs | `23.09 h` | `23.09 h` (`1.0×`) | Drained queue (`863` total Colab MD tasks done) |
| **Total Pure Production** | **End-to-end steady-state funnel** | **`17` `ORDER-LOCKED`** | **`202.8–223.2 h`** | — | **`11.9–13.1` GPU-h / finalist** (`22.5–24.8 h` / ordered pair; **`2.99` 4090-h** direct MD / winner) |

### Measured Per-Stage Unit Timings & Funnel Yield

Sources: `deliverables/reports/v311_overnight_e2e_validation_and_cloud_sizing_2026-12-22.md` & `compute_consumption_report_zh_2026-12-23.html`

| Stage / Pool | Sample Size | Measured Median Time | Funnel Yield / Key Metric |
|---|---:|---:|---|
| **`RFD4` backbone gen (A100)** | `6,000` CIFs | `5.78 s / CIF` (`622/h`) | Step-0 prep + `0.01 Å` TM dedup (`600` CIFs -> `34.95 s`, 16 workers) |
| **`AF3` 7-seed prediction (A100)** | `70` candidates | `24.89 s / cand` | `0.007` GPU-h / candidate |
| **`b1_holo_neut` `10 ns` MD (4090 slot)** | `168` (`17` sizing) | `60.85 min` (`70.62 min` sizing) | `240.8 ns/day` median throughput |
| **`ti_2ns` `2 ns` MD (4090 slot)** | `208` (`15` sizing) | `29.48 min` (`28.17 min` sizing) | `148.2 ns/day` median throughput |
| **`apo_310K` / `apo_350K` `5 ns` MD** | `67` / `72` | `34.78` / `35.00 min` | `324.8` / `291.4 ns/day` |
| **Scaffold Pool: `rfd4_out_B`** | `45` backbones (`B1+B2`) | `25.8 min` Step 1 | **`0.0%` (`0/45`)** backbone-to-lock (`ros_dG > -58 REU` rejected `96.1%`) |
| **Scaffold Pool: `w10o_flapfree`** | `65` backbones (`B3`) | `24.5 min` Step 1 | **`4.6%` (`3/65`)** backbone-to-lock; **`50.0%` (`3/6`)** S1A-to-lock |

**Delivered Round-1 Package (`2026-12-23`):** `17` `ORDER-LOCKED` candidates across `15` backbones -> **`9` `PASS_3REP` de novo `KD` pairs + `1` blinded `Dog` control** (`20` AA-only genes, `0` Cys, `0` DNA).

---

## Quick Start

```bash
# 1. Verify locked v3.1.1 gate table & control-plane status (login node safe)
python3 scripts/render_gates_doc.py --check
python3 scripts/ops.py status

# 2. Enqueue GPU jobs via the shared multi-GPU fleet queue
python3 ~/.gemini/skills/it-ops/scripts/gpu_fleet_queue.py enqueue \
  --job-id pt_stage1a_batch \
  --job-type af3 \
  --vram-mib 16000 \
  --command "python3 scripts/score_v31_candidate.py --gpu {gpu_id}"

# 3. Run unit & gate-parity tests on the compute server
ssh <GPU_HOST> "cd <DATA_ROOT>/protein-design/peptide_tag && pytest tests/test_control_symmetry.py"
```

---

## Repo Layout

```text
peptide_tag/
├── AGENTS.md                        # v3.1.1 governance & auto-generated gate table
├── config/gates_v3_1_1_locked.yaml  # Frozen gate authority (sha256 183776b2fa0c)
├── project_paths.json               # Control-plane vs. work deliverable mapping
├── scripts/
│   ├── v3_gates.py & render_gates_doc.py  # Locked gate loader & Markdown renderer
│   ├── score_v31_candidate.py       # Stage-1A + Layer-B logit scoring
│   ├── run_depth_first_stage2_orchestrator.py  # Zone-2 1->3 MD orchestrator
│   ├── burst/                       # Multi-node streamers, deduplicators & fleet relays
│   ├── denovo_bakeoff_v21/ & r1_final_sprints/ # Step-0/1/2/3 pipeline runners
│   └── ops.py & watch_fleet_events.py
├── docs/                            # HANDOFF.md, FTO summaries & docs/img/ gallery
└── tests/                           # Gate, symmetry & deduplication test suite
```

---

## License

Released under the [MIT License](LICENSE).
