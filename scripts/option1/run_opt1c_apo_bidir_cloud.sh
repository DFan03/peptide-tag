#!/usr/bin/env bash
set -uo pipefail

# Option 1 Part C: Stage (i) Bidirectional Unbiased Apo MD (dt = 2.0 fs, NO HMR)
# Usage: bash run_opt1c_apo_bidir_cloud.sh [gpu0|gpu1|all] [gpu_index]
# DO NOT RUN until Neon dry tests pass and Main approves launch!

SHARD="${1:-gpu1}"
GPU_IDX="${2:-1}"
export CUDA_VISIBLE_DEVICES="$GPU_IDX"

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPT="<DATA_ROOT>/peptide_tag/scripts/option1/run_apo_bidir_md.py"
INP="<DATA_ROOT>/peptide_tag/option1_apo/inputs"
OUT="<DATA_ROOT>/peptide_tag/option1_apo/runs"
mkdir -p "$OUT"

run_stage() {
  local run_tag="$1"
  local sys_key="$2"
  local inp_file="$3"
  local holo_file="$4"
  local temp_k="$5"
  local dur_ns="$6"
  local done_file="$OUT/$run_tag/.done_${run_tag}"
  if [[ -f "$done_file" ]]; then
    echo "[$(date -u +%FT%TZ)] SKIP $run_tag ($done_file exists)"
    return 0
  fi
  echo "[$(date -u +%FT%TZ)] START $run_tag (GPU=$GPU_IDX, T=${temp_k}K, ${dur_ns}ns, dt=2.0fs)"
  if "$MD_PY" "$SCRIPT" \
      --run-tag "$run_tag" \
      --sys-key "$sys_key" \
      --input-struct "$INP/$inp_file" \
      --holo-cif "$INP/$holo_file" \
      --outdir "$OUT" \
      --temp-k "$temp_k" \
      --duration-ns "$dur_ns" \
      --dt-fs 2.0 \
      --save-ps 50.0 \
      --platform CUDA \
      --gpu-index 0; then
    echo "[$(date -u +%FT%TZ)] DONE $run_tag"
  else
    echo "[$(date -u +%FT%TZ)] FAILED $run_tag" >&2
    return 1
  fi
}

if [[ "$SHARD" == "gpu1" || "$SHARD" == "all" ]]; then
  # Priority order on cloud:1 — closed-start bb08_s1 first for fastest #1 kinetic verdict
  run_stage "mpnn3_apo_closed_310K"  "bb08_s1_mpnn3" "mpnn3_apo_closed.cif"  "mpnn3_holo.cif"    310.0 50.0
  run_stage "mpnn3_apo_closed_350K"  "bb08_s1_mpnn3" "mpnn3_apo_closed.cif"  "mpnn3_holo.cif"    350.0 20.0
  run_stage "res3_apo_closed_310K"   "bb08_s1_res3"  "res3_apo_closed.cif"   "res3_holo.cif"     310.0 50.0
  run_stage "res3_apo_closed_350K"   "bb08_s1_res3"  "res3_apo_closed.cif"   "res3_holo.cif"     350.0 20.0
  run_stage "mpnn3_apo_open_310K"    "bb08_s1_mpnn3" "mpnn3_apo_open.cif"    "mpnn3_holo.cif"    310.0 50.0
  run_stage "res3_apo_open_310K"     "bb08_s1_res3"  "res3_apo_open.cif"     "res3_holo.cif"     310.0 50.0
  run_stage "v43_bb03_apo_open_310K" "v43_bb03"      "v43_bb03_apo_open.pdb" "v43_bb03_holo.cif" 310.0 50.0
  run_stage "spy003_apo_closed_310K" "spy003"        "spy003_apo_closed.cif" "spy003_holo.cif"   310.0 50.0
  run_stage "spy003_apo_open_310K"   "spy003"        "spy003_apo_open.pdb"   "spy003_holo.cif"   310.0 50.0
  run_stage "bb04_v04_apo_open_310K" "bb04_v04"      "bb04_v04_apo_open.cif" "bb04_v04_holo.cif" 310.0 50.0
  run_stage "mpnn3_apo_open_350K"    "bb08_s1_mpnn3" "mpnn3_apo_open.cif"    "mpnn3_holo.cif"    350.0 20.0
  run_stage "res3_apo_open_350K"     "bb08_s1_res3"  "res3_apo_open.cif"     "res3_holo.cif"     350.0 20.0
  run_stage "bb04_v04_apo_open_350K" "bb04_v04"      "bb04_v04_apo_open.cif" "bb04_v04_holo.cif" 350.0 20.0
  run_stage "spy003_apo_closed_350K" "spy003"        "spy003_apo_closed.cif" "spy003_holo.cif"   350.0 20.0
  touch "$OUT/.done_opt1c_cloud_gpu1"
  echo "[$(date -u +%FT%TZ)] ALL gpu1 Option 1C jobs complete (.done_opt1c_cloud_gpu1)"
fi

if [[ "$SHARD" == "gpu0" || "$SHARD" == "all" ]]; then
  # Optional rep2 / 100ns extensions once gpu0 frees
  run_stage "mpnn3_apo_closed_310K_rep2"  "bb08_s1_mpnn3" "mpnn3_apo_closed.cif"  "mpnn3_holo.cif"    310.0 100.0
  run_stage "res3_apo_open_310K_rep2"     "bb08_s1_res3"  "res3_apo_open.cif"     "res3_holo.cif"     310.0 100.0
  run_stage "bb04_v04_apo_open_310K_rep2" "bb04_v04"      "bb04_v04_apo_open.cif" "bb04_v04_holo.cif" 310.0 100.0
  touch "$OUT/.done_opt1c_cloud_gpu0"
fi
