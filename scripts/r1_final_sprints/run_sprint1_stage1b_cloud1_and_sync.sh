#!/usr/bin/env bash
set -euo pipefail

# Run Sprint 1 Stage 1B AF3 (55 jobs) on cloud GPU 1 (alongside 0.85 GiB greedy OpenMM) and touch ready marker for work two-phase pull.
GPU_DEVICE="${GPU_DEVICE:-1}"
REPO="<DATA_ROOT>/peptide_tag"
SPRINT1_ROOT="$REPO/r1_final_sprints/sprint1"
AF3_PY="/data/miniforge3/envs/af3/bin/python"
SCRIPTS="$REPO/scripts/r1_final_sprints"

export CUDA_VISIBLE_DEVICES="$GPU_DEVICE"
export PATH="/data/miniforge3/envs/af3/bin:$PATH"
export PYTHONPATH="<DATA_ROOT>/peptide_tag/scripts/denovo_bakeoff_v21:${PYTHONPATH:-}"
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION="${XLA_PYTHON_CLIENT_MEM_FRACTION:-0.70}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"

echo "[$(date -u +%FT%TZ)] Launching Sprint 1 Stage 1B AF3 (55 jobs) on cloud GPU $GPU_DEVICE (MEM_FRACTION=$XLA_PYTHON_CLIENT_MEM_FRACTION)..."
"$AF3_PY" -u "$SCRIPTS/build_sprint1_denovo.py" \
  --out-root "$SPRINT1_ROOT" \
  --stage stage1b_af3 \
  --gpu-device 0 \
  --seeds 101 202 303 404 505 \
  --num-samples 5

touch "$SPRINT1_ROOT/.done_cloud1_sprint1_stage1b_ready"
echo "[$(date -u +%FT%TZ)] Sprint 1 Stage 1B AF3 COMPLETE on cloud GPU $GPU_DEVICE (.done_cloud1_sprint1_stage1b_ready touched)."
