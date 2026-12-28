#!/usr/bin/env bash
set -euo pipefail

# Run Sprint 2 Stage 1 on cloud GPU 2 (safe alongside 2x foreign gmx) and touch .done_cloud2_sprint2_stage1_ready for work pull.
GPU_DEVICE="${GPU_DEVICE:-2}"
REPO="<DATA_ROOT>/peptide_tag"
OUT_ROOT="$REPO/runs/sprint2_pf01345_t5r8"

export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION="${XLA_PYTHON_CLIENT_MEM_FRACTION:-0.55}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"

echo "[$(date -u +%FT%TZ)] Launching Sprint 2 Stage 1 on cloud GPU $GPU_DEVICE (MEM_FRACTION=$XLA_PYTHON_CLIENT_MEM_FRACTION)..."
bash "$REPO/scripts/r1_final_sprints/run_sprint2_gpu_pipeline.sh" \
  --mode gpu-cloud-stage1 \
  --gpu-device "$GPU_DEVICE" \
  --out-root "$OUT_ROOT"

touch "$OUT_ROOT/.done_cloud2_sprint2_stage1_ready"
echo "[$(date -u +%FT%TZ)] Sprint 2 Stage 1 COMPLETE on cloud GPU $GPU_DEVICE (.done_cloud2_sprint2_stage1_ready touched)."
