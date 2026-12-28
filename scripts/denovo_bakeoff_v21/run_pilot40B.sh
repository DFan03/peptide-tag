#!/usr/bin/env bash
set -euo pipefail

OUT_ROOT="<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40B_codesign"
SCRIPT="<DATA_ROOT>/peptide_tag/scripts/denovo_bakeoff_v21/run_pilot40B_codesign.py"
MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"

export CUDA_VISIBLE_DEVICES=0
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.70
export PYTHONUNBUFFERED=1
export TMPDIR="<DATA_ROOT>/tmp"
mkdir -p "$OUT_ROOT" "$TMPDIR"

echo "[run_pilot40B.sh] Starting at $(date -u +%Y-%m-%dT%H:%M:%SZ)"
"$MPNN_PY" "$SCRIPT" \
  --out-root "$OUT_ROOT" \
  --seqs-per-bb 32 \
  --stage1-temp 0.15 \
  --stage2-batch 16 \
  --stage2-temp 0.35 \
  --gpu-device 0 \
  --stage all
echo "[run_pilot40B.sh] Finished at $(date -u +%Y-%m-%dT%H:%M:%SZ)"
