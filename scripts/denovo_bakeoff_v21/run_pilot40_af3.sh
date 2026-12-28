#!/usr/bin/env bash
set -euo pipefail

OUT_ROOT="<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40_af3"
SCRIPT="<DATA_ROOT>/peptide_tag/scripts/denovo_bakeoff_v21/run_af3_pilot40_validation.py"
PY="/opt/soft/anaconda3/envs/af3/bin/python"

export CUDA_VISIBLE_DEVICES=0
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.70
export PYTHONUNBUFFERED=1

mkdir -p "$OUT_ROOT"
echo "[run_pilot40_af3.sh] Starting at $(date -u +%Y-%m-%dT%H:%M:%SZ)"
"$PY" "$SCRIPT" \
  --out-root "$OUT_ROOT" \
  --gpu-device 0 \
  --seeds 101 \
  --num-samples 5
echo "[run_pilot40_af3.sh] Finished at $(date -u +%Y-%m-%dT%H:%M:%SZ)"
