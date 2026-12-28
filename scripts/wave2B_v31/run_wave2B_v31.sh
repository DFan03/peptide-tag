#!/usr/bin/env bash
set -euo pipefail

export HF_HOME="<DATA_ROOT>/hf_cache"
export HF_HUB_CACHE="<DATA_ROOT>/hf_cache/hub"
export HF_HUB_OFFLINE="1"
export TMPDIR="<DATA_ROOT>/tmp"
export CUDA_VISIBLE_DEVICES="0"
mkdir -p "$TMPDIR"

SCRIPTS_DIR="<DATA_ROOT>/peptide_tag/scripts/wave2B_v31"
OUT_ROOT="<DATA_ROOT>/peptide_tag/wave2B_v31"
mkdir -p "$OUT_ROOT"

MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
AF2_PY="<DATA_ROOT>/miniforge3/envs/af2/bin/python"

echo "[$(date -u +%FT%TZ)] === Starting Wave-2B v3.1 Three-Arm Frontier Bake-Off ==="
"$MPNN_PY" "$SCRIPTS_DIR/armAC_rfd4_v31.py" --out-root "$OUT_ROOT/armAC" --gpu-device 0
"$AF2_PY" "$SCRIPTS_DIR/armB_colabdesign_v31.py" --out-root "$OUT_ROOT/armB"
"$MPNN_PY" "$SCRIPTS_DIR/run_wave2B_v31_funnel.py" --out-root "$OUT_ROOT" --gpu-device 0
echo "[$(date -u +%FT%TZ)] === Wave-2B v3.1 COMPLETE ==="
