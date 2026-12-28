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

echo "[$(date -u +%FT%TZ)] === Resuming Wave-2B v3.1 Three-Arm Frontier Bake-Off ==="
if [[ -f "$OUT_ROOT/armAC/armA_top12.json" && -f "$OUT_ROOT/armAC/armC_top12.json" && -f "$OUT_ROOT/armAC/armAC_all_scored.json" ]]; then
  echo "[$(date -u +%FT%TZ)] [Resume] Skipping completed Arm A/C (armA_top12.json & armC_top12.json exist)"
else
  "$MPNN_PY" "$SCRIPTS_DIR/armAC_rfd4_v31.py" --out-root "$OUT_ROOT/armAC" --gpu-device 0
fi

if [[ -f "$OUT_ROOT/armB/armB_top12.json" ]]; then
  echo "[$(date -u +%FT%TZ)] [Resume] Skipping completed Arm B (armB_top12.json exists)"
else
  "$AF2_PY" "$SCRIPTS_DIR/armB_colabdesign_v31.py" --out-root "$OUT_ROOT/armB"
fi

if [[ -f "$OUT_ROOT/.done_wave2B_v31" ]]; then
  echo "[$(date -u +%FT%TZ)] [Resume] Wave-2B v3.1 already marked .done_wave2B_v31"
else
  "$MPNN_PY" "$SCRIPTS_DIR/run_wave2B_v31_funnel.py" --out-root "$OUT_ROOT" --gpu-device 0
fi
echo "[$(date -u +%FT%TZ)] === Wave-2B v3.1 RESUME COMPLETE ==="
