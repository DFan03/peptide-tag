#!/usr/bin/env bash
set -euo pipefail

export HF_HOME="<DATA_ROOT>/hf_cache"
export HF_HUB_CACHE="<DATA_ROOT>/hf_cache/hub"
export HF_HUB_OFFLINE="1"
export TMPDIR="<DATA_ROOT>/tmp"
export CUDA_VISIBLE_DEVICES="0"
mkdir -p "$TMPDIR"

SCRIPTS_DIR="<DATA_ROOT>/peptide_tag/scripts/wave3_v32"
OUT_ROOT="<DATA_ROOT>/peptide_tag/wave3_v32"
mkdir -p "$OUT_ROOT"

MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
AF2_PY="<DATA_ROOT>/miniforge3/envs/af2/bin/python"
RUN_ARMB="${RUN_ARMB:-1}"

echo "[$(date -u +%FT%TZ)] === Starting Wave-3 v3.2 Pipeline (RUN_ARMB=$RUN_ARMB) ==="
"$MPNN_PY" "$SCRIPTS_DIR/wave3A1_bb06_mature.py" --out-root "$OUT_ROOT/bb06_mature" --gpu-device 0
"$MPNN_PY" "$SCRIPTS_DIR/wave3A2_bb02_cradle.py" --out-root "$OUT_ROOT/bb02_cradle" --gpu-device 0
if [[ "$RUN_ARMB" == "1" ]]; then
  "$AF2_PY" "$SCRIPTS_DIR/armB_colabdesign_v32.py" --out-root "$OUT_ROOT/armB_v32"
else
  echo "[$(date -u +%FT%TZ)] Skipping Arm B v3.2 (RUN_ARMB=$RUN_ARMB); continuing 3A1+3A2 uninterrupted."
fi
"$MPNN_PY" "$SCRIPTS_DIR/run_wave3_v32_funnel.py" --out-root "$OUT_ROOT" --gpu-device 0
echo "[$(date -u +%FT%TZ)] === Wave-3 v3.2 COMPLETE ==="
