#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0
export CHAI_DOWNLOADS_DIR=/data/weights/chai1
export DISABLE_PANDERA_IMPORT_WARNING=True

CHAI_PY="/data/miniforge3/envs/chai1/bin/python"
MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
CHAI_OUT="<DATA_ROOT>/peptide_tag/r2_chai1"
MD_OUT="<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo"

mkdir -p "$CHAI_OUT" "$MD_OUT"

echo "[$(date -u +%FT%TZ)] Stage 1: Chai-1 v2.1 3-way bake-off controls on cloud:0"
"$CHAI_PY" "$SCRIPTS/run_chai1_controls_r2.py" \
  --out-root "$CHAI_OUT" \
  --device cuda:0

echo "[$(date -u +%FT%TZ)] Stage 2: Axis-2 310K (50 ns) + 350K (20 ns) apo 1x MD on cloud:0"
APO_SYSTEMS=(
  "spy001_dN1dC2_apo"
  "dog_apo"
  "r2_apo"
  "snoop_apo"
  "sdy_dC6_apo"
  "sdy_long_apo"
  "3kptN_apo"
)

for sys_name in "${APO_SYSTEMS[@]}"; do
  echo "[$(date -u +%FT%TZ)] Running ${sys_name} @ 310 K (50 ns)"
  "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" \
    --system "$sys_name" \
    --outdir "$MD_OUT" \
    --gpu-index 0 \
    --temp-k 310.0 \
    --duration-ns 50.0

  echo "[$(date -u +%FT%TZ)] Running ${sys_name} @ 350 K (20 ns)"
  "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" \
    --system "$sys_name" \
    --outdir "$MD_OUT" \
    --gpu-index 0 \
    --temp-k 350.0 \
    --duration-ns 20.0
done

touch "$MD_OUT/.done_gpu0_v21"
echo "[$(date -u +%FT%TZ)] GPU 0 queue COMPLETE."
