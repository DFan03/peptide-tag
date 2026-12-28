#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=1

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
MC_OUT="<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti"

mkdir -p "$MC_OUT"

echo "[$(date -u +%FT%TZ)] Phase 1: Neutral-triad MC_0 50 ns controls (ff19SB+OPC) on cloud:1"
MC_SYSTEMS=(
  "4mli_holo_mc_4h"
  "dog_holo_mc_5h"
  "spy003_holo_mc_4h"
  "snoop_holo_mc_5h"
  "lemon_holo_mc_4h"
  "spy001_sdytag_holo_mc_4h"
  "spy001_f75v_f92a_i3y_mc_4h"
  "dnipb1_holo_mc_5h"
)

for sys_name in "${MC_SYSTEMS[@]}"; do
  echo "[$(date -u +%FT%TZ)] Running MC_0 ${sys_name} (50 ns)"
  "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" \
    --system "$sys_name" \
    --outdir "$MC_OUT" \
    --gpu-index 1 \
    --duration-ns 50.0
done

echo "[$(date -u +%FT%TZ)] Checking for DFT-ESP TI params before Phase 2 TI runs..."
ls -la "$SCRIPTS"/*params.json || true

echo "[$(date -u +%FT%TZ)] Phase 2: Covalent Zwitterionic TI (20 ns) controls on cloud:1"
TI_JOBS=(
  "ti_4mli_4h:1"
  "ti_4mli_4h:2"
  "ti_4mli_3h:1"
  "ti_dog_5h:1"
  "ti_dog_5h:2"
  "ti_spy003_4h:1"
  "ti_spy003_4h:2"
  "ti_snoop_5h:1"
  "ti_snoop_5h:2"
)

for item in "${TI_JOBS[@]}"; do
  sys_name="${item%%:*}"
  rep="${item##*:}"
  echo "[$(date -u +%FT%TZ)] Running TI ${sys_name} rep ${rep} (20 ns)"
  "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" \
    --system "$sys_name" \
    --outdir "$MC_OUT" \
    --gpu-index 1 \
    --replicate "$rep" \
    --duration-ns 20.0
done

touch "$MC_OUT/.done_gpu1_v21"
echo "[$(date -u +%FT%TZ)] GPU 1 queue COMPLETE."
