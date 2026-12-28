#!/usr/bin/env bash
set -euo pipefail
export TZ=UTC
export TMPDIR=<DATA_ROOT>/tmp
mkdir -p "${TMPDIR}"

export CUDA_VISIBLE_DEVICES=0
SCRIPT_DIR="<DATA_ROOT>/peptide_tag/scripts/controls_v1"
OUT_DIR="<DATA_ROOT>/peptide_tag/controls_v1/boltz2"
mkdir -p "${OUT_DIR}"

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting Tier-0 Boltz-2 batch on work GPU ${CUDA_VISIBLE_DEVICES}"
<DATA_ROOT>/miniforge3/envs/boltz2/bin/python "${SCRIPT_DIR}/run_boltz2_controls.py" \
  --controls-json "${SCRIPT_DIR}/controls_verified.json" \
  --outdir "${OUT_DIR}" \
  --cache <DATA_ROOT>/pd/weights/boltz2 \
  --boltz-bin <DATA_ROOT>/miniforge3/envs/boltz2/bin/boltz \
  --diffusion-samples 5

touch "${OUT_DIR}/.done_all"
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Completed Tier-0 Boltz-2 batch"
