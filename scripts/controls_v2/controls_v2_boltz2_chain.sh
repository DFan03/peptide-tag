#!/usr/bin/env bash
set -euo pipefail
export TZ=UTC
export TMPDIR=<DATA_ROOT>/tmp
mkdir -p "${TMPDIR}"

export CUDA_VISIBLE_DEVICES=0
SCRIPT_DIR="<DATA_ROOT>/peptide_tag/scripts/controls_v2"
OUT_DIR="<DATA_ROOT>/peptide_tag/controls_v2/boltz2"
mkdir -p "${OUT_DIR}"

WAIT_PID="${1:-4093763}"
if kill -0 "${WAIT_PID}" 2>/dev/null; then
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Waiting cleanly for controls_v1 PID ${WAIT_PID} to finish..."
  while kill -0 "${WAIT_PID}" 2>/dev/null; do
    sleep 15
  done
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] PID ${WAIT_PID} finished. Starting controls_v2 immediately (0s idle gap)."
else
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] PID ${WAIT_PID} already finished. Starting controls_v2 immediately."
fi

<DATA_ROOT>/miniforge3/envs/boltz2/bin/python "${SCRIPT_DIR}/run_boltz2_controls_v2.py" \
  --controls-json "${SCRIPT_DIR}/controls_v2_verified.json" \
  --outdir "${OUT_DIR}" \
  --cache <DATA_ROOT>/pd/weights/boltz2 \
  --boltz-bin <DATA_ROOT>/miniforge3/envs/boltz2/bin/boltz \
  --diffusion-samples 5

touch "${OUT_DIR}/.done_all"
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Completed Round 1C controls_v2 Boltz-2 expansion"
