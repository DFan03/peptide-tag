#!/usr/bin/env bash
set -euo pipefail
export TZ=UTC
export TMPDIR=<DATA_ROOT>/tmp
mkdir -p "${TMPDIR}"

GPU_ID="${1:?Usage: run_cloud_md.sh <0|1>}"
SCRIPT_DIR="<DATA_ROOT>/peptide_tag/scripts/controls_v1"
PY="/data/miniforge3/envs/openmm/bin/python"
CACHE="<DATA_ROOT>/peptide_tag/controls_v1/pdb_cache"

if [[ "${GPU_ID}" == "0" ]]; then
  export CUDA_VISIBLE_DEVICES=0
  OUT_DIR="<DATA_ROOT>/peptide_tag/controls_v1/md_gpu0"
  SYSTEMS=("4mli_holo" "4mli_apo")
elif [[ "${GPU_ID}" == "1" ]]; then
  export CUDA_VISIBLE_DEVICES=1
  OUT_DIR="<DATA_ROOT>/peptide_tag/controls_v1/md_gpu1"
  SYSTEMS=("dog_holo" "r2_apo")
else
  echo "ERROR: GPU_ID must be 0 or 1 (never touch colleague GPUs 2 or 3)" >&2
  exit 2
fi

mkdir -p "${OUT_DIR}" "${CACHE}"

for SYS in "${SYSTEMS[@]}"; do
  if [[ -f "${OUT_DIR}/.done_${SYS}" ]]; then
    echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] SKIP ${SYS} (already done)"
    continue
  fi
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] START ${SYS} on cloud GPU ${CUDA_VISIBLE_DEVICES} (50 ns)"
  "${PY}" "${SCRIPT_DIR}/openmm_prep_and_md.py" \
    --system "${SYS}" \
    --outdir "${OUT_DIR}" \
    --pdb-cache "${CACHE}" \
    --duration-ns 50.0 \
    --save-ps 50.0 \
    --dt-fs 4.0 \
    --hmr-mass 4.0
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] FINISHED ${SYS} on cloud GPU ${CUDA_VISIBLE_DEVICES}"
done

touch "${OUT_DIR}/.done_all"
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] ALL DONE on cloud GPU ${GPU_ID}"
