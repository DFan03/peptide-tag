#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=1
export OPENMM_CUDA_COMPILER=/usr/local/cuda/bin/nvcc || true

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
REPO="<DATA_ROOT>/peptide_tag"
XVAL_DIR="$REPO/scripts/xval_optionA"
OUT_ROOT="$REPO/xval_tier2/runs"
LOG_ROOT="$REPO/xval_tier2/logs"

mkdir -p "$OUT_ROOT" "$LOG_ROOT"

echo "[$(date -u +%FT%TZ)] Starting Tier 2 Backfill Shard on cloud:1 (CUDA_VISIBLE_DEVICES=1, Policy A + dodecahedron + direct-step)"
"$MD_PY" -u "$XVAL_DIR/run_tier2_md.py" \
  --run-shard "$XVAL_DIR/shards/shard_cloud1_backfill.json" \
  --outdir "$OUT_ROOT" \
  --pdb-cache "$REPO/r2_md/pdb_cache" \
  --params-dir "$REPO/scripts/r2_calibration" \
  --inputs-dir "$REPO/xval_tier2/inputs" \
  --controls-json "$REPO/scripts/controls_v3/controls_v3_unified.json" \
  --gpu-index 0 \
  --dt-fs 1.5 \
  --eq-dt-fs 1.0 \
  --box-shape dodecahedron \
  --eq-preset standard \
  --direct-step \
  --skip-missing-tier1

touch "$REPO/xval_tier2/.done_xval_tier2_cloud_gpu1_backfill"
echo "[$(date -u +%FT%TZ)] Tier 2 Backfill Shard (cloud:1) COMPLETE."
