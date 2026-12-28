#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
REPO="<DATA_ROOT>/peptide_tag"
XVAL_DIR="$REPO/scripts/xval_optionA"
OUT_ROOT="$REPO/xval_tier2/runs"
LOG_ROOT="$REPO/xval_tier2/logs"

mkdir -p "$OUT_ROOT" "$LOG_ROOT"

echo "[$(date -u +%FT%TZ)] Staged Tier 2 Shard A on cloud:0 — waiting at 0 GPU for .done_xval_tier1_chai1..."
while true; do
  FOUND_SENT=$(find "$REPO" -maxdepth 3 -name '.done_xval_tier1_chai1*' 2>/dev/null | head -n 1 || true)
  if [[ -n "$FOUND_SENT" ]] && ! pgrep -f "envs/chai1/bin/python" >/dev/null 2>&1; then
    echo "[$(date -u +%FT%TZ)] Detected Tier 1 Chai-1 completion ($FOUND_SENT) and GPU 0 free."
    break
  fi
  sleep 30
done

echo "[$(date -u +%FT%TZ)] Starting Tier 2 Shard A on cloud:0 (CUDA_VISIBLE_DEVICES=0)"
"$MD_PY" -u "$XVAL_DIR/run_tier2_md.py" \
  --run-shard "$XVAL_DIR/shards/shard_cloud0.json" \
  --outdir "$OUT_ROOT" \
  --pdb-cache "$REPO/r2_md/pdb_cache" \
  --params-dir "$REPO/scripts/r2_calibration" \
  --inputs-dir "$REPO/xval_tier2/inputs" \
  --controls-json "$REPO/scripts/controls_v3/controls_v3_unified.json" \
  --gpu-index 0 \
  --skip-missing-tier1

touch "$REPO/xval_tier2/.done_xval_tier2_cloud_gpu0"
echo "[$(date -u +%FT%TZ)] Tier 2 Shard A (cloud:0) COMPLETE."
