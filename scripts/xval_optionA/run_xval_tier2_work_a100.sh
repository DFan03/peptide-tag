#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0

REPO="<DATA_ROOT>/peptide_tag"
# work NVIDIA driver 570.133.20 (CUDA 12.8) requires mtgase_cuda (OpenMM 8.4 CUDA);
# OpenMM 8.6.1 in mtgase_md/mtgase_prep hits CUDA_ERROR_UNSUPPORTED_PTX_VERSION.
MD_PY="<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python"
PYDEPS="$REPO/scripts/option1/_pydeps"
if [[ -d "$PYDEPS/pdbfixer" ]]; then
  export PYTHONPATH="${PYDEPS}${PYTHONPATH:+:$PYTHONPATH}"
fi
XVAL_DIR="$REPO/scripts/xval_optionA"
OUT_ROOT="$REPO/xval_tier2/runs"
LOG_ROOT="$REPO/xval_tier2/logs"

mkdir -p "$OUT_ROOT" "$LOG_ROOT"

echo "[$(date -u +%FT%TZ)] Staged Tier 2 Shard C on work:0 — waiting at 0 GPU for .done_xval_tier1_af3..."
while true; do
  FOUND_SENT=$(find "$REPO" -maxdepth 3 -name '.done_xval_tier1_af3*' 2>/dev/null | head -n 1 || true)
  if [[ -n "$FOUND_SENT" ]] && ! pgrep -f "run_alphafold|run_xval_tier1_af3_work|score_xval_tier1" >/dev/null 2>&1; then
    echo "[$(date -u +%FT%TZ)] Detected Tier 1 AF3 completion ($FOUND_SENT) and work:0 free."
    break
  fi
  sleep 30
done

echo "[$(date -u +%FT%TZ)] Syncing Tier 1 AF3 new control preds (spy003_e77q, spy001 apo variants) to cloud..."
ssh cloud "mkdir -p <DATA_ROOT>/peptide_tag/xval_tier1/af3_preds" || true
for d in af3_holo_spy003_e77q af3_apo_spy001 af3_apo_spy001_e77d af3_apo_spy001_f75v_f92a af3_apo_spy003_e77q; do
  if [[ -d "$REPO/xval_tier1/af3_preds/$d" ]]; then
    rsync -az "$REPO/xval_tier1/af3_preds/$d" cloud:<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/ || true
  fi
done

echo "[$(date -u +%FT%TZ)] Starting Tier 2 Shard C on work:0 (CUDA_VISIBLE_DEVICES=0)"
"$MD_PY" -u "$XVAL_DIR/run_tier2_md.py" \
  --run-shard "$XVAL_DIR/shards/shard_work0.json" \
  --outdir "$OUT_ROOT" \
  --pdb-cache "$REPO/r2_md/pdb_cache" \
  --params-dir "$REPO/scripts/r2_calibration" \
  --inputs-dir "$REPO/xval_tier2/inputs" \
  --controls-json "$REPO/scripts/controls_v3/controls_v3_unified.json" \
  --gpu-index 0 \
  --skip-missing-tier1

touch "$REPO/xval_tier2/.done_xval_tier2_work_a100"
echo "[$(date -u +%FT%TZ)] Tier 2 Shard C (work:0) COMPLETE."
