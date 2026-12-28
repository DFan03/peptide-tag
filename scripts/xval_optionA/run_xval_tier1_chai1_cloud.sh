#!/usr/bin/env bash
set -euo pipefail

# STRICT DEVICE GUARD: GPU 0 ONLY (NEVER touch GPU 1, 2, or 3!)
export CUDA_VISIBLE_DEVICES=0
export CHAI_DOWNLOADS_DIR=/data/weights/chai1
export DISABLE_PANDERA_IMPORT_WARNING=True
export TMPDIR=<DATA_ROOT>/tmp

if [[ -x "/data/miniforge3/envs/chai1/bin/python" ]]; then
  CHAI_PY="/data/miniforge3/envs/chai1/bin/python"
elif [[ -x "<DATA_ROOT>/miniforge3/envs/chai1/bin/python" ]]; then
  CHAI_PY="<DATA_ROOT>/miniforge3/envs/chai1/bin/python"
else
  echo "ERROR: chai1 python not found" >&2
  exit 1
fi

if [[ -x "/data/miniforge3/envs/mtgase_md/bin/python" ]]; then
  MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
elif [[ -x "<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/python" ]]; then
  MD_PY="<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/python"
else
  echo "ERROR: mtgase_md python not found" >&2
  exit 1
fi

SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/xval_optionA"
OUT_ROOT="<DATA_ROOT>/peptide_tag/xval_tier1"
RESULTS_DIR="<DATA_ROOT>/peptide_tag/results/xval_2026-12-15"

mkdir -p "$OUT_ROOT" "$RESULTS_DIR" "$TMPDIR"

echo "[$(date -u +%FT%TZ)] === Tier 1 Chai-1 Inference (cloud:0 ONLY, seeds=101,202) START ==="
"$CHAI_PY" -u "$SCRIPTS/run_xval_tier1_chai1.py" \
  --panel-json "$SCRIPTS/xval_panel_n22.json" \
  --out-root "$OUT_ROOT" \
  --r2-chai1-preds "<DATA_ROOT>/peptide_tag/r2_chai1/preds" \
  --results-dir "$RESULTS_DIR" \
  --ref-dir "<DATA_ROOT>/peptide_tag/reference/structures" \
  --device "cuda:0" \
  --num-samples 5 \
  --seeds "101,202" \
  --infer-only

echo "[$(date -u +%FT%TZ)] === Tier 1 Chai-1 Scoring (mtgase_md, seeds=101,202) START ==="
"$MD_PY" -u "$SCRIPTS/run_xval_tier1_chai1.py" \
  --panel-json "$SCRIPTS/xval_panel_n22.json" \
  --out-root "$OUT_ROOT" \
  --r2-chai1-preds "<DATA_ROOT>/peptide_tag/r2_chai1/preds" \
  --results-dir "$RESULTS_DIR" \
  --ref-dir "<DATA_ROOT>/peptide_tag/reference/structures" \
  --num-samples 5 \
  --seeds "101,202" \
  --score-only \
  --write-done

echo "[$(date -u +%FT%TZ)] === Tier 1 Chai-1 (cloud:0) COMPLETE ==="
