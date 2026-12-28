#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/xval_optionA"
OUT_ROOT="<DATA_ROOT>/peptide_tag/xval_tier1"
RESULTS_DIR="<DATA_ROOT>/peptide_tag/results/xval_2026-12-15"

mkdir -p "$OUT_ROOT" "$RESULTS_DIR" "$TMPDIR"

echo "[$(date -u +%FT%TZ)] === Tier 1 AF3 (work:0) START ==="

if [[ ! -f "$OUT_ROOT/.done_xval_tier1_msa" ]]; then
  "$PY" "$SCRIPTS/build_xval_tier1_inputs.py" --out-root "$OUT_ROOT" --stage msa --jackhmmer-cpus 8
fi

if [[ ! -f "$OUT_ROOT/.done_xval_tier1_build" ]]; then
  "$PY" "$SCRIPTS/build_xval_tier1_inputs.py" --out-root "$OUT_ROOT" --stage assemble
fi

if [[ ! -f "$OUT_ROOT/.done_xval_tier1_af3" ]]; then
  "$PY" "$SCRIPTS/build_xval_tier1_inputs.py" --out-root "$OUT_ROOT" --stage infer --gpu-device 0 --num-samples 5
fi

echo "[$(date -u +%FT%TZ)] Scoring Tier 1 AF3 outputs..."
"$PY" "$SCRIPTS/score_xval_tier1.py" \
  --panel-json "$SCRIPTS/xval_panel_n22.json" \
  --af3-meta "$OUT_ROOT/af3_jobs_meta.json" \
  --af3-preds "$OUT_ROOT/af3_preds" \
  --out-dir "$RESULTS_DIR"

touch "$OUT_ROOT/.done_xval_tier1_af3_scored"
echo "[$(date -u +%FT%TZ)] === Tier 1 AF3 COMPLETE ==="
