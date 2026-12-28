#!/usr/bin/env bash
set -euo pipefail

# Spec D Overnight Queue on work:0 (A100 80GB):
#   Waits at 0 GPU on Spec C completion sentinel (.done_spec_c_qmmm)
#   Stage 1 (Part D1, ~27 min): 42 selectivity AF3 jobs (2 seeds) + 12 chimeric-MSA tag-stem jobs (1 seed) + scorer
#   Stage 2 (Part D2, ~4.6 h):  Embedded 60s D.3/D.4 GPU pre-flight -> D2-A (az21 pH 7.4/5.5) -> D2-B (TI_ASP_4H) -> D2-C overflow

WAIT_SENTINEL="<DATA_ROOT>/peptide_tag/final_verification/spec_c_qmmm/.done_spec_c_qmmm"
while [[ $# -gt 0 ]]; do
  case "$1" in
    --wait-sentinel)
      WAIT_SENTINEL="${2:-}"
      shift 2
      ;;
    --no-wait)
      WAIT_SENTINEL=""
      shift 1
      ;;
    *)
      echo "Unknown arg: $1" >&2
      exit 2
      ;;
  esac
done

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/option1"
MTGASE_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
D1_ROOT="${SPECD_D1_ROOT:-<DATA_ROOT>/peptide_tag/option1/specD_partD1}"
D2_ROOT="${SPECD_D2_ROOT:-<DATA_ROOT>/peptide_tag/option1/specD_partD2}"

if [[ -n "$WAIT_SENTINEL" ]]; then
  echo "[$(date -u +%FT%TZ)] Waiting at 0 GPU for Spec C sentinel ($WAIT_SENTINEL)..."
  while [[ ! -f "$WAIT_SENTINEL" ]]; do
    sleep 30
  done
  echo "[$(date -u +%FT%TZ)] Detected $WAIT_SENTINEL."
fi

mkdir -p "$D1_ROOT" "$D2_ROOT" "$TMPDIR"

echo "[$(date -u +%FT%TZ)] === Spec D Part D1 START ==="
if [[ ! -f "$D1_ROOT/.done_specD_partD1_build" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_specD_partD1_inputs.py" --out-root "$D1_ROOT" --stage build
fi

if [[ ! -f "$D1_ROOT/.done_specD_partD1_af3" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_specD_partD1_inputs.py" --out-root "$D1_ROOT" --stage af3 --gpu-device 0 --num-samples 5
fi

if [[ ! -f "$D1_ROOT/.done_specD_partD1" ]]; then
  "$MTGASE_PY" "$SCRIPTS/score_specD_partD1.py" --out-root "$D1_ROOT"
fi
echo "[$(date -u +%FT%TZ)] === Spec D Part D1 COMPLETE ==="

echo "[$(date -u +%FT%TZ)] === Spec D Part D2 START ==="
SPECD_D2_ROOT="$D2_ROOT" bash "$SCRIPTS/run_specD_partD2_md.sh"

touch "$D2_ROOT/.done_specD" "$D1_ROOT/.done_specD"
echo "[$(date -u +%FT%TZ)] === Spec D ALL COMPLETE ==="
