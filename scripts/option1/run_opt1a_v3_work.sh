#!/usr/bin/env bash
set -euo pipefail

# Option 1A-v3 (Spec A) work:0 Runner:
#   Stage 1 (Spec A.2, ~35-40 min): az21..az32 Tier-1 AF3 (36 jobs) + Chai-1 apo1x (12 jobs) + spec_a scorer
#   Stage 2 (Spec A.3, ~20 min): Tag-stem clearance + tag_scr_v2 + E61C/D37C sidecar + scorer
#
# Optional flag:
#   --wait-sentinel <path>  (polls every 30s at 0 GPU until sentinel exists)

WAIT_SENTINEL=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --wait-sentinel)
      WAIT_SENTINEL="${2:-}"
      shift 2
      ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
done

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export CHAI_DOWNLOADS_DIR=<DATA_ROOT>/pd/weights/chai1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/option1"
MTGASE_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
CHAI1_PY="<DATA_ROOT>/miniforge3/envs/chai1/bin/python"
V3_ROOT="${OPT1A_V3_OUT_ROOT:-<DATA_ROOT>/peptide_tag/option1/partA_v3}"

if [[ -n "$WAIT_SENTINEL" ]]; then
  echo "[$(date -u +%FT%TZ)] Waiting for sentinel ($WAIT_SENTINEL)..."
  while [[ ! -f "$WAIT_SENTINEL" ]]; do
    sleep 30
  done
  echo "[$(date -u +%FT%TZ)] Detected $WAIT_SENTINEL."
fi

mkdir -p "$V3_ROOT" "$TMPDIR"

echo "[$(date -u +%FT%TZ)] === Spec A.2: az21..az32 Tier 1 START ==="
if [[ ! -f "$V3_ROOT/.done_opt1a_build" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v3_inputs.py" --out-root "$V3_ROOT" --stage tier1_build --seeds 101 202 303
fi

if [[ ! -f "$V3_ROOT/.done_opt1a_tier1_af3" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v3_inputs.py" --out-root "$V3_ROOT" --stage tier1_af3 --gpu-device 0 --seeds 101 202 303 --num-samples 5
fi

if [[ ! -f "$V3_ROOT/.done_opt1a_tier1_chai1" ]]; then
  "$CHAI1_PY" "$SCRIPTS/build_opt1a_v3_inputs.py" --out-root "$V3_ROOT" --stage tier1_chai1 --device cuda:0 --num-samples 5 --seeds 101
fi

if [[ ! -f "$V3_ROOT/.done_opt1a_tier1" ]]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1a_antizip.py" --out-root "$V3_ROOT" --stage tier1 --profile spec_a --max-tier2 4
fi
echo "[$(date -u +%FT%TZ)] === Spec A.2: az21..az32 Tier 1 COMPLETE ==="

echo "[$(date -u +%FT%TZ)] === Spec A.3: Sidecar START ==="
if [[ ! -f "$V3_ROOT/.done_opt1a_sidecar_build" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v3_inputs.py" --out-root "$V3_ROOT" --stage sidecar_build
fi

if [[ ! -f "$V3_ROOT/.done_opt1a_sidecar_af3" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v3_inputs.py" --out-root "$V3_ROOT" --stage sidecar_af3 --gpu-device 0 --num-samples 5
fi

if [[ ! -f "$V3_ROOT/.done_opt1a_sidecar" ]]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1a_v3_sidecar.py" --out-root "$V3_ROOT"
fi

touch "$V3_ROOT/.done_opt1a_v3"
echo "[$(date -u +%FT%TZ)] === Spec A COMPLETE ($V3_ROOT/.done_opt1a_v3) ==="
