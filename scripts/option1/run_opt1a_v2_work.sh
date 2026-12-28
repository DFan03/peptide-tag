#!/usr/bin/env bash
set -euo pipefail

# Option 1A-v2 work:0 Runner:
#   Stage 1 (~15 min): Tier 2 (5-host + tag_scrambled + D37C) on az01_res3_combE_K79
#   Stage 2 (~1.0-1.2 h): Option 1A-v2 (az13..az20) Tier 1 AF3+Chai-1 + patched scorer + auto Tier 2
#
# Optional flag:
#   --wait-sentinel <path>  (polls every 30s at 0 GPU until sentinel exists; default if flag passed without arg: <DATA_ROOT>/peptide_tag/option1/.done_opt1_work)

WAIT_SENTINEL=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --wait-sentinel)
      if [[ $# -ge 2 && "$2" != --* ]]; then
        WAIT_SENTINEL="$2"
        shift 2
      else
        WAIT_SENTINEL="<DATA_ROOT>/peptide_tag/option1/.done_opt1_work"
        shift
      fi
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
PARTA_ROOT="${OPT1A_OUT_ROOT:-<DATA_ROOT>/peptide_tag/option1/partA_antizip}"
V2_ROOT="${OPT1A_V2_OUT_ROOT:-<DATA_ROOT>/peptide_tag/option1/partA_v2}"

if [[ -n "$WAIT_SENTINEL" ]]; then
  echo "[$(date -u +%FT%TZ)] Waiting for sentinel ($WAIT_SENTINEL)..."
  while [[ ! -f "$WAIT_SENTINEL" ]]; do
    sleep 30
  done
  echo "[$(date -u +%FT%TZ)] Detected $WAIT_SENTINEL."
fi

mkdir -p "$PARTA_ROOT" "$V2_ROOT" "$TMPDIR"

# Stage 1: Tier 2 (5-host + tag_scrambled + D37C) on az01_res3_combE_K79
echo "[$(date -u +%FT%TZ)] === Stage 1: az01 Tier 2 START ==="
AZ01_WIN="$PARTA_ROOT/az01_tier2_winner.json"
if [[ ! -f "$PARTA_ROOT/.done_az01_tier2" ]]; then
  if [[ ! -f "$PARTA_ROOT/.done_az01_tier2_build" ]]; then
    "$MTGASE_PY" "$SCRIPTS/build_opt1a_v2_inputs.py" --parta-root "$PARTA_ROOT" --stage az01_tier2_prep
    "$MTGASE_PY" "$SCRIPTS/build_opt1a_antizip_inputs.py" --out-root "$PARTA_ROOT" --stage tier2_build --winners-json "$AZ01_WIN" --max-tier2 1
    touch "$PARTA_ROOT/.done_az01_tier2_build"
  fi
  if [[ ! -f "$PARTA_ROOT/.done_az01_tier2_af3" ]]; then
    "$MTGASE_PY" "$SCRIPTS/build_opt1a_antizip_inputs.py" --out-root "$PARTA_ROOT" --stage tier2_af3 --gpu-device 0 --num-samples 5
    touch "$PARTA_ROOT/.done_az01_tier2_af3"
  fi
  "$MTGASE_PY" "$SCRIPTS/score_opt1a_antizip.py" --out-root "$PARTA_ROOT" --stage tier2 --winners-json "$AZ01_WIN"
  touch "$PARTA_ROOT/.done_az01_tier2"
fi
echo "[$(date -u +%FT%TZ)] === Stage 1: az01 Tier 2 COMPLETE ==="

# Stage 2: Option 1A-v2 (az13..az20)
echo "[$(date -u +%FT%TZ)] === Stage 2: Option 1A-v2 (az13..az20) START ==="
if [[ ! -f "$V2_ROOT/.done_opt1a_build" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v2_inputs.py" --out-root "$V2_ROOT" --stage tier1_build --seeds 101 202 303
fi

if [[ ! -f "$V2_ROOT/.done_opt1a_tier1_af3" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v2_inputs.py" --out-root "$V2_ROOT" --stage tier1_af3 --gpu-device 0 --seeds 101 202 303 --num-samples 5
fi

if [[ ! -f "$V2_ROOT/.done_opt1a_tier1_chai1" ]]; then
  "$CHAI1_PY" "$SCRIPTS/build_opt1a_v2_inputs.py" --out-root "$V2_ROOT" --stage tier1_chai1 --device cuda:0 --num-samples 5 --seeds 101
fi

if [[ ! -f "$V2_ROOT/.done_opt1a_tier1" ]]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1a_antizip.py" --out-root "$V2_ROOT" --stage tier1 --max-tier2 4
fi

if [[ ! -f "$V2_ROOT/.done_opt1a_tier2_build" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v2_inputs.py" --out-root "$V2_ROOT" --stage tier2_build --max-tier2 4
fi

if [[ ! -f "$V2_ROOT/.done_opt1a_tier2_af3" ]]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_v2_inputs.py" --out-root "$V2_ROOT" --stage tier2_af3 --gpu-device 0 --num-samples 5
fi

if [[ ! -f "$V2_ROOT/.done_opt1a_tier2" ]]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1a_antizip.py" --out-root "$V2_ROOT" --stage tier2
fi

touch "$V2_ROOT/.done_opt1a_v2"
echo "[$(date -u +%FT%TZ)] === Option 1A-v2 COMPLETE ($V2_ROOT/.done_opt1a_v2) ==="
