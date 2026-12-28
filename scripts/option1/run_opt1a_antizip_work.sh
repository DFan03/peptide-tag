#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export CHAI_DOWNLOADS_DIR=<DATA_ROOT>/pd/weights/chai1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

OUT_ROOT="${OPT1A_OUT_ROOT:-<DATA_ROOT>/peptide_tag/option1/partA_antizip}"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/option1"
MTGASE_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
CHAI1_PY="<DATA_ROOT>/miniforge3/envs/chai1/bin/python"

mkdir -p "$OUT_ROOT" "$TMPDIR"

echo "[$(date -u +%FT%TZ)] === Option 1 PART A (Anti-Zip bb08_s1) START ==="

# Stage 1: Build inputs + Tier-1 AF3 JSONs + Chai-1 FASTAs
if [ ! -f "$OUT_ROOT/.done_opt1a_build" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_antizip_inputs.py" --out-root "$OUT_ROOT" --stage tier1_build
fi

# Stage 2: Tier-1 AF3 (12 x 3 = 36 jobs, 3 seeds x 5 samples)
if [ ! -f "$OUT_ROOT/.done_opt1a_tier1_af3" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_antizip_inputs.py" --out-root "$OUT_ROOT" --stage tier1_af3 --gpu-device 0 --seeds 101 202 303 --num-samples 5
fi

# Stage 3: Tier-1 Chai-1 (12 x 2 = 24 jobs, apo1x + holo, 5 samples)
if [ ! -f "$OUT_ROOT/.done_opt1a_tier1_chai1" ]; then
  "$CHAI1_PY" "$SCRIPTS/build_opt1a_antizip_inputs.py" --out-root "$OUT_ROOT" --stage tier1_chai1 --device cuda:0 --num-samples 5 --seeds 101
fi

# Stage 4: Tier-1 Scoring + PROPKA E87 pKa Check + Triage -> tier1_winners.json
if [ ! -f "$OUT_ROOT/.done_opt1a_tier1" ]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1a_antizip.py" --out-root "$OUT_ROOT" --stage tier1 --max-tier2 4
fi

# Stage 5: Tier-2 (5-host + tag_scrambled + D37C) ONLY for Tier-1 winners
if [ ! -f "$OUT_ROOT/.done_opt1a_tier2_build" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_antizip_inputs.py" --out-root "$OUT_ROOT" --stage tier2_build --max-tier2 4
fi

if [ ! -f "$OUT_ROOT/.done_opt1a_tier2_af3" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1a_antizip_inputs.py" --out-root "$OUT_ROOT" --stage tier2_af3 --gpu-device 0 --num-samples 5
fi

if [ ! -f "$OUT_ROOT/.done_opt1a_tier2" ]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1a_antizip.py" --out-root "$OUT_ROOT" --stage tier2
fi

touch "$OUT_ROOT/.done_opt1a_antizip"
echo "[$(date -u +%FT%TZ)] === Option 1 PART A COMPLETE ==="
