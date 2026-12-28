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

OUT_ROOT="${OPT1B_OUT_ROOT:-<DATA_ROOT>/peptide_tag/option1/partB_track5}"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/option1"
MTGASE_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"

mkdir -p "$OUT_ROOT" "$TMPDIR"

echo "[$(date -u +%FT%TZ)] === Option 1 PART B (Track-5 14 Linear Backups) START ==="

# Stage 1: Reconcile 14 remaining + MSA cache (reusing r2_af3/msa_cache) + assemble 42 AF3 JSONs
if [ ! -f "$OUT_ROOT/.done_opt1b_build" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1b_track5_inputs.py" --out-root "$OUT_ROOT" --stage tier1_build --seeds 101 202
fi

# Stage 2: Tier-1 AF3 (42 jobs, 2 seeds x 5 samples = 10 models)
if [ ! -f "$OUT_ROOT/.done_opt1b_tier1_af3" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1b_track5_inputs.py" --out-root "$OUT_ROOT" --stage tier1_af3 --gpu-device 0 --seeds 101 202 --num-samples 5
fi

# Stage 3: Tier-1 Triage -> tier1_winners.json (top <= 6)
if [ ! -f "$OUT_ROOT/.done_opt1b_tier1" ]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1b_track5.py" --out-root "$OUT_ROOT" --stage tier1 --max-tier2 6
fi

# Stage 4: Tier-2 End-Tag + Loop + 1HZH_HC_C AF3 (ONLY for Tier-1 passers)
if [ ! -f "$OUT_ROOT/.done_opt1b_tier2_build" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1b_track5_inputs.py" --out-root "$OUT_ROOT" --stage tier2_build --max-tier2 6
fi

if [ ! -f "$OUT_ROOT/.done_opt1b_tier2_af3" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1b_track5_inputs.py" --out-root "$OUT_ROOT" --stage tier2_af3 --gpu-device 0 --num-samples 5
fi

if [ ! -f "$OUT_ROOT/.done_opt1b_tier2_exit_cys" ]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1b_track5.py" --out-root "$OUT_ROOT" --stage tier2_exit_cys
fi

# Stage 5: Single-Cys AF3 verification on top GOLD_RK Cys handle + final summary
if [ ! -f "$OUT_ROOT/.done_opt1b_tier2_cys_build" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1b_track5_inputs.py" --out-root "$OUT_ROOT" --stage tier2_cys_build --max-tier2 6
fi

if [ ! -f "$OUT_ROOT/.done_opt1b_tier2_cys_af3" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_opt1b_track5_inputs.py" --out-root "$OUT_ROOT" --stage tier2_cys_af3 --gpu-device 0 --num-samples 5
fi

if [ ! -f "$OUT_ROOT/.done_opt1b_tier2" ]; then
  "$MTGASE_PY" "$SCRIPTS/score_opt1b_track5.py" --out-root "$OUT_ROOT" --stage tier2_final
fi

touch "$OUT_ROOT/.done_opt1b_track5"
echo "[$(date -u +%FT%TZ)] === Option 1 PART B COMPLETE ==="
