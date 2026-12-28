#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

OUT_ROOT=<DATA_ROOT>/peptide_tag/wave5b_v51
SCRIPTS=<DATA_ROOT>/peptide_tag/scripts/wave5b_v51
MPNN_PY=<DATA_ROOT>/miniforge3/envs/mpnn/bin/python

mkdir -p "$OUT_ROOT"

echo "[$(date -u +%FT%TZ)] Starting Wave-5B v5.1 on work:0 A100 (MEM_FRACTION=0.65)..."

# Track A — Step A1 (Direct Stage-2 on Wave-5 backside leads + Track-2 Disk Rescue) & Step A2 (MC_4H_std Triad Graft)
if [ ! -f "$OUT_ROOT/.done_wave5b_trackA" ]; then
  "$MPNN_PY" "$SCRIPTS/trackA_backside.py" --out-root "$OUT_ROOT/trackA" --gpu-device 0
  cp "$OUT_ROOT/trackA/.done_wave5b_trackA" "$OUT_ROOT/.done_wave5b_trackA"
fi

# Track B — Targeted bb04 Hybrid Maturation (22 Designs: B1=8, B2=8, B3=6)
if [ ! -f "$OUT_ROOT/.done_wave5b_trackB" ]; then
  "$MPNN_PY" "$SCRIPTS/trackB_bb04.py" --out-root "$OUT_ROOT/trackB" --gpu-device 0
  cp "$OUT_ROOT/trackB/.done_wave5b_trackB" "$OUT_ROOT/.done_wave5b_trackB"
fi

# Final Consolidation
if [ ! -f "$OUT_ROOT/.done_wave5b_v51" ]; then
  "$MPNN_PY" "$SCRIPTS/consolidate_wave5b.py" --out-root "$OUT_ROOT"
fi

echo "[$(date -u +%FT%TZ)] Wave-5B v5.1 COMPLETE."
