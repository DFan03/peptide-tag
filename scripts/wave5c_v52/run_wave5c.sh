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

OUT_ROOT=<DATA_ROOT>/peptide_tag/wave5c_v52
SCRIPTS=<DATA_ROOT>/peptide_tag/scripts/wave5c_v52
MPNN_PY=<DATA_ROOT>/miniforge3/envs/mpnn/bin/python
CHAI1_PY=<DATA_ROOT>/miniforge3/envs/chai1/bin/python

mkdir -p "$OUT_ROOT"

echo "[$(date -u +%FT%TZ)] Starting Wave-5C v5.2 on work:0 A100 (MEM_FRACTION=0.65)..."

# 1. FIRST — Arm 2: 16 surgical bb08 polish variants (8 Arm 2A + 8 Arm 2B -> 7-mode AF3 + tag_scrambled + Exit/Cys)
if [ ! -f "$OUT_ROOT/.done_wave5c_arm2" ]; then
  "$MPNN_PY" "$SCRIPTS/arm2_bb08_polish.py" --out-root "$OUT_ROOT/arm2" --gpu-device 0
  cp "$OUT_ROOT/arm2/.done_wave5c_arm2" "$OUT_ROOT/.done_wave5c_arm2"
fi

# 2. SECOND — Arm 1: Top 9 Wave-5B + top <=3 new Arm-2 full_pass -> 1HZH Fc 1x MSA + 5-aa GGGGS + 1HZH + 3-seed AF3
if [ ! -f "$OUT_ROOT/.done_wave5c_arm1_af3" ]; then
  "$MPNN_PY" "$SCRIPTS/arm1_benchmark_af3.py" --out-root "$OUT_ROOT/arm1" --arm2-root "$OUT_ROOT/arm2" --gpu-device 0 --max-arm2-add 3
  cp "$OUT_ROOT/arm1/.done_wave5c_arm1_af3" "$OUT_ROOT/.done_wave5c_arm1_af3"
fi

# 3. THIRD — Orthogonal Chai-1 (apo1x, holo, apo2x ONLY; loop constructs banned)
if [ ! -f "$OUT_ROOT/.done_wave5c_chai1" ]; then
  "$CHAI1_PY" "$SCRIPTS/run_chai1_wave5c.py" --arm1-manifest "$OUT_ROOT/arm1/arm1_manifest.json" --arm1-design-tsv "$OUT_ROOT/arm1/summary_arm1_design_level.tsv" --out-root "$OUT_ROOT/chai1" --device cuda:0
  cp "$OUT_ROOT/chai1/.done_wave5c_chai1" "$OUT_ROOT/.done_wave5c_chai1"
fi

# 4. Consolidation -> summary_wave5c_v52.tsv + wave5c_final_portfolio.tsv
if [ ! -f "$OUT_ROOT/.done_wave5c_v52" ]; then
  "$MPNN_PY" "$SCRIPTS/consolidate_wave5c.py" --out-root "$OUT_ROOT"
fi

echo "[$(date -u +%FT%TZ)] Wave-5C v5.2 COMPLETE."
