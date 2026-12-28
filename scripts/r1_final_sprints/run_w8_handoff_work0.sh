#!/usr/bin/env bash
set -euo pipefail

DONE_SENTINEL="<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/w7_L106_H78F_S42V_apo_pH74_350K/.done_w7_L106_H78F_S42V_apo_pH74_350K"
OLD_PID="${1:-126344}"

echo "[handoff] Waiting for $DONE_SENTINEL (OLD_PID=$OLD_PID)..."
while [[ ! -f "$DONE_SENTINEL" ]]; do
  if ! kill -0 "$OLD_PID" 2>/dev/null; then
    echo "[handoff] OLD_PID=$OLD_PID already exited before sentinel!"
    break
  fi
  sleep 30
done

if kill -0 "$OLD_PID" 2>/dev/null; then
  echo "[handoff] Sentinel found! Stopping OLD_PID=$OLD_PID before E6MHV8_500..."
  kill "$OLD_PID" 2>/dev/null || true
  while kill -0 "$OLD_PID" 2>/dev/null; do
    sleep 5
  done
  echo "[handoff] OLD_PID=$OLD_PID exited cleanly."
fi

export CUDA_VISIBLE_DEVICES=0
export PATH="/opt/soft/anaconda3/envs/af3/bin:$PATH"
export TMPDIR=<DATA_ROOT>/tmp
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65
export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"

AF3_PY="/opt/soft/anaconda3/envs/af3/bin/python"
AF3_SCRIPT="/opt/soft/alphafold3/run_alphafold.py"
AF3_MODEL_DIR="/opt/soft/alphafold3/models"
AF3_DB_DIR="/opt/soft/alphafold3/public_databases"
AF3_CACHE_DIR="<DATA_ROOT>/peptide_tag/af3_jax_cache"
IN_DIR="<DATA_ROOT>/peptide_tag/runs/w8_rescue_af3_2026-12-17/assembled_jsons"
OUT_DIR="<DATA_ROOT>/peptide_tag/runs/w8_rescue_af3_2026-12-17/af3_preds"
mkdir -p "$OUT_DIR" "$AF3_CACHE_DIR"

echo "[handoff] Starting w8_rescue_af3 (24 JSONs) on GPU 0..."
"$AF3_PY" "$AF3_SCRIPT" \
  --input_dir="$IN_DIR" \
  --output_dir="$OUT_DIR" \
  --model_dir="$AF3_MODEL_DIR" \
  --db_dir="$AF3_DB_DIR" \
  --jax_compilation_cache_dir="$AF3_CACHE_DIR" \
  --norun_data_pipeline \
  --run_inference \
  --num_diffusion_samples=5 \
  || echo "[WARN] w8_rescue_af3 exited $?"

echo "[handoff] w8_rescue_af3 DONE. Starting w8_L104_310x_48_s5 -> E6MHV8_500 Stage-2 MD on GPU 0..."
<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python -u \
  <DATA_ROOT>/peptide_tag/scripts/r1_final_sprints/run_w7_stage2_work0.py \
  --gpu-device 0 --dt-fs 1.0 --names w8_L104_310x_48_s5 E6MHV8_500
