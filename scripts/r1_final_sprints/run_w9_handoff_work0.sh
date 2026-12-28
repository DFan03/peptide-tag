#!/usr/bin/env bash
set -euo pipefail

OLD_PID="${1:-169865}"

echo "[handoff] Waiting for work:0 PID=$OLD_PID (w8_handoff_work0.sh) to finish..."
while kill -0 "$OLD_PID" 2>/dev/null; do
  sleep 30
done
echo "[handoff] PID=$OLD_PID exited cleanly."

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
IN_DIR="<DATA_ROOT>/peptide_tag/runs/w8_unmined_af3_2026-12-17/assembled_jsons"
OUT_DIR="<DATA_ROOT>/peptide_tag/runs/w8_unmined_af3_2026-12-17/af3_preds"
mkdir -p "$OUT_DIR" "$AF3_CACHE_DIR"

if compgen -G "$IN_DIR/*.json" > /dev/null; then
  echo "[handoff] Starting w8_unmined_af3 on GPU 0..."
  "$AF3_PY" "$AF3_SCRIPT" \
    --input_dir="$IN_DIR" \
    --output_dir="$OUT_DIR" \
    --model_dir="$AF3_MODEL_DIR" \
    --db_dir="$AF3_DB_DIR" \
    --jax_compilation_cache_dir="$AF3_CACHE_DIR" \
    --norun_data_pipeline \
    --run_inference \
    --num_diffusion_samples=5 \
    || echo "[WARN] w8_unmined_af3 exited $?"
else
  echo "[handoff] No JSONs in $IN_DIR; skipping w8_unmined_af3."
fi

echo "[handoff] Starting Wave-9 RFD4 (--mode all-auto) on GPU 0..."
<DATA_ROOT>/miniforge3/envs/rfd4/bin/python -u \
  <DATA_ROOT>/peptide_tag/scripts/r1_final_sprints/run_track3b_wave9_rfd4.py \
  --mode all-auto
