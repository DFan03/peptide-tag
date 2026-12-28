#!/usr/bin/env bash
set -euo pipefail

# Overnight work:0 A100 chain:
#   1. Wait for free VRAM >= 50000 MiB and 0 peptide_tag GPU PIDs (never touching foreign workers).
#   2. Run C3 (26 0-MSA AF3 controls, ~15 min).
#   3. Wait for free VRAM >= 50000 MiB, then run Wave-9 RFD4 (--mode all-auto, 1,024 backbones).
#   4. Run repaired v3.1-LOCKED build_wave9_af3_manifest.py (CPU/MPNN) + AF3 inference.

REPO="<DATA_ROOT>/peptide_tag"
C3_BASE="$REPO/runs/compact_parity_sprint_2026-12-17"
W9_BASE="$REPO/runs/wave9_af3_2026-12-17"
LOG_DIR="$REPO/logs/r1_final_sprints"
mkdir -p "$LOG_DIR" "$C3_BASE/c3_af3_0msa_preds" "$W9_BASE/af3_preds"

wait_for_work0_vram() {
  local min_free_mib="${1:-50000}"
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Waiting for work:0 free VRAM >= ${min_free_mib} MiB and 0 <USER> GPU PIDs..."
  while true; do
    local free_mib dongli_gpu_pids gpu_util
    free_mib=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0 | tr -d " ")
    dongli_gpu_pids=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader -i 0 2>/dev/null | tr -d ' ' | xargs -r ps -o pid=,user= -p 2>/dev/null | awk '$2=="<USER>"{print $1}' || true)
    gpu_util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits -i 0 | tr -d " ")
    if [[ -n "$free_mib" && "$free_mib" -ge "$min_free_mib" && -z "$dongli_gpu_pids" && -n "$gpu_util" && "$gpu_util" -lt 5 ]]; then
      echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] work:0 ready (free=${free_mib} MiB, util=${gpu_util}%, dongli_gpu_pids=none)."
      break
    fi
    sleep 30
  done
}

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
AF3_CACHE_DIR="$REPO/af3_jax_cache"
mkdir -p "$AF3_CACHE_DIR"

# Step 1: C3 (26 0-MSA AF3 controls)
wait_for_work0_vram 50000
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting C3 (26 0-MSA AF3 JSONs) on work:0..."
c3_rc=0
"$AF3_PY" "$AF3_SCRIPT" \
  --input_dir="$C3_BASE/c3_af3_0msa_inputs" \
  --output_dir="$C3_BASE/c3_af3_0msa_preds" \
  --model_dir="$AF3_MODEL_DIR" \
  --db_dir="$AF3_DB_DIR" \
  --jax_compilation_cache_dir="$AF3_CACHE_DIR" \
  --norun_data_pipeline \
  --run_inference \
  --num_diffusion_samples=5 \
  > "$C3_BASE/logs/c3_af3_0msa.log" 2>&1 || c3_rc=$?
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] C3 finished (exit=${c3_rc})."

# Step 2: Wave-9 RFD4 (1,024 backbones)
if [[ -d "$REPO/r1_final_sprints/sprint3/track3b_wave9/rfd4_out/dry_260x_L102" ]] && [[ -z "$(find "$REPO/r1_final_sprints/sprint3/track3b_wave9/rfd4_out/dry_260x_L102" -name '*_generated.cif' -print -quit)" ]]; then
  rm -rf "$REPO/r1_final_sprints/sprint3/track3b_wave9/rfd4_out/dry_260x_L102"
fi
wait_for_work0_vram 50000
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting Wave-9 RFD4 (--mode all-auto) on work:0..."
<DATA_ROOT>/miniforge3/envs/rfd4/bin/python -u \
  "$REPO/scripts/r1_final_sprints/run_track3b_wave9_rfd4.py" \
  --mode all-auto \
  > "$LOG_DIR/wave9_rfd4_work0.log" 2>&1
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Wave-9 RFD4 finished (exit=$?)."

# Step 3: Wave-9 v3.1-LOCKED pre-AF3 funnel + AF3 inference
echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Running build_wave9_af3_manifest.py..."
<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/python -u \
  "$REPO/scripts/r1_final_sprints/build_wave9_af3_manifest.py" \
  --out-root "$W9_BASE" \
  --max-af3-catchers 24 \
  --workers 32 \
  > "$LOG_DIR/wave9_manifest.log" 2>&1

if compgen -G "$W9_BASE/assembled_jsons/*.json" > /dev/null; then
  wait_for_work0_vram 50000
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting Wave-9 AF3 inference on work:0..."
  "$AF3_PY" "$AF3_SCRIPT" \
    --input_dir="$W9_BASE/assembled_jsons" \
    --output_dir="$W9_BASE/af3_preds" \
    --model_dir="$AF3_MODEL_DIR" \
    --db_dir="$AF3_DB_DIR" \
    --jax_compilation_cache_dir="$AF3_CACHE_DIR" \
    --norun_data_pipeline \
    --run_inference \
    --num_diffusion_samples=5 \
    > "$LOG_DIR/wave9_af3_work0.log" 2>&1
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Wave-9 AF3 finished (exit=$?)."
else
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] No JSONs in $W9_BASE/assembled_jsons; skipping Wave-9 AF3."
fi
