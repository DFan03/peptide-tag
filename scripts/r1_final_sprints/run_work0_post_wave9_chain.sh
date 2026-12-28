#!/usr/bin/env bash
set -euo pipefail

# Post-Wave-9 work:0 A100 overnight chain:
#   0. Wait for Wave-9 chain PID (default 2447199) if still active.
#   1. y66f_surgical_polish_af3_2026-12-17 (48 0-MSA JSONs, ~18 min).
#   2. a0a9x2_resurf_af3_2026-12-17 (24 paired-MSA JSONs, ~8 min).
#   3. P5 explicit PME-CpHMD: ctl_spy003 -> ctl_dog -> w8_L104_48_s5_Y66F -> w7_L98_310x_1_s4.

WAIT_PID="${1:-2447199}"
REPO="<DATA_ROOT>/peptide_tag"
CODE_REPO="<DATA_ROOT>/protein-design/peptide_tag"
LOG_DIR="$REPO/logs/r1_final_sprints"
Y66F_BASE="$REPO/runs/y66f_surgical_polish_af3_2026-12-17"
A0A9_BASE="$REPO/runs/a0a9x2_resurf_af3_2026-12-17"
P5_BASE="$REPO/runs/p5_cphmd_2026-12-17"

mkdir -p "$LOG_DIR" "$Y66F_BASE/af3_preds" "$A0A9_BASE/af3_preds" "$P5_BASE/inputs"

if [[ -n "$WAIT_PID" && "$WAIT_PID" != "0" ]]; then
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Waiting for upstream PID $WAIT_PID to exit..."
  while kill -0 "$WAIT_PID" 2>/dev/null; do
    sleep 30
  done
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Upstream PID $WAIT_PID finished."
fi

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
MD_PY="<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/python"
CPHMD_SCRIPT="$CODE_REPO/scripts/r1_final_sprints/run_pme_cphmd.py"
mkdir -p "$AF3_CACHE_DIR"

# Step 1: y66f_surgical_polish_af3_2026-12-17 (48 0-MSA JSONs)
if compgen -G "$Y66F_BASE/inputs/*.json" > /dev/null; then
  wait_for_work0_vram 50000
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting y66f_surgical_polish AF3 (48 JSONs) on work:0..."
  y66f_rc=0
  "$AF3_PY" "$AF3_SCRIPT" \
    --input_dir="$Y66F_BASE/inputs" \
    --output_dir="$Y66F_BASE/af3_preds" \
    --model_dir="$AF3_MODEL_DIR" \
    --db_dir="$AF3_DB_DIR" \
    --jax_compilation_cache_dir="$AF3_CACHE_DIR" \
    --norun_data_pipeline \
    --run_inference \
    --num_diffusion_samples=5 \
    > "$LOG_DIR/y66f_polish_af3_work0.log" 2>&1 || y66f_rc=$?
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] y66f_surgical_polish AF3 finished (exit=${y66f_rc})."
else
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] No JSONs in $Y66F_BASE/inputs; skipping Step 1."
fi

# Step 2: a0a9x2_resurf_af3_2026-12-17 (24 paired-MSA JSONs)
if compgen -G "$A0A9_BASE/inputs/*.json" > /dev/null; then
  wait_for_work0_vram 50000
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting a0a9x2_resurf AF3 (24 JSONs) on work:0..."
  a0a9_rc=0
  "$AF3_PY" "$AF3_SCRIPT" \
    --input_dir="$A0A9_BASE/inputs" \
    --output_dir="$A0A9_BASE/af3_preds" \
    --model_dir="$AF3_MODEL_DIR" \
    --db_dir="$AF3_DB_DIR" \
    --jax_compilation_cache_dir="$AF3_CACHE_DIR" \
    --norun_data_pipeline \
    --run_inference \
    --num_diffusion_samples=5 \
    > "$LOG_DIR/a0a9x2_resurf_af3_work0.log" 2>&1 || a0a9_rc=$?
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] a0a9x2_resurf AF3 finished (exit=${a0a9_rc})."
else
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] No JSONs in $A0A9_BASE/inputs; skipping Step 2."
fi

# Step 3: P5 explicit PME-CpHMD (disabled before order lock per Lean MD Protocol; set RUN_CPHMD=1 post-lock)
RUN_CPHMD="${RUN_CPHMD:-0}"
if [[ "$RUN_CPHMD" == "1" ]]; then
P5_TARGETS=(
  "ctl_spy003|$P5_BASE/inputs/c1_parity_ctl_spy003__ti_2ns_rep1.cif|A:34|A:80|B:10|Lys-Asp|5.5 6.5 7.4 8.5 9.5"
  "ctl_dog|$P5_BASE/inputs/c1_parity_ctl_dog__ti_2ns_rep1.cif|A:12|A:73|B:17|Lys-Asn|5.5 6.5 7.4 8.5 9.5"
  "w8_L104_48_s5_Y66F|$P5_BASE/inputs/w8_L104_48_s5_Y66F_seed1_holo.cif|A:53|A:34|B:8|Lys-Asp|5.5 7.4 8.5 9.5 10.5"
  "w7_L98_310x_1_s4|$P5_BASE/inputs/w7_L98_310x_1_s4_seed1_holo.cif|A:48|A:87|B:8|Lys-Asp|5.5 7.4 8.5 9.5 10.5"
)

for spec in "${P5_TARGETS[@]}"; do
  IFS='|' read -r name cif lys glu asx chem phs <<< "$spec"
  wait_for_work0_vram 50000
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Starting P5 PME-CpHMD: $name ($chem, phs=[$phs])..."
  p5_rc=0
  # shellcheck disable=SC2086
  "$MD_PY" -u "$CPHMD_SCRIPT" \
    --name "$name" \
    --struct "$cif" \
    --outdir "$P5_BASE/$name" \
    --lys "$lys" \
    --glu "$glu" \
    --asx "$asx" \
    --chemistry "$chem" \
    --phs $phs \
    --gpu-id 0 \
    --ntomp 8 \
    > "$LOG_DIR/p5_cphmd_${name}.log" 2>&1 || p5_rc=$?
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] P5 PME-CpHMD $name finished (exit=${p5_rc})."
done
else
  echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Skipping P5 5-pH PME-CpHMD (RUN_CPHMD=${RUN_CPHMD}; Lean MD Protocol before order lock)."
fi

echo "[$(date -u +%Y-%m-%dT%H:%M:%SZ)] Post-Wave-9 work:0 chain complete."
