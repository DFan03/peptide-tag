#!/usr/bin/env bash
set -euo pipefail

# Final Pre-Wet-Lab Verification on work:0 A100 (P1-A -> P2 -> P1-B)
# Stage-resumable via .done_* sentinels under <DATA_ROOT>/peptide_tag/final_verification/

FV_ROOT="<DATA_ROOT>/peptide_tag/final_verification"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts"
MTGASE_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

mkdir -p "$FV_ROOT" "$TMPDIR"

echo "=== FINAL VERIFICATION START $(date -u +%Y-%m-%dT%H:%M:%SZ) ==="

# Stage 1: P1-A (18-snap v2.1 controls: Spy003, 4MLI, Dog)
P1A_DIR="$FV_ROOT/p1a_controls_v21"
if [ ! -f "$P1A_DIR/.done_p1a_controls" ]; then
    echo ">>> [Stage 1/3] Launching P1-A (18-snap v2.1 xtb + GPU4PySCF) at $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    "$MTGASE_PY" "$SCRIPTS/r2_calibration/run_qmmm_stage_r2.py" \
        --stage p1a \
        --out-root "$P1A_DIR" \
        --gpu-device 0 \
        --xtb-cores 4
else
    echo ">>> [Stage 1/3] SKIP P1-A (already done: $P1A_DIR/.done_p1a_controls)"
fi

# Stage 2: P2 (Dimeric 1HZH Fc [12 jobs] + Single-Cys WT-vs-Cys AF3 [24 jobs])
P2_DIR="$FV_ROOT/p2_igg_cys"
if [ ! -f "$P2_DIR/.done_p2_igg_cys" ]; then
    echo ">>> [Stage 2/3] Launching P2 (Dimeric 1HZH Fc + Single-Cys AF3) at $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    "$MTGASE_PY" "$SCRIPTS/wave5c_v52/run_p2_dimeric_igg_and_cys.py" \
        --out-root "$P2_DIR" \
        --gpu-device 0
else
    echo ">>> [Stage 2/3] SKIP P2 (already done: $P2_DIR/.done_p2_igg_cys)"
fi

# Stage 3: P1-B (Production De Novo + t5_r8 PBC 6-snap extraction + xtb + GPU4PySCF)
P1B_DIR="$FV_ROOT/p1b_denovo_qmmm"
if [ ! -f "$P1B_DIR/.done_p1b_qmmm" ]; then
    echo ">>> [Stage 3/3] Launching P1-B (Production De Novo + t5_r8 QM/MM) at $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    "$MTGASE_PY" "$SCRIPTS/r2_calibration/run_qmmm_stage_r2.py" \
        --stage p1b \
        --out-root "$P1B_DIR" \
        --p1a-root "$P1A_DIR" \
        --gpu-device 0 \
        --xtb-cores 4
else
    echo ">>> [Stage 3/3] SKIP P1-B (already done: $P1B_DIR/.done_p1b_qmmm)"
fi

touch "$FV_ROOT/.done_final_verification"
echo "=== FINAL VERIFICATION COMPLETE $(date -u +%Y-%m-%dT%H:%M:%SZ) ==="
