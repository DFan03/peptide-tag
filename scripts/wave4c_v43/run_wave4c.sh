#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

OUT_ROOT=<DATA_ROOT>/peptide_tag/wave4c_v43
SCRIPTS=<DATA_ROOT>/peptide_tag/scripts/wave4c_v43
MPNN_PY=<DATA_ROOT>/miniforge3/envs/mpnn/bin/python
AF2_PY=<DATA_ROOT>/miniforge3/envs/af2/bin/python
HWIN_MANIFEST=<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json

mkdir -p "$OUT_ROOT"

echo "[$(date -u +%FT%TZ)] Starting Wave-4C v4.3 on work:0 A100 (MEM_FRACTION=0.65)..."

# Stage 0 — Arm 1A (bb04 + bb03__raw Triad + C-Lip Co-Design + 7-Mode AF3 + Exit/Cys)
if [ ! -f "$OUT_ROOT/.done_wave4c_arm1a" ]; then
  "$MPNN_PY" "$SCRIPTS/arm1a_bb04_bb03.py" --out-root "$OUT_ROOT/arm1a" --gpu-device 0
  cp "$OUT_ROOT/arm1a/.done_wave4c_arm1a" "$OUT_ROOT/.done_wave4c_arm1a"
fi

# Stage 1 — Arm 1B (RFD4-PPI 3.40.x/3.30.x N=32 + joint MPNN + gated AF3)
if [ ! -f "$OUT_ROOT/.done_wave4c_arm1b" ]; then
  "$MPNN_PY" "$SCRIPTS/arm1b_rfd4_ppi.py" --h-win-manifest "$HWIN_MANIFEST" --out-root "$OUT_ROOT/arm1b" --gpu-device 0
  cp "$OUT_ROOT/arm1b/.done_wave4c_arm1b" "$OUT_ROOT/.done_wave4c_arm1b"
fi

# Stage 2 — Arm 3 (4-traj fixed ColabDesign seeds 4183/4101/4201/4242 + SolubleMPNN + gated AF3)
if [ ! -f "$OUT_ROOT/.done_wave4c_arm3" ]; then
  "$AF2_PY" "$SCRIPTS/arm3_colabdesign.py" --h-win-manifest "$HWIN_MANIFEST" --out-root "$OUT_ROOT/arm3" --gpu-device 0
  cp "$OUT_ROOT/arm3/.done_wave4c_arm3" "$OUT_ROOT/.done_wave4c_arm3"
fi

# Stage 3 — Arm 2 (32 N/C-Term Split-De-Novo 3.40.x/3.30.x 112-120 aa + Goldilocks BSA + gated AF3)
if [ ! -f "$OUT_ROOT/.done_wave4c_arm2" ]; then
  "$MPNN_PY" "$SCRIPTS/arm2_split_denovo.py" --out-root "$OUT_ROOT/arm2" --gpu-device 0
  cp "$OUT_ROOT/arm2/.done_wave4c_arm2" "$OUT_ROOT/.done_wave4c_arm2"
fi

# Final Consolidation
if [ ! -f "$OUT_ROOT/.done_wave4c_v43" ]; then
  "$MPNN_PY" "$SCRIPTS/consolidate_wave4c.py" --out-root "$OUT_ROOT"
fi

echo "[$(date -u +%FT%TZ)] Wave-4C v4.3 COMPLETE."
