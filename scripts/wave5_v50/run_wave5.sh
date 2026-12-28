#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

OUT_ROOT=<DATA_ROOT>/peptide_tag/wave5_v50
SCRIPTS=<DATA_ROOT>/peptide_tag/scripts/wave5_v50
MPNN_PY=<DATA_ROOT>/miniforge3/envs/mpnn/bin/python
HWIN_MANIFEST=<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json

mkdir -p "$OUT_ROOT"

echo "[$(date -u +%FT%TZ)] Starting Wave-5 v5.0 on work:0 A100 (MEM_FRACTION=0.65)..."

# Track 0 — Fast Rescue & surfMPNN_v2 Polish of Already-Generated Backside Scaffolds
if [ ! -f "$OUT_ROOT/.done_wave5_track0" ]; then
  "$MPNN_PY" "$SCRIPTS/track0_rescue.py" --out-root "$OUT_ROOT/track0" --gpu-device 0
  cp "$OUT_ROOT/track0/.done_wave5_track0" "$OUT_ROOT/.done_wave5_track0"
fi

# Track 2 — Conditional Calibrated Backside-Exit Expansion (ONLY if Track 0 < 3 theta>=110 scaffolds)
if [ ! -f "$OUT_ROOT/.done_wave5_track2" ]; then
  "$MPNN_PY" "$SCRIPTS/track2_expansion.py" --h-win-manifest "$HWIN_MANIFEST" --track0-root "$OUT_ROOT/track0" --out-root "$OUT_ROOT/track2" --gpu-device 0
  cp "$OUT_ROOT/track2/.done_wave5_track2" "$OUT_ROOT/.done_wave5_track2"
fi

# Track 1 — Minimal-Perturbation Catalytic Triad Grafting (bb04 + v43_bb03_polished + v42_bb03 + Track0/2 winners)
if [ ! -f "$OUT_ROOT/.done_wave5_track1" ]; then
  "$MPNN_PY" "$SCRIPTS/track1_catalytic.py" --track0-root "$OUT_ROOT/track0" --track2-root "$OUT_ROOT/track2" --out-root "$OUT_ROOT/track1" --gpu-device 0
  cp "$OUT_ROOT/track1/.done_wave5_track1" "$OUT_ROOT/.done_wave5_track1"
fi

# Final Consolidation
if [ ! -f "$OUT_ROOT/.done_wave5_v50" ]; then
  "$MPNN_PY" "$SCRIPTS/consolidate_wave5.py" --out-root "$OUT_ROOT"
fi

echo "[$(date -u +%FT%TZ)] Wave-5 v5.0 COMPLETE."
