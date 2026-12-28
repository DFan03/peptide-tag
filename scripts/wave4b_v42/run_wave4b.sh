#!/usr/bin/env bash
set -euo pipefail

export CUDA_VISIBLE_DEVICES=0
export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false

OUT_ROOT=<DATA_ROOT>/peptide_tag/wave4b_v42
SCRIPTS=<DATA_ROOT>/peptide_tag/scripts/wave4b_v42
MTGASE_PY=<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python
MPNN_PY=<DATA_ROOT>/miniforge3/envs/mpnn/bin/python
AF2_PY=<DATA_ROOT>/miniforge3/envs/af2/bin/python

mkdir -p "$OUT_ROOT"

echo "[$(date -u +%FT%TZ)] Starting Wave-4B v4.2 3-Way Pre-Triad Bake-Off on work:0 A100..."

if [ ! -f "$OUT_ROOT/.done_wave4b_step0" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_wave4b_crystal_targets.py" --out-dir "$OUT_ROOT/targets"
  "$MPNN_PY" "$SCRIPTS/step0_af3_gate.py" --targets-manifest "$OUT_ROOT/targets/targets_manifest.json" --out-root "$OUT_ROOT" --gpu-device 0
fi

HWIN_MANIFEST="$OUT_ROOT/targets/h_win_manifest.json"
if [ ! -f "$HWIN_MANIFEST" ]; then
  echo "[$(date -u +%FT%TZ)] ERROR: $HWIN_MANIFEST missing after Step 0!"
  exit 2
fi

if [ ! -f "$OUT_ROOT/trackA_rfd4/.done_wave4b_trackA" ] || [ ! -f "$OUT_ROOT/.done_wave4b_trackA" ]; then
  "$MPNN_PY" "$SCRIPTS/trackA_rfd4.py" --h-win-manifest "$HWIN_MANIFEST" --out-root "$OUT_ROOT/trackA_rfd4" --gpu-device 0
  cp "$OUT_ROOT/trackA_rfd4/.done_wave4b_trackA" "$OUT_ROOT/.done_wave4b_trackA"
fi

if [ ! -f "$OUT_ROOT/trackB_boltzgen/.done_wave4b_trackB" ] || [ ! -f "$OUT_ROOT/.done_wave4b_trackB" ]; then
  "$MPNN_PY" "$SCRIPTS/trackB_boltzgen.py" --h-win-manifest "$HWIN_MANIFEST" --out-root "$OUT_ROOT/trackB_boltzgen" --gpu-device 0
  cp "$OUT_ROOT/trackB_boltzgen/.done_wave4b_trackB" "$OUT_ROOT/.done_wave4b_trackB"
fi

if [ ! -f "$OUT_ROOT/trackC_colabdesign/.done_wave4b_trackC" ] || [ ! -f "$OUT_ROOT/.done_wave4b_trackC" ]; then
  "$AF2_PY" "$SCRIPTS/trackC_colabdesign.py" --h-win-manifest "$HWIN_MANIFEST" --out-root "$OUT_ROOT/trackC_colabdesign"
  cp "$OUT_ROOT/trackC_colabdesign/.done_wave4b_trackC" "$OUT_ROOT/.done_wave4b_trackC"
fi

if [ ! -f "$OUT_ROOT/.done_wave4b_v42" ]; then
  "$MPNN_PY" "$SCRIPTS/step1_af3_bakeoff.py" --out-root "$OUT_ROOT" --gpu-device 0
fi

echo "[$(date -u +%FT%TZ)] Wave-4B v4.2 3-Way Pre-Triad Bake-Off COMPLETE."
