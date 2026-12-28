#!/usr/bin/env bash
set -euo pipefail

export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export MPNN_PYTHON=<DATA_ROOT>/miniforge3/envs/mpnn/bin/python
export XLA_PYTHON_CLIENT_PREALLOCATE=false

OUT_ROOT=<DATA_ROOT>/peptide_tag/wave4_v40
SCRIPTS=<DATA_ROOT>/peptide_tag/scripts/wave4_binder_first
MTGASE_PY=<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python
AF2_PY=<DATA_ROOT>/miniforge3/envs/af2/bin/python

mkdir -p "$OUT_ROOT"

while pgrep -f "run_gpu4pyscf_sp_r2.py" >/dev/null 2>&1; do
  echo "[$(date -u +%FT%TZ)] Waiting for run_gpu4pyscf_sp_r2.py on work:0..."
  sleep 20
done

echo "[$(date -u +%FT%TZ)] Starting Wave-4 (v4.1 Round 8D Locked) on work:0 A100..."

if [ ! -f "$OUT_ROOT/.done_wave4_targets" ]; then
  "$MTGASE_PY" "$SCRIPTS/build_wave4_sfgfp_targets.py" --out-dir "$OUT_ROOT/targets"
  date -u +%FT%TZ > "$OUT_ROOT/.done_wave4_targets"
fi

if [ ! -f "$OUT_ROOT/.done_wave4_arm2_gate" ]; then
  set +e
  "$AF2_PY" "$SCRIPTS/arm2_colabdesign_insitu.py" \
    --targets-manifest "$OUT_ROOT/targets/sfgfp_targets_manifest.json" \
    --out-root "$OUT_ROOT/arm2_colabdesign" \
    --two-traj-gate
  rc=$?
  set -e
  if [ "$rc" -ne 0 ] && [ "$rc" -ne 2 ]; then
    echo "[$(date -u +%FT%TZ)] Arm-2 2-traj gate crashed with rc=$rc"
    exit "$rc"
  fi
  date -u +%FT%TZ > "$OUT_ROOT/.done_wave4_arm2_gate"
fi

GATE_PASS=$("$MPNN_PYTHON" -c "import json; print(int(bool(json.load(open('$OUT_ROOT/arm2_colabdesign/gate_2traj_result.json')).get('gate_passed', False))))")
echo "[$(date -u +%FT%TZ)] Arm-2 2-traj gate_passed=$GATE_PASS"

if [ "$GATE_PASS" -eq 1 ]; then
  N_UNCOND=64
  N_CATH=64
  TOP_BB=16
  MAX_POST=20
else
  N_UNCOND=64
  N_CATH=96
  TOP_BB=24
  MAX_POST=36
fi

if [ ! -f "$OUT_ROOT/arm1_rfd4/.done_wave4_arm1" ]; then
  "$MPNN_PYTHON" "$SCRIPTS/arm1_rfd4_insitu.py" \
    --targets-manifest "$OUT_ROOT/targets/sfgfp_targets_manifest.json" \
    --out-root "$OUT_ROOT/arm1_rfd4" \
    --gpu-device 0 \
    --n-uncond "$N_UNCOND" \
    --n-cath "$N_CATH" \
    --top-bb "$TOP_BB" \
    --max-post-triad "$MAX_POST"
fi

if [ ! -f "$OUT_ROOT/arm2_colabdesign/.done_wave4_arm2" ]; then
  if [ "$GATE_PASS" -eq 1 ]; then
    "$AF2_PY" "$SCRIPTS/arm2_colabdesign_insitu.py" \
      --targets-manifest "$OUT_ROOT/targets/sfgfp_targets_manifest.json" \
      --out-root "$OUT_ROOT/arm2_colabdesign" \
      --lean-8traj
  else
    echo "[]" > "$OUT_ROOT/arm2_colabdesign/arm2_top20.json"
    echo "[]" > "$OUT_ROOT/arm2_colabdesign/arm2_pre_triad_top8.json"
    echo "SKIPPED_BY_2TRAJ_GATE $(date -u +%FT%TZ)" > "$OUT_ROOT/arm2_colabdesign/.done_wave4_arm2"
  fi
fi

if [ ! -f "$OUT_ROOT/.done_wave4_v40" ]; then
  "$MPNN_PYTHON" "$SCRIPTS/run_wave4_funnel.py" \
    --out-root "$OUT_ROOT" \
    --gpu-device 0
fi

echo "[$(date -u +%FT%TZ)] Wave-4 (v4.1 Round 8D Locked) Pipeline COMPLETE."
