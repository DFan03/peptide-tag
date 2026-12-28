#!/usr/bin/env bash
set -euo pipefail

# Greedy Tier 2 4.0 fs + cube apo blitz on cloud:0/1/3 in isolated staging outdir.
# Stream-promotes completed t2_* dirs (with .done_*) into xval_tier2/runs/ without clobbering active dirs.

GPU_ID=""
SHARD_PATH=""
STAGE_DIR=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --gpu) GPU_ID="${2:-}"; shift 2 ;;
    --shard) SHARD_PATH="${2:-}"; shift 2 ;;
    --stage-dir) STAGE_DIR="${2:-}"; shift 2 ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
done

if [[ -z "$GPU_ID" || -z "$SHARD_PATH" || -z "$STAGE_DIR" ]]; then
  echo "Usage: $0 --gpu <0|1|2|3> --shard <path> --stage-dir <path>" >&2
  exit 2
fi

export CUDA_VISIBLE_DEVICES="$GPU_ID"
export OPENMM_CPU_THREADS="${OPENMM_CPU_THREADS:-2}"
export OPENMM_CUDA_COMPILER=/usr/local/cuda/bin/nvcc || true

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
REPO="<DATA_ROOT>/peptide_tag"
XVAL_DIR="$REPO/scripts/xval_optionA"
OUT_ROOT="$REPO/xval_tier2/runs"

mkdir -p "$STAGE_DIR" "$OUT_ROOT"

promote_done() {
  for d in "$STAGE_DIR"/t2_*; do
    [[ -d "$d" ]] || continue
    local name
    name="$(basename "$d")"
    if compgen -G "$d/.done_*" >/dev/null; then
      if [[ -e "$OUT_ROOT/$name" ]]; then
        echo "[SKIP] $name exists/active in $OUT_ROOT"
        continue
      fi
      mv "$d" "$OUT_ROOT/$name"
      echo "[PROMOTED] $name -> $OUT_ROOT/$name"
    fi
  done
}

echo "[$(date -u +%FT%TZ)] Starting greedy Tier 2 blitz: gpu=$GPU_ID shard=$SHARD_PATH stage=$STAGE_DIR"
(
  while true; do
    sleep 10
    promote_done
  done
) &
PROMO_PID=$!
trap 'kill "$PROMO_PID" 2>/dev/null || true' EXIT

"$MD_PY" -u "$XVAL_DIR/run_tier2_md.py" \
  --run-shard "$SHARD_PATH" \
  --outdir "$STAGE_DIR" \
  --pdb-cache "$REPO/r2_md/pdb_cache" \
  --params-dir "$REPO/scripts/r2_calibration" \
  --inputs-dir "$REPO/xval_tier2/inputs" \
  --controls-json "$REPO/scripts/controls_v3/controls_v3_unified.json" \
  --gpu-index 0 \
  --skip-missing-tier1

kill "$PROMO_PID" 2>/dev/null || true
wait "$PROMO_PID" 2>/dev/null || true
promote_done

echo "[$(date -u +%FT%TZ)] Greedy Tier 2 blitz COMPLETE: gpu=$GPU_ID shard=$SHARD_PATH"
