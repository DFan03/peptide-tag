#!/usr/bin/env bash
set -uo pipefail

# Option 1 Part D: Stage (ii) Corridor 2D REUS PMF + MBAR Analyzer (4 fs HMR)
# Usage: bash run_opt1d_2d_pmf_cloud.sh <sys_key> <closed_file_or_NONE> <open_file> <holo_file> [gpus]
# DO NOT RUN until Neon dry tests pass and Main approves launch!

SYS_KEY="${1:?sys_key required}"
CLOSED_FILE="${2:?closed_file or NONE}"
OPEN_FILE="${3:?open_file required}"
HOLO_FILE="${4:?holo_file required}"
GPUS="${5:-0,1}"

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
REUS_SCRIPT="<DATA_ROOT>/peptide_tag/scripts/option1/run_corridor_2d_reus_pmf.py"
MBAR_SCRIPT="<DATA_ROOT>/peptide_tag/scripts/option1/analyze_2d_pmf_mbar.py"
INP="<DATA_ROOT>/peptide_tag/option1_apo/inputs"
WORKDIR="<DATA_ROOT>/peptide_tag/option1_pmf/${SYS_KEY}"

mkdir -p "$WORKDIR"

CLOSED_ARG=()
if [[ "$CLOSED_FILE" != "NONE" ]]; then
  CLOSED_ARG=(--closed-struct "$INP/$CLOSED_FILE")
fi

echo "[$(date -u +%FT%TZ)] START Stage (ii) 2D REUS PMF: $SYS_KEY (GPUs=$GPUS)"
"$MD_PY" "$REUS_SCRIPT" \
  --sys-key "$SYS_KEY" \
  --workdir "$WORKDIR" \
  "${CLOSED_ARG[@]}" \
  --open-struct "$INP/$OPEN_FILE" \
  --holo-cif "$INP/$HOLO_FILE" \
  --k-d 1200.0 \
  --k-n 7.0 \
  --temp-k 310.0 \
  --dt-fs 4.0 \
  --smd-ns 5.0 \
  --ns-per-win 10.0 \
  --swap-ps 2.0 \
  --sample-ps 1.0 \
  --platform CUDA \
  --gpus "$GPUS" \
  --workers-per-gpu 2

echo "[$(date -u +%FT%TZ)] START MBAR Analysis: $SYS_KEY"
"$MD_PY" "$MBAR_SCRIPT" --workdir "$WORKDIR" --equil-ns 2.0 --n-boot 200
echo "[$(date -u +%FT%TZ)] DONE Stage (ii) 2D PMF: $SYS_KEY"
