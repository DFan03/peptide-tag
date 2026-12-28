#!/usr/bin/env bash
set -uo pipefail

# Option 1 Part C follow-up for promoted az01_res3_combE_K79 on cloud:1 (dt = 2.0 fs, NO HMR)
# Usage: bash run_opt1c_az01_cloud.sh [gpu_index] [--wait-sentinel <path>]

GPU_IDX="${1:-1}"
WAIT_SENTINEL=""
shift $(( $# > 0 ? 1 : 0 ))
while [[ $# -gt 0 ]]; do
  case "$1" in
    --wait-sentinel)
      WAIT_SENTINEL="${2:-<DATA_ROOT>/peptide_tag/option1_apo/runs/.done_opt1c_cloud_gpu1}"
      shift 2
      ;;
    *) echo "Unknown arg: $1" >&2; exit 2 ;;
  esac
done

if [[ -n "$WAIT_SENTINEL" ]]; then
  echo "[$(date -u +%FT%TZ)] Waiting for sentinel ($WAIT_SENTINEL)..."
  while [[ ! -f "$WAIT_SENTINEL" ]]; do
    sleep 30
  done
  echo "[$(date -u +%FT%TZ)] Detected $WAIT_SENTINEL."
fi

export CUDA_VISIBLE_DEVICES="$GPU_IDX"

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPT="<DATA_ROOT>/peptide_tag/scripts/option1/run_apo_bidir_md.py"
INP="<DATA_ROOT>/peptide_tag/option1_apo/inputs"
OUT="<DATA_ROOT>/peptide_tag/option1_apo/runs"
mkdir -p "$OUT"

run_stage() {
  local run_tag="$1"
  local sys_key="$2"
  local inp_file="$3"
  local holo_file="$4"
  local temp_k="$5"
  local dur_ns="$6"
  local done_file="$OUT/$run_tag/.done_${run_tag}"
  if [[ -f "$done_file" ]]; then
    echo "[$(date -u +%FT%TZ)] SKIP $run_tag ($done_file exists)"
    return 0
  fi
  echo "[$(date -u +%FT%TZ)] START $run_tag (GPU=$GPU_IDX, T=${temp_k}K, ${dur_ns}ns, dt=2.0fs)"
  if "$MD_PY" "$SCRIPT" \
      --run-tag "$run_tag" \
      --sys-key "$sys_key" \
      --input-struct "$INP/$inp_file" \
      --holo-cif "$INP/$holo_file" \
      --outdir "$OUT" \
      --temp-k "$temp_k" \
      --duration-ns "$dur_ns" \
      --dt-fs 2.0 \
      --save-ps 50.0 \
      --platform CUDA \
      --gpu-index 0; then
    echo "[$(date -u +%FT%TZ)] DONE $run_tag"
  else
    echo "[$(date -u +%FT%TZ)] FAILED $run_tag" >&2
    return 1
  fi
}

run_stage "az01_apo_closed_310K" "bb08_s1_az01" "az01_apo_closed.cif" "az01_holo.cif" 310.0 50.0
run_stage "az01_apo_closed_350K" "bb08_s1_az01" "az01_apo_closed.cif" "az01_holo.cif" 350.0 20.0
run_stage "az01_apo_open_310K"   "bb08_s1_az01" "az01_apo_open.cif"   "az01_holo.cif" 310.0 50.0

touch "$OUT/.done_opt1c_az01_cloud_gpu1"
echo "[$(date -u +%FT%TZ)] ALL az01 Option 1C jobs complete (.done_opt1c_az01_cloud_gpu1)"
