#!/usr/bin/env bash
set -euo pipefail

# Spec B (Stage 2 Calibrated 2D REUS PMF Queue on cloud:0,1)
# Strictly uses GPUs 0,1 ONLY (CUDA_VISIBLE_DEVICES=0,1); NEVER touches GPU 2 or 3!
# Usage:
#   bash run_opt1d_pmf_cloud_queue.sh [--dry-run] [--wait-sentinels f1,f2]
#
# Queue Order (Spec B.2):
#   1. spy003   -> 2. az01 -> 3. v43_bb03 -> 4. az18 -> 5. res3

export CUDA_VISIBLE_DEVICES="0,1"
GPUS="0,1"

DRY_RUN=0
WAIT_SENTINELS=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run)
      DRY_RUN=1
      shift
      ;;
    --wait-sentinels)
      WAIT_SENTINELS="${2:?comma-separated sentinel paths required}"
      shift 2
      ;;
    *)
      echo "ERROR: Unknown argument: $1" >&2
      exit 2
      ;;
  esac
done

# Hard GPU safety guard: NEVER allow GPU 2 or 3
if [[ "$CUDA_VISIBLE_DEVICES" != "0,1" || "$GPUS" != "0,1" ]]; then
  echo "FATAL: GPU guard triggered (CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES, GPUS=$GPUS). Only 0,1 allowed." >&2
  exit 3
fi

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
REUS_SCRIPT="<DATA_ROOT>/peptide_tag/scripts/option1/run_corridor_2d_reus_pmf.py"
MBAR_SCRIPT="<DATA_ROOT>/peptide_tag/scripts/option1/analyze_2d_pmf_mbar.py"
INP="<DATA_ROOT>/peptide_tag/option1_apo/inputs"
PMF_ROOT="<DATA_ROOT>/peptide_tag/option1_pmf"

# Calibrated Spec B.1 parameters (NO HMR, dt=2.0 fs)
K_D="1200.0"
K_N="7.0"
TEMP_K="310.0"
DT_FS="2.0"
SMD_NS="5.0"
INIT_NS="5.0"
EXTEND_NS="10.0"
INIT_EQUIL_NS="1.0"
EXTEND_EQUIL_NS="2.0"
SWAP_PS="2.0"
SAMPLE_PS="1.0"
WORKERS_PER_GPU="2"
N_BOOT="200"

# Ordered Spec B.2 queue: "<label>|<sys_key>|<closed_file_or_NONE>|<open_file>|<holo_file>"
QUEUE=(
  "spy003|spy003|spy003_apo_closed.cif|spy003_apo_open.pdb|spy003_holo.cif"
  "az01|bb08_s1_az01|az01_apo_closed.cif|az01_apo_open.cif|az01_holo.cif"
  "v43_bb03|v43_bb03|v43_bb03_apo_closed.cif|v43_bb03_apo_open.pdb|v43_bb03_holo.cif"
  "az18|bb08_s1_az18|az18_apo_closed_threaded.cif|az18_apo_open.cif|az18_holo.cif"
  "res3|bb08_s1_res3|res3_apo_closed.cif|res3_apo_open.cif|res3_holo.cif"
)

if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "=== SPEC B 2D REUS PMF QUEUE DRY-RUN ==="
  echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES  GPUS=$GPUS  WORKERS_PER_GPU=$WORKERS_PER_GPU"
  echo "Params: k_d=$K_D kJ/mol/nm^2, k_n=$K_N kJ/mol, temp=${TEMP_K}K, dt=${DT_FS}fs (NO HMR), smd=${SMD_NS}ns, init=${INIT_NS}ns/half, auto_extend=${EXTEND_NS}ns/half (gate |fwd-rev|<=1.0 kcal/mol), swap=${SWAP_PS}ps, sample=${SAMPLE_PS}ps, n_boot=${N_BOOT}"
  echo "REUS_SCRIPT=$REUS_SCRIPT"
  echo "MBAR_SCRIPT=$MBAR_SCRIPT"
  echo "PMF_ROOT=$PMF_ROOT"
  idx=0
  for item in "${QUEUE[@]}"; do
    idx=$((idx + 1))
    IFS="|" read -r label sys_key closed_f open_f holo_f <<< "$item"
    workdir="$PMF_ROOT/${label}"
    sentinel="$PMF_ROOT/.done_${label}_pmf"
    if [[ "$closed_f" == "NONE" || ! -f "$INP/$closed_f" ]]; then
      closed_mode="NONE (Rev-SMD from open_struct)"
    else
      closed_mode="$INP/$closed_f (EXISTS)"
    fi
    open_status="MISSING"
    [[ -f "$INP/$open_f" ]] && open_status="EXISTS"
    holo_status="MISSING"
    [[ -f "$INP/$holo_f" ]] && holo_status="EXISTS"
    done_status="PENDING"
    [[ -f "$sentinel" ]] && done_status="DONE"
    echo "[$idx] label=$label sys_key=$sys_key status=$done_status"
    echo "    closed=$closed_mode"
    echo "    open=$INP/$open_f ($open_status)"
    echo "    holo=$INP/$holo_f ($holo_status)"
    echo "    workdir=$workdir  sentinel=$sentinel"
    if [[ "$open_status" != "EXISTS" || "$holo_status" != "EXISTS" ]]; then
      echo "ERROR: Missing required input for $label" >&2
      exit 4
    fi
  done
  echo "=== DRY-RUN OK (0 errors) ==="
  exit 0
fi

if [[ -n "$WAIT_SENTINELS" ]]; then
  IFS="," read -ra WAIT_ARR <<< "$WAIT_SENTINELS"
  echo "[$(date -u +%FT%TZ)] Waiting for ${#WAIT_ARR[@]} prerequisite sentinel(s): $WAIT_SENTINELS"
  while true; do
    all_ok=1
    for sf in "${WAIT_ARR[@]}"; do
      if [[ ! -f "$sf" ]]; then
        all_ok=0
        break
      fi
    done
    if [[ "$all_ok" -eq 1 ]]; then
      echo "[$(date -u +%FT%TZ)] All prerequisite sentinels detected."
      break
    fi
    sleep 30
  done
fi

mkdir -p "$PMF_ROOT"

run_one_system() {
  local label="$1"
  local sys_key="$2"
  local closed_f="$3"
  local open_f="$4"
  local holo_f="$5"
  local workdir="$PMF_ROOT/${label}"
  local sentinel="$PMF_ROOT/.done_${label}_pmf"

  if [[ -f "$sentinel" ]]; then
    echo "[$(date -u +%FT%TZ)] SKIP $label ($sentinel exists)"
    return 0
  fi

  mkdir -p "$workdir"

  local closed_arg=()
  if [[ "$closed_f" != "NONE" && -f "$INP/$closed_f" ]]; then
    closed_arg=(--closed-struct "$INP/$closed_f")
  else
    echo "[$(date -u +%FT%TZ)] INFO $label: no closed structure ($closed_f); using Rev-SMD from $open_f"
  fi

  echo "[$(date -u +%FT%TZ)] START $label (sys_key=$sys_key, GPUs=$GPUS, dt=${DT_FS}fs, k_d=$K_D, k_n=$K_N, ${INIT_NS}ns/half)"
  "$MD_PY" "$REUS_SCRIPT" \
    --sys-key "$sys_key" \
    --workdir "$workdir" \
    "${closed_arg[@]}" \
    --open-struct "$INP/$open_f" \
    --holo-cif "$INP/$holo_f" \
    --k-d "$K_D" \
    --k-n "$K_N" \
    --temp-k "$TEMP_K" \
    --dt-fs "$DT_FS" \
    --smd-ns "$SMD_NS" \
    --ns-per-win "$INIT_NS" \
    --swap-ps "$SWAP_PS" \
    --sample-ps "$SAMPLE_PS" \
    --platform CUDA \
    --gpus "$GPUS" \
    --workers-per-gpu "$WORKERS_PER_GPU"

  echo "[$(date -u +%FT%TZ)] MBAR (${INIT_NS}ns/half, equil=${INIT_EQUIL_NS}ns): $label"
  "$MD_PY" "$MBAR_SCRIPT" --workdir "$workdir" --equil-ns "$INIT_EQUIL_NS" --n-boot "$N_BOOT"

  local hyst_pass
  hyst_pass=$("$MD_PY" -c "import json; d=json.load(open('$workdir/pmf_mbar_summary.json')); print('1' if d.get('hysteresis_pass') else '0')")
  if [[ "$hyst_pass" != "1" ]]; then
    local hyst_val
    hyst_val=$("$MD_PY" -c "import json; d=json.load(open('$workdir/pmf_mbar_summary.json')); print(f\"{d.get('hysteresis_kcal', float('nan')):.3f}\")")
    echo "[$(date -u +%FT%TZ)] AUTO-EXTEND $label: hysteresis=${hyst_val} kcal/mol > 1.0 -> extending to ${EXTEND_NS}ns/half"
    "$MD_PY" "$REUS_SCRIPT" \
      --sys-key "$sys_key" \
      --workdir "$workdir" \
      "${closed_arg[@]}" \
      --open-struct "$INP/$open_f" \
      --holo-cif "$INP/$holo_f" \
      --k-d "$K_D" \
      --k-n "$K_N" \
      --temp-k "$TEMP_K" \
      --dt-fs "$DT_FS" \
      --smd-ns "$SMD_NS" \
      --ns-per-win "$EXTEND_NS" \
      --swap-ps "$SWAP_PS" \
      --sample-ps "$SAMPLE_PS" \
      --platform CUDA \
      --gpus "$GPUS" \
      --workers-per-gpu "$WORKERS_PER_GPU"

    echo "[$(date -u +%FT%TZ)] MBAR (${EXTEND_NS}ns/half, equil=${EXTEND_EQUIL_NS}ns): $label"
    "$MD_PY" "$MBAR_SCRIPT" --workdir "$workdir" --equil-ns "$EXTEND_EQUIL_NS" --n-boot "$N_BOOT"
  fi

  cp "$workdir/pmf_mbar_summary.json" "$sentinel"
  echo "[$(date -u +%FT%TZ)] DONE $label -> $sentinel"
}

echo "[$(date -u +%FT%TZ)] === SPEC B 2D REUS PMF QUEUE START (CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES) ==="
for item in "${QUEUE[@]}"; do
  IFS="|" read -r label sys_key closed_f open_f holo_f <<< "$item"
  run_one_system "$label" "$sys_key" "$closed_f" "$open_f" "$holo_f"
done

touch "$PMF_ROOT/.done_opt1d_pmf_cloud_queue"
echo "[$(date -u +%FT%TZ)] === SPEC B 2D REUS PMF QUEUE COMPLETE ==="
