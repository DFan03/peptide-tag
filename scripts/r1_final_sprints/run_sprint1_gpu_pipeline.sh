#!/usr/bin/env bash
set -euo pipefail

# Sprint 1 Deterministic Resumable (.done_*) Pipeline (100% 0-Cys, Host-Agnostic, Lane-Split):
#   --mode cpu-work-prep   (work CPU ONLY): Stage 0 CPU, Stage 1 build
#   --mode gpu-cloud-stage1 (cloud 4090s ONLY): Chai-1, AF3 Stage 1A/1B
#   --mode cpu-work-score  (work CPU ONLY): Stage 1A/1B CPU scoring + stage2_shortlist.json
#   --mode gpu-cloud-md    (cloud 4090s ONLY): Stage 2 2ns MD, Stage 3 20nsx3 unapprox TI + 50ns apo MD

DRY_RUN=0
MODE=""
GPU_DEVICE="${GPU_DEVICE:-}"
ALLOW_WORK_GPU=0
WAIT_SENTINEL=""
SPRINT1_ROOT="${SPRINT1_ROOT:-<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run)
      DRY_RUN=1
      shift 1
      ;;
    --mode)
      MODE="${2:-}"
      shift 2
      ;;
    --gpu-device)
      GPU_DEVICE="${2:-0}"
      shift 2
      ;;
    --allow-work-gpu)
      ALLOW_WORK_GPU=1
      shift 1
      ;;
    --wait-sentinel)
      WAIT_SENTINEL="${2:-}"
      shift 2
      ;;
    --out-root)
      SPRINT1_ROOT="${2:-$SPRINT1_ROOT}"
      shift 2
      ;;
    *)
      echo "Unknown arg: $1" >&2
      exit 2
      ;;
  esac
done

export TMPDIR=<DATA_ROOT>/tmp
export HF_HOME=<DATA_ROOT>/hf_cache
export HF_HUB_CACHE=<DATA_ROOT>/hf_cache/hub
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION=0.65

HOST_SHORT="$(hostname -s 2>/dev/null || hostname)"
IS_WORK=0
if [[ "$HOST_SHORT" == "work" ]] || { [[ -d "<DATA_ROOT>/pd/weights/chai1" ]] && [[ ! -d "/data/weights/chai1" ]]; }; then
  IS_WORK=1
fi

if [[ -z "$MODE" ]]; then
  if [[ "$IS_WORK" -eq 1 ]]; then
    if [[ -n "${CUDA_VISIBLE_DEVICES:-}" || -n "${GPU_DEVICE:-}" ]]; then
      echo "[WORK_GPU_LANE_GUARD] Refusing GPU execution on host=work ($HOST_SHORT). Use --mode cpu-work-prep/cpu-work-score on work or --mode gpu-cloud-stage1/gpu-cloud-md on cloud." >&2
      exit 2
    fi
    MODE="cpu-work-prep"
  else
    MODE="gpu-cloud-stage1"
  fi
fi

if [[ "$MODE" == "cpu-work" ]]; then MODE="cpu-work-prep"; fi
if [[ "$MODE" == "gpu-cloud" ]]; then MODE="gpu-cloud-stage1"; fi
if [[ "$MODE" == "gpu-work" ]]; then MODE="gpu-work-stage1"; fi

if [[ "$MODE" != "cpu-work-prep" && "$MODE" != "cpu-work-score" && "$MODE" != "gpu-cloud-stage1" && "$MODE" != "gpu-cloud-md" && "$MODE" != "gpu-work-stage1" ]]; then
  echo "Invalid --mode '$MODE' (must be cpu-work-prep, cpu-work-score, gpu-cloud-stage1, gpu-cloud-md, or gpu-work-stage1)" >&2
  exit 2
fi

if [[ "$IS_WORK" -eq 1 ]]; then
  if [[ "$MODE" == gpu-cloud* ]]; then
    echo "[WORK_GPU_LANE_GUARD] Refusing --mode $MODE on host=work ($HOST_SHORT)." >&2
    exit 2
  elif [[ "$MODE" == gpu-work* ]]; then
    if [[ "$ALLOW_WORK_GPU" -ne 1 ]]; then
      echo "[WORK_GPU_LANE_GUARD] --mode $MODE on host=work ($HOST_SHORT) requires explicit --allow-work-gpu." >&2
      exit 2
    fi
    if [[ "$DRY_RUN" -eq 0 ]]; then
      FREE_MIB="$(nvidia-smi --id=0 --query-gpu=memory.free --format=csv,noheader,nounits 2>/dev/null | head -n1 | tr -d '[:space:]' || echo 0)"
      HEAVY_PROCS="$(nvidia-smi --id=0 --query-compute-apps=pid,process_name,used_memory --format=csv,noheader,nounits 2>/dev/null | awk -F',' '{gsub(/^[ \t]+|[ \t]+$/, "", $3); if ($3+0 > 12000) print $0}' || true)"
      if [[ -z "$FREE_MIB" || "$FREE_MIB" -lt 50000 || -n "$HEAVY_PROCS" ]]; then
        echo "[WORK_GPU_LANE_GUARD] Refusing --mode $MODE: free_mib=${FREE_MIB:-0} (<50000) or heavy foreign procs (>12000 MiB): ${HEAVY_PROCS:-none}." >&2
        exit 2
      fi
    fi
    export XLA_PYTHON_CLIENT_PREALLOCATE=false
    export XLA_PYTHON_CLIENT_MEM_FRACTION=0.75
  elif [[ -n "${CUDA_VISIBLE_DEVICES:-}" || -n "${GPU_DEVICE:-}" ]]; then
    echo "[WORK_GPU_LANE_GUARD] Refusing GPU execution on host=work ($HOST_SHORT) (mode=$MODE, CUDA_VISIBLE_DEVICES='${CUDA_VISIBLE_DEVICES:-}', GPU_DEVICE='${GPU_DEVICE:-}')." >&2
    exit 2
  fi
elif [[ "$MODE" == gpu-work* ]]; then
  echo "[CLOUD_GPU_LANE_GUARD] --mode $MODE is reserved for host=work, not $HOST_SHORT." >&2
  exit 2
fi

SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints"
RESULTS_DIR="<DATA_ROOT>/peptide_tag/results/r1_final_sprints"

if [[ "$IS_WORK" -eq 1 ]]; then
  export CHAI_DOWNLOADS_DIR="${CHAI_DOWNLOADS_DIR:-<DATA_ROOT>/pd/weights/chai1}"
  MTGASE_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
  AF3_PY="/opt/soft/anaconda3/envs/af3/bin/python"
  CHAI1_PY="<DATA_ROOT>/miniforge3/envs/chai1/bin/python"
  CUDA_PY="<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python"
else
  export CHAI_DOWNLOADS_DIR="${CHAI_DOWNLOADS_DIR:-/data/weights/chai1}"
  MTGASE_PY="/data/miniforge3/envs/af3/bin/python"
  AF3_PY="/data/miniforge3/envs/af3/bin/python"
  CHAI1_PY="/data/miniforge3/envs/chai1/bin/python"
  CUDA_PY="/data/miniforge3/envs/mtgase_md/bin/python"
fi
GPU_DEVICE="${GPU_DEVICE:-0}"

run_step() {
  local sentinel="$1"
  local label="$2"
  shift 2
  if [[ "$DRY_RUN" -eq 1 ]]; then
    local done_flag="pending"
    if [[ -f "$sentinel" ]]; then done_flag="done"; fi
    echo "[DRY-RUN] [$done_flag] $label | sentinel=$sentinel"
    echo "          cmd: $*"
    return 0
  fi
  if [[ ! -f "$sentinel" ]]; then
    echo "[$(date -u +%FT%TZ)] === START: $label ==="
    "$@"
    touch "$sentinel"
    echo "[$(date -u +%FT%TZ)] === DONE:  $label ==="
  else
    echo "[$(date -u +%FT%TZ)] === SKIP (already done): $label ==="
  fi
}

if [[ "$DRY_RUN" -eq 1 ]]; then
  for req in "$SCRIPTS/run_sprint1_stage0_cpu.py" "$SCRIPTS/build_sprint1_denovo.py" "$SCRIPTS/score_sprint1_stage1.py" "$MTGASE_PY"; do
    if [[ ! -e "$req" ]]; then
      echo "[DRY-RUN ERROR] Missing required path: $req" >&2
      exit 1
    fi
  done
  echo "[DRY-RUN] Verified scripts & python binaries exist. MODE=$MODE SPRINT1_ROOT=$SPRINT1_ROOT"
else
  if [[ -n "$WAIT_SENTINEL" ]]; then
    echo "[$(date -u +%FT%TZ)] Waiting at 0 GPU for sentinel: $WAIT_SENTINEL"
    while [[ ! -f "$WAIT_SENTINEL" ]]; do
      sleep 30
    done
  fi
  mkdir -p "$SPRINT1_ROOT" "$RESULTS_DIR" "$TMPDIR"
fi

if [[ "$MODE" == "cpu-work-prep" ]]; then
  # 1. Stage 0 CPU Triage (work CPU)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage0_cpu" "Stage 0 CPU Triage" \
    env CUDA_VISIBLE_DEVICES="" "$MTGASE_PY" "$SCRIPTS/run_sprint1_stage0_cpu.py" \
    --out-root "$SPRINT1_ROOT" --results-dir "$RESULTS_DIR"

  # 2. Build Chai-1 & AF3 Stage 1A + Stage 1B Inputs (work CPU)
  run_step "$SPRINT1_ROOT/.done_sprint1_build" "Build Stage 1A & 1B Inputs" \
    env CUDA_VISIBLE_DEVICES="" "$MTGASE_PY" "$SCRIPTS/build_sprint1_denovo.py" \
    --out-root "$SPRINT1_ROOT" --stage stage1_build --seeds 101 202 303 404 505 \
    --filter-stage0-tsv "$RESULTS_DIR/sprint1_v2_stage0_catchers.tsv"
elif [[ "$MODE" == "cpu-work-score" ]]; then
  # 5. Stage 1A CPU Physics Scoring (work CPU: pKAI, PROPKA3, pyKVFinder, PyWick, FastRelax+InterfaceAnalyzer, DH150mM, 3D-RISM; ZERO BUNS)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage1a_cpu_score" "Stage 1A CPU Scoring (pKAI/RISM/InterfaceAnalyzer)" \
    env CUDA_VISIBLE_DEVICES="" "$MTGASE_PY" "$SCRIPTS/score_sprint1_stage1.py" \
    --out-root "$SPRINT1_ROOT" --stage stage1a_score

  # 7. Stage 1B 5-Point Host-Integrity Scorer (work CPU)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage1b_score" "Stage 1B 5-Point Host-Integrity Scoring" \
    env CUDA_VISIBLE_DEVICES="" "$MTGASE_PY" "$SCRIPTS/score_sprint1_stage1.py" \
    --out-root "$SPRINT1_ROOT" --stage stage1b_score
elif [[ "$MODE" == "gpu-cloud-stage1" || "$MODE" == "gpu-work-stage1" ]]; then
  # 3. Stage 1A Cached Chai-1 (cloud/work GPU)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage1a_chai1" "Stage 1A Cached Chai-1" \
    env CUDA_VISIBLE_DEVICES="$GPU_DEVICE" "$CHAI1_PY" "$SCRIPTS/build_sprint1_denovo.py" \
    --out-root "$SPRINT1_ROOT" --stage stage1a_chai1 --device cuda:0 --num-samples 5

  # 4. Stage 1A AF3 (cloud/work GPU)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage1a_af3" "Stage 1A AF3 (holo/apo/selectivity)" \
    env CUDA_VISIBLE_DEVICES="$GPU_DEVICE" "$AF3_PY" "$SCRIPTS/build_sprint1_denovo.py" \
    --out-root "$SPRINT1_ROOT" --stage stage1a_af3 --gpu-device 0 --seeds 101 202 303 404 505 --num-samples 5

  # 6. Stage 1B Multi-Host AF3 (cloud/work GPU)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage1b_af3" "Stage 1B Multi-Host AF3 (sfGFP/MBP)" \
    env CUDA_VISIBLE_DEVICES="$GPU_DEVICE" "$AF3_PY" "$SCRIPTS/build_sprint1_denovo.py" \
    --out-root "$SPRINT1_ROOT" --stage stage1b_af3 --gpu-device 0 --seeds 101 202 303 404 505 --num-samples 5
else
  # 8. Stage 2 Micro-MD (cloud GPU: 2 ns covalent TI_ASP_4H + 2 ns apo_open)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage2_micro_md" "Stage 2 Micro-MD (2ns TI_ASP_4H + 2ns apo_open, Policy B)" \
    env CUDA_VISIBLE_DEVICES="$GPU_DEVICE" "$CUDA_PY" "$SCRIPTS/score_sprint1_stage1.py" \
    --out-root "$SPRINT1_ROOT" --stage stage2 --gpu-device 0 \
    --box-shape dodecahedron --hmr 3.0 --dt-ti 3.0 --dt-apo 4.0 --eq-preset fast233k --direct-step

  # 9. Stage 3 Finalist MD (cloud GPU: 20 ns x 3 unapproximated TI_ASP_4H dt=1.5fs + 50 ns pH 5.5/7.4 apo)
  run_step "$SPRINT1_ROOT/.done_sprint1_stage3_final_md" "Stage 3 Finalist MD (20nsx3 unapprox TI + 50ns pH5.5/7.4, Policy B)" \
    env CUDA_VISIBLE_DEVICES="$GPU_DEVICE" "$CUDA_PY" "$SCRIPTS/score_sprint1_stage1.py" \
    --out-root "$SPRINT1_ROOT" --stage stage3 --gpu-device 0 \
    --box-shape dodecahedron --hmr 3.0 --dt-ti 1.5 --dt-apo 4.0 --eq-preset standard --direct-step
fi

if [[ "$DRY_RUN" -eq 1 ]]; then
  echo "[DRY-RUN] Pipeline validation PASS (MODE=$MODE)."
else
  touch "$SPRINT1_ROOT/.done_sprint1_${MODE}"
  echo "[$(date -u +%FT%TZ)] === SPRINT 1 PIPELINE COMPLETE (MODE=$MODE) ==="
fi
