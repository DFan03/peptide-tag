#!/usr/bin/env bash
set -euo pipefail

# Sprint 2 Deterministic `.done_*` Pipeline (PF01345 0 cis-Pro + t5_r8_0cys Maturation, Lane-Split):
#   --mode cpu-work-prep    (work CPU ONLY): Stage 0 build/triage + Stage 1 Chai-1/AF3/termini JSON assembly
#   --mode gpu-cloud-stage1 (cloud 4090s ONLY): Chai-1, AF3 Stage 1A (dual-track + apo1x/2x) + Stage 1B (termini)
#   --mode cpu-work-score   (work CPU ONLY): Stage 1A/1B CPU scoring (0 Rosetta BUNS, is_hairpin=False)
#   --mode gpu-cloud-md     (cloud 4090s ONLY): Stage 2 2ns MD, Stage 3 20nsx3 unapprox TI MD

DRY_RUN=0
MODE=""
GPU_DEVICE="${GPU_DEVICE:-}"
ALLOW_WORK_GPU=0
REPO="<DATA_ROOT>/peptide_tag"
OUT_ROOT="$REPO/runs/sprint2_pf01345_t5r8"
SPRINT2_PANEL="${SPRINT2_PANEL:-$OUT_ROOT/sprint2_panel.json}"
SPRINT2_STAGE1_MANIFEST="${SPRINT2_STAGE1_MANIFEST:-$OUT_ROOT/sprint2_stage1_manifest.json}"
SPRINT2_MD_SYSTEMS="${SPRINT2_MD_SYSTEMS:-t5_r8_N88D_rimA_0cys__t5_E10K}"
WAIT_SENTINEL=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run)
      DRY_RUN=1
      shift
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
    --work-root|--out-root)
      OUT_ROOT="$2"
      SPRINT2_PANEL="$OUT_ROOT/sprint2_panel.json"
      SPRINT2_STAGE1_MANIFEST="$OUT_ROOT/sprint2_stage1_manifest.json"
      shift 2
      ;;
    --wait-sentinel)
      WAIT_SENTINEL="${2:-}"
      shift 2
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 2
      ;;
  esac
done

SCRIPTS="$REPO/scripts/r1_final_sprints"
XVAL_SCRIPTS="$REPO/scripts/xval_optionA"
XVAL_SOTA="$REPO/scripts/xval_sota"
R2_CAL="$REPO/scripts/r2_calibration"
JAX_CACHE_DIR="$REPO/af3_jax_cache"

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

if [[ "$IS_WORK" -eq 1 ]]; then
  export CHAI_DOWNLOADS_DIR="${CHAI_DOWNLOADS_DIR:-<DATA_ROOT>/pd/weights/chai1}"
  PREP_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
  MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
  CHAI_PY="<DATA_ROOT>/miniforge3/envs/chai1/bin/python"
  AF3_BIN_DIR="/opt/soft/anaconda3/envs/af3/bin"
  AF3_PY="$AF3_BIN_DIR/python"
  AF3_SCRIPT="/opt/soft/alphafold3/run_alphafold.py"
  MD_CUDA_PY="<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python"
else
  export CHAI_DOWNLOADS_DIR="${CHAI_DOWNLOADS_DIR:-/data/weights/chai1}"
  PREP_PY="/data/miniforge3/envs/mtgase_md/bin/python"
  MPNN_PY="/data/miniforge3/envs/mpnn/bin/python"
  CHAI_PY="/data/miniforge3/envs/chai1/bin/python"
  AF3_BIN_DIR="/data/miniforge3/envs/af3/bin"
  AF3_PY="$AF3_BIN_DIR/python"
  AF3_SCRIPT="/data/tools/alphafold3/run_alphafold.py"
  MD_CUDA_PY="/data/miniforge3/envs/mtgase_md/bin/python"
fi

AF3_MODEL_DIR=""
for _af3_cand in /opt/soft/alphafold3/models /data/tools/alphafold3/models /data/weights/af3; do
  if [[ -f "$_af3_cand/af3.bin" ]]; then
    AF3_MODEL_DIR="$_af3_cand"
    break
  fi
done
if [[ -z "$AF3_MODEL_DIR" ]]; then
  echo "[AF3_MODEL_DIR_ERROR] af3.bin not found in /opt/soft/alphafold3/models, /data/tools/alphafold3/models, or /data/weights/af3" >&2
  exit 2
fi

GPU_DEVICE="${GPU_DEVICE:-0}"
export TMPDIR="<DATA_ROOT>/tmp"
export HF_HOME="<DATA_ROOT>/hf_cache"
export HF_HUB_CACHE="<DATA_ROOT>/hf_cache/hub"
export HF_HUB_OFFLINE=1
export TRANSFORMERS_OFFLINE=1
export XLA_PYTHON_CLIENT_PREALLOCATE=false
export XLA_PYTHON_CLIENT_MEM_FRACTION="${XLA_PYTHON_CLIENT_MEM_FRACTION:-0.65}"

run_cmd() {
  local sentinel="$1"
  shift
  if [[ -f "$OUT_ROOT/$sentinel" ]]; then
    echo "[SKIP] $sentinel already exists"
    return 0
  fi
  echo "[CMD] ($sentinel) $*"
  if [[ "$DRY_RUN" -eq 1 ]]; then
    return 0
  fi
  "$@"
  touch "$OUT_ROOT/$sentinel"
}

echo "[$(date -u +%FT%TZ)] === Sprint 2 Pipeline (DRY_RUN=$DRY_RUN, MODE=$MODE, OUT=$OUT_ROOT, CHAI_WEIGHTS=$CHAI_DOWNLOADS_DIR) ==="
if [[ "$DRY_RUN" -eq 0 ]]; then
  if [[ -n "$WAIT_SENTINEL" ]]; then
    echo "[$(date -u +%FT%TZ)] Waiting at 0 GPU for sentinel: $WAIT_SENTINEL"
    while [[ ! -f "$WAIT_SENTINEL" ]]; do
      sleep 30
    done
  fi
  mkdir -p "$OUT_ROOT" "$OUT_ROOT/stage1_chai1" "$OUT_ROOT/af3/assembled_jsons" "$OUT_ROOT/af3/af3_preds" \
           "$OUT_ROOT/af3_termini/assembled_jsons" "$OUT_ROOT/af3_termini/af3_preds" \
           "$OUT_ROOT/stage1_cpu" "$OUT_ROOT/md_2ns" "$OUT_ROOT/md_20ns" "$TMPDIR"
fi

if [[ "$MODE" == "cpu-work-prep" ]]; then
  export CUDA_VISIBLE_DEVICES=""
  # Stage 0 + Stage 1 Chai-1/AF3/Dual-Track/Termini JSON Assembly (work CPU)
  run_cmd ".done_stage0_t5r8_v2" \
    env CUDA_VISIBLE_DEVICES="" "$PREP_PY" -u "$SCRIPTS/build_sprint2_t5r8.py" \
      --workers 8 \
      --out-tsv "$REPO/results/r1_final_sprints/sprint2_v2_shortlist.tsv" \
      --panel-json "$SPRINT2_PANEL" \
      --manifest-json "$SPRINT2_STAGE1_MANIFEST" \
      --stage1-build-root "$OUT_ROOT"

elif [[ "$MODE" == "cpu-work-score" ]]; then
  export CUDA_VISIBLE_DEVICES=""
  # Stage 1A + 1B CPU Scorers (work CPU ONLY: pKAI+PROPKA3 + pyKVFinder+PyWick+PackStat + 3D-RISM; ZERO Rosetta BUNS, is_hairpin=False)
  run_cmd ".done_stage1a_cpu_score" \
    env CUDA_VISIBLE_DEVICES="" "$PREP_PY" -u "$SCRIPTS/build_sprint2_t5r8.py" \
      --score-stage stage1a_score --out-root "$OUT_ROOT" --workers 16

  run_cmd ".done_stage1b_score" \
    env CUDA_VISIBLE_DEVICES="" "$PREP_PY" -u "$SCRIPTS/build_sprint2_t5r8.py" \
      --score-stage stage1b_score --out-root "$OUT_ROOT" --workers 16

elif [[ "$MODE" == "gpu-cloud-stage1" || "$MODE" == "gpu-work-stage1" ]]; then
  export CUDA_VISIBLE_DEVICES="$GPU_DEVICE"
  # Stage 1A: Cached Chai-1 + Dual-Track AF3 (cloud GPU)
  run_cmd ".done_stage1a_chai1" \
    "$CHAI_PY" -u "$SCRIPTS/build_sprint1_denovo.py" \
      --out-root "$OUT_ROOT" --stage stage1a_chai1 \
      --device "cuda:0" --num-samples 5

  run_cmd ".done_stage1a_af3_holo_apo" \
    env PATH="$AF3_BIN_DIR:$PATH" "$AF3_PY" "$AF3_SCRIPT" \
      --input_dir="$OUT_ROOT/af3/assembled_jsons" \
      --output_dir="$OUT_ROOT/af3/af3_preds" \
      --model_dir="$AF3_MODEL_DIR" \
      --jax_compilation_cache_dir="$JAX_CACHE_DIR" \
      --norun_data_pipeline --run_inference \
      --num_diffusion_samples=5 --force_output_dir=true \
      --gpu_device=0 --buckets=128,256,384,512

  # Stage 1B: AF3 Multi-Host Termini Matrix (cloud GPU)
  run_cmd ".done_stage1b_af3_termini" \
    env PATH="$AF3_BIN_DIR:$PATH" "$AF3_PY" "$AF3_SCRIPT" \
      --input_dir="$OUT_ROOT/af3_termini/assembled_jsons" \
      --output_dir="$OUT_ROOT/af3_termini/af3_preds" \
      --model_dir="$AF3_MODEL_DIR" \
      --jax_compilation_cache_dir="$JAX_CACHE_DIR" \
      --norun_data_pipeline --run_inference \
      --num_diffusion_samples=5 --force_output_dir=true \
      --gpu_device=0 --buckets=128,256,384,512

else
  export CUDA_VISIBLE_DEVICES="$GPU_DEVICE"
  # Stage 2: 2 ns Covalent TI_ASN_5H / TI_ASP_4H Micro-MD (cloud GPU)
  for sys_name in $SPRINT2_MD_SYSTEMS; do
    run_cmd ".done_stage2_ti_2ns_${sys_name}" \
      env PYTHONPATH="$REPO/scripts/option1/_pydeps${PYTHONPATH:+:$PYTHONPATH}" \
      "$MD_CUDA_PY" -u "$R2_CAL/run_cloud_md_r2.py" \
        --system "$sys_name" \
        --outdir "$OUT_ROOT/md_2ns" \
        --params-dir "$R2_CAL" \
        --gpu-index 0 --duration-ns 2.0 --replicate 1 \
        --box-shape dodecahedron --hmr 3.0 --dt-ti 3.0 --dt-apo 4.0 --eq-preset fast233k --direct-step
  done

  # Stage 3: Finalist 20 ns x 3 Unapproximated Covalent TI MD (dt=1.5fs, eq_dt_fs=1.0, eq_preset=standard)
  for sys_name in $SPRINT2_MD_SYSTEMS; do
    for rep in 1 2 3; do
      run_cmd ".done_stage3_finalist_20ns_${sys_name}_rep${rep}" \
        env PYTHONPATH="$REPO/scripts/option1/_pydeps${PYTHONPATH:+:$PYTHONPATH}" \
        "$MD_CUDA_PY" -u "$R2_CAL/run_cloud_md_r2.py" \
          --system "$sys_name" \
          --outdir "$OUT_ROOT/md_20ns" \
          --params-dir "$R2_CAL" \
          --gpu-index 0 --duration-ns 20.0 --replicate "$rep" \
          --box-shape dodecahedron --dt-ti 1.5 --eq-dt-fs 1.0 --eq-preset standard --direct-step
    done
  done
fi

echo "[$(date -u +%FT%TZ)] === Sprint 2 Pipeline COMPLETE (DRY_RUN=$DRY_RUN, MODE=$MODE) ==="
