#!/usr/bin/env bash
set -uo pipefail

export CUDA_VISIBLE_DEVICES=1

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
OUT="<DATA_ROOT>/peptide_tag/r2_md/wave5_cat_md"
SENTINEL="$OUT/.done_gpu1_wave5_cat"

mkdir -p "$OUT"

if [[ -f "$SENTINEL" ]]; then
  echo "[$(date -u +%FT%TZ)] SKIP: $SENTINEL already exists."
  exit 0
fi

run_job() {
  local label="$1"
  local done_file="$2"
  shift 2
  if [[ -f "$done_file" ]]; then
    echo "[$(date -u +%FT%TZ)] SKIP ${label} (${done_file} exists)"
    return 0
  fi
  echo "[$(date -u +%FT%TZ)] START ${label}"
  if ! "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" --outdir "$OUT" --gpu-index 1 "$@"; then
    echo "[$(date -u +%FT%TZ)] FAILED ${label} (continuing queue)" >&2
    return 1
  fi
  touch "$done_file"
  echo "[$(date -u +%FT%TZ)] DONE ${label}"
  return 0
}

FAILURES=0

# 1. t1_bb04_s1_T_std_1 (MC_4H 20 ns + TI_ASP_4H 20 ns)
run_job "w5_s1_std1_mc_4h 300K (20 ns)" "$OUT/.done_step1a_w5_s1_std1_mc_4h" \
  --system w5_s1_std1_mc_4h --temp-k 300.0 --duration-ns 20.0 || FAILURES=$((FAILURES + 1))
run_job "w5_s1_std1_ti_4h rep1 (20 ns)" "$OUT/.done_step1b_w5_s1_std1_ti_4h" \
  --system w5_s1_std1_ti_4h --replicate 1 --temp-k 300.0 --duration-ns 20.0 --eq-dt-fs 0.5 --dt-fs 1.0 || FAILURES=$((FAILURES + 1))

# 2. t1_bb04_s3_T_inv_1 (MC_4H 20 ns + TI_ASP_4H 20 ns)
run_job "w5_s3_inv1_mc_4h 300K (20 ns)" "$OUT/.done_step2a_w5_s3_inv1_mc_4h" \
  --system w5_s3_inv1_mc_4h --temp-k 300.0 --duration-ns 20.0 || FAILURES=$((FAILURES + 1))
run_job "w5_s3_inv1_ti_4h rep1 (20 ns)" "$OUT/.done_step2b_w5_s3_inv1_ti_4h" \
  --system w5_s3_inv1_ti_4h --replicate 1 --temp-k 300.0 --duration-ns 20.0 --eq-dt-fs 0.5 --dt-fs 1.0 || FAILURES=$((FAILURES + 1))

# 3. t1_bb04_s3_T_inv_2 (MC_4H 20 ns + TI_ASP_4H 20 ns)
run_job "w5_s3_inv2_mc_4h 300K (20 ns)" "$OUT/.done_step3a_w5_s3_inv2_mc_4h" \
  --system w5_s3_inv2_mc_4h --temp-k 300.0 --duration-ns 20.0 || FAILURES=$((FAILURES + 1))
run_job "w5_s3_inv2_ti_4h rep1 (20 ns)" "$OUT/.done_step3b_w5_s3_inv2_ti_4h" \
  --system w5_s3_inv2_ti_4h --replicate 1 --temp-k 300.0 --duration-ns 20.0 --eq-dt-fs 0.5 --dt-fs 1.0 || FAILURES=$((FAILURES + 1))

touch "$SENTINEL"
echo "[$(date -u +%FT%TZ)] GPU 1 Wave-5 catalytic MC_4H + TI_ASP_4H MD queue COMPLETE (failures=${FAILURES})."
