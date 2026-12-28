#!/usr/bin/env bash
set -uo pipefail

export CUDA_VISIBLE_DEVICES=0

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
OUT="<DATA_ROOT>/peptide_tag/r2_md/wave5b_cat_md"
SENTINEL="$OUT/.done_gpu0_wave5b_cat"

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
  if "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" --outdir "$OUT" --gpu-index 0 "$@"; then
    touch "$done_file"
    echo "[$(date -u +%FT%TZ)] DONE ${label}"
    return 0
  else
    echo "[$(date -u +%FT%TZ)] FAILED ${label}" >&2
    return 1
  fi
}

# 1. bb08_s2_T_std_2 (sample-3) MC_4H 20 ns + TI_ASP_4H 20 ns
run_job "w5b_bb08_s2_mc_4h 300K (20 ns)" "$OUT/.done_step1a_w5b_bb08_s2_mc_4h" \
  --system w5b_bb08_s2_mc_4h --temp-k 300.0 --duration-ns 20.0 || exit 1
run_job "w5b_bb08_s2_ti_4h rep1 (20 ns)" "$OUT/.done_step1b_w5b_bb08_s2_ti_4h" \
  --system w5b_bb08_s2_ti_4h --replicate 1 --temp-k 300.0 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5 || exit 1

# 2. bb08_s1_T_std_2 (sample-2) MC_4H 20 ns + TI_ASP_4H 20 ns
run_job "w5b_bb08_s1_mc_4h 300K (20 ns)" "$OUT/.done_step2a_w5b_bb08_s1_mc_4h" \
  --system w5b_bb08_s1_mc_4h --temp-k 300.0 --duration-ns 20.0 || exit 1
run_job "w5b_bb08_s1_ti_4h rep1 (20 ns)" "$OUT/.done_step2b_w5b_bb08_s1_ti_4h" \
  --system w5b_bb08_s1_ti_4h --replicate 1 --temp-k 300.0 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5 || exit 1

# 3. tB_B2_s3_T_inv_2_v04 (sample-1) MC_4H 20 ns + TI_ASP_4H 20 ns
run_job "w5b_bb04_v04_mc_4h 300K (20 ns)" "$OUT/.done_step3a_w5b_bb04_v04_mc_4h" \
  --system w5b_bb04_v04_mc_4h --temp-k 300.0 --duration-ns 20.0 || exit 1
run_job "w5b_bb04_v04_ti_4h rep1 (20 ns)" "$OUT/.done_step3b_w5b_bb04_v04_ti_4h" \
  --system w5b_bb04_v04_ti_4h --replicate 1 --temp-k 300.0 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5 || exit 1

# 4. tB_B2_s3_T_inv_2_v03 (sample-1) MC_4H 20 ns + TI_ASP_4H 20 ns
run_job "w5b_bb04_v03_mc_4h 300K (20 ns)" "$OUT/.done_step4a_w5b_bb04_v03_mc_4h" \
  --system w5b_bb04_v03_mc_4h --temp-k 300.0 --duration-ns 20.0 || exit 1
run_job "w5b_bb04_v03_ti_4h rep1 (20 ns)" "$OUT/.done_step4b_w5b_bb04_v03_ti_4h" \
  --system w5b_bb04_v03_ti_4h --replicate 1 --temp-k 300.0 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5 || exit 1

# 5. bb08_s2 & bb08_s1 Apo 1x (310 K 50 ns + 350 K 20 ns)
run_job "w5b_bb08_s2_apo 310K (50 ns)" "$OUT/.done_step5a_w5b_bb08_s2_apo_310K" \
  --system w5b_bb08_s2_apo --temp-k 310.0 --duration-ns 50.0 || exit 1
run_job "w5b_bb08_s2_apo 350K (20 ns)" "$OUT/.done_step5b_w5b_bb08_s2_apo_350K" \
  --system w5b_bb08_s2_apo --temp-k 350.0 --duration-ns 20.0 || exit 1
run_job "w5b_bb08_s1_apo 310K (50 ns)" "$OUT/.done_step6a_w5b_bb08_s1_apo_310K" \
  --system w5b_bb08_s1_apo --temp-k 310.0 --duration-ns 50.0 || exit 1
run_job "w5b_bb08_s1_apo 350K (20 ns)" "$OUT/.done_step6b_w5b_bb08_s1_apo_350K" \
  --system w5b_bb08_s1_apo --temp-k 350.0 --duration-ns 20.0 || exit 1

touch "$SENTINEL"
echo "[$(date -u +%FT%TZ)] GPU 0 Wave-5B catalytic MC_4H + TI_ASP_4H + bb08 apo MD queue COMPLETE."
