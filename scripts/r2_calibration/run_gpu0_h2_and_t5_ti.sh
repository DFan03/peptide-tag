#!/usr/bin/env bash
set -uo pipefail

export CUDA_VISIBLE_DEVICES=0

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
OUT="<DATA_ROOT>/peptide_tag/r2_md/gpu0_h2_t5"
SENTINEL="$OUT/.done_gpu0_h2_t5"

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

# 1. H2_Ip_EG_v2 (RVSYQVSEGTYRVQVQ) free-Tag 50 ns explicit-water MD at 310 K
run_job "free_tag_h2_ip_eg_v2 310K (50 ns)" "$OUT/.done_step1_free_tag_h2_ip_eg_v2" \
  --system free_tag_h2_ip_eg_v2 --temp-k 310.0 --duration-ns 50.0 || exit 1

# 2. t5_r8_A0A016QLI0_478 20 ns TI_ASN MD (triad: B:5 LYS, A:88 ASN, A:29 ASP/ASH)
run_job "t5_r8_A0A016QLI0_478_ti rep1 (20 ns)" "$OUT/.done_step2_t5_r8_ti" \
  --system t5_r8_A0A016QLI0_478_ti --replicate 1 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5 || exit 1

# 3. t5_r3_A0A0G3GTT5 20 ns TI_ASN MD (triad: A:5 LYS, B:9 ASN, A:60 GLU/GLH)
run_job "t5_r3_A0A0G3GTT5_ti rep1 (20 ns)" "$OUT/.done_step3_t5_r3_ti" \
  --system t5_r3_A0A0G3GTT5_ti --replicate 1 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5 || exit 1

touch "$SENTINEL"
echo "[$(date -u +%FT%TZ)] GPU 0 H2+T5-TI queue COMPLETE."
