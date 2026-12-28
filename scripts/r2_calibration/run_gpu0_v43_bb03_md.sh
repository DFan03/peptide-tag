#!/usr/bin/env bash
set -uo pipefail

export CUDA_VISIBLE_DEVICES=0

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
OUT="<DATA_ROOT>/peptide_tag/r2_md/v43_bb03_md"
SENTINEL="$OUT/.done_gpu0_v43_bb03"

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

# 1. v43_bb03 apo 1x: 310 K (50 ns) + 350 K (20 ns)
run_job "v43_bb03_apo 310K (50 ns)" "$OUT/.done_step1a_v43_bb03_apo_310K" \
  --system v43_bb03_apo --temp-k 310.0 --duration-ns 50.0 || exit 1
run_job "v43_bb03_apo 350K (20 ns)" "$OUT/.done_step1b_v43_bb03_apo_350K" \
  --system v43_bb03_apo --temp-k 350.0 --duration-ns 20.0 || exit 1

# 2. v43_bb03 untethered 2-chain holo: 300 K (50 ns)
run_job "v43_bb03_holo 300K (50 ns)" "$OUT/.done_step2_v43_bb03_holo_300K" \
  --system v43_bb03_holo --temp-k 300.0 --duration-ns 50.0 || exit 1

# 3. t5_r8_A0A016QLI0_478_ti rep 2 (20 ns)
run_job "t5_r8_A0A016QLI0_478_ti rep2 (20 ns)" "$OUT/.done_step3_t5_r8_ti_rep2" \
  --system t5_r8_A0A016QLI0_478_ti --replicate 2 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5 || exit 1

touch "$SENTINEL"
echo "[$(date -u +%FT%TZ)] GPU 0 v43_bb03 + t5_r8_ti rep2 explicit-water MD queue COMPLETE."
