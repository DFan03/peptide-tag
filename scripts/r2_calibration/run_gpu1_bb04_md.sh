#!/usr/bin/env bash
set -uo pipefail

export CUDA_VISIBLE_DEVICES=1

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
OUT="<DATA_ROOT>/peptide_tag/r2_md/bb04_md"
SENTINEL="$OUT/.done_gpu1_bb04"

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
  if "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" --outdir "$OUT" --gpu-index 1 "$@"; then
    touch "$done_file"
    echo "[$(date -u +%FT%TZ)] DONE ${label}"
    return 0
  else
    echo "[$(date -u +%FT%TZ)] FAILED ${label}" >&2
    return 1
  fi
}

# 1. arm1a_bb04_pretriad_clip__s01 apo 1x: 310 K (50 ns) + 350 K (20 ns)
run_job "bb04_pretriad_apo 310K (50 ns)" "$OUT/.done_step1a_bb04_pretriad_apo_310K" \
  --system bb04_pretriad_apo --temp-k 310.0 --duration-ns 50.0 || exit 1
run_job "bb04_pretriad_apo 350K (20 ns)" "$OUT/.done_step1b_bb04_pretriad_apo_350K" \
  --system bb04_pretriad_apo --temp-k 350.0 --duration-ns 20.0 || exit 1

# 2. arm1a_bb04_pretriad_clip__s01 untethered 2-chain holo: 300 K (50 ns, std protonation)
run_job "bb04_pretriad_holo 300K (50 ns)" "$OUT/.done_step2_bb04_pretriad_holo_300K" \
  --system bb04_pretriad_holo --temp-k 300.0 --duration-ns 50.0 || exit 1

# 3. arm1a_bb04_t2__s02 apo 1x: 310 K (50 ns) + 350 K (20 ns)
run_job "bb04_t2_s02_apo 310K (50 ns)" "$OUT/.done_step3a_bb04_t2_s02_apo_310K" \
  --system bb04_t2_s02_apo --temp-k 310.0 --duration-ns 50.0 || exit 1
run_job "bb04_t2_s02_apo 350K (20 ns)" "$OUT/.done_step3b_bb04_t2_s02_apo_350K" \
  --system bb04_t2_s02_apo --temp-k 350.0 --duration-ns 20.0 || exit 1

# 4. arm1a_bb04_t2__s02 MC_4H (20 ns holo catalysis MD)
run_job "bb04_t2_s02_mc_4h 300K (20 ns)" "$OUT/.done_step4_bb04_t2_s02_mc_4h" \
  --system bb04_t2_s02_mc_4h --temp-k 300.0 --duration-ns 20.0 || exit 1

touch "$SENTINEL"
echo "[$(date -u +%FT%TZ)] GPU 1 bb04 explicit-water MD queue COMPLETE."
