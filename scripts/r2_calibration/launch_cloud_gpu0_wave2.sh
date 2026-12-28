#!/usr/bin/env bash
set -uo pipefail

export CUDA_VISIBLE_DEVICES=0

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
OUT="<DATA_ROOT>/peptide_tag/r2_md/gpu0_wave2"

mkdir -p "$OUT"

run_job() {
  local label="$1"
  local done_file="$2"
  shift 2
  echo "[$(date -u +%FT%TZ)] START ${label}"
  if "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" --outdir "$OUT" --gpu-index 0 "$@"; then
    touch "$done_file"
    echo "[$(date -u +%FT%TZ)] DONE ${label}"
  else
    echo "[$(date -u +%FT%TZ)] FAILED ${label}" >&2
  fi
}

# Job 1 & 2: Fixed ti_spy003_4h (dt=1.0 fs eq + dt=1.5 fs production)
run_job "ti_spy003_4h rep 1 (20 ns)" "$OUT/.done_ti_spy003_4h_r1" \
  --system ti_spy003_4h --replicate 1 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5

run_job "ti_spy003_4h rep 2 (20 ns)" "$OUT/.done_ti_spy003_4h_r2" \
  --system ti_spy003_4h --replicate 2 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5

# Job 3: Spy003 AF3 holo MC (50 ns)
run_job "spy003_holo_mc_4h_af3 (50 ns)" "$OUT/.done_spy003_holo_mc_4h_af3" \
  --system spy003_holo_mc_4h_af3 --duration-ns 50.0

# Job 4: Track-5 Winner t5_r3_A0A0G3GTT5 (apo 310K 50 ns, apo 350K 20 ns, holo MC 50 ns)
run_job "t5_r3_A0A0G3GTT5 apo 310K (50 ns)" "$OUT/.done_t5_r3_A0A0G3GTT5_apo_310K" \
  --system t5_r3_A0A0G3GTT5_apo --temp-k 310.0 --duration-ns 50.0

run_job "t5_r3_A0A0G3GTT5 apo 350K (20 ns)" "$OUT/.done_t5_r3_A0A0G3GTT5_apo_350K" \
  --system t5_r3_A0A0G3GTT5_apo --temp-k 350.0 --duration-ns 20.0

run_job "t5_r3_A0A0G3GTT5 holo MC (50 ns)" "$OUT/.done_t5_r3_A0A0G3GTT5_holo_mc" \
  --system t5_r3_A0A0G3GTT5_holo_mc --duration-ns 50.0

# Job 5: Track-5 Winner t5_r8_A0A016QLI0_478 (apo 310K 50 ns, apo 350K 20 ns, holo MC 50 ns)
run_job "t5_r8_A0A016QLI0_478 apo 310K (50 ns)" "$OUT/.done_t5_r8_A0A016QLI0_478_apo_310K" \
  --system t5_r8_A0A016QLI0_478_apo --temp-k 310.0 --duration-ns 50.0

run_job "t5_r8_A0A016QLI0_478 apo 350K (20 ns)" "$OUT/.done_t5_r8_A0A016QLI0_478_apo_350K" \
  --system t5_r8_A0A016QLI0_478_apo --temp-k 350.0 --duration-ns 20.0

run_job "t5_r8_A0A016QLI0_478 holo MC (50 ns)" "$OUT/.done_t5_r8_A0A016QLI0_478_holo_mc" \
  --system t5_r8_A0A016QLI0_478_holo_mc --duration-ns 50.0

touch <DATA_ROOT>/peptide_tag/r2_md/.done_gpu0_wave2
touch "$OUT/.done_gpu0_wave2"
echo "[$(date -u +%FT%TZ)] GPU 0 Wave-2 queue COMPLETE."
