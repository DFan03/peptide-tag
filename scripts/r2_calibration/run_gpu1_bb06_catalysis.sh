#!/usr/bin/env bash
set -uo pipefail

export CUDA_VISIBLE_DEVICES=1

MD_PY="/data/miniforge3/envs/mtgase_md/bin/python"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
OUT="<DATA_ROOT>/peptide_tag/r2_md/bb06_md"
GATE_OUT="$OUT/gate_10ns"
SENTINEL="$OUT/.done_gpu1_bb06"

mkdir -p "$OUT" "$GATE_OUT"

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
  if "$MD_PY" "$SCRIPTS/run_cloud_md_r2.py" --gpu-index 1 "$@"; then
    touch "$done_file"
    echo "[$(date -u +%FT%TZ)] DONE ${label}"
    return 0
  else
    echo "[$(date -u +%FT%TZ)] FAILED ${label}" >&2
    return 1
  fi
}

check_mc_gate() {
  local json_path="$1"
  local label="$2"
  "$MD_PY" - "$json_path" "$label" <<'PYEOF'
import json, sys
p, label = sys.argv[1], sys.argv[2]
d = json.load(open(p))
p_dual = float(d.get("mean_p_dual_reach", 0.0))
d_nz_cg = float(d.get("d_nz_cg_mean_A", 999.0))
ok = (p_dual >= 0.05) and (d_nz_cg <= 4.5)
print(
    f"[GATE {label}] mean_p_dual_reach={p_dual:.4f} (>=0.05), "
    f"d_nz_cg_mean_A={d_nz_cg:.4f} (<=4.5) -> {'PASS' if ok else 'FAIL'}",
    flush=True,
)
sys.exit(0 if ok else 2)
PYEOF
}

run_gated_mc() {
  local sys_name="$1"
  local step_done="$2"
  local step_fail="$3"
  if [[ -f "$step_done" || -f "$step_fail" ]]; then
    echo "[$(date -u +%FT%TZ)] SKIP gated MC ${sys_name}"
    return 0
  fi
  run_job "${sys_name} MC_4H 10ns gate" "$OUT/.done_${sys_name}_10ns_gate" \
    --system "$sys_name" --outdir "$GATE_OUT" --duration-ns 10.0 || {
      touch "$step_fail"
      return 1
    }
  local gate_json="$GATE_OUT/${sys_name}/${sys_name}_summary.json"
  if check_mc_gate "$gate_json" "$sys_name"; then
    run_job "${sys_name} MC_4H full 50ns" "$step_done" \
      --system "$sys_name" --outdir "$OUT" --duration-ns 50.0
  else
    echo "[$(date -u +%FT%TZ)] [EARLY_GATE_FAIL] ${sys_name} failed 10ns gate; skipping 50ns MC and proceeding."
    touch "$step_fail"
  fi
}

# 1. bb06_rim_01_A74S__s02 MC_4H (10 ns early-gated -> 50 ns)
run_gated_mc "bb06_rim_mc_4h" "$OUT/.done_step1_bb06_rim_mc_4h" "$OUT/.fail_step1_bb06_rim_mc_4h"

# 2. bb06_rim_01_A74S__s02 TI_ASP_4H (20 ns, --eq-dt-fs 1.0 --dt-fs 1.5)
run_job "bb06_rim_ti_4h rep1 (20 ns)" "$OUT/.done_step2_bb06_rim_ti_4h" \
  --system bb06_rim_ti_4h --outdir "$OUT" --replicate 1 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5

# 3. bb06_rim_01_A74S__s02 apo 1x (310 K 50 ns + 350 K 20 ns)
run_job "bb06_rim_apo 310K (50 ns)" "$OUT/.done_step3a_bb06_rim_apo_310K" \
  --system bb06_rim_apo --outdir "$OUT" --temp-k 310.0 --duration-ns 50.0
run_job "bb06_rim_apo 350K (20 ns)" "$OUT/.done_step3b_bb06_rim_apo_350K" \
  --system bb06_rim_apo --outdir "$OUT" --temp-k 350.0 --duration-ns 20.0

# 4. bb06_panel_des_A74A__s06 MC_4H (10 ns early-gated -> 50 ns)
run_gated_mc "bb06_panel_mc_4h" "$OUT/.done_step4_bb06_panel_mc_4h" "$OUT/.fail_step4_bb06_panel_mc_4h"

# 5. bb06_panel_des_A74A__s06 TI_ASP_4H (20 ns, --eq-dt-fs 1.0 --dt-fs 1.5)
run_job "bb06_panel_ti_4h rep1 (20 ns)" "$OUT/.done_step5_bb06_panel_ti_4h" \
  --system bb06_panel_ti_4h --outdir "$OUT" --replicate 1 --duration-ns 20.0 --eq-dt-fs 1.0 --dt-fs 1.5

# 6. bb06_panel_des_A74A__s06 apo 1x (310 K 50 ns + 350 K 20 ns)
run_job "bb06_panel_apo 310K (50 ns)" "$OUT/.done_step6a_bb06_panel_apo_310K" \
  --system bb06_panel_apo --outdir "$OUT" --temp-k 310.0 --duration-ns 50.0
run_job "bb06_panel_apo 350K (20 ns)" "$OUT/.done_step6b_bb06_panel_apo_350K" \
  --system bb06_panel_apo --outdir "$OUT" --temp-k 350.0 --duration-ns 20.0

touch "$SENTINEL"
echo "[$(date -u +%FT%TZ)] GPU 1 bb06 catalysis & thermal MD queue COMPLETE."
