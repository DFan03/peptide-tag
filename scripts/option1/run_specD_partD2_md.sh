#!/usr/bin/env bash
set -euo pipefail

# Spec D Part D2 Explicit-Solvent MD Runner (work:0 A100 80GB, mtgase_cuda OpenMM 8.4):
#   0. Embedded 60s D.3 (1-way vs 2-way 100ps apo benchmark) + D.4 (20ps TI_ASP_4H CUDA pre-flight)
#   1. D2-A: az21 pH 7.4 (50ns) + az21 pH 5.5 (E53=GLH, E82=GLH, 50ns) [25ns checkpoint JSONs]
#   2. D2-B: az21_ti_4h + az18_ti_4h (TI_ASP_4H, 20ns each, dt=1.5fs, 300K)
#   3. D2-C (overflow): az31 pH 7.4 + pH 5.5 (50ns each), then az31_ti_4h (20ns) + az21_apo_zip_pH74 (30ns)

export CUDA_VISIBLE_DEVICES="${CUDA_VISIBLE_DEVICES:-0}"
export TMPDIR=<DATA_ROOT>/tmp
export PYTHONPATH="<DATA_ROOT>/peptide_tag/scripts/option1/_pydeps:${PYTHONPATH:-}"
export OMP_NUM_THREADS=2
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/option1"
R2_SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
CUDA_PY="<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python"
D2_ROOT="${SPECD_D2_ROOT:-<DATA_ROOT>/peptide_tag/option1/specD_partD2}"

AZ21_OPEN_CIF="<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x/seed-101_sample-1/az21_az18_qbal14__apo1x_seed-101_sample-1_model.cif"
AZ21_ZIP_CIF="<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x/seed-101_sample-0/az21_az18_qbal14__apo1x_seed-101_sample-0_model.cif"
AZ21_HOLO_CIF="<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo/seed-101_sample-1/az21_az18_qbal14__holo_seed-101_sample-1_model.cif"

AZ31_OPEN_CIF="<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az31_az18_qbal6__apo1x/seed-101_sample-1/az31_az18_qbal6__apo1x_seed-101_sample-1_model.cif"
AZ31_HOLO_CIF="<DATA_ROOT>/peptide_tag/option1/partA_v3/tier1_af3/preds/az31_az18_qbal6__holo/seed-101_sample-4/az31_az18_qbal6__holo_seed-101_sample-4_model.cif"

mkdir -p "$D2_ROOT" "$TMPDIR"

BENCH_JSON="$D2_ROOT/gpu_preflight_bench.json"
if [[ ! -f "$BENCH_JSON" ]]; then
  echo "[$(date -u +%FT%TZ)] === Embedded GPU D.3 (1-way vs 2-way 100ps) + D.4 (20ps TI) Pre-Flight ==="
  BENCH_DIR="$D2_ROOT/_gpu_bench_tmp"
  rm -rf "$BENCH_DIR"
  mkdir -p "$BENCH_DIR"

  # 1-way 100 ps (50,000 steps @ dt=2.0 fs)
  "$CUDA_PY" "$SCRIPTS/run_apo_bidir_md.py" \
    --sys-key bb08_s1_az21 --holo-cif "$AZ21_HOLO_CIF" \
    --run-tag bench_1way_pH55 --input-struct "$AZ21_OPEN_CIF" \
    --outdir "$BENCH_DIR/1way" --temp-k 310.0 --duration-ns 0.1 --dt-fs 2.0 \
    --platform CUDA --gpu-index 0 --dry-test --dry-steps 50000 \
    --ph 5.5 --protonate-res E53:GLH,E82:GLH > "$BENCH_DIR/1way.stdout.json"

  # 2-way concurrent 100 ps (pH 7.4 + pH 5.5 simultaneously on work:0)
  "$CUDA_PY" "$SCRIPTS/run_apo_bidir_md.py" \
    --sys-key bb08_s1_az21 --holo-cif "$AZ21_HOLO_CIF" \
    --run-tag bench_2way_pH74 --input-struct "$AZ21_OPEN_CIF" \
    --outdir "$BENCH_DIR/2way" --temp-k 310.0 --duration-ns 0.1 --dt-fs 2.0 \
    --platform CUDA --gpu-index 0 --dry-test --dry-steps 50000 \
    --ph 7.4 > "$BENCH_DIR/2way_pH74.stdout.json" &
  PID_B1=$!

  "$CUDA_PY" "$SCRIPTS/run_apo_bidir_md.py" \
    --sys-key bb08_s1_az21 --holo-cif "$AZ21_HOLO_CIF" \
    --run-tag bench_2way_pH55 --input-struct "$AZ21_OPEN_CIF" \
    --outdir "$BENCH_DIR/2way" --temp-k 310.0 --duration-ns 0.1 --dt-fs 2.0 \
    --platform CUDA --gpu-index 0 --dry-test --dry-steps 50000 \
    --ph 5.5 --protonate-res E53:GLH,E82:GLH > "$BENCH_DIR/2way_pH55.stdout.json" &
  PID_B2=$!
  wait "$PID_B1" "$PID_B2"

  # D.4 GPU 20 ps TI_ASP_4H pre-flight check (13,334 steps @ dt=1.5 fs)
  for SYS in az21_ti_4h az18_ti_4h; do
    "$CUDA_PY" "$R2_SCRIPTS/run_cloud_md_r2.py" \
      --system "$SYS" --outdir "$BENCH_DIR/ti_20ps" \
      --gpu-index 0 --temp-k 300.0 --eq-dt-fs 1.0 --dt-fs 1.5 \
      --dry-test --dry-steps 13334 --platform CUDA > "$BENCH_DIR/${SYS}_20ps.log" 2>&1
  done

  "$CUDA_PY" - "$BENCH_DIR" "$BENCH_JSON" <<'PY'
import json, math, sys
from pathlib import Path

bdir = Path(sys.argv[1])
out_json = Path(sys.argv[2])

s1 = json.loads((bdir / "1way" / "bench_1way_pH55" / "bench_1way_pH55_summary.json").read_text())
s2_74 = json.loads((bdir / "2way" / "bench_2way_pH74" / "bench_2way_pH74_summary.json").read_text())
s2_55 = json.loads((bdir / "2way" / "bench_2way_pH55" / "bench_2way_pH55_summary.json").read_text())

def _check_apo(s, label):
    assert 295.0 <= s["mean_temp_K"] <= 325.0, f"{label} T={s['mean_temp_K']}"
    assert 1.01 <= s["mean_density_g_cm3"] <= 1.07, f"{label} rho={s['mean_density_g_cm3']}"
    assert s["mean_core_rmsd_A"] <= 1.8, f"{label} rmsd={s['mean_core_rmsd_A']}"

_check_apo(s1, "1way_pH55")
_check_apo(s2_74, "2way_pH74")
_check_apo(s2_55, "2way_pH55")

r1 = float(s1["ns_per_day"])
r2_sum = float(s2_74["ns_per_day"]) + float(s2_55["ns_per_day"])
speedup = r2_sum / r1 if r1 > 0 else 0.0
concurrency = 2 if speedup >= 1.35 else 1
d2a_ns = 50.0 if concurrency == 2 else 30.0

ti_checks = {}
for sys_name in ("az21_ti_4h", "az18_ti_4h"):
    ts = json.loads((bdir / "ti_20ps" / f"{sys_name}_dry" / f"{sys_name}_dry_summary.json").read_text())
    assert ts.get("dry_test_status") == "PASS_CORE_INVARIANTS", f"{sys_name} failed: {ts}"
    assert 1.40 <= ts["d_nz_cg_mean_A"] <= 1.68, f"{sys_name} NZ-CG={ts['d_nz_cg_mean_A']}"
    assert ts["max_core_rmsd_A"] <= 1.5, f"{sys_name} rmsd={ts['max_core_rmsd_A']}"
    ti_checks[sys_name] = {
        "ns_per_day_est": ts["ns_per_day_est"],
        "d_nz_cg_mean_A": ts["d_nz_cg_mean_A"],
        "d_cg_od1_mean_A": ts["d_cg_od1_mean_A"],
        "omega_mean_deg": ts["omega_mean_deg"],
        "max_core_rmsd_A": ts["max_core_rmsd_A"],
        "mean_n_hb_od1_prot": ts["mean_n_hb_od1_prot"],
        "mean_temp_K": ts["mean_temp_K"],
        "mean_density_g_cm3": ts["mean_density_g_cm3"],
        "dry_test_status": ts["dry_test_status"],
    }

rep = {
    "D3_1way_pH55_ns_per_day": round(r1, 2),
    "D3_2way_pH74_ns_per_day": round(float(s2_74["ns_per_day"]), 2),
    "D3_2way_pH55_ns_per_day": round(float(s2_55["ns_per_day"]), 2),
    "D3_2way_sum_ns_per_day": round(r2_sum, 2),
    "speedup": round(speedup, 3),
    "CONCURRENCY": concurrency,
    "D2A_duration_ns": d2a_ns,
    "D3_1way_metrics": {k: s1[k] for k in ("mean_temp_K", "mean_density_g_cm3", "mean_core_rmsd_A", "mean_d_wall_A")},
    "D3_2way_pH74_metrics": {k: s2_74[k] for k in ("mean_temp_K", "mean_density_g_cm3", "mean_core_rmsd_A", "mean_d_wall_A")},
    "D3_2way_pH55_metrics": {k: s2_55[k] for k in ("mean_temp_K", "mean_density_g_cm3", "mean_core_rmsd_A", "mean_d_wall_A")},
    "D4_20ps_cuda_preflight": ti_checks,
}
out_json.write_text(json.dumps(rep, indent=2) + "\n")
print(json.dumps(rep, indent=2), flush=True)
PY
fi

CONCURRENCY=$("$CUDA_PY" -c "import json; print(json.load(open('$BENCH_JSON'))['CONCURRENCY'])")
D2A_NS=$("$CUDA_PY" -c "import json; print(json.load(open('$BENCH_JSON'))['D2A_duration_ns'])")
echo "[$(date -u +%FT%TZ)] Locked CONCURRENCY=$CONCURRENCY, D2A_NS=$D2A_NS"

run_apo_pair() {
  local tag1="$1" sys1="$2" cif1="$3" holo1="$4" ph1="$5" prot1="$6" ns1="$7"
  local tag2="$8" sys2="$9" cif2="${10}" holo2="${11}" ph2="${12}" prot2="${13}" ns2="${14}"

  local cmd1=("$CUDA_PY" "$SCRIPTS/run_apo_bidir_md.py" --sys-key "$sys1" --holo-cif "$holo1" --run-tag "$tag1" --input-struct "$cif1" --outdir "$D2_ROOT" --temp-k 310.0 --duration-ns "$ns1" --dt-fs 2.0 --save-ps 50.0 --platform CUDA --gpu-index 0 --ph "$ph1")
  if [[ -n "$prot1" ]]; then cmd1+=(--protonate-res "$prot1"); fi

  local cmd2=("$CUDA_PY" "$SCRIPTS/run_apo_bidir_md.py" --sys-key "$sys2" --holo-cif "$holo2" --run-tag "$tag2" --input-struct "$cif2" --outdir "$D2_ROOT" --temp-k 310.0 --duration-ns "$ns2" --dt-fs 2.0 --save-ps 50.0 --platform CUDA --gpu-index 0 --ph "$ph2")
  if [[ -n "$prot2" ]]; then cmd2+=(--protonate-res "$prot2"); fi

  if [[ "$CONCURRENCY" -eq 2 ]]; then
    "${cmd1[@]}" > "$D2_ROOT/${tag1}.log" 2>&1 &
    local p1=$!
    "${cmd2[@]}" > "$D2_ROOT/${tag2}.log" 2>&1 &
    local p2=$!
    wait "$p1" "$p2"
  else
    "${cmd1[@]}" > "$D2_ROOT/${tag1}.log" 2>&1
    "${cmd2[@]}" > "$D2_ROOT/${tag2}.log" 2>&1
  fi
}

echo "[$(date -u +%FT%TZ)] === D2-A (Pair 1): az21 Plain-PBS pH 7.4 + pH 5.5 (${D2A_NS} ns) ==="
run_apo_pair \
  "az21_apo_open_pH74_310K" "bb08_s1_az21" "$AZ21_OPEN_CIF" "$AZ21_HOLO_CIF" "7.4" "" "$D2A_NS" \
  "az21_apo_open_pH55_310K" "bb08_s1_az21" "$AZ21_OPEN_CIF" "$AZ21_HOLO_CIF" "5.5" "E53:GLH,E82:GLH" "$D2A_NS"

echo "[$(date -u +%FT%TZ)] === D2-B (Pair 2): az21_ti_4h + az18_ti_4h (TI_ASP_4H, 20 ns) ==="
if [[ "$CONCURRENCY" -eq 2 ]]; then
  "$CUDA_PY" "$R2_SCRIPTS/run_cloud_md_r2.py" --system az21_ti_4h --outdir "$D2_ROOT" --gpu-index 0 --replicate 1 --duration-ns 20.0 --temp-k 300.0 --eq-dt-fs 1.0 --dt-fs 1.5 --platform CUDA > "$D2_ROOT/az21_ti_4h_rep1.log" 2>&1 &
  P_TI1=$!
  "$CUDA_PY" "$R2_SCRIPTS/run_cloud_md_r2.py" --system az18_ti_4h --outdir "$D2_ROOT" --gpu-index 0 --replicate 1 --duration-ns 20.0 --temp-k 300.0 --eq-dt-fs 1.0 --dt-fs 1.5 --platform CUDA > "$D2_ROOT/az18_ti_4h_rep1.log" 2>&1 &
  P_TI2=$!
  wait "$P_TI1" "$P_TI2"
else
  "$CUDA_PY" "$R2_SCRIPTS/run_cloud_md_r2.py" --system az21_ti_4h --outdir "$D2_ROOT" --gpu-index 0 --replicate 1 --duration-ns 20.0 --temp-k 300.0 --eq-dt-fs 1.0 --dt-fs 1.5 --platform CUDA > "$D2_ROOT/az21_ti_4h_rep1.log" 2>&1
  "$CUDA_PY" "$R2_SCRIPTS/run_cloud_md_r2.py" --system az18_ti_4h --outdir "$D2_ROOT" --gpu-index 0 --replicate 1 --duration-ns 20.0 --temp-k 300.0 --eq-dt-fs 1.0 --dt-fs 1.5 --platform CUDA > "$D2_ROOT/az18_ti_4h_rep1.log" 2>&1
fi

echo "[$(date -u +%FT%TZ)] === D2-C (Overflow Pair 3): az31 pH 7.4 + pH 5.5 (50 ns) ==="
run_apo_pair \
  "az31_apo_open_pH74_310K" "bb08_s1_az31" "$AZ31_OPEN_CIF" "$AZ31_HOLO_CIF" "7.4" "" "50.0" \
  "az31_apo_open_pH55_310K" "bb08_s1_az31" "$AZ31_OPEN_CIF" "$AZ31_HOLO_CIF" "5.5" "E53:GLH,E82:GLH" "50.0"

echo "[$(date -u +%FT%TZ)] === D2-C (Overflow Pair 4): az31_ti_4h (20 ns) + az21_apo_zip_pH74_310K (30 ns) ==="
if [[ "$CONCURRENCY" -eq 2 ]]; then
  "$CUDA_PY" "$R2_SCRIPTS/run_cloud_md_r2.py" --system az31_ti_4h --outdir "$D2_ROOT" --gpu-index 0 --replicate 1 --duration-ns 20.0 --temp-k 300.0 --eq-dt-fs 1.0 --dt-fs 1.5 --platform CUDA > "$D2_ROOT/az31_ti_4h_rep1.log" 2>&1 &
  P_OV1=$!
  "$CUDA_PY" "$SCRIPTS/run_apo_bidir_md.py" --sys-key bb08_s1_az21 --holo-cif "$AZ21_HOLO_CIF" --run-tag az21_apo_zip_pH74_310K --input-struct "$AZ21_ZIP_CIF" --outdir "$D2_ROOT" --temp-k 310.0 --duration-ns 30.0 --dt-fs 2.0 --save-ps 50.0 --platform CUDA --gpu-index 0 --ph 7.4 > "$D2_ROOT/az21_apo_zip_pH74_310K.log" 2>&1 &
  P_OV2=$!
  wait "$P_OV1" "$P_OV2"
else
  "$CUDA_PY" "$R2_SCRIPTS/run_cloud_md_r2.py" --system az31_ti_4h --outdir "$D2_ROOT" --gpu-index 0 --replicate 1 --duration-ns 20.0 --temp-k 300.0 --eq-dt-fs 1.0 --dt-fs 1.5 --platform CUDA > "$D2_ROOT/az31_ti_4h_rep1.log" 2>&1
  "$CUDA_PY" "$SCRIPTS/run_apo_bidir_md.py" --sys-key bb08_s1_az21 --holo-cif "$AZ21_HOLO_CIF" --run-tag az21_apo_zip_pH74_310K --input-struct "$AZ21_ZIP_CIF" --outdir "$D2_ROOT" --temp-k 310.0 --duration-ns 30.0 --dt-fs 2.0 --save-ps 50.0 --platform CUDA --gpu-index 0 --ph 7.4 > "$D2_ROOT/az21_apo_zip_pH74_310K.log" 2>&1
fi

touch "$D2_ROOT/.done_specD_partD2"
echo "[$(date -u +%FT%TZ)] === Spec D Part D2 COMPLETE ($D2_ROOT/.done_specD_partD2) ==="
