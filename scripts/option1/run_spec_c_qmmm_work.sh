#!/usr/bin/env bash
set -euo pipefail

# Spec C Overnight QM/MM Runner on work:0 (A100 80GB):
#   Waits at 0 GPU on Spec A completion sentinel (.done_opt1a_v3 or .done_opt1a_v3_work)
#   Step 1: Extract 6 strict PBC snapshots (8.0..20.0 ns) for w5c_res3_ti_4h_rep1
#   Step 2: Mandatory 1-snap GPU4PySCF DFT gate on w5c_mpnn3 snap1 (assert 5/5 SCF converged, 0 NaN)
#   Step 3: Full 18-snap xTB (--oxyanion-mode auto) + GPU4PySCF wB97X-D3BJ/def2-TZVP across:
#           w5c_mpnn3_ti_4h_rep1 (6), w5c_res3_ti_4h_rep1 (6), w5b_bb08_s1_ti_4h_rep1 (6)

WAIT_MODE=1
if [[ "${1:-}" == "--no-wait" ]]; then
  WAIT_MODE=0
fi

export CUDA_VISIBLE_DEVICES=0
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export TMPDIR=<DATA_ROOT>/tmp

V3_ROOT="<DATA_ROOT>/peptide_tag/option1/partA_v3"
OUT_ROOT="<DATA_ROOT>/peptide_tag/final_verification/spec_c_qmmm"
CLOUD_CACHE="<DATA_ROOT>/peptide_tag/final_verification/cloud_trajs"
SNAPS_ROOT="<DATA_ROOT>/peptide_tag/final_verification/snaps_p1b"
R2_SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
MTGASE_PY="<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
QM_DFT_PY="<DATA_ROOT>/miniforge3/envs/qm_dft/bin/python"

if [[ "$WAIT_MODE" -eq 1 ]]; then
  echo "[$(date -u +%FT%TZ)] Waiting at 0 GPU for Spec A completion ($V3_ROOT/.done_opt1a_v3)..."
  while [[ ! -f "$V3_ROOT/.done_opt1a_v3" && ! -f "$V3_ROOT/.done_opt1a_v3_work" ]]; do
    sleep 30
  done
  echo "[$(date -u +%FT%TZ)] Spec A sentinel detected."
fi

mkdir -p "$OUT_ROOT" "$CLOUD_CACHE" "$SNAPS_ROOT" "$TMPDIR"

# Step 1: Ensure 6 strict PBC snapshots exist for w5c_res3_ti_4h_rep1
RES3_SNAP_DIR="$SNAPS_ROOT/w5c_res3_ti_4h_rep1"
if [[ ! -f "$RES3_SNAP_DIR/manifest.json" ]]; then
  echo "[$(date -u +%FT%TZ)] === Step 1: Fetching & extracting w5c_res3_ti_4h_rep1 snaps ==="
  RES3_CLOUD="<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_md/w5c_res3_ti_4h_rep1"
  RES3_LOCAL="$CLOUD_CACHE/w5c_res3_ti_4h_rep1"
  mkdir -p "$RES3_LOCAL" "$RES3_SNAP_DIR"
  if [[ ! -f "$RES3_LOCAL/w5c_res3_ti_4h_rep1.dcd" || ! -f "$RES3_LOCAL/w5c_res3_ti_4h_rep1_metrics.tsv" ]]; then
    scp -q \
      "cloud:${RES3_CLOUD}/w5c_res3_ti_4h_rep1_solvated.pdb" \
      "cloud:${RES3_CLOUD}/w5c_res3_ti_4h_rep1.dcd" \
      "cloud:${RES3_CLOUD}/w5c_res3_ti_4h_rep1_metrics.tsv" \
      "cloud:${RES3_CLOUD}/w5c_res3_ti_4h_rep1_final.pdb" \
      "$RES3_LOCAL/"
  fi
  "$MTGASE_PY" "$R2_SCRIPTS/extract_ti_snaps_pbc.py" \
    --solvated-pdb "$RES3_LOCAL/w5c_res3_ti_4h_rep1_solvated.pdb" \
    --dcd "$RES3_LOCAL/w5c_res3_ti_4h_rep1.dcd" \
    --metrics-tsv "$RES3_LOCAL/w5c_res3_ti_4h_rep1_metrics.tsv" \
    --out-dir "$RES3_SNAP_DIR" \
    --prefix w5c_res3_ti_4h_rep1 --lys A:95 --n-snaps 6 --t-min-ns 8.0 --t-max-ns 20.0
fi
echo "[$(date -u +%FT%TZ)] Step 1 complete: w5c_res3_ti_4h_rep1 snapshots ready."

# Step 2: Mandatory 1-snap GPU DFT gate on w5c_mpnn3 snap1
GATE_DIR="$OUT_ROOT/w5c_mpnn3_ti_4h_rep1/snap1"
mkdir -p "$GATE_DIR"
echo "[$(date -u +%FT%TZ)] === Step 2: Mandatory 1-snap GPU DFT gate (w5c_mpnn3 snap1) ==="
"$MTGASE_PY" - "$SNAPS_ROOT" "$GATE_DIR" "$R2_SCRIPTS" <<'PY'
import json, subprocess, sys
from pathlib import Path

snaps_root = Path(sys.argv[1]) / "w5c_mpnn3_ti_4h_rep1"
gate_dir = Path(sys.argv[2])
r2_scripts = Path(sys.argv[3])
snaps = sorted(snaps_root.glob("*snap*.pdb"))
assert len(snaps) == 6, f"Expected 6 w5c_mpnn3 snaps, found {len(snaps)}"
xtb_json = gate_dir / "xtb_scan_ti_asp_3h_summary.json"
if not xtb_json.exists():
    subprocess.run(
        [
            sys.executable, str(r2_scripts / "run_xtb_ti_scan_r2.py"),
            "--pdb", str(snaps[0]),
            "--variant", "TI_ASP_4H", "--lys", "A:95", "--asx", "B:13", "--glu", "A:87",
            "--outdir", str(gate_dir), "--cores", "4", "--oxyanion-mode", "auto",
            "--batch-pdbs", *[str(p) for p in snaps],
        ],
        check=True,
    )
xres = json.loads(xtb_json.read_text())
assert xres["qmmm_snap_valid"], f"w5c_mpnn3 snap1 xTB QC failed: {xres['qmmm_qc_checks']}"
print(f"[Gate xTB OK] mode={xres['glu_routing_mode']} q={xres['q_total']} dE_dag_eff={xres['dE_dag_eff_kcal']} dE_rxn={xres['dE_rxn_kcal']}", flush=True)
PY

if [[ ! -f "$GATE_DIR/gpu4pyscf_sp_summary.json" ]]; then
  "$QM_DFT_PY" "$R2_SCRIPTS/run_gpu4pyscf_sp_r2.py" \
    --scan-dir "$GATE_DIR" \
    --out "$GATE_DIR/gpu4pyscf_sp_summary.json"
fi

"$QM_DFT_PY" - "$GATE_DIR/gpu4pyscf_sp_summary.json" <<'PY'
import json, math, sys
from pathlib import Path

dres = json.loads(Path(sys.argv[1]).read_text())
states = dres.get("states", {})
req = ("mc", "ts1", "ti", "ts2", "prod")
assert all(s in states for s in req), f"Missing states: {list(states.keys())}"
for s in req:
    st = states[s]
    assert st.get("converged") is True, f"State {s} did not converge: {st}"
    assert math.isfinite(float(st["e_tot_Eh"])), f"State {s} non-finite energy: {st}"
assert math.isfinite(float(dres["dE_dag_eff_kcal"])) and math.isfinite(float(dres["dE_rxn_kcal"]))
print(
    f"[Gate DFT PASS 5/5] w5c_mpnn3 snap1 dE_TS1={dres['dE_TS1_kcal']} "
    f"dE_TS2={dres['dE_TS2_kcal']} dE_dag_eff={dres['dE_dag_eff_kcal']} dE_rxn={dres['dE_rxn_kcal']}",
    flush=True,
)
PY

# Step 3: Full 18-snap Spec C calibrated QM/MM across all 3 targets
echo "[$(date -u +%FT%TZ)] === Step 3: Full 18-snap Spec C QM/MM START ==="
"$MTGASE_PY" - "$OUT_ROOT" "$SNAPS_ROOT" "$R2_SCRIPTS" <<'PY'
import sys, time
from pathlib import Path

out_root = Path(sys.argv[1])
snaps_root = Path(sys.argv[2])
r2_scripts = Path(sys.argv[3])
sys.path.insert(0, str(r2_scripts))
sys.path.insert(0, str(r2_scripts.parent / "wave2B_v31"))

from run_qmmm_stage_r2 import _run_target_qmmm  # noqa: E402
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402

t0 = time.time()
targets = [
    ("w5c_mpnn3_ti_4h_rep1", sorted((snaps_root / "w5c_mpnn3_ti_4h_rep1").glob("*snap*.pdb"))),
    ("w5c_res3_ti_4h_rep1", sorted((snaps_root / "w5c_res3_ti_4h_rep1").glob("*snap*.pdb"))),
    ("w5b_bb08_s1_ti_4h_rep1", sorted((snaps_root / "w5b_bb08_s1_ti_4h_rep1").glob("*snap*.pdb"))),
]
all_snaps = []
summaries = []
for tid, pdbs in targets:
    assert len(pdbs) == 6, f"{tid}: expected 6 snaps, got {len(pdbs)}"
    srows, sum_row = _run_target_qmmm(
        tid, pdbs, "TI_ASP_4H", "A:95", "B:13", "A:87",
        out_root / tid, gpu_device=0, xtb_cores=4,
    )
    all_snaps.extend(srows)
    summaries.append(sum_row)

_write_tsv(out_root / "summary_spec_c_qmmm_snaps.tsv", all_snaps)
_write_tsv(out_root / "summary_spec_c_qmmm.tsv", summaries)
(out_root / ".done_spec_c_qmmm").write_text(
    f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} wall_s={round(time.time()-t0, 1)}\n"
)
print(f"[Spec C QM/MM COMPLETE] wall={time.time()-t0:.1f}s", flush=True)
PY
echo "[$(date -u +%FT%TZ)] === Spec C COMPLETE ($OUT_ROOT/.done_spec_c_qmmm) ==="
