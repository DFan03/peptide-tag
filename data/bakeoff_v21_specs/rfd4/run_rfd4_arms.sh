#!/usr/bin/env bash
set -euo pipefail
# Symmetric Bake-Off Arm 3 (RFD4-PMPNN) & Arm 4 (RFD4-LIG) launcher (shared 100-backbone pool)
export HF_HOME="<DATA_ROOT>/hf_cache"
export HF_HUB_OFFLINE=1
RFD4_REPO="<DATA_ROOT>/pd/tools/rfd4_proteina"
RFD4_PY="<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
RFD4_GEN="<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
OUT_ROOT="${1:-<DATA_ROOT>/peptide_tag/bakeoff_v21/rfd4}"
mkdir -p "$OUT_ROOT"

echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4.yaml"
  exit 1
fi
echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4.yaml" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4.yaml" --out-dir "$OUT_ROOT/validated_cifs/$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4.yaml" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for <HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4.yaml"
  exit 1
fi

base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L84_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L86_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 7 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=7 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L88_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1a_beta_ppii_L90_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L84_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L86_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 7 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=7 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L88_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track1b_beta_hairpin_L90_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L84_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L86_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 7 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=7 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L88_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track2_radial_ncap_L90_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L84_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L86_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 7 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=7 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L88_rfd4_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4.yaml" .yaml)"
echo "[RFD4 Shared Pool] Generating 6 backbones for $base..."
"$RFD4_GEN" \
  inputs="<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4.yaml" \
  recycle_strategy=medium/midpeak \
  num_replicates=6 \
  batch_size=4 \
  prevalidate_inputs=true \
  out_dir="$OUT_ROOT/shared_bb/$base" \
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \
  --arm arm3_rfd4_pmpnn \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4_meta.json" \
  --num-seqs 8

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/rfd4_mpnn_arms.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \
  --arm arm4_rfd4_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls/track3_open_saddle_L90_rfd4_meta.json" \
  --num-seqs 8

