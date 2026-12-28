#!/usr/bin/env bash
set -euo pipefail
# Symmetric Bake-Off Arm 1 (BG-IF) & Arm 2 (BG-LIG) launcher (shared 100-backbone pool)
export HF_HUB_CACHE="<DATA_ROOT>/pd/weights/boltzgen"
export HF_HUB_OFFLINE=1
BOLTZGEN_BIN="<DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen"
MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
OUT_ROOT="${1:-<DATA_ROOT>/peptide_tag/bakeoff_v21/boltzgen}"
mkdir -p "$OUT_ROOT/preflight_check"

echo "[BoltzGen Pre-Flight] Validating all YAMLs via boltzgen check..."
for spec in "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls"/*.yaml; do
  "$BOLTZGEN_BIN" check "$spec" --output "$OUT_ROOT/preflight_check"
done

base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L84_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L84_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L84_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L84_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L86_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L86_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L86_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L86_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L88_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 7 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L88_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 7 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L88_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L88_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L90_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L90_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L90_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1a_beta_ppii_L90_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L84_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L84_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L84_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L84_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L86_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L86_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L86_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L86_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L88_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 7 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L88_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 7 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L88_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L88_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L90_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L90_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L90_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track1b_beta_hairpin_L90_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L84_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L84_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L84_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L84_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L86_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L86_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L86_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L86_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L88_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 7 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L88_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 7 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L88_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L88_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L90_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L90_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L90_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track2_radial_ncap_L90_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L84_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L84_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L84_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L84_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L86_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L86_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L86_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L86_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L88_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 7 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L88_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 7 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L88_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L88_ti_sp3_meta.json" \
  --num-seqs 8
base="$(basename "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L90_ti_sp3.yaml" .yaml)"
echo "[BoltzGen Shared Pool] Generating 6 backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L90_ti_sp3.yaml" \
  --output "$OUT_ROOT/shared_bb/$base" \
  --protocol peptide-anything \
  --steps design inverse_folding \
  --num_designs 6 \
  --inverse_fold_num_sequences 1 \
  --inverse_fold_avoid C \
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \
  --arm arm1_bg_if \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L90_ti_sp3_meta.json" \
  --num-seqs 8

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/bg_arm_mpnn_resurface.py" \
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \
  --arm arm2_bg_lig \
  --meta-json "<HOME>/protein-design/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls/track3_open_saddle_L90_ti_sp3_meta.json" \
  --num-seqs 8

