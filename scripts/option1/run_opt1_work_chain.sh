#!/usr/bin/env bash
set -euo pipefail

# Option 1 work:0 Chain Runner: PART A (Anti-Zip) -> PART B (14 Track-5 Linear Backups)
# Optional flag: --wait-p1b  (waits for <DATA_ROOT>/peptide_tag/final_verification/.done_final_verification)

WAIT_P1B=0
for arg in "$@"; do
  case "$arg" in
    --wait-p1b) WAIT_P1B=1 ;;
    *) echo "Unknown arg: $arg" >&2; exit 2 ;;
  esac
done

OPT1_ROOT="<DATA_ROOT>/peptide_tag/option1"
SCRIPTS="<DATA_ROOT>/peptide_tag/scripts/option1"
P1B_DONE="<DATA_ROOT>/peptide_tag/final_verification/.done_final_verification"

mkdir -p "$OPT1_ROOT"

if [ "$WAIT_P1B" -eq 1 ]; then
  echo "[$(date -u +%FT%TZ)] Waiting for P1-B final verification ($P1B_DONE)..."
  while [ ! -f "$P1B_DONE" ]; do
    sleep 30
  done
  echo "[$(date -u +%FT%TZ)] Detected $P1B_DONE."
fi

echo "[$(date -u +%FT%TZ)] === Option 1 work:0 Chain START ==="

if [ ! -f "$OPT1_ROOT/partA_antizip/.done_opt1a_antizip" ]; then
  bash "$SCRIPTS/run_opt1a_antizip_work.sh"
fi

if [ ! -f "$OPT1_ROOT/partB_track5/.done_opt1b_track5" ]; then
  bash "$SCRIPTS/run_opt1b_track5_work.sh"
fi

touch "$OPT1_ROOT/.done_opt1_work"
echo "[$(date -u +%FT%TZ)] === Option 1 work:0 Chain COMPLETE ($OPT1_ROOT/.done_opt1_work) ==="
