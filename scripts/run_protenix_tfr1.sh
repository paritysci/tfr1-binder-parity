#!/usr/bin/env bash
# Protenix v1 blind co-fold (human + mouse) via Parity Compute (`protenix-v1`).
# Usage: SAMPLES=5 SEEDS=101,102 run_protenix_tfr1.sh [designs.csv] [out_dir]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
CSV=${1:-$REPO/submissions/tfr1_track2_v15.csv}
OUT=${2:-$REPO/runs/prot/v15}
SAMPLES=${SAMPLES:-5}
SEEDS=${SEEDS:-101}
mkdir -p "$OUT/human" "$OUT/mouse"
for sp in human mouse; do
  echo "[protenix] submitting $sp batch via Parity Compute (samples=$SAMPLES seeds=$SEEDS)"
  uv run python "$REPO/scripts/fold_protenix_tfr1.py" \
    --seqs "$CSV" --species "$sp" --samples "$SAMPLES" --seeds "$SEEDS" \
    --out "$OUT/$sp" ${MAX_BUDGET:+--max-budget "$MAX_BUDGET"} ${DRY_RUN:+--dry-run}
done
echo "ALL PROTENIX BATCHES DONE -> $OUT"
