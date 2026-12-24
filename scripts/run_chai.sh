#!/bin/bash
# Chai-1 co-folding via Parity Compute (`chai-1`, zero local GPU required).
# Usage: run_chai.sh <designs.csv name,sequence> <receptor.seq> <out_root> [unused_gpus] [seeds] [samples]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
CSV=${1:?csv}; REC=${2:?receptor.seq}; OUT=${3:?out}; _GPUS=${4:-""}; SEEDS=${5:-0}; SAMPLES=${6:-5}
mkdir -p "$OUT"
echo "[chai] Parity Compute chai-1 receptor=$REC seeds=$SEEDS samples=$SAMPLES"
uv run python "$REPO/scripts/chai_fold_adapt.py" \
  "$CSV" "$REC" "$OUT" --seeds "$SEEDS" --samples "$SAMPLES" \
  ${CONSTRAINTS:+--constraints "$CONSTRAINTS"} \
  ${MSA_MODE:+--msa-mode "$MSA_MODE"} \
  ${DRY_RUN:+--dry-run}
echo "CHAI_DONE confidence jsons: $(find "$OUT" -name 'confidence_*.json' 2>/dev/null | wc -l)"
