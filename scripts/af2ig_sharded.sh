#!/bin/bash
# AF2 initial-guess validation wrapper via Parity Compute (no local GPU sharding needed).
# Usage: af2ig_sharded.sh <af2in_dir> <out_base> [unused_gpus]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
AF2IN="${1:?af2in dir}"; OUTB="${2:?out base}"
mkdir -p "$OUTB"
exec bash "$REPO/scripts/fold_af2ig.sh" 0 "$AF2IN" "$OUTB" exact
