#!/bin/bash
# Install mech-B buried-His switch into survivor binders using Parity/local-CPU scripts.
# Gathers each survivor's folded complex (.pdb or .cif), scans for buried K/R cations,
# and builds 2-3 His combinations via scripts/build_switch_combos.py.
# Usage: install_switch.sh <survivors.csv name,sequence> <screen_fold_dir> <out_dir>
set -euo pipefail
cd "$(dirname "$0")/.."
SURV=${1:?survivors.csv}; FOLD=${2:?fold_dir}; OUT=${3:?out_dir}
mkdir -p "$OUT/complexes" "$OUT/scan"
while IFS=, read -r name seq || [ -n "$name" ]; do
  name="${name%$'\r'}"
  [ "$name" = "name" ] || [ -z "$name" ] && continue
  cpx=$(find "$FOLD" \( -name "${name}_model_0.pdb" -o -name "${name}_model_0.cif" -o -name "${name}.pdb" \) 2>/dev/null | head -1)
  [ -n "$cpx" ] || { echo "  no complex: $name"; continue; }
  if [[ "$cpx" == *.cif ]]; then
    uv run python - "$cpx" "$OUT/complexes/$name.pdb" <<'PY'
import sys, gemmi
st = gemmi.read_structure(sys.argv[1])
st.write_pdb(sys.argv[2])
PY
  else
    cp "$cpx" "$OUT/complexes/$name.pdb"
  fi
  uv run python scripts/buried_switch_scan.py "$OUT/complexes/$name.pdb" "$OUT/scan/$name" 12 >/dev/null 2>&1 || echo "  scan fail: $name"
done < "$SURV"
echo "[install_switch] complexes=$(ls "$OUT/complexes" 2>/dev/null | wc -l) scanned=$(ls "$OUT/scan" 2>/dev/null | wc -l)"
uv run python scripts/build_switch_combos.py --scan "$OUT/scan" --complexes "$OUT/complexes" --seqs "$SURV" \
  --out "$OUT/switched.csv" --map "$OUT/switch_map.tsv"
echo "SWITCH_INSTALL_DONE $(($(wc -l < "$OUT/switched.csv" 2>/dev/null || echo 1)-1)) switched seqs"
