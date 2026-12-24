#!/bin/bash
# Genie3 flat-epitope de-novo binder generation via Parity Compute (`genie3`).
# Usage: gen_genie3_tfr1.sh [unused_gpus] [total_N=4] [seed=9100] [tag=genie3_apical] [target_pdb]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
_GPUS="${1:-""}"
TOTAL="${2:-4}"
SEED="${3:-9100}"
TAG="${4:-genie3_apical}"
TARGET="${5:-$REPO/data/targets/tfr1_apical_189_383.pdb}"
OUT="$REPO/runs/$TAG"
mkdir -p "$OUT"
uv run python - "$TARGET" "$OUT" "$TOTAL" "$SEED" "$REPO" <<'PY'
import json, os, sys
from pathlib import Path

target, outdir, total, seed, repo = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), Path(sys.argv[5])
sys.path.insert(0, str(repo / "scripts"))
import _parity_driver as pd

dry = pd.is_dry_run()
inp = {
    "task": "binder_design",
    "target": pd.structure_ref(target, dry_run=dry),
    "min_length": int(os.environ.get("MIN_LEN", "60")),
    "max_length": int(os.environ.get("MAX_LEN", "100")),
}
hs = os.environ.get("HOTSPOTS", "A202,A203,A209,A210").strip()
if hs:
    inp["hotspot_residues"] = [h.strip() for h in hs.split(",") if h.strip()]

job = pd.submit_and_wait(
    model="genie3",
    input_data=inp,
    model_options={"num_designs": max(1, min(32, total)), "seed": seed, "output_format": "pdb"},
    dry_run=dry,
)
if not dry:
    saved = pd.download_job_artifacts(job, outdir)
    (outdir / "genie3_summary.json").write_text(json.dumps(job, indent=2), encoding="utf-8")
    print(f"GEN_GENIE3_TFR1_DONE job={job.get('job_id')} artifacts={len(saved)} -> {outdir}")
PY
