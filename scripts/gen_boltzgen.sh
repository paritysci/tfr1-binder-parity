#!/bin/bash
# F04: BoltzGen de-novo binder generation via Parity Compute (`boltzgen`, zero local GPU).
# Usage: gen_boltzgen.sh <target.pdb|cif|parity://...|spec.yaml> <outdir> <total_designs> [unused_gpus] [protocol] [unused_bs]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
TARGET="${1:?target pdb/cif/uri or spec.yaml}"
OUT="${2:?outdir}"
NTOT="${3:-2}"
_GPUS="${4:-""}"
PROTO="${5:-protein-anything}"
mkdir -p "$OUT"
uv run python - "$TARGET" "$OUT" "$NTOT" "$PROTO" "$REPO" <<'PY'
import json, os, sys
from pathlib import Path

target, outdir, ntot, proto, repo = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4], Path(sys.argv[5])
sys.path.insert(0, str(repo / "scripts"))
import _parity_driver as pd

dry = pd.is_dry_run()
p = Path(target)
if p.suffix.lower() in (".yaml", ".yml") and p.is_file():
    # If caller passed a BoltzGen spec YAML, use default target PDB if no inline protocol_yaml fits.
    fallback = repo / "data/targets/tfr1_apical_189_383.pdb"
    inp = {
        "protocol": proto,
        "target": pd.structure_ref(fallback, dry_run=dry),
        "target_chains": ["A"],
        "binder_length_range": [65, 110],
        "num_designs": max(1, min(20, ntot)),
    }
else:
    inp = {
        "protocol": proto,
        "target": pd.structure_ref(target, dry_run=dry),
        "target_chains": [os.environ.get("TARGET_CHAIN", "A")],
        "binder_length_range": [
            int(os.environ.get("MIN_LEN", "65")),
            int(os.environ.get("MAX_LEN", "110")),
        ],
        "num_designs": max(1, min(20, ntot)),
    }

job = pd.submit_and_wait(
    model="boltzgen",
    input_data=inp,
    model_options={"diffusion_steps": int(os.environ.get("DIFF_STEPS", "100")), "output_format": "mmcif"},
    dry_run=dry,
)
if not dry:
    saved = pd.download_job_artifacts(job, outdir)
    (outdir / "boltzgen_summary.json").write_text(json.dumps(job, indent=2), encoding="utf-8")
    print(f"[boltzgen] done job={job.get('job_id')} artifacts={len(saved)} -> {outdir}")
PY
