#!/bin/bash
# RFdiffusion1 binder generation via Parity Compute (`rfdiffusion`, zero local GPU).
# Usage: gen_rfd1.sh <out_dir> <input_pdb> "<contigs>" "<hotspots>" <total_designs> [unused_gpus] [unused_partial_T]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${1:?out dir}"; PDB="${2:?input pdb}"; CONTIGS="${3:?contigs}"; HOTSPOTS="${4:-}"; N="${5:-2}"
mkdir -p "$OUT"
uv run python - "$OUT" "$PDB" "$CONTIGS" "$HOTSPOTS" "$N" "$REPO" <<'PY'
import json, sys
from pathlib import Path

outdir, pdb, contigs, hotspots, n, repo = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), Path(sys.argv[6])
sys.path.insert(0, str(repo / "scripts"))
import _parity_driver as pd

dry = pd.is_dry_run()
inp = {
    "contig": contigs.strip(),
    "structure": pd.structure_ref(pdb, dry_run=dry),
}
hs = [h.strip() for h in hotspots.replace(",", " ").split() if h.strip()]
if hs:
    inp["hotspot_residues"] = hs

job = pd.submit_and_wait(
    model="rfdiffusion",
    input_data=inp,
    model_options={"num_designs": max(1, min(16, n))},
    dry_run=dry,
)
if not dry:
    saved = pd.download_job_artifacts(job, outdir)
    (outdir / "rfdiffusion_summary.json").write_text(json.dumps(job, indent=2), encoding="utf-8")
    print(f"RFD1_DONE job={job.get('job_id')} artifacts={len(saved)} -> {outdir}")
PY
