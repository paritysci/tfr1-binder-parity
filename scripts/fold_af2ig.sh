#!/bin/bash
# AF2 initial-guess complex validation via Parity Compute (`af2-initial-guess`).
# Returns pae_interaction, binder_aligned_rmsd, plddt_binder, iptm, and ipsae.
# Usage: fold_af2ig.sh <unused_gpu> <pdbdir> <outdir> [unused_mode]
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [ $# -lt 3 ]; then echo "usage: fold_af2ig.sh GPU PDBDIR OUTDIR [MODE]" >&2; exit 2; fi
_GPU="$1"; PDBDIR="$2"; OUT="$3"
mkdir -p "$OUT"
uv run python - "$PDBDIR" "$OUT" "$REPO" <<'PY'
import glob, json, os, sys
from pathlib import Path

pdbdir, outdir, repo = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3])
sys.path.insert(0, str(repo / "scripts"))
import _parity_driver as pd

dry = pd.is_dry_run()
pdbs = sorted(glob.glob(f"{pdbdir}/*.pdb")) + sorted(glob.glob(f"{pdbdir}/*.cif"))
if not pdbs:
    raise SystemExit(f"no PDB/CIF files in {pdbdir}")

binder_chain = os.environ.get("BINDER_CHAIN", "A")
target_chains = [c.strip() for c in os.environ.get("TARGET_CHAINS", "B").split(",") if c.strip()]
results = []
for i in range(0, len(pdbs), 20):
    chunk = pdbs[i : i + 20]
    items = [
        {"id": Path(p).stem, "structure": pd.structure_ref(p, dry_run=dry)}
        for p in chunk
    ]
    job = pd.submit_and_wait(
        model="af2-initial-guess",
        input_data={
            "structures": items,
            "binder_chain": binder_chain,
            "target_chains": target_chains,
        },
        model_options={"return_pae": os.environ.get("RETURN_PAE", "0") == "1"},
        dry_run=dry,
    )
    if dry:
        continue
    pd.download_job_artifacts(job, outdir)
    results.append({"job_id": job.get("job_id"), "output": job.get("output")})

if not dry:
    (outdir / "af2ig_results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"[af2ig] DONE chunks={len(results)} -> {outdir}/af2ig_results.json")
PY
