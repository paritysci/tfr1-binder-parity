#!/bin/bash
# Boltz-2 co-folding via Parity Compute (`boltz-2`, zero local GPU required).
# Uses Managed MSA for shared target chain B and `"msa": "empty"` on synthetic binder chain A.
# Accepts either a directory of Boltz YAML files or a CSV (name,sequence) + TARGET_SEQ env var.
# Usage: run_boltz.sh <yaml_dir_or_csv> <out_dir> [unused_gpus]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
IN=${1:?yaml dir or csv}; OUT=${2:?out dir}; _GPUS=${3:-""}
mkdir -p "$OUT"
uv run python - "$IN" "$OUT" <<'PY'
import csv, json, os, sys
from pathlib import Path
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent) if "__file__" in globals() else "scripts")
import _parity_driver as pd

inp, outdir = Path(sys.argv[1]), Path(sys.argv[2])
dry = pd.is_dry_run()
diff_samples = int(os.environ.get("DIFF_SAMPLES", "1"))
msa_mode = "empty" if os.environ.get("NOMSA", "0") == "1" else "managed"
items = []

if inp.is_dir():
    for yf in sorted(inp.glob("*.yaml")):
        doc = yaml.safe_load(yf.read_text(encoding="utf-8")) or {}
        chains = []
        for entry in doc.get("sequences") or []:
            prot = entry.get("protein")
            if prot:
                cid = prot.get("id")
                if isinstance(cid, list):
                    cid = cid[0]
                seq = str(prot.get("sequence", "")).strip()
                c_msa = "empty" if str(cid) == "A" or prot.get("msa") == "empty" else msa_mode
                chains.append({"id": str(cid or "A"), "type": "protein", "sequence": seq, "msa": c_msa})
        if chains:
            items.append({"id": yf.stem, "input": {"chains": chains}})
elif inp.suffix.lower() == ".csv":
    target_path = Path(os.environ.get("TARGET_SEQ", "data/targets/apical_domain_189_383.seq"))
    target_seq = target_path.read_text(encoding="utf-8").strip()
    for r in csv.DictReader(inp.open(encoding="utf-8")):
        nm = (r.get("name") or "").strip()
        seq = (r.get("sequence") or "").strip().upper()
        if nm and seq:
            items.append({
                "id": nm,
                "input": {"chains": [
                    {"id": "A", "type": "protein", "sequence": seq, "msa": "empty"},
                    {"id": "B", "type": "protein", "sequence": target_seq, "msa": msa_mode},
                ]},
            })
else:
    raise SystemExit(f"Expected yaml dir or csv, got: {inp}")

if not items:
    raise SystemExit(f"No inputs found in {inp}")

final, detail = pd.submit_batch_and_wait(
    model="boltz-2",
    items=items,
    defaults={"model_options": {
        "recycling_steps": 3,
        "sampling_steps": 50,
        "diffusion_samples": diff_samples,
        "msa_mode": msa_mode,
        "output_format": "mmcif",
    }},
    dry_run=dry,
)
if not dry:
    (outdir / "boltz_batch_summary.json").write_text(json.dumps({"batch": final, "detail": detail}, indent=2), encoding="utf-8")
    print(f"BOLTZ_DONE batch={final.get('batch_id')} status={final.get('status')} items={len(items)}")
PY
