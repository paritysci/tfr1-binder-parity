#!/bin/bash
# Boltz-2 co-folding via Parity Compute (`boltz-2`, zero local GPU required).
# Uses Managed MSA for shared target chain B and `"msa": "empty"` on synthetic binder chain A.
# Downloads Boltz-compatible outputs into <out_dir>/predictions/<name>/:
#   <name>_model_0.<pdb|cif>
#   confidence_<name>_model_0.json
# so scripts/parse_boltz.py and scripts/install_switch.sh work directly downstream.
# Usage: run_boltz.sh <yaml_dir_or_csv> <out_dir> [unused_gpus]
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
IN=${1:?yaml dir or csv}; OUT=${2:?out dir}; _GPUS=${3:-""}
mkdir -p "$OUT"
uv run python - "$IN" "$OUT" "$REPO" <<'PY'
import csv, json, os, sys
from pathlib import Path
import yaml

inp, outdir, repo = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
sys.path.insert(0, str(repo / "scripts"))
import _parity_driver as pd

dry = pd.is_dry_run()
diff_samples = int(os.environ.get("DIFF_SAMPLES", "1"))
msa_mode = "empty" if os.environ.get("NOMSA", "0") == "1" else "managed"
out_fmt = os.environ.get("OUTPUT_FORMAT", "pdb").lower()
if out_fmt not in ("pdb", "mmcif"):
    out_fmt = "pdb"
ext = "cif" if out_fmt == "mmcif" else "pdb"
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
    target_path = Path(os.environ.get("TARGET_SEQ", repo / "data/targets/apical_domain_189_383.seq"))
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
        "output_format": out_fmt,
    }},
    dry_run=dry,
)
if dry:
    raise SystemExit(0)

(outdir / "boltz_batch_summary.json").write_text(
    json.dumps({"batch": final, "detail": detail}, indent=2), encoding="utf-8"
)

# Materialize Boltz-compatible predictions/<name>/ layout for parse_boltz.py & install_switch.sh
preds_root = outdir / "predictions"
preds_root.mkdir(parents=True, exist_ok=True)
written = 0
cli = pd.make_client()
try:
    for item in detail.get("items") or []:
        jid = item.get("job_id")
        nm = str(item.get("batch_item_id") or jid)
        if not jid or item.get("status") != "succeeded":
            continue
        job = cli.get_job(str(jid))
        out = job.get("output") or {}
        dst = preds_root / nm
        dst.mkdir(parents=True, exist_ok=True)
        struct_path = dst / f"{nm}_model_0.{ext}"
        if out.get("structure_inline"):
            struct_path.write_text(out["structure_inline"], encoding="utf-8")
        else:
            saved = pd.download_job_artifacts(job, dst)
            for p in saved:
                if p.suffix.lower() in (".pdb", ".cif", ".mmcif") and p != struct_path:
                    p.replace(dst / f"{nm}_model_0{'.cif' if p.suffix.lower() in ('.cif', '.mmcif') else '.pdb'}")
                    break
        conf = out.get("confidence") or {}
        pair_raw = conf.get("pair_chains_iptm") or {}
        pair_compat = {}
        if isinstance(pair_raw, dict) and "A" in pair_raw and isinstance(pair_raw["A"], dict) and "B" in pair_raw["A"]:
            pair_compat = {"0": {"1": pair_raw["A"]["B"]}}
        elif pair_raw:
            pair_compat = pair_raw
        (dst / f"confidence_{nm}_model_0.json").write_text(
            json.dumps(
                {
                    "job_id": jid,
                    "iptm": conf.get("iptm"),
                    "ptm": conf.get("ptm"),
                    "ipsae": conf.get("ipsae"),
                    "complex_iplddt": conf.get("complex_plddt") or conf.get("mean"),
                    "pair_chains_iptm": pair_compat,
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        written += 1
finally:
    cli.close()

print(f"BOLTZ_DONE batch={final.get('batch_id')} status={final.get('status')} items={len(items)} written={written}")
PY
