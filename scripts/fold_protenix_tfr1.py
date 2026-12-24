#!/usr/bin/env python3
"""Orthogonal Protenix v1 co-folding via Parity Compute (`protenix-v1`).

Chain A = synthetic de-novo binder (`"msa": "empty"`).
Chain B = TfR1 apical domain (human or mouse; default `"msa": "empty"`, override via `--msa-mode managed`).

Usage: fold_protenix_tfr1.py --seqs v15.csv --species human|mouse --out DIR
         [--samples 5 --seeds 101,102 --limit K --names a,b --max-budget USD --dry-run]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd

REPO = Path(__file__).resolve().parents[1]
FRAG = {
    "human": REPO / "data/targets/apical_domain_189_383.seq",
    "mouse": REPO / "data/targets/mouse_apical_189_383.seq",
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seqs", required=True)
    ap.add_argument("--species", required=True, choices=["human", "mouse"])
    ap.add_argument("--out", required=True)
    ap.add_argument("--gpu", default="0", help="Ignored (runs on Parity Compute cloud).")
    ap.add_argument("--samples", type=int, default=5)
    ap.add_argument("--seeds", default="101")
    ap.add_argument("--cycle", type=int, default=10)
    ap.add_argument("--step", type=int, default=200)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--names", default="")
    ap.add_argument("--targetseq", default="")
    ap.add_argument("--msa-mode", default="empty", choices=["empty", "managed"])
    ap.add_argument("--max-budget", type=float, default=None)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    dry = pd.is_dry_run(a.dry_run)
    target = Path(a.targetseq).read_text(encoding="utf-8").strip() if a.targetseq else FRAG[a.species].read_text(encoding="utf-8").strip()
    od = Path(a.out)
    od.mkdir(parents=True, exist_ok=True)
    want = {x.strip() for x in a.names.split(",") if x.strip()}
    rows = [
        (r["name"].strip(), (r.get("sequence") or r.get("seq") or "").strip().upper())
        for r in csv.DictReader(open(a.seqs, encoding="utf-8"))
        if (r.get("sequence") or r.get("seq"))
    ]
    if want:
        rows = [r for r in rows if r[0] in want]
    if a.limit:
        rows = rows[: a.limit]

    seeds = [int(s) for s in a.seeds.split(",") if s.strip()]
    items = [
        {
            "id": nm,
            "input": {
                "chains": [
                    {"id": "A", "type": "protein", "sequence": seq, "msa": "empty"},
                    {"id": "B", "type": "protein", "sequence": target, "msa": a.msa_mode},
                ]
            },
        }
        for nm, seq in rows
    ]
    model_opts = {
        "msa_mode": a.msa_mode,
        "recycling_steps": min(10, max(1, a.cycle)),
        "sampling_steps": min(400, max(10, a.step)),
        "diffusion_samples": min(20, max(1, a.samples)),
        "seeds": seeds,
        "output_format": "mmcif",
    }
    final, detail = pd.submit_batch_and_wait(
        model="protenix-v1",
        items=items,
        defaults={"model_options": model_opts},
        max_budget_usd=a.max_budget,
        dry_run=dry,
    )
    if dry:
        return
    (od / f"batch_{a.species}_summary.json").write_text(
        json.dumps({"batch": final, "detail": detail}, indent=2), encoding="utf-8"
    )
    print(f"[protenix] {a.species} batch={final.get('batch_id')} status={final.get('status')} -> {od}")


if __name__ == "__main__":
    main()
