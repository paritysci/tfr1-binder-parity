#!/usr/bin/env python3
"""ProteinMPNN/LigandMPNN sequence design via Parity Compute (`ligandmpnn`).

Designs binder chain B while fixing target chain A, omitting Cys by default.
Emits a `name,sequence` CSV compatible with downstream folding scripts.

Usage: mpnn_rfd.py --pdbdir runs/f11/rfd/denovo --out runs/f11/rfd_seqs.csv [--nseq 2] [--temp 0.1] [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdbdir", required=True)
    ap.add_argument("--out", default="runs/f11/rfd_seqs.csv")
    ap.add_argument("--work", default="runs/f11/mpnn")
    ap.add_argument("--nseq", type=int, default=2)
    ap.add_argument("--temp", type=float, default=0.1)
    ap.add_argument("--design-chain", default="B")
    ap.add_argument("--model-type", default="protein_mpnn")
    ap.add_argument("--omit-aas", default="C")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    dry = pd.is_dry_run(args.dry_run)
    pdbs = sorted(glob.glob(f"{args.pdbdir}/des_*.pdb")) or sorted(glob.glob(f"{args.pdbdir}/*.pdb"))
    if not pdbs:
        print(f"no *.pdb in {args.pdbdir}")
        return

    rows: list[tuple[str, str]] = []
    for p in pdbs:
        base = Path(p).stem
        ref = pd.structure_ref(p, dry_run=dry)
        job = pd.submit_and_wait(
            model="ligandmpnn",
            input_data={
                "structure": ref,
                "mode": "design",
                "model_type": args.model_type,
                "chains_to_design": [args.design_chain],
                "omit_aa": args.omit_aas,
            },
            model_options={
                "num_designs": args.nseq,
                "temperature": args.temp,
                "seed": 37,
            },
            dry_run=dry,
        )
        if dry:
            continue
        designs = (job.get("output") or {}).get("designs") or []
        for k, d in enumerate(designs):
            seq = str(d.get("sequence") or "").strip()
            if ":" in seq:
                seq = seq.split(":")[-1].strip()
            if seq:
                rows.append((f"{base}_mpnn{k}", seq))

    if dry:
        return

    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    with outp.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "sequence"])
        for n, s in rows:
            w.writerow([n, s])
    print(f"[mpnn_rfd] {len(pdbs)} backbones -> {len(rows)} seqs -> {outp}")


if __name__ == "__main__":
    main()
