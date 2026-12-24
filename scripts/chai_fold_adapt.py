#!/usr/bin/env python3
"""Fold peptide:receptor complexes with Chai-1 on Parity Compute (`chai-1`).

Uses `"msa": "empty"` on synthetic de-novo binder chain A and optional Managed MSA
(`--msa-mode managed`) on receptor chain B. Writes Boltz-compatible files into
`by_seed/<name>/s<seed>/`:
  <name>_model_0.cif
  confidence_<name>_model_0.json
  pae_<name>_model_0.npz (when returned by API)

Usage: chai_fold_adapt.py <designs.csv name,sequence> <receptor.seq> <out_root>
         --seeds 0,1,2 [--samples 5] [--recycles 3] [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd


def read_receptor(p: str) -> str:
    return "".join(l.strip() for l in open(p, encoding="utf-8") if l.strip() and not l.startswith(">"))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("designs")
    ap.add_argument("receptor")
    ap.add_argument("out_root")
    ap.add_argument("--seeds", default="0,1,2")
    ap.add_argument("--samples", type=int, default=5)
    ap.add_argument("--recycles", type=int, default=3)
    ap.add_argument("--constraints", default="")
    ap.add_argument("--msa-mode", default="empty", choices=["empty", "managed"])
    ap.add_argument("--return-pae", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    dry = pd.is_dry_run(a.dry_run)
    seeds = [int(s) for s in a.seeds.split(",") if s.strip()]
    receptor = read_receptor(a.receptor)
    assert len(receptor) > 20, f"receptor too short: {len(receptor)}"
    rows = [
        (r["name"].strip(), r["sequence"].strip().upper())
        for r in csv.DictReader(open(a.designs, encoding="utf-8"))
        if r.get("sequence")
    ]
    byseed_root = Path(a.out_root) / "by_seed"
    byseed_root.mkdir(parents=True, exist_ok=True)

    for name, seq in rows:
        for seed in seeds:
            dst = byseed_root / name / f"s{seed}"
            done_cif = dst / f"{name}_model_0.cif"
            done_conf = dst / f"confidence_{name}_model_0.json"
            if not dry and done_cif.exists() and done_conf.exists():
                print(f"[{name} s{seed}] already adapted -> skip", flush=True)
                continue

            chains = [
                {"id": "A", "type": "protein", "sequence": seq, "msa": "empty"},
                {"id": "B", "type": "protein", "sequence": receptor, "msa": a.msa_mode},
            ]
            job = pd.submit_and_wait(
                model="chai-1",
                input_data={"chains": chains},
                model_options={
                    "msa_mode": a.msa_mode,
                    "use_esm_embeddings": True,
                    "num_trunk_recycles": a.recycles,
                    "diffusion_samples": a.samples,
                    "seed": seed,
                    "return_pae": a.return_pae,
                    "output_format": "mmcif",
                },
                dry_run=dry,
            )
            if dry:
                continue

            dst.mkdir(parents=True, exist_ok=True)
            out = job.get("output") or {}
            saved = pd.download_job_artifacts(job, dst)
            if out.get("structure_inline"):
                done_cif.write_text(out["structure_inline"], encoding="utf-8")
            else:
                for p in saved:
                    if p.suffix in (".cif", ".mmcif") and p != done_cif:
                        p.replace(done_cif)
                        break
            conf = out.get("confidence") or {}
            done_conf.write_text(
                json.dumps(
                    {
                        "job_id": job.get("job_id"),
                        "iptm": conf.get("iptm"),
                        "ptm": conf.get("ptm"),
                        "plddt": conf.get("mean"),
                        "ipsae": conf.get("ipsae"),
                    },
                    indent=2,
                ),
                encoding="utf-8",
            )
            print(f"[{name} s{seed}] job={job.get('job_id')} -> {dst}", flush=True)
    print("CHAI_FOLD_ADAPT_DONE", flush=True)


if __name__ == "__main__":
    main()
