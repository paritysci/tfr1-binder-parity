#!/usr/bin/env python3
"""ESMFold v1 single-sequence MONOMER folder via Parity Compute (`esmfold-v1`).

Usage: esmfold_monomer.py <csv name,sequence> <outdir> [--dry-run] [--max-budget USD]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv_path", help="CSV with name/design_id and sequence columns.")
    ap.add_argument("outdir")
    ap.add_argument("--num-recycles", type=int, default=4)
    ap.add_argument("--max-budget", type=float, default=None)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    dry = pd.is_dry_run(args.dry_run)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(args.csv_path, encoding="utf-8")))
    items = []
    names = []
    for r in rows:
        name = (r.get("name") or r.get("design_id") or "").strip()
        seq = (r.get("sequence") or "").split(":")[0].strip().upper()
        if not name or not seq:
            continue
        names.append(name)
        items.append({"id": name, "input": {"chains": [{"id": "A", "type": "protein", "sequence": seq}]}})

    if not items:
        print("no sequences found")
        return

    res_map: dict[str, float] = {}
    if len(items) == 1:
        job = pd.submit_and_wait(
            model="esmfold-v1",
            input_data=items[0]["input"],
            model_options={"num_recycles": args.num_recycles},
            dry_run=dry,
        )
        if dry:
            return
        name = names[0]
        out = job.get("output") or {}
        if out.get("structure_inline"):
            (outdir / f"{name}.pdb").write_text(out["structure_inline"], encoding="utf-8")
        else:
            saved = pd.download_job_artifacts(job, outdir)
            for p in saved:
                if p.suffix == ".pdb" and p.name != f"{name}.pdb":
                    p.replace(outdir / f"{name}.pdb")
                    break
        conf = out.get("confidence") or {}
        plddt = float(conf.get("mean") if conf.get("mean") is not None else 0.0)
        res_map[name] = round(plddt, 2)
        print(f"{name:26} pLDDT={plddt:6.2f}")
    else:
        final, detail = pd.submit_batch_and_wait(
            model="esmfold-v1",
            items=items,
            defaults={"model_options": {"num_recycles": args.num_recycles}},
            max_budget_usd=args.max_budget,
            dry_run=dry,
        )
        if dry:
            return
        cli = pd.make_client()
        try:
            for item in detail.get("items") or []:
                jid = item.get("job_id")
                name = item.get("batch_item_id") or jid
                if not jid or item.get("status") != "succeeded":
                    print(f"{name}: FOLD FAIL ({item.get('status')})", flush=True)
                    continue
                job = cli.get_job(str(jid))
                out = job.get("output") or {}
                if out.get("structure_inline"):
                    (outdir / f"{name}.pdb").write_text(out["structure_inline"], encoding="utf-8")
                else:
                    saved = pd.download_job_artifacts(job, outdir / str(name))
                    for p in saved:
                        if p.suffix == ".pdb":
                            p.replace(outdir / f"{name}.pdb")
                conf = out.get("confidence") or {}
                plddt = float(conf.get("mean") if conf.get("mean") is not None else 0.0)
                res_map[str(name)] = round(plddt, 2)
                print(f"{str(name):26} pLDDT={plddt:6.2f}", flush=True)
        finally:
            cli.close()

    (outdir / "plddt.json").write_text(json.dumps(res_map, indent=1), encoding="utf-8")
    print(f"\nwrote {len(res_map)} monomer folds + plddt.json -> {outdir}", flush=True)


if __name__ == "__main__":
    main()
