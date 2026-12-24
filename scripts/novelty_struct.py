#!/usr/bin/env python3
"""Structural novelty gate vs RCSB PDB via Parity Compute (`foldseek` + `esmfold-v1`).

Folds any missing monomer sequences via Parity `esmfold-v1`, then queries Parity
`foldseek` (`database="pdb"`, `alignment_type="tmalign"`) in chunks of up to 16
structures. Flags designs whose max TM-score < `--tm-threshold` (default 0.70)
and whose top hit is not in the TfR1 no-fly list (6WRV, 3DS1, 7Z3T, 8B7T).

Usage:
  novelty_struct.py --seqs <csv name,sequence> --out <novelty.csv>
                    [--struct-dir <dir>] [--tm-threshold 0.7] [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd

NO_FLY_PDB_IDS = frozenset({"6WRV", "3DS1", "7Z3T", "8B7T"})
FOLDSEEK_CHUNK = 16


def _ensure_monomers_folded(
    seqs: list[tuple[str, str]],
    struct_dir: Path,
    dry: bool,
) -> list[tuple[str, Path]]:
    struct_dir.mkdir(parents=True, exist_ok=True)
    missing = [(n, s) for n, s in seqs if not (struct_dir / f"{n}.pdb").is_file()]
    if missing and not dry:
        tmp_csv = struct_dir / "_missing_for_esmfold.csv"
        with tmp_csv.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(["name", "sequence"])
            w.writerows(missing)
        subprocess.run(
            [sys.executable, str(Path(__file__).resolve().parent / "esmfold_monomer.py"), str(tmp_csv), str(struct_dir)],
            check=True,
        )
        tmp_csv.unlink(missing_ok=True)
    pairs: list[tuple[str, Path]] = []
    for n, _ in seqs:
        p = struct_dir / f"{n}.pdb"
        if p.is_file() or dry:
            pairs.append((n, p))
    return pairs


def main() -> None:
    ap = argparse.ArgumentParser(description="Structural novelty check via Parity Compute foldseek.")
    ap.add_argument("--seqs", required=True, help="CSV with name and sequence columns.")
    ap.add_argument("--out", default="runs/novelty.csv")
    ap.add_argument("--struct-dir", default="runs/esmfold")
    ap.add_argument("--tm-threshold", type=float, default=0.7)
    ap.add_argument("--max-seqs", type=int, default=20)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    dry = pd.is_dry_run(args.dry_run)
    seqs = [
        ((r.get("name") or r.get("design_id") or "").strip(), (r.get("sequence") or "").split(":")[0].strip().upper())
        for r in csv.DictReader(open(args.seqs, encoding="utf-8"))
        if (r.get("sequence") or "").strip()
    ]
    seqs = [(n, s) for n, s in seqs if n and s]
    if not seqs:
        raise SystemExit(f"No sequences found in {args.seqs}")

    pairs = _ensure_monomers_folded(seqs, Path(args.struct_dir), dry)
    rows: list[dict[str, object]] = []
    for i in range(0, len(pairs), FOLDSEEK_CHUNK):
        chunk = pairs[i : i + FOLDSEEK_CHUNK]
        items = []
        for n, p in chunk:
            if dry and not p.is_file():
                ref = {"uri": f"parity://uploads/dryrun_{n}.pdb"}
            else:
                ref = pd.structure_ref(p, dry_run=dry)
            items.append({"id": n, "structure": ref})
        job = pd.submit_and_wait(
            model="foldseek",
            input_data={"structures": items, "database": "pdb"},
            model_options={
                "alignment_type": "tmalign",
                "max_seqs": args.max_seqs,
                "tmalign_fast": True,
            },
            dry_run=dry,
        )
        if dry:
            continue
        out = job.get("output") or {}
        by_id = {str(q.get("query_id")): q for q in out.get("queries") or []}
        for n, _ in chunk:
            q = by_id.get(n) or {}
            hits = q.get("hits") or []
            top = hits[0] if hits else {}
            max_tm = float(q.get("max_tm_score") or 0.0)
            if top:
                max_tm = max(max_tm, float(top.get("alntmscore") or 0.0), float(top.get("qtmscore") or 0.0))
            top_pdb = str(top.get("pdb_id") or "").upper()
            max_pident = max((float(h.get("pident") or 0.0) for h in hits), default=0.0)
            novel = (max_tm < args.tm_threshold) and (top_pdb not in NO_FLY_PDB_IDS)
            rows.append(
                {
                    "name": n,
                    "top_pdb_id": top_pdb,
                    "max_tm": round(max_tm, 4),
                    "max_pident": round(max_pident, 2),
                    "hit_count": int(q.get("hit_count") or len(hits)),
                    "novelty_pass": novel,
                }
            )

    if dry:
        return

    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    cols = ["name", "top_pdb_id", "max_tm", "max_pident", "hit_count", "novelty_pass"]
    with outp.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    n_pass = sum(1 for r in rows if r["novelty_pass"])
    print(f"[novelty_struct] {n_pass}/{len(rows)} novel (max_tm<{args.tm_threshold}) -> {outp}")


if __name__ == "__main__":
    main()
