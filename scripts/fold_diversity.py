#!/usr/bin/env python3
"""All-vs-all structural diversity clustering among candidate binder folds (pure CPU).

Extracts each binder chain (default chain A) using `gemmi`, computes pairwise
Kabsch-aligned CA TM-score (for equal/overlapping N-terminal segments) with `numpy`,
and greedily clusters at TM >= --thr so selection keeps distinct shapes.

Usage: fold_diversity.py <name_TAB_pdb.tsv>... --out <dir> [--thr 0.6] [--chain A]
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import gemmi
import numpy as np


def _load_ca_coords(path: Path, chain_id: str) -> np.ndarray:
    st = gemmi.read_structure(str(path))
    model = st[0]
    coords: list[list[float]] = []
    target_chain = None
    for ch in model:
        if ch.name == chain_id:
            target_chain = ch
            break
    if target_chain is None and len(model) > 0:
        target_chain = model[0]
    if target_chain is None:
        return np.zeros((0, 3), dtype=np.float64)
    for res in target_chain:
        at = res.find_atom("CA", "*")
        if at is not None:
            coords.append([at.pos.x, at.pos.y, at.pos.z])
    return np.asarray(coords, dtype=np.float64)


def approx_tm_score(a: np.ndarray, b: np.ndarray) -> float:
    """Kabsch-aligned TM-score approximation over shared residue prefix."""
    n = min(len(a), len(b))
    if n < 5:
        return 0.0
    x = a[:n] - a[:n].mean(axis=0)
    y = b[:n] - b[:n].mean(axis=0)
    cov = x.T @ y
    u, _, vt = np.linalg.svd(cov)
    d = np.linalg.det(vt.T @ u.T)
    r = vt.T @ np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0]) @ u.T
    x_rot = x @ r
    dist2 = np.sum((x_rot - y) ** 2, axis=1)
    l_ref = max(len(a), len(b))
    d0 = max(0.5, 1.24 * (max(l_ref, 16) - 15) ** (1.0 / 3.0) - 1.8)
    return float(np.sum(1.0 / (1.0 + dist2 / (d0 * d0))) / l_ref)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("tsvs", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--thr", type=float, default=0.6)
    ap.add_argument("--chain", default="A")
    args = ap.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    names: list[str] = []
    coords: dict[str, np.ndarray] = {}
    for tsv in args.tsvs:
        with open(tsv, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                n, pdb = r["name"].strip(), r["pdb"].strip()
                coords[n] = _load_ca_coords(Path(pdb), args.chain)
                names.append(n)

    clusters: list[list[str]] = []
    for n in names:
        placed = False
        for c in clusters:
            if any(approx_tm_score(coords[n], coords[m]) >= args.thr for m in c):
                c.append(n)
                placed = True
                break
        if not placed:
            clusters.append([n])

    clusters.sort(key=len, reverse=True)
    print(f"{len(names)} binders -> {len(clusters)} distinct-fold clusters at TM>={args.thr}")
    out_tsv = out_dir / "clusters.tsv"
    with out_tsv.open("w", encoding="utf-8") as fh:
        fh.write("cluster\tname\n")
        for i, c in enumerate(clusters, start=1):
            for n in c:
                fh.write(f"{i}\t{n}\n")
    print(f"wrote {out_tsv}")


if __name__ == "__main__":
    main()
