#!/usr/bin/env python3
"""Thermodynamic switch-genuineness gate (objective #1) via Parity Compute `propka3`.

Computes PROPKA3 His pKas on each complex and its free binder chain (via `parity://` chain
selection on the uploaded structure) and integrates Wyman release linkage across pH 6.0-7.4:
  ddg_pH = RT*ln(10) * int_{6.0}^{7.4} (nH_complex - nH_free) dpH
  ddg_pH < 0 => weaker at low pH = RELEASE.

Usage: propka_switch.py <name_TAB_complex.pdb .tsv> [out.tsv] [--binder-chain A] [--dry-run]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd

REPO = Path(__file__).resolve().parents[1]
RT_LN10 = 1.419
LO, HI = 6.0, 7.4


def nH(pka: float, pH: float) -> float:
    return 1.0 / (1.0 + 10.0 ** (pH - pka))


def integ(pkas_c: dict[int, float], pkas_f: dict[int, float]) -> float:
    pHs = [LO + (HI - LO) * i / 40.0 for i in range(41)]
    tot = 0.0
    for h, pc in pkas_c.items():
        pf = pkas_f.get(h, pc)
        ys = [nH(pc, p) - nH(pf, p) for p in pHs]
        tot += sum((ys[i] + ys[i + 1]) / 2.0 * (pHs[i + 1] - pHs[i]) for i in range(40))
    return RT_LN10 * tot


def _extract_his_pkas(job: dict, binder_chain: str) -> dict[int, float]:
    out: dict[int, float] = {}
    residues = (job.get("output") or {}).get("residues") or []
    for r in residues:
        if str(r.get("resname", "")).upper() in ("HIS", "HID", "HIE", "HIP") and str(r.get("chain", "")) == binder_chain:
            try:
                out[int(r.get("resseq", r.get("resnum")))] = float(r["pka"])
            except (KeyError, ValueError, TypeError):
                continue
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("tsv", help="Tab-separated file: <name>\\t<complex.pdb|cif|parity://...>")
    ap.add_argument("out", nargs="?", default=str(REPO / "runs/bench/switch_pka.tsv"))
    ap.add_argument("--binder-chain", default="A")
    ap.add_argument("--ph", type=float, default=7.0)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    dry = pd.is_dry_run(args.dry_run)
    rows = [
        line.split("\t")
        for line in Path(args.tsv).read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    res = []
    for row in rows:
        name, pdb = row[0].strip(), row[1].strip()
        complex_ref = pd.structure_ref(pdb, dry_run=dry)
        free_ref = pd.structure_ref(pdb, chains=[args.binder_chain], dry_run=dry)
        jc = pd.submit_and_wait(
            model="propka3",
            input_data={"structure": complex_ref},
            model_options={"ph": args.ph},
            dry_run=dry,
        )
        jf = pd.submit_and_wait(
            model="propka3",
            input_data={"structure": free_ref},
            model_options={"ph": args.ph},
            dry_run=dry,
        )
        if dry:
            continue
        pc = _extract_his_pkas(jc, args.binder_chain)
        pf = _extract_his_pkas(jf, args.binder_chain)
        if not pc:
            res.append((name, None))
            continue
        his = sorted(pc.items())
        inwin = [h for h, p in his if LO <= p <= HI]
        below = [h for h, p in his if p < LO]
        ddg = integ(pc, pf)
        verdict = (
            "GENUINE"
            if inwin and ddg < 0
            else "DEAD(all<6)"
            if his and len(below) == len(his)
            else "weak"
            if ddg < 0
            else "WRONG-SIGN"
        )
        res.append(
            (
                name,
                {
                    "nHis": len(his),
                    "pkas": [round(p, 2) for _, p in his],
                    "n_inwin": len(inwin),
                    "n_below6": len(below),
                    "ddg": round(ddg, 3),
                    "verdict": verdict,
                },
            )
        )

    if dry:
        return

    outp = Path(args.out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    with outp.open("w", encoding="utf-8") as fo:
        fo.write("name\tnHis\tpKas_complex\tn_inwindow\tn_below6\tddg_pH\tverdict\n")
        for name, d in res:
            if d is None:
                fo.write(f"{name}\t\t\t\t\tNA\tno-pka\n")
            else:
                fo.write(
                    f"{name}\t{d['nHis']}\t{','.join(map(str, d['pkas']))}\t"
                    f"{d['n_inwin']}\t{d['n_below6']}\t{d['ddg']}\t{d['verdict']}\n"
                )
    print(f"WROTE {outp}")


if __name__ == "__main__":
    main()
