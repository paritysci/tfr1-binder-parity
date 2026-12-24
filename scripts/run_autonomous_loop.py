#!/usr/bin/env python3
"""Self-looping TfR1 pH-switch binder design orchestrator on Parity Compute.

Iterates rounds until `--target-winners` designs clear all gates or
`--max-rounds` / `--max-budget` is reached:
  1. Generate de-novo backbones (`rfdiffusion`)
  2. Design 0-Cys sequences (`ligandmpnn`)
  3. Monomer fold & pLDDT filter (`esmfold-v1`)
  4. Human complex co-fold (`boltz-2`, Managed MSA on target + `msa: "empty"` on binder)
  5. Optional buried-His switch installation (`install_switch.sh` when binder has 0 His)
  6. AF2 initial-guess binding gate (`af2-initial-guess`)
  7. pKa Wyman linkage (`propka3`) + Two-State Amber14/GBn2 MM/GBSA (`openmm-relax` -> `openmm-two-state-mmgbsa`)
  8. Structural novelty gate (`foldseek` vs RCSB PDB)
  9. Developability check & submission validation (`validate_submission.py`)

Writes resumable state to `<out-dir>/loop_summary.json` and passing designs to `<out-dir>/winners.csv`.

Usage:
  uv run python scripts/run_autonomous_loop.py \\
      --out-dir runs/auto_campaign \\
      --target-winners 5 \\
      --max-rounds 3 \\
      --designs-per-round 4 \\
      --max-budget 5.0 \\
      [--dry-run]
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd

REPO = Path(__file__).resolve().parents[1]
DEFAULT_TARGET_PDB = REPO / "data/targets/tfr1_apical_189_383.pdb"
DEFAULT_TARGET_SEQ = REPO / "data/targets/apical_domain_189_383.seq"


def _run(cmd: list[str], env: dict[str, str] | None = None) -> None:
    print(f"$ {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, cwd=str(REPO), env=env or os.environ.copy(), check=True)


def _load_summary(path: Path) -> dict:
    if path.is_file():
        return json.loads(path.read_text(encoding="utf-8"))
    return {"rounds": [], "winners": [], "total_reported_usd": 0.0}


def _save_winners(winners: list[dict], out_csv: Path) -> None:
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "name",
        "sequence",
        "molecule_class",
        "round",
        "plddt_monomer",
        "boltz_ab_iptm",
        "af2_pae_interaction",
        "af2_rmsd",
        "openmm_ddg_bind_kcal_mol",
        "switch_direction",
        "novelty_max_tm",
        "novelty_pass",
    ]
    with out_csv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for row in winners:
            w.writerow({k: row.get(k, "") for k in cols})


def main() -> None:
    ap = argparse.ArgumentParser(description="Autonomous TfR1 pH-switch loop on Parity Compute.")
    ap.add_argument("--out-dir", default="runs/auto_campaign")
    ap.add_argument("--target-pdb", default=str(DEFAULT_TARGET_PDB))
    ap.add_argument("--target-seq", default=str(DEFAULT_TARGET_SEQ))
    ap.add_argument("--contig", default="A189-383/0 65-80")
    ap.add_argument("--hotspots", default="A202,A203,A209,A210")
    ap.add_argument("--max-rounds", type=int, default=3)
    ap.add_argument("--target-winners", type=int, default=5)
    ap.add_argument("--designs-per-round", type=int, default=4)
    ap.add_argument("--nseq-per-backbone", type=int, default=2)
    ap.add_argument("--min-monomer-plddt", type=float, default=75.0)
    ap.add_argument("--max-af2-pae", type=float, default=12.0)
    ap.add_argument("--max-af2-rmsd", type=float, default=2.5)
    ap.add_argument("--openmm-md-steps", type=int, default=500)
    ap.add_argument("--max-budget", type=float, default=5.0)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    dry = pd.is_dry_run(args.dry_run)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary_path = out_dir / "loop_summary.json"
    winners_csv = out_dir / "winners.csv"
    summary = _load_summary(summary_path)
    seen_seqs = {w["sequence"] for w in summary["winners"]}

    env = os.environ.copy()
    env["PARITY_MAX_BUDGET_USD"] = str(args.max_budget)
    env["TARGET_SEQ"] = str(Path(args.target_seq).resolve())
    if dry:
        env["DRY_RUN"] = "1"

    start_round = len(summary["rounds"]) + 1
    for rnum in range(start_round, args.max_rounds + 1):
        if len(summary["winners"]) >= args.target_winners:
            print(f"[loop] reached target_winners={args.target_winners}; stopping.")
            break
        if summary["total_reported_usd"] >= args.max_budget:
            print(f"[loop] reached max_budget=${args.max_budget:.2f}; stopping.")
            break

        rdir = out_dir / f"round_{rnum:02d}"
        rdir.mkdir(parents=True, exist_ok=True)
        print(f"\n=== ROUND {rnum}/{args.max_rounds} (winners={len(summary['winners'])}/{args.target_winners}) ===", flush=True)

        # 1. Generate de-novo backbones (rfdiffusion)
        rfd_dir = rdir / "rfd"
        _run(
            ["bash", "scripts/gen_rfd1.sh", str(rfd_dir), args.target_pdb, args.contig, args.hotspots, str(args.designs_per_round)],
            env=env,
        )

        # 2. Design 0-Cys sequences (ligandmpnn on binder chain B)
        seqs_csv = rdir / "seqs.csv"
        if dry:
            seqs_csv.write_text("name,sequence\ndry_0,MKTAYIAKQRQISFVKSHFSRQ\n", encoding="utf-8")
            (rdir / "dry_0.pdb").write_text(Path(args.target_pdb).read_text(encoding="utf-8"), encoding="utf-8")
            rfd_pdbdir = rdir
        else:
            rfd_pdbdir = rfd_dir
        _run(
            [
                sys.executable,
                "scripts/mpnn_rfd.py",
                "--pdbdir",
                str(rfd_pdbdir),
                "--out",
                str(seqs_csv),
                "--nseq",
                str(args.nseq_per_backbone),
                "--design-chain",
                "B",
                "--omit-aas",
                "C",
            ],
            env=env,
        )

        # 3. Monomer fold & pLDDT filter (esmfold-v1)
        esm_dir = rdir / "esmfold"
        _run([sys.executable, "scripts/esmfold_monomer.py", str(seqs_csv), str(esm_dir)], env=env)
        if dry:
            summary["rounds"].append({"round": rnum, "status": "dry_run"})
            summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
            print("[loop] dry-run validated pipeline stages cleanly.")
            break

        plddt_map = json.loads((esm_dir / "plddt.json").read_text(encoding="utf-8"))
        all_rows = [r for r in csv.DictReader(seqs_csv.open(encoding="utf-8")) if r.get("sequence")]
        surv = [r for r in all_rows if float(plddt_map.get(r["name"], 0.0)) >= args.min_monomer_plddt]
        if not surv:
            print(f"[loop] round {rnum}: 0/{len(all_rows)} passed monomer pLDDT >= {args.min_monomer_plddt}")
            summary["rounds"].append({"round": rnum, "designs": len(all_rows), "monomer_pass": 0, "winners_added": 0})
            summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
            continue

        surv_csv = rdir / "surv_monomer.csv"
        with surv_csv.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["name", "sequence"])
            w.writeheader()
            for r in surv:
                w.writerow({"name": r["name"], "sequence": r["sequence"]})

        # 4. Human complex co-fold (boltz-2, Managed MSA on target B + msa=empty on binder A)
        boltz_dir = rdir / "boltz"
        _run(["bash", "scripts/run_boltz.sh", str(surv_csv), str(boltz_dir)], env=env)
        boltz_tsv = rdir / "boltz_scores.tsv"
        _run([sys.executable, "scripts/parse_boltz.py", "--rundir", str(boltz_dir), "--out", str(boltz_tsv)], env=env)
        boltz_scores = {
            r["name"]: r for r in csv.DictReader(boltz_tsv.open(encoding="utf-8"), delimiter="\t")
        }

        # 5. Buried-His switch installation (optional for 0-His survivors)
        sw_dir = rdir / "switch"
        _run(["bash", "scripts/install_switch.sh", str(surv_csv), str(boltz_dir / "predictions"), str(sw_dir)], env=env)

        # Pick top co-folded candidates (original + any newly switched candidates would be folded next round)
        ranked = sorted(
            surv,
            key=lambda r: float((boltz_scores.get(r["name"]) or {}).get("ab_iptm") or 0.0),
            reverse=True,
        )[: min(3, len(surv))]

        # 6. Structural novelty gate (foldseek vs RCSB PDB)
        nov_csv = rdir / "novelty.csv"
        top_csv = rdir / "top_candidates.csv"
        with top_csv.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["name", "sequence"])
            w.writeheader()
            for r in ranked:
                w.writerow({"name": r["name"], "sequence": r["sequence"]})
        _run([sys.executable, "scripts/novelty_struct.py", "--seqs", str(top_csv), "--out", str(nov_csv), "--struct-dir", str(esm_dir)], env=env)
        nov_map = {r["name"]: r for r in csv.DictReader(nov_csv.open(encoding="utf-8"))}

        added = 0
        for r in ranked:
            nm, seq = r["name"], r["sequence"].strip().upper()
            if seq in seen_seqs:
                continue
            cpx_pdb = boltz_dir / "predictions" / nm / f"{nm}_model_0.pdb"
            if not cpx_pdb.is_file():
                cpx_pdb = boltz_dir / "predictions" / nm / f"{nm}_model_0.cif"
            if not cpx_pdb.is_file():
                continue

            # 7. AF2 initial-guess binding gate
            af2_in = rdir / "af2ig_in" / nm
            af2_out = rdir / "af2ig_out" / nm
            af2_in.mkdir(parents=True, exist_ok=True)
            (af2_in / cpx_pdb.name).write_bytes(cpx_pdb.read_bytes())
            af2_env = {**env, "BINDER_CHAIN": "A", "TARGET_CHAINS": "B"}
            _run(["bash", "scripts/fold_af2ig.sh", "0", str(af2_in), str(af2_out)], env=af2_env)
            af2_res = json.loads((af2_out / "af2ig_results.json").read_text(encoding="utf-8"))
            af2_out_obj = (af2_res[0].get("output") if af2_res else {}) or {}
            pae = float(af2_out_obj.get("pae_interaction") or 99.0)
            rmsd = float(af2_out_obj.get("binder_aligned_rmsd") or 99.0)

            # 8. Two-state OpenMM MM/GBSA physics gate (pH 7.4 vs 6.0)
            omm_dir = rdir / "openmm" / nm
            _run(
                [
                    sys.executable,
                    "scripts/openmm_two_state_switch.py",
                    str(cpx_pdb),
                    "--target-chains",
                    "B",
                    "--binder-chains",
                    "A",
                    "--relax",
                    "--md-steps",
                    str(args.openmm_md_steps),
                    "--sample-interval",
                    "250",
                    "--out-dir",
                    str(omm_dir),
                ],
                env=env,
            )
            omm_sum = json.loads((omm_dir / "summary.json").read_text(encoding="utf-8"))
            omm_out = omm_sum.get("output") or {}
            ddg = float(omm_out.get("ddg_bind_kcal_mol") or 0.0)
            direction = str(omm_out.get("switch_direction") or "neutral")
            summary["total_reported_usd"] += float((omm_sum.get("usage") or {}).get("cost_usd") or 0.0)

            nov = nov_map.get(nm) or {}
            novel_ok = str(nov.get("novelty_pass", "")).lower() == "true"
            passed = (
                pae <= args.max_af2_pae
                and rmsd <= args.max_af2_rmsd
                and direction == "releases_at_state_b"
                and novel_ok
            )
            print(
                f"[loop] {nm}: pae={pae:.2f} rmsd={rmsd:.2f} ddg={ddg:.2f} ({direction}) novel={novel_ok} -> {'WINNER' if passed else 'reject'}",
                flush=True,
            )
            if passed:
                seen_seqs.add(seq)
                summary["winners"].append(
                    {
                        "name": nm,
                        "sequence": seq,
                        "molecule_class": "protein",
                        "round": rnum,
                        "plddt_monomer": plddt_map.get(nm),
                        "boltz_ab_iptm": (boltz_scores.get(nm) or {}).get("ab_iptm"),
                        "af2_pae_interaction": round(pae, 2),
                        "af2_rmsd": round(rmsd, 2),
                        "openmm_ddg_bind_kcal_mol": ddg,
                        "switch_direction": direction,
                        "novelty_max_tm": nov.get("max_tm"),
                        "novelty_pass": novel_ok,
                    }
                )
                added += 1
                _save_winners(summary["winners"], winners_csv)

        summary["rounds"].append(
            {
                "round": rnum,
                "designs": len(all_rows),
                "monomer_pass": len(surv),
                "winners_added": added,
            }
        )
        summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    if not dry and winners_csv.is_file() and summary["winners"]:
        _run([sys.executable, "scripts/validate_submission.py", str(winners_csv), "--track", "2"], env=env)
    print(f"\n[loop] DONE winners={len(summary['winners'])}/{args.target_winners} -> {summary_path}")


if __name__ == "__main__":
    main()
