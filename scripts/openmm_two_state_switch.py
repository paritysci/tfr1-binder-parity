#!/usr/bin/env python3
"""Two-state pH-switch scoring via Parity Compute OpenMM models (zero local GPU).

Optionally relaxes each complex with `openmm-relax` (Amber14/GBn2), then runs
`openmm-two-state-mmgbsa` across two pH states (default pH 7.4 vs 6.0) and chains
the relaxed `parity://` artifact URI directly between stages.

Usage:
  openmm_two_state_switch.py <complex.pdb|cif|parity://...> \
      --target-chains B --binder-chains A \
      [--state-a-ph 7.4] [--state-b-ph 6.0] [--relax] \
      [--md-steps 2500] [--sample-interval 250] [--out-dir runs/openmm] [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _parity_driver as pd


def main() -> None:
    ap = argparse.ArgumentParser(description="Run OpenMM Relax + Two-State MM/GBSA on Parity Compute.")
    ap.add_argument("structure", help="Local PDB/mmCIF path or parity:// URI.")
    ap.add_argument("--target-chains", required=True, help="Comma-separated target chain IDs (e.g. B).")
    ap.add_argument("--binder-chains", required=True, help="Comma-separated binder chain IDs (e.g. A).")
    ap.add_argument("--state-a-ph", type=float, default=7.4)
    ap.add_argument("--state-b-ph", type=float, default=6.0)
    ap.add_argument("--relax", action="store_true", help="Run openmm-relax at state-a-ph before MM/GBSA.")
    ap.add_argument("--minimize-iterations", type=int, default=200)
    ap.add_argument("--md-steps", type=int, default=2500)
    ap.add_argument("--sample-interval", type=int, default=250)
    ap.add_argument("--restraint-k", type=float, default=2.0)
    ap.add_argument("--temperature-k", type=float, default=300.0)
    ap.add_argument("--out-dir", default="runs/openmm_switch")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    target_chains = [c.strip() for c in args.target_chains.split(",") if c.strip()]
    binder_chains = [c.strip() for c in args.binder_chains.split(",") if c.strip()]
    dry = pd.is_dry_run(args.dry_run)

    struct_ref = pd.structure_ref(args.structure, dry_run=dry)
    relax_job = None
    if args.relax:
        relax_job = pd.submit_and_wait(
            model="openmm-relax",
            input_data={"structure": struct_ref, "ph": args.state_a_ph},
            model_options={"max_iterations": args.minimize_iterations, "md_steps": 0},
            dry_run=dry,
        )
        if not dry and relax_job.get("artifacts"):
            struct_ref = {"uri": relax_job["artifacts"][0]["uri"]}
            pd.download_job_artifacts(relax_job, Path(args.out_dir) / "relax")

    mmgbsa_job = pd.submit_and_wait(
        model="openmm-two-state-mmgbsa",
        input_data={
            "structure": struct_ref,
            "target_chains": target_chains,
            "binder_chains": binder_chains,
            "state_a_ph": args.state_a_ph,
            "state_b_ph": args.state_b_ph,
        },
        model_options={
            "minimize_iterations": args.minimize_iterations,
            "md_steps": args.md_steps,
            "sample_interval": args.sample_interval,
            "restraint_k_kcal_mol_a2": args.restraint_k,
            "temperature_k": args.temperature_k,
        },
        dry_run=dry,
    )
    if dry:
        return

    out_dir = Path(args.out_dir)
    saved = pd.download_job_artifacts(mmgbsa_job, out_dir)
    summary = {
        "relax_job_id": relax_job.get("job_id") if relax_job else None,
        "mmgbsa_job_id": mmgbsa_job.get("job_id"),
        "output": mmgbsa_job.get("output"),
        "artifacts": [str(p) for p in saved],
        "usage": mmgbsa_job.get("usage"),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    out = mmgbsa_job.get("output") or {}
    print(
        f"[openmm_switch] job={mmgbsa_job.get('job_id')} "
        f"ddg_bind={out.get('ddg_bind_kcal_mol')} kcal/mol "
        f"direction={out.get('switch_direction')} "
        f"platform={out.get('platform')} -> {out_dir}/summary.json"
    )


if __name__ == "__main__":
    main()
