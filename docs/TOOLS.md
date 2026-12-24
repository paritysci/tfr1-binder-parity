# Design-Tool Availability — Parity Compute (MCP + `parity-cli`)

This fork replaces all local 8× H100 venvs, weight caches, and CUDA driver pins with **Parity Compute** (57 verified models + 3 free reference databases).

- **Parity MCP:** `https://mcp.paritysci.com` (OAuth 2.1, preconfigured in `.mcp.json`)
- **CLI / Python SDK:** `parity-cli>=0.1.0` (`PARITY_API_KEY`, optional `PARITY_COMPUTE_URL`)
- **Shared driver helper:** `scripts/_parity_driver.py` (SHA-256 upload cache, `--dry-run`, batch submit/wait/download, budget guard)

## TfR1 Pipeline Stage → Parity Model Mapping

| Stage | Parity Model ID | Driver Script | Notes |
|---|---|---|---|
| **Reference lookup (free)** | `data_lookup_uniprot`, `data_fetch_pdb`, `data_fetch_alphafold` | MCP tools | No credits spent |
| **Generator — BoltzGen** | `boltzgen` | `scripts/gen_boltzgen.sh` | Co-designs seq+struct (`protein-anything`, `nanobody-anything`, etc.) |
| **Generator — RFdiffusion1** | `rfdiffusion` | `scripts/gen_rfd1.sh` | Novel backbone generation with contig & hotspots |
| **Generator — Genie3** | `genie3` | `scripts/gen_genie3_tfr1.sh` | Flat-epitope diffusion generator (`binder_design`) |
| **Generator — PXDesign / RFd3 / BindCraft** | `pxdesign`, `rfdiffusion3`, `bindcraft` | MCP `compute_submit_job` / `parity run` | Additional diversity arms |
| **Inverse folding (MPNN)** | `ligandmpnn` | `scripts/mpnn_rfd.py` | Supports `protein_mpnn`, `soluble_mpnn`, `ligand_mpnn`; `--omit_AAs C` |
| **Co-fold — Boltz-2** | `boltz-2` | `scripts/run_boltz.sh` | Uses Managed MSA for shared target + `"msa": "empty"` on synthetic binders |
| **Co-fold — Chai-1** | `chai-1` | `scripts/run_chai.sh`, `scripts/chai_fold_adapt.py` | Independent folder; writes Boltz-compatible `confidence_*.json` + `pae_*.npz` |
| **Co-fold — Protenix v1** | `protenix-v1` | `scripts/run_protenix_tfr1.sh`, `scripts/fold_protenix_tfr1.py` | Orthogonal open AF3-class judge (human + mouse) |
| **De-novo gate — AF2 initial-guess** | `af2-initial-guess` | `scripts/fold_af2ig.sh`, `scripts/af2ig_sharded.sh` | Returns `pae_interaction`, `binder_aligned_rmsd`, `plddt_binder`, `ipsae` |
| **Monomer fold — ESMFold v1** | `esmfold-v1` | `scripts/esmfold_monomer.py` | Single-sequence monomer PDB + mean CA pLDDT |
| **pKa / Wyman linkage** | `propka3` (also `pkai`) | `scripts/propka_switch.py` | Complex vs free-binder His pKa + trapezoidal Wyman `ddg_pH` |
| **Relax & Two-State Physics** | `openmm-relax`, `openmm-two-state-mmgbsa` | `scripts/openmm_two_state_switch.py` | In-process Amber14/GBn2 dual-pH (7.4 vs 6.0) `ddg_bind_kcal_mol` & `switch_direction` |
| **Structural novelty** | `foldseek` (+ `esmfold-v1`) | `scripts/novelty_struct.py` | Queries RCSB PDB via TM-align; enforces TfR1 no-fly list |
| **Fold diversity clustering** | local CPU (`gemmi` + `numpy`) | `scripts/fold_diversity.py` | Pairwise Kabsch TM-score greedy clustering |
| **Buried-His switch installer** | local CPU (`gemmi` + `numpy`) | `scripts/install_switch.sh` | Scans buried K/R cations & emits 2–3 His combos |
| **Autonomous outer loop** | All stages above | `scripts/run_autonomous_loop.py` | Self-looping runner with `--target-winners`, `--max-rounds`, `--max-budget`, `--dry-run` |

## Quick Usage

```bash
# 1. Authenticate
cp .env.example .env && export PARITY_API_KEY="pk_..."

# 2. Dry-run any rewritten driver to inspect the exact Parity Compute payload ($0)
uv run python scripts/openmm_two_state_switch.py --help
DRY_RUN=1 bash scripts/gen_boltzgen.sh configs/target.yaml runs/bg_dry 2 "" protein-anything

# 3. Upload a local structure once and reuse its parity:// URI
uv run parity upload data/targets/tfr1_apical_189_383.pdb
```

## Archived Scripts

Historical October 2026 campaign iteration scripts (`scripts/build_v14..v27`, `scripts/v25/`, `scripts/v26/`, `scripts/v27/`, `scripts/wave4_*`) are preserved unmodified for reference. Any new campaign should use Parity MCP + the rewritten core drivers above.
