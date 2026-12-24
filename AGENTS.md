# Agent Guide (AGENTS.md)

Design de-novo protein binders to human **TfR1 (CD71)** with a **pH switch** and **human↔mouse
cross-reactivity**, and prove the conditionality in silico — powered by **Parity Compute** (MCP + `parity-cli`).
Anthropic × Adaptyv 2026, **Challenge 4** (Track 2/3, ≤20 designs). Target/epitope/trigger facts live in
`configs/target.yaml`; strategy in `docs/PLAN.md`.

## Objective priority (ties broken in this order)

1. **pH-selective binding** — measurable KD vs human TfR1 at **pH 7.4**, **no detectable** binding at
   **pH 6.0** (highest). Binds-both ranks after, by KD(6.0)/KD(7.4).
2. **Mouse cross-reactivity** — also binds mouse TfR1 at pH 7.4; ranked by mouse/human KD ratio
   closest to 1 (among designs with human KD < 1 µM).
3. **Affinity** — lowest human KD at pH 7.4; a **functional epitope** (apical domain) counts in favour.

## Startup workflow

1. `./init.sh` — sync core env (`uv`, including `parity-cli`) + compile check + unit tests.
   `./init.sh --tools` prints Parity MCP endpoint, `parity-cli` status, and the 57-model mapping.
2. Authenticate:
   - Interactive agent: connect to **Parity MCP** (`https://mcp.paritysci.com`, `.mcp.json`, OAuth 2.1).
   - Scripts / CLI: copy `.env.example` → `.env` and set `PARITY_API_KEY`.
3. Read `configs/target.yaml` and `docs/TOOLS.md` before launching sweeps.
   Note: `feature_list.json` and `progress.md` record the **historical October 2026 upstream campaign**
   (already submitted). For a new Parity Compute campaign, write outputs under `runs/<campaign_name>/`
   and run `uv run python scripts/run_autonomous_loop.py` or drive stages interactively via Parity MCP.

## Invariants (do not violate)

- **Cloud-first via Parity Compute.** Never download model weights, create CUDA conda envs, or run
  local GPU jobs (`nvidia-smi` / `/home/prachh/...` paths are obsolete in this fork). Use Parity MCP
  for discovery/estimation/single runs and the rewritten `scripts/` (`parity-cli`) for batch sweeps.
- **Chain with `parity://` URIs & cache MSAs.** Upload local targets once via `parity upload` (or let
  `scripts/_parity_driver.py` cache SHA-256 → URI). Put shared target chains in `defaults.input.chains`
  and set `"msa": "empty"` on synthetic de-novo binder chains.
- **Always set budget caps** (`--max-budget` / `PARITY_MAX_BUDGET_USD`) on batch runs.
- **De-novo / zero-shot only.** Never start from or modify a known binder (`6WRV / 3DS18`, `TB14`,
  viral VP1u / GP1). Keep sequence and structural distance for the novelty gate.
- **The switch is real physics; folders are blind to it.** A good ipTM is not a switch. Prove
  pH-selectivity with explicit two-state scoring on the exact submitted sequence (`openmm-two-state-mmgbsa`
  at pH 7.4 vs 6.0 + `propka3` Wyman linkage + isostere-ablation control).
- **Cross-species is scored by mechanism, and does NOT transfer for free.** Test the mouse ortholog
  energetically with matched protonation (`R208→N`, `K371→Q`).
- **Re-validate the mutated artifact end to end:** `submit == folded == simulated`.

## Verification commands

- `./init.sh` — core env + compile + pytest + submission validator self-check (CPU-only).
- `./init.sh --tools` — Parity MCP & `parity-cli` tool manifest.
- `uv run pytest` — tests (including `tests/test_parity_drivers.py`).
- `uv run python -m compileall -q src scripts` — compile check.
- `uv run python scripts/validate_submission.py <csv> --track <2|3>` — submission gate.

## Submission contract (Challenge 4)

- One CSV, rows ordered best-first; columns at minimum `name`, `sequence`, `molecule_class`.
- `molecule_class` ∈ {`protein`, `nanobody`, `scfv`, `fab_kappa`, `fab_lambda`} (lowercase). De-novo
  single-chain binders = **`protein`**.
- Single chain **10–250 aa**, natural AAs only. Fab = `{VH}:{VL}`. Unique names + sequences. Cap **≤20**.
- The C-terminal Twin-Strep capture tag is added by the host and must NOT be part of binding.
- Source of truth: `src/adaptyv_tfr1/submission.py`.

## Commits

Stage only source, docs, harness. Never stage `runs/`, `results/`, `.env`, `.parity_upload_cache.json`,
weights, or `*.lic`. Descriptive message, **no AI attribution**.
