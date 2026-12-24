# CLAUDE.md

**Read `AGENTS.md` first** for campaign invariants, scoring priorities, and the submission CSV contract.

## MCP vs CLI split (Parity Compute)

This fork runs all design, folding, pKa, and two-state MD models on **Parity Compute** — no local GPUs, model weights, or CUDA conda environments required.

- **Parity MCP (`https://mcp.paritysci.com`, OAuth 2.1 — configured in `.mcp.json`)** — interactive recon & small decisions:
  - Target/structure discovery (free): `data_lookup_uniprot`, `data_fetch_pdb`, `data_fetch_alphafold`
  - Model & schema inspection: `compute_list_models`, `compute_get_model`
  - Zero-spend validation & cost checks: `compute_estimate_job`
  - Exploratory single jobs & usage: `compute_submit_job`, `compute_get_job`, `compute_get_usage`
  - Small/medium batches: `compute_submit_batch`, `compute_get_batch`, `compute_cancel_batch`
- **`parity-cli` / rewritten `scripts/` (`PARITY_API_KEY`)** — reproducible sweeps & pipelines:
  - Upload local structures once (cached by SHA-256 in `.parity_upload_cache.json`): `uv run parity upload target.pdb`
  - Core drivers delegate to `scripts/_parity_driver.py` backed by `parity_cli.client.ParityComputeClient`
  - Homogeneous batches (1–1,000 items) with shared `defaults`, `--max-budget`, and 8-way R2 downloads

## Working rules

- **Never download model weights, create CUDA conda envs, or expect local 8× H100 GPUs.**
- **Always pass `--max-budget` (or `max_budget_usd`)** on batch submissions.
- **Keep Managed MSA cheap:** put shared target chains in `defaults.input.chains` and set `"msa": "empty"` on synthetic de-novo binder chains (`A`).
- **Chain stages via `parity://` URIs:** pass `{ "uri": "parity://jobs/<job_id>/<name>", "chains": [...] }` instead of pasting large PDB/mmCIF text into prompts or JSON payloads.
- **The switch is real physics** — confirm pH selectivity via explicit two-state scoring on the exact submitted sequence (`scripts/openmm_two_state_switch.py` / `openmm-two-state-mmgbsa` + `propka_switch.py` / `propka3`).
- **Keep raw sequences and structure files in `runs/`**, not pasted inline in chat.
- **Commit at each checkpoint**, descriptive message, **no AI attribution**; stage only source + docs.
