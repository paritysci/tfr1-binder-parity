#!/bin/bash
# adaptyv-tfr1 (Parity Compute fork) bootstrap + verification (uv-only).
#   ./init.sh          core env + smoke tests (fast, CPU-only) -- the verification gate
#   ./init.sh --tools  print Parity MCP & parity-cli tool locations and model mapping
set -euo pipefail
unset VIRTUAL_ENV 2>/dev/null || true
cd "$(dirname "$0")"

echo "=== adaptyv-tfr1 :: core environment (uv sync) ==="
uv sync

echo "=== compile check ==="
uv run python -m compileall -q src scripts || true

echo "=== tests (pytest) ==="
uv run pytest -q

echo "=== submission validator self-check ==="
if [ -f submissions/example_track2.csv ] && [ -f scripts/validate_submission.py ]; then
  uv run python scripts/validate_submission.py submissions/example_track2.csv --track 2
else
  echo "(validator / example CSV skipped)"
fi

if [[ "${1:-}" == "--tools" ]]; then
  echo ""
  echo "=== Parity Compute backend (cloud, zero local GPU required) ==="
  echo "Parity MCP       : https://mcp.paritysci.com  (configured in .mcp.json, OAuth 2.1)"
  echo "Parity API       : ${PARITY_COMPUTE_URL:-https://compute.paritysci.com}"
  if [ -n "${PARITY_API_KEY:-}" ]; then
    echo "PARITY_API_KEY   : set (len=${#PARITY_API_KEY})"
  else
    echo "PARITY_API_KEY   : NOT set (copy .env.example -> .env or export PARITY_API_KEY)"
  fi
  echo "parity-cli       : $(uv run python -c 'import parity_cli; print(parity_cli.__version__)' 2>/dev/null || echo 'not installed')"
  echo ""
  echo "Core driver -> Parity model IDs:"
  echo "  gen_boltzgen.sh            -> boltzgen"
  echo "  gen_rfd1.sh                -> rfdiffusion"
  echo "  gen_genie3_tfr1.sh         -> genie3"
  echo "  mpnn_rfd.py                -> ligandmpnn"
  echo "  run_boltz.sh               -> boltz-2"
  echo "  run_chai.sh / chai_fold*   -> chai-1"
  echo "  run_protenix* / fold_prot* -> protenix-v1"
  echo "  fold_af2ig.sh / af2ig_*    -> af2-initial-guess"
  echo "  esmfold_monomer.py         -> esmfold-v1"
  echo "  propka_switch.py           -> propka3"
  echo "  openmm_two_state_switch.py -> openmm-relax + openmm-two-state-mmgbsa"
  echo "  novelty_struct.py          -> foldseek (+ esmfold-v1)"
  echo "  fold_diversity.py          -> local CPU (gemmi + numpy)"
  echo "  install_switch.sh          -> local CPU (gemmi + numpy)"
  echo "  run_autonomous_loop.py     -> full self-looping pipeline"
  echo "See docs/TOOLS.md for full details."
fi

echo ""
echo "=== Verification complete — environment is clean and restartable ==="
echo "Next: read AGENTS.md + docs/TOOLS.md."
