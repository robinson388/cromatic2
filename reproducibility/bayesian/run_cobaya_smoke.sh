#!/usr/bin/env bash
# Cobaya Phase-C smoke tests (no Planck)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
mkdir -p reproducibility/bayesian/chains
export PYTHONPATH="$ROOT/reproducibility/bayesian:${PYTHONPATH:-}"

echo "=== cobaya lcdm baseline smoke ==="
cobaya-run reproducibility/bayesian/cobaya_lcdm_baseline.yaml --force

echo "=== cobaya chromatic stub smoke ==="
cobaya-run reproducibility/bayesian/cobaya_chromatic_stub.yaml --force

echo "Done. Chains under reproducibility/bayesian/chains/"
