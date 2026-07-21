#!/usr/bin/env bash
# Run Phase D after install_phase_d.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
export PYTHONPATH="$ROOT/reproducibility/bayesian:${PYTHONPATH:-}"
if [[ -x "$ROOT/.venv/bin/cobaya-run" ]]; then
  export PATH="$ROOT/.venv/bin:$PATH"
fi

MODE="${1:-lcdm}"  # lcdm | chromatic | both

run_one() {
  local yaml="$1"
  echo "=== cobaya-run $yaml ==="
  cobaya-run "$yaml" --force
}

case "$MODE" in
  lcdm)
    run_one reproducibility/bayesian/cobaya_phase_d_planck_lcdm.yaml
    ;;
  chromatic)
    run_one reproducibility/bayesian/cobaya_phase_d_planck_chromatic.yaml
    ;;
  both)
    run_one reproducibility/bayesian/cobaya_phase_d_planck_lcdm.yaml
    run_one reproducibility/bayesian/cobaya_phase_d_planck_chromatic.yaml
    ;;
  *)
    echo "Usage: $0 [lcdm|chromatic|both]"
    exit 1
    ;;
esac

echo "Chains -> reproducibility/bayesian/chains/phase_d_*"
