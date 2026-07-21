#!/usr/bin/env bash
set -uo pipefail
cd /mnt/c/Users/robin/Downloads/cromatic2c
chmod +x reproducibility/bayesian/install_phase_d.sh reproducibility/bayesian/run_phase_d.sh
export PATH="$PWD/.venv/bin:$PATH"
echo "cobaya-install=$(command -v cobaya-install || echo MISSING)"
bash reproducibility/bayesian/install_phase_d.sh
ec=$?
echo "EXIT_CODE=$ec"
exit $ec