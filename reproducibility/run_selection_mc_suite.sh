#!/usr/bin/env bash
# Extended MC suite: high-N perm/boot, noise inflate, Type-I null populations
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

export PANTHEON_DATA_DIR="${PANTHEON_DATA_DIR:-/mnt/c/Users/robin/Downloads/gravedad3c/reproducibility/data}"
export N_BOOT="${N_BOOT:-10000}"
export N_PERM="${N_PERM:-10000}"
export N_NULL="${N_NULL:-5000}"
export SEED="${SEED:-42}"
export NOISE_FACTORS="${NOISE_FACTORS:-1.0,1.1,1.2}"

echo "=== selection_mc_suite ==="
echo "PANTHEON_DATA_DIR=$PANTHEON_DATA_DIR"
echo "N_BOOT=$N_BOOT N_PERM=$N_PERM N_NULL=$N_NULL SEED=$SEED"
echo "NOISE_FACTORS=$NOISE_FACTORS"
python3 -u scripts/selection_mc_suite.py
echo "Done -> data/evidence/selection_mc_suite.json"
