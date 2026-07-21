#!/usr/bin/env bash
# Cluster bootstrap + leave-one-CID jackknife for Pantheon+ paired Δμ–Δλ
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

export PANTHEON_DATA_DIR="${PANTHEON_DATA_DIR:-/mnt/c/Users/robin/Downloads/gravedad3c/reproducibility/data}"
export N_BOOT="${N_BOOT:-2000}"
export N_PERM="${N_PERM:-2000}"
export SEED="${SEED:-42}"

echo "=== selection_bootstrap_pairs ==="
echo "PANTHEON_DATA_DIR=$PANTHEON_DATA_DIR  N_BOOT=$N_BOOT  N_PERM=$N_PERM"
python3 -u scripts/selection_bootstrap_pairs.py
echo "Done. JSON -> data/evidence/selection_bootstrap.json"
