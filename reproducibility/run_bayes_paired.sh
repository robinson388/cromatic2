#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
export PANTHEON_DATA_DIR="${PANTHEON_DATA_DIR:-/mnt/c/Users/robin/Downloads/gravedad3c/reproducibility/data}"
export SEED="${SEED:-42}"
export NLIVE="${NLIVE:-600}"
export S_MIN="${S_MIN:--5e-4}"
export S_MAX="${S_MAX:-5e-4}"
echo "=== bayes_paired_layer (Phase A) ==="
python3 -u scripts/bayes_paired_layer.py
echo "Done -> data/evidence/bayes_paired_layer.json"
