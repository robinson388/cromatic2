#!/usr/bin/env bash
# Install Phase D packages: CAMB + Cobaya-native Planck 2018 likelihoods
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
PKG="$ROOT/reproducibility/bayesian/packages"
mkdir -p "$PKG" reproducibility/bayesian/chains

export PYTHONPATH="$ROOT/reproducibility/bayesian:${PYTHONPATH:-}"
# prefer local venv if present
if [[ -x "$ROOT/.venv/bin/cobaya-install" ]]; then
  export PATH="$ROOT/.venv/bin:$PATH"
fi

echo "=== pip install camb (wheel; avoids gfortran) ==="
python3 -m pip install -U camb

echo "=== cobaya-install Planck native likelihoods ==="
echo "packages_path=$PKG"
echo "This downloads several hundred MB; needs network."

cobaya-install \
  planck_2018_lowl.TT \
  planck_2018_highl_plik.TT_lite_native \
  planck_2018_lensing.native \
  --packages-path "$PKG" \
  --skip-global || cobaya-install \
  planck_2018_lowl.TT \
  planck_2018_highl_plik.TT_lite_native \
  planck_2018_lensing.native \
  -p "$PKG"

echo ""
echo "Install done. Next:"
echo "  export PYTHONPATH=\"$ROOT/reproducibility/bayesian:\$PYTHONPATH\""
echo "  cobaya-run reproducibility/bayesian/cobaya_phase_d_planck_lcdm.yaml"
echo "  cobaya-run reproducibility/bayesian/cobaya_phase_d_planck_chromatic.yaml"
echo ""
echo "Optional nested evidence later: PolyChord/Dynesty on the same YAMLs."
