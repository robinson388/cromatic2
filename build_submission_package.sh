#!/usr/bin/env bash
# Build Zenodo + journal submission zip
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

OUT_NAME="cromatic2_zenodo_journal_v1.0"
STAGE="$ROOT/SUBMISSION_BUILD/$OUT_NAME"
ZIP_OUT="/mnt/c/Users/robin/Downloads/${OUT_NAME}.zip"
if [[ ! -d /mnt/c/Users/robin/Downloads ]]; then
  ZIP_OUT="$(cd .. && pwd)/${OUT_NAME}.zip"
fi

echo "=== Compiling PDF ==="
PUBLISH=1 bash "$ROOT/cromatic2c"

rm -rf "$ROOT/SUBMISSION_BUILD"
mkdir -p "$STAGE/figures" "$STAGE/scripts" "$STAGE/data/evidence" "$STAGE/submission"

cp -f "$ROOT/main.tex" "$STAGE/"
cp -f "$ROOT/README.md" "$STAGE/"
cp -f "$ROOT/cromatic2d.pdf" "$STAGE/cromatic2d.pdf"
cp -f "$ROOT/main.pdf" "$STAGE/main.pdf" 2>/dev/null || cp -f "$ROOT/cromatic2d.pdf" "$STAGE/main.pdf"
cp -f "$ROOT/figures/"*.png "$STAGE/figures/" 2>/dev/null || true
cp -f "$ROOT/figures/"*.json "$STAGE/figures/" 2>/dev/null || true
cp -f "$ROOT/scripts/"*.py "$STAGE/scripts/"
cp -f "$ROOT/data/"*.json "$STAGE/data/" 2>/dev/null || true
cp -f "$ROOT/data/"*.csv "$STAGE/data/" 2>/dev/null || true
cp -f "$ROOT/data/"*.txt "$STAGE/data/" 2>/dev/null || true
cp -f "$ROOT/data/"*.tsv "$STAGE/data/" 2>/dev/null || true
cp -f "$ROOT/data/evidence/"*.json "$STAGE/data/evidence/" 2>/dev/null || true
cp -f "$ROOT/SUBMISSION/COVER_LETTER.txt" "$STAGE/submission/"
cp -f "$ROOT/SUBMISSION/ZENODO_METADATA.md" "$STAGE/submission/"
cp -f "$ROOT/SUBMISSION/JOURNAL_CHECKLIST.md" "$STAGE/submission/"

cat > "$STAGE/MANIFEST.txt" <<EOF
cromatic2 — Zenodo + journal package v1.0
DOI: 10.5281/zenodo.21420473
https://doi.org/10.5281/zenodo.21420473
GitHub: https://github.com/robinson388/cromatic2
Built: $(date -u +%Y-%m-%dT%H:%MZ)

Contents:
  cromatic2d.pdf          compiled manuscript (latest)
  main.pdf                same compile
  main.tex                LaTeX source
  figures/                PNG figures (incl. Phase D + ellipse)
  scripts/                plotting / analysis scripts
  data/                   tables + data/evidence/*.json
  README.md               repository readme
  submission/             cover letter, Zenodo metadata, journal checklist
EOF

rm -f "$ZIP_OUT"
(
  cd "$ROOT/SUBMISSION_BUILD"
  if command -v zip >/dev/null 2>&1; then
    zip -r "$ZIP_OUT" "$OUT_NAME"
  else
    python3 - <<PY
import shutil
shutil.make_archive("${ZIP_OUT[:-4]}", "zip", "$ROOT/SUBMISSION_BUILD", "$OUT_NAME")
print("zipped via shutil")
PY
  fi
)

echo ""
echo "OK package:"
ls -lh "$ZIP_OUT" "$STAGE/cromatic2d.pdf"
echo "Stage: $STAGE"
