#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

PYTHON="${PYTHON:-python3}"
FULL_AUDIT="${1:-}"

echo "[1/6] Auditing certificate archive invariants & cold-verification provenance..."
if [ "$FULL_AUDIT" = "--full-archive-audit" ]; then
  "$PYTHON" scripts/audit_certificate_invariants.py
else
  "$PYTHON" scripts/audit_certificate_invariants.py --verify-existing-json
fi

echo "[2/6] Rebuilding verified_metrics.json (incl. exact rational Bernstein LP certification)..."
"$PYTHON" scripts/build_verified_metrics.py

echo "[3/6] Regenerating Figures 1-3 and 3 LaTeX tables..."
"$PYTHON" scripts/generate_tables_and_figs.py

echo "[4/6] Compiling manuscript.pdf (pdflatex -> bibtex -> 3x pdflatex)..."
(
  cd paper
  pdflatex -interaction=nonstopmode manuscript.tex >/dev/null
  bibtex manuscript >/dev/null
  pdflatex -interaction=nonstopmode manuscript.tex >/dev/null
  pdflatex -interaction=nonstopmode manuscript.tex >/dev/null
  pdflatex -interaction=nonstopmode manuscript.tex >/dev/null
  if grep -E "Overfull \\\\hbox|Warning|Undefined control|! " manuscript.log; then
    echo "ERROR: LaTeX log has warnings or overfull boxes!"
    exit 1
  fi
  rm -f manuscript.aux manuscript.log manuscript.out manuscript.blg
)

MUTANT_COUNT=$("$PYTHON" -c "import re, pathlib; print(len(re.findall(r'\(\"M\d+_', pathlib.Path('scripts/verify_paper_numbers.py').read_text())))")
echo "[5/6] Running multi-surface structural, semantic & ${MUTANT_COUNT}-mutant verification (normal, -O, and -OO)..."
"$PYTHON" scripts/verify_paper_numbers.py --run-mutants
"$PYTHON" -O scripts/verify_paper_numbers.py --run-mutants
"$PYTHON" -OO scripts/verify_paper_numbers.py --run-mutants

echo "[6/6] Verifying SHA-256 manifest, PDF streams, Git history, zero-leak hygiene, and /tmp tarball build..."
if [ "$FULL_AUDIT" = "--full-archive-audit" ] || [ -f "release_assets/proof_a6_cos13_33.tgz" ]; then
  "$PYTHON" scripts/check_manifest.py --verify --require-assets
else
  "$PYTHON" scripts/check_manifest.py --verify
fi

echo "ALL REPRODUCE CHECKS PASSED!"
