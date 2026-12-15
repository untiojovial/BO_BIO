#!/usr/bin/env bash
# Run from the repository root, in a disposable copy to preserve the evidence.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m phase2.freeze
python -m unittest -v
python -m phase3.bench
python -m phase3.recheck
python -m phase3.screen
python -m phase3.bayes
python -m phase3.frontier
python -m phase3.robust
python -m phase3.audit
python -m phase3.summarize
(
  cd phase3/paper
  for doc in main resumen
  do
    pdflatex -interaction=nonstopmode -halt-on-error "$doc.tex" > "$doc.build.log"
    pdflatex -interaction=nonstopmode -halt-on-error "$doc.tex" > "$doc.build.log"
  done
)
