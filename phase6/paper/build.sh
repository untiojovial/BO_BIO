#!/usr/bin/env bash
# Run from the repository root.
set -euo pipefail
python -m phase6.tables
cd phase6/paper
for file in main supplement resumen graphical; do
    for pass in 1 2; do
        pdflatex -interaction=nonstopmode -halt-on-error "$file.tex" > "$file.build.log" || { tail -25 "$file.build.log"; exit 1; }
    done
    if grep -E '^!|Overfull|undefined references' "$file.log"; then exit 1; fi
    pdfinfo "$file.pdf" | grep Pages
done
pdfunite resumen.pdf main.pdf supplement.pdf BO_BIO_informe_06.pdf
