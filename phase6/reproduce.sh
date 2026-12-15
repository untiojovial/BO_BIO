#!/usr/bin/env bash
# Called from the project root, after activating the Python environment.
set -euo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mode=${1:-offline}
case "$mode" in offline|live|priors) ;; *) echo "Use offline, live or priors"; exit 2 ;; esac
dest=$(mktemp -d)
printf 'Reproduction output %s\n' "$dest"
(cd phase6/results && sha256sum -c SHA256SUMS)
if [[ "$mode" == live ]]; then
    # Fresh copy. Leave the source records and the frozen timing tables untouched.
    cp -R phase2 phase3 phase4 phase5 phase6 "$dest/"
    if [[ -n "${BO6_CACHE:-}" ]]; then cp -R "$BO6_CACHE" "$dest/.cache"; fi
    cd "$dest"
    mv phase6/results phase6/archived
    python -m phase6.reference
    python -m phase6.analysis --generate-priors
    python -m phase6.verify
    python -m phase6.live
    python -m phase6.secondary
    python -m phase6.diagnostics
    python -m phase6.precision
    exit 0
fi
if [[ "$mode" == priors ]]; then
    cp -R phase2 phase3 phase4 phase5 phase6 "$dest/"
    if [[ -n "${BO6_CACHE:-}" ]]; then cp -R "$BO6_CACHE" "$dest/.cache"; fi
    cd "$dest"
    python -m phase6.analysis --generate-priors --out "$dest"
    (cd phase6/results && sha256sum -c SHA256SUMS)
else
    python -m phase6.analysis --out "$dest"
fi
python -m phase6.verify --out "$dest"
python -m phase6.secondary --out "$dest"
python -m phase6.diagnostics --out "$dest"
python -m phase6.precision --out "$dest"
for table in phase6/results/*.csv; do
    cmp "$table" "$dest/$(basename "$table")"
done
python -m unittest -v phase6.test_phase6
