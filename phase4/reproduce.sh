#!/usr/bin/env bash
# Run from the repository root with the phase 4 environment active.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
destination=$(mktemp -d)
printf 'Copy for reproduction: %s\n' "$destination"
cp -R phase2 phase3 phase4 requirements.txt "$destination/"
cd "$destination"
# Preserve even the copied measurements. Never overwrite the originals.
mv phase4/results phase4/archived
mkdir phase4/results
python -m phase4.run
python -m phase4.repeat
python -m phase4.staged
python -m phase4.audit
python -m phase4.analyze
python -m phase4.sensitivity
python -m phase4.export
python -m phase4.tables
python -m unittest -v phase4.test_cost
