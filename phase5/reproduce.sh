#!/usr/bin/env bash
# Run at repository root with the Python environment active.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mode=${1:-offline}
case "$mode" in offline|plans|chemistry|live) ;; *) echo "Choose offline, plans, chemistry or live"; exit 2 ;; esac
root=$(pwd)
dest=$(mktemp -d)
printf 'Working copy %s\n' "$dest"
cp -R phase2 phase3 phase4 phase5 "$dest/"
cd "$dest"
if [[ -n "${BO5_CACHE:-}" ]]; then
    cp -R "$BO5_CACHE" .cache
fi
if [[ "$mode" == chemistry ]]; then
    mv phase5/results/features.jsonl phase5/archived.jsonl
    python -m phase5.cohort
    python -m phase5.inputs
fi
if [[ "$mode" == plans || "$mode" == chemistry ]]; then
    python -m phase5.plans
fi
python -m phase5.bounds
if [[ "$mode" == chemistry ]]; then
    python -m phase5.evaluate --extract
    python -m phase5.geometry_audit
else
    python -m phase5.evaluate
fi
python -m phase5.exhaustive
python -m phase5.summary
python -m phase5.overhead
if [[ "$mode" == plans || "$mode" == chemistry ]]; then
    python -m phase5.constrained
fi
python -m phase5.time_audit
python -m unittest -v phase5.test_phase5
if [[ "$mode" == live ]]; then
    python -m phase5.physical --out "$dest/repeat/physical"
    python -m phase5.time_audit --source "$dest/repeat/physical"
fi
# Timing of predictors in features.jsonl varies by machine.
cd phase5/results
if [[ "$mode" == chemistry ]]; then
    grep -v ' features.jsonl$' "$root/phase5/results/SHA256SUMS" | sha256sum -c -
else
    sha256sum -c "$root/phase5/results/SHA256SUMS"
fi
