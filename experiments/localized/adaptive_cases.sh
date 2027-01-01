#!/bin/bash
# Reproduce the signed runs, single-word screen and numerical controls.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
: "${SOLVER_DIR:?set SOLVER_DIR to the directory containing harmonic.so}"
test ! -e "$1" || { echo "Choose a fresh output directory" >&2; exit 1; }
for n in 16 24 32; do
    python3 experiments/localized/adaptive.py "$n" 2500 "$1/a$n" --rows 4 --intervals 8
done
for n in 16 24 32; do
    for p in 1500 2000 3000 10 1000; do
        python3 experiments/localized/adaptive.py "$n" "$p" "$1/p${p}_$n" --intervals 8
    done
done
python3 experiments/localized/adaptive.py 32 2500 "$1/fixed" --intervals 8 --fixed
python3 experiments/localized/adaptive.py 32 2500 "$1/short" --intervals 8 --cfl .12
python3 experiments/localized/adaptive.py 40 2500 "$1/a40" --intervals 8
python3 experiments/localized/adaptive.py 32 2500 "$1/erased" --intervals 4 --eps 0
python3 experiments/localized/adaptive.py 32 2500 "$1/dense" --intervals 16 --cadence 64
python3 experiments/localized/adaptive.py 48 2500 "$1/a48" --intervals 1
for n in 24 40 48; do
    python3 experiments/localized/adaptive.py "$n" 2500 "$1/fine$n" --intervals 4 --cadence 64
done
python3 experiments/localized/analyze_adaptive.py "$1"/* > "$1/summary.json"
