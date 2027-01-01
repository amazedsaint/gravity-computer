#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
: "${SOLVER_DIR:?set SOLVER_DIR to a directory containing harmonic.so}"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out=$1
mkdir -p "$out"
for kind in left both right; do
    for scale in 0.95 1.05; do
        x=1
        y=1
        if [[ "$kind" != right ]]; then x=$scale; fi
        if [[ "$kind" != left ]]; then y=$scale; fi
        python3 -u experiments/localized/receiver.py "$kind" --n 12 --theta .00285 --eta -.00019665 --widths 1 --sx "$x" --sy "$y" > "$out/$kind$scale.csv"
    done
done
awk 'FNR==1 && NR!=1 {next} 1' "$out"/{left,both,right}{0.95,1.05}.csv > "$out/perturb.csv"
