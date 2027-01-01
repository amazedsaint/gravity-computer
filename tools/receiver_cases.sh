#!/usr/bin/env bash
# Use the same executable for every experiment. Output one file per case.
set -euo pipefail
cd "$(dirname "$0")/.."
: "${SOLVER_DIR:?set SOLVER_DIR to a directory containing harmonic.so}"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out=$1
mkdir -p "$out"
run_case(){
    local name="$1"
    shift
    python3 -u experiments/localized/receiver.py "$name" "$@" > "$out/$name.csv"
}

if [[ "${2:-all}" = all ]]; then
    run_case cpucheck --n 4
    run_case base8 --n 8
    run_case base12 --n 12
    run_case dark12 --n 12 --eta 0
    run_case base16 --n 16
fi
run_case balanced12 --n 12 --theta .00285 --eta -.00019665
run_case timing8 --n 8 --times 1.75 1.875 1.90 1.935 1.95 1.96 1.97 1.98 1.99 2.00 2.04 2.10 2.25
run_case small8 --n 8 --eps .001
run_case medium8 --n 8 --eps .1
run_case large8 --n 8 --eps 1
run_case balanced8 --n 8 --theta .00285 --eta -.00019665
run_case wrong8 --n 8 --eta .0002
run_case left8 --n 8 --remove right
run_case right8 --n 8 --remove left
run_case jitter8 --n 8 --error 2e-6
run_case small12 --n 12 --eps .001
run_case timing12 --n 12 --times 1.75 1.875 1.90 1.935 1.95 1.96 1.97 1.98 1.99 2.00 2.04 2.10 2.25
run_case medium12 --n 12 --eps .1
run_case large12 --n 12 --eps 1
run_case halfstep12 --n 12 --cfl .16
run_case wider8 --n 8 --margin 1
run_case nested8 --n 8 --nested
run_case balanced16 --n 16 --theta .00285 --eta -.00019665
python3 tools/collect_receiver.py "$out"
