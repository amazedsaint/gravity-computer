#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
: "${SOLVER_DIR:?export SOLVER_DIR containing harmonic.so}"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$1"
out=$1
run_case() {
    local tag=$1
    shift
    echo "$tag"
    python3 experiments/localized/pump.py "$@" > "$out/$tag.tmp"
    mv "$out/$tag.tmp" "$out/$tag.json"
}
for n in 8 12; do
    run_case base$n --n "$n"
    run_case plus$n --n "$n" --pump 1
    run_case minus$n --n "$n" --pump -1
    run_case weak$n --n "$n" --pump 1 --eps .005
    run_case dark$n --n "$n" --pump 1 --erase
done
run_case bright8 --polar D --pump 1
run_case brightOnly8 --polar D --pump 1 --erase
run_case strong8 --pump 3
run_case reverse8 --pump -3
run_case halfstep8 --pump 1 --cfl .16
run_case wider8 --pump 1 --margin 1
run_case plus16 --n 16 --pump 1
run_case lateBase8 --late --margin 1
run_case latePlus8 --late --margin 1 --pump 1
run_case latePlus12 --late --margin 1 --pump 1 --n 12
run_case base16 --n 16
echo complete
