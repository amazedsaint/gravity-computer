#!/bin/bash
# Optional nonlinear replay. Redirect standard output to a fresh file.
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export SOLVER_DIR="$work"
src=experiments/localized
if [[ "${RUN_CUDA:-0}" = 1 ]]; then
  "${NVCC:-nvcc}" -std=c++17 -O3 -arch="${ARCH:-native}" -Xcompiler=-fPIC -shared "$src/harmonic.cu" -o "$work/harmonic.so"
else
  export OMP_NUM_THREADS="${OMP_NUM_THREADS:-2}"
  g++ -x c++ -std=c++17 -O3 -ffp-contract=off -fopenmp -fPIC -shared "$src/harmonic.cu" -o "$work/harmonic.so"
fi
python3 -u "$src/kasner.py"
run_rows() {
  python3 -u "$src/evolution.py" "$@"
}
run_rows --n 6 8 12 16
run_rows --n 8 --aligned
run_rows --n 8 --margin 1
run_rows --n 8 --nested
run_rows --n 12 --epsilon 0.1
run_rows --n 12 --nested
run_rows --n 12 --epsilon 3
run_rows --n 8 12 --adaptive
