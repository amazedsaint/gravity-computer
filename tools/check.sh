#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/experiments/modal:$PWD"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export SOLVER_DIR="$work"
if grep -En '\b(sorry|admit|axiom|native_decide)\b' formal/*.lean; then exit 1; fi
lean --version
for name in Transport History Interface Localized; do
  lean -j 2 "formal/$name.lean" | tee "$work/$name.log"
  test "$(grep -c "^'$name\." "$work/$name.log")" = "$(grep -c '^#print axioms' "formal/$name.lean")"
  if grep -Eq 'sorryAx|error:|declaration uses' "$work/$name.log"; then exit 1; fi
done
python3 -c 'import platform,numpy,scipy; print("Python",platform.python_version(),"numpy",numpy.__version__,"scipy",scipy.__version__)'
python3 -m unittest discover -s tests -v
for name in cascade xor half_adder add scaling spectral; do
  python3 -m "examples.$name"
done
g++ --version | head -1
for name in dark child complex; do
  g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared "experiments/vacuum/$name.cpp" -o "$work/$name.so"
done
if [[ "${RUN_CUDA:-0}" = 1 ]]; then
  "${NVCC:-nvcc}" -arch="${ARCH:-native}" -O3 experiments/modal/tree.cu -o "$work/tree"
  "$work/tree"
fi
python3 -u experiments/modal/modes.py
python3 -u experiments/radiation/news.py
python3 -u experiments/radiation/ports.py
python3 -u experiments/radiation/collar.py
python3 -u experiments/localized/constraints.py
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared experiments/localized/interaction.cpp -o "$work/interaction.so"
python3 -u experiments/localized/interaction.py
python3 -u experiments/vacuum/aligned.py
python3 -u experiments/vacuum/experiment.py
python3 -u experiments/vacuum/identical.py
echo "All requested tests passed."
