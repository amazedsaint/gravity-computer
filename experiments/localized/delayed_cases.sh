#!/usr/bin/env bash
# Use the same compiled harmonic solver for every phase and control.
set -euo pipefail
: "${SOLVER_DIR:?compile harmonic.so first}"
out=${1:?provide a fresh output path}
mkdir "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
src=experiments/localized
for n in 8 12 16; do
    for p in 3 0; do
        python3 "$src/delayed.py" "$out/m${p}_$n" "$n" "$p"
    done
    python3 "$src/weak_delay.py" "$n" .001 > "$out/weak$n.json"
done
python3 "$src/weak_delay.py" 12 .0005 > "$out/small.json"
python3 "$src/delayed.py" "$out/step" 8 3 --cfl .15
python3 "$src/delayed.py" "$out/wide" 8 3 --margin 1
python3 "$src/delayed.py" "$out/far" 12 3 --distance 1.5
python3 "$src/delayed.py" "$out/half" 12 3 --eps .005
python3 "$src/analyze_delay.py" "$out"/*/
python3 "$src/rotation.py" "$out"/*/ > "$out/rotation.json"
mkdir "$out/central"
for n in 16 24 32 40 48; do
    python3 "$src/adaptive.py" "$n" 2500 "$out/central/a$n" --intervals 1
done
python3 "$src/recheck.py" "$out/central" > "$out/central.json"
python3 tools/delay_audit.py --collect "$out" --save "$out/measurements.json"
