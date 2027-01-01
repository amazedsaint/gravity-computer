#!/usr/bin/env bash
# Run from the checkout with SOLVER_DIR pointing at a compiled harmonic.so.
set -euo pipefail
: "${SOLVER_DIR:?compile harmonic.so first}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
out=${1:?supply an output directory}
mkdir -p "$out"
src=experiments/localized
case "${2:-all}" in all|focus|refine|loaded|controls|ports|sensitivity) ;; *) echo "unknown experiment" >&2; exit 2 ;; esac
case "${2:-all}" in
  focus|all)
    for n in 16 24 32; do
      python3 "$src/focus.py" --n "$n" --pump 1 10 30 100 300 1000 3000 > "$out/focus$n.jsonl"
    done
    ;;
esac
case "${2:-all}" in
  refine|all)
    for n in 16 24 32; do
      python3 "$src/focus.py" --n "$n" --pump 1500 2000 2500 3000 --checkpoints 1 --rings 24 > "$out/refine$n.jsonl"
    done
    python3 "$src/focus.py" --n 32 --pump 3000 --checkpoints 1 --rings 48 > "$out/angle.jsonl"
    python3 "$src/focus.py" --n 32 --pump 3000 --checkpoints 1 --rings 48 --cfl .12 > "$out/smallstep.jsonl"
    python3 "$src/focus.py" --n 32 --pump 3000 --checkpoints 1 --rings 24 --side 4 > "$out/farther.jsonl"
    ;;
esac
case "${2:-all}" in
  ports|all)
    for p in 1 10; do
      tag=plus
      if [[ $p == 10 ]]; then tag=ten; fi
      for n in 8 12 16; do
        python3 "$src/pump.py" --n "$n" --pump "$p" > "$out/$tag$n.json"
      done
    done
    ;;
esac
case "${2:-all}" in
  controls|all)
    for n in 8 12 16; do
      python3 "$src/pump.py" --n "$n" --pump 10 --erase > "$out/erase$n.json"
    done
    ;;
esac
case "${2:-all}" in
  loaded|all)
    for n in 16 24 32; do
      python3 "$src/loaded.py" --n "$n" > "$out/loaded$n.json"
    done
    ;;
esac
case "${2:-all}" in
  sensitivity|all)
    for n in 8 12; do
      for p in 0 10; do
        for key in half slow wide; do
          case "$key" in
            half) opts=(--eps .005) ;;
            slow) opts=(--cfl .16) ;;
            wide) opts=(--margin 1) ;;
          esac
          python3 "$src/pump.py" --n "$n" --pump "$p" "${opts[@]}" > "$out/$key-$p-$n.json"
        done
      done
    done
    ;;
esac
