#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/experiments/modal:$PWD"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export SOLVER_DIR="$work"
python3 tools/math_pages.py
python3 tools/check_proofs.py
python3 tools/check_sources.py
python3 experiments/transport/certificate.py
python3 experiments/transport/spin.py
python3 experiments/transport/scan.py
python3 experiments/transport/reversal_certificate.py
python3 experiments/transport/reversal.py
python3 experiments/transport/mode.py
python3 experiments/tabletop.py
python3 experiments/settling.py
python3 -m examples.bridge
python3 experiments/resonance/quartic.py
python3 experiments/resonance/check_riemann.py
python3 experiments/resonance/equal_exact.py
python3 experiments/resonance/support.py
python3 experiments/resonance/packet.py
python3 experiments/resonance/energy.py
python3 experiments/resonance/delay.py
python3 experiments/resonance/cones.py
python3 experiments/resonance/cubic_exact.py
python3 experiments/resonance/cubic_packets.py
python3 experiments/resonance/mixer.py
python3 experiments/resonance/retarded.py
python3 experiments/resonance/forward.py
python3 experiments/resonance/spin_pp.py
python3 experiments/resonance/paths.py
python3 experiments/resonance/emission.py
python3 experiments/resonance/clock_check.py
python3 experiments/resonance/resonator_gate.py
python3 experiments/resonance/aperture_check.py
python3 experiments/resonance/impulse.py
python3 experiments/resonance/recoil_check.py
python3 experiments/torsion.py
python3 experiments/torsion_check.py
python3 experiments/damping.py
python3 experiments/damping_check.py
python3 experiments/controls.py
python3 experiments/radar.py
python3 experiments/balance_bounds.py
python3 experiments/balanced.py
python3 experiments/bundle.py
python3 experiments/carry.py
python3 experiments/bar.py
python3 experiments/action.py
python3 experiments/yaw_bounds.py
python3 experiments/yaw.py
python3 experiments/resonance/exchange.py
python3 experiments/resonance/exchange_bounds.py
python3 experiments/thermal_bounds.py
python3 experiments/thermal.py
python3 experiments/resonance/detuned.py
python3 experiments/resonance/detuning_bounds.py
python3 experiments/resonance/handoff.py
python3 experiments/readout.py
python3 experiments/resonance/packet_link.py
python3 experiments/beam_swap.py
python3 experiments/pump_shape.py
python3 experiments/cross_read.py
python3 experiments/budget.py
python3 experiments/sampling.py
python3 experiments/diffraction.py
python3 experiments/shutter.py
python3 experiments/resonance/two_crossings.py
python3 experiments/speed.py
python3 experiments/resonance/transfer.py
python3 experiments/line_bounds.py
python3 experiments/line.py
python3 experiments/mount_bounds.py
python3 experiments/mounts.py
python3 experiments/resonance/bright.py
python3 experiments/leveling.py
python3 experiments/resonance/passband.py
python3 experiments/suspension_check.py
python3 experiments/resonance/pilots.py
python3 experiments/moving.py
python3 experiments/resonance/collector.py
python3 experiments/head_check.py
python3 experiments/resonance/array_check.py
python3 tools/sdk_examples.py
python3 experiments/resonance/parity_scatter.py
python3 experiments/relay/vector_bound.py
python3 experiments/relay/fork.py --refine
python3 experiments/relay/two_modes.py
python3 experiments/localized/check_self_log.py < results/self_certificate.txt
python3 experiments/localized/linear_sign.py
python3 experiments/localized/all_widths.py
python3 tools/sign_certificate.py
python3 tools/collision_summary.py
python3 experiments/localized/null_geometry.py
python3 experiments/localized/scalar_gate.py
python3 tools/receiver_audit.py
python3 tools/perturb_audit.py
python3 tools/pump_audit.py
python3 -m examples.pumped
python3 -m examples.coherent
python3 -m examples.screen
python3 experiments/localized/check_strong.py
python3 experiments/localized/check_focus.py
python3 tools/critical_audit.py
python3 tools/adaptive_audit.py
python3 experiments/localized/check_equations.py
python3 experiments/localized/adm_residual.py
python3 experiments/localized/check_delayed.py
python3 tools/delay_audit.py
python3 experiments/localized/check_reflection.py
python3 -m examples.parametric
python3 experiments/parametric/certificate.py
python3 experiments/parametric/exact.py
python3 experiments/parametric/pulses.py
python3 experiments/parametric/arithmetic.py
python3 experiments/parametric/edges.py
python3 tools/check_pair_verdict.py
python3 experiments/parametric/phase_control.py
python3 experiments/parametric/independent_bounds.py
python3 experiments/parametric/certify_edge.py
python3 experiments/parametric/independent_adder.py
python3 experiments/localized/check_adaptive.py
python3 experiments/localized/check_rays.py
python3 experiments/localized/check_mots.py
python3 experiments/localized/single_source.py --cross-check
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
  "${NVCC:-nvcc}" -arch="${ARCH:-native}" -O3 experiments/transport/sweep.cu -o "$work/sweep"
  python3 experiments/transport/grid.py "$work/sweep"
  "$work/tree"
  "${NVCC:-nvcc}" -arch="${ARCH:-native}" -O3 experiments/relay/fork.cu -o "$work/fork"
  python3 experiments/relay/fork.py --gpu "$work/fork"
fi
python3 -u experiments/modal/modes.py
python3 -u experiments/radiation/news.py
python3 -u experiments/radiation/ports.py
python3 -u experiments/radiation/collar.py
python3 -u experiments/localized/constraints.py
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared experiments/localized/interaction.cpp -o "$work/interaction.so"
python3 -u experiments/localized/interaction.py
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared experiments/localized/quadratic_check.cpp -o "$work/quadratic_check.so"
python3 -u experiments/localized/quadratic_check.py
python3 -u experiments/localized/scaling.py
g++ -x c++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared experiments/localized/harmonic.cu -o "$work/harmonic.so"
python3 -u experiments/localized/kasner.py
python3 -u experiments/vacuum/aligned.py
python3 -u experiments/vacuum/experiment.py
python3 -u experiments/vacuum/identical.py
python3 tools/wave_audit.py
echo "All requested tests passed."
