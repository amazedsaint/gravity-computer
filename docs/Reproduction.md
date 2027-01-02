# Reproducing the results

Start at the repository root. For a quick sanity check, run the adder with Python 3.10 or newer. It uses only the standard library.

```bash
python3 -m examples.add 5 3
```

Expect `101 + 011 = 1000`, with 53 NAND gates and 42 paid pulses. This checks the circuit under its specified interaction rule. Whether gravity supplies that interaction is a separate question.

## Which calculation should I run?

| To check | Run from the repository root | Compare with |
|---|---|---|
| Final four-bit records and the discrete schedule | `python3 -m unittest discover -s tests -p test_carry.py` | [512 recorded outcomes](../results/carry.csv) |
| Moving masses, force controls and time-step refinement | `python3 experiments/carry.py` | [Run summary](../results/carry.txt) |
| Gain required for two wave outputs | `python3 experiments/action.py` | [Canonical examples](../results/action.txt) |
| Free optical range, stress waves and optical pressure | `python3 experiments/bar.py` | [Mirror readings](../results/bar.txt) |
| The standard-library Lean proofs and dependencies | `python3 tools/check_proofs.py` | [CPU log](../results/verification.txt) |

Choose a path through the experiments. The force calculations use measurements in metres, seconds and radians. The vacuum calculations start with mode amplitudes and assume the stated normalization. A passing result in one path does not substitute for a missing physical element in another.

* [Moving masses](#moving-masses) — Start with a force, test a loaded fork and follow a carry through the adder.
* [Radiation](#radiation) — Separate the mixed signal, test the pump, then inspect the outgoing fields.
* [Powered receivers](#powered-receivers) — Compare optical travel, mirror motion and the restored output.
* [Full replay](#cpu-experiments-in-docker) — Build the verification image or inspect the [recorded run](../results/verification.txt).

## Moving masses

The basic calculation is the torque on one balance. If its sign is wrong, a correct adder display cannot validate the mechanism. Check the force sums, the controlled motion and finally the retained arithmetic record.

### Gravity between powered cells

The [torsion construction](Torsion.md) gives the assumptions, error bound and bench test. Install NumPy and SciPy for the numerical experiments. The [clock and circuit record](../results/torsion.txt) separates the coupled exchange from Boolean replay of the adders. The [independent force solver](../results/torsion_check.txt) checks 80 writes and two failing controls. Open the [seven-rotor experiment](../examples/torsion.html) in a browser to vary the input word and settling time. The [damping record](../results/damping.txt) includes simultaneous errors, two integration steps and excessive damping as a control.

~~~sh
python3 experiments/torsion.py
python3 experiments/torsion_check.py
python3 experiments/damping.py
OPENBLAS_NUM_THREADS=1 python3 experiments/damping_check.py
python3 -m unittest discover -s tests -p test_torsion.py
lean formal/Torsion.lean
~~~

### From a single wheel to two loaded children

The [eight-tip wheel](Balanced.md) must hold its position while other wheels move. Check the force bounds before interpreting the simulated truth table. Then try an electrical imitation with the same signs. The latter can produce the desired bits without gravity.

~~~sh
python3 experiments/balance_bounds.py
OPENBLAS_NUM_THREADS=1 python3 experiments/balanced.py
OPENBLAS_NUM_THREADS=1 python3 experiments/controls.py
python3 -m unittest discover -s tests -p test_balanced.py
python3 -m unittest discover -s tests -p test_attribution.py
lean formal/Balanced.lean
lean formal/Attribution.lean
~~~

Compare the [force certificate](../results/balance_bounds.txt), [mechanical writes](../results/balanced.txt) and [electrical controls](../results/controls.txt). The [bench protocol](Controls.md) predicts which changes should remain visible under hidden mass reversal.

### Frame reaction and thermal motion

A real mount can transmit torque to the next receiver. The [moving-frame simulation](Yaw.md) compares a direct reading with a differential reference. The [thermal calculation](Thermal.md) adds random angular motion. Use the same Brownian paths across all three resolutions. The supplied simulation fixes the seed at 741.

~~~sh
python3 experiments/yaw_bounds.py
OPENBLAS_NUM_THREADS=1 python3 experiments/yaw.py
python3 experiments/thermal_bounds.py
OPENBLAS_NUM_THREADS=1 python3 experiments/thermal.py
~~~

Check the [two mechanical solvers](../results/yaw.txt), [angular margins](../results/yaw_bounds.txt), [thermal refinements](../results/thermal.txt) and [rational threshold](../results/thermal_bounds.txt). The calculated probability concerns thermal excursions under a specified noise model. The simulation cannot measure a rare probability from 16 paths.

### The four-bit carry

The [carry calculation](Carry.md) uses NumPy, SciPy and a C++17 compiler. The CPU suite checks all settled four-bit cases, all two-bit trajectories, selected four-bit refinements, controls and the [full trajectory records](../results/carry.csv). Regenerating all 512 trajectories uses three worker processes and takes several minutes. [Explore the line offline](../examples/carry.html).

~~~sh
python3 experiments/carry.py
python3 experiments/carry.py --full > carry-replay.csv
python3 -m unittest discover -s tests -p test_carry.py
lean formal/Carry.lean
~~~

The full run takes the clock schedule as input. The [solver](../experiments/carry.cpp) propagates angles and capacitor voltages. The [driver](../experiments/carry.py) checks every write against the discrete oracle, then writes one summary row per trajectory. The browser uses a separate settled approximation. To verify a regenerated table independently of its row order, run this from the same directory.

~~~python
import csv

def records(path):
    with open(path, newline="") as source:
        rows = list(csv.DictReader(source))
    result = {(int(r["a"]), int(r["b"]), int(r["cin"])): r for r in rows}
    assert len(result) == len(rows) == 512
    assert len({r["final_labels"] for r in rows}) == 512
    for key, r in result.items():
        q = r["final_labels"]
        assert len(q) == 35 and set(q) <= {"0", "1"}
        assert q[1:33:8] == q[2:34:8]
        value = sum(int(q[1+8*j]) << j for j in range(5))
        assert value == sum(key) == int(r["sum"])
        assert float(r["read_over_bias"]) > 0.99
        assert float(r["write_error_rad"]) < 0.0001
    return {k: r["final_labels"] for k, r in result.items()}

assert records("carry-replay.csv") == records("results/carry.csv")
~~~

This comparison checks all discrete labels and the displayed arithmetic with tolerances for sampled angles. Small floating-point differences in energies and residuals can depend on the compiler and math library.

## Radiation

Start by testing whether the measured fields depend jointly on the inputs. Erasing a launch or a channel is a control that can expose an unintended signal path. A carrier or polarization match becomes useful only if enough of that field reaches a child in time.

### Reading fields and computing with waves

The [port experiment](PortModes.md) retains three contrast vectors through their Gram matrix, along with spatial moments of the measured fields. Run `python3 tools/wave_audit.py` to refit two filters on four pump-off rows and evaluate all remaining settings. The [reflection tests](VacuumLimits.md) and [jitter argument](JitterLimit.md) give two independent limits on robust restoration.

Run `python3 -m examples.parametric` for the coherent gate and adder. The [three-stage derivation](ExactSwitch.md) and [finite tolerance enclosure](Parametric.md) distinguish nominal cancellation from finite perturbation control. The default suite runs the certificate with Python assertions enabled and checks an independent SciPy integration. The [finite pulses](Pulses.md), [arithmetic tests](WaveArithmetic.md) and [edge integration](Edges.md) use whole waveforms. A longer four-bit calculation with disturbances is available through `python3 experiments/parametric/arithmetic.py --full`.

### Resonant spectral relay

For the [complete protocol](RelayTest.md) run the following commands in order. They check the local Einstein coefficient, compare a second curvature calculation, test the bridge schedule, enclose the derivative of the vector gate and run the spectral forks. The SDK's optional relay dependency is NumPy. The [continuum bound](Relay.md) concerns an ideal transfer. The CPU and [optional GPU comparison](RelayTest.md#reproduce) use a finite window with different parameters.

~~~bash
export OPENBLAS_NUM_THREADS=1
python3 experiments/resonance/quartic.py
python3 experiments/resonance/check_riemann.py
python3 -m examples.bridge
python3 experiments/relay/vector_bound.py
python3 experiments/relay/fork.py --refine
python3 experiments/relay/two_modes.py
~~~

### Vacuum focusing and two-port tests

For the [displaced pulses](Delayed.md#reproduce), run `python3 tools/delay_audit.py --full` to recompute the Fourier calibration through 48 cells per unit and audit the 128 measured evolutions. The default suite recomputes the smaller grids. The [equation checks](EquationsAudit.md) contract the Ricci tensor independently of the evolution kernel and test the spatial constraints. Use the [raw replay commands](Delayed.md#reproduce) to regenerate the sampled fields and repeat the half-turn check. The [timing SDK](TimingSDK.md) gives the assumptions behind the arrival estimates.

For the [adaptive study](Adaptive.md#reproduce) run `python3 tools/adaptive_audit.py`. The default checks include the [horizon tests](Horizon.md), [null ray controls](Rays.md), mesh and ADM speed checks, and the [conditional travel SDK](CausalSDK.md). The archive holds diagnostics. Regenerate field crops with the separate evolution driver.

The [uniform-grid protocol](Pilot.md) includes raw data collection commands. Run `python3 tools/critical_audit.py` for the numerical record and `python3 experiments/localized/check_focus.py` for the flat and Schwarzschild expansion tests. The [critical SDK](CriticalSDK.md) illustrates matched grid comparisons and the [operating interval proof](OperatingWindow.md).

### Strong fields and complex envelopes

Run `python3 experiments/localized/strong_pump.py` to regenerate the [initial data table](../results/strong_pump.txt). Run `python3 experiments/localized/directional.py` for the angular refinement. The routine verification command `python3 experiments/localized/check_strong.py` checks this table and solves four small cases. Run `python3 -m examples.screen` to compare [two ports](Diagnostics.md) and `python3 -m examples.coherent` for the [complex tolerance experiment](Coherent.md). These commands and the [reversible tree](PumpedSDK.md) are included in the CPU suite.

### Auxiliary wave tests

The default suite checks the [75 pump evolutions](Pump.md) from saved statistics and runs the [separate mode model](../examples/pumped.py). To repeat the underlying harmonic solves follow [the pump instructions](Pump.md#reproduce).

### Two-polarization tests

The default build audits 112 additional nonlinear runs. The numerical solves themselves run separately. The [receiver procedure](Receiver.md#reproduction) contains CPU and CUDA commands to regenerate both tables. For the quantitative checks follow [the two meshes](QuadraticCheck.md) and the [exact one-source expansion](SingleSource.md).

The [interval enclosure](SelfCertificate.md#reproduce-the-bound) needs x86-64 with SSE4.1. On that platform it can also run offline inside the image.

~~~bash
docker run --rm --network none -e OMP_NUM_THREADS=2 gravity-replay python3 experiments/localized/self_certificate.py
~~~

### Reproduce the gravity converter

Start with the [experiment guide](Conversion.md). You can check the existence of both pulse settings with standard Python alone. Install the transport dependencies to evolve the rays, compare waveforms and check the tensor equations independently.

~~~sh
python3 experiments/transport/certificate.py
python3 -m pip install '.[transport]'
python3 experiments/transport/scan.py
python3 experiments/transport/spin.py
~~~

The default CPU procedure includes these three checks. For the full [strength sweep](Conversion.md#repeat-the-strength-sweep) on a CPU, also run `python3 experiments/transport/cpu_grid.py`. It recomputes 330,760 trials and checks the [archived grid summaries](../results/transport_gpu.txt) at both resolutions. The optional CUDA version computes both pulses together in each trial.

### Check tilted carriers and diffraction

After installing the transport dependencies run the [carrier and aperture experiments](Reversal.md) and the [voltage simulation](Tabletop.md). The first command uses rational arithmetic. The others require NumPy and SciPy.

~~~sh
python3 experiments/transport/reversal_certificate.py
python3 experiments/transport/reversal.py
python3 experiments/transport/mode.py
python3 experiments/tabletop.py
python3 -m unittest discover -s tests -p test_reversal.py
lean formal/Reversal.lean
~~~

### Retarded radiation and two receiving interactions

The [finite-delay sampler](../results/retarded.txt) includes both the principal value and regular terms at one width of separation. For [near-forward scattering](Forward.md), check the [integer enclosures](../results/forward.txt), [linearized Ricci calculation](../results/spin_pp.txt) and [diffraction controls](../results/paths.txt). The [phase readout](PhaseReadout.md) uses prescribed null dust. Lean checks polynomial identities, with separate analytic arguments for propagation and the discrimination bound.

For the [unit-frequency cubic route](Cubic.md) replay [exact scattering](../results/cubic_exact.txt), [Gaussian and finite-width controls](../results/cubic_packets.txt) and the [electronic analog](../results/mixer.txt). The finite-width control integrates the difference between retarded and advanced responses. The [analytic bound](CubicBound.md) treats the complete retarded mixed term. Lean checks the indicated algebraic identities only.

For [fixed-energy transfer](EnergyBounds.md), the integer inequalities in [energy.txt](../results/energy.txt) use the screen enclosure in packet_support.txt. The [delay calculation](../results/delay.txt) checks the limiting Gaussian formulas, off-shell tensor composition and SI conversions. The [extra cone certificate](../results/cones.txt) encloses the three-input and five-input tensors. The independent numerical control uses both the full seven-input recursion and the TT reduction. EnergyBounds.lean verifies finite algebra.

Read [the packet assumptions](FinitePackets.md) before interpreting the amplitudes. These commands test the local polarization table, enclose the spectral supports and transfer bounds, and compare the seven-input symbol against the contribution carried by the parent pole.

~~~sh
python3 experiments/resonance/equal_exact.py
python3 experiments/resonance/support.py
python3 experiments/resonance/packet.py
python3 -m unittest discover -s tests -p test_radiation.py
lean formal/Radiation.lean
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
python3 -m unittest discover -s tests -p test_cones.py
lean formal/EnergyBounds.lean
lean formal/Cubic.lean
lean formal/Forward.lean
~~~

### Measuring a twist and transferring a wave

For [thermal motion](#frame-reaction-and-thermal-motion) the disturbance changes the measured twist. Here a phase rate changes the energy exchanged between waves. First check whether a linear converter preserves wave action. Then reproduce the nonlinear example with unequal, depleting pumps.

~~~sh
python3 experiments/action.py
python3 -m unittest discover -s tests -p test_action.py
lean formal/Action.lean
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/exchange.py
python3 experiments/resonance/exchange_bounds.py
python3 experiments/resonance/detuning_bounds.py
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/detuned.py
python3 -m unittest discover -s tests -p test_reference.py
python3 -m unittest discover -s tests -p test_robustness.py
lean formal/Reference.lean
lean formal/Detuning.lean
~~~

The [linear action bound](Action.md) and [nonlinear exchange](Exchange.md) use different hypotheses. Compare the [exact vertices](../results/exchange.txt) and [unshifted enclosure](../results/exchange_bounds.txt) with the [energy limits and corrected interval](../results/detuning_bounds.txt) and the [duration and shift controls](../results/detuned.txt). The [frequency analysis](Detuning.md) gives the derivation. Open the [offline experiment](../examples/stability.html) to vary the seed and offsets.

~~~sh
python3 experiments/readout.py
python3 experiments/resonance/handoff.py
python3 -m unittest discover -s tests -p test_handoff.py
lean formal/Handoff.lean
python3 experiments/beam_swap.py
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/packet_link.py
python3 -m unittest discover -s tests -p test_window.py
lean formal/Window.lean
lean formal/Shape.lean
lean formal/Budget.lean
OPENBLAS_NUM_THREADS=1 python3 experiments/budget.py
python3 experiments/sampling.py
lean formal/Diffraction.lean
OPENBLAS_NUM_THREADS=1 python3 experiments/diffraction.py
python3 experiments/shutter.py
lean formal/Crossings.lean
python3 experiments/resonance/two_crossings.py
OPENBLAS_NUM_THREADS=1 python3 experiments/speed.py
lean formal/Transfer.lean
python3 experiments/resonance/transfer.py
python3 experiments/line_bounds.py
OPENBLAS_NUM_THREADS=1 python3 experiments/line.py
lean formal/Bright.lean
python3 experiments/mount_bounds.py
OPENBLAS_NUM_THREADS=1 python3 experiments/mounts.py
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/bright.py
lean formal/Leveling.lean
OPENBLAS_NUM_THREADS=1 python3 experiments/leveling.py
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/passband.py
lean formal/Pilots.lean
OPENBLAS_NUM_THREADS=1 python3 experiments/suspension_check.py
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/pilots.py
lean formal/Receiver.lean
OPENBLAS_NUM_THREADS=1 python3 experiments/moving.py
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/collector.py
lean formal/Head.lean
OPENBLAS_NUM_THREADS=1 python3 experiments/head_check.py
OPENBLAS_NUM_THREADS=1 python3 experiments/resonance/array_check.py
OPENBLAS_NUM_THREADS=1 python3 experiments/pump_shape.py
python3 experiments/cross_read.py
python3 tools/shape_example.py
~~~

Use the [two-spot test](Readout.md) to compare the [quadrature, sign reversal and gravity control](../results/readout.txt). The [rotation experiment](Handoff.md) checks [exact channels and the transferred complex seeds](../results/handoff.txt). Open [What reaches the receiver?](../examples/handoff.html) offline to change detector gains, input phase, roll and angular support.

Compare the [four exposures](../results/beam_swap.txt) before and after limiting, then inspect the [packet quadratures](../results/packet_link.txt). Each quadrature row gives the setting, node count, real part, imaginary part, magnitude, difference between methods and change on refinement (zero on the first row). Each seed row gives the two incident magnitudes followed by four conditional outputs. The [optical exchange](BeamSwap.md) and [wave projection](PacketLink.md) have distinct assumptions. [Try their controls](../examples/window.html).

The [pump calculation](../results/pump_shape.txt) checks the 16 three-turn matrices and both parities of the six-step bound with fractions, then compares the analytic norm with a discretized integral. Each path row prints up to three leading arm labels, total depth, roll policy, minimum width, overlap and natural log of the norm ratio. The [simultaneous current calculation](../results/cross_read.txt) includes a deliberate sign reversal and gravity-off writes. Run `python3 tools/shape_example.py --write` to regenerate the numerical curves in the [offline experiment](../examples/shape.html), then run without the option to compare them with the SDK.

For the [loaded fork](Budget.md), check the two plane inventories, exact boundary ratios and independent ordered time integrals in the [record](../results/budget.txt). Each grid row then gives mesh sites per axis, steps, cube side, β, the two link norms, the four terminal norms and peak relative action drift. The [timing test](Sampling.md) compares exact ripple and latch bounds, point samples, a 47.95 second hold of a fixed mirror pair under repeated sampling and finite exposure quadrature. Inspect the [frequency controls](../results/sampling.txt) at and beside 100 Hz. Use the [offline controls](../examples/budget.html) to change the loads or sampling phase.

For the [wave equation](Diffraction.md) compare the exact fractions, cone normalization and single Einstein term with the [wave record](../results/diffraction.txt). The simulation rows list mesh size, steps, side, strength, two links, four terminals, negative-sign norm on the first link and both relative charge errors. The [exposure calculation](Shutter.md) checks the optimum against extreme powers, then computes the [conditional noise bound](../results/shutter.txt). The [two controls](../examples/diffraction.html) work offline.

For [two crossings](Crossings.md), verify both tables of tensor costs and the [exact coefficient](../results/two_crossings.txt). Each energy row gives fractional radius, number of time divisions on a path, coefficient, necessary combined energy for unity in joules and smaller gain bound at 2.862 × 10¹⁹ J. Compare the [moving mirror](Speed.md) calculation against the [speed record](../results/speed.txt). Its clocked rows give mechanical step, gravity multiplier, skew in µs, photon noise flag, sign errors, level misses, lowest signed voltage in latch units and largest sampled speed in µrad/s. The [offline experiment](../examples/crossings.html) varies pump allocation, skew and pointing.

The [forward quartet](../results/transfer.txt) gives the frequency difference, half-normalized vertex and their product. Each bandwidth row gives the [energy and amplitude ceilings](Transfer.md) and necessary unity energy in joules. For the [moving line](Line.md) check the [rational bounds](../results/line_bounds.txt) and [two additions](../results/line.txt). Trial columns are time step, gravity multiplier, skew in µs, photon flag, two operands, incoming carry, missed writes, wrong final labels, display, lowest signed h, maximum written error in radians and residual wheel peak in µrad. Sample columns give operands, incoming carry, write number, target bit, voltage in units of 51.7 mV and angle in radians. The random seeds are fixed. Step comparisons use paired increments and mean photocurrents. The solver needs NumPy, SciPy and a C++17 compiler.

For [linked mounts](Mounts.md), compare the [bounds](../results/mount_bounds.txt) and [trajectories](../results/mounts.txt). Trial columns are mount frequency and damping ratio in mechanical units, time step, gravity and photon flags, wrong signs, level misses, minimum signed voltage, peak written error in rad, peak sampled mount yaw in rad and peak sampled read speed in µrad/s. Word rows give A, B, U, V as four digits, then five signed voltages and five absolute wheel angles. For the [illuminated probe](Bright.md) the [angular intervals](../results/bright.txt) use integer endpoints in trillionths. SI rows show shift in metres, shift in inverse widths, and bounds relative to the probe and pump difference.

The [alignment calculation](Leveling.md) prints [torque reserves](../results/leveling.txt) in pN m. Trial columns give tilt in µrad, mass transfer in mg, mutual force flag, step, wrong signs, missed levels, smallest signed voltage, peak angle error, mount yaw and sampled read speed. The control retains Earth weight. Compare the potential derivative, then change the tilt sign and remove the trim. The common rows rotate the entire nominal rail. They give tilt, spring factor (zero, correct or reversed), mutual force flag, then the same outputs from wrong signs onward with photon counts enabled.

The [filter calculation](Passband.md) prints an [interval and numerical checks](../results/passband.txt) for the total variation, angular integral and full-record average. SI columns give seconds, first null offset in Hz, the two relative bounds, their minimum and the corresponding upper bound in joules.

The [suspension run](Suspension.md) prints [intervals and sampled responses](../results/suspension.txt). Mesh rows give element count, both frequencies and largest error in Hz. Shake rows give Hz, nm of hub motion, µrad of tilt, pN m of torque and nrad of yaw. Frozen rows give correction sign, gravity flag, sign and level misses, minimum signed voltage, peak angle error, mount yaw and sampled read speed. They omit swing.

The [timing run](Arrival.md) prints [weight and exposure tests](../results/pilots.txt). The grid row gives count, maximum interpolation residual and two weight norms. Derivative rows give the step followed by fixed, central and four-pilot responses in units of target energy. The example ends with the predicted delay in ns.

The [moving mirror experiment](Moving.md) compiles the sphere forces with a C++17 compiler. Each [trial](../results/moving.txt) lists incidence in degrees, offset in µm, shake amplitude in nm, ordinary and read subdivisions per mechanical unit, intersite gravity and noise flags, quadrature panels, wrong signs, missed levels, latches below 10, minimum signed voltage, largest angle error in rad and sampled transverse component peaks in nm and µrad. Raised trials keep the columns and shift the nominal hit 4 mm to the side and 30 mm up. Word rows are ABUV, five signed voltages and five absolute angles. Isolated rows report maximum step in seconds, peaks, work, loss, stored energy and balance residual in pJ.

The [collector calculation](Collector.md) prints [exact fractions](../results/collector.txt) rounded outward in units of 10⁻¹⁵, radial roots, three planar squared singular values and their full sum, then the example fraction, radius in km and light time in seconds. The causal row uses the distance light travels in 5/18 s.

The [glass and bracket test](Head.md) prints [neutral intervals, torque bounds and trials](../results/head.txt). The model row gives glass and trim in mg, fiber length and clamp space in mm, stress in MPa and three bracket torques in pN m. Cubature rows compare each order with the preceding order starting from centroids. The centroid row compares order eight with centroids. Trial rows prefix imbalance and cycles per burst to the moving mirror columns. Refinement reports changes of signed voltage and angle.

For the [four pilots](Array.md), [disk rows](../results/array.txt) give scaled size, radius in km, three Gram entries, minimum energy lower bound and two error gain ceilings. Fit rows give size, radial nodes, Gram error, calibrated gain, maximum error without and with the delay correction and the naive leakage. Change rows compare successive calibrated Gram matrices.

## Powered receivers

The source, light and mirrors all respond to the gravitational disturbance. Compare the free and elastic responses before assigning a force to a powered gate.

~~~sh
python3 experiments/resonance/recoil_check.py
OPENBLAS_NUM_THREADS=1 python3 experiments/radar.py
OPENBLAS_NUM_THREADS=1 python3 experiments/bundle.py
python3 experiments/bar.py
~~~

Compare [absorber recoil](../results/recoil_check.txt), [radar length](../results/radar.txt), [source symmetry](../results/bundle.txt) and [elastic echoes](../results/bar.txt). Where forces or fields are assumed, test the corresponding readout separately.

### Verify the finite emitter and balanced optical outputs

The [source calculation](Emission.md) uses two independent clock integrals. The [clock record](../results/clock_check.txt) uses GE/c⁴ and reports incident phase. The [folded-path record](../results/emission.txt) uses four times that unit and reports delay. Its first two lines are rational bounds. The angular samples and mirror impulse quadrature are numerical controls. Open [the readout](../examples/emission.html) locally to test timing or bypass the phase shift.

~~~sh
python3 experiments/resonance/clock_check.py
python3 experiments/resonance/emission.py
python3 -m unittest discover -s tests -p test_emission.py
lean formal/Emission.lean
~~~

### A finite probe and two layers of pulsed gates

The [impulse calculation](Impulse.md) separates the assumed scalar screen from the mechanical dynamics. The [Gaussian record](../results/aperture_check.txt) compares Fourier propagation with quadrature. The [pulse record](../results/impulse.txt) includes rational bounds, force pulses, independent companion words and counterexamples. The adaptive solver test checks a driven cavity pair. Open [the interactive clock](../examples/impulse.html) locally to vary arrival time and frequency error.

~~~sh
python3 experiments/resonance/aperture_check.py
python3 experiments/resonance/impulse.py
python3 -m unittest discover -s tests -p test_impulse.py
lean formal/Impulse.lean
~~~

### Compare gravitational parity and powered resonators

[Schwarzschild scattering](Parity.md) has a frequency response. The [moving mirrors](Resonator.md) turn a signed input power into a change of detuning. The [parity record](../results/parity_scatter.txt) distinguishes rational bounds from finite-domain radial integration. The [resonator record](../results/resonator_gate.txt) distinguishes the steady error enclosure from a time evolution and hardware estimates.

~~~sh
python3 experiments/resonance/parity_scatter.py
python3 experiments/resonance/resonator_gate.py
python3 -m unittest discover -s tests -p test_resonator.py
lean formal/Resonator.lean
~~~

Open [the offline controls](../examples/resonator.html) to change the scaled frequency and the two gate inputs independently.

### Selective restoration

The [settling test](Settling.md) checks two signs, unequal time constants, a delayed return and two failure controls. Compare [the numerical record](../results/settling.txt) with the analytic inequalities.

~~~sh
python3 experiments/settling.py
python3 -m unittest discover -s tests -p test_settling.py
lean formal/Settling.lean
~~~

## CPU experiments in Docker

Build once on Linux x86-64 or ARM64, then run the tests offline. Rebuild after changing the source. The image contains a copy of the code.

```bash
docker build --tag gravity-replay .
docker run --rm --network none gravity-replay
```

The [Dockerfile](../Dockerfile) checks the SHA-256 digest of the Lean 4.34.1 archive for each architecture and checks the version against [lean-toolchain](../lean-toolchain). It installs NumPy 2.4.1 and SciPy 1.17.1 on Python 3.12. Allow several GB of disk space for the toolchain. The base image and Debian packages receive updates, so builds can differ in Python patch level and system libraries.

The default command runs [tools/check.sh](../tools/check.sh) as a non-root user. It compiles the numerical kernels in a temporary directory and removes them on exit. No external datasets or GPU are needed. The CPU suite checks the nonlinear update on a Kasner solution and audits the saved collision rows. To run the original 48 evolutions from scratch use the separate [collision procedure](Collision.md#reproduce-or-challenge-this-result). For the optional CUDA experiment, follow the [native build instructions](../Research.md#reproduce-the-research-checks) on a compatible host.

A successful run ends with `All requested tests passed.` Compare against the [recorded run](../results/verification.txt). Expect differences in timings and the last few floating-point digits. The tests check numerical tolerances. Two results are useful for interpreting the log.

- In the plane-wave test, the tuned receiver still answers 16 of 16 cases correctly after the proposed signal is erased. That score gives no evidence that the receiver needed this signal.
- In the localized experiment at eightfold compression and launch amplitude 0.1, the larger quadratic response has magnitude about 1.09e−8. The desired response is 0.05. The [calculation](Interaction.md) leaves the higher-order remainder open.

## Rebuild the publications

The [article](../paper/GravityComputer.pdf) contains the main argument. The [technical supplement](../paper/Supplement.pdf) gives the numbered derivations, parameter studies and full bibliography. Edit the matching TeX files and run `python3 tools/publication.py --build` with TeX Live. Each PDF records a fingerprint of its own source and included figures. The supplement’s numerical plots use the archived data and the [pump](../tools/critical_plot.py), [causal](../tools/adaptive_plot.py), [delay](../tools/delay_plot.py) and [optical](../tools/switch_plot.py) scripts.

## The illustrated bench experiment

The README, paper and technical supplement use the same [three image files](../paper/figures). The apparatus is a conceptual illustration. Use the dimensions in the [suspension and test-mass model](Head.md) for calculations. The optical and circuit diagrams are typeset with TikZ. To rebuild those two diagrams with TeX Live and Poppler, run from the checkout root

~~~sh
out=$(mktemp -d)
for plate in readout handoff
do
  pdflatex -halt-on-error -output-directory="$out" "paper/figures/$plate.tex"
  pdftoppm -singlefile -r 240 -png "$out/$plate.pdf" "paper/figures/$plate"
done
python3 tools/publication.py --build
~~~

The signed optical half-difference uses the local torque in pN m from the [head record](../results/head.txt) multiplied by 0.2, divided by 10⁻⁵ N m/rad and multiplied by twice the 0.05 m path, with SI conversion. The full separation is twice its magnitude. For the circuit diagram inspect the five final angles in the balanced 0110 word row.

## Independent verification

* Run `python3 tools/check_optical.py --fetch` for the [real analysis proof](Proof.md). Lean 4.34.1, Lake, Git and network access are needed for first installation. Subsequent checks use `python3 tools/check_optical.py`. The [report](../results/optical_proof.txt) lists all 29 dependencies by theorem. The ordinary CPU run separately checks the 643 standard-library statements.
* Run `python3 tools/check_pair_verdict.py` for the [joint receiver and reflection tests](PairVerdict.md). Supplying `--raw` with the saved pairs directory rechecks 30 measurements from individual field components.
* The default suite also runs the [sharper optical enclosure](IndependentBounds.md), [phase test](PhaseControl.md) and [gate-78 certificate](AdderCheck.md). Use `python3 experiments/parametric/independent_adder.py --full` to repeat all four-bit comparisons with the independent solver.
* The unit tests include the [occupation code](Occupation.md) and the [Newtonian target](NewtonianReadout.md). Run `python3 tools/check_sources.py --fetch` to verify the files cited in the [manuscript comparison](Sources.md) against the pinned hashes. This checks the identity of sources, leaving their external proofs as separate dependencies.

## Quick checks

The [verification workflow](../.github/workflows/verify.yml) builds the same image. It runs the reduced quadratic comparisons and the x86-64 interval certificate. It skips the full nonlinear evolutions. Run the checks separately with these commands.

```bash
docker run --rm --network none gravity-replay python3 -m unittest discover -s tests -v
docker run --rm --network none gravity-replay python3 tools/check_math.py
docker run --rm --network none gravity-replay python3 tools/check_proofs.py
```

The markup checker validates grouping. The separate page checker verifies every published expression and every equation image.

For every file matching `formal/*.lean`, the [proof checker](../tools/check_proofs.py) runs Lean and checks for a dependency report for each named theorem. Keep each declaration on a line beginning with `theorem` or `lemma`, inside a namespace matching the file name. Include one `#print axioms` command per theorem. The only allowed dependencies in those reports are `propext`, `Classical.choice` and `Quot.sound`. The audit checks this repository's source conventions. Lean verifies each statement under its stated assumptions. The continuum arguments and the numerical solvers require separate review.

## Equations on GitHub

The published pages work without a client-side equation renderer. Short expressions use Unicode with subscripts and superscripts. Display equations and more involved inline expressions are typeset with MathJax and saved as local PNG files at three times the display resolution. A light background keeps the equations legible on a dark page. The paper is the print version.

Edit the corresponding file ending in `.md.in` under [tools/math-source](../tools/math-source). Rebuild from the repository root with Node.js and Python 3.10 or newer.

~~~bash
deps=$(mktemp -d)
npm install --prefix "$deps" --ignore-scripts mathjax-full@3.2.2 @resvg/resvg-js@2.6.2
NODE_PATH="$deps/node_modules" python3 tools/math_pages.py --write
python3 tools/math_pages.py
python3 tools/check_math.py
~~~

The last two checks work offline from a checkout. Commit the sources with their generated pages, image manifest and images. To verify GitHub's HTML at a published commit, run `python3 tools/github_math.py` with GitHub CLI access.

## Test the installed package

The [SDK guide](../SDK.md) starts with an unsigned addition and two receiver controls. Run the [rounded examples](../results/sdk.txt) from the checkout with the transport dependencies installed.

~~~sh
python3 tools/sdk_examples.py
python3 -m unittest discover -s tests -p test_sdk.py
python3 -m pip wheel --no-deps --wheel-dir dist .
python3 tools/check_wheel.py dist/*.whl --numerical
~~~

Start with an empty wheel directory. The checker creates temporary environments outside the project. One installation loads the wheel without numerical dependencies. Another inherits NumPy and SciPy from the host. Both exercise the installed terminal command and the module entry point.

## Verify the published record

Run `python3 tools/publication.py` from the repository root. This checks local documentation links, proof and test inventories, selected numerical records and the source fingerprint in the paper. With a full TeX Live installation, `python3 tools/publication.py --build` compiles the paper twice and embeds the fingerprint of the TeX and figure inputs. Run `python3 tools/test_publication.py` to check that deliberately changing a detector sign, a child amplitude or an extra momentum match makes the audit fail. These checks cover selected claims. They cannot decide whether a physical interpretation is justified. Compare the assumptions and controls with the [evidence ledger](Program.md).

To prepare a GitHub release, use a clean checkout of a tested commit on the main branch. With setuptools, wheel, NumPy and SciPy installed, run `python3 tools/build_release.py ../release-assets` into an empty directory. It packages the Git tree, checks the paper, builds the wheel from the archived sources and tests both installation paths. Verify the recorded commit and run `sha256sum -c SHA256SUMS.txt` in the output directory. The tool does not publish anything. A release tag must identify the same commit as the assets, and the wheel version must agree with the tag. Keep release notes explicit about the difference between simulated measurements and physical hardware.

### Stage a tested release

The wheel, paper and source archive belong to one commit. Begin with a successful Verify run on the main branch. Prepare an empty GitHub release draft whose tag is the SDK version prefixed with v and whose target is the full commit ID. Run [Stage research release](../.github/workflows/stage.yml) manually on main or push the matching release tag. It checks the main commit, verification result and draft target before building. It attaches the package to the draft, downloads the files again and compares them byte for byte.

The job leaves publication to a separate action. Inspect the controls and the source identifier before publishing. A failed upload can leave a partial draft. Review its assets before retrying. The workflow refuses to replace existing files.
