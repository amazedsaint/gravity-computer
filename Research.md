# What the calculations establish

**The powered model passes a five-write test. The physical test remains open.** In vacuum, the available bounds exclude specific ways of copying a signal. They leave active nonlinear devices undecided.

[Paper](paper/GravityComputer.pdf) · [Supplement with proofs and numerical methods](paper/Supplement.pdf) · [Bench protocol](docs/Head.md#an-experiment-before-a-powered-gate) · [Evidence and open tests](docs/Program.md) · [Interactive experiments](examples/README.md)

## Gravity as the link

A neighbour supplies a torque of about 97.23 pN m. A bias makes the net torque negative only for two ones. A powered drive turns that small signal into a source angle. [Follow one word](docs/Guide.md) to see why both output loads matter.

In the [common-frame simulation](docs/Yaw.md), what the detector measures changes the answer. Each row covers 80 writes.

| Readout | Misses | Interpretation |
|---|---:|---|
| Wheel relative to frame | 10 | Support motion enters the signal |
| Wheel minus matched reference | 0 | The common motion cancels |
| Differential read, gravity removed | 36 | The clock alone cannot deliver the words |
| Reference at 60% of the wheel rate | 16 | A mismatched reference leaves a residual |

The [loaded mirror calculation](docs/Head.md) adds 148.5088 mg of glass and changes the suspension point. At the central station one-sided support weights contribute −115.487 pN m. Balanced seats cancel the neutral tip torque. The conditional direct error is below 3.30 pN m. These results call for a [force attribution test](docs/Controls.md) before a powered demonstration.

### Which imperfections matter?

These are separate calculations with different imposed disturbances. Read across one row at a time.

| Measurement | Result and control |
|---|---|
| [Mount](docs/Mounts.md) and [levelling](docs/Leveling.md) | A 5 mHz test gives 0.087022 nrad leakage. Static alignment leaves 3.9725 pN m of reserve, or 1.2765 pN m with the specified common-tilt correction. |
| [Suspension](docs/Suspension.md) and [spot](docs/Moving.md) | A 1 nm drive can move the hub by 86.13 nm. With restricted tilt and incidence within 0.04° of normal the optical error stays below 8.42 nm. The raised beam at 0.004° has a separate 9.431 nm bound. |
| [Light power](docs/CrossRead.md) and [sampling](docs/Sampling.md) | Simultaneous currents give 12.828787 latch units. Specified gain drift gives −1.559888. Pairing samples changes −2.303923 to 12.830070. |
| [Shutters](docs/Shutter.md) and [motion](docs/Speed.md) | At 0.8 µs skew the box and tapered errors are 8.163199 and 8.081083 ppm. At 100 µs a burst gives −11.285577. The guarded moving read exceeds 10.41539. |

### What scales?

The [dedicated adder](docs/Carry.md) passes 512 fixed-support inputs and retains both operands and carry. The [moving line](docs/Line.md) passes 424 writes across two additions. Its conditional gap exceeds 0.7181 bias units, with estimated risk below 4.834 × 10⁻²¹ per four-bit addition under the specified thermal and counting model. Continuous probes consume 148.38 J per word. The [programmable schedule](results/torsion.txt) tests discrete routing. The mechanical line has yet to execute arbitrary programs.

## Gravity as the power supply

A fixed smooth response to two inputs of size ε has mixed contrast of order ε² when the mixed derivative is bounded. A restored signed NAND needs order ε. A stronger pump must change that scaling or work over a finite input range. [Weak launches](docs/WeakGate.md), [pump uncertainty](docs/JitterLimit.md) and [causal access](docs/Adaptive.md) place distinct restrictions on that strategy.

The [plane wave](docs/Conversion.md) produces frequency ratios 4/3 and 5/6 by redirecting prepared rays. [Changing the axis](docs/Reversal.md) can evade a common momentum constraint. For a linear map preserving [positive wave action](docs/Action.md), the weaker of two orthogonal outputs still gets at most 1/√2 of the input amplitude difference.

### Follow the emitted field

| Model | Result and qualification |
|---|---|
| [Ideal link](docs/Handoff.md) and [finite packet](docs/PacketLink.md) | A seed of 0.68 gives 0.67900260 and 0.67971446 at the ideal child inputs. In the prescribed packet test the overlap falls from 0.999820 to 0.233596 with distance. |
| [Repeated selection](docs/Shape.md) | Alternating rolls changes the minimum width after 64 choices of arm one from 0.088045 to 0.343393 pump radii. Even the best shape retains at most 0.789910 of its norm per two selections before the coupling factor. |
| [Loaded crossing](docs/Budget.md) | At drive 0.03 the first link norm rises from 0.052615 to 0.052823 under load. In the weaker regime μ ≤ 1/280 the terminal ratio is at most 252/650183 for the specified geometry. |
| [Diffraction](docs/Diffraction.md) | In the bounded cubic model each terminal retains at most 14/51 of the initial difference. A frozen-coupling run gives ratios from 5.9507 to 6.6007 in units of 10⁻⁹. A separate vacuum estimate bounds one cubic term below 2.526 × 10⁻³⁶. |
| [Two crossings](docs/Crossings.md) | For radius 0.001 the coefficient is 0.369234493875. At 900 Hz and 2.862 × 10¹⁹ J the weaker fifth-order gain is below 2.357 × 10⁻⁶³. Unity in those terms requires at least 5.895 × 10⁵⁰ J. |

### What can the receiver distinguish?

For the specified 900 Hz beams with fractional radius 0.002, [energy transfer](docs/Transfer.md) is below 1.447 × 10⁻³⁴ of probe energy in the selected interference term. The smaller cubic gain is below 3.995 × 10⁻²⁹, or 4.613 × 10⁻²⁹ relative to joint changes of both beams. A [finite filter](docs/Passband.md) gives bounds of 1.367 × 10⁻³¹ for one second and 6.721 × 10⁻²⁹ for arbitrary duration.

[Translating a pump](docs/Bright.md) gives an angular integral between 3.350900294161 and 3.350900294162. The smaller output change is below 1.248 × 10⁻²⁸ of the input change. With [timed exposures](docs/Arrival.md) the differential energy response is below 3.661 × 10⁻²⁹ of probe energy. Four resolved pilots interpolate the leading shift with error multiplier below 1.671.

A [flat collector](docs/Collector.md) needs radius above 883,338.61 km for half the specified pilot norm squared. A [joint fit](docs/Array.md) can use less. At scaled radius 0.15 the error gain ceilings for estimating amplitudes and affine delays are 85.79065902 and 136.86854445 respectively. An unknown launch offset still mimics a common delay.

## Other ways to test the physics

* [Finite emitters](docs/Emission.md), [free clocks](docs/Radar.md) and [elastic receivers](docs/Bar.md) test how motion of matter changes the measured signal.
* [Optical restoration](docs/ExactSwitch.md), [phase control](docs/PhaseControl.md) and the [tabletop circuit](docs/Tabletop.md) isolate the effect of a local power supply.
* [Polarization](docs/Helicity.md), [spectral branching](docs/RelayTest.md), [resonators](docs/Parity.md) and [perturbative scattering](docs/Resonance.md) explore alternative carriers.
* The [literature map](docs/Connections.md) and [source audit](docs/Sources.md) distinguish external results from assumptions used here.

## Run the research SDK

The [SDK](SDK.md) gives 22 commands with units and controls. Compare the [example outputs](results/sdk.txt) or open an [offline experiment](examples/README.md).

## Reproduce the research checks

Follow the [reproduction guide](docs/Reproduction.md) for the CPU replay, optional numerical experiments and formal proofs. The [CPU log](results/verification.txt) includes the failure controls. The standard-library suite checks 643 statements across 58 files. The [Mathlib package](docs/Proof.md) checks 29 more, for **672** in total. The CPU suite runs 300 unit tests. The proofs cover the listed identities and bounds. Neither verifies a physical machine.

<details>
<summary>Lean files and proof scope</summary>

| Lean file | Checked statements | Scope |
|---|---:|---|
| [History.lean](formal/History.lean) | 19 | Record ambiguity, rail margins, accounting and conditional finite-tree composition |
| [Transport.lean](formal/Transport.lean) | 13 | Area invariants and aligned transport identities, including telescoping a discrete flux |
| [Interface.lean](formal/Interface.lean) | 14 | Fork and adder, synchronous XOR obstruction, budget recurrence, flux identities and constants for the slot bound |
| [Localized.lean](formal/Localized.lean) | 18 | Phase symmetry, mixed response, derivative scaling, angular budget and finite arithmetic for the initial data |
| [Scaling.lean](formal/Scaling.lean) | 17 | Width and overlap inequalities, pulse counts and finite curvature accounting |
| [Sign.lean](formal/Sign.lean) | 15 | Rational enclosures and positivity of the exported first-variation gaps and Bernstein coefficients |
| [NullGeometry.lean](formal/NullGeometry.lean) | 10 | Cancellation, symmetry and the linear coefficient at contact |
| [Front.lean](formal/Front.lean) | 7 | Tensor contractions, contact geometry and margin arithmetic |
| [SelfCertificate.lean](formal/SelfCertificate.lean) | 5 | Degree and remainder bounds, recorded dyadic endpoints |
| [WeakGate.lean](formal/WeakGate.lean) | 17 | Sign margins and algebra for the scalar reuse bounds |
| [Pump.lean](formal/Pump.lean) | 16 | Common-field cancellation, history contrasts, reversible rotation and restoration bounds |
| [Coherence.lean](formal/Coherence.lean) | 17 | Sharp rational error, complex cubic identities, path tolerances and scalar ambiguity |
| [OperatingWindow.lean](formal/OperatingWindow.lean) | 16 | Common settings, endpoint uncertainty, optimal clearance and signed projection errors |
| [Background.lean](formal/Background.lean) | 16 | Common subtraction, midpoint optimality and reconstruction from Gram matrices |
| [Causal.lean](formal/Causal.lean) | 15 | Travel budgets, target clearance, overlap, uncertainty and crossing times |
| [Timing.lean](formal/Timing.lean) | 25 | Four-support contact, contrasts, sign cancellation and the conditional amplifier bound |
| [Separation.lean](formal/Separation.lean) | 18 | Opposite-label separation, robust gain, affine and smooth receiver requirements |
| [Robustness.lean](formal/Robustness.lean) | 8 | Reflection errors, directional gain and pump jitter arithmetic |
| [Parametric.lean](formal/Parametric.lean) | 20 | Power and phase invariants, weighted differences, splitter identities and mixer margin |
| [Occupation.lean](formal/Occupation.lean) | 14 | Zero preservation, scalar restoration and alignment identities |
| [Newtonian.lean](formal/Newtonian.lean) | 11 | Conditional section readings, history and obstruction to direct reuse |
| [PairVerdict.lean](formal/PairVerdict.lean) | 11 | Joint readout, optimal subtraction and reflection inequalities |
| [Polar.lean](formal/Polar.lean) | 17 | Reciprocal-amplitude identities and finite component bounds |
| [Arms.lean](formal/Arms.lean) | 11 | Quartic routing, path counts and scalar error checks |
| [Bridge.lean](formal/Bridge.lean) | 9 | Minimum amplification cost, hierarchy and integer clock |
| [Carrier.lean](formal/Carrier.lean) | 12 | Frequency ratios, bandwidth and exclusion of stationary cycles |
| [Helicity.lean](formal/Helicity.lean) | 14 | Invariant polarization, signed product and cancellations given the coefficient table |
| [Relay.lean](formal/Relay.lean) | 12 | Bounds on constants, margin arithmetic and conditional induction |
| [Detuning.lean](formal/Detuning.lean) | 7 | Common velocity cancellation, projected shifts, energy and fixed receiver offsets |
| [Handoff.lean](formal/Handoff.lean) | 6 | Spin rotation, phase propagation, chord defect, action accounting and detector errors |
| [Window.lean](formal/Window.lean) | 8 | Detector exchange, affine pedestal cancellation, axial dispersion, spin and overlap identities |
| [Shape.lean](formal/Shape.lean) | 8 | Moving centers, Gaussian squares, fixed axes, shift costs and four-current comparison |
| [Budget.lean](formal/Budget.lean) | 8 | Feedback elimination, scaled terminal ceilings, empty seed and sampling identities |
| [Diffraction.lean](formal/Diffraction.lean) | 9 | Frequency signs, cubic differences, scaled feedback, branch decay and detector products |
| [Crossings.lean](formal/Crossings.lean) | 9 | Pump division, time partitions, triple products, speed and pointing allowances |
| [Transfer.lean](formal/Transfer.lean) | 11 | Frequency exchange, projection, orbital inertia, polarity and clock counts |
| [Bright.lean](formal/Bright.lean) | 10 | Chord and azimuth identities, phase cancellation, reaction torques and reference subtraction |
| [Leveling.lean](formal/Leveling.lean) | 10 | Mass transfer, projected force derivatives, sensing reserve, spectral cuts and a clock counterexample |
| [Pilots.lean](formal/Pilots.lean) | 12 | Fiber and timing identities, signed weights and bounds |
| [Receiver.lean](formal/Receiver.lean) | 10 | Ray intersection and reflection, support work, kernel and angular identities |
| [Head.lean](formal/Head.lean) | 12 | Mass symmetry, lever torque, ring modes, calibration and interpolation identities |
| [Reference.lean](formal/Reference.lean) | 7 | Frame reaction and common-mode subtraction, forced exchange, action balances and characteristic determinant |
| [Action.lean](formal/Action.lean) | 3 | Quadrature gain and two-port deficit |
| [Attribution.lean](formal/Attribution.lean) | 7 | Force attribution and arm combinations |
| [Balanced.lean](formal/Balanced.lean) | 6 | Rigid moments and loaded half-adder |
| [Carry.lean](formal/Carry.lean) | 5 | Full adder, history, ripple induction and echo recurrence |
| [Conversion.lean](formal/Conversion.lean) | 17 | Ray maps and frequency transfer |
| [Cubic.lean](formal/Cubic.lean) | 7 | Cubic support and algebra |
| [Emission.lean](formal/Emission.lean) | 8 | Source and clock identities |
| [EnergyBounds.lean](formal/EnergyBounds.lean) | 6 | Energy estimates |
| [Forward.lean](formal/Forward.lean) | 7 | Forward scattering algebra |
| [Impulse.lean](formal/Impulse.lean) | 8 | Pulse and receiver identities |
| [Pulse.lean](formal/Pulse.lean) | 5 | Pulse timing and smoothing |
| [Radiation.lean](formal/Radiation.lean) | 9 | Radiation and scaling identities |
| [Resonator.lean](formal/Resonator.lean) | 7 | Restoration and resonator identities |
| [Reversal.lean](formal/Reversal.lean) | 10 | Carrier reversal |
| [Settling.lean](formal/Settling.lean) | 5 | Receiver settling |
| [Torsion.lean](formal/Torsion.lean) | 9 | Moving masses and propagation bounds |
| [Optical.lean](formal/analysis/Optical.lean) | 29 | Real trajectories, first variations, finite differences and shared rotation |

</details>

The [article](paper/GravityComputer.tex) and [supplement](paper/Supplement.tex) use a common set of [illustrations](paper/figures). Rebuild both PDFs with `python3 tools/publication.py --build`. Code and proofs use [MIT](LICENSE). The paper and figures use [CC BY 4.0](paper/LICENSE.md).
