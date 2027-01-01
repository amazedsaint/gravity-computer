# Can a passing gravitational wave retune a signal?

**Yes, for four prepared waves in an idealized spacetime.** Two beams arrive one third higher in frequency, two arrive one sixth lower and all four grow 12.47% in local field amplitude. The four beams meet before any one of them focuses to a singularity. One output from an aligned gate cannot supply the required inputs directly.

[Try the offline lab](../examples/conversion_lab.html) · [Run the SDK](#run-the-experiment) · [Check the equations](ConversionProof.md) · [Check the pulse settings](TransportProof.md) · [Check the detector](SpinTransport.md)

## What would count as success?

Suppose one gate produces a tone at 600 Hz. In the [local interaction](Resonance.md), the next gate would need two tones at 800 Hz and two at 500 Hz. The signed combination 800 + 800 − 500 − 500 returns 600. These numbers illustrate ratios. The calculation uses dimensionless units.

We ask whether a single changing gravitational background can supply the two frequency shifts **at the same event, in the required directions**, and increase the local field without forming a caustic along the way. A caustic is where nearby rays in one beam meet. It differs from a black hole. The central rays of four separate beams can cross without any one beam forming a caustic.

We also ask whether a finite burst arrives with its shape and phase intact. We choose a strict 4% relative error budget for each complex trace. That is a diagnostic for this experiment. It gives no guarantee of success in the [spectral circuit](RelayTest.md), whose error measure is different.

## What the numbers mean

| Measurement | Setting 0 | Setting 1 |
|---|---:|---:|
| First pulse area | −0.27113116 | +0.16989183 |
| Second pulse area | +0.33687653 | −0.54572939 |
| Frequency ratios, X and Y pairs | 4/3 and 5/6 | 4/3 and 5/6 |
| Transverse area at reception | 79.057% | 79.057% |
| Field amplitude at reception | 112.468% | 112.468% |
| Required lead of Y over X in the launch coordinate v | 6.91672 | 11.49641 |
| First caustic in the flat continuation, reception at u = 2 | u ≈ 9.251 | u ≈ 3.527 |

Here X and Y label two opposite pairs of directions. Branches 0 and 1 in the SDK are alternative settings for the same task. The [interval proof](TransportProof.md) encloses an exact solution near each listed pair of controls. The simulations use independently tuned floating-point values [stored in the SDK](../gravity_computer/transport.py). Their difference from the certified centers is below 1.4 × 10⁻¹³ per control. The certified boxes are much smaller and apply to the exact roots.

### Is the gain useful?

A bundle occupies less area, concentrating its field. Area times squared amplitude stays constant on a cut across the bundle at fixed u. In the high-frequency limit the flux density measured perpendicular to a ray scales as squared frequency times squared amplitude. Its ratio is about 2.249 on X and 0.878 on Y. **The redshifted pair has lower local flux density despite the larger amplitude.** This is a test of focusing. No pump energy balance, depletion, extraction efficiency or net energy gain was measured.

### How long does the signal stay in step?

A stationary clock samples both real and imaginary components of a tidal field in a fixed null frame. The target has the predicted gain and the right pitch throughout the burst. The actual pitch changes slightly as the burst passes. A longer burst accumulates more phase error.

| Cycles | Setting 0, X | Setting 0, Y | Setting 1, X | Setting 1, Y |
|---:|---:|---:|---:|---:|
| 8 | 0.010% | 0.103% | 0.191% | 0.197% |
| 16 | 0.035% | 0.378% | 0.702% | 0.711% |
| 32 | 0.136% | 1.478% | 2.742% | 2.762% |
| 64 | 0.539% | **5.870%** | **10.858%** | **10.919%** |
| 128 | 2.151% | **23.015%** | **40.779%** | **40.972%** |

The table gives relative errors. Bold entries miss the 4% budget. With a unit-amplitude target the worst errors at 16 cycles are 12.475% and 12.491%. A receiver expecting the original strength would reject both. Removing either pulse or both leaves no signal in the chosen 16-cycle window. That control measures a missed arrival at the prescribed clock. It does not imply the wave disappeared.

The null frame uses a lightlike direction and two transverse axes. A detector at rest measures a different combination of curvature components. The [independent spin-2 calculation](SpinTransport.md) finds a small, nonzero shift of the relative polarization at the pulse center. It checks the vacuum equations at 600 points and gives a formula for this difference. The clock table measures the null-frame field along a timelike path.

### How precisely must the pulses be set?

We independently change each area by up to one or ten parts per million (ppm). Every point uses the original launch settings and the same receiver clock. The grid has 257 equally spaced choices per area, including both endpoints. A point passes if both axes have less than 4% error at 16 cycles.

| Setting | Range per area | Passing points | Worst error |
|---|---:|---:|---:|
| 0 | ±1 ppm | 66,049 / 66,049 | 0.853% |
| 1 | ±1 ppm | 66,049 / 66,049 | 1.315% |
| 0 | ±10 ppm | 38,943 / 66,049 | 8.341% |
| 1 | ±10 ppm | 48,681 / 66,049 | 8.044% |

These are grid counts. They do not establish a success probability or a guarantee between samples. The coarse grid uses 129 choices, 128 steps per pulse and 257 clock samples. The fine grid uses 257 choices, 256 steps and 513 samples. Among shared points, one verdict changed for setting 1 at ±10 ppm. The largest change in the error was below 1.5 × 10⁻⁶. A CPU calculation independently replayed ten points on each grid with maximum discrepancy below 4 × 10⁻¹². See the [full sweep](../results/transport_gpu.txt). The square_ppm column gives the largest sampled centered square passing at every tested node.

## How the experiment works

### 1. Prepare four rays

Take light speed one. Let T be ordinary time, z the travel axis of the background and x,y the transverse directions. Put u = (T − z)/√2 and v = (T + z)/√2. The metric is

    ds² = −2 du dv + dx² + dy² + h(u)(x² − y²) du².

The transverse second derivatives cancel in the vacuum Einstein equation. This is an exact plane-wave spacetime. Its two pulses are compact in u and extend indefinitely across x,y. A pulse with center c, signed area a and width w = 1/4 has

    h = (128a / 35w) cos⁸(π(u−c)/w)      for |u−c| < w/2

and is zero elsewhere. The centers are 0 and 1. Launch at u = −1/4 and receive on axis at u = v = 2. Both regions are flat.

For each transverse axis integrate X″ = ±hX with respect to u, plus for x and minus for y. The solution A starts at position 1 with slope 0. The solution B starts at 0 with slope 1. Write C = A′ and I = B/A. The same four functions determine focusing, arrival time and frequency.

| Pair | Absolute initial slope p | Conserved ℓ | Required A at reception | Input frequency | Output frequency |
|---|---:|---:|---:|---:|---:|
| X | 1 | 1 | 1/√2 | 3/4 | 1 |
| Y | √10 | 1/4 | √5/2 | 3/4 | 5/8 |

For slope −p the initial transverse position is p I(2) and v starts at 2 − p² I(2)/2. Reverse p for the other ray of the pair. The clock frequency on axis is ℓ(1 + p²/(2A²))/2. The amplitude multiplier is 1/√(Aₓ Aᵧ). The [geometric proof](ConversionProof.md) derives these expressions and the sharp lower bound on gain for general transverse profiles.

An independent adaptive integration evolves four world lines and v directly from the null constraint. All four arrive within 3 × 10⁻¹³ of the event in each coordinate. The signed sum of their covectors agrees with (3/4, 0, 0, 3/4) within 4 × 10⁻¹⁴. These numbers describe numerical agreement. The [interval certificate](TransportProof.md) establishes existence and positivity along the full flight.

### 2. Measure a finite burst

Put f = 1,024, Ω = 2πf and choose an integer N ≥ 3. Use the complex strain F(ζ) = exp(iΩζ) cos⁴(Ωζ/(2N)) for |Ωζ| ≤ πN and zero outside. Its integral vanishes. This also makes the integrated spin correction vanish after the burst. The signed clock variable t measures proper time from reception at fixed z = 0. Write s = t/√2. In the flat region around reception

    aᵢ(s) = Aᵢ + s Cᵢ
    ΔIᵢ = Iᵢ(actual) − Iᵢ(planned)
    ζᵢ = ℓᵢ / √2 × [s + pᵢ²/2 × (ΔIᵢ + s/(Aᵢ aᵢ(s)))]
    measuredᵢ = −F″(ζᵢ) / (Ω² √(aₓ(s) aᵧ(s))).

Here A and C are actual values at u = 2. The identity I′ = 1/A² follows from the unit Wronskian. The SDK also permits a detector displacement d along the selected axis. Add pᵢ d/aᵢ(s) − Cᵢ d²/(2aᵢ(s)) inside the brackets and use the ideal plane phase for the target.

The on-axis target is −G F″(νᵢ t)/Ω² with G = (8/5)¹ᐟ⁴, νₓ = 1 and νᵧ = 5/8. Compare the Euclidean norm of the complex difference with the target norm on 4,097 evenly spaced samples in [−N/f, N/f]. Time, phase and amplitude stay fixed. Doubling the number of intervals changes the nominal errors by less than 10⁻⁹. The [clock record](../results/transport.txt) includes offset tests and convergence from 16 to 1,024 integration steps per pulse.

### 3. Try to feed a second gate

Because the metric is independent of v, the quantity ℓ = √2 |kᵥ| is conserved. The output has ℓ = 3/2. The required inputs have ℓ = 1 or 1/4. No sequence of profiles with this same symmetry and axis can make the required direct connection. A separate point-source argument also rules out launching all four rays at the same point on the initial surface.

The [axis experiment](Reversal.md) follows the output carrier through a tilted row and a separate reversed background. It identifies a recurring high slot, a transverse focus and a causal failure. Beam splitting and the energy supply remain unresolved. Localized backgrounds, backreaction, trapped surfaces and the fate of the input history remain open questions. These tests do not implement a self-powered NAND gate.

## Run the experiment

Run these commands at the repository root with Python 3.10 or later. The first check needs only the standard library.

~~~sh
python3 experiments/transport/certificate.py
python3 -m pip install '.[transport]'
python3 experiments/transport/scan.py
python3 experiments/transport/spin.py
python3 -m unittest discover -s tests -p test_transport.py
~~~

The [offline lab](../examples/conversion_lab.html) needs only a browser. With Node.js installed, run `python3 tools/conversion_lab.py` to compare its calculation to the SDK. See [all proof checks](Reproduction.md) for Lean and the complete verification suite.

## Repeat the strength sweep

### With a CPU

The [CPU replay](../experiments/transport/cpu_grid.py) checks all eight grids. Run it from the repository root after installing the transport dependencies.

~~~sh
python3 experiments/transport/cpu_grid.py
~~~

The two pulses have disjoint supports. Integrate each pulse separately over the whole flight using the SDK. Each calculation includes free propagation. To combine them, multiply the second transfer matrix by a free drift of −9/4 and then by the first matrix. The backward drift removes the extra free flight counted by using two full intervals.

For an independent calculation of the clock trace, expand the envelope into five harmonics. Their relative frequencies are 1 + j/16 for j from −2 to 2, with weights (1, 4, 6, 4, 1)/16. Differentiating twice multiplies each weight by the negative square of that relative frequency. The curvature definition cancels the minus sign.

The [CPU record](../results/transport_cpu.txt) reproduces all pass counts, centered radii and worst errors to the displayed precision, including the one change under refinement. The 330,760 evaluations count overlapping ranges and both resolutions. The CPU and GPU implementations share the same integration scheme. The adaptive trajectory check above uses a different scheme.

### With a GPU

With the transport dependencies installed, use a CUDA compiler and compatible device. Each thread integrates a separate two-pulse geometry and compares both clock traces in double precision. The Python driver checks the determinants, the sampled minimum, agreement with CPU calculations and the effect of refinement.

~~~sh
tmpdir=$(mktemp -d)
nvcc -O3 -arch=native experiments/transport/sweep.cu -o "$tmpdir/sweep"
python3 experiments/transport/grid.py "$tmpdir/sweep"
~~~

The reference records are [CPU traces](../results/transport.txt), [pulse enclosures](../results/transport_certificate.txt), [tensor checks](../results/spin.txt) and [strength sweep](../results/transport_gpu.txt). Last digits can vary with the numerical library.
