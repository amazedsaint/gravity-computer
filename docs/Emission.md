# What would a free detector actually see?

A light ray can pick up a large coordinate delay while its receiver moves just enough to cancel the interesting part. We calculate both effects from a conserved, finite source. A clock looking straight at the beam loses the logarithmic signal. Turning the light with falling mirrors gives a different result. The mirror motion itself supplies most of the relative phase.

In **linearized gravity and geometric optics**, three folded paths and one external optical probe give two simultaneous NAND **power** readings under ideal collection. They retain different phases. Neither output is a demonstrated source for the next gravitational interaction.

[Change the timing](../examples/emission.html) · [SDK](../gravity_computer/emission.py) · [Clock integration](../results/clock_check.txt) · [Phase and fork checks](../results/emission.txt)

## A source with balanced momentum

Use signature (−+++) and write t for ct in metres. In each source cell at transverse position q, resting energy 2E at z = D decays at t = −D+s. Send E along each of +z and −z. At t = D+s stationary absorbers at 3D and −D capture the pulses. For absorber rest energy M > 0 the final energy and signed momentum times c are M+E and ±E. The squared rest energy is M²+2ME. Continue those timelike lines with their recoil. The inactive alternative retains the resting 2E.

For a straight segment with four-momentum P in energy units, the stress is PᵘPᵛ/P⁰ times the spatial point measure on its trajectory. Its divergence consists of the endpoint four-momenta, positive at creation and negative at termination. They cancel at each vertex. Positive mixtures of translated cells conserve stress. A control level sets the fraction released from a preloaded reservoir. Two controls require separate source records even when the probes see the same sum. Preparation, triggering and reset are external.

~~~text
        z = 300 m     absorber of the upward pulse
              ↑
        z = 100 m     annular source releases equal opposite pulses
              ↓
        z =  10 m     three mirrors send incoming light inward to one detector
              ↑       the downward pulse clears the detector through a hollow core
        z = −10 m     incident coherent light along +z
              ↓
        z =−100 m     absorber of the downward pulse
~~~

This is a conserved input for the retarded linearized Einstein equation. Common static fields of the hardware subtract at first order. The readings occur before either absorption event, so changing the later trajectories cannot affect them. They still matter for conservation. This construction does not solve the nonlinear Einstein–matter system.

## How a logarithm disappears

Let A = 4GE/c⁴, a = D−z, w = t+D−s, d = |x−q|, R = √(a²+d²). For a point cell the change in the harmonic metric before absorption is zero for w < R. For w > R it is

    h_tt/A = h_zz/A = 1/(w−a) + 1/(w+a) − 1/R
    h_tz/A =          1/(w−a) − 1/(w+a)
    h_xx/A = h_yy/A = −1/R .

The retarded distance times the angular factor 1−n·v is w∓a on the two null lines. Trace reversal of the lost rest stress gives −1/R in all four diagonal components. See [Rätzel, Wilkens and Menzel, equations 1–4](https://arxiv.org/abs/1511.01023).

Prepare a plane phase proportional to z−t outside the future emission cone. Read an initially resting receiver at z = Z at fixed proper time labelled T. Evaluate w and a at (T,Z). Set

    L₋ = log[(w−a)/(R−a)],    L₊ = log[(w+a)/(R+a)].

On the incoming null line t−z is constant. At entry w−a = d²/(w+a). Integrating (h_tt+h_zz+2h_tz)/(2A) from there gives L₋. The clock lapse and longitudinal displacement are

    δt/A = (L₋+L₊−(w−R)/R)/2
    δz/A = (L₊−L₋)/2 − a(w²−R²)/(4R³).

Integrate h_tt/2 for the lapse. Integrate the geodesic acceleration ∂z h_tt/2 − ∂t h_tz twice for the displacement, including motion of the lower boundary w = R. The observable delay is

    L₋ + (δz−δt)/A = (w−R)/(2R) − a(w²−R²)/(4R³).

All logarithms cancel. At D = 100 m, T = Z = 10 m, s = 0, the absolute difference between 1 and 4 m impacts drops from 2.77213 to 0.000239 in these units. A [separate numerical integration](../experiments/resonance/clock_check.py) convolves the metric with a smooth 0.25 m half-width test pulse, differences the connection and integrates the motion. Its phase convention has the opposite sign and its unit is A/4. Refining from 40 to 160 nodes and 4 to 1 mm stencil spacing reduces the maximum component discrepancy below 7 × 10⁻¹¹ in that test.

## A folded path keeps a measurable phase

Use a common receiver on axis at Z = 10 m. Illuminate three freely falling mirrors at radii b in distinct azimuths 120° apart. Each sends a +z ray radially inward. The returns meet only at the receiver. Compensate static path differences with a coherent incident field. T now labels the central event. Reflection occurs at t = T−b on the unperturbed path. Set w = T−b+D−s there.

For mirror direction e, write p = b−q·e, h = √(a²+|q|²−(q·e)²), d = |be−q| and R = √(a²+d²). Integrating the radial derivative of h_tt with its moving front gives

    δb/A = −p(w−R)/d² + p(w²−R²)/(4R³).

Variation of the reflected length adds δz+δb, since the directions are +z and −e. The transverse metric integral is

    ½ log[((w+b)²−a²)/(w²−a²)] − J,
    J = asinh(p/h) + asinh((b−p)/h).

Combine both ray integrals and the mirror displacement. Drop the common ½ log[(w+b)²−a²] in metre units. The relative delay function is

    F = −log(d/1 m) − J − p(w−R)/d² + (p−a)(w²−R²)/(4R³).

The detector clock shift is common. Its transverse displacement vanishes by rotational symmetry. Under a coordinate change the two ray integrals change by endpoint terms. At the mirror their sum cancels the change of δz+δb. Initial data are fixed, and the final event and clock transform with the detector. These first variations assume specular reflection with constant reflection phase and ideal collection.

**Keep the axis clear.** A point source would send a particle through the detector. Distribute the cells smoothly and circularly at radii 0.025 to 0.05 m. Use the point formula only to calibrate relative phases and average differences over the hollow source. Symmetry is required at every D,s. A radially symmetric total fluence can hide a timing asymmetry that moves the detector.

## Finite-source bound and SI budget

Choose T = 14 m, D = 100 m, s = 0 for calibration. For q = 0 use the following nominal values.

| Mirror radius in m | F | Approximate phase relative to first mirror per active control |
|---:|---:|---:|
| 1 | −23.14800237 | 0 |
| 1.5751970194 | −14.83683298 | 120° |
| 4 | −6.52566359 | 240° |

The [rational enclosure](../experiments/resonance/emission.py) uses integer square roots and the positive series for twice the inverse hyperbolic tangent with geometric remainder. The span B lies between 16.62233878 and 16.62233879. The middle entry is within 3 × 10⁻⁹ of the midpoint. At 1064 nm choose kA = 4π/(3B), k = 2π/λ. Each emitted direction requires

    E = λ c⁴/(6 G B) = 1.29115 × 10³⁶ J,    A = 42.67 nm.

One active control releases 2E, equivalent to 2.87 × 10¹⁹ kg. Over a 0.2 mm interval at fixed D that is 0.667 ps and about 3.87 × 10⁴⁸ W combined. Two fully active controls release 4E. The light travel time to each absorber is 667 ns. Choosing M = E per receiving target per nominal beam adds 2E of rest energy per control. The source length 2G(2E)/c⁴ compared to the 25 mm inner radius gives a ratio near 1.7 × 10⁻⁶. This gross ratio cannot rule out collapse or bound nonlinear phase errors. The specification is far beyond available hardware.

Allow |D−100| ≤ 0.001 m and |T−14−s| ≤ 0.001 m. For example take |s| ≤ 0.0001 m and |T−14| ≤ 0.0009 m, about ±3 ps for the readout. Write

    −p(w−R)/d² = −(T+Z−s−b)p/d² + p/(R+a).

The circular means of log d and p/d² are exactly log b and 1/b by harmonicity and differentiation outside the source. The first term incurs at most 0.001 of timing error. Changes in p, R and w are bounded by 0.05, 0.051 and 0.002 m. Use 89 < a ≤ R < 91, |p−a| < 91, 0 < w²−R² < 5200 and change in that square difference below 10.

| Contribution | Bound on absolute change |
|---|---:|
| p/(R+a) | 0.05/178 + 4 × 0.052/178² |
| Integral J along the return | 4 × 0.051/89² |
| Final rational term | (0.051 × 5200 + 91 × 10)/(4 × 89³) + 3 × 91 × 5200 × 0.051/(4 × 89⁴) |

For J the inverse distance is Lipschitz with constant 1/89². The sum including timing is below 0.0021. Up to 2.1 active units this gives at most 0.0012 rad per path after discarding a common phase. A separate [segment quadrature](../results/emission.txt) retains the impulse at the emission cone and checks off-axis cells. The bound applies to the linear phase coefficient. It excludes instrument and higher gravitational errors.

## Send power to two ports while keeping history

Feed equal coherent path amplitudes into a lossless three-point Fourier combiner. For a total control level n let θ = 2πn/3 and αⱼ = θ−2πj/3. With exact steps the fields are

    xⱼ = exp(iαⱼ) (1+2 cos αⱼ)/3,     j = 0,1,2.

One input triplet suffices. Apply a fixed phase and a balanced two-port coupler,

    y± = (x₀ ± i exp(2πi/3) x₁)/√2,      y₂ = x₂.

After removing exp(iθ), the two terms being added are in quadrature for **every** n. Thus 2|y±|² = 1−|x₂|². The bright fields agree at count zero and have opposite signs at count one. The difference is recoverable by reversing the coupler. Port two carries count two. Counts alone cannot distinguish 01 and 10. The separate source records remain necessary.

For false levels in [0,0.05] and true levels in [0.95,1.05], the count differs from an integer by at most 0.1. Removing a common phase, the ideal incident state changes in norm by at most (2π/3) 0.1 √(2/3) from that integer. Its squared wrong-port norm is below 0.030. Source spread adds at most 0.0012 to the norm error since each unit phasor moves no farther than its phase error. Apply the triangle inequality to amplitudes √(0.97/2), √(1/2) and √(0.03/2). In **units of half the incident probe power**, each output lies between 0.96 and 1.01 for a true answer and below 0.031 for a false answer. The bound applies to ideal modes in the stated window. It does not bound full pulse fluence.

Without the phase trim a simple sum puts only 0.862 of a half-power unit on one output at n = 0.1. At T = 20 m the wrong power for 11 is about 62%. The outer relative phase drifts at about 9.02 MHz per active control at the design instant. The response is transient.

## Can the outputs power two copies?

Suppose the probe supplies W joules in a useful window, collection and conversion efficiency is η ≤ 1 and no fresh energy is used. At an equal split each output can supply at most ηW/2. A child must release 2E for one active control, hence W ≥ 4E/η for two. At unit efficiency this is 5.16 × 10³⁶ J. A probe on that scale needs a coupled stress calculation. A preloaded child needs a derived trigger. No process here converts an inward optical mode to two axial pulses, maintains timing, restores the carrier or pays the reset cost. The passive fork has no power gain.

## How does an optical child receive the pulse?

The [finite-packet model](Impulse.md) splits every Fourier port and uses separate force spots. Radiation pressure records a signed energy difference in a slower oscillator, which an external optical pump reads. This arrangement has an explicit arrival window. It still needs an independent source for the gravitational inputs.

## Smallest bench test

Test the final coupler before building the [three-path voltage decoder](PhaseReadout.md). Use a common-clock two-channel generator at 10 kHz. For each n program x₀ and x₁ as complex peak voltages with 1 V per unit amplitude. A first-order all-pass (1−iωRC)/(1+iωRC) with C = 10 nF and R near 5.94 kΩ gives −150°, equivalent to 210°. Trim the measured phase. Use two buffered sum and difference stages with 0.7071 gain per input, 0.1% ratios, ±5 V rails and a unity-stable amplifier with at least 10 MHz gain bandwidth. Budget USD 20–60 in parts excluding instruments. Keep both loads above 10 kΩ.

Measure single-channel gain and phase, record both channels dark, and fit quadratures over 100 cycles at ≥1 MS/s. Require repeated amplitude estimates within 0.001 V and avoid clipping. Freeze trims, sweep all count intervals and report twice each squared peak voltage normalized by 1 V squared. Reject the operating point if either normalized high is below 0.96 or above 1.01, or either low exceeds 0.031. Check the 0° and 180° relative phases at counts zero and one. Bypass the all-pass for the n = 0.1 failure control. The electronics draw external power. This proposal tests phase-sensitive routing alone. No physical build or gravitational observation is claimed.
