# How many directions protect a finite optical receiver?

A ring of radiation can pull directly on a mirror while the mirror is supposed to measure another signal. A circular source looks quiet inside its hollow core. If the energy varies four times around the ring, two perpendicular arms see **the same error**. Averaging them preserves it.

For equal-length free arms with exact, fixed, nonnegative weights summing to one, we derive the smallest number of directions that keeps the **first-order** disturbance below 0.005 at a specified return time. For one nominal energy unit it is seven. For the entire input range through 2.1 units it is eight. The allowed sources are arbitrary inversion-symmetric angular distributions on a thin ring. These are bounds for a linear combination of readings. The separate arms can move too much to support a real optical implementation.

[Try the cancellation](../examples/controls.html) · [Radar SDK](../gravity_computer/radar.py) · [Direct integration](../experiments/radar.py) · [Raw results](../results/radar.txt) · [Lean arithmetic](../formal/Attribution.lean)

## Follow the light and its clock

Use the [balanced decay](Emission.md) with source at z = D, clock at Z = 10 m, and T equal to light speed times return time in metres. At −D a stationary ring releases energy E in each axial direction. Targets at −D and 3D absorb at D and recoil at c/2. Subtract the inactive solution. Work to first order in A = 4GE/c⁴ = 42.67 nm per control unit. This corresponds to about 1.29 × 10³⁶ J in **each** beam. A sensor has a free central clock and a free mirror initially at rest at x = L = 0.01 m. Source radius ρ = 0.04 m. Azimuths are measured relative to the arm.

~~~text
clock at x = 0                    mirror at x = L
       T − 2L  ───── outward ────────► T − L
       T       ◄──── return ───────────┘
~~~

For the metric perturbation h, define H = h/A. Longitudinal motions are perpendicular to the ray. Central transverse displacement vanishes by inversion symmetry. In the harmonic coordinates of this source H_tx = 0. The two null conditions contribute half the line integrals of H_tt + H_xx to the round-trip coordinate time. Mirror motion adds twice its shift. Subtract the central clock lapse and divide by two to obtain radar range,

    ΔL/A = δx_m(T−L)/A
          + ¼ Σ_{t=T−2L+x,T−x} ∫₀ᴸ [H_tt(t,x)+H_xx(t,x)−H_tt(t,0)] dx.

Endpoint times in the perturbations can be evaluated on the background path to first order. The lapse term matters even when the clock has no transverse motion. Report ΔL/X₀ with X₀ = 3.549 nm, the displacement unit of the [optical readout](Impulse.md). Write g = A L/X₀ = 0.120237 m. We compute a free radar observable. A driven spring, elastic support and multiple reflections have other transfer functions.

### Emission

Put a = D−Z, w = T+D−L and p = L−ρ cos α for a source point at relative azimuth α. Let d(x)² = ρ²+x²−2ρx cos α, R(x) = √(a²+d(x)²), R = R(L). Angular brackets denote the probability average over the ring. Require both ray segments to lie inside the emission front. Each null contribution to H_tt depends only on time at fixed Z and drops out against the clock. H_xx from the null legs vanishes. The lost static mass contributes −1/R(x) to both components. Integrating the transverse geodesic acceleration including the moving front gives

    δx_m/A = ⟨−p(w−R)/d(L)² + p(w²−R²)/(4R³)⟩.

In the first term use (R−a)/d(L)² = 1/(R+a). The exact emission term in ΔL/A is

    −(w−a)⟨p/d(L)²⟩ + ⟨p f(d(L)²)⟩ + L/[2R(0)] − ∫₀ᴸ ⟨1/R(x)⟩ dx,
    f(v) = 1/(R+a) + w²/(4R³) − 1/(4R),     R = √(a²+v).

The first term is a lasting velocity kick. The remaining smooth terms are close to the small-separation result. The code evaluates the ray integral with inverse hyperbolic sines. It rejects windows too close to a front for these formulas.

### Absorption

For each b = D+Z and 3D−Z take the three signed pairs (k,β) = (2,½), (−1,0), (−1,1). They account for the recoiling target, resting target and incoming ray termination. Put q = 1−β², Q(u,d) = √[(b+βu)²+qd²], r = √[b²+d(L)²] and W = T−D−L. After a complete front, the [retarded response](Recoil.md) gives

    C = −k(1+β²)/4 [(W−r)/(r Q(r,d)) + q ∫ᵣᵂ (W−t)/Q(t,d)³ dt],    d = d(L).

Add ⟨pC⟩ to the mirror term. For each optical leg add the integral from 0 to L of

    k/4 [⟨1/Q(t−D,d(x))⟩ − (1+β²)/(2Q(t−D,ρ))].

The SDK uses an algebraic primitive for C and completes a square along each ray. A second implementation integrates the retarded acceleration and both light paths by Gaussian quadrature. The largest difference at 96 nodes over nine circular cases was below 2 × 10⁻¹⁰ detuning units. This comparison tests the evaluation, with common physical assumptions.

| D | At T = 14 | One lag | Four lags |
|---:|---:|---:|---:|
| 100 m | 0.000201785 | 0.0527216 | 0.787603 |
| 500 m | 0.000006154 | 0.00048946 | 0.0055391 |
| 850 m | 0.000002073 | 0.00013188 | 0.0011625 |

A lag is c/(2π × 50 kHz) = 954.27 m, about 3.18 µs. All rows keep the energy fixed. Changing D requires retuning the intended signal path. These values alone give no signal gain.

## A sharp bound on the unwanted kick

Fix D = 850 m and T = 14 plus one lag. No absorption front has reached the arm. Here a = 840 m and w−a is between 978 and 979 m. This section permits *any* angular probability measure invariant under rotation by π, including narrow opposed beams. We bound the linear response coefficient at the receiver. We do not require that those profiles transmit the intended optical signal or remain weak everywhere.

**Smooth remainder.** The midpoint local answer in detuning units is g(w²−a²)/(4a³). Inversion symmetry gives ⟨p⟩ = L. Set dₘ = L+ρ. Since |p|/L ≤ 5, |f′| ≤ 1/(4a³)+3w²/(8a⁵) < 3/a³ and |1/R(x)−1/a| ≤ dₘ²/(2a³), the smooth error is at most 16g dₘ²/a³ < 10⁻⁹. The whole smooth contribution is positive and below 0.00014. These bounds apply per unit energy.

**One pair.** Every allowed source is a mixture of antipodal pairs. Consider a pair at φ and φ+π. Average log d(L) over the pair. With θ the arm direction and y = (L/ρ)² = 1/16, the power series inside the ring gives

    log ρ − ½ Σₙ≥₁ yⁿ cos(2n(θ−φ))/n.

Its derivative in L is ⟨p/d(L)²⟩. The series and derivative converge absolutely since L < ρ. The kick in detuning units is therefore

    P Σₙ≥₁ yⁿ cos(2n(θ−φ)),          P = g(w−a)/L² ≈ 1,176,227.

For density [1+ε cos(4φ)]/(2π), the kick is P ε y² cos(4θ)/2. At ε = 10⁻⁵ the x and y arms both read 0.0231051 including the smooth term. An equal orthogonal average removes the second harmonic. It does nothing to this fourth harmonic.

**Optimal directions.** Let N arm angles θⱼ have nonnegative weights λⱼ with sum one. The least possible worst absolute kick over allowed sources is exactly

    P yᴺ/(1−yᴺ) = P/(16ᴺ−1).

For the upper bound use θⱼ = jπ/N and weights 1/N. The roots of unity cancel every term except multiples of N. The geometric sum is achieved by a pair aligned with one arm.

For the lower bound put zⱼ = exp(2iθⱼ), mₙ = Σ λⱼ zⱼⁿ. Choose the source as the mixture of pairs at those same angles with those same weights. Its normalized kick is Σₙ≥₁ yⁿ |mₙ|². It remains to bound this positive sum for arbitrary angles. Let r = √y and form the finite Blaschke product

    B(z) = ∏ⱼ (z−r zⱼ)/(1−r conjugate(zⱼ) z) = Σₙ≥₀ bₙ zⁿ.

On the unit circle each factor has magnitude one. The Taylor series converges there absolutely because all poles are outside. Integrating |B|² around the circle gives Σ |bₙ|² = 1, while |b₀|² = yᴺ. Averaging the zeros B(r zⱼ) gives b₀ = −Σₙ≥₁ bₙ rⁿ mₙ. Cauchy–Schwarz yields

    yᴺ ≤ (1−yᴺ) Σₙ≥₁ yⁿ |mₙ|².

This proves the matching lower bound. Continuous narrow opposed arcs can approximate point pairs since the kernel is continuous. The bound concerns the kick. The small smooth part is handled separately.

| N | Aligned pair, equal arms, total at one unit | Meets 0.005 for every allowed source at one unit? |
|---:|---:|:---:|
| 6 | 0.07024049 | No |
| 7 | 0.00451367 | Yes |
| 8 | 0.00040575 | Yes |

The rational checks use 0.120 ≤ g ≤ 0.121 and 978 ≤ w−a ≤ 979. Seven arms give an upper bound of 0.004546 at one unit. Six cannot suffice. For any total energy between zero and 2.1 units, eight suffice with an upper bound of 0.000859. Seven fail at the upper end even with the best positive weights. These are exact counts for this criterion. [Lean](../formal/Attribution.lean) checks cleared finite identities and arithmetic comparisons. The angular and physical proofs are analytic.

## Protecting one arm at a time

The [rotated source calculation](Bundle.md) distributes a fixed total energy on a wider annulus and enforces angular symmetry before light reaches the receiver. It bounds the first-order response of each free arm over four designated windows while retaining a phase signal at larger impact parameters. The source profile and timing are external requirements.

## Why a passing average is insufficient

The seven individual readings include +78,415 and −63,437 detuning units. Moving 10⁻⁸ of the total weight from arm 3 to arm 0 raises the mean from 0.00451 to 0.00593. Even one unit would correspond to about 0.278 mm of first-order motion on a 10 mm baseline in the most exposed arm. A nonlinear cavity driven this far cannot be assumed to average linearly. Localization of the source can also violate weak-field or material limits near the beams. A point pair serves as a limiting test of the linear kernel.

Physical implementation requires a bound on each arm before optical combination, finite transverse and temporal source profiles, a treatment of the front crossings, elasticity, recoil from the readout, clocks, mounting and nonlinear errors. No splitter, phase combiner, actuator, radiation amplifier or reusable parent follows from a weighted sum.
