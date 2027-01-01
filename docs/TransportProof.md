# Two smooth gravitational pulses can retune four rays

**A pair of vacuum plane waves can shift four incoming rays of equal frequency into a prescribed resonant crossing.** Two rays gain a factor 4/3 in frequency. The other two receive a factor 5/6. All four bundles stay free of caustics from launch to the crossing. These ratios refer to inertial observers at rest in the flat regions on either side.

The proof gives two choices of pulse strengths for the compact cos⁸ profile used in the simulator. A separate calculation treats rectangular pulses and proves that both solutions persist under a family of smooth edge roundings. The background extends across the entire transverse plane. This construction leaves finite total energy, propagation of finite packets, backreaction and logic restoration open.

[Exact checker](../experiments/transport/certificate.py) · [Recorded bounds](../results/transport_certificate.txt) · [Lean algebra](../formal/Pulse.lean) · [Local interaction](Resonance.md)

## From the geometry to two numbers

Set u = (T − z)/√2 and v = (T + z)/√2. Use the metric

    ds² = −2 du dv + dx² + dy² + h(u)(x² − y²) du².

For smooth h the only possible Ricci component is the negative half transverse Laplacian of h(u)(x² − y²). The x and y terms cancel, so the metric is vacuum. The conserved momentum conjugate to v makes u an affine parameter along each ray with increasing u. The geodesic and null equations give

    x″ = h x,      y″ = −h y,      2v′ = x′² + y′² + h(x² − y²) = (x x′ + y y′)′.

Launch at u = −1/4 and cross at u = 2, x = y = 0. Choose the additive v constant so the rays meet at the same event. In each transverse axis let (q,p) be position and slope. The linear transfer from launch to a given u has the form

    q = A q₀ + B p₀,       p = C q₀ + D p₀,       AD − BC = 1.

The determinant is constant because its derivative vanishes by the two columns' common equation q″ = ±h q. At the crossing write the required slope as s. Inverting the matrix gives q₀ = −B s and p₀ = A s. For a parallel bundle the separation of neighboring rays scales by A. A positive A in both axes rules out a caustic of those bundles over the stated interval.

In a flat region the measured frequency is proportional to dT/dλ for the same affinely normalized ray, with λ its affine parameter. Since du/dλ is conserved, the frequency ratio is

    ω_out / ω_in = (2 + |s|²) / (2 + |p₀|²).

Here s and p₀ have both transverse components. Use the signed covectors below in (T,x,y,z) order. The positive frequency for a real wave is the magnitude of its time component. Reversing the entire covector for a conjugate term leaves the future ray unchanged.

| Pair | Required covectors | Nonzero slope magnitude | Required A at crossing | Frequency in → out |
|---|---|---|---|---|
| x | (1, ±1, 0, 0) | √2 | 1/√2 | 3/4 → 1 |
| y | (−5/8, 0, ±1/2, 3/8) | 2√2 | √5/2 | 3/4 → 5/8 |

Indeed the transverse slope is −√2 times the transverse covector divided by the sum of the time and z components. Substituting p₀ = A s into the frequency ratio gives the two target values of A. The four covectors sum to the null output (3/4, 0, 0, 3/4). This establishes the ray geometry required by the interaction calculation. It does not bound the amplitude of a generated wave.

## Finding the strengths for rectangular pulses

Start with two rectangular pulses of width w = 1/4 centered at 0 and 1. Their heights are a/w and b/w. Treat this discontinuous profile as an ordinary differential equation with continuous position and slope across the edges. Smooth vacuum metrics are obtained in the next section.

The following centers locate distinct roots. The exact decimal centers in the [checker](../experiments/transport/certificate.py) have a certified rectangular root within 10⁻²⁴ in each component. The table rounds the centers for readability.

| Branch | a | b | Minimum guaranteed Aₓ | Minimum guaranteed Aᵧ |
|---|---:|---:|---:|---:|
| 0 | −0.279837136493 | 0.354419290640 | 0.6912 | 0.9999 |
| 1 | 0.181363894041 | −0.569533867685 | 0.6895 | 0.8260 |

The lower bounds hold at **every** u in the flight for every control pair within 0.005 of the corresponding exact center in maximum norm. For verification, advance a time r into a pulse of signed coefficient k = ±a/w or ±b/w. Write z = k r². The transfer matrix is

    M = [ C(z)     r S(z) ]       C(z) = Σ zʲ/(2j)!
        [ kr S(z)   C(z)  ]       S(z) = Σ zʲ/(2j+1)!

The series start at j = 0 and solve the initial value problem by differentiation. Outside the pulses use the drift q ↦ q + r p with p unchanged. The three drift lengths are 1/8, 3/4 and 7/8. To bound intermediate positions, each pulse and each drift following a pulse is covered by 16 closed time intervals. The first drift preserves A = 1.

The checker uses rational interval arithmetic. It bounds square roots by integer square roots on a grid of spacing 10⁻⁵⁰. It evaluates both series and their z derivatives through the j = 16 term. For |z| ≤ 1/4, a common absolute remainder bound at j = n is

    2(n+1) (1/4)ⁿ / (2n+2)!.

The first omitted term in each series or derivative is at most half this bound. Subsequent terms decrease in magnitude by a factor of at least two. Differentiating the transfer matrices with respect to the strengths therefore yields rigorous Jacobian intervals.

Let F(a,b) = (Aₓ − 1/√2, Aᵧ − √5/2) at the crossing. Use the fixed invertible rational matrix R given for each branch in the checker. It approximates the inverse Jacobian. Define G(c) = c − R F(c), where c = (a,b). All matrix norms below are maximum absolute row sums.

At the center c₀, the displacement is less than 10⁻²⁹. On both the narrow and broad closed squares, the computed bound on the norm of I − R DF is less than 0.029. Hence on a square of radius ρ, G moves points to within 10⁻²⁹ + 0.029ρ of the center. This is strictly inside either square. The contraction mapping theorem gives a unique fixed point there, which is a root since R is invertible. The narrow square lies inside the broad one, so both certify the same root on each branch. Other roots outside these squares are possible.

## Why rounded edges preserve the result

Convolve both profiles with any even, nonnegative, smooth kernel of integral one supported on [−δ,δ], where 0 < δ ≤ 0.002. For example, normalize exp(−1/(1 − (u/δ)²)) on the open support and extend by zero. Each smoothed pulse has compact support in u. **For every allowed kernel there is a unique retuned pair in each broad square.** The proof controls both the positions and their sensitivity to the pulse strengths.

### The edge error cancels to first order

Write Δh for the smoothed coefficient minus the rectangular one and H for its primitive starting at launch. A translation by at most δ changes a rectangle on two strips of total width at most 2δ. Averaging translations gives

    ∫ |Δh| ≤ 2 (|a| + |b|) δ/w ≤ 6.4 δ.

Each edge has its own disjoint interval of radius δ. On each such interval Δh integrates to zero, since translating a step to the right by a signed distance d changes its integral across the edge by −d times the jump, and the kernel has mean zero. Hence H vanishes between edges. Integrate forward on each left half and backward on each right half to obtain

    ∫ |H| ≤ δ ∫ |Δh| ≤ 6.4 δ².

### Propagate the error

Absorb the axis sign into h. Write L(h) = [[0,1],[h,0]] and B = [[0,0],[1,0]]. Let U and V be the rectangular and smooth propagators. For any observation time t between launch u₀ and the crossing, differentiation of V(t,s) U(s,u₀) yields

    V(t,u₀) − U(t,u₀) = ∫ Δh(s) V(t,s) B U(s,u₀) ds

with limits u₀ to t. Integrate by parts using H. The lower boundary vanishes by H(u₀) = 0. The position row of the upper boundary vanishes because the first row of B is zero, even inside a rounded edge. The derivative of the matrix product in the integrand inserts

    −L(h + Δh) B + B L(h) = diag(−1,1).

Its norm is one. The standard linear ODE estimate bounds the product of propagator norms by the exponential of the integrated generator norms on their two complementary time intervals. Their sum is at most 9/4 + 0.8 + 6.4δ ≤ 3.1. Thus every position row changes by at most

    exp(3.1) ∫ |H| ≤ 24 × 6.4 δ² ≤ 0.0006144.

In particular, both separation factors stay above 0.64 over the full flight.

### Control the derivative and retune

For either control append its derivative to the state. With f the corresponding signed unit-area pulse, the equations for the extra pair are

    (∂q)′ = ∂p,       (∂p)′ = h ∂q + f q.

The generator has diagonal blocks L(h), lower left block f B and zero upper right block. The primitive of the generator difference has diagonal blocks H B and lower left block J B, where J is the primitive of Δf. In the integration by parts, the inserted matrix now has diagonal blocks H diag(−1,1) and lower left block J diag(−1,1). Products of two B factors vanish. Its norm is at most |H| + |J|, and the two position rows still have zero boundary term.

The coefficient budget increases by one, so ∫ (|H| + |J|) ≤ 14.4δ². The integrated generator bound becomes 9/4 + 1.8 + 14.4δ ≤ 4.1. Each entry of the endpoint Jacobian therefore changes by at most

    exp(4.1) × 14.4 δ² ≤ 64 × 14.4 δ² ≤ 0.0036864.

The exponential bounds follow from e < 11/4 and exp(0.1) ≤ 10/9 by the exponential series. Since the norm of R is at most 2.5, the smoothed map has contraction factor at most 0.029 + 2.5 × 2 × 0.0036864 < 0.05. Its image is within 10⁻²⁹ + 0.029 × 0.005 + 2.5 × 0.0006144 < 0.005 of the center. This proves the claimed existence and uniqueness. The retuning vanishes quadratically as δ tends to zero, by dividing the map perturbation bound by one minus the rectangular contraction factor.

## Checking the compact cos⁸ profile independently

The [simulator](../gravity_computer/transport.py) also uses a pulse that rises from zero to a single peak. It has seven continuous derivatives when extended by zero. This shape requires its own calculation. The edge-rounding bound above only covers narrow changes near the rectangular edges.

For a pulse centered at c, set θ = π(u − c)/w. The unit-area profile inside the pulse is

    f = 128 cos⁸(θ) / (35w)
      = (35 + 56 cos(2θ) + 28 cos(4θ) + 8 cos(6θ) + cos(8θ)) / (35w).

Use a times this profile centered at 0, and b times the same profile centered at 1. The centers are exact decimal inputs to this certificate and differ slightly from the floating-point controls used for the measured waveforms. The exact controls lie within 10⁻¹⁷ per component of the centers below. Throughout both small squares, Aₓ and Aᵧ stay at least 0.7071 for the full flight.

| Branch | a | b | Upper bound on contraction factor |
|---|---:|---:|---:|
| 0 | −0.27113115722670835166 | 0.33687653123508309166 | 0.058676 |
| 1 | 0.16989182966128684429 | −0.54572939272552468426 | 0.050029 |

### Enclose the trajectory at the center

The checker uses 64 steps per pulse, each of length 1/256. Within a step let τ run from 0 to 1. Expand the position, slope and their derivatives in both controls through degree 40 in τ. If k is the signed coefficient ±h and brackets denote Taylor coefficients, the recurrence is

    q[j+1] = p[j] / (256 (j+1))
    p[j+1] = Σ k[j−m] q[m] / (256 (j+1)),     0 ≤ m ≤ j.

Differentiate the recurrence by the product rule for the sensitivities. The Fourier expression supplies the coefficients of k. The program encloses π with the alternating arctangent series in Machin's identity π = 16 arctan(1/5) − 4 arctan(1/239). Each harmonic rotates by less than one radian per step, so its degree-40 rotation series has error bounded by 2/41!. All fixed-point arithmetic rounds outward in units of 10⁻⁴⁵.

A rigorous tail bound for the **solution**, including its derivatives in the two controls, comes from the complex extension of each pulse formula separately. Apply the norm estimate separately to each four-component system consisting of the original pair and one sensitivity. Each such system couples through a single unit-area pulse in addition to h. Thus at the entrance of any step its state norm is at most exp(9/4 + 0.8 + 1) < 64.

On the complex disk |τ| ≤ 4 the imaginary part of θ is at most π/16 in magnitude. Since |cos θ| ≤ exp(|Im θ|), the profile magnitude is bounded by 15 exp(π/2) < 15 × 6. Continuing the local analytic formula along any radius gives an integrated generator bound of at most 4 × 1.8 × 15 × 6 / 256 < 3. This continuation is used only to estimate coefficients of the local solution. Cauchy's estimate bounds its j-th coefficient by 64 × 24 / 4ʲ. The omitted sum on the entire real step is therefore at most

    64 × 24 / (3 × 4⁴⁰).

Add this interval error at every step. For intermediate positions use the constant term's lower bound plus the negative parts of the remaining lower endpoints and subtract the tail. This covers all intermediate times because 0 ≤ τʲ ≤ 1.

### Extend the center check to each square

For a control change of size at most ρ in each component, every position changes by at most 48ρ. To see this, insert one differentiated coefficient into the propagator integral. Its absolute integral is one. The remaining propagator norms together cost at most exp(9/4 + 0.8) < 24, and there are two controls. A second derivative inserts two coefficients in either order, costing at most 2 × 24 per pair of controls. Each Jacobian entry therefore changes by at most 96ρ.

With ρ = 10⁻¹⁷ these estimates give the table's contraction factors using the same preconditioners R as for the rectangular calculation. The center displacements are below 5 × 10⁻¹⁹. The fixed-point argument then certifies a unique root in each small square. This verifies the existence of the exact calibration for the chosen profile. Floating-point simulation and the accuracy of any finite-duration output waveform are separate checks.

## Reproduce and audit

From the repository root, run the following commands.

```sh
python3 experiments/transport/certificate.py | diff -u results/transport_certificate.txt -
lean formal/Pulse.lean
```

Python checks the rational enclosures and numerical margins. Lean checks the finite algebra for the launch, determinant, ratios, integration by parts cancellation and final margin inequalities. The continuum analysis and the connection between these checks and the metric are proved on this page.
