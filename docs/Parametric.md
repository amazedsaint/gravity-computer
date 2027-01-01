# Can a wave signal restore itself and drive two gates?

**Yes in a classical three-wave mixing model.** Three successive interactions return two exact signed NAND signals at the four clean input words. Each child is stationary to first order under changes in either complex input. A finite-error calculation shows that both this design and a shorter two-stage design can tolerate bounded errors without decoding. The two designs have different costs in pump power and length.

The variational proof here gives a 4.2% enclosure. A [second derivation](IndependentBounds.md) using reciprocal amplitude tightens it to 2.0% for three stages and 2.4% for two. The [real analysis proof](Proof.md) covers the exact trajectories and local order of suppression.

This result uses a material quadratic nonlinearity, coherent pump and reference fields, and phase-matched routing. A passive gravitational-wave receiver would need a different physical derivation. No optical device or gravitational transducer was built here.

[Exact design](ExactSwitch.md) · [Interval calculation](../experiments/parametric/certificate.py) · [Independent solver](../experiments/parametric/exact.py) · [Results](../results/parametric.txt) · [Pulse propagation](Pulses.md) · [Arithmetic](WaveArithmetic.md) · [Sources](ParametricSources.md)

![Real signal amplitudes through the three sections and simulated errors in pulse cascades](switch.svg)

## The switch

Encode bits 0 and 1 by complex field amplitudes +1 and −1 at the same frequency. Combine x, y and a fresh unit reference R in an orthogonal three-input coupler. Its three outputs are

    s = −(x+y+R)/√3,      h₁ = (x−y)/√2,      h₂ = (x+y−2R)/√6.

The signed sum is negative on 00, 01 and 10 and positive on 11. Its magnitudes differ by a factor of three. Route only s through each nonlinear section. Retain h₁ and h₂. Each section begins with an independent second-harmonic mode b with nominal amplitude B. In the normalized distance coordinate z, the [coupled envelopes](ParametricSources.md) obey

    s′ = conjugate(s) b,         b′ = −s².

They conserve |s|² + |b|². Remove the outgoing harmonic into a separate port before the next section. Split the final signal equally at a lossless coupler with an empty second input. The port fields are each s/√2. No gain is applied at the observation point.

| Design | Initial harmonics B | Lengths | Intermediate signal routing |
|---|---|---|---|
| Two | 2.75, 1.33 | 0.65, 1.21 | Send 0.22 of the first field amplitude onward, retain 95.16% of its power in the other port of a lossless tap |
| Three | 0, 0.291962, 1.333333 | 1.140519, 2.111266, 1.246450 | Send the entire signal onward at each junction |

The two-stage constants were chosen by numerical exploration of the real transfer and phase sensitivity. The three-stage numbers are rounded. Its [analytic design](ExactSwitch.md) equalizes the signal magnitudes, cancels both first variations at unit signal gain, and finally transfers power to the signal before splitting. The implementation uses the analytic parameters to floating-point precision. The error enclosure covers both sets of three-stage setpoints.

In units of a nominal signal power, each input pair contributes 2 and each reference contributes 1. The harmonic supplies contribute 9.3314 for two stages and about 1.863 for three. The useful outputs carry about 2. To recover the input, keep both children, the orthogonal coupler outputs, residual harmonics and tap, and use the known lengths and coupler settings with no unrecorded injections. Each nonlinear section is inverted by propagation over the negative length in the same model. This inverse is a calculation. A hardware implementation of reversal would need separate justification.

## A finite tolerance guarantee

The following errors may occur simultaneously and vary independently from gate to gate. The conditions are on complex field components, with real and imaginary parts defined by a common phase reference.

| Quantity | Real error | Imaginary error |
|---|---:|---:|
| Data, around each intended ±1 | 0.1 | 0.01 |
| Reference, around +1 | 0.01 | 0.001 |
| Each nonzero harmonic | 1% of its nominal amplitude | 0.001 |
| Initially empty harmonic | 0.001 | 0.001 |
| Additive junction residual | 0.001 | 0.001 |

Allow a 1% error in each normalized length. Apply the additive residual separately to the combined signal, each forwarded signal after any tap, and each child after the final split. Couplers otherwise implement the stated matrices. Errors injected by this model are external. The exact power and inverse identities apply before the errors are added.

**Conclusion.** At both outputs, the real error is at most 0.041 and the imaginary error is at most 0.006. The complex error is below 0.042. Both output rectangles fit strictly inside the input rectangles. By induction the claim applies to any finite acyclic circuit with matched modes and timing, fresh supplies, isolated unused modes, and at most one use of each child. A relative L² bound alone on a distorted input pulse is insufficient for this induction.

### Check the real trajectory

By odd symmetry fold the nominal output sign into the incoming signal. The real part of the combined signal before injection is between 0.79/√3 and 3.21/√3. After injection the first section has real input in [0.45,1.86] and imaginary magnitude below 0.014. For a positive real input a and real pump B, write

    E² = a²+B²,     r = (E+B)/(a exp(Et)),
    S = 2Er/(1+r²),     b = E(r²−1)/(1+r²).

For initial imaginary perturbations y,q, the variation of the output signal is imaginary with coefficient Dᵧ y + Dq q. Integrating the linearized phase equation in [the exact switch](ExactSwitch.md) gives

    Dᵧ = a [S(1−Bt)+Bb/S] / E²,
    Dq = [a²(St−b/S)+BS] / (2E²).

The second formula is regular at B = 0. Use the following outward enclosures over the real input, pump and length boxes.

| Section | Real input | Real output | Max abs Dᵧ | Max abs Dq | c | G |
|---|---|---|---:|---:|---:|---:|
| Two, 1 | 0.45–1.86 | 2.10–3.00 | 1 | 1 | 3.4 | 10 |
| Two, 2 | 0.45–0.68 | 1.36–1.46 | 0.60 | 1 | 1.52 | 7 |
| Three, 1 | 0.45–1.86 | 0.390–0.596 | 0.94 | 2.5 | 1.87 | 9 |
| Three, 2 | 0.38–0.61 | 0.441–0.479 | 0.24 | 1.1 | 0.69 | 4.4 |
| Three, 3 | 0.42–0.51 | 1.368–1.437 | 0.30 | 0.60 | 1.45 | 6.4 |

Here c bounds the square root of the conserved power on the real and perturbed trajectories. G bounds exp(ct) through the longest admitted section. The [integer check](../experiments/parametric/certificate.py) covers 8,064 boxes for two stages and 27,000 for three. Endpoints use integer multiples of 10⁻¹². Products, reciprocals and square roots round outward. For 0 ≤ u ≤ 3 the positive exponential series through degree 24 has omitted terms bounded by 2·3²⁵/25!. The factor 2r/(1+r²) attains its maximum at r = 1. A separate exponential comparison brackets the cancellation root between 0.6193459 and 0.6193460.

### Bound the complex remainder

For a perturbation D = (u,v) of signal and harmonic define N(D)² = |u|² + |v|²/2. Subtract the field equations of two exact solutions to obtain

    (N(D)²)′ = 2 Re(conjugate(u)² (b₀+b₁)/2) ≤ 2c N(D)².

The midpoint pump matters for finite differences. The linearized equation uses the unperturbed pump and obeys the same estimate. Thus N(D(z)) ≤ exp(cz) N₀ and the variational propagator from z to t has norm at most exp(c(t−z)). Subtracting the linearized equation leaves the quadratic forcing F(D) = (conjugate(u)v,−u²), with N(F(D)) ≤ N(D)². Variation of constants bounds the full remainder by

    R₂ = N₀² G(G−1)/c.

For two stages the calculation uses this for both quadratures. For three stages we use a sharper imaginary estimate. Write D = U+iV with real U,V. The initial perturbation is purely imaginary because the real error is already in the reference box. The linearized system preserves the quadratures. Consequently N(U(z)) ≤ N₀² exp(cz)(exp(cz)−1)/c. Also N(Im F(D)) ≤ 2N(U)N(V) since for U = (x,p) and V = (y,q) the squared bound exceeds the squared left side by 2x²y² + (xq+yp)² + p²q². Integrating this last bound gives

    R₃ = N₀³ G(G−1)²/c²

for the imaginary remainder. Add R₂ on each side of the real output interval and bound the imaginary magnitude by |Dᵧ y| + |Dq q| + R₃. Apply transmission and the junction residuals before entering the next box. The [finite Lean statements](../formal/Parametric.lean) verify the polynomial identities behind the calculation. The ODE comparison and the integer interval program are separate arguments outside Lean.

## Smooth finite-energy pulses at any finite depth

A conservative construction extends the three-stage result to a waveform. Assume zero walk-off, dispersion, mismatch and distributed loss. All time slices then evolve independently. Choose a smooth compactly supported real envelope T with a flat unit plateau of duration L and two tapers of total duration at most L/12,500. Require 0 ≤ T ≤ 1. Take every launch and injected field smooth across joins. Align all plateaus and all gates. On the plateau impose the error box above. Outside the common support all incident fields and injected errors vanish.

On the tapers assume data magnitudes ≤ 4, reference magnitude ≤ 1.02, harmonic magnitudes ≤ 0.002, 0.30 and 1.35 respectively and each injected error of **complex magnitude** ≤ 0.001. The combined field has magnitude at most 9.02/√3 + 0.001. Conservation in each section bounds the next magnitude by √(m²+|B|²) for incoming bound m. Add the residual after each junction and divide by √2 before adding the last one. This gives a child magnitude below 3.814, preserving the bound 4 on the tapers. The error relative to ±T is at most 5 there. Thus each emitted child satisfies

    ‖s − YT‖² / ‖T‖² ≤ 0.042² + 25/12500 < 0.062².

The construction trades duration and supply energy for a simple proof. One may lengthen the plateau while keeping the tapers smooth at fixed duration. Smooth compact support need not give finite spectral support. This argument supplies no bandwidth limit for a device. The [propagation tests](Pulses.md) address much shorter pulses and nonzero dispersion with separate numerical evidence.

## Run the SDK

~~~python
from gravity_computer.parametric import THREE, switch, recover

parent = switch(-1., -1., stages=THREE)
a, b = parent.children
left = switch(a, -1., stages=THREE)
right = switch(b, 1., stages=THREE)
assert all(abs(v+1) < 1e-12 for v in left.children + right.children)
data, harmonic_inputs, empty = recover(parent, stages=THREE)
assert max(abs(x-y) for x,y in zip(data, (-1.,-1.,1.))) < 1e-12
~~~

The [SDK](../gravity_computer/parametric.py) evaluates the closed real expression or integrates complex inputs by fourth-order Runge–Kutta. Supply a positive step count to force numerical integration. Check convergence outside the tested model range.

~~~bash
python3 -m examples.parametric
python3 experiments/parametric/certificate.py
python3 experiments/parametric/exact.py
python3 experiments/parametric/pulses.py
python3 experiments/parametric/arithmetic.py
~~~
