# An exact three-stage NAND switch in a classical wave model

**Claim.** With coherent, phase-matched single-mode fields, fixed supplies and ideal couplers, three lossless degenerate three-wave interactions send the four clean input words to two exact signed NAND outputs. At each word the full real Jacobian of either child with respect to the two complex data inputs is zero. The unused coupler outputs and terminal harmonic modes retain information. The complete map can be reversed with those modes.

The [real analysis proof](Proof.md) derives cancellation from four conserved variations and bounds the full nonlinear displacement. See also the [common phase control](PhaseControl.md) and [finite bounds](IndependentBounds.md).

This is an analytic construction for the [optical envelope equations](ParametricSources.md). It requires a specific quadratic interaction, coherent reference and two fresh nonzero harmonic supplies. A physical realization would have to control propagation, loss, noise and mode shape. The result supplies no such coupling for vacuum gravity.

## From inputs to a signed seed

Use +1 for bit zero and −1 for bit one. A real orthogonal matrix acts on the two data fields x,y and reference R = +1, producing a signal s₀ and two unused modes h₁,h₂.

    s₀ = −(x+y+R)/√3         h₁ = (x−y)/√2         h₂ = (x+y−2R)/√6

Set a = 1/√3. The signs of the four seeds already implement NAND. Their unequal magnitudes prevent direct reuse.

| Input | Seed | Target per child |
|---|---:|---:|
| 00 | −3a | −1 |
| 01 | −a | −1 |
| 10 | −a | −1 |
| 11 | +a | +1 |

Every stage evolves complex signal s and harmonic b by the same normalized equations. A prime means differentiation along propagation distance after absorbing the coupling coefficient.

    s′ = conjugate(s) b       b′ = −s²
    P = |s|² + |b|²           C = Im(s² conjugate(b))

Both P and C are constant by direct differentiation. For an initially positive signal u and real harmonic B define E = √(u²+B²) and v = asinh(B/u) − Et. At length t the real solution is S = E sech(v), b = E tanh(v). Negating the initial signal negates S and preserves b. Each stage receives the outgoing signal directly and stores the outgoing harmonic in a separate mode.

## 1. Equalize the two magnitudes

Set B₁ = 0 and a t₁ = acosh √(3/2). The output signal at magnitude u is u sech(u t₁). With w = a t₁ the identity cosh(3w) = 4 cosh³(w) − 3 cosh(w) gives cosh(3w) = 3 cosh(w). Both magnitudes a and 3a therefore give the same output magnitude

    A = a / cosh(w) = √2 / 3.

The signal power falls during this stage. The residual harmonic carries the difference, even though its initial amplitude was zero.

## 2. Cancel both first derivatives at unit gain

Choose λ as the unique positive solution of

    f(λ) = 1 − λ² − 2λ asinh(λ) / √(1+λ²) = 0.

At zero f is positive, at one it is negative, and for λ > 0 it is strictly decreasing because λ/√(1+λ²) and asinh(λ) are positive and strictly increasing. Set

    B₂ = λA           t₂ = 2 asinh(λ) / (A√(1+λ²)).

This length reverses the sign of v. The nominal input s = σA, σ = ±1, therefore exits at s = σA with b = −B₂.

To compute derivatives, vary the incident signal while **holding the harmonic supply and length fixed**. The number A in the design is a fixed calibration. Substituting the perturbed signal in the length formula would give a different derivative. At a real trajectory complex conjugation symmetry makes the signal Jacobian diagonal in real and imaginary quadratures. For u > 0 the two fractional sensitivities from [the general stage calculation](ParametricSources.md#a-limit-on-one-ideal-stage) are

    Eᵣ = (u² + bB + u²bt)/E²
    Eᵢ = u²(1 − Bt + Bb/S²)/E².

The first follows by differentiating S. For the second, write y and q for the imaginary perturbations of s and b. They satisfy y′ = S q − b y and q′ = −2 S y. The linearized invariant J = 2S b y − S²q gives (y/S)′ = −J/S². Integrate using (b/S²)′ = 1 − 2E²/S². These formulas also show why a small imaginary component must be tested separately from an amplitude error.

At u = S = A, B = B₂ and b = −B₂, both sensitivities equal f(λ)/(1+λ²), hence vanish. The fractional and absolute Jacobians agree here since S/u = 1. Odd symmetry gives the same cancellation at the negative input. This uses the unity-gain case of the [one-stage limitation](ParametricSources.md#a-limit-on-one-ideal-stage).

### Where do the input perturbations go?

At this stage the signal differential vanishes, while the full flow remains invertible. At s = σA, write dsᵢₙ = dx + i dy. Differentiating P and C at the input and output with the initial harmonic fixed gives

    d Re(bₒᵤₜ) = −σ dx/λ         d Im(bₒᵤₜ) = −2σλ dy.

The residual harmonic Jacobian has determinant **2**. The two seed quadratures remain locally recoverable there. For a consistency check, set s = x + i y and b = u + i v. The function H = xyu + (y²−x²)v/2 gives the equations x′ = Hᵧ, y′ = −Hₓ, u′ = 2Hᵥ, v′ = −2Hᵤ. The flow preserves the two-form dx ∧ dy + ½ du ∧ dv. The factor of two is exactly what transfers a signal area element to the harmonic when the signal differential is zero. Recovering the original data inputs additionally requires the unused input modes.

## 3. Supply the energy for two children

Set B₃ = 4/3 and t₃ = acosh(3)/√2. Now E = √(A² + B₃²) = √2 and E/A = 3, so v = 0 at the exit. The signal is σ√2 and the residual harmonic vanishes. A balanced splitter with a blank second port sends σ into each child.

The chain rule makes both child Jacobians zero with respect to the input fields because the middle signal Jacobian is zero. This conclusion also covers an infinitesimal reference perturbation entering through the initial combiner. Independent supply errors need separate bounds. For example the magnitude of the child response to a change of B₃ at fixed t₃ is B₃/(√2 E) = 2/3. A zero derivative at a calibrated point does not imply a finite error guarantee.

The clean input power is 3 + B₂² + B₃², including the reference. The two children together carry 2. Orthogonality of the couplers and conservation of P place every remaining unit in h₁,h₂ and the three outgoing harmonic modes. For reversal, invert the splitter, propagate backwards through each retained signal and matching terminal harmonic in reverse stage order, then apply the transpose of the input matrix. A measured dissipative device would need a separate accounting.

## Numerical reproduction

| Stage | Initial harmonic | Length |
|---|---:|---:|
| Equalize | 0 | 1.14051899445142 |
| Cancel | 0.291962481300805 | 2.11126645471947 |
| Supply | 1.33333333333333 | 1.24645048028046 |

The equations above define the design. The decimals are rounded for convenience, including λ ≈ 0.619345951139549. The [SDK](../gravity_computer/parametric.py) exposes these stages as `THREE`. An [independent check](../experiments/parametric/exact.py) uses NumPy and SciPy, solves the root by Brent's method and integrates the coupled complex equations and all four real first variations with DOP853.

~~~bash
python3 experiments/parametric/exact.py
~~~

The check tests the four truth rows, conservation, the full symplectic Jacobian, both zero signal derivatives, the harmonic determinant, inversion and all 16 forks. Each child receives the physical amplitude from its parent in the model, with fresh supplies and its own operand. Nominal parent and fork errors were below 10⁻¹¹. At a complex input with a complex harmonic, centered finite differences agreed with the full first variation to within 10⁻⁸.

| Control | Worst nominal magnitude error | Largest absolute child derivative with respect to the incident seed |
|---|---:|---:|
| Bypass equalization | 0.63332 | 0.55221 |
| Bypass cancellation | < 10⁻¹¹ | 0.12739 |
| Bypass final gain | 2/3 | < 10⁻¹¹ |

Erasing the reference leaves a zero seed on 01 and 10. A classical stage with zero signal cannot initiate growth by itself. The cancellation bypass is particularly useful because it passes a clean truth-table test while losing first-order protection.

### Finite real-input scan

Keep the supplies and lengths exact up to numerical precision. Real data errors bounded by 0.1 each and a reference error bounded by 0.01 give the two disjoint seed-magnitude ranges below. We sampled 200,001 evenly spaced magnitudes in each interval, plus a scan of the entire enclosing interval. We also checked each sampled maximizer against direct ODE integration.

| Range of √3 times seed magnitude | Largest sampled per-child error |
|---|---:|
| 0.79 to 1.21 | 0.002020435 |
| 2.79 to 3.21 | 0.000321030 |
| 0.79 to 3.21 | 0.003913176 |

The last maximum occurs near seed magnitude 1.05187, in the gap between the two physical ranges. These samples assess real input sensitivity. They cannot certify the continuum between grid points, complex uncertainties, finite bandwidth or stage errors. See the [interval analysis](Parametric.md) for the separate finite tolerance assumptions.
