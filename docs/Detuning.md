# Which frequency shifts prevent two restored outputs?

A wave can arrive with the right frequency and still accumulate phase at the wrong rate inside a pumped region. We test this effect in a six-mode Hamiltonian. The example has a sharp distinction between waiting longer and changing the frequencies.

* **Exclusion for every time.** With the specified self interaction, no offset and |κ| ≥ 0.38, both receivers cannot be in the target band together. The proof uses energy conservation.
* **Constructive amplitude interval.** At κ = 1, two constant offsets chosen before the input is known place both output magnitudes inside the band for every seed in it. A further residual of 0.0039 per arm is tolerable in normalized rate units.
* **Open physics.** The diagonal interaction is a test law. The local mixing coefficients come from a vacuum tensor calculation. The shifts, offset mechanism and evolution of finite waves through the same spacetime still need derivation. Neither restoration of phase nor NAND follows.

[Change the frequency offsets](../examples/stability.html) · [Trajectories](../results/detuned.txt) · [Enclosures](../results/detuning_bounds.txt) · [Reproduce](Reproduction.md)

## The physical question and the mathematical model

Suppose a single incident field D meets a shared pump S and two further pumps H₁,H₂. The output fields R₁,R₂ also interact. At unit central frequency take spatial directions given by the following integer triples divided by 85 in mode order S,D,H₁,R₁,H₂,R₂.

    (51,68,0)   (51,0,68)   (−51,0,68)   (−51,68,0)   (45,−72,−4)   (45,−4,−72)

The three ordered momentum matches are S+H₁ = D+R₁, S+H₂ = D+R₂ and H₁+R₂ = H₂+R₁. The third follows by subtraction. Use the [exact positive-helicity contractions](Exchange.md) divided by 4913/1800 in this order. Their moduli are 1, 1 and less than 1.68. For actions nᵢ = |zᵢ|² define the conditional model

    H₀ = 2 Re Σ cⱼ zₐ z_b conj(z_c z_d)
    H = H₀ + F(n,t),                 i z′ = ∂H/∂conj(z).

Each term uses one ordered match a+b = c+d. Write rates ω = ∇F. The initial vector is (1,x,8.005493439335382,0,0.7,0), with |x| in [0.646,0.714]. Fix the duration T = 0.2078489890999059. The evolution uses dimensionless time. If a physical time unit τ₀ is found, a normalized shift δ corresponds to δ/(2πτ₀) Hz. No such overlap scale is fixed by the local tensor.

## Two combinations determine action transfer

A transfer of action u to R₁ and v to R₂ changes the six actions by W(u,v)ᵀ with

    W = [ −1   1  −1   1   0   0 ]ᵀ
        [ −1   1   0   0  −1   1 ]

where the transpose applies to the entire two-row array. This follows by differentiating |zᵢ|² for each quartet. The exchange column is the first column minus the second. Diagonal real rates contribute zero to each action derivative.

Only η = Wᵀω matters for the magnitudes. Leave η₁,η₂ on the two receivers and subtract those two entries from ω to get a vector g in the kernel of Wᵀ. Set zᵢ = exp(−i∫gᵢ) wᵢ. Every quartet product has zero phase from this factor, including exchange. This is a pathwise change of variables even if the rates depend on actions. It accounts for a physical output phase that must be restored when comparing the fields. For example the rates (1,2,3,2,−3,−4) leave both magnitudes unchanged while rotating the outputs by −0.415698 and +0.831396 rad.

For any action-only F, replacing the initial D by exp(iφ)D rotates both R modes by −φ and leaves S and the other pumps unchanged. Substitution in all three products proves the covariance. Thus amplitude statements extend to complex seeds. On any nonzero output the phase error has derivative −1. Fixed offsets cannot suppress this error, even if they exactly restore the magnitudes.

A [rotated child](Handoff.md) gives this phase a physical meaning. The direction of its incident wave fixes two rotation angles. The free roll about that direction sets the phase of a circular polarization. This determines how the actual complex outputs enter the next pair of interactions.

## A time-independent obstruction

Use

    F = Ω·n + (κ/2) Σ nᵢ².

Here Ω is a constant vector of offsets. This diagonal law tests intensity-dependent shifts. It is an assumption about the omitted physics. Let h = 8.005493439335382 and a = |x|². At receiver actions u,v, the actions in mode order must be

    (1−u−v, a+u+v, h²−u, u, 0.49−v, v).

Consequently

    F(n) − F(n₀) = Ω·W(u,v)ᵀ
      + κ [(a−1−h²)u + (a−1−0.49)v + 2(u²+uv+v²)].

Initially H₀ = 0. Therefore simultaneous arrival at any candidate pair requires |F(n)−F(n₀)| ≤ 2 Σ |cⱼ|√(nₐ n_b n_c n_d). This gives a necessary condition for any autonomous diagonal potential, independent of the pulse duration or entry phases. A time-dependent drive would require the work term.

For Ω = 0, put l = 0.646², b = 0.714². In the requested band u,v,a lie in [l,b]. The absolute bracket is at least

    (1−b+64)l + (1−b+0.49)l − 6b² > 25.76249.

In the same region |S| ≤ 0.407, |D| ≤ 1.23, |H₁| ≤ 8.01 and |H₂| ≤ 0.270 by the action identities. The available mixing energy is bounded by

    2 [0.407·1.23·(8.01+0.270)·0.714 + 1.68·8.01·0.270·b] < 9.624.

At |κ| ≥ 0.38 the energy requirement exceeds the ceiling. The cutoff is sufficient for exclusion. It need not be sharp. The argument depends on constant quartet coefficients and the chosen pumps.

## A fixed correction and its certificate

Place offsets only on Rⱼ, with Ω_Rⱼ = κ(1−0.68²+|Hⱼ(0)|²). They cancel both initial mismatches at one calibration seed. They are fixed throughout the experiment. Since WᵀW has diagonal 4 and off-diagonal 2, the remaining two rates are

    η₁ = κ(a−0.68²+4u+2v),       η₂ = κ(a−0.68²+2u+4v).

At κ = 1 the shifts continue changing under depletion. The table uses direct integration of all six complex modes.

| Seed | No offsets, R₁ | No offsets, R₂ | Fixed offsets, R₁ | Fixed offsets, R₂ |
|---:|---:|---:|---:|---:|
| 0.646 | 0.081509 | 0.154194 | 0.663724 | 0.671321 |
| 0.680 | 0.086159 | 0.161984 | 0.679003 | 0.679714 |
| 0.714 | 0.090863 | 0.169727 | 0.691379 | 0.686231 |

**Continuum check.** In rotating coordinates use a real seed, divide the interval into eight radius-0.00425 disks and integrate the center separately. The [integer disk integrator](../experiments/resonance/exchange_bounds.py) advances the trajectory and seed derivative with 64 Taylor steps, order 21 and lattice step 10⁻³⁰. Each complex multiplication adds the linear and product radii plus three lattice units for rounding. The bias a−0.68² and its tangent are computed once from the initial seed. Each step convolves both receiver action series with the corresponding field.

The action constraints bound the six component scales by (1.25,1.25,8.1,1,0.7,0.7). For each term in an equation multiply all input scales and divide by the component scale. Include the real seed as a constant variable of scale one. The largest coefficient sum is 25.76657. Treat conjugates independently in complex time. The majorant y = (1−52t)⁻¹ᐟ² satisfies y′ = 26y³. The tangent is bounded coefficientwise by 100y³ since the code checks each scaled restart tangent ≤ 100. At t = 1/67 both majorants are below 1200. Add 9·1200·(67Δt)²²/(1−67Δt) to each unscaled radius for the remainder. The restart scales apply to the true solutions on the real seed intervals.

The center magnitude misses are below 0.000998 and 0.000286. The complex tangent norms in the rotating frame are below 0.773545 and 0.607170. Using the unrounded bounds and integrating from the center gives output magnitude errors below **0.027298 and 0.020930** about 0.68. Four subdivisions left too much interval overestimation to certify the first arm. Eight suffice. Fixed offsets implement no data-dependent correction. The physical source of those offsets remains unspecified.

## Arbitrary time-dependent rate errors

Let ε bound each additional projected rate along the physical trajectory. Compare to the ideal flow in the rotating frame using Euclidean distance e. The extra vector field has norm ≤ ε√(u+v) ≤ ε. In the real-linear variation of the ideal Hamiltonian field, the term −i H_conj(z),z acting on the variation is skew-Hermitian and contributes zero to growth of e. Bound the remaining term −i H_conj(z),conj(z) acting on the conjugate variation along the straight segment between states.

For H₀ this symmetric block has edges S–H₁, D–R₁, S–H₂, D–R₂, H₁–R₂ and H₂–R₁. It is bipartite. Its norm equals the operator norm of one rectangular half. Each edge weight is bounded by the coupling modulus times the product of the opposite pair. Use |S|²+|R₂|² ≤ 1 and |R₂| ≤ 0.7, also true along chords by convexity. Group D–R₁ and H₂–R₁, both containing H₁. The squared Frobenius norm of one half is at most

    8.1²[1+(1.68²−1)·0.7²] + 1.25² + 0.875² + 0.7² + (1.68·0.7)² < 12².

At κ = 1 with the fixed correction, the added conjugating receiver block has entries (WᵀW)ᵢⱼ RᵢRⱼ. Its Frobenius norm is at most 4(u+v) ≤ 4 along chords. Hence e′ ≤ Le+ε with L = 12 for zero shifts and L = 16 for the corrected model. Use the upper right derivative at zero. At T the gain (exp(LT)−1)/L is below 0.926 and 1.676 respectively. The [rational checks](../experiments/resonance/detuning_bounds.py) verify

    0.022460 + 0.926 · 0.012  < 0.034       zero shifts
    0.027298 + 1.676 · 0.0039 < 0.034       corrected κ = 1.

These are separate sufficient tolerances. They permit time variation, with no promise for amplitude loss, extra modes, shift-induced changes of the mixing constants or timing errors.

## Counterexamples and next test

The [full-flow check](../experiments/resonance/detuned.py) compares adaptive integration with expanded fixed-step equations. From 128 to 2048 steps the maximum field discrepancy at κ = 1 falls from about 0.00134 to 2.15 × 10⁻⁸ or less. At the three tested seeds the rotating and laboratory magnitudes agree within 8.4 × 10⁻¹¹ for κ = 1. At κ = 4 the fixed correction fails on the low endpoint. A nominal seed test alone would miss that failure.

With zero rates multiply each full interaction by 2 sin²(π(t/T−dⱼ)) on its unit support and zero outside. Each has area T. When all dⱼ coincide, a common time change gives the constant-flow endpoint exactly. With delays (0,0.05,−0.05) the nominal outputs are 0.714419 and 0.647018. One leaves the band. **A nonzero timing tolerance.** At zero diagonal shift, take the first interaction as the common envelope w and let d be the larger absolute delay of the other two relative to the first, in units of T. The absolute integral of each envelope difference is at most 4Td by the total variation of the compact pulse. The comparison flow has growth rate at most 12w and total growth factor at most exp(12T). Bound each extra vector field by summing squared products of the three other amplitudes per leg. For the second interaction this sum is at most (1+1.25²)·0.7⁴+2·1.25²·0.7². For the exchange use |H₂|²+|R₂|² = 0.49 and |H₂R₂|² ≤ 0.7⁴/4. The sum including the coefficient is at most 1.68²[0.7⁴/4+8.1²(0.49+0.7⁴/4)]. Thus the two vector norms are below 1.466 and 10.101. Integration over the union of supports bounds the final distance by 4Td exp(12T)(1.466+10.101) < 117d for d > 0. In particular 0.022460+117·0.00009 < 0.034. This is a sufficient tolerance for the entire input band. The 5% failure example leaves a wide range between the sufficient bound and a known failure.

This tests prescribed temporal overlap alone. Spatial propagation, frequency matching under a shifted carrier, finite source energy, delivery to two loaded children and the physical phase reference are open. A decisive calculation must derive the diagonal rates and the three overlaps from the same localized gravitational pulses, then compare their projections to these margins.
