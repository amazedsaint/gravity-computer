# A direct bound on both optical output fields

**The error of each three-stage child is below 2.0% of a unit field under the simultaneous errors specified here. The two-stage limit is 2.4%.** A complex field has two real components. These bounds control the distance to the signed target in the complex plane, including phase error.

[Check the calculation](../experiments/parametric/independent_bounds.py) · [Integer results](../results/independent_bounds.txt) · [Exact switch](ExactSwitch.md) · [Comparison by first variation](Parametric.md) · [Physical assumptions](ParametricSources.md)

## What the guarantee covers

Take perfectly matched, lossless, classical single-mode sections with normalized signal s and harmonic b. Each section has its own incident harmonic. Within the section the fields obey

    ds/dz = conjugate(s) b          db/dz = −s².

Encode logical 0 by +1 and logical 1 by −1. Combine the incident fields X,Y and a fresh reference R to give −(X+Y+R)/√3. The intended signs of this sum for 00, 01, 10 and 11 are −, −, − and +. These are precisely the NAND answers. The nominal magnitudes are 3/√3 and 1/√3. A final balanced splitter with a blank second input sends s/√2 to each child.

| Design | Real harmonic setpoints in order | Lengths in order | Signal transfer between sections |
|---|---|---|---|
| Two | 2.75, 1.33 | 0.65, 1.21 | 0.22 of the field |
| Three | 0, 0.291962, 1.333333 | 1.140519, 2.111266, 1.246450 | Full field |

The three-stage proof covers both these rounded numbers and the [root-defined calibration](ExactSwitch.md). The following component errors can occur independently and simultaneously in every gate. All phases use the same reference.

| Input or supply | Absolute real error | Absolute imaginary error |
|---|---:|---:|
| Each data field around ±1 | 0.1 | 0.01 |
| Reference around +1 | 0.01 | 0.001 |
| Nonzero harmonic | 1% of setpoint | 0.001 |
| Empty harmonic | 0.001 | 0.001 |
| Additive field at each junction | 0.001 | 0.001 |

Each length can vary by 1%. Add a junction error after the combiner, after each inter-section transfer, and separately on each child after the splitter. All couplers otherwise act exactly. No change to the equations during propagation is included.

Negating s leaves the b equation unchanged and negates the signal derivative. Fold the required sign into s so that both target children equal +1. The real entry field lies in the union of two intervals centered on 1/√3 and 3/√3 with radius 0.21/√3 + 0.001. Its imaginary magnitude is at most 0.021/√3 + 0.001. Folding preserves all symmetric junction errors.

## A scalar equation for the full complex dynamics

The derivative of |s|²+|b|² vanishes by substitution. Denote the constant by E². The polynomial equations have unique local solutions, and conservation keeps them bounded, so they extend over every finite section. A nonzero signal cannot hit zero at finite distance. Uniqueness backwards from s = 0 would force the identically zero signal.

Write s = r exp(iθ) with r > 0 and θ continuous. Rotate the harmonic by twice the signal phase and put u + iv = b exp(−2iθ). Substitution gives

    r′ = ur       θ′ = v       u′ = −r² + 2v²       v′ = −2uv
    E² = r² + u² + v².

Let a = r(0), U = u(0), V = v(0) and Q = a/r. Then Q′ = −uQ and v = VQ² since v r² is constant. Thus the full nonlinear problem satisfies

    Q″ = E²Q − 3V²Q⁵       Q(0) = 1       Q′(0) = −U
    θ(t) = θ(0) + V I      I = ∫₀ᵗ Q(z)² dz.

This identity incorporates the entire phase dependence. It requires no truncation to a specified perturbation order.

## Bound the amplitude and its derivative

Use the linear comparison solution with the same initial values. Here E includes the incident imaginary components.

    d = (1−U/E)/2 = (a²+V²)/(2E(E+U))
    Q₀(z) = d exp(Ez) + (1−d) exp(−Ez).

The two forms of d give independent enclosing intervals whose intersection is used. Since E > |U|, d lies in (0,1). For D = Q₀ − Q the solution with zero initial value and slope is

    D(z) = 3V² ∫₀ᶻ sinh(E(z−w)) Q(w)⁵ dw / E.

Both D and D′ are nonnegative by the positive kernels. Q₀ is convex. Thus 0 < Q ≤ Q₀ ≤ M throughout the section, where M = max(1,Q₀(t)). Integrating with M in place of Q gives

    0 ≤ D(t)  ≤ A = 3V² M⁵ (cosh(Et)−1)/E²
    0 ≤ D′(t) ≤ B = 3V² M⁵ sinh(Et)/E.

We always have a/Q₀(t) ≤ r(t) ≤ E. Whenever the computed lower bound on Q₀(t)−A is positive, also enclose Q(t) in [Q₀(t)−A,Q₀(t)] and Q′(t) in [Q₀′(t)−B,Q₀′(t)]. Intersect the resulting radius ranges from both equations

    r = a/Q          r² = E² − (Q′/Q)² − (VQ²)².

The power equation is useful near depletion. Even an uncertain residual harmonic can have a very small squared magnitude there.

## Bound the phase without losing cancellation

Since D″ = E²D + 3V²Q⁵ ≥ 0, D lies below its chord, giving D(z) ≤ Az/t. Thus

    0 ≤ I₀ − I = ∫₀ᵗ D(z)(Q₀(z)+Q(z)) dz ≤ t M A
    I₀ = [d²(exp(2Et)−1) + (1−d)²(1−exp(−2Et))]/(2E) + 2d(1−d)t.

For incident signal x + iy and harmonic p + iq, take h = y/x with x > 0. Rotation gives

    U = [p(1−h²) + 2qh]/(1+h²)       V = [q(1−h²) − 2ph]/(1+h²)
    θ(t) = h [atan(h)/h − 2p I/(1+h²)] + q I (1−h²)/(1+h²).

Keeping the two terms in brackets together preserves their cancellation. The continuous value of atan(h)/h at zero is one. Its integral representation ∫₀¹ 1/(1+h²w²) dw places it in [1−h²/3,1]. The coefficient (1−h²)/(1+h²) has magnitude at most one. With a bound H on |θ(t)|, the real signal lies between r(1−H²/2) and r, and the imaginary magnitude is at most rH.

## Check the interval cover

The [program](../experiments/parametric/independent_bounds.py) uses signed integers in units of 2⁻⁶⁴. Products and reciprocals round down at lower endpoints and up at upper endpoints. Integer square roots give enclosing endpoints after scaling. With n = 2³⁰ and 0 ≤ z < 4, the comparison

    (1+z/n)ⁿ ≤ exp(z) ≤ (1−z/n)⁻ⁿ

follows from log(1+w) ≤ w. Thirty squarings with outward rounding implement each bound.

For calibration use asinh(x) = 2 atanh(w) where w = x/(√(1+x²)+1). For 0 < w < 1 the atanh series through power 159 has a remaining tail between zero and w¹⁶¹/(161(1−w²)). The decreasing function 1−λ²−2λ asinh(λ)/√(1+λ²) changes sign between 0.61934595 and 0.61934596. The program encloses the corresponding lengths and harmonic amplitudes of the exact design in the rounded setpoint boxes before applying the independent 1% variations.

The initial search domain consists of two closed signal boxes, the real pump range and the length range. The imaginary intervals remain unrestricted within their stated budgets. The program bisects any insufficiently resolved box in the real signal, real pump or length coordinate. Both subboxes include their shared endpoint. A box is accepted only when its **whole** output, including transfer and injection, fits a prescribed rectangle. A failed refinement aborts. The enclosing rectangle of all accepted outputs is passed to the next section. This is a finite cover of a continuum of inputs.

| Section | Accepted boxes | Forwarded real range | Maximum imaginary magnitude |
|---|---:|---:|---:|
| Two, 1 | 49 | 0.465184 to 0.624169 | 0.004138 |
| Two, 2 | 154 | 0.977425 to 1.022999 | 0.002745 |
| Three, 1 | 9 | 0.390626 to 0.552244 | 0.014521 |
| Three, 2 | 413 | 0.450085 to 0.482995 | 0.004313 |
| Three, 3 | 11 | 0.981227 to 1.012645 | 0.002545 |

Entries are rounded outward. Final checks compare the unrounded integer enclosures to inward bounds on the required limits. Real, imaginary and total errors are strictly below 0.023, 0.0032 and 0.024 respectively for two stages. For three stages they are below 0.019, 0.003 and 0.020. Each output rectangle lies inside the allowed data rectangle. Induction therefore covers any finite acyclic circuit with aligned fields, fresh supplies, isolated unused modes, and at most one downstream use of each child. This proof does not depend on the [separate estimate using variational equations](Parametric.md).

## A smooth finite-energy consequence for the three-stage design

In the time-local limit each time slice evolves independently. Choose a smooth compactly supported common target profile T in [0,1] with a unit plateau of duration L and two tapers of total duration at most fL. Match all clocks, use smooth incident and injected fields, and require zero fields beyond the common support. Apply the single-mode bounds on the plateau.

On the tapers assume data magnitudes at most 4, reference magnitude at most 1.02, successive harmonic magnitudes at most 0.002, 0.30 and 1.35, and injected **complex magnitudes** at most 0.001. The combiner magnitude is bounded by 9.02/√3 + 0.001. Power conservation sends a bound m to √(m²+b²) for harmonic bound b. Add 0.001 at each junction after any transfer. The final split divides by √2 before injection. Each child stays below 3.814 on the tapers, preserving the input limit 4 at any finite depth.

The error there is at most 5 relative to a unit field. The squared norm of T is at least L, so each signed child satisfies

    ‖child − target‖² / ‖T‖² < 0.020² + 25 f.

The relative waveform error is below 0.049 for f ≤ 1/12,500 and below 0.064 for f ≤ 1/6,800. This construction assumes zero dispersion, loss, mismatch and relative delay. A real device has bandwidth and noise constraints. The [pulse simulations](Pulses.md) and [circuit tests](WaveArithmetic.md) address other propagation conditions numerically.

## Reproduce

Run from the repository root in Python 3.10 or newer with assertions enabled. The script uses only the standard library.

~~~bash
python3 -I -S experiments/parametric/independent_bounds.py
~~~

Compare with the [recorded output](../results/independent_bounds.txt). Run `lean formal/Polar.lean` to check the [finite algebra](../formal/Polar.lean). Its polynomial identities hold in a commutative ring. The chord inequality and the consequences of the component bounds use a linearly ordered field. The analytic comparison and interval cover are separate parts of this proof outside Lean. A physical realization remains open.
