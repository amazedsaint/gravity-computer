# What four converted rays require

**Four beams with one common frequency can arrive with two different frequencies.** They must start in different directions. At the smallest possible focusing gain they must also start at different times. A single output from the same aligned interaction cannot supply even one of those four inputs by this propagation law.

These statements concern rays through a vacuum plane wave. They separate three questions about a proposed gate.

| Question | Answer under the assumptions below |
|---|---|
| Can four independently prepared rays meet with the required frequencies and directions? | Yes, if the transfer matrix satisfies two row-length equations and a condition at the meeting point. |
| How much does each parallel beam's field amplitude grow there? | At least (8/5)¹ᐟ⁴ ≈ 1.12468 in geometric optics. A diagonal profile fixes it at that value. |
| Can the wave produced there repeat the process at the same scale? | Its conserved momentum along the wave differs from the momentum of every required input. |

## What the clocks measure

Use units with light speed one. A gravitational plane wave travels in the positive z direction. Write X = (x,y) for the two transverse coordinates and use

    u = (T−z)/√2         v = (T+z)/√2
    ds² = −2 du dv + dX·dX + (Xᵀ H(u) X) du².

The real symmetric matrix H has trace zero, so the only potentially nonzero Ricci component, −tr H in the uu slot, vanishes. Take a bounded, piecewise continuous H that vanishes in the flat regions containing launch and reception. Both clocks are at rest in the indicated Minkowski coordinates. The launch plane is u₀ = −1/4 and the meeting event is on u₁ = 2. A plane of constant u is a null surface. Different values of v on it correspond to different times T.

Use the phase convention exp(i k·X₄) for a spacetime point X₄. In either flat region the frequency magnitude is ω = |k_T| and the future direction is n = −k_space/k_T. Reversing the whole covector to take a complex conjugate leaves n unchanged. Because the metric is independent of v, k_v is conserved. For a ray crossing the pulse, define the positive quantity ℓ and the transverse slope s by

    ℓ = √2 |k_v| = |k_T+k_z| = ω(1−n_z)
    s = dX/du = √2 n_transverse/(1−n_z)
    ω = ℓ(2+|s|²)/4.

The last equality follows from |n| = 1. Rays traveling exactly along +z have ℓ = 0 and cannot cross two different u planes. A clock can measure a change in ω at fixed ℓ because the direction changes.

## Which four rays?

At the meeting point take the [four-wave interaction](Resonance.md) with shape parameter 1/2. Its two high-frequency legs have signed covectors (1,±1,0,0). The two low-frequency legs enter conjugated, with signed covectors (−5/8,0,±1/2,3/8). Their sum is K = (3/4,0,0,3/4). The signs of the transverse slopes in each pair are unordered below.

| Ray at the meeting point | ω there | ℓ | s there | Required launch n_z at ω = 3/4 | Squared launch slope |
|---|---:|---:|---|---:|---:|
| High pair | 1 | 1 | ±√2 eₓ | −1/3 | 1 |
| Low pair | 5/8 | 1/4 | ±2√2 eᵧ | 2/3 | 10 |
| Generated ray K | 3/4 | 3/2 | 0 | — | — |

The last column is |dX/du|² before the pulse. All rays have physical speed one. The table already rules out any **single incident direction** for the four equal-frequency launches, regardless of the strength or duration of H.

## Exact condition for a common meeting point

The transverse geodesic equation is X″ = H X, where a prime means d/du. Write the transfer from the initial plane to any u as

    X(u) = A X₀ + B s₀        s(u) = C X₀ + D s₀
    A(u₀) = D(u₀) = I         B(u₀) = C(u₀) = 0
    C = A′                    D = B′.

Each arm is a parallel bundle at launch. Its nearby rays have the same initial slope, so A maps their initial transverse separations to their final ones. Assume det A stays positive to reception. This excludes a caustic, where initially parallel rays focus in at least one direction. The four central rays may still meet.

For two solutions X,Y, differentiating X·Y′ − X′·Y gives zero by symmetry of H. Preservation of this bilinear form gives the inverse transfer at reception,

    X₀ = Dᵀ X₁ − Bᵀ s₁        s₀ = Aᵀ s₁ − Cᵀ X₁.

Denote the rows of the final A by p and q, and put b = −Cᵀ X₁/√2. The four incident slopes divided by √2 are b ± p and b ± 2q. Within each pair the two norms must agree. Subtracting their squares gives b·p = b·q = 0. The rows span the plane, hence b = 0. Substituting the required launch slopes gives the **necessary and sufficient conditions**

    Cᵀ X₁ = 0       |p|² = 1/2       |q|² = 5/4.

The first holds on axis. A receiver away from the axis requires a nontrivial kernel of Cᵀ. Moving the meeting point cannot relax either row condition.

For sufficiency, use the inverse transfer to set each launch position and direction. Give each ray the ℓ from the table. The row lengths ensure launch frequency 3/4. The null condition fixes v′ = (|s|² + Xᵀ H X)/2 = (X·s)′/2. For any chosen final v₁, set

    v₀ = v₁ − (X₁·s₁ − X₀·s₀)/2.

Thus the centers meet at one spacetime event. This construction allows a separate position and launch time for each arm.

## A sharp gain bound

Conservation of geometric-optics wave action along a parallel incident bundle gives G² det A = 1 for its field amplitude ratio G. Indeed the flux across a constant-u cut is proportional to amplitude squared times |k_v| times transverse area. The same |k_v| occurs on both cuts. The area of the bundle changes by det A. This statement concerns transport of an amplitude in a parallel frame. A detector may respond differently to each polarization and frequency.

The squared area of the parallelogram formed by p,q is the product of their squared lengths minus their squared dot product. Consequently,

    (det A)² + (p·q)² = 5/8
    5 G⁴ − 8 = 8 G⁴ (p·q)² ≥ 0.

**Equality holds exactly for perpendicular rows.** If H is diagonal in these axes, so is A. Continuity from the identity and absence of a caustic force both diagonal entries to stay positive. Matching the frequencies therefore forces A = diag(1/√2, √5/2). The [pulse calibration](TransportProof.md) proves that two distinct smooth pulse settings attain those entries. With this alignment, a stronger field gain would spoil the target frequencies. For general symmetric H the area identity gives a lower bound only.

## Why the launch needs separate sources

Let L = u₁ − u₀ = 9/4. Throughout the regular interval the conserved bilinear form implies Aᵀ A′ is symmetric and Aᵀ B′ − A′ᵀ B = I. Differentiating A⁻¹ B and using these identities yields

    B(u₁) = A(u₁) J         J = ∫[u₀,u₁] A⁻¹ A⁻ᵀ du.

For every nonzero vector w the quadratic form wᵀ J w integrates |A⁻ᵀ w|², which is strictly positive. So B is invertible. Two rays with the same initial transverse point and the same final point would have B times their difference in launch slopes equal to zero. They would be the same transverse ray. In particular, one point source on the launch plane cannot supply this crossing.

At a valid meeting point s₀ = Aᵀ s₁ and X₀ = A⁻¹ X₁ − J s₀. Substitution into the formula for v₀ gives a useful timing identity,

    2(v₁−v₀) = s₀ᵀ J s₀.

This identity includes every allowed off-axis point. The term X₁·s₁ cancels because Cᵀ X₁ = 0. Reversing the slope changes both factors of s₀ in the quadratic form, so the delay stays positive and is identical for opposite rays. As an independent sign check, on axis and along one diagonal axis the inverse map gives X₀ = −B s₁ and s₀ = A s₁. Thus v₀ = v₁ − A B s₁²/2 for either sign.

For example, at v₁ = 0, the two [rectangular pulse solutions](TransportProof.md) give the following numerical launch values. Use the diagonal entries J = B/A from the elementary matrix formulas and multiply by −1/2 or −5 respectively.

| Pulse setting | High pair v₀ | Low pair v₀ |
|---|---:|---:|
| 0 | −1.792857 | −8.632259 |
| 1 | −1.146543 | −12.787207 |

A bound on J will show why these launches must be staggered even for a general profile at the same gain.

## The cost of focusing

Let r = √det A, the square root of the area ratio. Define the symmetric matrix W = A′ A⁻¹, its trace-free part S = W − (tr W) I/2, and σ = ‖S‖ in the Euclidean operator norm. Since S has eigenvalues ±σ, the equations W′ = H − W² and r′/r = tr W/2 give

    r″ = −σ² r       r(u₀) = 1       r′(u₀) = 0.

This is the vacuum focusing equation. It makes r concave until the first caustic. Write r₁ = r(u₁) = 1/G. The final tangent has slope at most (r₁−1)/L. Continuing the same bundle in the flat region forces a caustic by

    u = u₁ + L r₁/(1−r₁) ≤ 2 + (9/4) (5/8)¹ᐟ⁴ / (1−(5/8)¹ᐟ⁴) < 20.05.

This limits the distance for which this beam can be treated by regular geometric optics. A caustic can arise even in flat space and does not establish gravitational collapse.

### How far apart must the launches be?

Assume G ≤ 9/8, which includes the diagonal solution. Then r₁ ≥ 8/9. The following estimate controls how differently the two transverse directions can stretch before reception.

1. Integrate r″ twice. This gives ∫(u₁−u) σ² r du = 1−r₁ over the interval. Since r ≥ r₁, the same integral without r is at most (1−r₁)/r₁ ≤ 1/8.
2. At elapsed time τ strictly below L, put z = log(L/(L−τ)). Cauchy–Schwarz with weights u₁−u and 1/(u₁−u) bounds the accumulated shear I = ∫σ du up to that time by √(z/8).
3. The normalized matrix F = A/r solves F′ = S F. The logarithmic rate of change of |F w| for any fixed nonzero w lies between −σ and σ. Its singular values, and those of F⁻ᵀ, therefore lie between exp(−I) and exp(I).
4. For any unit vector w, |A⁻ᵀ w|² lies between exp(−2I) and (81/64) exp(2I). Use 2I ≤ √(z/2) ≤ z/2 + 1/4 and dτ = L exp(−z) dz. Integrating from z = 0 to infinity gives

       (2/3) exp(−1/4) L ≤ wᵀ J w ≤ (81/32) exp(1/4) L.

Since exp(1/4) ≤ 4/3 by the geometric series, every eigenvalue of J lies between L/2 and 27L/8. The high pair has |s₀|² = 1 and hence delay at most 27L/16. The low pair has |s₀|² = 10 and delay at least 5L/2. **The low pair must launch earlier by at least 13L/16 = 117/64 in v**, or 117/(64√2) in T at fixed u₀. The bound concerns launch at the specified null plane, with the same final event for all four arms.

## Why the generated wave cannot directly supply the next gate

Hold the global z axis and the normalization of v fixed. Allow any sequence of propagation regions sharing the symmetry under translation in v. The generated ray has |k_v| = 3/(2√2), whereas a receiving leg needs 1/√2 or 1/(4√2). These values cannot agree. This obstruction survives any change of the pulse profile preserving that symmetry.

Even allowing a common rescaling of each gate does not yield a closed finite set. If a parent uses scale a and a child scale b, matching ℓ requires 3a/2 = b or 3a/2 = b/4. Thus the next scale is 3a/2 or 6a. The largest scale in any finite nonempty set of positive scales has no successor in the set.

There is a related constraint independent of the particular shape. Four copies with identical positive ℓ in a signed sum with two conjugations give signed √2 k_v equal to zero. A null sum then has zero transverse momentum because k_T + k_z = 0. Any nonzero such sum travels along +z and cannot cross to a larger u.

These restrictions concern aligned propagation with a shared conserved momentum. Changing propagation axes, breaking the symmetry or injecting additional momenta requires a separate calculation. Frequency conversion of four prepared rays alone supplies no finite-energy beam, calculation of pump depletion, nonlinear gate restoration or reusable pair of outputs.

## What is checked mechanically?

[Conversion.lean](../formal/Conversion.lean) checks the frequency and direction arithmetic, the row criterion, the finite-dimensional point-source argument, the gain identity and its equality case, the final timing and focusing inequalities, and the scale and null-sum obstructions. The geodesic and transport equations, differentiation and integration, shear bounds and physical interpretation are analytic arguments on this page. To check the finite algebra from the repository root, use the compiler named in the toolchain file.

    lean formal/Conversion.lean
