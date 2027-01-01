# A four-wave interaction derived from vacuum Einstein equations

**The outgoing wave has a polarization that can reproduce itself locally.** At a particular resonant crossing, four incoming plane waves in one elliptic polarization generate a fourth-order transverse trace-free (TT) term in that same polarization, when the screens are identified as specified below. Its complex amplitude is proportional to the product of the first two amplitudes and the conjugates of the other two. This is the local multiplication needed by the [scalar circuit](../gravity_computer/arms.py).

The calculation concerns the coefficient containing each of four wave labels once. It solves the vacuum equations for this mixed coefficient in a flat frame. It supplies no finite-energy launch, gain along a ray, mask train, transport between screens or estimate for the full nonlinear remainder. A physical gate still requires those steps.

[Exact Python calculation](../experiments/resonance/quartic.py) · [All coefficients](../results/resonance.txt) · [Polarization line proof](Helicity.md) · [Occupation rule](Occupation.md) · [Source comparison](Sources.md)

## Which part comes from the manuscripts?

OpenAI's [Vacuum I, Cc3.4–Cc4.2][vertex] describes a logic interaction with two positive and two negative frequencies, an outgoing null covector and no intermediate null denominators. [Co2.2–Co2.3][scalar] obtains a scalar rule by embedding, projecting and controlling path coefficients. We specialize the local Einstein calculation to an explicit one-parameter family, retaining both outgoing helicities. The [four-leg symmetry in Vacuum IV][symmetry] concerns a zero total frequency and triple emissions. Here there are **five** legs when the output is included. We check all five choices of the test leg at one geometry.

## Geometry and normalization

Use coordinates (T,x,y,z), metric η = diag(−1,1,1,1), and phases exp(i k·X) with covectors k. Time T is separate from the dimensionless parameter 0 < t < 1. Define

    a = (1+t²)/2       b = (1−t²)/2       r = 2b
    k₁ = (1, 1,0,0)    k₂ = (1,−1,0,0)
    k₃ = (−a,0,t,b)    k₄ = (−a,0,−t,b)
    K  = k₁+k₂+k₃+k₄ = (r,0,0,r).

All five covectors are null since a² = b²+t². The four input rows have determinant −2tr. Their pair sums have squared norms −4 for 12, −4t² for 34 and 1+t² for each cross pair. Omitting leg i gives a triple sum with square −2 K·kᵢ, equal to ±2r. Every intermediate mixed wave equation can therefore be inverted. The two endpoints t = 0 and t = 1 are excluded.

Choose orthonormal screen pairs e,f with e × f = k_space/k₀. This convention fixes the handedness of the basis. With the phase used here the future ray travels in the opposite direction. Each spatial tensor has zero temporal row and column. Write h± = (e ± i f) ⊗ (e ± i f)/2. The bilinear contractions satisfy h+ : h− = 1 and h± : h± = 0.

| Leg | e | f | Signed input tensor for pure helicity |
|---|---|---|---|
| 1 | y | z | h+ |
| 2 | y | −z | h+ |
| 3 | x | (0,−b/a,t/a) | h− |
| 4 | x | (0,−b/a,−t/a) | h− |
| Output | x | y | Test with h− for the h+ coefficient |

The last two inputs are negative-frequency legs. Conjugate the entire positive-frequency coefficient there, including its polarization. Amplitudes are complex Fourier coefficients, so a real wave adds the conjugate term. Writing real fields with a real part instead requires the corresponding factors of two.

## From the metric to the source

Introduce four commuting labels εᵢ with εᵢ² = 0. In each subset S of the labels, the field has phase exp(i kₛ·X), with kₛ the sum over S. Multiplication partitions S into **ordered disjoint** subsets. This accounts for all cross terms without an extra factorial. The procedure discards repeated labels, including the self-interactions of each input.

For the metric g and inverse u use u∅ = η⁻¹ and

    u[S] = −η⁻¹ Σ g[A] u[S∖A]       over nonempty A ⊆ S.

Compute the connection and Ricci curvature by their definitions, with each derivative multiplying by i times the total covector of the differentiated coefficient.

    Γᵃᵢⱼ = uᵃᵇ(∂ᵢgᵦⱼ + ∂ⱼgᵦᵢ − ∂ᵦgᵢⱼ)/2
    Cⱼ = gⱼₐ uⁱˡ Γᵃᵢₗ
    Ricᵢⱼ = ∂ₐΓᵃᵢⱼ − ∂ⱼΓᵃᵢₐ + Γᵃₐᵦ Γᵇᵢⱼ − Γᵃⱼᵦ Γᵇᵢₐ
    Eᵢⱼ = −2 Ricᵢⱼ + ∂ᵢCⱼ + ∂ⱼCᵢ.

At each new mixed degree first evaluate Eₛ with gₛ set to zero. The missing linear contribution is −kₛ² gₛ. For pairs and triples, set gₛ = Eₛ/kₛ² and recompute the tensors. The checker verifies that **both unreduced Ricci and C vanish** for every such subset, as they do for the individual inputs. At the full set K² = 0. Retain the resulting E. Its TT projection equals that of −2 Ric because gradients along K vanish under the screen pairing. The quantity E is a residual. The forcing on the right of the reduced wave equation has sign −E.

## A closed formula for both helicities

For unit pure-helicity inputs the outgoing TT residual is A h+ + B h− with

    A = 16 / [(1−t²)(1+t²)²] = 16 / [r(2−r)²]
    B = t⁸ A.

**Proof by exact polynomial identity.** Each of legs 3 and 4 has polarization entries with numerator and denominator degree at most four in t, over (1+t²)². Every term contains each leg exactly once, giving denominator (1+t²)⁴. Inverting the intermediate wave symbols adds only factors from the pair and triple squares. Such inversions have label sets that are nested or disjoint because multiplication partitions labels. There can be at most two pair factors, at most one from 34, and at most one triple factor. Thus a common denominator is

    D = t² (1+t²)⁶ (1−t²).

A term has at most three nonlinear vertices, since each combines at least two inputs and there are four leaves. Each vertex carries two derivatives, and each component of a covector has degree at most two. After clearing D the degree is at most 8 from polarizations, 12 from derivatives and 8 from unused wave-symbol factors, totaling 28. For both projections the exact rational calculation verifies

    D A = 16 t² (1+t²)⁴          D B = 16 t¹⁰ (1+t²)⁴

at t = j/30 for j from 1 to 29. Both identities follow because a nonzero polynomial of degree at most 28 cannot vanish at 29 distinct points. This proof uses the [exact arithmetic program](../experiments/resonance/quartic.py) and the degree argument above.

At t = 1/2 the two coefficients are **1024/75 and 4/75**. As r tends to zero, rA and rB both tend to 4. An arbitrarily large soft residual therefore comes with nearly equal opposite helicity. If the opposite amplitude is required to be at most 1/256 of the desired one, then t ≤ 1/2. In that range (1−t²)(1+t²)² = 1+t²(1−t²−t⁴) > 1 and A < 16. The changing output frequency and the shrinking triple denominators also prevent extrapolating a fixed perturbation regime to r = 0.

## The formal wave at resonance

At the fourth mixed order write the metric coefficient as (T M + N) exp(i K·X). The flat wave operator on T exp(i K·X) gives −2i r exp(i K·X). Hence M = E/(2i r). At t = 1/2 the pure-helicity TT slopes per unit coordinate time are **−2048i/225 and −8i/225**. They describe a particular solution driven by overlapping plane waves. Multiplying all covectors by s > 0 multiplies E by s² and M by s.

The following correction enforces wave gauge with zero constant TT part. Let the lower-order contribution to C at the fourth label be i c after removing the phase. For any covector w and tensor H put L(w,H)ⱼ = wⁱ Hᵢⱼ − wⱼ tr(H)/2. The residual obeys L(K,E) = 0. Choose

    v = i L(dT,M) − c           u = −dT/r
    P = u ⊗ v + v ⊗ u − (K·v) u ⊗ u
    N = P − η tr(P)/2.

Since K·u = 1, L(K,N) = v. This cancels the constant gauge contribution. The program independently substitutes the linear correction into the unreduced Ricci tensor using its second derivatives. Both Ricci and gauge vanish at T = 0 and T = 1 after removing the phase, which suffices for affine coefficients. The initial data, finite overlap and outgoing homogeneous radiation of a packet problem would have to be fixed separately.

## A polarization that returns to itself

Keep t = 1/2. At positive frequency give each leg a tensor h+ + zᵢ h− in its own frame. The residual divided by A = 1024/75 has coefficients P and Q on the output screen. They are polynomials of degree at most one in each of z₁, z₂, conjugate(z₃), conjugate(z₄), with a constant term. The [table of 16 contractions](../results/resonance.txt) selects the opposite helicity on each listed subset of legs. For example the entry 13 multiplies z₁ conjugate(z₃).

When each zᵢ equals the same real q, sum by degree. With α = 81/2048, β = −527/16384 and c = 1/256,

    P(q) = 1 + αq + βq² + αq³ + cq⁴
    Q(q) = c + αq + βq² + αq³ + q⁴
    16384 [Q(q) − q P(q)] = (1−q)(64 − 15672q − 16847q² − 15672q³ + 64q⁴).

The quartic factor is positive at 0.004065878172545 and negative at 0.004065878172546 by exact substitution. Let q★ be its root in that interval. Uniqueness follows from the contraction below. For arbitrary complex amplitudes f₁ through f₄ the complete TT residual on this polarization line is

    A P(q★) f₁ f₂ conjugate(f₃ f₄) (h+ + q★ h−)
    13.655521683832 < A P(q★) < 13.655521683833.

The secular slope has the same line, with an extra scalar 1/(2i r). This identity includes a zero product without dividing by a vanishing field. It also allows a scalar linear combination of routed outputs if the routes map this line to the same line on the receiving screen. The screen basis matters. A rotation can change the relative helicity phase. Preservation of this line by actual transport is an additional requirement.

## A bound for independent complex polarization errors

Take each |zᵢ| ≤ d = 1/200, centered at zero. The mixed second-degree coefficients of each polynomial have four nonzero terms of modulus 625/65536. This follows from 527² + 336² = 625². Their sum of moduli is J = 625/16384. Summing the moduli of the other terms by degree gives

    |P−1| ≤ E = αd + Jd² + αd³ + cd⁴ < 0.000199
    |Q|   ≤ G = c + αd + Jd² + αd³ + d⁴
    |Q/P| ≤ G/(1−E) < 0.004106 < d.

By telescoping the factors in each monomial, both P and Q have Lipschitz constant at most L = α + 2Jd + 3αd² + 4d³ in the maximum norm. Conjugation preserves distances. For two ratios use P Δ(Q/P) = ΔQ − (Q′/P′) ΔP, where the prime denotes the second input. The ratio map therefore has Lipschitz constant at most L(1+d)/(1−E) < **0.041**. On the diagonal the disk maps to itself contractively, giving a unique fixed ratio there. Each single crossing suppresses arbitrary independent ratio errors relative to q★ in that disk.

A sum of fields with unequal ratios can have a nearly zero desired component. In that case the ratio after the sum need not stay small. The bound alone does not justify a network of imperfect links. The projections and error controls in [Vacuum I, Co2.3][scalar] address additional propagation effects.

## Which connections would an identical child need?

In the same flat frame at t = 1/2, the output travels toward −z at temporal frequency 3/4. Arms 1 and 2 of an identical child travel toward ∓x at frequency 1, and arms 3 and 4 toward (0,±4/5,3/5) at frequency 5/8. The future velocity is −k_space/k₀ for either frequency sign. Besides steering, these connections require respective frequency factors **4/3 and 5/6**. Free flight preserves the covector and stationary elastic steering at the same clock rate preserves temporal frequency. Neither supplies the required shifts. A common scale change cannot match both pairs. At fixed geometry and overlap time, even on the invariant line the particular TT amplitude scales as ε⁴ for four inputs of size ε. Plane waves have unbounded spatial extent and this slope gives no finite-packet power budget.

[Vacuum IV][frames] prescribes distinct phase normals and scaled local frames at logic gates. [Vacuum I][align] routes a common spectral variable to different terminals in a designed geometry. Its [small dilation control][dilation] is an adjustment of order h^(2α), where h is the wavelength parameter. That correction alone cannot supply these fixed frequency ratios as h tends to zero. A realization would have to account for the local normalizations and the transport of each carrier through the geometry. This calculation supplies no such connecting spacetime.

## An independent curvature calculation

A [second program](../experiments/resonance/check_riemann.py) forms the four-index curvature with all indices down. It uses first-kind Christoffel symbols and metric second derivatives, then contracts with the inverse metric to obtain Ricci. It solves the ten independent Ricci equations and four wave-gauge constraints together by complex least squares at each nonresonant intermediate order. The calculator uses no reduced wave denominator.

At resonance it solves directly for the ten entries of M and ten of N by imposing Ricci and gauge at times 0 and 1 after removing the phase, together with zero constant TT component. The resulting rank is 16. The remaining freedom changes the constant gauge representative. The TT slope is fixed. This calculation shares the plane-wave ansatz and normalization of the exact one.

In the [numerical check](../results/resonance_check.txt), at four geometries outside the interpolation set, both residual and slope agree with the formulas within 10⁻¹⁰ absolute error. The same tolerance holds on 16 complex amplitude quartets on the invariant line. For 30 trials with independent complex polarization ratios of magnitude at most 0.005 the largest observed ratio error divided by the largest incident ratio error was 0.03771881. These are finite precision cross-checks. The uniform 0.041 bound follows from the exact polynomial estimates.

## Reproduction and limitations

Run from the repository root with assertions enabled. The exact calculation uses standard Python. The independent numerical check uses NumPy.

~~~bash
python3 experiments/resonance/quartic.py
python3 experiments/resonance/check_riemann.py
~~~

The exact program checks all proper mixed equations, the exact helicity identities, the signs at the two rational endpoints, the polarization bounds and the gauge correction. At the chosen geometry it also changes a representative by a linear gauge, uses that gauge alone, rescales all frequencies and compares all five choices of the omitted test leg. The pure gauge gives zero and each crossed contraction gives 1024/75. These checks use Python integers and rational pairs. They do not constitute a machine verification of general relativity or of a finite packet transfer. In particular, an input size ε produces a term of size proportional to ε⁴ at fixed time and geometry. A reusable amplitude of order ε still needs a separate mechanism.

[vertex]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12674-L12725
[scalar]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15943-L15988
[symmetry]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L10413-L10441
[frames]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex#L3445-L3464
[align]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L16037-L16045
[dilation]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12647-L12658
