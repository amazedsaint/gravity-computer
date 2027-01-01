# When a spectral NAND can drive two more gates

**Conditional result on the entire frequency line.** In the normalized model below, each of twelve input arms can carry two independent complex polarization errors of magnitude at most 0.000002. Each of the eight receiving arms comes back within 0.0000014 of its intended two-component spectrum. Either quartet can be fed into an identical circuit with a different second operand. Within each fixed pattern neighborhood the ideal update contracts variations by a factor below 1/5. This statement holds for any finite depth and includes inactive sites and the spaces between peaks.

The inputs are the [local Einstein coefficient](Resonance.md), a [four-arm schedule](Arms.md), and the normalized principal mask from [Vacuum I][mask]. We **assume** matched transverse frames, carrier conversion, chosen linear path weights, the same gain on both helicities and synchronization. These are substantial assumptions. The [carrier calculation](Carrier.md) rules out a closed stationary network for this geometry with elastic paths. The [bridge calculation](Bridge.md) finds a severe cost in the paper's hierarchy. We have no spacetime delivering the required terminal fields.

[Finite experiment and code](RelayTest.md) · [Interval calculation](../experiments/relay/vector_bound.py) · [Arithmetic checks](../formal/Relay.lean) · [Manuscript comparison](Sources.md)

## Specify the field at every frequency

Use x = (q−1)/μ, with μ the spectral width of the final masks in [Vi1.2][update]. In this note q denotes frequency, and ξ denotes the small positive root giving the [elliptic polarization](Helicity.md). For a bit pattern b[k] on the integers define the two target fields

    F_b(x) = Σₖ b[k] P(x−kL),      E_b = (F_b, ξ F_b),       P(x) = K(x)/K(0).

L is peak spacing in these coordinates. It is unrelated to the logarithmic time parameter used to count bridges. The K here is a convolution kernel, distinct from the extrinsic curvature in the collision experiments. We use P for its normalized profile. We assume all fields and disturbances are bounded measurable functions. The normalized polynomial extends to the full real line as a mathematical model. The plane-wave interpretation applies only in a positive carrier band. We work at zero tile offset, in the ideal step with that cutoff dropped. Take the maximum of the two complex moduli, then the supremum over frequency and input arms.

Each state track consists of four copies of a pair of fields. Apply the [normalized two-component vertex](../gravity_computer/vertex.py) point by point, conjugating its last two inputs. Divide the local TT residual by its main coefficient on the elliptic line, approximately 13.655522 in the stated convention. The slope of the growing metric term includes a further transport factor. Supplying the inverse linear factor is a path assumption. With V denoting the normalized vertex, set

    U = V(X₁,X₂,X₃,X₄),       W = V(R₁,R₂,R₃,R₄),
    Y = V(Y₁,Y₂,Y₃,Y₄),       H = V(W,W,W,W) − V(U,Y,W,W),
    T = V(H,H,H,H),            S = V(T,T,T,T),        G = (4T−S)/3.

All scalar coefficients act equally on both components. At a bit triple a,b,c with exact polarization, G is the pair (s,ξs) for s = c(1−ab). Use an occupied reference c = 1 for NAND. We permit c = 0 for guard regions. Patterns may vary between sites and between gates. This update does not require shifting the tile index.

Choose any even D ≥ 4, integer m ≥ 32, and mask count 4 ≤ N ≤ 2ᵐ. Use

    L = 10⁹ m N,      p = (10⁷ L)²,
    C(y) = cos(πy/L)^(2p) / ∫[−L/2,L/2] cos(πz/L)^(2p) dz.

The output on each receiving arm is

    A(x) = ∫ℝ P(x−y) C(y) G(y) dy.

This equals the [ideal convolution][orbit] with mask multiplier C/K(0). Its period integral has the required complex normalization. C uses 2p+1 Fourier terms. Copy the resulting pair to both sets of four receiving arms. Allow an independent additive error at each of these arms of at most 10⁻⁶ per component after convolution. A separate bound below also permits nonzero errors on individual path coefficients.

## Derive the kernel from a normal lens

Use the [phase jet][lens] |Y|ᴰ + w²ᵐ|Y|² and [normalized train][mask]. Write a = 2m, b = D/2, θ = π/D. With t the radial coordinate squared, rotate the t contour by θ. The Jacobian phase cancels between the numerator and denominator. The leading homogeneous term decays on the rotated ray, and the other term never grows in the sector. Equivalently first damp the oscillatory integral and take its limit. With Z = ∫₀^∞ exp(−tᵇ)dt,

    M(w) = Z⁻¹ ∫₀^∞ exp(−tᵇ) exp(i exp(iθ) wᵃ t) dt,
    K(x) = (1/π) ∫₀^∞ cos(wx) M(w)ᴺ dw.

This is the principal train at the central carrier. It makes no Gaussian or real-kernel approximation. We give quantitative estimates because a normalized value at zero alone gives no control between sites.

* Z ≥ ∫₀¹(1−tᵇ)dt ≥ 2/3. Under this probability density the first two moments are at most 4 by splitting at 1 and using exp(−t) in the tail. Integration by parts against the linear exponential gives |M| ≤ min(1,3/wᵃ).
* To bound K(0), rotate w by (π/2−θ)/a. Throughout the sector the same integration-by-parts bound holds. On the ray M is the positive average of exp(−wᵃt). On [0,(40N)^(−1/a)] its Nth power is at least (1−1/(10N))ᴺ ≥ 0.9. Thus π|K(0)| ≥ 0.9 (40N)^(−1/a) > 0.59.
* The absolute half-line moment of order j = 0 or 2 is at most 3^((j+1)/a) [1/(j+1)+1/(a−j−1)] by integrating the envelope, using |M|ᴺ ≤ |M|. These bounds are below 1.05 and 0.4. Consequently |P| ≤ 2 and |P″| ≤ 1. Evenness gives |P(y)−1| ≤ y²/2.
* Differentiating gives |M′| ≤ 4a w^(a−1) and |M″| ≤ 4a²(w^(a−2)+w^(2a−2)). In (Mᴺ)″ keep |M|^(N−2) ≤ min(1,9/w²ᵃ). The second derivative is bounded by 24N²a² on [0,1] and 216N²a²/w² beyond 1. Integration by parts twice, using the zero derivative at the origin, yields |P(x)| ≤ 10⁴(mN)²/x².

In particular the sum of absolute profiles, **excluding the nearest site**, is below 10⁻¹² everywhere. Indeed the distance to the jth other site on either side is at least (j−1/2)L and the two series together sum to π² in inverse squared spacing units. The full sum is below 2.01. Absolute convergence holds for any pattern. To bound the continuous integral use |P| ≤ 2 out to mN, then its inverse-square tail. This gives ∫|P| ≤ 21000 mN.

## Concentration and independent arm errors

By cos²(πy/L) ≤ exp(−4y²/L²) on a cell, the mass with |y| > 10⁻⁵ is below 10⁻¹⁰⁰⁰. For details the unnormalized integral over |y| ≤ L/(2π√p) is at least 3L/(4π√p) by Bernoulli's inequality. On the tail bound the Gaussian by exp(−20000) exp(−2py²/L²) and integrate. The same denominator shows max C ≤ 8·10⁷.

On the core of any cell, each arm is within 2.1·10⁻⁶ of its bit pair. This includes the 2·10⁻⁶ incident error, the neighboring peaks and the curvature cost y²/2. Away from the core each input component has modulus below 3.

**Scalar check.** With exact elliptic polarization, write s = 1+2.1·10⁻⁶. For an active answer the inner scalar H differs from one by at most s¹⁶−1+(s−1)⁴s¹² < 35·10⁻⁶. For an empty answer at 111 it has modulus at most 2(s¹⁶−1) < 70·10⁻⁶. At a silent reference at least eight small factors occur in each monomial. The scalar derivative of H has row bound 32s¹⁵ < 33. The radial derivative of φ at t ≥ 0 has magnitude (16/3)t³|1−t¹²|. In the specified neighborhoods this is at most 0.0023, using 64(1+d)¹⁴d for d = 35·10⁻⁶ near 1. Directly applying this radial estimate to the deviation of H gives output error ≤ 81·10⁻⁹.

**Two-component check.** The [exact table](../results/resonance.txt) has 16 columns. The [SDK](../gravity_computer/vertex.py) groups them algebraically. The [table check](../experiments/relay/two_modes.py) compares both real and imaginary components in every column. On each Boolean box the [integer interval program](../experiments/relay/vector_bound.py) differentiates the full seven-vertex expression, including conjugations. It allows each of the 48 real coordinates an independent error of 2.1·10⁻⁶, enclosing the complex disks. The bracket for ξ has width 10⁻¹⁵. Arithmetic uses units of 10⁻²⁶ with every product and reciprocal rounded outward.

For each real output component sum the 48 upper bounds on absolute partial derivatives. If the two row sums for a complex component are u,v, its change is at most √(u²+v²) times the largest incident complex error. The largest [squared bound](../results/vector_bound.txt) is at most 0.007930280, below 0.09². At nominal inputs the fixed-line identity gives the exact pair. Integration on each segment to nominal now gives complex component error at most 0.09 × 2.1·10⁻⁶ = 189·10⁻⁹. A second estimate sums over the 24 complex input components the Frobenius norms of their real two-by-two derivative blocks for each complex output. Rounding each square root upward gives a sum below 0.082605, so the same 0.09 also bounds the sum of individual block norms. This argument remains valid at a cancellation because it never divides by a signal component.

## The estimate on the whole line

Unfold the convolution as a sum over cells. In each core replace G by its desired bit pair. The row bound 2.01 multiplies the preceding errors. Outside the cores the following absolute majorant suffices.

Replace all scalar coefficients of each normalized vertex by their absolute values. The sum in each component is below 2. A depth-four expression tree has at most 85 quartic nodes and degree at most 256. At input modulus 3 the scalar absolute majorant is (4H₀⁴+H₀¹⁶)/3 < 10¹²⁸ with H₀ = 2·3¹⁶. Hence the two-component bound is less than 2⁸⁵·10¹²⁸ < 10¹⁵⁴, and the derivative row bound is below 10¹⁵⁷ by differentiating the monomials. The omitted mass times either bound and the row sum is below 10⁻¹².

After replacement, compare the smeared bit peaks with the exact profiles at x. Keep the two sites bracketing x. Symmetry of the core weight cancels the terms linear in y, leaving at most y²/2 per site. For all other sites, both shifted and unshifted profiles have inverse-square tail sums at most π²·10⁻¹⁴ each. With the negligible tail of the cell mass this costs at most 102·10⁻¹² in total. These bounds are uniform in x, including at tile boundaries.

**Individual path errors.** Allow an arbitrary complex relative perturbation of each scalar path multiplier, including each Fourier summand, by at most γ = 10⁻¹⁸⁰/(mN). No shift of the spectral argument or change of mask shape is included. Every monomial has at most 85 path factors along the expanded tree, counting the last outgoing link. Its relative product error is at most (1+γ)⁸⁵−1 ≤ 100γ. The Fourier coefficients of C are nonnegative, so their absolute sum is C(0). Even if the intended sum cancels, the resulting error is bounded in absolute value by

    100 γ · 10¹⁵⁴ · 8·10⁷ · 21000 mN < 10⁻⁹.

This intentionally loose sufficient tolerance is not an estimate of necessary precision. For an exactly scalar circuit the same argument with 10¹²⁸ allows 10⁻¹⁵²/(mN). The much larger single-sample tolerances in [Arms](Arms.md) do not transfer automatically to a delayed sum.

| Contribution per component | Upper bound in units of 10⁻¹² |
|---|---:|
| Two-component core | 2.01 × 189000 |
| Tail of cell weights | 1 |
| Smearing and remote sites | 102 |
| Independent path errors | 1000 |
| Post-convolution disturbance | 1000000 |
| **Total** | **1380993** |

The result lies inside 1.4·10⁻⁶ and therefore inside the input allowance of 2·10⁻⁶. The scalar total is below 1.2·10⁻⁶. The ideal two-component derivative has row bound 2.01·0.09 plus less than 0.0001 from the cell tails, below 1/5. The contraction holds within each fixed bit-pattern neighborhood for the nominal paths. The error invariant permits disturbances to change at each stage. Induction allows any finite acyclic circuit with the specified supply tracks. The [Lean file](../formal/Relay.lean) verifies numerical inequalities and this conditional induction. The Fourier analysis, integer interval program and Einstein calculation are separate.

## What the theorem leaves open

At m = 32 and N = 4 alone this sufficient construction asks for spacing 128 billion and a trigonometric degree above 10³⁶. The [resolved numerical example](RelayTest.md) operates with smaller parameters and has a separate evidentiary status. No finite-energy metric, background solution, aperture train, estimates of neglected field terms or outgoing record have been supplied. Infinite patterns in the theorem need only be bounded, and need not have finite energy. A physical pass would require both sets of eight outgoing field components to enter matched downstream geometries, with energy accounting and an independently observed history channel.

[lens]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12647-L12660
[mask]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L16047-L16055
[update]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17903-L17917
[orbit]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17975-L18007
