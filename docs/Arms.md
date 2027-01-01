# Compiling NAND into four-terminal wave interactions

**Seven quartic interactions implement one scalar occupation update.** One parent can send the same answer to two children that use it with different operands. Every use of a field as an incident arm costs a terminal connection. In the single-sample calculation with unit final multiplier, the output of each of the eight destination arms is within 3.6% of target even with independent incident errors and independent errors in all 36 path coefficients at the levels below.

[SDK](../gravity_computer/arms.py) · [Tests](../tests/test_arms.py) · [Lean checks](../formal/Arms.lean) · [Scalar code](Occupation.md) · [Bridge schedule](Bridge.md) · [Polarization line](Helicity.md)

## What a gate does

Use OpenAI's [Vacuum I, Co2.1–2.2][co]. A normalized scalar at each terminal represents a prescribed vector polarization after the first lift cutoff. A logic gate has one scalar output. Its leading operation on the four embedded inputs is

    Q(a,b,c,d) = ab conjugate(cd).

The third and fourth slots matter. A receiving terminal takes a linear combination of incoming path signals. A path may carry a delay or dilation. Final masks act on this sum before embedding at the destination. In [Vi1.2][vi] the auxiliary masks and cutoffs inside a fixed-depth circuit act as identities to the precision of the leading calculation. This comparison requires spectral support and scale hypotheses in the manuscript. We impose the identity inside our circuit, supply scalars after the initial cutoff and leave the final mask operation external.

Use a track of empty or occupied peaks for each datum and provide an occupied reference track. Each track arrives on four arms. An aligned track sends the same scalar z to all four slots, yielding |z|⁴. Denote the three state emissions by U, V and W, for the first datum, second datum and reference respectively. Zero offset suffices for a NAND on these tracks at the same site.

| Layer | Emission or receiving input | Incoming scalar summands |
|---|---|---:|
| 0 | State quartets U, V, W | 12 external arms |
| 1 | P = Q(W,W,W,W), N = Q(U,V,W,W) | 8 |
| 2 | T = Q(H,H,H,H), with H = P−N | 8 |
| 3 | S = Q(T,T,T,T) | 4 |
| 4 | On each of eight arms, sum the delayed terms of C(4T−S)/3 | 16m |

Here m counts the Fourier terms used for C. Each of the four arms at layer 2 has two incoming summands, P and −N. The layer 4 combination uses the output of layer 2 directly as well as the output of layer 3. This is the [two-gate restoration stage][cp]. Both terms must arrive at the same time. T takes the longer bypass to layer 4. Each indicated dependency advances the layer index. No desired output or decoded answer is an input to the calculation.

For arbitrary embedded terminal scalars the choice of slot order gives

    H = conjugate(W)² (W²−UV),     T = |H|⁴,     S = |H|¹⁶.

When the three quartets are aligned, U, V and W are real and H = W⁴−UVW². At Boolean values a,b,r this equals r(1−ab). The reference enables the 00 answer while preserving silence when all arms are empty. The [scalar restorer](Occupation.md) φ(H) = (4T−S)/3 fixes both 0 and 1. Sending identical sums to every destination arm restores alignment even for unequal incident arms, as long as all path coefficients take their prescribed values.

## What the branches cost

[Vacuum I, Cc3.1][graph] allows one output to feed many terminals through a graph of bridges. Count a logical path for each scalar summand, before expanding polarization controls, bridge visits, masks or scheduling. Repeated values at different terminals count separately, including at sites where the signal vanishes.

| Source | Number of outgoing summands per NAND |
|---|---:|
| U, V | 1 each |
| W | 6 |
| P, N | 4 each |
| T | 4 + 8m |
| S | 8m |
| **Total** | **20 + 16m** |

Layer 4 occupies eight terminal slots in two receiving state gates. For a fork of one parent followed by two complete NANDs, the parent's eight slots feed one data quartet of each child. The two other data quartets and two fresh reference quartets supply sixteen more external slots. Including the parent's twelve external slots gives 28 in total. The two children deliver sixteen final slots. There are 21 quartic interactions, 60 + 48m summand paths, 72 receiving slots including the final sixteen, and eight successive layers of travel. For m = 1 this is 108 logical paths. The physical cost of splitting and delivering these signals is a separate [transport calculation](Bridge.md). No branch energy is inferred from a duplicated scalar.

## Independent errors on every path

Take one sample with C = 1. Each of the eight incoming data arms is within δ = 0.04 of its bit and each of the four reference arms is within ρ = 0.001 of one, in complex modulus. Model every logical path weight w as w(1+e) with |e| ≤ γ = 0.0004. This includes the relative error of each signed summand of every subtraction. The 36 complex errors can be different. Assume exact quartic products. A, B and G denote 1+δ, 1+ρ and 1+γ.

A product of n factors within η of one differs from one by at most (1+η)ⁿ−1, by expanding in subsets of the errors. Conjugation preserves each disk. This argument permits repeated use of the same uncertain value. The two contributions to each H arm accrue four path factors before the monomial and one on the way to the subtraction. Each is therefore multiplied by a product of five factors.

**Target zero.** Both data bits are one. With ideal paths the formula for H bounds its modulus by B⁸ times the sum of the deviations of W² and UV from one. Adding the deviations of the two perturbed monomials gives a bound E on the modulus of every H arm. The four arms need not agree. Direct multiplication gives

    E = B⁸(A⁸+B⁸−2) + (G⁵−1)(B¹⁶+A⁸B⁸),
    |T| ≤ E⁴,      |S| ≤ G⁴E¹⁶,
    |output| ≤ G(4E⁴+G⁴E¹⁶)/3 < 0.02913.

**Target one.** One or both data bits are zero. Put M = B¹⁶ + δ⁴A⁴B⁸. Ideal paths give |H−1| ≤ M−1. Each H arm changes from this H by at most (G⁵−1)M. On expanding the four-factor product, the change in T is at most (G²⁰−1)M⁴. Four more paths and four copies of T give a change in S bounded by (G⁸⁴−1)M¹⁶. Each final connection adds one factor. The nominal radial function φ increases to one and then decreases on the positive half-line, so the worst nominal error is at one of the two endpoints. Thus

    nominal = max(1−φ(2−M), 1−φ(M)),
    |output−1| ≤ nominal + [4(G²¹−1)M⁴ + (G⁸⁵−1)M¹⁶]/3 < 0.036.

This leaves **0.004 absolute disturbance per outgoing arm**, chosen separately on every branch, before the next 0.04 input budget is exhausted. Induction applies to finite acyclic circuits of these scalar operations with fresh references meeting the tighter tolerance. With ideal path weights the corresponding estimate is below 0.0277 on both answers. These are sufficient bounds. The [sharp aligned calculation](Occupation.md) uses fewer perturbation directions.

## Why the scalar tolerance is only one part of the experiment

**Phase.** Give one incident arm of the first datum a unit complex value z with real part one half. Take all eleven other incident arms equal to one and use ideal paths. The first datum emits z if the changed arm is first, so H = 1−z has modulus one. Both answers are exactly one instead of zero. Giving all four copies the same phase leaves the datum unchanged after the quartet. Equal arm intensities alone do not certify alignment.

**Delay cancellation.** For multiple Fourier terms write C = Σ cₖ at the sample, including the delay phases. The per-arm error relative to C times the desired bit, measured as an absolute difference, is bounded by 0.036 Σ |cₖ| under the stated arm assumptions. Apply the single-term estimate to each term, then the triangle inequality. For exact T = S = 1 and errors only on the final paths, the sharp absolute error is (5γ/3) Σ |cₖ|. Each independent error can rotate its signed summand to contribute in the same direction. Even for c₁ = 1/2 and c₂ = −1/2, where C vanishes, this allows leakage of 1/1500. A small relative error against C itself is therefore unavailable without further structure.

**Masks and transport.** The [ideal spectral map][vi] convolves the final weighted signal with a kernel K. At samples between peaks the data may lie far outside the Boolean error disks. A waveform guarantee must bound those regions, the absolute convolution weights, timing, support and propagation errors. [Vj1][orbit] uses a concentrating multiplier and estimates over the entire spectral line. The scalar bound supplies no such continuum estimate. Steering the required paths and producing a regular vacuum spacetime that realizes them are separate problems.

## Reproduce the calculation

~~~python
from fractions import Fraction as Q
from gravity_computer.arms import arm_bound, broadcast, paths, route

one = broadcast(1)
left, right = route(broadcast(0), one, one)
assert route(left, one, one) == (broadcast(0),)*2
assert route(right, broadcast(0), one) == (one, one)
assert len(paths()) == 36
assert arm_bound().worst + Q(1,250) < Q(1,25)
~~~

Run `python3 -m unittest discover -s tests -p test_arms.py` and `lean formal/Arms.lean`. The SDK has a direct formula and an independent evaluator for the explicit path list. The tests compare them against the occupation code, exercise all sixteen clean fork inputs and perturb every path at once. Lean verifies the conjugation identities, phase counterexample, path arithmetic and rational comparisons after clearing denominators. The complex product estimates and their application to the path graph are the analytic argument above.

[co]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L15931-L15962
[vi]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17903-L17917
[cp]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L16035-L16045
[graph]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L12627-L12633
[orbit]: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex#L17975-L17994
