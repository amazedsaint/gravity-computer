# How much of the collision can a child use?

Suppose that either bit changes the sign of its own localized wave. Going from input 00 to 01 then changes one incoming wave. Going from 10 to 11 makes exactly the same change. If the two waves simply pass through one another, the change measured at a receiver will be the same in both cases.

NAND demands something different. The first change leaves the answer alone. The second flips it. We can measure the required difference without fitting a classifier.

## A necessary measurement at each child

Use the two disjoint unit balls in [the initial-data construction](Constraints.md). Put a = (−1)<sup>i</sup>, b = (−1)<sup>j</sup> for bits i, j and multiply the signed initial seed by ε. For this phase code the desired output is

<p align="center"><img src="equations/89b4c33e0e1d2591234d.png" alt="y=(−1−a−b+ab)/(2)." width="212"></p>

The required sign is negative on rows 00, 01 and 10. It is positive on 11. This phase code is independent of the dual-rail circuit simulator.

At time τ = 2.25 test the two balls centered at c<sub>±</sub> = (0, ±1.5, 0). Each should receive the first operand of an identical gate, with the same polarization axis e<sub>z</sub>. For compression k let λ = 1/k. Write T for the unscaled compact tensor centered at zero. Define

<p align="center"><img src="equations/6385d16eba29919a4d02.png" alt="D_(λ)(x)=λ^(−1)T((x−c)/λ),  /  p_(ij)=(∫D_(λ):K_(ij)^(row)(τ)d^(3)x)/(∫&#124;D_(λ)&#124;^(2)d^(3)x)." width="278"></p>

Here the superscript indicates the whole extrinsic curvature tensor for bit row ij. The colon contracts both spatial indices with the Euclidean metric. This test uses a fixed Gaussian normal coordinate chart. It has no evolved tetrad, adaptive normalization or row-dependent alignment. It is an interior coordinate diagnostic. A physical detector would require an additional construction.

An exact undressed copy gives p<sub>ij</sub> = εy. A conformally dressed copy changes the magnitude by order ε<sup>3</sup> at small amplitude. By Cauchy–Schwarz, failure of the scalar test rules out a close full copy in relative Euclidean L<sup>2</sup> norm. Passing it would leave the rest of the metric and the second input of the child to be checked.

**An exact failure in the symmetric layout.** Reflect the system across z = 0. The reflection fixes both input centers and both output centers. It negates each original seed and each receiver template. Where vacuum evolution exists in a symmetry-compatible chart this implies p<sub>01</sub> = −p<sub>10</sub> at each port. Both readings must approximate the same negative number. At least one error is as large as the desired amplitude. This conclusion uses covariance and uniqueness of the evolution. It applies without a weak-field expansion. The [tilted seed](Constraints.md) breaks the rigid complement symmetry.

## The test that removes one-input effects

Form the mixed coefficient using all four input rows.

<p align="center"><img src="equations/f8c421e2cd998dd409fa.png" alt="M=(p_(00)−p_(01)−p_(10)+p_(11))/(4)." width="261"></p>

Any contribution of the form u<sub>i</sub> + v<sub>j</sub> + c cancels. This includes an arbitrary common offset and all effects depending on just one input. For a NAND with per-row error at most εδ,

<p align="center"><img src="equations/9ed55874f0117abb5091.png" alt="&#124;M−ε/2&#124;≤εδ." width="161"></p>

Thus M = 0 forces relative error at least one half, even with a freely adjustable common offset. A differentiable response to independent small amplitudes at the origin has M = o(ε) at fixed geometry and time. This obstruction is not uniform over concentrating families. A threshold applied after propagation can give the right sign without restoring an input.

## Retarded quadratic response in vacuum

Use the vacuum [3+1 equations](https://arxiv.org/abs/gr-qc/0703035) with lapse one, shift zero and <img src="equations/f47c537c813e24aa3d67.png" alt="K=−γ^(˙)/2" width="79" align="middle">. On a regular chart,

<p align="center"><img src="equations/25ed029328dfa12f46d4.png" alt="γ^(¨)=−2Ric(γ)+γ^(˙)γ^(−1)γ^(˙)−(1)/(2)tr(γ^(−1)γ^(˙))γ^(˙)." width="353"></p>

Expand γ = I + εh + ε<sup>2</sup>q + ⋯. The order-two initial metric is independent of the bit signs since the seeds are disjoint. The order-two initial velocity is zero. The first variation is TT and solves a free wave equation,

<p align="center"><img src="equations/d20bde5bd0ca754aecc1.png" alt="h(t)=−2S_(t)(aT_(L)+bT_(R)),S_(t)=(sin⁡(t&#124;∇&#124;))/(&#124;∇&#124;),C_(t)=cos⁡(t&#124;∇&#124;)." width="584"></p>

The TT projection of the linearized Ricci operator on q supplies the Laplacian term. In the part quadratic in h the first-order connection is

<p align="center"><img src="equations/5beb9033324ea72343cb.png" alt="Γ_(ij)^(m)=(h_(im,j)+h_(jm,i)−h_(ij,m))/2." width="286"></p>

The quadratic Ricci tensor is −∂<sub>k</sub>(h<sub>km</sub>Γ<sup>m</sup><sub>ij</sub>) + ∂<sub>j</sub>(h<sub>km</sub>Γ<sup>m</sup><sub>ik</sub>) − Γ<sup>k</sup><sub>jm</sub>Γ<sup>m</sup><sub>ik</sub>. The middle term drops out against a divergence-free test. The term involving the trace of the velocity in the metric equation has no quadratic contribution. Apply the backward cosine propagator D = C<sub>τ−t</sub>D<sub>λ</sub> and integrate by parts. With &#91; &#93;<sub>ab</sub> selecting the coefficient of ab, the result for the extrinsic curvature projection is

<p align="center"><img src="equations/86e597735ad04db0997d.png" alt="M=ε^(2)C+o(ε^(2)),  /  C=(1)/(‖D_(λ)‖_(2)^(2))∫_(0)^(τ)∫[∂_(k)D_(ij)h_(km)Γ_(ij)^(m)  /  −D_(ij)(Γ_(jm)^(k)Γ_(ik)^(m)+(1)/(2)h^(˙)_(im)h^(˙)_(mj))]_(ab)d^(3)xdt." width="404"></p>

The expansion assumes twice differentiable dependence on launch amplitudes. The calculation evaluates the coefficient directly by inserting both cross assignments into the integrand. It does not subtract four nearly equal nonlinear simulations. There is no bound here on the higher orders at finite amplitude.

### How to reproduce the integration

The [C++ kernel](../experiments/localized/interaction.cpp) uses free-space Green functions. For the radial scalar seed f(r) = (1 − r<sup>2</sup>)<sub>+</sub><sup>10</sup>/720 define q<sub>±</sub> = (1 − (r ± t)<sup>2</sup>)<sub>+</sub>. Spherical means give

<p align="center"><img src="equations/eae45f6bb8b68d2a5545.png" alt="S_(t)f=(q_(−)^(11)−q_(+)^(11))/(31680r),  /  C_(t)f=((r−t)q_(−)^(10)+(r+t)q_(+)^(10))/(1440r)." width="284"></p>

The cubic TT differential operator commutes with free propagation. Fourth-order Taylor coefficients in r<sup>2</sup> give both the tensor and its gradient. The implementation cancels the removable singularity at the center analytically. It checks the zero-time field against the direct polynomial, spatial derivatives and the wave equation by finite differences. It also tests vanishing response before the source can reach either receiver. The mirror test uses paired azimuthal samples to avoid introducing a numerical asymmetry.

The principal quadrature follows each backward shell centered at a receiver. Time, radius and polar cosine use Gauss–Legendre nodes. Azimuth uses a uniform midpoint rule. The second quadrature uses distances r<sub>L</sub>, r<sub>R</sub> from the two sources, with volume element r<sub>L</sub>r<sub>R</sub> dr<sub>L</sub> dr<sub>R</sub> dθ/3. This changes the integration grid while sharing the physical integrand. At high compression the receiver shells are thin, so convergence in source coordinates is slower.

~~~bash
work=$(mktemp -d)
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared \
    experiments/localized/interaction.cpp -o "$work/interaction.so"
SOLVER_DIR="$work" python3 experiments/localized/interaction.py
~~~

| Compression | Lower y coefficient | Higher y coefficient | Largest relative difference between grids |
|---:|---:|---:|---:|
| 1 | −2.1409e−5 | −1.2117e−5 | 0.0000162% |
| 2 | −2.3910e−5 | −7.9623e−5 | 0.0132% |
| 4 | −3.6440e−6 | −1.3679e−5 | 0.839% |
| 8 | −2.8632e−7 | −1.0927e−6 | Only receiver grid |
| 16 | −1.8953e−8 | −7.2573e−8 | Only receiver grid |
| 32 | −1.2018e−9 | −4.6052e−9 | Only receiver grid |

The values are from 52 nodes per variable with receiver-centered integration. The two-source integration uses 36 nodes per nonangular variable for the two widest cases and 52 for the third, with four times as many azimuthal points. The [run record](../results/check.txt) includes all refinements.

At ε = 0.1 and k = 8, a restored signal needs M = 0.05. The larger predicted quadratic magnitude is only 1.09 × 10<sup>−8</sup>. This estimate has the wrong sign as well. Reversing a detector convention could change a sign but cannot supply the missing amplitude. This example concerns the truncated model. Only the symmetric layout has the exact nonlinear sign exclusion above.

## An exact test of compression

Write T<sub>ij</sub> = ℒ<sub>ij</sub>f for the cubic operator defined in [Constraints.md](Constraints.md). Let <img src="equations/56faaa739855ee34c6ff.png" alt="N=∫&#124;T&#124;^(2)" width="82" align="middle"> and <img src="equations/ce304adfd574408eba6f.png" alt="I=∫f" width="57" align="middle">. At any fixed time and center, pairing a field K with the compressed template gives

<p align="center"><img src="equations/6dbff4c7340949144da6.png" alt="p_(λ)=−(λ^(4))/(N)∫f(y)∑_(ij)(L_(ij)K_(ij))(c+λy)d^(3)y." width="384"></p>

The numerator acquires λ<sup>2</sup> from volume and amplitude. Moving the three derivatives onto the field contributes another λ<sup>3</sup>. The denominator is λN. Boundary terms vanish because the seed is compact and smooth enough. Thus a polynomial background through degree two contributes zero. For a field with three continuous spatial derivatives, a reading of magnitude at least (1 − δ)ε requires

<p align="center"><img src="equations/6dbdcb66538ce196b54e.png" alt="sup_(&#124;x−c&#124;≤λ)&#124;∑_(ij)L_(ij)K_(ij)(x)&#124;≥(N)/(I)(1−δ)εk^(4),N/I≃76.4977." width="525"></p>

This identity is exact for the specified test. In a fixed smooth background the matched coefficient is O(k<sup>−4</sup>). Doubling compression requires 16 times the corresponding derivative scale at a fixed tolerance and launch amplitude. A dynamically sharpening field could meet that requirement. The calculation excludes the shortcut of merely testing ever smaller regions of a smooth field.

## What an end-to-end gate would still need

A full calculation must propagate a localized vacuum state through both child gates. It must supply their second operands without changing the claimed first operands, transport a record away and measure the complete output fields against the same specifications. A causal isolation test should change the record while keeping the useful input fixed, then remove the useful signal. The prescribed [radiation budgets](Angular.md) are independent of this Cauchy calculation. No far-field history extraction is inferred from these interior readings.
