# How much of a NAND answer can another gate reuse?

A detector may see four correct signs while a second copy of the same gate gets the wrong amplitudes. For example, the table (−1, −1, −1, 3) gets every sign right. Even the best common gain leaves one half of a unit of worst-case amplitude error. This page asks what the collision must deliver, then tests whether a different scalar code could repair the mismatch.

The first argument concerns a weak gravitational launch. The scalar argument is independent and applies only when a wire carries one number with a fixed interpretation. Level restoration and the ability to drive further gates are separate requirements in wave logic. For historical context see [Miller, Optics for Digital Information Processing](https://ee.stanford.edu/~dabm/199.pdf#page=6).

## A bound independent of orientation and clock within a finite window

Encode bit zero by sign +1 and one by −1. Let p<sub>ij</sub> be the projection at a fixed receiving port for input bits ij. An undressed copy would have amplitude εy<sub>ij</sub> with y = (−1, −1, −1, +1). At every port in the experiment,

<p align="center"><img src="equations/e0553a683d799de3c2ed.png" alt="max_(ij)(&#124;p_(ij)−εy_(ij)&#124;)/(ε)≥1−C_(T)ελ^(4)." width="283"></p>

This bound holds for sufficiently small ε &#62; 0, every 0 &#60; λ ≤ 1 and any common readout time in &#91;0, T&#93; for a fixed finite T. Both launch axes may change, including with amplitude. The same is true of a rotated receiving template. Each setup must use the same detector and clock on all rows. Constants can depend on T, the uniform seed bounds and template normalization. No usable numerical crossover follows.

**Proof.** The two rows 01 and 10 have opposite linear fields. Their exact average is therefore of order ε<sup>2</sup> in spatial C<sup>3</sup>. The [three integrations by parts](Interaction.md) give &#124;(p<sub>01</sub> + p<sub>10</sub>)/2&#124; ≤ C<sub>T</sub>ε<sup>2</sup>λ<sup>4</sup>. Both targets are −ε, so the average misses the target by at least ε − C<sub>T</sub>ε<sup>2</sup>λ<sup>4</sup>. At least one row incurs this error. The constant 1 in the relative bound is sharp at leading order. Outside the causal support of both free waves the linear field vanishes and the relative projection errors tend to 1.

With D<sub>λ</sub> the prescribed receiving tensor, the relative full error in the ball obeys

<p align="center"><img src="equations/d917c671cdc84f3d45cc.png" alt="(‖K_(ij)−εy_(ij)D_(λ)‖_(2))/(ε‖D_(λ)‖_(2))≥(&#124;p_(ij)−εy_(ij)&#124;)/(ε)" width="296"></p>

by Cauchy–Schwarz. Here the subscript ij labels a bit row, not tensor indices. The result gives a necessary test for a waveform. There is no requirement on where the rest of the history travels. An allowed input that itself differs from the target by a relative ρ can weaken the lower bound by at most ρ, by the triangle inequality.

A common scalar gain G applied to the projections must satisfy &#124;G&#124; ≥ (1 − δ)/(C<sub>T</sub>ελ<sup>4</sup>) to reach relative error δ &#60; 1. If a common constant offset is also allowed, the mixed difference (p<sub>00</sub> − p<sub>01</sub> − p<sub>10</sub> + p<sub>11</sub>)/4 still cancels both the linear field and the offset. Its required value is ε/2, so the numerator becomes 1/2 − δ for δ &#60; 1/2. A material amplifier or threshold detector would add an operation absent from the vacuum evolution.

## Expansion with a signed detuning

Write a, b ∈ &#123;+1, −1&#125; for the two signs and use the transverse-traceless seed

<p align="center"><img src="equations/e133a30ed5ccb998b76f.png" alt="P_(ε)=ε(aP+bQ)+ε^(2)(aU+bV)." width="306"></p>

Here P, U are supported in the first ball and Q, V in the second. Each belongs to a uniformly bounded family in H<sup>7</sup>. The spatial metric obtained by the conformal solve is identical for all four sign pairs because the supports are disjoint and the sign multiplies the entire pulse in each ball. Detuning is baked into the launches. There is no access to the input pair at readout.

On each fixed finite time interval, the [local argument](Harmonic.md#why-these-seeds-meet-the-regularity-condition) extends one order further. With subscripts now denoting signs,

<p align="center"><img src="equations/c80ba21a2f3173b9b6cb.png" alt="p_(ab)=ε(aA+bB)+ε^(2)(C+abM+aL+bR)+r_(ab),&#124;r_(ab)&#124;≤C_(T)ε^(3)λ^(4)." width="628"></p>

All six coefficients are O<sub>T</sub>(λ<sup>4</sup>) before the displayed amplitude factors. A, B are the linear overlaps of P, Q. L, R are the linear overlaps of U, V. C collects the self responses and the common initial metric correction. M is the mixed coefficient at second order. The mixed difference of the measured rows equals ε<sup>2</sup>M + O<sub>T</sub>(ε<sup>3</sup>λ<sup>4</sup>).

### Why the error estimate is uniform

1. The radial edge factor in each compact tensor has power at least seven. Derivatives up to order six vanish at the boundary, hence the weak derivatives of order seven are bounded and compactly supported. Rotations and bounded linear combinations preserve a uniform H<sup>7</sup> bound. The [initial conformal equation](Constraints.md) has ψ − 1 = O(ε<sup>2</sup>) on bounded spatial regions. This follows for any uniformly bounded seeds here by the Newton contraction with sufficiently small amplitude. The potential of the bounded compact density is uniformly bounded. The same estimate on the differentiated nonlinearity gives a Lipschitz factor O(ε<sup>2</sup>) on ψ ≥ 1.
2. With P<sub>1</sub> = aP + bQ, the density is <img src="equations/e4c70b7badb769629e7a.png" alt="ε^(2)&#124;P_(1)&#124;^(2)+O_(H^(7))(ε^(3))" width="130" align="middle">. Let ψ<sub>2</sub> be the decaying solution of Δψ<sub>2</sub> = −&#124;P<sub>1</sub>&#124;<sup>2</sup>/8. The Newton formula first gives ψ − 1 − ε<sup>2</sup>ψ<sub>2</sub> = O(ε<sup>3</sup>) in supremum norm. Interior estimates on nested fixed balls first give <img src="equations/8a75a6751414fe9d4abc.png" alt="ψ−1=O_(H^(9))(ε^(2))" width="122" align="middle"> and then the same H<sup>9</sup> bound at order three for the subtracted remainder. Indeed the source error from replacing ψ<sup>−7</sup> by one is of order four, and the detuning enters the density at order three. This gives the expansion of the cutoff harmonic state Y = (g − η, ∂<sub>t</sub>g, ∂<sub>i</sub>g) through second order with <img src="equations/ad424088e97ed0801833.png" alt="O_(H^(7))(ε^(3))" width="63" align="middle"> error.
3. Enlarge the cutoff to contain all backward cones through T with speeds below two. The energy argument at order seven gives Y = O<sub>T</sub>(ε) in H<sup>7</sup> and Y − εY<sub>1</sub> = O<sub>T</sub>(ε<sup>2</sup>) in H<sup>6</sup>. The corresponding time derivative bounds hold with one fewer spatial derivative by the evolution equation.
4. In the first-order system A<sup>μ</sup>(Y)∂<sub>μ</sub>Y = F(Y) define 𝒟 = A<sup>μ</sup>(0)∂<sub>μ</sub> − DF(0). Solve for the coefficient Y<sub>2</sub> using the quadratic initial data just derived and

<p align="center"><img src="equations/fabea4d81f79a0207a62.png" alt="DY_(2)=(1)/(2)D^(2)F(0)[Y_(1),Y_(1)]−DA^(μ)(0)[Y_(1)]∂_(μ)Y_(1)." width="394"></p>

The forcing lies in H<sup>6</sup>. Substituting the first variation into each quadratic term makes an error O<sub>T</sub>(ε<sup>3</sup>) in H<sup>5</sup>, since at most one derivative acts on a state factor. Smooth higher terms have the same bound by the Sobolev product estimate. The flat energy estimate for 𝒟 gives <img src="equations/d43d8af8eba1f47f104b.png" alt="‖Y−εY_(1)−ε^(2)Y_(2)‖_(H^(5))≤C_(T)ε^(3)" width="202" align="middle">. The smooth algebraic formula for K and H<sup>5</sup> ↪ C<sup>3</sup> give the same order in spatial C<sup>3</sup>. The cubic differential template contributes the factor λ<sup>4</sup> to every projected remainder. No lower bound on λ is needed. The second-order forcing in the leading signs is a sum of terms proportional to a<sup>2</sup> = b<sup>2</sup> = 1 or ab, while the detuning enters linearly. This proves the expansion.

### Which signs can work?

Let l = εA + ε<sup>2</sup>L, r = εB + ε<sup>2</sup>R, c = ε<sup>2</sup>C, m = ε<sup>2</sup>M. The smallest of the four desired signed readings of the truncated law c + la + rb + mab is

<p align="center"><img src="equations/4d7b93d79c9bfa7fd554.png" alt="min{m−c−&#124;l−r&#124;,−l−r−&#124;c+m&#124;}." width="368"></p>

The first entry tests 01 and 10. The second tests 00 and 11. The actual margin differs from this expression by at most C<sub>T</sub>ε<sup>3</sup>λ<sup>4</sup>.

With both leading overlaps zero and no detuning, rows 00 and 11 agree through second order while their targets are opposite. Thus a positive sign margin is at most C<sub>T</sub>ε<sup>3</sup>λ<sup>4</sup>. Their difference cancels any additive offset, so even with an offset the required common gain grows at least as (1 − δ)/(C<sub>T</sub>ε<sup>2</sup>λ<sup>4</sup>).

For a detuned receiver with A = B = C = 0 and L = R = −ℓ, the leading responses after division by ε<sup>2</sup> are

<p align="center"><img src="equations/930a33cb6cff7d443238.png" alt="(M−2ℓ,−M,−M,M+2ℓ)." width="271"></p>

They have the correct signs exactly when 0 &#60; M &#60; 2ℓ. A strict *continuum* margin at fixed width implies a positive sign margin for sufficiently weak launches. A numerical estimate of M alone cannot certify this premise. The table has zero mean. Multiplying by any scalar leaves its mean zero, whereas the target mean is −1/2 at unit amplitude. The worst relative amplitude error is at least 1/2. For ℓ = M &#62; 0, scaling the table by 1/(2M) attains that lower bound.

## Can another scalar alphabet work?

Suppose one real number carries an input. Let I encode zero and J one, with sup J &#60;  inf I. Assume both are nonempty and bounded. The same scalar gate G must send J × J into I and the other three Cartesian products into J. Each copy may receive any allowed amplitudes independently. Continuity allows us to take closures. The sets need not be intervals. Define endpoints, gap, span and widths by

<p align="center"><img src="equations/8d2a06c6d9c0638e8c1e.png" alt="q=minJ,Q=maxJ,p=minI,P=maxI," width="466"></p>

<p align="center"><img src="equations/c7e8266c9ce65d74361c.png" alt="d=p−Q,D=P−q,u=P−p,v=Q−q." width="521"></p>

Compare G with any function F(x, y) = axy + bx + cy + e affine separately in each input. Such a comparison allows arbitrary fixed gain and offset. It does not assert that an entire family of collisions has this form away from the tested signs.

### A bound from amplitude error

If &#124;G − F&#124; ≤ h on the logical rectangles then

<p align="center"><img src="equations/b411abb33f4b2741f23a.png" alt="du≤6Dh,dv≤8Dh." width="249"></p>

To see this fix Q as second operand. The difference F(Q, Q) − F(p, Q) is at least d − 2h. Constant slope implies F(q, Q) − F(P, Q) ≥ D(1 − 2h/d). Since F(P, Q) ≥ q − h, we get F(q, Q) ≥ P − h − 2hD/d.

Next fix q as first operand. The difference F(q, q) − F(q, P) is at most D + 2h. Hence F(q, Q) − F(q, p) ≤ d(1 + 2h/D). Since F(q, p) ≤ Q + h, this gives F(q, Q) ≤ p + h + 2hd/D. Combining bounds gives du ≤ 6Dh using d ≤ D.

Finally fix q as second operand. The same lower bound on the drop gives F(q, q) − F(Q, q) ≥ v(1 − 2h/d). This difference is at most u + 2h. Now use d + v ≤ D to obtain the second inequality. All these estimates use only a few endpoints. In particular an exactly separately affine scalar NAND gate can only support singleton code sets.

### A sharp bound from changes in slope

Suppose the remainder G − F has Lipschitz constant at most η in each argument while the other argument is fixed. This includes differences spanning the gap between code sets. If u + v &#62; 0, then

<p align="center"><img src="equations/850c5c48ff1f6d447895.png" alt="η≥(1−1/√(2))/(2)≈0.1464466094." width="307"></p>

Fix either operand anywhere in J. As the remaining input goes from Q to p, its output goes from I to J. This secant has slope at most −1. Every other secant in that same section has slope at most −1 + 2η, since the slope of F cancels. Put s = 1 − 2η and assume s &#62; 0. A positive input range of width u therefore forces v ≥ su. In J × J, increase both inputs successively from q to Q. Each step drops the output by at least sv, so u ≥ 2sv. Nonzero diameter forces 2s<sup>2</sup> ≤ 1, proving the bound. A small pointwise error at four input pairs gives no such Lipschitz estimate.

**Sharpness as an infimum.** Let s = 1/√2, 0 &#60; w &#60; 1, J = &#91;−w, 0&#93;, I = &#91;1, 1 + 2sw&#93;. On J × J take G = 1 − s(x + y). On I × J take G = −s(x − 1) and interchange variables on J × I. On I × I set G = 0. These rectangles map to the required intervals since 2s<sup>2</sup> = 1. Interpolate linearly in each variable over the gap. Subtract F = σ(x − 1)(y − 1) with σ = (1 + s)/2. For fixed y ∈ J, the three successive slopes of G are −s, −1 + sy, −s. For y ∈ I they are 0, s(y − 1), 0. Subtracting σ(y − 1) bounds all residual slopes by (1 − s)/2 + 2w including interpolated values in the gap. Symmetry handles the other direction. Let w decrease to zero. Translating both inputs and the output by −1/2 gives strict signs if preferred.

### A fragile exact code

For singleton values P &#62; Q, interpolation gives the unique separately affine NAND law

<p align="center"><img src="equations/11d4907c95792600da78.png" alt="F(x,y)=Q+((x−P)(y−P))/(P−Q)." width="295"></p>

In particular F<sub>g</sub>(x, y) = g(xy − x − y) works with P = 1, Q = −g, g = (√5 − 1)/2. Indeed g<sup>2</sup> + g = 1 and F<sub>g</sub>(x, −g) = 1 − g − x. This last identity preserves errors in magnitude. For mxy − ℓ(x + y) with m, ℓ &#62; 0, set x = (ℓ/m)X, y = (ℓ/m)Y and divide the answer by ℓ/m. An external multiplier g/ℓ then reduces the map to F<sub>g</sub>(X, Y). This illustration changes the physical assumptions. An asymmetric alphabet can change the input mass. A scalar multiplier does not supply a fresh gravitational packet. The zero-width conclusion concerns a fixed, memoryless, real-valued wire. Multiple modes or separate timing data require a different argument.

## Applying the slope test to the nonlinear gravitational reading

Suppose a scalar wire supplies amplitudes x, y in a fixed bounded range. Multiply each entire local packet by its own amplitude, including its signed detuning. Recompute the conformal factor at every pair. Mass can now vary. Feed back just the scalar

<p align="center"><img src="equations/2b677a6cd3147dfdf600.png" alt="G_(ε)(x,y)=b_(ε)+k_(ε)(p_(ε)(x,y))/(ε^(2)),&#124;k_(ε)&#124;≤K_(0)." width="385"></p>

The gain and bias are independent of the operands. In raw projection units this permits gain up to K<sub>0</sub>/ε<sup>2</sup>. A bound on the gain *after normalization* matters. If the mixed coefficient of the normalized projection tends to zero, division by that coefficient requires a separate estimate.

### Controlling differences between nearby launches

Use the expansion above with continuous x, y in place of signs. Keep x<sup>2</sup>, y<sup>2</sup> in the two self responses. Write r for the projected remainder. For two parameter pairs at distance d<sub>&#42;</sub> = &#124;x − x′&#124; + &#124;y − y′&#124;, let δ mean their difference. Then

<p align="center"><img src="equations/713b89494397ff7c46fa.png" alt="&#124;δr&#124;≤C_(T)ε^(3)λ^(3)d_(∗)." width="170"></p>

Here the same controls are used for both pairs. The bound follows by repeating the energy estimates one spatial derivative lower.

* Subtract the two Newton fixed-point equations. The compact source difference due to the amplitudes is O(ε<sup>2</sup>d<sub>&#42;</sub>). The part from the potential has supremum norm estimate after convolution at most Cε<sup>2</sup>‖δψ‖<sub>∞</sub>, which can be absorbed. After subtracting the quadratic coefficient the source difference is O(ε<sup>3</sup>d<sub>&#42;</sub>) since all detuning terms start at third order and the potential correction enters at fourth. Interior elliptic estimates and the same Sobolev products as above give initial H<sup>7</sup> difference bounds Cε<sup>j</sup>d<sub>&#42;</sub> for the state after subtracting orders strictly below j, for 1 ≤ j ≤ 3.
* Subtract the two evolution equations keeping one principal operator on the left. The difference of coefficients multiplying a differentiated state costs at most <img src="equations/8d62c57864ae9fa5b5fa.png" alt="C_(T)ε‖δY‖_(H^(6))" width="87" align="middle"> in H<sup>6</sup> by the uniform H<sup>7</sup> bound. Energy gives <img src="equations/911c4fe411e8433d239c.png" alt="‖δY‖_(H^(6))≤C_(T)εd_(∗)" width="124" align="middle">. Its time derivative has the same order in H<sup>5</sup> by the equation.
* In the flat equation for Y − εY<sub>1</sub>, every source product has at least two state factors and at most one derivative. Its difference is O<sub>T</sub>(ε<sup>2</sup>d<sub>&#42;</sub>) in H<sup>5</sup>. Energy gives this bound for the state remainder too, and its time derivative is controlled in H<sup>4</sup>. Subtract the quadratic coefficient next. Every remaining term is cubic or has a factor Y − εY<sub>1</sub> paired with a first-order factor, allowing one derivative. Taking differences now costs O<sub>T</sub>(ε<sup>3</sup>d<sub>&#42;</sub>) in H<sup>4</sup>. The flat energy bound and the algebraic formula for K give this same estimate for the curvature remainder in H<sup>4</sup> ↪ C<sup>2</sup>.
* Move two of the three template derivatives onto that remainder. The template norm denominator contributes 1/λ, its amplitude contributes 1/λ and the change of volume contributes λ<sup>3</sup>. Each transferred derivative adds one power of λ. This proves the estimate.

Consequently the normalized remainder has partial Lipschitz constant at most C<sub>T</sub>K<sub>0</sub>ελ<sup>3</sup>. This argument controls changes even on code sets that shrink with ε. The four sign readings by themselves give no such bound.

### Two consequences for the proposed gates

**The pure pair with a signed detuning.** For D on the left and R on the right the [reflection identities](NullGeometry.md#which-nonlinear-terms-survive) kill the two pure quadratic coefficients separately. Reflection in z negates the undetuned reading when x changes sign with y fixed. In particular the pure left response is odd and the pure right response vanishes. Detuning contributes only linear terms in x, y at second order. Thus the normalized law through second order is separately affine. The sharp slope test excludes any bounded separated scalar codes of nonzero diameter for all sufficiently small ε within the fixed amplitude and gain bounds. This holds regardless of the sign of the mixed coefficient.

**The rotated pair with equal output magnitudes.** Use the [calibrated controls](NullGeometry.md#equal-readings-in-magnitude-at-a-chosen-clock-and-width) at a fixed width and time with fixed qm &#62; 0. Here q denotes the right-to-left launch ratio, superseding the endpoint notation above. Write M<sub>ε</sub> for the mixed coefficient of the actual four readings, including amplitude factors. For exact calibration G<sub>ε</sub> = p<sub>ε</sub>/(2M<sub>ε</sub>), the gain condition holds because M<sub>ε</sub>/ε<sup>2</sup> = qm + O(ε). The two rotated self terms are in the ratio 1:q<sup>2</sup> and sum at leading order to −qm before dividing by 2qm. Thus with α = 1/(1 + q<sup>2</sup>) the leading normalized law is

<p align="center"><img src="equations/dcb1c054047695e836c9.png" alt="F(x,y)=(xy−x−y−αx^(2)−(1−α)y^(2))/(2)." width="376"></p>

The partial Lipschitz constants of G<sub>ε</sub> − F are O<sub>T</sub>(ε) on fixed bounded ranges. This includes the effect of the O(ε) calibration shifts since the polynomial coefficients are smooth in those controls.

Take any bounded positive and negative code sets containing +1 and −1 respectively. Write η for the residual partial Lipschitz bound. Since F(t, t) = −t, varying both negative inputs together forces u ≥ (1 − 2η)v. Next choose the variable whose square has the larger weight β =  max(α, 1 − α) ≥ 1/2. Hold the other input at −1. Between the positive endpoints p, P the secant slope of F is −1 − β(p + P)/2 ≤ −5/4 since P ≥ 1. Hence v ≥ (5/4 − η)u, trivially also when u = 0. For η ≤ 1/20 the two factors multiply to at least 1.08. Both diameters must vanish. Even an exactly calibrated four-row scalar reading therefore fails this robustness test at sufficiently small amplitude.

These conclusions assume each operand independently multiplies its whole input waveform and the same scalar law is used again. A wire carrying other modes or using a different amplitude encoding requires a separate test. They give no numerical threshold for the launch amplitude.

## Reproduce the finite checks

~~~bash
lean formal/WeakGate.lean
python3 experiments/localized/scalar_gate.py
~~~

[WeakGate.lean](../formal/WeakGate.lean) checks the signed margin and finite algebra, including the endpoint bounds after clearing rational denominators and the final width inequality for the slope test. The continuum estimates and the passage to extremal points are written arguments. [scalar_gate.py](../experiments/localized/scalar_gate.py) uses exact rational arithmetic to test seven piecewise bilinear examples. The map on each rectangle is a convex combination of its corner values. Each partial slope is affine in the opposite coordinate, so checking cell corners bounds the Lipschitz constants throughout the domain.
