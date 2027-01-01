# How much curvature does one restored pulse require?

Shrink every length and duration of a pulse by four. For a scaled copy, its extrinsic curvature grows by four and its magnetic Weyl curvature grows by sixteen. The spatial volume shrinks by 64. The integral of squared magnetic curvature over the **whole pulse in spacetime** stays the same.

The issue is whether a clever waveform can beat this scaling. We give a test for which a single successful reading over a pulse duration forces a positive cost, even if the field looks very different from a perfect copy. This limits the number of usable pulses when the spacetime integral of squared curvature is bounded. Finite ADM energy alone supplies no such bound here.

## A local test on a vacuum slice

Let g be the spatial metric on an oriented slice, K its extrinsic curvature and H the magnetic part of the Weyl tensor relative to its unit normal. Choose the sign convention

<p align="center"><img src="equations/3191c5d9b202cc0584d3.png" alt="H_(ij)=(curl_(g)K)_(ij)=ϵ_(i)^(kl)∇_(k)K_(lj)." width="283"></p>

This is the vacuum Codazzi identity, up to orientation and sign choices. See [Jezierski and Smołka, Theorem 3.2](https://arxiv.org/pdf/2005.06515#page=6). The tensor H is symmetric. All norms and volume elements below use g unless the Euclidean chart is specified.

In a port region Ω, choose a compactly supported smooth symmetric test tensor V. Form

<p align="center"><img src="equations/a8d9180c1ecfda498121.png" alt="D=symcurl_(g)V,N=∫_(Ω)&#124;D&#124;^(2)dV_(g),J=∫_(Ω)&#124;V&#124;^(2)dV_(g),  /  p=(1)/(N)∫_(Ω)D:KdV_(g)." width="537"></p>

Use a test with N &#62; 0. A copy K = aD would read a. A physical gate would still have to produce an admissible state and supply a way to register the port. This metric-dependent test does not presume that D solves the constraints.

Integration by parts moves the curl across the pairing. The volume tensor is parallel and swapping its first and third indices cancels the minus sign. Compact support removes the boundary term. Therefore

<p align="center"><img src="equations/e476b1feaa7eacfd8231.png" alt="Np=∫_(Ω)D:KdV_(g)=∫_(Ω)V:HdV_(g)." width="329"></p>

Two applications of Cauchy–Schwarz give local lower bounds

<p align="center"><img src="equations/bb84e3d84677c64980fe.png" alt="X=∫_(Ω)&#124;K&#124;^(2)dV_(g)≥Np^(2),Y=∫_(Ω)&#124;H&#124;^(2)dV_(g)≥(N^(2))/(J)p^(2)." width="497"></p>

Radiating the computational history outside the port leaves both bounds intact. Any field still inside the port enters the total reading. Passing this test says nothing about separating the history from the reusable state.

## What compression buys and costs

Consider geometrically similar receivers. In coordinates x = c + λy, copy the component functions g<sub>λ</sub>(x) = g(y) and V<sub>λ</sub>(x) = V(y), with λ &#62; 0. This describes a change of physical scale. Both derivatives and connection coefficients acquire one inverse length, giving D<sub>λ</sub>(x) = D(y)/λ. Thus N<sub>λ</sub> = λN and J<sub>λ</sub> = λ<sup>3</sup>J. For &#124;p&#124; ≥ a &#62; 0,

<p align="center"><img src="equations/c7a75ae81e40375f975b.png" alt="X≥Aλ,Y≥B/λ,A=a^(2)N,B=a^(2)N^(2)/J." width="508"></p>

For m disjoint ports on the **same slice**, sum the local integrals. Arbitrary positive widths obey

<p align="center"><img src="equations/76cb760205f8ddbd348c.png" alt="X_(tot)Y_(tot)≥AB(∑_(i)λ_(i))(∑_(i)λ_(i)^(−1))≥m^(2)AB." width="416"></p>

The difference between the product of the sums and m<sup>2</sup> is <img src="equations/5fdb8bebe2a866fecc68.png" alt="∑_(i&lt;j)(λ_(i)−λ_(j))^(2)/(λ_(i)λ_(j))" width="161" align="middle">. Under a cap X<sub>tot</sub> ≤ X<sub>0</sub>, equal widths X<sub>0</sub>/(mA) minimize the *required lower bound* on Y<sub>tot</sub>, yielding m<sup>2</sup>AB/X<sub>0</sub>. An Einstein solution need not attain these simultaneous minima. Different receiver shapes also work. Cauchy–Schwarz gives <img src="equations/fc492c81a3de74f784ee.png" alt="√(X_(tot)Y_(tot))≥∑_(i)p_(i)^(2)N_(i)^(3/2)/√(J_(i))" width="205" align="middle"> using each port's actual norms.

For a binary layer with m = 2<sup>d</sup> and widths k<sup>−d</sup>, the bounds are A(2/k)<sup>d</sup> and B(2k)<sup>d</sup>. Here is the case k = 4 in units of the respective depth-zero bounds. The final column integrates the second bound over one pulse width in time with unit lapse.

| Depth | Simultaneous ports | X / A bound | Y / B bound | Integrated Y / B bound |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 1 |
| 1 | 2 | 1/2 | 8 | 2 |
| 2 | 4 | 1/4 | 64 | 4 |
| 4 | 16 | 1/16 | 4,096 | 16 |
| 8 | 256 | 1/256 | 16,777,216 | 256 |

A decreasing lower bound on X does not guarantee small X. Values on different slices cannot be added as simultaneous costs.

## Counting events in finite time

Use one regular foliation with lapse α ≥ α<sub>0</sub> &#62; 0 on the receiver regions. Count a port event when &#124;p(t)&#124; ≥ a for a time of at least τλ in its worldtube. All we need of its geometry is a uniform lower bound N(t)<sup>2</sup>/J(t) ≥ b/λ, with b &#62; 0. The preceding scaled receivers have b = N<sup>2</sup>/J. Integrating the slice inequality gives

<p align="center"><img src="equations/01521885064a349c49c8.png" alt="∫_(tube)&#124;H&#124;^(2)dV_(4)=∫∫_(Ω(t))α&#124;H&#124;^(2)dV_(g)dt≥α_(0)τba^(2)." width="419"></p>

The same result holds for a temporal matched filter. For a nonzero real square-integrable weight w supported within the event in scaled time s = (t − t<sub>0</sub>)/λ, a reading <img src="equations/e0f94c95b8ac1568d91c.png" alt="&#124;∫w(s)p(t_(0)+λs)ds&#124;≥a" width="177" align="middle"> implies <img src="equations/6574f144e34e9ce7ed71.png" alt="∫p(t)^(2)dt≥λa^(2)/‖w‖_(2)^(2)" width="158" align="middle">. Replace τ by 1/‖w‖<sub>2</sub><sup>2</sup>. An instantaneous peak alone gives no duration estimate.

If at most r event tubes cover any spacetime point and W is the integral of &#124;H&#124;<sup>2</sup> over their union, then the total number n of events satisfies

<p align="center"><img src="equations/fdeec39a632fba3efe44.png" alt="nα_(0)τba^(2)≤rW." width="173"></p>

Even a single chain of accelerating pulses would require infinite W under these uniform assumptions. For a binary tree starting with one event at depth zero, n = 2<sup>d+1</sup> − 1 through depth d. The bound counts restored outputs, so a two-output gate contributes two events when both pass independently.

This rules out such an infinite cascade inside a compact regular spacetime region with bounded curvature in the chosen frame. A singular limit can have infinite W. A vanishing lapse, degenerating receiver norms, shrinking signal thresholds or unbounded overlap can also invalidate the count. The integral depends on the foliation and is nonnegative. It is distinct from a signed Lorentzian curvature invariant and from energy measured at infinity.

### Where ADM energy enters

For the [maximal conformally flat data](Constraints.md), g = ψ<sup>4</sup>δ, K = ψ<sup>−2</sup>P, ρ = &#124;P&#124;<sub>δ</sub><sup>2</sup> and 1 ≤ ψ ≤ 17/16. Direct contraction gives

<p align="center"><img src="equations/df359a3dbf81c3012353.png" alt="X_(all)=∫ρψ^(−6)d^(3)x≤(17)/(16)∫ρψ^(−7)d^(3)x=17πm_(ADM)." width="452"></p>

Thus on a slice satisfying these hypotheses, 17πm<sub>ADM</sub>Y<sub>tot</sub> ≥ m<sup>2</sup>AB for the simultaneous scaled ports. The energy comparison is specific to those slice hypotheses. Applying it to arbitrary later slices would require a separate proof.

## The fixed coordinate receiver in the collision test

The [collision calculation](Interaction.md) uses Euclidean contractions in one chart, even when the physical metric has evolved. Write S = symcurl<sub>δ</sub>. With the [seed operators](Constraints.md) A<sub>i</sub> = (e × ∇)<sub>i</sub>, B = ∇ × A and f = (1 − &#124;x&#124;<sup>2</sup>)<sub>+</sub><sup>10</sup>/720, let

<p align="center"><img src="equations/be7bba1d0b42ea849bb1.png" alt="U_(ij)=A_(i)A_(j)f,V=2U^(TF),T_(ij)=(A_(i)B_(j)+A_(j)B_(i))f." width="468"></p>

Here TF removes the Euclidean trace. The symmetric curl of a multiple of the metric vanishes, so SV = T. At width λ, this gives exactly the previous coordinate test D<sub>λ</sub> = T((x − c)/λ)/λ. The same argument bounds <img src="equations/305220ddba26825fa5c8.png" alt="Y_(E)=∫_(&#124;x−c&#124;&lt;λ)&#124;SK&#124;^(2)d^(3)x" width="168" align="middle">. This integral uses coordinate derivatives. It is possible to sharpen the constant by choosing the least-norm potential for the same test.

### Optimal compact potential

On the unit ball set h = Δ<sub>⊥</sub>f = (Δ − ∂<sub>e</sub><sup>2</sup>)f, <img src="equations/f9babcc936f83e11fa42.png" alt="I=∫h^(2)" width="65" align="middle"> and <img src="equations/700a4a65a1ab52a9ceb6.png" alt="J=∫&#124;V&#124;^(2)" width="79" align="middle">. For a scalar w in H<sup>2</sup><sub>0</sub> of the ball, extend by zero. Both w and its normal derivative vanish on the boundary. Then V<sub>w</sub> = 2(U + ∇<sup>2</sup>w)<sup>TF</sup> still has SV<sub>w</sub> = T in distributions, because derivatives commute. Integration by parts gives ‖U‖<sub>2</sub><sup>2</sup> = I, <img src="equations/8acdcc4d56c82ad536e7.png" alt="∫U:∇^(2)w=0" width="106" align="middle"> and ‖∇<sup>2</sup>w‖<sub>2</sub><sup>2</sup> = ‖Δw‖<sub>2</sub><sup>2</sup>. Expanding the trace gives

<p align="center"><img src="equations/2423a5452eaddfc103b4.png" alt="J=8I/3,  /  ‖V_(w)‖_(2)^(2)=(8)/(3)(I+‖Δw‖_(2)^(2)−⟨h,Δw⟩)=2I+(8)/(3)‖Δw−h/2‖_(2)^(2)." width="529"></p>

Take r = &#124;x&#124;, P<sub>2</sub> = (3 cos<sup>2</sup> θ − 1)/2 with θ measured from e. Put <img src="equations/ecef978afcc9a33744f0.png" alt="q(r)=r^(−3)∫_(0)^(r)u^(2)f(u)du" width="167" align="middle"> with its continuous center value and Q = q(1). A minimizing correction is

<p align="center"><img src="equations/00f7278a0b362b59b1fc.png" alt="w_(∗)=(f)/(3)+(q−(f)/(3)+(Q)/(2)(5r^(4)−7r^(2)))P_(2)." width="368"></p>

Indeed q − f/3 = O(r<sup>2</sup>) at the center and q′(1) = −3Q. The boundary value and normal derivative vanish. For a monomial r<sup>j</sup>P<sub>ℓ</sub> the Laplacian gives &#91;j(j + 1) − ℓ(ℓ + 1)&#93;r<sup>j−2</sup>P<sub>ℓ</sub>. Substitution gives Δw<sub>&#42;</sub> − h/2 = 35Qr<sup>2</sup>P<sub>2</sub> inside. This residual is harmonic and therefore orthogonal to every Δw with w ∈ H<sup>2</sup><sub>0</sub>. Pythagoras proves optimality in this class. Since <img src="equations/87ef5f1683e2da869357.png" alt="∫r^(4)P_(2)^(2)d^(3)x=4π/35" width="143" align="middle">,

<p align="center"><img src="equations/dd22b952891058f90e12.png" alt="J_(∗)=‖V_(w_(∗))‖_(2)^(2)=(3J)/(4)+(1120π)/(3)Q^(2)." width="299"></p>

**Why this exhausts the compact symmetric potentials.** Any difference of two such potentials lies in the distributional kernel of S after extension by zero. Discard its trace, which increases the squared norm if retained. At a nonzero Fourier frequency ξ, a symmetric matrix in the kernel commutes with the skew matrix ξ ×. In a basis along ξ it is scalar on the perpendicular plane and has no mixed entries. Its trace-free part is a multiple of (ξ ⊗ ξ)<sup>TF</sup>. Thus every trace-free difference Z equals (∇<sup>2</sup>u)<sup>TF</sup> with

<p align="center"><img src="equations/b7d1211104980694c02d.png" alt="u^(^)(ξ)=−(3ξ^(i)ξ^(j)Z^(^)_(ij)(ξ))/(2&#124;ξ&#124;^(4))." width="208"></p>

Here the transform uses ∂<sub>j</sub> ↦ iξ<sub>j</sub>. Compact L<sup>2</sup> support makes <img src="equations/c53c95689bb423f5a0cd.png" alt="Z^(^)" width="18" align="middle"> bounded. The low-frequency singularity O(&#124;ξ&#124;<sup>−2</sup>) is locally integrable in three dimensions and the high-frequency part gives H<sup>2</sup> regularity, so u ∈ H<sup>2</sup><sub>loc</sub>. Outside the ball the Hessian is a multiple of the identity. Taking a divergence shows Δu is constant there. Subtract the resulting quadratic polynomial including its affine terms. The remainder vanishes outside the ball and restricts to H<sup>2</sup><sub>0</sub> inside. This proves the claim.

For unrestricted smooth symmetric K on a neighborhood of the closed ball, the resulting one-port Y<sub>E</sub> constant is sharp. The orthogonal complement of the range of K ↦ SK in the ball consists exactly of the zero-extended kernel just characterized, by distributional integration by parts. The minimizing potential is orthogonal to that kernel, hence a limit in L<sup>2</sup> of fields SK. Such a sequence approaches equality in Cauchy–Schwarz. This argument allows arbitrary symmetric fields. The vacuum constraints could increase the required cost.

### Exact constants and the third derivative

For radial f, Plancherel and the angular average ⟨sin<sup>4</sup> θ⟩ = 8/15 give <img src="equations/46b7832d85fae1ab9efe.png" alt="N=∫&#124;T&#124;^(2)=(16/15)∫&#124;∇Δf&#124;^(2)" width="222" align="middle">. With <img src="equations/fe0514e068032247c304.png" alt="F=∫f^(2)" width="69" align="middle">, exact polynomial integration yields

<p align="center"><img src="equations/46ce5dd348e465a0dc48.png" alt="N≃0.01568845662,N/J=273/5,J_(∗)≃0.00021581316." width="577"></p>

For the coordinate receiver at width λ, write <img src="equations/4cd02f80b92fd73fac79.png" alt="L:K=∑_(ij)(A_(i)B_(j)+A_(j)B_(i))K_(ij)" width="219" align="middle">. Then

<p align="center"><img src="equations/da47cc6ac40a1996385c.png" alt="Y_(E)≥(N^(2))/(J_(∗))(p^(2))/(λ),(N^(2))/(J_(∗))≃1.140466448,  /  ∫_(&#124;x−c&#124;&lt;λ)&#124;L:K&#124;^(2)d^(3)x≥(N^(2))/(F)(p^(2))/(λ^(5)),(N^(2))/(F)≃2244.212056." width="499"></p>

For the second inequality, move all three derivatives onto K. The [exact pairing](Interaction.md) is <img src="equations/bca723e7e3734d40844a.png" alt="Np=−λ^(4)∫f(y)(L:K)(c+λy)d^(3)y" width="256" align="middle">. Apply Cauchy–Schwarz and change variables. The result also holds for a square-integrable weak derivative combination. At fixed amplitude, each halving of width costs a factor 32 in this integrated squared derivative.

### Relating the chart to curvature

For clarity write C<sub>ij</sub> = &#91;ikl&#93;∂<sub>k</sub>K<sub>lj</sub>, using the alternating symbol. Let R<sub>ij</sub> = &#91;ikl&#93;Γ<sup>m</sup><sub>kj</sub>K<sub>lm</sub>. Expanding the covariant derivative gives <img src="equations/7e71ff17a0ef468a8ef1.png" alt="C=√(detg)g^(−1)H+R" width="161" align="middle">. The connection acting on the first index of K cancels by antisymmetry. Diagonalize g in a Euclidean orthonormal basis with eigenvalues d<sub>i</sub>. Then <img src="equations/cd11b73bf9c0dd540039.png" alt="∑_(ij)H_(ij)^(2)/d_(i)^(2)≤(maxd_(i)/mind_(i))&#124;H&#124;_(g)^(2)" width="246" align="middle">. Since symmetrization decreases the norm,

<p align="center"><img src="equations/6b993e6434c022e032ed.png" alt="(N&#124;p&#124;)/(√(λJ_(∗)))≤√(Y_(E))≤√(b_(g)Y)+‖R‖_(L^(2)(d^(3)x)),b_(g)=sup_(Ω)√(detg)(maxd_(i))/(mind_(i))." width="594"></p>

A chart reading alone cannot distinguish physical curvature from the connection contribution. For example, if ‖R‖<sub>2</sub> is at most half the left side, then Y ≥ N<sup>2</sup>p<sup>2</sup>/(4b<sub>g</sub>λJ<sub>&#42;</sub>).

### A curvature bound for the actual constrained launches

There is a useful exception to the chart ambiguity. On a conformal slice g = σ<sup>2</sup>δ the symmetric curl obeys

<p align="center"><img src="equations/e1357d364f0729e89e4f.png" alt="symcurl_(g)(σV)=SV." width="207"></p>

To see this, set u<sub>k</sub> = ∂<sub>k</sub> log σ. The connection is Γ<sup>m</sup><sub>kj</sub> = δ<sup>m</sup><sub>k</sub>u<sub>j</sub> + δ<sup>m</sup><sub>j</sub>u<sub>k</sub> − δ<sub>kj</sub>u<sup>m</sup>. The factor σ<sup>−1</sup> from the volume tensor cancels the multiplier on V. After contraction with &#91;ikl&#93;, the connection on the first tensor index vanishes. On the second index the term with u<sub>k</sub> cancels the derivative of the multiplier, the term with u<sub>j</sub> contracts a symmetric tensor against the alternating symbol, and the remaining term &#91;ijl&#93;u<sup>m</sup>V<sub>lm</sub> drops out on symmetrization. This identity also holds distributionally for the zero-extended potential.

Use σ = ψ<sup>2</sup>, 1 ≤ σ ≤ s = (17/16)<sup>2</sup> as in the initial construction, and set T<sub>λ</sub> = T((x − c)/λ)/λ. The launch has K = ±aσ<sup>−1</sup>T<sub>λ</sub> within its own ball. Take a positive amplitude consistent with the stated conformal factor bound. Use the curved potential <img src="equations/ee790140fcc603ff02f6.png" alt="σV_(w_(∗))((x−c)/λ)" width="117" align="middle">, whose symmetric curl equals T<sub>λ</sub>. Its squared norm integrated against dV<sub>g</sub> is at most sλ<sup>3</sup>J<sub>&#42;</sub>. Its symmetric curl pairs with the launch with absolute value <img src="equations/2589d3acfeca1868228f.png" alt="a∫σ^(−2)&#124;T_(λ)&#124;_(δ)^(2)d^(3)x≥aλN/s^(2)" width="191" align="middle">. Therefore the actual magnetic curvature satisfies

<p align="center"><img src="equations/3bec6bcea8805c997cd0.png" alt="Y≥(a^(2))/(s^(5)λ)(N^(2))/(J_(∗))&gt;0.62200(a^(2))/(λ)." width="268"></p>

Both initial balls satisfy this estimate separately for a = 1. As the whole launch is scaled down, its ADM mass falls linearly while this curvature cost rises inversely. This is a result about the initial states. The fields delivered to a child at a later time could depart from the conformal ansatz.

## Absolute noise and reproducibility

Ideal codewords ±aD<sub>λ</sub> have separation 2a√(λN) in the corresponding spatial L<sup>2</sup> norm. Against arbitrary additive errors of norm at most η, a guaranteed bit decision requires η &#60; a√(λN). Otherwise both words can become the zero field. Below that threshold the sign of the pairing suffices for these ideal words. At depth d this requires k<sup>d</sup>η<sup>2</sup> &#60; a<sup>2</sup>N. The noise model is absolute and adversarial. It gives no general detector limit for relative errors or a physical readout at infinity.

Run the [exact rational calculation](../experiments/localized/scaling.py) from the repository root.

~~~bash
python3 experiments/localized/scaling.py
lean formal/Scaling.lean
~~~

The script checks the conformal identity on a tensor basis. It verifies the clamped polynomial and harmonic residual, then computes radial integrals as rational multiples of π. [Scaling.lean](../formal/Scaling.lean) proves the algebra of the trace and square completion, finite port aggregation and the duration count with an assumed overlap budget. The ordered inequalities there use natural numbers and admit rational instances by clearing denominators. It also checks the scalar collision under noise and rational normalization identities. The continuum arguments, including the link to vacuum geometry, are given on this page.
