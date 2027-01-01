# A positive interaction just after first contact

Read the [polarizations and sign convention](NullGeometry.md) first. A receiver pairs the extrinsic curvature with D<sub>λ</sub>(x) = T<sub>z</sub>((x − c)/λ)/λ and divides by λN where N = ‖T<sub>z</sub>‖<sub>2</sub><sup>2</sup>. This test uses a harmonic time slice and the flat coordinate volume. It probes one number in the interior. The two centers are c = (0, ±3/2, 0).

## First contact theorem

Fix 0 &#60; λ ≤ 1 and let L = 3/2, y<sub>&#42;</sub> = L − λ, <img src="equations/dae2f0c96de538ace44c.png" alt="r=√(L^(2)+y_(∗)^(2))" width="104" align="middle"> and t<sub>&#42;</sub> = r − 1. For the ordered pair D, R, the mixed coefficient vanishes through t<sub>&#42;</sub>. At T = t<sub>&#42;</sub> + δ,

<p align="center"><img src="equations/3eb816787c37d6ba45ae.png" alt="m(T,λ)=H_(λ)δ^(49/2)+o(δ^(49/2)),H_(λ)&gt;0." width="385"></p>

At λ = 7/8 this gives two equal scalar NAND signs in a regular vacuum development for small positive δ followed by sufficiently small positive ε. No lower bound on a practical signal is implied.

## Why the second variation suffices

For bounded mixtures the Newton contraction constant is O(ε<sup>2</sup>). The four masses coincide and are finite. Repeat the local estimate in [the harmonic estimate](Harmonic.md) at regularity H<sup>7</sup>, available because weak seventh derivatives of the compact seeds are bounded. Write the first-order system as <img src="equations/04b998f4b42e910ac66a.png" alt="Y_(t)=LY+B(Y,Y)+O_(H^(6))(ε^(3))" width="215" align="middle"> where ℬ is bilinear with at most one spatial derivative. The linear estimate gives <img src="equations/a414814aaba4151c708e.png" alt="Y−εY_(1)=O_(H^(6))(ε^(2))" width="139" align="middle">. Replacing both arguments in ℬ by εY<sub>1</sub> then costs <img src="equations/aee2054e7117f772bb1e.png" alt="O_(H^(5))(ε^(3))" width="63" align="middle">. Taylor expansion of the conformal data to this order follows by inserting ψ<sup>−7</sup> = 1 + O(ε<sup>2</sup>) in the Newton integral and using interior elliptic estimates. Integrating once more gives the second-order expansion with <img src="equations/aee2054e7117f772bb1e.png" alt="O_(H^(5))(ε^(3))" width="63" align="middle"> remainder, also for K by smooth composition.

At first order the lapse and shift variations vanish and the spatial perturbations are TT. At second order the lapse enters the evolution of K through a Hessian and the shift enters the metric equation through a symmetrized gradient. Both vanish against flat TT tests, as does the longitudinal part of the linearized Ricci tensor. Thus the mixed term of [the retarded response](Interaction.md) applies in harmonic coordinates. The initial metric has no mixed coefficient. Detuning contributes only linear responses at this order.

## Where can the product be seen?

At integration time t the point (x, y, z) must lie within 1 + t of both launch centers and within λ + T − t of the upper receiver. Hence y ≥ y<sub>&#42;</sub> − (T − t) and

<p align="center"><img src="equations/2d76f765ff71c1d041ec.png" alt="1+t≥√((L+&#124;x&#124;)^(2)+y^(2)+z^(2))≥r+u&#124;x&#124;+v(y−y_(∗)),u=L/r,v=y_(∗)/r." width="676"></p>

Thus (1 − v)(T − t) + u&#124;x&#124; ≤ δ. Equality at δ = 0 requires t = T and (x, y, z) = (0, y<sub>&#42;</sub>, 0). For δ &#62; 0 small, y − y<sub>&#42;</sub> = O(δ) and z<sup>2</sup> = O(δ). Use

<p align="center"><img src="equations/97bec347e2d04d25c930.png" alt="(x,y,z,T−t)=(δX,y_(∗)+δY,√(δ)Z,δw),w≥0." width="470"></p>

The scaled domain stays bounded. The two advancing wave depths and the two receiver depths, divided by δ, tend to

<p align="center"><img src="equations/00b8591d8f51e70d6b0a.png" alt="d_(L,R)=1−w∓uX−vY−Z^(2)/(2r),e_(±)=Y−Z^(2)/(2λ)±w." width="575"></p>

Hereafter powers of these depths use their positive parts. For the radial potential f = (1 − ρ<sup>2</sup>)<sub>+</sub><sup>10</sup>/720 centered at either source, spherical averaging gives, with q<sub>±</sub> = (1 − (ρ ± t)<sup>2</sup>)<sub>+</sub>,

<p align="center"><img src="equations/e035cffd63adf3ba6585.png" alt="S_(t)f=(q_(−)^(11)−q_(+)^(11))/(31680ρ),C_(t)f=((ρ−t)q_(−)^(10)+(ρ+t)q_(+)^(10))/(1440ρ)." width="473"></p>

Both branches matter for the backward test, whose propagation time shrinks to zero.

## Computing the sign of the first interaction

Write h<sup>L</sup> = −2S<sub>t</sub>D<sub>L</sub>, h<sup>R</sup> = −2S<sub>t</sub>R<sub>R</sub> and W = C<sub>T−t</sub>D<sub>λ</sub>. Define

<p align="center"><img src="equations/7b77c234559252b2b34e.png" alt="G(n,H)_(kij)=(n_(i)H_(jk)+n_(j)H_(ik)−n_(k)H_(ij))/2,Γ^(i)=G(∇,h^(i))(i=L,R)." width="645"></p>

Here superscripts L, R label waves. After moving the derivative off the test by transversality, the integrand for λNm is

<p align="center"><img src="equations/8f311085da59ae364230.png" alt="−W_(ij)(h_(km)^(L)∂_(k)Γ_(mij)^(R)+h_(km)^(R)∂_(k)Γ_(mij)^(L)+2Γ_(kjm)^(L)Γ_(mik)^(R)+h^(˙)_(im)^(L)h^(˙)_(mj)^(R))." width="500"></p>

The last two products already include both assignments by symmetry of W.

## Leading tensors

Use n<sub>L,R</sub> = (±u, v, 0) and j<sub>L,R</sub> = (−v, ±u, 0), where the upper sign denotes left. Write xy for the dyad e<sub>x</sub> ⊗ e<sub>y</sub> in the formulas below. Set

<p align="center"><img src="equations/b6a87d19d2812a174bac.png" alt="A=j_(L)z+zj_(L),B=j_(R)j_(R)−zz,P=xz+zx." width="478"></p>

For a radial function g, the highest derivative in T<sub>e</sub>(g) multiplies the symmetrized product of e × n and e − (e · n)n (sum of both orders). Applying three derivatives to the preceding radial formulas gives

<p align="center"><img src="equations/0d089148d748c360ae6f.png" alt="δ^(−8)(h^(L),h^(R))⟶(128)/(r)(d_(L)^(8)(u^(2)−v^(2))/(√(3))A,d_(R)^(8)(2u)/(√(3))B),  /  δ^(−7)W⟶−(512)/(λ^(8))(e_(+)^(7)+e_(−)^(7))P." width="432"></p>

A time derivative on a launch replaces d<sup>8</sup> by 8d<sup>7</sup> and lowers the power of δ by one. A spatial derivative adds the factor −n<sub>k</sub> to this rule. Two spatial derivatives give 56d<sup>6</sup>n<sub>k</sub>n<sub>m</sub> at order δ<sup>6</sup>. These limits follow by differentiating before scaling. Distances stay away from zero, so lower radial derivatives vanish after scaling and convergence is uniform on the bounded box.

## Contraction and moment

Integrating in X gives the same factor for 56d<sub>L</sub><sup>8</sup>d<sub>R</sub><sup>6</sup>, its interchange and 64d<sub>L</sub><sup>7</sup>d<sub>R</sub><sup>7</sup> by 56(8&#33;)(6&#33;) = 64(7&#33;)<sup>2</sup>. With G<sub>L</sub> = G(n<sub>L</sub>, A), G<sub>R</sub> = G(n<sub>R</sub>, B), direct substitution using u<sup>2</sup> + v<sup>2</sup> = 1 gives

<p align="center"><img src="equations/f853425ada9b90277ab2.png" alt="P_(ij)A_(km)n_(R,k)G_(R,mij)=P_(ij)B_(km)n_(L,k)G_(L,mij)  /  =2P_(ij)G_(L,kjm)G_(R,mik)=P_(ij)A_(im)B_(mj)=2u^(2)v." width="536"></p>

The measure contributes δ<sup>7/2</sup> and the three differentiated profiles contribute δ<sup>21</sup>. Dominated convergence now yields

<p align="center"><img src="equations/b4bff5c1a18300a98b90.png" alt="H_(λ)=(512)/(λ^(9)N)((1024)/(r))^(2)(2u(u^(2)−v^(2)))/(3)8u^(2)v∫_(w≥0)d_(L)^(7)d_(R)^(7)(e_(+)^(7)+e_(−)^(7))dXdYdZdw." width="649"></p>

All factors are positive, with the integrand positive on an open set near X = Z = 0 and small Y &#62; w &#62; 0.

## Order of limits

At λ = 7/8, t<sub>&#42;</sub> = 5/8, set <img src="equations/52085a4fbb703d4df5fc.png" alt="η_(L)=η_(R)=−H_(λ)δ^(49/2)/z_(t_(∗))" width="175" align="middle"> with θ = 0, q = 1. Divide the reading by ε<sup>2</sup>H<sub>λ</sub>δ<sup>49/2</sup>. Taking ε → 0 first and then δ ↓ 0 gives ab − a − b, by continuity of z<sub>t</sub>. Every limiting sign is strict. The rotation gives the other port.

## Independent evaluation

For each summand use the variables d<sub>L</sub>/2, d<sub>R</sub>/2, (1 ∓ v)w, κZ<sup>2</sup> where κ = (1/r + v/λ)/2. Their sum plus ve<sub>±</sub> equals one before taking positive parts. The integral is over a simplex. The two signs of Z give the factor 1/√κ and a power −1/2 of its last coordinate. The Dirichlet integral is

<p align="center"><img src="equations/1538495807ef46afe201.png" alt="I=(2^(15))/(uv^(8)√(κ))((1)/(1−v)+(1)/(1+v))(Γ(8)^(3)√(π))/(Γ(51/2))." width="373"></p>

For λ = 7/8, H<sub>λ</sub> ≈ 862432.418. At excess time 10<sup>−6</sup> the [independent integration](QuadraticCheck.md) returns about 862413.025 after dividing by the predicted power. The sign argument uses no numerical quadrature.

[Front.lean](../formal/Front.lean) verifies the four tensor contractions at (u, v) = (12/13, 5/13) after clearing denominators. It checks the moment identity and an explicit sign margin under bounded coefficient errors. [NullGeometry.lean](../formal/NullGeometry.lean) checks the sign of the exported linear coefficient at contact. These are discrete parts of the written argument. The [weak-field estimates](WeakGate.md) explain the gap between this measurement and a restored pulse.

For the stronger statement about equal scalar magnitudes, see the [one-source argument](SingleSource.md) and [enclosure for equal leading strengths](SelfCertificate.md).
