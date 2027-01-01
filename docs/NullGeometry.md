# A pair of receivers that see the interaction

Suppose each receiver measures one component of a wave. A single input can be large yet have zero projection onto that component. Choose both inputs this way and the first possible signal comes from gravity's nonlinear response. A tiny adjustment to each input can then make the response distinguish 00 from 11.

Here we derive which waves give this cancellation and when the resulting signs compute NAND. The calculation concerns a scalar at each receiver. A second gate would need an incoming wave of its own.

## Set up the measurement

Center two unit packets at (±3/2, 0, 0). Center the receivers at c<sub>±</sub> = (0, ±3/2, 0). For a unit axis e the [compact seed](Constraints.md) is

<p align="center"><img src="equations/f9165691367571e2a62e.png" alt="f(x)=(1−&#124;x&#124;^(2))_(+)^(10)/720,  /  A=e×∇,B=eΔ−∇(e⋅∇),  /  (T_(e))_(ij)=(A_(i)B_(j)+A_(j)B_(i))f." width="364"></p>

Every linear combination is transverse and trace-free (TT). Write T<sub>x</sub>, T<sub>y</sub>, T<sub>z</sub> for the coordinate axes. At clock time t measure the extrinsic curvature K in the [harmonic evolution](Harmonic.md) by

<p align="center"><img src="equations/a498062f9c03656ce4b0.png" alt="D_(λ,±)(x)=λ^(−1)T_(z)((x−c_(±))/λ),p_(±)=(⟨D_(λ,±),K(t)⟩)/(λN),N=∫&#124;T_(z)&#124;^(2)d^(3)x." width="677"></p>

The pairing integrates the Euclidean tensor contraction. The denominator is the squared norm of the receiver. A wave equal to the template scores one. Many other fields could also score one.

## The full set of linear cancellations

The input depends quadratically on e. Also T<sub>x</sub> + T<sub>y</sub> + T<sub>z</sub> = 0. To see this directly, apply the symbols of A, B at a wave vector k. Summing over coordinate axes gives an antisymmetric cross product matrix times the projector transverse to k. The product is antisymmetric and disappears upon symmetrizing. Thus the map from ee<sup>⊤</sup> to T<sub>e</sub> extends linearly to symmetric matrices and discards their trace. Use Q = ee<sup>⊤</sup> − I/3 for one axis and write T&#91;Q&#93; for a general symmetric trace-free mixture.

Point u from one source to a receiver and set v = e<sub>z</sub> × u. Let u<sub>t</sub>, v<sub>t</sub>, z<sub>t</sub> be the linear readings for T<sub>u</sub>, T<sub>v</sub>, T<sub>z</sub> respectively. They depend on the width and sum to zero. In this frame reflecting either transverse coordinate fixes the line of centers. The seed and receiver both acquire the sign of the reflection because both contain a cross product. These signs cancel in the pairing. Every off-diagonal entry of Q changes sign under at least one such reflection, so its transfer vanishes.

For the two receivers u = (±e<sub>x</sub> ± e<sub>y</sub>)/√2 with opposite signs of u<sub>x</sub>u<sub>y</sub>. A single source therefore gives, in some order,

<p align="center"><img src="equations/b96eda2c8eaeef0f9fb2.png" alt="u_(t)Q_(uu)+v_(t)Q_(vv)+z_(t)Q_(zz)=(3)/(2)z_(t)Q_(zz)±(u_(t)−v_(t))Q_(xy)." width="452"></p>

Adding and subtracting the readings shows that **both ports are dark to first order at all times and widths** precisely when Q<sub>zz</sub> = Q<sub>xy</sub> = 0. Necessity uses just one sample with z<sub>t</sub>(u<sub>t</sub> − v<sub>t</sub>) ≠ 0, verified below. For a single axis this means e<sub>z</sub><sup>2</sup> = 1/3 and e<sub>x</sub>e<sub>y</sub> = 0, using subscripts for components. Up to overall sign the axes are (√2, 0, ±1)/√3 and (0, √2, ±1)/√3.

For mixtures the null space has dimension three. A convenient basis is

<p align="center"><img src="equations/de0e3c1801144a668a93.png" alt="Q=(1)/(√(3))(d0h  /  0−d−r  /  h−r0),T[Q]=dD+rR+hX,  /  D=(T_(x)−T_(y))/√(3),  /  R=(T_((e_(y)−e_(z))/√(2))−T_((e_(y)+e_(z))/√(2)))/√(3),  /  X=(T_((e_(x)+e_(z))/√(2))−T_((e_(x)−e_(z))/√(2)))/√(3)." width="484"></p>

The minus sign on the yz entry fixes the sign convention for mixing. Here D is a launch polarization. D<sub>λ,±</sub> denotes the receiver. Rotational invariance and quadratic dependence give ⟨T<sub>e</sub>, T<sub>f</sub>⟩/N = α + β(e · f)<sup>2</sup>. The value at equal axes and the zero sum fix this as (3(e · f)<sup>2</sup> − 1)/2. By linearity,

<p align="center"><img src="equations/6f1eaf6ea8fb55afa412.png" alt="⟨T[Q],T[P]⟩=(3)/(2)Ntr(QP)." width="259"></p>

Thus D, R, X, T<sub>z</sub> are orthogonal with the same norm. In particular distinct trace-free matrices give distinct fields.

## Which nonlinear terms survive?

For any orthogonal map J, pushing the field forward gives det(J)T&#91;JQJ<sup>⊤</sup>&#93;. Use the same clock and coordinates at both ports. Uniqueness of the symmetric evolution then transfers the following identities to the exact readings.

* Rotation by π about x swaps the receivers, keeps both source centers fixed and preserves D, R, T<sub>z</sub>. It negates X. Setting h = 0 ensures p<sub>+</sub> = p<sub>−</sub> at every order.
* Reflection in z negates D, T<sub>z</sub> and preserves R, X. Both centers and both ports stay fixed. For a pure D on the left and R on the right, flipping only the left input negates the reading. Rows 00 and 10 need the same sign, so these pure launches alone cannot compute NAND.
* Reflection in x exchanges the two launch centers, negates D, R, T<sub>z</sub> and preserves X. It fixes the receiver centers.

Let a = (−1)<sup>i</sup>, b = (−1)<sup>j</sup> encode row ij. Sign the two packets by a, b and scale them by ε. At second order, reflection in z requires one factor of D and one of R or X. Reflection in x fixes the relative signs under source exchange. For h = 0 this leaves exactly

<p align="center"><img src="equations/8bc94ea97523ee9c7d02.png" alt="p^((2))=s(d_(L)r_(L)−d_(R)r_(R))+abm(d_(L)r_(R)−r_(L)d_(R))." width="407"></p>

Here p<sup>(2)</sup> is the coefficient of ε<sup>2</sup>. The first term comes from each packet acting on itself. A lone (D + R)/√2 on the left gives s/2. A pure D on the left and R on the right gives ab m. For arbitrary h the remaining terms are

<p align="center"><img src="equations/eb2c5e73d463b04afb44.png" alt="±[s_(x)(d_(L)h_(L)+d_(R)h_(R))+abm_(x)(d_(L)h_(R)+h_(L)d_(R))]." width="410"></p>

These terms have opposite signs at the two ports. We set h = 0 from here on. The coefficient multiplying ab m is the signed area spanned by the two polarization vectors. At fixed norms, perpendicular vectors maximize its magnitude.

## Two independent bits and one mixed term

Define L<sub>θ</sub> =  cos θ D +  sin θ R. For a right-to-left amplitude ratio q &#62; 0 use the seed

<p align="center"><img src="equations/c703fdc66c1b366b8e3c.png" alt="P=εa(L_(θ)+εη_(L)T_(z))_(L)+εb(qL_(θ+π/2)+εη_(R)T_(z))_(R)." width="420"></p>

Each small adjustment carries only its own bit. The supports remain disjoint. Thus &#124;P&#124;<sup>2</sup> stays the same across the four rows. The [conformal solve](Constraints.md) gives the same spatial metric and finite ADM mass for every row at sufficiently small amplitude.

Decompose the four readings uniquely as p = S + aA + bB + abM. For fixed width and clock the [weak-field estimate](WeakGate.md) gives

<p align="center"><img src="equations/bb494564fb1bebd792c4.png" alt="((S,A,B,M))/(ε^(2))=((s)/(2)(1+q^(2))sin⁡2θ,z_(t)η_(L),z_(t)η_(R),qm)+O(ε)." width="534"></p>

The leading pair stays perpendicular as it rotates. The one-source term changes while the mixed term stays fixed. The small T<sub>z</sub> components enter linearly at this order.

We want negative readings on rows 00, 01, 10 and positive readings on 11. The minimum signed margin is exactly

<p align="center"><img src="equations/2d5d9dd43e1af8435fdd.png" alt="μ=min{−A−B−&#124;S+M&#124;,M−S−&#124;A−B&#124;}." width="442"></p>

The two entries are the worse margins on equal and unequal bits respectively. With q = 1, θ = 0, m &#62; 0 and z<sub>t</sub> ≠ 0, choose η<sub>L</sub> = η<sub>R</sub> = −m/z<sub>t</sub>. In row order the leading readings divided by ε<sup>2</sup> are (−m, −m, −m, 3m). The strict signs survive for sufficiently small positive ε.

For the separate test at t = 1.97 fix η<sub>L</sub> = η<sub>R</sub> = −1/5000. The limiting normalized margin is min(2z<sub>t</sub>/5000 − m, m). Thus 0 &#60; m &#60; 2z<sub>t</sub>/5000 is sufficient. This inequality involves a nonlinear coefficient. The exact linear calculation below fixes only its upper target.

**Sensitivity.** Add +δ and −δ to the two coefficients of T<sub>z</sub> inside the parentheses in P. If δ/ε stays bounded, the two normalized linear contributions shift by ±z<sub>t</sub>δ/ε at leading order. The margin becomes

<p align="center"><img src="equations/0eb594415dbcb03623c6.png" alt="(μ)/(ε^(2))=min{2z_(t)/5000−m,m−2&#124;z_(t)δ&#124;/ε}+O(ε)." width="438"></p>

Smaller input amplitude demands more precise polarization control.

## Equal readings in magnitude at a chosen clock and width

Suppose m &#62; 0, z<sub>t</sub> ≠ 0 and 2qm &#60; &#124;s&#124;(1 + q<sup>2</sup>). Set

<p align="center"><img src="equations/5b830f46c22d924a4afe.png" alt="sin⁡2θ=−(2qm)/(s(1+q^(2))),η_(L)=η_(R)=−(qm)/(z_(t))." width="398"></p>

This gives p = 2qmε<sup>2</sup>y + O(ε<sup>3</sup>) with y = (−1 − a − b + ab)/2. Equal launch levels require &#124;s&#124; &#62; m for this strict condition. If s ≠ 0, decreasing q far enough always meets it at the cost of weaker readings.

**Exact local calibration under these hypotheses.** With w = (θ, η<sub>L</sub>, η<sub>R</sub>) define

<p align="center"><img src="equations/852bb54ecbd6240f6839.png" alt="F_(ε)(w)=ε^(−2)(S+M,A+M,B+M)." width="345"></p>

The leading map F<sub>0</sub> has a zero at the displayed controls. Its Jacobian there is diagonal with entries s(1 + q<sup>2</sup>) cos 2θ, z<sub>t</sub>, z<sub>t</sub>, all nonzero. The local inverse exists. On a compact neighborhood the expansion gives ‖F<sub>ε</sub> − F<sub>0</sub>‖ ≤ Cε uniformly. Continuous dependence of the development makes F<sub>ε</sub> continuous. On the closed ball ‖x‖ ≤ Cε in the image of the inverse chart consider

<p align="center"><img src="equations/812f31b116f4dcd7680d.png" alt="x⟼−(F_(ε)−F_(0))(F_(0)^(−1)(x))." width="260"></p>

It maps the ball into itself for sufficiently small ε &#62; 0. Brouwer's fixed point theorem gives a zero of F<sub>ε</sub> with control change O(ε). Hence p = 2My exactly at both receivers, with M = qmε<sup>2</sup> + O(ε<sup>3</sup>). The argument supplies neither a common calibration over different widths nor a waveform of order ε to drive another gate.

**Rounded controls.** At q = 1 take a rational direction proportional to (c, t′) = (1 − w<sup>2</sup>, 2w) and divide by 1 + w<sup>2</sup>. Its perpendicular uses (−t′, c). Multiply the normalized readings by c<sup>2</sup> + (t′)<sup>2</sup>. Then the leading mean is S′ = 2sct′ and the mixed amplitude is M′ = m(c<sup>2</sup> + (t′)<sup>2</sup>). Let both scaled linear contributions be −g. If &#124;S′ + M′&#124; ≤ e and each remaining row error has magnitude at most e, the minimum scaled margin is at least 2 min(g, M′) − 2e. This is an algebraic guard. Applying it to a numerical evolution requires a separate bound on its errors.

## Exact linear checks

Run the following from the repository root. The Python check uses only the standard library.

~~~bash
python3 experiments/localized/null_geometry.py
lean formal/NullGeometry.lean
~~~

For separation ρ = 3√2/2 set d = ρ − t and h<sub>λ</sub>(r) = rλ<sup>2</sup>f(r/λ) with the radial polynomial extended evenly. At the clocks below ρ + t &#62; 1 + λ. The [radial convolution](Harmonic.md) reduces to polynomial integrals on I = &#91;−λ, λ&#93; ∩ &#91;−1 − d, 1 − d&#93;.

<p align="center"><img src="equations/c6b6413017b8fd00fbd2.png" alt="H_(j)=2π∫_(I)h_(λ)(r)h_(1)^((j−1))(r+d)dr,2≤j≤6,  /  U=4(H_(4)/ρ^(3)−3H_(3)/ρ^(4)+3H_(2)/ρ^(5)),  /  Z=−H_(6)/ρ+2H_(5)/ρ^(2)−2H_(4)/ρ^(3)−3U/4,  /  (u_(t),z_(t))=(U,Z)/(λN),v_(t)=−u_(t)−z_(t)." width="444"></p>

The [exact check](../experiments/localized/null_geometry.py) expands the shifted polynomial directly and integrates each monomial in ℚ(√2) after cancelling π. It cross-checks the moment calculation at t = 9/4. At t = 1.97 the following are rounded values. Every row has z<sub>t</sub> ≠ 0 and u<sub>t</sub> ≠ v<sub>t</sub>.

| Width | z<sub>t</sub> | u<sub>t</sub> | v<sub>t</sub> | 2z<sub>t</sub>/5000 |
|---|---:|---:|---:|---:|
| 1 | 0.04747288 | 0.00066817 | −0.04814105 | 0.00001898915 |
| 3/4 | 0.03831917 | 0.00043323 | −0.03875240 | 0.00001532767 |
| 1/2 | 0.01561017 | 0.00015218 | −0.01576235 | 0.00000624407 |

**At first contact.** For λ = 7/8 the nearest point of the upper receiver to the two expanding fronts is (0, 5/8, 0). Both distances are 13/8, so first simultaneous contact is at t<sub>&#42;</sub> = 5/8. Now I = &#91;−7/8, 13/8 − 3√2/2&#93;. Exact integration gives

<p align="center"><img src="equations/5b87c84097f59de4fee8.png" alt="−373074&lt;10^(11)z_(t_(∗))&lt;−373073." width="290"></p>

In particular z<sub>t</sub> stays negative at clocks just above t<sub>&#42;</sub>. A positive m there calls for **positive** detuning, the opposite of the 1.97 test.

The [Lean file](../formal/NullGeometry.lean) checks the transfer identity and the determinant algebra, including the rational direction and rounded margin. It also checks integer bounds on the exact first-contact expression (B√2 − A)/D supplied by Python, using consecutive integers around 10<sup>44</sup>√2. The integration and continuum arguments are outside that formal proof.
