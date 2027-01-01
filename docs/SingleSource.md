# Why one packet can tune the common reading

The mixed signal distinguishes equal from unequal inputs. To make all four scalar readings equal in magnitude we also need a common offset. A single packet can supply it by interacting with itself.

We prove that the coefficient controlling this effect is nonzero at all sufficiently close clocks **after** the first overlap of the two launches with the receiver, at width λ = 7/8. The key is to study the earlier time when a wave from just one launch first reaches the receiver.

## The measurement

Use the [compact tensors](Constraints.md) T<sub>e</sub> for the radial function f(r) = (1 − r<sup>2</sup>)<sub>+</sub><sup>10</sup>/720. Put

<p align="center"><img src="equations/b23aa6192086581d9b24.png" alt="D=(T_(x)−T_(y))/√(3),R=(T_((e_(y)−e_(z))/√(2))−T_((e_(y)+e_(z))/√(2)))/√(3),  /  N=‖T_(z)‖_(2)^(2),D_(λ)(X)=λ^(−1)T_(z)((X−c_(+))/λ)." width="526"></p>

Launch αD + βR at (−3/2, 0, 0) and test the extrinsic curvature against D<sub>λ</sub> at c<sub>+</sub> = (0, 3/2, 0). The coefficient of αβ in p = ⟨D<sub>λ</sub>, K(T)⟩/(λN) is s(T). The lower port gives the same coefficient. The [second-order calculation](QuadraticCheck.md) explains why the conformal initial correction drops out even when both modes are in the same packet.

## The overlap is a triangle

Let d = 3/√2 be the source-to-receiver distance. Write r, c for distances of an integration point from the source and receiver, and t for the interaction time. Take

<p align="center"><img src="equations/6555d2f34bb9f081b792.png" alt="T_(0)=d−1−λ,T_(0)&lt;T&lt;3/4,δ=T−T_(0)." width="461"></p>

The source radius is at most 1 + t. The backward test radius is at most λ + T − t. Neither shell has a central hole because t &#60; 1 and T − t &#60; λ. Change variables by

<p align="center"><img src="equations/b9e43ab5083f85934ce7.png" alt="r=1+t−δu,c=λ+T−t−δv." width="357"></p>

Then u, v ≥ 0 and the triangle inequality r + c ≥ d says u + v ≤ 1. Conversely those inequalities suffice. The radii are positive since δ &#60; λ, and each is below d, so &#124;r − c&#124; &#60; d. Rotating around the line of centers by angle ϕ gives the volume element rc δ<sup>2</sup> du dv dϕ/d. This follows by writing c<sup>2</sup> = r<sup>2</sup> + d<sup>2</sup> − 2rd cos θ in spherical coordinates about the source.

The [radial propagators](Interaction.md) use the two branches (1 − (r ∓ t)<sup>2</sup>)<sub>+</sub>. The reverse branch is active when r + t &#60; 1, or t &#60; δu/2. Its receiver counterpart is active when c + T − t &#60; λ, or t &#62; T − δv/2. These caps are disjoint. Their total length in time is at most δ/2.

## The exact contraction

Use source-relative Cartesian coordinates

<p align="center"><img src="equations/1b0779bff9ec8934ea3c.png" alt="X=(x+b,x−b,z),x=(r^(2)−c^(2)+d^(2))/6,P=r^(2)−2x^(2),  /  b=√(P/2)cos⁡ϕ,z=√(P)sin⁡ϕ." width="584"></p>

The receiver-relative vector is X − (3/2, 3/2, 0). The following table defines the radial Taylor coefficients. Order n means (∂/∂r<sup>2</sup>)<sup>n</sup>/n&#33; for a source or (∂/∂c<sup>2</sup>)<sup>n</sup>/n&#33; for the test.

| Function | Order 2 | Order 3 | Order 4 |
|---|---|---|---|
| (S<sub>t</sub>f)(r) | g | h | j |
| (C<sub>t</sub>f)(r) | f<sub>2</sub> | k | |
| λ<sup>2</sup>(C<sub>(T−t)/λ</sub>f)(c/λ) | G | H | J |

Here S<sub>t</sub> =  sin(t&#124;∇&#124;)/&#124;∇&#124; and C<sub>t</sub> =  cos(t&#124;∇&#124;). The factor λ<sup>2</sup> followed by the three spatial derivatives of the tensor operator supplies the required λ<sup>−1</sup>.

For the first row, the tensor at position X with axis e is VW<sup>⊤</sup> + WV<sup>⊤</sup> with

<p align="center"><img src="equations/e277ab700503e1b1cd43.png" alt="V=e×X,W=32ge+48h(&#124;X&#124;^(2)e−(e⋅X)X)." width="476"></p>

The gradient follows by the product rule with ∂<sub>l</sub>g = 6X<sub>l</sub>h and ∂<sub>l</sub>h = 8X<sub>l</sub>j. Use the corresponding jets in the other rows. Form the two launch differences D, R as above, temporarily omitting their common factor −2/√3 in the metric waves. Call the resulting first-row fields A, B and their second-row velocities <img src="equations/52ef0a6a17f16c130f21.png" alt="A^(˙),B^(˙)" width="38" align="middle">. Let E be the third-row test with axis e<sub>z</sub>. Use Γ(A)<sup>l</sup><sub>im</sub> = (∂<sub>i</sub>A<sub>ml</sub> + ∂<sub>m</sub>A<sub>il</sub> − ∂<sub>l</sub>A<sub>im</sub>)/2. The [synchronous integrand](Interaction.md) with both cross assignments is

<p align="center"><img src="equations/791992d6980c34f35ced.png" alt="I=∂_(k)E_(im)(A_(kl)Γ(B)_(im)^(l)+B_(kl)Γ(A)_(im)^(l))  /  −2E_(im)Γ(A)_(ml)^(k)Γ(B)_(ik)^(l)−E_(im)A^(˙)_(il)B^(˙)_(lm)." width="354"></p>

For its azimuthal mean, drop terms odd in b or z and use

<p align="center"><img src="equations/ddce56690514b9b20809.png" alt="⟨b^(2p)z^(2q)⟩_(ϕ)=((2p)!(2q)!)/(2^(p)4^(p+q)p!q!(p+q)!)P^(p+q)." width="329"></p>

**Analyticity.** This substitution removes all square roots. On each of the three time pieces the radial jets are rational in the radii and times, with denominators only powers of positive radii and constants. Rescale the time interval of each piece linearly to &#91;0, 1&#93;. The full integral is now over a fixed compact domain. Around each clock in (T<sub>0</sub>, 3/4) the denominators stay bounded away from zero uniformly there. Each integrand has a locally uniformly convergent power series in the clock by geometric expansion of its denominators. Hence s(T) is real analytic throughout this connected interval, including 5/8.

## The first surviving power

Each source sine jet of order n is O(δ<sup>11−n</sup>). Each cosine jet is O(δ<sup>10−n</sup>). These bounds hold uniformly even on the caps. Indeed on its active cap the reverse source branch has 0 ≤ 1 − r − t ≤ δu. The analogous test bound is 0 ≤ λ − c − (T − t) ≤ δv. Differentiation loses at most one power per order. Also P = O(δ) throughout the triangle.

The [exact arithmetic check](../experiments/localized/single_source.py) expands the contraction before inserting the jets. The 148 terms of the mean are monomials in x, P and the jets. Give x weight zero and P weight one. In table order the jets have weights (9, 8, 7, 8, 7, 8, 7, 6). There are no terms of weight below 23. Put e = 2x − 3. All weight-23 terms collect to

<p align="center"><img src="equations/dfdfadb095f6ac73dca4.png" alt="x^(3)e^(3)P(−14155776gjJ+10616832h^(2)J)  /  +1769472x^(4)e^(3)h^(2)H−1179648x^(3)e^(4)ghJ+24576x^(2)e^(3)f_(2)^(2)H." width="531"></p>

The caps therefore contribute at most O(δ<sup>26</sup>) after the δ<sup>2</sup> volume factor and their O(δ) length. For the leading term on the middle piece set A<sub>0</sub> = 1 + t, B<sub>0</sub> = d − A<sub>0</sub>, L = 2<sup>11</sup>/31680. Then

<p align="center"><img src="equations/b2c673780d70970b5de7.png" alt="x=A_(0)/√(2)+O(δ),P=2A_(0)B_(0)δ(1−u−v)/d+O(δ^(2))." width="530"></p>

The leading source sine jet is

<p align="center"><img src="equations/21b8e5e0b26ecadd0dc4.png" alt="(L(−1)^(n))/(2^(n)A_(0)^(n+1))((11)/(n))(δu)^(11−n)." width="223"></p>

This follows by differentiating (1 − (r − t)<sup>2</sup>)<sup>11</sup>/(31680r), using r − t = 1 − δu. For a source cosine jet replace 11 in the power and binomial by 10 and multiply by 11. For the test cosine jet also replace A<sub>0</sub>, u with B<sub>0</sub>, v and multiply by λ<sup>−7</sup>. The remainders gain a power uniformly because all denominators stay separated from zero. The leading time integral may use &#91;0, T<sub>0</sub>&#93; since this changes the interval by at most O(δ).

After substitution, remove √2 L<sup>3</sup>λ<sup>−7</sup>δ<sup>23</sup>/(A<sub>0</sub><sup>4</sup>B<sub>0</sub>). Put w = 1 − u − v. The remaining terms are

<p align="center"><img src="equations/5b69f4bbc7019e993ddc.png" alt="u^(16)v^(6)[(386394624000−434693952000)w+2(62099136000)v+48299328000u]." width="687"></p>

The triangle integral of u<sup>i</sup>v<sup>j</sup>w<sup>k</sup> is i&#33;j&#33;k&#33;/(i + j + k + 2)&#33;. Thus the integral of the displayed polynomial is 696960/437. Restore the launch factor 4/3, azimuthal integral and volume. Dividing by λN gives

<p align="center"><img src="equations/b05cbce0d1fbb9028df0.png" alt="s(T)=(8πL^(3))/(3dλ^(8)N)(696960√(2))/(437)δ^(25)∫_(0)^(T_(0))(1+t)^(−3)dt+O(δ^(26))." width="497"></p>

The coefficient is positive, approximately 79.51078913.

## Consequence for a scalar NAND reading

Since s is real analytic and nonzero near T<sub>0</sub>, its zeros are isolated. Thus s(T) ≠ 0 immediately to the right of T<sub>&#42;</sub> = 5/8, even if s(T<sub>&#42;</sub>) itself vanishes. This clock is the [first two-source contact](FirstContact.md). For sufficiently small positive T − T<sub>&#42;</sub> we also have m(T) &#62; 0 and z<sub>T</sub> ≠ 0.

Fix any such clock. Choose a positive amplitude ratio q small enough that 2qm &#60; &#124;s&#124;(1 + q<sup>2</sup>). The [scalar calibration argument](NullGeometry.md) now applies. With controls chosen at each sufficiently small launch amplitude, both ports can have identical scalar NAND readings of equal magnitude on all four rows. The magnitude is of order ε<sup>2</sup>. This argument leaves the size of the useful clock interval unspecified and does not restore the whole field.

The [separate interval certificate](SelfCertificate.md) proves the stronger inequality s(T<sub>&#42;</sub>) &#62; 0 with a computer-assisted quadrature bound. Continuity then gives s(T) &#62; m(T) &#62; 0 for sufficiently close later clocks. This permits equal launch amplitudes q = 1. The earlier analytic argument needs no interval quadrature.

## Reproduction

The exact polynomial calculation uses Python's standard library. The optional numerical check needs [requirements.txt](../requirements.txt) and a C++17 compiler. It integrates the complete source with both reverse branches and uses 12 azimuthal samples, exact for the angular polynomial in exact arithmetic.

~~~bash
python3 experiments/localized/single_source.py
work=$(mktemp -d)
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared \
    experiments/localized/quadratic_check.cpp -o "$work/quadratic_check.so"
SOLVER_DIR="$work" python3 experiments/localized/single_source.py --cross-check --numeric
~~~

The optional `--cross-check` compares the complete angular polynomial against the separately generated one in [self_certificate.py](../experiments/localized/self_certificate.py). Its frame points along the line of centers. Substitute longitudinal coordinate √2 x, separation 3/√2 and the same squared transverse radius P. Divide its polynomial by 2√2 since it doubles the contraction and retains the extra shear normalization from rotating R. All 148 coefficients agree exactly.

The [recorded check](../results/single_source.txt) at quadrature order 18 gives s/δ<sup>25</sup> = 73.64190 at δ = 0.01, 79.45068 at 0.0001 and 79.51020 at 0.000001. At T = 5/8 it estimates s ≈ 4.60744 × 10<sup>−11</sup>. The analyticity argument uses no numerical sign at that clock.
