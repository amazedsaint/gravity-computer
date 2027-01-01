# Two calculations of the same collision

Can two waves that are individually invisible to the receiver give a measurable signal together? The [polarization argument](NullGeometry.md) permits a quadratic response. To find its size we calculate it directly in two coordinate systems. No subtraction of small differences between full evolutions is needed.

## What is measured?

Put the sources at (∓3/2, 0, 0) and the receivers at c<sub>±</sub> = (0, ±3/2, 0). Let T<sub>e</sub> be the [compact TT seed](Constraints.md) about unit axis e. TT means divergence-free and trace-free. Use

<p align="center"><img src="equations/ef0b8b0f09492fdae04b.png" alt="D=(T_(x)−T_(y))/√(3),R=(T_((e_(y)−e_(z))/√(2))−T_((e_(y)+e_(z))/√(2)))/√(3),  /  D_(λ)(x)=λ^(−1)T_(z)((x−c_(±))/λ),N=‖T_(z)‖_(2)^(2),p(T)=⟨D_(λ),K(T)⟩/(λN)." width="631"></p>

Here D is a launch polarization. The subscript in D<sub>λ</sub> distinguishes the receiver. Its norm squared is λN. The reading uses the Euclidean tensor pairing in a fixed chart.

For two independently variable amplitudes α, β, let &#91;· &#93;<sub>αβ</sub> denote the coefficient of their product. We calculate

* m = &#91;p&#93;<sub>αβ</sub> for a left launch αD and right launch βR.
* s = &#91;p&#93;<sub>αβ</sub> for a single left launch αD + βR.

A rotation by π about the source axis identifies the two receivers. Reflection in the horizontal plane makes the pure square terms vanish. Thus a single left wave ε(cos θ D +  sin θ R) contributes sε<sup>2</sup> cos θ sin θ to second order. Moving that same wave to the right reverses the contribution.

## Two retarded integrals

Use the [synchronous calculation](Interaction.md) as one route. For a second route expand the [harmonic equations](Harmonic.md) to quadratic order. Write h for the linear spatial perturbation and q for the quadratic term, without a factorial. For either launch P above, h = −2S<sub>t</sub>P and <img src="equations/ba3a94184a49cb0b2d92.png" alt="h^(˙)=−2C_(t)P" width="86" align="middle"> with

<p align="center"><img src="equations/7a3baae29adfce9c9e8a.png" alt="S_(t)=sin⁡(t&#124;∇&#124;)/&#124;∇&#124;,C_(t)=cos⁡(t&#124;∇&#124;)." width="358"></p>

The linear time components vanish. For spatial indices summed from 1 to 3, put

<p align="center"><img src="equations/024a5e1d7b2a2628e35d.png" alt="Γ_(km)^(i)=(∂_(k)h_(mi)+∂_(m)h_(ki)−∂_(i)h_(km))/2,  /  F_(ij)=∂_(k)h_(mi)∂_(k)h_(mj)−Γ_(km)^(i)Γ_(km)^(j)−(1)/(2)h^(˙)_(im)h^(˙)_(jm),  /  (∂_(t)^(2)−Δ)q_(ij)=−h_(kℓ)∂_(k)∂_(ℓ)h_(ij)−2F_(ij)." width="445"></p>

The first term on the right comes from the inverse metric in the wave operator. Time derivatives in the quadratic harmonic source give <img src="equations/28c03155985858452469.png" alt="−h^(˙)_(im)h^(˙)_(jm)" width="68" align="middle"> and two time-space connection terms give back half of this magnitude in F.

The conformal spatial metric at second order is a scalar times the identity. This includes any mixed initial term for the same-site launch. It drops out when propagated against a trace-free test. The initial quadratic extrinsic curvature vanishes. The harmonic shift contributes a symmetric gradient to the measured curvature, which drops out against a divergence-free test. With d = C<sub>T−t</sub>D<sub>λ</sub>, the contribution from <img src="equations/2a95adf0468e5fb50881.png" alt="−q^(˙)/2" width="42" align="middle"> is therefore

<p align="center"><img src="equations/f884b7bb0d04215ce95e.png" alt="[p]_(αβ)=(1)/(λN)∫_(0)^(T)∫_(R^(3))[−(1)/(2)∂_(k)d_(ij)h_(kℓ)∂_(ℓ)h_(ij)+d_(ij)F_(ij)]_(αβ)d^(3)xdt." width="506"></p>

We integrated once by parts using ∂<sub>k</sub>h<sub>kℓ</sub> = 0. Both coordinate choices agree at first order. Their second-order gauge difference in the extrinsic curvature is a spatial gradient under this pairing. This argument does not give a gauge-independent finite-amplitude detector.

## How the numerical test works

The [new kernel](../experiments/localized/quadratic_check.cpp) reuses the analytic radial propagators and tensor derivatives of the [earlier kernel](../experiments/localized/interaction.cpp). The two calculations change both the quadratic contraction and the grid.

* The harmonic integral uses spherical coordinates about the receiver. Time, radius and polar cosine use Gauss–Legendre nodes. Azimuth uses midpoint sampling.
* The synchronous integral for m uses distances r<sub>L</sub>, r<sub>R</sub> from the two sources and an azimuth about their common axis. The volume element is r<sub>L</sub>r<sub>R</sub> dr<sub>L</sub> dr<sub>R</sub> dϕ/3. We clip the angular interval to the backward receiver shell and use Gauss–Legendre nodes in each variable.
* For s the synchronous integral uses spheres about the left source. Both grids for s point the polar axis along the line between that source and the receiver. At fixed time, radius and polar angle the azimuthal polynomial has degree at most 11. Each undifferentiated TT field contributes at most three factors of direction and each spatial derivative adds at most one. Twelve uniformly spaced samples integrate every such Fourier mode exactly in exact arithmetic.

The two calculations share radial kernels and the same quadrature generator. Their agreement tests the new contractions and sampling. It cannot rule out a shared error in the seed. The driver also computes the full mixed matrix in the D, R, X basis and checks all 16 pairs of the four tilted axes at both ports. At order 16 the largest absolute symmetry residual was 3.16 × 10<sup>−19</sup>. This checks identities on that grid, independently of how close the small-grid integrals are to their limits.

## A clock with the desired signs

At T = 1.97 the table shows the finest run. Read each entry with the scale in its column heading. The last column uses the harmonic integral and the [exact linear transfer](NullGeometry.md) z<sub>T</sub>.

| Width | 10<sup>6</sup>m harmonic | 10<sup>6</sup>m synchronous | 10<sup>3</sup>s harmonic | 10<sup>3</sup>s synchronous | 10<sup>6</sup> min(m, 2z<sub>T</sub>/5000 − m) |
|---|---:|---:|---:|---:|---:|
| 1 | 9.335372 | 9.335349 | −1.637656 | −1.637656 | 9.335372 |
| 3/4 | 11.481796 | 11.481790 | −1.557953 | −1.557953 | 3.845874 |
| 1/2 | 3.215447 | 3.215455 | −0.806734 | −0.806734 | 3.028622 |

The largest absolute gap in m across these widths falls from 9.38 × 10<sup>−8</sup> at order 24 to 9.58 × 10<sup>−10</sup> at 36 and 2.28 × 10<sup>−11</sup> at 44. These differences are observations, with no rigorous error bound.

For signs a = (−1)<sup>i</sup>, b = (−1)<sup>j</sup> launch εa(D − εT<sub>z</sub>/5000) on the left and εb(R − εT<sub>z</sub>/5000) on the right. Then

<p align="center"><img src="equations/88d4c0e2984b6a02a708.png" alt="p/ε^(2)=abm−(a+b)z_(T)/5000+O(ε)." width="350"></p>

The positive margins in the table predict negative, negative, negative and positive readings in bit order. As a timing control, at T = 2.25 the linear transfer is negative for both tested widths. The mixed term is about 8.18 × 10<sup>−6</sup> at width 1 and −6.94 × 10<sup>−6</sup> at width 1/2. The fixed adjustments no longer work.

Even a perfect scalar sign test produces an order-ε<sup>2</sup> reading from order-ε inputs. It says nothing about the remaining field being suitable for a second gate.

## Resolving first contact

The [first-contact calculation](FirstContact.md) predicts m(T<sub>&#42;</sub> + h)/h<sup>49/2</sup> → C<sub>λ</sub> for <img src="equations/489d2255cd1c87cf76af.png" alt="T_(∗)=√((3/2)^(2)+(3/2−λ)^(2))−1" width="223" align="middle">. To sample this tiny region we tighten the synchronous integration limits. Set B = 3/2 − λ − T. For T ≤ 2 − λ, two-source overlap needs t ≥ 1/2 and the upper backward receiver requires y ≥ B + t ≥ 0. Hence

<p align="center"><img src="equations/3563ca978d71d06aa37c.png" alt="2(1+t)^(2)≥r_(L)^(2)+r_(R)^(2)≥2(9/4+(B+t)^(2))=H." width="415"></p>

This gives t ≥ (5/4 + B<sup>2</sup>)/(2 − 2B) near contact. At each time the squared left radius is at least H − (1 + t)<sup>2</sup> and the squared right radius at least H − r<sub>L</sub><sup>2</sup>. These bounds follow only from support. The integral still uses the full propagators and the original quadratic source. The predicted power and prefactor enter only after integration.

| Excess time h | m/h<sup>49/2</sup> at width 1 | m/h<sup>49/2</sup> at width 7/8 |
|---:|---:|---:|
| 0.05 | 377,719.38 | 281,977.26 |
| 0.01 | 1,005,799.94 | 688,984.33 |
| 0.0001 | 1,288,670.09 | 860,495.24 |
| 0.000001 | 1,291,885.22 | 862,413.03 |
| Predicted limit | 1,291,917.73 | 862,432.42 |

The order-18 results approach the predicted limits from below. At the smallest step the raw readings are about 1.29 × 10<sup>−141</sup> and 8.62 × 10<sup>−142</sup> respectively. The positivity result near first contact is a mathematical existence statement. It gives little room for measurement error.

## Reproduce the checks

Use the Python dependencies in [requirements.txt](../requirements.txt) and a C++17 compiler. Run from the repository root.

~~~bash
work=$(mktemp -d)
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared \
    experiments/localized/quadratic_check.cpp -o "$work/quadratic_check.so"
SOLVER_DIR="$work" python3 -u experiments/localized/quadratic_check.py --full
~~~

Omit `--full` for a shorter test at order 30 and the smaller contact grid. The [full log](../results/quadratic_check.txt) records both grids at first contact, the symmetry checks and the finite-time refinement study.
