# A certified one-source signal at first contact

At T = 5/8 and receiver width λ = 7/8 the two wave fronts just meet the receiver. A single source has already influenced the measurement. How large is the effect of mixing two polarizations **inside the same source**?

For the convention in [NullGeometry.md](NullGeometry.md), the answer at the upper port is

<p align="center"><img src="equations/9159cff2122edcda70eb.png" alt="46074&lt;10^(15)s(T)&lt;46075." width="256"></p>

The other port agrees by rotation. This is a computer-assisted bound for the continuum quadratic coefficient. It does not certify a finite-amplitude mesh evolution. The arithmetic below runs separately from the Lean proofs.

The distinction matters. As the clock moves just beyond first contact, the mixed coefficient m tends to zero from above. The single-source coefficient s remains positive by continuity. Thus s &#62; m &#62; 0 throughout some right neighborhood. Since the linear transfer z<sub>t</sub> also stays nonzero there, [the exact scalar calibration](NullGeometry.md#equal-readings-in-magnitude-at-a-chosen-clock-and-width) works with equal leading launch strengths. Fix one such clock first, then choose sufficiently small positive amplitude. The construction still leaves the output of order ε<sup>2</sup>.

## Reproduce the bound

The [Python driver](../experiments/localized/self_certificate.py) builds the [interval evaluator](../experiments/localized/self_certificate.cpp) in a temporary directory. It uses the Python standard library and a C++17 compiler. Use Python 3.10 or newer and g++ with OpenMP on an x86-64 CPU supporting SSE4.1. We tested CPython 3.12.16 and g++ 14.2.0 on Linux.

~~~bash
python3 experiments/localized/self_certificate.py
~~~

The final comparison is rational. The run checked 148 angular monomials and enclosed all 248 nodes and weights. The weighted sum before the quadrature error had binary64 endpoints

~~~text
0x1.95466cdb4ad76p-35  0x1.95466cdb82934p-35
~~~

These are approximately 4.6074444358062 × 10<sup>−11</sup> and 4.6074444359537 × 10<sup>−11</sup>. The code tests a wider interval to allow for implementation differences. A failed arithmetic check or a missing rounding mode stops the calculation.

## 1. Isolate the one-source term

Use the [retarded quadratic formula](Interaction.md#retarded-quadratic-response-in-vacuum) with both incident polarizations at the left source. The initial metric correction of order two is a scalar multiple of the Euclidean metric, even if the pointwise seed norm contains a cross term. Its contraction with any propagated trace-free test vanishes. The initial velocity has no order-two correction for fixed signed seeds. In this section we use only the leading polarizations, before detuning.

Use the orthonormal frame u = (e<sub>x</sub> + e<sub>y</sub>)/√2, v = e<sub>z</sub> × u, e<sub>z</sub> and let E<sub>ij</sub> = e<sub>i</sub>e<sub>j</sub><sup>⊤</sup> + e<sub>j</sub>e<sub>i</sub><sup>⊤</sup> denote a shear in that frame. The left and upper receiver centers have coordinates (0, 0, 0) and (ρ, 0, 0) after translation, with ρ = 3√2/2. The launch matrices become

<p align="center"><img src="equations/a04cb6f8b447c9a7a67f.png" alt="Q_(D)=−E_(uv)/√(3),Q_(R)=−(E_(uz)+E_(vz))/√(6)." width="421"></p>

Reflection of the v coordinate negates the receiver. It preserves the fields from E<sub>uv</sub> and E<sub>vz</sub>, because an orientation reversal adds a minus sign to each seed. Consequently their bilinear contribution vanishes. Compute only E<sub>uv</sub> paired with E<sub>uz</sub> and multiply by 1/(3√2).

For scalar wave propagators S<sub>τ</sub> and C<sub>τ</sub> = ∂<sub>τ</sub>S<sub>τ</sub> on the radial seed f(r) = (1 − r<sup>2</sup>)<sub>+</sub><sup>10</sup>/720, put q<sub>±</sub> = (1 − (r ± τ)<sup>2</sup>)<sub>+</sub>. Then

<p align="center"><img src="equations/995393fff935ec436263.png" alt="S_(τ)f(r)=(q_(−)^(11)−q_(+)^(11))/(31680r),  /  C_(τ)f(r)=((r−τ)q_(−)^(10)+(r+τ)q_(+)^(10))/(1440r)." width="316"></p>

At the receiver use λ<sup>2</sup>C<sub>(T−τ)/λ</sub>f(l/λ) where l is distance to its center. The cubic TT operator on this scalar produces the required factor λ<sup>−1</sup>.

## 2. Describe the integration domain without testing rounded positions

Write r, l for distances to the left source and upper receiver. The volume element in these coordinates is rl dr dl dφ/ρ with azimuth φ about the line of centers. The support conditions are

<p align="center"><img src="equations/01602670a11f8dc9bb0f.png" alt="a=1+τ−r≥0,b=λ+T−τ−l≥0,  /  a+b≤Δ=1+λ+T−ρ." width="445"></p>

The last inequality says r + l ≥ ρ. The other triangle condition &#124;r − l&#124; ≤ ρ is automatic since both distances are smaller than ρ. The inner cutoffs on the outgoing terms are inactive because 0 ≤ τ ≤ T &#60; λ &#60; 1. The second radial term at the source is present precisely when r + τ &#60; 1, or τ &#60; a/2. Its receiver counterpart is present for τ &#62; T − b/2. Since Δ &#60; 2T, these changes occur in order.

Use three unit cubes with variables X, Y, Z. Set

<p align="center"><img src="equations/5e90d7c6fe639ea872a2.png" alt="a=ΔX,b=(Δ−a)Y,τ=t_(0)+(t_(1)−t_(0))Z." width="473"></p>

Use consecutive pairs of endpoints from 0, a/2, T − b/2, T. The Jacobian from the cube to (r, l, τ) has magnitude Δ(Δ − a)(t<sub>1</sub> − t<sub>0</sub>). Each distance and time is affine in each variable separately. No decision about a wave front depends on floating-point comparisons.

## 3. Integrate the angle exactly

For the point (x, y, z) set

<p align="center"><img src="equations/fe7d98eed11fd484bf94.png" alt="x=(r^(2)−l^(2)+ρ^(2))/(2ρ),p=r^(2)−x^(2),(y,z)=√(p)(cos⁡φ,sin⁡φ)." width="531"></p>

Let g<sub>j</sub> be the order-j Taylor coefficient of a scalar radial propagator as a function of **squared radius**, including 1/j&#33;. To apply the TT operator at displacement w with axis e, compute

<p align="center"><img src="equations/d5ffe7d5d9970bb061c4.png" alt="v=e×w,  /  d=32g_(2)e+48g_(3)(&#124;w&#124;^(2)e−(e⋅w)w),  /  T=vd^(⊤)+dv^(⊤),∂_(k)g_(j)=2w_(k)(j+1)g_(j+1)." width="394"></p>

For E<sub>ij</sub> take the result at e<sub>i</sub> + e<sub>j</sub> minus the two coordinate results. The formula is homogeneous quadratic and requires no normalization of these intermediate axes. Use S<sub>τ</sub>f for the two incident metric fields A, B and C<sub>τ</sub>f for their velocities V, W, temporarily dropping the factor −2 from each. Denote the propagated test by D. Define G<sup>m</sup><sub>ij</sub>(A) = ∂<sub>i</sub>A<sub>jm</sub> + ∂<sub>j</sub>A<sub>im</sub> − ∂<sub>m</sub>A<sub>ij</sub>. This is twice the first-order connection.

The polynomial generated by the driver is the angular average of

<p align="center"><img src="equations/e3c080db2e6992ff3a01.png" alt="P=∂_(k)D_(ij)(A_(km)G_(ij)^(m)(B)+B_(km)G_(ij)^(m)(A))  /  −D_(ij)G_(jm)^(k)(A)G_(ik)^(m)(B)−2D_(ij)V_(im)W_(mj)." width="379"></p>

This equals twice the mixed integrand with the incident factors stripped. Each odd exponent of y or z integrates to zero. For even powers the normalized azimuthal mean is

<p align="center"><img src="equations/d14776b6aed335686057.png" alt="⟨y^(2i)z^(2j)⟩=p^(i+j)((2i)!(2j)!)/(4^(i+j)i!j!(i+j)!)." width="280"></p>

The resulting polynomial in x, p, ρ and the radial coefficients has 148 nonzero monomials. The code constructs them with integer arithmetic and rational moments, then writes a nested polynomial for the interval evaluator. It checks every coefficient magnitude is below 2 × 10<sup>8</sup>. Each term contains two incident radial coefficients and one receiver coefficient. In x<sup>u</sup>p<sup>v</sup>ρ<sup>w</sup> we have u + 2v + w ≤ 11.

For the total integral multiply the averaged polynomial by rl and the cube Jacobian. The remaining constant includes the angular measure, polarization normalization and both incident factors,

<p align="center"><img src="equations/58aecbda8f126ea876c0.png" alt="(2π)/(ρ)(1)/(3√(2))((−2)^(2))/(2)(1)/(λN)=(4)/(9λ(N/π)),(N)/(π)=(137438953472)/(27521968357125)." width="556"></p>

## 4. Bound quadrature error uniformly

**Polynomial degree.** On a fixed patch each active radial expression is a polynomial in radius and time of degree at most 22 divided by radius. Taking the next coefficient in squared radius applies (2r)<sup>−1</sup>∂<sub>r</sub> and divides by an integer. Thus the denominator of an order-j coefficient divides r<sup>2j+1</sup> and the numerator has degree at most 22. The receiver has the same property in l since λ is fixed. All orders used are at most four.

Two incident factors and the receiver need denominators at most r<sup>18</sup>l<sup>9</sup>. The volume element cancels one power of each. After multiplying the full integrand by r<sup>17</sup>l<sup>8</sup>, a per-variable degree bound is

<p align="center"><img src="equations/17e21fc31af7c72f8725.png" alt="3⋅22+3⋅8+22+2=114≤120." width="322"></p>

Here the second term allows padding each denominator from order zero to four. The angular polynomial contributes at most 22 after substituting x, p, and the cube Jacobian contributes at most two.

**Approximate the reciprocal.** From the support bounds,

<p align="center"><img src="equations/f73d0c23380c2c44233b.png" alt="ρ−λ−T≤r≤1+T,ρ−1−T≤l≤λ+T." width="461"></p>

Hence u = 8r/9 − 1 and v = l − 1 have magnitudes below q = 51/100. Expand (1 + u)<sup>−17</sup>(1 + v)<sup>−8</sup> to total degree 360. The omitted absolute sum is at most

<p align="center"><img src="equations/cc0e45333ecb84836424.png" alt="∑_(n=361)^(∞)((n+24)/(24))q^(n)≤(5)/(2)((385)/(24))q^(361)." width="315"></p>

The convolution of the two binomial series gives the coefficient bound. Successive terms have ratio at most q · 386/362 &#60; 3/5. Multiplying by (1 + q)<sup>25</sup> bounds the **relative** error by 3 × 10<sup>−63</sup>. The fixed factor (9/8)<sup>−17</sup> cancels in this relative estimate.

**Size of the integrand.** The following loose bound leaves room for rounding the constants. In either local radial formula the radius R (equal to r or l/λ) is at least 1/2 and below 2. The absolute time parameter is at most 1. Use the sum of absolute Taylor coefficients in an increment h of squared radius weighted by (1/10)<sup>j</sup>. This norm is submultiplicative. The reciprocal (R<sup>2</sup> + h)<sup>−1/2</sup> has norm at most <img src="equations/4c6f61834bff4e64fb68.png" alt="2/√(1−0.4)&lt;3" width="113" align="middle">. The nonconstant part of <img src="equations/1ff0135e6ef95df76266.png" alt="√(R^(2)+h)" width="68" align="middle"> has norm bounded by

<p align="center"><img src="equations/66cffdc0f6dac80caef6.png" alt="(1/10)/(R)(1)/(1−(1/10)/R^(2))≤(1)/(3)." width="255"></p>

Each active q<sub>±</sub> therefore has norm at most 1 + 1/10 + 2/3 &#60; 2. Inactive branches are zero. The displayed formulas for S, C bound their norms by 1 and 6 respectively, using C = (q<sub>−</sub><sup>10</sup> + q<sub>+</sub><sup>10</sup> + τ(q<sub>+</sub><sup>10</sup> − q<sub>−</sub><sup>10</sup>)/R)/1440. This gives &#124;g<sub>j</sub>&#124; ≤ 6 · 10<sup>4</sup> through order four. The receiver scale λ<sup>2−2j</sup> increases this by less than a factor of three.

Since &#124;x&#124;, √p, ρ &#60; 3, the angular monomials contribute at most 3<sup>11</sup> apart from coefficients and the radial factors. The Jacobian is below one, rl &#60; 4, and the common normalization is below 200. Thus each normalized cube integrand has magnitude at most

<p align="center"><img src="equations/6aab681e7b6c843d4c56.png" alt="148⋅(2⋅10^(8))⋅3^(11)⋅(2⋅10^(5))^(3)⋅4⋅200&lt;10^(40)." width="401"></p>

**Why the finite sum suffices.** The approximant has degree at most 120 + 360 = 480 in each cube variable. A tensor Gauss–Legendre rule with 248 nodes per axis integrates it exactly since 2 · 248 − 1 = 495. Both the unit-cube integral and the positive quadrature weights have total mass one. Their discrepancy for the actual integrand is bounded by twice the uniform approximation error. Summing over all patches gives a total error below

<p align="center"><img src="equations/906454bb7a005089398e.png" alt="2⋅3⋅10^(40)⋅3⋅10^(−63)&lt;2⋅10^(−22)." width="296"></p>

The code evaluates the original rational integrand at the nodes. The degree-360 expansion is used only for the error proof.

## 5. Enclose nodes and arithmetic

The Python program proposes positive roots of P<sub>n</sub> by Newton iteration with n = 248. Trust in these guesses is unnecessary. It brackets each root by dyadics spaced 3 · 2<sup>−512</sup> apart and checks opposite signs at the endpoints. It uses outward-rounded integer intervals with denominator 2<sup>1024</sup> and the recurrence

<p align="center"><img src="equations/e72febe662d3c6a4504b.png" alt="P_(0)=1,P_(1)=x,jP_(j)=(2j−1)xP_(j−1)−(j−1)P_(j−2)." width="512"></p>

The brackets are disjoint. Reflection accounts for all n roots. The same recurrence encloses P<sub>n−1</sub> over each full bracket. For a root ξ the node and weight on the unit interval are

<p align="center"><img src="equations/3a9bacb2274fc248e373.png" alt="X=(1+ξ)/2,w=(1−ξ^(2))/(n^(2)P_(n−1)(ξ)^(2))." width="342"></p>

This follows from the Legendre derivative identity at a root. The driver checks that every binary endpoint sent to the evaluator encloses the corresponding rational bound. It sends hexadecimal strings, including the bounds for ρ and the common normalization.

The compiled loop stores an interval as (−lower, upper). With both lanes rounded toward positive infinity, addition is componentwise and negation swaps lanes. To multiply, scale the first interval by each endpoint of the second, swapping lanes for a negative multiplier and using its absolute value. Take the componentwise maximum of the resulting bounds. Division uses the reciprocal of a strictly positive interval. The code checks the SSE rounding mode on every worker and stops on floating-point exceptions other than inexact rounding.

The result depends on the usual correctness of the compiler and IEEE arithmetic. The algebraic derivation and the error bounds are written arguments. This calculation gives no numerical cutoff for the allowed launch amplitude and no bound on how well the full wave matches a new input.

## What Lean checks

[SelfCertificate.lean](../formal/SelfCertificate.lean) checks the integer inequalities for the geometry and size estimates. It also checks degree arithmetic, the binomial remainder bound and the final endpoint comparison. The [recorded calculation](../results/self_certificate.txt) exports dyadic endpoints. Compare their exact values to the Lean inputs with

~~~bash
python3 experiments/localized/check_self_log.py < results/self_certificate.txt
~~~

The [independent angular expansion](SingleSource.md) compares all 148 polynomial coefficients in a second basis. The checker for this identity uses rational arithmetic in Python.
