# Can the outgoing wave start the same gate?

A sign can be correct even when the wave carrying it is too weak to be a new input. Here the input follows a curve of length 1.28 in polarization space. No choice of its angles can place more than 5/33 of this length in either prescribed output slot. Keeping the entire wave instead leaves distinguishable records of inputs that give the same answer.

These are results for a specific plane-symmetric vacuum experiment. They apply wherever the stated regular solution exists. They do not settle the case of localized waves with a separate channel for history.

## Equations and launch

Use null coordinates u, v and transverse coordinates z, ξ. Write

<p align="center"><img src="equations/fbabc11a8acce603645d.png" alt="ds^(2)=−2e^(−M)dudv+A[e^(ϕ)dz^(2)+e^(−ϕ)(dξ+Wdz)^(2)],  /  A=R(u)^(2)+S(v)^(2)−1,U=−log⁡A." width="448"></p>

The polarization curve F = (ϕ, W) has metric dϕ<sup>2</sup> + e<sup>−2ϕ</sup>dW<sup>2</sup>. Its two weighted derivatives in an orthonormal frame are

<p align="center"><img src="equations/fe336e48bc8e6e60b31a.png" alt="P=√(A)(ϕ_(u),e^(−ϕ)W_(u)),  /  Q=√(A)(ϕ_(v),e^(−ϕ)W_(v))." width="209"></p>

Substituting ℰ = e<sup>ϕ</sup> + iW into the [hyperbolic Ernst equation, Appendix A](https://arxiv.org/abs/1808.08365) gives, with J(x, y) = (−y, x),

<p align="center"><img src="equations/42ab7b2676cfb83977a5.png" alt="P_(v)=(1)/(2)U_(u)Q+Q_(2)JP/√(A),  /  Q_(u)=(1)/(2)U_(v)P+P_(2)JQ/√(A)." width="254"></p>

Use bounded piecewise smooth fields with A &#62; 0 on the closed rectangle. Across an ideal switch, P is absolutely continuous along v and Q along u on their respective characteristics. Thus integration below tolerates the finite jumps of the incident derivatives.

On each incident axis set M = 0. Start with radius 1 and slope 0. With k = 0.64 and B = 2k, the incident speed is B for 0 &#60; t &#60; 1, then zero for 1 &#60; t &#60; 1 + w, where 0 &#60; w ≤ 1/32. Angles may vary freely. The null constraint R′′ = −&#124;F′&#124;<sup>2</sup>R/4 gives the same radius on each axis,

<p align="center"><img src="equations/d2a002ec8a93075bab35.png" alt="R(t)=S(t)={cos⁡(kt)t≤1,  /  cos⁡k−ksin⁡k(t−1)t&gt;1." width="408"></p>

All results on a slot refer to its one-sided traces before any additional pulse arrives.

## A short slot cannot reproduce the word

Measure the path length of the outgoing slot at u = L ≤ 1 + w,

<p align="center"><img src="equations/53df6ad07561fd099d96.png" alt="ℓ(L)=∫_(1)^(1+w)(&#124;Q(L,v)&#124;)/(√(A(L,v)))dv." width="261"></p>

A change of clock multiplies speed and duration by reciprocal factors. The length is unchanged, including when using affine time dλ = e<sup>−M</sup>dv. It is also invariant under isometries of polarization space. The desired input has length B.

**Step 1. Bound the area.** Set c = 11/30. On &#91;0, 1&#93; the loss 1 − R<sup>2</sup> =  sin<sup>2</sup>(kt) is convex since 2k &#60; π/2. It lies below the chord t sin<sup>2</sup> k. The alternating sine series gives sin k ≤ k − k<sup>3</sup>/6 + k<sup>5</sup>/120, whose square is below 357/1000. The loss rate is at most k on the word and decreases from k sin(2k) on the quiet interval. Thus 1 − R<sup>2</sup> ≤ ct throughout. For the extension this follows by checking 357/1000 + k/32 &#60; c(33/32) and the endpoint at 1. Consequently,

<p align="center"><img src="equations/3ebb99b5f5df0bd49ab5.png" alt="A≥D=1−c(u+v)≥39/160&gt;6/25,0≤U_(u),U_(v)≤k/D." width="566"></p>

**Step 2. Bound the speeds.** Each rotation term is perpendicular to the vector it acts on. With h = k/2 = 8/25 this gives

<p align="center"><img src="equations/3760c88438ac66e08e94.png" alt="∂_(v)&#124;P&#124;≤h&#124;Q&#124;/D,∂_(u)&#124;Q&#124;≤h&#124;P&#124;/D." width="350"></p>

The inequalities hold almost everywhere, including at differentiable zeros of the norms. The function G = B/D dominates both incident norms and has G<sub>u</sub> = G<sub>v</sub> = cG/D ≥ hG/D. Hence &#124;P&#124;, &#124;Q&#124; ≤ G. To see the comparison directly, integrate each inequality from its incident edge. The positive parts of &#124;P&#124; − G and &#124;Q&#124; − G are bounded by the integral of the other positive part times C = h/ min D. If their joint supremum is H, iterating n times bounds each by HC<sup>n</sup>(u + v)<sup>n</sup>/n&#33;, which tends to zero.

**Step 3. Use the empty input.** In the slot Q(0, v) = 0. Integrating once more,

<p align="center"><img src="equations/62bbd1c1ea3c13357f18.png" alt="&#124;Q(L,v)&#124;≤hB∫_(0)^(L)D(u,v)^(−2)du  /  =(hB)/(c)((1)/(D(L,v))−(1)/(D(0,v)))." width="359"></p>

Here 1/D(0, v) ≥ 30/19 &#62; 3/2 and √A &#62; 12/25. Hence

<p align="center"><img src="equations/e922e733bc1bc8abed27.png" alt="(ℓ(L))/(B)≤w(48)/(55)((25)/(6)−(3)/(2))(25)/(12)  /  =(160w)/(33)≤(5)/(33)." width="272"></p>

Interchanging u, v proves the other port. After any smooth increasing reparametrization onto a common interval, the integrated norm of the difference of the two velocity vectors, compared in orthonormal frames, is at least the absolute difference of their lengths. Thus the relative error in this derivative norm is at least 28/33. A fresh interaction providing gain, a different code, or a larger read interval falls outside this argument.

## How close can any angle program get?

The sharp envelope is attained by choosing the first polarization with positive sign everywhere on both words. In that case both second components vanish. The scalar equations have nonnegative integral kernels and nonnegative incident data, so iteration gives nonnegative first components. For arbitrary angles the norm inequalities with the **actual** coefficients U<sub>u</sub>/2, U<sub>v</sub>/2 have exactly those same incident magnitudes. The preceding comparison proof bounds both norms by the aligned scalar solution pointwise. This maximizes available length, without requiring the maximizing waves to compute NAND.

Set x = 1 − R<sup>2</sup>, y = 1 − S<sup>2</sup>, a =  sin<sup>2</sup> k and b = 1 − (cos k − kw sin k)<sup>2</sup>. The aligned potential solves 2(1 − x − y)ϕ<sub>xy</sub> = ϕ<sub>x</sub> + ϕ<sub>y</sub> with identical traces <img src="equations/a1dade79a3a8ea912ed2.png" alt="f(x)=2arcsin⁡√(min(x,a))" width="193" align="middle">. The [Abel representation, equations 29–31](https://arxiv.org/abs/gr-qc/0206075) gives

<p align="center"><img src="equations/2de49b6ea9b105a8aa20.png" alt="D_(f)(s)=(√(1−s))/(π)∫_(0)^(min(s,a))(dt)/(√(t(1−t)(s−t))),  /  H(x,y)=∫_(0)^(x)(D_(f)(s)ds)/(√((x−s)(1−y−s))),  /  ϕ(x,y)=H(x,y)+H(y,x)." width="415"></p>

The substitutions t = s sin<sup>2</sup> θ and s = x sin<sup>2</sup> α remove the square-root endpoint singularities. The first integral reduces to an incomplete elliptic integral of the first kind with parameter s. Since the aligned derivative is nonnegative, the maximal length is ϕ(x, b) − ϕ(x, a).

Run [aligned.py](../experiments/vacuum/aligned.py) with Python and SciPy.

~~~sh
python experiments/vacuum/aligned.py
~~~

| Compression 1/w | At the first cut x = a | After both slots cross x = b | Latter as fraction of B |
|---:|---:|---:|---:|
| 32 | 0.0617706363 | 0.0663247288 | 0.05181619 |
| 64 | 0.0303507939 | 0.0314144729 | 0.02454256 |
| 256 | 0.0074910104 | 0.0075543207 | 0.00590181 |
| 1024 | 0.0018668229 | 0.0018707328 | 0.00146151 |

The script checks the incident traces and repeats the quadrature at a second tolerance. These decimals are numerical estimates. The 5/33 inequality uses no quadrature.

## Keeping the entire wave preserves history

The next argument allows arbitrary bounded profiles on a regular rectangle &#91;0, L&#93; × &#91;0, T&#93;. Compare two solutions with **the same area function** and the same opposing input Q(0, v). Compare their entire outgoing P profiles at v = T in the same frame and coordinates. Let bars denote the reference solution, <img src="equations/9b71698919cd052d0fb9.png" alt="p=P−P^(¯)" width="79" align="middle">, <img src="equations/48fdfaf744eda151568a.png" alt="q=Q−Q^(¯)" width="80" align="middle">, e = &#124;p&#124;<sup>2</sup> and f = &#124;q&#124;<sup>2</sup>. Subtract the transport equations and take dot products. The rotations of p, q themselves drop out,

<p align="center"><img src="equations/5586beac8fe1aef249ec.png" alt="∂_(v)e−∂_(u)f=(U_(u)−U_(v))p⋅q  /  +(2)/(√(A))(q_(2)p⋅JP^(¯)−p_(2)q⋅JQ^(¯))." width="373"></p>

Take K to be the supremum of <img src="equations/967ab2653a94251083d2.png" alt="&#124;U_(u)−U_(v)&#124;/2+(&#124;P^(¯)&#124;+&#124;Q^(¯)&#124;)/√(A)" width="215" align="middle"> on the rectangle. Since 2&#124;p&#124;&#124;q&#124; ≤ e + f, the right side is at least −K(e + f). With m =  exp(K(v − u)) this implies ∂<sub>v</sub>(me) − ∂<sub>u</sub>(mf) ≥ 0. Integrate and use f(0, v) = 0. The top weight is at most e<sup>KT</sup> and the bottom and right weights are at least e<sup>−KL</sup>. Therefore,

<p align="center"><img src="equations/66bae40d8aff86355b51.png" alt="∫_(0)^(L)&#124;p(u,T)&#124;^(2)du  /  ≥exp⁡[−K(L+T)](∫_(0)^(L)&#124;p(u,0)&#124;^(2)du+∫_(0)^(T)&#124;q(L,v)&#124;^(2)dv)." width="508"></p>

For inputs 00 and 10, the second bit is fixed and both answers are 1. Different first words cannot give an identical full P profile. Any single template has L<sup>2</sup> error on at least one case of at least <img src="equations/273a3f10958bd9e5e717.png" alt="(1)/(2)exp⁡[−K(L+T)/2]‖p(⋅,0)‖_(2)" width="212" align="middle">. Use 00 and 01 for the other direction. This bound concerns registered full traces. It allows a common **projection** of these different traces and says nothing by itself about the error after discarding a prefix.

### A visible record at a switch

At an incident switch u<sub>j</sub>, Q is continuous in u and U<sub>u</sub> is continuous. Hence the jump across that line obeys

<p align="center"><img src="equations/0d6ba54cebd0f3da5ab8.png" alt="∂_(v)[P]=Q_(2)J[P]/√(A),  /  &#124;[P]&#124;=2Bcos⁡(ku_(j))&#124;sin⁡(θ_(j+1)−θ_(j))/(2)&#124;." width="328"></p>

The jump rotates without changing magnitude. At u<sub>j</sub> = 1/4 the first two rows of [angles.txt](../experiments/vacuum/angles.txt) give 2.46750977 and 0.23036773. Even with a smooth change of clock and constant rescaling of the transverse area, the marker

<p align="center"><img src="equations/02f2b2a3b51a7c6b63df.png" alt="√(A(0,v)−A(1,v))(&#124;[P]&#124;)/(&#124;A_(u)(u_(j),v)&#124;)" width="286"></p>

is invariant. Both the derivative and area derivative pick up the same clock factor, and the two square roots of area cancel the scale in the denominator. The area drop is independent of v. The marker values are about 7.31952 and 0.68335. This test requires keeping the marked fronts. Smooth words need the full-trace argument above.

## Focusing and cost

On an affinely parametrized ray the radius r = √A obeys r′′ = −r&#124;dF/dλ&#124;<sup>2</sup>/4. At the start of a quiet slot, A<sub>v</sub> = −k sin(2k) &#60; 0. Hence r′<sub>0</sub> &#60; 0, whereas a fresh word starts with zero slope. Along the same congruence the slope cannot increase while r &#62; 0. Any regular continuation with positive radius must end by affine distance r<sub>0</sub>/&#124;r′<sub>0</sub>&#124;, by comparison with its tangent line. A focus need not be a curvature singularity.

**Two complete words on both original axes.** Suppose the next copy on an incident axis has affine duration τ &#62; 0 and constant speed B/τ. If the radius stays positive, its value after this copy is

<p align="center"><img src="equations/4ac41cdac4f0500d2fc1.png" alt="R_(end)=R_(start)cos⁡k+(τ)/(k)R_(start)^(′)sin⁡k≤cos^(2)⁡k." width="388"></p>

The first word ended at cos k with negative slope, so even a quiet gap cannot raise the starting radius. The same argument holds on the other axis. At their joint endpoint we would have A ≤ 2 cos<sup>4</sup> k − 1 &#60; 0, since cos k ≤ 1 − k<sup>2</sup>/2 + k<sup>4</sup>/24 &#60; 0.803. Thus a positive-area rectangle cannot include that endpoint, regardless of the compression. A protocol using different rays or a new geometry needs its own focusing analysis.

Even an ideal restored word of length B and affine duration Δλ requires

<p align="center"><img src="equations/dc96ab081ce3d4612b76.png" alt="∫&#124;dF/dλ&#124;^(2)dλ≥B^(2)/Δλ" width="234"></p>

by Cauchy–Schwarz. The clock must have a common normalization to compare this cost across stages. This local squared shear measure is distinct from total energy at infinity. Plane symmetry extends indefinitely in the transverse directions. A finite isolated device would require localized initial data and a separate energy and radiation analysis.

## Formal scope

[Interface.lean](../formal/Interface.lean) checks the rotation cancellation and the polynomial identity for the difference of the fluxes. It also checks rational constants in the estimates and the final shortfall implication after clearing denominators. The differential equations, comparison arguments and integral estimates above are mathematical proofs outside Lean.
