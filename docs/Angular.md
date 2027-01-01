# Can a new direction carry all the history?

Point the incoming beams along the x and z axes. Ask for the two outputs in the same sets of directions, and the discarded record in a third pair of cones along y. Can we leave a completely dark strip of sky between the record and the useful beams?

**Under the scattering assumptions below, no.** If the record region was dark on the way in, a positive amount of energy cannot emerge there while a surrounding strip stays dark throughout. A pulse that generates gravitational memory in the strip needs some energy. The shorter the allowed duration, the more energy it needs.

This is a necessary condition on radiation at infinity. It says nothing directly about a detector inside the interaction region. In particular it does not force an identical child gate to read any of the history.

## The balance law

Use geometric units, one Bondi frame and the round unit sky. Pull the incoming angles back by the antipodal map. Denote the sky average by <img src="equations/f8d23d555fea09fc689f.png" alt="⟨g⟩=(4π)^(−1)∫gdΩ" width="139" align="middle">. On each null infinity, let N<sup>±</sup> be the trace-free news, the derivative of the shear with respect to outgoing retarded time or incoming advanced time. Define the fluences and shear changes by

<p align="center"><img src="equations/b689732dce0e22529297.png" alt="F_(±)=(1)/(8)∫&#124;N^(±)&#124;^(2)dt,M_(±)=∫N^(±)dt,E_(±)(R)=⟨1_(R)F_(±)⟩." width="570"></p>

Assume vacuum Bondi constraints, finite fluence and well-defined integrated news. Assume zero mass aspect at the distant past of past null infinity and distant future of future null infinity. Require matching mass aspects at the two ends adjacent to spatial infinity. This matching is a hypothesis. It needs regularity at spatial infinity and does not follow from finite energy alone.

With the shear signs of [Strominger, equations (2.4), (2.9), (2.31), (2.36) and (3.12)](https://arxiv.org/abs/1312.2229), the corner mass aspect has two expressions

<p align="center"><img src="equations/f31f7edc5e6888bb3fc6.png" alt="m_(⋆)=F_(+)−(1)/(4)D_(A)D_(B)M_(+)^(AB)=F_(−)+(1)/(4)D_(A)D_(B)M_(−)^(AB)." width="441"></p>

See also [Flanagan and Nichols, equation (2.11a)](https://arxiv.org/abs/1510.03386) for the outgoing constraint and [Prabhu](https://arxiv.org/abs/1902.08200) for matching under null regularity conditions. If one reverses the incoming shear convention, its sign in this identity changes as well. The inequalities below are unchanged.

Test the identity against a function f on the sky and integrate by parts twice. Write <img src="equations/5b7372a47300643e1064.png" alt="A_(f)=D^(2)f−(1)/(2)qΔf" width="141" align="middle"> for the trace-free Hessian in the sky metric q. The trace term drops out against the shear changes. We obtain

<p align="center"><img src="equations/b1354ee043e3bcfe42e0.png" alt="4⟨f(F_(+)−F_(−))⟩=⟨A_(f):(M_(+)+M_(−))⟩." width="341"></p>

The colon in this formula means contraction of both tensor indices. We assume enough regularity for this weak identity. Piecewise smooth cutoffs with continuous first derivative follow by smooth approximation for integrable memory.

## A dark strip forbids the transfer

Take a cutoff equal to one in the requested history cones H, zero beyond a surrounding strip C, and between zero and one inside the strip. Its Hessian is supported in the strip. If incoming and outgoing news vanish there throughout, the right side vanishes, regardless of the memory inside the cones. The two sides of the experiment must then have exactly the same integrated energy in H.

Consequently, an initially empty, perfectly isolated angular region cannot receive the record. This also holds for a noncircular region admitting such a cutoff. Allowing a nonzero memory confined strictly to the history cones does not help.

## What if the strip is only faint?

Suppose there is no incoming news in either H or C. Write E<sub>H</sub> = E<sub>+</sub>(H) and E<sub>C</sub> = E<sub>+</sub>(C). Assume that at each direction in the strip, outgoing news is supported over a total time of at most T. It need not arrive at the same time at all angles. Time and angular Cauchy–Schwarz give

<p align="center"><img src="equations/00cf8c8b9ba227fa0165.png" alt="⟨1_(C)&#124;M_(+)&#124;^(2)⟩≤8TE_(C),4E_(H)≤√(8TE_(C)J_(f)),J_(f)=⟨&#124;A_(f)&#124;^(2)⟩." width="553"></p>

Here the second inequality uses ⟨fF<sub>+</sub>⟩ ≥ E<sub>H</sub>. In particular

<p align="center"><img src="equations/2708c80a6363bbc39c1c.png" alt="TE_(C)≥(2)/(J_(f))E_(H)^(2)." width="157"></p>

For waves with tails one can replace the support assumption by the displayed integrated memory bound with a specified effective duration. Finite energy alone provides no such uniform duration. If some incoming radiation already reaches the strip, the more general bound is

<p align="center"><img src="equations/ccd14834f6b87df779b1.png" alt="4&#124;⟨f(F_(+)−F_(−))⟩&#124;≤√(8J_(f))(√(T_(+)E_(+)(C))+√(T_(−)E_(−)(C)))," width="501"></p>

where each duration controls the corresponding strip memory. The [pre-illuminated construction](Radiation.md) arranges equal fluence direction by direction, so its left side is zero.

## Two explicit constants

Use x = &#124;ω<sub>y</sub>&#124; for a direction ω on the sky, a = 3/5 and b = 4/5. Take H = &#123;x ≥ b&#125; and C = &#123;a &#60; x &#60; b&#125;. Incoming directions with &#124;ω<sub>x</sub>&#124; &#62; 4/5 or &#124;ω<sub>z</sub>&#124; &#62; 4/5 lie entirely below a. These two original beam pairs are separate from the history and the strip.

The sky average of a function of x equals its integral from 0 to 1. Within the strip the Hessian of x itself is pure trace, and &#124;Dx&#124;<sup>2</sup> = 1 − x<sup>2</sup>. For a cutoff depending only on x the squared norm becomes

<p align="center"><img src="equations/ce9fd41e23633a4b16f6.png" alt="J_(f)=(1)/(2)∫_(a)^(b)(1−x^(2))^(2)f^(″)(x)^(2)dx." width="286"></p>

**An exact rational bound.** Choose f = 3t<sup>2</sup> − 2t<sup>3</sup> with t = 5x − 3 in the strip. Extend by zero below and one above. Its derivative vanishes at both ends. Direct integration gives

<p align="center"><img src="equations/f0544e340ae6dcf89b84.png" alt="J_(f)=(18)/(5)∫_(0)^(1)(16−6t−t^(2))^(2)(1−2t)^(2)dt=(34884)/(175),175E_(H)^(2)≤17442TE_(C)." width="664"></p>

**A better constant.** Among these axisymmetric cutoffs the best value in this Cauchy–Schwarz argument has a simple expression. Set

<p align="center"><img src="equations/b522443c625b3f50f46c.png" alt="w=(1−x^(2))^(2),I_(j)=∫_(a)^(b)(x^(j))/(w)dx,μ=I_(1)/I_(0),V=I_(2)−I_(1)^(2)/I_(0)." width="569"></p>

The endpoint data force <img src="equations/cd4ddd02843e2477e5ab.png" alt="∫f^(″)=0" width="65" align="middle"> and <img src="equations/129ff1becbf6215a9221.png" alt="∫xf^(″)=−1" width="87" align="middle"> over the strip. Thus <img src="equations/d010498e0e9ad64fe282.png" alt="1=(∫(μ−x)f^(″))^(2)≤2VJ_(f)" width="191" align="middle">. Equality is obtained with f′′ = (μ − x)/(Vw) and left endpoint value and slope zero. The slope first increases and then decreases to zero, so the cutoff is nondecreasing and its right endpoint value is one. We get

<p align="center"><img src="equations/87b0dbbbfa2cb6885be1.png" alt="TE_(C)≥4VE_(H)^(2),4V≃0.010897203." width="354"></p>

Only the cutoff has been optimized. Equality for the full gravitational system is unproved.

## What the bound costs one gate

Use an initial pulse energy and duration both equal to one in the same geometric units. Take total energy two, with two useful outgoing copies outside the strip and history cones, each costing 1/k. This example asks whether *all* remaining energy can occupy the new cones. There is no assumption that storing a record inherently costs that much.

At k = 8, the proposed record energy 7/4 would leave zero for the strip. At T = 1 it would require at least 0.03337 additional units there. With total energy fixed, the corrected upper limit follows from

<p align="center"><img src="equations/23dec8a05301661996d1.png" alt="E_(H)+(4V)/(T)E_(H)^(2)≤2−(2)/(k)." width="226"></p>

| Compression | Maximum strip duration | Upper bound on cone energy |
|---:|---:|---:|
| 8 | 1 | 1.717843 |
| 8 | 1/8 | 1.542562 |
| 32 | 1/32 | 1.325154 |
| 64 | 1/64 | 1.109788 |

The numbers round upward. If the strip must finish in 1/k while the total budget stays fixed, the allowed energy in these initially empty cones falls at least as fast as k<sup>−1/2</sup>. A longer record, incoming illumination of the history directions or a record stored in other temporal modes changes the test. A remnant or unmatched mass aspect adds a boundary term.

Run `python3 experiments/radiation/collar.py` from the repository root. The [script](../experiments/radiation/collar.py) evaluates the cubic integral with exact fractions, checks the optimized weight independently by quadrature and computes the energy bounds. It does not evolve the vacuum field equations.
