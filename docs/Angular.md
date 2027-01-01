# Can a new direction carry all the history?

Point the incoming beams along the x and z axes. Ask for the two outputs in the same sets of directions, and the discarded record in a third pair of cones along y. Can we leave a completely dark strip of sky between the record and the useful beams?

**Under the scattering assumptions below, no.** If the record region was dark on the way in, a positive amount of energy cannot emerge there while a surrounding strip stays dark throughout. A pulse that generates gravitational memory in the strip needs some energy. The shorter the allowed duration, the more energy it needs.

This is a necessary condition on radiation at infinity. It says nothing directly about a detector inside the interaction region. In particular it does not force an identical child gate to read any of the history.

## The balance law

Use geometric units, one Bondi frame and the round unit sky. Pull the incoming angles back by the antipodal map. Denote the sky average by $`\langle g\rangle=(4\pi)^{-1}\int g\,d\Omega`$. On each null infinity, let $`N^\pm`$ be the trace-free news, the derivative of the shear with respect to outgoing retarded time or incoming advanced time. Define the fluences and shear changes by

```math
F_\pm=\frac18\int |N^\pm|^2\,dt,\qquad
M_\pm=\int N^\pm\,dt,\qquad E_\pm(R)=\langle {\bf 1}_R F_\pm\rangle .
```

Assume vacuum Bondi constraints, finite fluence and well-defined integrated news. Assume zero mass aspect at the distant past of past null infinity and distant future of future null infinity. Require matching mass aspects at the two ends adjacent to spatial infinity. This matching is a hypothesis. It needs regularity at spatial infinity and does not follow from finite energy alone.

With the shear signs of [Strominger, equations (2.4), (2.9), (2.31), (2.36) and (3.12)](https://arxiv.org/abs/1312.2229), the corner mass aspect has two expressions

```math
m_\star
= F_+ - \tfrac14 D_A D_B M_+^{AB}
= F_- + \tfrac14 D_A D_B M_-^{AB}.
```

See also [Flanagan and Nichols, equation (2.11a)](https://arxiv.org/abs/1510.03386) for the outgoing constraint and [Prabhu](https://arxiv.org/abs/1902.08200) for matching under null regularity conditions. If one reverses the incoming shear convention, its sign in this identity changes as well. The inequalities below are unchanged.

Test the identity against a function $`f`$ on the sky and integrate by parts twice. Write $`A_f=D^2 f-\tfrac12 q\,\Delta f`$ for the trace-free Hessian in the sky metric $`q`$. The trace term drops out against the shear changes. We obtain

```math
4\langle f(F_+-F_-)\rangle=\langle A_f:(M_++M_-)\rangle .
```

The colon in this formula means contraction of both tensor indices. We assume enough regularity for this weak identity. Piecewise smooth cutoffs with continuous first derivative follow by smooth approximation for integrable memory.

## A dark strip forbids the transfer

Take a cutoff equal to one in the requested history cones $`H`$, zero beyond a surrounding strip $`C`$, and between zero and one inside the strip. Its Hessian is supported in the strip. If incoming and outgoing news vanish there throughout, the right side vanishes, regardless of the memory inside the cones. The two sides of the experiment must then have exactly the same integrated energy in $`H`$.

Consequently, an initially empty, perfectly isolated angular region cannot receive the record. This also holds for a noncircular region admitting such a cutoff. Allowing a nonzero memory confined strictly to the history cones does not help.

## What if the strip is only faint?

Suppose there is no incoming news in either $`H`$ or $`C`$. Write $`E_H=E_+(H)`$ and $`E_C=E_+(C)`$. Assume that at each direction in the strip, outgoing news is supported over a total time of at most $`T`$. It need not arrive at the same time at all angles. Time and angular Cauchy–Schwarz give

```math
\langle {\bf 1}_C |M_+|^2\rangle\le 8T E_C,\qquad
4 E_H \le \sqrt{8 T E_C J_f},\qquad
J_f=\langle |A_f|^2\rangle .
```

Here the second inequality uses $`\langle f F_+\rangle\ge E_H`$. In particular

```math
T E_C \ge \frac{2}{J_f} E_H^2 .
```

For waves with tails one can replace the support assumption by the displayed integrated memory bound with a specified effective duration. Finite energy alone provides no such uniform duration. If some incoming radiation already reaches the strip, the more general bound is

```math
4|\langle f(F_+-F_-)\rangle|
\le \sqrt{8J_f}
\left(\sqrt{T_+E_+(C)}+\sqrt{T_-E_-(C)}\right),
```

where each duration controls the corresponding strip memory. The [pre-illuminated construction](Radiation.md) arranges equal fluence direction by direction, so its left side is zero.

## Two explicit constants

Use $`x=|\omega_y|`$ for a direction $`\omega`$ on the sky, $`a=3/5`$ and $`b=4/5`$. Take $`H=\{x\ge b\}`$ and $`C=\{a\lt x\lt b\}`$. Incoming directions with $`|\omega_x|\gt 4/5`$ or $`|\omega_z|\gt 4/5`$ lie entirely below $`a`$. These two original beam pairs are separate from the history and the strip.

The sky average of a function of $`x`$ equals its integral from 0 to 1. Within the strip the Hessian of $`x`$ itself is pure trace, and $`|Dx|^2=1-x^2`$. For a cutoff depending only on $`x`$ the squared norm becomes

```math
J_f=\frac12\int_a^b (1-x^2)^2 f''(x)^2\,dx .
```

**An exact rational bound.** Choose $`f=3t^2-2t^3`$ with $`t=5x-3`$ in the strip. Extend by zero below and one above. Its derivative vanishes at both ends. Direct integration gives

```math
J_f=\frac{18}{5}\int_0^1(16-6t-t^2)^2(1-2t)^2\,dt
=\frac{34884}{175},
\qquad
175 E_H^2\le17442\,T E_C .
```

**A better constant.** Among these axisymmetric cutoffs the best value in this Cauchy–Schwarz argument has a simple expression. Set

```math
w=(1-x^2)^2,\quad I_j=\int_a^b\frac{x^j}{w}\,dx,\quad
\mu=I_1/I_0,\quad V=I_2-I_1^2/I_0.
```

The endpoint data force $`\int f''=0`$ and $`\int x f''=-1`$ over the strip. Thus $`1=(\int(\mu-x)f'')^2\le 2 V J_f`$. Equality is obtained with $`f''=(\mu-x)/(Vw)`$ and left endpoint value and slope zero. The slope first increases and then decreases to zero, so the cutoff is nondecreasing and its right endpoint value is one. We get

```math
T E_C\ge 4 V E_H^2,\qquad 4V\simeq 0.010897203 .
```

Only the cutoff has been optimized. Equality for the full gravitational system is unproved.

## What the bound costs one gate

Use an initial pulse energy and duration both equal to one in the same geometric units. Take total energy two, with two useful outgoing copies outside the strip and history cones, each costing $`1/k`$. This example asks whether *all* remaining energy can occupy the new cones. There is no assumption that storing a record inherently costs that much.

At $`k=8`$, the proposed record energy $`7/4`$ would leave zero for the strip. At $`T=1`$ it would require at least 0.03337 additional units there. With total energy fixed, the corrected upper limit follows from

```math
E_H+\frac{4V}{T}E_H^2\le 2-\frac2k .
```

| Compression | Maximum strip duration | Upper bound on cone energy |
|---:|---:|---:|
| 8 | 1 | 1.717843 |
| 8 | 1/8 | 1.542562 |
| 32 | 1/32 | 1.325154 |
| 64 | 1/64 | 1.109788 |

The numbers round upward. If the strip must finish in $`1/k`$ while the total budget stays fixed, the allowed energy in these initially empty cones falls at least as fast as $`k^{-1/2}`$. A longer record, incoming illumination of the history directions or a record stored in other temporal modes changes the test. A remnant or unmatched mass aspect adds a boundary term.

Run `python3 experiments/radiation/collar.py` from the repository root. The [script](../experiments/radiation/collar.py) evaluates the cubic integral with exact fractions, checks the optimized weight independently by quadrature and computes the energy bounds. It does not evolve the vacuum field equations.
