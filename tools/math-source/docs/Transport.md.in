# Can the outgoing wave start the same gate?

A sign can be correct even when the wave carrying it is too weak to be a new input. Here the input follows a curve of length $`1.28`$ in polarization space. No choice of its angles can place more than $`5/33`$ of this length in either prescribed output slot. Keeping the entire wave instead leaves distinguishable records of inputs that give the same answer.

These are results for a specific plane-symmetric vacuum experiment. They apply wherever the stated regular solution exists. They do not settle the case of localized waves with a separate channel for history.

## Equations and launch

Use null coordinates $`u,v`$ and transverse coordinates $`z,\xi`$. Write

```math
\begin{aligned}
ds^2&=-2e^{-M}du\,dv+A[e^\phi dz^2+e^{-\phi}(d\xi+Wdz)^2],\\[2pt]
A&=R(u)^2+S(v)^2-1,\qquad U=-\log A .
\end{aligned}
```

The polarization curve $`F=(\phi,W)`$ has metric $`d\phi^2+e^{-2\phi}dW^2`$. Its two weighted derivatives in an orthonormal frame are

```math
\begin{aligned}
P&=\sqrt{A}(\phi_u,e^{-\phi}W_u),\\[2pt]
Q&=\sqrt{A}(\phi_v,e^{-\phi}W_v).
\end{aligned}
```

Substituting $`\mathcal E=e^\phi+iW`$ into the [hyperbolic Ernst equation, Appendix A](https://arxiv.org/abs/1808.08365) gives, with $`J(x,y)=(-y,x)`$,

```math
\begin{aligned}
P_v&=\tfrac{1}{2} U_u Q+Q_2 JP/\sqrt{A},\\[2pt]
Q_u&=\tfrac{1}{2} U_v P+P_2 JQ/\sqrt{A} .
\end{aligned}
```

Use bounded piecewise smooth fields with $`A\gt 0`$ on the closed rectangle. Across an ideal switch, $`P`$ is absolutely continuous along $`v`$ and $`Q`$ along $`u`$ on their respective characteristics. Thus integration below tolerates the finite jumps of the incident derivatives.

On each incident axis set $`M=0`$. Start with radius $`1`$ and slope $`0`$. With $`k=0.64`$ and $`B=2k`$, the incident speed is $`B`$ for $`0\lt t\lt 1`$, then zero for $`1\lt t\lt 1+w`$, where $`0\lt w\le1/32`$. Angles may vary freely. The null constraint $`R''=-|F'|^2R/4`$ gives the same radius on each axis,

```math
R(t)=S(t)=
\begin{cases}
\cos(kt) & t\le1,\\[2pt]
\cos k-k\sin k\,(t-1)&t>1 .
\end{cases}
```

All results on a slot refer to its one-sided traces before any additional pulse arrives.

## A short slot cannot reproduce the word

Measure the path length of the outgoing slot at $`u=L\le 1+w`$,

```math
\ell(L)=\int_1^{1+w}\frac{|Q(L,v)|}{\sqrt{A(L,v)}}\,dv .
```

A change of clock multiplies speed and duration by reciprocal factors. The length is unchanged, including when using affine time $`d\lambda=e^{-M}dv`$. It is also invariant under isometries of polarization space. The desired input has length $`B`$.

**Step 1. Bound the area.** Set $`c=11/30`$. On $`[0,1]`$ the loss $`1-R^2=\sin^2(kt)`$ is convex since $`2k\lt \pi/2`$. It lies below the chord $`t\sin^2 k`$. The alternating sine series gives $`\sin k\le k-k^3/6+k^5/120`$, whose square is below $`357/1000`$. The loss rate is at most $`k`$ on the word and decreases from $`k\sin(2k)`$ on the quiet interval. Thus $`1-R^2\le ct`$ throughout. For the extension this follows by checking $`357/1000+k/32\lt c(33/32)`$ and the endpoint at $`1`$. Consequently,

```math
A\ge D=1-c(u+v)\ge 39/160>6/25,\qquad
0\le U_u,U_v\le k/D .
```

**Step 2. Bound the speeds.** Each rotation term is perpendicular to the vector it acts on. With $`h=k/2=8/25`$ this gives

```math
\partial_v |P|\le h|Q|/D,\qquad
\partial_u |Q|\le h|P|/D .
```

The inequalities hold almost everywhere, including at differentiable zeros of the norms. The function $`G=B/D`$ dominates both incident norms and has $`G_u=G_v=cG/D\ge hG/D`$. Hence $`|P|,|Q|\le G`$. To see the comparison directly, integrate each inequality from its incident edge. The positive parts of $`|P|-G`$ and $`|Q|-G`$ are bounded by the integral of the other positive part times $`C=h/\min D`$. If their joint supremum is $`H`$, iterating $`n`$ times bounds each by $`H C^n(u+v)^n/n!`$, which tends to zero.

**Step 3. Use the empty input.** In the slot $`Q(0,v)=0`$. Integrating once more,

```math
\begin{aligned}
|Q(L,v)|&\le hB\int_0^L D(u,v)^{-2}du\\[2pt]
&=\frac{hB}{c}\left(\frac{1}{D(L,v)}-\frac{1}{D(0,v)}\right).
\end{aligned}
```

Here $`1/D(0,v)\ge30/19\gt 3/2`$ and $`\sqrt{A}\gt 12/25`$. Hence

```math
\begin{aligned}
\frac{\ell(L)}{B}&\le w\,\frac{48}{55}\left(\frac{25}{6}-\frac{3}{2}\right)\frac{25}{12}\\[2pt]
&=\frac{160w}{33}\le\frac{5}{33}.
\end{aligned}
```

Interchanging $`u,v`$ proves the other port. After any smooth increasing reparametrization onto a common interval, the integrated norm of the difference of the two velocity vectors, compared in orthonormal frames, is at least the absolute difference of their lengths. Thus the relative error in this derivative norm is at least $`28/33`$. A fresh interaction providing gain, a different code, or a larger read interval falls outside this argument.

## How close can any angle program get?

The sharp envelope is attained by choosing the first polarization with positive sign everywhere on both words. In that case both second components vanish. The scalar equations have nonnegative integral kernels and nonnegative incident data, so iteration gives nonnegative first components. For arbitrary angles the norm inequalities with the **actual** coefficients $`U_u/2,U_v/2`$ have exactly those same incident magnitudes. The preceding comparison proof bounds both norms by the aligned scalar solution pointwise. This maximizes available length, without requiring the maximizing waves to compute NAND.

Set $`x=1-R^2`$, $`y=1-S^2`$, $`a=\sin^2 k`$ and $`b=1-(\cos k-kw\sin k)^2`$. The aligned potential solves $`2(1-x-y)\phi_{xy}=\phi_x+\phi_y`$ with identical traces $`f(x)=2\arcsin\sqrt{\min(x,a)}`$. The [Abel representation, equations 29–31](https://arxiv.org/abs/gr-qc/0206075) gives

```math
\begin{aligned}
D_f(s)&=\frac{\sqrt{1-s}}{\pi}\int_0^{\min(s,a)}
  \frac{dt}{\sqrt{t(1-t)(s-t)}},\\[2pt]
H(x,y)&=\int_0^x\frac{D_f(s)\,ds}{\sqrt{(x-s)(1-y-s)}},\\[2pt]
\phi(x,y)&=H(x,y)+H(y,x).
\end{aligned}
```

The substitutions $`t=s\sin^2\theta`$ and $`s=x\sin^2\alpha`$ remove the square-root endpoint singularities. The first integral reduces to an incomplete elliptic integral of the first kind with parameter $`s`$. Since the aligned derivative is nonnegative, the maximal length is $`\phi(x,b)-\phi(x,a)`$.

Run [aligned.py](../experiments/vacuum/aligned.py) with Python and SciPy.

~~~sh
python experiments/vacuum/aligned.py
~~~

| Compression $`1/w`$ | At the first cut $`x=a`$ | After both slots cross $`x=b`$ | Latter as fraction of $`B`$ |
|---:|---:|---:|---:|
| 32 | 0.0617706363 | 0.0663247288 | 0.05181619 |
| 64 | 0.0303507939 | 0.0314144729 | 0.02454256 |
| 256 | 0.0074910104 | 0.0075543207 | 0.00590181 |
| 1024 | 0.0018668229 | 0.0018707328 | 0.00146151 |

The script checks the incident traces and repeats the quadrature at a second tolerance. These decimals are numerical estimates. The $`5/33`$ inequality uses no quadrature.

## Keeping the entire wave preserves history

The next argument allows arbitrary bounded profiles on a regular rectangle $`[0,L]\times[0,T]`$. Compare two solutions with **the same area function** and the same opposing input $`Q(0,v)`$. Compare their entire outgoing $`P`$ profiles at $`v=T`$ in the same frame and coordinates. Let bars denote the reference solution, $`p=P-\bar P`$, $`q=Q-\bar Q`$, $`e=|p|^2`$ and $`f=|q|^2`$. Subtract the transport equations and take dot products. The rotations of $`p,q`$ themselves drop out,

```math
\begin{aligned}
\partial_v e-\partial_u f&=(U_u-U_v)p\cdot q\\[2pt]
&\quad +\frac{2}{\sqrt{A}}(q_2\,p\cdot J\bar P-p_2\,q\cdot J\bar Q).
\end{aligned}
```

Take $`K`$ to be the supremum of $`|U_u-U_v|/2+(|\bar P|+|\bar Q|)/\sqrt{A}`$ on the rectangle. Since $`2|p||q|\le e+f`$, the right side is at least $`-K(e+f)`$. With $`m=\exp(K(v-u))`$ this implies $`\partial_v(me)-\partial_u(mf)\ge0`$. Integrate and use $`f(0,v)=0`$. The top weight is at most $`e^{KT}`$ and the bottom and right weights are at least $`e^{-KL}`$. Therefore,

```math
\begin{gathered}
\int_0^L |p(u,T)|^2 du\\[2pt]
\ge \exp[-K(L+T)]
\left(\int_0^L |p(u,0)|^2 du+\int_0^T |q(L,v)|^2 dv\right).
\end{gathered}
```

For inputs $`00`$ and $`10`$, the second bit is fixed and both answers are 1. Different first words cannot give an identical full $`P`$ profile. Any single template has $`L^2`$ error on at least one case of at least $`\tfrac{1}{2}\exp[-K(L+T)/2]\lVert p(\cdot,0)\rVert_2`$. Use $`00`$ and $`01`$ for the other direction. This bound concerns registered full traces. It allows a common **projection** of these different traces and says nothing by itself about the error after discarding a prefix.

### A visible record at a switch

At an incident switch $`u_j`$, $`Q`$ is continuous in $`u`$ and $`U_u`$ is continuous. Hence the jump across that line obeys

```math
\begin{aligned}
\partial_v[P]&=Q_2 J[P]/\sqrt{A},\\[2pt]
|[P]|&=2B\cos(ku_j)\left|\sin\frac{\theta_{j+1}-\theta_j}{2}\right|.
\end{aligned}
```

The jump rotates without changing magnitude. At $`u_j=1/4`$ the first two rows of [angles.txt](../experiments/vacuum/angles.txt) give $`2.46750977`$ and $`0.23036773`$. Even with a smooth change of clock and constant rescaling of the transverse area, the marker

```math
\sqrt{A(0,v)-A(1,v)}\,\frac{|[P]|}{|A_u(u_j,v)|}
```

is invariant. Both the derivative and area derivative pick up the same clock factor, and the two square roots of area cancel the scale in the denominator. The area drop is independent of $`v`$. The marker values are about $`7.31952`$ and $`0.68335`$. This test requires keeping the marked fronts. Smooth words need the full-trace argument above.

## Focusing and cost

On an affinely parametrized ray the radius $`r=\sqrt{A}`$ obeys $`r''=-r|dF/d\lambda|^2/4`$. At the start of a quiet slot, $`A_v=-k\sin(2k)\lt 0`$. Hence $`r'_0\lt 0`$, whereas a fresh word starts with zero slope. Along the same congruence the slope cannot increase while $`r\gt 0`$. Any regular continuation with positive radius must end by affine distance $`r_0/|r'_0|`$, by comparison with its tangent line. A focus need not be a curvature singularity.

**Two complete words on both original axes.** Suppose the next copy on an incident axis has affine duration $`\tau\gt 0`$ and constant speed $`B/\tau`$. If the radius stays positive, its value after this copy is

```math
R_{\mathrm{end}}=R_{\mathrm{start}}\cos k+\frac{\tau}{k}R'_{\mathrm{start}}\sin k
\le \cos^2 k .
```

The first word ended at $`\cos k`$ with negative slope, so even a quiet gap cannot raise the starting radius. The same argument holds on the other axis. At their joint endpoint we would have $`A\le2\cos^4 k-1\lt 0`$, since $`\cos k\le1-k^2/2+k^4/24\lt 0.803`$. Thus a positive-area rectangle cannot include that endpoint, regardless of the compression. A protocol using different rays or a new geometry needs its own focusing analysis.

Even an ideal restored word of length $`B`$ and affine duration $`\Delta\lambda`$ requires

```math
\int |dF/d\lambda|^2 d\lambda \ge B^2/\Delta\lambda
```

by Cauchy–Schwarz. The clock must have a common normalization to compare this cost across stages. This local squared shear measure is distinct from total energy at infinity. Plane symmetry extends indefinitely in the transverse directions. A finite isolated device would require localized initial data and a separate energy and radiation analysis.

## Formal scope

[Interface.lean](../formal/Interface.lean) checks the rotation cancellation and the polynomial identity for the difference of the fluxes. It also checks rational constants in the estimates and the final shortfall implication after clearing denominators. The differential equations, comparison arguments and integral estimates above are mathematical proofs outside Lean.
