# How much curvature does one restored pulse require?

Shrink every length and duration of a pulse by four. For a scaled copy, its extrinsic curvature grows by four and its magnetic Weyl curvature grows by sixteen. The spatial volume shrinks by 64. The integral of squared magnetic curvature over the **whole pulse in spacetime** stays the same.

The issue is whether a clever waveform can beat this scaling. We give a test for which a single successful reading over a pulse duration forces a positive cost, even if the field looks very different from a perfect copy. This limits the number of usable pulses when the spacetime integral of squared curvature is bounded. Finite ADM energy alone supplies no such bound here.

## A local test on a vacuum slice

Let $`g`$ be the spatial metric on an oriented slice, $`K`$ its extrinsic curvature and $`H`$ the magnetic part of the Weyl tensor relative to its unit normal. Choose the sign convention

```math
H_{ij}=(\operatorname{curl}_g K)_{ij}
=\epsilon_i{}^{kl}\nabla_k K_{lj}.
```

This is the vacuum Codazzi identity, up to orientation and sign choices. See [Jezierski and Smołka, Theorem 3.2](https://arxiv.org/pdf/2005.06515#page=6). The tensor $`H`$ is symmetric. All norms and volume elements below use $`g`$ unless the Euclidean chart is specified.

In a port region $`\Omega`$, choose a compactly supported smooth symmetric test tensor $`V`$. Form

```math
\begin{aligned}
D&=\operatorname{sym}\operatorname{curl}_g V,\qquad
N=\int_\Omega |D|^2\,dV_g,\qquad J=\int_\Omega |V|^2\,dV_g,\\[2pt]
p&=\frac{1}{N}\int_\Omega D:K\,dV_g.
\end{aligned}
```

Use a test with $`N\gt 0`$. A copy $`K=aD`$ would read $`a`$. A physical gate would still have to produce an admissible state and supply a way to register the port. This metric-dependent test does not presume that $`D`$ solves the constraints.

Integration by parts moves the curl across the pairing. The volume tensor is parallel and swapping its first and third indices cancels the minus sign. Compact support removes the boundary term. Therefore

```math
Np=\int_\Omega D:K\,dV_g=\int_\Omega V:H\,dV_g .
```

Two applications of Cauchy–Schwarz give local lower bounds

```math
X=\int_\Omega |K|^2\,dV_g\ge Np^2,\qquad
Y=\int_\Omega |H|^2\,dV_g\ge \frac{N^2}{J}p^2 .
```

Radiating the computational history outside the port leaves both bounds intact. Any field still inside the port enters the total reading. Passing this test says nothing about separating the history from the reusable state.

## What compression buys and costs

Consider geometrically similar receivers. In coordinates $`x=c+\lambda y`$, copy the component functions $`g_\lambda(x)=g(y)`$ and $`V_\lambda(x)=V(y)`$, with $`\lambda\gt 0`$. This describes a change of physical scale. Both derivatives and connection coefficients acquire one inverse length, giving $`D_\lambda(x)=D(y)/\lambda`$. Thus $`N_\lambda=\lambda N`$ and $`J_\lambda=\lambda^3J`$. For $`|p|\ge a\gt 0`$,

```math
X\ge A\lambda,\qquad Y\ge B/\lambda,\qquad
A=a^2N,\qquad B=a^2N^2/J .
```

For $`m`$ disjoint ports on the **same slice**, sum the local integrals. Arbitrary positive widths obey

```math
X_{\mathrm{tot}}Y_{\mathrm{tot}}\ge AB
\left(\sum_i\lambda_i\right)\left(\sum_i\lambda_i^{-1}\right)
\ge m^2AB.
```

The difference between the product of the sums and $`m^2`$ is $`\sum_{i\lt j}(\lambda_i-\lambda_j)^2/(\lambda_i\lambda_j)`$. Under a cap $`X_{\mathrm{tot}}\le X_0`$, equal widths $`X_0/(mA)`$ minimize the *required lower bound* on $`Y_{\mathrm{tot}}`$, yielding $`m^2AB/X_0`$. An Einstein solution need not attain these simultaneous minima. Different receiver shapes also work. Cauchy–Schwarz gives $`\sqrt{X_{\mathrm{tot}}Y_{\mathrm{tot}}}\ge\sum_i p_i^2N_i^{3/2}/\sqrt{J_i}`$ using each port's actual norms.

For a binary layer with $`m=2^d`$ and widths $`k^{-d}`$, the bounds are $`A(2/k)^d`$ and $`B(2k)^d`$. Here is the case $`k=4`$ in units of the respective depth-zero bounds. The final column integrates the second bound over one pulse width in time with unit lapse.

| Depth | Simultaneous ports | X / A bound | Y / B bound | Integrated Y / B bound |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 1 |
| 1 | 2 | 1/2 | 8 | 2 |
| 2 | 4 | 1/4 | 64 | 4 |
| 4 | 16 | 1/16 | 4,096 | 16 |
| 8 | 256 | 1/256 | 16,777,216 | 256 |

A decreasing lower bound on $`X`$ does not guarantee small $`X`$. Values on different slices cannot be added as simultaneous costs.

## Counting events in finite time

Use one regular foliation with lapse $`\alpha\ge\alpha_0\gt 0`$ on the receiver regions. Count a port event when $`|p(t)|\ge a`$ for a time of at least $`\tau\lambda`$ in its worldtube. All we need of its geometry is a uniform lower bound $`N(t)^2/J(t)\ge b/\lambda`$, with $`b\gt 0`$. The preceding scaled receivers have $`b=N^2/J`$. Integrating the slice inequality gives

```math
\int_{\mathrm{tube}}|H|^2\,dV_4
=\int\!\int_{\Omega(t)}\alpha |H|^2\,dV_g\,dt
\ge \alpha_0\tau b a^2 .
```

The same result holds for a temporal matched filter. For a nonzero real square-integrable weight $`w`$ supported within the event in scaled time $`s=(t-t_0)/\lambda`$, a reading $`|\int w(s)p(t_0+\lambda s)\,ds|\ge a`$ implies $`\int p(t)^2\,dt\ge\lambda a^2/\lVert w\rVert_2^2`$. Replace $`\tau`$ by $`1/\lVert w\rVert_2^2`$. An instantaneous peak alone gives no duration estimate.

If at most $`r`$ event tubes cover any spacetime point and $`W`$ is the integral of $`|H|^2`$ over their union, then the total number $`n`$ of events satisfies

```math
\boxed{n\,\alpha_0\tau b a^2\le rW.}
```

Even a single chain of accelerating pulses would require infinite $`W`$ under these uniform assumptions. For a binary tree starting with one event at depth zero, $`n=2^{d+1}-1`$ through depth $`d`$. The bound counts restored outputs, so a two-output gate contributes two events when both pass independently.

This rules out such an infinite cascade inside a compact regular spacetime region with bounded curvature in the chosen frame. A singular limit can have infinite $`W`$. A vanishing lapse, degenerating receiver norms, shrinking signal thresholds or unbounded overlap can also invalidate the count. The integral depends on the foliation and is nonnegative. It is distinct from a signed Lorentzian curvature invariant and from energy measured at infinity.

### Where ADM energy enters

For the [maximal conformally flat data](Constraints.md), $`g=\psi^4\delta`$, $`K=\psi^{-2}P`$, $`\rho=|P|_\delta^2`$ and $`1\le\psi\le17/16`$. Direct contraction gives

```math
X_{\mathrm{all}}=\int \rho\psi^{-6}\,d^3x
\le\frac{17}{16}\int\rho\psi^{-7}\,d^3x
=17\pi m_{\mathrm{ADM}}.
```

Thus on a slice satisfying these hypotheses, $`17\pi m_{\mathrm{ADM}}Y_{\mathrm{tot}}\ge m^2 AB`$ for the simultaneous scaled ports. The energy comparison is specific to those slice hypotheses. Applying it to arbitrary later slices would require a separate proof.

## The fixed coordinate receiver in the collision test

The [collision calculation](Interaction.md) uses Euclidean contractions in one chart, even when the physical metric has evolved. Write $`S=\operatorname{sym}\operatorname{curl}_\delta`$. With the [seed operators](Constraints.md) $`A_i=(e\times\nabla)_i`$, $`B=\nabla\times A`$ and $`f=(1-|x|^2)_+^{10}/720`$, let

```math
U_{ij}=A_i A_j f,\quad V=2U^{\mathrm{TF}},\quad T_{ij}=(A_i B_j+A_j B_i)f.
```

Here TF removes the Euclidean trace. The symmetric curl of a multiple of the metric vanishes, so $`SV=T`$. At width $`\lambda`$, this gives exactly the previous coordinate test $`D_\lambda=T((x-c)/\lambda)/\lambda`$. The same argument bounds $`Y_E=\int_{|x-c|\lt\lambda}|S K|^2\,d^3x`$. This integral uses coordinate derivatives. It is possible to sharpen the constant by choosing the least-norm potential for the same test.

### Optimal compact potential

On the unit ball set $`h=\Delta_\perp f=(\Delta-\partial_e^2)f`$, $`I=\int h^2`$ and $`J=\int |V|^2`$. For a scalar $`w`$ in $`H^2_0`$ of the ball, extend by zero. Both $`w`$ and its normal derivative vanish on the boundary. Then $`V_w=2(U+\nabla^2 w)^{\mathrm{TF}}`$ still has $`SV_w=T`$ in distributions, because derivatives commute. Integration by parts gives $`\lVert U\rVert_2^2=I`$, $`\int U:\nabla^2w=0`$ and $`\lVert\nabla^2w\rVert_2^2=\lVert\Delta w\rVert_2^2`$. Expanding the trace gives

```math
\begin{aligned}
J&=8I/3,\\[2pt]
\lVert V_w\rVert_2^2
&=\frac{8}{3}\left(I+\lVert\Delta w\rVert_2^2-\langle h,\Delta w\rangle\right)
=2I+\frac{8}{3}\lVert\Delta w-h/2\rVert_2^2 .
\end{aligned}
```

Take $`r=|x|`$, $`P_2=(3\cos^2\theta-1)/2`$ with $`\theta`$ measured from $`e`$. Put $`q(r)=r^{-3}\int_0^r u^2 f(u)\,du`$ with its continuous center value and $`Q=q(1)`$. A minimizing correction is

```math
w_* = \frac{f}{3}+
\left(q-\frac{f}{3}+\frac{Q}{2}(5r^4-7r^2)\right)P_2 .
```

Indeed $`q-f/3=O(r^2)`$ at the center and $`q'(1)=-3Q`$. The boundary value and normal derivative vanish. For a monomial $`r^j P_\ell`$ the Laplacian gives $`[j(j+1)-\ell(\ell+1)]r^{j-2}P_\ell`$. Substitution gives $`\Delta w_*-h/2=35Qr^2P_2`$ inside. This residual is harmonic and therefore orthogonal to every $`\Delta w`$ with $`w\in H^2_0`$. Pythagoras proves optimality in this class. Since $`\int r^4P_2^2\,d^3x=4\pi/35`$,

```math
J_*=\lVert V_{w_*}\rVert_2^2=\frac{3J}{4}+\frac{1120\pi}{3}Q^2.
```

**Why this exhausts the compact symmetric potentials.** Any difference of two such potentials lies in the distributional kernel of $`S`$ after extension by zero. Discard its trace, which increases the squared norm if retained. At a nonzero Fourier frequency $`\xi`$, a symmetric matrix in the kernel commutes with the skew matrix $`\xi\times`$. In a basis along $`\xi`$ it is scalar on the perpendicular plane and has no mixed entries. Its trace-free part is a multiple of $`(\xi\otimes\xi)^{\mathrm{TF}}`$. Thus every trace-free difference $`Z`$ equals $`(\nabla^2 u)^{\mathrm{TF}}`$ with

```math
\widehat u(\xi)=-\frac{3\xi^i\xi^j\widehat Z_{ij}(\xi)}{2|\xi|^4}.
```

Here the transform uses $`\partial_j\mapsto i\xi_j`$. Compact $`L^2`$ support makes $`\widehat Z`$ bounded. The low-frequency singularity $`O(|\xi|^{-2})`$ is locally integrable in three dimensions and the high-frequency part gives $`H^2`$ regularity, so $`u\in H^2_{\mathrm{loc}}`$. Outside the ball the Hessian is a multiple of the identity. Taking a divergence shows $`\Delta u`$ is constant there. Subtract the resulting quadratic polynomial including its affine terms. The remainder vanishes outside the ball and restricts to $`H^2_0`$ inside. This proves the claim.

For unrestricted smooth symmetric $`K`$ on a neighborhood of the closed ball, the resulting one-port $`Y_E`$ constant is sharp. The orthogonal complement of the range of $`K\mapsto SK`$ in the ball consists exactly of the zero-extended kernel just characterized, by distributional integration by parts. The minimizing potential is orthogonal to that kernel, hence a limit in $`L^2`$ of fields $`SK`$. Such a sequence approaches equality in Cauchy–Schwarz. This argument allows arbitrary symmetric fields. The vacuum constraints could increase the required cost.

### Exact constants and the third derivative

For radial $`f`$, Plancherel and the angular average $`\langle\sin^4\theta\rangle=8/15`$ give $`N=\int|T|^2=(16/15)\int|\nabla\Delta f|^2`$. With $`F=\int f^2`$, exact polynomial integration yields

```math
N\simeq0.01568845662,\qquad N/J=273/5,\qquad J_*\simeq0.00021581316 .
```

For the coordinate receiver at width $`\lambda`$, write $`\mathcal L:K=\sum_{ij}(A_i B_j+A_j B_i)K_{ij}`$. Then

```math
\begin{aligned}
Y_E&\ge\frac{N^2}{J_*}\frac{p^2}{\lambda},
&\frac{N^2}{J_*}&\simeq1.140466448,\\[2pt]
\int_{|x-c|\lt\lambda}|\mathcal L:K|^2\,d^3x
&\ge\frac{N^2}{F}\frac{p^2}{\lambda^5},
&\frac{N^2}{F}&\simeq2244.212056 .
\end{aligned}
```

For the second inequality, move all three derivatives onto $`K`$. The [exact pairing](Interaction.md) is $`Np=-\lambda^4\int f(y)(\mathcal L:K)(c+\lambda y)\,d^3y`$. Apply Cauchy–Schwarz and change variables. The result also holds for a square-integrable weak derivative combination. At fixed amplitude, each halving of width costs a factor 32 in this integrated squared derivative.

### Relating the chart to curvature

For clarity write $`C_{ij}=[ikl]\partial_k K_{lj}`$, using the alternating symbol. Let $`R_{ij}=[ikl]\Gamma^m_{kj}K_{lm}`$. Expanding the covariant derivative gives $`C=\sqrt{\det g}\,g^{-1}H+R`$. The connection acting on the first index of $`K`$ cancels by antisymmetry. Diagonalize $`g`$ in a Euclidean orthonormal basis with eigenvalues $`d_i`$. Then $`\sum_{ij}H_{ij}^2/d_i^2\le (\max d_i/\min d_i)|H|_g^2`$. Since symmetrization decreases the norm,

```math
\frac{N|p|}{\sqrt{\lambda J_*}}
\le \sqrt{Y_E}
\le \sqrt{b_g Y}+\lVert R\rVert_{L^2(d^3x)},\qquad
b_g=\sup_\Omega\sqrt{\det g}\,\frac{\max d_i}{\min d_i}.
```

A chart reading alone cannot distinguish physical curvature from the connection contribution. For example, if $`\lVert R\rVert_2`$ is at most half the left side, then $`Y\ge N^2p^2/(4b_g\lambda J_*)`$.

### A curvature bound for the actual constrained launches

There is a useful exception to the chart ambiguity. On a conformal slice $`g=\sigma^2\delta`$ the symmetric curl obeys

```math
\operatorname{sym}\operatorname{curl}_g(\sigma V)=SV .
```

To see this, set $`u_k=\partial_k\log\sigma`$. The connection is $`\Gamma^m_{kj}=\delta^m_k u_j+\delta^m_j u_k-\delta_{kj}u^m`$. The factor $`\sigma^{-1}`$ from the volume tensor cancels the multiplier on $`V`$. After contraction with $`[ikl]`$, the connection on the first tensor index vanishes. On the second index the term with $`u_k`$ cancels the derivative of the multiplier, the term with $`u_j`$ contracts a symmetric tensor against the alternating symbol, and the remaining term $`[ijl]u^m V_{lm}`$ drops out on symmetrization. This identity also holds distributionally for the zero-extended potential.

Use $`\sigma=\psi^2`$, $`1\le\sigma\le s=(17/16)^2`$ as in the initial construction, and set $`T_\lambda=T((x-c)/\lambda)/\lambda`$. The launch has $`K=\pm a\sigma^{-1}T_\lambda`$ within its own ball. Take a positive amplitude consistent with the stated conformal factor bound. Use the curved potential $`\sigma V_{w_*}((x-c)/\lambda)`$, whose symmetric curl equals $`T_\lambda`$. Its squared norm integrated against $`dV_g`$ is at most $`s\lambda^3J_*`$. Its symmetric curl pairs with the launch with absolute value $`a\int\sigma^{-2}|T_\lambda|_\delta^2\,d^3x\ge a\lambda N/s^2`$. Therefore the actual magnetic curvature satisfies

```math
Y\ge \frac{a^2}{s^5\lambda}\frac{N^2}{J_*}
\gt 0.62200\,\frac{a^2}{\lambda}.
```

Both initial balls satisfy this estimate separately for $`a=1`$. As the whole launch is scaled down, its ADM mass falls linearly while this curvature cost rises inversely. This is a result about the initial states. The fields delivered to a child at a later time could depart from the conformal ansatz.

## Absolute noise and reproducibility

Ideal codewords $`\pm aD_\lambda`$ have separation $`2a\sqrt{\lambda N}`$ in the corresponding spatial $`L^2`$ norm. Against arbitrary additive errors of norm at most $`\eta`$, a guaranteed bit decision requires $`\eta\lt a\sqrt{\lambda N}`$. Otherwise both words can become the zero field. Below that threshold the sign of the pairing suffices for these ideal words. At depth $`d`$ this requires $`k^d\eta^2\lt a^2 N`$. The noise model is absolute and adversarial. It gives no general detector limit for relative errors or a physical readout at infinity.

Run the [exact rational calculation](../experiments/localized/scaling.py) from the repository root.

~~~bash
python3 experiments/localized/scaling.py
lean formal/Scaling.lean
~~~

The script checks the conformal identity on a tensor basis. It verifies the clamped polynomial and harmonic residual, then computes radial integrals as rational multiples of $`\pi`$. [Scaling.lean](../formal/Scaling.lean) proves the algebra of the trace and square completion, finite port aggregation and the duration count with an assumed overlap budget. The ordered inequalities there use natural numbers and admit rational instances by clearing denominators. It also checks the scalar collision under noise and rational normalization identities. The continuum arguments, including the link to vacuum geometry, are given on this page.
