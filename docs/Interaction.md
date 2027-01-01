# How much of the collision can a child use?

Suppose that either bit changes the sign of its own localized wave. Going from input 00 to 01 then changes one incoming wave. Going from 10 to 11 makes exactly the same change. If the two waves simply pass through one another, the change measured at a receiver will be the same in both cases.

NAND demands something different. The first change leaves the answer alone. The second flips it. We can measure the required difference without fitting a classifier.

## A necessary measurement at each child

Use the two disjoint unit balls in [the initial-data construction](Constraints.md). Put $`a=(-1)^i`$, $`b=(-1)^j`$ for bits $`i,j`$ and multiply the signed initial seed by $`\varepsilon`$. For this phase code the desired output is

```math
y=\frac{-1-a-b+ab}{2}.
```

The required sign is negative on rows 00, 01 and 10. It is positive on 11. This phase code is independent of the dual-rail circuit simulator.

At time $`\tau=2.25`$ test the two balls centered at $`c_\pm=(0,\pm1.5,0)`$. Each should receive the first operand of an identical gate, with the same polarization axis $`e_z`$. For compression $`k`$ let $`\lambda=1/k`$. Write $`T`$ for the unscaled compact tensor centered at zero. Define

```math
\begin{aligned}
D_\lambda(x)&=\lambda^{-1}T((x-c)/\lambda),\\[2pt]
p_{ij}&=\frac{\int D_\lambda:K_{ij}^{\mathrm{row}}(\tau)\,d^3x}
{\int |D_\lambda|^2\,d^3x}.
\end{aligned}
```

Here the superscript indicates the whole extrinsic curvature tensor for bit row $`ij`$. The colon contracts both spatial indices with the Euclidean metric. This test uses a fixed Gaussian normal coordinate chart. It has no evolved tetrad, adaptive normalization or row-dependent alignment. It is an interior coordinate diagnostic. A physical detector would require an additional construction.

An exact undressed copy gives $`p_{ij}=\varepsilon y`$. A conformally dressed copy changes the magnitude by order $`\varepsilon^3`$ at small amplitude. By Cauchy–Schwarz, failure of the scalar test rules out a close full copy in relative Euclidean $`L^2`$ norm. Passing it would leave the rest of the metric and the second input of the child to be checked.

**An exact failure in the symmetric layout.** Reflect the system across $`z=0`$. The reflection fixes both input centers and both output centers. It negates each original seed and each receiver template. Where vacuum evolution exists in a symmetry-compatible chart this implies $`p_{01}=-p_{10}`$ at each port. Both readings must approximate the same negative number. At least one error is as large as the desired amplitude. This conclusion uses covariance and uniqueness of the evolution. It applies without a weak-field expansion. The [tilted seed](Constraints.md) breaks the rigid complement symmetry.

## The test that removes one-input effects

Form the mixed coefficient using all four input rows.

```math
M=\frac{p_{00}-p_{01}-p_{10}+p_{11}}4.
```

Any contribution of the form $`u_i+v_j+c`$ cancels. This includes an arbitrary common offset and all effects depending on just one input. For a NAND with per-row error at most $`\varepsilon\delta`$,

```math
|M-\varepsilon/2|\le\varepsilon\delta .
```

Thus $`M=0`$ forces relative error at least one half, even with a freely adjustable common offset. A differentiable response to independent small amplitudes at the origin has $`M=o(\varepsilon)`$ at fixed geometry and time. This obstruction is not uniform over concentrating families. A threshold applied after propagation can give the right sign without restoring an input.

## Retarded quadratic response in vacuum

Use the vacuum [3+1 equations](https://arxiv.org/abs/gr-qc/0703035) with lapse one, shift zero and $`K=-\dot\gamma/2`$. On a regular chart,

```math
\ddot\gamma=-2\operatorname{Ric}(\gamma)
+\dot\gamma\gamma^{-1}\dot\gamma
-\frac{1}{2}\operatorname{tr}(\gamma^{-1}\dot\gamma)\dot\gamma.
```

Expand $`\gamma=I+\varepsilon h+\varepsilon^2 q+\cdots`$. The order-two initial metric is independent of the bit signs since the seeds are disjoint. The order-two initial velocity is zero. The first variation is TT and solves a free wave equation,

```math
h(t)=-2 S_t(a T_L+b T_R),\qquad
S_t=\frac{\sin(t|\nabla|)}{|\nabla|},\qquad C_t=\cos(t|\nabla|).
```

The TT projection of the linearized Ricci operator on $`q`$ supplies the Laplacian term. In the part quadratic in $`h`$ the first-order connection is

```math
\Gamma^m_{ij}=(h_{im,j}+h_{jm,i}-h_{ij,m})/2 .
```

The quadratic Ricci tensor is $`-\partial_k(h_{km}\Gamma^m_{ij})+\partial_j(h_{km}\Gamma^m_{ik})-\Gamma^k_{jm}\Gamma^m_{ik}`$. The middle term drops out against a divergence-free test. The term involving the trace of the velocity in the metric equation has no quadratic contribution. Apply the backward cosine propagator $`D=C_{\tau-t}D_\lambda`$ and integrate by parts. With $`[\ ]_{ab}`$ selecting the coefficient of $`ab`$, the result for the extrinsic curvature projection is

```math
\begin{aligned}
M&=\varepsilon^2 C+o(\varepsilon^2),\\[2pt]
C&=\frac{1}{\lVert D_\lambda\rVert_2^2}\int_0^\tau\!\int
\bigg[\partial_k D_{ij}h_{km}\Gamma^m_{ij}\\[2pt]
&\qquad-D_{ij}\left(\Gamma^k_{jm}\Gamma^m_{ik}
+\frac{1}{2}\dot h_{im}\dot h_{mj}\right)\bigg]_{ab}d^3x\,dt.
\end{aligned}
```

The expansion assumes twice differentiable dependence on launch amplitudes. The calculation evaluates the coefficient directly by inserting both cross assignments into the integrand. It does not subtract four nearly equal nonlinear simulations. There is no bound here on the higher orders at finite amplitude.

### How to reproduce the integration

The [C++ kernel](../experiments/localized/interaction.cpp) uses free-space Green functions. For the radial scalar seed $`f(r)=(1-r^2)_+^{10}/720`$ define $`q_\pm=(1-(r\pm t)^2)_+`$. Spherical means give

```math
\begin{aligned}
S_t f &=\frac{q_-^{11}-q_+^{11}}{31680r},\\[2pt]
C_t f &=\frac{(r-t)q_-^{10}+(r+t)q_+^{10}}{1440r}.
\end{aligned}
```

The cubic TT differential operator commutes with free propagation. Fourth-order Taylor coefficients in $`r^2`$ give both the tensor and its gradient. The implementation cancels the removable singularity at the center analytically. It checks the zero-time field against the direct polynomial, spatial derivatives and the wave equation by finite differences. It also tests vanishing response before the source can reach either receiver. The mirror test uses paired azimuthal samples to avoid introducing a numerical asymmetry.

The principal quadrature follows each backward shell centered at a receiver. Time, radius and polar cosine use Gauss–Legendre nodes. Azimuth uses a uniform midpoint rule. The second quadrature uses distances $`r_L,r_R`$ from the two sources, with volume element $`r_L r_R\,dr_L\,dr_R\,d\theta/3`$. This changes the integration grid while sharing the physical integrand. At high compression the receiver shells are thin, so convergence in source coordinates is slower.

~~~bash
work=$(mktemp -d)
g++ -std=c++17 -O3 -ffp-contract=off -fPIC -shared \
    experiments/localized/interaction.cpp -o "$work/interaction.so"
SOLVER_DIR="$work" python3 experiments/localized/interaction.py
~~~

| Compression | Lower y coefficient | Higher y coefficient | Largest relative difference between grids |
|---:|---:|---:|---:|
| 1 | −2.1409e−5 | −1.2117e−5 | 0.0000162% |
| 2 | −2.3910e−5 | −7.9623e−5 | 0.0132% |
| 4 | −3.6440e−6 | −1.3679e−5 | 0.839% |
| 8 | −2.8632e−7 | −1.0927e−6 | Only receiver grid |
| 16 | −1.8953e−8 | −7.2573e−8 | Only receiver grid |
| 32 | −1.2018e−9 | −4.6052e−9 | Only receiver grid |

The values are from 52 nodes per variable with receiver-centered integration. The two-source integration uses 36 nodes per nonangular variable for the two widest cases and 52 for the third, with four times as many azimuthal points. The [run record](../results/check.txt) includes all refinements.

At $`\varepsilon=0.1`$ and $`k=8`$, a restored signal needs $`M=0.05`$. The larger predicted quadratic magnitude is only $`1.09\times10^{-8}`$. This estimate has the wrong sign as well. Reversing a detector convention could change a sign but cannot supply the missing amplitude. This example concerns the truncated model. Only the symmetric layout has the exact nonlinear sign exclusion above.

## An exact test of compression

Write $`T_{ij}=\mathcal L_{ij} f`$ for the cubic operator defined in [Constraints.md](Constraints.md). Let $`N=\int |T|^2`$ and $`I=\int f`$. At any fixed time and center, pairing a field $`K`$ with the compressed template gives

```math
p_\lambda=-\frac{\lambda^4}{N}
\int f(y)\sum_{ij}(\mathcal L_{ij} K_{ij})(c+\lambda y)\,d^3y.
```

The numerator acquires $`\lambda^2`$ from volume and amplitude. Moving the three derivatives onto the field contributes another $`\lambda^3`$. The denominator is $`\lambda N`$. Boundary terms vanish because the seed is compact and smooth enough. Thus a polynomial background through degree two contributes zero. For a field with three continuous spatial derivatives, a reading of magnitude at least $`(1-\delta)\varepsilon`$ requires

```math
\sup_{|x-c|\le\lambda}
\left|\sum_{ij}\mathcal L_{ij}K_{ij}(x)\right|
\ge \frac{N}{I}(1-\delta)\varepsilon k^4,
\qquad N/I\simeq 76.4977 .
```

This identity is exact for the specified test. In a fixed smooth background the matched coefficient is $`O(k^{-4})`$. Doubling compression requires 16 times the corresponding derivative scale at a fixed tolerance and launch amplitude. A dynamically sharpening field could meet that requirement. The calculation excludes the shortcut of merely testing ever smaller regions of a smooth field.

## What an end-to-end gate would still need

A full calculation must propagate a localized vacuum state through both child gates. It must supply their second operands without changing the claimed first operands, transport a record away and measure the complete output fields against the same specifications. A causal isolation test should change the record while keeping the useful input fixed, then remove the useful signal. The prescribed [radiation budgets](Angular.md) are independent of this Cauchy calculation. No far-field history extraction is inferred from these interior readings.
