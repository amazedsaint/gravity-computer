# How to evolve a collision and read both ports

We can ask what arrives at the two proposed child gates before assigning bits to either waveform. We start all four rows at the same mass, evolve their metrics separately and compare the arriving extrinsic curvature with a copy of the original input. The [collision results](Collision.md) use the method below.

## Run the experiment

From the repository root, with the dependencies in [requirements.txt](../requirements.txt), choose a CPU or CUDA build of [the same equations](../experiments/localized/harmonic.cu). Here is the CPU build.

~~~bash
export SOLVER_DIR="$(mktemp -d)"
g++ -x c++ -std=c++17 -O3 -fopenmp -fPIC -shared \
    experiments/localized/harmonic.cu -o "$SOLVER_DIR/harmonic.so"
~~~

For a CUDA device with a matching compiler, build this way.

~~~bash
export SOLVER_DIR="$(mktemp -d)"
nvcc -std=c++17 -O3 -Xcompiler=-fPIC -shared \
    experiments/localized/harmonic.cu -o "$SOLVER_DIR/harmonic.so"
~~~

Run [the exact-solution check](../experiments/localized/kasner.py) first. Then try [the collision driver](../experiments/localized/evolution.py). Each command after the first evolves four input rows per resolution. The smallest grids are for testing the code.

~~~bash
python3 experiments/localized/kasner.py
python3 experiments/localized/evolution.py --n 6 8 --epsilon 1
python3 experiments/localized/evolution.py --n 8 --epsilon 1 --aligned
python3 experiments/localized/evolution.py --n 8 --epsilon 1 --margin 1
python3 experiments/localized/evolution.py --n 8 --epsilon 1 --nested
~~~

The default right seed has axis $`(1,2,3)/\sqrt{14}`$. The `--aligned` control uses $`e_y`$ for the right seed and keeps $`e_z`$ on the left. The reflected control must give zero mixed response. The default box has half-lengths $`(4,5,4)`$. The `--margin` option enlarges all six faces in physical units, rounded out to the grid. The `--nested` option uses a second grid at twice the spacing and requires even `--n`. Its boundary treatment is described in [Collision.md](Collision.md).

## What is being evolved?

Use signature $`(-,+,+,+)`$ and harmonic coordinates. Greek indices run from 0 through 3. Spatial indices run from 1 through 3. The ten symmetric metric components are stored as deviations from the Minkowski metric, together with $`V_{\mu\nu}=\partial_t g_{\mu\nu}`$. The equations retain the full inverse metric and the nonlinear source. They follow [Lindblom et al., equations 3–5](https://arxiv.org/pdf/gr-qc/0512093#page=2).

```math
\begin{aligned}
\Gamma_{\mu\alpha\beta}
&=\tfrac12(\partial_\alpha g_{\mu\beta}
+\partial_\beta g_{\mu\alpha}-\partial_\mu g_{\alpha\beta}),\\[2pt]
C_\mu &=g^{\alpha\beta}\Gamma_{\mu\alpha\beta},\\[2pt]
Q_{\mu\nu}
&=2g^{\alpha\beta}g^{\rho\sigma}
\big(\partial_\rho g_{\alpha\mu}\partial_\sigma g_{\beta\nu}
-\Gamma_{\mu\alpha\rho}\Gamma_{\nu\beta\sigma}\big),\\[2pt]
\partial_t V_{\mu\nu}
&=\frac{Q_{\mu\nu}-2g^{0i}\partial_iV_{\mu\nu}
-g^{ij}\partial_i\partial_jg_{\mu\nu}}{g^{00}}.
\end{aligned}
```

These are the harmonic **reduced** equations. A smooth solution satisfies the vacuum Einstein equations when the harmonic constraints $`C_\mu=0`$ are preserved. The continuum propagation argument relies on initial vacuum constraints and compatible boundary data. A small value of $`C_\mu`$ at the initial instant alone cannot establish either condition.

We use a cell-centered grid with spacing $`h=1/n`$. Fourth-order centered differences approximate the spatial derivatives. For the off-diagonal terms, subtract the second differences along $`e_i-e_j`$ from those along $`e_i+e_j`$ and divide by four. The directional parameter has step $`h`$ in each coordinate. Classical fourth-order Runge–Kutta takes equal steps to $`t=2.25`$ with $`\Delta t/h\le0.35`$. In a single box the outer two cell layers remain at their initial values. These artificial boundaries can reflect waves and violate constraints. Changing the box gives an empirical check on contamination.

## Starting the clock

For signs $`a=(-1)^i`$, $`b=(-1)^j`$, set $`P=\varepsilon(aT_L+bT_R)`$ with the [compact transverse and trace-free seeds](Constraints.md). The seeds are disjoint, so every row uses the same solution of

```math
\Delta\psi=-|P|^2\psi^{-7}/8,\qquad \psi\longrightarrow 1
\quad\text{at spatial infinity}.
```

The driver iterates the free-space Newton potential over the source box. It then evaluates the converged source on the full grid with a padded convolution. This keeps the long-range mass term. The overlap error compares the two evaluations of $`\psi-1`$ on the source box. A separate residual, `initial_relative_H`, is the maximum of $`|8\Delta_h\psi+|P|^2\psi^{-7}|`$ divided by the maximum of $`|P|^2\psi^{-7}`$ there.

Choose initial lapse one and shift zero. With $`m=\psi^4`$ the data are

```math
\begin{aligned}
g_{00}&=-1, &g_{0i}&=0, &g_{ij}&=m\delta_{ij},\\[2pt]
V_{00}&=0, &V_{0i}&=-\frac{\partial_i m}{2m}, &
V_{ij}&=-2\psi^{-2}P_{ij}.
\end{aligned}
```

The initial trace of the extrinsic curvature vanishes. Contracting the spatial connection gives $`-\partial_i m/(2m)`$, which the time derivative $`V_{0i}`$ cancels in $`C_i`$. The driver uses the same difference stencil in the interior for this cancellation.

## A curved exact solution checks the update

Kasner spacetime in proper time $`s\gt 0`$ has metric

```math
-ds^2+\sum_i s^{2p_i}(dX^i)^2,\qquad
(p_1,p_2,p_3)=(-1/3,2/3,2/3).
```

Its vacuum conditions are $`\sum p_i=\sum p_i^2=1`$. To see why, the time component of the Ricci tensor is $`(\sum p_i-\sum p_i^2)/s^2`$. Each spatial diagonal component is $`p_i(\sum p_j-1)s^{2p_i-2}`$. Set $`\tau=\log s`$ and $`p_0=1`$. In coordinates $`X=(\tau,X^1,X^2,X^3)`$ the diagonal entries are $`\eta_{AA}e^{2p_A\tau}`$. These coordinates are harmonic since $`\sqrt{-g}\,g^{00}=-1`$ and the spatial entries depend only on time.

The test applies a constant invertible linear map $`X=Lx`$ so the exact metric depends on all four coordinates. This also exercises the terms with mixed derivatives. The entries of $`L`$ are fixed in [kasner.py](../experiments/localized/kasner.py). The exact transformed fields are

```math
\begin{aligned}
g_{\mu\nu}&=\sum_A L^A{}_\mu L^A{}_\nu\,\eta_{AA}e^{2p_A\tau},\\[2pt]
V_{\mu\nu}&=\sum_A 2p_A L^0{}_0 L^A{}_\mu L^A{}_\nu\,\eta_{AA}e^{2p_A\tau}.
\end{aligned}
```

The test starts at $`t=0.024`$ and takes one step of size $`0.32h`$ on a $`21^3`$ grid. Each of four stages reaches at most two cells in any direction. The center is independent of the frozen boundary for this one step. On halving $`h`$, the central error should decrease by about $`2^5=32`$ since the spatial error accumulates over a step of length $`O(h)`$ and the time integrator has fifth-order **local** error. A fixed-time evolution requires a separate convergence study.

## Reading the receiver

On the final slice the shift need no longer vanish. Reconstruct the lapse and extrinsic curvature from the spacetime connection,

```math
\alpha=(-g^{00})^{-1/2},\qquad
K_{ij}=-\alpha g^{0\mu}\Gamma_{\mu ij}.
```

The two centers are $`c=(0,\pm1.5,0)`$. At each center `C_rms` is the square root of the spatial average of $`\sum_\mu C_\mu^2`$ in the unit ball. The relative measure divides the Euclidean norm of the constraint array by that of all first derivatives of the metric in the same ball. These are coordinate diagnostics.

At compression $`k=1,2`$ take $`\lambda=1/k`$ and $`D=\lambda^{-1}T_z((x-c)/\lambda)`$. Inside the ball of radius $`\lambda`$, use ordinary component sums and equal cell volumes. For the required NAND sign $`y=(-1-a-b+ab)/2`$ the two measurements are

```math
p=\frac{\langle D,K\rangle}{\langle D,D\rangle},
\qquad
E=\frac{\lVert K-\varepsilon yD\rVert_2}
{\varepsilon\lVert D\rVert_2}.
```

The first number measures the amplitude in one selected shape. The second includes all unmatched spatial tensor components inside the ball. The target is the original undressed template. Conformal dressing changes a weak launch by $`O(\varepsilon^3)`$. A successful scalar reading would still leave the rest of the child state untested.

For each port and width, the output table decomposes the rows as $`p=\bar p+aA+bB+abM`$. It reports the first three coefficients divided by $`\varepsilon`$ and the last divided by $`\varepsilon^2`$. A restored NAND would need $`M/\varepsilon^2=1/(2\varepsilon)`$. A comparison with the [independent quadratic calculation](Interaction.md) tests the sign and magnitude of the weak-field interaction.

## Independent linear prediction

The first variation about flat spacetime is a free transverse and trace-free wave. Its extrinsic curvature equals $`\cos(t|\nabla|)P`$. The driver evaluates its overlap with each receiver without evolving a grid. Apply the radial cosine propagator to the seed potential $`f(r)=(1-r^2)_+^{10}/720`$. At $`t=2.25\gt 1`$, spherical means give

```math
G(r)=\frac{r-t}{1440r}\big(1-(r-t)^2\big)_+^{10}.
```

The cubic tensor operator commutes with propagation. With $`s=r^2`$, derivatives of $`G`$ taken with respect to $`s`$, and $`x`$ relative to the source, the propagated tensor is $`v\otimes d+d\otimes v`$ where

```math
v=e\times x,\qquad
d=16eG''(s)+8\big(se-(e\cdot x)x\big)G'''(s).
```

The quadrature is centered on the receiver. It splits the polar interval at the shell edges, uses 24 Gauss–Legendre nodes in radius and polar cosine, and samples 16 azimuths. For the tilted case it predicts

| Center y | Compression | Linear A divided by amplitude | Linear B divided by amplitude |
|---:|---:|---:|---:|
| −1.5 | 1 | −0.04065122 | −0.02481652 |
| +1.5 | 1 | −0.04065122 | −0.01293104 |
| −1.5 | 2 | −0.01489423 | −0.00907975 |
| +1.5 | 2 | −0.01489423 | −0.00475061 |

At this order the left input controls the sign at both ports. Row 10 gives a positive reading where NAND requires a negative one. The conclusion is specific to the fixed geometry and weak signals.

## An exact wrong-sign result for the tilted collision

**Claim.** Fix the two centers, the tilted seeds and harmonic time $`t=9/4`$. Suppose the all-space vacuum development is differentiable at zero amplitude in this gauge through the readout time, with enough regularity to differentiate the reduced equations and the port integrals. At both ports, for both $`k=1`$ and $`k=2`$,

```math
\lim_{\varepsilon\to0^+}\frac{p_{10}}{\varepsilon}
>\frac{29}{5000}.
```

In particular some common interval of sufficiently small positive amplitudes gives the wrong sign on row 10. Its target is $`-\varepsilon`$. This statement provides no numerical endpoint for that interval. It does not require a bound on the quadratic response.

**Why harmonic time matters.** The initial potential has $`\psi-1=O(\varepsilon^2)`$ by the [fixed-point estimate](Constraints.md). Its gradient has the same order since the source is compact and the differentiated Newton kernel is locally integrable. Thus the initial spacetime metric differs from flat space by $`O(\varepsilon^2)`$ and $`V_{0\mu}=O(\varepsilon^2)`$. Initially $`V_{ij}=-2\varepsilon(aT_L+bT_R)_{ij}+O(\varepsilon^3)`$. Differentiating the reduced equations at the flat solution gives ten free waves. The time components have zero first variation, so the lapse and shift are unchanged at this order. At **fixed harmonic time** the first variation of $`K`$ is therefore $`\cos(t|\nabla|)(aT_L+bT_R)`$. For row 10, $`a=-1`$ and $`b=1`$. The limit is the right linear coefficient minus the left one.

**Computing the limit exactly.** The following derivation replaces the numerical angular quadrature with polynomial integration. Run the [arithmetic check](../experiments/localized/linear_sign.py) using only the Python standard library.

~~~bash
python3 experiments/localized/linear_sign.py
~~~

Write $`f_\lambda(r)=\lambda^2 f(r/\lambda)`$. The cubic tensor operator on $`f_\lambda`$ produces exactly the scaled receiver. Let $`R=3\sqrt2/2`$ be the source-to-receiver distance. Define the radial scalar convolution $`J=f_\lambda*f`$ on three-dimensional space and the odd function $`H(s)=sJ(|s|)`$. The radial cosine evolution of $`J`$ near $`R`$ is

```math
F(R)=\frac{H(R-t)+H(R+t)}{2R}=\frac{H(R-t)}{2R},
```

because $`R+t`$ exceeds the sum of the support radii. The odd continuation handles $`R-t\lt 0`$. Put $`d=R-t`$ and $`h_\lambda(r)=r f_\lambda(|r|)`$ on the real line. In the radial convolution, integrating out the angle gives, for $`s\gt 0`$,

```math
H(s)=2\pi\int_0^\lambda h_\lambda(r)
\int_{|r-s|}^{r+s} h_1(q)\,dq\,dr.
```

Differentiate once and use oddness to combine the two endpoint terms. Further derivatives through order six introduce no boundary distribution since the seed vanishes to order ten. Thus

```math
H^{(j)}(d)=2\pi\int_{-\lambda}^{\lambda}
h_\lambda(r)h_1^{(j-1)}(r+d)\,dr,\qquad 1\le j\le 6.
```

Only $`r\in[-\lambda,\lambda]\cap[-1-d,1-d]`$ contributes. After division by $`\pi`$ these are polynomial integrals over endpoints in $`\mathbb Q(\sqrt2)`$.

**Putting the polarization back.** Use the orthonormal basis $`(u,v,z)`$ with $`u`$ pointing from source to receiver, $`z=e_z`$ and $`v=z\times u`$. In Fourier space set $`q=|\xi|^2`$. Contracting the two cubic symbols, including conjugation of the receiver, multiplies the scalar overlap by

```math
P_e(\xi)=2q\big(q(e\cdot z)-(\xi\cdot e)(\xi\cdot z)\big)^2
-2q^2\big(\xi\cdot(e\times z)\big)^2 .
```

At either port the Fourier phase depends only on $`\xi_u`$. The radial factors are unchanged under independent reflections of $`\xi_v`$ and $`\xi_z`$. In the first square of $`P_e`$ the terms before squaring are $`e_z(q-\xi_z^2)`$, $`-e_u\xi_u\xi_z`$ and $`-e_v\xi_v\xi_z`$. Each mixed product is odd under at least one transverse reflection. In the other square the cross term is proportional to $`e_u e_v\xi_u\xi_v`$, also odd. Thus the polarization form is diagonal in the local $`(u,v,z)`$ basis at **each port separately**. This argument applies to the linear overlap, even when reflection is no symmetry of the full tilted collision.

With $`w=\xi_v^2+\xi_z^2`$, the angular means around $`u`$ of $`\xi_z^2`$ and $`\xi_z^4`$ are $`w/2`$ and $`3w^2/8`$. The three diagonal multipliers are

```math
\overline P_z=2q^2\xi_u^2+\tfrac34 qw^2,\quad
\overline P_u=-qw^2,\quad
\overline P_v=-\overline P_z-\overline P_u.
```

Let $`U,Z,V`$ denote the **unnormalized** overlaps for those respective source axes $`u,z,v`$. With $`\Delta_\perp=\partial_v^2+\partial_z^2`$ the first two are $`U=\Delta_\perp^2\Delta F`$ and $`Z=-2\partial_u^2\Delta^2 F-3U/4`$, evaluated at $`Ru`$. For a radial function $`G`$ there, $`\Delta_\perp^2 G=8(G''/R^2-G'/R^3)`$. Applying this identity with $`G=\Delta F`$ gives, writing $`H_j=H^{(j)}(d)`$,

```math
\begin{aligned}
U&=4\left(\frac{H_4}{R^3}-\frac{3H_3}{R^4}+\frac{3H_2}{R^5}\right),\\[2pt]
Z&=-\frac{H_6}{R}+\frac{2H_5}{R^2}-\frac{2H_4}{R^3}-\frac34 U,\\[2pt]
V&=-Z-U.
\end{aligned}
```

The denominator is $`\lambda N`$ with $`N=\int |T_z|^2=(16/15)\int|\nabla\Delta f|^2`$, obtained by averaging $`P_z`$ over the full sphere. The left input contributes $`Z/(\lambda N)`$. The tilted right input has squared axis components $`(18,9,1)/28`$ in order $`(z,u,v)`$ at the lower port and $`(18,1,9)/28`$ at the upper port. Hence its coefficients are $`(18Z+9U+V)/(28\lambda N)`$ and $`(18Z+U+9V)/(28\lambda N)`$.

The script represents every coefficient as $`a+b\sqrt2`$ with rational $`a,b`$. It bounds $`\sqrt2`$ between consecutive multiples of $`10^{-44}`$ by integer squaring and compares each difference to $`29/5000`$ before converting any value for display. The smallest difference is about $`0.005814479`$ at the lower port for $`k=2`$. This certifies the arithmetic of the first variation. The nonlinear implication uses the differentiability assumption above.

### Rotating the right axis cannot repair the weak-signal sign

Keep the left seed and both receivers fixed to $`z`$. Choose **any fixed unit axis** $`e`$ for the right seed. Both source-to-port distances are $`R`$, so the left coefficient equals the right coefficient for $`e=z`$. The exact arithmetic also checks that each of $`(U-Z)/(\lambda N)`$ and $`(V-Z)/(\lambda N)`$ exceeds $`147/10000`$ at both widths. Diagonality therefore gives

```math
\begin{aligned}
\lim_{\varepsilon\to0^+}\frac{p_{10}}{\varepsilon}
&=\frac{(U-Z)(e\cdot u)^2+(V-Z)(e\cdot v)^2}{\lambda N}\\[2pt]
&\ge \frac{147}{10000}\big(1-(e\cdot z)^2\big).
\end{aligned}
```

For every nonparallel fixed axis this bound is strictly positive. The admissible small-amplitude interval may depend on the axis. If $`e=\pm z`$, reflection through the plane $`z_{\rm coord}=0`$ fixes the centers, negates both seeds and negates each receiver template. In a reflection-compatible chart, uniqueness then gives $`p_{01}=-p_{10}`$. Both rows demand a strictly negative reading. This covers the parallel case without dividing by a vanishing gap.

## One bound for all compression factors

The two-width calculation extends to **every** $`0\lt\lambda\le 1`$. The readout time and the receiver centers stay fixed. Write $`g_u=(U-Z)/(\lambda N)`$ and $`g_v=(V-Z)/(\lambda N)`$. Then

```math
g_u(\lambda)>\frac{\lambda^4}{25},\qquad
g_v(\lambda)>\frac{\lambda^4}{25}.
```

Consequently the limit of $`p_{10}/\varepsilon`$ is bounded below by $`\lambda^4(1-(e\cdot z)^2)/25`$ for any fixed right axis. A smaller receiver weakens the leading signal while retaining the sign error. The result concerns shrinking a test inside the same collision. Rescaling the entire spacetime is a different operation.

**Why two polynomials suffice for each gap.** Put $`s_*=1+d`$, about $`0.87132`$. In the formula for $`H_j`$ the upper endpoint is always $`\lambda`$. The lower endpoint is $`-\lambda`$ until $`\lambda=s_*`$, then $`-s_*`$. Expand $`f(r)=\sum_m c_m r^m`$ inside its support. All powers $`m`$ are even, from 0 through 20. The polynomial $`h_1^{(j-1)}(r+d)=\sum_q a_{jq}r^q`$ has degree at most 20 for $`2\le j\le 6`$. A single pair of terms contributes the following to $`H_j/(\pi\lambda)`$, where $`\ell=-\min(\lambda,s_*)`$,

```math
\frac{2c_m a_{jq}}{m+q+2}
\left(\lambda^{q+3}-\lambda^{1-m}\ell^{m+q+2}\right).
```

On the smaller branch only odd $`q`$ survive. The powers run from 4 through 22 in steps of two. Dividing either gap by $`\lambda^4`$ gives a polynomial of degree at most 9 in $`\lambda^2`$. On the larger branch the powers lie between $`-19`$ and $`23`$. Multiplication by $`\lambda^{19}`$ gives a polynomial of degree at most 42 in $`\lambda`$.

**Checking the full intervals.** Run [all_widths.py](../experiments/localized/all_widths.py) from the repository root.

~~~bash
python3 experiments/localized/all_widths.py
~~~

For each gap $`g`$ the script converts the following polynomials to Bernstein form on their closed intervals. The first has a polynomial continuation at zero.

| Variable | Interval | Polynomial | Degree bound |
|---|---|---|---:|
| $`x=\lambda^2`$ | $`[0,s_*^2]`$ | $`g/\lambda^4-1/25`$ | 9 |
| $`x=\lambda`$ | $`[s_*,1]`$ | $`\lambda^{19}(g-\lambda^4/25)`$ | 42 |

On an interval $`[a,b]`$ write $`x=a(1-t)+bt`$ with $`0\le t\le 1`$. In Bernstein form the polynomial of degree at most $`n`$ equals $`\sum_i b_i\binom{n}{i} t^i(1-t)^{n-i}`$. The weights are nonnegative and sum to one. Positive coefficients prove strict positivity everywhere, including the endpoints. For reproducibility, a Horner step $`P\mapsto xP+c`$ from degree $`n-1`$ to $`n`$ updates the coefficients by

```math
b_i^{\rm new}=c+a\frac{n-i}{n}b_i+b\frac{i}{n}b_{i-1},
```

taking missing coefficients to be zero. The smallest coefficients for the two gaps are approximately $`0.02907218`$ and $`0.10035665`$ on the smaller branch. On the larger branch they are $`0.00017723`$ and $`0.00422315`$. The script checks all $`2(10+43)=106`$ signs with rational enclosures in $`\mathbb Q(\sqrt2)`$. No sampling of widths enters this bound.

**When does one amplitude interval work at all widths?** Strengthen the differentiability assumption so the remainder $`E_\varepsilon=K_{10}-\varepsilon K'_{10}(0)`$ is $`o(\varepsilon)`$ in the spatial $`C^3`$ norm on both unit receiver balls at the readout time. The [three integrations by parts](Interaction.md#an-exact-test-of-compression) then give

```math
\left|\frac{\langle D_\lambda,E_\varepsilon\rangle}
{\|D_\lambda\|_2^2}\right|
\le\frac{\lambda^4}{N}\left(\int f\right)
\sup_{\text{unit ball}}\left|\sum_{ij}\mathcal L_{ij}E_{\varepsilon,ij}\right|
=o(\varepsilon\lambda^4)
```

uniformly over $`0\lt\lambda\le 1`$. For each fixed nonparallel right axis, one sufficiently small positive amplitude interval therefore fails the row-10 sign test at both ports for **all** $`k=1/\lambda\ge1`$, even if compression is chosen as a function of amplitude. The parallel case still follows by reflection. The uniform conclusion requires the stated spatial regularity. It does not cover a varying axis or a moving receiver.

## Why these seeds meet the regularity condition

The all-width estimate above needs control of three spatial derivatives of the remainder. Here is a local proof for the specified family. Let $`P_0=aT_L+bT_R`$ denote the unscaled signed seed, let $`T=9/4`$ and write $`B`$ for the union of both unit receiver balls. For sufficiently small $`|\varepsilon|`$ the continuum harmonic development satisfies

```math
\sup_{0\le t\le T}
\big\|K(t)-\varepsilon\cos(t|\nabla|)P_0\big\|_{C^3(B)}
\le C_T\varepsilon^2 .
```

This is a written continuum argument. It supplies no explicit cutoff for the amplitude and no estimate of the error of the mesh evolution. Other launch families require a corresponding estimate before the uniform conclusion can be used.

### Initial norms on finite balls

Spatial $`H^m`$ denotes the square-integrable derivatives through order $`m`$. The compact seeds are in $`H^6(\mathbb R^3)`$ since their lowest vanishing power at the edge is seven. The [Newton potential bound](Constraints.md) gives $`\|\psi-1\|_\infty=O(\varepsilon^2)`$. On a finite ball, for $`r\lt r'`$, interior elliptic regularity gives

```math
\begin{aligned}
\|\psi-1\|_{H^{m+2}(B_r)}
&\le C\left(\|\psi-1\|_{L^2(B_{r'})}
+\varepsilon^2\big\||P_0|^2\psi^{-7}\big\|_{H^m(B_{r'})}\right).
\end{aligned}
```

Use successively $`m=0,2,4,6`$ on nested balls ending at radius nine. The first step uses $`\psi\ge1`$. At subsequent steps $`H^m`$ is an algebra and smooth composition with $`s\mapsto s^{-7}`$ is bounded near one. Thus $`\|\psi-1\|_{H^8(B_9)}=O(\varepsilon^2)`$ with constants independent of the center.

The spatial metric has a $`1/r`$ tail. To avoid assuming that it is square integrable after subtracting the flat metric, first solve a local problem. For any center $`x_0`$ use a smooth cutoff $`\chi`$ equal to one on the radius-eight ball and zero outside radius nine. On the initial slice multiply $`h=g-\eta`$ and $`V=\partial_t g`$ by $`\chi`$. Define $`W_i=\partial_i h`$ **after** the cutoff. For $`Y=(h,V,W)`$ the initial expansion is

```math
Y(0)=\varepsilon Y_1(0)+O_{H^6}(\varepsilon^2),\qquad
(V_1)_{ij}(0)=-2\chi P_{0,ij}.
```

All other components of $`Y_1(0)`$ vanish. This follows from $`\partial_t g_{0i}=-2\partial_i\log\psi`$ and $`\partial_t g_{00}=0`$ initially before the cutoff. We use this auxiliary problem only inside its region of dependence.

### Existence through the fixed readout time

Suppress the symmetric metric indices in the harmonic reduced equations and use

```math
\begin{aligned}
\partial_t h&=V,\\[2pt]
-g^{00}\partial_t V-2g^{0i}\partial_i V-g^{ij}\partial_i W_j&=-Q,\\[2pt]
g^{ij}(\partial_t W_j-\partial_j V)&=0.
\end{aligned}
```

The last equation preserves $`W_i=\partial_i h`$ because the spatial block of the inverse metric is positive near flat space. This first-order system has symmetric spatial matrices. Its time matrix $`A^0=\operatorname{diag}(I,-g^{00}I,(g^{ij})\otimes I)`$ is uniformly positive in a small state ball. The coefficients are smooth with bounded derivatives there and the source has a linear part plus a smooth quadratic remainder. Thus the local symmetric hyperbolic theorem applies with spatial dimension 3 and Sobolev order 6. See [Tice, Assumption 2.3.1 and Theorem 2.4.2](https://www.math.cmu.edu/~iantice/notes/quasilinear_hyperbolic_systems.pdf#page=21).

Use the energy

```math
E_6(t)=\sum_{|\alpha|\le6}\int
(\partial_x^\alpha Y)^{\mathsf T} A^0(Y)\,\partial_x^\alpha Y\,d^3x .
```

As long as $`\|Y\|_{H^6}`$ stays small, this is equivalent to its square and the equations give $`\|\partial_tY\|_{H^5}\le C\|Y\|_{H^6}`$. Commute spatial derivatives through the equations, pair with the corresponding differentiated field and integrate by parts. The symmetric principal terms leave first derivatives of the matrices. These are bounded in supremum norm by $`C\|Y\|_{H^6}`$. Each principal commutator pairs a differentiated coefficient with a first spacetime derivative of $`Y`$, sharing at most five additional spatial derivatives between them. The $`H^5`$ product estimate bounds their $`L^2`$ norms by $`C\|Y\|_{H^6}^2`$. Standard smoothing justifies the resulting energy inequality at the stated regularity,

```math
E_6'\le C\big(E_6+E_6^{3/2}\big).
```

Starting from $`E_6(0)=O(\varepsilon^2)`$, Gronwall on the small-norm interval keeps the norm strictly below its bootstrap bound through $`T`$ for sufficiently small $`|\varepsilon|`$. The local existence time has a uniform positive lower bound while the norm is bounded and the values stay inside a smaller state ball. Continuing the solution gives $`\sup_{[0,T]}\|Y\|_{H^6}=O(|\varepsilon|)`$.

### Why the cutoff does not change the vacuum answer

Near flat space characteristic speeds are less than two in magnitude, by continuity from speeds zero and one in magnitude. The harmonic constraints vanish initially on the radius-eight ball. There the Hamiltonian and momentum constraints give $`G_{\mu\nu}n^\nu=0`$ for the Einstein tensor $`G`$ and future unit normal $`n`$. The reduced equations give $`R_{\mu\nu}=\nabla_{(\mu}C_{\nu)}`$. Since every tangential derivative of $`C`$ vanishes initially in the ball, put $`q_\mu=\nabla_n C_\mu`$ and write $`\nabla_\alpha C_\mu=-n_\alpha q_\mu`$ there. Trace reversal now gives $`q_\mu=2G_{\mu\nu}n^\nu=0`$.

The contracted Bianchi identity implies the homogeneous wave system

```math
\nabla^\alpha\nabla_\alpha C_\mu+R_{\mu\nu}C^\nu=0.
```

See [Lindblom et al., equations 11–16](https://arxiv.org/pdf/gr-qc/0512093#page=4). Both initial data for this wave system vanish on the ball. Finite propagation gives $`C=0`$ and hence vacuum on $`|x-x_0|+2t\lt8`$. The same propagation bound for the reduced system gives uniqueness there. Indeed the energy flux through the shrinking sphere has the favorable sign since $`2A^0+\sum_i \nu_i A^i`$ is positive for every outward unit normal $`\nu`$. This argument applies to differences of solutions with smooth bounded lower-order terms.

For $`x_0=0`$ the largest radius in the receiver balls is 2.5, and $`2.5+2T=7\lt8`$. Thus no violation introduced by the auxiliary cutoff enters either receiver. More generally the estimates are uniform under translations of the cutoff. Two local solutions coincide at every point in the overlap of their shrinking domains, since the initial ball of dependence for that point lies in both unmodified regions. These solutions patch to a development on the full slab. The frozen boundaries of the numerical experiment are a separate approximation.

### Remainder with one fewer derivative

Write the reduced system as $`A^\mu(Y)\partial_\mu Y=F(Y)`$. Let $`Y_1`$ evolve from the linear initial data above under the constant-coefficient linearization. The equation for $`Y-\varepsilon Y_1`$ under that linearized operator has forcing

```math
\big(A^\mu(0)-A^\mu(Y)\big)\partial_\mu Y
+F(Y)-DF(0)Y .
```

It is $`O(\varepsilon^2)`$ in $`H^5`$ uniformly through $`T`$ by the established $`H^6`$ bound and the algebra property of $`H^5`$. The linear energy estimate and the initial remainder give $`\|Y-\varepsilon Y_1\|_{H^5}=O(\varepsilon^2)`$. This avoids assuming differentiability of the full nonlinear solution map in its highest norm. The Sobolev embedding $`H^5(\mathbb R^3)\hookrightarrow C^3`$ and the smooth algebraic formula for $`K`$ in terms of $`Y`$ give the claimed bound on the receiver balls. There the initial cutoff does not affect the linear wave, and its lapse and shift variations vanish.

The earlier integration by parts now bounds the error in every matched projection by $`O(\varepsilon^2\lambda^4)`$ for this family. The strictly positive linear gap therefore controls the sign uniformly over all compressions for sufficiently small positive amplitudes and each fixed nonparallel axis.

## What survives a change of coordinates?

The [quadratic calculation](Interaction.md) uses Gaussian normal coordinates. The initial transverse and trace-free variation has zero linear lapse and shift perturbations in both descriptions, so the first-order fields agree. For smooth expansions the first coordinate difference is of order $`\varepsilon^2`$. On flat spacetime a slice displacement at this order changes $`K_{ij}`$ by a spatial Hessian, up to a sign convention. The fixed compact transverse template removes that term by integration by parts,

```math
\int D_{ij}\partial_i\partial_j\xi^0\,d^3x
=-\int(\partial_iD_{ij})\,\partial_j\xi^0\,d^3x=0.
```

This permits a comparison through quadratic order in the continuum. Higher orders can depend on the slicing. Finite differences also spoil exact transversality. The two interior projections do not measure radiation at infinity or establish that the computational history has escaped. The question of whether a complete child state can drive another collision remains open.
