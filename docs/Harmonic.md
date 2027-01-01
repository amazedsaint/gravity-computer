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

The default right seed has axis (1, 2, 3)/√14. The `--aligned` control uses e<sub>y</sub> for the right seed and keeps e<sub>z</sub> on the left. The reflected control must give zero mixed response. The default box has half-lengths (4, 5, 4). The `--margin` option enlarges all six faces in physical units, rounded out to the grid. The `--nested` option uses a second grid at twice the spacing and requires even `--n`. Its boundary treatment is described in [Collision.md](Collision.md).

## What is being evolved?

Use signature (−, +, +, +) and harmonic coordinates. Greek indices run from 0 through 3. Spatial indices run from 1 through 3. The ten symmetric metric components are stored as deviations from the Minkowski metric, together with V<sub>μν</sub> = ∂<sub>t</sub>g<sub>μν</sub>. The equations retain the full inverse metric and the nonlinear source. They follow [Lindblom et al., equations 3–5](https://arxiv.org/pdf/gr-qc/0512093#page=2).

<p align="center"><img src="equations/02a017e47a858dffdc4c.png" alt="Γ_(μαβ)=(1)/(2)(∂_(α)g_(μβ)+∂_(β)g_(μα)−∂_(μ)g_(αβ)),  /  C_(μ)=g^(αβ)Γ_(μαβ),  /  Q_(μν)=2g^(αβ)g^(ρσ)(∂_(ρ)g_(αμ)∂_(σ)g_(βν)−Γ_(μαρ)Γ_(νβσ)),  /  ∂_(t)V_(μν)=(Q_(μν)−2g^(0i)∂_(i)V_(μν)−g^(ij)∂_(i)∂_(j)g_(μν))/(g^(00))." width="378"></p>

These are the harmonic **reduced** equations. A smooth solution satisfies the vacuum Einstein equations when the harmonic constraints C<sub>μ</sub> = 0 are preserved. The continuum propagation argument relies on initial vacuum constraints and compatible boundary data. A small value of C<sub>μ</sub> at the initial instant alone cannot establish either condition.

We use a cell-centered grid with spacing h = 1/n. Fourth-order centered differences approximate the spatial derivatives. For the off-diagonal terms, subtract the second differences along e<sub>i</sub> − e<sub>j</sub> from those along e<sub>i</sub> + e<sub>j</sub> and divide by four. The directional parameter has step h in each coordinate. Classical fourth-order Runge–Kutta takes equal steps to t = 2.25 with Δt/h ≤ 0.35. In a single box the outer two cell layers remain at their initial values. These artificial boundaries can reflect waves and violate constraints. Changing the box gives an empirical check on contamination.

## Starting the clock

For signs a = (−1)<sup>i</sup>, b = (−1)<sup>j</sup>, set P = ε(aT<sub>L</sub> + bT<sub>R</sub>) with the [compact transverse and trace-free seeds](Constraints.md). The seeds are disjoint, so every row uses the same solution of

<p align="center"><img src="equations/e2b3fc4a83f1d3ad9991.png" alt="Δψ=−&#124;P&#124;^(2)ψ^(−7)/8,ψ⟶1at spatial infinity." width="467"></p>

The driver iterates the free-space Newton potential over the source box. It then evaluates the converged source on the full grid with a padded convolution. This keeps the long-range mass term. The overlap error compares the two evaluations of ψ − 1 on the source box. A separate residual, `initial_relative_H`, is the maximum of <img src="equations/2258b683dbfe20b2d995.png" alt="&#124;8Δ_(h)ψ+&#124;P&#124;^(2)ψ^(−7)&#124;" width="129" align="middle"> divided by the maximum of &#124;P&#124;<sup>2</sup>ψ<sup>−7</sup> there.

Choose initial lapse one and shift zero. With m = ψ<sup>4</sup> the data are

<p align="center"><img src="equations/5aa386c0951ff0fa6dc3.png" alt="g_(00)=−1,g_(0i)=0,g_(ij)=mδ_(ij),  /  V_(00)=0,V_(0i)=−(∂_(i)m)/(2m),V_(ij)=−2ψ^(−2)P_(ij)." width="440"></p>

The initial trace of the extrinsic curvature vanishes. Contracting the spatial connection gives −∂<sub>i</sub>m/(2m), which the time derivative V<sub>0i</sub> cancels in C<sub>i</sub>. The driver uses the same difference stencil in the interior for this cancellation.

## A curved exact solution checks the update

Kasner spacetime in proper time s &#62; 0 has metric

<p align="center"><img src="equations/0425c0ccb828aacdb1ac.png" alt="−ds^(2)+∑_(i)s^(2p_(i))(dX^(i))^(2),(p_(1),p_(2),p_(3))=(−1/3,2/3,2/3)." width="516"></p>

Its vacuum conditions are <img src="equations/58e3e81a71b298b4e113.png" alt="∑p_(i)=∑p_(i)^(2)=1" width="125" align="middle">. To see why, the time component of the Ricci tensor is <img src="equations/1f5d03350ae42887e6c3.png" alt="(∑p_(i)−∑p_(i)^(2))/s^(2)" width="128" align="middle">. Each spatial diagonal component is <img src="equations/4cd630f56266c802ef09.png" alt="p_(i)(∑p_(j)−1)s^(2p_(i)−2)" width="132" align="middle">. Set τ =  log s and p<sub>0</sub> = 1. In coordinates X = (τ, X<sup>1</sup>, X<sup>2</sup>, X<sup>3</sup>) the diagonal entries are <img src="equations/4dfd168f4cfaf09444a8.png" alt="η_(AA)e^(2p_(A)τ)" width="66" align="middle">. These coordinates are harmonic since <img src="equations/6248cab5eb1e2207a841.png" alt="√(−g)g^(00)=−1" width="105" align="middle"> and the spatial entries depend only on time.

The test applies a constant invertible linear map X = Lx so the exact metric depends on all four coordinates. This also exercises the terms with mixed derivatives. The entries of L are fixed in [kasner.py](../experiments/localized/kasner.py). The exact transformed fields are

<p align="center"><img src="equations/0a18688f726fd3a83a18.png" alt="g_(μν)=∑_(A)L^(A)_(μ)L^(A)_(ν)η_(AA)e^(2p_(A)τ),  /  V_(μν)=∑_(A)2p_(A)L^(0)_(0)L^(A)_(μ)L^(A)_(ν)η_(AA)e^(2p_(A)τ)." width="326"></p>

The test starts at t = 0.024 and takes one step of size 0.32h on a 21<sup>3</sup> grid. Each of four stages reaches at most two cells in any direction. The center is independent of the frozen boundary for this one step. On halving h, the central error should decrease by about 2<sup>5</sup> = 32 since the spatial error accumulates over a step of length O(h) and the time integrator has fifth-order **local** error. A fixed-time evolution requires a separate convergence study.

## Reading the receiver

On the final slice the shift need no longer vanish. Reconstruct the lapse and extrinsic curvature from the spacetime connection,

<p align="center"><img src="equations/b69c63c3e6aaee50c6b8.png" alt="α=(−g^(00))^(−1/2),K_(ij)=−αg^(0μ)Γ_(μij)." width="349"></p>

The two centers are c = (0, ±1.5, 0). At each center `C_rms` is the square root of the spatial average of <img src="equations/22a410a211e5dea945e5.png" alt="∑_(μ)C_(μ)^(2)" width="54" align="middle"> in the unit ball. The relative measure divides the Euclidean norm of the constraint array by that of all first derivatives of the metric in the same ball. These are coordinate diagnostics.

At compression k = 1, 2 take λ = 1/k and D = λ<sup>−1</sup>T<sub>z</sub>((x − c)/λ). Inside the ball of radius λ, use ordinary component sums and equal cell volumes. For the required NAND sign y = (−1 − a − b + ab)/2 the two measurements are

<p align="center"><img src="equations/8ed870ac85597ff58a59.png" alt="p=(⟨D,K⟩)/(⟨D,D⟩),E=(‖K−εyD‖_(2))/(ε‖D‖_(2))." width="337"></p>

The first number measures the amplitude in one selected shape. The second includes all unmatched spatial tensor components inside the ball. The target is the original undressed template. Conformal dressing changes a weak launch by O(ε<sup>3</sup>). A successful scalar reading would still leave the rest of the child state untested.

For each port and width, the output table decomposes the rows as <img src="equations/d303b82707d7298389a9.png" alt="p=p^(¯)+aA+bB+abM" width="174" align="middle">. It reports the first three coefficients divided by ε and the last divided by ε<sup>2</sup>. A restored NAND would need M/ε<sup>2</sup> = 1/(2ε). A comparison with the [independent quadratic calculation](Interaction.md) tests the sign and magnitude of the weak-field interaction.

## Independent linear prediction

The first variation about flat spacetime is a free transverse and trace-free wave. Its extrinsic curvature equals cos(t&#124;∇&#124;)P. The driver evaluates its overlap with each receiver without evolving a grid. Apply the radial cosine propagator to the seed potential f(r) = (1 − r<sup>2</sup>)<sub>+</sub><sup>10</sup>/720. At t = 2.25 &#62; 1, spherical means give

<p align="center"><img src="equations/c1ad18303a99b63649e8.png" alt="G(r)=(r−t)/(1440r)(1−(r−t)^(2))_(+)^(10)." width="286"></p>

The cubic tensor operator commutes with propagation. With s = r<sup>2</sup>, derivatives of G taken with respect to s, and x relative to the source, the propagated tensor is v ⊗ d + d ⊗ v where

<p align="center"><img src="equations/5e244a897ec70d1bcdef.png" alt="v=e×x,d=16eG^(″)(s)+8(se−(e⋅x)x)G^(‴)(s)." width="482"></p>

The quadrature is centered on the receiver. It splits the polar interval at the shell edges, uses 24 Gauss–Legendre nodes in radius and polar cosine, and samples 16 azimuths. For the tilted case it predicts

| Center y | Compression | Linear A divided by amplitude | Linear B divided by amplitude |
|---:|---:|---:|---:|
| −1.5 | 1 | −0.04065122 | −0.02481652 |
| +1.5 | 1 | −0.04065122 | −0.01293104 |
| −1.5 | 2 | −0.01489423 | −0.00907975 |
| +1.5 | 2 | −0.01489423 | −0.00475061 |

At this order the left input controls the sign at both ports. Row 10 gives a positive reading where NAND requires a negative one. The conclusion is specific to the fixed geometry and weak signals.

## An exact wrong-sign result for the tilted collision

**Claim.** Fix the two centers, the tilted seeds and harmonic time t = 9/4. Suppose the all-space vacuum development is differentiable at zero amplitude in this gauge through the readout time, with enough regularity to differentiate the reduced equations and the port integrals. At both ports, for both k = 1 and k = 2,

<p align="center"><img src="equations/3696ced5391f3f5b5e00.png" alt="lim_(ε→0^(+))(p_(10))/(ε)&gt;(29)/(5000)." width="180"></p>

In particular some common interval of sufficiently small positive amplitudes gives the wrong sign on row 10. Its target is −ε. This statement provides no numerical endpoint for that interval. It does not require a bound on the quadratic response.

**Why harmonic time matters.** The initial potential has ψ − 1 = O(ε<sup>2</sup>) by the [fixed-point estimate](Constraints.md). Its gradient has the same order since the source is compact and the differentiated Newton kernel is locally integrable. Thus the initial spacetime metric differs from flat space by O(ε<sup>2</sup>) and V<sub>0μ</sub> = O(ε<sup>2</sup>). Initially V<sub>ij</sub> = −2ε(aT<sub>L</sub> + bT<sub>R</sub>)<sub>ij</sub> + O(ε<sup>3</sup>). Differentiating the reduced equations at the flat solution gives ten free waves. The time components have zero first variation, so the lapse and shift are unchanged at this order. At **fixed harmonic time** the first variation of K is therefore cos(t&#124;∇&#124;)(aT<sub>L</sub> + bT<sub>R</sub>). For row 10, a = −1 and b = 1. The limit is the right linear coefficient minus the left one.

**Computing the limit exactly.** The following derivation replaces the numerical angular quadrature with polynomial integration. Run the [arithmetic check](../experiments/localized/linear_sign.py) using only the Python standard library.

~~~bash
python3 experiments/localized/linear_sign.py
~~~

Write f<sub>λ</sub>(r) = λ<sup>2</sup>f(r/λ). The cubic tensor operator on f<sub>λ</sub> produces exactly the scaled receiver. Let R = 3√2/2 be the source-to-receiver distance. Define the radial scalar convolution J = f<sub>λ</sub>&#42;f on three-dimensional space and the odd function H(s) = sJ(&#124;s&#124;). The radial cosine evolution of J near R is

<p align="center"><img src="equations/8c74d7a19888d92e5136.png" alt="F(R)=(H(R−t)+H(R+t))/(2R)=(H(R−t))/(2R)," width="406"></p>

because R + t exceeds the sum of the support radii. The odd continuation handles R − t &#60; 0. Put d = R − t and h<sub>λ</sub>(r) = rf<sub>λ</sub>(&#124;r&#124;) on the real line. In the radial convolution, integrating out the angle gives, for s &#62; 0,

<p align="center"><img src="equations/98dcf7e22ba394b6e19d.png" alt="H(s)=2π∫_(0)^(λ)h_(λ)(r)∫_(&#124;r−s&#124;)^(r+s)h_(1)(q)dqdr." width="343"></p>

Differentiate once and use oddness to combine the two endpoint terms. Further derivatives through order six introduce no boundary distribution since the seed vanishes to order ten. Thus

<p align="center"><img src="equations/78cb180539af160d1bc8.png" alt="H^((j))(d)=2π∫_(−λ)^(λ)h_(λ)(r)h_(1)^((j−1))(r+d)dr,1≤j≤6." width="479"></p>

Only r ∈ &#91;−λ, λ&#93; ∩ &#91;−1 − d, 1 − d&#93; contributes. After division by π these are polynomial integrals over endpoints in ℚ(√2).

**Putting the polarization back.** Use the orthonormal basis (u, v, z) with u pointing from source to receiver, z = e<sub>z</sub> and v = z × u. In Fourier space set q = &#124;ξ&#124;<sup>2</sup>. Contracting the two cubic symbols, including conjugation of the receiver, multiplies the scalar overlap by

<p align="center"><img src="equations/c160a586c9bc75845e7c.png" alt="P_(e)(ξ)=2q(q(e⋅z)−(ξ⋅e)(ξ⋅z))^(2)−2q^(2)(ξ⋅(e×z))^(2)." width="481"></p>

At either port the Fourier phase depends only on ξ<sub>u</sub>. The radial factors are unchanged under independent reflections of ξ<sub>v</sub> and ξ<sub>z</sub>. In the first square of P<sub>e</sub> the terms before squaring are e<sub>z</sub>(q − ξ<sub>z</sub><sup>2</sup>), −e<sub>u</sub>ξ<sub>u</sub>ξ<sub>z</sub> and −e<sub>v</sub>ξ<sub>v</sub>ξ<sub>z</sub>. Each mixed product is odd under at least one transverse reflection. In the other square the cross term is proportional to e<sub>u</sub>e<sub>v</sub>ξ<sub>u</sub>ξ<sub>v</sub>, also odd. Thus the polarization form is diagonal in the local (u, v, z) basis at **each port separately**. This argument applies to the linear overlap, even when reflection is no symmetry of the full tilted collision.

With w = ξ<sub>v</sub><sup>2</sup> + ξ<sub>z</sub><sup>2</sup>, the angular means around u of ξ<sub>z</sub><sup>2</sup> and ξ<sub>z</sub><sup>4</sup> are w/2 and 3w<sup>2</sup>/8. The three diagonal multipliers are

<p align="center"><img src="equations/8abce087217d8dae0153.png" alt="P^(―)_(z)=2q^(2)ξ_(u)^(2)+(3)/(4)qw^(2),P^(―)_(u)=−qw^(2),P^(―)_(v)=−P^(―)_(z)−P^(―)_(u)." width="488"></p>

Let U, Z, V denote the **unnormalized** overlaps for those respective source axes u, z, v. With Δ<sub>⊥</sub> = ∂<sub>v</sub><sup>2</sup> + ∂<sub>z</sub><sup>2</sup> the first two are U = Δ<sub>⊥</sub><sup>2</sup>ΔF and Z = −2∂<sub>u</sub><sup>2</sup>Δ<sup>2</sup>F − 3U/4, evaluated at Ru. For a radial function G there, Δ<sub>⊥</sub><sup>2</sup>G = 8(G′′/R<sup>2</sup> − G′/R<sup>3</sup>). Applying this identity with G = ΔF gives, writing H<sub>j</sub> = H<sup>(j)</sup>(d),

<p align="center"><img src="equations/a336015401a04f757b19.png" alt="U=4((H_(4))/(R^(3))−(3H_(3))/(R^(4))+(3H_(2))/(R^(5))),  /  Z=−(H_(6))/(R)+(2H_(5))/(R^(2))−(2H_(4))/(R^(3))−(3)/(4)U,  /  V=−Z−U." width="314"></p>

The denominator is λN with <img src="equations/fb1e251356d6407e740e.png" alt="N=∫&#124;T_(z)&#124;^(2)=(16/15)∫&#124;∇Δf&#124;^(2)" width="226" align="middle">, obtained by averaging P<sub>z</sub> over the full sphere. The left input contributes Z/(λN). The tilted right input has squared axis components (18, 9, 1)/28 in order (z, u, v) at the lower port and (18, 1, 9)/28 at the upper port. Hence its coefficients are (18Z + 9U + V)/(28λN) and (18Z + U + 9V)/(28λN).

The script represents every coefficient as a + b√2 with rational a, b. It bounds √2 between consecutive multiples of 10<sup>−44</sup> by integer squaring and compares each difference to 29/5000 before converting any value for display. The smallest difference is about 0.005814479 at the lower port for k = 2. This certifies the arithmetic of the first variation. The nonlinear implication uses the differentiability assumption above.

### Rotating the right axis cannot repair the weak-signal sign

Keep the left seed and both receivers fixed to z. Choose **any fixed unit axis** e for the right seed. Both source-to-port distances are R, so the left coefficient equals the right coefficient for e = z. The exact arithmetic also checks that each of (U − Z)/(λN) and (V − Z)/(λN) exceeds 147/10000 at both widths. Diagonality therefore gives

<p align="center"><img src="equations/424fcb89cdcf1209c140.png" alt="lim_(ε→0^(+))(p_(10))/(ε)=((U−Z)(e⋅u)^(2)+(V−Z)(e⋅v)^(2))/(λN)  /  ≥(147)/(10000)(1−(e⋅z)^(2))." width="410"></p>

For every nonparallel fixed axis this bound is strictly positive. The admissible small-amplitude interval may depend on the axis. If e = ±z, reflection through the plane <img src="equations/179b94f1849f75cad041.png" alt="z_(coord)=0" width="72" align="middle"> fixes the centers, negates both seeds and negates each receiver template. In a reflection-compatible chart, uniqueness then gives p<sub>01</sub> = −p<sub>10</sub>. Both rows demand a strictly negative reading. This covers the parallel case without dividing by a vanishing gap.

## One bound for all compression factors

The two-width calculation extends to **every** 0 &#60; λ ≤ 1. The readout time and the receiver centers stay fixed. Write g<sub>u</sub> = (U − Z)/(λN) and g<sub>v</sub> = (V − Z)/(λN). Then

<p align="center"><img src="equations/6dbd28e23f01aa89b637.png" alt="g_(u)(λ)&gt;(λ^(4))/(25),g_(v)(λ)&gt;(λ^(4))/(25)." width="280"></p>

Consequently the limit of p<sub>10</sub>/ε is bounded below by λ<sup>4</sup>(1 − (e · z)<sup>2</sup>)/25 for any fixed right axis. A smaller receiver weakens the leading signal while retaining the sign error. The result concerns shrinking a test inside the same collision. Rescaling the entire spacetime is a different operation.

**Why two polynomials suffice for each gap.** Put s<sub>&#42;</sub> = 1 + d, about 0.87132. In the formula for H<sub>j</sub> the upper endpoint is always λ. The lower endpoint is −λ until λ = s<sub>&#42;</sub>, then −s<sub>&#42;</sub>. Expand <img src="equations/e6adb99f4177b900215a.png" alt="f(r)=∑_(m)c_(m)r^(m)" width="124" align="middle"> inside its support. All powers m are even, from 0 through 20. The polynomial <img src="equations/7f66f50ac69f9caed77e.png" alt="h_(1)^((j−1))(r+d)=∑_(q)a_(jq)r^(q)" width="173" align="middle"> has degree at most 20 for 2 ≤ j ≤ 6. A single pair of terms contributes the following to H<sub>j</sub>/(πλ), where ℓ = − min(λ, s<sub>&#42;</sub>),

<p align="center"><img src="equations/2f904e97e75fae29a3f5.png" alt="(2c_(m)a_(jq))/(m+q+2)(λ^(q+3)−λ^(1−m)ℓ^(m+q+2))." width="304"></p>

On the smaller branch only odd q survive. The powers run from 4 through 22 in steps of two. Dividing either gap by λ<sup>4</sup> gives a polynomial of degree at most 9 in λ<sup>2</sup>. On the larger branch the powers lie between −19 and 23. Multiplication by λ<sup>19</sup> gives a polynomial of degree at most 42 in λ.

**Checking the full intervals.** Run [all_widths.py](../experiments/localized/all_widths.py) from the repository root.

~~~bash
python3 experiments/localized/all_widths.py
~~~

For each gap g the script converts the following polynomials to Bernstein form on their closed intervals. The first has a polynomial continuation at zero.

| Variable | Interval | Polynomial | Degree bound |
|---|---|---|---:|
| x = λ<sup>2</sup> | &#91;0, s<sub>&#42;</sub><sup>2</sup>&#93; | g/λ<sup>4</sup> − 1/25 | 9 |
| x = λ | &#91;s<sub>&#42;</sub>, 1&#93; | λ<sup>19</sup>(g − λ<sup>4</sup>/25) | 42 |

On an interval &#91;a, b&#93; write x = a(1 − t) + bt with 0 ≤ t ≤ 1. In Bernstein form the polynomial of degree at most n equals <img src="equations/e992b816b197fa35f4c0.png" alt="∑_(i)b_(i)((n)/(i))t^(i)(1−t)^(n−i)" width="142" align="middle">. The weights are nonnegative and sum to one. Positive coefficients prove strict positivity everywhere, including the endpoints. For reproducibility, a Horner step P ↦ xP + c from degree n − 1 to n updates the coefficients by

<p align="center"><img src="equations/8ee90c23f419164b7380.png" alt="b_(i)^(new)=c+a(n−i)/(n)b_(i)+b(i)/(n)b_(i−1)," width="287"></p>

taking missing coefficients to be zero. The smallest coefficients for the two gaps are approximately 0.02907218 and 0.10035665 on the smaller branch. On the larger branch they are 0.00017723 and 0.00422315. The script checks all 2(10 + 43) = 106 signs with rational enclosures in ℚ(√2). No sampling of widths enters this bound.

**When does one amplitude interval work at all widths?** Strengthen the differentiability assumption so the remainder E<sub>ε</sub> = K<sub>10</sub> − εK′<sub>10</sub>(0) is o(ε) in the spatial C<sup>3</sup> norm on both unit receiver balls at the readout time. The [three integrations by parts](Interaction.md#an-exact-test-of-compression) then give

<p align="center"><img src="equations/ceca44cfb7635a114ea6.png" alt="&#124;(⟨D_(λ),E_(ε)⟩)/(‖D_(λ)‖_(2)^(2))&#124;≤(λ^(4))/(N)(∫f)sup_(unit ball)&#124;∑_(ij)L_(ij)E_(ε,ij)&#124;=o(ελ^(4))" width="481"></p>

uniformly over 0 &#60; λ ≤ 1. For each fixed nonparallel right axis, one sufficiently small positive amplitude interval therefore fails the row-10 sign test at both ports for **all** k = 1/λ ≥ 1, even if compression is chosen as a function of amplitude. The parallel case still follows by reflection. The uniform conclusion requires the stated spatial regularity. It does not cover a varying axis or a moving receiver.

## Why these seeds meet the regularity condition

The all-width estimate above needs control of three spatial derivatives of the remainder. Here is a local proof for the specified family. Let P<sub>0</sub> = aT<sub>L</sub> + bT<sub>R</sub> denote the unscaled signed seed, let T = 9/4 and write B for the union of both unit receiver balls. For sufficiently small &#124;ε&#124; the continuum harmonic development satisfies

<p align="center"><img src="equations/2db3c0491b8abbdcd6c4.png" alt="sup_(0≤t≤T)‖K(t)−εcos⁡(t&#124;∇&#124;)P_(0)‖_(C^(3)(B))≤C_(T)ε^(2)." width="383"></p>

This is a written continuum argument. It supplies no explicit cutoff for the amplitude and no estimate of the error of the mesh evolution. Other launch families require a corresponding estimate before the uniform conclusion can be used.

### Initial norms on finite balls

Spatial H<sup>m</sup> denotes the square-integrable derivatives through order m. The compact seeds are in H<sup>6</sup>(ℝ<sup>3</sup>) since their lowest vanishing power at the edge is seven. The [Newton potential bound](Constraints.md) gives ‖ψ − 1‖<sub>∞</sub> = O(ε<sup>2</sup>). On a finite ball, for r &#60; r′, interior elliptic regularity gives

<p align="center"><img src="equations/6d4086fd407c08c413d8.png" alt="‖ψ−1‖_(H^(m+2)(B_(r)))≤C(‖ψ−1‖_(L^(2)(B_(r^(′))))+ε^(2)‖&#124;P_(0)&#124;^(2)ψ^(−7)‖_(H^(m)(B_(r^(′)))))." width="528"></p>

Use successively m = 0, 2, 4, 6 on nested balls ending at radius nine. The first step uses ψ ≥ 1. At subsequent steps H<sup>m</sup> is an algebra and smooth composition with s ↦ s<sup>−7</sup> is bounded near one. Thus <img src="equations/55590bef00d674cb2402.png" alt="‖ψ−1‖_(H^(8)(B_(9)))=O(ε^(2))" width="160" align="middle"> with constants independent of the center.

The spatial metric has a 1/r tail. To avoid assuming that it is square integrable after subtracting the flat metric, first solve a local problem. For any center x<sub>0</sub> use a smooth cutoff χ equal to one on the radius-eight ball and zero outside radius nine. On the initial slice multiply h = g − η and V = ∂<sub>t</sub>g by χ. Define W<sub>i</sub> = ∂<sub>i</sub>h **after** the cutoff. For Y = (h, V, W) the initial expansion is

<p align="center"><img src="equations/7ca13682fb207fe7488e.png" alt="Y(0)=εY_(1)(0)+O_(H^(6))(ε^(2)),(V_(1))_(ij)(0)=−2χP_(0,ij)." width="464"></p>

All other components of Y<sub>1</sub>(0) vanish. This follows from ∂<sub>t</sub>g<sub>0i</sub> = −2∂<sub>i</sub> log ψ and ∂<sub>t</sub>g<sub>00</sub> = 0 initially before the cutoff. We use this auxiliary problem only inside its region of dependence.

### Existence through the fixed readout time

Suppress the symmetric metric indices in the harmonic reduced equations and use

<p align="center"><img src="equations/4b58c7f53e7d0343199a.png" alt="∂_(t)h=V,  /  −g^(00)∂_(t)V−2g^(0i)∂_(i)V−g^(ij)∂_(i)W_(j)=−Q,  /  g^(ij)(∂_(t)W_(j)−∂_(j)V)=0." width="338"></p>

The last equation preserves W<sub>i</sub> = ∂<sub>i</sub>h because the spatial block of the inverse metric is positive near flat space. This first-order system has symmetric spatial matrices. Its time matrix A<sup>0</sup> = diag(I, −g<sup>00</sup>I, (g<sup>ij</sup>) ⊗ I) is uniformly positive in a small state ball. The coefficients are smooth with bounded derivatives there and the source has a linear part plus a smooth quadratic remainder. Thus the local symmetric hyperbolic theorem applies with spatial dimension 3 and Sobolev order 6. See [Tice, Assumption 2.3.1 and Theorem 2.4.2](https://www.math.cmu.edu/~iantice/notes/quasilinear_hyperbolic_systems.pdf#page=21).

Use the energy

<p align="center"><img src="equations/2a388af12df9ac318d71.png" alt="E_(6)(t)=∑_(&#124;α&#124;≤6)∫(∂_(x)^(α)Y)^(T)A^(0)(Y)∂_(x)^(α)Yd^(3)x." width="351"></p>

As long as <img src="equations/0e63f10fd98f49fa2528.png" alt="‖Y‖_(H^(6))" width="52" align="middle"> stays small, this is equivalent to its square and the equations give <img src="equations/ba5a22581233ac8e9adf.png" alt="‖∂_(t)Y‖_(H^(5))≤C‖Y‖_(H^(6))" width="144" align="middle">. Commute spatial derivatives through the equations, pair with the corresponding differentiated field and integrate by parts. The symmetric principal terms leave first derivatives of the matrices. These are bounded in supremum norm by <img src="equations/73b215b99fa5bcda2a7b.png" alt="C‖Y‖_(H^(6))" width="64" align="middle">. Each principal commutator pairs a differentiated coefficient with a first spacetime derivative of Y, sharing at most five additional spatial derivatives between them. The H<sup>5</sup> product estimate bounds their L<sup>2</sup> norms by <img src="equations/ed87e853e140d29729e2.png" alt="C‖Y‖_(H^(6))^(2)" width="64" align="middle">. Standard smoothing justifies the resulting energy inequality at the stated regularity,

<p align="center"><img src="equations/f1ea85eab699769a534f.png" alt="E_(6)^(′)≤C(E_(6)+E_(6)^(3/2))." width="200"></p>

Starting from E<sub>6</sub>(0) = O(ε<sup>2</sup>), Gronwall on the small-norm interval keeps the norm strictly below its bootstrap bound through T for sufficiently small &#124;ε&#124;. The local existence time has a uniform positive lower bound while the norm is bounded and the values stay inside a smaller state ball. Continuing the solution gives <img src="equations/fccf0a6161b5195cdede.png" alt="sup_([0,T])‖Y‖_(H^(6))=O(&#124;ε&#124;)" width="165" align="middle">.

### Why the cutoff does not change the vacuum answer

Near flat space characteristic speeds are less than two in magnitude, by continuity from speeds zero and one in magnitude. The harmonic constraints vanish initially on the radius-eight ball. There the Hamiltonian and momentum constraints give G<sub>μν</sub>n<sup>ν</sup> = 0 for the Einstein tensor G and future unit normal n. The reduced equations give R<sub>μν</sub> = ∇<sub>(μ</sub>C<sub>ν)</sub>. Since every tangential derivative of C vanishes initially in the ball, put q<sub>μ</sub> = ∇<sub>n</sub>C<sub>μ</sub> and write ∇<sub>α</sub>C<sub>μ</sub> = −n<sub>α</sub>q<sub>μ</sub> there. Trace reversal now gives q<sub>μ</sub> = 2G<sub>μν</sub>n<sup>ν</sup> = 0.

The contracted Bianchi identity implies the homogeneous wave system

<p align="center"><img src="equations/251f1fa1afca2ee3a3a0.png" alt="∇^(α)∇_(α)C_(μ)+R_(μν)C^(ν)=0." width="228"></p>

See [Lindblom et al., equations 11–16](https://arxiv.org/pdf/gr-qc/0512093#page=4). Both initial data for this wave system vanish on the ball. Finite propagation gives C = 0 and hence vacuum on &#124;x − x<sub>0</sub>&#124; + 2t &#60; 8. The same propagation bound for the reduced system gives uniqueness there. Indeed the energy flux through the shrinking sphere has the favorable sign since <img src="equations/3d14039ccd0239ba8cf0.png" alt="2A^(0)+∑_(i)ν_(i)A^(i)" width="108" align="middle"> is positive for every outward unit normal ν. This argument applies to differences of solutions with smooth bounded lower-order terms.

For x<sub>0</sub> = 0 the largest radius in the receiver balls is 2.5, and 2.5 + 2T = 7 &#60; 8. Thus no violation introduced by the auxiliary cutoff enters either receiver. More generally the estimates are uniform under translations of the cutoff. Two local solutions coincide at every point in the overlap of their shrinking domains, since the initial ball of dependence for that point lies in both unmodified regions. These solutions patch to a development on the full slab. The frozen boundaries of the numerical experiment are a separate approximation.

### Remainder with one fewer derivative

Write the reduced system as A<sup>μ</sup>(Y)∂<sub>μ</sub>Y = F(Y). Let Y<sub>1</sub> evolve from the linear initial data above under the constant-coefficient linearization. The equation for Y − εY<sub>1</sub> under that linearized operator has forcing

<p align="center"><img src="equations/b894e0173090972a5cf6.png" alt="(A^(μ)(0)−A^(μ)(Y))∂_(μ)Y+F(Y)−DF(0)Y." width="378"></p>

It is O(ε<sup>2</sup>) in H<sup>5</sup> uniformly through T by the established H<sup>6</sup> bound and the algebra property of H<sup>5</sup>. The linear energy estimate and the initial remainder give <img src="equations/27c3a6e11fa8f2cd8053.png" alt="‖Y−εY_(1)‖_(H^(5))=O(ε^(2))" width="155" align="middle">. This avoids assuming differentiability of the full nonlinear solution map in its highest norm. The Sobolev embedding H<sup>5</sup>(ℝ<sup>3</sup>) ↪ C<sup>3</sup> and the smooth algebraic formula for K in terms of Y give the claimed bound on the receiver balls. There the initial cutoff does not affect the linear wave, and its lapse and shift variations vanish.

The earlier integration by parts now bounds the error in every matched projection by O(ε<sup>2</sup>λ<sup>4</sup>) for this family. The strictly positive linear gap therefore controls the sign uniformly over all compressions for sufficiently small positive amplitudes and each fixed nonparallel axis.

## What survives a change of coordinates?

The [quadratic calculation](Interaction.md) uses Gaussian normal coordinates. The initial transverse and trace-free variation has zero linear lapse and shift perturbations in both descriptions, so the first-order fields agree. For smooth expansions the first coordinate difference is of order ε<sup>2</sup>. On flat spacetime a slice displacement at this order changes K<sub>ij</sub> by a spatial Hessian, up to a sign convention. The fixed compact transverse template removes that term by integration by parts,

<p align="center"><img src="equations/c54787c66508ca9fa0ff.png" alt="∫D_(ij)∂_(i)∂_(j)ξ^(0)d^(3)x=−∫(∂_(i)D_(ij))∂_(j)ξ^(0)d^(3)x=0." width="398"></p>

This permits a comparison through quadratic order in the continuum. Higher orders can depend on the slicing. Finite differences also spoil exact transversality. The two interior projections do not measure radiation at infinity or establish that the computational history has escaped. The question of whether a complete child state can drive another collision remains open.
