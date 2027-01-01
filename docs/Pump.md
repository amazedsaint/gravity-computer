# Can a third wave power two reusable outputs?

Try giving the collision an extra wave that is identical for all four input pairs. If that wave supplies energy but carries no answer, the two input bits still have to decide where the energy goes.

**The tested pump failed.** It supplied a strong field at both ports. The part that could serve as an equal-magnitude NAND signal remained tiny. Some history was visible farther out, but the same histories still produced different fields at the receivers.

The [paper](../paper/GravityComputer.pdf) gives the proofs in Sections 27 through 32. The [recorded data](../results/pump.json) and [audit table](../results/pump_summary.txt) support the numbers below. A separate [runnable comparison](../examples/pumped.py) demonstrates a coupling that does work when specified explicitly.

## What counts as amplification?

Represent zero by a positive wave and one by a negative wave. Inputs 00, 01 and 10 should produce the same negative output. Only 11 should be positive. If all inputs receive a large positive offset, a power meter can report a gain even though every answer looks the same.

Give an ideal observer all six independent components of the extrinsic curvature tensor across a receiving ball. Stack all nine entries, counting each off-diagonal component twice in the squared norm. Divide by the Euclidean norm of the sampled T<sub>z</sub> template at the same width. Call the resulting four vectors X₀₀, X₀₁, X₁₀ and X₁₁. Each row has its own solution. Define two differences and the mixed part.

<p align="center"><img src="equations/eefd7b1c3c0cb77fe830.png" alt="u=X_(01)−X_(00),v=X_(10)−X_(00),  /  M=(X_(00)−X_(01)−X_(10)+X_(11))/4." width="337"></p>

Allow any affine readout with linear norm at most one. To forget which history gave the negative answer it must be perpendicular to both u and v. But X₁₁ − X₀₀ = u + v + 4M. The optimal output amplitude after centering is therefore

<p align="center"><img src="equations/505ba615b2dd880acf46.png" alt="B_(∗)=2‖P_(span(u,v)^(⊥))M‖≤2‖M‖." width="288"></p>

Cauchy–Schwarz gives the upper bound and a unit vector along the residual attains it. If the residual vanishes, all admissible readings coincide. A large common background cancels exactly. A separate filter is allowed at each port, even one selected after seeing the data. This is more freedom than a physical gate would have.

The solver fits the two contrasts to M by least squares. The audit independently recovers the squared residual from the saved Gram matrix of u, v and M. Its first two diagonal entries and its off-diagonal entry also reconstruct all three history distances. This measure concerns affine readings of K with exactly equal negative levels. A different nonlinear decoder or a different observable is outside its scope.

## A bound for a regular background

Fix the pump and let F(s,t) be the measured field for two variable signed launches, including the constraint solve. If its mixed derivative is bounded by C throughout the square, the fundamental theorem of calculus gives

<p align="center"><img src="equations/8bf5fd20c6a17bdac27d.png" alt="M=(1)/(4)∫_(−ε)^(ε)∫_(−ε)^(ε)∂_(s)∂_(t)F(s,t)dsdt,  /  B_(∗)≤2Cε^(2)." width="304"></p>

In particular, any sequence of such affine measurements giving fresh amplitudes ε needs gain at least 1/(2Cε). A pump with bounded smooth response cannot do this by sending the same extra pulse on every row. No smallness of the pump compared with the data is assumed. Finite mass alone does not establish the uniform derivative bound.

Even a nonlinear stage faces a related test. Write its incident rows as S + aU + bV + abM for signs a,b. Suppose the stage has first and second derivatives bounded by G,H on the convex hull of these rows and the additive rectangle without M. Moving each corner back to that rectangle changes the mixed coefficient by at most G‖M‖. The same double integral on the additive rectangle then bounds the rest by H‖U‖‖V‖. An output with amplitude ε and maximum error e thus requires

<p align="center"><img src="equations/5050613f04d29d0378ea.png" alt="ε/2≤e+G‖M‖+H‖U‖‖V‖." width="287"></p>

This gives a test for any proposed pump. Show which sensitivity grows as amplitudes shrink, or give a working finite-amplitude construction outside that limit.

## Initial data and energy

Start with the [balanced launch](Receiver.md) at time zero. Put a third compact transverse-traceless seed at the origin. Its radius is half that of either bit. Use U equal to R or D from the [polarization construction](NullGeometry.md).

<p align="center"><img src="equations/90d141b4138356884aa7.png" alt="P(x)=P_(L)(x)+P_(R)(x)+2pU(2x)." width="323"></p>

The signed pump strength p is common to all rows. The open balls are disjoint. At points of contact all three profiles vanish. Thus the conformal source is independent of both input signs. Solve the [vacuum constraints](Constraints.md) once per setting. With the data removed, recompute the metric for the isolated pump.

The Newton map on the compact support sends continuous functions between 1 and 1 plus the largest unweighted Newton potential into the same interval. Cutting the singular kernel off at distance r introduces a uniform error bounded by a constant times r². The remaining kernels are continuous, so the map is compact. Schauder gives existence and the maximum principle gives uniqueness. Extending by the integral gives a finite ADM mass for each finite pump. This initial-data result does not guarantee regular evolution for arbitrary pump strength.

## Results at time 1.97

The table uses launch amplitude 0.01 and unit receiver width. The basic pump has U = R and p = 1. The best amplitude is divided by the launch and expressed in millionths. Error is the largest relative tensor error over the four rows against a fresh first input of the balanced gate. Both ports agree by symmetry.

| Cells per unit | Pump off | Pump on | Off error | On error | On harmonic constraint ratio |
|---:|---:|---:|---:|---:|---:|
| 8 | 6.371 | 6.371 | 1.022 | 7.921 | 0.1449 |
| 12 | 6.363 | 6.361 | 1.021 | 7.179 | 0.0275 |
| 16 | 6.393 | 6.392 | 1.022 | 7.268 | 0.00975 |

- At 16 cells per unit the estimated ADM mass rises from 6.24224 × 10⁻⁸ to 1.55637 × 10⁻⁴. The ratio of the best amplitudes is 0.999734 at width one and 0.998747 at half width. The small differences are below what this mesh comparison can resolve reliably.
- The original detector gets the sign pattern −−−+ without the pump and −−++ with it at unit width. The stronger receiver would require an amplitude gain around 156,450 even after its optimal projection. That number is a norm ratio, not an energy multiplier.
- Halving the data at a fixed pump on the middle mesh halves the optimized amplitude **relative to the launch**. Its absolute size falls by about four. This is consistent with a quadratic interaction.
- With D in place of R at eight cells per unit, the original readings are all near −0.00434. Erasing both data waves gives −0.00433651. The apparently stronger answer is mostly the pump. The R pump alone has zero z-template reading by reflection.
- Reversing R or tripling its strength also fails on the coarse grid. Halving the maximum time step there moves the pumped error from 7.92 to 8.34. The field and constraint diagnostics are resolution sensitive. They provide no rigorous numerical error interval.

The child template is the same signed-positive first seed translated to the receiver, with the same axes and a width scaling of 1/λ. We compare K to this flat seed times the desired signed amplitude. This is a necessary test for that encoding at weak amplitude. It does not reconstruct the full metric of an isolated child. No decoded output was substituted to run a gravitational cascade.

## Is the record moving out?

The three histories producing one should be indistinguishable in a clean receiving mode and distinguishable somewhere else. Compare each pair of those histories at two spheres. For the spatial metric perturbation h, take the tangential trace-free components in a flat spherical frame, denoted by T below.

<p align="center"><img src="equations/80ca285b78aea6fc6678.png" alt="O=T[r∂_(t)h−∂_(r)(rh)],I=T[r∂_(t)h+∂_(r)(rh)]." width="441"></p>

For an ideal outward wave F(t − r)/r, I vanishes. The sphere grid has 24 Gauss–Legendre nodes in the cosine of polar angle and 48 equal azimuths. The code uses trilinear interpolation and a centered radial derivative with one grid spacing on each side. It saves the Gram matrix of the inner O,I and outer O,I contrast vectors, using sphere-average weights.

| Sampling pair (radius, time) | Case | Minimum port gap | Minimum outer gap | Lowest outgoing cosine | Minimum outer O/I norm ratio |
|---|---|---:|---:|---:|---:|
| (3, 1.72) to (3.25, 1.97) | Pump, 16 | 0.1732 | 0.0683 | 0.980 | 14.51 |
| (2, 2.40) to (2.25, 2.65) | Off, 8 | 0.1177 | 0.0445 | 0.897 | 5.74 |
| Same late pair | Pump, 8 | 0.1178 | 0.0445 | 0.897 | 5.74 |
| Same late pair | Pump, 12 | 0.1086 | 0.0496 | 0.902 | 7.62 |

The gaps are minimum pairwise distances divided by ε. The port gap uses the normalized K field at the later time. The outer gap uses O at the outer radius. The columns have different norms and are not fractions of energy.

The early observations can see the individual pulses directly. At flat propagation speed, simultaneous contact with both launch supports requires at least √(r² + 1.5²) − 1 time units. The early pair precedes this threshold. Even at the later times, outgoing history contrasts survive with no pump and the receiving regions retain substantial history. In the late pumped trials the outer mixed norm divided by ε changes from 7.42 × 10⁻⁷ to 1.04 × 10⁻⁶ on refinement. This small term is poorly resolved.

**No isolated record channel was demonstrated.** Finite-radius coordinate samples cannot establish radiation at null infinity. See [Bishop and Rezzolla](https://arxiv.org/abs/1606.02532) on extraction. Related physical mechanisms include [weak-wave interactions](https://arxiv.org/abs/1703.09069) and [amplification by a rotating black hole](https://arxiv.org/abs/1612.01826). Our initial data contain no prescribed rotating hole.

## A comparison that restores both outputs

Give a separate mode model an auxiliary amplitude √3 g and split it into a reference g and a pump √2 g. Let x and y be the incoming real amplitudes near ±1. Rotate the pump and the initially empty sum of two signal modes by the following rule.

<p align="center"><img src="equations/0f8bbff520aa79650b2b.png" alt="u=gx,v=gy,f=(uv−u−v−1)/2,  /  c=(1−f^(2))/(1+f^(2)),s=2f/(1+f^(2))." width="435"></p>

The two outputs are gs and gs. The record keeps x,y, the reference and residual pump √2 gc. Since c² + s² = 1 the total squared amplitude is conserved. The inverse rotation recovers the initial modes. Section 31 gives a Hamiltonian for this specific coupling. No physical derivation from gravity is known here.

For true signed answer Y the exact error identity is

<p align="center"><img src="equations/77afb84d101e751723e7.png" alt="1−Ys=((f−Y)^(2))/(1+f^(2))." width="199"></p>

For input errors at most 10% and pump error at most 1%, each product error is at most 0.111. Thus the error in f is at most 2(0.111) + (0.111)²/2, below 0.229. Both outputs differ from their clean target by at most 0.01 + 1.01(0.229)², below 0.064. A [sharp bound of 3.74668%](PumpedSDK.md#sharp-error-for-the-real-gate) follows by minimizing the signed response over the same real input box. Each gate consumes a fresh auxiliary. Scaling down physical amplitudes requires dividing the two control products by the square of the clean amplitude. This supplies the increasing sensitivity missing from a uniformly regular weak response.

[Exact checks and tree runs](../results/pumped.txt) cover 5,292 rational examples, every clean three-gate fork and 64 depth-ten noisy trees. The latter pass 65,472 gates without internal decoding. The worst sampled tree error was 0.01845 rounded up. The wiring keeps the outgoing records away from the signals by construction. It does not simulate their travel through spacetime.

## Reproduce

From the repository root with the [dependencies installed](Reproduction.md), inspect the archived data and run the separate comparison.

~~~bash
python3 tools/pump_audit.py
python3 -m examples.pumped
lean formal/Pump.lean
~~~

The [Lean file](../formal/Pump.lean) checks the finite arithmetic of the mixed response and the rotation, including the cleared rational error inequality. The Hilbert-space result, smooth-background estimate and continuum arguments are written proofs.

For a new sweep use a clean checkout or preserve the original results first. The collection step rewrites results/pump.json. Run from the repository root.

~~~bash
export SOLVER_DIR="$(mktemp -d)"
src=experiments/localized
g++ -x c++ -std=c++17 -O3 -ffp-contract=off -fopenmp -fPIC -shared \
  "$src/harmonic.cu" -o "$SOLVER_DIR/harmonic.so"
# To use CUDA replace the preceding compile command with
# nvcc -std=c++17 -O3 -arch=native -Xcompiler=-fPIC -shared "$src/harmonic.cu" -o "$SOLVER_DIR/harmonic.so"
export OMP_NUM_THREADS=2
bash tools/pump_cases.sh "$SOLVER_DIR/runs"
python3 tools/pump_audit.py --collect "$SOLVER_DIR/runs"
~~~

The [driver](../experiments/localized/pump.py) uses a common grid schedule within each configuration. The [case list](../tools/pump_cases.sh) has 18 four-row settings and three isolated-pump controls, each run once. This gives 75 independent evolutions. The late cases enlarge the box by one unit. The saved statistics permit recalculating the quoted diagnostics without retaining full grids. The offline checks read the archive. They do not repeat the expensive evolutions.
