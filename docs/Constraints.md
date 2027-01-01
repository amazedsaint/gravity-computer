# Two localized gravitational inputs at equal total energy

Can we change two bits independently in a vacuum initial state without revealing the answer through its mass? Yes. Place two disjoint balls of gravitational initial data on the same spatial slice. Reverse the sign of the extrinsic curvature in either ball to encode a bit. The entire spatial metric stays the same. In a symmetric arrangement a mirror also reverses both bits. That symmetry obstructs a reusable NAND under a precise assumption on its ports.

## Starting data

Use geometric units with G = c = 1. In local coordinates x about a ball center let r = &#124;x&#124;, L =  max(0, 1 − r<sup>2</sup>) and let e be a fixed unit vector. Define

<p align="center"><img src="equations/db90b5eb96f434a5d1ba.png" alt="v=e×x,d=2L^(8)e−8L^(7)(r^(2)e−(e⋅x)x),T=v⊗d+d⊗v." width="620"></p>

The tensor vanishes outside the unit ball and is at least six times continuously differentiable across its edge. The compact support concerns the seed. The physical metric has a long-range mass term.

**Why the constraints simplify.** Set A = e × ∇ and B = ∇ × A = eΔ − ∇(e · ∇) as constant-coefficient differential operators. Differentiating the radial polynomial gives

<p align="center"><img src="equations/096ebf3f5d7ba0632064.png" alt="T_(ij)=(A_(i)B_(j)+A_(j)B_(i))L^(10)/720." width="276"></p>

The commuting symbols satisfy ∇ · A = ∇ · B = A · B = 0. Thus T is transverse and trace-free (TT). For background on potential constructions see [Conboye and Ó Murchadha](https://arxiv.org/abs/1306.1363). The identity here can also be verified directly using v · d = 0 and differentiating the two products.

Place one copy at (−1.5, 0, 0) with axis e<sub>z</sub>, another at (1.5, 0, 0) with axis e<sub>y</sub>. In the tilted control change only the second axis to (1, 2, 3)/√14. Let T<sub>L</sub>, T<sub>R</sub> be the translated fields. Define

<p align="center"><img src="equations/6946a5885e683c8eb57e.png" alt="P_(ab)=(−1)^(a)T_(L)+(−1)^(b)T_(R),ρ=&#124;P_(ab)&#124;^(2)=&#124;T_(L)&#124;^(2)+&#124;T_(R)&#124;^(2)." width="518"></p>

Disjoint support removes the cross term pointwise. The four signs represent phase choices for the Cauchy data. This is a different physical encoding from two nonnegative rails. A mapping to the circuit's input format would itself need to be implemented.

On a maximal slice use the [conformal constraints, Dain and Friedrich, equations 6 through 8](https://arxiv.org/pdf/gr-qc/0102047#page=4), specialized to a flat conformal metric on all of ℝ<sup>3</sup>,

<p align="center"><img src="equations/32e8a50ea018519649b6.png" alt="g_(ij)=ψ^(4)δ_(ij),K_(ij)=ψ^(−2)P_(ab,ij),Δψ=−ρψ^(−7)/8,ψ→1." width="579"></p>

The TT property solves the momentum constraint. The Hamiltonian constraint uses only ρ, so it has the same solution for every input pair in each geometry. The data need not describe purely incoming radiation.

## A finite-energy existence estimate

Since &#124;r<sup>2</sup>e − (e · x)x&#124; = r&#124;v&#124; and v · d = 0, the Frobenius norm satisfies

<p align="center"><img src="equations/602079739b9c374467e5.png" alt="&#124;T&#124;^(2)=2&#124;v&#124;^(2)&#124;d&#124;^(2)≤2(2rL^(8)+8r^(3)L^(7))^(2)&lt;1/2." width="389"></p>

The two terms attain their maxima at r<sup>2</sup> = 1/17 and 3/17, respectively, with maxima below 0.30 and 0.16. Each ball contributes at most 2π to the integral of 1/&#124;x − y&#124; over its volume, by the Newton potential of a uniform ball. Consequently

<p align="center"><img src="equations/b59e9ef47e7e6bfd4be9.png" alt="(Fψ)(x)=1+(1)/(32π)∫(ρ(y)ψ(y)^(−7))/(&#124;x−y&#124;)d^(3)y" width="354"></p>

maps the closed interval 1 ≤ ψ ≤ 17/16 in bounded continuous functions into itself. The derivative of s<sup>−7</sup> has magnitude at most seven there, so the uniform contraction factor is at most 7/16. The fixed point is unique in this interval. The Newton potential and local elliptic regularity give a classical solution. A positive solution with the stated decay obeys the same integral formula and bounds.

Outside the support, expanding the kernel gives ψ = 1 + m/(2r) + O(r<sup>−2</sup>). The ADM energy and spatial momentum are

<p align="center"><img src="equations/c385a357e8b849548e72.png" alt="m=(1)/(16π)∫ρψ^(−7)d^(3)x,p=0." width="312"></p>

The momentum vanishes because K is compactly supported. Thus 0 &#60; (16/17)<sup>7</sup>m<sub>0</sub> ≤ m ≤ m<sub>0</sub> &#60; ∞ where m<sub>0</sub> uses ψ = 1. As an independent check, angular averages of sin<sup>2</sup> θ and sin<sup>4</sup> θ are 2/3 and 8/15. Integrating over the two balls yields, with the Euler beta function,

<p align="center"><img src="equations/7dc8cbbac6e74729e579.png" alt="m_(0)=(1)/(4)[(16)/(3)B(5/2,17)−(512)/(15)B(7/2,16)+(1024)/(15)B(9/2,15)]≃0.000624223855." width="703"></p>

Scaling *all* lengths by λ gives P<sub>λ</sub>(x) = P(x/λ)/λ and ψ<sub>λ</sub>(x) = ψ(x/λ). Substitution shows m<sub>λ</sub> = λm. These are separate initial states. This calculation supplies no process that produces a smaller copy dynamically.

## Reflection obstruction, including nonlinear evolution

Let S(x, y, z) = (x, −y, z). In the untilted case both centers are fixed, and both axes are preserved up to sign. Changing the sign of the axis leaves T invariant. Reflection reverses the cross product relative to the polar vector d, so S<sub>&#42;</sub>T = −T on each ball. The metric is invariant by uniqueness of ψ. Thus reflection of the full initial data maps ab to the pair with both bits complemented. The same relation holds in the vacuum development wherever the registered signals exist, by [geometric uniqueness of Cauchy development](https://arxiv.org/abs/1309.7591). This reasoning does not linearize the interaction.

**Port assumption.** Assume reflection sends the two complete registered output regions to themselves as a set. Registration, including allowed clock and polarization conventions, must intertwine reflection with a fixed isometry R on the joint signal. It may exchange the two ports. The argument need not apply if reflection mixes a history region into a signal port, if the apparatus adds an asymmetric field, or if the receiver uses an asymmetric projection.

Write O<sub>ab</sub> for the joint signal and W<sub>i</sub> for its target when NAND equals i. Suppose the largest waveform error is ϵ. The pairs 00 and 01 must both give W<sub>1</sub>. Their reflections 11 and 10 must give different answers. Consequently

<p align="center"><img src="equations/5bbc419570c004df2398.png" alt="‖W_(0)−W_(1)‖≤2ϵ+‖O_(11)−O_(10)‖=2ϵ+‖O_(00)−O_(01)‖≤4ϵ." width="518"></p>

For two copies of an orthogonal unit code, write W<sub>i</sub> = (e<sub>i</sub>, e<sub>i</sub>)/√2 and divide the concatenated output by the same factor. The joint error is then the root mean square of the two port errors. The lower bound is √2/4. If R also fixes the origin, RW<sub>1</sub> is unit length and within 2ϵ of both targets. Its real inner product with at least one target is at most 1/√2. Therefore <img src="equations/6133ad39b1f4b55ff0f6.png" alt="ϵ≥√(2−√(2))/2≃0.38268" width="190" align="middle">. For antipodal unit targets the first inequality already gives ϵ ≥ 1/2.

**Tilt control.** No rigid Euclidean transformation maps the tilted 00 seed to its negative. It would have to permute the two support balls. Each center determines an unoriented axis because the term linear in local x is 2&#91;(e × x) ⊗ e + e ⊗ (e × x)&#93;, which vanishes only along that axis. Exchanging the centers is impossible since only the left axis is perpendicular to their separation. Fixing both centers fixes the origin and e<sub>x</sub>. Preserving the left axis up to sign makes the transformation diagonal with entries 1, ±1, ±1. Preserving the oblique right axis up to sign then forces the identity, which cannot negate the seed. Breaking this symmetry establishes no gate behavior.

## Reproduce

~~~bash
python3 experiments/localized/constraints.py
~~~

[The script](../experiments/localized/constraints.py) tests pointwise equality of all four densities before solving once per geometry at each resolution. A zero-padded convolution evaluates the free-space potential on the source box. The diagonal quadrature weight is calibrated with a radial test function <img src="equations/b1c7e93c3ca067fff388.png" alt="e^(−u)∑_(j=0)^(4)u^(j)/j!" width="107" align="middle"> at u = r<sup>2</sup>/σ<sup>2</sup> on the unit lattice. Its exact integral against 1/r is 10πσ<sup>2</sup>. The script subtracts all sampled noncentral contributions within a cube extending seven widths in each direction and compares widths five and six.

| Cells per radius | Untilted ADM estimate | Relative local PDE defect | Dimensionless divergence defect |
|---:|---:|---:|---:|
| 8 | 0.000622073735 | 0.01782 | 0.12087 |
| 12 | 0.000622075447 | 0.00475 | 0.02509 |
| 16 | 0.000622075727 | 0.00240 | 0.00836 |
| 24 | 0.000622075829 | 0.000552 | 0.00172 |

The numerical fixed-point residual reached roughly 5 × 10<sup>−16</sup>. An independent fourth-order centered difference checks 8Δψ + ρψ<sup>−7</sup> relative to the peak source and the coordinate divergence relative to the largest absolute tensor component, excluding the outer two cells. The latter residuals expose discretization error. The estimates are convergence checks without certified error bars.

The tilted mass estimate at 24 cells per radius was 0.000622075858. The normalized reflection defect ‖S<sub>&#42;</sub>P + P‖<sub>2</sub>/‖P‖<sub>2</sub> rose from below 10<sup>−12</sup> to about 1.107. No outgoing signal or history channel is prescribed by this calculation.
