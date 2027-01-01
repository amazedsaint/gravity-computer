# What could any receiver recover from one port?

A poor match to the desired waveform leaves a possible explanation. A nonlinear receiver might infer the word from a different part of the available field. We can test this possibility before choosing any receiver dynamics.

The [measured port study](PortModes.md) applies these tests to 62 sampled ports and compares a joint two-port instrument.

## Assumptions

Fix one port, one time, one frame, one pump setting and a common sampling rule. Let X₀₀, X₀₁, X₁₀, X₁₁ be the four field vectors. Normalize distances by the norm of a fresh child template, including its amplitude. In these units the desired outputs are −T, −T, −T, +T for a unit vector T. Take a worst-case output error δ with 0 ≤ δ < 1.

A deterministic receiver F has access only to its observed vector. At each use, any additive error of norm ≤ r may occur *before* reception. F must work for every point in each closed input ball. This models independent adversarial field uncertainty. A relative launch error, shared systematic bias, stochastic noise level or grid discrepancy does not by itself supply r. If the receiver can use a history, a second port, other field components or side information, first include those observables in the input space and recalculate distances.

## Exact robust separation theorem

Let d be the smallest distance from X₁₁ to any of X₀₀, X₀₁ and X₁₀. Same-target pairs may coincide.

**A receiver exists precisely when d > 2r.** When d ≤ 2r, the midpoint of a closest opposite pair is a possible observation for either label. A single output would have to lie within δ of both +T and −T. Their distance is 2, which exceeds 2δ. This excludes even discontinuous nonlinear rules. At equality the closed balls touch, so the exclusion still holds.

For d > 2r, the smallest possible global Lipschitz constant is

    L* = 2(1 − δ) / (d − 2r).

Indeed, move each member of a closest pair distance r toward the other along the segment. The observed fields now lie d − 2r apart. Their outputs must be at least 2(1 − δ) apart by the triangle inequality. This proves the lower bound.

For attainment, compute ρ = ‖X − X₁₁‖ for a received vector X. Map it to F(X) = f(ρ) T with the fixed scalar rule

    f(ρ) = (1 − δ) [1 − 2 clamp((ρ − r)/(d − 2r), 0, 1)].

The positive ball has ρ ≤ r. Every negative ball has ρ ≥ d − r. The two plateaus meet the output tolerance. Distance to a fixed center is 1-Lipschitz and clipping never increases distances, giving the claimed optimum. This is a direct scalar Lipschitz extension followed by multiplication with a fixed template. For broader background see [McShane, Extension of range of functions (1934)](https://doi.org/10.1090/S0002-9904-1934-05978-0). Here the explicit formula suffices.

The construction stores an entire prototype and can impose a prescribed outgoing shape. It establishes abstract distinguishability only. It supplies no gravitational dynamics, power, phase locking, reversibility, history isolation or downstream stability. A deterministic rule cannot repair a collision in its available observations by drawing more auxiliary energy independent of the word.

## What smoothness adds

Use a,b ∈ {+1,−1} for the two input signs with zero bits encoded by +1. Write the exact four-row decomposition

    X(a,b) = C + a A + b B + ab M.

Here C is the mean and A, B and M are the signed averages with weights a, b and ab respectively. Denote their three contrast norms by α, β and m. They are finite row contrasts. No weak-field Taylor expansion is assumed.

**Mixed output requirement.** Averaging the four desired outputs with weight ab gives T/2. The triangle inequality therefore requires the mixed output norm to reach at least 1/2 − δ. A fixed offset cancels.

**Worst-case input intervention.** For m > 0 choose the admissible error −ab min(r,m) M/m on each row. For m = 0 leave the rows unchanged. The remaining mixed input vector has norm (m − r)₊ = max(0,m − r). This is one legal pattern of errors. Any rule that claims robustness must pass it.

**Affine receiver.** For F(X) = U X + v with operator norm L = ‖U‖, the mixed output bound requires L(m − r)₊ ≥ 1/2 − δ. Moreover, the observations X+h and X−h of one word have outputs within 2δ of each other. Their difference is 2U h, giving Lr ≤ δ. Combine with the closest-pair gain bound. For δ < 1/2 the resulting necessary limits are

    m > r
    r ≤ min(δ d/2, 2δ m)
    L ≥ max(L*, (1/2 − δ)/(m − r)).

For δ ≥ 1/2 the mixed requirement is vacuous. The closest-pair and affine noise inequalities still apply. These tests do not characterize affine realizability.

**Twice differentiable receiver.** Suppose the receiver has a derivative of norm at most L on the segments from the perturbed rows to the additive corners C+aA+bB, and a second derivative of bilinear operator norm at most H on the entire rectangle C+sA+tB, −1 ≤ s,t ≤ 1. A fixed affine term contributes to L and has zero second derivative. Replacing each perturbed corner by its additive counterpart changes the mixed output by at most L(m − r)₊. The remaining signed average equals

    (1/4) ∫₋₁¹ ∫₋₁¹ D²F(C + sA + tB)[A,B] ds dt

by two applications of the fundamental theorem of calculus. Its norm is at most H α β. Thus

    L (m − r)₊ + H α β ≥ 1/2 − δ.

An affine term plus a smooth correction must meet this same tradeoff. When m ≤ r the first contribution vanishes regardless of derivative gain. If either α or β is zero and the remaining deficit is positive, no Hessian can fill it. For a global Lipschitz cap also check L ≥ L*. The smooth bound is necessary. The optimal distance ramp above need not be differentiable at its knees.

## Use the SDK

The [standard-library module](../gravity_computer/separation.py) takes the symmetric 4 × 4 Gram matrix in row order 00, 01, 10, 11. For normalized vectors its entries are their inner products. For raw fields divide each inner product by the squared fresh-template norm. Include quadrature weights in the same frame and use identical units throughout. For coefficient vector w the squared norm of its weighted sum is wᵀG w. All distances and contrasts needed here use zero-sum weights. Subtracting one common field from all four rows **before** forming G can preserve small differences when the background is large.

~~~python
from fractions import Fraction as Q
from gravity_computer.separation import separation_bounds

x = [-1, -1, -1, 1]
G = [[a*b for b in x] for a in x]
b = separation_bounds(G, radius=Q(1, 8), tolerance=Q(1, 8))
assert b.possible and b.critical_radius == 1
assert b.min_gain == b.min_affine_gain == 1
assert b.decode_distance(Q(1, 8)) == .875
assert b.decode_distance(Q(15, 8)) == -.875
assert not separation_bounds(G, radius=1).possible
~~~

An additive input can still support a nonlinear receiver. With scalar rows −2, 0, 0, 2, the quadratic F(X) = X²/4 + X/2 − 1 attains the targets exactly. Its derivative is bounded by 1.5 over the sampled interval and its second derivative equals the required 0.5.

~~~python
x = [-2, 0, 0, 2]
G = [[a*b for b in x] for a in x]
b = separation_bounds(G, radius=0, tolerance=0)
assert b.mixed == 0 and b.min_affine_gain is None
assert b.min_curvature(1.5) == .5
~~~

| Result | Interpretation |
|---|---|
| `closest`, `distance` | Word paired with 11 and its distance d. Ties use the first row. |
| `critical_radius`, `possible` | d/2 and the strict feasibility test for the specified radius |
| `min_gain`, `decode_distance(ρ)` | Sharp Lipschitz lower bound or `None` if impossible, and scalar ramp where defined |
| `first`, `second`, `mixed` | α, β and m |
| `affine_radius_limit`, `min_affine_gain` | Necessary radius ceiling and gain lower bound. `None` for the gain excludes an affine solution. |
| `min_curvature(L)` | Lower bound from the mixed inequality alone, or `None` when a positive deficit cannot be filled. Check the pair condition separately. |

## Numerical and formal limits

The module checks symmetry and positive semidefiniteness by rational elimination. It compares exact squared thresholds for the supplied entries. Fractions represent binary float inputs exactly as received. Roots use 48-digit decimal arithmetic, and the reported values are floats. Use `possible` for a boundary decision rather than comparing rounded displays. A nearly singular rounded Gram matrix can fail the positivity test. Recompute from translated fields at higher precision before interpreting that case. Check the mixed norm against a direct signed difference of the original fields.

If each estimated center has a justified norm error ≤ σ, then the true d differs from its estimate by at most 2σ and the three contrast norms by at most σ each. For example, a measured distance plus 2σ at most 2r certifies the overlap obstruction under those hypotheses. A finite grid trend alone cannot supply σ.

The [Lean statements](../formal/Separation.lean) check segment overlap, output separation, gain arithmetic, clipping and saturation, contrast budgets and affine radius inequalities in scaled integer units. The Hilbert-space geometry, derivative bounds, integration and accuracy of the input data require independent justification. The [tests](../tests/test_separation.py) exercise exact tangency, a gap of order 10⁻⁶⁰, translated fields, a sharp quadratic witness and malformed matrices.

~~~bash
python3 -m unittest discover -s tests -p test_separation.py
python3 tools/check_proofs.py
~~~
