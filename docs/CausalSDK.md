# Can both inputs reach the same event in time?

The two unit launch balls are centered at x = ±1.5. The left sign is initially confined to x ≤ −0.5 and the right sign to x ≥ 0.5. The [travel budget](../gravity_computer/causal.py) gives **lower bounds on arrival times** under supplied speed bounds. It cannot establish actual contact, nonlinear mixing or trapping.

## A flat-space check

~~~python
from fractions import Fraction as Q
from gravity_computer.causal import causal_bounds

early = causal_bounds([(Q(1, 4), 1, 1)])
assert early.left_entry == early.right_entry == Q(1, 8)
assert early.remaining_gap == Q(1, 2)
assert early.overlap is None

later = causal_bounds([(Q(1, 2), 1, 1)])
assert later.overlap == later.local_overlap == Q(1, 2)
~~~

Each signal can reach its own side of the radius 3/8 sphere by time 1/8 in flat space. At time 1/4 they still cannot affect the same point. The first projected overlap is at time 1/2. The full three-dimensional geometry gives a stronger earliest time on the sphere, √(1.5² + 0.375²) − 1 ≈ 0.546. The SDK uses only x. A projected pass leaves the actual propagation question open.

## Supply consecutive intervals

Call `causal_bounds(slabs, speed_error=0, radius=0.375)`. Each slab is a triple `(duration, plus_x, minus_x)` starting where the previous one ended, beginning at t = 0. Durations must be positive. Use nonnegative upper bounds for dx/dt and −dx/dt respectively. Raise negative one-sided maxima to zero. Additive uncertainty `speed_error` widens **both** bounds. For varying uncertainties, widen the inputs separately. Results use exact fractions for the supplied numbers. Prefer `Fraction` for exact decimal thresholds since floats encode binary approximations.

Let P and M be the cumulative sums of slab duration times the widened positive and negative speed bounds. The final sums are `rightward` and `leftward`. The signed `remaining_gap` is 1 − P − M.

| Time field | First budget threshold |
| --- | --- |
| `left_entry` | P ≥ 0.5 − radius |
| `right_entry` | M ≥ 0.5 − radius |
| `overlap` | P + M ≥ 1 |
| `local_overlap` | All three conditions, necessary for a common event in the target ball or on its sphere |

Entry names identify the source. The radius can range from 0 to 0.5. Each crossing uses the elapsed time plus the remaining distance divided by the current cap. A value of `None` excludes the event through `duration` under the hypotheses. The code never extends the last speed bound past that time. A positive remaining gap tolerates an additional common speed error **strictly below** `remaining_gap / (2 * duration)` per direction. Equality permits projected contact.

**Clearance from each input.** Let P₀ and M₀ be the two travel budgets before adding speed allowance Δv. At time t the coordinate clearance from either input to a centered target of radius at most r + Δr is at least 0.5 − r − Δr − max(P₀, M₀) − t Δv. A positive value excludes both inputs individually. At p = 2,500 and t = 1/16, the sampled maximum radius was about 0.42457 and the sampled directional speeds about 0.829. As a sensitivity check, assume a radius bound of 0.425 + 0.010 and full-interval speed bounds of 0.83 + 0.20 in both directions. This leaves 0.5 − 0.435 − 1.03/16 = **1/1600** of clearance. Lean checks this arithmetic. The samples alone cannot justify those bounds.

## When the bound applies

Use a regular time coordinate and a common frame. In the convention with spatial line element γᵢⱼ(dxⁱ + βⁱdt)(dxʲ + βʲdt) and time term −α²dt², the future causal cone bounds dx/dt above by −βˣ + α√γˣˣ and −dx/dt above by βˣ + α√γˣˣ. The inverse spatial metric appears here. Bound **every** relevant direction and path in the strip −0.5 ≤ x ≤ 0.5 over each complete time interval. Verify that the initial data carrying each sign have the stated support and that the evolution has the assumed domain of dependence.

To see why strip bounds suffice, clip the x coordinate of a causal path to [−0.5, 0.5]. It is constant outside the strip and follows the original coordinate inside. For an absolutely continuous path, integrating the one-sided bounds on the clipped coordinate gives x ≤ −0.5 + P from the left and x ≥ 0.5 − M from the right, in clipped coordinates. Their projected intervals can share a point only when P + M ≥ 1. Intersecting both with [−radius, radius] additionally requires the two entry conditions.

**Finite sampling limits the conclusion.** A path can cross the strip outside a sampled transverse patch and return. Bound that exterior too, or independently exclude such paths and artificial boundary influence throughout the observation. Grid maxima at stored times can miss faster propagation between samples. A rigorous claim needs spatial, temporal and numerical error enclosures for the complete slabs. A chosen allowance or a refinement trend alone gives a conditional sensitivity check. Compare all required input rows and ensure the initial gauge, constraints and boundary data have no unaccounted sign dependence.

The [Lean checks](../formal/Causal.lean) verify finite sums, additive error, separation, projected overlap and crossing arithmetic after clearing denominators. The metric, continuum speed bounds and path hypotheses remain external. Run `python3 -m unittest tests.test_causal -v` for analytic checks.
