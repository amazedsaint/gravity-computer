# When can all four supports influence one event?

The [delayed launch](../experiments/localized/delayed.py) places two unit data balls at x = ±1.5 and two half-unit pump balls at z = ±D. All centers lie on the indicated axes, all seeds launch at time zero and D > 0.5. **Delay comes from separation.** The aim is to keep both data signals causally available when the pump components reach a common region.

We test whether *one point at one time* could receive a causal influence from each support. We use the closed balls, including their boundaries where the smooth transverse traceless seeds vanish. A limiting contact says nothing about the amplitude there. The four-ball test applies when both pump components must contribute, for example to a local signal odd under reversal of each of four signs. A response involving one pump alone, a sign-independent background or an energy change can obey a different timing constraint. For a run without pumps use the [two-input test](CausalSDK.md).

## Exact flat-space benchmark

In Minkowski space with light speed one, the causal future of a closed radius-s ball after time t is the ball with the same center and radius s+t. At a point (x,y,z) of radius r, the **larger** squared distance to the two data centers is 2.25 + r² + 3|x|. The corresponding pump distance is D² + r² + 2D|z|. Both are minimized simultaneously on the y axis. This gives sharp first times.

    Anywhere in a centered ball       max(0.5, D − 0.5)
    On the sphere of radius r         max(√(2.25 + r²) − 1, √(D² + r²) − 0.5)

The first line uses the origin. The second uses (0,±r,0). These times concern causal futures, including slower paths. They do not prescribe a wavefront trajectory or four nonzero fields at an event.

| D | Common access in ball | Common access on sphere r = 3/8 |
|---:|---:|---:|
| 1 | 0.5 | 0.568000 |
| 1.25 | 0.75 | 0.805038 |
| 1.5 | 1 | 1.046165 |

The [SDK](../gravity_computer/timing.py) uses exact rational comparisons for the sphere, so no rounded square root determines a pass. With float inputs it uses the exact binary value supplied. Prefer fractions for intended decimal values.

~~~python
from fractions import Fraction as Q
from gravity_computer.timing import flat_contact, flat_sphere_reachable, timing_bounds

D, r = Q(5, 4), Q(3, 8)
assert flat_contact(D) == Q(3, 4)
assert not flat_sphere_reachable(D, r, Q(4, 5))
assert flat_sphere_reachable(D, r, Q(81, 100))

caps = [(Q(5, 8), 1, 1, 1, 1)]
early = timing_bounds(D, caps, radius=r)
assert early.data_gap == -Q(1, 4)
assert early.pump_gap == Q(1, 4)
assert early.excluded
assert timing_bounds(D, caps, radius=r, speed_error=Q(1, 5)).earliest == Q(5, 8)
~~~

## Match the central amplitude at two distances

The [flat-wave integral](Connections.md#a-signed-calibration-at-the-origin) for the positive seed at +D gives an exact coefficient `flat_pump_xy(D)` equal to √3 Kₓᵧ/p at the origin at t = D. It uses the half-unit packet with polarization (Tₓ − Tᵧ)/√3 and launch factor 2p. For signs c,d at −D,+D the pair coefficient has the extra factor d − c. Use opposite signs to avoid cancellation.

~~~python
from fractions import Fraction as Q
from gravity_computer.timing import flat_pump_xy

near = flat_pump_xy(Q(5, 4))
far = flat_pump_xy(Q(3, 2))
ratio = near / far
assert ratio == Q(26784, 22375)
assert far * ratio == near
~~~

Keep one comparison at fixed launch strength. In a second comparison multiply the farther launch strength by about 1.19705 to match the **linear continuum** central sample. Re-solve the constraints after changing strength. This matches neither the energy nor the full waveform. At 12 cells per unit the [discrete linear prediction](../results/dispersion.json) would require a factor of 1.34651. With the continuum factor the farther discrete signal reaches only 88.90% of the nearer one. Use this discrepancy to assess grid error before interpreting any change in nonlinear transfer.

## A conditional test for an evolving metric

Call `timing_bounds(D, slabs, radius=0.375, speed_error=0, radius_error=0)`. Each slab contains duration and four nonnegative speed caps in the order **(dt, +x, −x, +z, −z)**. Use consecutive positive durations beginning at zero. The same coordinate time, frame and spatial axes must be used for all four inputs and for the target. For a spatial metric γ, lapse α and shift β, the pointwise maxima of ±dxⁱ/dt for future causal curves are ∓βⁱ + α√γⁱⁱ. This follows by maximizing the coordinate component over the velocity ellipsoid γ(v+β,v+β) ≤ α². Each cap must cover its sign over every relevant path during the whole slab.

For each axis i, let Pᵢ and Mᵢ be the cumulative sums of duration times the positive and negative caps, each widened by the supplied speed allowance. The initial half gaps are hₓ = 0.5 and h_z = D − 0.5. A common event requires the following for its x and z coordinates.

    hᵢ − Mᵢ ≤ coordinateᵢ ≤ Pᵢ − hᵢ
    gapᵢ = 2hᵢ − Mᵢ − Pᵢ

A positive gap on **either** axis rules out common access. A uniform extra speed allowance δ reduces each gap by 2tδ. Equality permits tangency. For nonempty intervals, the smallest absolute value on axis i is dᵢ = max(0, hᵢ − Mᵢ, hᵢ − Pᵢ). If dₓ² + d_z² > (radius + radius_error)², the projected rectangle misses the ball. This excludes a shared event even if the x and z intervals each meet the projected target. For example, the singleton x = 0.3, z = −0.4 individually meets both projections of the radius-0.4 ball but has distance 0.5 from its center.

Each interval can only grow as cumulative budgets increase. Exclusion at the final time therefore covers all earlier times for this fixed target. A pass leaves a necessary condition satisfied. It cannot reconstruct correlated directions, paths in the metric or signal strength.

| Result field | Meaning |
|---|---|
| `duration` | Last covered coordinate time |
| `data_gap`, `pump_gap` | Signed final gaps in original length units |
| `data_overlap`, `pump_overlap` | First times the projected sign pairs can overlap anywhere, or `None` |
| `closest_sq` | Final minimum squared distance to the joint rectangle, or `None` if empty |
| `excluded` | The widened caps still rule out the target through the final time under the assumptions |
| `earliest` | `None` when excluded. Otherwise a lower bound from both overlap times and entry times for each axis projection. The rectangle may reach the ball later. |

The code rescales z by the initial pump gap 2D − 1 to reuse the [one-axis integrator](../gravity_computer/causal.py). It rescales speed, its allowance and the target coordinate in the same units. It leaves time unchanged. Once the target projection includes the entire initial gap there is no further entry restriction on that axis.

## Does the measured field depend jointly on four signs?

At a fixed event let F(w) be the same scalar measurement for each four-bit word. Use bit order (left data, right data, negative-z pump, positive-z pump). A zero bit means the positive launch sign. The Walsh coefficient Wₘ averages F(w) multiplied by the signs selected by the four-bit mask m.

    Wₘ = (1/16) Σ_w (−1)^(Σᵢ mᵢwᵢ) F(w)

For any selected bit, pair the eight words with that bit zero with their one-bit flips. Each contribution to 16Wₘ is a signed difference. If the eight absolute differences are bounded by e, then |Wₘ| ≤ e/2. In particular a single inactive selected sign forces the coefficient to vanish. Taking the minimum bound over selected bits gives `flip_bound`. A pure four-sign product of magnitude e/2 attains equality. A measured violation of the zero prediction can also come from numerical errors, misaligned coordinates or an intervention changing other initial data.

~~~python
from gravity_computer.timing import flip_bound, walsh_contrast

# A signed NAND output that ignores both pump polarities.
rows = [1]*12 + [-1]*4
assert walsh_contrast(rows, "1100") == -0.5
assert walsh_contrast(rows, "1111") == flip_bound(rows) == 0

# One scalar equal to the product of all four launch signs.
product = {f"{i:04b}": (-1)**i.bit_count() for i in range(16)}
assert walsh_contrast(product) == flip_bound(product) == 1
assert walsh_contrast(product, "1100") == 0
~~~

Pass an iterable in binary order 0000 through 1111, or a mapping keyed by those four-character words. Mask 1100 averages the mixed data response over both pump signs. It is distinct from a four-row response at one fixed pump setting. The default mask 1111 isolates the component odd in all four launch signs. A zero value leaves other interactions possible, including amplification insensitive to pump sign. Mask 0000 returns the mean and has no flip bound.

For a causal exclusion of a four-sign response, use bounds that apply uniformly across all compared words. At every target point the exclusion must leave at least one sign unable to influence that point for all eight pairs of its flip test. The missing sign may differ across spatial points. Take the contrast of the local field first, then quantify its size. A fixed linear reading commutes with the contrast. A nonlinear norm of a whole region computed separately for each word can mix signals that were never jointly present at a point.

## Limits and verification

A grid maximum or a finite bundle of null rays cannot supply a rigorous cap without spatial, temporal and numerical enclosures. Include transverse detours, the exterior, boundary interventions and every sign configuration needed for a statement about the full experiment. A cap measured in one row is a diagnostic for that row. If the speed bounds cover only the initial gap on each axis, apply the inequalities to the clipped coordinates as in the [path argument](CausalSDK.md). Clipping towards the center preserves membership in the target ball. A causal interpretation also requires localized sign changes in the full constraint-consistent initial data.

The [finite proofs](../formal/Timing.lean) check the squared-distance identities, the flat ball and sphere thresholds, projected exclusion with allowances and the signed flip bound after clearing denominators. The continuum domain of dependence, the supplied bounds and the numerical evolution remain assumptions. The [tests](../tests/test_timing.py) include exact contact and near-contact, stationary slabs, asymmetric speeds, subdivision, 256 comparisons against a direct lattice search, Walsh orthogonality, Parseval’s identity and sharp cancellation errors.

~~~bash
python3 -m unittest discover -s tests -p test_timing.py
python3 tools/check_proofs.py
~~~

## What would a downstream linear amplifier have to do?

For each fixed pump setting let M be the signed data contrast of the full tensor fields, and let εT be the desired positive child template. Normalize by ε‖T‖. A common affine map of operator norm G has output contrast of norm at most G‖M‖/(ε‖T‖). The offset cancels. Projection onto the unit child direction can only decrease this bound. A correct NAND with relative norm error at most 0.064 requires a signed projection of at least 0.5 − 0.064 = 0.436 on this contrast.

As a finite example, if the normalized input contrast is bounded above by 0.00000145, then gain 300,000 gives at most 0.435. The [Lean checks](../formal/Timing.lean) verify the scalar inequality and contradiction in integer units. The projection bound and empirical upper limit remain external. This argument applies to a fixed affine operation on one sampled port. It leaves nonlinear restoration, other observables and different operating points open.
