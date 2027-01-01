# Comparing pump scans

The [critical SDK](../gravity_computer/critical.py) accepts physical classifications made outside the SDK and signed four-row measurements. The [vacuum protocol](Critical.md) gives the evidence required to classify a run. The commands below use only Python's standard library.

## Find a shared nominal interval

Use one family, polarization and pump sign at a time. Enter nonnegative pump magnitudes and one outcome per magnitude for each row, perturbation and numerical setting. The following values are **synthetic**.

~~~python
from gravity_computer.critical import ROWS, bracket, common_window

scan = bracket({1: "dispersed", 9: "dispersed", 10: "trapped"})
assert scan.midpoint == 9.5
scans = dict.fromkeys(ROWS, scan)
# Example usable ranges from separate restoration measurements.
usable = dict.fromkeys(ROWS, (2, 12))
usable["10"] = (4, 11)
window = common_window([scans, usable], uncertainty=0.5, jitter=0.25)
assert window == (6, 6.8)  # 6 inclusive, 6.8 excluded
~~~

- Mark failed, insufficiently resolved or ambiguous runs `"unresolved"`. A missing endpoint or an unresolved sample between endpoints suspends bisection. The unresolved value cannot move either endpoint. Dispersal above a trapped sample invalidates a monotone scan.
- `scan.span` starts at the first sampled dispersal and excludes the largest sampled dispersing magnitude. It requires two distinct dispersing samples, a trapping endpoint and no unresolved sample in the span. It assumes local monotonicity between samples. A fully unresolved scan has no span.
- Each group must contain all four rows. Supply all resolutions, perturbed cases and controls required for the operating claim. Brackets alone assess dispersal coverage. Intersect with separate usable ranges for waveform fidelity and every other required property. Use only a single contiguous branch per interval, testing interior settings independently.

For intervals [Lᵢ, Uᵢ), shrink the common intersection by the absolute endpoint uncertainty u at both ends. At fractional pump jitter ρ, a nominal setting p must satisfy

    p (1 − ρ) ≥ max Lᵢ + u
    p (1 + ρ) < min Uᵢ − u.

`common_window` returns these adjusted nominal endpoints, or `None` for an empty or unsupported intersection. Floating-point endpoints should be checked with extra margin. For exact endpoint arithmetic, use integer or `fractions.Fraction` inputs throughout, including `jitter=Fraction(1, 100)`. At 1% jitter, the common width after erosion must *exceed* 2% of its midpoint. For example, [99, 101) fails at equality because a nominal 100 could reach the excluded endpoint 101. The [Lean checks](../formal/OperatingWindow.lean) cover the interval arithmetic and the signed mixed error bound. A proposed interval still needs direct confirmation on all rows at the same physical settings.

## Measure the effect of the pump

Use full [pump driver](../experiments/localized/pump.py) JSON records. Match every recorded configuration field except pump strength and resolution. Select a fixed nonzero pump strength for the entire series and match each grid to the corresponding pump-off grid. Keep the solver, extraction time and measurement convention fixed across all runs.

~~~python
import json
from pathlib import Path
from gravity_computer.critical import compare_runs

runs = json.loads(Path("results/pump.json").read_text())
on = [runs[f"plus{n}"] for n in (8, 12, 16)]
off = [runs[f"base{n}"] for n in (8, 12, 16)]
for width in (1, 0.5):
    for port in compare_runs(on, off, width):
        print(width, port.resolutions, port.delta, port.spread, port.above_spread)
~~~

Each port records the signed [child projection](Diagnostics.md) q with and without the pump. `delta` is q_on − q_off at each resolution, ordered coarse to fine. `spread` adds the range of q_on across grids to the range of q_off. `above_spread` requires at least three grids and every paired increase to exceed this empirical spread. This deliberately conservative test can miss correlated error cancellation.

| Receiver width | Finest Δq | Combined spread | Both ports above spread |
| --- | ---: | ---: | --- |
| 1 | −4.11 × 10⁻¹⁰ | 2.43 × 10⁻⁸ | No |
| 0.5 | +5.47 × 10⁻¹⁰ | 6.73 × 10⁻⁹ | No |

The two ports agree to the precision shown. The half-width increases have consistent sign but remain smaller than the grid variation. This statistic gives no continuum error bound. A positive shift can overshoot the target q = 0.5. Check both full waveforms, constraints, boundary effects, causality, history and downstream reuse separately.

## Remove an arbitrary common field

For each port the SDK can bound the smallest possible maximum error after subtracting one common waveform, even if it is selected after seeing the data. The [vacuum experiment](Pilot.md) explains why this matters. Feed a single port and width from the archive to the following routine.

~~~python
import json
from pathlib import Path
from gravity_computer.critical import background_bounds

run = json.loads(Path("results/critical.json").read_text())["ten16"]
for port in run["ports"]:
    bounds = background_bounds(port[1], run["config"]["eps"])
    print(bounds.lower, bounds.upper, bounds.midpoint_errors)
~~~

The lower bound uses half the distance between the signed residuals on rows 00 and 11. The upper bound evaluates their midpoint against all four rows. When the lower and upper bounds match, the midpoint minimizes the largest error. A gap leaves the optimum unresolved. The calculation uses the saved Gram matrix, child projections, field norms and full errors. Supply valid statistics in the pump driver's conventions. It checks basic consistency but cannot validate an arbitrary Gram matrix or the field evolution.

The [finite proof](../formal/Background.lean) doubles the coordinates of the midpoint to keep the algebra integral. This argument addresses any common additive correction. It does not allow a different background per input, fitting the child template or rotating each output separately.
