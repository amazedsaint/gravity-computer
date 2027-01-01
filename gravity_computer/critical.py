"""Empirical pump scans. Callers provide physical classifications and matched runs."""

from dataclasses import dataclass
from math import isfinite

from .diagnostics import screen_summaries

ROWS = ("00", "01", "10", "11")


@dataclass(frozen=True)
class Bracket:
    first: float | None
    dispersed: float | None
    trapped: float | None
    unresolved: tuple[float, ...]

    @property
    def midpoint(self):
        """Propose a bisection step only for a complete, unobstructed bracket."""
        lo, hi = self.dispersed, self.trapped
        if lo is None or hi is None or any(lo < p < hi for p in self.unresolved):
            return None
        mid = lo + (hi - lo) / 2
        return mid if lo < mid < hi else None

    @property
    def span(self):
        """Conservative sampled dispersal span on a locally monotone branch."""
        lo, hi = self.first, self.dispersed
        if lo is None or hi is None or lo >= hi or self.trapped is None:
            return None
        if any(lo <= p <= hi for p in self.unresolved):
            return None
        return lo, hi


def bracket(samples) -> Bracket:
    """One row of {pump magnitude: 'dispersed', 'trapped' or 'unresolved'}."""
    outcomes = {"dispersed": [], "trapped": [], "unresolved": []}
    for p, outcome in sorted(samples.items()):
        if not isfinite(p) or p < 0 or outcome not in outcomes:
            raise ValueError("invalid pump magnitude or outcome")
        outcomes[outcome].append(p)
    d, t = outcomes["dispersed"], outcomes["trapped"]
    if d and t and d[-1] >= t[0]:
        raise ValueError("dispersal after trapping contradicts a monotone branch")
    return Bracket(min(d, default=None), max(d, default=None), min(t, default=None),
                   tuple(outcomes["unresolved"]))


def common_window(groups, uncertainty=0, jitter=0.01):
    """Intersect four-row groups of Brackets or usable [lower, upper) intervals.

    Return nominal [low, high) allowing absolute endpoint error and fractional
    pump jitter. None means insufficient evidence or no remaining intersection.
    """
    if not (isfinite(uncertainty) and uncertainty >= 0 and 0 <= jitter < 1):
        raise ValueError("use nonnegative uncertainty and fractional jitter in [0,1)")
    spans = []
    for group in groups:
        if set(group) != set(ROWS):
            raise ValueError("each group must include exactly 00, 01, 10, 11")
        for entry in group.values():
            interval = entry.span if isinstance(entry, Bracket) else entry
            if interval is None:
                return None
            lo, hi = interval
            if not (0 <= lo < hi and isfinite(hi)):
                raise ValueError("invalid interval")
            spans.append((lo, hi))
    if not spans:
        raise ValueError("supply at least one four-row group")
    low = (max(lo for lo, _ in spans) + uncertainty) / (1 - jitter)
    high = (min(hi for _, hi in spans) - uncertainty) / (1 + jitter)
    return (low, high) if low < high else None


@dataclass(frozen=True)
class Comparison:
    """One port's signed q and matched changes, sorted by increasing resolution."""

    resolutions: tuple[int, ...]
    on: tuple[float, ...]
    off: tuple[float, ...]

    @property
    def delta(self):
        return tuple(x - y for x, y in zip(self.on, self.off))

    @property
    def spread(self):
        return (max(self.on) - min(self.on)) + (max(self.off) - min(self.off))

    @property
    def above_spread(self):
        """All paired increases exceed combined grid variation on at least three grids."""
        return len(self.resolutions) >= 3 and min(self.delta) > self.spread


def compare_runs(pumped, off, width=1.0) -> tuple[Comparison, Comparison]:
    """Compare lists of pump.py JSON records. Match every config field except n and pump."""
    if not (isfinite(width) and width > 0):
        raise ValueError("expected a finite positive receiver width")
    settings = None

    def collect(runs, enabled):
        nonlocal settings
        values = {}
        strength = None
        for run in runs:
            config = dict(run["config"])
            n, p = config.pop("n"), config.pop("pump")
            if type(n) is not int or n <= 0 or n in values:
                raise ValueError("expected distinct positive integer resolutions")
            if not isfinite(p) or (p != 0) != enabled or config["erase"] is not False:
                raise ValueError("expected four live rows with the specified pump state")
            config.setdefault("late", False)
            if settings is not None and settings != config:
                raise ValueError("physical settings or numerical controls differ")
            if strength is not None and strength != p:
                raise ValueError("pump strength differs across resolutions")
            settings, strength = config, p
            stats = []
            for port in run["ports"]:
                child, = [s["child"] for s in port if s["width"] == width]
                stats.append((child["projection"], child["relative"]))
            result = screen_summaries(stats, config["eps"])
            values[n] = tuple(port.mixed for port in result.ports)
        return values

    on, baseline = collect(pumped, True), collect(off, False)
    if on.keys() != baseline.keys() or len(on) < 2:
        raise ValueError("need at least two matched resolutions")
    grids = tuple(sorted(on))

    def compare(i):
        return Comparison(grids, tuple(on[n][i] for n in grids),
                          tuple(baseline[n][i] for n in grids))

    return compare(0), compare(1)


@dataclass(frozen=True)
class BackgroundBounds:
    """Common subtraction minimax bounds for one fixed receiver and width."""
    lower: float
    upper: float
    midpoint_errors: tuple[float, ...]


def background_bounds(port, epsilon: float) -> BackgroundBounds:
    """Bound the best worst-row error after subtracting one arbitrary common field.

    Uses a pump.py port summary with Gram matrix of (X01-X00,X10-X00,M)
    in the archive's reference units. The child template may have a different
    norm. Recover it independently from the rows with nonzero measured norm.
    Equality within rounding is empirical, not a continuum certificate.
    """
    from math import sqrt, fsum, isclose
    child = port["child"]
    screen_summaries([(child["projection"],child["relative"])]*2,epsilon)
    g = port["gram"]
    norms = port["norms"]
    if len(g)!=3 or any(len(row)!=3 for row in g) or len(norms)!=4:
        raise ValueError("expected a 3 by 3 Gram matrix and four norms")
    if any(not isfinite(x) or x < 0 for x in norms):
        raise ValueError("invalid field norms")
    if any(not isfinite(g[i][j]) or g[i][j]!=g[j][i] for i in range(3) for j in range(3)):
        raise ValueError("expected a finite symmetric Gram matrix")
    P = [x/epsilon for x in child["projection"]]
    signs = (-1,-1,-1,1)
    scales = []
    for norm,proj,e,y in zip(norms,P,child["relative"],signs):
        weight = e*e - 1 + 2*y*proj
        if norm > 0 and weight > 0:
            scales.append(norm/sqrt(weight))
        elif norm != 0 or abs(weight)>1e-10 or proj!=0:
            raise ValueError("inconsistent row norms")
    if not scales or not all(isclose(s,scales[0],rel_tol=1e-7) for s in scales):
        raise ValueError("cannot recover a consistent child scale")
    scale = scales[0]
    # Coefficients of twice X_i - X00 - X11 in the measured basis.
    errors = []
    for c,y,proj in zip(((-1,-1,-4),(1,-1,-4),(-1,1,-4),(1,1,4)),signs,P):
        diff = fsum(c[i]*g[i][j]*c[j] for i in range(3) for j in range(3))
        sq = diff/(4*scale*scale) + 1 - y*(2*proj-P[0]-P[3])
        if not isfinite(sq) or sq < -1e-10:
            raise ValueError("inconsistent midpoint distances")
        errors.append(sqrt(max(0,sq)))
    return BackgroundBounds(errors[0],max(errors),tuple(errors))
