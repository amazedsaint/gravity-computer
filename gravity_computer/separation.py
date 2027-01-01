"""Robust fixed-receiver limits from four normalized Hilbert-space fields.

The output targets are (-T, -T, -T, T), ||T|| = 1. The input radius is
an independent deterministic error budget for each received field.
"""
from dataclasses import dataclass, field
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import isfinite


def _number(x) -> Q:
    if isinstance(x, bool) or not isinstance(x, (int, float, Q)):
        raise ValueError("use finite integers, floats or fractions")
    try:
        return Q(x)
    except (OverflowError, ValueError) as exc:
        raise ValueError("expected a finite number") from exc


def _gram(rows):
    g = tuple(tuple(_number(x) for x in row) for row in rows)
    if len(g) != 4 or any(len(row) != 4 for row in g):
        raise ValueError("expected a 4 by 4 matrix for 00, 01, 10, 11")
    if g != tuple(zip(*g)):
        raise ValueError("expected a symmetric Gram matrix")
    # Exact Schur complements on the supplied entries. A zero diagonal in
    # a PSD matrix forces its entire row/column to vanish.
    a = g
    while a:
        pivot, *v = a[0]
        if pivot < 0 or (not pivot and any(v)):
            raise ValueError("Gram matrix is not positive semidefinite")
        a = tuple(tuple(y - u*w/pivot if pivot else y for y,w in zip(row[1:], v))
                  for row,u in zip(a[1:], v))
    return g


def _dec(q: Q) -> Decimal:
    return Decimal(q.numerator)/Decimal(q.denominator)


def _display(x: Decimal) -> float:
    value = float(x)
    if not isfinite(value) or (x and not value):
        raise ValueError("result outside floating point display range")
    return value


@dataclass(frozen=True)
class SeparationBounds:
    """Distances in template units, gains in output units per input unit.

    min_gain is sharp for arbitrary Lipschitz postprocessing. The affine
    and curvature inequalities are necessary only. None denotes exclusion.
    """
    closest: str
    distance: float
    critical_radius: float
    possible: bool
    min_gain: float | None
    first: float
    second: float
    mixed: float
    min_affine_gain: float | None
    affine_radius_limit: float
    _squares: tuple[Q, Q, Q, Q] = field(repr=False)
    _radius: Q = field(repr=False)
    _tolerance: Q = field(repr=False)

    def min_curvature(self, gain) -> float | None:
        """Hessian norm required by the mixed contrast at a supplied gain cap.

        Check min_gain separately. None means no curvature can fill a
        positive contrast deficit when a first-order contrast vanishes.
        """
        L = _number(gain)
        if L < 0:
            raise ValueError("expected nonnegative gain")
        _, a2, b2, m2 = self._squares
        c = Q(1, 2) - self._tolerance
        if c <= 0:
            return 0.
        with localcontext() as ctx:
            ctx.prec = 48
            deficit = _dec(c)
            if m2 > self._radius**2:
                # Rationalize c - L*(sqrt(m2)-r) near a zero deficit.
                left = c + L*self._radius
                diff = left**2 - L**2*m2
                if diff <= 0:
                    return 0.
                deficit = _dec(diff)/(_dec(left)+_dec(L)*_dec(m2).sqrt())
            if not a2*b2:
                return None
            return _display(deficit/_dec(a2*b2).sqrt())

    def decode_distance(self, distance_to_11) -> float:
        """Optimal robust scalar extension in terms of distance to word 11."""
        if not self.possible:
            raise ValueError("opposite input balls intersect")
        rho = _number(distance_to_11)
        if rho < 0:
            raise ValueError("expected a nonnegative distance")
        d2 = self._squares[0]
        r = self._radius
        amplitude = 1-self._tolerance
        if rho <= r:
            return float(amplitude)
        if (rho+r)**2 >= d2:
            return -float(amplitude)
        with localcontext() as ctx:
            ctx.prec = 48
            # The ramp is (1-tolerance)*(d - 2*rho)/(d - 2*r).
            d = _dec(d2).sqrt()
            ratio = _dec((d2-4*rho**2)/(d2-4*r**2))
            return float(_dec(amplitude)*ratio*(d+2*_dec(r))/(d+2*_dec(rho)))


def separation_bounds(gram, radius=0, tolerance=.064) -> SeparationBounds:
    """Analyze 00,01,10,11 through their normalized 4 by 4 Gram matrix.

    Translate all rows by the same field before forming the matrix to
    reduce cancellation. Divide inner products by the squared norm of
    the desired child template including its amplitude. Matrix checks
    and threshold comparisons are exact for the supplied entries.
    """
    r, t = _number(radius), _number(tolerance)
    if r < 0 or not 0 <= t < 1:
        raise ValueError("need radius >= 0 and 0 <= tolerance < 1")
    g = _gram(gram)
    d2, word = min((g[i][i]+g[3][3]-2*g[i][3], w)
                   for i,w in enumerate(("00","01","10")))

    def norm2(signs):
        return sum(s*v*x for s,row in zip(signs,g) for v,x in zip(signs,row))/16

    a2 = norm2((1,1,-1,-1))
    b2 = norm2((1,-1,1,-1))
    m2 = norm2((1,-1,-1,1))
    c = Q(1,2)-t
    possible = d2 > 4*r*r
    # Pair and affine thresholds compare squared rational quantities.
    affine = possible and 4*r*r <= t*t*d2
    if c > 0:
        affine = affine and m2 > r*r and r*r <= 4*t*t*m2
    with localcontext() as ctx:
        ctx.prec = 48
        d, a, b, m = (_dec(q).sqrt() for q in (d2, a2, b2, m2))
        gain = linear = None
        limit = _dec(t)*d/2
        if c > 0:
            limit = min(limit, 2*_dec(t)*m)
        if possible:
            # Compute 1/(d-2r) without subtracting nearly equal roots.
            gain = _display(_dec(2*(1-t)/(d2-4*r*r))*(d+2*_dec(r)))
        if affine:
            linear = gain
            if c > 0:
                linear = max(gain, _display(_dec(c/(m2-r*r))*(m+_dec(r))))
        return SeparationBounds(word, _display(d), _display(d/2), possible, gain,
                                _display(a), _display(b), _display(m), linear,
                                _display(limit), (d2,a2,b2,m2), r, t)
