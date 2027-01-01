"""Four-terminal implementation of the leading scalar occupation update.

Inputs are embedded scalar readings after their initial lift cutoffs.
No bridge, mask, motion of the spectrum, or nonlinear tensor remainder is
inferred. See docs/Arms.md for routing, hypotheses and error bounds.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from math import isfinite
from numbers import Integral, Rational

LEVEL = {"U": 0, "V": 0, "W": 0, "P": 1, "N": 1, "T": 2, "S": 3, "L": 4, "R": 4}


def broadcast(z):
    """One scalar or immutable spectrum fanned out to four terminal slots."""
    return (z,) * 4


def _promote(z):
    if isinstance(z, Integral):
        return int(z)
    if isinstance(z, (float, complex)) and not (isfinite(z.real) and isfinite(z.imag)):
        raise ValueError("nonfinite scalar")
    if getattr(getattr(z, "dtype", None), "kind", "") in ("i", "u", "b"):
        return z.astype(float)
    return z


def quartet(a, b, c, d):
    """Embedded leading gate. Only the final two slots are conjugated."""
    a, b, c, d = map(_promote, (a, b, c, d))
    return _promote((a*b) * (c*d).conjugate())


@dataclass(frozen=True)
class Step:
    states: tuple
    positive: object
    negative: object
    inner: object
    fourth: object
    sixteenth: object
    output: object

    @property
    def destinations(self):
        return broadcast(self.output), broadcast(self.output)


def compile_step(x, y, reference):
    """Trace the ideal path sums on three quartets, before C and K."""
    u, v, w = quartet(*x), quartet(*y), quartet(*reference)
    positive = quartet(w, w, w, w)
    negative = quartet(u, v, w, w)
    inner = positive - negative
    t = quartet(inner, inner, inner, inner)
    s = quartet(t, t, t, t)
    numerator = 4*t - s
    out = Q(numerator, 3) if isinstance(numerator, Rational) else numerator/3
    return Step((u, v, w), positive, negative, inner, t, s, _promote(out))


def aligned(x, y, reference):
    """Each argument supplies a common scalar to all four of its terminals."""
    return compile_step(broadcast(x), broadcast(y), broadcast(reference)).output


@dataclass(frozen=True)
class Path:
    source: str
    dest: str
    terminal: int
    mode: int
    weight: Q


@lru_cache(maxsize=8, typed=True)
def paths(m=1):
    """Logical summands for m final delay terms. Both indices start at zero."""
    if type(m) is not int or m < 1:
        raise ValueError("provide a positive integer number of delay terms")
    rows = []
    for dest, sources in (("P", "WWWW"), ("N", "UVWW")):
        rows.extend(Path(src, dest, j, 0, Q(1)) for j, src in enumerate(sources))
    for j in range(4):
        rows.append(Path("P", "T", j, 0, Q(1)))
        rows.append(Path("N", "T", j, 0, Q(-1)))
    rows.extend(Path("T", "S", j, 0, Q(1)) for j in range(4))
    for dest in ("L", "R"):
        for j in range(4):
            for k in range(m):
                rows.append(Path("T", dest, j, k, Q(4, 3)))
                rows.append(Path("S", dest, j, k, Q(-1, 3)))
    return tuple(rows)


def route(x, y, reference, *, terms=(1,), errors=None):
    """Apply the path list to one spectral sample. Return two quartets.

    terms[k] includes the Fourier coefficient and its delay phase here.
    errors[i] changes the path with index i in paths(len(terms)) by the
    relative multiplier 1 + errors[i]. The final convolution is external.
    """
    terms = tuple(_promote(t) for t in terms)
    wires = paths(len(terms))
    if errors is None:
        errors = (0,)*len(wires)
    if len(errors) != len(wires):
        raise ValueError("expected one relative error per path")
    state = {"U": quartet(*x), "V": quartet(*y), "W": quartet(*reference)}
    recv = {name: [0]*4 for name in ("P", "N", "T", "S", "L", "R")}
    for path, e in zip(wires, errors):
        src = path.source
        if src not in state:
            state[src] = quartet(*recv[src])
        factor = terms[path.mode] if LEVEL[path.dest] == 4 else 1
        value = state[src] * path.weight * factor * (1 + _promote(e))
        row = recv[path.dest]
        row[path.terminal] = _promote(row[path.terminal]+value)
    return tuple(recv["L"]), tuple(recv["R"])


@dataclass(frozen=True)
class ArmBound:
    empty: Q
    occupied: Q

    @property
    def worst(self):
        return max(self.empty, self.occupied)


def arm_bound(gamma=Q(1, 2500)):
    """Exact upper bounds, independent 4% data and 0.1% reference arm errors.

    One final term equal to unity. Each of 36 scalar path weights can
    independently incur a complex relative error of norm at most gamma.
    """
    if not isinstance(gamma, Rational):
        raise TypeError("supply a rational gain-error radius")
    if not 0 <= gamma <= Q(1, 1000):
        raise ValueError("gain-error radius outside [0,.001]")
    a, b, g = Q(26, 25), Q(1001, 1000), 1+Q(gamma)
    h = b**8 * (b**8+a**8-2)
    e = h + (g**5-1)*(b**16 + a**8*b**8)
    empty = g*(4*e**4 + g**4*e**16)/3
    m = b**16 + (a-1)**4*a**4*b**8
    nominal = max(1-(4*z**4-z**16)/3 for z in (2-m, m))
    occupied = nominal + (4*(g**21-1)*m**4 + (g**85-1)*m**16)/3
    return ArmBound(empty, occupied)
