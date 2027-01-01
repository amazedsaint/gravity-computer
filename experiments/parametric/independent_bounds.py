"""Verify both optical switches by a scalar comparison on reciprocal amplitude.

Python standard library only. No solver, derivative formulas, tabulated bounds
or interval routines from the other certificate are used. See IndependentBounds.md.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import isqrt

# Endpoints are signed integers scaled by 2**(-64). Python integer division and
# right shift round toward minus infinity, so -floor(-x) rounds upward.
BITS = 64
UNIT = 1 << BITS


@dataclass(frozen=True)
class Box:
    l: int
    h: int

    def __post_init__(self):
        assert type(self.l) is int and type(self.h) is int and self.l <= self.h

    def __neg__(self):
        return Box(-self.h, -self.l)

    def __add__(self, b):
        b = num(b)
        return Box(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-num(b))

    def __rsub__(self, a):
        return num(a) + (-self)

    def __mul__(self, b):
        b = num(b)
        p = self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h
        return Box(min(p) >> BITS, -((-max(p)) >> BITS))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = num(b)
        assert b.l > 0
        return self * Box(UNIT**2 // b.h, -((-UNIT**2)//b.l))

    def __rtruediv__(self, a):
        return num(a) / self

    def root(self):
        assert self.l >= 0
        return Box(isqrt(self.l*UNIT), isqrt(self.h*UNIT)+1)

    def square(self):
        low = 0 if self.l <= 0 <= self.h else min(self.l**2, self.h**2)
        return Box(low >> BITS, -((-max(self.l**2, self.h**2)) >> BITS))

    def abs_bound(self):
        return Box(0, max(-self.l, self.h))

    def contains(self, x):
        return self.l <= x.l <= x.h <= self.h

    def cut(self):
        m = (self.l+self.h)//2
        assert self.l < m < self.h
        return Box(self.l, m), Box(m, self.h)


def num(x):
    if isinstance(x, Box):
        return x
    assert type(x) in (int, str)
    f = Fraction(x)*UNIT
    return Box(f.__floor__(), f.__ceil__())


def span(a, b):
    return Box(num(a).l, num(b).h)


def pm(s):
    x = num(s).h
    return Box(-x, x)


def exponential(x):
    """(1+x/n)**n <= exp(x) <= (1-x/n)**(-n) by log(1+y) <= y."""
    assert 0 <= x.l <= x.h < 4*UNIT
    power = 30
    k = x.l >> power
    m = -((-x.h) >> power)
    lo, hi = UNIT+k, -((-UNIT**2)//(UNIT-m))
    for _ in range(power):
        lo, hi = (lo*lo) >> BITS, -((-hi*hi) >> BITS)
    return Box(lo, hi)


def asinh(x):
    """2 atanh(w), w = x/(sqrt(1+x^2)+1), with a geometric tail."""
    w = x/((1+x.square()).root()+1)
    assert 0 < w.l <= w.h < UNIT
    a = w.square()
    total, term = num(0), w
    for k in range(1, 160, 2):
        total += term/k
        term *= a
    return 2*(total + span(0, term/(161*(1-a))))


SQ2, SQ3 = num(2).root(), num(3).root()
PAD = pm(".001")
ONE_PERCENT = 1 + pm(".01")


def supplies():
    """Enclose exact and rounded setpoints, including real errors."""
    def f(lam):
        return 1-lam.square()-2*lam*asinh(lam)/(1+lam.square()).root()

    lo, hi = num(".61934595"), num(".61934596")
    assert f(lo).l > 0 and f(hi).h < 0
    lam = span(lo, hi)  # f strictly decreases on (0, infinity).
    a = SQ2/3
    exact = (
        (num(0), SQ3*asinh(1/SQ2)),
        (lam*a, 2*asinh(lam)/(a*(1+lam.square()).root())),
        (num(4)/3, asinh(num(8).root())/SQ2))
    rounded = (("0", "1.140519"), (".291962", "2.111266"), ("1.333333", "1.246450"))

    def expanded(target, check):
        nominal = num(target)
        envelope = nominal*(1+pm(".00001"))
        assert envelope.contains(check)
        return envelope*ONE_PERCENT if target != "0" else PAD

    three = [tuple(expanded(t, v) for t, v in zip(ts, vs, strict=True))
             for ts, vs in zip(rounded, exact, strict=True)]
    two = [(num(b)*ONE_PERCENT, num(t)*ONE_PERCENT) for b, t in
           (("2.75", ".65"), ("1.33", "1.21"))]
    return two, three


def propagate(x, B, t, y):
    """x+iy and B+iq are incident fields with q in PAD."""
    # Q = |s(0)|/|s| satisfies Q'' = E² Q - 3 V² Q^5. At entry,
    # U+iV is the harmonic multiplied by exp(-2i arg s(0)).
    assert x.l > 0 and t.l > 0
    a2 = x.square() + y.square()
    a = a2.root()
    power = a2 + B.square() + PAD.square()
    energy = power.root()
    h = y/x
    hh = h.square()

    U = B*(1 - 2*hh/(1+hh)) + PAD*(2*h/(1+hh))
    V = PAD - 2*B*h/(1+hh)  # |q(1-h²)/(1+h²)| <= .001

    # Q0 = d exp(Ez) + (1-d) exp(-Ez). Both identities for d hold.
    first = (1-U/energy)/2
    second = (a2+V.square())/(2*energy*(energy+U))
    d = Box(max(0, first.l, second.l), min(UNIT, first.h, second.h))
    e = exponential(energy*t)
    q0 = d*e + (1-d)/e

    # Q0 - Q is nonnegative and convex. M bounds Q0 on [0,t].
    m = Box(UNIT, max(UNIT, q0.h))
    force = 3*V.square()*m.square().square()*m
    diff = force*((e+1/e)/2-1)/power

    # Power independently gives a/Q <= E.
    rlo = (a/q0).l
    rhi = energy.h
    if q0.l > diff.h:
        # Bound Q'(t) as well. Recover r from both a/Q and power.
        q = Box(q0.l-diff.h, q0.h)
        rhi = min(rhi, (a/q).h)
        slope = energy*(d*e-(1-d)/e)
        span_d = force*(e-1/e)/(2*energy)
        delta = (slope-span(0, span_d))/q
        r2 = power-delta.square()-(V*q.square()).square()
        radial = Box(max(0, r2.l), r2.h).root()
        rlo, rhi = max(rlo, radial.l), min(rhi, radial.h)

    # I0 = integral Q0². Integrate the secant bound diff*z/t on Q0-Q.
    u = e.square()
    i0 = (d.square()*(u-1) + (1-d).square()*(1-1/u))/(2*energy) + 2*t*d*(1-d)
    integral = Box(max(0, (i0-t*m*diff).l), i0.h)

    # theta = atan(h) + V I. Keep the h factor common to both terms.
    atan_ratio = span(1-hh/3, 1)  # atan(h)/h continued at h=0
    v = atan_ratio - 2*B*integral/(1+hh)
    phase = (h*v + PAD*integral).abs_bound()
    r = Box(rlo, rhi)
    return r*(1-phase.square()/2), pm(r*phase)


def cover(name, xs, y, supply, gain, goal, imag):
    """Bisect closed boxes until the forwarded rectangle fits the next stage."""
    count = 0
    low, high, bound = goal.h, goal.l, 0
    todo = [(x, *supply) for x in xs]
    while todo:
        x, B, t = todo.pop()
        real, error = propagate(x, B, t, y)
        out = real*gain + PAD
        noise = error*gain + PAD
        assert noise.l == -noise.h
        if goal.contains(out) and imag.contains(noise):
            low = min(low, out.l)
            high = max(high, out.h)
            bound = max(bound, noise.h)
            count += 1
        else:
            # Efficiency heuristic only. Both children include the split point.
            box = [x, B, t]
            sizes = [(v.h-v.l)*UNIT // max(UNIT//4, v.l) for v in box]
            j = max(range(3), key=sizes.__getitem__)
            assert box[j].h-box[j].l > UNIT//10**8, (name, box, out, noise)
            for sub in box[j].cut():
                todo.append(tuple(box[:j] + [sub] + box[j+1:]))
    assert count > 0 and low <= high and bound > 0
    result = Box(low, high), Box(-bound, bound)
    # Outward bounds in millionths, independent of decimal formatting.
    digits = 10**6
    print(name, count, low*digits//UNIT, -((-high*digits)//UNIT), -((-bound*digits)//UNIT))
    return result


def finish(result, real, imaginary, total):
    x, y = result
    # Compare to the inner endpoints of dyadic enclosures of the limits.
    assert (x-1).abs_bound().h < num(real).l < num(".1").l
    assert y.abs_bound().h < num(imaginary).l < num(".01").l
    assert ((x-1).square()+y.square()).h < num(total).square().l
    print("Both children have errors below", real, "real,", imaginary, "imaginary,", total, "complex.")


def edges():
    # Common smooth finite support, pointwise bounds on the two tapers.
    # Here .001 is a complex magnitude at each injection.
    inj = num(".001")
    peak = (2*num(4)+num("1.02"))/SQ3 + inj
    for pump, gain in zip((".002", ".30", "1.35"), (1, 1, 1/SQ2), strict=True):
        peak = (peak.square() + num(pump).square()).root()*gain + inj
    assert peak.h < num("3.814").l < num(4).l
    for ratio, limit in [(12500, ".049"), (6800, ".064")]:
        assert (num(".020").square()+num(25)/ratio).h < num(limit).square().l
        print("Three stages with total taper fraction 1/", ratio,
              " of plateau or less give relative L2 error below ", limit, ".", sep="")


def main():
    two, three = supplies()
    # Fold the required sign into the signal. Seed magnitudes are 1/sqrt(3)
    # and 3/sqrt(3) with independent real and imaginary deviations.
    xerr = pm(".1")*2 + pm(".01")
    xs = [(k+xerr)/SQ3 + PAD for k in (1, 3)]
    y = (2*pm(".01")+PAD)/SQ3 + PAD
    print("Section, accepted boxes, forwarded real lower, real upper, imaginary magnitude")
    print("Field bounds rounded outward in millionths")

    x1, y1 = cover("two.1", xs, y, two[0], num(".22"), span(".465", ".63"), pm(".0045"))
    result = cover("two.2", [x1], y1, two[1], 1/SQ2, 1+pm(".023"), pm(".0032"))
    finish(result, ".023", ".0032", ".024")

    x1, y1 = cover("three.1", xs, y, three[0], 1, span(".390", ".555"), pm(".015"))
    x2, y2 = cover("three.2", [x1], y1, three[1], 1, span(".45", ".483"), pm(".0048"))
    result = cover("three.3", [x2], y2, three[2], 1/SQ2, 1+pm(".019"), pm(".003"))
    finish(result, ".019", ".003", ".020")
    edges()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    main()
