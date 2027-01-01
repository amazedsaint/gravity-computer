"""Exact first single-source contact algebra. Only --numeric needs NumPy/SciPy."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, pi, sqrt

from linear_sign import norm

# The tensor components and their derivatives are polynomials in
# x,b,z and eight radial Taylor coefficients. No floating point is needed.
NAMES = "xbzghjfkGHJ"
ZERO = (0,) * len(NAMES)


class Poly(dict):
    def __add__(self, other):
        out = Poly(self)
        for w, c in aspoly(other).items():
            out[w] = out.get(w, 0) + c
            if not out[w]:
                del out[w]
        return out

    __radd__ = __add__

    def __sub__(self, other):
        return self + other * -1

    def __rsub__(self, other):
        return other + self * -1

    def __neg__(self):
        return self * -1

    def __mul__(self, other):
        out = defaultdict(int)
        for a, c in self.items():
            for b, d in aspoly(other).items():
                out[tuple(i+j for i, j in zip(a, b))] += c*d
        return Poly((w, c) for w, c in out.items() if c)

    __rmul__ = __mul__


def aspoly(x):
    return x if isinstance(x, Poly) else Poly({ZERO: x})


def scale(x, c):
    return [v*c for v in x]


def add(x, y):
    return [s+t for s, t in zip(x, y)]


def cross(x, y):
    return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]


def dot(x, y):
    return sum(s*t for s, t in zip(x, y))


AXES = [[int(i == j) for i in range(3)] for j in range(3)]


def tensor(x, e, g, h, j):
    """Cubic TT operator and its spatial gradient from the radial jets."""
    s, a, v = dot(x, x), dot(e, x), cross(e, x)
    b = add(scale(e, s), scale(x, -a))
    d = add(scale(e, 32*g), scale(b, 48*h))
    field, grad = {}, {}
    for i, m in product(range(3), repeat=2):
        field[i, m] = v[i]*d[m] + v[m]*d[i]
    for l, axis in enumerate(AXES):
        dv = cross(e, axis)
        db = add(scale(e, 2*x[l]), add(scale(x, -e[l]), scale(axis, -a)))
        dd = add(scale(e, 192*x[l]*h), add(scale(db, 48*h), scale(b, 384*x[l]*j)))
        for i, m in product(range(3), repeat=2):
            grad[l, i, m] = dv[i]*d[m]+dv[m]*d[i]+v[i]*dd[m]+v[m]*dd[i]
    return field, grad


def modes():
    x, b, z, g, h, j, f, k, G, H, J = (
        Poly({tuple(int(n == name) for n in NAMES): 1}) for name in NAMES)
    pos = [x+b, x-b, z]

    def make(e):
        field, a = tensor(pos, e, g, h, j)
        velocity, _ = tensor(pos, e, f, k, 0)
        gamma = {(l, i, m): (a[i, m, l]+a[m, i, l]-a[l, i, m])*Q(1, 2)
                 for i, m, l in product(range(3), repeat=3)}
        return field, gamma, velocity

    def mode(e, r, n):
        return tuple({i: (a[i]-b[i])*Q(1, n) for i in a}
                     for a, b in zip(make(e), make(r)))

    # Remove the common -2/sqrt(3) from each launch. Axes for R are
    # unnormalized, so their quadratic difference is divided by two.
    d = mode(AXES[0], AXES[1], 1)
    r = mode([0, 1, -1], [0, 1, 1], 2)
    detector = tensor([x+b-Q(3, 2), x-b-Q(3, 2), z], AXES[2], G, H, J)
    return d, r, detector


def terms():
    """Azimuthal mean of the synchronous contraction before front expansion."""
    (a, ag, av), (b, bg, bv), (d, dg) = modes()
    value = 0
    for i, m, l in product(range(3), repeat=3):
        value -= d[i, m]*av[i, l]*bv[l, m]
        for k in range(3):
            value += dg[k, i, m]*(a[k, l]*bg[l, i, m]+b[k, l]*ag[l, i, m])
            value -= 2*d[i, m]*ag[k, m, l]*bg[l, i, k]
    out = defaultdict(int)
    for (i, m, n, *w), coef in value.items():
        if m % 2 or n % 2:
            continue
        h, k = m//2, n//2
        moment = Q(factorial(m)*factorial(n),
                   2**h*4**(h+k)*factorial(h)*factorial(k)*factorial(h+k))
        word = "".join(ch*e for ch, e in zip(NAMES[3:], w))
        out[word, i, h+k] += coef*moment
    return {key: c for key, c in out.items() if c}


# Rows give the word, power of P, coefficient, powers of x and (2x-3).
LEADING = [("gjJ", 1, -14155776, 3, 3), ("hhJ", 1, 10616832, 3, 3),
           ("hhH", 0, 1769472, 4, 3), ("ghJ", 0, -1179648, 3, 4),
           ("ffH", 0, 24576, 2, 3)]
ORDERS = dict(zip("ghjfkGHJ", (2, 3, 4, 2, 3, 2, 3, 4)))


def degree(ch):
    return (11 if ch in "ghj" else 10) - ORDERS[ch]


def compare_frames(full):
    """Compare all coefficients after rotating the independent angular calculation."""
    from self_certificate import angular_average

    transformed = defaultdict(int)
    for (i, m, r, *w), coeff in angular_average().items():
        # The local longitudinal coordinate is sqrt(2) x. The separation
        # is 3/sqrt(2). The other calculation retains an extra 2 sqrt(2).
        assert (i-r-3) % 2 == 0
        word = "".join(ch*e for ch, e in zip(NAMES[3:], w))
        transformed[word, i, m] += coeff*3**r*Q(2)**((i-r-3)//2)
    assert transformed == full
    print(f"Rotated frame agrees on all {len(full)} coefficients.")


def check(cross_check=False):
    actual = {}
    full = terms()
    if cross_check:
        compare_frames(full)
    for (word, i, m), coeff in full.items():
        power = m + sum(map(degree, word))
        assert power >= 23
        if power == 23:
            actual[word, i, m] = coeff
    expected = {}
    total = Q(0)
    for word, m, coeff, k, l in LEADING:
        for i in range(l+1):
            expected[word, k+i, m] = coeff*comb(l, i)*2**i*(-3)**(l-i)
        # Substitute x=A/sqrt(2), 2x-3=-sqrt(2) B, P/delta=2AB(1-u-v)/d.
        # Remove sqrt(2), the common radial prefactors and A^-4 B^-1.
        assert (l+m-k-1) % 2 == 0
        c = coeff*(-1)**l*Q(2)**((l+m-k-1)//2)*Q(2, 3)**m
        a, b, u, v = k+m, l+m, 0, 0
        for ch in word:
            n, e = ORDERS[ch], degree(ch)
            c *= Q((-1)**n*comb(n+e, n)*(1 if n+e == 11 else 11), 2**n)
            if ch.isupper():
                b -= n+1
                v += e
            else:
                a -= n+1
                u += e
        assert (a, b) == (-4, -1)
        print(f"{word}: {c} u^{u} v^{v} (1-u-v)^{m}")
        total += c*Q(factorial(u)*factorial(v)*factorial(m), factorial(u+v+m+2))
    assert expected == actual and total == Q(696960, 437)
    print(f"{len(full)} nonzero averaged terms, minimum degree 23. Triangle integral {total}.")
    return total


def numerical(total):
    import ctypes as ct
    import numpy as np
    from quadratic_check import library, rule
    vec = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
    integrate = library().triangle
    integrate.argtypes = [ct.c_int, ct.c_double, vec, vec]
    integrate.restype = ct.c_double
    width, d = 7/8, sqrt(4.5)
    t0 = d-1-width
    limit = (float(total)*sqrt(2)*(2**11/31680)**3*width**(-7)*(4/3)
             *2/d*(1-(1+t0)**(-2))/2/(width*float(norm())))
    print(f"Predicted limit {limit:.11g}")
    print("n delta s s/delta^25")
    for n in (12, 18):
        for delta in (5/8-t0, .1, .01, .001, .0001, .00001, .000001):
            s = integrate(n, delta, *rule(n))/(width*pi*float(norm()))
            scaled = s/delta**25
            print(f"{n} {delta:.10g} {s:.11g} {scaled:.10g}")
            if delta == 5/8-t0:
                assert 4.6074e-11 < s < 4.6075e-11
        assert abs(scaled/limit - 1) < 1.e-5


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numeric", action="store_true")
    parser.add_argument("--cross-check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled")
    result = check(args.cross_check)
    if args.numeric:
        numerical(result)
