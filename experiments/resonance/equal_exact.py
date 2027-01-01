"""Exact real plus/cross polarization transfer at t=1/sqrt(3).

Use the full quartic Einstein recursion from quartic.py. All wave-symbol
denominators are rational here. Represent a+b sqrt(3) by a pair and
collapse back to Fraction whenever the radical coefficient vanishes.
"""
from fractions import Fraction as Q
from math import sqrt
from itertools import combinations
from check_riemann import crossing
import quartic as q


def field(a, b):
    return Surd(a, b) if b else Q(a)


class Surd:
    __slots__ = ("a", "b")

    def __init__(self, a, b):
        assert isinstance(a, (int, Q)) and isinstance(b, (int, Q)) and b
        self.a, self.b = Q(a), Q(b)

    def __neg__(self):
        return Surd(-self.a, -self.b)

    def __add__(self, z):
        if isinstance(z, Surd):
            return field(self.a + z.a, self.b + z.b)
        if isinstance(z, (int, Q)):
            return Surd(self.a + z, self.b)
        return NotImplemented

    __radd__ = __add__

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, z):
        if isinstance(z, Surd):
            return field(self.a*z.a + 3*self.b*z.b, self.a*z.b + self.b*z.a)
        if isinstance(z, (int, Q)):
            return field(self.a*z, self.b*z)
        return NotImplemented

    __rmul__ = __mul__

    def __truediv__(self, z):
        assert isinstance(z, (int, Q))
        return self * (Q(1)/z)

    def __pow__(self, power):
        assert power == 2
        return self * self

    def __eq__(self, z):
        if isinstance(z, Surd):
            return self.a == z.a and self.b == z.b
        return NotImplemented

    def __repr__(self):
        sign = "-" if self.b < 0 else "+"
        return f"({self.a}{sign}{abs(self.b)}*sqrt(3))"


def legs(cross):
    t = Surd(0, Q(1, 3))
    a, b = Q(2, 3), Q(1, 3)
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    frames = [
        ((Q(1), 1, 0, 0), y, z),
        ((Q(1), -1, 0, 0), y, (0, 0, -1)),
        ((-a, 0, t, b), x, (0, -b/a, t/a)),
        ((-a, 0, -t, b), x, (0, -b/a, -t/a)),
    ]
    waves = []
    for index, (k, e, f) in enumerate(frames, 1):
        n = tuple(e[i-2]*f[i-1] - e[i-1]*f[i-2] for i in range(3))
        assert tuple(k[0]*p for p in n) == k[1:]
        e, f = (0, *e), (0, *f)
        if index in cross:
            h = q.matrix(lambda i, j: e[i]*f[j] + f[i]*e[j])
        else:
            h = q.matrix(lambda i, j: e[i]*e[j] - f[i]*f[j])
        assert q.lorenz(k, h) and q.contract(h, q.FLAT) == 0
        assert q.contract(h, h) == 2
        waves.append((k, h))
    return waves


def transfer(waves):
    k = tuple(map(sum, zip(*(v for v, _ in waves))))
    assert k == (Q(2, 3), 0, 0, Q(2, 3))
    e, r, c = q.symbol(waves)
    m, n = q.secular(k, e, r, c)
    pair = []
    for sign in (-1, 1):
        probe = q.helicity((1, 0, 0), (0, 1, 0), sign)
        value = q.contract(probe, e)
        assert value == -2*q.contract(probe, r)
        assert q.contract(probe, n) == 0
        assert value == q.Z(0, 2*k[0])*q.contract(probe, m)
        pair.append(value)
    assert pair[1] == q.Z(pair[0].a, -pair[0].b)
    return tuple(pair)


def numerical_check(cross, pair):
    """Independent lower-Riemann solver with least squares for the gauge."""
    def approx(z):
        return float(z.a) + sqrt(3)*float(z.b) if isinstance(z, Surd) else float(z)

    # Cross is -i(h+ - h-) at positive frequency, real as a tensor.
    ratios = [-1 if j in cross else 1 for j in range(1, 5)]
    amplitudes = [-1j if j in cross else 1 for j in range(1, 5)]
    residual, slope = crossing(1/sqrt(3), ratios, amplitudes)
    for i, coefficient in enumerate(pair):
        value = complex(approx(coefficient.a), approx(coefficient.b))
        assert abs(residual[i] - value) < 1e-10
        assert abs(slope[i] + .75j*value) < 1e-10


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    q.geometry(legs(()))
    print("t=sqrt(3)/3. Plus=ee-ff, cross=ef+fe. Residual helicities (real, imaginary).")
    table = {}
    for degree in range(5):
        for cross in combinations(range(1, 5), degree):
            a, b = transfer(legs(cross))
            assert all(isinstance(x, (int, Q, Surd)) for x in (a.a, a.b, b.a, b.b))
            # a h+ + b h- = Re(a) plus - Im(a) cross for a real response.
            table[cross] = (a.a, -a.b)
            numerical_check(cross, (a, b))
            print("Cross legs", cross, "h+", a, "h-", b, "plus", a.a, "cross", -a.b)
    assert table[()] == (14, 0)
    assert table[(1,)] == table[(2,)] == (0, Q(41, 3))
    assert table[(3,)] == table[(4,)] == (0, -13)
    assert table[(3, 4)] == (-14, 0)
    print("All 16 rows, both helicities and slopes agree with lower-Riemann solver within 1e-10")
    for slot in range(1, 5):
        flipped = tuple(sorted({3, 4} ^ {slot}))
        assert table[flipped] == (0, -13)
    print("Cross legs 3,4. Secular slope per helicity", q.Z(0, Q(-3, 4)*table[(3, 4)][0]))
    print("Adding d plus on leg 3 gives -14 plus - 13 conjugate(d) cross exactly")
    print("Four independent opposite polarization errors, maximum first-order gain", Q(4*13, 14))
    print("All plus. Secular slope per helicity", q.Z(0, Q(-3, 4)*table[()][0]))

    def polynomial(sign):
        # Incident real ratios (d, d, sign*d, sign*d). Ascending powers of d.
        return tuple(tuple(sum(value[i]*sign**sum(j > 2 for j in subset)
                               for subset, value in table.items() if len(subset) == degree)
                           for degree in range(5)) for i in (0, 1))

    assert polynomial(1) == ((14, 0, Q(80, 3), 0, Q(38, 3)), (0, Q(4, 3), 0, Q(4, 3), 0))
    assert polynomial(-1) == ((14, 0, Q(-248, 3), 0, Q(38, 3)), (0, Q(160, 3), 0, Q(-160, 3), 0))
    slope = sum(abs(table[(j,)][1]) for j in range(1, 5)) / table[()][0]
    assert slope == polynomial(-1)[1][1] / table[()][0] == Q(80, 21)
    print("Shared real cross/plus ratio d gives 2d/(21+19d^2)")
    print("Ratios (d,d,-d,-d) attain the maximum first-order gain", slope)


if __name__ == "__main__":
    main()
