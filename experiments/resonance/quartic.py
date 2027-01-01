"""Exact quartic vacuum symbol in a flat frame, with signed external legs.

A bit mask indexes a monomial in four commuting square-zero variables.
All operations take place in the Gaussian rational field. The coefficient
of a plane wave is stored without its exponential. Gamma is stored without
its common factor i, so products of two connection coefficients change sign.
"""
from fractions import Fraction as Q
from itertools import permutations

D = range(4)
ETA = (-1, 1, 1, 1)


class Z:
    """Gaussian rational with division by a real rational only."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = a, b

    def __eq__(self, z):
        if isinstance(z, Z):
            return self.a == z.a and self.b == z.b
        return self.a == z and not self.b

    def __add__(self, z):
        if isinstance(z, Z):
            return Z(self.a + z.a, self.b + z.b)
        return Z(self.a + z, self.b)

    __radd__ = __add__

    def __neg__(self):
        return Z(-self.a, -self.b)

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return (-self) + z

    def __mul__(self, z):
        if isinstance(z, Z):
            return Z(self.a*z.a - self.b*z.b, self.b*z.a + self.a*z.b)
        return Z(self.a*z, self.b*z)

    __rmul__ = __mul__

    def __truediv__(self, x):
        return self * (Q(1) / x)

    def __repr__(self):
        return f"({self.a}, {self.b})"


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in D) for i in D)


def tensor(entry):
    return tuple(matrix(lambda i, j: entry(r, i, j)) for r in D)


FLAT = matrix(lambda i, j: ETA[i] if i == j else 0)
ZERO = matrix(lambda i, j: 0)


def square(k):
    return sum(ETA[j]*k[j]**2 for j in D)


def contract(h, v):
    return sum(ETA[i]*ETA[j]*h[i][j]*v[i][j] for i in D for j in D)


def lorenz(k, h):
    trace = contract(h, FLAT)
    return all(2*sum(ETA[i]*k[i]*h[i][j] for i in D) == k[j]*trace for j in D)


def helicity(e, f, sign):
    """Orthogonal screen e,f with e cross f along the unsigned spatial covector."""
    m = (Z(),) + tuple(Z(a, sign*b) for a, b in zip(e, f))
    return matrix(lambda i, j: m[i]*m[j]/2)


def setup(t=Q(1, 2), scale=1):
    """Four signed input waves and a fifth leg testing the desired outgoing TT."""
    t, scale = Q(t), Q(scale)
    assert 0 < t < 1 and scale > 0
    a, b = (1+t*t)/2, (1-t*t)/2
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    vectors = [
        (1, 1, 0, 0), (1, -1, 0, 0),
        (-a, 0, t, b), (-a, 0, -t, b), (-2*b, 0, 0, -2*b)]
    screens = [
        (y, z), (y, (0, 0, -1)),
        (x, (0, -b/a, t/a)), (x, (0, -b/a, -t/a)), (x, y)]
    legs = []
    for v, (e, f) in zip(vectors, screens):
        k = tuple(scale*w for w in v)
        assert square(k) == 0
        n = tuple(e[j-2]*f[j-1] - e[j-1]*f[j-2] for j in range(3))
        assert tuple(k[0]*u for u in n) == k[1:]
        h = helicity(e, f, 1 if k[0] > 0 else -1)
        assert lorenz(k, h) and contract(h, FLAT) == 0 and contract(h, h) == 0
        assert contract(h, helicity(e, f, -1 if k[0] > 0 else 1)) == 1
        legs.append((k, h))
    assert all(sum(k[i] for k, h in legs) == 0 for i in D)
    return legs


def proper(s):
    """All nonempty proper submasks of s."""
    a = (s-1) & s
    while a:
        yield a
        a = (a-1) & s


def inverse_coefficient(s, h, inv):
    # Solve g g^{-1}=I, using only lower coefficients of the inverse.
    terms = [(h[a], inv[s ^ a]) for a in (s, *proper(s))]
    return matrix(lambda i, j: -ETA[i]*sum(g[i][k]*u[k][j]
                                            for g, u in terms for k in D))


def first_kind(k, h):
    return tensor(lambda r, i, j: Q(1, 2)*(k[i]*h[r][j] + k[j]*h[r][i] - k[r]*h[i][j]))


def residual(s, k, inv, lower, gamma, *, compatible=lambda a, b: a == b):
    """Compute the connection, full Ricci, gauge vector and normalized residual."""
    terms = [(inv[s ^ a], lower[a]) for a in (s, *proper(s))]
    upper = tensor(lambda r, i, j: sum(u[r][l]*g[l][i][j]
                                       for u, g in terms for l in D))
    c = tuple(sum(u[i][j]*g[r][i][j] for u, g in terms for i in D for j in D) for r in D)
    pairs = [(gamma[a], gamma[s ^ a]) for a in proper(s)]

    def ricci(i, j):
        linear = sum(k[j]*upper[r][i][r] - k[r]*upper[r][i][j] for r in D)
        quad = sum(g[r][j][l]*p[l][i][r] - g[r][r][l]*p[l][i][j]
                   for g, p in pairs for r in D for l in D)
        return linear + quad

    r = matrix(ricci)
    e = matrix(lambda i, j: -2*r[i][j] - k[i]*c[j] - k[j]*c[i])
    assert all(compatible(r[i][j], r[j][i]) for i in D for j in D)
    return upper, r, c, e


def symbol(legs):
    """Return the mixed residual, Ricci and gauge on three or four legs."""
    n = len(legs)
    assert n in (3, 4)
    h = {1 << i: v for i, (k, v) in enumerate(legs)}
    inv, lower, gamma = {0: FLAT}, {}, {}
    for s in range(1, 1 << n):
        k = tuple(sum(p[j] for i, (p, _) in enumerate(legs) if s & (1 << i)) for j in D)
        q = square(k)
        degree = s.bit_count()
        assert (q == 0) == (degree in (1, n))
        if degree > 1:
            lower[s] = first_kind(k, ZERO)
            _, r, c, e = residual(s, k, inv, lower, gamma)
            if degree == n:
                assert any(k) and lorenz(k, e) and lorenz(k, r)
                return e, r, c
            h[s] = matrix(lambda i, j: e[i][j]/q)
        lower[s] = first_kind(k, h[s])
        gamma[s], r, c, e = residual(s, k, inv, lower, gamma)
        assert r == ZERO and c == (0,)*4 and e == ZERO
        inv[s] = inverse_coefficient(s, h, inv)
    raise ArithmeticError("missing output")


def project(legs, omitted=4):
    e, r, _ = symbol(legs[:omitted]+legs[omitted+1:])
    v = legs[omitted][1]
    value = contract(v, e)
    assert value == -2*contract(v, r)
    return value


def determinant(rows):
    value = 0
    for p in permutations(D):
        a = (-1)**sum(p[i] > p[j] for i in D for j in D if i < j)
        for i in D:
            a *= rows[i][p[i]]
        value += a
    return value


def geometry(legs):
    rows = [k for k, _ in legs[:4]]
    assert determinant(rows)
    print("Signed input determinant", determinant(rows))
    for degree in (2, 3):
        sums = [square(tuple(sum(rows[i][j] for i in D if s & (1 << i)) for j in D))
                for s in range(1, 15) if s.bit_count() == degree]
        print("Squared norms, order", degree, *(str(v) for v in sums))


def secular(k, e, r, c):
    """Solve the resonant order with a secular term T M and gauge correction N.

    The resulting field is local and formal. We do not impose retarded or
    boundary conditions. No homogeneous radiative mode is added.
    """
    ii = Z(0, 1)
    time = (1, 0, 0, 0)

    def constraint(w, v):
        tr = contract(v, FLAT)
        return tuple(sum(ETA[i]*w[i]*v[i][j] for i in D) - w[j]*tr/2 for j in D)

    m = matrix(lambda i, j: -ii*e[i][j]/(2*k[0]))
    assert lorenz(k, m)
    b = tuple(ii*u - v for u, v in zip(constraint(time, m), c))
    u = (-Q(1)/k[0], 0, 0, 0)
    kb = sum(ETA[i]*k[i]*b[i] for i in D)
    p = matrix(lambda i, j: u[i]*b[j] + b[i]*u[j] - kb*u[i]*u[j])
    tr = contract(p, FLAT)
    n = matrix(lambda i, j: p[i][j] - FLAT[i][j]*tr/2)
    assert constraint(k, n) == b

    # Independently apply the unreduced linear Ricci operator. Each scalar
    # coefficient is affine in time, so two time samples imply identity.
    for tau in (0, 1):
        h = matrix(lambda i, j: n[i][j] + tau*m[i][j])
        gauge = tuple(ii*(v+w)+x for v, w, x in zip(c, constraint(k, h),
                                                     constraint(time, m)))
        assert gauge == (0,)*4

        def dd(a, b, i, j):
            return (ii*(time[a]*k[b] + time[b]*k[a])*m[i][j]
                    - k[a]*k[b]*h[i][j])

        def twice_ricci(i, j):
            return sum(ETA[l]*(dd(l, i, l, j) + dd(l, j, l, i)
                               - dd(l, l, i, j) - dd(i, j, l, l)) for l in D)

        assert matrix(lambda i, j: 2*r[i][j] + twice_ricci(i, j)) == ZERO
    return m, n


def pair(t):
    legs = setup(t)
    k = tuple(-v for v in legs[-1][0])
    e, r, c = symbol(legs[:4])
    m, n = secular(k, e, r, c)
    tests = (legs[-1][1], helicity((1, 0, 0), (0, 1, 0), 1))
    for v in tests:
        assert contract(v, n) == 0
        assert contract(v, e) == -2*contract(v, r) == Z(0, 2*k[0])*contract(v, m)
    return tuple(contract(v, e) for v in tests)


def conjugate(h):
    return matrix(lambda i, j: Z(h[i][j].a, -h[i][j].b))


def polarization(legs):
    """Compute all 16 multilinear coefficients for both output helicities."""
    raw = [[], []]
    test = legs[4][1]
    for mask in range(16):
        inputs = [(k, conjugate(h) if mask & (1 << i) else h)
                  for i, (k, h) in enumerate(legs[:4])]
        e, r, c = symbol(inputs)
        m, n = secular(tuple(-v for v in legs[4][0]), e, r, c)
        for row, probe in zip(raw, (test, conjugate(test))):
            value = contract(e, probe)
            assert contract(n, probe) == 0 and Z(0, Q(3, 2))*contract(m, probe) == value
            row.append(value*Q(75, 1024))
    print("Helicity coefficients divided by 1024/75. Arms flipped, P, Q")
    for mask, (p, q) in enumerate(zip(*raw)):
        arms = "".join(str(i+1) for i in D if mask & (1 << i))
        print(arms or "-", p, q)
    # The helicity switch on all four inputs conjugates the outgoing pair.
    for mask, q in enumerate(raw[1]):
        p = raw[0][15 ^ mask]
        assert q == Z(p.a, -p.b)

    a, b, c, j = Q(81, 2048), -Q(527, 16384), Q(1, 256), Q(625, 16384)
    # The common-real-ratio substitution and the absolute coefficient sums.
    for row, expected, envelope in ((raw[0], (1, a, b, a, c), (1, a, j, a, c)),
                                   (raw[1], (c, a, b, a, 1), (c, a, j, a, 1))):
        for degree in range(5):
            terms = [z for m, z in enumerate(row) if m.bit_count() == degree]
            assert sum(terms) == expected[degree]
            moduli = []
            for z in terms:
                modulus = abs(z.a) if not z.b else j/4
                assert modulus**2 == z.a**2 + z.b**2
                moduli.append(modulus)
            assert sum(moduli) == envelope[degree]

    d = Q(1, 200)
    e = a*d + j*d**2 + a*d**3 + c*d**4
    g = c + a*d + j*d**2 + a*d**3 + d**4
    derivative = a + 2*j*d + 3*a*d**2 + 4*d**3
    assert e < Q(199, 10**6)
    assert g/(1-e) < Q(4106, 10**6) < d
    assert derivative*(1+d)/(1-e) < Q(41, 1000)
    print("Ratio radius 1/200. Desired error < 199/10^6, ratio < 4106/10^6, Lipschitz < 41/1000")

    # Polynomial coefficient comparison in ascending order.
    difference = [16384*(u-v) for u, v in zip((c, a, b, a, 1, 0), (0, 1, a, b, a, c))]
    poly = [64, -15672, -16847, -15672, 64]
    assert difference == [u-v for u, v in zip(poly+[0], [0]+poly)]
    lo, hi = Q(4065878172545, 10**15), Q(4065878172546, 10**15)
    assert 0 < lo < hi < d
    assert sum(v*lo**i for i, v in enumerate(poly)) > 0
    assert sum(v*hi**i for i, v in enumerate(poly)) < 0
    # Enclose the desired scalar without assuming monotonicity of P.
    low = Q(1024, 75)*(1+a*lo+b*hi**2+a*lo**3+c*lo**4)
    high = Q(1024, 75)*(1+a*hi+b*lo**2+a*hi**3+c*hi**4)
    assert Q(13655521683832, 10**12) < low < high < Q(13655521683833, 10**12)
    print("Fixed ratio in (0.004065878172545, 0.004065878172546)")
    print("Fixed-line coefficient in (13.655521683832, 13.655521683833)")


def run():
    if not __debug__:
        raise SystemExit("Run without -O so all exact checks are active")
    legs = setup()
    geometry(legs)
    plus, minus = pair(Q(1, 2))
    assert (plus, minus) == (Q(1024, 75), Q(4, 75))
    print("Residual helicities (real, imaginary)", plus, minus)
    print("Secular slopes (real, imaginary)", plus*Z(0, Q(-2, 3)), minus*Z(0, Q(-2, 3)))
    for j in range(5):
        assert project(legs, j) == plus
    print("Five choices of outgoing leg give the same contraction")
    # Perturb one representative by a linear gauge and try pure gauge alone.
    k, h = legs[0]
    w = (2, -3, 1, 5)
    gauge = matrix(lambda i, j: k[i]*w[j] + k[j]*w[i])
    shifted = matrix(lambda i, j: h[i][j]+gauge[i][j])
    assert project([(k, shifted)] + legs[1:]) == plus
    assert project([(k, gauge)] + legs[1:]) == 0
    assert project(setup(scale=3)) == 9*plus
    print("Gauge shift, pure gauge and threefold frequency scaling passed")

    polarization(legs)

    # Clearing t²(1+t²)^6(1−t²) gives degree at most 28. See docs/Resonance.md.
    for j in range(1, 30):
        t = Q(j, 30)
        a, b = pair(t)
        den = t**2*(1+t**2)**6*(1-t**2)
        assert a*den == 16*t**2*(1+t**2)**4
        assert b*den == 16*t**10*(1+t**2)**4
    print("29 distinct rational points, both helicities and all mixed Ricci and gauge terms passed")
    print("A = 16/((1-t^2)(1+t^2)^2), B = t^8 A")


if __name__ == "__main__":
    run()
