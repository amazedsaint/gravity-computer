"""Exact checks for docs/Scaling.md. All integrals are divided by pi.

Only standard Python is needed. The angular basis is P_0, P_2, and each
radial polynomial is a dictionary keyed by the integer power of r.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, pi


def add(*terms):
    result = {}
    for p in terms:
        for n, c in p.items():
            result[n] = result.get(n, 0) + c
    return {n: c for n, c in result.items() if c}


def scale(p, s):
    return {n: s*c for n, c in p.items() if c}


def lap(p, ell=0):
    """Radial coefficient after the Laplacian of p(r) P_ell(cos(theta))."""
    return add({n-2: (n*(n+1)-ell*(ell+1))*c for n, c in p.items()})


def inner(p, q, ell=0):
    """Unit-ball integral of p q P_ell^2, divided by pi."""
    return Q(4, 2*ell+1)*sum(a*b/(i+j+3) for i, a in p.items()
                            for j, b in q.items())


def check_conformal():
    """Check all gradient and symmetric tensor basis pairs over the integers."""
    axes = range(3)
    for a in axes:
        # u = grad(log sigma) is basis vector a.
        def gamma(m, k, j):
            return (m == k)*(a == j) + (m == j)*(a == k) - (k == j)*(a == m)

        for b, c in combinations_with_replacement(axes, 2):
            def v(i, j):
                return (min(i, j), max(i, j)) == (b, c)

            def remainder(i, j):
                value = 0
                for k, l in product(axes, repeat=2):
                    eps = (i-k)*(k-l)*(l-i)//2
                    value += eps*((k == a)*v(l, j) - sum(
                        gamma(m, k, l)*v(m, j) + gamma(m, k, j)*v(l, m)
                        for m in axes))
                return value

            for i, j in combinations_with_replacement(axes, 2):
                assert remainder(i, j)+remainder(j, i) == 0


def check():
    check_conformal()
    f = {2*n: Q((-1)**n*comb(10, n), 720) for n in range(11)}
    q = {n: c/(n+3) for n, c in f.items()}
    mass = sum(q.values())
    w0 = scale(f, Q(1, 3))
    w2 = add(q, scale(w0, -1), {2: -7*mass/2, 4: 5*mass/2})
    for ell, poly in [(0, w0), (2, w2)]:
        # Regular solid harmonics, value and radial derivative zero on r=1.
        assert all(n >= ell and (n-ell) % 2 == 0 for n in poly)
        assert sum(poly.values()) == sum(n*c for n, c in poly.items()) == 0

    # Components of (partial_x^2 + partial_y^2) f.
    t0 = {n-2: Q(2*n*(n+1), 3)*c for n, c in f.items() if n}
    t2 = {n-2: -Q(2*n*(n-2), 3)*c for n, c in f.items() if n > 2}
    u0, u2 = lap(w0), lap(w2, 2)
    assert u0 == scale(t0, Q(1, 2))
    assert u2 == add(scale(t2, Q(1, 2)), {2: 35*mass})
    assert inner(u2, {2: Q(1)}, 2) == 0

    # Plancherel gives N = (16/15) integral |grad Delta f|^2 for radial f.
    df = {n-1: n*c for n, c in lap(f).items() if n}
    N = Q(16, 15)*inner(df, df)
    F = inner(f, f)
    I = inner(t0, t0)+inner(t2, t2, 2)
    J = Q(8, 3)*I
    # Expand the norm before substituting the harmonic correction formula.
    cross = inner(u0, t0)+inner(u2, t2, 2)
    sq = inner(u0, u0)+inner(u2, u2, 2)
    Jstar = J + Q(8, 3)*(sq-cross)
    assert Jstar == 3*J/4 + Q(1120, 3)*mass**2
    assert N == Q(137438953472, 27521968357125)
    assert N/J == Q(273, 5)
    assert N*N/Jstar == Q(2601444511318016, 7166084527561875)
    assert N*N/F == Q(705591795915948032, 987732864372375)
    assert Q(314159, 100000)*Q(16, 17)**10*N*N/Jstar > Q(622, 1000)
    return N, J, Jstar, F


if __name__ == "__main__":
    n, j, js, f2 = check()
    for label, value in [("N", n), ("J", j), ("J*", js), ("F", f2),
                         ("N^2/J*", n*n/js), ("N^2/F", n*n/f2),
                         ("launch", Q(16, 17)**10*n*n/js)]:
        print(f"{label:7s} = pi * {value} = {pi*float(value):.12g}")
    print("Binary layer at k=4, normalized lower bounds relative to depth zero")
    print("depth   ports      X         Y     Y integrated over one width")
    for d in (0, 1, 2, 4, 8):
        count, width = 2**d, Q(1, 4**d)
        x, y = count*width, count/width
        print(f"{d:5d} {count:7d} {str(x):>7} {str(y):>9} {str(y*width):>10}")
