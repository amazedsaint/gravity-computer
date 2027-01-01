"""Rational enclosures for the local two-sandwich experiment. No floats."""
from math import factorial
from certificate import Interval, Q, check, root


def inverse(x):
    check(x.lo*x.hi > 0)
    return Interval(1/x.hi, 1/x.lo)


def column(sign, odd, order=10, peak=Q(112, 5)):
    # Volterra iteration of x'' = sign * peak * t^3 (1-t)^3 x.
    term = [Q(0)]*odd + [Q(1)]
    value, rate = Q(1), Q(odd)
    for _ in range(order):
        nxt = [Q(0)]*(len(term)+8)
        for i, coefficient in enumerate(term):
            for j, factor in enumerate((1, -3, 3, -1), i+5):
                nxt[j] += peak*Q(sign*factor, j*(j-1))*coefficient
        term = nxt
        value += sum(term)
        rate += sum(i*c for i, c in enumerate(term))
    # |h| <= 1. The first omitted derivative is at most 1/(2N+1)!
    # and the ratios of successive majorants are less than one half.
    e = Q(2, factorial(2*order+1))
    return Interval(value-e, value+e), Interval(rate-e, rate+e)


def show(name, x):
    unit = 10**12
    lo, hi = x.lo*unit, x.hi*unit
    print(name, lo//1, -((-hi)//1))
    check(hi-lo < 1)


def main():
    a, c = column(-1, 0)
    b, d = column(-1, 1)
    A, C = column(1, 0)
    B, D = column(1, 1)
    for sign in (-1, 1):
        ell = (21+sign*6*root(Q(6)))*Q(1, 25)
        m, k = ell-1, ell*Q(4, 3)-1
        p = root(Q(2))*m*inverse(1+k)
        r = -root(Q(2))*k*inverse(ell)
        x = (r-d*p)*inverse(c)
        gate = (a+Q(1, 20)*c)*x+(b+Q(1, 20)*d)*p
        drift = (x-gate)*inverse(p)
        check(drift.lo > 0 and (a+Q(1, 20)*c).lo > 0)
        print("Train sign", sign, "outward bounds in units of 10^-12")
        show("axis_x", m)
        show("gate_x", gate)
        show("drift", drift)
    # At the upper endpoint, compare the y monodromy with a doublet.
    coast = Q(1, 20)
    check((A+D+(coast+drift)*C).lo > 2)
    # |56 t^3(1-t)^3| <= 7/8, same tail estimate.
    am, cm = column(-1, 0, peak=56)
    bm, dm = column(-1, 1, peak=56)
    ap, cp = column(1, 0, peak=56)
    bp, dp = column(1, 1, peak=56)
    ax, bx = ap*am+bp*cm, ap*bm+bp*dm
    cx, dx = cp*am+dp*cm, cp*bm+dp*dm
    ay, cy, dy = am*ap+bm*cp, cm*ap+dm*cp, cm*bp+dm*dp
    x = (r-dx*p)*inverse(cx)
    gate = (ax+coast*cx)*x+(bx+coast*dx)*p
    gap = (x-gate)*inverse(p)
    check(gap.lo > 0)
    tr = ay+dy+(gap+coast)*cy
    first = ay+coast*cy
    second = tr*first-1
    check(first.lo > 0 and second.hi < 0 and abs(tr) < 2)
    show("alternating_drift", gap)
    show("y_trace", tr)
    show("y_scale_1", first)
    show("y_scale_2", second)
    p, q, r = root(Q(4, 3)), root(Q(3)), root(Q(2))
    x0 = p*inverse(c)
    x1 = a*x0
    x2 = (r-D*q)*inverse(C)
    V = x2*inverse(q)
    gap = V-x1*p*Q(1, 2)
    check(gap.lo > 0 and V.hi < 0)
    coast = Q(1, 20)
    x3 = A*x2+B*q
    xf = x3+coast*r
    check(xf.hi < 0)
    # First scales stay positive by the Volterra first-zero argument.
    # Second x is convex until any zero and lies above its initial tangent.
    # Second y starts positive and increasing, see docs/Reversal.md.
    k, l = Q(3, 2)*c, Q(3, 2)*C
    m, n = a+gap*k, A+gap*l
    check(k.hi < 0 and (m+(1+coast)*k).lo > 0)
    check(n.lo > 0 and l.lo > 0)
    X, Y = (A+coast*C)*m+(B+coast*D)*k, (a+coast*c)*n+(b+coast*d)*l
    check(X.lo > 0 and Y.lo > 0)
    g2 = inverse(X*Y)
    check(Q('1.88891')**2 < g2.lo and g2.hi < Q('1.88892')**2)
    print("Outward bounds in units of 10^-12")
    for name, x in zip(("x0", "x1", "x2", "V", "gap", "receiver_x", "X", "Y", "gain_squared"),
                       (x0, x1, x2, V, gap, xf, X, Y, g2)):
        show(name, x)


if __name__ == "__main__":
    main()
