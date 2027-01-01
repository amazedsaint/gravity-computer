"""Exact linear transfers of the null design, using only the standard library.

Direct monomial integration on the changing overlap, independently of the
moment algorithm in linear_sign.py. The nonlinear response is not input here.
"""
from math import comb, factorial

from all_widths import polarization
from linear_sign import F, Q, R, Surd, norm, powers, projections


def response(width, t):
    """Exact z,u,v readouts for rational widths and nearby rational times."""
    assert isinstance(width, Q) and 0 < width <= 1 and t >= 0
    d = R + (-t)
    low, high = d.bounds()
    assert -1-width < low < high < 1+width
    assert (R+t).bounds()[0] > 1+width
    # Integration interval [-width,width] intersected with [-1-d,1-d].
    lo, hi = Surd(-width), Surd(width)
    if low > 1-width:
        hi = 1 + (-1)*d
    elif high < width-1:
        lo = -1 + (-1)*d
    else:
        assert width-1 < low and high < 1-width
    a, b = powers(lo, 43), powers(hi, 43)
    delta = [x + (-1)*y for x, y in zip(b, a)]
    dp = powers(d, 21)
    h = {}
    for j in range(2, 7):
        # h_1^(j-1)(r+d) has monomials c (r+d)^n.
        expansion = [Surd(Q(0)) for _ in range(23-j)]
        for m, coeff in F.items():
            n = m+2-j
            if n >= 0:
                c = coeff * factorial(m+1)/factorial(n)
                for k in range(n+1):
                    expansion[k] += dp[n-k]*(c*comb(n, k))
        # H^(j)(d)/pi by direct integration of 2 h_width(r) h_1^(j-1)(r+d).
        h[j] = sum(delta[m+k+2]*v*(2*c*width**(2-m)/(m+k+2))
                   for m, c in F.items() for k, v in enumerate(expansion))
    return polarization(h, width*norm())


def main():
    for width in (Q(1), Q(1, 2)):
        assert response(width, Q(9, 4)) == projections(width)
    for width in (Q(1), Q(3, 4), Q(1, 2)):
        z, u, v = response(width, Q(197, 100))
        assert z+u+v == Surd(Q(0))
        assert z.bounds()[0] > 0
        gap = (u+v*(-1)).bounds()
        assert gap[0]*gap[1] > 0
        print(f"t=1.97 width={width} z,u,v", *(f"{float(x.bounds()[0]):.14g}" for x in (z,u,v)))
        print(f"  2*z/5000={float(z.bounds()[0]/2500):.14g}")
    # At first contact the geometrical distance to the two launch centers
    # from the nearest point of the upper port is exactly 13/8.
    assert Q(3, 2)**2 + (Q(3, 2)-Q(7, 8))**2 == (1+Q(5, 8))**2
    z = response(Q(7,8), Q(5,8))[0]
    low, high = z.bounds()
    # Coefficients also checked by formal/NullGeometry.lean.
    den = 1082193224168957201695112511356928
    assert z == Surd(Q(-8208206595630580676986800910067709184358400, den),
                     Q(5804078545150526332996811440088906413369295, den))
    assert Q(-373074,10**11) < low < high < Q(-373073,10**11)
    print("first contact t=5/8 width=7/8  -373074 < 10^11 z < -373073")
    print("Independent t=9/4 integration agrees exactly. At 1.97 all three maps have rank two.")


if __name__ == "__main__":
    main()
