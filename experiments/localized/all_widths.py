"""Exact Bernstein sign bounds for the linear response at every 0 < width <= 1."""
from math import comb, factorial

from linear_sign import D, R, F, Q, Surd, norm, powers

def polarization(H, denominator):
    s = powers(R*Q(2, 9), 5)
    u = (H[4]*s[3]+H[3]*s[4]*(-3)+H[2]*s[5]*3)*(4/denominator)
    z = (H[6]*s[1]+H[5]*s[2]*(-2)+H[4]*s[3]*2)*(-1/denominator) + u*Q(-3, 4)
    return z, u, (z+u)*(-1)


def bernstein(poly, left, right):
    """Exact Bernstein coefficients on [left,right] by Horner multiplication."""
    b = [poly[-1]]
    for c in reversed(poly[:-1]):
        n = len(b)
        a = [Surd(Q(0))] + b + [Surd(Q(0))]
        b = [c + left*a[i+1]*Q(n-i, n) + right*a[i]*Q(i, n) for i in range(n+1)]
    return b


def coefficients():
    """Return 106 exact coefficients, ordered small U,V then large U,V.

    In each block, the first coefficient is the value at the left endpoint.
    Blocks have lengths 10, 10, 43 and 43, respectively.
    """
    out = []
    lo, hi = D.bounds()
    assert Q(-1, 2) < lo < hi < 0
    # H^(j)(d)/(pi*width) is a Laurent polynomial on each branch.
    S = D + 1
    L = powers(S*(-1), 43)
    d = powers(D, 21)
    small = {p: {} for p in range(4, 23, 2)}
    large = {p: {} for p in range(-19, 24)}
    for j in range(2, 7):
        # Coefficients of r^q in h_1^(j-1)(r+d).
        for p in (small, large):
            for h in p.values():
                h[j] = Surd(Q(0))
        for q in range(23-j):
            coef = sum(d[n+2-j-q]*(c*comb(n+1, j-1)*factorial(j-1)*comb(n+2-j, q))
                       for n, c in F.items() if n+2 >= j+q)
            for m, c in F.items():
                degree = m+q+2
                y = coef*(2*c/degree)
                if q%2:
                    small[q+3][j] += 2*y
                large[q+3][j] += y
                large[1-m][j] += y*L[degree]*(-1)
    N = norm()
    for branch, left, right, index in ((small, 0, S*S, 0), (large, S, 1, 23)):
        # Small branch factors width^4 and uses x=width^2. Large branch
        # multiplies by width^19, so the same threshold uses x^23.
        z, u, v = zip(*(polarization(h, N) for h in branch.values()))
        for mode in (u, v):
            poly = [a+b*(-1) for a, b in zip(mode, z)]
            poly[index] += -Q(1, 25)
            out.extend(bernstein(poly, left, right))
    return out


def main():
    values = coefficients()
    assert len(values) == 106
    for i, j, name in ((0, 10, "small U-Z"), (10, 20, "small V-Z"),
                       (20, 63, "large U-Z"), (63, 106, "large V-Z")):
        low = min(x.bounds()[0] for x in values[i:j])
        if low <= 0:
            raise ArithmeticError(f"uncertified Bernstein coefficient in {name}")
        print(f"{name}: {j-i} positive coefficients, minimum approx {float(low):.12g}")
    print("Both normalized gaps exceed width^4 / 25 throughout 0 < width <= 1.")


if __name__ == "__main__":
    main()
