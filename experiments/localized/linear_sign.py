"""Exact first-variation sign test for docs/Harmonic.md, standard library only.

The radial convolution is polynomial on the overlap. Divide all volume
integrals by pi. Every quantity can then be represented in Q(sqrt(2)).
Only the final display of the coefficients uses floating point.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb, factorial, isqrt


@dataclass(frozen=True)
class Surd:
    a: Q
    b: Q = Q(0)

    def __add__(self, other):
        if isinstance(other, Surd):
            return Surd(self.a + other.a, self.b + other.b)
        return Surd(self.a + other, self.b)

    __radd__ = __add__

    def __mul__(self, other):
        if isinstance(other, Surd):
            return Surd(self.a*other.a + 2*self.b*other.b,
                        self.a*other.b + self.b*other.a)
        return Surd(self.a*other, self.b*other)

    __rmul__ = __mul__

    def bounds(self):
        # Tight rational enclosure even when the two terms nearly cancel.
        scale = 10**44
        n = isqrt(2 * scale**2)
        assert n*n < 2*scale**2 < (n+1)**2
        return sorted((self.a+self.b*Q(n, scale), self.a+self.b*Q(n+1, scale)))


R = Surd(Q(0), Q(3, 2))
D = R + Q(-9, 4)
F = {2*j: Q((-1)**j*comb(10, j), 720) for j in range(11)}


def powers(x, degree):
    p = [Surd(Q(1))]
    for _ in range(degree):
        p.append(p[-1]*x)
    return p


def norm():
    # Integral |T|^2/pi = (16/15) integral |grad Laplacian f|^2/pi.
    g = {m-3: m*(m+1)*(m-2)*c for m, c in F.items() if m >= 4}
    return Q(64, 15)*sum(x*y/(m+n+3) for m, x in g.items() for n, y in g.items())


def projections(width):
    """Return exact normalized axial, radial and tangential coefficients."""
    lo, hi = D.bounds()
    assert Q(-1, 2) < lo < hi < 0
    assert width in (Q(1), Q(1, 2))
    # r in [-width,width] and r+D in [-1,1].
    lower = D*(-1) + (-1) if width == 1 else Surd(-width)
    a, b = powers(lower, 43), powers(width, 43)
    moments = [(b[m+1]+a[m+1]*(-1))*Q(1, m+1) for m in range(43)]
    # Integral of h_width(r) r^j, with h_width(r) = r width^2 f(r/width).
    weighted = [sum(moments[m+1+j]*(c*width**(2-m)) for m, c in F.items())
                for j in range(22)]
    d = powers(D, 21)
    shifted = [sum(weighted[k]*d[m-k]*comb(m, k) for k in range(m+1))
               for m in range(22)]
    # H_j = H^(j)(D)/pi, differentiating h_1(r+D) j-1 times.
    H = {j: 2*sum(shifted[m+2-j]*(c*comb(m+1, j-1)*factorial(j-1))
                  for m, c in F.items() if m+2 >= j)
         for j in range(2, 7)}
    s = powers(R*Q(2, 9), 5)  # 1/R = (2/9) R
    denominator = width*norm()
    u = (H[4]*s[3]+H[3]*s[4]*(-3)+H[2]*s[5]*3)*(4/denominator)
    z = (H[6]*s[1]+H[5]*s[2]*(-2)+H[4]*s[3]*2)*(-1/denominator) + u*Q(-3, 4)
    return z, u, (z+u)*(-1)


def main():
    assert norm() == Q(137438953472, 27521968357125)
    for width in (Q(1), Q(1, 2)):
        z, u, v = projections(width)
        gaps = ((u + z*(-1)).bounds()[0], (v + z*(-1)).bounds()[0])
        if min(gaps) <= Q(147, 10000):
            raise ArithmeticError("failed polarization eigenvalue gap")
        print(f"width {width}: normalized gaps U-Z={float(gaps[0]):.14g} "
              f"V-Z={float(gaps[1]):.14g}")
        print("width y A_linear B_linear row10_limit")
        for side in (-1, 1):
            # Squared projections of (1,2,3)/sqrt(14) onto (z, u, v).
            b = (18*z + (5-4*side)*u + (5+4*side)*v)*Q(1, 28)
            gap = b + z*(-1)
            if b.bounds()[1] >= 0 or gap.bounds()[0] <= Q(29, 5000):
                raise ArithmeticError("failed exact sign bound")
            print(width, 1.5*side, *(f"{float(x.bounds()[0]):.14g}" for x in (z, b, gap)))
    print("All four tilted row-10 limits exceed 29/5000.")
    print("Both normalized eigenvalue gaps exceed 147/10000 at both widths.")


if __name__ == "__main__":
    main()
