"""Sharp quiet-slot length for the specified incident speed envelope.

Run python experiments/vacuum/aligned.py from the project root. Requires SciPy.
This calculation uses the Abel solution of the aligned equation, independent
of the two-polarization mesh codes. See docs/Transport.md for the comparison.
"""
from math import asin, cos, isclose, pi, sin, sqrt

from scipy.integrate import quad
from scipy.special import ellipkinc

K = 0.64
WORD_LENGTH = 2 * K
A_STOP = sin(K) ** 2  # x = 1 - R^2 at the end of the incident word


def optical_end(compression):
    """x at the end of a quiet interval of width 1/compression."""
    if compression < 32:
        raise ValueError("the stated bound uses compression >= 32")
    return 1 - (cos(K) - K * sin(K) / compression) ** 2


def contribution(x, y, tol):
    """One axis of the Euler-Darboux solution in regular integration variables."""
    if x == 0:
        return 0.0

    def integrand(t):
        s = x * sin(t) ** 2
        angle = pi / 2 if s <= A_STOP else asin(sqrt(A_STOP / s))
        # SciPy's second argument is the parameter, not its square root.
        density = (2 / pi) * sqrt(1 - s) * ellipkinc(angle, s)
        return 2 * sqrt(x) * sin(t) * density / sqrt(1 - y - s)

    # Split at the derivative discontinuity in the incident word.
    knots = [asin(sqrt(A_STOP / x))] if x > A_STOP else []
    value, _ = quad(integrand, 0, pi / 2, points=knots, epsabs=tol, epsrel=tol)
    return value


def potential(x, y, tol=1e-12):
    if x < 0 or y < 0 or x + y >= 1:
        raise ValueError("require x,y >= 0 and x+y < 1")
    return contribution(x, y, tol) + contribution(y, x, tol)


def slot_lengths(compression, tol=1e-12):
    """Lengths before and after the quiet intervals cross one another."""
    a, b = A_STOP, optical_end(compression)
    middle = potential(a, b, tol)
    return middle - potential(a, a, tol), potential(b, b, tol) - middle


def main():
    print("compression   at u=1          at u=1+w        latter / word   bound / word")
    for compression in (32, 64, 128, 256, 512, 1024):
        b = optical_end(compression)
        for x in (A_STOP / 2, A_STOP, b):
            trace = 2 * asin(sqrt(min(x, A_STOP)))
            assert isclose(potential(x, 0), trace, rel_tol=0, abs_tol=1e-10)
        early, late = slot_lengths(compression)
        relaxed = slot_lengths(compression, tol=1e-9)
        assert max(abs(early - relaxed[0]), abs(late - relaxed[1])) < 1e-8
        bound = 160 / (33 * compression)
        assert 0 < early < late < bound * WORD_LENGTH
        print(f"{compression:>8}      {early:.12f}  {late:.12f}  "
              f"{late / WORD_LENGTH:.10f}    {bound:.10f}")


if __name__ == "__main__":
    main()
