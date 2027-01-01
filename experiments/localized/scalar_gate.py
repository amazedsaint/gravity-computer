"""Exact scalar NAND controls for docs/WeakGate.md. Standard library only.

The piecewise bilinear gates are constructed controls, not field evolutions.
On every cell the partial slopes are affine in the other coordinate. Thus
the corner checks bound every partial Lipschitz constant on the full box.
"""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def trial(n):
    scale = 10**n
    k = isqrt(scale**2 // 2)
    assert 2*k*k <= scale**2 < 2*(k+1)**2
    s, w = Q(k, scale), Q(1, scale)
    sigma = (1+s)/2
    # Translation by -1/2 in both inputs and output gives strict signed codes.
    x = (-w, Q(0), Q(1), 1+2*s*w)
    intervals = {1: (0, 1), 0: (2, 3)}

    def G(a, b):
        if a <= 0 and b <= 0:
            return 1-s*(a+b)
        if a >= 1 and b >= 1:
            return Q(0)
        return -s*(max(a,b)-1)

    def residual(a,b):
        return G(a,b)-sigma*(a-1)*(b-1)

    for i, j in product((0,1), repeat=2):
        lo, hi = intervals[1-i*j]
        for a, b in product(intervals[i], intervals[j]):
            assert x[lo] <= G(x[a], x[b]) <= x[hi]
    lip = Q(0)
    for a, b in zip(x, x[1:]):
        for y in x:
            for delta in (residual(b,y)-residual(a,y), residual(y,b)-residual(y,a)):
                lip = max(lip, abs(delta)/(b-a))
    # The x-slope on the negative cell at y=-w attains this bound.
    assert lip == (1-s)/2+sigma*w
    assert (1-s)/2 <= lip <= (1-s)/2+2*w
    return s,w,lip


def main():
    print("s  width_1  width_0  residual_partial_Lipschitz")
    for n in (1, 2, 3, 4, 6, 8, 12):
        s,w,lip = trial(n)
        print(*(f"{float(z):.13g}" for z in (s, w, 2*s*w, lip)))
    print("Verified 7 rational gates on 4 logical rectangles each.")


if __name__ == "__main__":
    main()
