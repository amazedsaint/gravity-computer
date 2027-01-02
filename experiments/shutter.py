"""Timing minimax checks, signed optical control and a conditional shot-noise budget."""
from fractions import Fraction as F
from itertools import product
from math import exp, factorial
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gravity_computer import shutter, optimal_mismatch
from gravity_computer.handoff import cross_drive


def adverse():
    for delay in [.8, 100.]:
        low, high = .98, .98+.04*delay/2000
        value = cross_drive(440e-6, 433.436975e-6, gains=(low, high, high, low))
        print('box skew ppm target', delay, f'{shutter(delay):.8f}', f'{value:.8f}')
    assert value < -11


def optimum():
    for n in [2, 4, 8, 12, 2500]:
        q = optimal_mismatch(n)*1e-6
        r = (1+q)/(1-q)
        i = np.arange(n)
        p = r**np.minimum(i, n-1-i)
        p /= p.sum()
        a, b = np.r_[p, 0.], np.r_[0., p]
        if n <= 12:
            powers = np.array(list(product([.98, 1.02], repeat=n+1)))
            worst = max(abs(powers@(a-b))/(powers@(a+b)))
        else:
            # Bisection on the worst signed fractional imbalance.
            lo, hi = 0., .02
            for _ in range(60):
                mid = (hi+lo)/2
                loss = a-b-mid*(a+b)
                if np.where(loss > 0, 1.02, .98)@loss > 0:
                    lo = mid
                else:
                    hi = mid
            worst = hi
        assert abs(worst-q) < 1e-14
        print('bins box optimum direct', n, f'{shutter(2000/n):.8f}', f'{1e6*q:.8f}', f'{1e6*worst:.8f}')


def latch():
    d = F(48, 100000)
    skew = d/(49+d)
    eps = F(31, 10**6)
    assert (1+skew)*F('1.00002') < 1+eps
    assert 10-F('.0321')/F('4.7958') > F('9.99')
    gap = F('6.563025e-6')-F('100e-6')*F('.0021')
    drive = 12500*F('.98')**2*((157*F('.983')-F('.112'))*gap-
                              2*eps*(1+F('.112')**2))-F('.2')
    counts = 99800000000
    assert F('8e-6')*F('.002')/F('1.602176634e-19') > counts
    assert F('.556')*F('1.02')*F('1.00002')**2 < F('.568')
    def exponent(t, variance, coeff):
        return counts*t*t/(2*(variance+coeff*t/3))
    a = F('.568')
    linear = exponent(F('.79')/25000, 4*a**3, a)
    half = exponent(F('50e-6'), a, 1)
    quadratic = 50000*F('1.00002')**2*F('50e-6')**2
    assert quadratic < F('.000126')
    target = drive-F('.790126')
    end = target-(21+target)/sum(F('9.99')**j/factorial(j) for j in range(25))
    assert end > F('10.0167')
    prob = 50000*exp(-linear)+200000*exp(-half)
    assert prob < 1.6e-25
    print('box ppm drive noisy latch union', f'{1e6*skew:.8f}', f'{float(drive):.8f}',
          f'{float(end):.8f}', f'{prob:.8g}')
    print('Bernstein linear half exponents', float(linear), float(half))


if __name__ == '__main__':
    adverse()
    optimum()
    latch()
