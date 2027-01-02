"""Cone normalization, exact threshold, cap bound and full wave controls."""
from fractions import Fraction as F
from math import pi, sqrt
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gravity_computer import separation, wave_tree
from gravity_computer.diffraction import propagate
from gravity_computer.budget import C, G


def cone(n):
    # Signed radius; light-cone variables r+t = tan(a), r-t = tan(b).
    x, w = np.polynomial.legendre.leggauss(n)
    a = x[:, None]*pi/2
    b = a.T
    weight = np.outer(w, w)*pi**3/16*np.sin(a+b)**2
    one = weight.sum()/(pi**2/2)**2
    both = (weight*16*np.cos(a-b)**4).sum()/pi**4
    print('cone fourth powers', n, f'{one:.12f}', f'{both:.12f}')
    assert abs(one*2*pi-1) < 1e-9 and abs(both*4*pi/3-1) < 1e-9


def comparison():
    # 2^(-3/4) < .595 and 1/sqrt(2) < .708 by taking powers.
    assert F(595, 1000)**4 > F(1, 8) and F(708, 1000)**2 > F(1, 2)
    assert F(595, 292)*3/(8*F(31, 10)) < F(1, 4)
    strength = F(1, 112)
    q = 42*strength*F(16, 9)
    assert 1+14*strength*F(64, 27) == F(35, 27)
    assert q == F(2, 3) and 2*q*q == F(8, 9)
    for d in [1, 2, 8, 64]:
        b = q**d/(2*(1-3*q*q/7))
        v = separation(float(strength), d)
        assert abs(v.per_channel/b-1) < 1e-13
        print('depth single joint', d, b, f'{v.joint_binary:.10g}')
    rho = F(1, 1000)
    e = 8*rho+4*rho**2
    s, t, u = F(68, 25), F(32, 25), F(36, 25)
    vmax = (s+e)**3/(4*(t-e)*(u-e))
    assert s**3/(4*t*u) == F(4913, 1800)
    assert vmax < F(279, 100) and F(1649, 1000)**2 < s
    k = 2*pi*900/C
    limit = C**4*(1-float(rho))/(448*pi*G*k)
    tree = wave_tree(4.77e18, 900, .001)
    cap = float(vmax*rho**2)/(8*pi*float((1-rho)**2)*(sqrt(s)-4*float(rho)))
    print('cap modulus coefficient ratio', f'{float(vmax):.10g}', f'{cap:.10g}', f'{4*tree.strength*cap:.10g}')
    print('energy threshold strength', f'{limit:.10g}', f'{tree.strength:.10g}')
    print('SI depth two', f'{tree.per_channel:.10g}')


def solve(label, nodes, steps, side=14, **params):
    b, neg, strength, drift, balance = propagate(nodes=nodes, steps=steps, side=side, **params)
    ports = [3, 5, 8, 10, 13, 15]
    print('diffract', label, nodes, steps, side, *(f'{v:.9g}' for v in
          [strength, *b[ports], neg[3], drift, balance]), flush=True)
    assert max(drift, balance) < 1e-10
    return b[ports]


if __name__ == '__main__':
    comparison()
    for n in (16, 32):
        cone(n)
    for case, changes in [('dark', dict(seed=0.)), ('unloaded', dict(load=False))]:
        assert not solve(case, 12, 64, **changes)[0 if case == 'dark' else 2:].any()
    coarse = solve('coarse', 16, 96)
    medium = solve('mesh', 24, 96)
    fine = solve('time', 24, 192)
    large = solve('box', 32, 192, 18)
    print('relative mesh time box', *(f'{max(abs(a/b-1)):.7g}' for a,b in
                                      [(coarse, medium), (medium, fine), (large, fine)]))
