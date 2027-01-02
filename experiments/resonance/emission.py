"""Rational enclosures for folded optical paths and numerical controls."""
from fractions import Fraction as Q
from itertools import product
from math import cos, hypot, isqrt, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.emission import (C, G, RADII, SCALE, amplitudes, direct,
                                       energy, fold, fork, reuse)


def root(x):
    den = 10**15
    lo = Q(isqrt(int(x*den**2)), den)
    return lo, lo+Q(1, den)


def logs(x):
    # Positive series for log x, here 1 <= x < 5.
    assert 1 <= x < 5
    q = (x-1)/(x+1)
    n = 40
    lo = sum(2*q**i/i for i in range(1, 2*n, 2))
    return lo, lo+2*q**(2*n+1)/((2*n+1)*(1-q*q))


def enclose(b):
    w = 114-b
    # -log(b*(R+b)/90) -(w-R)/b -(90-b)*(w^2-R^2)/(4R^3)
    out = []
    for r in root(90**2+b*b):
        for l in logs(b*(r+b)/90):
            for t in root(90**2+b*b):
                out.append(-l-(w-t)/b-(90-b)*(w*w-t*t)/(4*t**3))
    return min(out), max(out)


def check():
    one, mid, four = [enclose(Q(str(b))) for b in RADII]
    for x, y, z in product(one, mid, four):
        assert Q('16.62233878') < z-x < Q('16.62233879')
        assert abs(y-(x+z)/2) < Q('0.000000003')
    # Annulus up to .05 m, |change of source z| <= .001 m,
    # |change of arrival minus emission offset| <= .001 m.
    dr, dp = Q('.051'), Q('.05')
    assert 2*115*Q('.002')+2*91*dr < 10
    bound = (Q('.001')+dp/178+4*Q('.052')/178**2+4*dr/89**2
             +(dr*5200+91*10)/(4*89**3)+3*91*5200*dr/(4*89**4))
    assert bound < Q('.0021')
    scale = 4*Q(3927,1250)/(3*Q('16.62233878'))
    assert scale*Q('2.1')*(bound+Q('3e-9')) < Q('.0012')
    distance = 2*Q(3927,1250)/3*Q('.1')*Q('.817')+Q('.0012')
    assert Q('.817')**2 > Q(2,3) and distance**2 < Q('.030')
    assert Q('.696')**2 < Q('.97')/2 and Q('.123')**2 > Q('.03')/2
    assert 2*(Q('.696')-Q('.0012'))**2 > Q('.96')
    assert 2*(Q('.123')+Q('.0012'))**2 < Q('.031')
    assert 2*(Q('.708')+Q('.0012'))**2 < Q('1.01') and Q('.708')**2 > Q('.5')
    print("Rational bounds, span (16.62233878,16.62233879), midpoint error < 3e-9")
    print("Annulus delay error < .0021, phase error < .0012 rad, wrong power < .030")


def split(b, p, q):
    """Independent quadrature of both null segments and mirror acceleration.

    z is the incoming ray parameter. Include the distributional kick by
    integrating the time derivative of the metric and retaining the lower
    boundary in the spatial derivative. t is time since emission.
    """
    a, w = 90., 114.-b
    d = hypot(b-p, q)
    r = hypot(a, d)
    v = 4.-b
    start = (d*d/(200+v)-v)/2
    incoming = quad(lambda z: 2/(2*z+v)-1/hypot(100-z, d), start, 10.,
                    epsabs=1.e-12, epsrel=1.e-12)[0]
    outgoing = quad(lambda l: .5/(w+l-a)+.5/(w+l+a)-1/hypot(a,b-l-p,q), 0., b)[0]
    kick = (w-r)*(1/(r-a)+1/(r+a)-1/r)/(2*r)
    radial = (b-p)*((w-r)**2/(4*r**3)-kick)
    def dz(t):
        return ((w-t)/2*(-1/(t-a)**2+1/(t+a)**2-a/r**3)
                -1/(t-a)+1/(t+a))
    longitudinal = a*kick+quad(dz, r, w, epsabs=1.e-11, epsrel=1.e-12)[0]
    return incoming+outgoing+radial+longitudinal


def controls():
    print("Numerical tests in units of 4GE/c^4")
    for b in RADII:
        print("b, ray and free clock at t=10, fold at t=14 (common term removed)",
              b, *("%.11g" % x for x in (*direct(b), fold(b))))
    err = max(abs(split(b,p,q)-fold(b,along=p,across=q)-np.log(sqrt(114**2-90**2)))
              for b in RADII for p,q in [(0.,0.),(.024,-.032),(-.035,.02)])
    print("Separate segment and impulse quadrature max error %.3g" % err)
    assert err < 1.e-8
    for n in [8, 16, 32]:
        ring = np.mean([[fold(b,along=.05*cos(u),across=.05*sin(u)) for b in RADII]
                        for u in np.arange(n)*(2*pi/n)], axis=0)
        print("Ring nodes and offsets", n, *(f"{x:.10g}" for x in ring-np.array([fold(b) for b in RADII])))
        assert max(abs(ring-np.array([fold(b) for b in RADII]))) < .0021
    print("E per beam %.10g J, mass %.10g kg, length %.10g m" %
          (energy(), energy()/C**2, 4*G*energy()/C**4))
    print("count, two true ports, single retained port, history, false")
    for n in [0.,.1,.95,1.,1.1,1.9,2.,2.1]:
        x = amplitudes(n)
        y = abs(reuse(x))**2
        print(n, *(f"{v:.10g}" for v in (sum(abs(x[:2])**2),*y)))
    print("count, balanced output powers in half-probe units and relative phase (rad)")
    for n in [0.,.1,.95,1.,1.1,1.9,2.,2.1]:
        u,v,_ = fork(amplitudes(n))
        print(n, *(f"{x:.10g}" for x in (2*abs(u)**2,2*abs(v)**2)),
              f"{np.angle(u*v.conjugate()):.9g}" if abs(u) > 1.e-7 else "undefined")
        assert abs(abs(u)-abs(v)) < 1.e-8
    for t in (13.999,14.,14.001,15.,20.):
        print("arrival and accepted power at 11", t, "%.9g" % sum(abs(amplitudes(2,t=t)[:2])**2))
    # Slope across arrival times sets the frequency offset.
    h = 1.e-4
    for b in RADII:
        print("relative frequency offset magnitude Hz", b, "%.10g" % abs(
            SCALE*C/(2*pi)*(fold(b,t=14+h)-fold(b,t=14-h)-fold(1,t=14+h)+fold(1,t=14-h))/(2*h)))


if __name__ == '__main__':
    check()
    controls()
