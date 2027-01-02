"""A check of the parity law, energy tradeoff and finite boundary errors."""
from fractions import Fraction as Q
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.parity import hertz, packet_bound, ratio, reflected_bound, scatter


def peak():
    # For ell=2, V = 6(r-1)(r-2)/r^4 has exterior maximum at (9+sqrt(17))/4.
    lo, hi = Q('3.2807'), Q('3.2808')
    assert (4*lo-9)**2 < 17 < (4*hi-9)**2
    assert 6*(hi-1)*(hi-2)/lo**4 < Q(2,13)
    # f>= .723 for q>=.95, by monotonicity below 1
    f = Q('.723')
    assert 2*f/(1+f*f) < Q('.95')
    assert (52*f*f-1)**2 > 666
    print("Rational checks Vmax(ell=2) < 2/13, return < 1/666 for q >= .95")


def run():
    print("ell Momega quadrature reflected power measured phase-law residual flux defect")
    for ell, omega in [(2,.2),(2,.4),(2,.6),(2,1.),(2,1.5),(2,2.),(3,.6),(4,.8)]:
        r,t = scatter(ell,omega)
        err = abs(r[1]-ratio(ell,omega)*r[0])
        defect = max(abs(abs(r)**2+abs(t)**2-1))
        print(ell,omega,*(f"{x:.8g}" for x in (ratio(ell,omega).imag,abs(r[0])**2,err,defect)))
        assert err < 2.e-8 and defect < 2.e-8
        assert abs(t[0]-t[1]) < 2.e-8
        assert abs(r[0])**2 < reflected_bound(ell,omega)+1.e-9
    print("ell=2 Momega=2. left, outer radius, series order, tolerance, odd/even return")
    for x,radius,n,tol in [(-45.,50.,6,1e-10),(-55.,70.,8,1e-11),(-65.,90.,10,2e-12),
                           (-75.,110.,12,1.e-13)]:
        r,t = scatter(2,2.,left=x,radius=radius,order=n,tol=tol)
        print(x,radius,n,tol,*(f"{v:.8g}" for v in abs(r)**2))
    print("Packet bounds, no input parity phase trim")
    for q in (.8,.9,.95,.99,1.):
        print(q, f"{packet_bound(q):.10g}")
    print("10 solar masses, peak quadrature frequency (Hz)", round(hertz(2,1.98847e31),3))


if __name__ == "__main__":
    peak()
    run()
