"""Cross-check the mixed projection with a second formulation and mesh."""
import argparse
import ctypes as ct
from fractions import Fraction as Q
from functools import lru_cache
from math import hypot, pi, sqrt
import os
from pathlib import Path

import numpy as np
from scipy.special import beta

from linear_sign import norm
from null_geometry import response


NORM = pi*float(norm())
T0 = Q(197, 100)
WIDTHS = (Q(1), Q(3,4), Q(1,2))


@lru_cache(maxsize=1)
def library():
    path = Path(os.getenv("SOLVER_DIR", "."))/"quadratic_check.so"
    lib = ct.CDLL(str(path.resolve()))
    vec = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
    for f in (lib.receiver, lib.source_pair, lib.source_self):
        f.argtypes = [ct.c_int, ct.c_int, ct.c_double, ct.c_double,
                      ct.c_int, ct.c_int, ct.c_int, ct.c_int, vec, vec]
        f.restype = ct.c_double
    return lib


@lru_cache(maxsize=None)
def rule(n):
    z, w = np.polynomial.legendre.leggauss(n)
    return (z+1)/2, w/2


def integrate(n, width, t=T0, *, same=False, sync=False, side=1, a=0, b=1):
    """Polarization labels: D, negative yz, positive xz, then X+,Y+,X-,Y-."""
    assert 0 < width <= 1 and t >= 0 and side in (-1, 1)
    lib = library()
    solver = lib.receiver
    if sync:
        solver = lib.source_self if same else lib.source_pair
    raw = solver(n, 12 if same else n, float(t), float(width), a, b,
                 side, int(same), *rule(n))
    return raw / (float(width)*NORM)


def front_limit(width):
    """Evaluate the closed contact coefficient with the signed yz convention."""
    b0 = 1.5-width
    radius = hypot(1.5, b0)
    a, b = 1.5/radius, b0/radius
    gamma = .5/radius + .5*b/width
    moment = (2*beta(.5,8)*beta(8,16)*beta(.5,25)
              / (24*a**3*b**8*sqrt(gamma)))
    factor = (128/radius)**2 * 64 * (-512/width**8)
    limit = factor*(a*a-b*b)*(2*a/3)*(-8*a*a*b)*moment/(width*NORM)
    return radius-1, limit


def contact(full):
    print("First contact. width t* predicted limit")
    print("  n h m m/h^24.5 relative_error")
    for width in (1., 7/8):
        t, limit = front_limit(width)
        print(width, t, f"{limit:.11g}")
        assert limit > 0 and integrate(12,width,t-1.e-6,sync=True)==0.
        for n in ((12,18) if full else (12,)):
            prev = float("inf")
            for h in (.05, .02, .01, .001, .0001, .00001, .000001):
                m = integrate(n, width, t+h, sync=True)
                scaled = m/h**24.5
                rel = abs(scaled / limit - 1)
                print(f"  {n} {h:g} {m:.9e} {scaled:.10g} {rel:.6g}")
                assert m > 0 and rel < prev
                prev = rel
            assert prev < 4.e-5


def polarizations():
    """Direct checks of reflection, bilinearity and all four axis sign choices."""
    n=16
    largest=0.
    for side in (1, -1):
        def q(a, b):
            return integrate(n,1,side=side,a=a,b=b)
        m, x = q(0,1), q(0,2)
        if side == 1:
            top_m, top_x = m, x
        # The 3 x 3 cross matrix has only two independent entries.
        errors = [m-top_m, x-side*top_x, q(1,0)+m, q(2,0)-x, q(0,0),
                  q(1,1), q(2,2), q(1,2), q(2,1)]
        k = sqrt(2)/3
        for i in (1,-1):
            for j in (1,-1):
                xi, yi = (3,4) if i==1 else (5,6)
                xj, yj = (3,4) if j==1 else (5,6)
                errors.extend((q(xi,xj)-k*(i+j)*x, q(yi,yj)-k*(j-i)*m,
                               q(xi,yj)+k*(j*m+i*x), q(yi,xj)-k*(i*m-j*x)))
        largest = max(largest, max(map(abs,errors)))
    print(f"Reflection and polarization identities, n={n}, largest absolute residual {largest:.3g}")
    assert largest < 1.e-13


def compare(full):
    print("width t n m_harmonic m_synchronous s_harmonic s_synchronous")
    for t in ((T0,Q(9,4)) if full else (T0,)):
        for width in WIDTHS:
            if t!=T0 and width==Q(3,4):
                continue
            z = float(response(width,t)[0].bounds()[0])
            for n in ((24,36,44) if full else (30,)):
                m,p,s,q = [integrate(n,width,t,same=same,sync=sync)
                           for same in (False,True) for sync in (False,True)]
                print(width,float(t),n,*(f"{x:+.10e}" for x in (m,p,s,q)),flush=True)
            assert abs(m-p) < (1.e-8 if full else 2.e-8)
            assert abs(s-q) < (1.e-8 if full else 3.e-8)
            if t == T0:
                # Leading signed margins after adding -epsilon/5000 of T_z.
                margin = min(m, 2*z/5000-m)
                print(f"  Z={z:.11g} quadratic sign margin={margin:.10g}")
                assert margin > 3.e-6 and s < 0
            else:
                # Same polarizations at the later control time lose a sign.
                assert (m>0) == (width==1) and z<0
    print("Quadratic checks passed. The finite-time integrals are numerical.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    contact(args.full)
    polarizations()
    compare(args.full)
