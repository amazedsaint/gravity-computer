"""Certify the half-energy concentration threshold between two circular disks."""
from fractions import Fraction as F
from math import factorial, pi, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import j0
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer import collector


def enclose(s):
    # In squared radial coordinates the symmetric amplitude kernel is
    # s/2 J0(s sqrt(x y)). Lower positivity follows from the first two terms.
    t=s*s/4
    assert 0<t<F('.7')
    n=10
    coeff=[s/2*(-t)**j/factorial(j)**2 for j in range(n+1)]
    def apply(v):
        return [c*sum(a/(i+j+1) for i,a in enumerate(v)) for j,c in enumerate(coeff)]
    v=[F(1)]
    for _ in range(12):
        p=apply(v)
        v=[round(c/p[0],24) for c in p]
    floor=v[0]-sum(map(abs,v[1:]))
    assert floor>0
    y=apply(v)
    # The trial polynomial is used exactly. No convergence assumption.
    tail=s/2*t**(n+1)/factorial(n+1)**2*sum(map(abs,v))
    r=y[0]
    delta=(sum(abs(a-r*b) for a,b in zip(y,v))+tail)/floor
    assert r>delta
    lo,hi=(r-delta)**2,(r+delta)**2
    # Other angular sectors share at most t-lo of the squared HS norm.
    assert t-lo<lo
    return lo,hi


def radial(s,n):
    x,w=np.polynomial.legendre.leggauss(n)
    x,w=(x+1)/2,w/2
    h=s/2*np.sqrt(np.outer(w,w))*j0(s*np.sqrt(np.outer(x,x)))
    return np.linalg.eigvalsh(h)[-1]**2


def check():
    lo,hi=F('1.6678729536'),F('1.6678729537')
    for s in (lo,hi):
        a,b=enclose(s)
        assert b<F('.5') if s==lo else a>F('.5')
        scaled=10**15
        print('disk exact',str(float(s)),int(a*scaled),-int(-b*scaled//1))
    for n in [4,8,16,32]:
        root=brentq(lambda s:radial(s,n)-.5,1.5,1.7,xtol=1e-14)
        print('disk radial',n,f'{root:.13f}')
        if n>=8:
            assert float(lo)<root<float(hi)
    # Check the all-angle claim independently on a polar product grid,
    # retaining angular phase and all complex modes.
    x,w=np.polynomial.legendre.leggauss(12)
    z=np.sqrt((x+1)/2)[:,None]*np.exp(2j*pi*np.arange(24)/24)
    p=np.column_stack((z.real.ravel(),z.imag.ravel()))
    weight=np.repeat(w/48,24)
    s=float(lo)
    a=s/2*np.sqrt(np.outer(weight,weight))*np.exp(1j*s*(p@p.T))
    e=np.linalg.svd(a,compute_uv=False)**2
    print('disk planar',len(e),*(f'{v:.11g}' for v in (*e[:3],sum(e))))
    assert abs(e[0]-radial(s,24))<1e-13 and abs(sum(e)-s*s/4)<1e-13
    # Alternating sine series and rational bounds for pi in the SI conversion.
    p0,p1=F('3.14159265358979'),F('3.14159265358980')
    c=F('299792.458')
    freq=F('900.9')
    rho=F('.0001')
    r0=c*lo/(2*p1*freq*rho)
    r1=c*hi/(2*p0*freq*(rho-rho**3/6))
    assert F('883338.61')<r0<r1<F('883338.62')
    assert r0/c>F('2.9465')
    b=collector()
    assert abs(b.required_radius_km-float(r1))<.01
    print('disk SI',*(f'{v:.11g}' for v in (b.fraction_upper,b.required_radius_km,b.light_time_s)))
    # With one exposure of advance and no buffers further away than c times
    # this duration, only the central disk can contribute to a fresh reading.
    advance=F(5,18)
    assert (p1*freq*rho*advance)**2<F('.006181')
    print('disk causal',float(c*advance),f'{collector(float(c*advance)).fraction_upper:.10g}')


if __name__=='__main__':
    check()
