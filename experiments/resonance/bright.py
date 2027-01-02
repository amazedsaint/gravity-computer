"""Opposite circular rays at fixed total momentum and an illuminated test leg."""
from fractions import Fraction as F
from math import comb, factorial, log, pi
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import j0
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer import bright

R = F(1,500)


def integral(y):
    # Fixed total four-momentum (2,0,0,0), outgoing pump at +z.
    # b=chord, normalized angular response after removing 8 pi² i.
    r = float(R)
    def kernel(u):
        s = 1-(r*u/2)**2
        return (1-j0(y*u*np.sqrt(s)))/(u*s)
    return quad(kernel,0.,1.,epsabs=1e-12,limit=1000)[0]


def interval(y, terms=94):
    # Term k contains integral u^(2k-1) (1-r²u²/4)^(k-1) on [0,1].
    total = F(0)
    for k in range(1,terms+1):
        coefficient = F((-1)**(k+1)*y**(2*k),4**k*factorial(k)**2)
        moment = sum(F(comb(k-1,j),2*(j+k))*(-R**2/4)**j for j in range(k))
        total += coefficient*moment
    k = terms+1
    assert 2*k>y
    rem = F(y**(2*k),4**k*factorial(k)**2*2*k)
    scale = 10**12
    return (total-rem)*scale//1,-(-(total+rem)*scale//1)


def azimuth(y,n):
    # Direct integration of the real phase difference using 1-cos x.
    nodes,weights = np.polynomial.legendre.leggauss(n)
    u = (1+nodes)/2
    s = 1-(float(R)*u/2)**2
    phase = (y*u*np.sqrt(s))[:,None]*np.cos(2*pi*np.arange(4*n)/(4*n))
    return np.dot(weights/(u*s),np.mean(np.sin(phase/2)**2,axis=1))


def main():
    for y in (1,4,16,32):
        low,high = interval(y)
        q = integral(y)
        assert high-low==1 and low/1e12<q<high/1e12
        errors = [abs(azimuth(y,n)-q) for n in (32,64,128)]
        assert max(errors)<1e-12
        print('bright scaled shell interval',y,low,high,'direct error',f'{max(errors):.3g}')
    for y in (32,128,512,2048):
        delta = integral(2*y)-integral(y)
        print('bright doubling',y,f'{delta:.10f}')
    assert abs(delta-log(2))<1e-4
    for metres in (0,3e6,3e7,3e8,3e10):
        b = bright(metres)
        print('bright SI',metres,*(f'{x:.10g}' for x in (b.scaled_shift,b.probe_ratio,b.signal_ratio)))


if __name__=='__main__':
    main()
