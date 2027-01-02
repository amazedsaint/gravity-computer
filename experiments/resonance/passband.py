"""Full-record frequency masks and a clock-sensitive projection."""
from fractions import Fraction as F
from math import exp, factorial, pi, cosh
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer import passband
from gravity_computer.energy import energy_unit


def lobes():
    # Exact rational endpoints for the exponential in total variation.
    n=30
    q=sum(F(2**k,factorial(k)) for k in range(n+1))-5
    tail=2*F(2**(n+1),factorial(n+1))
    assert F('2.38905609893065')<q<q+tail<F('2.38905609893066')
    print('band variation 2.38905609893065 2.38905609893066')
    peaks=[]
    for j in range(1,4097):
        x=brentq(lambda v: v*np.cos(v)-np.sin(v),j*pi,(j+.5)*pi)
        peaks.append((np.sin(x)/x)**2)
        if j in (16,256,4096):
            partial=2+4*sum(peaks)
            assert partial<exp(2)-5<partial+4/(pi*pi*j)
            print('band lobes',j,f'{partial:.11f}',f'{4/(pi*pi*j):.11f}')


def cuts():
    # At fixed total four-momentum choose the frequency threshold cos(theta)=c.
    # Azimuthal integration on the sphere gives pi/(x-y) for x>c>y.
    for c in (-.93,.15,.998):
        x,y=c+.31*(1-c),c-.23*(1+c)
        t=np.sqrt((1-x*x)*(1-y*y))
        value=quad(lambda z:1/(2*(1-x*y-t*np.cos(z))),0,2*pi)[0]
        assert abs(value*(x-y)-pi)<2e-12
    # Take inverse square-root profiles on both sides with log width L.
    # After azimuthal integration the ratio is independent of the circle.
    for length in (4,16,64,256,1024):
        v=pi*quad(lambda u:(1-u/length)/cosh(u/2),0,length)[0]
        assert 0<v<pi**2
        print('band circle',length,f'{v:.10f}')
    assert v>9.84


def filter_test():
    # Average a complex, demodulated record and include the complete tail.
    rng=np.random.default_rng(581)
    u=rng.normal(size=509)+1j*rng.normal(size=509)
    n=53
    direct=np.convolve(u,np.ones(n)/n)
    k=np.fft.fftfreq(1024)
    weight=(np.sinc(n*k)/np.sinc(k))**2
    energy=np.dot(abs(np.fft.fft(u,1024))**2,weight)/1024
    error=abs(np.vdot(direct,direct).real-energy)
    assert error<2e-12
    print('band finite record residual',f'{error:.3g}')
    # Mixing two disjoint packets at one clock setting need not commute
    # with the translation generator. Take mean eigenvalues 0.999,1.001.
    def measurement(t):
        return abs((np.exp(-.999j*t)+1j*np.exp(-1.001j*t))/2)**2
    slope=(measurement(.01)-measurement(-.01))/.02
    assert abs(slope-.001)<1e-11
    print('band clock slope',f'{slope:.9f}')


if __name__=='__main__':
    lobes()
    cuts()
    filter_test()
    both=40*.002**2*1.431e19/energy_unit(900)
    print('band complementary',f'{both:.10g}',f'{both*1.431e19:.10g}')
    for seconds in (.001,1,100,500,3600):
        b=passband(seconds)
        print('band SI',seconds,*(f'{x:.10g}' for x in
              (b.first_null_hz,b.smooth_ratio,b.variation_ratio,b.relative_energy,b.energy_j)))
