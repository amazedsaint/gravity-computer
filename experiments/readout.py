"""Finite split detector, independent quadrature, retentive latch and five writes."""
from fractions import Fraction as F
from functools import partial
from math import factorial, pi, sqrt, exp
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.handoff import sensor, contrast
from gravity_computer.yaw import fork, target, LEVEL, TIME


def bound():
    # tan(x)<=x/(1-x²/2),  exp(-x)<=1/sum_{0..24} x^k/k!.
    x = F(14,10000)
    r = F(701,10000)
    assert 50*x/(1-x*x/2)<r
    def tail(x):
        return 1/sum(x**k/factorial(k) for k in range(25))
    assert tail(F(17))<F(1,10**6) and 2*(3-r)**2>17
    # erf(3 sqrt(2))>1-exp(-18), 3.14<pi<22/7.
    tiny = F(1,10**6)
    assert F(797,1000)**2 < 2/F(22,7) and F(799,1000)**2>2/F('3.14')
    low = 200*F('.797')*(1-tiny)*(1-2*(r*r+F('.01')**2)-tiny)
    high = 200*F('.799')/(1-x*x/2)**2
    assert low>157 and high<160
    b = F(9723,10**9)
    g = 12500*(157*F('.675')*b-2*F('.00002')*F('.112'))-F('.2')
    end = g-(21+g)*tail(F(10))
    assert end>F('12.62')
    print('Rational slope enclosure 157 to 160, signed latch >',float(end))


def integral(a):
    x = 50*np.tan(2*a)
    def stripe(low,high,offset):
        return quad(lambda v:sqrt(2/pi)*exp(-2*(v-offset)**2),low,high,epsabs=1e-13)[0]
    return stripe(-3,3,0)*(stripe(.01,3,x)-stripe(-3,-.01,x))


if __name__=='__main__':
    bound()
    error = max(abs(contrast(x)-integral(x)) for x in np.linspace(-.1,.1,201))
    assert error<2e-13
    q = .675*9.723e-6
    for skew in (0.,-2e-5,-.01):
        drive = sensor(.00044,.00044-q,skew=skew)
        print('440 urad, skew, signed target',skew,float(drive))
        assert drive<0 if skew==-.01 else drive>12
    print('Max quadrature discrepancy',float(error))
    print('h RMS shot estimate',12500*sqrt(1.602176634e-19/(8e-6*.1*TIME)))
    print('step skew coupling failed writes peak level error (rad) max change (rad)')
    last = None
    for dt,skew,coupling in [(1.,-2e-5,1),(.5,-2e-5,1),(.25,-2e-5,1),
                             (.125,-2e-5,1),(.25,2e-5,1),(.25,0.,0),(.25,-.03,1)]:
        _,y,*_ = fork(readout=partial(sensor,skew=skew),step=dt,coupling=coupling)
        err = abs(y-LEVEL*target())
        bad = int(np.sum(err>.001))
        change = '-' if last is None else '%.8g'%abs(y-last).max()
        print(dt,skew,coupling,bad,'%.8g'%err.max(),change)
        if abs(skew)<=2e-5:
            assert bad==(0 if coupling else 36)
        last = y if dt>.125 and skew==-2e-5 else None
