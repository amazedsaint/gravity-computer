"""Four simultaneous currents, interval margin and moving-frame controls."""
from fractions import Fraction as F
from functools import partial
from math import factorial
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.handoff import cross_drive, sensor
from gravity_computer.yaw import fork, target, LEVEL


def margin():
    # Edge estimates use the slope proof in experiments/readout.py.
    r,tiny = F('.0701'),F(1,10**6)
    assert (1-tiny)*(1-2*tiny-F('.02')*F('.799'))>F('.983')
    assert (F('.02')*4*(r+F('.01'))*F('.799')+2*tiny)*101<1
    drift = (1+F('.00002'))**2-1
    # Each unscaled current is ≤ (1 + .112)/2.
    differential = (157*F('.983')-F('.112'))*F('6.563025e-6')
    drive = 12500*F('.98')**2*(differential-4*F('.556')**2*drift)-F('.2')
    assert 0<drive<F('19.8')
    end = drive-(21+drive)/sum(F(10)**i/factorial(i) for i in range(25))
    assert end>10
    print("cross rational lower drive and end %.8f %.8f"%(drive,end))


def residual(drift):
    return (1-drift,1+drift,1+drift,1-drift)


if __name__=='__main__':
    margin()
    x = .00044
    y = x-6.563025e-6
    print("opposing power direct %.6f simultaneous %.6f"%(
          sensor(x,y,skew=-.01),cross_drive(x,y,powers=(.99,1.01))))
    for sign in (1,-1):
        for delta in (20e-6,.0006):
            h = sign*cross_drive(*( (x,y) if sign==1 else (y,x) ),
                    powers=(.98,.98),gains=residual(sign*delta))
            print("cross sign drift signed target",sign,delta,"%.6f"%h)
            assert h>10 if delta<.0001 else h<0
    last = None
    for dt,g in [(.5,1),(.25,1),(.125,1),(.25,0)]:
        read = partial(cross_drive,powers=(.98,.98),gains=residual(.00002))
        _,angles,*_ = fork(readout=read,step=dt,coupling=g)
        err = abs(angles-LEVEL*target())
        bad = int(np.sum(err>.001))
        assert bad==(0 if g else 36)
        change = '-' if last is None or not g else '%.8g'%abs(angles-last).max()
        print("cross step gravity missed peak change",dt,g,bad,'%.8g'%err.max(),change)
        last = angles
