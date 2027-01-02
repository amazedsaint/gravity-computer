"""Worst-case optical exchange, moving stage, and a powered fork with both loads."""
from fractions import Fraction as F
from functools import partial
from math import factorial
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.beam_swap import block, track, SLOT
from gravity_computer.yaw import fork, target, LEVEL

q = .675*9.723e-6


def certificate():
    du = F('.675')*F('9.723')-F('.1')
    assert du>F('2.5')
    # Any entry into the final unit loses at most two blocks of usable time.
    assert F('47.95')-F('.2')>F('9.95')*F('4.796')
    exp_bound = 1/sum(F('9.95')**k/factorial(k) for k in range(30))
    for drift,bound in [(0,'12.25'),(F('.001'),'10.85')]:
        drive = 12500*((F('.99')*157*du-8)/10**6-F('.112')*drift)-F('.2')
        end = drive-(21+drive)*exp_bound
        assert 19>drive and end>F(bound)
        print('pair gain drift',float(drift),'signed h lower %.8f'%end)


def stage():
    x = 440e-6
    for name,params in [('exchange',{}),('clip first',dict(clip_first=True)),
                        ('beam error',dict(beam_skew=-.01,gains=(1.,1.)))]:
        slots,h = block(x,x-q,**params)
        print(name,'slots',np.round(slots,5),'target %.6f'%h)
        assert h>12 if name=='exchange' else h<10
    # Integrate 20 ms exposures with 5 ms of blanking per slot. A stage
    # sweeps at 100 microradians/s. Use the same offset drift in both signs.
    for n in (1,8,32):
        t = SLOT*(np.arange(4)-1.5)+.020*((np.arange(n)[:,None]+.5)/n-.5)
        for sign in (-1,1):
            w = 690e-6+1.e-4*t
            r = w-sign*q
            off = .0002+.001*t-8e-6*sign*np.array([1,-1,-1,1])
            slots,_ = block(w,r,pedestal=off,route=(-sign*5e-8,sign*5e-8))
            value = np.clip(slots.mean(),-20,20)
            assert sign*value>12.45
            print('stage subdivisions sign signed drive',n,sign,'%.9f'%(sign*value))


if __name__=='__main__':
    certificate()
    stage()
    for baseline,coupling in [(0.,1),(0.,0),(-.001,1)]:
        _,y,*_ = fork(readout=partial(track,pedestal=baseline),coupling=coupling,step=.25)
        err = abs(y-LEVEL*target())
        bad = int((err>.001).sum())
        assert bad==(0 if coupling else 36)
        print('frozen pedestal gravity errors peak',baseline,coupling,bad,'%.8g'%err.max())
