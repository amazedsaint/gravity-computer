"""Integer/rational constants for the analytic bounds, plus numerical controls."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, pi, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.energy import C
from gravity_computer.impulse import (K, OMEGA, SELF, UNIT, X0, incident,
                                      stage, tree, tidal)

PI = Q('3.141593')
LO, HI = Q('1.73205'), Q('1.73206')


def bounds():
    assert LO**2 < 3 < HI**2
    # Scalar screen. Phase gradient, aperture tail and warp constants.
    r, b = Q(89), Q('.988')
    grad = (1/b+25/b**2+2/r+(5300+91*240)/(4*r**3)
            +3*91*5300*5/(4*r**5))
    assert grad < 27
    assert 1/b+91*115/(2*r**3)+1/(2*r) < Q('1.1')
    assert 3*10**6 < sum(Q(15)**j/factorial(j) for j in range(32))
    assert 16/(1+(4/Q(26))**2)>15
    scale = 4*PI/(3*Q('16.62233878'))
    phase = scale*Q('2.1')*(27*Q('.0015')+Q('1.1')*Q('.016')+Q('.0023'))
    assert phase < Q('.033')
    assert Q('.000003')*PI/Q('.03')*Q('1.001')+Q('.000001') < Q('.0004')
    assert Q('.033')+Q('.0004')+Q('.000001') < Q('.034')
    assert Q('.817')**2 > Q(2,3)
    bad = Q('.034')+2*PI/3*Q('.1')*Q('.817')
    assert Q('.034')**2 + 2*bad**2 < Q('.087')
    print("Packet field distance < .034, signed energy error < .087")

    # d exp(1-d) for all d in [.89,1.11]. Taylor bounds at the ends.
    h = Q('.11')
    assert (1-h)*sum(h**j/factorial(j) for j in range(5)) > Q('.993')
    assert (1+h)*sum((-h)**j/factorial(j) for j in range(6)) > Q('.993')
    assert h/(1-h) < Q('.124')
    force = Q('2.718282')*C/(4*Q('3.141592')*10**6*LO)
    assert force < Q('37.45')
    impulse = Q('37.45')*Q('.0102')+Q('.000001')
    assert impulse < Q('.382')
    assert Q('3.01')*Q('.124')/LO + impulse + Q('.0501') < Q('.65')
    mean = Q('.1')*(Q(1,6)-5/(8*PI**2))
    error = 2*impulse*mean + 2*Q('.65')/2000 + 2*(PI/200)**2
    assert error + Q('.000001') < Q('.0092')
    # Ringdown tails from periodic reuse, period 24. The sampled gaps
    # from old pulses are at least 22+24j, j >= 0.
    assert 2*80*22/Q('2.718')**22 < Q('.00001')
    print("Self impulse < .382, velocity < .65, tracking plus self error < .0092")
    print("Two-stage correct output lower bounds, millionths")
    for m in (1,3):
        def response(x):
            return 2*x/(1+x*x)
        box = Q('.24')+Q('3.01')*Q('.007')
        shift = Q('.0051')
        low, high = (m-box)/HI-shift, (m+box)/LO+shift
        assert low > 0 and (low>1 or high<1)
        v = sorted(map(response,(low, high)))
        delta = Q('.0092')+Q('.00701')
        y = 2*(v[0]-delta)/HI-shift, 2*(v[1]+delta)/LO+shift
        footer = min(map(response,y))-Q('.0092')
        assert footer > Q('.966')
        print(m, int(10**6*footer))

    # Free radial separation, one control at the axial clock time T=14.
    # Bound smooth remainder derivatives and proper-length correction.
    assert Q('23.999')/Q('1.01')**2-Q('.05') > 23
    assert Q("24.1")*Q(".00105") < Q(".026")
    assert (23-2*Q('.026')*29)*Q('42.67e-9')*Q('.01')/Q('3.55e-9')>Q('2.5')
    print("Near-axis radial test exceeds 2.5 detuning units at readout")


def replay():
    cases = np.array(list(product([0.,.1,.95,1.,1.1,1.9,2.,2.1],[-1.,1.],[-1.,1.])))
    counts, left, right = cases.T
    truth = np.where(counts[:,None]<1.5,-np.array([left,right]).T,1.)
    target = -np.repeat(truth,2,axis=1)
    for order in [16,32,64,96]:
        readings = [incident(n,order=order) for n in counts[::4]]
        print("Hermite and Legendre order",order,"signed energies",
              *(f"{sum(x[1]):.9f}" for x in readings))
        if order >= 32:
            assert min(abs(sum(x[1])) for x in readings) > .94
            assert max(x[2] for x in readings) <= 1+1.e-7
    print("cells, common shift, imbalance, delay, offset(m), max child and grandchild errors")
    last = None
    for cells,d,eps,delay,off in [(512,0.,0.,1.,0.),(512,.005,.0001,.99,0.),
                                  (1024,.005,.0001,.99,0.),(2048,.005,.0001,.99,0.),
                                  (512,-.005,-.0001,1.01,0.),(512,.5,0.,1.,0.),
                                  (512,0.,0.,.2,0.),(512,0.,0.,1.,6.)]:
        a,b,c = tree(counts,left,right,cells=cells,epsilon=eps,common=d,
                     delay=delay,offset=off)
        errors = np.max(abs(b-truth)),np.max(abs(c-target))
        print(cells,d,eps,delay,off, *(f"{x:.9g}" for x in errors))
        if d==.005:
            full = np.hstack((b,c))
            if last is not None:
                print("max integral change",f"{np.max(abs(full-last)):.4g}")
                assert np.max(abs(full-last)) < 2.e-6
            last = full
        if abs(d)<=.005 and delay>.9 and off==0.:
            assert max(errors)<.01
        else:
            assert max(errors)>.2
    # Zero detuning with no self
    # imbalance gives zero rail difference. Common shift breaks symmetry
    # of the two intracavity powers when the coordinate is displaced.
    t,v = stage([0.,0.])
    assert np.max(abs(v))==0
    print("SI X0 mass unit-energy peak-pump self-coefficient",
          *(f"{x:.10g}" for x in (X0,K/OMEGA**2,UNIT,4*UNIT*OMEGA/.1,SELF)))
    print("period(s), gate J, average W",24/OMEGA,5*UNIT,5*UNIT*OMEGA/24)
    for temp in [300.,4.,.1]:
        print("K and thermal RMS in X0",temp,sqrt(1.380649e-23*temp/K)/X0)
    for time in [-11.,0.,14.,50.,99.]:
        dist = tidal(time)
        print("Arrival label, radial, tangent, trace mean in detuning units",
              time,*(f"{x:.9g}" for x in [*dist,np.mean(dist)]))
    assert tidal()[0] > 2.5 and abs(np.mean(tidal())) < .0003
    for n in [0.,1.,2.]:
        a,b,c = tree([n],[-1.],[1.])
        print("count",n,"contrast, two children and four grandchildren",
              *(f"{x:.8f}" for x in np.r_[a,b[0],c[0]]))


if __name__ == '__main__':
    bounds()
    replay()
