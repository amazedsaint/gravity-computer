"""Mechanical rates and the final shutter comparison in a seven-wheel word."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gravity_computer.thermal import bath, N
from yaw_bounds import exp_lower


def forced():
    # Cauchy on the third Laguerre polynomial under the exponential density.
    p = [1,-3,F(3,2),F(-1,6)]
    assert sum(a*b*factorial(i+j) for i,a in enumerate(p) for j,b in enumerate(p))==1
    alpha = F('.0175')
    h = F('5.14')/(1-alpha*F('5.14')*F('1.28'))
    assert h<F('5.81')
    # Root and residue enclosures from yaw_bounds.py.
    assert F('.01')/(F('.88178356')*F('1.15408936'))<F('.1')**2
    slow = 2*F('.000547')*F('.1')/(F('.0245')*exp_lower(33*F('.0245')))
    fast = 2*220*F('1.155')/(F('.88')*exp_lower(33*F('.88')))
    double = 33/(alpha*exp_lower(F(33)))
    assert slow+fast+double < F('.0021')
    peak = F('.0161')*F('5.81')*F('.394')/(1-F('.00000644'))
    assert peak<F('.037')
    late = F('.0161')*(F('.786')*F('.0021')+F('5.81')*F('.00048'))+F('.00000644')*F('.037')
    assert late<F('.000072')
    wheel = late+2/exp_lower(F(1))*(2232+F('.15')*F('97.23'))/10**7+F('.4')*33/exp_lower(F(33))
    bob = late+F('.000348')*F('.037')
    assert F('47.95')**2<2300
    rates = [v*10**6/F('47.95') for v in (wheel,bob)]
    print('forced norm tail peak late',*(f'{float(v):.9g}' for v in (h,slow+fast+double,peak,late)))
    print('forced wheel reference urad/s',*(f'{float(v):.8f}' for v in rates))
    assert max(rates)<F('4.96')


def speed():
    # Absolute inverse mass and upper diagonal spring and drag.
    m = [F(1)]*7+[F(2,23)]*7
    j = F(10000,23)
    q = np.diag([1/x for x in m]+[F(0)])+1/j
    omega = [F(1)]*7+[F('1.0001')]*7
    l = np.diag([x*w*w for x,w in zip(m,omega)]+[j/100])
    c = np.diag([2*x*w for x,w in zip(m,omega)]+[j/20])
    a = F('1.380649e-23')*300/F('1e-5')
    v = [a*max(z.diagonal()[:14]) for z in (q,2*q@c@q,q@(l+c@q@c)@q)]
    ceilings = [F('4.8e-15'),F('1.92e-14'),F('2.4e-14')]
    print('speed variances initial Brownian drift',*(f'{float(t):.10g}' for t in v))
    assert all(x<y for x,y in zip(v,ceilings))
    for ratio in [.9999,1,1.0001]:
        A,S,Q = bath(rates=[ratio]*7)
        measured = [max(np.diag(z)[N:N+14]) for z in (S,Q,A@S@A.T)]
        assert all(x<float(y) for x,y in zip(measured,ceilings))
    d = F(1,16)
    roots = [F('6.93e-8'),F('3.465e-8'),F('1.37e-8')]
    assert all(x*x>=y for x,y in zip(roots,[ceilings[0],d*ceilings[1],2*d*d*ceilings[2]]))
    thermal = 12*sum(roots)*10**6/F('47.95')
    prob = 160*F('7.415')/sum(F(72)**n/factorial(n) for n in range(181))
    print('thermal speed urad/s union', f'{float(thermal):.8f}', f'{float(prob):.9g}')
    assert thermal<F('.030') and prob<F('6.4e-29')


def latch():
    from gravity_computer.sampling import read_margin
    gap = F('.695')*F('9.723e-6')-2*F('97.23e-9')-F('5e-6')*F('.0021')
    d = F('.00048')
    eps = (1+d/(49+d))*F('1.00002')-1
    drive = 12500*F('.98')**2*((157*F('.983')-F('.112'))*gap-
                              2*eps*(1+F('.112')**2))-F('.2')-F('.790126')
    end = drive-(21+drive)/sum(F('9.99')**j/factorial(j) for j in range(40))
    assert end>F('10.41539') and abs(read_margin()-float(end))<1e-10
    print('five reads gap urad noisy drive latch',*(f'{float(t):.8f}' for t in (gap*10**6,drive,end)))
    for skew in [.8,2.,3.,100.]:
        print('skew us guaranteed h',skew,f'{read_margin(skew):.8f}')


def expose(data, sites, size, dt, skew, rng):
    """Integrate one final read window. Pass rng=None for mean currents."""
    from scipy.special import erf
    from gravity_computer.balanced import TIME
    counts = 8e-6*.002/1.602176634e-19
    decay = np.exp(-.01/(.1*TIME))
    holds = (1-decay)*decay**np.arange(4791,-1,-1)
    # One 10 ms slot per hold. The last full exposure finishes 30 ms
    # before the read ends. Include 20 ms of processing before the hold.
    right_end = TIME-.03-.01*np.arange(len(holds)-1,-1,-1)
    offset = skew*1e-6
    def current(j, right, bright_first):
        # Linear interpolation on the mechanical grid, midpoint
        # evaluation separately on the common and exclusive pieces.
        def light(times):
            s = times/(TIME*dt)
            i = s.astype(int)
            t = (s-i)[:,None,None]
            x = data[:,:,j]
            angle = (1-t)*x[i]+t*x[i+1]
            v = (50 if right else -50)*np.tan(2*angle)
            b = np.sqrt(2.)
            return .5*erf(3*b)*(erf(b*(3-v))-erf(b*(.01-v)))
        common = light(right_end-.001-offset/2)
        edge = light(right_end-offset/2-(0 if right else .002))
        f = offset/.002
        power = 1.02 if bright_first != right else .98
        value = .98*(1-f)*common+power*f*edge
        return rng.poisson(value*counts)/counts if rng is not None else value
    r,l = (current(sites,flag,True) for flag in [True,False])
    u,v = (current(np.add(sites,size),flag,False) for flag in [True,False])
    drive = np.clip(25000*(r*v-l*u),-20,20)
    return np.tensordot(holds,drive,axes=1)


def trajectory():
    from gravity_computer.thermal import transition
    from gravity_computer.balanced import TIME
    from thermal import run, target, LEVEL, RATES
    rng = np.random.default_rng(4372)
    _,cov,_ = bath(300.,RATES)
    phi,s = transition(1/32,300.,RATES)
    start = rng.standard_normal((16,2*N))@np.linalg.cholesky(cov).T
    noise = rng.standard_normal((272*32,16,2*N))@s.T
    signs = target()

    def trial(dt, coupling, skew, shot):
        rng = np.random.default_rng(331)
        speed_seen = []
        def reader(data, sites):
            speed_seen.append(np.max(abs(data[:,:,np.r_[sites,np.add(sites,7)]+N]))*1e6/TIME)
            return expose(data, sites, 7, dt, skew, rng if shot else None)
        _,voltage,angles = run(noise,start,dt,coupling,reader=reader)
        wrong = int(np.sum(angles*signs<0))
        misses = int(np.sum(abs(angles-LEVEL*signs)>.001))
        print('clocked dt gravity skew shot sign level minimum speed',dt,coupling,skew,shot,wrong,misses,
              f'{np.min(voltage*signs):.7f}',f'{max(speed_seen):.7f}',flush=True)
        return voltage,misses

    fine,bad = trial(1/16,1,.8,False)
    assert bad==0
    noise = noise[::2]@phi.T+noise[1::2]
    coarse,bad = trial(1/8,1,.8,False)
    assert bad==0
    print('clocked max change',f'{np.max(abs(fine-coarse)):.8f}')
    for g,skew in [(1,.8),(0,.8),(1,100.)]:
        _,bad = trial(1/8,g,skew,True)
        assert (bad==0)==(g==1 and skew==.8)


if __name__=='__main__':
    forced()
    speed()
    latch()
    trajectory()
