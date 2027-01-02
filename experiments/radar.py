"""Independent direct light and clock quadrature with retarded mirror force."""
from pathlib import Path
from fractions import Fraction as Q
import sys
import numpy as np
from scipy.special import roots_legendre

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.radar import radar, paired_arm
from gravity_computer.recoil import KAPPA, GAIN, response


def direct(time, source, mode=4, epsilon=0., orientation=0., n=64, radius=.04, copies=None):
    """Fixed 1 cm arm inside a ring, away from fronts."""
    h, wt = roots_legendre(n)
    theta = np.arange(n)*(2*np.pi/n)
    if copies is None:
        weight = (1+epsilon*np.cos(mode*(theta+orientation)))/n
    else:
        theta = np.arange(copies)*(2*np.pi/copies)-orientation
        weight = np.full(copies,1./copies)
    along = radius*np.cos(theta)
    length = .01
    x = (h[:,None]+1)*length/2
    p = length-along
    d2 = p*p+(radius*np.sin(theta))**2
    total = 0.
    for b,end,segments in [
            (source-10,time+source,[(-2.,0.),(1.,-1.),(1.,1.)]),
            (source+10,time-source,[(2.,.5),(-1.,0.),(-1.,1.)]),
            (3*source-10,time-source,[(2.,.5),(-1.,0.),(-1.,1.)])]:
        if end<b:
            continue
        assert end-2*length > np.hypot(b,radius+length)
        r = np.sqrt(b*b+d2)
        delta = end-length-r
        for k,v in segments:
            q = 1-v*v
            def inv(u,dist2):
                return 1/np.sqrt((b+v*u)**2+q*dist2)
            # Include the derivative of the retarded step and the interior acceleration.
            start = inv(r,d2) if v!=-1 else (r+b)/d2
            impulse = delta*start/r
            t = r+(h[:,None]+1)*delta/2
            interior = q*delta/2*(wt @ ((end-length-t)*inv(t,d2)**3))
            total -= k*(1+v*v)/4*(weight @ (p*(impulse+interior)))
            for u in (end-x,end-2*length+x):
                ray = inv(u,radius**2+x*x-2*x*along)
                clock = (1+v*v)*inv(u,radius**2)/2
                total += k*length/8*(wt @ ((ray-clock) @ weight))
    return GAIN*total/length


def main():
    print("Free one-centimetre radar in detuning units. D, lag, finite, midpoint local, errors at 32 and 96 nodes")
    for source in (100.,500.,850.):
        for lag in (0.,1.,4.):
            time = 14+lag/KAPPA
            val = radar(time,source)
            errors = [abs(val-direct(time,source,n=n)) for n in (32,96)]
            print(source,lag,*(f'{x:.10g}' for x in [val,response(time-.01,source)[0],*errors]))
            assert errors[-1] < 2.e-9
    print("850 m, lag one. Mode, fractional density ripple, arm x, arm y, mean, direct error in x")
    time = 14+1/KAPPA
    for mode in (2,4,8):
        for epsilon in (1.e-6,1.e-5):
            args = dict(source=850.,mode=mode,epsilon=epsilon)
            x,y = [radar(time,orientation=o,**args) for o in (0.,np.pi/2)]
            err = abs(x-direct(time,n=96,**args))
            print(mode,epsilon,*(f'{v:.10g}' for v in [x,y,(x+y)/2,err]))
            assert err<2.e-9
            if mode==4 and epsilon==1.e-5:
                assert abs((x+y)/2)>.005
    print("Lag one, positive fourth harmonic giving 0.005 in the free arm")
    base = radar(time,850.)
    print(f'{(.005-base)/(radar(time,850.,epsilon=1.)-base):.10g}')


def arms():
    # Hypotheses on the read time and scale. Check the remaining constants
    # by rational arithmetic, without floating-point quadrature.
    t = 14+1/KAPPA
    assert .120 <= GAIN <= .121 and 978 <= t+10-.01 <= 979
    a = 840
    lower, upper = Q('.120'), Q('.121')
    low, high = lower*978*10000, upper*979*10000
    smooth = upper*Q('.05')**2*16/a**3
    assert smooth < Q('1e-9')
    assert Q(1,4)+Q(3,8)*Q(a+979,a)**2 < 3
    local = upper*Q((a+979)**2-a*a,4*a**3)
    assert local+smooth < Q('.00014')
    for count,n in [(1,7),(Q('2.1'),8)]:
        assert count*(low/(16**(n-1)-1)-smooth) > Q('.005')
        assert count*(high/(16**n-1)+local+smooth) < Q('.005')
    print("Rational caps. Smooth error, smooth total, seven arms at one, eight arms at 2.1")
    print(*(f'{float(v):.10g}' for v in
            (smooth,local+smooth,local+smooth+high/(16**7-1),
             Q('2.1')*(local+smooth+high/(16**8-1)))))
    print("Equally spaced arms, antipodal pair aligned with the first. N, finite, kick+midpoint")
    midpoint = response(t-.01,850.)[0]
    for n in range(2,10):
        values = [paired_arm(0.,np.pi*j/n,t) for j in range(n)]
        val = np.mean(values)
        formula = midpoint+GAIN*(t+10-.01)*10000/(16**n-1)
        print(n,f'{val:.11g}',f'{formula:.11g}')
        assert abs(val-formula) < 2.e-9
    readings = np.array([paired_arm(0.,theta,t) for theta in np.arange(7)*np.pi/7])
    print("Seven-arm values", ' '.join(f'{x:.9g}' for x in readings))
    biased = np.mean(readings)+1.e-8*(readings[0]-readings[3])
    print("Transfer 1e-8 of total weight from arm 3 to arm 0",f'{biased:.11g}')
    assert biased>.005


if __name__ == '__main__':
    main()
    arms()
