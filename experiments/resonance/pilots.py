"""Finite solid-angle triggers, time-domain crossings and angular clock checks."""
from fractions import Fraction as F
from math import sin,cos,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer import pilot_clock, bright


def constants():
    # u=sin(theta)/sin(alpha), u²-e <= t <= u², u <= v <= (1+f)u.
    alpha=F('.001')
    loss=F('.00005')**2
    gap=alpha**2/2-alpha**4/24
    e,f=F('.005001'),F('.000000003')
    assert loss/(1-loss)<f
    assert alpha**2/4+loss/(gap*(1-loss))<e
    # Bound the negative mass of one, two or three ring weights.
    neg=max(e,(1+2*f+e)/3,(F('.5')+2*f+2*e)/3)
    assert 1+2*neg<F('1.671')
    assert 1+2*e+F(4,3)*e**2+F(2,3)*(2*f+f*f)<F('1.006')**2
    r=F('.002')
    band=F('1.0081')
    assert (2*r*r*(1+r))**2<((band-1)*F('.001'))**2*(1-r*r)
    factor2=4+band*F('3.141593')**2*F('1.006')**2/4
    assert factor2<F('2.553')**2
    ratio=bright().probe_ratio
    print('pilot constants',f'{float(1+2*neg):.10g}',f'{sqrt(float(factor2)):.10g}',
          f'{2.553*ratio:.10g}',f'{2.553*ratio*1.431e19:.10g}')


def ray(t,p):
    return np.array([sin(t)*cos(p),sin(t)*sin(p),-cos(t)])


def patch(axis):
    # Integrate a uniform cap in polar angle and azimuth, no centroid formula.
    e=np.cross(axis,[0.,1.,0.])
    e/=np.linalg.norm(e)
    f=np.cross(axis,e)
    nodes,w=np.polynomial.legendre.leggauss(16)
    a=.00005*(nodes+1)
    angles=np.arange(24)*pi/12
    radial=np.outer(np.cos(angles),e)+np.outer(np.sin(angles),f)
    directions=np.cos(a)[:,None,None]*axis+np.sin(a)[:,None,None]*radial
    return directions.reshape(-1,3),np.repeat(w*np.sin(a)/np.dot(w,np.sin(a))/24,24)


def clocks():
    axes=[ray(0,0)]+[ray(.001,j*2*pi/3) for j in range(3)]
    disks=[patch(n) for n in axes]
    moment=np.vstack([w@r for r,w in disks])
    geom=np.column_stack([np.ones(4),moment])
    gains=[]
    for angle in np.linspace(0,1,101):
        for phi in range(0,120,2):
            c=pilot_clock(angle,phi)
            q=ray(.001*angle,phi*pi/180)
            error=max(abs(c.weights@geom-[1,*q]))
            gains.append((error,c.gain,np.linalg.norm(c.weights)))
    values=np.max(gains,axis=0)
    assert values[0]<2e-14 and values[1]<1.671 and values[2]<1.006
    print('pilot grid',len(gains),*(f'{x:.11g}' for x in values))
    print('pilot condition',f'{np.linalg.cond(geom):.9g}')
    # Rescale the common delay by epsilon for a derivative test.
    momentum=np.array([.001,0.,.999999])
    shifts=[1-r@momentum for r,w in disks]
    c=pilot_clock(.8,35.)
    target=1-ray(.0008,35*pi/180)@momentum
    def pulse(x):
        return np.sinc((x-pi/2)/pi)**2
    edge=4/pi**2
    def flux(start):
        return quad(pulse,start,start+pi/2)[0]/pi
    def test(eps):
        t=[]
        for s,(_,w) in zip(shifts,disks):
            t.append(brentq(lambda x:w@pulse(x-eps*s)-edge,-.2,.2,xtol=1e-15))
        return np.array([flux(y-eps*target) for y in (0,t[0],c.delay(t))])
    predicted=(1-edge)/pi*np.array([-target,1-moment[0]@momentum-target,0])
    for eps in (.05,.01,.002):
        v=(test(eps)-test(-eps))/(2*eps)
        print('pilot derivative',eps,*(f'{x:.10g}' for x in v))
    print('pilot expected',*(f'{x:.10g}' for x in predicted))
    assert abs(v[0]-predicted[0])<2e-6 and abs(v[1]-predicted[1])<1e-12
    assert abs(v[2])<2e-12 and abs(v[1])>1e-8
    w=pilot_clock()
    print('pilot example',*(f'{x:.10g}' for x in w.weights),f'{w.delay([1,2,3,4]):.10g}')


if __name__=='__main__':
    constants()
    clocks()
