"""Windowed TT tensor projection between prescribed planes, in flat spacetime."""
from math import pi, sqrt, isfinite
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import j0, j1, jv
from .detuning import transfer, trim, PORTS
from .handoff import calibration, ROLL

C = 299792458
HZ = 900.
B = .0007
D = .0002
K = 2*pi*HZ/C
L = 3.e10
R = 50.
T = 16.


def _rule(n,lo,hi):
    q,w = leggauss(n)
    return lo+(hi-lo)*(1+q)/2, w*(hi-lo)/2


def _mask(r,s,radius,time,n,method):
    if method=='plane':
        x,w = _rule(n,0,radius)
        t,v = _rule(n,0,time)
        spatial = sqrt(11/pi)*3840*jv(6,x)/x**6
        temporal = (np.sinc(t/pi+.5)+np.sinc(t/pi-.5))/sqrt(2*pi)
        a = j0(np.outer(r,x))@(w*x*spatial)
        b = np.cos(np.outer(s,t))@(2*v*temporal)/sqrt(2*pi)
    elif method=='spectrum':
        # Integrated Bessel pair and time window. Stagger rules to avoid 0/0.
        p,w = _rule(n+1,0,1)
        z,v = _rule(n+1,-1,1)
        i,j = radius*r[:,None],radius*p[None,:]
        kernel = radius**2*(i*j1(i)*j0(j)-j*j1(j)*j0(i))/(i*i-j*j)
        a = kernel@(p*w*sqrt(11/pi)*(1-p*p)**5)
        b = time/pi*np.sinc(time/pi*(s[:,None]-z))@(v*np.cos(pi*z/2))
    else:
        raise ValueError('choose plane or spectrum')
    return a,b


def overlap(length=L, *, radius=R, time=T, delay=0., n=96, method='plane'):
    """Co-rotated positive-frequency projection. SI length and clock error.

    Radius and time are dimensionless half widths. Delay is a displacement
    of the receiver clock in seconds including its carrier reference.
    """
    if (not all(isfinite(t) for t in (length,radius,time,delay)) or
            length<0 or min(radius,time)<=0 or type(n) is not int or n<4):
        raise ValueError('finite nonnegative distance and positive windows required')
    r,w = _rule(n,0,1)
    s,v = _rule(n,-1,1)
    a,b = _mask(r,s,radius,time,n,method)
    u = 1+D*s
    transverse = (B*r[:,None])**2
    axial = np.sqrt(u**2-transverse)
    phase = -K*length*transverse/(u+axial)-2*pi*HZ*delay*u
    field = ((1+axial/u)/2)**2*np.exp(1j*phase)
    radial = 2*pi*r*w*a*sqrt(11/pi)*(1-r*r)**5
    return complex(radial@field@(v*b*np.cos(pi*s/2)))


def feed(seed=.68, *, length=L, **kwargs):
    """Run both conditional children on the two nominal projections.

    Other directions and negative frequencies are bounded separately.
    """
    params = dict(kappa=1,offsets=trim(1),phases=calibration())
    parent = transfer(seed,**params)
    z = overlap(length,**kwargs)*np.exp(2j*ROLL)*parent[PORTS]
    children = np.array([transfer(x,**params) for x in z])
    return z,children[:,PORTS]


def energy_unit(scale=1e-21):
    """Joules per |z|² before the narrow-band average of v times axial.

    The physical metric is scale*z*unit_profile plus its complex conjugate.
    Scale is not the peak strain or a prediction of nonlinear gain.
    """
    if not isfinite(scale) or scale<=0:
        raise ValueError('positive metric scale required')
    return C**3*(2*pi*HZ)*scale**2/(16*pi*6.67430e-11*(K*B)**2*D)
