"""First-order light time in a freely falling longitudinal test bar.

A smooth interior strain is integrated separately behind each wavefront.
Time and distance in metres. The two returned terms are in detuning units.
"""
from math import isfinite, pi
import numpy as np
from scipy.special import roots_legendre
from .bundle import axes, DEPTH, PHASE, SCALE
from .impulse import C, LENGTH, SPEED
from .recoil import KAPPA, GAIN

Z = 10.
L = LENGTH
FRONTS = ((DEPTH-Z,-DEPTH),(DEPTH+Z,DEPTH),(3*DEPTH-Z,DEPTH))


def _strain(p,v,w,b,emission):
    """Interior free strain divided by gravitational length, inverse metres."""
    # Differentiate with respect to squared transverse separation at fixed w.
    h = 1e-20
    v = v + 1j*h
    r = np.sqrt(b*b+v)
    delta = (w-b)-v/(r+b)
    if emission:
        coeff = -delta/v+delta*(w+r)/(4*r**3)
        metric = -.5/r
    else:
        coeff = metric = 0.
        for k,beta in ((2.,.5),(-1.,0.),(-1.,1.)):
            q = 1-beta**2
            start = np.sqrt((b+beta*r)**2+q*v)
            end = np.sqrt((b+beta*w)**2+q*v)
            slope = beta*(b+beta*r)/start
            tail = q*delta**2/(start**2*(end+start+slope*delta))
            coeff -= k*(1+beta**2)*(delta/(r*start)+tail)/4
            metric += k*q/(4*end)
    return coeff.real+2*p*p*coeff.imag/h+np.real(metric)


def response(lag, *, speed=SPEED, radius=.30, copies=12, imbalance=0.,
             orientation=0., count=2.1, nodes=24, split=True):
    """Return free radar shift and additive elastic shift. Fixed source geometry.

    Lag measured from ct = 14 in units of 1/omega. Setting split=False
    intentionally leaves front crossings unresolved for a quadrature control.
    """
    if (not all(map(isfinite,(lag,speed,radius,imbalance,orientation,count)))
            or not L<radius<1 or not 0<speed<C or not 0<=imbalance<=1
            or not 0<=count<=2.1 or type(nodes)!=int or nodes<4):
        raise ValueError('invalid source, arm or quadrature')
    phi = axes(0.,copies)
    along = radius*np.cos(np.r_[phi,phi+pi,0.,pi]-orientation)
    weights = np.r_[np.full(copies,(1-imbalance)/copies),imbalance/2,imbalance/2]
    z,g = roots_legendre(nodes)
    t = 14+lag/KAPPA
    v = speed/C

    def path(start,slope):
        # Integrate e(x,start+slope*x) over the half bar.
        total = 0.
        for b,origin in FRONTS:
            w0 = start-origin
            if max(w0,w0+slope*L)<=b:
                continue
            def behind(x):
                d2 = radius**2+x*(x-2*along)
                return (w0-b)+slope*x >= d2/(np.sqrt(b*b+d2)+b)
            lo,hi = np.zeros_like(along),np.full_like(along,L)
            if split and min(w0,w0+slope*L)<np.hypot(b,radius+L):
                for _ in range(50):
                    m = (lo+hi)/2
                    left = behind(m) if slope<0 else ~behind(m)
                    lo,hi = np.where(left,m,lo),np.where(left,hi,m)
                if slope<0:
                    lo.fill(0.)
                else:
                    hi.fill(L)
            x = ((hi+lo)[:,None]+(hi-lo)[:,None]*z)/2
            p = x-along[:,None]
            d2 = radius**2+x*(x-2*along[:,None])
            w = w0+slope*x
            e = _strain(p,d2,w,b,origin<0)
            if not split:
                e = np.where(w>=np.sqrt(b*b+d2),e,0.)
            total += np.sum(weights*(hi-lo)*np.sum(e*g,axis=1))/2
        return total

    free = (path(t-2*L,1.)+path(t,-1.))/2
    elastic = 0.
    j = 0
    while t-L-2*j*L/v > -Z:
        a = t-L-(2*j+1)*L/v
        elastic -= (-1)**j*(path(a,1/v)+path(a,-1/v))
        j += 1
    scale = count*PHASE/SCALE*GAIN/L
    return free*scale,elastic*scale


def pulse(lag, *, width=.03, speed=SPEED):
    """End displacement per J/Z, J the delivered momentum, Z the impedance.

    Equal outward kicks at both ends. Cosine-squared force, full ct width.
    Zero at the rising edge, unit plateau, opposite sign after one echo.
    """
    if not (isfinite(lag) and isfinite(speed) and 0<speed<C and 0<width<2*L*C/speed):
        raise ValueError('short positive pulse and subluminal sound required')
    t = lag/KAPPA
    dt = 2*L*C/speed
    def step(a):
        x = min(1.,max(0.,a/width+.5))
        return x-np.sin(2*pi*x)/(2*pi)
    if t < dt-width/2:
        return step(t)
    # The latest returning copy changes the preceding plateau by two units.
    j = int((t+width/2)//dt)
    return (-1)**j*(2*step(t-j*dt)-1)
