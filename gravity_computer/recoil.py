"""Axial limit of the circular mean for a hollow emitter and two absorbers.

One control, absorber rest energy equal to the incident beam energy. Take
the transverse mean before the ring radius tends to zero. No point-source
worldline through a detector is used as a physical solution.
"""
from math import exp, expm1, pi
from scipy.integrate import quad
from .emission import C, SCALE, WAVELENGTH
from .impulse import LENGTH, OMEGA, X0

KAPPA = OMEGA/C
GAIN = SCALE*WAVELENGTH/(2*pi)*LENGTH/X0


def response(time, source=100., z=10.):
    """Free and critically damped displacement in detuning units.

    Time is ct in metres. The source location is varied at fixed energy.
    """
    if not -source<z<source:
        raise ValueError("receiver must be between emitter and near absorber")
    a = source-z
    t = max(time+z,0.)
    free = t*(t+2*a)/(4*a**3)
    x = KAPPA*t
    damped = (t*exp(-x)/(2*a*a)
              +(-expm1(-x)-x*exp(-x))/(2*KAPPA**2*a**3))
    w = time-source
    for b in (source+z,3*source-z):
        if w<=b:
            continue
        ratio = w/b
        free += (ratio-1)**2*(ratio+1)/(8*b*(ratio+2))
        def lag(u):
            return u*exp(-KAPPA*u)*(.25/b**3-.28125/(b+.5*(w-u))**3)
        damped += quad(lag,0.,w-b,epsabs=1.e-14)[0]
    return GAIN*free, GAIN*damped
