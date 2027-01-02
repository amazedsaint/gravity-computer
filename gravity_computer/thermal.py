"""Classical equilibrium baths on a seven-wheel, independently referenced fork.

Coordinate order is wheel angles, reference angles, frame yaw, then speeds.
Time is measured in sqrt(I/K). The noise process is the free linear part
of a pathwise decomposition. Commands and gravity enter the forced part.
"""
from math import erfc, exp, isfinite, pi, sqrt
import numpy as np
from scipy.linalg import block_diag, expm
from .yaw import BIAS, FRAME, INERTIA, K, REFERENCE, SITES, W, DRAG

KB = 1.380649e-23
RHO = REFERENCE/INERTIA
N = 2*SITES+1


def bath(temperature=300., rates=None):
    """Return dimensionless drift, stationary covariance and driving covariance."""
    return line_bath(SITES, FRAME, temperature, rates)


def line_bath(sites, inertia, temperature=300., rates=None):
    """Dense linear bath for a specified line. Inertia excludes local spins."""
    if (type(sites) is not int or sites<1 or isinstance(inertia,bool)
            or not isfinite(inertia) or inertia<=0):
        raise ValueError('positive station count and frame inertia required')
    size = 2*sites+1
    rates = np.ones(sites) if rates is None else np.asarray(rates, float)
    if (rates.shape!=(sites,) or not np.isfinite(rates).all() or min(rates)<=0
            or not isfinite(temperature) or temperature<=0):
        raise ValueError('positive temperature and matching positive reference rates required')
    spin = np.repeat([1.,RHO],sites)
    base = inertia/INERTIA
    mass = np.diag(np.r_[spin,base+spin.sum()])
    mass[-1,:-1] = mass[:-1,-1] = spin
    inv = np.linalg.inv(mass)
    omega = np.r_[np.ones(sites),rates]
    spring = np.diag(np.r_[spin*omega**2,base*W**2])
    drag = np.diag(np.r_[2*spin*omega,base*DRAG])
    zero = np.zeros_like(mass)
    drift = np.block([[zero,np.eye(size)],[-inv@spring,-inv@drag]])
    energy = KB*temperature/K
    return (drift, energy*block_diag(np.linalg.inv(spring),inv),
            2*energy*block_diag(zero,inv@drag@inv.T))


def transition(step, temperature=300., rates=None):
    """Exact free Gaussian step in distribution. Return transition and noise factor."""
    if not isfinite(step) or step<=0:
        raise ValueError('positive time step required')
    drift,cov,_ = bath(temperature,rates)
    phi = expm(step*drift)
    q = cov-phi@cov@phi.T
    return phi,np.linalg.cholesky((q+q.T)/2)


def crossing(z, duration=1., rate=1.):
    """Upper bound on either-sign excursions by a stationary unit Gaussian process."""
    if not all(isfinite(x) and x>=0 for x in (z,duration,rate)):
        raise ValueError('nonnegative threshold, duration and RMS rate required')
    z = min(z,30.)  # Conservative cap avoids a false zero from underflow.
    return min(1.,erfc(z/sqrt(2))+duration*rate/pi*exp(-z*z/2))


def risk(temperature=300., words=1, allowance=.075):
    """Union bound for the wheel guard and five final sensing windows per word.

    Allowance is expressed in bias units. This measures budget exceedance.
    The latch implication requires the design bounds in docs/Thermal.md.
    """
    if (type(words) is not int or words<1 or not isfinite(temperature)
            or temperature<=0 or not isfinite(allowance) or allowance<=0):
        raise ValueError('positive temperature, word count and allowance required')
    wheel = sqrt(KB*temperature/K)
    diff = wheel*sqrt(1+1/(RHO*.9999**2))
    physical = SITES*crossing(1.e-6/wheel,272*words,sqrt(1+INERTIA/FRAME))
    read = 5*words*crossing(allowance*BIAS/diff,1.,1.0001)
    return diff, min(1.,physical+read)
