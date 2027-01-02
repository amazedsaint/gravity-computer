"""Absolute-angle mechanics of grounded torsion mounts. See docs/Mounts.md."""
from math import isfinite
import numpy as np
from scipy.linalg import block_diag
from .thermal import KB, K, RHO

# Thick spherical shell, 8 to 10 cm radial extent, spin inertia 0.023 kg m².
SHELL_KG = .023/(.4*(.1**5-.08**5)/(.1**3-.08**3))


def mounted_bath(sites=7, omega=100., link=500., damping=1., rates=None):
    """Return drift, equilibrium covariance, noise covariance and input matrix.

    Coordinates are absolute angles of wheels, references, mounts, then their
    velocities. Input columns are local drives followed by gravitational
    torques divided by K. Gravity acts only on wheels. Each actuator reacts
    on its own mount. Time is in units of sqrt(2300) seconds.
    """
    if (type(sites) is not int or not 1 <= sites <= 128 or
            any(isinstance(x,bool) or not isfinite(x) for x in (omega,link,damping))
            or omega<=0 or link<0 or damping<=0):
        raise ValueError('need 1 to 128 sites, positive rate and damping and nonnegative link')
    rates = np.ones(sites) if rates is None else np.asarray(rates,float)
    if rates.shape!=(sites,) or not np.isfinite(rates).all() or min(rates)<=0:
        raise ValueError('one positive reference rate per mount required')
    w,b,p = np.split(np.eye(3*sites),3)
    u,v = w-p,b-p
    edges = np.diff(p,axis=0)
    spring = u.T@u+RHO*v.T@(v*rates[:,None]**2)+omega**2*p.T@p+link*edges.T@edges
    drag = 2*(u.T@u+RHO*v.T@(v*rates[:,None])+omega*damping*p.T@p)
    inv = np.diag(np.repeat([1.,1/RHO,1.],sites))
    zero = np.zeros_like(inv)
    a = KB*300/K
    drift = np.block([[zero,np.eye(3*sites)],[-inv@spring,-inv@drag]])
    inputs = np.vstack((np.zeros((3*sites,2*sites)),inv@np.vstack((u,w)).T))
    return (drift,a*block_diag(np.linalg.inv(spring),inv),
            2*a*block_diag(zero,inv@drag@inv),inputs)
