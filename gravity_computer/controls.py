"""Force attribution for torsion balances. SI units, angles in radians."""
from math import cos, sin, pi, sqrt, isfinite
import numpy as np
from .torsion import ARM, G, MASS, PITCH

COULOMB = 8.98755179e9
MATCH = MASS*sqrt(G/COULOMB)
SWAP = np.array([1]*4+[-1]*4)
DRIVE = np.array([1,-1,-1,1]*2)
WEIGHT = SWAP*DRIVE


def interactions(charges, gravity=True):
    """Attraction relative to gravity. Each site's two tips carry equal charge."""
    q = np.asarray(charges, float)/MATCH
    if q.ndim != 1 or not q.size or not np.isfinite(q).all():
        raise ValueError("one finite charge per site")
    return float(gravity)-np.outer(q,q)


def pair(phi, pitch=PITCH, receiver=0.):
    """Torque of two 1 kg source tips about the receiver axis."""
    if not all(map(isfinite, (phi, pitch, receiver))) or pitch <= 0:
        raise ValueError("finite angles and positive pitch required")
    total = 0.
    for i in (-1, 1):
        for j in (-1, 1):
            dx = pitch+ARM*(j*sin(phi)-i*sin(receiver))
            dy = ARM*(j*cos(phi)-i*cos(receiver))
            if dx*dx+dy*dy == 0:
                raise ValueError("coincident tips")
            total += i*ARM*(cos(receiver)*dx-sin(receiver)*dy)/(dx*dx+dy*dy)**1.5
    return G*MASS**2*total


def cross(phi, swap, pitch=PITCH, contrast=.8, receiver=0.):
    """Gravity of a cross with fixed combined 2 kg payload."""
    if swap not in (-1,1) or not 0 <= contrast <= 1:
        raise ValueError("swap must be a sign and contrast between zero and one")
    a = (1+swap*contrast)/2
    return a*pair(phi,pitch,receiver)+(1-a)*pair(phi+pi/2,pitch,receiver)


def estimate(readings):
    """Component odd under both reversals, in input units."""
    data = np.asarray(readings, float)
    if data.shape != (8,) or not np.isfinite(data).all():
        raise ValueError("eight finite, equally spaced readings required")
    return float(WEIGHT@data/8)


def signature(phi=.2, pitch=PITCH, contrast=.8):
    return estimate([cross(d*phi,s,pitch,contrast) for d,s in zip(DRIVE,SWAP)])
