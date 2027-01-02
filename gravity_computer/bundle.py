"""Balanced angular sources for the free-arm and folded optical calculations."""
from math import pi, cos, sin, isfinite
import numpy as np
from .emission import SCALE, energy, fold
from .radar import radar
from .recoil import KAPPA

DEPTH = 850.
RADII = (1., 1.574914915, 4.)
PHASE = .252127192142
JOULES = energy()*PHASE/SCALE


def axes(phi=0., copies=12):
    if not isinstance(copies,int) or copies<2 or copies%2 or not isfinite(phi):
        raise ValueError("positive even copy count and finite rotation required")
    return phi+np.arange(copies//2)*2*pi/copies


def disturbance(lag=1., *, radius=.30, phi=0., copies=12, imbalance=0.,
                orientation=0., offset=0., count=2.1):
    """One free arm. An imbalance fraction moves to the aligned pair at zero."""
    if not 0<=imbalance<=1 or not 0<=count<=2.1:
        raise ValueError("invalid mass fraction or count")
    def reading(pair_angles):
        return radar(14+lag/KAPPA-offset, source=DEPTH, radius=radius,
                     orientation=orientation, directions=pair_angles)
    return count*PHASE/SCALE*((1-imbalance)*reading(axes(phi,copies))
                             +imbalance*reading([0.]))


def ports(count, *, radius=.30, phi=0., copies=12, offset=0.):
    """Normalized powers for three ideal folded rays. Coherent optics assumed."""
    if not 0<=count<=2.1 or not 0<radius<1:
        raise ValueError("invalid count or impact radius")
    directions = axes(phi,copies)
    delay = []
    for j,b in enumerate(RADII):
        value = 0.
        for angle in directions-j*2*pi/3:
            for r in [radius,-radius]:
                value += fold(b,source=DEPTH,s=offset,along=r*cos(angle),
                              across=r*sin(angle))/copies
        delay.append(value)
    field = np.exp(1j*PHASE*count*np.array(delay))
    return abs(np.fft.fft(field)/3)**2
