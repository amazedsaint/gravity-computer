"""Packet selection by two Gaussian pumps in the frozen cubic transport model.

Coordinates are in units of the pump radius. The peak factor excludes the
carrier coupling, pump amplitudes and propagation phase. See docs/Shape.md.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import sqrt, pi
import numpy as np
from .exchange import CENTERS, V
from .handoff import frame, turn, TWISTS, PORTS


def geometry(arm, roll=None):
    """Exact child rotation and R-D. Roll is the tangent of half the angle."""
    if type(arm) is not int or arm not in (1,2):
        raise ValueError("arm must be 1 or 2")
    if roll is None:
        roll = TWISTS[arm-1]
    if isinstance(roll, bool) or not isinstance(roll,(int,float,Fraction)) or (
            isinstance(roll,float) and not np.isfinite(roll)):
        raise ValueError("finite half-angle tangent required")
    d,r = (np.array(CENTERS[j],object)*Fraction(1,85) for j in (1,PORTS[arm-1]))
    return frame(r)@turn(Fraction(roll))@frame(d).T, r-d


@dataclass(frozen=True)
class Selection:
    precision: np.ndarray
    peak: float
    norm_ratio: float
    round_overlap: float


def select(precision, arm, *, roll=None):
    """Propagate exp(-x.K.x/2) to the child's coordinates, without rescaling x."""
    if np.iscomplexobj(precision):
        raise ValueError("real precision required")
    k = np.asarray(precision,float)
    if (k.shape!=(3,3) or not np.isfinite(k).all() or
            not np.allclose(k,k.T,rtol=0,atol=1e-12) or np.linalg.eigvalsh(k)[0]<=0):
        raise ValueError("positive definite symmetric 3 by 3 precision required")
    u,v = geometry(arm,roll)
    u,v = u.astype(float),v.astype(float)
    w = v/np.linalg.norm(v)
    eye = np.eye(3)
    a = eye+(k+k.T)/2
    b = a@w
    q = u.T@(eye+a-np.outer(b,b)/(w@b))@u
    q = (q+q.T)/2
    q.setflags(write=False)
    peak = sqrt(2/(w@b))
    det = np.linalg.det
    ratio = peak*(det(k)/det(q))**.25
    overlap = det(q)**.25/sqrt(det((eye+q)/2))
    return Selection(q,peak,float(ratio),float(overlap))


def coupling(frequency_hz, radius_m, shared, local):
    """Magnitude multiplying the conjugated, selected envelope for either arm."""
    if any(isinstance(x,bool) or not isinstance(x,(int,float)) or
           not np.isfinite(x) or x<=0 for x in (frequency_hz,radius_m)):
        raise ValueError("positive finite frequency and radius required")
    if not all(np.isscalar(x) and np.isfinite(x) for x in (shared,local)):
        raise ValueError("finite pump coefficients required")
    k = 2*pi*frequency_hz/299792458
    return float(k*radius_m*sqrt(pi)*abs(V[0])*abs(shared)*abs(local)/(2*sqrt(68/25)))


ROLLS = (TWISTS,(1,-1))


def pair_norm(cosine):
    """Sharp L² norm before scalar multipliers for two consecutive selections."""
    if (isinstance(cosine,bool) or not isinstance(cosine,(int,float,Fraction))
            or not -1<=cosine<=1):
        raise ValueError("real cosine in [-1,1] required")
    s2 = 1-float(cosine)**2
    return sqrt(2/(2+s2+sqrt(s2*(8+s2))))
