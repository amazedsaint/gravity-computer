"""Four coherent circular pilot templates on one flat collecting disk."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial, isfinite, isqrt, pi, sqrt

ORDER = 86


@lru_cache(maxsize=3)
def _moments(k2):
    # Coefficients of (2 J1(x)/x)^2 J0(k x) after removing (-1/4)^n/(n!)².
    return [sum(comb(n,j)**2*k2**(n-j)*F(comb(2*j+2,j+1),(j+1)*(j+2))
                for j in range(n+1)) for n in range(ORDER+1)]


def _entry(s,k2):
    z=s*s/4
    # Recurrence in the powers of z. Keep all arithmetic rational.
    v=F(0)
    for n,c in reversed(list(enumerate(_moments(k2)))):
        v=c*F(1,n+1)-v*z/(n+1)**2
    return z*v


def _root(a):
    scale=10**20
    return F(isqrt(int(a*scale**2)),scale)


def _bounds(s):
    d,b,h=(_entry(s,k) for k in (0,100,300))
    tail=F(400**(ORDER+1),factorial(ORDER+1)**2*(ORDER+2))
    radius=_root(h*h+3*b*b)
    # An entrywise remainder of tail perturbs an eigenvalue by at most 4 tail.
    small=min(d-h,d+h-radius)
    lo,hi=small-F(1,10**20)-4*tail,small+4*tail
    # Weighted phase correction from the finite width within each patch.
    shift=min(F('.232'),s/2*(F('.0232')+s*F('.232')))
    return d,b,h,lo,hi,_root(max(F(0),lo)),shift


@dataclass(frozen=True)
class PilotArray:
    radius_km: float
    self_energy: float
    center_ring: float
    ring_pair: float
    min_energy_lower: float
    noise_gain_upper: float
    affine_gain_upper: float | None


def pilot_array(size: float=.16, frequency_hz: float=900.) -> PilotArray:
    """Return Gram entries and conservative bounds for known angular modes.

    size = 2π f R times 0.0000999 / c. Input amplitudes use unit whole-plane
    norm per patch. Gain is from additive complex field error on the disk
    to coefficient error. The affine model assumes equal calibrated pilots.
    A missing affine bound means the perturbation test is inconclusive.
    """
    if any(isinstance(x,bool) or not isfinite(x) for x in (size,frequency_hz)) or not (
            .1<=size<=2 and 1e-6<=frequency_hz<=1e12):
        raise ValueError('need 0.1–2 for size and 1e-6–1e12 Hz')
    d,b,h,lo,_,sigma,shift=_bounds(F(str(size)))
    if sigma<=0:
        raise ValueError('unresolved pilot separation')
    def up(x):
        return (-(-x*10**8//1))/1e8
    radius=size*299792.458/(2*pi*frequency_hz*.0000999)
    return PilotArray(radius,float(d),float(b),float(h),float(lo*10**14//1)/1e14,
                      up(1/sigma),up(1/(sigma-shift)) if sigma>shift else None)
