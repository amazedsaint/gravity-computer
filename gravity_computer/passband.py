"""Cubic gravitational energy interference in a causal averaging filter."""
from dataclasses import dataclass
from math import exp, isfinite, pi
from .energy import energy_unit


@dataclass(frozen=True)
class Passband:
    first_null_hz: float
    smooth_ratio: float
    variation_ratio: float
    relative_energy: float
    energy_j: float


def passband(seconds: float = 1., pump_j: float = 1.431e19, probe_j: float = 1.431e19,
             frequency_hz: float = 900., radius: float = .002) -> Passband:
    """Filter a complex probe by a rectangular moving average at its carrier.

    Output energy is integrated over the entire record. The bound is relative
    to total incident probe energy. No finite observation gate is assumed.
    """
    if (any(isinstance(x,bool) or not isfinite(x) or x<=0
            for x in (seconds,pump_j,probe_j,frequency_hz,radius)) or radius>.002):
        raise ValueError('need positive seconds, joules, Hz and radius at most 0.002')
    a = 1-radius**2
    power = pump_j/energy_unit(frequency_hz)
    smooth = 80*radius**2*(1+(1+radius)*2*pi*frequency_hz*seconds/3)*power
    variation = 4*pi**3/a*(2*radius+(1+radius)*(exp(2)-5))*power
    best = min(smooth,variation)
    if not isfinite(1/seconds+smooth+variation+best*probe_j) or min(best,best*probe_j)<=0:
        raise ArithmeticError('energy or time outside floating range')
    return Passband(1/seconds,smooth,variation,best,best*probe_j)
