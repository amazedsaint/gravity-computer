"""Unseparated receivers and a spatially translated pump. See docs/Bright.md."""
from dataclasses import dataclass
from math import isfinite, log, pi, sqrt
from .energy import C, energy_unit


@dataclass(frozen=True)
class Bright:
    scaled_shift: float
    probe_ratio: float
    signal_ratio: float


def bright(shift_m: float = 3.e7, pump_j: float = 1.431e19, probe_j: float = 1.431e19,
           frequency_hz: float = 900., radius: float = .002) -> Bright:
    """Upper bounds on the smaller of two orthogonal output differences.

    Only the signed cubic channel is included. Normalize by the fixed incident
    probe or by the difference of the two translated pump symbols. For identical
    symbols the output difference is zero and both entries return zero.
    """
    if (any(isinstance(x,bool) or not isfinite(x) for x in
            (shift_m,pump_j,probe_j,frequency_hz,radius)) or shift_m<0
            or min(pump_j,probe_j,frequency_hz)<=0 or not 0<radius<=.002):
        raise ValueError('need nonnegative distance, positive joules and Hz, radius in (0, .002]')
    unit = energy_unit(frequency_hz)
    y = radius*shift_m*(2*pi*frequency_hz/C)
    if not isfinite(y) or not isfinite(unit) or (shift_m and y==0):
        raise ArithmeticError('displacement or energy scale outside floating range')
    if not y:
        return Bright(0.,0.,0.)
    a = 1-radius**2
    z = y*sqrt(2/(1+sqrt(a)))*(1+radius)/sqrt(a)
    j = z if z<=2 else 2+2*log(z/2)
    # The angular estimate uses the pump cap. The symbol estimate instead
    # integrates the two-body measure at fixed total momentum.
    factor = 8*pi*pi*(1+radius)/sqrt(2)
    probe = factor*j/a**2*(pump_j/unit)
    signal = factor/a*(pi*pi+2*log(max(1.,y*(2/pi))))*sqrt(pump_j)*sqrt(probe_j)/unit
    if not isfinite(probe+signal) or min(probe,signal)<=0:
        raise ArithmeticError('bound outside floating range')
    return Bright(y,probe,signal)
