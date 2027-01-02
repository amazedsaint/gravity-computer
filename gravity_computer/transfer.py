"""Observables for a single forward cubic channel. See docs/Transfer.md."""
from dataclasses import dataclass
from math import isfinite, sqrt
from .energy import energy_unit


@dataclass(frozen=True)
class Forward:
    relative_energy: float
    smaller_gain: float
    unity_j: float


def forward_bound(pump_j: float = 2.862e19, frequency_hz: float = 900.,
                  radius: float = .002) -> Forward:
    """Bound the probe energy interference term and transfer to two dark ports.

    A single pump spectrum may overlap itself fully. All rails are inside
    the stated balls. For the second bound a great circle separates the
    incident probe from the union of the two disjoint receiving patches.
    """
    if (any(isinstance(x,bool) or not isfinite(x) for x in (pump_j,frequency_hz,radius))
            or pump_j < 0 or frequency_hz <= 0 or not 0 < radius <= .002):
        raise ValueError('need nonnegative pump joules, positive Hz and 0 < radius <= .002')
    unit = energy_unit(frequency_hz)
    floor = unit*(sqrt(2)/125)
    if not 0 < floor < float('inf'):
        raise ArithmeticError('energy scale outside floating range')
    gain = pump_j/floor
    energy = 80*(pump_j/unit)*radius*radius
    if not isfinite(energy+gain) or (pump_j and min(energy,gain) == 0):
        raise ArithmeticError('bound outside floating range')
    return Forward(energy,gain,floor)


def forward_symbols(total_j: float, frequency_hz: float = 900., *, both: bool = False) -> float:
    """Ceiling on the smaller of two cubic output-distance ratios.

    Use the larger combined pump plus probe energy of the two input words.
    Vary the pump against one fixed probe, or set both=True for a joint
    input difference measured in the direct sum. Both probe inputs must
    be separated from both empty receiving patches by one great circle.
    The two incident balls must each have fractional radius <= .002.
    """
    if type(both) is not bool:
        raise ValueError('both must be a boolean')
    gain = forward_bound(total_j,frequency_hz).smaller_gain
    result = gain*(2/sqrt(3) if both else 1.)
    if not isfinite(result):
        raise ArithmeticError('gain outside floating range')
    return result
