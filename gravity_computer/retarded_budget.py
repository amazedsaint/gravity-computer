"""Complete signed fifth-order vacuum coefficient. See docs/Crossings.md."""
from dataclasses import dataclass
from math import isfinite, log2, ceil, sqrt
from .energy import energy_unit


@dataclass(frozen=True)
class Crossings:
    levels: int
    coefficient: float
    smaller_gain: float
    unity_j: float


def crossings(pump_j: float, frequency_hz: float = 900., radius: float = .001) -> Crossings:
    """Bound the smaller of two weighted amplitude ratios at fixed combined energy.

    The signal is D. Budget two shared pumps and two fresh pumps per receiver.
    Both outputs are projections onto the isolated fifth-order bands. The bound
    includes the retarded intermediate field, with arbitrary external TT data.
    A gain ceiling above one is inconclusive. Floating evaluation only.
    """
    if (any(isinstance(v, bool) or not isfinite(v) for v in (pump_j, frequency_hz, radius))
            or pump_j < 0 or frequency_hz <= 0 or not 0 < radius <= .001):
        raise ValueError("need nonnegative pump joules, positive Hz and 0 < radius <= 0.001")
    if radius < 1e-75:
        raise ArithmeticError("radius too small for this floating evaluation")
    # Optimize the bound over even numbers of dyadic splits.
    n = ceil(log2(.010/(.0184*radius)))
    pole = 117000000*(.0092*n+.010*2.**(-n)/radius)
    regular = 3240000000*.0013*radius
    coefficient = 31000*(pole+regular)*radius**4
    unity = sqrt(32/coefficient)*energy_unit(frequency_hz)
    if not 0 < unity < float('inf'):
        raise ArithmeticError("unity energy outside floating range")
    gain = (pump_j/unity)**2
    if not isfinite(gain) or (pump_j and gain == 0):
        raise ArithmeticError("gain outside floating range")
    return Crossings(2*n, coefficient, gain, unity)
