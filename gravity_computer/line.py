"""Size and conditional error budget of the loaded line in docs/Line.md."""
from dataclasses import dataclass
from math import sqrt
from .sampling import read_margin


@dataclass(frozen=True)
class LineBudget:
    wheels: int
    writes: int
    slots: int
    span_m: float
    payload_kg: int
    orbital_kg_m2: float
    frame_kg_m2: float
    hours: float
    continuous_light_j: float
    signed_lower: float
    guard_risk: float
    sufficient: bool


def line_budget(width: int = 4, words: int = 1, skew_us: float = .8,
                pointing_nrad: float = 97.23) -> LineBudget:
    """Plan a run with one thermal initialization and external operand reloads.

    The chosen inertia is 400/357 times the orbital contribution. Error is
    a union bound on specified bath and photon events, not device reliability.
    The rigid, instantaneous Newtonian model does not justify large machines.
    """
    if (type(width) is not int or type(words) is not int or
            not 4 <= width <= 10**6 or not 1 <= words <= 10**12):
        raise ValueError('require 4 to 10^6 bits and 1 to 10^12 words')
    n = 8*width+3
    reads = 53*width*words
    units = 34*(32*width+2)*words
    seconds = units*sqrt(2300)
    orbit = n*(n*n-1)/48
    level = read_margin(skew_us, pointing_nrad)
    risk = min(1., reads*2.28e-23+n*(1+units)*1e-120)
    return LineBudget(n, reads, 4792*reads, (n-1)/4, 4*n, orbit, orbit*400/357,
                      seconds/3600, 20e-6*n*seconds, level, risk, level >= 10)
