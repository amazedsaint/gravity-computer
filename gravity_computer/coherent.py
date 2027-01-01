"""Complex envelope targets. Prescribed path gains, no spacetime or energy model.

Each path maps (a,b,c) to a*b*conjugate(c). A gain of one means the
nominal complex coefficient, including its sign and any required amplification.
"""

from cmath import isfinite
from dataclasses import dataclass


@dataclass(frozen=True)
class Paths:
    """Multipliers of the four NAND terms and three return terms, in formula order."""
    mix: tuple[complex, ...] = (1, 1, 1, 1)
    restore: tuple[complex, ...] = (1, 1, 1)

    def __post_init__(self):
        if len(self.mix) != 4 or len(self.restore) != 3:
            raise ValueError("expected four mixing and three return paths")
        if not all(map(isfinite, (*self.mix, *self.restore))):
            raise ValueError("non-finite path gain")

    @property
    def drift(self):
        return max(abs(g - 1) for g in (*self.mix, *self.restore))


def cubic(a, b, c):
    return a * b * c.conjugate()


def port(x: complex, y: complex, paths: Paths = Paths()) -> complex:
    """One signed NAND port. The numeral 1 denotes a normalized reference arm."""
    a, b, c, d = paths.mix
    f = (a*cubic(x, y, 1) - b*cubic(x, 1, 1)
         - c*cubic(1, y, 1) - d*cubic(1, 1, 1)) / 2
    h, j, k = paths.restore
    value = h*cubic(f, 1, 1) + (j*cubic(1, 1, f) - k*cubic(f, f, f)) / 2
    if not isfinite(value):
        raise ValueError("non-finite output")
    return value


def fork(x: complex, y: complex, left: Paths = Paths(), right: Paths = Paths()):
    """Independent path errors at two prescribed ports. No wire decoding."""
    return port(x, y, left), port(x, y, right)


def worst_error(radius: float, drift: float) -> float:
    """Sharp uniform error in the model with independent complex gain disks.

    Radius bounds each absolute input error. Drift bounds each |multiplier-1|.
    Supports Fraction for exact arithmetic.
    """
    if not all(isfinite(t) and t >= 0 for t in (radius, drift)):
        raise ValueError("expected finite nonnegative bounds")
    d = 2*radius + radius**2/2 + drift*(2+radius)**2/2
    return ((3+d)*d*d + drift*(3*(1+d) + (1+d)**3))/2


def extremal_paths(drift):
    """An attaining choice for x = y = -1-radius."""
    return Paths((1+drift, 1+drift, 1+drift, 1-drift),
                 (1-drift, 1-drift, 1+drift))
