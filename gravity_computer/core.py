"""Real two-rail modes with a specified nonlinear interaction.

A gate closes the energy budget by sending four signed coefficients into
separate history modes. This map is engineered. It is not an Einstein solver.
"""

from dataclasses import dataclass
from math import fsum, hypot, isclose, isfinite, sqrt


def _check_k(k: int) -> None:
    if not isinstance(k, int) or k < 2:
        raise ValueError("compression k must be an integer >= 2")


def _close(x: float, y: float) -> bool:
    return isclose(x, y, rel_tol=1e-11, abs_tol=1e-13)


@dataclass(frozen=True)
class Pulse:
    """Two real amplitudes in the local clock units of one wire."""

    zero: float
    one: float

    def __post_init__(self):
        if not (0.0 < self.energy < float("inf")):
            raise ValueError("a pulse requires finite, positive squared norm")

    @property
    def energy(self) -> float:
        """Multiply by k**(-level) for energy in the initial clock units."""
        return self.zero * self.zero + self.one * self.one

    def read(self) -> int:
        """Decode a final port by comparing rail intensities."""
        if abs(self.one) == abs(self.zero):
            raise ValueError("equal rail intensities give an ambiguous bit")
        return int(abs(self.one) > abs(self.zero))

    def close_to(self, other: "Pulse") -> bool:
        return _close(self.zero, other.zero) and _close(self.one, other.one)


def encode(bit: int, gain: float = 1.0, leak: float = 0.0) -> Pulse:
    """Place gain on the active rail and signed leakage on the other."""
    if bit not in (0, 1):
        raise ValueError("expected a bit")
    return Pulse(leak, gain) if bit else Pulse(gain, leak)


History = tuple[float, float, float, float]


@dataclass(frozen=True)
class GateResult:
    """Two child ports at the next level and a record at the input level."""

    k: int
    left: Pulse
    right: Pulse
    history: History

    def reverse(self) -> tuple[Pulse, Pulse]:
        """Reconstruct signed inputs, checking that both outputs agree."""
        _check_k(self.k)
        if len(self.history) != 4:
            raise ValueError("missing history amplitudes")
        energy = fsum(x * x for x in self.history)
        if not (energy > 0.0 and isfinite(energy)):
            raise ValueError("missing or invalid history")
        scale = sqrt(1.0 + 2.0 / (self.k * energy))
        x, y, z, w = (v * scale for v in self.history)
        a, b = Pulse(x, y), Pulse(z, w)
        check = nand(a, b, self.k)
        if not (self.left.close_to(check.left) and self.right.close_to(check.right)):
            raise ValueError("history and output ports disagree")
        return a, b


def nand(a: Pulse, b: Pulse, k: int = 8) -> GateResult:
    """Send B/||B|| to each child and retain the unused energy in history.

    B = (a1² b1², ||a||² ||b||² - a1² b1²). Pre-scaling each operand
    multiplies B by a common factor. Expanding the second component as
    three positive terms preserves small leakage close to the 11 corner.
    """
    _check_k(k)
    h = a.zero, a.one, b.zero, b.one
    energy = a.energy + b.energy
    if not (isfinite(energy) and energy > 2.0 / k and fsum(h) > 0):
        raise ValueError("gate needs positive amplitude sum and finite E > 2/k")
    x0, x1 = a.zero / sqrt(a.energy), a.one / sqrt(a.energy)
    y0, y1 = b.zero / sqrt(b.energy), b.one / sqrt(b.energy)
    first = (x1 * y1) ** 2
    second = fsum(((x0 * y0) ** 2, (x0 * y1) ** 2, (x1 * y0) ** 2))
    norm = hypot(first, second)
    output = Pulse(first / norm, second / norm)
    scale = sqrt((energy - 2.0 / k) / energy)
    history = tuple(v * scale for v in h)
    # Pulses are immutable. The two ports are costed and consumed separately.
    return GateResult(k, output, output, history)
