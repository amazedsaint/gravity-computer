"""Signed NAND screens for four rows at two preselected receiving ports."""

from dataclasses import dataclass
from math import dist, fsum, hypot, isfinite

TARGET = (-1, -1, -1, 1)  # rows 00, 01, 10, 11


@dataclass(frozen=True)
class PortScreen:
    """Signed mixed amplitude in child units and full relative errors per row."""

    mixed: float
    errors: tuple[float, ...]


@dataclass(frozen=True)
class TwoPortScreen:
    ports: tuple[PortScreen, PortScreen]
    tolerance: float

    @property
    def passes_direction(self) -> bool:
        """Necessary mixed-response condition, even with unequal output errors."""
        return all(abs(p.mixed - 0.5) <= self.tolerance for p in self.ports)

    @property
    def worst_error(self) -> float:
        return max(max(p.errors) for p in self.ports)

    @property
    def passes_waveform(self) -> bool:
        """Every supplied sample belongs to a row tested in the full vector norm."""
        return self.worst_error <= self.tolerance


def _four(values):
    values = tuple(values)
    if len(values) != 4:
        raise ValueError("expected four rows in order 00, 01, 10, 11")
    return values


def _positive(value):
    if not (isfinite(value) and value > 0):
        raise ValueError("expected a positive finite scale")
    return value


def screen_summaries(ports, epsilon: float, tolerance: float = 0.064) -> TwoPortScreen:
    """Use two (projection, relative error) pairs as saved by pump.py for 'child'.

    Projection is <X,T>/<T,T>. Errors are ||X - Y epsilon T||/(epsilon ||T||).
    Each sequence has four values. Both ports use the same epsilon and tolerance.
    """
    _positive(epsilon)
    if not (0 <= tolerance < 1):
        raise ValueError("expected a relative tolerance in [0,1)")
    left, right = ports

    def screen(port):
        projection, relative = port
        a, b, c, d = amps = tuple(x / epsilon for x in _four(projection))
        errors = _four(relative)
        for x, y, e in zip(amps, TARGET, errors):
            if not (isfinite(x) and isfinite(e) and e >= 0):
                raise ValueError("invalid projection or relative error")
            # Cauchy–Schwarz, allowing rounding of the stored statistics.
            if abs(x - y) > e + 1e-12 * max(1, e):
                raise ValueError("projected discrepancy exceeds full error")
        return PortScreen(fsum((a, -b, -c, d)) / 4, errors)

    return TwoPortScreen((screen(left), screen(right)), tolerance)


def screen_waveforms(ports, template, epsilon: float, tolerance: float = 0.064) -> TwoPortScreen:
    """Compare two sets of four real vectors with the same fixed child template.

    Flatten data in a common local frame. Include any quadrature square roots
    in both rows and template. No phase, time, amplitude or offset is fitted.
    """
    _positive(epsilon)
    target = tuple(epsilon * t for t in template)
    scale = _positive(hypot(*target))
    unit = tuple(t / scale for t in target)
    # Use the computed squared norm so an exact copy passes at zero tolerance.
    squared = fsum(t * t for t in unit)

    def summarize(rows):
        projection, errors = [], []
        for row, y in zip(_four(rows), TARGET):
            row = tuple(row)
            if len(row) != len(target) or not all(map(isfinite, row)):
                raise ValueError("expected finite vectors matching the template")
            projected = fsum((x / scale) * t for x, t in zip(row, unit)) / squared
            projection.append(epsilon * projected)
            errors.append(dist(row, (y * t for t in target)) / scale)
        return projection, errors

    left, right = ports
    return screen_summaries((summarize(left), summarize(right)), epsilon, tolerance)
