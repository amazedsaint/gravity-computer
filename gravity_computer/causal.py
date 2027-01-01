"""Necessary causal travel times from supports ending at x = ±1/2.

Conditional on uniform directional speed bounds over the whole relevant strip.
No interpolation of point samples and no extrapolation beyond the last slab.
"""

from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable

Number = int | float | Fraction
Slab = tuple[Number, Number, Number]
_HALF = Fraction(1, 2)


@dataclass(frozen=True)
class CausalBounds:
    """Distance budgets and first times at which a projected test permits entry.

    None rules out the corresponding event through duration under the supplied
    bounds. A finite time never establishes that an event occurs.
    """

    duration: Fraction
    rightward: Fraction
    leftward: Fraction
    overlap: Fraction | None
    left_entry: Fraction | None
    right_entry: Fraction | None

    @property
    def remaining_gap(self) -> Fraction:
        """Signed projected gap. Positive means separated through duration."""
        return 1 - self.rightward - self.leftward

    @property
    def local_overlap(self) -> Fraction | None:
        """Lower bound on a common arrival inside |x| ≤ radius."""
        if self.overlap is None or self.left_entry is None or self.right_entry is None:
            return None
        return max(self.overlap, self.left_entry, self.right_entry)


def _nonnegative(x: Number) -> Fraction:
    if isinstance(x, bool) or not isinstance(x, (int, float, Fraction)):
        raise ValueError("expected a nonnegative finite number")
    try:
        value = Fraction(x)
    except (OverflowError, ValueError) as exc:
        raise ValueError("expected a nonnegative finite number") from exc
    if value < 0:
        raise ValueError("expected a nonnegative finite number")
    return value


def causal_bounds(slabs: Iterable[Slab], speed_error: Number = 0,
                  radius: Number = Fraction(3, 8)) -> CausalBounds:
    """Integrate consecutive (duration, +x cap, -x cap) slabs starting at t=0.

    Add speed_error to EACH nonnegative cap. Entry names refer to the starting
    side. The target is projected onto [-radius, radius]. Results use exact
    rational arithmetic on the supplied values, including binary float inputs.
    """
    error = _nonnegative(speed_error)
    distance = _HALF - _nonnegative(radius)
    if distance < 0:
        raise ValueError("target radius must be between 0 and 1/2")

    elapsed = right = left = Fraction(0)
    left_entry = right_entry = Fraction(0) if distance == 0 else None
    overlap = None
    for duration, plus, minus in slabs:
        dt = _nonnegative(duration)
        if not dt:
            raise ValueError("slab durations must be positive")
        vp = _nonnegative(plus) + error
        vm = _nonnegative(minus) + error
        next_right = right + dt * vp
        next_left = left + dt * vm

        # A first crossing within this slab implies a strictly positive rate.
        if left_entry is None and next_right >= distance:
            left_entry = elapsed + (distance - right) / vp
        if right_entry is None and next_left >= distance:
            right_entry = elapsed + (distance - left) / vm
        if overlap is None and next_right + next_left >= 1:
            overlap = elapsed + (1 - right - left) / (vp + vm)

        elapsed += dt
        right, left = next_right, next_left

    if not elapsed:
        raise ValueError("supply at least one slab")
    return CausalBounds(elapsed, right, left, overlap, left_entry, right_entry)
