"""Necessary arrival tests for two signed supports and two displaced pumps.

All four supports launch together. The timing refers to causal access to one
event, independent of the TT polarisations or any interaction strength.
"""
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable, Mapping

from .causal import Number, Slab, _nonnegative, causal_bounds

TimingSlab = tuple[Number, Number, Number, Number, Number]
_HALF = Fraction(1, 2)


def _offset(D: Number) -> Fraction:
    distance = _nonnegative(D)
    if distance <= _HALF:
        raise ValueError("the half-unit pump balls must be disjoint (D > 1/2)")
    return distance


def flat_contact(D: Number) -> Fraction:
    """First common causal access in any closed ball centered at the origin.

    Uses closed unit data balls at x=±3/2 and half-unit pumps at z=±D in
    Minkowski space with c=1. Smooth seeds may vanish at the contact point.
    """
    return max(_HALF, _offset(D) - _HALF)


def flat_pump_xy(D: Number) -> Fraction:
    """Return sqrt(3) K_xy/p at the origin at t=D in the linear limit.

    This is the single positive half-radius seed at +D with polarization
    (Tx-Ty)/sqrt(3) and launch factor 2p. It measures one component at one
    time. For the pair with signs c at -D and d at +D, multiply by d-c.
    """
    distance = _offset(D)
    return (1 - 80*distance**2) / (960*distance**3)


def flat_sphere_reachable(D: Number, radius: Number, t: Number) -> bool:
    """Is there a point on the sphere in all four causal futures at time t?"""
    d = _offset(D)
    r = _nonnegative(radius)
    time = _nonnegative(t)
    return (Fraction(9, 4) + r*r <= (1+time)**2
            and d*d + r*r <= (_HALF+time)**2)


@dataclass(frozen=True)
class TimingBounds:
    """Final projected gaps and lower bounds on times of common access.

    Each overlap ignores the target. closest_sq is the minimum squared distance
    to the joint projected rectangle at the end, or None for an empty rectangle.
    earliest includes projected entry tests but need not be attained.
    """
    duration: Fraction
    data_gap: Fraction
    pump_gap: Fraction
    data_overlap: Fraction | None
    pump_overlap: Fraction | None
    closest_sq: Fraction | None
    earliest: Fraction | None

    @property
    def excluded(self) -> bool:
        """Exclude the target ball throughout the covered interval under the caps."""
        return self.earliest is None


def timing_bounds(D: Number, slabs: Iterable[TimingSlab],
                  radius: Number = Fraction(3, 8), speed_error: Number = 0,
                  radius_error: Number = 0) -> TimingBounds:
    """Check one centered target under full-slab bounds in one time coordinate.

    Each slab is (dt, +x cap, -x cap, +z cap, -z cap). All caps bound causal
    velocities everywhere relevant, including possible detours. Add speed_error
    to all four caps, and radius_error to the radius. A finite earliest time
    leaves actual influence open. All arithmetic uses exact supplied fractions.
    """
    width = 2*_offset(D)-1  # pump gap, versus a unit gap for the data
    target = _nonnegative(radius) + _nonnegative(radius_error)
    delta = _nonnegative(speed_error)
    x: list[Slab] = []
    z: list[Slab] = []
    for dt, xp, xm, zp, zm in slabs:
        x.append((dt, xp, xm))
        # Express z in units of the initial pump gap. Times stay unchanged.
        z.append((dt, _nonnegative(zp)/width, _nonnegative(zm)/width))
    data = causal_bounds(x, delta, min(target, _HALF))
    pump = causal_bounds(z, delta/width, min(target/width, _HALF))
    closest_sq = earliest = None
    if data.overlap is not None and pump.overlap is not None:
        dx = max(0, _HALF - min(data.rightward, data.leftward))
        dz = width * max(0, _HALF - min(pump.rightward, pump.leftward))
        closest_sq = dx*dx + dz*dz
        tx, tz = data.local_overlap, pump.local_overlap
        if closest_sq <= target*target and tx is not None and tz is not None:
            earliest = max(tx, tz)
    return TimingBounds(data.duration, data.remaining_gap, width*pump.remaining_gap,
                        data.overlap, pump.overlap, closest_sq, earliest)


Measurements = Iterable[Number] | Mapping[str, Number]
_WORDS = tuple(f"{i:04b}" for i in range(16))


def _table(rows: Measurements, mask: str) -> tuple[list[Fraction], int]:
    if not isinstance(mask, str) or mask not in _WORDS:
        raise ValueError("mask must be a four-bit string")
    if isinstance(rows, Mapping):
        if set(rows) != set(_WORDS):
            raise ValueError("supply all 16 four-bit words")
        rows = [rows[key] for key in _WORDS]
    values = []
    for x in rows:
        if isinstance(x, bool) or not isinstance(x, (int, float, Fraction)):
            raise ValueError("expected finite scalar measurements")
        try:
            values.append(Fraction(x))
        except (OverflowError, ValueError) as exc:
            raise ValueError("expected finite scalar measurements") from exc
    if len(values) != 16:
        raise ValueError("supply exactly 16 measurements")
    return values, int(mask, 2)


def walsh_contrast(rows: Measurements, mask: str = "1111") -> Fraction:
    """Normalized signed average over all 16 words, with 0 meaning positive.

    rows is an iterable in binary order 0000,...,1111 or a mapping keyed by
    those strings. Mask ones select the signs to multiply. The zero mask
    returns the mean. Supply a fixed local scalar or fixed linear reading.
    """
    values, selected = _table(rows, mask)
    return sum(-x if (i & selected).bit_count() % 2 else x
               for i, x in enumerate(values)) / 16


def flip_bound(rows: Measurements, mask: str = "1111") -> Fraction:
    """Bound the contrast magnitude by half the smallest selected flip maximum."""
    values, selected = _table(rows, mask)
    if not selected:
        raise ValueError("the mean has no selected sign to flip")
    return min(max(abs(values[i] - values[i ^ bit]) for i in range(16) if not i & bit)
               for bit in (1, 2, 4, 8) if bit & selected) / 2
