"""Exact chart targets for a conditional Newtonian three-body readout.

Coordinates (q1,q2,p1,p2) are reduced section coordinates. This module
evaluates the prescribed affine maps. It does not calculate that section,
generate physical initial data or advance trajectories.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product


RADIUS = Q(1, 10)
SQUEEZE = Q(1, 4)
TOLERANCE = Q(1, 200)
OUTPUT_LIMIT = RADIUS*SQUEEZE + TOLERANCE
HISTORY_LIMIT = RADIUS/SQUEEZE + TOLERANCE
_WORDS = tuple(product((0, 1), repeat=2))


def _point(values):
    values = tuple(values)
    if len(values) != 4 or any(type(v) not in (int, Q) for v in values):
        raise ValueError("provide four exact integer or Fraction coordinates")
    return tuple(map(Q, values))


def center(a, b):
    """Center of the closed input ball for two bits. Zero is the +1 rail."""
    if type(a) is not int or type(b) is not int or (a, b) not in _WORDS:
        raise ValueError("expected two integer bits")
    return _point((1-2*a, 1-2*b, 0, 0))


def _label(a, b):
    return 2*a*b-1, 2*a+b


def affine_target(point):
    """Evaluate on the union of the four balls. Reject off-promise inputs."""
    x, y, p, q = _point(point)
    for a, b in _WORDS:
        u, v, _, _ = center(a, b)
        if (x-u)**2 + (y-v)**2 + p*p + q*q <= RADIUS**2:
            target, index = _label(a, b)
            return (target + SQUEEZE*(x-u), target + SQUEEZE*(y-v),
                    index + p/SQUEEZE, q/SQUEEZE)
    raise ValueError("outside the four input balls")


@dataclass(frozen=True)
class Reading:
    inputs: tuple[int, int]
    children: tuple[int, int]
    output_errors: tuple[Q, Q]
    history_error: Q


def decode(point):
    """Check the open coordinate envelopes and read signs and input history.

    Passing this test is necessary for a promised approximate output. It does
    not certify closeness to the affine target of a *particular* launch.
    """
    x, y, p, q = _point(point)
    for a, b in _WORDS:
        target, index = _label(a, b)
        errors = abs(x-target), abs(y-target)
        history = max(abs(p-index), abs(q))
        if history < HISTORY_LIMIT and max(errors) < OUTPUT_LIMIT:
            return Reading((a, b), (int(x < 0), int(y < 0)), errors, history)
    raise ValueError("outside the readout envelopes")


def recover_target(point):
    """Invert an exact affine target. An approximate return needs its own inverse."""
    x, y, p, q = _point(point)
    a, b = decode((x, y, p, q)).inputs
    target, index = _label(a, b)
    u, v, _, _ = center(a, b)
    offsets = ((x-target)/SQUEEZE, (y-target)/SQUEEZE,
               (p-index)*SQUEEZE, q*SQUEEZE)
    if sum(w*w for w in offsets) > RADIUS**2:
        raise ValueError("outside the exact target images")
    dx, dy, r, s = offsets
    return u+dx, v+dy, r, s
