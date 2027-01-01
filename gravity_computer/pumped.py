"""Prescribed reversible real-mode NAND with a fresh auxiliary at each gate.

One clean launch has amplitude 1. Bit zero is positive and bit one negative.
The rotation implements the comparison model in sections 31–32 of the paper.
It assumes an isolated history channel and does not evolve a spacetime.
"""

from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from math import fsum, isclose, isfinite
from typing import Iterable, NamedTuple

Amplitude = int | Fraction | float
Supply = tuple[Amplitude, Amplitude]  # partner amplitude, reference amplitude g


def _check(*values: Amplitude) -> None:
    for value in values:
        if isinstance(value, (int, Fraction)):
            continue
        if not isinstance(value, float) or not isfinite(value):
            raise ValueError("expected finite real amplitudes")


def _half(x: Amplitude) -> Amplitude:
    return Fraction(x, 2) if isinstance(x, int) else x / 2


def _total(values: Iterable[Amplitude]) -> Amplitude:
    terms = tuple(values)
    result = fsum(terms) if any(isinstance(v, float) for v in terms) else sum(terms)
    _check(result)
    return result


def _close(x: Amplitude, y: Amplitude) -> bool:
    if isinstance(x, float) or isinstance(y, float):
        return isclose(x, y, rel_tol=1e-11, abs_tol=1e-13)
    return x == y


class Record(NamedTuple):
    """Two outgoing controls, phase reference and residual pump divided by √2."""

    x: Amplitude
    y: Amplitude
    g: Amplitude
    rest: Amplitude

    @property
    def energy(self) -> Amplitude:
        return self.x**2 + self.y**2 + self.g**2 + 2 * self.rest**2


def _rotation(x: Amplitude, y: Amplitude, g: Amplitude) -> tuple[Amplitude, Amplitude]:
    _check(x, y, g)
    u, v = x * g, y * g
    f = _half(u * v - u - v - 1)
    square = f * f
    _check(square)
    return (1 - square) / (1 + square), 2 * f / (1 + square)


def rotate(x: Amplitude, y: Amplitude, g: Amplitude) -> tuple[Amplitude, Amplitude, Record]:
    """Split a fresh auxiliary √3 g and rotate its pump into two empty ports."""
    c, s = _rotation(x, y, g)
    return g * s, g * s, Record(x, y, g, g * c)


def undo(left: Amplitude, right: Amplitude, record: Record) -> tuple[Amplitude, ...]:
    """Return x, y, g and the original pump, sum and difference divided by √2."""
    x, y, g, rest = record
    _check(left, right, rest)
    c, s = _rotation(x, y, g)
    q = _half(left + right)
    return x, y, g, c * rest + s * q, c * q - s * rest, _half(left - right)


@dataclass(frozen=True)
class Energy:
    data: Amplitude
    auxiliary: Amplitude
    history: Amplitude
    outputs: Amplitude

    @property
    def supplied(self) -> Amplitude:
        return self.data + self.auxiliary

    @property
    def residual(self) -> Amplitude:
        return _total((self.data, self.auxiliary, -self.history, -self.outputs))


@dataclass(frozen=True)
class Tree:
    """Breadth-first gate records and the remaining ordered frontier of ports."""

    records: tuple[Record, ...]
    leaves: tuple[Amplitude, ...]

    def recover(self) -> tuple[Amplitude, tuple[Supply, ...]]:
        """Reverse the queue, checking the input pump and both empty modes."""
        if not self.records or len(self.leaves) != len(self.records) + 1:
            raise ValueError("inconsistent number of gates and free ports")
        ports = deque(self.leaves)
        for record in reversed(self.records):
            right, left = ports.pop(), ports.pop()
            x, _, g, pump, symmetric, difference = undo(left, right, record)
            if not (_close(pump, g) and _close(symmetric, 0) and _close(difference, 0)):
                raise ValueError("ports and record disagree with the incident modes")
            ports.appendleft(x)
        return ports.pop(), tuple((r.y, r.g) for r in self.records)

    def audit(self, expected: tuple[Amplitude, tuple[Supply, ...]] | None = None) -> Energy:
        """Check inversion and total energy, optionally against trusted inputs."""
        start, supplies = self.recover()
        if expected is not None and (start, supplies) != expected:
            raise ValueError("recovered inputs differ from the expected drive")
        bill = Energy(
            data=_total([start**2] + [y**2 for y, _ in supplies]),
            auxiliary=_total(3 * g**2 for _, g in supplies),
            history=_total(record.energy for record in self.records),
            outputs=_total(port**2 for port in self.leaves),
        )
        if not _close(bill.supplied, bill.history + bill.outputs):
            raise ValueError("unbalanced energy")
        return bill


def run_tree(start: Amplitude, supplies: Iterable[Supply]) -> Tree:
    """Use the oldest free port with each (partner, g), retaining both children."""
    ports = deque([start])
    records = []
    for y, g in supplies:
        left, right, record = rotate(ports.popleft(), y, g)
        records.append(record)
        ports.extend((left, right))
    if not records:
        raise ValueError("supply at least one (partner, g) pair")
    return Tree(tuple(records), tuple(ports))
