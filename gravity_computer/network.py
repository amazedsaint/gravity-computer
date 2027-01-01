"""Single-use wires, clock alignment and reverse checks for the modal NAND."""

from dataclasses import dataclass
from math import fsum
from typing import Mapping, Optional

from .core import GateResult, History, Pulse, _check_k, _close, nand


def _weight(k: int, level: int) -> float:
    if not isinstance(level, int) or level < 0:
        raise ValueError("a level must be a nonnegative integer")
    weight = k ** (-level)
    if not weight:
        raise ValueError("clock weight underflow, reduce depth or compression")
    return weight


@dataclass(frozen=True)
class Gate:
    name: str
    level: int
    a: str
    b: str
    history: History

    @property
    def ports(self) -> tuple[str, str]:
        return self.name + ".0", self.name + ".1"


@dataclass(frozen=True)
class Terminal:
    name: str
    wire: str
    level: int
    pulse: Pulse


@dataclass(frozen=True)
class Audit:
    """All energies expressed in units of the first clock period."""

    supplied: float
    history: float
    outputs: float

    @property
    def residual(self) -> float:
        return fsum((self.supplied, -self.history, -self.outputs))


@dataclass(frozen=True)
class Trace:
    """Recorded modes, free ports and wiring. Original amplitudes are absent."""

    k: int
    sources: tuple[tuple[str, int], ...]
    gates: tuple[Gate, ...]
    terminals: tuple[Terminal, ...]
    supplied: float

    def output(self, name: str) -> Pulse:
        for terminal in self.terminals:
            if terminal.name == name:
                return terminal.pulse
        raise KeyError(name)

    def read(self, name: str) -> int:
        return self.output(name).read()

    def recover(self) -> dict[str, Pulse]:
        """Walk from the free ports back to every external source."""
        _check_k(self.k)
        live = {t.wire: (t.level, t.pulse) for t in self.terminals}
        if len(live) != len(self.terminals):
            raise ValueError("duplicate terminal wire")
        for gate in reversed(self.gates):
            ports = []
            for name in gate.ports:
                if name not in live:
                    raise ValueError(f"missing output wire {name}")
                level, pulse = live.pop(name)
                if level != gate.level + 1:
                    raise ValueError(f"wrong clock on {name}")
                ports.append(pulse)
            pair = GateResult(self.k, *ports, gate.history).reverse()
            for wire, pulse in zip((gate.a, gate.b), pair):
                if wire in live:
                    raise ValueError(f"wire {wire} was consumed twice")
                live[wire] = gate.level, pulse
        if {w: level for w, (level, _) in live.items()} != dict(self.sources):
            raise ValueError("recovered sources do not match the wiring")
        return {name: pulse for name, (_, pulse) in live.items()}

    def audit(self, expected_sources: Optional[Mapping[str, Pulse]] = None) -> Audit:
        """Check reverse consistency and the bill, including every spare.

        An optional trusted source map also detects substitutions that would
        describe a different valid run of the same circuit.
        """
        recovered = self.recover()
        if expected_sources is not None:
            if recovered.keys() != expected_sources.keys() or any(
                not p.close_to(expected_sources[w]) for w, p in recovered.items()
            ):
                raise ValueError("recovered inputs differ from expected sources")
        total = fsum(
            recovered[name].energy * _weight(self.k, level)
            for name, level in self.sources
        )
        history = fsum(
            fsum(v * v for v in g.history) * _weight(self.k, g.level)
            for g in self.gates
        )
        outputs = fsum(
            t.pulse.energy * _weight(self.k, t.level) for t in self.terminals
        )
        if not (_close(total, self.supplied) and _close(history + outputs, self.supplied)):
            raise ValueError("energy imbalance")
        return Audit(self.supplied, history, outputs)


class Circuit:
    """A finite, feed-forward arrangement of identical two-output NANDs.

    launch() pays for a fresh local pulse. nand() consumes two distinct
    equal-level wires. finish() retains and charges even unused ports.
    """

    def __init__(self, k: int = 8):
        _check_k(k)
        self.k = k
        self._live = {}
        self._sources = {}
        self._costs = []
        self._gates = []
        self._names = set()

    def _check_name(self, name: str):
        if not name or "." in name or name in self._names:
            raise ValueError("give each source and gate a unique name without dots")

    def launch(self, name: str, pulse: Pulse, level: int = 0) -> str:
        self._check_name(name)
        cost = pulse.energy * _weight(self.k, level)
        if not cost:
            raise ValueError("source energy underflow")
        self._costs.append(cost)
        self._names.add(name)
        self._sources[name] = level
        self._live[name] = level, pulse
        return name

    def nand(self, name: str, a: str, b: str) -> tuple[str, str]:
        self._check_name(name)
        if a == b or a not in self._live or b not in self._live:
            raise ValueError("need two distinct, unconsumed wires")
        level, x = self._live[a]
        other, y = self._live[b]
        if level != other:
            raise ValueError("input wires must arrive at the same level")
        _weight(self.k, level + 1)
        result = nand(x, y, self.k)
        gate = Gate(name, level, a, b, result.history)
        self._names.add(name)
        self._gates.append(gate)
        del self._live[a], self._live[b]
        for port, pulse in zip(gate.ports, (result.left, result.right)):
            self._live[port] = level + 1, pulse
        return gate.ports

    def finish(self, **labels: str) -> Trace:
        """Name selected free ports. The remaining ports keep their wire names."""
        aliases = {wire: label for label, wire in labels.items()}
        if len(aliases) != len(labels) or not aliases.keys() <= self._live.keys():
            raise ValueError("output labels require distinct free wires")
        terminals = tuple(
            Terminal(aliases.get(wire, wire), wire, level, pulse)
            for wire, (level, pulse) in self._live.items()
        )
        if len({t.name for t in terminals}) != len(terminals):
            raise ValueError("a label shadows another terminal")
        return Trace(
            self.k, tuple(self._sources.items()), tuple(self._gates),
            terminals, fsum(self._costs),
        )
