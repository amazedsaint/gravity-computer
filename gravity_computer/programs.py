"""A fork, Boolean formula compiler and small arithmetic examples.

Only wiring is compiled. Every data value inside the network is a Pulse.
"""

from dataclasses import dataclass
from functools import lru_cache
from typing import Mapping, Sequence, Union

from .core import Pulse
from .network import Circuit, Trace


def cascade(a: Pulse, b: Pulse, c: Pulse, d: Pulse, k: int = 8) -> Trace:
    """Send the two outputs of NAND(a,b) to identical gates with c and d."""
    net = Circuit(k)
    x, y = net.nand("root", net.launch("a", a), net.launch("b", b))
    left, _ = net.nand("L", x, net.launch("c", c, level=1))
    right, _ = net.nand("R", y, net.launch("d", d, level=1))
    return net.finish(left=left, right=right)


@dataclass(frozen=True, eq=False)
class N:
    """A NAND formula. Reuse the same node object to share its two ports."""

    a: "Expr"
    b: "Expr"


Expr = Union[str, N]


def compile_nand(outputs: Mapping[str, Expr], values: Mapping[str, Pulse], k: int = 8) -> Trace:
    """Schedule a finite NAND graph backwards from a common output level.

    A string leaf is a request for a separately charged external pulse. A
    shared node can donate its second port at the same level. A third use
    or a request at a different level requires recomputing the node.
    """
    if not outputs:
        raise ValueError("supply at least one output")
    net = Circuit(k)
    spares = {}
    source_count = 0
    gate_count = 0

    @lru_cache(None)
    def depth(expr: Expr) -> int:
        if isinstance(expr, str):
            return 0
        return 1 + max(depth(expr.a), depth(expr.b))

    def wire(expr: Expr, level: int) -> str:
        nonlocal source_count, gate_count
        if isinstance(expr, str):
            source_count += 1
            return net.launch(f"{expr}@{level}#{source_count}", values[expr], level)
        key = expr, level
        if key in spares:
            return spares.pop(key)
        x = wire(expr.a, level - 1)
        y = wire(expr.b, level - 1)
        gate_count += 1
        first, spares[key] = net.nand(f"g{gate_count}", x, y)
        return first

    last = max(depth(expr) for expr in outputs.values())
    return net.finish(**{label: wire(expr, last) for label, expr in outputs.items()})


def _xor(a: Expr, b: Expr, t: N) -> N:
    """Construct XOR from the inputs and their common NAND t."""
    return N(N(a, t), N(b, t))


def xor(a: Pulse, b: Pulse, k: int = 8) -> Trace:
    expr = _xor("a", "b", N("a", "b"))
    return compile_nand({"xor": expr}, {"a": a, "b": b}, k)


def half_adder(a: Pulse, b: Pulse, k: int = 8) -> Trace:
    t = N("a", "b")
    return compile_nand(
        {"sum": _xor("a", "b", t), "carry": N(t, t)}, {"a": a, "b": b}, k
    )


def add_unsigned(a: Sequence[Pulse], b: Sequence[Pulse], k: int = 8) -> Trace:
    """Add two small equal-width words, least significant pulse first.

    Outputs are s0, s1, ..., carry. This simple scheduler may recompute many
    gates when aligning depths. Use it for small examples.
    """
    if not len(a) or len(a) != len(b):
        raise ValueError("need two words of the same positive width")
    values = {}
    outputs = {}
    carry = None
    for i, (x, y) in enumerate(zip(a, b)):
        p, q = f"a{i}", f"b{i}"
        values[p], values[q] = x, y
        t = N(p, q)
        partial = _xor(p, q, t)
        if carry is None:
            outputs[f"s{i}"] = partial
            carry = N(t, t)
        else:
            u = N(partial, carry)
            outputs[f"s{i}"] = _xor(partial, carry, u)
            carry = N(t, u)
    outputs["carry"] = carry
    return compile_nand(outputs, values, k)
