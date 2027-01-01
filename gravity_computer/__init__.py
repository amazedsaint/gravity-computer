"""Engineered wave-mode logic with explicit energy and reversible records."""

from .core import GateResult, Pulse, encode, nand
from .network import Audit, Circuit, Trace
from .programs import N, add_unsigned, cascade, compile_nand, half_adder, xor

__all__ = [
    "Audit", "Circuit", "GateResult", "N", "Pulse", "Trace", "add_unsigned",
    "cascade", "compile_nand", "encode", "half_adder", "nand", "xor",
]
