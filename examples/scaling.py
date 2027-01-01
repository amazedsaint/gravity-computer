"""Compare arithmetic cost with the energy of one final answer pulse."""

from fractions import Fraction
from math import isclose

from gravity_computer import add_unsigned, encode


def prediction(n, k):
    """Exact counts and rational energy for this scheduler, width n >= 2."""
    if n < 2:
        raise ValueError("use the separate half adder for one bit")
    z = Fraction(1, k)
    series = sum((r + 1) * z ** (2 * r) for r in range(n - 1))
    supplied = 2 * (1 + 2*z) * (z ** (2*n - 1) + (1 + z) * series)
    return 7*n*n - 5*n + 5, 6*n*n - 6*n + 6, supplied, z ** (2*n + 2)


def main():
    k = 8
    print(f"Aligned ripple adder at k = {k}")
    print("bits  gates  launches   total supplied   one answer port")
    for n in (2, 3, 4, 8, 16, 32):
        # (2**n - 1) + 1 forces the carry across every bit.
        run = add_unsigned([encode(1)] * n, [encode(1)] + [encode(0)] * (n - 1), k)
        bill = run.audit()
        gates, sources, expected, port = prediction(n, k)
        if (len(run.gates), len(run.sources)) != (gates, sources):
            raise AssertionError("scheduled work differs from the prediction")
        if run.read("carry") != 1 or any(run.read(f"s{i}") for i in range(n)):
            raise AssertionError("ripple carry failed")
        carry = next(t for t in run.terminals if t.name == "carry")
        emitted = carry.pulse.energy * k ** (-carry.level)
        if not (isclose(bill.supplied, expected) and isclose(emitted, port)):
            raise AssertionError("energy differs from the prediction")
        print(f"{n:4d} {gates:6d} {sources:9d} {bill.supplied:16.12f} {emitted:17.4e}")


if __name__ == "__main__":
    main()
