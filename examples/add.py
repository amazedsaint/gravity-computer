"""Add two three-bit unsigned words with a four-bit result."""

import argparse

from gravity_computer import add_unsigned, encode


def word(n):
    return [encode((n >> i) & 1, gain=0.93, leak=-0.02) for i in range(3)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("a", nargs="?", type=int, choices=range(8), default=5)
    parser.add_argument("b", nargs="?", type=int, choices=range(8), default=3)
    args = parser.parse_args()
    run = add_unsigned(word(args.a), word(args.b))
    bill = run.audit()
    result = "".join(str(run.read(p)) for p in ("carry", "s2", "s1", "s0"))
    print(f"{args.a:03b} + {args.b:03b} = {result} (decimal {int(result, 2)})")
    print(f"{len(run.gates)} NAND gates, {len(run.sources)} paid pulses")
    print(f"Input energy {bill.supplied:.9g}, residual {bill.residual:+.1e}")


if __name__ == "__main__":
    main()
