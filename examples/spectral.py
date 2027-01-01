"""A dual-rail NAND in normalized spectral coordinates. Standard library only.

Run from the repository root with python3 examples/spectral.py.
See docs/Spectral.md for the error bound and the physical assumptions.
"""
import argparse
import cmath
from itertools import product
import math
import random

RADIUS = 2.0**-16
BOUND = 21675
PAIRS = tuple(product(range(2), repeat=2))


def encode(bit):
    """Rail 0 represents false. Rail 1 represents true."""
    return (1 - bit, bit)


def restore(z):
    """OpenAI's restoring map on one spectral amplitude."""
    p = abs(z)**4
    return (4 * p - p**4) / 3


def gate(a, b, correction=restore):
    """Return two normalized signals and the four history coordinates.

    No decoding, branch on a bit, or renormalization occurs in this map.
    """
    x = tuple(abs(z)**4 for z in a)
    y = tuple(abs(z)**4 for z in b)
    m = tuple(x[i]**2 * y[j]**2 for i, j in PAIRS)
    signal = (correction(m[3]), correction(sum(m[:3])))
    history = tuple(correction(z) for z in m)
    return signal, signal, history


def distance(actual, ideal):
    return max(abs(z - target) for z, target in zip(actual, ideal))


def verify_table():
    for a, b in PAIRS:
        s, t, h = gate(encode(a), encode(b))
        expected = encode(1 - a * b)
        if s != expected or t != expected or h != tuple(int(p == (a, b)) for p in PAIRS):
            raise AssertionError("Incorrect truth table or history")
        print(f"{a}{b} -> {s[1]:.0f} {t[1]:.0f}   history {''.join(str(int(z)) for z in h)}")


def cascade(depth, copies, seed):
    """Test full binary trees, with fresh noisy partner bits at every child."""
    rng = random.Random(seed)

    def jitter(rails, radius, coherent):
        return tuple(z + (radius if coherent else cmath.rect(radius, rng.random() * math.tau))
                     for z in rails)

    # Every root pair appears once with coherent offsets, then with random phases.
    frontier = []
    for k in range(copies):
        for a, b in PAIRS:
            frontier.append((jitter(encode(a), RADIUS, k == 0),
                             jitter(encode(b), RADIUS, k == 0), a, b, k == 0))

    tested = 0
    worst = 0.0
    for level in range(depth):
        children = []
        for x, y, a, b, coherent in frontier:
            if max(distance(x, encode(a)), distance(y, encode(b))) > RADIUS + 1e-14:
                raise AssertionError("Input outside the predicted invariant ball")
            left, right, history = gate(x, y)
            bit = 1 - a * b  # independent oracle, never used to regenerate a wire
            err = max(distance(left, encode(bit)), distance(right, encode(bit)),
                      distance(history, tuple(int(p == (a, b)) for p in PAIRS)))
            if not math.isfinite(err) or err > BOUND * RADIUS**2 + 1e-14:
                raise AssertionError(f"Bound failed at level {level}: {err}")
            tested += 1
            worst = max(worst, err)
            if level + 1 < depth:
                for wire in (left, right):
                    partner = rng.randrange(2)
                    children.append((jitter(wire, RADIUS / 2, coherent),
                                     jitter(encode(partner), RADIUS, coherent),
                                     bit, partner, coherent))
        frontier = children
    return tested, worst


def control_depth(correction, depth):
    """One path with a single positive perturbation and exact partner bit 1."""
    x = (0, 1 + RADIUS)
    bit = 1
    for level in range(1, depth + 1):
        x, _, _ = gate(x, encode(1), correction)
        bit = 1 - bit
        if distance(x, encode(bit)) >= 0.5:
            return level
    return None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=10, help="tree levels, including root")
    parser.add_argument("--copies", type=int, default=16, help="trees per input pair")
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    if min(args.depth, args.copies) < 1:
        parser.error("depth and copies must be positive")
    verify_table()
    count, peak = cascade(args.depth, args.copies, args.seed)
    print(f"{count:,} gates at depth {args.depth}, worst absolute rail error {peak:.6g}")
    print(f"Analytic upper bound {BOUND * RADIUS**2:.6g}")
    for name, fn in (("with restoration", restore), ("without restoration", lambda z: z)):
        failed = control_depth(fn, args.depth)
        outcome = (f"error reached 0.5 at level {failed}" if failed else
                   f"error stayed below 0.5 through level {args.depth}")
        print(f"Single path {name}: {outcome}")
