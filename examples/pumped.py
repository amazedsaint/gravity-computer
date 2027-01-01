"""A reversible, driven mode comparator. No Einstein equations in this model."""

from fractions import Fraction as Q
from itertools import product
import random

if not __package__:  # Preserve direct execution from the source checkout.
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from gravity_computer.pumped import rotate, run_tree, undo


def target(a, b):
    return 1 if a < 0 and b < 0 else -1


def cascade(a, b, l, r, g):
    supplies = ((b, g), (l, g), (r, g))
    tree = run_tree(a, supplies)
    tree.audit((a, supplies))
    return tree.leaves[0], tree.leaves[2], tree.records[0]


def main():
    grid = [Q(s * x, 100) for s in (-1, 1) for x in range(90, 111)]
    pumps = [Q(x, 100) for x in range(99, 102)]
    worst = Q(0)
    for x, y, g in product(grid, grid, pumps):
        left, right, rec = rotate(x, y, g)
        assert undo(left, right, rec) == (x, y, g, g, 0, 0)
        assert left**2 + right**2 + rec.energy == x**2 + y**2 + 3 * g**2
        worst = max(worst, abs(left - target(x, y)))
    assert worst < Q(64, 1000)
    print("Exact rotations", len(grid)**2 * len(pumps), "worst sampled error", float(worst))
    histories = set()
    for a, b, l, r in product([Q(-1), Q(1)], repeat=4):
        u, v, rec = cascade(a, b, l, r, Q(1))
        assert (u, v) == (target(target(a, b), l), target(target(a, b), r))
        if target(a, b) == -1:
            histories.add(rec)
    assert len(histories) == 3
    print("Clean forks 16, distinct records at negative output", len(histories))
    # A missing signal x=0 can fall inside the detector's sign class.
    assert rotate(Q(0), Q(-1), Q(1))[0] == 0

    rng = random.Random(51032)
    err = 0.
    count = 0
    for _ in range(64):
        start = rng.choice((-1, 1)) * rng.uniform(.9, 1.1)
        supplies = tuple(
            (rng.choice((-1, 1)) * rng.uniform(.9, 1.1), rng.uniform(.99, 1.01))
            for _ in range(2**10 - 1)
        )
        tree = run_tree(start, supplies)
        tree.audit((start, supplies))

        # Score after the run. The first amplitude of each non-root record
        # is the unmodified output used by that child.
        actual = [r.x for r in tree.records] + list(tree.leaves)
        expected = [start]
        for i, (y, _) in enumerate(supplies):
            sign = target(expected[i], y)
            expected.extend((sign, sign))
            err = max(err, abs(actual[2*i+1] - sign), abs(actual[2*i+2] - sign))
            count += 1
    assert err < .064 and count == 64 * 1023
    print("64 depth-10 trees, gates", count, "worst sampled error", format(err, ".8f"))
    print("The records are isolated by the specified wiring. No gravity claim.")


if __name__ == "__main__":
    main()
