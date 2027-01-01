"""Two prescribed complex ports with independent gain errors and no reset."""
import cmath
from fractions import Fraction as Q
from itertools import product
from random import Random

from gravity_computer.coherent import Paths, extremal_paths, fork, port, worst_error


def main():
    radius = Q(1, 10)
    for eta in (Q(0), Q(75, 10000), Q(76, 10000), Q(1, 100)):
        bound = worst_error(radius, eta)
        result = port(-1-radius, -1-radius, extremal_paths(eta))
        assert 1-result == bound
        print(f"gain disk {float(eta):.4f}  sharp error {float(bound):.10f}"
              f"  stays within input disk: {bound <= radius}")
    rng = Random(217)
    def offset(r):
        return cmath.rect(r, rng.random()*cmath.tau)
    def gains():
        return Paths(tuple(1+offset(.0075) for _ in range(4)),
                     tuple(1+offset(.0075) for _ in range(3)))

    # The expected signs are used only for scoring. No comparison changes a wire.
    count, worst = 0, 0.
    layer = [(a+offset(.1), a, b) for a, b in product((1, -1), repeat=2)]
    for depth in range(1, 13):
        children = []
        for x, a, b in layer:
            target = 1 if a == b == -1 else -1
            for wire in fork(x, b+offset(.1), gains(), gains()):
                worst = max(worst, abs(wire-target))
                children.append((wire, target, rng.choice((1, -1))))
            count += 1
        layer = children
    assert worst <= worst_error(.1, .0075) and count == 4*(2**12-1)
    print(f"4 trees, depth 12, {count} gates, sampled worst error {worst:.9f}")
    print("Envelope calculation only. The required amplification is prescribed.")


if __name__ == "__main__":
    main()
