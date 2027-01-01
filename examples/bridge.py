"""Compressed two-destination schedule for the quartic occupation rule."""
from fractions import Fraction as Q
from math import ceil
from gravity_computer.bridge import hierarchy_floor, plan, relative_error
from gravity_computer.arms import arm_bound


def large_example():
    # Check just the displayed inequalities used by Bridge.hierarchy.
    alpha = Q(2, 2*10**40+1)
    p = plan(10**900, 10**60, 10**80)
    period, k, cycles = 2000, 125*10**88, 10**30
    assert 0 < alpha < Q(1, 10**26) and p.Lam*alpha > 5
    assert 0 < Q(1, p.D) < Q(1, p.Lam)
    assert period > 1000 and Q(1, 10*p.Lam) <= Q(cycles, k) <= Q(10, p.Lam)
    assert p.minimum >= hierarchy_floor(p.S)
    assert p.n == 25*10**959
    assert p.clock(k) == ((cycles, 2*p.n),)
    assert p.boundary(k, 1) == 5*10**990
    assert p.boundary(k, 8) == 4*10**991
    print("Compressed trial satisfying hierarchy theorem premises")
    print("S=10^900 Lambda=10^60 D=10^80 P=2000 L/P=1.25*10^90")
    print("Bridges per chain 2.5*10^960, cycles per bridge 10^30")
    print("Cycles per layer 5*10^990, eight layers 4*10^991")


def main():
    p = plan(1000, 100, 10**6)
    period, k = 2000, 20_000_000
    L = period*k
    print("Hierarchy floor at S = 1000 before choosing a transverse rate", hierarchy_floor(1000))
    print("Local trial only, S, Lambda, D, P, L/P", p.S, p.Lam, p.D, period, k)
    print("Terminal, entrance, total drop", p.a, p.emission, p.gain*p.n)
    print("Minimum private chain count, scheduled count", p.minimum, p.n)
    print("Shortest chain gain, t, rate", *p.tight_chain())
    print("t, front rate, chain rate, chain gain", p.t, p.front_rate, p.chain_rate, p.gain)
    u = Q(4, 10**7)
    for layers in (1, 2):
        count = sum(p.path(layers))
        print("Layer span, front, chain", layers, *p.path(layers))
        print("Cycles per bridge and multiplicity", p.clock(k, layers))
        print("Cycles total", p.boundary(k, layers))
        print("Per-bridge gain exponent and phase allowances", u/(L*count), u/count)
    print("Relative multiplier error bound", relative_error(u, u))
    bound = arm_bound(relative_error(u, u)).worst
    print("Single-sample error with perturbed arms, upper bound in billionths",
          ceil(10**9*bound))
    for fork in (False, True):
        cost = p.cost(1, fork)
        print("One Fourier term", cost)
        print("Cycles to last gate layer", p.boundary(k, cost.layers))
    print("Logic mask capacity before clear buffers", p.slots(1)+1)
    large_example()


if __name__ == "__main__":
    main()
