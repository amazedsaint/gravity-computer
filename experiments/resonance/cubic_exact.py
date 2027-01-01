"""Exact four-leg scattering, isolated fork, diffraction and energy bounds."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import numpy as np

import quartic as q
from support import check, words


def contraction(rows, screens, bits, omitted=3):
    legs = [(tuple(k), q.helicity(e, f, s))
            for k, (e, f), s in zip(rows, screens, bits)]
    _, test = legs.pop(omitted)
    e, ric, _ = q.symbol(legs)
    z = q.contract(e, test)
    check(z == -2*q.contract(ric, test))
    return z


def com(x):
    d = 1+x*x
    sn, cs = 2*x/d, (1-x*x)/d
    rows = [(Q(1), 0, 0, 1), (Q(1), 0, 0, -1),
            (-Q(1), -sn, 0, -cs), (-Q(1), sn, 0, cs)]
    screens = [((0, 1, 0), (-z/t, 0, a/t)) for t, a, _, z in rows]
    table = {(1, -1, -1): d*d/(x*x), (-1, 1, -1): x**6/d**2,
             (-1, -1, 1): 1/(x*x*d*d)}
    for tail in product((1, -1), repeat=3):
        check(contraction(rows, screens, (1, *tail)) == table.get(tail, 0))


def frame(n, seed):
    a, b, c = n
    x, y, z = seed
    f = (b*z-c*y, c*x-a*z, a*y-b*x)
    return np.array([seed, f, n], dtype=object).T


def local():
    ports = np.array([[5, 3, 4, 0], [5, -3, 0, 4], [5, 3, 0, 4], [5, -3, 4, 0]],
                     dtype=object)*Q(1, 5)
    y, z = (0, 1, 0), (0, 0, 1)
    axes = [frame(k[1:], e) for k, e in zip(ports, [z, y, y, z])]
    signed = ports.copy()
    signed[2:] *= -1
    screens = [a.T[:2] for a in axes]
    value = q.Z(Q(-31679, 30600), Q(644, 255))
    for omit in range(4):
        check(contraction(signed, screens, (1, 1, -1, -1), omit) == value)
    check(contraction(signed, screens, (1, 1, -1, 1)) == 0)
    check(value.a**2+value.b**2 == Q(4913, 1800)**2)
    print("Four test legs agree. Circular coefficient", value, "opposite zero.")
    fresh = []
    for side in (-1, 1):
        roll = np.array([[0, -side, 0], [side, 0, 0], [0, 0, 1]], dtype=object)
        u = axes[3] @ roll @ axes[2].T
        check(np.array_equal(u.T @ u, np.eye(3, dtype=object)))
        check(np.array_equal(u @ ports[2, 1:], ports[3, 1:]))
        e, f = (u @ axes[2]).T[:2]
        check(q.helicity(e, f, 1) == q.matrix(lambda i, j: -q.helicity(*screens[3], 1)[i][j]))
        block = ports[:2].copy()
        block[:, 1:] = block[:, 1:] @ u.T
        fresh.append(block)
    return np.vstack([-signed[:3], *fresh])


def diffraction(rows):
    leaves = np.vstack([rows, -rows.sum(0)])
    d = np.hstack([np.vstack((k[1:]/k[0], np.eye(3, dtype=object))) for k in leaves])
    p = d.copy()
    p[:, 9:] = 0
    n = np.array([-3, 4, 0], dtype=object)*Q(1, 5)
    w = frame(n, (0, 0, 1)).T[:2] @ p[1:]
    a = np.vstack([d, p[0]-n @ p[1:]])
    # Schur complement = W (I - A^T (A A^T)^(-1) A) W^T.
    v = np.vstack([a, w])
    g = v @ v.T
    det = Q(1)
    for i in range(5):
        check(g[i, i] > 0)
        det *= g[i, i]
        for j in range(i+1, 7):
            g[j] -= g[j, i]/g[i, i]*g[i]
    check(2512 < det < 2513)
    for i in (5, 6):
        off = abs(g[i, 11-i])
        check(1 < g[i, i]-off and g[i, i]+off < Q(7, 5))
    print("Gram determinant", det, "transverse eigenvalues in (1, 1.4)")


def isolation(k):
    counts = np.array(list(words(7, 5)), dtype=np.int64)
    grid = np.array(k*125, dtype=np.int64)
    check(np.array_equal(grid, 125*k))
    for side, start in ((-1, 3), (1, 5)):
        target = np.zeros(7, dtype=np.int64)
        target[:3] = target[start:start+2] = 1
        diffs = counts-target
        delta = abs(diffs[np.any(diffs != 0, axis=1)] @ grid).max(axis=1)
        check(delta.min() >= 20)
        legs = k[target > 0]
        check(q.square(legs.sum(0)) == q.square(legs[:3].sum(0)) == 0)
        margins = []
        for mask in range(1, 31):
            if mask == 7 or mask.bit_count() == 1:
                continue
            rows = legs[[i for i in range(5) if mask >> i & 1]]
            v, r = rows.sum(0), Q(len(rows), 1000)
            margins.append(abs(q.square(v))-2*r*sum(abs(v))-4*r*r)
        check(len(margins) == 24 and min(margins) > Q(1, 5))
        print("side", side, "signed counts", len(counts), "gap >=", Q(4, 25),
              "24 proper margins >=", min(margins))
        diffraction(legs)


def budget():
    r, pi = Q(1, 1000), Q(3927, 1250)
    # s=-(S+H)^2. t=(S-D)^2, u=(H-D)^2. D radius 3r.
    s = Q(68, 25)+4*r*Q(18, 5)+16*r*r
    t = Q(32, 25)-8*r*Q(8, 5)-64*r*r
    u = Q(36, 25)-8*r*Q(6, 5)-64*r*r
    norm = s**3/(2*t*u)
    check(norm < Q(57, 10))
    d = Q(163, 100)
    check((d+16*r)**2 < Q(68, 25))
    check(3*pi**2*norm/(d*(1-r)**2*(1-3*r)) < 110)
    # Gaussian tail in dimension 13 is bounded by that in dimension 14.
    tail = sum(Q(32**j, factorial(j)) for j in range(7))/Q(2718, 1000)**32
    check(tail < Q(1, 10**7))
    # Baseline modulus at unit spectra. The squared norm includes pi^8.
    f = 4*Q(4913, 1800)**2
    check(f**2*2**13*Q(314, 100)**8 > 5000**2*2513)
    check(f**2*2**13*pi**8 < 6000**2*2512)
    print("Weighted cubic bound 110 r^2. Plateau in (5000,6000). Cutoff cost < 0.0006.")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    isolation(local())
    budget()
    for i in range(1, 22):
        com(Q(i, 11))
    print("21 rational COM nodes, 168 circular contractions checked including Ricci and gauge")
