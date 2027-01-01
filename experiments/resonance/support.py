"""Certify carrier separation and the sign of the seven-label pole residue.

Integer endpoints, directed rounding to multiples of 10^-22. No floating
point enters a verdict. Fields are spatial TT in the *local* gate frames.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt

import numpy as np
import quartic as symbol


S = 10**22


def check(ok):
    if not ok:
        raise ArithmeticError("interval check failed")


def box(x):
    if isinstance(x, I):
        return x
    check(isinstance(x, (int, Q)))
    y = Q(x)*S
    return I(y//1, -((-y)//1))


class I:
    def __init__(self, lo, hi):
        check(isinstance(lo, int) and isinstance(hi, int) and lo <= hi)
        self.lo, self.hi = lo, hi

    def __add__(self, y):
        y = box(y)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, y):
        return self+(-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        y = box(y)
        p = [a*b for a in (self.lo, self.hi) for b in (y.lo, y.hi)]
        return I(min(p)//S, -((-max(p))//S))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = box(y)
        check(y.lo*y.hi > 0)
        return self*I(S*S//y.hi, -((-S*S)//y.lo))

    def __pow__(self, n):
        check(n == 2)
        return self*self

    def root(self):
        return I(isqrt(self.lo*S), isqrt(self.hi*S)+1)


def carriers(side):
    """Direct expressions, in the lab, for the seven signed centers."""
    r, t = box(2).root()/2, box(3).root()/3
    c, d = Q(-side, 8), Q(1, 4)

    def tilt(time, x, y, z):
        gap = time-z
        h = c*x+d*y+(c*c+d*d)*gap/2
        return [time+h, x+c*gap, y+d*gap, z+h]

    return [[-1, -1, 0, 0], [-1, 1, 0, 0], [Q(2, 3), 0, -t, Q(-1, 3)],
            [Q(2, 3), 0, t, Q(-1, 3)],
            tilt(1, r, side*r, 0), tilt(1, -r, -side*r, 0),
            tilt(Q(-2, 3), -side*r*t, r*t, Q(1, 3))]


def words(d, order):
    """All possible net signed label counts, including repeated labels."""
    if d == 0:
        yield ()
    else:
        for i in range(-order, order+1):
            for suffix in words(d-1, order-abs(i)):
                yield (i, *suffix)


def jacobian(legs):
    # The seven independent constraints at the stationary point, using
    # signed spatial momenta. Bound the Gram determinant and prove D Dᵀ>I.
    rows = [[] for _ in range(7)]
    for i, vector in enumerate(legs):
        n = [box(x)/vector[0] for x in vector[1:]]
        axes = [[box(int(a == b)) for b in range(3)] for a in range(3)]
        head = [axes[0], axes[1], [v-w for v, w in zip(n, axes[2])]]
        for row, tail in zip(rows, (head if i < 4 else [[box(0)]*3]*3)+[n]+axes):
            row.extend(tail)
    gram = [[sum(a*b for a, b in zip(x, y)) for y in rows] for x in rows]
    for shift in (0, 1):
        g = [[v-int(i == j)*shift for j, v in enumerate(row)] for i, row in enumerate(gram)]
        det = box(1)
        for i in range(7):
            check(g[i][i].lo > 0)
            det *= g[i][i]
            for j in range(i+1, 7):
                for k in range(i+1, 7):
                    g[j][k] -= g[j][i]*g[i][k]/g[i][i]
        if shift == 0:
            check(28281*S < det.lo <= det.hi < 28282*S)
            root = det.root()
    energy = sum(box(row[0]) for row in legs)
    check(energy.lo > 0)
    pi = I(314159*S//100000, 314160*S//100000)
    prefactor = 256*pi*pi*pi*pi*pi.root()*pi.root().root()/energy/root
    # 14-dimensional standard Gaussian, squared radius cutoff at 8².
    # exp(32) > (2.718)^32. The two factors cover graph norm/Jacobian errors.
    tail = sum(Q(32**i, factorial(i)) for i in range(7))/Q(2718, 1000)**32
    check(tail < Q(1, 10**7))
    lower = prefactor*159*(1-tail)*Q(99999, 100000)
    upper = prefactor*233*Q(100001, 100000)
    check(lower.lo > 64000*S and upper.hi < 96000*S)
    print("Gram determinant in (28281,28282), smallest singular value > 1")
    print("Stationary modulus divided by width^(7/2) in (64000,96000)")


def separation():
    grid = 10**7
    rows = carriers(-1)+carriers(1)[4:]
    # Every component lies between v/grid and (v+1)/grid.
    centers = []
    for row in rows:
        items = [box(x) for x in row]
        vals = [x.lo*grid//S for x in items]
        check(all(x.hi*grid <= (v+1)*S and abs(v) <= 2*grid for v, x in zip(vals, items)))
        centers.append(vals)
    # Worst intermediate component <= 28*grid. No int64 overflow.
    counts = np.array(list(words(10, 7)), dtype=np.int64)
    check(len(counts) == sum(2**j*comb(10, j)*comb(7, j) for j in range(8)))
    print("Signed words through degree seven", len(counts))
    for side, start in ((-1, 4), (1, 7)):
        target = np.zeros(10, dtype=np.int64)
        target[:4] = target[start:start+3] = 1
        diffs = counts-target
        other = np.any(diffs != 0, axis=1)
        delta = np.max(abs(diffs[other] @ centers), axis=1)
        check(delta.min()-14 > grid//25)
        # Subset squares with component errors <= 7/grid.
        m = np.array(list(product((0, 1), repeat=7)), dtype=np.int64)
        keep = (m.sum(axis=1) > 1) & (m.sum(axis=1) < 7)
        keep &= ~np.all(m == [1, 1, 1, 1, 0, 0, 0], axis=1)
        q = m[keep] @ np.array(centers)[target > 0]
        err = 14*abs(q).sum(axis=1)+4*49
        bound = abs((q*q) @ [-1, 1, 1, 1])-err
        check(len(q) == 118 and bound.min() > 8*grid**2//100)
        jacobian(rows[:4]+rows[start:start+3])
        print("side", side, "other-center gap > .04, 118 proper squared norms > .08 in absolute value")


def tt(k, high=False, cross=False):
    n = [v/k[0] for v in k[1:]]
    index = int(high)
    e = [int(i == index)-x*n[index] for i, x in enumerate(n)]
    length = sum(x*x for x in e).root()
    e = [v/length for v in e]
    f = [n[i-2]*e[i-1]-n[i-1]*e[i-2] for i in range(3)]
    e, f = [box(0)]+e, [box(0)]+f
    if cross:
        return symbol.matrix(lambda i, j: e[i]*f[j]+f[i]*e[j])
    return symbol.matrix(lambda i, j: e[i]*e[j]-f[i]*f[j])


def overlaps(x, y):
    return box(x).lo <= box(y).hi and box(y).lo <= box(x).hi


def enclosed_residual(legs, tensors, *, omit=None):
    # Use the same exact first-kind connection and residual as the
    # rational checker, with enclosures replacing equality predicates.
    h = {1 << i: tensor for i, tensor in enumerate(tensors)}
    inv, lower, gamma = {0: symbol.FLAT}, {}, {}
    size = 1 << len(legs)
    check(len(tensors) == len(legs))
    for s in range(1, size):
        k = [sum(legs[i][j] for i in range(len(legs)) if s & (1 << i)) for j in range(4)]
        if s.bit_count() > 1:
            lower[s] = symbol.first_kind(k, symbol.ZERO)
            _, _, _, e = symbol.residual(s, k, inv, lower, gamma, compatible=overlaps)
            if s == size-1:
                return e
            den = symbol.square(k)
            h[s] = symbol.ZERO if s == omit else symbol.matrix(lambda i, j: e[i][j]/den)
        lower[s] = symbol.first_kind(k, h[s])
        gamma[s], _, _, _ = symbol.residual(s, k, inv, lower, gamma, compatible=overlaps)
        inv[s] = symbol.inverse_coefficient(s, h, inv)


def one_hop(radius):
    # The parent band at an arbitrary angle in its support has four
    # times the incident spread. The inverse frame row sums are below 4.
    local = []
    for i, row in enumerate(carriers(1)[:4]):
        pad = I(-radius, radius)*(16 if i == 2 else 4)
        local.append([-box(x)+pad for x in row])
    R = [sum(k[i] for k in local) for i in range(4)]
    tensors = [tt(k, i < 2, i >= 2) for i, k in enumerate(local)]
    for cross in (False, True):
        tensors[2] = tt(local[2], cross=cross)
        tensor = enclosed_residual(local, tensors)
        for out in (False, True):
            value = symbol.contract(tensor, tt(R, cross=out))/2
            check(-20*S < value.lo <= value.hi < 20*S)
    for side in (-1, 1):
        rows = carriers(side)
        pad = I(-radius, radius)
        first, second = [[box(v)+pad for v in k] for k in rows[4:6]]
        check((first[1]/first[0]-second[1]/second[0]).lo > S)
        check((sum(box(k[0]) for k in rows)+pad*7).lo > 8*S//10)
    # π/.8 < 4. Two-by-two polarization norm <= 40.
    check((4*40*20**5)**2*(80*140)**3 < 10**30)
    print("One-hop entries < 20, time Jacobian > 1, output frequency > .8")
    print("One-hop spectral L2 norm bound < 10^15 width^(7/2) for unit fresh profiles")


def residue(radius):
    # Parent legs, incoming child legs and output tested in their own
    # frames. Use gauge decoupling at the stationary join.
    pad = I(-radius, radius)
    parent = [[box(x)+pad for x in row] for row in carriers(1)[:4]]
    h = [tt(k, i < 2, i >= 2) for i, k in enumerate(parent)]
    E = enclosed_residual(parent, h)
    # Along the stationary ray only x,y TT components survive modulo gauge.
    plus, cross = (E[1][1]-E[2][2])/2, E[1][2]
    for side in (-1, 1):
        # 45 degree rotation sends P to -side X and X to side P.
        # Slot 3 is parallel to the central axis on this stationary fiber.
        child = [[-box(x)+pad*4 for x in row] for row in carriers(1)[:4]]
        tensors = [tt(k, i < 2, i >= 2) for i, k in enumerate(child)]
        X = tensors[2]
        P = tt(child[2])
        tensors[2] = symbol.matrix(lambda i, j: side*(cross*P[i][j]-plus*X[i][j]))
        R = [sum(row[i] for row in child) for i in range(4)]
        B = enclosed_residual(child, tensors)
        val = symbol.contract(B, tt(R))/2
        print("side", side, "stationary plus numerator, integer bounds in 1e-3",
              val.lo*1000//S, -((-val.hi*1000)//S))
        signed = val*(-side)
        check(159*S < signed.lo <= signed.hi < 233*S)


if __name__ == "__main__":
    separation()
    residue(S//10**7)
    one_hop(S//10**7)
