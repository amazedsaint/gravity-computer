"""Integer majorants for the regular and pole numerators in two receivers.

Every array element is a nonnegative Python integer in units of 1/S.
The carrier enclosures are independent of the floating point SDK.
"""
from pathlib import Path
import sys
from fractions import Fraction as Q
import numpy as np
from support import S, box, carriers, check


sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.energy import COEFFICIENT


def magnitude(x):
    return max(abs(x.lo), abs(x.hi))


def away(x):
    return max(x.lo, -x.hi)


def up(x, base=S):
    return (x+base-1)//base


def moment(legs, mask, r):
    k = np.sum([v for i, v in enumerate(legs) if mask >> i & 1], axis=0)
    a = np.array([magnitude(v) for v in k], dtype=object)
    w = mask.bit_count()*r
    norm = sum(v*v for v in k[1:])-k[0]**2
    return a+w, away(norm)-up(2*w*a.sum()+4*w*w)


def majorant(legs, masks, leaves, r, *, pole_mask=15):
    """Majorize the harmonic recursion. Suppress the parent field only
    in the regular calculation. Composite leaves keep their
    original masks when estimating the norm of a denominator perturbation.
    """
    size = 1 << len(masks)
    inv = np.zeros((size, 4, 4), dtype=object)
    inv[0] = np.eye(4, dtype=object)*S
    h = np.zeros_like(inv)
    h[1 << np.arange(len(masks))] = leaves
    lower = np.zeros((size, 4, 4, 4), dtype=object)
    gamma = np.zeros_like(lower)
    margins = {}
    for s in range(1, size):
        mask = sum(m for j, m in enumerate(masks) if s >> j & 1)
        k, margin = moment(legs, mask, r)
        a = np.array([j for j in range(1, s) if j & s == j], dtype=int)
        b = s ^ a
        if a.size:
            con = up((inv[b] @ lower[a].reshape(-1, 4, 16)).sum(0)).reshape(4, 4, 4)
            gauge = up((inv[b, None]*lower[a]).sum((0, 2, 3)))
            ric = np.outer(con.trace(axis1=0, axis2=2), k)+(k[:, None, None]*con).sum(0)
            # Sum over (part,r,l) of Gamma_part[r,j,l] Gamma_rest[l,i,r].
            left = gamma[a].transpose(2, 0, 1, 3).reshape(4, -1)
            right = gamma[b].transpose(2, 0, 3, 1).reshape(4, -1)
            ric += right @ left.T
            tr = gamma[a].trace(axis1=1, axis2=2)
            ric += (tr[:, :, None, None]*gamma[b]).sum((0, 1))
            e = up(2*ric+np.outer(k, gauge)+np.outer(gauge, k))
            if s == size-1:
                return e, margins
            if mask != pole_mask:
                check(margin > 0)
                margins[mask] = margin
                h[s] = up(e*S, margin)
        v = k[:, None, None]*h[s]
        lower[s] = up(v+v.transpose(1, 0, 2)+v.transpose(1, 2, 0), 2*S)
        a = np.append(a, s)
        gamma[s] = up((inv[a ^ s] @ lower[a].reshape(-1, 4, 16)).sum(0)).reshape(4, 4, 4)
        inv[s] = up((inv[a ^ s] @ h[a]).sum(0))
    raise AssertionError


def certify(side, radius):
    legs = np.array([[box(v) for v in row] for row in carriers(side)], dtype=object)
    r = box(radius).hi
    rows = [*legs, legs.sum(0)]
    for i, j in [(0, 1), (2, 3), (4, 5), (6, 7)]:
        diff = sum((rows[i][axis]/rows[i][0]-rows[j][axis]/rows[j][0])**2
                   for axis in range(1, 4)).root()
        error = sum(Q(2*r*(7 if t == 7 else 1), away(rows[t][0])) for t in (i, j))
        check(Q(away(diff), S)-error > Q(8, 5))
    w = Q(1)
    for row in legs:
        w *= Q(away(row[0])-r, S)
    check(w > Q(1, 4))
    tt = np.full((4, 4), 17*S//16, dtype=object)
    spatial = np.full((4, 4), S, dtype=object)
    spatial[0] = spatial[:, 0] = 0
    masks = [1 << i for i in range(7)]
    inputs = [spatial]*4+[tt]*3
    regular, margins = majorant(legs, masks, inputs, r)
    parent, _ = majorant(legs, masks[:4], inputs[:4], r)
    pole, _ = majorant(legs, [15, 16, 32, 64], [parent]+inputs[4:], r)
    check(len(margins) == 118)
    # TT readout in either the laboratory or transported screen.
    f, b = [up(t.sum()*17, 32*S) for t in (pole, regular)]
    check(type(f) is int and type(b) is int)
    print(f"side {side:+d} radius {radius}  gap > {min(margins.values())*10000//S}/10000")
    print(f"pair derivative > 8/5, frequency product > 1/4, F <= {f}, B <= {b}")
    pi = Q(3927, 1250)  # 3.1416
    d = Q(8, 5)
    check(64*pi**5/(3*Q(66, 100)*d*d) < 3900)
    check(16*pi**4/(9*d) < 109)
    check(4*(3900*f+109*b*radius) < COEFFICIENT)
    return f, b


def free_link(side):
    # support.py encloses the 2x2 symbol at this radius.
    r = Q(1, 10**7)
    rows = [[box(v) for v in row] for row in carriers(side)]
    link = [sum(t) for t in zip(*rows[:4])]
    output = [sum(t) for t in zip(*rows)]
    check(sorted(away(v[0]) for v in rows[4:6])[0] > S*(Q(95, 100)+r))
    low, high = sorted(rows[4:6], key=lambda v: away(v[0]))
    for v, w, delta in [(high, 112, r), (rows[6], 55, r), (link, 66, 4*r)]:
        check(away(v[0]) > S*(Q(w, 100)+delta))
    for a, b, j, d in [(link, rows[6], 3, 18), (low, output, 2, 12)]:
        check(away(a[j]/a[0]-b[j]/b[0]) > S*(Q(d, 10)+60*r))
    pi = Q(3927, 1250)
    w = Q(95*112*55*66, 100**4)
    check((pi**2*40/w)**2*(4*pi/3) < 1424**2*Q(18*12, 100))
    print("free link 2x2 fixed pump screens, derivatives > 1.8 and 1.2, constant < 1424")


if __name__ == "__main__":
    for side in (-1, 1):
        certify(side, Q(1, 1000))
        free_link(side)
