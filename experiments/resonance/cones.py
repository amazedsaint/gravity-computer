"""Bracket the first extra null subtotal, with the final output on shell.

Uses integer intervals and two intermediate value arguments. Masks count
the seven selected labels, with bit zero the first shared signed leaf.
"""
from fractions import Fraction as Q
from support import I, S, box, carriers, check, enclosed_residual, symbol, tt


def norm(v):
    return sum(x*x for x in v).root()


def subtotal(rows, mask):
    return [sum(row[j] for i, row in enumerate(rows) if mask >> i & 1)
            for j in range(4)]


def sign(t):
    check(t.hi*t.lo > 0)
    return 1 if t.lo > 0 else -1


def gradient(q, row):
    rho = norm(q[1:])
    return [x/rho-sign(q[0])*y/row[0] for x, y in zip(q[1:], row[1:])]


def exclude(rows, mask, radius):
    q = subtotal(rows, mask)
    m = mask.bit_count()
    rho = norm(q[1:])
    time = I(max(0, q[0].lo, -q[0].hi), max(-q[0].lo, q[0].hi))
    distance = rho-time
    if max(distance.lo, -distance.hi) > 2*m*radius*S:
        return
    check(rho.lo > m*radius*S and time.lo > m*radius*S)
    # Only terms with positive curvature in the direction toward zero.
    toward = -sign(distance)
    bound = box(m*m if toward > 0 else 0)/(rho-m*radius)
    slope = box(0)
    for i, row in enumerate(rows):
        if mask >> i & 1:
            slope += norm(gradient(q, row))
            if -toward*sign(q[0])*sign(row[0]) > 0:
                bound += box(1)/(sign(row[0])*row[0]-radius)
    error = slope*radius+bound*(radius**2/2)
    check(max(distance.lo, -distance.hi) > error.hi)


def certify(side):
    rows = [[box(x) for x in row] for row in carriers(side)]
    special = 70 if side == 1 else 69
    tested = 0
    for mask in range(1, 127):
        if mask.bit_count() >= 2 and mask != 15:
            exclude(rows, mask, Q(120 if mask == special else 123, 10000))
            tested += 1
    check(tested == 118)
    inner, outer = [subtotal(rows, m) for m in (special, 127)]
    directions = []
    for i, row in enumerate(rows):
        v = gradient(inner if special >> i & 1 else outer, row)
        directions.append([x/norm(v) for x in v])

    def shifted(t, s):
        changed = []
        for i, (row, d) in enumerate(zip(rows, directions)):
            a = t if special >> i & 1 else s
            p = [x+a*y for x, y in zip(row[1:], d)]
            changed.append([sign(row[0])*norm(p), *p])
        return changed

    def gap(t, s, mask):
        q = subtotal(shifted(t, s), mask)
        check(sign(q[0]) == (-1 if mask == special else 1))
        return norm(q[1:])-sign(q[0])*q[0]

    lo, hi = box(Q(122, 10000)), box(Q(123, 10000))
    check(gap(lo, box(0), special).hi < 0 < gap(hi, box(0), special).lo)
    t = I(lo.lo, hi.hi)
    left, right = gap(t, box(0), 127), gap(t, hi, 127)
    check(left.hi < 0 < right.lo)
    # A narrow witness box for direct enclosure of the two nested residuals.
    t0 = Q(12227078969340277, 10**18)
    s0 = Q(10406375631509850, 10**18)
    dt, ds = Q(1, 10**16), Q(1, 10**15)
    check(gap(box(t0-dt), box(0), special).hi < 0 < gap(box(t0+dt), box(0), special).lo)
    ti = I(box(t0-dt).lo, box(t0+dt).hi)
    check(gap(ti, box(s0-ds), 127).hi < 0 < gap(ti, box(s0+ds), 127).lo)
    si = I(box(s0-ds).lo, box(s0+ds).hi)
    witness = shifted(ti, si)
    check(symbol.square(subtotal(witness, 15)).hi < -4*S//1000)
    print("shared parent square below -0.004 in the narrow witness box")
    # These labels overlap the parent but neither contains the other.
    check(special & 15 not in (0, 15, special))
    print(f"side {side:+d}  118 masks excluded through .0120, all but {special} through .0123")
    print(f"inner sign change (.0122,.0123), total gap at endpoints < {left.hi*10000//S+1}/10000 "
          f"and > {right.lo*10000//S}/10000")
    print("extra cone meets outgoing shell, overlapping masks exclude a double pole in one tree")
    selected = [i for i in range(7) if special >> i & 1]
    rest = [i for i in range(7) if i not in selected]
    tensors = [tt(k, i in (0, 1, 4, 5), i in (2, 3, 6)) for i, k in enumerate(witness)]
    cubic = enclosed_residual([witness[i] for i in selected], [tensors[i] for i in selected])
    sub = subtotal(witness, special)
    out = subtotal(witness, 127)
    check(symbol.square(sub).lo <= 0 <= symbol.square(sub).hi)
    check(symbol.square(out).lo <= 0 <= symbol.square(out).hi)
    pole = enclosed_residual([sub]+[witness[i] for i in rest], [cubic]+[tensors[i] for i in rest])
    for cross in (False, True):
        value = symbol.contract(pole, tt(out, cross=cross))/2
        signed = value if cross else side*value
        lo, hi = (178764, 178765) if cross else (19954, 19956)
        check(lo*S < signed.lo*1000 <= signed.hi*1000 < hi*S)
        print("cross", cross, "bounds in 1e-6", value.lo*10**6//S, -((-value.hi*10**6)//S))


if __name__ == "__main__":
    for side in (-1, 1):
        certify(side)
