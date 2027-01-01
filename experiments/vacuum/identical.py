"""Repeat the original word at every scale. No reset or sensor-dependent routing.

The control replaces part of a trace inside the solver. It diagnoses dependence
on the selected slot; the intervention need not itself solve all constraints.
"""
from math import cos, sin
import numpy as np
from experiment import X, one, two, independent, score, count

B = 1.28


def areas(k):
    z = B/2
    r, s = cos(z)-z*sin(z)/k, -z*sin(z)/k
    x = r*cos(z)+s*sin(z)/z
    y = s*cos(z)-z*r*sin(z)
    t = x+y/k
    return r*r+t*t-1, 2*t*t-1


def primary(k, m, n):
    out = np.empty(12*n)
    one(B, X, 8, m, 1/k, n, out)
    p = out.reshape(4, n, 3)
    # Integrate sqrt(phi_v^2 + exp(-2 phi) W_v^2) dv, independent of M.
    lengths = np.linalg.norm(p[:, :, :2], axis=2).mean(axis=1)/k
    p[:, :, :2] /= p[:, :, 2:]
    return lengths/B, score(p)[:, 0]


def downstream(k, c, m, n, switch=0, verify=False):
    out = np.empty(12*n)
    two(B, X, 8, m, 1/k, n, out, X[8*c:8*c+8], 8, B, switch)
    p = out.reshape(4, n, 3)
    # q/sqrt(A) uses the rescaled coordinate. Express output in child units.
    p[:, :, :2] /= p[:, :, 2:]
    err = 0.
    if verify:
        ref = np.empty_like(out)
        area = independent(X, X, B, k, c, m, n, ref)
        assert abs(area-areas(k)[0]) < 1.e-10
        q = ref.reshape(4, n, 3)
        q[:, :, :2] /= k
        err = np.max(np.abs(p-q))
        assert np.all(np.sign(score(p)[:,0]) == np.sign(score(q)[:,0]))
    return score(p)[:, 0], err


def run():
    print("Identical next word. k, strip A, full A, max length/input, parent signs,"
          " pairs intact/slot removed/slot X flipped, max solver diff, max relative gain error")
    for k in (8, 16, 24, 32, 33, 40, 64, 128, 256, 1024):
        strip, full = areas(k)
        lengths, means = primary(k, 96, 96)
        signs = np.count_nonzero(means*np.array([1,1,1,-1]) > 0)
        assert lengths.max() < 160/(33*k) and full < 0
        print(k, f"{strip:.8f} {full:.8f} {lengths.max():.9f}", signs, end=" ")
        if strip <= 0:
            print("focus before strip ends")
            continue
        counts = []
        for ctl in (0,3,6):
            result = [downstream(k, c, 64, 64, ctl, ctl==0) for c in (0,1)]
            vals = np.array([a for a,b in result])
            if ctl==0:
                err = max(b for a,b in result)
                ideal = .03*np.array([[1,1,1,1],[-1,-1,-1,1]])
                deviation = np.max(np.abs(vals/ideal-1))
                if k==64:
                    clean = vals
            counts.append(count(vals))
        print(*counts, f"{err:.3e} {deviation:.6f}")
        assert deviation > .1
    print("k=64, mean child X in child units. Rows c=0 and c=1, columns 00 01 10 11")
    print(clean)
    print("k=64 refinement. m, two-formulation max absolute discrepancy, correct pairs")
    for m in (16, 32, 64, 128):
        result = [downstream(64, c, m, 96, verify=True) for c in (0,1)]
        print(m,max(b for a,b in result),count([a for a,b in result]))
    print("identical receiver audit complete")


if __name__ == "__main__":
    run()
