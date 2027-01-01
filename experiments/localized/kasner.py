"""One-step convergence against an exact affine transform of Kasner vacuum."""
import ctypes as ct
import os
from pathlib import Path

import numpy as np


P = np.array([1., -1/3, 2/3, 2/3])
ETA = np.array([-1., 1., 1., 1.])
L = np.array([[1., .34, -.17, .29],
              [.26, 1., .20, -.10],
              [-.23, .19, 1., .07],
              [.07, .12, -.18, 1.]])
N = 21
MID = N//2


def exact(h, t):
    x, y, z = np.ix_(*[(np.arange(N)-MID)*h]*3)
    tau = L[0, 0]*t + L[0, 1]*x + L[0, 2]*y + L[0, 3]*z
    diagonal = np.exp(2*P[:, None, None, None]*tau)*ETA[:, None, None, None]
    g = np.einsum('aijk,ab,ac->bcijk', diagonal, L, L)
    v = np.einsum('aijk,ab,ac,a->bcijk', diagonal, L, L, 2*P*L[0, 0])
    packed = np.triu_indices(4)
    return np.ascontiguousarray(np.concatenate(
        (g[packed]-np.diag(ETA)[packed][:, None, None, None], v[packed])))


def main():
    lib = ct.CDLL(str((Path(os.getenv("SOLVER_DIR", "."))/"harmonic.so").resolve()))
    evolve = lib.evolve
    evolve.argtypes = [np.ctypeslib.ndpointer(np.float64, ndim=4, flags="C_CONTIGUOUS"),
                       ct.c_int, ct.c_int, ct.c_int, ct.c_double, ct.c_double, ct.c_int]
    evolve.restype = ct.c_int
    previous = None
    print("Affine Kasner one step, dt/h=0.32. Center errors and local orders")
    print("h max_g max_V order_g order_V")
    for h in (.08, .04, .02, .01):
        t = .024
        dt = .32*h
        u = exact(h, t)
        status = evolve(u, N, N, N, h, dt, 1)
        if status:
            raise RuntimeError(f"evolve failed with status {status}")
        # Each of the four stages reaches at most two cells per direction.
        # No boundary condition enters these center values.
        diff = abs(u-exact(h, t+dt))[:, MID, MID, MID]
        error = np.array([max(diff[:10]), max(diff[10:])])
        if not np.all(np.isfinite(diff)) or not np.all(error > 0):
            raise ArithmeticError("invalid Kasner errors")
        if previous is None:
            print(h, *(f"{x:.8g}" for x in error), "-", "-")
        else:
            order = np.log2(previous/error)
            print(h, *(f"{x:.8g}" for x in (*error, *order)))
            if not np.all((order > 4.5) & (order < 5.5)):
                raise ArithmeticError("expected fifth-order local errors")
        previous = error
    if max(previous) > 1.e-12:
        raise ArithmeticError("excessive finest-grid error")


if __name__ == "__main__":
    main()
