"""An orientation-uniform refinement of the isolated-pump sphere test at r=1/2."""
from math import sqrt
import numpy as np

from strong_pump import density, source_grid


def bounds(n, p):
    grid = source_grid(n)
    dm, _, _, _ = density(grid, p)
    r2 = grid[1]
    coord = (np.arange(n) + .5)/n - .5
    a = np.array(np.meshgrid(coord, coord, coord, indexing="ij")) / (.25+r2)
    a = a.reshape(3, -1)
    w = (.5 * dm * (.25-r2) / (.25+r2)**1.5).ravel()
    if w.sum() <= 0:
        raise ValueError("need a nonzero pump")
    # An antipodal pair gives the even part of (1-v)^(-3/2).
    moment = (a*w) @ a.T / w.sum()
    mu = np.linalg.eigvalsh(moment)[0]
    t = sqrt(mu)
    even = ((1-t)**(-1.5) + (1+t)**(-1.5))/2
    upper = 1 - w.sum()*even
    # Direct samples, independent of the eigenvalue bound.
    axes = 1 - np.sum(w/(1-a)**1.5, axis=1)
    total = 1 - (1-upper)/1.001**7 + .003
    return 1-w.sum(), mu, upper, total, *axes


if __name__ == "__main__":
    print("n p upperQ minMoment refinedQ withBits axisX axisY axisZ")
    for n in (16, 24, 32, 48, 64):
        print(n, 10000, *(f"{v:.10g}" for v in bounds(n, 10000)), flush=True)
