"""Initial geometry of the isolated R pump, in the units of pump.py.

Run from the repository root with python3 experiments/localized/strong_pump.py.
No evolution, horizon search or extrapolation from a failed solve.
"""
import argparse
from math import pi

import numpy as np

from constraints import newton
from receiver import packet


def source_grid(n):
    """Cell centres spanning the unit cube. n is cells per physical unit."""
    if n < 12 or n % 2:
        raise ValueError("use an even resolution of at least 12")
    h = 1 / n
    x = (np.arange(n) + .5) * h - .5
    xyz = np.ix_(x, x, x)
    radius2 = sum(a*a for a in xyz)
    pump = 2 * packet(*(2*a for a in xyz), 0, 1, 0)
    power = np.sum(pump**2, axis=(-1, -2))
    if np.any(power[radius2 >= .25]) or not np.allclose(power, power[::-1,::-1,::-1]):
        raise ArithmeticError("support or inversion symmetry failed")
    return h, radius2, power, newton(power.shape, h)


def density(grid, p):
    """Damped Picard iteration. Evaluate the undamped residual at the saved state."""
    if not np.isfinite(p) or p < 0:
        raise ValueError("expected finite nonnegative pump magnitude")
    h, r2, power, green = grid
    weight = p*p*power
    # Solve the spatially constant peak equation to initialize the iteration.
    peak = float(green(weight).max())
    a, b = 1., 1. + peak**.125
    for _ in range(48):
        c = (a + b)/2
        if (c - 1)*c**7 < peak:
            a = c
        else:
            b = c
    psi = np.full_like(power, b)
    for step in range(1, 241):
        rho = weight * psi**(-7)
        change = 1 + green(rho) - psi
        residual = float(np.max(abs(change)))
        if residual <= 2e-12:
            break
        psi += (.22 if peak > .1 else .8) * change
    else:
        raise ArithmeticError(f"constraint iteration failed at p={p}")
    if psi.min() < 1 - 3e-12 or not np.all(np.isfinite(psi)):
        raise ArithmeticError("invalid conformal factor")
    # Independent fourth-order interior check of 8 Laplacian(psi) + rho.
    lap = sum(-np.roll(psi,2,j) + 16*np.roll(psi,1,j) - 30*psi
              + 16*np.roll(psi,-1,j) - np.roll(psi,-2,j)
              for j in range(3))/(12*h*h)
    defect = np.max(abs((8*lap+rho)[2:-2,2:-2,2:-2])) / (rho.max() or 1.)
    dm = rho * h**3 / (16*pi)
    return dm, psi.max(), residual, defect


def solve(grid, p, screen=.5):
    """Mean and upper estimate of the scaled expansion on an exterior sphere."""
    if not np.isfinite(screen) or screen < .5:
        raise ValueError("expected exterior sphere")
    dm, peak, residual, defect = density(grid, p)
    r2 = grid[1]
    # Inversion pairing and Jensen bound psi + 2r d_r psi from above.
    factor = (screen**2 - r2) / (screen**2 + r2)**1.5
    upper = 1 - .5*np.sum(dm * factor)
    mean = 1 - dm.sum()/(2*screen)
    return (dm.sum(), peak, residual, defect, mean, upper)


STRENGTHS = (1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", nargs="+", type=int, default=[16, 24, 32, 48, 64])
    parser.add_argument("--pump", nargs="+", type=float, default=STRENGTHS)
    args = parser.parse_args()
    print("n p ADM psiMax fixedResidual relativePDE meanQ upperQ")
    for n in args.n:
        grid = source_grid(n)
        for p in args.pump:
            print(n, f"{p:g}", *(f"{x:.9g}" for x in solve(grid, p)), flush=True)


if __name__ == "__main__":
    main()
