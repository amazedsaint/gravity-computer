"""Check the two delay scales in the tangent Gaussian model, and probe
the complete tensor symbol off its parent shell with both polarizations.
"""
from math import erf, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.radiation import ETA, basis, carriers, frame, residual
from gravity_computer.energy import C, G, energy_unit, gain_bound, unity_floor


def gaussian(side):
    k = carriers(side)
    k = np.vstack([k, -k.sum(0)])
    maps = [np.vstack((v[1:]/v[0], np.eye(3))) for v in k]
    total = np.hstack(maps)
    p = total.copy()
    p[:, 12:] = 0
    normal = p[0]-p[3]
    rows = np.vstack([total, normal])
    # Orthogonal complement by SVD, compared with conditional covariance.
    tangent = np.linalg.svd(rows)[2][5:].T
    gram = rows @ rows.T
    s = 1/sqrt(np.linalg.inv(gram)[4, 4])
    w = p[1:3]
    cov = (w @ tangent) @ (w @ tangent).T
    np.testing.assert_allclose(cov, w @ (np.eye(24)-rows.T @ np.linalg.solve(
        gram, rows)) @ w.T, atol=1e-12)
    vals = np.linalg.eigvalsh(cov)
    # Unit L² Gaussian on each leaf, square-root energy pairing with
    # normalized unweighted dual. No frequency weights on the seven inputs.
    scale = -side*196*pi*(3*pi/2)*pi**(-6)*(2*pi)**9.5/sqrt(np.linalg.det(gram))
    print(f"side {side:+d}, normal sd {s:.8f}, transverse variances {vals[0]:.8f}, "
          f"{vals[1]:.8f}, plateau {scale:.6f}")
    for d in (-3, 0, 1, 3, 8):
        fraction = .5*(1+erf(s*d/sqrt(2)))
        # Gaussian principal value by subtraction. At zero use sinc(0).
        num = .5+quad(lambda x: d*np.sinc(d*x/pi)*np.exp(-.5*(x/s)**2),
                      0, 12*s, epsabs=1e-12)[0]/pi
        if abs(num-fraction) > 1e-10:
            raise ArithmeticError("retarded transition")
        print(f"delay in widths {d:2d}  signed fraction {fraction:.9f}")
    for t in (.01, .1, 1., 10., 100.):
        factor = np.prod((1+1.5j*t*vals)**(-.5))
        # Integrate the radial variable first, then average over angle.
        def integrand(theta):
            z = vals @ np.square([np.sin(theta), np.cos(theta)])
            return 1/(1+1.5j*t*z)
        num = sum(unit*quad(lambda x: part(integrand(x)), 0, 2*pi)[0]
                  for unit, part in [(1, np.real), (1j, np.imag)])/(2*pi)
        if abs(num-factor) > 1e-10:
            raise ArithmeticError("diffraction")
        print(f"delay in diffraction lengths {t:6.2f}  factor "
              f"{factor.real:.9f} {factor.imag:+.9f}i")


def off_shell(side):
    # Use real random helicity mixtures. Compare all tensor components
    # before any on-shell projection or approximate Ward identity.
    rng = np.random.default_rng(740)
    m = frame(side)
    worst = 0.
    for _ in range(8):
        k = carriers(side)
        v = rng.normal(size=(7, 3))
        k[:, 1:] += .001*v/np.linalg.norm(v, axis=1)[:, None]
        k[:, 0] = np.sign(k[:, 0])*np.linalg.norm(k[:, 1:], axis=1)
        h = []
        for i, row in enumerate(k):
            a = np.eye(4) if i < 4 else m
            screen = basis(ETA @ a.T @ ETA @ row, rng.normal(size=3))
            angle = rng.uniform(-pi, pi)
            h.append(a @ (np.cos(angle)*screen[0]+np.sin(angle)*screen[1]) @ a.T)
        b = residual(k, h, parent_inverse=0)
        f = residual(k, h, parent_inverse=1)-b
        sub = residual(k[:4], h[:4])
        composed = residual(np.vstack((k[:4].sum(0), k[4:])), [sub]+h[4:])
        worst = max(worst, np.linalg.norm(f-composed)/np.linalg.norm(composed))
    if worst > 1e-8:
        raise ArithmeticError("off-shell composition")
    print(f"8 detuned tensor comparisons below 1e-8, maximum {worst:.2e}")


if __name__ == "__main__":
    for side in (-1, 1):
        gaussian(side)
        off_shell(side)
    print("900 Hz   radius  free-link?   two-output floor [J]    compactness at L/r   gain bound at E0")
    for r, link in [(1e-3, False), (1e-5, False), (1e-7, False), (1e-7, True)]:
        e = unity_floor(r, link=link)
        xi = 2*G*e/C**4*r/(C/(1800*pi))
        print(f"{r:.0e} {str(link):>6s} {e:.7e} {xi:.7e} {gain_bound(r, energy_unit(), link=link):.7e}")
