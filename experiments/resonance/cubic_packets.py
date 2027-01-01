"""Verify the leading retarded limit, and sample the finite-width shell jump.

The jump is retarded minus advanced. A finite-width estimate of the
principal value would be needed to infer the retarded value from it.
"""
from math import pi
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri
from scipy.stats import qmc

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.cubic import (PORTS, SEEDS, VERTEX, carriers, circular,
                                    geometry, limit, link_gain, rotation, screens)
from gravity_computer.energy import C, G, energy_unit
from gravity_computer.radiation import residual

N = PORTS[3, 1:]
E = SEEDS[3]
BASE = -4*abs(VERTEX)**2
UNIT = pi**2*pi**(-4.5)*(2*pi)**6.5


def quadrature(side):
    q, w = geometry(side)
    gram = q @ q.T
    cov = w @ (np.eye(18)-q.T @ np.linalg.solve(gram, q)) @ w.T
    vals, axes = np.linalg.eigh(cov)
    value = UNIT*BASE/np.sqrt(np.linalg.det(gram))
    for lam, shift in zip(vals, axes[0]):
        def integrand(z):
            return np.exp(-.5*z*z+10j*(side*shift*np.sqrt(lam)*z-lam*z*z/2))
        value *= sum(unit*quad(lambda z: part(integrand(z)), -10, 10,
                               epsabs=1e-11, limit=500)[0]
                     for part, unit in [(np.real, 1), (np.imag, 1j)])/np.sqrt(2*pi)
    np.testing.assert_allclose(value, limit(side), atol=1e-6, rtol=0)
    print(f"side {side:+d} Gaussian paired limit {value.real:.6f} {value.imag:+.6f}i")


def shell(center, normal, eps, y):
    """Solve four total constraints and P0+|P|=0 along five normal axes."""
    x = y.copy()
    for iteration in range(5):
        offsets = x.reshape(6, 3)
        p = center[:, 1:]+eps*offsets
        time = np.sign(center[:, 0])*np.linalg.norm(p, axis=1)
        dt = ((p+center[:, 1:])*offsets).sum(1)/(time+center[:, 0])
        sub = offsets[:3].sum(0)
        v = -N+eps*sub
        rho = np.linalg.norm(v)
        constraints = np.r_[dt.sum(), offsets.sum(0), dt[:3].sum()+(v-N)@sub/(rho+1)]
        grads = p/time[:, None]
        jac = np.vstack([grads.ravel(), np.tile(np.eye(3), 6),
                         np.r_[(grads[:3]+v/rho).ravel(), np.zeros(9)]]) @ normal
        if np.max(abs(constraints)) < 1e-12:
            weight = np.exp((y@y-x@x)/2)/abs(np.linalg.det(jac))/rho
            for r in np.linalg.norm(offsets, axis=1):
                if r >= 9:
                    weight = 0.
                elif r > 8:
                    a, b = np.exp(-1/(r-8)), np.exp(-1/(9-r))
                    weight *= b/(a+b)
            transverse = sub-(N@sub)*N
            defect = transverse@transverse/(rho-v@N)
            return np.column_stack((time, p)), weight, defect, sub@E
        x -= normal @ np.linalg.solve(jac, constraints)
    raise ArithmeticError("shell convergence")


def jump(side, eps, samples):
    k = carriers(side)
    center = np.vstack([k, -k.sum(0)])
    q, w = geometry(side)
    frame = np.linalg.qr(q.T, mode="complete")[0]
    det = np.sqrt(np.linalg.det(q @ q.T))
    delta = []
    for j, draw in enumerate(samples):
        y = frame[:, 5:] @ draw
        rows, weight, bend, shift = shell(center, frame[:, :5], eps, y)
        legs = rows[:5]
        h = screens(legs, side)
        first = residual(legs[:3], h[:3])
        pole = residual(np.vstack((legs[:3].sum(0), legs[3:])), np.stack([first, *h[3:]]))
        if j < 4:
            def value(inv):
                return residual(legs, h, parent_mask=7, parent_inverse=inv)
            np.testing.assert_allclose(pole, (value(1)-value(-1))/2, atol=1e-9, rtol=0)
        test = circular(-rows[5], rotation(side)[1:, 1:] @ E)
        actual = np.sum(pole*test.conj())/2*weight*np.exp(10j*(side*shift-bend))
        a, b = w @ y
        tangent = BASE/det*np.exp(10j*(side*a-(a*a+b*b)/2))
        delta.append(UNIT*(actual-tangent))
    return np.array(delta)


def main():
    print("The finite-width control samples only the retarded minus advanced difference.")
    for side in (-1, 1):
        quadrature(side)
        for eps in (1e-4, 1e-5):
            deltas = np.array([jump(side, eps, ndtri(qmc.Sobol(
                13, scramble=True, seed=501+i).random_base2(6))) for i in range(4)])
            for count in (16, 64):
                means = deltas[:, :count].mean(1)
                value = limit(side)+means.mean()
                print(f"width {eps:g} 4 x {count} jump {value.real:.4f} {value.imag:+.4f}i "
                      f"correction rms across runs {np.std(means):.4f}")
            if np.max(abs(means)) > 3e5*eps:
                raise ArithmeticError("finite-width control")
    length = C/(2*pi*900)
    pumps = energy_unit()/link_gain(.001, energy_unit())
    print(f"900 Hz, cap .001, combined four-pump floor {pumps:.6e} J, "
          f"compactness at L/.001 {2*G*pumps/C**4*.001/length:.3f}")
    print(f"width .0001, delay {1e9*length/C:.5g} s, transverse separation {2e5*length:.5g} m")


if __name__ == "__main__":
    main()
