"""Finite-width retarded fifth-order pairing. All figures are estimates.

Use the six signed spatial spectra (five inputs, one reflected test) of
cubic_packets.py with cutoff from radius 8 to 9 in scaled coordinates.
After division by eps^4 the outer weighted source gives UNIT/(i*pi).
For P the first three signed momenta and rho=|P_space|, put
    l=(P_0+rho)/eps,
    eps G_ret = [(l-i0)^(-1) + eps/(rho-P_0+i0)]/(2 rho).
The other half-wave is nonsingular on the supported chart. We include it
in the regular integral. The delta contribution is half the shell jump.
We integrate the PV after symmetric subtraction and integrate a Gaussian
control analytically. Neither quadrature nor the small tails are certified.
"""
import argparse
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import erf, ndtri, roots_hermitenorm
from scipy.stats import qmc

from cubic_packets import BASE, E, N, UNIT
from gravity_computer.cubic import carriers, circular, geometry, rotation, screens
from gravity_computer.radiation import residual

EPS, OFFSET = 1.e-4, .25
DELAY = np.array([1., -1.])


def source(rows, side, probe_seed, check=False):
    """B excludes the parent inverse. F keeps even non-TT terms off shell."""
    k = rows[:5]
    test = circular(-rows[-1], probe_seed)
    h = screens(k, side)
    b = residual(k, h, parent_mask=7, parent_inverse=0.)
    parent = residual(k[:3], h[:3])
    f = residual(np.vstack((k[:3].sum(0), k[3:])), np.stack([parent, *h[3:]]))
    if check:
        full = residual(k, h, parent_mask=7, parent_inverse=-.75)
        np.testing.assert_allclose(full, b - .75*f, atol=1e-9, rtol=0)
    return np.vdot(test, b)/2, np.vdot(test, f)/2


def chart(center, normal, tangent, ell, x):
    """Newton solve total=0 and P0+rho=eps*ell. Use stable differences."""
    for _ in range(6):
        d = x.reshape(6, 3)
        p = center[:, 1:] + EPS*d
        t = np.sign(center[:, 0])*np.linalg.norm(p, axis=1)
        dt = ((p + center[:, 1:])*d).sum(1)/(t + center[:, 0])
        sub = d[:3].sum(0)
        v = -N + EPS*sub
        rho = np.linalg.norm(v)
        error = np.r_[dt.sum(), d.sum(0), dt[:3].sum()+(v-N)@sub/(rho+1)-ell]
        g = p/t[:, None]
        jac = np.vstack([g.ravel(), np.tile(np.eye(3), 6),
                         np.r_[(g[:3]+v/rho).ravel(), np.zeros(9)]]) @ normal
        if np.max(abs(error)) < 2.e-12:
            # Divide out the normal and tangent sampling Gaussian together.
            weight = np.exp((tangent@tangent - x@x)/2)/abs(np.linalg.det(jac))
            for radius in np.linalg.norm(d, axis=1):
                if radius >= 9:
                    weight = 0.
                elif radius > 8:
                    a, b = np.exp(-1/(radius-8)), np.exp(-1/(9-radius))
                    weight *= b/(a+b)
            transverse = sub - (N@sub)*N
            bend = transverse@transverse/(rho-v@N)
            phase = np.exp(1j*DELAY*(ell-EPS*bend))
            return np.column_stack((t, p)), weight*phase, rho, sub@E
        x -= normal @ np.linalg.solve(jac, error)
    raise ArithmeticError("failed to solve scaled shell equations")


class Pairing:
    def __init__(self, side):
        self.side = side
        k = carriers(side)
        self.center = np.vstack([k, -k.sum(0)])
        self.seed = rotation(side)[1:, 1:] @ E
        q, w = geometry(side)
        basis = np.linalg.qr(q.T, mode="complete")[0]
        self.normal, self.kernel = basis[:, :5], basis[:, 5:]
        self.det = sqrt(np.linalg.det(q @ q.T))
        self.g = self.normal @ np.linalg.inv(q @ self.normal)[:, -1]
        self.sd = 1/np.linalg.norm(self.g)
        self.shift = side*OFFSET*w[0]
        self.b0, f0 = source(self.center, side, self.seed, check=True)
        np.testing.assert_allclose(f0, BASE, atol=1.e-10, rtol=0)
        # The tangent Gaussian phase separates into a transverse displacement
        # on ker(q) and a signed frequency shift on the normal line.
        a = self.shift @ self.kernel
        scale = UNIT/self.det*np.exp(-.5*(a@a))
        rate = self.sd*(DELAY + self.shift@self.g)
        delta = np.full(2, scale*BASE/2)
        pv = delta*erf(rate/sqrt(2))
        self.volume = sqrt(2*pi)*self.sd
        reg = scale/(1j*pi)*EPS*(self.b0+BASE/4)*self.volume*np.exp(-.5*rate**2)
        self.control = np.array([delta, pv, reg])
        # Verify the characteristic functions used for both smooth and PV
        # control integrals by direct one-dimensional numerical integration.
        for j, v in enumerate(rate):
            odd = quad(lambda z: np.exp(-z*z/2)*np.sin(v*z)/z, 0, 12)[0]
            even = quad(lambda z: np.exp(-z*z/2)*np.cos(v*z), 0, 12)[0]
            np.testing.assert_allclose([2*odd/pi, 2*even/sqrt(2*pi)],
                                       [pv[j]/delta[j], np.exp(-v*v/2)],
                                       rtol=0, atol=1.e-10)

    def difference(self, y, ell, check):
        """Return pole density and regular density minus their tangent controls."""
        z = y + self.g*ell
        rows, weight, rho, offset = chart(self.center, self.normal, z, ell, z.copy())
        b, f = source(rows, self.side, self.seed, check)
        weight *= np.exp(1j*self.side*OFFSET*offset)
        reference = np.exp(1j*(self.shift@z + DELAY*ell))/self.det
        pole = weight*f/(2*rho) - reference*BASE/2
        regular = weight*(b + f/(2*rho*(2*rho-EPS*ell))) - reference*(self.b0 + BASE/4)
        return UNIT*pole, UNIT*EPS*regular

    def sample(self, draws, order):
        # Even Gauss-Hermite nodes after rescaling to unit normal variance.
        # The opposite nodes exactly cancel the common pole subtraction.
        nodes, weights = roots_hermitenorm(order)
        if order % 2:
            raise ValueError("use an even number of nodes")
        result = []
        for i, draw in enumerate(draws):
            y = self.kernel @ draw
            shell, _ = self.difference(y, 0., False)
            pv, reg = np.zeros((2, 2), complex)
            for j in range(order//2, order):
                ell = self.sd*nodes[j]
                a, u = self.difference(y, ell, i == 0 and j == order//2)
                b, v = self.difference(y, -ell, False)
                scale = self.sd*weights[j]/(1j*pi)
                pv += scale*((a-shell) - (b-shell))/ell
                reg += scale*(u+v)
            result.append(self.control + np.array([shell, pv, reg]))
        return np.array(result)


def fmt(z):
    return f"{z.real:.5f} {z.imag:+.5f}i"


def run(side, quick):
    model = Pairing(side)
    power, repeats, order = (2, 2, 16) if quick else (4, 3, 24)
    runs = []
    for i in range(repeats):
        u = qmc.Sobol(13, scramble=True, seed=810+i).random_base2(power)
        gaussian = ndtri(u)
        draws = np.vstack((gaussian, -gaussian))
        if not i:
            coarse = model.sample(draws, order//2).mean(0)
        run = model.sample(draws, order)
        runs.append((run[:len(u)] + run[len(u):])/2)
    runs = np.array(runs)
    if not (np.isfinite(runs).all() and np.isfinite(coarse).all()):
        raise ArithmeticError("nonfinite paired response")
    refine = abs(runs[0].mean(0) - coarse).max()
    print(f"side {side:+d} normal std {model.sd:.7f}, GH {order//2} to {order}, "
          f"max change in first run components {refine:.6g}")
    for j, delay in enumerate(DELAY):
        mean = runs.mean((0, 1))[:, j]
        control = model.control[:, j].sum()
        print(f"d={delay:+g} tangent {fmt(control)}")
        print(f"  half-jump {fmt(mean[0])}  PV {fmt(mean[1])}  regular {fmt(mean[2])}")
        for n in (2**(power-1), 2**power):
            totals = runs[:, :n, :, j].sum(2).mean(1)
            print(f"  {repeats} x {n} antithetic pairs: {fmt(totals.mean())}  "
                  f"rms across scrambles {np.std(totals):.6g}")
        if abs(mean.sum()-control) > 20 or refine > .2:
            raise ArithmeticError("unexpected deviation from Gaussian control or coarse quadrature")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="smaller regression check")
    args = parser.parse_args()
    print("Numerical estimates, epsilon=0.0001, displacement side*0.25/epsilon, delay d/epsilon")
    print("Weighted pairing / epsilon^4. Regular includes the nonsingular half-wave.")
    for sign in (-1, 1):
        run(sign, args.quick)
