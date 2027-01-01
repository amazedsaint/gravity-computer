"""Seven-label Einstein recursion and numerical sampling of the stationary residue."""
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri
from scipy.stats import qmc

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.radiation import (ETA, K, carriers, frame, gap, probes,
                                        readout, residual, square)


def constraint(vectors):
    p = vectors[:4].sum(0)
    return np.r_[p[1:3], p[0]-p[3], vectors.sum(0)]


def derivative(legs):
    rows = []
    for i in range(7):
        for j in (1, 2, 3):
            e = np.zeros_like(legs)
            e[i, j] = 1
            e[i, 0] = legs[i, j]/legs[i, 0]
            rows.append(constraint(e))
    return np.array(rows).T


def lift(k, scale, x):
    """Difference quotient of signed null graph without subtractive loss."""
    x = x.reshape(7, 3)
    v = k[:, 1:]+scale*x
    time = np.sign(k[:, 0])*np.linalg.norm(v, axis=1)
    diff = np.sum((2*k[:, 1:]+scale*x)*x, axis=1)/(time+k[:, 0])
    return np.column_stack((diff, x))


def pole(legs, side, direct=False):
    h = probes(legs, side)
    if direct:
        def value(inv):
            return residual(legs, h, parent_inverse=inv)
        tensor = (value(1.)-value(-1.))/2
    else:
        source = residual(legs[:4], h[:4])
        tensor = residual(np.vstack([legs[:4].sum(0), legs[4:]]),
                          np.concatenate([source[None], h[4:]]))
    return readout(tensor, legs.sum(0), side)


def cutoff(r):
    if r <= 9:
        return 1.
    if r >= 10:
        return 0.
    s, t = np.exp(-1/(r-9)), np.exp(-1/(10-r))
    return t/(s+t)


def fiber(side, scale, draws):
    k = carriers(side)
    d = derivative(k)
    ortho = np.linalg.qr(d.T, mode='complete')[0]
    normal, tangent = ortho[:, :7], ortho[:, 7:]
    acc = []
    worst = 0.
    for n, u in enumerate(draws):
        x = tangent @ u
        for _ in range(4):
            v = lift(k, scale, x)
            jac = derivative(k+scale*v) @ normal
            x -= normal @ np.linalg.solve(jac, constraint(v))
        legs = k+scale*lift(k, scale, x)
        assert abs(constraint(lift(k, scale, x))).max() < 1e-12
        assert max(abs(square(legs))) < 1e-13
        assert abs(square(legs[:4].sum(0))) < 1e-13
        weight = np.prod([cutoff(r) for r in np.linalg.norm(x.reshape(7, 3), axis=1)])
        weight *= np.exp((u@u-x@x)/2)/abs(np.linalg.det(derivative(legs) @ normal))
        coeff = pole(legs, side)
        if n < 3:
            worst = max(worst, abs(pole(legs, side, True)-coeff).max())
        acc.append(weight*coeff)
    # After -2π³i/R₀ and the angular and time integrations, report
    # imaginary coefficients with ε^(7/2) removed and unit label amplitudes.
    unit = -2*pi**3/k[:, 0].sum() * pi**(-21/4)*(2*pi)**7
    return unit*np.array(acc), worst


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    print("Full seven-label recursion, replace parent inverse symbol by a variable")
    for side in (-1, 1):
        k = carriers(side)
        h = probes(k, side)
        target = k.sum(0)
        print("side", side, "output", *("%.9f" % x for x in target))
        assert np.allclose(target, frame(side) @ K, atol=1e-14, rtol=0)
        assert gap(side) > .08 and gap(side, 0) < 1e-13
        base = readout(residual(k, h, parent_inverse=0), target, side)
        slope = pole(k, side, True)
        print("regular part %.8f %.8f  pole %.8f %.8f" % (*base, *slope))
        assert max(abs(slope-[-side*196, 0])) < 1e-8
        for t in (-2., .5, 3.):
            got = readout(residual(k, h, parent_inverse=t), target, side)
            assert max(abs(got-base-t*slope)) < 1e-7
        # Approach the pole with a detuned external frequency. The total
        # need not be null here, so test the full unprojected tensor.
        ref = (residual(k, h, parent_inverse=1.)-residual(k, h, parent_inverse=-1.))/2
        errors = []
        for delta in (1e-4, 1e-5, 1e-6, 1e-7):
            changed = k.copy()
            changed[0] *= 1+delta
            q = square(changed[:4].sum(0))
            err = np.linalg.norm(q*residual(changed, h)-ref)/np.linalg.norm(ref)
            errors.append(err)
        print("raw residue relative errors at detuning 1e-4 through 1e-7",
              *("%.4e" % e for e in errors))
        assert np.all(np.diff(errors) < 0) and errors[-1] < 1e-3

        rng = qmc.Sobol(14, scramble=True, seed=873)
        draws = ndtri(rng.random_base2(7))
        print("Stationary coefficient divided by width^(7/2), imaginary parts in the child screen")
        amplitude, worst = fiber(side, 1e-8, draws)
        for n in (32, 64, 128):
            plus, cross = amplitude[:n].mean(0)
            print("samples %3d  plus %.6f cross %+.6f" % (n, plus, cross))
        print("maximum absolute seven vs nested symbol discrepancy %.3e" % worst)
        assert worst < 1e-7 and abs(plus-side*79855.85) < .1 and abs(cross) < .1

    # Independent time and radial integral of the local retarded pole.
    # Test Gaussian and exponential amplitudes, not the full packet kernel.
    print("Retarded sign control, normalized modulus for forward and reversed delay")
    for t in (2., 8., 32., 128.):
        pair = []
        for direction in (1, -1):
            # 1/(lambda-i0) = PV(1/lambda)+iπ delta(lambda).
            pv = quad(lambda v: np.exp(-v*v/2)*np.sinc(direction*t*v/pi)*direction*t,
                      0., 10., limit=500, epsabs=1e-12)[0]*2
            pair.append(abs((pi+pv)/(2*pi)*t/(1+1j*direction*t)))
        print("%.0f %.9f %.9f" % (t, *pair))
    assert abs(pair[0]-1) < .0001 and pair[1] < 1e-10


if __name__ == "__main__":
    main()
