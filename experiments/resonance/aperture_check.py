"""Finite-aperture test of three nominal folded optical paths.

This is scalar paraxial transport after an imposed radial phase screen.
Use the ideal external three-mode combiner and matched receiver modes.
All reported powers are fractions of the original incident probe. There
is no normalization after clipping or after projection onto a mode.
"""
from itertools import product
from math import exp, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.fft import fft2, fftfreq, ifft2
from scipy.special import roots_hermitenorm

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.emission import RADII, SCALE, WAVELENGTH, fold, fork

WAIST = .003             # metres, intensity falls to exp(-2)
STOP = .012              # both planes
SPAN = .048              # periodic computational window
ZR = pi*WAIST**2/WAVELENGTH
CASES = tuple(product((0., .1, .95, 1., 1.1, 1.9, 2., 2.1), (-.015, 0., .015)))


def screen(x, b, n, dt):
    # Mirror-plane x is the local radial coordinate. No tangential phase
    # variation or change to the nominal propagation distance b is included.
    base = fold(1., t=14+dt)
    phase = np.array([fold(b+v, t=14+dt)-base for v in x])
    return np.exp(1j*SCALE*n*phase)


def independent(order):
    """Full-plane overlap by unitarity of free propagation.

    The y integral gives one in the marginal density. The x marginal is
    normal with standard deviation w/2. This route uses no Fourier grid.
    """
    node, weight = roots_hermitenorm(order)
    return np.array([[weight @ screen(WAIST*node/2, b, n, dt)/sqrt(2*pi)
                      for b in RADII] for n, dt in CASES])


def propagate(size):
    dx = SPAN/size
    x = (np.arange(size)-size//2)*dx
    radius2 = x[:, None]**2 + x**2
    pupil = radius2 <= STOP**2
    narrow = radius2 <= (.5*WAIST)**2
    f = fftfreq(size, dx)
    freq2 = f[:, None]**2 + f**2
    norm = sqrt(2/pi)/WAIST
    incident = norm*np.exp(-radius2/WAIST**2)*pupil
    power_in = dx**2*np.sum(incident**2)
    fields = np.empty((len(CASES), 3), complex)
    failure = np.empty(3, complex)
    error = 0.
    for j, b in enumerate(RADII):
        # Omit the compensated carrier phase on both paths.
        propagator = np.exp(-1j*pi*WAVELENGTH*b*freq2)
        q = 1 + 1j*b/ZR
        matched = norm/q*np.exp(-radius2/(q*WAIST**2))
        for i, (n, dt) in enumerate(CASES):
            u = incident*screen(x, b, n, dt)[None, :]
            out = ifft2(fft2(u)*propagator)
            received = matched.conj()*out
            fields[i, j] = dx**2*np.sum(received[pupil])
            error = max(error, abs(dx**2*np.sum(abs(out)**2)-power_in))
            if n == 0. and dt == 0.:
                failure[j] = dx**2*np.sum(received[narrow])
                # Also test the field, since back-projecting onto a matching
                # mode alone is insensitive to some propagation errors.
                defect = sqrt(dx**2*np.sum(abs(out-matched)**2))
                if size >= 128 and defect > 1.e-6:
                    raise ArithmeticError("unmodulated Gaussian field mismatch")
    if error > 1.e-11:
        raise ArithmeticError("FFT power drift before collection")
    return fields, failure


def powers(fields):
    # 1/sqrt(3) each for preparation and the unitary three-port DFT.
    x = np.fft.fft(fields)/3
    ports = abs(x)**2
    children = abs(fork(x)[:2])**2
    np.testing.assert_allclose(sum(ports), np.mean(abs(fields)**2), atol=1.e-13, rtol=0)
    np.testing.assert_allclose(sum(children), sum(ports[:2]), atol=1.e-13, rtol=0)
    return ports, children


def main():
    print(f"waist {WAIST:g} m, stop {STOP:g} m, Rayleigh length {ZR:.7g} m")
    ref = independent(32)
    np.testing.assert_allclose(ref, independent(16), rtol=0, atol=1.e-12)
    # Bound the continuum overlap change by moving each stop to the other
    # side of the inner product in turn. Each discarded Gaussian tail norm
    # is exp(-a^2/w(z)^2). This bound excludes FFT discretization error.
    tails = exp(-(STOP/WAIST)**2) + exp(-(STOP/WAIST)**2/(1+(max(RADII)/ZR)**2))
    print(f"Full-plane to stopped projection error bound {tails:.4g}")
    for size in (32, 64, 128, 256):
        fields, failure = propagate(size)
        err = np.max(abs(fields-ref))
        print(f"{size:3d} pixels/side, max complex difference from full plane {err:.3e}")
        if size >= 128 and err > tails + 1.e-9:
            raise ArithmeticError("disagreement with Gaussian integration")
    print("count dt(m)    port0       port1       port2      true/2      contrast     child+      child-")
    true, false, mismatch, loss = [], [], [], []
    for (n, dt), row in zip(CASES, fields):
        p, child = powers(row)
        share = sum(p[:2])/2
        contrast = 2*share-p[2]
        print(f"{n:4.2f} {dt:+.3f}", *(f"{x:.8f}" for x in (*p, share, contrast, *child)))
        (true if n < 1.5 else false).extend(child)
        mismatch.append(max(abs(child-share)))
        loss.append(1-sum(p))
    print(f"min true {min(true):.8f}, max false {max(false):.8f}, max missing {max(loss):.8f}")
    print(f"max departure of either child from half the true power {max(mismatch):.8f}")
    if min(true) < .48 or max(false) > .0155 or min(loss) < -1.e-10:
        raise ArithmeticError("selected endpoint test failed")
    p, child = powers(failure)
    print("1.5 mm receiver stop only, n=0, dt=0. Child powers", *(f"{x:.5f}" for x in child))
    # At count zero an untruncated mirror gives the radial integral exactly.
    # The small pupil is only eight grid steps in radius, so check the
    # failure margin against this continuum calculation as well.
    narrow = 1-np.exp(-.5/(1+(np.array(RADII)/ZR)**2))
    _, expected = powers(narrow)
    print("Continuous narrow pupil, untruncated mirror", *(f"{x:.5f}" for x in expected))
    if max(child) >= .1 or max(expected) >= .1 or max(abs(child-expected)) > .01:
        raise ArithmeticError("small-stop negative control failed")


if __name__ == "__main__":
    main()
