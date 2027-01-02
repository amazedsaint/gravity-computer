"""Differential light travel lengths in a retarded, linearized decay model.

All coordinates in metres (time multiplied by c). Divide lengths by 4GE/c^4,
where E is the energy in ONE of the two opposite emitted pulses. Subtract
the inactive source. Fixed-clock phase is reported as a delay, using
exp(-ikt) for the light. Only use the coefficients before absorption.
"""
from math import asinh, hypot, isfinite, log, pi
import numpy as np

from .energy import C, G

RADII = (1., 1.5751970194, 4.)
WAVELENGTH = 1.064e-6


def direct(b, *, t=10., z=10., source=100., s=0.):
    """Ray delay and observable free-clock delay, for a pencil source."""
    a, w = source-z, t+source-s
    if not all(map(isfinite, (b, t, z, source, s))) or min(b, a, source) <= 0 or t >= source+s:
        raise ValueError("positive impact and source distance, before absorption required")
    r = hypot(a, b)
    if w <= r:
        return 0., 0.
    return log((w-a)*(r+a)/b**2), (w-r)/(2*r)-a*(w*w-r*r)/(4*r**3)


def fold(b, *, t=14., z=10., source=100., s=0., along=0., across=0.):
    """Delay to one central receiver up to a common term, for one source cell.

    The mirror is at radius b. along and across are source offsets resolved
    on the outward radial direction at that mirror and its perpendicular.
    t is the arrival label at the center. The mirror reflects at t-b.
    Average over a hollow source before interpreting a central clock.
    """
    a, w = source-z, t+source-s-b
    p, h = b-along, hypot(a, across)
    d, r = hypot(p, across), hypot(p, h)
    if not all(map(isfinite, (b, t, z, source, s, along, across))) or (
            min(b, a, d, source) <= 0 or t >= source+s or w <= r):
        raise ValueError("require off-source reflection inside emission cone before absorption")
    arc = asinh(p/h)+asinh(along/h)
    return -log(d)-arc-p*(w-r)/d**2+(p-a)*(w*w-r*r)/(4*r**3)


SPAN = fold(4.)-fold(1.)
SCALE = 4*pi/(3*SPAN)


def energy(wavelength=WAVELENGTH):
    """Joules per direction, for one active control at nominal geometry."""
    if not isfinite(wavelength) or wavelength <= 0:
        raise ValueError("positive finite wavelength required")
    return SCALE*wavelength*C**4/(8*pi*G)


def amplitudes(count, *, t=14., radii=RADII):
    """Lossless three-port readout for ideal relative pencil phases.

    Requires static path compensation, coherent preparation and recombination.
    """
    if not isfinite(count) or count < 0 or len(radii) != 3:
        raise ValueError("nonnegative finite count and three radii required")
    delay = np.array([fold(b, t=t) for b in radii])
    return np.fft.fft(np.exp(1j*count*SCALE*(delay-delay[0])))/3


def reuse(fields):
    """Local passive 50:50 merger of the two true ports. Keep the history port."""
    u, v, w = fields
    return np.array([(u+v)/2**.5, (u-v)/2**.5, w])


def fork(fields):
    """Two balanced intensities from one supplied triplet. No gravity implied.

    Cancel the DFT port phase and apply a quarter cycle. A general perturbation
    of the path phases breaks exact balance. The complex outputs retain history.
    """
    u, v, w = fields
    q = 1j*np.exp(2j*pi/3)*v
    return np.array([(u+q)/2**.5, (u-q)/2**.5, w])
