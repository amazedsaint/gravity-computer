"""Classical paired, lossless cavity model with a radiation-pressure link.

True is +1. The signs of the forces are fixed by rail orientation. Each
transducer is pumped, with a second resonator for force balance. Dimensionless
time is in inverse mechanical angular frequencies.
"""
from math import pi, sqrt

import numpy as np
from .energy import C

ROOT = sqrt(3.)


def field(x):
    """One-port reflected field with a constant pi phase trim."""
    return (1+1j*x)/(1-1j*x)


def rails(x):
    """Powers after mixing the steady reflection with a fixed reference."""
    r = field(x)
    return abs(r+1j)**2/4, abs(r-1j)**2/4


def response(x):
    a, b = rails(x)
    return a-b


def gate(a, b, *, shifts=(0., 0., 0.)):
    """Steady normalized differential power with additive disturbances."""
    d, e, f = shifts
    x = (1-a-b)/ROOT+d
    y = 2*response(x)/ROOT+e
    return response(y)+f


def budget(length=.01, wavelength=1064.e-9, halfwidth=1.e6, stiffness=1., temp=300.):
    """SI estimates. Halfwidth in Hz, stiffness in N/m, pump per transducer."""
    if not all(np.isfinite([length, wavelength, halfwidth, stiffness, temp])) or (
            min(length, wavelength, halfwidth, stiffness) <= 0 or temp < 0):
        raise ValueError("positive geometry, linewidth, spring and nonnegative temperature required")
    displacement = length*wavelength*halfwidth/C
    force = stiffness*displacement
    pump = force*C/ROOT
    ratio = pump/(4*pi*halfwidth*length*force)
    thermal = sqrt(1.380649e-23*temp/stiffness)/displacement
    return displacement, force, pump, ratio, thermal


def children(a, b, left, right, *, stop=40., speed=10., tol=1.e-9):
    """Start six mechanics and optical amplitudes from zero, pump step at 0.

    The other cavity of each balanced pair is the complex conjugate.
    Equal damping, drive and opposite detunings make this subspace invariant.
    """
    from scipy.integrate import solve_ivp
    if min(speed, stop, tol) <= 0:
        raise ValueError("positive rates, duration and tolerance required")

    def rhs(t, data):
        x, v, real, imag = data.reshape(4, 6)
        # Differential transmitted drive is read directly from the fields.
        # During ring-up the outgoing total power need not equal pump power.
        drive = np.array([1-a-b, 4*imag[0], 1-2*imag[1]-left, 4*imag[2],
                          1-2*imag[1]-right, 4*imag[4]])/ROOT
        return np.concatenate((v, drive-2*v-x, speed*(1-real-x*imag),
                               speed*(x*real-imag)))

    sol = solve_ivp(rhs, (0.,stop), np.zeros(24), method="DOP853",
                    rtol=tol, atol=tol*.01, t_eval=[stop])
    if not sol.success:
        raise ArithmeticError(sol.message)
    return 2*sol.y[:, -1].reshape(4, 6)[3, 1::2]
