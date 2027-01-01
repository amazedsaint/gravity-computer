"""Three real multipliers and twelve ideal buffered RC stages.

Compare frequency-domain mixing against integration of the time-domain
circuit. Voltages are peak phasors. No physical data or gravitational gain.
"""
from math import pi
import numpy as np


def response(m):
    return (2/(1+1j*m))**4


def phasors(phi, pumps):
    p = .25*np.exp(1j*pumps)
    seed = np.exp(1j*phi)
    parent = response(1)*p[0]*seed.conjugate()
    spur = response(3)*p[0]*seed
    ideal = response(1)*p[1:]*parent.conjugate()
    leak = response(1)*p[1:].conj()*spur
    return np.r_[parent, ideal+leak], ideal


def circuit(phi, pumps, steps):
    # Angular time in units of the nominal RC time. Four cascaded
    # noninverting stages per branch, pump peak 5 V, multiplier scale 10 V.
    h = 2*pi/steps
    v = np.zeros((3, 4))
    signal = np.zeros(3, complex)

    def rhs(t, y):
        source = np.array([np.cos(t+phi), y[0, -1], y[0, -1]])
        mixed = .5*source*np.cos(2*t+pumps)
        return 2*np.column_stack((mixed, y[:, :-1]))-y

    for n in range(14*steps):
        t = n*h
        if n >= 13*steps:
            signal += 2*np.exp(-1j*t)*v[:, -1]/steps
        a = rhs(t, v)
        b = rhs(t+h/2, v+h*a/2)
        c = rhs(t+h/2, v+h*b/2)
        d = rhs(t+h, v+h*c)
        v += h*(a+2*b+2*c+d)/6
    return signal


if __name__ == "__main__":
    phi = .4
    pumps = np.array([0., 0., pi/2])
    print("Ideal circuit, 1 V peak seed phase 0.4 rad, pumps 5 V peak phases 0,0,pi/2")
    predicted, ideal = phasors(phi, pumps)
    for name, value in zip(("parent", "left", "right"), predicted):
        print(f"{name} peak {abs(value):.7f} V phase {np.angle(value):.7f} rad")
    np.testing.assert_allclose(abs(predicted[1:]-ideal), .04, atol=1e-12)
    errors = []
    for steps in (32, 64, 128):
        simulated = circuit(phi, pumps, steps)
        errors.append(max(abs(simulated-predicted)))
        print(f"{steps} steps/period max complex error {errors[-1]:.4e} V")
    if errors[-1] > 1e-5 or min(np.array(errors[:-1])/errors[1:]) < 10:
        raise ArithmeticError("integration error")
