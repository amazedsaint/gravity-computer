"""Test absolute phase, a shared frame, and independent harmonic rotations.

The normalized coordinates are (arg X, arg Y, arg R, half arg B2, half arg B3)
measured relative to a clean word. See docs/PhaseControl.md for the proof.
"""
from cmath import exp
from fractions import Fraction
from itertools import product
from math import asin, asinh, cosh, pi, sin, sinh, sqrt, tanh
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.parametric import THREE, Stage, switch

# Compute the parameters independently using tau = asinh(lambda).
TAU = brentq(lambda u: 1-sinh(u)**2-2*u*tanh(u), 0, 1, xtol=1e-15)
A = sqrt(2)/3
PUMPS = (0., A*sinh(TAU), 4/3)
LENGTHS = (sqrt(3)*asinh(1/sqrt(2)), 2*TAU/(A*cosh(TAU)), asinh(sqrt(8))/sqrt(2))
G2 = (1-PUMPS[2]*LENGTHS[2])/9
G3 = 1-G2
SLOPES = np.array([0., 0., 0., G2, G3])
WORDS = tuple(product((1., -1.), repeat=2))
# The SDK returns two children, two unused fundamental modes, three residual
# harmonics and three tap modes (empty in this design).
WEIGHTS = np.array([1, 1, 1, 1, 2, 2, 2, 1, 1, 1])


def answer(x, y):
    return 1. if x == y == -1 else -1.


def sdk(x, y, angles):
    px, py, pr, d2, d3 = angles
    recipe = tuple(Stage(st.pump*exp(2j*d), st.length)
                   for st, d in zip(THREE, (0., d2, d3), strict=True))
    out = switch(x*exp(1j*px), y*exp(1j*py), exp(1j*pr),
                 stages=recipe, steps=512)
    return np.asarray(out.fields)


def integrate(f, t, initial):
    sol = solve_ivp(f, (0., t), initial, method="DOP853", rtol=5e-14, atol=1e-15)
    assert sol.success
    return sol.y[:, -1]


def independent(x, y, angles):
    """Integrate real and imaginary parts of both fields, independently of the SDK."""
    def flow(_, state):
        a, z, p, q = state
        return a*p+z*q, a*q-z*p, z*z-a*a, -2*a*z

    px, py, pr, d2, d3 = angles
    X, Y, R = x*exp(1j*px), y*exp(1j*py), exp(1j*pr)
    s = -(X+Y+R)/sqrt(3)
    unused = [(X-Y)/sqrt(2), (X+Y-2*R)/sqrt(6)]
    residuals = []
    for pump, t, d in zip(PUMPS, LENGTHS, (0., d2, d3), strict=True):
        b = pump*exp(2j*d)
        power = abs(s)**2+abs(b)**2
        a, z, p, q = integrate(flow, t, [s.real, s.imag, b.real, b.imag])
        s, b = complex(a, z), complex(p, q)
        assert abs(abs(s)**2+abs(b)**2-power) < 1e-11
        residuals.append(b)
    return np.array([s/sqrt(2)]*2 + unused + residuals + [0.]*3)


def tangent(x, y):
    """Track imaginary variations about the real orbit in five independent directions."""
    def rate(_, state):
        s, b = state[:2]
        ds, db = state[2:7], state[7:]
        return np.r_[s*b, -s*s, s*db-b*ds, -2*s*ds]

    s = -(x+y+1)/sqrt(3)
    ds = -np.array([x, y, 1., 0., 0.])/sqrt(3)
    for i, (b, t) in enumerate(zip(PUMPS, LENGTHS, strict=True), start=1):
        db = np.zeros(5)
        if i > 1:
            db[i+1] = 2*b
        state = integrate(rate, t, np.r_[s, b, ds, db])
        s, ds = state[0], state[2:7]
        if i == 2:
            assert max(abs(ds/s-[0., 0., 0., 1., 0.])) < 1e-11
    assert abs(s/sqrt(2)-answer(x, y)) < 1e-11
    return ds/s


def derivatives():
    variation, finite = [], []
    h = .001
    for x, y in WORDS:
        variation.append(max(abs(tangent(x, y)-SLOPES)))
        for direction, slope in zip(np.eye(5), SLOPES, strict=True):
            def sample(m):
                return sdk(x, y, m*h*direction)[:2] / answer(x, y)
            # Differentiate the normalized complex field. This also checks the
            # first-order real error without a branch cut in the phase angle.
            derivative = (sample(-2)-8*sample(-1)+8*sample(1)-sample(2))/(12*h)
            finite.append(max(abs(derivative-1j*slope)))
    print("Phase slopes for X Y R delta2 delta3", *(f"{v:.12f}" for v in SLOPES))
    print("Maximum tangent and SDK derivative discrepancies", max(variation), max(finite))
    assert G2 < 0 < 1 < G3
    assert max(variation) < 1e-11 and max(finite) < 1e-8


def controls():
    delta = .08
    probes = {
        "data": (1, 1, 0, 0, 0),
        "all fundamental fields": (1, 1, 1, 0, 0),
        "second pump": (0, 0, 0, 1, 0),
        "third pump": (0, 0, 0, 0, 1),
        "both pumps": (0, 0, 0, 1, 1),
        "opposed pump offsets": (0, 0, 0, -1, 1),
        "all fields": (1, 1, 1, 1, 1),
    }
    discrepancies = []
    print("Rotations at", delta, "radian. Worst child complex error against a fixed target")
    for label, mask in probes.items():
        errors = []
        angles = delta*np.array(mask)
        for x, y in WORDS:
            observed = sdk(x, y, angles)
            discrepancies.append(max(abs(observed-independent(x, y, angles))))
            errors.append(max(abs(observed[:2]-answer(x, y))))
        print(label, f"{max(errors):.10f}")
        if label == "data":
            assert max(errors) < .02
        if label == "third pump":
            assert min(errors) > .064
        if label == "all fields":
            assert max(abs(err-2*sin(delta/2)) for err in errors) < 1e-9
    # Also rotate an already misaligned input and both harmonic supplies.
    # Check every fundamental and harmonic output in its correct phase frame.
    covariant, fixed, tracked = [], [], []
    for x, y in WORDS:
        for bias in (np.zeros(5), np.array([-.13, .17, .11, -.14, .21])):
            baseline = sdk(x, y, bias)
            for d in (-pi/2, -.08, .015, .08, .7, pi):
                measured = sdk(x, y, bias+d)
                discrepancies.append(max(abs(measured-independent(x, y, bias+d))))
                covariant.append(max(abs(measured-baseline*np.exp(1j*d*WEIGHTS))))
                if not bias.any():
                    for field in measured[:2]:
                        fixed.append(abs(abs(field-answer(x, y))-2*abs(sin(d/2))))
                        tracked.append(abs(exp(-1j*d)*field-answer(x, y)))
    assert max(covariant) < 1e-11 and max(discrepancies+fixed+tracked) < 1e-9
    print(len(discrepancies), "full output comparisons, max SDK vs independent error",
          max(discrepancies))
    print(len(covariant), "full rotation checks, max discrepancy", max(covariant))
    print("Max chord discrepancy and shared-frame error", max(fixed), max(tracked))
    print("Common rotation at the .064 tolerance in radians", 2*asin(.064/2))


def frame_budget():
    # Assume only the proved three-stage error rectangle relative to the
    # rotating frame. These rational witnesses concern the fixed target.
    safe, fail = map(Fraction, (".0575", ".0672"))
    rx, iy, tolerance = map(Fraction, (".019", ".003", ".064"))
    assert (rx+safe**2/2)**2+(iy+safe)**2 < tolerance**2
    assert fail-fail**3/6-iy > tolerance
    assert 1-rx > tolerance
    print("Three-stage box at fixed target. Guaranteed pass through .0575 radian,",
          "guaranteed failure from .0672 to pi.")


def shared_fork():
    d = .08
    turn = np.full(5, d)
    unit = exp(1j*d)
    fixed, tracked = [], []
    for x, y, z, w in product((1., -1.), repeat=4):
        parent = sdk(x, y, turn)
        target = answer(x, y)
        for field, operand in zip(parent[:2], (z, w), strict=True):
            # Parent is already in the common frame. Rotate the fresh
            # operand, reference and harmonic supplies exactly once.
            child = sdk(field, operand, np.array([0., d, d, d, d]))
            required = answer(target, operand)
            for v in child[:2]:
                fixed.append(abs(v-required))
                tracked.append(abs(v-unit*required))
    assert len(fixed) == 64 and min(fixed) > .064 and max(tracked) < 1e-9
    print("16 shared-frame forks at .08. Minimum fixed error and maximum tracked error",
          min(fixed), max(tracked))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python with assertions enabled.")
    derivatives()
    controls()
    frame_budget()
    shared_fork()
