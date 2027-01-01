"""DC and switched response of a proposed electronic analog. No bench data."""
from itertools import product
from math import sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gravity_computer.pumped import rotate

P = 4.0                     # volts
R, CAP = 10000., 10e-9      # ohms, farads
TAU = R * CAP
GAIN, DRIVE = 2.5, 1.25
WORDS = list(product((1, -1), repeat=4))


def multiplier(dx, dy, z):
    return dx * dy / 10. + z


def circuit(q, data):
    """Return derivatives per RC time from pin voltages and largest pin difference.

    q[word transition, gate, channel] holds the buffered RC outputs C and S.
    Each child's X input is physically tied to the parent's S output.
    """
    x, y, u, v = data.T
    c, s = q.transpose(2, 0, 1)
    dx = P - np.column_stack((x, s[:, 0], s[:, 0]))
    dy = P - np.column_stack((y, u, v))
    f_volts = DRIVE * multiplier(dx, dy, -3.2)
    wc = multiplier(f_volts, -s, 1.6)
    ws = multiplier(f_volts, c + P, 0.)
    peak = max(np.max(np.abs(d)) for d in (dx, dy, f_volts, s, c + P))
    return GAIN * np.stack((wc, ws), axis=-1) - q, peak


def reference(word):
    x, y, u, v = word
    left, right, pump = rotate(x, y, 1)
    a, _, pa = rotate(left, u, 1)
    b, _, pb = rotate(right, v, 1)
    return P * np.array([(pump.rest, left), (pa.rest, a), (pb.rest, b)], float)


def switches(n):
    pairs = list(product(WORDS, repeat=2))
    state = np.stack([reference(old) for old, new in pairs])
    target = np.stack([reference(new) for old, new in pairs])
    drive = P * np.array([new for old, new in pairs])
    assert abs(circuit(target, drive)[0]).max() < 1e-12
    h = 1. / n
    peak = 0.
    errors = []
    for step in range(1, 16*n+1):
        a, m = circuit(state, drive)
        b, _ = circuit(state + h*a/2, drive)
        c, _ = circuit(state + h*b/2, drive)
        d, _ = circuit(state + h*c, drive)
        state += h * (a + 2*b + 2*c + d) / 6
        peak = max(m, peak)
        if step in (n, 4*n, 8*n, 16*n):
            errors.append(np.abs(state - target).max())
    return np.array(errors), peak


def static_limit(error, delta):
    """Worst absolute signal error in units of P under bounded pin errors."""
    beta = 2*error + error**2/2 + DRIVE*delta/P
    assert beta < 1
    denom = 1 + (1-beta)**2
    return beta**2/denom + sqrt(2/denom)*GAIN*delta/P


def main():
    print("Electronic analog, model only. RC = %.1f us" % (TAU*1e6))
    print("F, C, S in volts from DC nodal equations")
    for f in (-1.5, -1.1, -1., -.9, 0., .9, 1., 1.1, 1.5):
        c, s = np.linalg.solve([[1., f], [-f, 1.]], [P, P*f])
        # For y=-1 and g=1 the SDK computes the control f=-x.
        left, right, history = rotate(-f, -1., 1.)
        assert abs(c-P*history.rest) < 1e-12 and abs(s-P*left) < 1e-12
        assert left == right
        print("%+.3f %+.6f %+.6f" % (P*f, c, s))
    print("All 256 transitions, three gates, errors in V across all C and S")
    print("steps/RC  t/RC=1      4           8           16        sampled peak |differential input| V")
    for n in (8, 16, 32):
        errors, peak = switches(n)
        print("%8d" % n, *("%.5e" % e for e in errors), "%.6f" % peak)
        assert errors[-1] < 1e-4 and peak < 10
        if n > 8:
            assert max(abs(errors - previous)) < 2e-5
        previous = errors
    for delta in (.05, .20):
        limit = static_limit(.1, delta)
        print("pin error %.3f V, input radius 0.1, output bound %.6f" % (delta, limit))
    assert static_limit(.1, .05) < .1
    # Counterexample using two equal biases inside a loose full-scale envelope.
    s = GAIN * .20 + P
    c = P - s + GAIN*.20
    assert s == (c + P) + GAIN*.20
    print("f=1 and +0.2 V at both W_C and W_S yields %.6f V" % s)


if __name__ == "__main__":
    main()
