"""Analytic controls for the independent local MOTS search. No time evolution."""
import json
from math import pi, sqrt

import numpy as np

from mots import search


def schwarzschild(n, radius=.45, center=(.06, -.02, .03), stretch=(1, 1, 1)):
    """Pull back ingoing Kerr–Schild data by X_i = stretch_i (x_i − center_i)."""
    m = 2*n
    coords = (np.arange(m)+.5-m/2)/n
    xyz = [s*(v-d) for s, v, d in zip(stretch, np.ix_(coords, coords, coords), center)]
    r = np.sqrt(sum(v*v for v in xyz))
    k = [1]+[s*v/r for s, v in zip(stretch, xyz)]
    u = np.zeros((20, m, m, m))
    for i, (a,b) in enumerate(zip(*np.triu_indices(4))):
        u[i] = radius/r*k[a]*k[b]
    u[[4,7,9]] += (np.square(stretch)-1)[:,None,None,None]
    return u


def check():
    n = 24
    m = 2*n
    u = np.zeros((20, m, m, m))
    flat = search(u, 1/n)
    assert flat["status"] == "unresolved" and not flat["converged"]
    assert not search(u, 1/n, seed=1.1)["converged"]
    u[0,0,0,0] = np.nan
    assert search(u, 1/n)["status"] == "unresolved"
    u[0,0,0,0] = 0
    # A manufactured extrinsic curvature K_ij = delta_ij/R exercises dt(g_ij).
    radius = .45
    u[[14,17,19]] = -2/radius
    manufactured = search(u, 1/n, seed=.38)
    assert manufactured["status"] == "candidate"
    # Translation is a zero mode here. Compare the invariant area.
    assert abs(manufactured["area"]-4*pi*radius**2) < 1e-8
    assert abs(manufactured["in_min"]+4/radius) < 1e-7

    # The time-symmetric throat has *both* expansions zero, hence lacks
    # the required negative ingoing sign with margin.
    u.fill(0.)
    x = (np.arange(m)+.5-m/2)/n
    r = np.sqrt(sum(v*v for v in np.ix_(x, x, x)))
    u[[4,7,9]] = (1+radius/r)**4-1
    throat = search(u, 1/n, seed=.5)
    assert throat["converged"] and throat["status"] == "unresolved"
    assert not throat["inner_trapped"]
    assert abs(throat["r_min"]-radius) < .001 and throat["out_max"] < .01
    print("Flat, manufactured K and time-symmetric throat controls passed.")

    errors = []
    for n in (16,24,32):
        u = schwarzschild(n, radius)
        result = search(u, 1/n)
        print("Kerr-Schild", n, json.dumps(result, allow_nan=False))
        assert result["converged"] and result["ingoing_negative"]
        assert result["inner_trapped"] and result["outer_positive"]
        assert result["inner_out_max"] < 0 and result["inner_in_max"] < 0
        assert result["outer_out_min"] > 0
        if n >= 24:
            assert result["status"] == "candidate"
        assert abs(result["r_min"]-(radius-.07)) < .001
        assert abs(result["r_max"]-(radius+.07)) < .001
        expected = -2*sqrt(2)/radius
        assert max(abs(result[key]-expected) for key in ("in_min", "in_max")) < .02
        errors.append((result["out_max"], abs(result["area"]-4*pi*radius**2)))
    assert np.all(np.diff(errors, axis=0) < 0)
    assert errors[-1][0] < .001 and errors[-1][1] < .0001
    strict = search(u, 1/n, seed=.5, tolerance=1e-8)
    assert strict["converged"] and strict["status"] == "unresolved"
    print("Kerr-Schild horizon position, area and validation residual checks passed.")

    stretch = (1.12, .93, 1.03)
    u = schwarzschild(24, radius, (0, 0, 0), stretch)
    low = search(u, 1/24, degree=6)
    high = search(u, 1/24, degree=8)
    assert high["status"] == "candidate" and high["inner_trapped"] and high["outer_positive"]
    assert high["out_max"] < low["out_max"]/2
    assert abs(high["r_min"]-radius/max(stretch)) < .001
    assert abs(high["r_max"]-radius/min(stretch)) < .001
    assert abs(high["area"]-4*pi*radius**2) < .001
    print("Ellipsoidal Kerr-Schild control, degrees 6 and 8:", low["out_max"], high["out_max"])


if __name__ == "__main__":
    check()
