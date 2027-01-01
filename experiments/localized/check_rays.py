"""Analytic checks for null geodesics, independent of vacuum evolution."""
import json
from math import cosh, sinh, tanh
import numpy as np

from rays import _advance, _caps, track


def check():
    n = 16
    grid = np.zeros((10, 28, 28, 28))
    h = 1/n
    times = np.arange(5)/16
    flat = track([grid]*5, h, times)
    json.dumps(flat, allow_nan=False)
    assert flat['max_null_error'] < 1.e-14
    for side in ('left', 'right'):
        row = flat[side]
        assert row['completed'] == row['hits'] == 17 and row['exited'] == 0
        assert abs(row['first_hit'] - .125) < 1.e-13
        assert abs(row['min_radius'] - .25) < 1.e-13

    # ds² = -dt² + (dx + b dt)² + dy² + dz². Axial speeds are ±1 - b.
    grid[0] = .25**2
    grid[1] = .25
    shifted = track([grid]*5, h, times)
    for side, speed in (('left', .75), ('right', 1.25)):
        assert abs(shifted[side]['first_hit'] - .125/speed) < 1.e-13
        assert abs(shifted[side]['min_radius'] - (.5-.25*speed)) < 1.e-13

    # The right rays leave the crop, while none on the left reach the sphere.
    grid[0], grid[1] = .9**2, .9
    drift = track([grid]*13, h, np.arange(13)/16)
    assert drift['right']['exited'] > 0
    assert drift['left']['first_hit'] is None and drift['left']['hits'] == 0
    json.dumps(drift, allow_nan=False)
    grid.fill(0)
    grid[4] = -2.
    try:
        track([grid]*5, h, times)
    except ArithmeticError:
        pass
    else:
        raise AssertionError('accepted a nonspacelike slice')

    # ds² = -dt² + (1+t) dx·dx. Axial distance is 2(sqrt(1+t)-1).
    grid.fill(0)
    grid[[4, 7, 9]] = 1.
    changing = track([grid*t for t in times], h, times)
    for side in ('left', 'right'):
        # Chord interpolation of the event is less accurate than the endpoints.
        assert abs(changing[side]['first_hit'] - ((1+.125/2)**2-1)) < 2.e-5
        assert abs(changing[side]['min_radius'] - (2.5-np.sqrt(5))) < 1.e-10

    # Rindler chart, lapse 1 + k*y. This exercises transverse bending by
    # spatial metric gradients, which all the homogeneous examples omit.
    k, t = .75, .25
    grid.fill(0)
    y = (np.arange(28)-13.5)*h
    grid[0] = 1-(1+k*y[None, :, None])**2
    ray = _caps()[:1]
    for j in range(n):
        ray, valid, error = _advance(grid, grid, h, ray, j, n, t/n)
        assert valid.all() and error < 1.e-13
    exact = [-.5+tanh(k*t)/k, (1/cosh(k*t)-1)/k, 0., 1., -sinh(k*t), 0.]
    diff = np.max(abs(ray[0]-exact))
    assert diff < 1.e-9
    print(f"Flat, shifted, domain and time-dependent checks passed. Rindler error {diff:.3g}.")


if __name__ == '__main__':
    check()
