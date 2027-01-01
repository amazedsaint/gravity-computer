"""Replay the strength grids on a CPU and check the archived GPU summaries.

The single-pulse integrations use the SDK's RK4. Flight composition and the
five-harmonic tidal signal follow separate formulas from the CUDA sweep.
"""
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from gravity_computer.transport import CONTROLS, propagate


def matrix(a, b, steps):
    t = propagate(a, b, steps)
    return np.array([[t.A, t.B], [t.C, t.D]]).transpose(2, 0, 1)


def tidal(phi):
    """Negative second derivative of exp(i phi) cos^4(phi/32) on its support."""
    result = np.zeros_like(phi, dtype=np.complex128)
    active = np.abs(phi) < 16*np.pi
    p = phi[active]
    z = np.exp(1j*p/16)
    w = z.conj()
    # Multiply the five binomial weights by (1+j/16)^2, j = -2,...,2.
    coeff = 196*w*w + 900*w + 1536 + 1156*z + 324*z*z
    result[active] = np.exp(1j*p)*coeff/4096
    return result


def grid(branch, ppm, side, steps):
    a, b = CONTROLS[branch]
    factors = 1 + np.linspace(-ppm, ppm, side)*1e-6
    reference = matrix(a, b, 1024)
    planned = reference[:, 0, 1]/reference[:, 0, 0]

    # Each isolated pulse is integrated across the full flight. Undo one
    # free flight in the middle, leaving precisely the intended separation.
    first = np.stack([matrix(x, 0, steps) for x in a*factors])
    second = np.stack([matrix(0, x, steps) for x in b*factors])
    back = np.array([[1., -2.25], [0., 1.]])
    transfer = (second @ back)[None, ...] @ first[:, None, ...]

    clock = np.linspace(-1/64, 1/64, 2*steps+1)
    du = clock/np.sqrt(2)
    omega = 2048*np.pi
    worst = np.zeros((side, side))
    for axis, (nu, ell, p2) in enumerate([(1, 1, 1), (.625, .25, 10)]):
        target = (8/5)**.25 * tidal(omega*nu*clock)
        # Limit peak memory. Evaluate B(u)/A(u) directly at every sample.
        for start in range(0, side, 6):
            rows = slice(start, start+6)
            block = transfer[rows]
            A = block[:, :, :, 0, 0, None] + du*block[:, :, :, 1, 0, None]
            B = block[:, :, axis, 0, 1, None] + du*block[:, :, axis, 1, 1, None]
            delay = B/A[:, :, axis] - planned[axis]
            phi = omega*ell/np.sqrt(2) * (du + p2/2*delay)
            trace = tidal(phi)/np.sqrt(A[:, :, 0]*A[:, :, 1])
            error = np.linalg.norm(trace-target, axis=-1)/np.linalg.norm(target)
            worst[rows] = np.maximum(worst[rows], error)
    if not np.all(np.isfinite(worst)):
        raise ArithmeticError("Nonfinite clock errors")
    return worst


def check(records):
    total = 0
    print("branch ppm side passed square_ppm max_error")
    for branch in (0, 1):
        for ppm in (1, 10):
            for side, steps in ((129, 128), (257, 256)):
                count, radius, maximum = records.pop((branch, ppm, side, steps))
                error = grid(branch, ppm, side, steps)
                keep = error < .04
                mid = side//2
                extent = max(r for r in range(mid+1)
                             if keep[mid-r:mid+r+1, mid-r:mid+r+1].all())
                result = (keep.sum(), extent*ppm/mid, error.max())
                print(branch, ppm, side, "%d %.6f %.8f" % result, flush=True)
                if result[0] != count or result[1] != radius or abs(result[2]-maximum) > 1e-8:
                    raise ArithmeticError("CPU and archived GPU summaries disagree")
                total += side**2
                if side == 129:
                    coarse = keep
                else:
                    changes = np.count_nonzero(coarse != keep[::2, ::2])
                    print("changed decisions on shared points", changes)
                    if changes != int(branch == 1 and ppm == 10):
                        raise ArithmeticError("Unexpected refinement result")
    if records:
        raise ValueError("Unexpected grid records")
    print("Matched all eight grid summaries across", total, "evaluations.")


if __name__ == "__main__":
    rows = {}
    for line in (ROOT/"results/transport_gpu.txt").read_text().splitlines():
        if not line or not line[0].isdigit():
            continue
        i, ppm, side, steps, samples, passed, radius, maximum, _, _ = line.split()
        key = tuple(map(int, (i, ppm, side, steps)))
        count, size = map(int, passed.split("/"))
        if key in rows or size != int(side)**2 or int(samples) != 2*int(steps)+1:
            raise ValueError("Inconsistent GPU grid metadata")
        rows[key] = (count, float(radius), float(maximum))
    check(rows)
