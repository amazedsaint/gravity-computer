"""Unit-frequency cubic vacuum routing. No signal regeneration is assumed."""
from math import pi
import numpy as np

from .radiation import basis
from .energy import energy_unit

# S,H,D,R are positive-frequency carriers. The signed input is S,H,-D.
PORTS = np.array([[5, 3, 4, 0], [5, -3, 0, 4], [5, 3, 0, 4], [5, -3, 4, 0]])/5
SEEDS = np.array([[0, 0, 1], [0, 1, 0], [0, 1, 0], [0, 0, 1]])
VERTEX = complex(-31679/30600, 644/255)


def rotation(side):
    """Map the D screen to the R screen with a signed quarter turn."""
    if side not in (-1, 1):
        raise ValueError("choose a receiver sign")
    def triad(i):
        n, e = PORTS[i, 1:], SEEDS[i]
        return np.column_stack((e, np.cross(n, e), n))
    u = np.eye(4)
    u[1:, 1:] = triad(3) @ np.array([[0, -side, 0], [side, 0, 0], [0, 0, 1]]) @ triad(2).T
    return u


def carriers(side):
    """Conjugated source triple followed by two rotated local pumps."""
    s, h, d, _ = PORTS
    return np.vstack((-s, -h, d, PORTS[:2] @ rotation(side).T))


def circular(row, seed):
    """Positive helicity with unit Euclidean plus/cross coefficient norm."""
    p, x = basis(row, seed)
    return (p+1j*x)/np.sqrt(2)


def screens(rows, side):
    u = rotation(side)
    waves = []
    for j, k in enumerate(rows):
        seed = SEEDS[j] if j < 3 else u[1:, 1:] @ SEEDS[j-3]
        h = circular(k, seed)
        waves.append(h.conj() if k[0] < 0 else h)
    return np.array(waves)


def geometry(side):
    """Return the scaled total and internal shell constraints and offset rows."""
    rows = carriers(side)
    rows = np.vstack([rows, -rows.sum(0)])
    d = np.hstack([np.vstack((k[1:]/k[0], np.eye(3))) for k in rows])
    p = d.copy()
    p[:, 9:] = 0
    n = PORTS[3, 1:]
    normal = p[0]-n @ p[1:]
    e = SEEDS[3]
    w = np.vstack([e, np.cross(n, e)]) @ p[1:]
    return np.vstack([d, normal]), w


def limit(side, delay=10., offset=10.):
    """Weighted receiver pairing divided by width^4 in the limiting Gaussian
    model, time delay/width² and transverse displacement side*offset/width.
    """
    if not (np.isfinite(delay) and delay > 0 and np.isfinite(offset)):
        raise ValueError("use positive diffraction delay and finite offset")
    q, w = geometry(side)
    tangent = np.linalg.svd(q)[2][5:].T
    cov = (w @ tangent) @ (w @ tangent).T
    eig, axes = np.linalg.eigh(cov)
    z = 1+1j*delay*eig
    shift = axes[0]*offset*side
    phase = np.prod(np.exp(-.5*eig*shift**2/z)/np.sqrt(z))
    norm = pi**2*pi**(-4.5)*(2*pi)**6.5/np.sqrt(np.linalg.det(q @ q.T))
    return -4*abs(VERTEX)**2*norm*phase


def link_gain(radius, pump_joules, hz=900.):
    """Upper bound for smaller free-link cubic amplitude gain. Combined
    energy of four fresh pumps, each radius r. Link radius at most 3r.
    """
    if not (0 < radius <= .001 and np.isfinite(pump_joules) and pump_joules >= 0):
        raise ValueError("outside certified radius or invalid budget")
    return 110*radius**2*(pump_joules/energy_unit(hz))/4
