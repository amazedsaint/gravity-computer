"""Signed finite-packet geometry and vacuum mixed symbols.

The seven-label kernel is formal perturbation theory, not a spacetime solver.
See docs/FinitePackets.md for support, retarded prescription and normalization.
"""
from itertools import product
from math import sqrt

import numpy as np

ETA = np.diag([-1., 1., 1., 1.])
PARENT = np.array([[1., 1., 0., 0.], [1., -1., 0., 0.],
                   [-2/3, 0., 1/sqrt(3), 1/3], [-2/3, 0., -1/sqrt(3), 1/3]])
K = np.array([2/3, 0., 0., 2/3])


def frame(side, tilt=1.):
    """Proper Lorentz map on covectors, fixing the link after rotation."""
    if side not in (-1, 1) or not np.isfinite(tilt):
        raise ValueError("side must be -1 or +1 and tilt finite")
    a, b = 1/sqrt(2), sqrt(3)/2
    rx = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, -.5, b], [0, 0, -b, -.5]])
    rz = np.array([[1, 0, 0, 0], [0, a, -side*a, 0],
                   [0, side*a, a, 0], [0, 0, 0, 1]])
    c, d = -side*tilt/8, tilt/4
    h = (c*c+d*d)/2
    null = np.array([[1+h, c, d, -h], [c, 1, 0, -c],
                     [d, 0, 1, -d], [h, c, d, 1-h]])
    return null @ rz @ rx


def carriers(side, tilt=1.):
    """Conjugated parent and the three signed fresh child inputs."""
    return np.vstack((-PARENT, PARENT[[0, 1, 3]] @ frame(side, tilt).T))


def square(k):
    return np.sum(k[..., 1:]**2, axis=-1)-k[..., 0]**2


def gap(side, tilt=1.):
    """Smallest absolute squared norm away from the intended parent pole."""
    masks = np.array(list(product((0, 1), repeat=7)))
    sizes = masks.sum(axis=1)
    keep = (sizes > 1) & (sizes < 7) & ~np.all(masks == [1, 1, 1, 1, 0, 0, 0], axis=1)
    return float(min(abs(square(masks[keep] @ carriers(side, tilt)))))


def screen(k, seed):
    """Inertial TT screen, projected seed and oriented perpendicular."""
    n = k[1:]/k[0]
    e = seed - np.dot(seed, n)*n
    if np.linalg.norm(e) < 1e-10:
        raise ValueError("degenerate screen")
    e = e/np.linalg.norm(e)
    return np.r_[0., e], np.r_[0., np.cross(n, e)]


def basis(k, seed):
    e, f = screen(k, seed)
    return np.array([np.outer(e, e)-np.outer(f, f), np.outer(e, f)+np.outer(f, e)])


def probes(k, side):
    """Spatial TT representatives in the relevant parent or child frame."""
    m = frame(side)
    back = ETA @ m.T @ ETA
    result = []
    for j, row in enumerate(k):
        u = row if j < 4 else back @ row
        high = j in (0, 1, 4, 5)
        tensor = basis(u, [0., 1., 0.] if high else [1., 0., 0.])[int(not high)]
        result.append(tensor if j < 4 else m @ tensor @ m.T)
    return np.array(result)


def readout(tensor, k, side):
    """Project a lab covariant tensor onto the child's plus and cross axes."""
    m = frame(side)
    back = ETA @ m.T @ ETA
    return np.einsum('aij,ij->a', basis(back @ k, [1., 0., 0.]), back @ tensor @ back.T)/2


def residual(legs, waves, *, parent_inverse=None, parent_mask=15):
    """Mixed harmonic Einstein residual with each leg used once.

    If supplied, parent_inverse replaces 1/k² for parent_mask. Its affine
    coefficient selects precisely those trees containing the parent. No
    constraint identity is assumed for the artificial off-pole evaluation.
    """
    n = len(legs)
    if n not in (3, 4, 5, 7) or np.shape(legs) != (n, 4) or np.shape(waves) != (n, 4, 4):
        raise ValueError("expected three, four, five or seven covectors and metric tensors")
    count = 1 << n
    if parent_inverse is not None and not (
            0 < parent_mask < count-1 and parent_mask.bit_count() > 1):
        raise ValueError("the replaced propagator must be a proper internal mask")
    inv = np.zeros((count, 4, 4), dtype=np.result_type(np.asarray(waves), float))
    inv[0] = ETA
    field = np.zeros_like(inv)
    field[1 << np.arange(n)] = waves
    lower = np.zeros((count, 4, 4, 4), dtype=inv.dtype)
    gamma = np.zeros_like(lower)
    for s in range(1, count):
        bits = [i for i in range(n) if s & (1 << i)]
        k = np.sum(legs[bits], axis=0)
        if len(bits) > 1:
            parts = np.array([a for a in range(1, s) if (a & s) == a])
            other = parts ^ s
            # Connection and contracted gauge at this mask with h_s zero.
            up = np.einsum('arl,alij->rij', inv[other], lower[parts])
            gauge = np.einsum('aij,arij->r', inv[other], lower[parts])
            ric = np.outer(np.einsum('rir->i', up), k)-np.einsum('r,rij->ij', k, up)
            ric += np.einsum('arjl,alir->ij', gamma[parts], gamma[other])
            ric -= np.einsum('arrl,alij->ij', gamma[parts], gamma[other])
            e = -2*ric-np.outer(k, gauge)-np.outer(gauge, k)
            if s == count-1:
                return e
            if s == parent_mask and parent_inverse is not None:
                field[s] = parent_inverse*e
            else:
                q = square(k)
                if abs(q) < 1e-13:
                    raise ValueError("unresolved internal resonance")
                field[s] = e/q
        else:
            parts = np.empty(0, dtype=int)
        v = np.einsum('i,jk->ijk', k, field[s])
        lower[s] = (v.transpose(1, 0, 2)+v.transpose(1, 2, 0)-v)/2
        all_parts = np.append(parts, s)
        gamma[s] = np.einsum('arl,alij->rij', inv[s ^ all_parts], lower[all_parts])
        inv[s] = -np.einsum('aik,akj->ij', inv[s ^ all_parts], field[all_parts]) @ ETA
