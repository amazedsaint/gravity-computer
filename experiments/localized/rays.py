"""Future null normals of the inward-facing caps of the two launch supports.

A finite bundle in a sampled metric cannot establish the earliest causal arrival.
Positions, times and radii are coordinate quantities. See docs/Rays.md.
"""
import math
import numpy as np

from evolution import FOLD

RADIUS = .375
ETA = np.diag([-1., 1., 1., 1.])


def _caps():
    # The spatial covector normal to a unit sphere is its radial displacement.
    normals = []
    for sign in (1, -1):
        for r, count in ((0., 1), (.09375, 8), (.1875, 8)):
            for phi in (2*np.pi/count)*np.arange(count):
                normals.append((sign*math.sqrt(1-r*r), r*np.cos(phi), r*np.sin(phi)))
    p = np.asarray(normals)
    x = p.copy()
    x[:, 0] -= np.sign(p[:, 0])*1.5
    return np.column_stack((x, p))


def _weights(u):
    """Cubic Hermite interpolation with centered nodal slopes, in grid units."""
    u2 = u*u
    return (np.stack((-.5*u + u2 - .5*u2*u, 1 - 2.5*u2 + 1.5*u2*u,
                      .5*u + 2*u2 - 1.5*u2*u, -.5*u2 + .5*u2*u), axis=-1),
            np.stack((-.5 + 2*u - 1.5*u2, -5*u + 4.5*u2,
                      .5 + 4*u - 4.5*u2, -u + 1.5*u2), axis=-1))


def _sample(a, b, fraction, h, index):
    cell = np.floor(index).astype(int)
    i, j, k = cell.T[:, :, None] + np.arange(-1, 3)
    key = (slice(None), i[:, :, None, None], j[:, None, :, None], k[:, None, None, :])
    patch = (1-fraction)*a[key] + fraction*b[key]
    (x, y, z), (dx, dy, dz) = _weights((index-cell).T)
    def interp(u, v, w):
        return np.einsum('cnijk,ni,nj,nk->nc', patch, u, v, w)
    g = interp(x, y, z)[:, FOLD] + ETA
    dg = np.stack((interp(dx, y, z), interp(x, dy, z), interp(x, y, dz)), axis=1)/h
    return g, dg[:, :, FOLD]


def _flow(g, dg, p):
    # Use coordinate time and the future null root. No time derivative of g
    # enters the spatial covector equation, even for a time-dependent metric.
    spatial, shift = g[:, 1:, 1:], g[:, 0, 1:]
    if np.min(np.linalg.eigvalsh(spatial)) <= 0:
        raise ArithmeticError("nonspacelike slice on ray")
    raised = np.linalg.solve(spatial, np.stack((shift, p), axis=-1))
    beta, momentum = raised[:, :, 0], raised[:, :, 1]
    lapse2 = np.sum(shift*beta, axis=1) - g[:, 0, 0]
    energy2 = np.sum(momentum*p, axis=1)
    if np.any(lapse2 <= 0) or np.any(energy2 <= 0):
        raise ArithmeticError("invalid lapse or ray momentum")
    pt = np.sqrt(energy2/lapse2)
    velocity = momentum/pt[:, None] - beta
    tangent = np.column_stack((np.ones(len(p)), velocity))
    force = .5*pt[:, None]*np.einsum('ni,nj,nkij->nk', tangent, tangent, dg)
    terms = g*tangent[:, :, None]*tangent[:, None, :]
    error = np.max(abs(terms.sum((1, 2)))/abs(terms).sum((1, 2)))
    rate = np.column_stack((velocity, force))
    if not np.isfinite(rate).all() or not error <= 1e-10:
        raise ArithmeticError("invalid null tangent")
    return rate, float(error)


def _advance(a, b, h, state, step, steps, dt):
    active = np.ones(len(state), dtype=bool)
    worst = 0.
    def rhs(y, stage):
        nonlocal worst
        index = y[:, :3]/h + (a.shape[-1]-1)/2
        active[:] &= np.all((index >= 1) & (index < a.shape[-1]-2), axis=1)
        result = np.zeros_like(y)
        if active.any():
            g, dg = _sample(a, b, (step+stage)/steps, h, index[active])
            result[active], err = _flow(g, dg, y[active, 3:])
            if dt*np.max(abs(result[:, :3])) > .5*h:
                raise ArithmeticError("ray step exceeds half a cell")
            worst = max(worst, err)
        return result
    k1 = rhs(state, 0.)
    k2 = rhs(state + .5*dt*k1, .5)
    k3 = rhs(state + .5*dt*k2, .5)
    k4 = rhs(state + dt*k3, 1.)
    y = state + (dt/6)*(k1 + 2*(k2+k3) + k4)
    index = y[:, :3]/h + (a.shape[-1]-1)/2
    active &= np.all((index >= 1) & (index < a.shape[-1]-2), axis=1)
    return y, active, worst


def _distances(x, y):
    # First crossing and closest radius on each accepted numerical chord.
    d = y-x
    square = np.sum(d*d, axis=1)
    scale = np.where(square > 0, square, 1.)
    foot = -np.sum(x*d, axis=1)/scale
    radius = np.linalg.norm(x + d*np.clip(foot, 0., 1.)[:, None], axis=1)
    gap = RADIUS**2 - np.sum((x + d*foot[:, None])**2, axis=1)
    entry = foot - np.sqrt(np.maximum(0., gap)/scale)
    return radius, np.where(radius <= RADIUS, np.clip(entry, 0., 1.), np.inf)


def track(states, h, times):
    """Track two bundles using only supplied perturbation snapshots and return JSON data."""
    times = np.asarray(times, dtype=float)
    if (not math.isfinite(h) or h <= 0 or times.ndim != 1 or len(times) < 2
            or len(times) != len(states) or times[0] != 0 or not np.isfinite(times).all()
            or np.any(np.diff(times) <= 0)):
        raise ValueError("need positive spacing and increasing snapshot times from zero")
    m = states[0].shape[-1]
    if any(a.shape != (10, m, m, m) or not np.isfinite(a).all() for a in states):
        raise ValueError("expected finite (10,m,m,m) perturbation snapshots")
    state = _caps()
    if h*(m-3)/2 <= np.max(abs(state[:, :3])):
        raise ValueError("launch caps outside interpolation domain")
    size = len(state)//2
    best = np.linalg.norm(state[:, :3], axis=1)
    first = np.full(len(state), np.inf)
    live = np.arange(len(state))
    worst = 0.
    for slab, span in enumerate(np.diff(times)):
        steps = math.ceil(4*span/h)
        dt = span/steps
        for j in range(steps):
            if not len(live):
                break
            new, valid, error = _advance(states[slab], states[slab+1], h, state, j, steps, dt)
            worst = max(worst, error)
            live = live[valid]
            radius, fraction = _distances(state[valid, :3], new[valid, :3])
            best[live] = np.minimum(best[live], radius)
            first[live] = np.minimum(first[live], times[slab] + dt*(j+fraction))
            state = new[valid]

    def summary(start):
        group = slice(start, start+size)
        completed = int(np.sum((live >= start) & (live < start+size)))
        t = first[group].min()
        return dict(min_radius=float(best[group].min()),
                    first_hit=float(t) if np.isfinite(t) else None,
                    completed=completed, exited=size-completed,
                    hits=int(np.isfinite(first[group]).sum()))
    return dict(radius=RADIUS, rays_per_side=size, t_end=float(times[-1]),
                max_null_error=worst, left=summary(0), right=summary(size))
