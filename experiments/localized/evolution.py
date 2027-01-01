"""Short harmonic vacuum evolution. Readouts are fixed-coordinate interior tests."""
import argparse
import ctypes as ct
from itertools import product
import os
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, next_fast_len, rfftn

from constraints import newton, packets, self_weight, tt


PAIRS = np.triu_indices(4)
FOLD = np.zeros((4, 4), dtype=int)
FOLD[PAIRS] = FOLD[PAIRS[::-1]] = np.arange(10)
SIGNS = tuple(product((1, -1), repeat=2))
WALSH = np.array([(1, a, b, a*b) for a, b in SIGNS]).T / 4
WIDTHS = (1., .5)
PORTS = (-1.5, 1.5)
TAU = 2.25


def box(axes, center, radii):
    bounds = []
    for x, c, r in zip(axes, center, radii):
        j = np.flatnonzero(abs(x-c) < r)
        bounds.append(slice(j[0], j[-1]+1))
    return tuple(bounds)


def derivative(f, window, axis, h):
    def shift(j):
        p = list(window)
        a = p[axis]
        p[axis] = slice(a.start+j, a.stop+j)
        return f[tuple(p)]
    return (8*(shift(1)-shift(-1)) - (shift(2)-shift(-2))) / (12*h)


def potential(source, window, shape, h):
    # All signed source-to-target differences fit without periodic images.
    big = tuple(next_fast_len(n+m) for n, m in zip(shape, source.shape))
    xyz = np.ogrid[tuple(slice(n) for n in big)]
    d2 = sum(np.minimum(x, n-x)**2 for n, x in zip(big, xyz))
    d2[0, 0, 0] = 1
    green = 1 / np.sqrt(d2)
    del d2
    green[0, 0, 0] = self_weight()
    density = np.zeros(big)
    density[window] = source
    kernel = rfftn(green)
    del green
    kernel *= rfftn(density)
    del density
    target = tuple(slice(n) for n in shape)
    return irfftn(kernel, s=big, overwrite_x=True)[target] * (h*h/(32*np.pi))


def initial(axes, h, eps, tilt, generator=packets, report=None):
    shape = tuple(map(len, axes))
    w = box(axes, (0, 0, 0), (2.5, 1, 1))
    left, right = generator(*np.ix_(*(x[j] for x, j in zip(axes, w))), tilt=tilt)
    power = eps**2 * np.sum((left+right)**2, axis=(-1, -2))
    assert not np.any(left*right)
    # Compact source, common to all rows. Compute its exterior tail only once.
    green = newton(power.shape, h)
    psi = np.ones_like(power)
    for _ in range(32):
        source = power * psi**-7
        shift = green(source)
        if np.max(abs(psi-1-shift)) < 2.e-14:
            break
        psi = 1 + shift
    else:
        raise ArithmeticError("conformal solve did not converge")
    tail = potential(source, w, shape, h)
    mismatch = np.max(abs(tail[w]-shift))
    assert mismatch < 1.e-13
    mass = h**3 * source.sum()/(16*np.pi)
    # Fourth-order Hamiltonian residual on the source box, including its edges.
    lap = np.zeros_like(source)
    for i in range(3):
        def neighbor(j):
            v = list(w)
            v[i] = slice(w[i].start+j, w[i].stop+j)
            return tail[tuple(v)]
        lap += (16*(neighbor(-1)+neighbor(1))-neighbor(-2)-neighbor(2)-30*tail[w])/(12*h*h)
    defect = np.max(abs(8*lap+source))/np.max(source)
    if report is None:
        print(f"mass={mass:.10g} exterior_overlap_error={mismatch:.4g} "
              f"initial_relative_H={defect:.6g}", flush=True)
    else:
        report.update(mass=mass, initial_H=defect, overlap=mismatch)
    metric = tail * (4 + tail*(6 + tail*(4 + tail)))
    return metric, w, left, right


def load_row(u, metric, w, left, right, a, b, eps, h):
    u.fill(0)
    for k in (4, 7, 9):
        u[k] = metric
    core = tuple(slice(2, n-2) for n in metric.shape)
    for i in range(3):
        u[11+i][core] = -.5 * derivative(metric, core, i, h)/(1+metric[core])
    scale = -2*eps/np.sqrt(1+metric[w])
    for i, j in zip(*np.triu_indices(3)):
        u[10+FOLD[i+1, j+1]][w] = scale*(a*left[..., i, j]+b*right[..., i, j])


def read(u, axes, h, center, target, widths=WIDTHS, details=False, fields=False, radius=1.):
    w = box(axes, (0, center, 0), (radius,)*3)
    x, y, z = np.ix_(*(x[j] for x, j in zip(axes, w)))
    r = np.stack(np.broadcast_arrays(x, y-center, z), axis=-1)
    inside = np.sum(r*r, axis=-1) < radius**2
    r = r[inside]
    samples = u[(slice(None),)+w][:, inside].T
    g = samples[:, FOLD] + np.diag([-1., 1., 1., 1.])
    inv = np.linalg.inv(g)
    if not np.all(inv[:, 0, 0] < 0) or not np.all(np.linalg.eigvalsh(g[:, 1:, 1:]) > 0):
        raise ArithmeticError("invalid spacelike slice at receiver")
    d = np.empty((len(r), 4, 4, 4))
    d[:, 0] = samples[:, 10+FOLD]
    for i in range(3):
        d[:, i+1] = np.stack([derivative(f, w, i, h)[inside] for f in u[:10]], axis=1)[:, FOLD]
    # d[c,a,b] = partial_c g_ab. All indices on Gamma are lowered.
    gamma = (d.transpose(0, 2, 1, 3)+d.transpose(0, 2, 3, 1)-d)/2
    C = np.einsum('nbc,nabc->na', inv, gamma)
    alpha = 1/np.sqrt(-inv[:, 0, 0])
    K = -alpha[:, None, None]*np.einsum('na,naij->nij', inv[:, 0], gamma[:, :, 1:, 1:])
    c2 = np.sum(C*C)
    gauges = np.sqrt(c2/len(r)), np.sqrt(c2/np.sum(d*d))
    if fields:
        return K, r, gauges
    readings = []
    for width in widths:
        use = np.sum(r*r, axis=-1) < width**2
        D = tt(*(r[use]/width).T, (0, 0, 1))/width
        norm = np.sum(D*D)
        p = np.sum(D*K[use])/norm
        err = np.sqrt(np.sum((K[use]-target*D)**2)/norm)/abs(target)
        if details:
            rms = np.sqrt(np.sum(K[use]**2)/norm)
            readings.append((p, err, rms))
        else:
            readings.append((p, err))
    return readings, gauges


def linear(width, center, source, axis, nodes=24):
    """Independent first variation from the free-space radial cosine kernel."""
    t = TAU
    e = np.asarray(axis, dtype=float)/np.linalg.norm(axis)
    offset = np.array([-source, center, 0.])
    R = np.linalg.norm(offset)
    ez = np.array([0., 0., 1.])
    ex = offset/R
    ey = np.cross(ez, ex)
    x, w = np.polynomial.legendre.leggauss(nodes)
    phi = (2*np.pi/16)*np.arange(16)[None, None, :]
    # Split the polar integral at the compact support edges of the incoming shell.
    ends = np.unique(np.clip([0, R-(t-1), t+1-R, width], 0, width))
    integrals = np.zeros(2)
    for a, b in zip(ends, ends[1:]):
        rho = ((b-a)*x+b+a)[:, None, None]/2
        def bound(d):
            return np.clip((d*d-R*R-rho*rho)/(2*R*rho), -1, 1)
        for j, (lo, hi) in enumerate(((-1., 1.), (bound(t-1), bound(t+1)))):
            mu = ((hi-lo)*x[None, :, None]+hi+lo)/2
            y = rho[..., None]*(mu[..., None]*ex+np.sqrt(1-mu*mu)[..., None] *
                                (np.cos(phi)[..., None]*ey+np.sin(phi)[..., None]*ez))
            D = tt(*np.moveaxis(y/width, -1, 0), ez)/width
            test = D
            if j:
                v = y + offset
                s = np.sum(v*v, axis=-1)
                r = np.sqrt(s)
                u = r-t
                q = np.maximum(0, 1-u*u)
                # G(r) = u q^10 / (1440 r), valid here since t > 1.
                first = ((q**10-20*u*u*q**9)/1440-u*q**10/(1440*r))/r
                second = ((-60*u*q**9+360*u**3*q**8)/1440-2*first)/r
                third = ((-60*q**9+2160*u*u*q**8-5760*u**4*q**7)/1440-3*second)/r
                g2 = (second-first/r)/(4*s)
                g3 = (third-3*second/r+3*first/s)/(8*r**3)
                B = s[..., None]*e-(v@e)[..., None]*v
                d = (16*g2)[..., None]*e+(8*g3)[..., None]*B
                z = np.cross(e, v)[..., :, None]*d[..., None, :]
                test = z + z.swapaxes(-1, -2)
            weight = rho*rho*w[:, None, None]*w[None, :, None]*(b-a)*(hi-lo)/4
            integrals[j] += np.sum(weight*np.sum(D*test, axis=(-1, -2)))
    return integrals[1]/integrals[0]


def prolong(coarse, shape):
    """Cell-centred degree-five interpolation of a centred rectangular patch."""
    from scipy.sparse import csr_matrix
    a = coarse
    for axis, m in enumerate(shape, 1):
        c = coarse.shape[axis]
        x = (np.arange(m) + .5 - m/2)/2 + c/2 - .5
        col = np.floor(x).astype(int)[:, None] + np.arange(-2, 4)
        assert col.min() >= 0 and col.max() < c
        weights = np.ones_like(col, dtype=float)
        for i in range(6):
            for j in range(6):
                if i != j:
                    weights[:, i] *= (x-col[:, j])/(i-j)
        M = csr_matrix((weights.ravel(), col.ravel(), 6*np.arange(m+1)), shape=(m,c))
        b = np.moveaxis(a, axis, 0)
        a = np.moveaxis((M @ b.reshape(c, -1)).reshape((m,) + b.shape[1:]), 0, axis)
    return np.ascontiguousarray(a)


def middle(shape, target):
    return (slice(None),) + tuple(slice((s-t)//2, (s+t)//2) for s,t in zip(shape, target))


def adaptive_run(evolve, u, h, dt, steps, coarse, schedule):
    # Freeze the first row's data-driven mesh for all rows. This prevents
    # per-row changes to the numerical instrument from faking a mixed term.
    dims = u.shape[1:]
    spans = np.diff(np.rint(np.linspace(0, steps, 5)).astype(int))
    fine = u
    for j, span in enumerate(spans):
        if j == len(schedule):
            indicator = np.max(abs(coarse[14:]), axis=0)
            indices = np.where(indicator >= 1e-3 * indicator.max())
            patch = []
            for m, c, minimum, tags in zip(dims, coarse.shape[1:], (1, 2.5, 1), indices):
                extent = np.max(abs(2*tags+1-c))*h + h
                radius = max(minimum, extent+span*dt) + max(.5, 5*h)
                patch.append(min(m, 4*int(np.ceil(radius/(2*h)))))
            schedule.append(tuple(patch))
            print(f"refinement slab={j} steps={span} patch={tuple(patch)}", flush=True)
        shape = schedule[j]
        old = fine.shape[1:]
        overlap = tuple(map(min, old, shape))
        if overlap == shape:
            fine = np.ascontiguousarray(fine[middle(old, shape)])
        else:
            refined = prolong(coarse, shape)
            # The two old ghost layers hold stage data. Only keep evolved cells.
            overlap = tuple(min(s-4, t) for s, t in zip(old, shape))
            refined[middle(shape, overlap)] = fine[middle(old, overlap)]
            fine = refined
        status = evolve(fine, *shape, h, dt, span, coarse, *coarse.shape[1:])
        if status:
            raise RuntimeError(f"nested step failed with status {status}")
        if not np.isfinite(fine).all() or not np.isfinite(coarse).all():
            raise ArithmeticError("invalid grid state")
    u[middle(dims, fine.shape[1:])] = fine
    return 0



def trial(evolve, n, eps, margin, tilt, nested=False, adaptive=False):
    schedule = []
    h = 1/n
    dims = tuple(2*int(np.ceil((L+margin)*n)) for L in (4, 5, 4))
    if nested:
        dims = tuple(m + (-m)%4 for m in dims)
    axes = tuple((np.arange(m)+.5-m/2)*h for m in dims)
    steps = int(np.ceil(TAU/(.35*h)))
    dt = TAU/steps
    print(f"tilt={int(tilt)} n={n} eps={eps:g} dims={dims} steps={steps} dt/h={dt/h:.6f}", flush=True)
    metric, window, left, right = initial(axes, h, eps, tilt)
    u = np.empty((20,)+dims)
    extra = ()
    if nested:
        coarse_dims = tuple(m//2 + 8 for m in dims)
        coarse_axes = tuple((np.arange(m)+.5-m/2)*(2*h) for m in coarse_dims)
        print(f"coarse_dims={coarse_dims} coarse_h={2*h:.6g}", flush=True)
        coarse_data = initial(coarse_axes, 2*h, eps, tilt)
        coarse = np.empty((20,)+coarse_dims)
        extra = (coarse, *coarse_dims)
    values = np.empty((4, 2, 2, 2))
    print("row y C_rms C_relative p_k1 defect_k1 p_k2 defect_k2")
    for row, (a, b) in enumerate(SIGNS):
        load_row(u, metric, window, left, right, a, b, eps, h)
        if nested:
            load_row(coarse, *coarse_data, a, b, eps, 2*h)
        if adaptive:
            status = adaptive_run(evolve, u, h, dt, steps, coarse, schedule)
        else:
            status = evolve(u, *dims, h, dt, steps, *extra)
        if status:
            raise RuntimeError(f"evolve failed with status {status}")
        if not np.isfinite(u).all():
            raise ArithmeticError("non-finite solution")
        target = eps*(-1-a-b+a*b)/2
        for i, center in enumerate(PORTS):
            values[row, i], gauges = read(u, axes, h, center, target)
            print(f"{row:02b} {center:+g}", *(f"{v:.10g}" for v in (*gauges, *values[row, i].flat)), flush=True)
    if not np.isfinite(values).all():
        raise ArithmeticError("non-finite readout")
    print("y k mean/eps A/eps B/eps M/eps^2 A_linear B_linear M_quadratic max_defect")
    for i, center in enumerate(PORTS):
        for j, width in enumerate(WIDTHS):
            z = WALSH @ values[:, i, j, 0] / eps
            z[-1] /= eps
            A = linear(width, center, -1.5, (0, 0, 1))
            B = linear(width, center, 1.5, (1, 2, 3) if tilt else (0, 1, 0))
            # Rounded independent coefficients from docs/Interaction.md.
            C = ((-2.1409e-5, -2.3910e-5), (-1.2117e-5, -7.9623e-5))[i][j] if tilt else 0.
            print(f"{center:+g} {1/width:g}", *(f"{v:.10g}" for v in
                  (*z, A, B, C, values[:, i, j, 1].max())), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[6, 8])
    p.add_argument("--epsilon", type=float, default=1.)
    p.add_argument("--margin", type=float, default=0.)
    p.add_argument("--aligned", action="store_true")
    p.add_argument("--nested", action="store_true",
                   help="supply a separately sampled outer grid at twice the spacing")
    p.add_argument("--adaptive", action="store_true", help="regrid one fine patch every quarter of the run")
    args = p.parse_args()
    args.nested = args.nested or args.adaptive
    if min(args.n) < 4 or not args.epsilon > 0 or not args.margin >= 0:
        p.error("n >= 4, epsilon > 0 and margin >= 0 are required")
    if args.nested and any(n % 2 for n in args.n):
        p.error("--nested requires even n")
    lib = ct.CDLL(str((Path(os.getenv("SOLVER_DIR", "."))/"harmonic.so").resolve()))
    evolve = lib.evolve_nested if args.nested else lib.evolve
    grid = [np.ctypeslib.ndpointer(np.float64, ndim=4, flags="C_CONTIGUOUS"),
            ct.c_int, ct.c_int, ct.c_int]
    evolve.argtypes = grid + [ct.c_double, ct.c_double, ct.c_int] + (grid if args.nested else [])
    evolve.restype = ct.c_int
    for n in args.n:
        trial(evolve, n, args.epsilon, args.margin, not args.aligned, args.nested, args.adaptive)


if __name__ == "__main__":
    main()
