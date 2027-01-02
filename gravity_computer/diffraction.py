"""Signal separation in causal cubic wave networks. See docs/Diffraction.md."""
from dataclasses import dataclass
from math import isfinite, log10, pi
from .budget import C, G


@dataclass(frozen=True)
class Separation:
    strength: float
    depth: int
    per_channel: float | None
    joint_binary: float | None
    log10_per_channel: float | None


def separation(strength: float, depth: int = 2) -> Separation:
    """Bounds relative to input symbol distance for the local wave model.

    strength = k² M²/4. Depth is a lower bound on directed graph distance.
    The joint bound applies to at most 2**depth separate channels. Use the
    logarithm if a positive bound underflows. None means no estimate, or
    an undefined log of zero. Floating evaluation, without directed rounding.
    """
    if (type(depth) is not int or not 1 <= depth <= 10**9 or
            isinstance(strength, bool) or not isfinite(strength) or strength < 0):
        raise ValueError("require finite nonnegative strength and integer depth 1 to 10^9")
    if strength > 1/112:
        return Separation(strength, depth, None, None, None)
    if strength == 0:
        return Separation(0., depth, 0., 0., None)
    q = (224/3)*strength
    scale = .5/(1-3*q*q/7)
    return Separation(strength, depth, scale*q**depth, scale*(2**.5*q)**depth,
                      log10(scale)+depth*log10(q))


def wave_tree(energy_j: float, frequency_hz: float, radius: float, depth: int = 2) -> Separation:
    """Per-channel energy and initial fractional Fourier radius, positive sign only."""
    if (any(isinstance(x, bool) or not isfinite(x) for x in (energy_j, frequency_hz, radius))
            or energy_j < 0 or frequency_hz <= 0 or not 0 < radius < 1):
        raise ValueError("need nonnegative joules, positive Hz and radius strictly between 0 and 1")
    strength = (8*pi*pi*G/C**5)*energy_j*frequency_hz/(1-radius)
    if energy_j and not strength:
        raise ArithmeticError("energy conversion underflow")
    return separation(strength, depth)


def propagate(*, nodes=16, steps=96, side=14., carrier=6., peak=.004, seed=1., load=True):
    """Periodic sixteen-channel wave diagnostic in units of W and W/c.

    Focus equal Gaussian pumps at times 0 and 3. Start at -2, end at 5.
    Return B and negative-frequency B per channel relative to the incident
    shared pump, initial maximum strength, and peak signed charge errors.
    Spatial carriers are factored out exactly. Both temporal signs propagate.
    """
    import numpy as np
    from scipy.fft import fftn, ifftn, fftfreq
    from .exchange import V, VERTICES
    from .budget import ROLLS
    from .handoff import layout
    if (type(nodes) is not int or nodes < 4 or type(steps) is not int or steps < 1
            or type(load) is not bool or not np.isfinite([side, carrier, peak, seed]).all()
            or min(side, carrier, peak) <= 0):
        raise ValueError("check mesh, carrier and amplitudes")
    grid = np.arange(nodes)*side/nodes-side/2
    x = np.ix_(grid, grid, grid)
    axis = 2*pi*fftfreq(nodes, d=side/nodes)
    q = np.ix_(axis, axis, axis)
    axes = (1, 2, 3)
    frames, cells = layout(ROLLS[0])
    n = np.array([f[:, 2] for f in frames], float)
    omega = np.sqrt([sum((carrier*a+b)**2 for a, b in zip(row, q)) for row in n])
    if omega.min() < 1e-10:
        raise ValueError("choose a carrier off the reciprocal lattice")
    z = np.zeros(omega.shape, complex)
    quartets = []
    for idx, ids in enumerate(cells):
        t = 3. if idx else 0.
        center = t*n[ids[1]]
        focus = np.exp(-.5*sum(((a-b+side/2)%side-side/2)**2 for a, b in zip(x, center)))
        if not idx or load:
            for i in ([0, 2, 4] if idx else [0, 1, 2, 4]):
                j = ids[i]
                z[j] = fftn(focus)*(seed if i == 1 else 1)*np.exp(1j*((2+t)*omega[j]-carrier*t))
        roll = np.exp(-4j*np.arctan(float(ROLLS[0][idx-1]))) if idx else 1.
        for coef, row in zip(V, VERTICES):
            quartets.append((coef*roll if row[0] == 0 else coef, [ids[i] for i in row]))
    v = -1j*omega*z
    initial = (omega*abs(z)**2).sum(axis=axes)
    strength = (carrier*peak)**2/4*initial.max()*side**3/nodes**6
    dt = 7/steps

    def rotation(t):
        return np.cos(omega*t), np.sin(omega*t)/omega

    def free(a, b, op):
        cosine, sine = op
        return cosine*a+sine*b, cosine*b-omega**2*sine*a

    half, full = rotation(dt/2), rotation(dt)
    z, v = free(z, v, half)
    drift = balance = 0.
    for step in range(steps):
        u = ifftn(z, axes=axes)
        f = np.zeros_like(u)
        for coef, (a, b, c, d) in quartets:
            src = coef*u[a]*u[b]
            back = coef.conjugate()*u[c]*u[d]
            f[a] += back*u[b].conj()
            f[b] += back*u[a].conj()
            f[c] += src*u[d].conj()
            f[d] += src*u[c].conj()
        v += dt*(carrier*peak)**2*fftn(f, axes=axes)
        z, v = free(z, v, half if step+1 == steps else full)
        charge = -(z.conj()*v).imag.sum(axis=axes)
        if not np.isfinite(charge).all():
            raise ArithmeticError("unstable time integration")
        drift = max(drift, abs(charge.sum()/initial.sum()-1))
        net = charge[1]-charge[[3, 5]].sum()+charge[[8, 10, 13, 15]].sum()
        balance = max(balance, abs(net-initial[1])/initial[0])
    norm = ((omega*abs(z)**2+abs(v)**2/omega).sum(axis=axes)/(2*initial[0]))**.5
    negative = ((omega*abs(z-1j*v/omega)**2).sum(axis=axes)/(4*initial[0]))**.5
    return norm, negative, float(strength), float(drift), float(balance)
