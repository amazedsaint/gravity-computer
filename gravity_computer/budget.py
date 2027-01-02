"""A sixteen-carrier fork with nine resonant quartets. See docs/Budget.md."""
from dataclasses import dataclass
from math import isfinite, pi
from fractions import Fraction

C = 299792458.
G = 6.67430e-11
ROLLS = ((-1,Fraction(-5,3)), (3,1))
LIMITS = (1/280,1/1792)


@dataclass(frozen=True)
class Bound:
    strength: float
    link: float | None
    terminal: float | None


def transfer_bound(strength: float, *, standard=False) -> Bound:
    """Each link and each of four terminal L² ceilings. None means outside the sufficient region.

    strength = k W M²/2, with dimensionless M bounding all entrance slice norms.
    Floating evaluation of the analytic estimate, without outward rounding.
    """
    if isinstance(strength,bool) or not isfinite(strength) or strength<0:
        raise ValueError("finite nonnegative strength required")
    if type(standard) is not bool:
        raise ValueError("standard must be a boolean")
    if strength>LIMITS[standard]:
        return Bound(strength,None,None)
    u,v = 3*strength*16/9,5*strength*16/9
    b = u/(1-v-2*u*u-2*u*u/(1-v))
    return Bound(strength,b,u*b/(1-v))


def from_energy(energy_j: float, frequency_hz: float, scale_m: float, *, standard=False) -> Bound:
    """Use a per-carrier energy ceiling and an initial Fourier radius π/scale_m.

    Applies to all ten occupied incident slots, including the signal.
    Uses leading weak-wave energy and fixed group velocities.
    """
    for x in (energy_j,frequency_hz,scale_m):
        if isinstance(x,bool) or not isfinite(x) or x<0:
            raise ValueError("nonnegative finite parameters required")
    if not frequency_hz or not scale_m:
        raise ValueError("positive frequency and scale required")
    k = 2*pi*frequency_hz/C
    return transfer_bound(8*pi*G*energy_j/(C**4*k*scale_m**2),standard=standard)


def evolve(beta, *, nodes=24, steps=28, side=16., exchange=True, phase_rate=0.,
           seed=1., flight=3., standard=False, load=True):
    """Periodic split-step diagnostic, Gaussian amplitudes, dimensionless units.

    beta = k W h²/2 for incident pump peak h. Centers meet at 0 and flight.
    phase_rate adds a prescribed real diagonal term to the data slot only.
    Returns final action per slot in units of the initial shared pump, plus
    maximum relative total action drift over all full time steps.
    """
    import numpy as np
    from scipy.fft import fftn, ifftn, fftfreq
    from .exchange import VERTICES, V
    from .handoff import layout
    duration = flight+4
    if (type(nodes) is not int or nodes<4 or type(steps) is not int or steps<1 or
            any(type(x) is not bool for x in (exchange,standard,load)) or not np.isfinite([beta,side,phase_rate,seed,duration]).all()
            or flight<0 or side<=0 or beta<0):
        raise ValueError("check mesh, amplitudes and propagation parameters")
    dt = duration/steps
    axis = np.arange(nodes)*side/nodes-side/2
    freq = 2*pi*fftfreq(nodes,d=side/nodes)
    x = np.ix_(axis,axis,axis)
    q = np.ix_(freq,freq,freq)
    frames,cells = layout(ROLLS[standard])
    vel = np.array([f[:,2] for f in frames],float)
    z = np.zeros((16,nodes,nodes,nodes),complex)
    vertices = []
    for cell,ids in enumerate(cells):
        if cell and not load:
            continue
        t = flight if cell else 0.
        center = t*vel[ids[1]]
        for i in ([0,2,4] if cell else [0,1,2,4]):
            j = ids[i]
            shift = (t+2)*vel[j]-center
            z[j] = (seed if i==1 else 1)*np.exp(-.5*sum(((r+d+side/2)%side-side/2)**2 for r,d in zip(x,shift)))
        # Child data coefficient in its own basis is exp(2i gamma) z_link.
        rot = np.exp(-4j*np.arctan(float(ROLLS[standard][cell-1]))) if cell else 1.
        for v,row in zip(V,VERTICES):
            if exchange or row[0]!=2:
                vertices.append((v*rot if row[0]==0 else v,[ids[i] for i in row]))
    half = np.exp(-.5j*dt*np.array([sum(d*r for d,r in zip(n,q)) for n in vel]))
    half[1] *= np.exp(.5j*dt*phase_rate)
    def stream(state):
        return ifftn(fftn(state,axes=(1,2,3))*half,axes=(1,2,3))

    def source(state):
        dz = np.zeros_like(state)
        for v,(a,b,c,d) in vertices:
            up = 1j*beta*v*state[a]*state[b]
            down = 1j*beta*v.conjugate()*state[c]*state[d]
            dz[a] += down*state[b].conj()
            dz[b] += down*state[a].conj()
            dz[c] += up*state[d].conj()
            dz[d] += up*state[c].conj()
        return dz

    def action(state):
        return np.sum(abs(state)**2,axis=(1,2,3))

    first = action(z)
    drift = 0.
    for _ in range(steps):
        f = stream(z)
        a = source(f)
        b = source(f+dt*.5*a)
        c = source(f+dt*.5*b)
        d = source(f+dt*c)
        z = stream(f+dt/6*(a+2*b+2*c+d))
        current = action(z)
        if not np.isfinite(current).all():
            raise ArithmeticError("unstable evolution")
        drift = max(drift,abs(current.sum()/first.sum()-1))
    return current/first[0],float(drift)
