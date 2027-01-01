"""Two opposite vacuum sandwiches on the cut domain of docs/Reversal.md.

Dimensionless ray optics only. The two signs sample distinct parts of one
initial wavefront. No conversion of a single ray into two rays is implied.
"""
from dataclasses import dataclass
from math import sqrt
import numpy as np
from scipy.integrate import solve_ivp


def slab(strength, samples=256):
    """Return sampled Jacobi matrices for x''=h x, y''=-h y."""
    if type(samples) is not int or samples < 8 or not np.isfinite(strength):
        raise ValueError("need finite curvature and at least eight intervals")

    def ode(t, state):
        a, b, c, d = state.reshape(4, 2)
        h = strength * 140*(t*(1-t))**3 * np.array([1., -1.])
        return np.concatenate((c, d, h*a, h*b))

    grid = np.linspace(0, 1, samples+1)
    sol = solve_ivp(ode, (0, 1), [1, 1, 0, 0, 0, 0, 1, 1], method="DOP853",
                    rtol=2e-13, atol=2e-15, t_eval=grid)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y.reshape(4, 2, -1)


@dataclass(frozen=True)
class Route:
    launch_x: float
    exit_x: float
    exit_v: float
    entry_x: float
    entry_v: float
    receiver_x: float
    receiver_u: float
    receiver_v: float
    minimum_scale: float
    gain: float
    slope: float
    frequency: float
    next_focus: float


def route(first=.16, second=.16, coast=.05, samples=256):
    """Retune impact parameter and second pulse time for one high slot per sign.

    First slab occupies 0<u<1. Second occupies V<v<V+1 in u>1.
    Reject invalid order and sampled caustics. Mirror all x and slope signs
    for the other ray. next_focus is additional flat v after reception.
    """
    if not np.isfinite([first, second, coast]).all() or min(first, second, coast) <= 0:
        raise ValueError("positive strengths and receiver coast required")
    one = slab(-first, samples)
    two = slab(second, samples)
    a, _, c, _ = one[:, :, -1]
    A, B, C, D = two[:, :, -1]
    if np.min(one[0]) <= 0 or c[0] >= 0 or C[0] <= 0:
        raise ValueError("singular or focused first transfer")
    p, q, r = 2/sqrt(3), sqrt(3), sqrt(2)
    x0 = p/c[0]
    x1 = a[0]*x0
    v1 = x1*p/2
    x2 = (r-D[0]*q)/C[0]
    V = x2/q  # v1 + (x2-x1)/q
    gap = V-v1
    if gap <= 0:
        raise ValueError("second pulse starts too early")
    x3 = A[0]*x2+B[0]*q
    s = C[0]*x2+D[0]*q
    u3 = 1 + gap*q*q/2 + (x3*s-x2*q)/2
    # Oriented screen distances change x sign on switching the null cuts.
    # Absorb that sign into the initial x column for the second flight.
    rates = (q/p)*c
    entry = a + gap*rates
    scales = two[0]*entry[:, None] + two[1]*rates[:, None]
    out_rates = C*entry + D*rates
    final = scales[:, -1] + coast*out_rates
    minimum = min(one[0].min(), scales.min(), final.min())
    if minimum <= 0:
        raise ValueError("sampled caustic")
    focus = min((-x/k for x, k in zip(final, out_rates) if k < 0), default=np.inf)
    return Route(x0, x1, v1, x2, V, x3+coast*s, u3+coast*s*s/2, V+1+coast,
                 minimum, 1/sqrt(np.prod(final)), s, (2+s*s)/4, focus)


def clock(times, first=.16, second=.16, coast=.05, sign=1):
    """Backward solve on the regular meridional branch near the fixed detector.

    Return incident phase coordinate, parallel-frame gain and launch x.
    Strength changes keep the nominal clock, pulse times and detector fixed.
    """
    t = np.asarray(times, dtype=float)
    if sign not in (-1, 1) or not np.isfinite(t).all() or not (
            .14 <= first <= .18 and .14 <= second <= .18):
        raise ValueError("invalid branch, time or strength")
    ref = route(coast=coast)
    x = sign*ref.receiver_x
    u = ref.receiver_u+t/sqrt(2)
    h = coast+t/sqrt(2)
    if np.any(h < 0):
        raise ValueError("clock begins inside the second pulse")
    a, _, c, _ = slab(-first)[:, :, -1]
    A, B, C, D = slab(second)[:, :, -1]
    s = 2*(u-1+a[0]/c[0])/x
    q = (A[0]+h*C[0])*s-C[0]*x
    if np.any(q*sign <= 0):
        raise ValueError("wrong branch")
    x2 = D[0]*x-(B[0]+h*D[0])*s
    v0 = ref.entry_v-x2/q
    p = 2/q
    gap = ref.entry_v-v0-a[0]*p*p/(2*c[0])
    rates = (q/p)[..., None]*c
    entry = a+gap[..., None]*rates
    final = (A+h[..., None]*C)*entry+(B+h[..., None]*D)*rates
    if np.any(gap <= 0) or np.any(entry <= 0) or np.any(final <= 0):
        raise ValueError("outside regular receiver branch")
    return 1.5*v0/sqrt(2), np.prod(final, axis=-1)**(-.5), p/c[0]


@dataclass(frozen=True)
class Train:
    momentum: float
    axis_x: float
    axis_z: float
    incident: float
    outgoing: float
    launch_x: float
    gate_x: float
    period: float
    delta_v: float
    gain: float


def train(branch=1):
    """One recurring high-slot carrier, conditional on a new K at each event.

    Components of the background axis are given in the common gate frame.
    Slopes refer to the background frame. This does not simulate emission.
    """
    if branch not in (-1, 1):
        raise ValueError("choose an endpoint sign")
    ell = (21+branch*6*sqrt(6))/25
    m, k = ell-1, 4*ell/3-1
    p, r = sqrt(2)*m/(1+k), -sqrt(2)*k/ell
    a, b, c, d = slab(-.16)[:, :, -1]
    x = (r-d[0]*p)/c[0]
    gate = (a[0]+.05*c[0])*x+(b[0]+.05*d[0])*p
    drift = (x-gate)/p
    if drift <= 0:
        raise ValueError("next slab inaccessible")
    delta = (gate*r-x*p+drift*p*p)/2
    gain = 1/sqrt(np.prod(a+.05*c))
    return Train(ell, m, k, p, r, x, gate, 1.05+drift, delta, gain)


def transverse(alternating=True):
    """Positive endpoint, return upper-branch train and y ray matrix.

    Each conditional mixing event passes the y slope unchanged. No
    assumption about the transverse waveform at a caustic is made.
    """
    if not alternating:
        link = train()
        a, b, c, d = slab(-.16)[:, 1, -1]
        matrix = np.array([[a, b], [c, d]])
        length = 1
    else:
        a, b, c, d = slab(-.4)[:, :, -1]
        minus, plus = np.array([[a, b], [c, d]]).transpose(2, 0, 1)
        length = 2
        matrix = minus @ plus
        (a, b), (c, d) = plus @ minus
        parent = train()
        p, r = parent.incident, parent.outgoing
        x = (r-d*p)/c
        gate = (a+.05*c)*x+(b+.05*d)*p
        gap = (x-gate)/p
        gain = 1/sqrt((a+.05*c)*(matrix[0, 0]+.05*matrix[1, 0]))
        link = Train(parent.momentum, parent.axis_x, parent.axis_z, p, r, x,
                     gate, 2.05+gap, gate*(r-p)/2, gain)
    gap = link.period-length-.05
    return link, np.array([[1., .05], [0., 1.]]) @ matrix @ np.array([[1., gap], [0., 1.]])
