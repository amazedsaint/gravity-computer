"""Finite optical packets and pulsed, paired optomechanical stages.

The scalar optical relay uses an axial calibration of the relative delay.
It does not solve the full curved-spacetime Maxwell problem. The powered
stages propagate continuous rail differences in mechanical time units.
"""
from math import e, pi, sqrt
import numpy as np
from scipy.special import roots_hermitenorm, roots_legendre
from .emission import RADII, SCALE, WAVELENGTH
from .energy import C

DURATION = .1
SPEED = 2000.
OMEGA = 2*pi*50000
LENGTH = .01
WIDTH = 1.e8
X0 = LENGTH*WAVELENGTH*WIDTH/C
K = 1.
UNIT = e*C*K*X0/(2*sqrt(3)*OMEGA)
SELF = e*C/(4*pi*WIDTH*LENGTH*sqrt(3))
WAIST = .003
HALF = .015


def profile(x, half):
    """Real envelope of unit squared integral."""
    return np.where(abs(x) < half, np.cos(pi*x/(2*half))/np.sqrt(half), 0.)


def incident(count, *, order=64, offset=0., waist=WAIST):
    """Keep ports 0,1 as distinct positive force spots and 2 as negative.

    Split all three ports equally. Each child gets one UNIT before losses.
    Return arrival offsets, signed weights, collected energy and individual
    port energies. Sample the Gaussian overlap before stops. Aperture errors
    are bounded separately. Arrival offset and HALF are in metres.
    """
    if not (0 <= count <= 2.1 and order >= 8 and 0 < waist <= .01
            and abs(offset) <= 6):
        raise ValueError("outside packet model")
    x, weights = roots_hermitenorm(order)
    t, wt = roots_legendre(order)
    ell = t[:,None]*(HALF+.00001)
    b = np.array(RADII)[None,:,None]+waist*x[None,None,:]/2
    r = np.hypot(90., b)
    w = 114.+offset+ell[:,:,None]-b
    # Representative common clock term for a ring at radius 4 cm.
    core = np.hypot(90.,.04)
    delay = (-np.log(b)-np.arcsinh(b/90.)-(w-r)/b
             +(b-90.)*(w*w-r*r)/(4*r**3)
             +np.log(.04)+(w+b-core)/(2*core))
    slope = -1/b+(b-90.)*w/(2*r**3)+.5/core
    amp = WAVELENGTH*SCALE*count/(2*pi)
    fields = (np.exp(1j*SCALE*count*delay) *
              profile(ell[:,:,None]-amp*delay,HALF)*np.sqrt(1-amp*slope))
    projected = fields @ (weights/sqrt(2*pi))
    powers = abs(np.fft.fft(projected,axis=1)/3)**2
    energy = powers*(wt*(HALF+.00001))[:,None]
    return ((ell[:,0]+offset)*OMEGA/C, energy @ [1.,1.,-1.],
            energy.sum(), energy.sum(axis=0))


def push(t, weights, delay=1.):
    """Exact critical oscillator kernel sampled at the beginning of readout.

    Two moments retain the entire state after the force pulse. No sign
    test or intervening restoration. Each row is a waveform.
    """
    d = delay-DURATION/2-np.asarray(t)
    if np.any(d < 0):
        raise ValueError("overlapping force and read pulses")
    q = np.exp(1-d)/sqrt(3)
    return np.array([weights @ (d*q), weights @ ((1-d)*q)])


def stage(state, *, cells=512, epsilon=0., speed=SPEED, common=0.):
    """RK4 through one read pulse. Evolve both driven cavity fields.

    common is a laser shift of the same physical sign in both cavities.
    Returned Simpson masses feed the next stage without decoding.
    """
    if cells < 8 or cells%2 or not (0 < speed*DURATION/cells <= 1.0) or abs(epsilon)>1:
        raise ValueError("use a positive rate, even refined mesh and physical imbalance")
    x, v = np.asarray(state, float)
    z = np.zeros_like(x)
    y = np.stack([x,v,z,z,z,z])
    h = DURATION/cells
    u = np.linspace(-DURATION/2,DURATION/2,2*cells+1)
    s = profile(u,DURATION/2)

    def rhs(y, drive):
        x,v,r,i,b,j = y
        pressure = SELF*((1+epsilon)*(r*r+i*i)-(1-epsilon)*(b*b+j*j))
        return np.stack([v,-2*v-x+pressure,
                         speed*(drive-r-(x+common)*i),speed*((x+common)*r-i),
                         speed*(drive-b-(-x+common)*j),speed*((-x+common)*b-j)])

    flow = []
    for k in range(cells+1):
        drive = s[2*k]
        flow.append(drive*((1+epsilon)*y[3]-(1-epsilon)*y[5]))
        if k == cells:
            break
        one = rhs(y,drive)
        two = rhs(y+h/2*one,s[2*k+1])
        three = rhs(y+h/2*two,s[2*k+1])
        four = rhs(y+h*three,s[2*k+2])
        y = y+h/6*(one+2*two+2*three+four)
    weights = np.ones(cells+1)
    weights[1:-1:2] = 4
    weights[2:-1:2] = 2
    return u[::2], np.array(flow).T*(weights*h/3)


def tree(counts, left, right, *, cells=512, epsilon=0., common=0.,
         delay=1., order=64, offset=0.):
    """One optical gravity readout -> two powered gates -> four more.

    Each grandchild has a +1 companion. Companion and bias pulses have
    equal centers and sine envelopes on independent rails. Return the
    incident contrasts and six powered output integrals per experiment.
    """
    nodes, weights = roots_legendre(order)
    tb = nodes*DURATION/2
    vb = weights*DURATION/2*profile(tb,DURATION/2)**2
    bias = push(tb,vb,delay)
    arrival, signed, _, _ = zip(*(incident(n,order=order,offset=offset) for n in counts))
    source = np.stack([push(t,w,delay) for t,w in zip(arrival,signed)],axis=1)
    co = np.stack([left,right],axis=1).ravel()
    data = bias[:,None]*(1-co)-np.repeat(source,2,axis=1)

    def gate(data):
        opts = dict(cells=cells,epsilon=epsilon,common=common)
        t, v = stage(data,**opts)
        return stage(2*push(t,v,delay),**opts)

    t,v = gate(data)
    _,w = gate(-np.repeat(push(t,v,delay),2,axis=1))
    return (np.sum(signed,axis=1), v.sum(axis=1).reshape(-1,2),
            w.sum(axis=1).reshape(-1,4))


def tidal(time=14., *, impact=1., core=.04, nodes=1024):
    """Transverse free separation divided by X0 for baseline LENGTH.

    Infinitesimal radial and tangential deviations, first order, one
    control ring. This is a direct tidal disturbance, not the driven
    optomechanical response. Applicable before the absorption events.
    """
    if not (impact>core>=0 and time<100 and nodes>=8):
        raise ValueError("positive exterior radius before absorption required")
    angle = np.arange(nodes)*(2*pi/nodes)
    p = np.stack((impact-core*np.cos(angle),-core*np.sin(angle)))
    d2 = np.sum(p*p,axis=0)
    r = np.sqrt(90**2+d2)
    w = time+100
    u = w*w-r*r
    # Derivative of radial impulse plus the proper metric term.
    diagonal = (-(w-r)/d2+u/(4*r**3)-.5/r +
                p**2*(2*(w-r)/d2**2+1/(r*d2)-1/(2*r**3)-3*u/(4*r**5)))
    scale = WAVELENGTH*SCALE/(2*pi)*LENGTH/X0
    return scale*np.mean(np.where(w>=r,diagonal,0.),axis=1)
