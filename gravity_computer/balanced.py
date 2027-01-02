"""Identical eight-tip balances with optical sensing and local electrostatic gain.

Coordinates in SI. Phase duration and velocity use time in sqrt(I/K) units.
Each row of the program specifies the receiver indices and electrode polarity.
"""
from itertools import product
from math import pi
import numpy as np

from .torsion import AND, NAND, K, G, local_command

PITCH, RADIUS, LEVEL = .25, .1, pi/8
INERTIA = .023
TIME = (INERTIA/K)**.5
BIAS = 97.23e-12/K
PHASE = 34.
ANGLES = np.arange(8)*pi/4
MASS = .25+.20*(-1.)**np.arange(8)
HALF_ADDER = ({2:AND,4:NAND,6:AND}, {1:AND,3:NAND,5:NAND,7:AND},
              {2:NAND,4:NAND,6:NAND}, {1:NAND,3:AND,5:AND,7:NAND})
FORK = ({3:NAND}, {2:NAND,4:NAND}, {1:NAND,5:NAND})


def initial(half=True):
    """Prepare all four half-adder or sixteen independent companion words."""
    words = np.array(list(product([False, True],repeat=2 if half else 4)))
    bits = np.ones((len(words),9 if half else 7),bool)
    bits[:,[3,5] if half else [2,4,1,5]] = words
    return bits


def torque(angle, mass=MASS, pitch=PITCH):
    """Sum the Newtonian potential gradients, holding every other angle fixed.

    The arrays can describe a batch of lines. The same mass profile is used
    at all sites unless one array per site is given.
    """
    angle = np.asarray(angle,float)
    n = angle.shape[-1]
    index = np.arange(n)
    if pitch<=2*RADIUS or not np.isfinite(pitch):
        raise ValueError('pitch must exceed twice the radius')
    # Group the force on each rotor by pairs of distinct sites.
    i,j = np.triu_indices(n,1)
    a = angle[...,None]+ANGLES
    x,y = RADIUS*np.sin(a), RADIUS*np.cos(a)
    dx = pitch*(j-i)[:,None,None]+x[...,j,None,:]-x[...,i,:,None]
    dy = y[...,j,None,:]-y[...,i,:,None]
    m = np.broadcast_to(mass,(n,8))
    coefficient = G*m[i,:,None]*m[j,None,:]/(dx*dx+dy*dy)**1.5
    fx,fy = coefficient*dx,coefficient*dy
    left = (fx*y[...,i,:,None]-fy*x[...,i,:,None]).sum(axis=(-1,-2))
    right = (fy*x[...,j,None,:]-fx*y[...,j,None,:]).sum(axis=(-1,-2))
    out = np.zeros_like(angle)
    for h in range(n):
        out[...,h] = left[...,i==h].sum(axis=-1)+right[...,j==h].sum(axis=-1)
    return out


def drive(sample):
    return LEVEL/.2*local_command(sample)


def simulate(bits, rows, *, step=1., duration=PHASE, coupling=1., mass=MASS):
    """Exact critical flow for a frozen midpoint force. Returns samples and writes."""
    if not np.isfinite(step) or not np.isfinite(duration) or min(step,duration)<=0:
        raise ValueError('positive finite times required')
    drive_angle = np.where(bits,LEVEL,-LEVEL)
    angle = np.zeros_like(drive_angle)
    rate = np.zeros_like(angle)
    count = int(np.ceil(duration/step))
    h = duration/count

    def flow(at,t):
        target = drive_angle+coupling*torque(at,mass)/K
        q = angle-target
        c = (q+rate)*t
        return target+(q+c)*np.exp(-t),(rate-c)*np.exp(-t)

    def advance():
        nonlocal angle, rate
        for _ in range(count):
            middle,_ = flow(angle,h/2)
            angle,rate = flow(middle,h)

    advance()
    reads, written = [], []
    for row in rows:
        sites = list(row)
        if (any(not 0<i<angle.shape[-1]-1 or i+1 in row for i in row)
                or any(op not in (NAND,AND) for op in row.values())):
            raise ValueError('use separated interior receivers with legal polarity')
        drive_angle[...,sites] = BIAS
        advance()
        sample = angle[...,sites].copy()
        reads.append(sample)
        drive_angle[...,sites] = np.array(list(row.values()))*drive(sample)
        advance()
        written.append(angle[...,sites].copy())
    return np.concatenate(reads,axis=-1), np.concatenate(written,axis=-1)
