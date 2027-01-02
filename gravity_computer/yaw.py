"""Powered seven-wheel fork on a rigid yaw suspension.

Angles measured relative to the support. State uses mechanical time units.
Each spherical reference twists at its own site. Identical equations and
initial data allow the common reference angle to be stored once per word.
"""
from math import exp, isfinite
import numpy as np
from scipy.special import erf
from .balanced import (INERTIA, LEVEL, ANGLES, MASS, RADIUS, PITCH, BIAS,
                       K, G, TIME, FORK, initial, torque)

SITES = 7
FRAME = 10.
BALL = 2.
HEIGHT = .25
REFERENCE = .002
MU = INERTIA/FRAME
NU = REFERENCE/FRAME
W = .1
DRAG = .05


def gravity(q):
    """Newtonian torques from all other moving wheels and all round bobs."""
    if q.shape[-1] != SITES:
        raise ValueError('seven sites required')
    a = q[...,None]+ANGLES
    x,y = RADIUS*np.sin(a),RADIUS*np.cos(a)
    d = PITCH*np.subtract.outer(np.arange(SITES),np.arange(SITES)).T
    r2 = (d[:,None,:]-x[...,None])**2+y[...,None]**2+HEIGHT**2
    balls = G*BALL*(MASS*y*(d[:,None,:]/r2**1.5).sum(axis=-1)).sum(axis=-1)
    return torque(q)+balls


def fork(*, subtract=True, coupling=1., ratio=1., rate=W, drag=DRAG,
         step=.5, cycles=1, track=.1, readout=None):
    """Continuous optical track/hold and critical mechanics. Reset after each word.

    Optional readout(wheel, reference) supplies the clipped tracking target.
    Use exact critical subflows at predicted midpoint forces. No sign decision
    in the drive. Alternate the external operands with their complements.
    """
    if (not all(isfinite(a) for a in (step,ratio,rate,drag,coupling,track))
            or min(ratio,step,track)<=0 or min(rate,drag)<0 or step>1
            or type(cycles) is not int or cycles<1):
        raise ValueError('check clock and suspension parameters')
    if readout is not None and not subtract:
        raise ValueError("custom readout requires both angles")
    bits = initial(False)
    n = int(np.ceil(34/step))
    dt = 34/n
    q = np.zeros_like(bits,float)
    r = np.zeros((len(q),1))
    state = (q,q,r,r,r,r,q)
    reads, writes, refs, yaw, clear = [],[],[],[],[]
    active = np.zeros(SITES,bool)

    def flow(mid,h):
        q,u,r,v,p,w,l = state
        x,y,a,b,c,d,m = mid
        z = np.tanh(m)
        cmd = np.where(active,BIAS,LEVEL*z)
        target = 16*z
        if resetting:
            target = cmd = 0.
        elif active.any() and readout is not None:
            target[:,active] = readout(x[:,active],a)
        elif active.any():
            angle = x[:,active]-a if subtract else x[:,active]
            target[:,active] = np.clip(500*erf(1000*np.sqrt(2)*np.tan(2*angle)),-20,20)
        force = cmd+coupling*gravity(x)/K
        rotor = force-x-2*y
        bob = -ratio**2*a-2*ratio*b
        base = -drag*d-rate**2*c-MU*rotor.sum(axis=1,keepdims=True)-SITES*NU*bob

        def damped(pos,speed,omega,load):
            offset = load/omega**2
            delta = pos-offset
            t = (speed+omega*delta)*h
            return (offset+(delta+t)*exp(-omega*h),
                    (speed-omega*t)*exp(-omega*h))
        return (*damped(q,u,1.,force-base), *damped(r,v,ratio,-base),
                p+h*d,w+h*base,target+(l-target)*exp(-h/track))

    def phase():
        nonlocal state
        for _ in range(n):
            state = flow(flow(state,dt/2),dt)
        yaw.append(state[4].copy())

    for j in range(cycles):
        resetting = False
        word = bits.copy()
        if j%2:
            word[:,1:3] ^= True
            word[:,4:6] ^= True
        state = (*state[:-1],np.where(word,16.,-16.))
        phase()
        for row in FORK:
            active[list(row)] = True
            phase()
            q,_,r = state[:3]
            refs.append(np.broadcast_to(r,q[:,active].shape))
            reads.append(q[:,active]-r if subtract else q[:,active])
            active[:] = False
            phase()
            writes.append(state[0][:,list(row)])
        resetting = True
        phase()
        clear.append(state[0])
    return tuple(np.hstack(a) for a in (reads,writes,refs,yaw,clear))


def target(cycles=1):
    """Independent truth oracle. All 16 rows have distinct external settings."""
    bits = initial(False)
    words = []
    for j in range(cycles):
        a,b,u,v = (bits[:,[2,4,1,5]] ^ bool(j%2)).T
        p = ~(a&b)
        left,right = ~(p&u),~(p&v)
        words.append(np.column_stack([p,left,right,~left,~right]))
    return np.where(np.hstack(words),1.,-1.)
