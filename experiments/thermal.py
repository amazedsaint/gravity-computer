"""Whole-window noise bound and a coupled path at three resolutions."""
from math import exp
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.special import erf
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.thermal import bath, transition, risk, N, KB, K
from gravity_computer.yaw import initial, target, gravity, FORK, BIAS, LEVEL, SITES

RATES = np.linspace(.9999,1.0001,SITES)
FINE = 1/32


def audit():
    for rates in (None,RATES):
        a,c,q = bath(300.,rates)
        phi,s = transition(FINE,300.,rates)
        zero = np.zeros_like(q)
        van = expm(FINE*np.block([[a,q],[zero,-a.T]]))
        cov = solve_continuous_lyapunov(a,-q)
        rel = np.linalg.norm(c-cov)/np.linalg.norm(c)
        diff = np.linalg.norm(s@s.T-van[:2*N,2*N:]@phi.T)/np.linalg.norm(s@s.T)
        print('Covariance and step relative discrepancies',f'{rel:.3g}',f'{diff:.3g}')
        assert rel<1.e-10 and diff<1.e-10
        if rates is None:
            u = np.eye(2*N)[0]-np.eye(2*N)[SITES]
            for t in (.01,.2,1.,2.,8.):
                ac = u@expm(t*a)@c@u/(u@c@u)
                assert abs(ac-(1+t)*exp(-t))<2.e-13
    print('T, differential upper rms nrad, window union bounds at .02B and .075B')
    for t in (77,200,300,400,500,1000):
        rms,bound = risk(t)
        print(t,f'{rms*1e9:.6f}',f'{risk(t,allowance=.02)[1]:.6g}',f'{bound:.6g}')
    assert risk(300)[1]<1.e-22


def run(noise,start,dt,coupling=1.,reader=None):
    # Exact constant forcing response and exact joint Gaussian increments.
    # The nonlinear command and torque use a stochastic midpoint predictor.
    a,c,_ = bath(300.,RATES)
    b = np.zeros((2*N,SITES))
    b[N:] = c[N:,N:N+SITES]*K/(KB*300)
    mat = np.zeros((2*N+SITES,2*N+SITES))
    mat[:2*N] = np.hstack([a,b])
    half = expm(.5*dt*mat)
    full = half@half
    x = start.copy()
    latch = np.where(initial(False),16.,-16.)
    history = []
    index = 0
    for phase in range(8):
        sites = list(FORK[(phase-1)//2]) if phase in (1,3,5) else []
        def flow(y,h,e,mat,decay):
            force = LEVEL*np.tanh(h)
            voltage = 16*np.tanh(h)
            if phase==7:
                force[:] = voltage[:] = 0.
            if sites:
                q = y[:,sites]-y[:,np.add(sites,SITES)]
                force[:,sites] = BIAS
                voltage[:,sites] = (np.clip(500*erf(1000*np.sqrt(2)*np.tan(2*q)),-20,20)
                                    if reader is None else 0.)
            if coupling:
                force += coupling*gravity(y[:,:SITES])/K
            return (x@mat[:2*N,:2*N].T+force@mat[:2*N,2*N:].T+e,
                    voltage+(latch-voltage)*decay)
        # The active wheel feels only a fixed bias and gravity while sensing.
        # A clocked detector can integrate its last window before the next write.
        samples = []
        for i in range(round(34/dt)):
            if sites and reader is not None and i >= round(33/dt):
                samples.append(x.copy())
            e = noise[index]
            mid,h = flow(x,latch,e,half,exp(-5*dt))
            both = e@half[:2*N,:2*N].T+noise[index+1]
            x,latch = flow(mid,h,both,full,exp(-10*dt))
            index += 2
        if sites:
            if reader is not None:
                latch[:,sites] = reader(np.stack([*samples, x]), sites)
            history.append([x[:,sites]-x[:,np.add(sites,SITES)],latch[:,sites]])
        if phase in (2,4,6):
            history[-1].append(x[:,list(FORK[phase//2-1])])
    assert index==len(noise)
    return tuple(np.hstack(t) for t in zip(*history))


def main():
    audit()
    rng = np.random.default_rng(741)
    _,c,_ = bath(300.,RATES)
    phi,s = transition(FINE,300.,RATES)
    start = rng.standard_normal((16,2*N))@np.linalg.cholesky(c).T
    noise = rng.standard_normal((round(272/FINE),16,2*N))@s.T
    signs = target()
    def report(name,result):
        r,h,y = result
        bad = np.sum(y*signs<0)
        print(name, bad, f'{np.min(r*signs)/BIAS:.7f}',f'{np.min(h*signs):.6f}',
              f'{np.max(abs(y-LEVEL*signs)):.6g}')
        return bad
    print('step/control, wrong writes, min signed read/B, voltage, max level error rad')
    rows = []
    for step in (1/16,1/8,1/4):
        data = run(noise,start,step)
        assert report(step,data)==0 and np.min(signs*data[1])>10
        rows.append(data)
        if step!=1/4:
            noise,phi = noise[::2]@phi.T+noise[1::2],phi@phi
    assert report('no-gravity',run(noise,start,.25,0))>0
    assert report('100x-amplitude',run(noise*100,start*100,.25))>0
    print('Step pair, maximum absolute changes in read rad, voltage, write rad')
    for j in (1,0):
        print((1/16)*2**j,(1/8)*2**j,
              *(f'{np.max(abs(a-b)):.4g}' for a,b in zip(rows[j],rows[j+1])))
    assert np.max(abs(rows[0][2]-rows[1][2]))<1.e-6
    print('A B U V then five differential samples in microradians, step 1/16')
    for word,row in zip(initial(False),rows[0][0]):
        print(*(int(i) for i in word[[2,4,1,5]]),*(f'{r*1e6:.6f}' for r in row))


if __name__=='__main__':
    main()
