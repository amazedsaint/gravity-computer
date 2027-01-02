"""Cross-check the balanced half adder and companion fork by force integration."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erf

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.balanced import (HALF_ADDER, FORK, BIAS, K, G, LEVEL, TIME,
                                       MASS, initial, simulate, torque)


def integrate(bits, rows, zeta, duration=34., rtol=1.e-10):
    """Direct 72-body (or 56-body) accelerations with reciprocal loads.

    Integrate heat as an extra state. Audit the energy identity independently
    via commanded work and the change in the full gravitational potential.
    """
    batch,n = bits.shape
    centers = np.repeat(.25*np.arange(n),8)
    tips = np.arange(8*n)%8
    mask = centers[:,None]==centers[None,:]
    masses = np.tile([.45,.05],4*n)
    strength = G*np.outer(masses,masses)/K
    cmd = np.where(bits,LEVEL,-LEVEL)
    state = np.zeros((batch,2*n+1))

    def field(theta):
        phi = np.repeat(theta,8,axis=1)+tips*np.pi/4
        x = .1*np.sin(phi)
        y = .1*np.cos(phi)
        X = x+centers
        dx,dy = X[:,None,:]-X[:,:,None],y[:,None,:]-y[:,:,None]
        r2 = dx*dx+dy*dy
        r2[:,mask] = np.inf
        inv = strength/np.sqrt(r2)
        forces = inv/r2
        per_tip = y*(forces*dx).sum(-1)-x*(forces*dy).sum(-1)
        return per_tip.reshape(batch,n,8).sum(-1),-.5*inv.sum((1,2))

    def rhs(_,v):
        data = v.reshape(state.shape)
        speed = data[:,n:2*n]
        angle = data[:,:n]
        acc = cmd-angle-2*zeta*speed+field(angle)[0]
        heat = (2*zeta*speed**2).sum(-1,keepdims=True)
        return np.hstack((speed,acc,heat)).ravel()

    work = np.zeros(batch)
    potential = field(state[:,:n])[1]
    def phase():
        start = state[:,:n].copy()
        result = solve_ivp(rhs,(0.,duration),state.ravel(),method='DOP853',
                           atol=1.e-5*rtol,rtol=rtol)
        if not result.success:
            raise ArithmeticError(result.message)
        state[:] = result.y[:,-1].reshape(state.shape)
        work[:] += (cmd*(state[:,:n]-start)).sum(-1)

    phase()
    reads,writes = [],[]
    for row in rows:
        sites = list(row)
        cmd[:,sites] = BIAS
        phase()
        reads.append(state[:,sites].copy())
        y = erf(np.sqrt(2)*1000*np.tan(2*reads[-1]))
        cmd[:,sites] = LEVEL*np.tanh(500*y)*list(row.values())
        phase()
        writes.append(state[:,sites].copy())
    change = field(state[:,:n])[1]-potential+.5*(state[:,:2*n]**2).sum(-1)
    heat = state[:,-1]
    return (np.hstack(reads),np.hstack(writes), K*work, K*heat,
            K*change, K*np.max(abs(work-heat-change)))


def audit(half):
    bits = initial(half)
    rows = HALF_ADDER if half else FORK
    logic = bits.copy()
    targets = []
    for row in rows:
        sites = np.array(list(row))
        logic[:,sites] = (logic[:,sites-1]&logic[:,sites+1]) ^ (np.array(list(row.values()))>0)
        targets.append(logic[:,sites])
    if half:
        a,b = bits[:,3],bits[:,5]
        np.testing.assert_array_equal(targets[-1], np.column_stack([a&b,a^b,a^b,a&b]))
    sign = np.where(np.hstack(targets),1.,-1.)
    sense_sign = sign*np.concatenate([list(row.values()) for row in rows])
    print("Loaded half adder" if half else "Fork with independent companions",sign.size,"writes")
    print("Model, minimum signed sample / B, maximum write error rad, wrong writes")
    def report(name,x,y):
        low,high = (x*sense_sign).min()/BIAS,abs(y-sign*LEVEL).max()
        wrong = np.count_nonzero(sign*y<=0)
        print(name,f'{low:.8f}',f'{high:.9g}',wrong)
        return low, high, wrong
    ref = integrate(bits,rows,1.)
    reads,writes,work,heat,change,error = ref
    report("DOP853",reads,writes)
    print("Maximum energy residual J",f'{error:.4g}')
    assert error<1.e-12
    if half:
        print("Inputs, last four angles (C S S C), actuator work, heat, energy increase (uJ)")
        for i in range(4):
            print(f'{i:02b}',*(f'{a:.8f}' for a in writes[i,-4:]),
                  *(f'{v[i]*1.e6:.6f}' for v in (work,heat,change)))
    for step in (1.,.5,.25):
        x,y = simulate(bits,rows,step=step)
        report(f"Midpoint {step}",x,y)
        print("Max difference from DOP853 in sample and write (rad)",
              f"{abs(x-reads).max():.4g}",f"{abs(y-writes).max():.4g}")
        assert abs(x-reads).max()<2.e-9 and abs(y-writes).max()<2.e-9
    alt = 1+.04*(-1.)**np.arange(bits.shape[1])
    x,y,*_ = integrate(bits,rows,alt,rtol=1.e-9)
    low,high,wrong = report("Alternating damping",x,y)
    assert low>.77 and high<.00031 and wrong==0
    for name,kw in [('No gravity',dict(coupling=0.)),('Equal tips',dict(mass=np.full(8,.25))),
                    ('Brief wait',dict(duration=2.,step=.1))]:
        x,y = simulate(bits,rows,**kw)
        assert report(name,x,y)[2]>0


def contrast():
    for d in (.25,.26,.30,.40,.50):
        terms = [u*v*torque([0.,LEVEL],mass=np.stack([np.roll(MASS,i),np.roll(MASS,j)]),
                            pitch=d)[0] for i,u in enumerate([1,-1]) for j,v in enumerate([1,-1])]
        print("Pitch, nominal and triple-odd torque (pN m)",d,
              f"{terms[0]*1e12:.8f}",f"{np.mean(terms)*1e12:.8f}")
    for phi in (.2,LEVEL):
        print('Equal source tips at angle, pN m',f'{phi:.8f}',
              f'{torque([0.,phi],mass=np.stack([MASS,np.full(8,.25)]))[0]*1e12:.8f}')


if __name__ == '__main__':
    print("Mechanical unit (s), tick (min), preparation and four ticks (h)",
          *(f'{x:.6f}' for x in (TIME,68*TIME/60,306*TIME/3600)))
    contrast()
    audit(True)
    audit(False)
