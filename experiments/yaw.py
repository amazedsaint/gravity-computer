"""Check moving-frame fork in absolute coordinates with independent pair sums."""
import sys
from pathlib import Path
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erf
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.yaw import fork, target, BIAS, LEVEL, K, TIME


def absolute(subtract, tol):
    """Absolute angular momenta. Use ideal sampled optical voltage under hold.

    Gravity evaluated from Cartesian displacements on 56 tips plus seven bobs.
    Dissipation is integrated separately from work and stored energies.
    """
    words = np.array(list(product([False,True],repeat=4)))
    bits = np.ones((16,7),bool)
    bits[:,[2,4,1,5]] = words
    hubs = np.repeat(np.arange(7),8)
    offset = .25*np.r_[hubs,np.arange(7)]
    dz2 = np.r_[np.zeros(56),np.full(7,.25**2)]
    masses = np.r_[np.tile([.45,.05],28),np.full(7,2.)]
    strengths = (6.67430e-11/1.e-5)*np.outer(masses[:56],masses)
    same = hubs[:,None]==hubs
    cmd = np.where(bits,np.pi/8,-np.pi/8)
    inertia = 10/.023
    aux = 7*.002/.023
    y = np.zeros((16,19))
    work = np.zeros(16)

    def grav(q):
        angle = q[:,hubs]+np.arange(56)%8*np.pi/4
        x,t = .1*np.sin(angle),.1*np.cos(angle)
        X = np.pad(x,((0,0),(0,7)))+offset
        Y = np.pad(t,((0,0),(0,7)))
        dx = X[:,None,:]-X[:,:56,None]
        dy = Y[:,None,:]-Y[:,:56,None]
        dist = dx*dx+dy*dy+dz2
        dist[:,:,:56][:,same] = np.inf
        inv = strengths/np.sqrt(dist)
        force = inv/dist
        tau = t*(force*dx).sum(axis=2)-x*(force*dy).sum(axis=2)
        potential = -.5*inv[:,:,:56].sum(axis=(1,2))-inv[:,:,56:].sum(axis=(1,2))
        return tau.reshape(16,7,8).sum(axis=2),potential

    def mech(y):
        q = y[:,:7]-y[:,8:9]
        r = y[:,7]-y[:,8]
        kin = (y[:,9:16]**2).sum(axis=1)+aux*y[:,16]**2+inertia*y[:,17]**2
        pot = (q*q).sum(axis=1)+aux*r*r+.01*inertia*y[:,8]**2
        return .5*(kin+pot)+grav(q)[1]

    def rhs(_,flat):
        a = flat.reshape(16,19)
        out = np.empty_like(a)
        out[:,:9] = a[:,9:18]
        q = a[:,:8]-a[:,8:9]
        speed = a[:,9:17]-a[:,17:18]
        internal = -q-2*speed
        internal[:,:7] += cmd
        out[:,9:17] = internal
        out[:,9:16] += grav(q[:,:7])[0]
        # The orbital gravity torque on the hub constraints is opposite
        # to the sum of gravitational spin torques by rotational symmetry.
        out[:,17] = (-(out[:,9:16].sum(axis=1)+aux*internal[:,7])/inertia
                     -.05*a[:,17]-.01*a[:,8])
        out[:,18] = (2*(speed[:,:7]**2).sum(axis=1)+2*aux*speed[:,7]**2
                     +.05*inertia*a[:,17]**2)
        return out.ravel()

    def relative():
        return y[:,:7]-y[:,8:9]

    def phase():
        before = relative()
        sol = solve_ivp(rhs,(0.,34.),y.ravel(),rtol=tol,atol=tol*1e-5,method='DOP853')
        assert sol.success
        y[:] = sol.y[:,-1].reshape(16,19)
        work[:] += np.sum(cmd*(relative()-before),axis=1)

    zero = mech(y)
    phase()
    samples,writes,references = [],[],[]
    for sites in ([3],[2,4],[1,5]):
        cmd[:,sites] = 9.723e-6
        phase()
        r = (y[:,7]-y[:,8])[:,None]
        x = relative()[:,sites]-(r if subtract else 0.)
        samples.append(x)
        references.append(np.broadcast_to(r,x.shape))
        cmd[:,sites] = (np.pi/8)*np.tanh(500*erf(1000*np.sqrt(2)*np.tan(2*x)))
        phase()
        writes.append(relative()[:,sites])
    cmd[:] = 0.
    phase()
    stored = K*(mech(y)-zero)
    heat = K*y[:,18]
    print('work uJ, heat uJ, residual stored nJ, max balance defect J',
          *(f'{a.min():.7g}..{a.max():.7g}' for a in (K*work*1e6,heat*1e6,stored*1e9)),
          f'{abs(K*work-heat-stored).max():.3e}')
    assert abs(K*work-heat-stored).max()<1e-12
    return np.hstack(samples),np.hstack(writes),np.hstack(references)


def main():
    print('16 words, five writes per fork, measured sample before the write')
    print('method, writes, min signed sample/B, wrong writes, peak read reference and clear (urad)')
    def report(name,data,cycles=1):
        x,y,r = data[:3]
        signs = target(cycles)
        bad = np.count_nonzero(y*signs<=0.)
        assert np.isfinite(x).all() and np.isfinite(y).all()
        print(name,x.size,f'{(x*signs).min()/BIAS:.6f}',bad,
              f'{abs(r).max()*1e6:.5f}',f'{abs(data[4]).max()*1e6:.5f}' if len(data)>3 else '-')
        return bad
    for subtract in (True,False):
        reference = absolute(subtract,1e-10)
        bad = report('absolute differential' if subtract else 'absolute frame',reference)
        assert bad==(0 if subtract else 10)
        errors = []
        for step in (1.,.5,.25,.125):
            data = fork(subtract=subtract,step=step)
            mistakes = report(f'midpoint h={step}',data)
            err = [abs(x-y).max() for x,y in zip(data,reference)]
            print('  peak discrepancy rad, sample, write, bob',*(f'{v:.3e}' for v in err))
            errors.append(err[2])
        assert mistakes==bad and errors[-1]<errors[0]/30
        if subtract:
            print('A B U V then five signed differential samples/B and bob angles in urad')
            for w,x,r in zip(product(range(2),repeat=4),reference[0],reference[2]):
                print(*w,*(f'{v:.6f}' for v in x/BIAS),*(f'{v:.4f}' for v in r*1e6))
    for label,opts in [('no gravity',dict(coupling=0)),('slow bob',dict(ratio=.6)),
                      ('fast bob',dict(ratio=1.1)),('slow by 10%',dict(ratio=.9)),
                      ('retuned',dict(ratio=.9999)),('repeat',dict(cycles=4))]:
        data = fork(step=.25,**opts)
        bad = report(label,data,opts.get('cycles',1))
        assert (bad>0)==(label in ('no gravity','slow bob'))
    print('phase s, sequence h, base period s',34*TIME,8*34*TIME/3600,2*np.pi*TIME/.1)
    print('base SI stiffness and drag',10*.01/TIME**2,10*.05/TIME)
    print('reference SI stiffness and drag',.002/TIME**2,.004/TIME)


if __name__=='__main__':
    main()
