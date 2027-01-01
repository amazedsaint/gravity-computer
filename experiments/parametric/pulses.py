"""Two coupled optical envelopes with fixed time, carrier and splitter. NumPy only."""
from dataclasses import dataclass, replace
from itertools import product
from math import acosh, cosh, isfinite, sinh, sqrt, tanh

import numpy as np


@dataclass(frozen=True)
class Case:
    order: int = 64
    walk: float = 0.
    dispersion: float = 0.
    loss: float = 0.
    mismatch: float = 0.

    def __post_init__(self):
        if (type(self.order) is not int or not 2 <= self.order <= 128
                or not all(map(isfinite,(self.walk,self.dispersion,self.loss,self.mismatch)))
                or self.loss < 0):
            raise ValueError("invalid pulse or propagation coefficients")


def nonlinear(s, b, h):
    """One simultaneous RK4 step of the lossless local quadratic interaction."""
    u, v = b*s.conj(), -s*s
    a, c = s + .5*h*u, b + .5*h*v
    j, k = c*a.conj(), -a*a
    a, c = s + .5*h*j, b + .5*h*k
    l, m = c*a.conj(), -a*a
    a, c = s + h*l, b + h*m
    return s+(h/6)*(u+2*(j+l)+c*a.conj()), b+(h/6)*(v+2*(k+m)-a*a)


def exact_signal(s, b, length):
    """Real, zero-linear-term solution, used only as a check."""
    r = np.hypot(s,b)
    q = np.divide(b,r,out=np.zeros_like(r),where=(r>0))
    return s/(np.cosh(r*length)-q*np.sinh(r*length))


def energy(s, b):
    return np.sum(abs(s)**2+abs(b)**2,axis=-1)


def evolve(s, b, k, case, length, steps):
    """Periodic Fourier linear evolution in a frame comoving with the signal.

    The outgoing pump is expressed in the frame rotating with the mismatch.
    Adjacent half steps fuse. The common power loss is exp(-loss*length).
    """
    if type(steps) is not int or steps < 1 or not isfinite(length) or length <= 0:
        raise ValueError("positive step count and propagation distance required")
    h = length/steps
    linear = any((case.walk, case.dispersion, case.loss, case.mismatch))
    if linear:
        ds = -.5*case.loss + .5j*case.dispersion*k*k
        db = -.5*case.loss + 1j*(case.dispersion*k*k - case.walk*k - case.mismatch)
        hs, hb = np.exp(.5*h*ds), np.exp(.5*h*db)
        fs, fb = hs*hs, hb*hb
        def apply(x, multiplier):
            return np.fft.ifft(np.fft.fft(x,axis=-1)*multiplier,axis=-1)
        s, b = apply(s,hs), apply(b,hb)
    for i in range(steps):
        s, b = nonlinear(s,b,h)
        if linear:
            s = apply(s,hs if i==steps-1 else fs)
            b = apply(b,hb if i==steps-1 else fb)
    return s, b


def grid(n, half):
    if type(n) is not int or n<16 or n%2 or not isfinite(half) or half <= 1:
        raise ValueError("expected an even grid and a window containing the pulse")
    t = np.arange(-n//2,n//2)*(2*half/n)
    return t, 2*np.pi*np.fft.fftfreq(n,2*half/n)


def control_checks():
    t,k = grid(512,2)
    s = np.zeros_like(t,complex)
    b = np.exp(1j*(4*np.pi*t+.25))
    c = Case(walk=.13,dispersion=.002,loss=.12,mismatch=.17)
    so,bo = evolve(s,b,k,c,.65,20)
    phase = .65*(c.dispersion*(4*np.pi)**2 - c.walk*4*np.pi - c.mismatch)
    assert np.max(abs(so)) == 0
    assert np.max(abs(bo-b*np.exp(-.5*c.loss*.65+1j*phase))) < 1e-12
    # Single Fourier pair closes under b conjugate(s) and s². Set the linear
    # phases of pump and signal in ratio two so the real solution still applies.
    u = 3*np.pi
    c = Case(walk=.02,dispersion=.0008)
    c = replace(c,mismatch=3*c.dispersion*u*u-2*c.walk*u)
    so,bo = evolve(.6*np.exp(1j*u*t),2.75*np.exp(2j*u*t),k,c,.65,96)
    expected = exact_signal(.6,2.75,.65)*np.exp(1j*(u*t+.5*c.dispersion*u*u*.65))
    assert np.max(abs(so-expected)) < 1e-7


def nand(a,b):
    return 1 if a==b==-1 else -1


# Each triple fixes the incoming harmonic amplitude, length and signal
# transmission. The final transmission includes the balanced splitter.
TWO = ((2.75,.65,.22),(1.33,1.21,1/sqrt(2)))


def three_stages():
    """Solve the stationary condition independently in v = asinh(lambda)."""
    v = .5
    for _ in range(8):
        f = 1-sinh(v)**2-2*v*tanh(v)
        df = -sinh(2*v)-2*tanh(v)-2*v/cosh(v)**2
        v -= f/df
    assert v > 0 and abs(1-sinh(v)**2-2*v*tanh(v)) < 1e-14
    a = sqrt(2)/3
    return ((0.,sqrt(3)*acosh(sqrt(1.5)),1.),
            (a*sinh(v),2*v/(a*cosh(v)),1.),
            (4/3,acosh(3)/sqrt(2),1/sqrt(2)))


def experiment(case,n=1024,steps=32,half=2,stages=TWO):
    t,k = grid(n,half)
    target = np.exp(-abs(t)**case.order)
    norm2 = np.sum(target**2)
    residuals = []
    def gate(x, y):
        # One row of a unitary three-mode combiner. No gain, delay or phase adjustment.
        s = -(x+y+target)/sqrt(3)
        for amplitude,length,factor in stages:
            b = np.broadcast_to(amplitude*target,s.shape)
            initial = energy(s,b)
            s,b = evolve(s,b,k,case,length,steps)
            expected = initial*np.exp(-case.loss*length)
            # A blocked, exactly cancelled seed may meet a blank harmonic.
            actual = energy(s,b)
            assert np.all(actual[expected==0] == 0.)
            active = expected>0
            residuals.append(float(np.max(abs(actual[active]/expected[active]-1),initial=0.)))
            s = s*factor
        # The balanced splitter has identical outputs. A single array suffices.
        return s

    # Reuse equivalent runs. A fresh gate and pumps act on every distinct
    # pair of parent and partner. Both branches have the same parameters.
    signs = (1,-1)
    pairs = list(product(signs,repeat=2))
    x,y = np.array(pairs).T
    p = gate(x[:,None]*target,y[:,None]*target)
    partner = np.array(signs)[:,None]*target
    child = gate(p[:,None,:],partner)
    blocked = gate(np.zeros_like(partner),partner)

    def score(arr,truth):
        delta = arr - truth[...,None]*target
        error = np.sqrt(np.sum(abs(delta)**2,axis=-1)/norm2)
        signed = truth*np.sum(arr.real*target,axis=-1)/norm2
        return error, signed

    truth = np.array([nand(a,b) for a,b in pairs])
    labels = np.array([[nand(a,b) for b in signs] for a in truth])
    pe,ps = score(p,truth)
    ce,cs = score(child,labels)
    be,_ = score(blocked,labels)
    # Ideal replacements have exactly the same table as the four parent runs.
    direct = np.array([[p[pairs.index((a,b))] for b in signs] for a in truth])
    de,_ = score(direct,labels)
    rows = list(product(range(4),range(2),range(2)))
    def pairs_pass(errors):
        return sum(int(max(errors[i,j],errors[i,l])<=.064) for i,j,l in rows)
    ok = sum(int(max(pe[i],ce[i,j],ce[i,l])<=.064) for i,j,l in rows)
    good_sign = sum(int(min(ps[i],cs[i,j],cs[i,l])>0) for i,j,l in rows)
    all_fields = np.vstack((p,child.reshape(-1,n),blocked))
    if not np.isfinite(all_fields).all():
        raise ArithmeticError("nonfinite waveform")
    assert np.max(abs(blocked[1])) == 0
    tail = np.abs(t)>half*.9
    edge = np.sqrt(np.max(np.sum(abs(all_fields[:,tail])**2,axis=-1))/norm2)
    metrics = dict(parent=float(pe.max()),child=float(ce.max()),signs=good_sign,
                   passed=ok,direct=pairs_pass(de),blocked=pairs_pass(be),
                   margin=float(min(ps.min(),cs.min())),power=max(residuals),edge=float(edge))
    metrics["peak"] = float(np.max(abs(child-labels[...,None]*target)))
    return metrics,all_fields,target


def relative_difference(a, b, p):
    return float(np.max(np.sqrt(np.sum(abs(a-b)**2,axis=-1)/np.sum(p**2))))


def exact_fork(p,stages=TWO):
    def gate(x,y):
        u = -(x+y+p)/sqrt(3)
        for amplitude,length,factor in stages:
            u = factor*exact_signal(u,amplitude*p,length)
        return u
    parents = [gate(a*p,b*p) for a,b in product((1,-1),repeat=2)]
    children = [gate(v,c*p) for v in parents for c in (1,-1)]
    blocked = [gate(0,c*p) for c in (1,-1)]
    return np.array(parents+children+blocked)


def main():
    control_checks()
    positive = Case(walk=.005,dispersion=.0001,loss=.02,mismatch=.03)
    combined = Case(walk=.01,dispersion=.0002,loss=.05,mismatch=.05)
    cases = {
        "gaussian": Case(order=2),
        "order16": Case(order=16),
        "order32": Case(order=32),
        "order64": Case(),
        "gentle": positive,
        "combined": combined,
    }
    for key,high in (("walk",.025),("dispersion",.0006),("loss",.08),("mismatch",.10)):
        cases[key] = replace(Case(),**{key:getattr(combined,key)})
        cases[key+"2"] = replace(Case(),**{key:high})

    report(cases,TWO)
    print()
    stages = three_stages()
    print("Three-stage switch. Harmonic amplitude, length and outgoing signal fraction")
    for amplitude,length,factor in stages:
        print(f"{amplitude:.15g} {length:.15g} {factor:.15g}")
    report(cases,stages)


def report(cases,stages):
    three = len(stages)==3
    print("Fixed time, carrier and gain. N=1024. Each stage uses 32 propagation steps.")
    if three:
        print("Gaussian [-8,8). Dispersion2 [-4,4) at N=2048. All other windows [-2,2).")
    else:
        print("Gaussian time window [-8,8). All other windows [-2,2).")
    print("case             m      w       d   alpha     mu   parent    child     peak   margin  sign pass direct blocked")
    saved = {}
    for name,case in cases.items():
        # Strong dispersion produces longer tails for the three-stage path.
        wide = three and name=="dispersion2"
        n,half = (2048,4) if wide else (1024,8 if name=="gaussian" else 2)
        m,arr,p = experiment(case,n=n,half=half,stages=stages)
        saved[name] = m,arr,p
        print(f"{name:14} {case.order:3d} {case.walk:6g} {case.dispersion:7g} "
              f"{case.loss:7g} {case.mismatch:6g} "
              f"{m['parent']:8.6f} {m['child']:8.6f} {m['peak']:8.6f} {m['margin']:8.6f} "
              f"{m['signs']:5d} {m['passed']:4d} {m['direct']:6d} {m['blocked']:7d}")
        assert m["power"] < 1e-7 and m["edge"] < 1e-6
        assert m["signs"] == 16
        if name in ("gaussian","order16","order32","order64"):
            assert relative_difference(arr,exact_fork(p,stages),p) < 1e-7
        if three:
            controls = {"gaussian":(1,1,4),"loss2":(1,1,4),"dispersion2":(9,13,0)}
            assert (m["passed"],m["direct"],m["blocked"]) == controls.get(name,(16,16,4))
        elif name in ("order64","gentle","walk","dispersion","loss","mismatch"):
            assert m["passed"]==m["direct"]==16 and m["blocked"]==4
        else:
            assert m["passed"] < 16
    assert saved["combined"][0]["direct"] == 16
    assert saved["combined"][0]["passed"] == (16 if three else 7)
    print("Maximum relative stage energy residual %.3g" % max(x[0]["power"] for x in saved.values()))
    print("Maximum relative L2 tail on the outer tenth of the window %.3g" %
          max(x[0]["edge"] for x in saved.values()))
    print("Refinement. Entries compare complex fields on shared samples, normalized to the target.")
    print("case          N to 2048  steps to 64  steps to 128  double window  refined child")
    for name in (("gentle","combined") if three else ("gentle","combined","dispersion2")):
        m,arr,p = saved[name]
        def rerun(n,steps,half=2):
            q,field,_ = experiment(cases[name],n=n,steps=steps,half=half,stages=stages)
            for key in ("passed","signs","direct","blocked"):
                assert q[key]==m[key]
            return q,field
        _,fine = rerun(2048,32)
        _,short = rerun(1024,64)
        q,shorter = rerun(1024,128)
        _,wide = rerun(2048,32,4)
        dt = relative_difference(arr,fine[:,::2],p)
        dz = relative_difference(arr,short,p)
        dz2 = relative_difference(short,shorter,p)
        dw = relative_difference(arr,wide[:,512:1536],p)
        assert dt < 1e-7 and dz < 3e-5 and dz2 < .4*dz and dw < 1e-6
        print(f"{name:12} {dt:10.3g} {dz:12.3g} {dz2:13.3g} {dw:14.3g} {q['child']:14.8f}")
    if three:
        m,arr,p = saved["dispersion2"]
        q,wide,_ = experiment(cases["dispersion2"],n=4096,half=8,stages=stages)
        dw = relative_difference(arr,wide[:,1024:3072],p)
        assert dw < 1e-6 and q["edge"] < 1e-6
        assert all(m[key]==q[key] for key in ("passed","signs","direct","blocked"))
        print(f"Dispersion2 double window at N=4096 {dw:.3g}")
    print("Linear mode, phase-matched Fourier pair, real exact profiles and fork controls passed.")


if __name__=="__main__":
    main()
