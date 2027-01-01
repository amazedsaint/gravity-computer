"""End-to-end ripple carry with finite-width traveling fields and no digitization."""
import sys
from pathlib import Path
from math import sqrt
import numpy as np

from pulses import Case, grid, exact_signal, evolve, three_stages, TWO
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.parametric import route_adder


def circuit(case,width=1,n=1024,steps=32,stages=None,cache=True,pairs=None,probe=None):
    """Simulate every pair of width-bit integers for one physical setting."""
    t,k=grid(n,2)
    profile=np.exp(-abs(t)**case.order)
    norm=np.linalg.norm(profile)
    if stages is None:
        stages=three_stages()
    def sign(i,j):
        return 1.-2*((i>>j)&1)
    x,y=np.indices((2**width,)*2).reshape(2,-1)
    if pairs is not None:
        x,y=np.array(pairs,dtype=int).T
        if min(x.min(),y.min())<0 or max(x.max(),y.max())>=2**width:
            raise ValueError("word out of range")
    def wire(v):
        return v[:,None]*profile,v
    zero=wire(np.ones_like(x))
    one=wire(-np.ones_like(x))
    errors=[]
    weakest=[]
    def observe(s,truth):
        err=np.linalg.norm(s-truth[:,None]*profile,axis=-1)/norm
        signed=np.sum(s.real*profile,axis=-1)*truth/norm**2
        if probe is not None and len(errors)+1==78:
            probe["error"]=err
            probe["fields"]=s*truth[:,None]
            probe["t"]=t
        errors.append(err)
        weakest.append(signed)
    def mixer(u,v):
        # The simulator only propagates the waveforms. A parallel exact bit
        # calculation scores the error on each internal wire after propagation.
        s=-(u[0]+v[0]+profile)/sqrt(3)
        # Cache only bit-identical incoming envelopes at this particular gate.
        # No field fitting, rounding or logic labels enter the grouping.
        if cache:
            lookup={}
            rows=[]
            inverse=[]
            for sample in s:
                key=sample.tobytes()
                if key not in lookup:
                    lookup[key]=len(rows)
                    rows.append(sample)
                inverse.append(lookup[key])
            s=np.stack(rows)
        for amp,z,atten in stages:
            b=amp*profile
            if case.loss==case.dispersion==case.walk==case.mismatch==0:
                s=exact_signal(s,b,z)*atten
            else:
                s,_=evolve(s,np.broadcast_to(b,s.shape),k,case,z,steps)
                s*=atten
        if cache:
            s=s[inverse]
        target=np.where((u[1]<0)&(v[1]<0),1.,-1.)
        observe(s,target)
        return (s,target),(s.copy(),target)
    words=lambda a: [wire(sign(a,j)) for j in range(width)]
    result=route_adder(words(x),words(y),mixer,zero,one)
    assert len(errors)==result.gates==width*21
    for j,(s,target) in enumerate(result.fields):
        assert np.array_equal(sign(x+y,j),target)
        observe(s,target)
    out=np.array(errors[-width-1:]).max(axis=0)
    peak=np.array(errors).max(axis=0)
    assert np.all(np.isfinite(peak))
    return dict(rows=len(x),passed=int(np.sum(peak<=.064)),
                final=int(np.sum(out<=.064)),worst=float(peak.max()),
                final_worst=float(out.max()),margin=float(np.min(weakest)))


if __name__=="__main__":
    if "--full" in sys.argv:
        print("Order, samples, steps, 4-bit cases, every wire pass, final pass, all-wire and final errors, margin")
        for order in (64,96):
            case=Case(order=order,walk=.005,dispersion=.0001,loss=.02,mismatch=.03)
            for n,steps in ((1024,24),(2048,48)):
                r=circuit(case,4,n,steps)
                print(order,n,steps,r["rows"],r["passed"],r["final"],
                      *(f"{r[k]:.9g}" for k in ("worst","final_worst","margin")),flush=True)
        sys.exit()
    settings={
        "ideal":Case(),
        "gentle":Case(walk=.005,dispersion=.0001,loss=.02,mismatch=.03),
        "combined":Case(walk=.01,dispersion=.0002,loss=.05,mismatch=.05)}
    print("Stages, setting, bits, samples, steps, rows, all wires pass, final pass, worst error, final error, minimum signed projection")
    reference=circuit(settings["gentle"],1,256,12,cache=False)
    assert reference==circuit(settings["gentle"],1,256,12)
    for count,design in ((2,TWO),(3,three_stages())):
        for name,case in settings.items():
            configs=[(1,1024,32)]
            if name=="ideal":
                configs=[(1,1024,0),(4,1024,0),(4,2048,0)]
            if count==3 and name!="ideal":
                configs.extend([(1,2048,64),(2,1024,32)])
            for width,n,steps in configs:
                r=circuit(case,width,n,steps,design)
                print(count,name,width,n,steps,r["rows"],r["passed"],r["final"],
                      *(f"{r[k]:.8f}" for k in ("worst","final_worst","margin")),flush=True)
                assert r["margin"]>0
