"""Exact slice geometry, finite-flight quadrature and 16 interacting envelopes."""
from pathlib import Path
import sys
import numpy as np
from scipy.spatial.distance import cdist
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.budget import ROLLS, evolve, transfer_bound, from_energy
from gravity_computer.handoff import layout,shell,VERTICES
from itertools import combinations,permutations
from math import gcd,lcm
from fractions import Fraction as F


def cross(a,b):
    x,y,z=a
    u,v,w=b
    return (y*w-z*v,z*u-x*w,x*v-y*u)
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))
def sq(a):
    return dot(a,a)
def key(v):
    g = gcd(*v)
    if not g: return None
    if next(x for x in v if x)<0:g=-g
    return tuple(x//g for x in v)


def geometry(standard):
    twists = ROLLS[standard]
    poles,gap = shell(twists)
    assert not poles
    frames,cells = layout(twists)
    d = lcm(*(x.denominator for f in frames for x in f[:,2]))
    n = [tuple(int(x*d) for x in f[:,2]) for f in frames]
    triples = []
    for ids in cells:
        for row in VERTICES:
            for i in row:
                triples.append([tuple(x-y for x,y in zip(n[ids[i]],n[ids[j]]))
                                for j in row if i!=j])
    lines = {key(v) for tri in triples for v in tri}
    planes = {key(cross(a,b)) for a,b in combinations(lines,2)}
    assert min(sq(v) for tri in triples for v in tri)*25==32*d*d
    # Fourth powers of inverse constants. Tangent planes are handled by translation.
    threshold = F(1,16)**4 if standard else F(2,5)**4
    good = set()
    for w in planes:
        scale = sq(w)*d**4
        factors = [max(sq(a)*dot(w,b)**2 for a,b in permutations(tri,2))
                   for tri in triples]
        if all(t==0 or t>=threshold*scale for t in factors):
            good.add(w)
    for w in lines:
        for tri in triples:
            assert any(key(cross(w,b)) in good and
                       sq(a)*sq(cross(w,b))>=threshold*sq(w)*d**4
                       for a,b in permutations(tri,2))
    print("fork standard lines planes retained gap",standard,len(lines),len(planes),len(good),gap)


def leading(order, beta, flight=3.):
    """Two successive retarded sources. Integrate the 3D Gaussian product exactly."""
    frames,cells = layout(ROLLS[0])
    n = np.array([f[:,2] for f in frames],float)
    x,w = np.polynomial.legendre.leggauss(order)
    length = flight+4
    t = (x+1)*length/2
    # Child event at t from the start. Parent event lies in [0,t].
    a = (t[:,None]*(x+1)/2-2).reshape(-1,1)
    b = np.repeat(t-2-flight,order)[:,None]
    weights = (length/4*w[:,None]*t[:,None]*w).ravel()
    out = []
    for cell,ids in enumerate(cells[1:]):
        link = n[ids[1]]
        for j in [0,1]:
            ray = n[ids[3+2*j]]
            shifts = [(ray-n[ids[k]])*b for k in (0,2+2*j)]
            shifts += [(ray-link)*b+(link-n[k])*a for k in (0,1,2+2*cell)]
            m = np.mean(shifts,axis=0)
            q = weights*np.exp(-.5*sum(np.sum((r-m)**2,axis=1) for r in shifts))
            gram = np.exp(-1.25*cdist(m,m,'sqeuclidean'))
            out.append((beta*4913/1800)**2*np.sqrt(q@gram@q/5**1.5))
    return np.array(out)


def run():
    for standard in [False,True]:
        geometry(standard)
    for p in [F(1,280),F(1,1792)]:
        u,v = F(16,3)*p,F(80,9)*p
        b = u/(1-v-2*u*u-2*u*u/(1-v))
        print("exact strength link terminal",p,b,u*b/(1-v))
        assert b<F(1,50) and u*b/(1-v)<F(1,2500)
    print("per slot 4.77e18 J 900 Hz W=1e9",from_energy(4.77e18,900,1e9))
    beta = .0005
    print("Gaussian model",transfer_bound(beta*np.pi**1.5))
    for order in [16,24,32]:
        z = leading(order,beta)
        print("ordered Gaussian integrals",order,*("%.9g"%q for q in z))
    print("case mesh steps side beta links(2) terminals(4) maximum action drift")
    for label,n,s,side,h,kw in [
            ('mesh',20,28,16,beta,{}),('mesh',24,28,16,beta,{}),
            ('mesh',32,28,16,beta,{}),('mesh',40,28,16,beta,{}),
            ('step',32,56,16,beta,{}),('box',40,28,20,beta,{}),
            ('zero',16,14,16,beta,dict(seed=0.)),
            ('turn',32,28,16,beta,dict(standard=True)),
            ('phase',24,56,16,beta,dict(phase_rate=2.)),
            ('strong',32,28,16,.03,{}),
            ('strong',32,56,16,.03,{}),
            ('unloaded',32,56,16,.03,dict(load=False)),
            ('no-exchange',32,56,16,.03,dict(exchange=False))]:
        f,drift = evolve(h,nodes=n,steps=s,side=side,**kw)
        r = np.sqrt(f[[3,5,8,10,13,15]])
        print(label,n,s,side,h,*('%.9g'%q for q in r),'%.2g'%drift,flush=True)
        assert drift<1e-6
        if label=='zero':
            assert not r.any()
        if label=='mesh' and n==40:
            assert max(abs(r[2:]/z-1))<.005
        if label=='strong' and s==56:
            loaded = f
        if label=='unloaded':
            assert not r[2:].any()
            print("change in link action under loading",*(loaded[[3,5]]-f[[3,5]]))


if __name__=='__main__':
    run()
