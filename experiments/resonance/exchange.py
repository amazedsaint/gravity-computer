"""Recompute the signed vacuum vertices and test the conditional Hamiltonian."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
import numpy as np
import exchange_bounds as cert
from cubic_exact import contraction, frame
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.exchange import (CENTERS, VERTICES, V, POINT, SEED, STOP, aligned_pumps, tree, generator,
                                        criterion, linear, depleted)


def exact():
    v = np.array(CENTERS,dtype=object)*F(1,85)
    assert all(n@n==1 for n in v)
    axis = np.eye(3,dtype=object)
    screens = []
    for n in v:
        e = axis[0]-n[0]*(n+axis[2])/(1+n[2])
        assert e@e==1 and e@n==0
        screens.append(frame(n,e).T[:2])
    closed = set()
    gap = 9
    for i,j,k in product(range(6),repeat=3):
        if i>j or k in (i,j):
            continue
        a = v[i]+v[j]-v[k]
        if a@a==1:
            other, = [h for h,n in enumerate(v) if np.array_equal(a,n)]
            closed.add(tuple(sorted(((i,j),tuple(sorted((k,other)))))))
        else:
            gap = min(gap,abs(a@a-1))
    expected = {tuple(sorted((tuple(sorted(t[:2])),tuple(sorted(t[2:]))))) for t in VERTICES}
    assert closed==expected
    print('Nontrivial two-in two-out quartets, off-shell squared gap',sorted(closed),gap)
    assert gap>F(1,100)
    tables = []
    vals = []
    for index,vertex in enumerate(VERTICES):
        rows = np.array([(1,*v[i]) for i in vertex],dtype=object)
        rows[2:] *= -1
        assert not rows.sum(axis=0).any()
        frames = [screens[i] for i in vertex]
        a,b,c,d = v[list(vertex)]
        s,t,u = 4-(a+b)@(a+b),(a-c)@(a-c),(a-d)@(a-d)
        assert s==t+u and min(s,t,u)>0
        weights = [x**4/(4*s*t*u) for x in (s,t,u)]
        print(vertex,'invariants',s,t,u,'helicity moduli',*weights)
        table = {}
        for signs in product((1,-1),repeat=4):
            # Signs are physical helicities. Outgoing legs are tested conjugated.
            i,j,k,l = signs
            w = contraction(rows,frames,(i,j,-k,-l))
            mag = (0 if i+j!=k+l else weights[0] if i==j
                   else weights[1] if i!=k else weights[2])
            assert w.a**2+w.b**2==mag**2
            table[signs] = w
        z = table[(1,1,1,1)]
        assert (z.a,z.b)==cert.COEFFICIENTS[index]
        assert vertex[:2]==cert.EDGES[index][:2] and set(vertex[2:])==set(cert.EDGES[index][2:])
        assert abs(complex(z.a,z.b)-V[index])<1.e-14
        for omit in range(3):
            assert contraction(rows,frames,(1,1,-1,-1),omit)==z
        print('all positive',z)
        vals.append(z)
        tables.append(table)
    m,a,b = weights
    assert (m-b)**2>3*a*a and m>b and a==F(373248,382925)
    possible = 0
    for h in product((1,-1),repeat=6):
        f,g,l = [table[tuple(h[i] for i in idx)] for table,idx in zip(tables,VERTICES)]
        if f!=0 and g!=0:
            assert l!=0
            possible += 1
    assert possible==10
    print('10 joint pure helicity assignments, 10 exchanges. Sharp operator floor',float(a))
    # Estimate the operator minimum over random pump polarizations as a check.
    t = np.array([complex(w.a,w.b) for w in tables[2].values()]).reshape(2,2,2,2)
    rng = np.random.default_rng(17)
    pairs = rng.normal(size=(2,4096,2))+1j*rng.normal(size=(2,4096,2))
    x,y = pairs/np.linalg.norm(pairs,axis=-1,keepdims=True)
    def strength(x,y):
        matrix = np.einsum('ijkl,ni,nk->nlj',t,x,y.conj())
        return np.linalg.svd(matrix,compute_uv=False)[:,0].min()
    worst = strength(x,y)
    assert worst>=float(a) and abs(strength(np.eye(2),np.eye(2)[::-1])-float(a))<1e-12
    print('4096 random polarization pairs, minimum operator norm',f'{worst:.8f}')
    v1,v2,ex = vals
    loop = type(v1)(v1.a,-v1.b)*ex*v2
    assert loop.b<0
    print('Exact loop in h units',loop)
    # Normalize by |V1| and set H1=H2=r, S=1. Divide criterion by r^6.
    norm = F(4913,1800)
    def disc(r):
        return (2-r*r*(m/norm)**2)**3+27*r*r*(loop.a/norm**3)**2
    low,high = F(1),F(2)
    assert disc(low)>0>disc(high)
    for _ in range(40):
        mid = (low+high)/2
        if disc(mid)>0:
            low = mid
        else:
            high = mid
    print('Undepleted transition ratio (exact bracket)',low,high,f'{float(low):.10f}')


def modes():
    print('ratio, exchange, criterion, largest growth rate, magnitudes D R1 R2 at time 1/r')
    for r in (1.,1.1,1.2,1.5,2.):
        for enabled in (False,True):
            m = generator((1,r,r),exchange=enabled)
            z = linear(1/r,(1,r,r),exchange=enabled)
            growth = np.max(np.linalg.eigvals(m).imag)
            print(r,int(enabled),*(f'{v:.7f}' for v in [criterion(m),growth,*abs(z)]))
            assert (growth>1.e-6)==(criterion(m)>0)
            assert abs(abs(z[0])**2-sum(abs(z[1:])**2)-1)<1e-12
            phased = np.exp(1j*np.array([.42,-1.7,3.]))*[1,r,r]
            assert np.max(abs(abs(linear(1/r,phased,exchange=enabled))-abs(z)))<1e-12
    print('seed, D R1 R2 per seed, S H1 H2, linear discrepancy, invariant residual, refinement')
    for seed in (1.e-4,.001,.01,.1,.5,1.):
        z = depleted(1.,seed)
        check = depleted(1.,seed,tol=1.e-12)
        ratio = abs(z[1::2])/seed
        residual = max(abs(abs(z[::2])**2+abs(z[1::2])**2-[1+seed**2,1,1]))
        error = np.max(abs(ratio-abs(linear(1.))))
        print(seed,*(f'{v:.7g}' for v in (*ratio,*abs(z[::2]),error,residual,max(abs(z-check)))))
        assert residual<1.e-8 and max(abs(z-check))<1.e-8
        if seed<=.01:
            assert error<10*seed**2


def calibrate():
    assert (float(cert.PUMP),float(cert.SEED),float(cert.TIME))==(POINT[1],SEED,STOP)
    pumps = aligned_pumps()
    print('Pumps S,H1,H2, magnitudes and phases',POINT,np.round(np.angle(pumps),9))
    print('seed, phase-adjusted outputs, pump action used, action in D')
    for x in (.646,.68,.714):
        out = depleted(STOP,x,pumps)
        used = sum(abs(pumps)**2-abs(out[::2])**2)
        print(x,np.round(out[[3,5]],8),f'{used:.8f}',f'{abs(out[1])**2:.8f}')
        assert max(abs(abs(out[[3,5]])-SEED))<.023
        assert abs(used-2*sum(abs(out[[3,5]])**2))<1e-8
    print('depth, slots, peak radial error, max phase error, H1 phase drift .01 rad per cell')
    noisy = pumps*np.exp(1j*np.array([0,.01,0]))
    # Use the endpoint of the interval. No classification at intermediate steps.
    for j,(y,z) in enumerate(zip(tree(.646,6,pumps=pumps),tree(.646,6,pumps=noisy))):
        print(j,len(y),*(f'{w:.8f}' for w in
              (max(abs(abs(y)-SEED)),max(abs(np.angle(y))),max(abs(np.angle(z))))))
        assert max(abs(abs(y)-SEED))<=.03400001
    # Alternating signs on the H1 phase can accumulate coherently along one arm.
    w = SEED
    for j in range(30):
        bad = pumps*np.exp(1j*np.array([0,(-1)**j*.01,0]))
        w = depleted(STOP,w,bad)[3]
    print('30 alternating pump phase errors, first-arm magnitude and phase',f'{abs(w):.8f}',f'{np.angle(w):.8f}')
    assert abs(np.angle(w)+.3)<1.e-7


if __name__=='__main__':
    exact()
    modes()
    calibrate()
