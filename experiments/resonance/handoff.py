"""Exact momentum and spin checks, then a conditional two-generation trajectory."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as multisets
from pathlib import Path
import sys
import numpy as np
import quartic as q
from cubic_exact import contraction
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.handoff import (layout,shell,turn,branch,calibration,ROLL,
                                      TWISTS,VERTICES,PORTS,POINT,capture)
from exchange_bounds import COEFFICIENTS


def spin():
    frames,cells = layout(TWISTS)
    for i,ids in enumerate(cells):
        local = [frames[j] for j in ids]
        if i:
            r = turn(F(TWISTS[i-1]))
            parent = local[1]
            local[1] = parent@r
            u = local[1]@frames[1].T
            assert np.array_equal(u.T@u,np.eye(3,dtype=object))
            assert all(np.array_equal(u@a,b) for a,b in zip(frames,local))
            a = q.helicity(*parent.T[:2],1)
            b = q.helicity(*local[1].T[:2],1)
            z = q.Z(r[0,0],r[1,0])
            assert q.matrix(lambda j,k:z*z*b[j][k])==a
            print('child',i,'spin factor',z*z)
        for vertex,coeff in zip(VERTICES,COEFFICIENTS):
            rows = np.array([(F(1),*local[j][:,2]) for j in vertex],dtype=object)
            rows[2:] *= -1
            assert not rows.sum(axis=0).any()
            w = contraction(rows,[local[j].T[:2] for j in vertex],(1,1,-1,-1))
            assert (w.a,w.b)==coeff
    print('All nine positive helicity contractions agree in local frames')


def leaves():
    frames,cells = layout(TWISTS)
    n = np.array([f[:,2] for f in frames])
    inputs = [1]+[ids[j] for ids in cells for j in (0,2,4)]
    out = [ids[j] for ids in cells[1:] for j in PORTS]
    expected = []
    for j,h in enumerate((2,4)):
        for k in (2,4):
            ids = cells[j+1]
            expected.append(((1,ids[0],ids[k]),(0,h)))
    # Independent vector arithmetic with rational coordinates, including repeats.
    counts = [0]*4
    nearest = F(10)
    for p in multisets(inputs,3):
        for m in multisets(inputs,2):
            v = sum(n[list(p)])-sum(n[list(m)])
            for j,target in enumerate(out):
                d = max(abs(v-n[target]))
                if d:
                    nearest = min(d,nearest)
                    continue
                assert (p,m)==expected[j]
                counts[j] += 1
                # Proper internal lines among the five incident legs.
                rows = np.array([(F(1),*n[i]) for i in p+m],dtype=object)
                rows[3:] *= -1
                poles = []
                for size in (2,3,4):
                    for idx in combinations(range(5),size):
                        u = sum(rows[list(idx)])
                        if u[0]**2==u[1:]@u[1:]:
                            poles.append(idx)
                assert poles==[(0,3,4)]
    assert counts==[1]*4 and nearest==F(128,1445)
    print('12100 signed multisets, counts',counts,'min competing infinity distance',nearest)


def run():
    deep = (F(2,3),2)
    for twists,depth in [(TWISTS,1),(TWISTS,2),((F(1,3),1),1)]+[(deep,j) for j in range(1,5)]:
        extra,gap = shell(twists,depth)
        print('twists depth extras min nonzero squared defect',twists,depth,extra,gap,float(gap))
        if twists==TWISTS and depth==1:
            assert not extra and gap==F(72576,3453125)
        elif twists==TWISTS:
            assert extra==[(1,27,11),(4,11,27)]
        elif twists==deep:
            assert not extra and gap>F(2,10**7)
        else:
            assert len(extra)==4
    # sqrt(2)<1.415, pi<22/7. Disk contains at least .99² of the norm squared.
    assert F('.99')*(F('.68')-F('.027298'))>F('.646')
    for rho,threshold,m in [(F('.0008'),F(72576,3453125),131211991),
                            (F('8e-9'),F(6512704,31002587890625),13121199187901)]:
        assert 18*F('1.415')*rho+9*rho**2<threshold
        a = F('.99')*299792458/(F(22,7)*900*rho)
        assert a>m*F('.9995')
        assert capture(m,rho=float(rho))<.99**2
        print('cap',rho,'900 Hz disk radius necessary (m) >',int(a))
    spin()
    leaves()
    print('pump phases rad',calibration())
    for x in (.646,.68,.714):
        a,b,c = branch(x)
        d = c[:,PORTS]*np.exp(2j*ROLL)
        final = np.linalg.norm(np.delete(a,PORTS))**2+np.linalg.norm(c)**2
        assert abs(final-x*x-3*np.dot(POINT,POINT))<1e-8
        assert np.all((.646<=abs(d)) & (abs(d)<=.714))
        print('seed',x,'child D',b)
        print('next D',d)
        print('total action',final)
        assert np.max(abs(c-branch(x,tol=1e-12)[2]))<1e-8
        cp = branch(x*np.exp(.07j),errors=(.01,-.01))[2][:,PORTS]
        assert np.max(abs(cp-c[:,PORTS]*np.exp(1j*np.array([[.05],[.09]]))))<1e-9
    print('phase 0.07 with rolls +0.01,-0.01 gives 0.05,0.09 rad at next outputs')


if __name__=='__main__':
    run()
