"""Vacuum transport, second formulation, and counterfactual probes.
No predicted bit enters the evolution. All inputs are loaded from angles.txt.
"""
import ctypes as ct
import os
from itertools import product
import numpy as np
folder=os.environ.get('SOLVER_DIR','.')
ar=np.ctypeslib.ndpointer(np.float64,ndim=1,flags='C_CONTIGUOUS')
d,i=ct.c_double,ct.c_int
one=ct.CDLL(folder+'/dark.so').run
one.argtypes=[d,ar,i,i,d,i,ar]
one.restype=None
two=ct.CDLL(folder+'/child.so').nextstep
two.argtypes=one.argtypes+[ar,i,d,i]
two.restype=None
independent=ct.CDLL(folder+'/complex.so').field
independent.argtypes=[ar,ar,d,d,i,i,i,ar]
independent.restype=d
A=np.loadtxt(os.path.join(os.path.dirname(__file__),'angles.txt'))
X=A[:2].ravel()
Y=A[2:].ravel()
K=32
H=.72

def parent(m,n,x=X):
    r=np.zeros(12*n)
    one(1.28,x,8,m,1/K,n,r)
    r=r.reshape(4,n,3)
    r[:,:,:2]/=r[:,:,2:]
    return r

def child(c,m,n,control=0,probe=None,x=X):
    r=np.zeros(12*n)
    alpha=Y[8*c:8*c+8] if probe is None else np.full(8,float(probe))
    two(1.28,x,8,m,1/K,n,r,alpha,8,H,control)
    r=r.reshape(4,n,3)
    r[:,:,:2]*=(1 if control==7 else K)/r[:,:,2:]
    return r

def reference(c,m,n):
    r=np.zeros(12*n)
    area=independent(X,Y,H,K,c,m,n,r)
    assert area>0
    return r.reshape(4,n,3)

def score(r):
    return np.mean(r[:,:,:2]*r[:,:,2:],axis=1)/np.mean(r[:,:,2:],axis=1)

# Both child endpoints are represented by one computation and its
# transpose. The outer corner beyond them does not affect either.
def count(s):
    match=0
    for a,b,c,digit in product(range(2),repeat=4):
        y=1-a*b
        match+=int((s[c][2*b+a]>0)==(1-y*c) and
                   (s[digit][2*a+b]>0)==(1-y*digit))
    return match

def audit():
    np.set_printoptions(precision=9,suppress=True)
    a=.64
    r=np.cos(a)-a*np.sin(a)/K
    s=-a*np.sin(a)/K
    w=H/2
    end=r*np.cos(w)+s*np.sin(w)/w+(s*np.cos(w)-w*r*np.sin(w))/K
    print("two polarizations, fixed 32 times compression and 8 intervals")
    print("full corner area",2*end**2-1,"incident shear integral per axis",1.28**2+H**2*K)
    assert 2*end**2>1
    target=np.array([1,1,1,-1])[:,None]*.03
    print("m pointwise projection error / .03, parent and child max solver differences")
    for m in [16,32,64,128,192]:
        n=96
        p=parent(m,n)
        z=abs(p[:,:,0]/target-1).max()
        e=abs(p-reference(-1,m,n)).max()
        f=max(abs(child(c,m,n)-reference(c,m,n)).max() for c in (0,1))
        print(m,z,e,f)
    assert e<4.e-7 and f<6.e-6 and z<.001
    print("first measured windows. ab, mean affine X and Y, duration times k, min and max X")
    for j,row in enumerate(p):
        print(f"{j:02b}",*score(p)[j],row[:,2].mean(),row[:,0].min(),row[:,0].max())
    print("First components after the two blank slots have crossed")
    print(score(child(0,80,80,7))[:,0])
    print("control, c=0 means, c=1 means, correct complete pairs, smallest signed pointwise margin")
    cases={0:"intact",1:"erase X",2:"erase Y",3:"erase both",4:"common prefix",
           5:"common prefix, only X",6:"reverse X"}
    for mode,name in cases.items():
        runs=[child(c,64,64,mode) for c in [0,1]]
        results=[score(v)[:,0] for v in runs]
        m=min((f[:,:,0]*np.array([1-2*c]*3+[1])[:,None]).min()
              for c,f in enumerate(runs))
        print(name,*results,count(results),m)
        if mode in [0,1,3,6]:
            assert count(results)==16
    # Fresh controls in a separate conditional receiver. It discards the
    # variable prefix by hand. Negative X represents true at this reader.
    print("intervened input, fixed-prefix receiver, inverted output convention")
    for mode in [5,8,9]:
        for m in [32,64,128]:
            s=[-score(child(c,m,64,mode,[3.,.8400219967962022][c]))[:,0]
               for c in [0,1]]
            print(mode,m,*s,count(s))
            if mode==5 and m==128:
                assert count(s)==16
    rng=np.random.default_rng(109)
    print("empirical design-angle errors, sampled independently in radians")
    for eps in [1.e-5,1.e-4,1.e-3,1.e-2]:
        fail=0;errors=[]
        for _ in range(32):
            x=X+rng.uniform(-eps,eps,X.shape)
            r=parent(20,24,x)
            fail+=int(np.any(r[:,:,0]/target<=0))
            errors.append(abs(r[:,:,0]/target-1).max())
        print(eps,"parent sign failures",fail,"/ 32, worst relative deviation",max(errors))
    print("vacuum diagnostics passed")

if __name__=="__main__":
    audit()
