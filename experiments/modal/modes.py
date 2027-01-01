"""Engineered conservative mode flow. This file does not integrate Einstein's equations.
The only Boolean comparison is used to score a run. Children consume the actual
two real coefficients of their parent's port, including all leakage.
"""
import numpy as np
from itertools import product
from scipy.integrate import solve_ivp

rate=12.
eta=np.tanh(rate/(2*np.sqrt(2)))
def ceiling(k):
    return 2/(k*eta**2)

def energies(h):
    q=np.abs(h)**2
    a=q[...,0]+q[...,1]
    b=q[...,2]+q[...,3]
    t=q[...,1]*q[...,3]
    return a+b,np.stack((t,a*b-t),axis=-1)

def forward(h,k=8,normalized=True):
    """Analytic time-1 solution for zero initial output on the real section."""
    E,B=energies(h)
    w=h.sum(axis=-1,keepdims=True)*B/E[...,None]**2.5
    r=np.linalg.norm(w,axis=-1,keepdims=True)
    s=np.sqrt(ceiling(k))*w*np.tanh(rate*r)/r
    if normalized:
        s=np.sqrt(2/k)*w/r
    g=h*np.sqrt(1-(s**2).sum(-1,keepdims=True)/E[...,None])
    return np.sqrt(k/2)*s,g

def invert(g,out,k=8):
    hist=(g*g).sum(-1,keepdims=True)
    return g*np.sqrt(1+2*(out*out).sum(-1,keepdims=True)/(k*hist))

def letter(bit,amp=1.,leak=0.):
    return np.stack([np.where(bit,leak,amp),np.where(bit,amp,leak)],axis=-1)

def check_tree(k,depth,seed=217):
    # Fresh operands can have both gain error and signed leakage.
    rng=np.random.default_rng(seed)
    def fresh(n):
        b=rng.integers(0,2,n)
        return b,letter(b,rng.uniform(.9,1.1,n),rng.uniform(-.05,.05,n))
    a,x=fresh(1)
    bill=(x*x).sum()
    history=0.
    worst=0.
    states=[]
    for j in range(depth):
        b,y=fresh(2**j)
        bill+=float((y*y).sum())/k**j
        c=1-a*b
        h=np.concatenate([x,y],axis=1)
        o,g=forward(h,k)
        history+=float((g*g).sum())/k**j
        worst=max(worst,np.linalg.norm(o-letter(c),axis=1).max())
        assert np.all(o.argmax(axis=1)==c)
        states.append((g,a,b))
        if j+1<depth:
            x=np.repeat(o,2,axis=0)
            a=np.repeat(c,2)
    final=2*float((o*o).sum())/k**depth
    # Decode both history rails, independently of earlier digital bookkeeping.
    err=0
    for j in reversed(range(depth)):
        g,a,b=states[j]
        prev=invert(g,o,k)
        err+=np.count_nonzero(prev[:,:2].argmax(axis=1)!=a)
        err+=np.count_nonzero(prev[:,2:].argmax(axis=1)!=b)
        if j:
            assert np.max(abs(prev[::2,:2]-prev[1::2,:2]))<1e-12
            o=prev[::2,:2]
    print("tree",k,depth,2**depth-1,"worst",worst,"bill",bill,
          "balance",abs(bill-history-final),"reverse label failures",err)
    assert worst<.009 and abs(bill-history-final)<2.e-12 and err==0

def grid():
    # Include the worst gain and leakage combinations on either rail.
    h=[];goal=[]
    for i,j in product(range(2),repeat=2):
        for x,y,p,q in product(np.linspace(.9,1.1,21),np.linspace(.9,1.1,21),
                               np.linspace(-.05,.05,7),np.linspace(-.05,.05,7)):
            h.append([*( [p,x] if i else [x,p]), *( [q,y] if j else [y,q])])
            goal.append([i*j,1-i*j])
    h=np.array(h)
    for k in [4,8,16,64,4096]:
        o,g=forward(h,k)
        defect=(h*h).sum(1)-(g*g).sum(1)-2*(o*o).sum(1)/k
        err=np.linalg.norm(o-goal,axis=1).max()
        inv=np.max(abs(invert(g,o,k)-h))
        print("grid",k,len(h),"max port error",err,"balance",max(abs(defect)),"inverse",inv)
        assert err<.009 and max(abs(defect))<1.e-13 and inv<1.e-13

def vector(t,z,k,normalized=True):
    """Canonical Hamilton equations, real coordinates then imaginary coordinates."""
    x,u,y,v=z[:4],z[4:6],z[6:10],z[10:]
    q=x*x+y*y
    P,Q=q[0]+q[1],q[2]+q[3]
    H=P+Q
    C=ceiling(k)
    t0=q[1]*q[3]
    B=np.array([t0,P*Q-t0])
    R=x*x.sum()+y*y.sum()
    X,Y=R@x,R@y
    D=X*v-Y*u
    L=D@B
    U,V=B@u,B@v
    d=x*V-y*U
    K=D[1]*np.array([Q,Q,P,P])+(D[0]-D[1])*np.array([0,q[3],0,q[1]])
    F=rate*np.sqrt(C)*H**(-3.5)
    A=1-(u@u+v@v)/C
    hx=x.sum()*d+x@d+R*V+(2*K-7*L/H)*x
    hy=y.sum()*d+y@d-R*U+(2*K-7*L/H)*y
    if normalized:
        m2=x.sum()**2+y.sum()**2
        F=np.sqrt(2/k)/(H*np.sqrt(m2)*np.linalg.norm(B))
        dB=B[1]*np.array([Q,Q,P,P])+(B[0]-B[1])*np.array([0,q[3],0,q[1]])
        hx+=L*(5*x/H-x.sum()/m2-2*x*dB/(B@B))
        hy+=L*(5*y/H-y.sum()/m2-2*y*dB/(B@B))
        return F*np.concatenate([hy,X*B,-hx,Y*B])
    return F*np.concatenate([A*hy,A*X*B-2*v*L/C,-A*hx,A*Y*B+2*u*L/C])

def hamiltonian(z,k,normalized=True):
    h=z[:4]+1j*z[6:10]
    s=z[4:6]+1j*z[10:]
    H,B=energies(h)
    C=ceiling(k)
    R=(h.conj()*h.sum()).real
    D=((R@h).conjugate()*s).imag
    if normalized:
        return np.sqrt(2/k)*(D@B)/(H*abs(h.sum())*np.linalg.norm(B))
    return rate*np.sqrt(C)*H**(-3.5)*(1-(s.conj()@s).real/C)*(D@B)

def solve(z,k=8,direction=1,rtol=1e-11,normalized=True):
    res=solve_ivp(vector,(0,direction),z,args=(k,normalized),method='DOP853',rtol=rtol,atol=rtol*.001)
    assert res.success
    return res.y[:,-1]

def direct_test(normalized):
    print("normalized" if normalized else "saturating")
    rng=np.random.default_rng(178)
    z=rng.normal(size=12)*.1
    z[[0,3]]+=1
    t=1.e-6*np.eye(12)
    d=np.array([(hamiltonian(z+a,8,normalized)-hamiltonian(z-a,8,normalized))/2e-6 for a in t])
    error=max(abs(np.r_[d[6:],-d[:6]]-vector(0,z,8,normalized)))
    print("Hamiltonian vs central differences",error)
    assert error<1.e-7
    diff=0.;back=0.
    for i,j,p in product(range(2),range(2),[-.05,0,.05]):
        h=np.r_[letter(i,1.1,p),letter(j,.9,-p)]
        z=np.r_[h,np.zeros(8)]
        z1=solve(z,normalized=normalized)
        o,g=forward(h,normalized=normalized)
        diff=max(diff,np.max(abs(z1-np.r_[g,o/2,np.zeros(6)])))
        back=max(back,np.max(abs(solve(z1,normalized=normalized,direction=-1)-z)))
    print("12 ODE comparisons and time reversals",diff,back)
    assert diff<1e-9 and back<1e-8
    print("empty port quadrature contamination, k=8, input 11")
    for eps in [0.,1e-7,1e-6,1e-5,1e-4,1e-3,.01]:
        z=np.zeros(12)
        z[[1,3]]=1.
        z[10]=eps
        z1=solve(z,normalized=normalized);z2=solve(z,normalized=normalized,rtol=2e-12)
        o=2*(z1[4:6]+1j*z1[10:])
        print("%.2g %.10g %.10g %.3g %.3g %.3g"%(eps,abs(o[0]-1),abs(o[0]),
              abs(z1@z1-z@z),abs(hamiltonian(z1,8,normalized)-hamiltonian(z,8,normalized)),max(abs(z2-z1))))
    print("complex cascade, k=8. Control input is logical 1 at every step.")
    for eps in [1e-9,1e-6,1e-5,1e-3,.01]:
        h=np.array([0.,1.+0j]);b=1
        first=0;first_bit=0;worst=0.
        for j in range(1,13):
            z=np.r_[h.real,[0.,1.],np.zeros(2),h.imag,np.zeros(4)]
            if j==1: z[10]=eps
            z1=solve(z,normalized=normalized)
            h=2*(z1[4:6]+1j*z1[10:])
            b=1-b
            r=np.linalg.norm(h-letter(b))
            worst=max(worst,r)
            if r>.009 and not first: first=j
            if np.argmax(abs(h))!=b and not first_bit: first_bit=j
        print("initial blank error",eps,"first template failure",first,
              "first label error",first_bit,"worst",worst,"(0 means none)")

if __name__=="__main__":
    print("calibration",eta)
    grid()
    for k in [4,8,16,64]:
        check_tree(k,17)
    direct_test(False)
    direct_test(True)
