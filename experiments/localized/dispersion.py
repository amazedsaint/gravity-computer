"""Separate flat-wave stencil dispersion from physical phase effects at the origin."""
import math
import numpy as np
from flat_delay import prediction
from receiver import packet


def weights(n, length):
    w=np.zeros(length*n)
    mid=len(w)//2
    w[mid-2:mid+2]=np.array([-1.,9.,9.,-1.])/16
    return w


def pulse(n, D, length):
    """XY component P/p of a single positive D polarization at +D on cell centers."""
    a=(np.arange(n*length)+.5)/n-length/2
    ix=[np.flatnonzero(abs(a-c)<.5) for c in (0,0,D)]
    x,y,z=np.ix_(*(a[i] for i in ix))
    X,Y,Z=2*x,2*y,2*(z-D)
    s=X*X+Y*Y+Z*Z
    L=np.maximum(1-s,0.)
    p=np.zeros((len(a),)*3)
    p[np.ix_(*ix)]=8*Z*L**7*(-1+3*s+2*Z*Z)/math.sqrt(3)
    return p


def symbol(n, D=1.25, cfl=.30, length=5):
    """RK4 cosine response from Fourier modes. Periodic images are a numerical control."""
    if n%2 or D+.5>length/2 or length-D-.5<=2:
        raise ValueError("need a larger periodic box or an even grid")
    m=n*length
    s=np.sin(np.pi*np.fft.fftfreq(m))**2
    lap=4*n*n*s*(1+s/3)
    y=lap[None,:,None]+lap[None,None,:m//2+1]
    modes=np.fft.rfftn(pulse(n,D,length))
    w=np.fft.fft(weights(n,length)).conj()
    yz=w[:,None]*w[None,:m//2+1]/m**3
    yz[:,1:-1]*=2
    steps=math.ceil(n/(8*cfl))
    out=np.zeros(15)
    for j in range(0,m,8):
        x=slice(j,j+8)
        phase=np.sqrt(lap[x,None,None]+y)/(8*steps)
        z=(1-phase**2/2+phase**4/24+1j*phase*(1-phase**2/6))**steps
        coef=(modes[x]*w[x,None,None]*yz).real
        v=z.copy()
        for k in range(15):
            out[k]+=np.sum(coef*v.real)
            v*=z
    return out


def direct(n=8,D=1.25,length=5):
    """Independent scalar finite difference time march, using Cartesian TT seeds."""
    a=(np.arange(n*length)+.5)/n-length/2
    x,y,z=np.ix_(a,a,a)
    v=2*packet(2*x,2*y,2*(z-D),1,0,0)[...,0,1]
    assert np.max(abs(v-pulse(n,D,length)))<1e-14
    u=np.zeros_like(v)
    w=weights(n,length)
    projector=w[:,None,None]*w[None,:,None]*w[None,None,:]
    steps=math.ceil(n/(8*.30))
    dt=1/(8*steps)
    def lap(f):
        return n*n/12*sum(-np.roll(f,2,j)+16*np.roll(f,1,j)-30*f+
                          16*np.roll(f,-1,j)-np.roll(f,-2,j) for j in range(3))
    out=[]
    for _ in range(15):
        for _ in range(steps):
            a,b=v,lap(u)
            c,d=v+dt*b/2,lap(u+dt*a/2)
            e,f=v+dt*d/2,lap(u+dt*c/2)
            g,h=v+dt*f,lap(u+dt*e)
            u=u+dt/6*(a+2*c+2*e+g)
            v=v+dt/6*(b+2*d+2*f+h)
        out.append(np.sum(projector*v))
    return out


if __name__=="__main__":
    import sys
    import json
    full="--full" in sys.argv
    values={}
    for n in ((8,12,16,20,24,32,40,48) if full else (8,12,16)):
        trace=symbol(n)
        if n==8:
            assert np.max(abs(trace-direct()))<2e-14
        values[str(n)]=trace.tolist()
    values["step"]=symbol(8,cfl=.15).tolist()
    values["far"]=symbol(12,D=1.5).tolist()
    values["large"]=symbol(16,length=6).tolist()
    values["continuum"]=[prediction(j/8,1.25) for j in range(1,16)]
    print(json.dumps(values,indent=1,allow_nan=False))
