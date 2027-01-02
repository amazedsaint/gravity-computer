"""A suspended glass rotor, fixed optical blocks and external bracket loads."""
from ctypes import CDLL,c_int
from pathlib import Path
import subprocess
import tempfile
from math import sqrt,pi,tanh
import numpy as np
from scipy.linalg import eigvalsh
from moving import run, SHELL_KG, G
from gravity_computer.head import (head,HEIGHT,POST,VANE,SHELL,MASS,FIRST,INERTIA,SPIN,
                                   Y0,Y1,GAUGE,SIDE,WIDTH,DENSITY,GRAVITY)


def parts(imbalance):
    a=np.arange(8)*pi/4
    rotor=list(zip(.1*np.sin(a),.1*np.cos(a),np.full(8,-HEIGHT),[.45,.05]*4))
    rotor.extend([(0.,0.,-.75-HEIGHT,SHELL),(0.,0.,-HEIGHT/2,POST)])
    x,y=-GAUGE/2,(Y0+Y1)/2
    for _ in range(4):
        rotor.append((x,y,-WIDTH/2,VANE))
        x,y=y,-x
    fixed=[(0,0,.25-HEIGHT,2.),(0,0,.75-HEIGHT,SHELL_KG)]
    for sign in (1,-1):
        fixed.extend([(.084,.035*sign,.045-HEIGHT,.25*(1+sign*imbalance)),
                      (.032,.004*sign,.030-HEIGHT,DENSITY*.008**3)])
    return np.array(rotor+fixed),len(rotor)


def profile():
    d=.000147
    tension=GRAVITY*MASS
    length=31e9*pi*d**4/32e-5
    bend=sqrt(72e9*pi*d**4/(64*tension))
    c=bend*tanh(length/(2*bend))
    k=tension/(length-2*c)
    h=FIRST*GRAVITY+tension*bend/tanh(length/bend)
    return np.array([[MASS,FIRST],[FIRST,INERTIA]]),c,k,h


def load_at(fn,imbalance):
    arr,n=parts(imbalance)
    assert n<=len(arr)<=32
    def load(q,mutual):
        result=np.empty(q.shape)
        fn(len(q),n,len(arr),arr,np.ascontiguousarray(q),mutual,result)
        return result
    return load


def audit(fn):
    from head_bounds import check
    check()
    q=np.random.default_rng(721).uniform(-1,1,(5,7))*np.array([.4,3e-6,3e-6,1e-5,1e-5])[:,None]
    # Independent potential, lab coordinates referenced to the hub plane.
    def potential(q,b,mutual):
        w,x,y,u,v=q
        c,s=np.cos(w),np.sin(w)
        base=.25*np.arange(7)
        rotor,n=parts(b)
        local=rotor[:n]
        h=local[:,2]+HEIGHT
        z0=rotor[n:,2]+HEIGHT
        rx=np.outer(c,local[:,0])+np.outer(s,local[:,1])
        ry=np.outer(c,local[:,1])-np.outer(s,local[:,0])
        fixed=rotor[None,n:,:2]+np.stack([base,0*base],axis=1)[:,None,:]
        p=np.stack([np.hstack([(base+x+HEIGHT*u)[:,None]+rx-np.outer(u,h),fixed[:,:,0]]),
                    np.hstack([(y+HEIGHT*v)[:,None]+ry-np.outer(v,h),fixed[:,:,1]]),
                    np.hstack([h+u[:,None]*rx+v[:,None]*ry,np.tile(z0,(7,1))])],axis=-1)
        count=len(rotor)
        i,j=np.triu_indices(count*7,1)
        same=(i//count==j//count)
        live=(i%count<n).astype(int)+(j%count<n)
        take=(same&(live==1))|(~same&(live>0)&mutual)
        i,j=i[take],j[take]
        diff=p.reshape(-1,3)[i]-p.reshape(-1,3)[j]
        m=rotor[:,3]
        return -G*(m[i%count]*m[j%count]/np.sqrt((diff*diff).sum(axis=1))).sum()
    for b,mutual in [(0,True),(.61,False)]:
        g=load_at(fn,b)(q[None],mutual)[0]
        e=np.eye(35).reshape(35,5,7)
        v=np.array([-potential(q+1e-17j*z,b,mutual).imag*1e17 for z in e])
        err=abs(v-g.ravel()).max()
        print('head gradient',int(mutual),f'{err:.6g}')
        assert err<1e-20
    # Integrate all five rectangular solids by a product Gauss rule.
    def solids(n):
        pts,wts=np.polynomial.legendre.leggauss(n)
        p=np.array(np.meshgrid(pts,pts,pts)).reshape(3,-1).T
        w=np.prod(np.array(np.meshgrid(wts,wts,wts)),axis=0).ravel()/8
        def box(lo,hi):
            span=np.array(hi)-lo
            return np.column_stack([lo+(1+p)*span/2,w*np.prod(span)*DENSITY])
        post=box([-SIDE/2,-SIDE/2,-HEIGHT],[SIDE/2,SIDE/2,0])
        blade=box([-GAUGE,Y0,-WIDTH],[0,Y1,0])
        all_boxes=[post]
        for j in range(4):
            all_boxes.append(blade)
            blade=blade[:,[1,0,2,3]]*[1,-1,1,1]
        return np.vstack(all_boxes)
    xyz=solids(2)
    x,y,z,m=xyz.T
    assert abs(m.sum()-4*VANE-POST)<1e-16
    assert max(abs(m@x),abs(m@y),abs(m@(x*y)),abs(m@(x*x-y*y)))<1e-20
    assert abs(m@(x*x+y*y)-SPIN)<1e-20
    # Independent neutral signed difference isolates only the brackets.
    q0=np.zeros((1,5,7))
    change=(load_at(fn,1)(q0,True)-load_at(fn,-1)(q0,True))[0,0]*.5e12
    simple=np.array([head(site=i).total_pnm for i in range(7)])
    print('head bracket delta pNm',f'{abs(change-simple).max():.7g}')
    assert abs(change-simple).max()<.001
    b=head()
    print('head model',*(f'{v:.10g}' for v in vars(b).values()))
    # Compare the entire moving glass to its centroid model in the
    # field of all fixed local hardware, over the full turn.
    p,n=parts(.75)
    source=p[n:]
    def torque(glass,angle):
        x,y,z,m=glass.T
        u,v=x*np.cos(angle)+y*np.sin(angle),y*np.cos(angle)-x*np.sin(angle)
        val=0.
        for X,Y,Z,M in source:
            d2=(X-u)**2+(Y-v)**2+(Z-z)**2
            val+=G*M*np.sum(m*(X*v-Y*u)/d2**1.5)
        return val*1e12
    angles=np.linspace(-.395,.395,31)
    center=low=np.array([torque(p[9:n],a) for a in angles])
    for order in (2,4,8):
        pts=solids(order)
        high=np.array([torque(pts,a) for a in angles])
        print('head cubature',order,*(f'{v:.8g}' for v in (abs(high).max(),abs(high-low).max())))
        low=high
    deviation=abs(high-center).max()
    print('head centroid pNm',f'{deviation:.8g}')
    assert deviation<3.1e-7


def replay(fn):
    audit(fn)
    m,c,k,h=profile()
    hz=np.sqrt(eigvalsh(k*np.outer([1,-c],[1,-c])+np.diag([0,h]),m))/(2*pi)
    print('head frequencies',*(f'{x:.10g}' for x in hz))
    def trial(b,mutual=True,cycles=76,slow=4,fast=512,noisy=True,raw=False):
        return run(load_at(fn,b),.004,1.,20.,slow=slow,fast=fast,mutual=mutual,noisy=noisy,
            raised=True,profile=profile(),height=HEIGHT,frequency=cycles*2*pi/np.sqrt(2300),
            label=f'head trial {b} {cycles}',quad=max(1,fast//512),raw=raw)
    for b,mutual in [(1,True),(0,True),(0,False),(-1,True)]:
        r=trial(b,mutual,raw=(not b and mutual))
        if not b and mutual:
            assert r[2:]==(0,0) and r[0].min()>15
        else:
            assert r[2]>0
    assert trial(0,cycles=69)[2:]==(0,0)
    prev=None
    for slow,fast in [(2,256),(4,512),(8,1024)]:
        out=trial(0,slow=slow,fast=fast,noisy=False)
        assert out[2:]==(0,0)
        if prev is not None:
            print('head refinement',fast,*(f'{abs(prev[j]-out[j]).max():.9g}' for j in (0,1)))
        prev=out


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        binary=str(Path(d)/'head.so')
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                        str(Path(__file__).with_name('head.cpp')),'-o',binary],check=True)
        fn=CDLL(binary).attraction
        ptr=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
        fn.argtypes,fn.restype=[c_int,c_int,c_int,ptr,ptr,c_int,ptr],None
        replay(fn)
