"""Loaded fork with separate horizontal coordinates and timed optical rays."""
from ctypes import CDLL, c_int, c_double
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from scipy.linalg import expm, block_diag
from scipy.special import erf

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer import spot
from gravity_computer.balanced import TIME, G
from gravity_computer.suspension import BALLAST, MASS, FIRST, INERTIA, _wire
from gravity_computer.thermal import KB
from mounts import N,RATES,SHELL_KG,mounted_bath,SIGNS,BIAS,K,LEVEL,initial,FORK

W = 2*np.pi*69/TIME


def potential(q):
    """Independent complex-step potential including the two fixed masses."""
    w,x,y,u,v=q
    base=.25*np.arange(N)
    a=w[:,None]+np.arange(8)*np.pi/4
    dx,dy=.1*np.sin(a),.1*np.cos(a)
    X=base+x
    p=np.stack([np.column_stack([X[:,None]+dx,X+.75*u,base,base]),
                np.column_stack([y[:,None]+dy,y+.75*v,0*y,0*y]),
                np.column_stack([u[:,None]*dx+v[:,None]*dy,0*y-.75,0*y+.25,0*y+.75])],axis=-1)
    i,j=np.triu_indices(77,1)
    m=np.tile([.45,.05]*4+[BALLAST,2.,SHELL_KG],7)
    keep=((i//11!=j//11)|(j%11>=9))&(i%11<9)
    # A fixed body on the left can also attract a rotor on the right.
    keep |= (i//11!=j//11)&(j%11<9)
    i,j=i[keep],j[keep]
    r=p.reshape(-1,3)[i]-p.reshape(-1,3)[j]
    return -G*np.sum(m[i]*m[j]/np.sqrt((r*r).sum(axis=1)))


def optical(q,psi,inc,raised=False):
    # q = yaw, two displacements, two tilt components in the lab.
    # Use laboratory vectors for the incoming, reflected and detector axes.
    w,x,y,u,v=q
    a=inc+psi
    c,s=np.cos(a),np.sin(a)
    z=u*np.cos(w)-v*np.sin(w)
    d=z/(1+np.sqrt(1-u*u-v*v))
    nx,ny=np.cos(w)-u*d,-np.sin(w)-v*d
    dot=-c*nx+s*ny
    offset=.004*(np.sin(psi)*nx+np.cos(psi)*ny)+.030*z if raised else 0.
    path=(nx*x+ny*y-offset)/dot
    rx,ry,rz=-c-2*dot*nx,s-2*dot*ny,-2*dot*z
    b=inc-psi
    cb,sb=np.cos(b),np.sin(b)
    along=(.05+path*(cb*c-sb*s))/(rx*cb+ry*sb)
    return 1000*(along*(rx*sb-ry*cb)-path*(c*sb+s*cb)),1000*along*rz


def check(load):
    rng=np.random.default_rng(9083)
    q=rng.uniform(-1,1,(5,N))*np.array([.4,2e-6,2e-6,1e-6,1e-6])[:,None]
    force=load(q[None],True)[0]
    e=np.eye(35).reshape(35,5,N)
    grad=np.array([-potential(q+1e-18j*b).imag*1e18 for b in e])
    err=abs(grad-force.ravel()).max()
    assert err<2e-21
    q[0]*=.001
    psi=rng.uniform(-1e-4,1e-4,N)
    rayerr=0
    for inc in [0,45,-30]:
        x,z=optical(q,psi,np.deg2rad(inc))
        for i in range(N):
            w,X,Y,u,v=q[:,i]*1e6
            a=psi[i]
            c,s=np.cos(a),np.sin(a)
            obs=spot(w-a*1e6,c*X-s*Y,s*X+c*Y,c*u-s*v,s*u+c*v,inc)
            xp,zp=optical(q,psi,np.deg2rad(inc),True)
            high=spot(w-a*1e6,c*X-s*Y,s*X+c*Y,c*u-s*v,s*u+c*v,inc,4,30)
            rayerr=max(rayerr,abs(xp[i]*1e6-high.horizontal_nm),abs(zp[i]*1e6-high.vertical_nm))
            rayerr=max(rayerr,abs(x[i]*1e6-obs.horizontal_nm),abs(z[i]*1e6-obs.vertical_nm))
    print('moving gradient ray_nm',f'{err:.4g}',f'{rayerr:.4g}')
    assert rayerr<1e-6


def expose(data,inc,shots,quad,raised):
    # Interpolate the poses only. Trace the rays anew at each exposure point.
    end=TIME-.03-.01*np.arange(4791,-1,-1)
    decay=np.exp(-.01/(.1*TIME))
    hold=(1-decay)*decay**np.arange(4791,-1,-1)
    offset=.8e-6
    counts=8e-6*.002/1.602176634e-19
    b=np.sqrt(2.)
    def beams(times):
        t=(len(data)-1)*times/TIME
        i=t.astype(int)
        f=(t-i)[:,None,None,None]
        y,v=data[i,:,:7],data[i,:,7:]
        z,w=data[i+1,:,:7],data[i+1,:,7:]
        poses=y+f*f*(3-2*f)*(z-y)+f*(1-f)*((1-f)*v-f*w)
        q=poses.transpose(2,0,1,3)
        x,z=optical(q[:5],q[5],np.deg2rad(inc),raised)
        ref=50*np.tan(2*(q[6]-q[5]))
        return x,z,ref
    def half(x,z):
        return .25*(erf(b*(3-z))+erf(b*(3+z)))*(erf(b*(3-x))-erf(b*(.01-x)))
    def light(t):
        x,z,r=beams(t)
        return np.array([half(x,z),half(-x,z),half(r,0),half(-r,0)])
    f=offset/.002
    common=sum(light(end-offset-(.002-offset)*(j+.5)/quad) for j in range(quad))/quad
    edge=light(end-offset/2)
    left=light(end-.002-offset/2)
    edge[[1,3]]=left[[1,3]]
    value=.98*(1-f)*common+f*np.array([.98,1.02,1.02,.98])[:,None,None,None]*edge
    r,l,u,v=shots.poisson(value*counts)/counts if shots is not None else value
    drive=np.clip(25000*(r*v-l*u),-20,20)
    return np.tensordot(hold,drive,axes=1)


def mechanics(profile=None,frequency=W):
    # Transverse displacement relative to the static clamp setting.
    if profile is None:
        _,_,c,k,h=_wire(150)
        m=np.array([[MASS,FIRST],[FIRST,INERTIA]])
    else:
        m,c,k,h=profile
    stiffness=k*np.outer([1,-c],[1,-c])+np.diag([0,h])
    a=np.zeros((8,8))
    a[:2,2:4]=np.eye(2)
    a[2:4,:2]=-np.linalg.solve(m,stiffness)
    a[2:4,2:4]=-.1*np.eye(2)
    a[2:4,4:6]=np.linalg.inv(m)
    # Last two states carry amplitude times cos and sin. The DC part of
    # Y=A(1-cos Wt) is applied through the two force columns.
    a[2:4,6]=a[2:4,0]
    a[2,7]=.1*frequency
    a[6,7],a[7,6]=-frequency,frequency
    thermal=KB*300*block_diag(np.linalg.inv(stiffness),np.linalg.inv(m))
    return a,thermal,stiffness[:,0]


def run(load,inc,shift,shake,slow=8,fast=1024,mutual=True,noisy=False,quad=1,raw=False,raised=False,
        profile=None, height=0., label=None, frequency=W):
    a,C,D,F=mounted_bath(N,100,500,1,RATES)
    assert np.linalg.norm(a@C+C@a.T+D)<1e-24
    gen=np.zeros((8*N,8*N))
    gen[:6*N]=np.hstack([a,F])
    beam,cov,dc=mechanics(profile,frequency)
    rng=np.random.default_rng(179)
    shots=np.random.default_rng(181) if noisy else None
    def sample(shape,mat):
        return rng.standard_normal(shape)@np.linalg.cholesky((mat+mat.T)/2).T if noisy else 0.
    yaw=np.zeros((16,6*N))+sample((16,6*N),C)
    transverse=np.zeros((16,2,N,4))+sample((16,2,N,4),cov)
    h=np.where(initial(False),16.,-16.)
    writes,reads=[],[]
    peak=lean=0.
    shift*=1e-6
    shake*=1e-9
    def position(y,z):
        return np.stack([y[:,:N],z[:,0,:,0]+shift,z[:,1,:,0],z[:,0,:,1],z[:,1,:,1]],axis=1)
    def advance(n,sub,active):
        nonlocal yaw,transverse,h,peak,lean
        dt=1/sub
        A=expm(gen*(dt/2))
        B=expm(beam*(dt*TIME/2))
        L,R=A[:6*N,:6*N],B[:4,:4]
        E,H=A@A,B@B
        ca,cb=C-L@C@L.T,cov-R@cov@R.T
        ynoise=sample((n,2,16,6*N),ca)
        znoise=sample((n,2,16,2,N,4),cb)
        data=[]
        def record():
            nonlocal peak,lean
            q=position(yaw,transverse)
            angles=np.concatenate([q,yaw[:,None,2*N:3*N],yaw[:,None,N:2*N]],axis=1)
            speeds=np.concatenate([yaw[:,None,3*N:4*N],TIME*transverse[:,:,:,2],
                                   TIME*transverse[:,:,:,3],yaw[:,None,5*N:],yaw[:,None,4*N:5*N]],axis=1)
            # For a raised attachment the optical origin is below the pin.
            if height:
                angles[:,1:3]+=height*angles[:,3:5]
                speeds[:,1:3]+=height*speeds[:,3:5]
            data.append(np.concatenate([angles,dt*speeds],axis=1)[:,:,ids])
            peak=max(peak,abs(transverse[:,:,:,0]).max())
            lean=max(lean,abs(transverse[:,:,:,1]).max())
        for j in range(n):
            def flow(y,z,latch,step,side,t,dy,dz):
                q=position(y,z)
                g=load(q,mutual)
                cmd=np.tanh(latch) if phase!=7 else np.zeros_like(latch)
                drive,ref=LEVEL*cmd,16*cmd
                drive[:,ids],ref[:,ids]=BIAS,0.
                yp=np.hstack([yaw,drive,g[:,0]/K])@step[:6*N].T+dy
                f=np.stack([g[:,1:3],g[:,3:]],axis=-1)
                zp=transverse@side[:4,:4].T
                if active:
                    f[:,0]+=shake*dc
                    arg=frequency*TIME*j*dt
                    zp[:,0]+=shake*(side[:4,6]*np.cos(arg)+side[:4,7]*np.sin(arg))
                zp+=f@side[:4,4:6].T+dz
                return yp,zp,ref+(h-ref)*np.exp(-10*t)
            if active:
                record()
            dy,dz=(ynoise[j,0],znoise[j,0]) if noisy else (0.,0.)
            y,z,b=flow(yaw,transverse,h,A,B,dt/2,dy,dz)
            if noisy:
                dy,dz=dy@L.T+ynoise[j,1],dz@R.T+znoise[j,1]
            yaw,transverse,h=flow(y,z,b,E,H,dt,dy,dz)
        if active:
            record()
            h[:,ids]+=expose(np.stack(data),inc,shots,quad,raised)
            reads.append(h[:,ids])
    for phase in range(8):
        ids=list(FORK[phase//2]) if phase in (1,3,5) else []
        advance((33 if ids else 34)*slow,slow,False)
        if ids:
            advance(fast,fast,True)
        if phase in (2,4,6):
            writes.append(yaw[:,list(FORK[phase//2-1])])
    y=np.hstack(writes)
    latch=np.hstack(reads)*SIGNS
    err=abs(y-LEVEL*SIGNS)
    bad,miss=(y*SIGNS<0).sum(),(err>.001).sum()
    print(label or ('moving raised' if raised else 'moving trial'),inc,shift*1e6,round(shake*1e9,4),slow,fast,int(mutual),int(noisy),quad,
          bad,miss,(latch<10).sum(),*(f'{v:.8g}' for v in [latch.min(),err.max(),peak*1e9,lean*1e6]),flush=True)
    if raw:
        for i in range(16):
            print('moving word' if label is None else label+' word',format(i,'04b'),*(f'{v:.7f}' for v in latch[i]),
                  *(f'{v:.10f}' for v in y[i]))
    return latch,y,bad,miss


def audit():
    from fractions import Fraction as F
    from scipy.integrate import solve_ivp
    # Bound the change of horizontal spot from pure yaw in metres.
    radius=F('3e-6')
    yaw=F('.0007')
    inc=F('.04')*F('3.141593')/180
    delta=F('.501')*F('1e-5')**2
    denom=F('.999')
    assert 1-(inc+yaw)**2/2-delta>denom
    assert 1-2*yaw*yaw-4*delta>denom
    translation=2*(inc+yaw)*radius/denom
    path=radius*delta*(1/denom+1/denom**2)
    slope=4*delta*(1/denom+1/denom**2)
    rock=path*(1+1/denom)+(F('.05')+radius/denom)*slope
    assert (translation+rock)*10**9<F('8.42')
    print('moving rational nm',*(f'{float(z*10**9):.9g}' for z in [translation,rock,translation+rock]))
    intercept=radius+F('.004')*(yaw+delta)+F('.030')*F('1e-5')
    high=F('.05')*slope+intercept*(2*(inc/10+yaw)/denom+slope)/denom
    assert high*10**9<F('9.431')
    print('moving raised nm',f'{float(high*10**9):.9g}')
    # Independent time-domain base work on an isolated rotor, SI units.
    m=np.array([[MASS,FIRST],[FIRST,INERTIA]])
    inv=np.linalg.inv(m)
    _,_,c,k,h=_wire(150)
    S=np.array([[k,-k*c],[-k*c,h+k*c*c]])
    amp=20e-9
    def ode(t,a):
        q,v=a[:2],a[2:4]
        displacement=amp*(1-np.cos(W*t))
        speed=amp*W*np.sin(W*t)
        r=q-[displacement,0.]
        u=v-[speed,0.]
        f=-S@r-.1*m@u
        return np.r_[v,inv@f,f[0]*speed*1e12,.1*u@m@u*1e12]
    for step in (.05,.025):
        sol=solve_ivp(ode,[0,TIME],np.zeros(6),method='DOP853',max_step=step,
                      rtol=1e-9,atol=[1e-15]*4+[1e-10]*2,t_eval=np.linspace(0,TIME,16385))
        assert sol.success
        z=sol.y[:,-1]
        energy=.5e12*(z[:2]@S@z[:2]+z[2:4]@m@z[2:4])
        residual=abs(energy+z[-1]-z[-2])
        assert residual<1e-5
        print('moving isolated',step,*(f'{v:.10g}' for v in
              [abs(sol.y[0]).max()*1e9,abs(sol.y[1]).max()*1e6,z[-2],z[-1],energy,residual]))


def replay(load):
    check(load)
    audit()
    for shift,shake,bad in [(0.,0.,0),(1.,0.,36),(0.,20.,0)]:
        values=run(load,45,shift,shake)
        assert values[2:]==(bad,bad)
        if shake:
            refined=run(load,45,shift,shake,16,2048,quad=4)
            assert refined[2:]==(0,0) and (refined[0]<10).sum()==72
            print('moving shake change',f'{abs(values[0]-refined[0]).max():.7g}')
    live=run(load,.04,1.,20.,noisy=True,raw=True)
    off=run(load,.04,1.,20.,mutual=False,noisy=True)
    assert live[2:]==(0,0) and live[0].min()>17 and off[2:]==(36,36)
    for mutual in (True,False):
        high=run(load,.004,1.,20.,noisy=True,raised=True,mutual=mutual)
        assert high[2:]==((0,0) if mutual else (36,36))
        if mutual:
            assert high[0].min()>17
    for angle in [.04,45]:
        lower=None
        for slow,fast,quad in [(4,512,1),(8,1024,2),(16,2048,4)]:
            now=run(load,angle,1.,20.,slow,fast,quad=quad)
            expected=0 if angle<1 else 36
            assert now[2:]==(expected,expected)
            if lower is not None:
                delta=[abs(now[j]-lower[j]).max() for j in (0,1)]
                print('moving convergence',angle,fast,*(f'{v:.7g}' for v in delta),flush=True)
                if fast==2048:
                    assert delta[0]<(.00002 if angle<1 else .11) and delta[1]<1e-11
            lower=now


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        binary=str(Path(d)/'moving.so')
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                        str(Path(__file__).with_suffix('.cpp')),'-o',binary],check=True)
        gravity=CDLL(binary).moving
        ptr=np.ctypeslib.ndpointer(np.float64,ndim=3,flags='C_CONTIGUOUS')
        gravity.argtypes,gravity.restype=[c_int,ptr,c_double,c_double,c_int,ptr],None
        def load(q,mutual):
            result=np.empty(q.shape)
            gravity(len(q),np.ascontiguousarray(q),BALLAST,SHELL_KG,int(mutual),result)
            return result
        replay(load)
