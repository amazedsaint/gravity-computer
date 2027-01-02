"""Check a clamped tensioned beam, the two slow modes and a reversal."""
from pathlib import Path
import sys
import subprocess
import tempfile
from ctypes import CDLL,c_double,c_int
from contextlib import redirect_stdout
from io import StringIO
import numpy as np
from scipy.linalg import eigh, solve
from scipy.integrate import solve_ivp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer import suspension
from gravity_computer.suspension import GRAVITY as g, BALLAST, TENSION, MASS, FIRST, INERTIA, _wire

length,ell,c,k,h=_wire(150)
dipole=.2e-6
mass=np.array([[MASS,FIRST],[FIRST,INERTIA]])
spring=k*np.outer([1,-c],[1,-c])+np.diag([0.,h])
roots,V=eigh(spring,mass)
equilibrium=solve(spring,[0,-dipole*g])
gamma=.1


def elements(n):
    # Cubic Hermite elements from the integral of bending and tensile energy.
    grid=.5*length*(1-np.cos(np.linspace(0,np.pi,n+1)))
    K=np.zeros((2*n+2,2*n+2))
    nodes,weights=np.polynomial.legendre.leggauss(4)
    gradients=[]
    for j,z in enumerate(np.diff(grid)):
        local=np.zeros((4,4))
        for x,w in zip((nodes+1)/2,weights/2):
            d=np.array([6*x*(x-1)/z,1-4*x+3*x*x,6*x*(1-x)/z,3*x*x-2*x])
            d2=np.array([(12*x-6)/z,6*x-4,(6-12*x)/z,6*x-2])/z
            gradients.append((j,np.sqrt(w*z*TENSION)*np.stack([d,ell*d2])))
            local+=w*z*TENSION*(np.outer(d,d)+ell**2*np.outer(d2,d2))
        s=slice(2*j,2*j+4)
        K[s,s]+=local
    K=K[2:,2:]
    K[-1,-1]+=FIRST*g
    scale=1/np.sqrt(np.diag(K)[:-2])
    q=solve(K[:-2,:-2]*np.outer(scale,scale),-K[:-2,-2:]*scale[:,None],assume_a='pos')
    maps=np.vstack([np.zeros((2,2)),q*scale[:,None],np.eye(2)])
    # Recover by element energies to avoid subtracting the large clamp loads.
    reduced=np.diag([0.,FIRST*g])
    for j,op in gradients:
        f=op@maps[2*j:2*j+4]
        reduced+=f.T@f
    return reduced


def static():
    for d in (145,150,160,161,180):
        b=suspension(diameter_um=d)
        print('fiber size',d,*(f'{v:.10g}' for v in
              (b.length_m,b.clearance_mm,b.stress_mpa,b.bend_mm)))
    for n in (16,64,256,512):
        K=elements(n)
        Hz=np.sqrt(eigh(K,mass,eigvals_only=True))/(2*np.pi)
        error=abs(Hz-np.sqrt(roots)/(2*np.pi)).max()
        print('fiber mesh',n,*(f'{v:.10g}' for v in (*Hz,error)))
    assert error<2e-8
    beta=60e-6
    # Centered wheel. A clamped slope at the top does not fix the bottom.
    t=TENSION*ell/np.sinh(length/ell)*beta/h
    x=c*(beta+t)
    print('fiber slope offset um',*(f'{v:.10g}' for v in
          (1e6*x,1e6*(beta*length-x),1e6*((length+.75)*beta-x-.75*t))))
    temp=1.380649e-23*300
    print('fiber rms pm prad',*(f'{v:.10g}' for v in
          1e12*np.sqrt(temp*np.diag(np.linalg.inv(spring)))))
    # At fixed torsional stiffness length grows as the square of area.
    stress=TENSION*4/(np.pi*(150e-6)**2)
    lower=stress*np.sqrt(length/.18)*1e-6
    print('fiber stress floor MPa',f'{lower:.10g}')
    for freq in (0,.1,.550844,1,1.44113,2.):
        b=suspension(freq)
        print('fiber shake',freq,*(f'{v:.10g}' for v in
              (b.hub_nm,b.rock_urad,b.dipole_pnm,b.driven_yaw_nrad)))


def bounds():
    # Magnitudes for any smooth slew with the specified SI rate limits.
    nu=np.sqrt(roots-gamma**2/4)
    F=(abs(V.T@(np.array([dipole,0])+mass@equilibrium))*.0021
       +gamma*abs(V.T@mass@equilibrium)*.01)
    q=2*F/(gamma*nu)
    v=2*F/gamma*(1+gamma/(2*nu))
    acc=F+gamma*v+roots*q
    x,t=abs(V)@q
    a=(abs(V)@acc)[0]+abs(equilibrium[0])*.0021
    cost=dipole*(a+g*t)*1e12
    print('fiber slew',*(f'{v:.10g}' for v in (x*1e9,t*1e9,a*1e9,cost)))
    assert x<.9e-9 and t<10e-9 and cost<.030


def reversal():
    # Solve the original lab equations in both transverse directions.
    # Start at static equilibrium with the source at -pi/8.
    inv=np.linalg.inv(mass)
    tau=np.sqrt(2300.)
    def motion(time):
        x=time/tau
        w=np.pi/8-np.pi/4*(1+x)*np.exp(-x)
        v=np.pi/4*x*np.exp(-x)/tau
        a=np.pi/4*(1-x)*np.exp(-x)/tau**2
        n=np.array([np.sin(w),np.cos(w)])
        j=np.array([np.cos(w),-np.sin(w)])
        return n,j,j*a-n*v*v
    def rhs(t,y):
        q,v=y.reshape(2,2,2)
        n,_,acc=motion(t)
        a=-inv@(spring@q+dipole*np.array([acc,g*n]))-gamma*v
        return np.stack([v,a]).ravel()
    y=np.zeros(8)
    y[:4]=np.outer(equilibrium,motion(0)[0]).ravel()
    times=np.linspace(0,320,6401)
    last=None
    for dt in (.5,.25,.125):
        sol=solve_ivp(rhs,(0,320),y,method='DOP853',t_eval=times,max_step=dt,
                      rtol=1e-7,atol=2e-16)
        assert sol.success
        q,v=sol.y.reshape(2,2,2,-1)
        n,j,acc=motion(times)
        delta=q-equilibrium[:,None,None]*n
        a=-inv@(spring@delta.reshape(2,-1)+dipole*np.stack([acc,np.zeros_like(acc)]).reshape(2,-1))
        a=a.reshape(q.shape)-gamma*v
        torque=-dipole*1e12*((a[0]+g*q[1])*j).sum(axis=0)
        peak=np.linalg.norm(delta,axis=1).max(axis=-1)
        print('fiber reversal',dt,*(f'{v:.9g}' for v in (*list(peak*1e9),abs(torque).max())))
        assert abs(torque).max()<.030
        if last is not None:
            print('fiber change',dt,f'{abs(last-torque).max():.6g}')
        last=torque


def frozen():
    # Static, freely settled limit. Compare correct and rigid-axis spring choices.
    from mounts import grades
    from leveling import offset
    with tempfile.TemporaryDirectory() as d:
        binary=str(Path(d)/'loads.so')
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                        str(Path(__file__).with_name('leveling.cpp')),'-o',binary],check=True)
        force=CDLL(binary).loads
        ptr=np.ctypeslib.ndpointer(np.float64,ndim=2,flags='C_CONTIGUOUS')
        force.argtypes,force.restype=[c_int,c_int,ptr,ptr,c_double,c_int,ptr],None
        setup=offset(0)
        for sign,mutual in ((0,1),(1,1),(-1,1),(0,0)):
            def load(n,count,stride,data,mass,out):
                force(count,stride,data,setup,mass,mutual,out)
            buf=StringIO()
            with redirect_stdout(buf):
                bad,miss=grades(load,100,1,[8],shot=False,
                                spring=-sign*dipole*g*np.sin(60e-6)/1e-5)
            print('fiber frozen',sign,mutual,*buf.getvalue().split()[7:])
            if sign==0 and mutual:
                assert bad==miss==0
            else:
                assert bad>0


if __name__=='__main__':
    from suspension_bounds import verify
    verify()
    static()
    bounds()
    reversal()
    frozen()
