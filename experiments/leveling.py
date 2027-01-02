"""Verify placement guards, differentiate the full potential, then run a live fork."""
from ctypes import CDLL, c_int, c_double
from fractions import Fraction as F
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
import subprocess
import tempfile
import numpy as np
from mounts import grades, SHELL_KG, K
from gravity_computer import leveling
from gravity_computer.leveling import _costs


def offset(tilt,mg=1):
    # Offset each pin two microns along the rail with alternating sign.
    setup = np.zeros((7,5))
    setup[:,0] = 2e-6*(-1.)**np.arange(7)
    setup[:,3] = tilt*1e-6
    setup[:,4] = mg*1e-6
    return setup


def potential(q,setup):
    # Independent complex-step check. Energies in pJ. Pair ± tips in the
    # terrestrial potential to avoid cancellation at high common loads.
    a=q[:,None]+np.arange(8)*np.pi/4
    s,c=np.sin(setup[:,3,None]),np.cos(setup[:,3,None])
    x=.1*np.sin(a)
    tips=np.stack((x*c,.1*np.cos(a),-x*s),axis=-1)
    axis=np.hstack((s,0*s,c))
    p=np.concatenate((tips,axis[:,None,:]*np.array([.25,.75,-.75])[None,:,None]),axis=1)
    p+=setup[:,None,:3]
    p[:,:,0]+=np.arange(7)[:,None]*.25
    m=np.tile([.45,.05]*4+[2,SHELL_KG,.00268*SHELL_KG/.023],(7,1))
    m[:,0]+=setup[:,4]
    m[:,4]-=setup[:,4]
    i,j=np.triu_indices(7,1)
    dist=np.sqrt(((p[i,:,None]-p[j,None,:])**2).sum(axis=-1))
    earth=-.2*9.80665e12*np.dot(setup[:,4]*s[:,0],np.sin(q))
    return earth-66.743*np.sum(m[i,:,None]*m[j,None,:]/dist)


def fixtures():
    # Static spring offsets in microradians. Recenter each local frame.
    edge=np.diff(np.eye(7),axis=0)
    spring=np.eye(7)+.05*edge.T@edge
    ground=np.array([2,-2,1,-2,1,2,-2])
    rest=np.array([5,-5,5,-5,5,-5])
    yaw=np.linalg.solve(spring,ground+.05*edge.T@rest)
    residual=yaw-ground+.05*edge.T@(edge@yaw-rest)
    assert abs(yaw).max()<=2.5 and abs(residual).max()<1e-14
    print('level preload urad',f'{abs(yaw).max():.10f}')
    # Screening estimate for a load-bearing circular fiber, with no arm mass.
    d=.0002
    length=np.pi*161e9*d**4/(32*K)
    mg=(2+.00268*SHELL_KG/.023)*9.80665
    stress=4*mg/(np.pi*d**2)
    period=2*np.pi*np.sqrt(length/9.80665)
    accel=leveling().remaining_pnm*1e-12/(.2e-6)
    print('level fiber m MPa s drift_um',*(f'{x:.9g}' for x in
          (length,stress/1e6,period,3*length)))
    print('level translation um/s2 um_at_1Hz',f'{accel*1e6:.7g}',f'{accel*1e6/(2*np.pi)**2:.8g}')


def compensate(force):
    from mount_bounds import forced
    buf=StringIO()
    with redirect_stdout(buf):
        forced(F('.00002'))
    print('level extended guard',*buf.getvalue().splitlines()[1].split()[6:])
    static=sum(_costs(2,0,1)[:2])+F('.60')
    earth=_costs(0,60,1)[2]
    residual=earth*F('.395')**2/2
    assert static+earth<200 and static+residual+1<F('14.5845')
    assert F('.394')+F('1.28')*F('.000120')+F('1e-6')<F('.395')
    print('level spring pNm',*(f'{float(x):.10g}' for x in
          (earth,residual,static+residual,static+earth)))
    for t,factor,mutual in [(60,0,1),(60,1,1),(-60,1,1),(60,1,0),(60,-1,1)]:
        setup=offset(t)
        angle=t*1e-6
        # Rotate the whole nominal rail, then shift pins along the lab x axis.
        setup[:,0]+=.25*np.arange(7)*(np.cos(angle)-1)
        setup[:,2]-=.25*np.arange(7)*np.sin(angle)
        spring=-factor*.2e-6*9.80665*np.sin(angle)/K
        def load(n,count,stride,data,mass,out):
            force(count,stride,data,setup,mass,mutual,out)
        buf=StringIO()
        with redirect_stdout(buf):
            bad,miss=grades(load,100,1,[8],shot=True,spring=spring)
        print('level common',t,factor,mutual,*buf.getvalue().split()[7:],flush=True)
        if factor==1 and mutual:
            assert bad==miss==0
        else:
            assert bad>0


def check(force):
    fixtures()
    ptr=np.ctypeslib.ndpointer(np.float64,ndim=2,flags='C_CONTIGUOUS')
    force.argtypes,force.restype=[c_int,c_int,ptr,ptr,c_double,c_int,ptr],None
    costs=_costs(2,3,1)
    assert all(x<y for x,y in zip(costs,map(F,('4.081','.047','5.884'))))
    for t in (0,3,5,6,60):
        v=leveling(tilt_urad=t)
        print('level budget',t,v.geometry_pnm,v.redistribution_pnm,v.weight_pnm,
              v.reserved_pnm,v.remaining_pnm)
    rng=np.random.default_rng(239)
    error=0
    for j in range(10):
        setup=offset(3)*rng.uniform(-1,1,(7,5))
        setup[:,1:3]=rng.uniform(-1e-6,1e-6,(7,2))
        q=rng.uniform(-.4,.4,7)
        ref=np.array([-potential(q+1e-15j*v,setup).imag/1e-15 for v in np.eye(7)])
        out=np.empty((1,7))
        force(1,7,q[None],setup,SHELL_KG,1,out)
        error=max(error,abs(ref-out[0]*K*1e12).max())
    print('level gradient pNm',f'{error:.3g}')
    assert error<1e-9
    for t,mg,mutual,steps in [(3,1,1,[8,4]),(3,1,0,[8]),(60,1,1,[8,4]),
                                (-60,1,1,[8]),(60,0,1,[8])]:
        setup=offset(t,mg)
        def load(n,count,stride,data,mass,out):
            assert n==7
            force(count,stride,data,setup,mass,mutual,out)
        buf=StringIO()
        with redirect_stdout(buf):
            failures=grades(load,100,1,steps,shot=False)
        for line in buf.getvalue().splitlines():
            row=line.split()
            if row[1]=='trial':
                print('level trial',t,mg,mutual,row[4],*row[7:],flush=True)
            else:
                print('level refinement',t,*row[3:])
        if not mutual:
            assert failures==(36,36)
        elif t==3 or not mg:
            assert failures==(0,0)
        else:
            assert failures[0]>0


    compensate(force)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        binary=str(Path(d)/'level.so')
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                        str(Path(__file__).with_suffix('.cpp')),'-o',binary],check=True)
        check(CDLL(binary).loads)
