"""Thermal fork with seven independently twisting hubs and timed photon counts."""
from ctypes import CDLL, c_int, c_double
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from scipy.linalg import expm
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.mounts import mounted_bath, SHELL_KG
from gravity_computer.yaw import gravity, target, initial, FORK, BIAS, K, LEVEL
from speed import expose

N = 7
P = slice(2*N,3*N)
SIGNS = target()
RATES = np.linspace(.9999,1.0001,N)


def grades(load, omega, damping, steps, coupling=True, shot=True, raw=False, spring=0.):
    link = omega**2/20
    a,c,d,f = mounted_bath(N,omega,link,damping,RATES)
    assert np.linalg.norm(a@c+c@a.T+d)<1e-24
    mat = np.zeros((8*N,8*N))
    mat[:6*N] = np.hstack((a,f))
    base = expm(mat/32)
    phi = base[:6*N,:6*N]
    cov = c-phi@c@phi.T
    rng = np.random.default_rng(1203)
    start = rng.standard_normal((16,6*N))@np.linalg.cholesky(c).T
    noise = rng.standard_normal((272*32,16,6*N))@np.linalg.cholesky((cov+cov.T)/2).T
    last = None
    for sub in (16,8,4):
        dt = 1/sub
        full = base@base
        if sub in steps:
            count = np.random.default_rng(1271) if shot else None
            x = start.copy()
            h = np.where(initial(False),16.,-16.)
            ix = 0
            reads, writes, peaks, speeds = [],[],[],[]
            for phase in range(8):
                ids = list(FORK[phase//2]) if phase in (1,3,5) else []
                window = []
                def flow(y,latch,inc,step,delta):
                    z = np.tanh(latch)
                    if phase==7:
                        z.fill(0.)
                    cmd,ref = LEVEL*z,16*z
                    cmd[:,ids],ref[:,ids] = BIAS,0.
                    cmd += spring
                    g = np.zeros_like(cmd)
                    if coupling:
                        load(N,len(y),6*N,y,SHELL_KG,g)
                    return (np.hstack((x,cmd,g))@step[:6*N].T+inc,
                            ref+(h-ref)*np.exp(-10*delta))
                for j in range(34*sub):
                    if ids and j>=33*sub:
                        window.append(x)
                    e = noise[ix]
                    y,b = flow(x,h,e,base,dt/2)
                    x,h = flow(y,b,e@phi.T+noise[ix+1],full,dt)
                    ix += 2
                    peaks.append(np.max(abs(x[:,P])))
                if ids:
                    data = np.stack([*window,x])
                    diff = data[:,:,:2*N]-np.tile(data[:,:,P],(1,1,2))
                    h[:,ids] += expose(diff,ids,N,dt,.8,count)
                    reads.append(h[:,ids])
                    vel = data[:,:,3*N:5*N]-np.tile(data[:,:,5*N:],(1,1,2))
                    speeds.append(abs(vel[:,:,np.r_[ids,np.add(ids,N)]]).max())
                if phase in (2,4,6):
                    writes.append(x[:,list(FORK[phase//2-1])])
            assert ix==len(noise)
            read,write = np.hstack(reads),np.hstack(writes)
            bad = np.count_nonzero(write*SIGNS<0)
            miss = np.count_nonzero(abs(write-LEVEL*SIGNS)>.001)
            print('mount trial',omega,damping,dt,int(coupling),int(shot),bad,miss,
                  *(f'{r:.8g}' for r in (np.min(read*SIGNS),abs(write-LEVEL*SIGNS).max(),
                    max(peaks),max(speeds)*1e6/np.sqrt(2300))),flush=True)
            if raw:
                for i in range(16):
                    print('mount word',format(i,'04b'),*(f'{v:.7f}' for v in read[i]*SIGNS[i]),
                          *(f'{v:.10f}' for v in write[i]))
            if last is not None:
                delta = abs(last-[read,write]).max(axis=(1,2))
                print('mount refinement',omega,dt,*(f'{r:.7g}' for r in delta))
            last = np.stack([read,write])
        if sub==min(steps):
            break
        noise = noise[::2]@phi.T+noise[1::2]
        base = full
        phi = base[:6*N,:6*N]
    return bad,miss


def replay(load):
    ptr = np.ctypeslib.ndpointer(np.float64,ndim=2,flags='C_CONTIGUOUS')
    load.argtypes,load.restype = [c_int,c_int,c_int,ptr,c_double,ptr],None
    q = np.random.default_rng(803).uniform(-.55,.55,(16,N))
    u = np.empty_like(q)
    load(N,16,N,q,0,u)
    np.testing.assert_allclose(u,gravity(q)/K,atol=1e-17)
    assert grades(load,100,1,[16,8,4],shot=False)==(0,0)
    assert grades(load,100,1,[8],raw=True)==(0,0)
    assert grades(load,100,1,[8],coupling=False)==(36,36)
    assert grades(load,1,.02,[16,8,4],shot=False)==(0,80)
    assert grades(load,1,.02,[8])==(0,80)
    assert grades(load,.3,.02,[8])[0]>0
    assert grades(load,2,.02,[8])==(0,0)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        binary = str(Path(d)/'mounts.so')
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                        str(Path(__file__).with_suffix('.cpp')),'-o',binary],check=True)
        replay(CDLL(binary).gravity)
