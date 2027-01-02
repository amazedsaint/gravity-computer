"""Two consecutive additions with retained mechanical motion, yaw and gated light."""
from ctypes import CDLL, c_int
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from scipy.linalg import expm
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer import line_budget
from gravity_computer.carry import prepare, program, logic, recover, LEVEL, BIAS, K
from gravity_computer.thermal import line_bath, KB
from gravity_computer.yaw import gravity
from speed import expose

N = 35
M = 2*N+1
WORDS = [(15,0,1),(3,5,0)]
ROWS = program(4)


def simulate(load, dt, noise, start, drive, skew, shot, archive):
    # Exact linear response at frozen forcing. Use a half-step predictor.
    half = expm(drive*dt/2)
    full = half@half
    rng = np.random.default_rng(728)
    x = start.copy()
    index = 0
    samples = []
    for word in WORDS:
        bits = prepare(4,*word)
        goal,trace = logic(bits,ROWS)
        h = np.where(bits,16.,-16.)
        read,write = [],[]
        for phase in range(130):
            sites = ROWS[phase//2] if phase%2 and phase<129 else {}
            ids = list(sites)
            def step(y,latch,mat,delta,inc):
                z = np.tanh(latch)
                if phase==129:
                    z.fill(0.)
                cmd,ref = LEVEL*z,16*z
                cmd[ids],ref[ids] = BIAS,0.
                if load:
                    torque = np.empty(N)
                    load(N,y,torque)
                    cmd += torque
                return (mat[:2*M,:2*M]@x+mat[:2*M,2*M:]@cmd+inc,
                        ref+(h-ref)*np.exp(-10*delta))
            window = []
            for i in range(round(34/dt)):
                if ids and i>=round(33/dt):
                    window.append(x[:2*N])
                e = noise[index]
                mid,latch = step(x,h,half,dt/2,e)
                x,h = step(mid,latch,full,dt,half[:2*M,:2*M]@e+noise[index+1])
                index += 2
            if ids:
                data = np.stack([*window,x[:2*N]])[:,None,:]
                h[ids] = list(sites.values())*expose(data,ids,N,dt,skew,rng if shot else None)[0]
                read.extend(h[ids])
            elif 0<phase<129:
                write.extend(x[list(ROWS[phase//2-1])])
            if phase==128:
                end = x[:N].copy()
        sign = np.where(trace,1.,-1.)
        errors = abs(write-LEVEL*sign)
        labels = end>0
        misses = np.count_nonzero(errors>.001)
        bad = np.count_nonzero(labels!=goal)
        value = (1<<np.arange(4))@labels[1:-2:8]+16*labels[-2]
        if load and skew==.8:
            assert not misses and not bad and recover(labels)==(*word,sum(word))
            assert min(read*sign)>10 and max(abs(end-np.where(goal,LEVEL,-LEVEL)))<.001
        else:
            assert misses and bad
        print('line trial',dt,int(bool(load)),skew,int(shot),*word,misses,bad,value,
              f'{min(read*sign):.6f}',f'{max(errors):.7g}',f'{max(abs(x[:N]))*1e6:.6f}',flush=True)
        if archive:
            for i,(target,level,angle) in enumerate(zip(trace,read,write)):
                print('line sample',*word,i+1,int(target),f'{level:.8f}',f'{angle:.12f}')
        samples.append([read,write])
    assert index==len(noise)
    return np.array(samples)


def replay(load):
    ptr = np.ctypeslib.ndpointer(np.float64,ndim=1,flags='C_CONTIGUOUS')
    load.argtypes,load.restype = [c_int,ptr,ptr],None
    rng = np.random.default_rng(384)
    for _ in range(5):
        q = rng.uniform(-.5,.5,7)
        ref = np.empty(7)
        load(7,q,ref)
        np.testing.assert_allclose(ref,gravity(q)/K,atol=1e-17)
    p = line_budget(words=len(WORDS))
    assert p.writes==sum(map(len,ROWS))*len(WORDS)
    a,c,d = line_bath(N,p.frame_kg_m2,rates=np.linspace(.9999,1.0001,N))
    assert np.linalg.norm(a@c+c@a.T+d)<1.e-25
    mat = np.zeros((2*M+N,2*M+N))
    mat[:2*M,:2*M] = a
    mat[M:2*M,2*M:] = c[M:,M:M+N]*K/(KB*300)
    start = np.linalg.cholesky(c)@rng.standard_normal(2*M)
    phi = expm(a/4)
    cov = c-phi@c@phi.T
    noise = rng.standard_normal((4420*len(WORDS)*4,2*M))@np.linalg.cholesky((cov+cov.T)/2).T
    fine = simulate(load,.5,noise,start,mat,.8,False,False)
    simulate(load,.5,noise,start,mat,.8,True,True)
    simulate(None,.5,noise,start,mat,.8,True,False)
    simulate(load,.5,noise,start,mat,100.,True,False)
    coarse = simulate(load,1.,noise[::2]@phi.T+noise[1::2],start,mat,.8,False,False)
    change = abs(fine-coarse).max(axis=(0,2))
    print('line refinement',*(f'{u:.8g}' for u in change))
    assert change[0]<.1 and change[1]<1.e-6


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        binary = str(Path(d)/'loads.so')
        subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-shared','-fPIC',
                        str(Path(__file__).with_suffix('.cpp')),'-o',binary],check=True)
        replay(CDLL(binary).loads)
