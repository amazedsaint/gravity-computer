"""Frozen two-pulse designs, independent ray integration and waveform controls."""
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.transport import (
    CONTROLS, START, END, PROBE, LIGHT, G0, TARGET, profile, propagate,
    received, score, tune,
)


def geodesics(a,b,t):
    # Four separate world lines. Evolve the null constraint for v, without
    # using a phase, an inverse Jacobi matrix or a focusing law on the flight.
    p=np.array([[1.,0.],[-1.,0.],[0.,PROBE[1]],[0.,-PROBE[1]]])
    x=p*t.phase_distance
    v=END-.5*np.sum(p*x,axis=1)
    initial=np.column_stack([x,-p,v]).ravel()

    def deriv(u,z):
        rows=z.reshape(4,5)
        x,s=rows[:,:2],rows[:,2:4]
        acc=x*np.array([1.,-1.])*profile(u,a,b)
        speed=.5*np.sum(s*s+x*acc,axis=1)
        return np.column_stack([s,acc,speed]).ravel()

    sol=solve_ivp(deriv,(START,END),initial,method='DOP853',max_step=1/256,
                  rtol=1e-12,atol=1e-14)
    assert sol.success
    final=sol.y[:,-1].reshape(4,5)
    s=final[:,2:4]
    ell=np.repeat(LIGHT,2)
    freq=ell*(2+np.sum(s*s,axis=1))/4
    k=np.column_stack([freq,-s*ell[:,None]/np.sqrt(2),ell-freq])
    k[2:]*=-1
    desired=np.array([[1,1,0,0],[1,-1,0,0],[-.625,0,-.5,.375],[-.625,0,.5,.375]])
    errs=np.array([abs(final[:,:2]).max(),abs(final[:,4]-END).max(),
                   abs(k-desired).max(),abs(k.sum(0)-desired.sum(0)).max()])
    print('DOP853 max |X| |v-2| |k-target| |sum-target|',*('%.2e'%e for e in errs))
    assert max(errs)<1e-9


def fmt(x):
    return ' '.join(f'{y:.10g}' for y in x)


def main():
    print('C^7 pulses, width .25, start -.25, reception u=v=2, input .75')
    print('target scale',fmt(TARGET),'gain %.12g'%G0,
          'ray-normal flux ratios',fmt(G0**2*np.array([4/3,5/6])**2))
    print('Clock: 1024 cycles per phase unit, 4097 samples, fixed G and no refit')
    for i,(a,b) in enumerate(CONTROLS):
        t=propagate(a,b,1024)
        assert max(abs(np.array(tune(i,steps=512))-[a,b]))<1e-11
        print('branch',i,'controls',a,b)
        print('offsets',fmt(t.launch_offset),'v launches',fmt(END-.5*PROBE*t.launch_offset))
        print('B',fmt(t.B),'C',fmt(t.C),'rates',fmt(t.deformation),'future zero %.9f'%t.caustic)
        geodesics(a,b,t)
        print('RK4 per pulse: max scale error, max ratio error, max determinant defect')
        for n in [16,32,64,128,256,512,1024]:
            z=propagate(a,b,n)
            err=abs(z.A-TARGET).max()
            freq=abs(z.ratio-[4/3,5/6]).max()
            det=abs(z.A*z.D-z.B*z.C-1).max()
            print(n,'%.3e %.3e %.3e'%(err,freq,det))
            assert z.sampled_min>.70 and (n<128 or max(err,freq,det)<1e-8)
        print('control: ratios, gain, 16-cycle errors')
        for name,u,v in [('flat',0.,0.),('first',a,0.),('second',0.,b),('both',a,b)]:
            z=propagate(u,v,1024)
            print(name,fmt(z.ratio),'%.9f'%z.gain,fmt(score(t,z)))
        print('cycles: X error, Y error, worst change with 8193 samples')
        for cycles in [4,8,16,32,64,128]:
            e=score(t,t,cycles)
            diff=max(abs(e-score(t,t,cycles,samples=8193)))
            print(cycles,fmt(e),'%.3e'%diff)
            assert (max(e)<.04)==(cycles<=32) and diff<1e-9
        time=np.linspace(-16/1024,16/1024,4097)
        raw=[]
        for j in (0,1):
            d,h=received(time,t,t,j)
            raw.append(np.linalg.norm(G0*h-d)/np.linalg.norm(d))
        print('16 cycles, unit reference',fmt(raw))
        assert min(raw)>.12
        for dx in [.001,.005,.01]:
            print('offset',dx,'worst over signs',
                  fmt(np.maximum(score(t,t,offset=dx),score(t,t,offset=-dx))))
        for ppm in [1,5,10]:
            for sign in [1,-1]:
                z=propagate(a*(1+ppm*1e-6),b*(1+sign*ppm*1e-6),1024)
                print('area ppm',ppm,ppm*sign,'errors',fmt(score(t,z)))
    print('All transport checks passed.')


if __name__=='__main__':
    main()
