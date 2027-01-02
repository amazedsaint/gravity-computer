"""Free light, driven bar and pressure response in the same clock units."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.bar import response, pulse, C, L, SPEED
from gravity_computer.bundle import disturbance
from gravity_computer.impulse import X0, OMEGA


def main():
    print('lag, copies, fraction moved, free, end shift, supported (all in X0)')
    diff = refine = alias = 0.
    for copies,f in [(12,0.),(12,1.e-6),(6,0.),(4,0.)]:
        kw = dict(copies=copies,imbalance=f)
        for lag in range(1,5):
            a,b = response(lag,**kw)
            print(lag,copies,f,*(f'{v:+.9f}' for v in (a,b,a+b)))
            diff = max(diff,abs(a-disturbance(lag,**kw)))
            for n in (12,48):
                trial = response(lag,nodes=n,**kw)
                refine = max(refine,abs(a+b-sum(trial)))
            alias = max(alias,abs(a+b-sum(response(lag,split=False,**kw))))
    print('free vs harmonic, refinement, unresolved front (max abs)',
          *(f'{a:.2e}' for a in (diff,refine,alias)))
    assert diff<2.e-9 and refine<2.e-9 and alias>1.e-7
    print('speed m/s, fraction moved, peak magnitude on 52 sample times, lag')
    for speed in [500.,2000.,5000.]:
        for f in [0.,1e-6,3e-6]:
            values = [(abs(sum(response(t,speed=speed,imbalance=f))),t)
                      for j in range(1,5) for t in np.linspace(j-.06,j+.06,13)]
            peak,when = max(values)
            print(int(speed),f,f'{peak:.8f} {when:.2f}')
            if speed==2000.:
                assert (peak<.005)==(f<3.e-6)
    print('lag, rod plateau, critical oscillator relative to peak')
    for t in (1.,2.,3.,4.,5.,6.,7.):
        print(int(t),f'{pulse(t):+.3f}',f'{t*np.exp(1-t):.6f}')
    # Odd-quarter modes give an independent Fourier representation.
    m = np.arange(1,40000,2)
    lag = np.array([1.,2.,3.,4.,5.,6.,7.])
    series = np.sum(4/np.pi*np.sin(np.outer(lag,m))/m,axis=1)
    err = np.max(abs(series-[pulse(t) for t in lag]))
    print('20000 modes vs plateaus max abs',f'{err:.3e}')
    assert err<.0002 and pulse(4.)<0
    for area in (1.e-12,1.e-6):
        z = 2500*area*SPEED
        x = X0/np.sqrt(3)
        energy = C*z*x/2
        print('area m2, impedance kg/s, end energy J, peak strain',
              area,z,f'{energy:.6g}',f'{2*x*C/(.03*SPEED):.6g}')
    print('echo time us, lag',2*L/SPEED*1e6,2*L*OMEGA/SPEED)


if __name__=='__main__':
    main()
