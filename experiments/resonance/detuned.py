"""Cross-check rotating coordinates, canonical RK4, and overlap controls."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.detuning import transfer, mismatch, trim, PORTS, W
from gravity_computer.exchange import SEED, STOP, POINT, COEFF, VERTICES, depleted


def energy(z,k,off):
    n = abs(z)**2
    mix = sum(c*z[a]*z[b]*(z[i]*z[j]).conjugate()
              for c,(a,b,i,j) in zip(COEFF,VERTICES))
    return 2*mix.real+k/2*(n@n)+off@n


def independent(x,k,off,steps):
    # Explicit three pair products and fixed-step real-time updates.
    def field(z):
        s,d,h,r,f,t = z
        a,b,c = COEFF
        out = np.array([
            d*(a.conjugate()*r*h.conjugate()+b.conjugate()*t*f.conjugate()),
            s*(a*h*r.conjugate()+b*f*t.conjugate()),
            r*((a*s).conjugate()*d+(c*t).conjugate()*f),
            h*(a*s*d.conjugate()+c*t*f.conjugate()),
            t*((b*s).conjugate()*d+c*h*r.conjugate()),
            f*(b*s*d.conjugate()+(c*h).conjugate()*r)])
        return -1j*(out+(off+k*abs(z)**2)*z)
    y = np.array([1,x,POINT[1],0,.7,0],complex)
    dt = STOP/steps
    for _ in range(steps):
        a = field(y)
        b = field(y+dt*a/2)
        c = field(y+dt*b/2)
        d = field(y+dt*c)
        y += dt*(a+2*b+2*c+d)/6
    return y


def main():
    print('kappa, trim, seed, magnitudes, action/energy residuals, rotating discrepancy')
    for k in (0.,.1,.38,1.,4.):
        for corrected in (False,True):
            off = trim(k if corrected else 0.)
            for x in (.646,SEED,.714):
                z0 = np.array([1,x,POINT[1],0,.7,0],complex)
                z = transfer(x,kappa=k,offsets=off)
                y = transfer(x,kappa=k,offsets=off,reduced=True)
                n = abs(z)**2
                act = max(abs(n-abs(z0)**2-W@n[PORTS]))
                en = abs(energy(z0,k,off)-energy(z,k,off))
                diff = max(abs(abs(z)-abs(y)))
                print(k,int(corrected),x,*(f'{a:.8f}' for a in abs(z[PORTS])),
                      *(f'{a:.2g}' for a in (act,en,diff)))
                assert act<2.e-7 and en<2.e-5 and diff<2.e-7
                if k==1 and corrected:
                    assert max(abs(abs(z[PORTS])-SEED))<.028
    for off in (trim(0.),trim(1.)):
        z = transfer(kappa=1.,offsets=off,tol=1.e-13)
        err = [max(abs(independent(SEED,1.,off,m)-z)) for m in (128,256,512,1024,2048)]
        print('RK4 max field discrepancies 128..2048',*(f'{e:.4g}' for e in err))
        assert err[-1]<1.e-7 and err[0]>3000*err[-1]
    print('Delay (+d,-d) in units of interaction time, magnitudes')
    for lag in (0.,.001,.01,.02,.05,.1,.2,.5,1.):
        z = transfer(delays=[0.,lag,-lag])
        print(lag,*(f'{a:.8f}' for a in abs(z[PORTS])))
        if lag==0.:
            assert max(abs(z-depleted(STOP,SEED,POINT)))<1.e-8
        if lag>=.05:
            assert max(abs(abs(z[PORTS])-SEED))>.034
    rates = np.array([1.,2.,3.,2.,-3.,-4.])
    assert not mismatch(rates).any()
    ref = transfer()
    shifted = transfer(offsets=rates)
    assert max(abs(ref*np.exp(-1j*rates*STOP)-shifted))<1.e-8
    print('Zero mismatch, physical receiver phase offsets rad',*(f'{a:.8f}' for a in
          np.angle(shifted[PORTS]/ref[PORTS])))


if __name__=='__main__':
    main()
