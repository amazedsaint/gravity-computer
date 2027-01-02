"""Independent quadrature for four coherent timing patches on a finite disk."""
from fractions import Fraction as F
from math import pi,sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.special import j0,j1
from scipy.integrate import quad
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer import pilot_array
from gravity_computer.array import _bounds


def check():
    alpha=F('.000999')
    # t(r) = r² (1+sqrt(1-alpha²))/(1+sqrt(1-alpha² r²)).
    # Bound the difference from r² by rationalizing the square roots.
    assert F('.999')**2<1-alpha**2*F('1.21')
    assert F('1.21')*alpha**2/(F('1.998')*F('1.999'))<F('1e-6')
    assert F(4,3)*(F('.005001')**2)<F('.0058')**2
    assert F('.174')**2>F('.03')+4*F('.0001')/3
    assert F(4,3)*F('.174002')**2+F(2,3)*F('.02')<F('.232')**2
    for s in [.1,.15,.16,.5,1.,1.67,2.]:
        d,b,h,lo,hi,sigma,e=_bounds(F(str(s)))
        assert sigma>e and hi-lo<F('1e-18')
        def integrate(k):
            return quad(lambda u:2*j1(u)**2*j0(k*u)/u,0,s,epsabs=1e-14)[0]
        ref=[integrate(k) for k in [0,10,sqrt(300)]]
        assert max(abs(x-float(y)) for x,y in zip(ref,(d,b,h)))<2e-15
        r=pilot_array(s)
        print('array disk',s,*(f'{x:.10g}' for x in vars(r).values()))
    # A fixed physical disk can use concentric subdisks over the band
    # with the same dimensionless projection after frequency-dependent scaling.
    assert F('.15')*F('299792.458')/(2*F('3.14159')*F('899.1')*F('.0000999'))<80000


def grid(n,m):
    y,w=np.polynomial.legendre.leggauss(n)
    z=np.sqrt((y+1)/2)[:,None]*np.exp(2j*pi*np.arange(m)/m)
    return np.column_stack((z.real.ravel(),z.imag.ravel())),np.repeat(w/(2*m),m)


def geometry(v):
    r2=(v*v).sum(axis=1)
    alpha=.000999
    t=r2*(1+sqrt(1-alpha**2))/(1+np.sqrt(1-alpha**2*r2))
    return np.column_stack([1-t,(t[:,None]+2*v@CENTERS[1:].T)/3])


phi=2*pi*np.arange(3)/3
CENTERS=np.vstack(([0,0],np.stack([np.cos(phi),np.sin(phi)],axis=1)))


def fit(s,n):
    # Full two-dimensional integral, no Bessel functions or interpolation
    # of intensity measurements. Locations in units of aperture radius.
    x,w=grid(n,4*n)
    u,weights=grid(n//2,2*n)
    B=np.zeros((len(x),4),complex)
    A=[]
    for p in CENTERS:
        v=p+.1*u
        plane=(s/2*np.sqrt(w))[:,None]*np.exp((10j*s)*(x@v.T))*weights
        A.append(plane.sum(axis=1))
        B+=plane@geometry(v)
    A=np.column_stack(A)
    P=np.linalg.qr(A)[0].conj().T
    D=P@B
    model=pilot_array(s)
    g=A.conj().T@A
    check=np.array([[model.self_energy,model.center_ring,model.center_ring,model.center_ring],
                    [model.center_ring,model.self_energy,model.ring_pair,model.ring_pair],
                    [model.center_ring,model.ring_pair,model.self_energy,model.ring_pair],
                    [model.center_ring,model.ring_pair,model.ring_pair,model.self_energy]])
    error=np.max(abs(g-check))
    gain=1/np.linalg.svd(D,compute_uv=False)[-1]
    # Coherent continuum of directional delays with four nodal coefficients.
    coeff=np.array([1.,2.,3.,4.])
    y=P@(B@coeff)
    recovery=np.linalg.solve(D,y)
    naive=np.linalg.solve(P@A,y)
    raw=A.conj().T@A[:,0]/g[0,0]
    values=[error,gain,max(abs(naive-coeff)),max(abs(recovery-coeff)),abs(raw[1])]
    print('array fit',s,n,*(f'{v:.10g}' for v in values))
    assert max(abs(recovery-coeff))<1e-10
    if n>=16:
        assert gain<model.affine_gain_upper and error<1e-11
        assert values[2]>.001
    return D.conj().T@D


if __name__=='__main__':
    check()
    for size in (.15,.5,1.):
        prev=None
        for n in [8,16,24]:
            mat=fit(size,n)
            if prev is not None:
                print('array change',size,n,f'{abs(mat-prev).max():.5g}')
                if n==24:
                    assert abs(mat-prev).max()<1e-11
            prev=mat
