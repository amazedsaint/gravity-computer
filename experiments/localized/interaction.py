"""Finite-time quadratic response, not a full nonlinear trajectory."""
import os
import ctypes as ct
import numpy as np
from scipy.special import beta
from constraints import tt

lib = ct.CDLL(os.path.join(os.environ.get('SOLVER_DIR','.'),'interaction.so'))
vec = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
lib.inspect.argtypes = [vec,vec]
lib.inspect.restype = None
lib.mixed.argtypes = [ct.c_int,ct.c_int,ct.c_double,ct.c_double,ct.c_int,vec,vec,vec]
lib.mixed.restype = None
lib.centered.argtypes = lib.mixed.argtypes
lib.centered.restype = None
# Squared L2 norm of ONE unscaled extrinsic-curvature packet.
norm = 2*np.pi*(16/3*beta(2.5,17)-512/15*beta(3.5,16)+1024/15*beta(4.5,15))

def fields(x):
    out = np.empty(72)
    lib.inspect(np.asarray(x,dtype=float),out)
    return out.reshape(2,4,3,3)

def peak(x):
    return np.max(np.abs(x))

def validate():
    e = (1.,2.,3.)
    errors = np.zeros(6)
    for x in ([.3,-.15,.21,.11],[.02,.03,-.01,.48],[.78,.69,.1,1.2],
              [-.12,.22,.77,.88],[.33,-.04,.61,.35],[.0,.0,.0,.5]):
        x = np.array(x)
        h = 1.e-4
        v = fields(x)
        diff = np.array([(fields(x-2*d)-8*fields(x-d)+8*fields(x+d)-fields(x+2*d))/(12*h)
                        for d in np.eye(4)*h])
        check = fields(np.r_[x[:3],0])[1,0]
        lap = sum((fields(x+d)+fields(x-d)-2*v)*s/h**2
                  for s,d in zip([1,1,1,-1],np.eye(4)*h,strict=True))
        errors = np.maximum(errors,[peak(tt(*x[:3],e)-check),peak(np.trace(v,axis1=2,axis2=3)),
                            peak(np.einsum('niij->nj',v[:,1:])),
                            peak(diff[:3,:,0].transpose(1,0,2,3)-v[:,1:]),
                            peak(diff[3,0,0]-v[1,0]),peak(lap[:,0])])
    print("t=0 TT, trace, div, spatial gradients, dt S=C, wave residual",errors)
    assert max(errors[:3])<1.e-10 and max(errors[3:5])<1.e-8 and errors[5]<2.e-5

def coefficient(n, k, tilt, T=2.25, angle_factor=4, centered=False):
    z,w=np.polynomial.legendre.leggauss(n)
    out=np.empty(2)
    fn = lib.centered if centered else lib.mixed
    fn(n,angle_factor*n,T,1./k,int(tilt),(z+1)/2,w/2,out)
    return out/(norm/k)

def main():
    validate()
    ratio=norm/(2*np.pi*beta(1.5,11)/720)
    print("Template norm squared, norm squared divided by integral of scalar seed",norm,ratio)
    print("Coefficient of epsilon^2 A B in each signed K projection at T=2.25")
    print("A=(-1)^a, B=(-1)^b. Columns k, n, low y, high y, k^4 times each")
    for k in (1,2,4,8,16,32):
        sym=peak(coefficient(16,k,False,centered=True,angle_factor=1))
        print("reflection control",k,sym)
        assert sym<1.e-11
        assert peak(coefficient(16,k,True,T=.55,centered=True,angle_factor=1))<1.e-11
        rows=[]
        for n in (24,32,40,52):
            a=coefficient(n,k,True,centered=True,angle_factor=1)
            print(k,n,*(f"{x:.9e}" for x in (*a,*(k**4*a))),flush=True)
            rows.append(a)
        rel=peak(rows[-2]/rows[-1]-1)
        assert rel<.01 and max(rows[-1])<0
        if k<=4:
            m=36 if k<4 else 52
            check=coefficient(m,k,True)
            cross=peak(check/rows[-1]-1)
            print("prolate", k, m, *check,"max relative difference",cross)
            assert cross<.02
        # All other Walsh coefficients may be adjusted freely. Saturating
        # the bound is optimistic, even before considering orthogonal errors.
        for eps in (.01,.1):
            target=eps/2
            want=eps*eps*rows[-1]
            print("quadratic model k epsilon required_mixed actual_low actual_high optimistic_floor",
                  k,eps,target,*want,min(abs(target-want)/eps))
    print("Localized response checks passed. Higher-order remainder uncontrolled.")

if __name__=="__main__":
    main()
