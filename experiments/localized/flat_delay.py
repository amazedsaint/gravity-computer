"""Independent linear prediction at the origin for a displaced D seed."""
from fractions import Fraction as Q
from math import factorial, sqrt

import numpy as np


def moment(k, m):
    return Q(factorial(k)*factorial(m), factorial(k+m+1))


def scaled(t, distance):
    """Exact sqrt(3) K_xy / p for a positive pump at z=+D in flat linear theory."""
    t, D, a = Q(t), Q(distance), Q(1,2)
    if D <= a or t < 0:
        raise ValueError("D > 1/2 and t >= 0 required")
    if abs(t-D) >= a:
        return Q(0)
    # Change polar variable to y in [0,1]. L = b(1-y), Z = r + s*y.
    r, dr = (t-D)/a, 1/a
    b, db = 1-r*r, -2*r*dr
    s, ds = -a*b/(2*D), -a*db/(2*D)
    # Average the cubic Z(8-12L+8Z²) against (1-y)^7 and differentiate.
    def linear(m):
        return (r*moment(0,m)+s*moment(1,m), dr*moment(0,m)+ds*moment(1,m))
    u, du = linear(7)
    v, dv = linear(8)
    w = (r**3*moment(0,7) + 3*r*r*s*moment(1,7)
         + 3*r*s*s*moment(2,7) + s**3*moment(3,7))
    dw = 3*sum(c*(dr*moment(k,7)+ds*moment(k+1,7))
               for k,c in enumerate((r*r,2*r*s,s*s)))
    f = 8*(u+w)-12*b*v
    df = 8*(du+dw)-12*(db*v+b*dv)
    return a*a/(2*D)*b**7*(8*db*f+b*df)


def prediction(t, distance):
    return float(scaled(t,distance))/sqrt(3)


def origin(xyz,n,field):
    """Cubic interpolation to the origin from 4³ cell centers, leading axis is time."""
    index = np.rint(n*xyz+1.5).astype(int)
    active = np.all((index>=0)&(index<4),axis=1)
    assert active.sum()==64 and np.unique(index[active],axis=0).shape[0]==64
    weights = np.prod((np.array([-1.,9.,9.,-1.])/16)[index[active]],axis=1)
    return np.einsum("tijk,i->tjk",field[:,active],weights)


def quadrature(t,D):
    # Independently evaluate Cartesian TT tensors and differentiate the
    # spherical mean by a complex step, retaining the moving cap endpoint.
    mu,w = np.polynomial.legendre.leggauss(10)
    if abs(t-D) >= .5:
        return 0.
    t = complex(t,1e-25)
    lower = (t*t+D*D-.25)/(2*t*D)
    z = (1+lower+(1-lower)*mu[:,None])/2
    phi = np.arange(12)*np.pi/6
    rho = np.sqrt(1-z*z)
    x = 2*np.stack(np.broadcast_arrays(t*rho*np.cos(phi),t*rho*np.sin(phi),t*z-D),-1)
    r2 = np.sum(x*x,axis=-1,keepdims=True)
    L = 1-r2
    def tensor(e):
        v = np.cross(e,x)
        d = 2*L**8*e-8*L**7*(r2*e-(x@e)[...,None]*x)
        return v[...,0]*d[...,1]+v[...,1]*d[...,0]
    xy = (tensor(np.eye(3)[0])-tensor(np.eye(3)[1]))/sqrt(3)
    return (t*(1-lower)/2*(w @ xy.mean(axis=1))).imag/1e-25


if __name__=="__main__":
    errors=[]
    for D in (1,1.25,1.5):
        for t in np.arange(1,65)/32:
            errors.append(abs(prediction(t,D)-quadrature(t,D)))
    print(len(errors),"Kirchhoff checks, maximum error",max(errors))
    assert max(errors)<1e-12
    for j in range(6,15):
        print(j/8, scaled(Q(j,8),Q(5,4)), prediction(j/8,1.25))
