"""Finite-time vacuum R-pump pilot. Sphere samples never certify a horizon."""
import argparse
import json
import math
import numpy as np
from scipy.ndimage import map_coordinates

from evolution import FOLD, derivative, load_row, potential, read
from receiver import packet, solver
from strong_pump import density, source_grid


def margins(u):
    """Min spatial Cholesky pivots squared and -g00 over all grid points.

    Positive pivots imply spacelike slices. Negative g00 is an extra restriction
    for this unpivoted kernel. Neither check guarantees good gauge evolution.
    """
    if not np.isfinite(u).all():
        raise ArithmeticError("nonfinite")
    a, b, c, d, e, f = u[4:10]
    x = 1+a
    if x.min() <= 0:
        raise ArithmeticError("spatial pivot 1")
    y = 1+d-b*b/x
    if y.min() <= 0:
        raise ArithmeticError("spatial pivot 2")
    z = 1+f-c*c/x-(e-b*c/x)**2/y
    space = min(x.min(), y.min(), z.min())
    time = 1-u[0].max()
    if min(space, time) <= 1e-8:
        raise ArithmeticError("metric outside kernel domain")
    return float(space), float(time)


def expansions(u, h, radii=(.125,.25,.375,.5), rings=12):
    """Extrema of outgoing/ingoing expansions on sampled coordinate spheres."""
    mu = np.polynomial.legendre.leggauss(rings)[0]
    z, phi = np.meshgrid(mu, np.arange(2*rings)*np.pi/rings)
    r = np.sqrt(1-z*z)
    normal = np.stack([r*np.cos(phi), r*np.sin(phi), z], axis=-1).reshape(-1,3)
    normal = np.tile(normal, (len(radii),1))
    radius = np.repeat(radii, 2*rings*rings)
    center = (np.array(u.shape[1:])-1)/2
    points = (normal*radius[:,None]/h+center).T
    if np.any(points < 2) or np.any(points > 2*center[:,None]-2):
        raise ValueError("sphere outside stencil domain")
    # Trilinearly interpolate metric, time derivative and fourth order differences.
    state = np.stack([map_coordinates(v, points, order=1) for v in u], axis=1)
    g = state[:, FOLD]+np.diag([-1,1,1,1])
    d = np.empty((len(state),4,4,4))
    d[:,0] = state[:,10+FOLD]
    # derivative() requires explicit positive bounds on its three slices.
    window = tuple(slice(2,m-2) for m in u.shape[1:])
    for i in range(3):
        diff = np.stack([map_coordinates(derivative(v,window,i,h),points-2,order=1)
                         for v in u[:10]],axis=1)
        d[:,i+1] = diff[:,FOLD]
    inv = np.linalg.inv(g)
    spatial = np.linalg.inv(g[:,1:,1:])
    gamma = (d.transpose(0,2,1,3)+d.transpose(0,2,3,1)-d)/2
    K = -np.einsum("na,naij->nij",inv[:,0],gamma[:,:,1:,1:])/np.sqrt(-inv[:,0,0,None,None])
    raised = np.einsum("nij,nj->ni",spatial,normal)
    norm = np.sqrt(np.sum(raised*normal,axis=1))
    s = raised/norm[:,None]
    tangent = spatial-s[:,:,None]*s[:,None,:]
    Hess = (np.eye(3)-normal[:,:,None]*normal[:,None,:])/radius[:,None,None]
    Hess -= np.einsum("na,naij->nij",raised,gamma[:,1:,1:,1:])
    H = np.sum(tangent*Hess, axis=(1,2))/norm
    trace = np.sum(tangent*K, axis=(1,2))
    result = []
    for theta in (H-trace, -H-trace):
        values = theta.reshape(len(radii),-1)
        result.extend([values.min(axis=1),values.max(axis=1)])
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite expansions")
    return np.array(result).T.tolist()


def run(n, p, cfl=.24, side=3, rings=12, checkpoints=3):
    if side < 3 or checkpoints not in (1,2,3) or not 0 < cfl <= .32 or rings < 4 or p <= 0:
        raise ValueError("invalid scan parameters")
    grid = source_grid(n)
    h = 1/n
    dm, peak, residual, defect = density(grid,p)
    m = side*n
    xyz = (np.arange(n)+.5)/n-.5
    P = 2*p*packet(*(2*q for q in np.ix_(xyz,xyz,xyz)),0,1,0)
    w = (slice((m-n)//2,(m+n)//2),)*3
    v = potential(dm*(16*np.pi/h**3),w,(m,m,m),h)
    u = np.empty((20,m,m,m))
    load_row(u,v*(4+v*(6+v*(4+v))),w,P,np.zeros_like(P),1,1,1,h)
    axes = ((np.arange(m)+.5-m/2)*h,)*3
    evolve = solver(False)
    steps = math.ceil(.25*n/cfl)
    result = dict(n=n,p=p,side=side,rings=rings,steps=steps,mass=dm.sum(),psi=peak,
                  residual=residual,initial_H=defect,samples=[],status="unresolved")
    for j in range(checkpoints+1):
        try:
            if j and evolve(u,m,m,m,h,.25/steps,steps):
                raise RuntimeError("kernel error")
            space,time = margins(u)
            K,_,gauge = read(u,axes,h,0.,1,fields=True)
            result["samples"].append(dict(t=j/4,space=space,time=time,
                Kmax=np.linalg.norm(K,axis=(1,2)).max(),harmonic=list(gauge),
                spheres=expansions(u,h,rings=rings)))
        except (ArithmeticError,np.linalg.LinAlgError) as exc:
            result.update(stop=j/4,reason=str(exc))
            break
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n",type=int,required=True)
    parser.add_argument("--pump",type=float,nargs="+",required=True)
    parser.add_argument("--side",type=int,default=3)
    parser.add_argument("--cfl",type=float,default=.24)
    parser.add_argument("--rings",type=int,default=12)
    parser.add_argument("--checkpoints",type=int,default=3)
    a = parser.parse_args()
    for p in a.pump:
        print(json.dumps(run(a.n,p,a.cfl,a.side,a.rings,a.checkpoints),allow_nan=False),flush=True)
