"""First-principles checks of the harmonic RHS, TT source and loaded Cauchy data."""
import ctypes as ct
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from constraints import tt
from evolution import load_row
from loaded import launch


ETA = np.diag([-1., 1., 1., 1.])
PAIR = np.triu_indices(4)
EYE = np.eye(3)
STEP = 1e-24


def kernel(directory):
    """Expose the actual production cell calculation at the center of a 5³ box."""
    path = Path(directory)/"point.so"
    code = """
#include "harmonic.cu"
extern "C" void evaluate(const double *u, double h, double *value) {
    rhs(u+62, Box{5,5,5,h}, value);
}
"""
    subprocess.run(["g++", "-x", "c++", "-std=c++17", "-O2", "-ffp-contract=off",
                    "-I", str(Path(__file__).resolve().parent), "-shared", "-fPIC",
                    "-o", str(path), "-"], input=code, text=True, check=True)
    point = ct.CDLL(str(path)).evaluate
    vec = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    point.argtypes = [vec, ct.c_double, vec]
    point.restype = None
    return point


def connection(g, d):
    """Levi-Civita connection and covariant harmonic residual. d[k,i,j] = ∂k g_ij."""
    inv = np.linalg.inv(g)
    lower = (d.transpose(1,0,2)+d.transpose(1,2,0)-d)/2
    gamma = np.einsum("ia,ajk->ijk", inv, lower)
    return gamma, np.einsum("ij,kij->k", inv, lower)


def curvature(g, d, dd):
    """Direct Ricci contraction. Complex steps differentiate the full connection."""
    gamma, C = connection(g,d)
    deriv = [connection(g+1j*STEP*dg,d+1j*STEP*ddg) for dg,ddg in zip(d,dd)]
    dgamm, dC = [np.imag(a)/STEP for a in zip(*deriv)]
    ric = (np.einsum("kkij->ij",dgamm)-np.einsum("jkik->ij",dgamm)
           + np.einsum("kkl,lij->ij",gamma,gamma)-np.einsum("kjl,lik->ij",gamma,gamma))
    nabla = dC-np.einsum("kij,k->ij",gamma,C)
    return C, ric, ric-(nabla+nabla.T)/2


def cell(point, g, d, dd):
    """Quadratic spatial polynomial and affine velocity give exact stencil derivatives."""
    h = .25
    x = np.moveaxis(np.indices((5,5,5)),0,-1).reshape(-1,3)*h-2*h
    u = g-ETA+np.einsum("pi,iab->pab",x,d[1:])
    u += .5*np.einsum("pi,pj,ijab->pab",x,x,dd[1:,1:])
    v = d[0]+np.einsum("pi,iab->pab",x,dd[0,1:])
    state = np.ascontiguousarray(np.hstack([a[:,PAIR[0],PAIR[1]] for a in (u,v)]).T)
    result = np.empty(20)
    point(state,h,result)
    assert np.array_equal(result[:10],d[0][PAIR])
    jet = dd.copy()
    jet[0,0][PAIR] = result[10:]
    jet[0,0][PAIR[::-1]] = result[10:]
    return curvature(g,d,jet)


def seed(x, e):
    """Independent third-derivative potential of the transverse trace-free field."""
    e = e/np.linalg.norm(e)
    L = 1-x@x
    # Third Cartesian derivatives of (1-x.x)^10/720 on the open unit ball.
    a = x[:,None,None]*EYE
    third = .5*L**8*(a+a.transpose(1,0,2)+a.transpose(1,2,0))
    third -= 8*L**7*np.einsum("i,j,k->ijk",x,x,x)
    curl = np.cross(e,EYE).T
    transverse = e[:,None,None]*EYE-EYE[:,:,None]*e
    half = np.einsum("ia,jbc,abc->ij",curl,transverse,third)
    return half+half.T


def maximal(x, e, rng, broken=False):
    """Pointwise jets satisfying the vacuum constraints, or a controlled defect."""
    P = tt(*x,e)
    assert np.max(abs(P-seed(x,e))) < 2e-14
    dP = np.array([seed(x+1j*STEP*y,e).imag/STEP for y in EYE])
    assert abs(np.trace(P)) < 2e-14
    assert np.max(abs(np.einsum("iij->j",dP))) < 2e-14
    psi = rng.uniform(1.01,2.)
    grad = rng.normal(scale=.15,size=3)
    hess = rng.normal(scale=.1,size=(3,3))
    hess += hess.T
    hess -= EYE*(np.trace(hess)+np.sum(P*P)*psi**-7/8)/3
    if broken:
        hess[0,0] += .125
        dP[0,0,1] += .5
        dP[0,1,0] += .5

    g = np.diag([-1.,psi**4,psi**4,psi**4])
    d, dd = np.zeros((4,4,4)), np.zeros((4,4,4,4))
    d[1:,1:,1:] = 4*psi**3*grad[:,None,None]*EYE
    d[0,0,1:] = d[0,1:,0] = -2*grad/psi
    d[0,1:,1:] = -2*psi**-2*P
    dd[1:,1:,1:,1:] = (4*psi**3*hess+12*psi**2*np.outer(grad,grad))[:,:,None,None]*EYE
    dd[0,1:,0,1:] = dd[0,1:,1:,0] = -2*hess/psi+2*np.outer(grad,grad)/psi**2
    dd[0,1:,1:,1:] = -2*dP/psi**2+4*grad[:,None,None]*P/psi**3
    dd[1:,0] = dd[0,1:]
    return g,d,dd


def check_cell(point):
    rng = np.random.default_rng(702)
    errors, vacuum, controls = [], [], []
    for _ in range(64):
        a = rng.normal(size=(3,3))
        spatial = EYE+a.T@a
        shift = rng.normal(size=3)
        shift *= .4/np.sqrt(shift@spatial@shift)
        g = np.zeros((4,4))
        g[1:,1:] = spatial
        g[0,1:] = g[1:,0] = spatial@shift
        g[0,0] = shift@spatial@shift-rng.uniform(.8,1.5)**2
        d = rng.normal(scale=.2,size=(4,4,4))
        d += d.transpose(0,2,1)
        dd = rng.normal(scale=.1,size=(4,4,4,4))
        dd += dd.transpose(0,1,3,2)
        dd += dd.transpose(1,0,2,3)
        c,ric,reduced = cell(point,g,d,dd)
        errors.append(np.max(abs(reduced)))
        controls.append(np.max(abs(ric)))

        x,e = rng.normal(size=(2,3))
        x *= rng.uniform(.05,.85)/np.linalg.norm(x)
        c,ric,reduced = cell(point,*maximal(x,e,rng))
        vacuum.append(max(np.max(abs(v)) for v in (c,ric,reduced)))

        g,d,dd = maximal(x,e,rng,broken=True)
        c,ric,reduced = cell(point,g,d,dd)
        # 2 G_00 = H = -8 psi^(-5) delta(laplacian); G_0i = -M_i.
        psi = g[1,1]**.25
        H = ric[0,0]+np.trace(ric[1:,1:])*psi**-4
        assert abs(H+psi**-5)<1e-11
        assert np.max(abs(ric[0,1:]+np.array([0,.5,0])*psi**-6)) < 1e-11
        assert max(np.max(abs(c)),np.max(abs(reduced))) < 1e-11
    assert max(errors)<1e-11 and max(vacuum)<1e-11 and max(controls)>.1
    print("64 generic jets, peak reduced residual and peak Ricci",max(errors),max(controls))
    print("64 constrained jets, peak gauge or curvature residual",max(vacuum))
    print("64 defective jets, Hamiltonian and momentum signs verified")


def check_launch():
    n = 12
    metric,w,left,right,pump,data = launch(n,2500)
    psi = (1+metric)**.25
    density = np.sum((left+right+pump)**2,axis=(-2,-1))*psi[w]**-7
    assert abs(data["mass"]-density.sum()/(16*np.pi*n**3)) < 2e-11
    ix = np.indices(density.shape)
    direct = []
    for target in ((0,0,0),(4*n,1,2*n),(n,3*n//2,3*n-1)):
        separation = np.sqrt(sum((x+v.start-y)**2 for x,v,y in zip(ix,w,target)))/n
        potential = (density/separation).sum()/(32*np.pi*n**3)
        direct.append(abs(potential+1-psi[target]))
    assert max(direct)<1e-11

    u = np.empty((20,)+metric.shape)
    for a,b in ((1,1),(1,-1),(-1,1),(-1,-1)):
        load_row(u,metric,w,left+a*pump,right,a,b,1,1/n)
        assert not np.any(u[:4]) and not np.any(u[10])
        assert not np.any(u[[5,6,8]]) and np.all(u[[4,7,9]] == metric)
        # C_i on the initial slice, including the production V_0i.
        for axis in range(3):
            values = np.moveaxis(metric,axis,0)
            derivative = (values[:-4]-8*values[1:-3]+8*values[3:-1]-values[4:])*n/12
            expected = np.moveaxis(-derivative/(2*(1+values[2:-2])),0,axis)
            interior = tuple(slice(None) if i==axis else slice(2,-2) for i in range(3))
            assert np.max(abs(u[11+axis,2:-2,2:-2,2:-2]-expected[interior]))<1e-11
        P = a*left+b*right+pump
        assert np.max(abs(np.sum(P*P,axis=(-2,-1))*psi[w]**-7-density))<1e-12
        for m,(i,j) in enumerate(zip(*np.triu_indices(3))):
            assert np.max(abs(-.5*u[14+m][w]*psi[w]**2-P[...,i,j]))<1e-11
    print("Loaded n=12 p=2500, four words, maximum exterior potential error",max(direct))


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as folder:
        check_cell(kernel(folder))
    check_launch()
