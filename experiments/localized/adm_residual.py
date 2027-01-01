"""Independent spatial ADM constraints on a centered, cell-centered harmonic crop."""
import numpy as np


FOLD = np.array([[0,1,2],[1,3,4],[2,4,5]])
CORE = (slice(2,-2),)*3


def gradient(a,h):
    """Fourth-order derivative of a 3D array with arbitrary trailing dimensions."""
    result = []
    for axis in range(3):
        b = np.moveaxis(a,axis,0)[:,2:-2,2:-2]
        value = (8*(b[3:-1]-b[1:-3])-(b[4:]-b[:-4]))/(12*h)
        result.append(np.moveaxis(value,0,axis))
    return np.stack(result,axis=3)


def geometry(u,h):
    """Reconstruct the spatial connection and K from the shift and metric."""
    g = u[...,4+FOLD]+np.eye(3)
    dg = gradient(g,h)
    g = g[CORE]
    np.linalg.cholesky(g)
    inv = np.linalg.inv(g)
    lower = .5*(dg.swapaxes(-3,-2)+np.moveaxis(dg,-3,-1)-dg)
    conn = np.einsum("...il,...ljk->...ijk",inv,lower)
    shift = u[...,1:4]
    beta = shift[CORE]
    lapse2 = 1-u[CORE][...,0]+np.einsum("...i,...ij,...j->...",beta,inv,beta)
    if np.any(lapse2<=0):
        raise ArithmeticError("nonpositive squared lapse")
    cov = gradient(shift,h)-np.einsum("...kij,...k->...ij",conn,beta)
    K = (cov+cov.swapaxes(-1,-2)-u[CORE][...,14+FOLD])/(2*np.sqrt(lapse2)[...,None,None])
    return inv,conn,K


def residuals(u,h,radius=.375):
    """Return physical-volume RMS constraints and geometric scales in the open ball."""
    if (u.ndim!=4 or u.shape[0]!=20 or len(set(u.shape[1:]))!=1 or u.shape[1]%2
            or not np.isfinite([h,radius]).all() or h<=0 or radius<=0):
        raise ValueError("expected an even, centered cube of twenty fields")
    mid = u.shape[1]//2
    half = int(np.ceil(radius/h-.5))
    if half+4>mid or half<1:
        raise ValueError("need a four-cell margin and nonempty ball")
    x = (np.arange(-half,half)+.5)*h
    inside = sum(y*y for y in np.ix_(x,x,x))<radius**2
    if not inside.any():
        raise ValueError("empty ball")
    cut = slice(mid-half-4,mid+half+4)
    data = np.moveaxis(u[:,cut,cut,cut],0,-1)
    if not np.isfinite(data).all():
        raise ArithmeticError("nonfinite crop")
    inv,conn,K = geometry(data,h)
    dc = gradient(conn,h)[inside]
    dk = gradient(K,h)[inside]
    inv,conn,K = (a[CORE][inside] for a in (inv,conn,K))
    # Direct 3D Ricci, without the spacetime harmonic reduction.
    rc = (np.einsum("nkkij->nij",dc)-np.einsum("njkik->nij",dc)
          + np.einsum("nkkl,nlij->nij",conn,conn)-np.einsum("nkjl,nlik->nij",conn,conn))
    R = np.einsum("nij,nij->n",inv,rc)
    mixed = inv@K
    tr = np.trace(mixed,axis1=1,axis2=2)
    k2 = np.einsum("nij,nji->n",mixed,mixed)
    H = R+tr*tr-k2

    # dK[i,j,k] = D_i K_jk, with both covariant indices differentiated.
    term = np.einsum("nlij,nlk->nijk",conn,K)
    dK = dk-term-term.swapaxes(-1,-2)
    M = np.einsum("njk,njki->ni",inv,dK)-np.einsum("njk,nijk->ni",inv,dK)
    m2 = np.einsum("ni,nij,nj->n",M,inv,M)
    ric2 = np.einsum("nij,nij->n",rc,inv@rc@inv)
    raised = np.einsum("nil,nljk->nijk",inv,dK)
    grad2 = np.einsum("nijk,nijk->n",dK,inv[:,None]@raised@inv[:,None])
    weights = 1/np.sqrt(np.linalg.det(inv))

    def rms(squared):
        value = np.average(squared,weights=weights)
        if not np.isfinite(value) or value<0:
            raise ArithmeticError("invalid norm")
        return float(np.sqrt(value))

    hr,mr = rms(H**2),rms(m2)
    hs,ms = rms(ric2+tr**4+k2**2),rms(grad2)
    return dict(cells=int(inside.sum()),H_rms=hr,M_rms=mr,H_scale=hs,M_scale=ms,
                H_relative=hr/hs if hs else 0.,M_relative=mr/ms if ms else 0.)


def check():
    n = 8
    state = np.zeros((20,2*n,2*n,2*n))
    flat = residuals(state,1/n)
    assert all(v==0 for k,v in flat.items() if k!="cells")
    xyz = (np.arange(2*n)+.5)/n-1
    x,y,z = np.ix_(xyz,xyz,xyz)
    # K = I/2 via beta_i = x_i and lapse 2 gives H=3/2, M=0.
    state[0] = 1-4+x*x+y*y+z*z
    state[1],state[2],state[3] = x,y,z
    isotropic = residuals(state,1/n)
    assert abs(isotropic["H_rms"]-1.5)<1e-12 and isotropic["M_rms"]<1e-12
    # Flat space with K_yy=x gives H=0 and M=(-1,0,0).
    state.fill(0)
    state[17] = -2*x
    linear = residuals(state,1/n)
    assert linear["H_rms"]<1e-12 and abs(linear["M_rms"]-1)<1e-12
    assert abs(linear["M_scale"]-1)<1e-12
    print("Flat, shift/lapse and linear extrinsic-curvature controls passed.")

    # Hyperbolic plane times a line, K_yy=x*gamma_yy, constant shift in x.
    a,b = .7,.3
    errors = []
    for n in (8,16,32):
        coords = (np.arange(2*n)+.5)/n-1
        x,y,z = np.ix_(coords,coords,coords)
        state = np.zeros((20,2*n,2*n,2*n))
        state[0],state[1] = b*b,b
        state[7] = np.exp(2*a*x)-1
        state[17] = 2*(a*b-x)*np.exp(2*a*x)
        record = residuals(state,1/n)
        X = np.broadcast_to(x,state.shape[1:])[x*x+y*y+z*z<.375**2]
        expected = np.sqrt(np.average((1+a*X)**2,weights=np.exp(a*X)))
        error = (abs(record["H_rms"]-2*a*a),abs(record["M_rms"]-expected))
        print("Curved analytic slice, n, RMS discrepancies for H and M",n,*error)
        errors.append(error)
    assert np.all(np.array(errors[1:])<np.array(errors[:-1])/12)
    assert max(errors[-1])<2e-6


if __name__=="__main__":
    check()
