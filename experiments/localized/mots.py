"""Local star-shaped MOTS search on a Cartesian harmonic snapshot.

Solve spectral projections of the outgoing expansion, then sample both null
expansions on a separate angular mesh. A failed search is inconclusive.
"""
from functools import lru_cache
from math import factorial, pi, sqrt

import numpy as np
from scipy.special import lpmv


@lru_cache(maxsize=6)
def _angles(degree, check):
    """Real orthonormal harmonics, gradient and Hessian in a unit sphere frame."""
    rings = 2*degree+7 if check else degree+5
    count = 2*rings+1
    z, w = np.polynomial.legendre.leggauss(rings)
    z = np.repeat(z, count)
    weights = np.repeat(w*(2*pi/count), count)
    phi = np.tile((np.arange(count)+(.371 if check else 0))*2*pi/count, rings)
    s, c, t = np.sqrt(1-z*z), np.cos(phi), np.sin(phi)
    n = np.stack([s*c, s*t, z], axis=1)
    e = np.stack([z*c, z*t, -s], axis=1)
    f = np.stack([-t, c, np.zeros_like(s)], axis=1)
    basis = []
    for l in range(degree+1):
        for m in range(l+1):
            scale = sqrt((2 if m else 1)*(2*l+1)*factorial(l-m)/(4*pi*factorial(l+m)))
            y = scale*lpmv(m, l, z)
            prev = scale*lpmv(m, l-1, z) if l > m else 0
            dy = (l*z*y-(l+m)*prev)/s
            yy = z/s*dy - (m/s)**2*y
            for a, b in [(np.cos(m*phi), -np.sin(m*phi)), (np.sin(m*phi), np.cos(m*phi))]:
                basis.append([y*a, dy*a, m*y*b/s, (-l*(l+1)*y-yy)*a,
                              m*(dy-z/s*y)*b/s, yy*a])
                if m == 0:
                    break
    return n, e, f, weights, np.stack(basis, axis=-1)


def _hermite():
    """Quintic segment matching values and fourth-order central derivatives."""
    data = np.zeros((6, 6))
    data[0, 2], data[3, 3] = 1, 1
    for j in (0, 1):
        data[3*j+1, j:j+5] = np.array([1, -8, 0, 8, -1])/12
        data[3*j+2, j:j+5] = np.array([-1, 16, -30, 16, -1])/12
    constraints = np.array([[1,0,0,0,0,0], [0,1,0,0,0,0], [0,0,2,0,0,0],
                            [1,1,1,1,1,1], [0,1,2,3,4,5], [0,0,2,6,12,20]])
    return np.linalg.solve(constraints, data)


_COEFF = _hermite()
_FOLD = np.array([[0,1,2], [1,3,4], [2,4,5]])


def _geometry(fields, h, xyz):
    """Interpolate ADM data and differentiate the same local Cartesian polynomial."""
    indices = xyz/h+(np.array(fields.shape[:3])-1)/2
    cell = np.floor(indices).astype(int)
    if np.any(cell < 2) or np.any(cell+3 >= fields.shape[:3]):
        raise ArithmeticError("surface outside interpolation domain")
    x, y, z = (cell.T[:, :, None] + np.arange(-2, 4))
    cube = fields[x[:, :, None, None], y[:, None, :, None], z[:, None, None, :]]
    u = (indices-cell).T[:, :, None]
    powers = u**np.arange(6)
    a, b, c = powers @ _COEFF
    ax, by, cz = (powers[:, :, :5]*np.arange(1,6)) @ _COEFF[1:] / h
    weights = [np.einsum("pi,pj,pk->pijk", *v) for v in
               ((a,b,c), (ax,b,c), (a,by,c), (a,b,cz))]
    jets = np.stack(weights, axis=1).reshape(len(xyz),4,-1) @ cube.reshape(len(xyz),216,16)
    metric = jets[:,0,4+_FOLD]+np.eye(3)
    np.linalg.cholesky(metric)
    inv = np.linalg.inv(metric)
    beta = jets[:,0,1:4]
    lapse2 = 1-jets[:,0,0]+np.einsum("pi,pij,pj->p", beta, inv, beta)
    if np.any(lapse2 <= 0):
        raise ArithmeticError("invalid lapse")
    dg = jets[:,1:,4+_FOLD]
    lower = (dg.transpose(0,2,1,3)+dg.transpose(0,2,3,1)-dg)/2
    connection = np.einsum("pij,pjkl->pikl", inv, lower)
    db = jets[:,1:,1:4]
    dt = jets[:,0,10+_FOLD]
    K = (db+db.transpose(0,2,1)-2*np.einsum("pi,pijk->pjk", beta, connection)-dt)
    K /= 2*np.sqrt(lapse2)[:,None,None]
    return metric, inv, connection, K


def _expansion(frame, jet, geometry):
    """Induced area density and future expansions for normals n_time ± s."""
    n, e, f = frame[:3]
    r, a, b, aa, ab, bb = jet[:, :, None]
    g, inv, connection, K = geometry
    cov = n-(a*e+b*f)/r
    cov /= np.sqrt(np.einsum("pi,pij,pj->p", cov, inv, cov))[:,None]
    tangents = np.stack([a*n+r*e, b*n+r*f], axis=1)
    induced = tangents @ g @ tangents.transpose(0,2,1)
    density = np.sqrt(np.linalg.det(induced))
    qinv = np.linalg.inv(induced)
    projector = tangents.transpose(0,2,1) @ qinv @ tangents
    dd = (qinv[:,0,0,None]*((aa-r)*n+2*a*e)
          + 2*qinv[:,0,1,None]*(ab*n+a*f+b*e)
          + qinv[:,1,1,None]*((bb-r)*n+2*b*f))
    H = -np.sum(cov*(dd+np.einsum("pij,pkij->pk", projector, connection)), axis=1)
    trace = np.sum(projector*K, axis=(1,2))
    return H-trace, -H-trace, density


def search(u, h, seed=.45, degree=8, tolerance=.01, offset=.04):
    """Return a JSON-ready local diagnostic. Angles and radii are origin-centered."""
    if (u.ndim != 4 or u.shape[0] != 20 or not isinstance(degree, (int, np.integer))
            or not 2 <= degree <= 20 or not 0 < offset < 1 or
            not all(np.isfinite(x) and x > 0 for x in (h, seed, tolerance))):
        raise ValueError("invalid state shape, degree or search parameters")
    result = dict(status="unresolved", seed=float(seed), degree=int(degree),
                  converged=False, ingoing_negative=False, iterations=0, offset=float(offset))
    if not np.isfinite(u).all():
        return dict(result, reason="nonfinite snapshot")
    fields = np.ascontiguousarray(np.moveaxis(u[[*range(10), *range(14,20)]], 0, -1))
    frame = _angles(degree, False)
    basis = frame[-1]
    project = basis[0].T*frame[3]
    coeff = np.zeros(basis.shape[-1])
    coeff[0] = seed*sqrt(4*pi)

    def evaluate(x, grid):
        jet = np.einsum("apj,j->ap", grid[-1], x)
        if not np.isfinite(jet).all() or jet[0].min() < 2*h:
            raise ArithmeticError("surface unresolved near origin")
        geometry = _geometry(fields, h, grid[0]*jet[0,:,None])
        expansions = _expansion(grid, jet, geometry)
        if not np.isfinite(expansions).all():
            raise ArithmeticError("invalid expansion")
        return jet, geometry, expansions

    try:
        with np.errstate(invalid="raise", divide="raise", over="raise"):
            jet, geom, values = evaluate(coeff, frame)
            for iteration in range(16):
                result["iterations"] = iteration
                residual = project @ values[0]
                error = float(np.linalg.norm(residual))
                if not np.isfinite(error):
                    raise ArithmeticError("nonfinite projection")
                result["projected"] = error
                if error <= 1e-8:
                    result["converged"] = True
                    break
                # The pointwise operator depends on six surface jets. Only the
                # radius variation requires resampling the spacetime fields.
                jac = np.zeros_like(basis[0])
                for k in range(6):
                    shifted = jet.copy()
                    shifted[k] += 1e-6
                    data = geom if k else _geometry(fields, h, frame[0]*shifted[0,:,None])
                    plus = _expansion(frame, shifted, data)[0]
                    jac += ((plus-values[0])/1e-6)[:,None]*basis[k]
                step = np.linalg.solve(project @ jac, residual)
                if not np.isfinite(step).all():
                    raise ArithmeticError("nonfinite Newton step")
                for j in range(9):
                    trial = coeff-step*(.5**j)
                    try:
                        update = evaluate(trial, frame)
                    except (ArithmeticError, np.linalg.LinAlgError):
                        continue
                    if np.linalg.norm(project @ update[2][0]) < error:
                        coeff = trial
                        jet, geom, values = update
                        break
                else:
                    raise ArithmeticError("Newton step stalled or out of bounds")
            if not result["converged"]:
                raise ArithmeticError("iteration limit")
            test = _angles(degree, True)
            jet, _, (out, inc, density) = evaluate(coeff, test)
            result.update(r_min=float(jet[0].min()), r_max=float(jet[0].max()),
                          area=float(test[3] @ density), out_max=float(abs(out).max()),
                          in_min=float(inc.min()), in_max=float(inc.max()),
                          ingoing_negative=bool(inc.max() < 0))
            # Independent sign samples on nearby radial rescalings. Report
            # their status separately from the residual on the fitted surface.
            try:
                inside = evaluate((1-offset)*coeff, test)[2]
                outside = evaluate((1+offset)*coeff, test)[2]
                result.update(inner_out_max=float(inside[0].max()),
                              inner_in_max=float(inside[1].max()),
                              outer_out_min=float(outside[0].min()),
                              outer_in_max=float(outside[1].max()),
                              inner_trapped=bool(max(inside[0].max(), inside[1].max()) < 0),
                              outer_positive=bool(outside[0].min() > 0))
            except (ArithmeticError, np.linalg.LinAlgError) as exc:
                result["offset_reason"] = str(exc)
            if result["out_max"] > tolerance:
                raise ArithmeticError("validation residual too large")
            if result["in_max"] >= -result["out_max"]:
                raise ArithmeticError("ingoing sign lacks margin over residual")
            result["status"] = "candidate"
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        result["reason"] = str(exc)
    return result
