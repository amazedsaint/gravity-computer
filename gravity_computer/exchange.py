"""Resonant exchange on a six-carrier shell. Conditional mode dynamics.

The on-shell coefficients are in the h helicity convention of docs/Cubic.md.
The common coupling and time unit are scaled out. This is a truncation,
not a metric evolution or a SI power estimate.
"""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp

# S, D, H1, R1, H2, R2
CENTERS = ((51,68,0),(51,0,68),(-51,0,68),(-51,68,0),(45,-72,-4),(45,-4,-72))
VERTICES = ((0,2,1,3),(0,4,1,5),(2,5,4,3))
# (++--) contractions for the rational screen in experiments/resonance/exchange.py
V = np.array([42660913/19125000-1253434j/796875,
              28267552630913/10798012485000+347556341566j/449917186875,
              -60940137374/14560723125-3005750048j/1617858125])
COEFF = V/abs(V[0])


def generator(pumps=(1,1,1), *, exchange=True):
    """Linearize about prescribed S, H1, H2 in order (D*, R1, R2)."""
    s,h,k = pumps
    if not np.isfinite([s,h,k]).all():
        raise ValueError('finite complex pump amplitudes required')
    g,f,l = COEFF*[s*h,s*k,h*np.conj(k)]
    if not exchange:
        l = 0j
    return np.array([[0,-g.conjugate(),-f.conjugate()],
                     [g,0,l],[f,l.conjugate(),0]])


def criterion(m):
    """Positive for exponential instability, negative for a real simple spectrum."""
    g,f,l = m[1,0],m[2,0],m[1,2]
    p = abs(g)**2+abs(f)**2-abs(l)**2
    c = (g.conjugate()*l*f).real
    return p**3+27*c**2


def linear(time, pumps=(1,1,1), *, exchange=True):
    """Unit real input D, initially empty receiver slots."""
    return expm(-1j*time*generator(pumps,exchange=exchange))[:,0]


def depleted(time, seed, pumps=(1,1,1), *, exchange=True, tol=1e-10):
    """Nonlinear canonical trajectories with only the three distinct quartets."""
    if time<=0 or not np.isfinite([time,seed,*pumps]).all():
        raise ValueError('positive duration and finite amplitudes required')
    s,h,k = pumps
    state = np.array([s,seed,h,0,k,0],complex)

    def rhs(_,z):
        dz = np.zeros_like(z)
        for v,(a,b,c,d) in zip(COEFF,VERTICES):
            if not exchange and a==2:
                continue
            out = v*z[a]*z[b]
            back = np.conj(v)*z[c]*z[d]
            dz[c] += out*z[d].conjugate()
            dz[d] += out*z[c].conjugate()
            dz[a] += back*z[b].conjugate()
            dz[b] += back*z[a].conjugate()
        return -1j*dz

    sol = solve_ivp(rhs,(0.,time),state,method='DOP853',rtol=tol,atol=tol*1.e-5)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[:,-1]


# A reduced-model amplitude balance. Calibration applies only to this shell.
POINT = (1.,8.005493439335382,.7)
STOP = .2078489890999059
SEED = .68


def aligned_pumps():
    """Set constant pump phases from the nominal trajectory, before any data."""
    slots = depleted(STOP,SEED,POINT,tol=1.e-12)[[3,5]]
    return np.array(POINT)*np.r_[1.,np.exp(-1j*np.angle(slots))]


def tree(seed, depth, *, pumps=None):
    """Ideal lossless relabeling R_i -> D, fresh pumps and two empty slots per cell."""
    if type(depth) is not int or depth<0:
        raise ValueError('nonnegative integer depth required')
    if pumps is None:
        pumps = aligned_pumps()
    levels = [np.array([seed],complex)]
    for _ in range(depth):
        levels.append(np.concatenate([depleted(STOP,z,pumps)[[3,5]] for z in levels[-1]]))
    return levels
