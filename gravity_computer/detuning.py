"""Diagonal shifts and finite interaction envelopes in the six-mode model."""
import numpy as np
from scipy.integrate import solve_ivp
from .exchange import COEFF, VERTICES, SEED, STOP, POINT

# Columns move one unit of action into R1 or R2.
W = np.array([[-1,-1],[1,1],[-1,0],[1,0],[0,-1],[0,1]])
PORTS = [3,5]


def mismatch(rates):
    """Rates ordered S,D,H1,R1,H2,R2. Return outgoing minus incoming."""
    rates = np.asarray(rates,float)
    if rates.shape!=(6,) or not np.isfinite(rates).all():
        raise ValueError('six real rates required')
    return rates@W


def trim(kappa, seed=SEED):
    """Fixed receiver rate offsets cancel the initial self shifts at calibration."""
    if not np.isfinite([kappa,seed]).all():
        raise ValueError('finite calibration required')
    v = np.zeros(6)
    v[PORTS] = kappa*(1.-abs(seed)**2+np.square(POINT[1:]))
    return v


def rhs(z, weights, rates):
    """Canonical Hamiltonian flow. Each real weight multiplies a full quartet."""
    grad = z*rates
    for (a,b,c,d),g in zip(VERTICES,COEFF*weights):
        grad[a] += (g*z[b]).conjugate()*z[c]*z[d]
        grad[b] += (g*z[a]).conjugate()*z[c]*z[d]
        grad[c] += g*z[a]*z[b]*z[d].conjugate()
        grad[d] += g*z[a]*z[b]*z[c].conjugate()
    return -1j*grad


def pulse(t, delay):
    """Compact sine-squared overlaps of equal area STOP, shifted in units of STOP."""
    x = np.clip(t/STOP-delay,0.,1.)
    return 2*np.sin(np.pi*x)**2


def transfer(seed=SEED, *, offsets=(0.,)*6, kappa=0., delays=None,
             duration=STOP, reduced=False, tol=1.e-11, phases=(0.,0.)):
    """Empty receivers, fixed pumps at entry. Reduced returns a rotating frame.

    With delays, the physical integration window includes the union of all
    three supports and replaces duration. Diagonal rates act over that window.
    """
    off = np.asarray(offsets,float)
    mismatch(off)
    if not np.isfinite([seed,kappa,duration,tol]).all() or duration<=0 or tol<=0:
        raise ValueError('finite data, positive duration and tolerance required')
    windows = [0.,duration]
    if delays is not None:
        delays = np.asarray(delays,float)
        if delays.shape!=(3,) or not np.isfinite(delays).all():
            raise ValueError('three finite delays required')
        windows = np.unique(STOP*np.r_[delays,delays+1])
    z = np.array([1.,seed,POINT[1],0.,POINT[2],0.],complex)

    phases = np.asarray(phases,float)
    if phases.shape!=(2,) or not np.isfinite(phases).all():
        raise ValueError("two finite pump phases required")
    z[[2,4]] *= np.exp(1j*phases)

    def ode(t,z):
        rates = off+kappa*abs(z)**2
        if reduced:
            rates = np.zeros(6)
            rates[PORTS] = mismatch(off+kappa*abs(z)**2)
        weights = np.ones(3) if delays is None else pulse(t,delays)
        return rhs(z,weights,rates)

    for a,b in zip(windows,windows[1:]):
        sol = solve_ivp(ode,(a,b),z,method='DOP853',rtol=tol,atol=tol*1.e-3)
        if not sol.success:
            raise ArithmeticError(sol.message)
        z = sol.y[:,-1]
    return z
