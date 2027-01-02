"""Regge-Wheeler and Zerilli scattering with M=1, exp(-i omega t).

The measured quadrature is a normalized parity coherence, not net power.
Numerical values use finite boundaries. The analytic bound uses the infinite line.
"""
from math import isfinite, pi
from numbers import Integral

import numpy as np
from scipy.special import wrightomega
from scipy.integrate import solve_ivp

from .energy import C, G


def pole(ell):
    if not isinstance(ell, Integral) or ell < 2:
        raise ValueError("integer angular order at least two required")
    l2 = int(ell)*(int(ell)+1)
    return l2*(l2-2)/12


def ratio(ell, omega):
    """Factor multiplying the odd reflection coefficient to give the even one."""
    p = pole(ell)
    return (p+1j*omega)/(p-1j*omega)


def hertz(ell, mass):
    """Frequency for unit scaled detuning. Mass in kg."""
    if not isfinite(mass) or mass <= 0:
        raise ValueError("positive mass required")
    return pole(ell)*C**3/(2*pi*G*mass)


def reflected_bound(ell, omega):
    """Analytic energy upper bound evaluated in floating point."""
    pole(ell)
    if not isfinite(omega) or omega <= 0:
        raise ValueError("positive dimensionless frequency required")
    v = ell*(ell+1)/27
    return 1. if v >= omega**2 else (v/(2*omega**2-v))**2


def _outer(l2, omega, radius, even, order):
    # Outgoing Jost data exp(i omega x) times a polynomial in 1/r.
    n = (l2-2)/2
    potential = []
    coeff = [1.+0j]
    for k in range(1, order+1):
        if even:
            v = [2*n*n*(n+1), 6*n*n, 18*n, 18][k-1] if k <= 4 else 0.
            if k > 1:
                v -= 6*n*potential[-1]
            if k > 2:
                v -= 9*potential[-2]
            potential.append(v/n**2)
        else:
            potential.append(l2 if k==1 else -6 if k==2 else 0.)
        term = k*(k-1)*coeff[-1]-sum(a*b for a,b in zip(potential,reversed(coeff)))
        if k > 1:
            term -= 2*k*(k-2)*coeff[-2]
        coeff.append(term/(2j*omega*k))
    x = radius+2*np.log(radius/2-1)
    u = np.exp(1j*omega*x)
    series = np.array(coeff)/radius**np.arange(len(coeff), dtype=float)
    psi = u*series.sum()
    deriv = 1j*omega*psi-u*(1-2/radius)*np.arange(len(coeff))@series/radius
    return np.array([psi,deriv])


def scatter(ell, omega, *, radius=90., left=-65., order=10, tol=2.e-12):
    """Independently evolve both radial potentials and match incoming/outgoing waves.

    Returns complex reflection, transmission, with columns odd and even.
    """
    reflected_bound(ell, omega)
    if not (radius > 3 and left < 0 and isinstance(order, int) and order >= 0 and tol > 0):
        raise ValueError("invalid integration domain or precision")
    l2 = ell*(ell+1)
    n = (l2-2)/2

    def rhs(x, y):
        u = wrightomega(x/2-1)
        r = 2*(1+u)
        factor = u/(1+u)/r**2
        odd = factor*(l2-6/r)
        even = 2*factor*(n*n*(n+1)+3*n*n/r+9*n/r**2+9/r**3)/(n+3/r)**2
        return [y[1],(odd-omega**2)*y[0],y[3],(even-omega**2)*y[2]]

    x = radius+2*np.log(radius/2-1)
    y0 = np.array([1.,-1j*omega]*2)*np.exp(-1j*omega*left)
    sol = solve_ivp(rhs, (left,x), y0, method="DOP853",rtol=tol,atol=tol*.01)
    if not sol.success:
        raise ArithmeticError(sol.message)
    out = []
    for parity, data in enumerate(sol.y[:,-1].reshape(2,2)):
        wave = _outer(l2,omega,radius,parity,order)
        a,b = np.linalg.solve(np.column_stack((wave.conjugate(),wave)),data)
        out.append((b/a,1/a))
    return np.array(out).T


def packet_bound(coherence):
    """Upper bound on reflected energy fraction at specified quadrature.

    Equal in-phase inputs per mode. Integrate signed parity coherence with
    reflected energy weights. No extra phase plates or frequency-dependent
    postselection of incident parity phases.
    """
    if not (0 <= coherence <= 1):
        raise ValueError("quadrature magnitude must lie between zero and one")
    f = coherence/(1+np.sqrt(1-coherence**2))
    return 1/max(1.,52*f*f-1)**2
