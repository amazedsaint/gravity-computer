"""Check a finite-frequency gravitational mode directly from metric derivatives.

Coordinates are (u,v,x,y). Requires NumPy and SciPy. See docs/SpinTransport.md.
"""
from dataclasses import dataclass
from functools import lru_cache
from math import cos, pi, sin, sqrt

import numpy as np
from scipy.integrate import solve_ivp


# Integrated strengths, with 1024 RK4 steps per pulse for the smooth calibrations.
CONTROLS = {
    "rectangle 0": (-0.27983713649282538, 0.35441929063966633),
    "smooth 0": (-0.2711311572267596, 0.3368765312351881),
    "smooth 1": (0.16989182966135052, -0.5457293927256585),
}
XI = 0.0040658781725455
ROOT2 = sqrt(2)
LEGS = (("X+", (1, 0), 1/ROOT2), ("X-", (-1, 0), 1/ROOT2),
        ("Y-", (0, -sqrt(10)), 1/(4*ROOT2)), ("Y+", (0, sqrt(10)), 1/(4*ROOT2)))


def profile(label, u):
    """Curvature coefficient and its first two derivatives away from edges."""
    for center, area in zip((0, 1), CONTROLS[label]):
        if abs(u-center) < 0.125:
            if label == "rectangle 0":
                return 4*area, 0., 0.
            w = 4*pi
            c, s = cos(w*(u-center)), sin(w*(u-center))
            a = area*512/35
            return (a*c**8, -8*a*w*s*c**7, 8*a*w*w*c**6*(7*s*s-c*c))
    return 0., 0., 0.


@lru_cache(None)
def bundle(label, u):
    """Independently integrate A, A' and the phase quadrature, not a matrix ratio."""
    if not -0.25 <= u <= 2 or u in (-0.125, 0.125, 0.875, 1.125):
        raise ValueError("Sample inside a smooth piece of the flight")
    state = np.array([1., 1., 0., 0., 0., 0.])
    start = -0.25
    for stop in (-0.125, 0.125, 0.875, 1.125, 2):
        if u <= start:
            break
        middle = (stop+start)/2

        def ode(t, y):
            h = profile(label, middle if label == 'rectangle 0' else t)[0]
            return y[2], y[3], h*y[0], -h*y[1], y[0]**-2, y[1]**-2

        sol = solve_ivp(ode, (start, min(stop, u)), state, method='DOP853',
                        rtol=5e-14, atol=5e-15, max_step=1/64)
        if not sol.success or np.min(sol.y[:2]) <= 0:
            raise ArithmeticError('Failed to integrate a positive bundle')
        state = sol.y[:, -1]
        start = stop
    return state[:2], state[2:4]/state[:2], state[4:]


@dataclass
class Jet:
    """A scalar, its four partial derivatives and its Hessian."""
    value: complex
    grad: np.ndarray
    hess: np.ndarray

    @classmethod
    def along(cls, value, axis=0, first=0, second=0):
        e = np.eye(4)[axis]
        return cls(value, e*first, np.outer(e, e)*second)

    def __add__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.value+other, self.grad, self.hess)
        return Jet(self.value+other.value, self.grad+other.grad, self.hess+other.hess)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(self.value*other, self.grad*other, self.hess*other)
        cross = np.outer(self.grad, other.grad)
        return Jet(self.value*other.value, self.grad*other.value+self.value*other.grad,
                   self.hess*other.value+self.value*other.hess+cross+cross.T)

    __rmul__ = __mul__

    def exp(self):
        a = np.exp(self.value)
        return Jet(a, a*self.grad, a*(self.hess+np.outer(self.grad, self.grad)))


def pack(g):
    """Derivative indices precede the two tensor indices."""
    value = np.array([[a.value for a in row] for row in g])
    grad = np.array([[a.grad for a in row] for row in g]).transpose(2, 0, 1)
    hess = np.array([[a.hess for a in row] for row in g]).transpose(2, 3, 0, 1)
    return value, grad, hess


def metric(label, u, v, x, y, p, kappa, pol, tail=True):
    h, dh, ddh = profile(label, u)
    size, sigma, integral = bundle(label, u)
    q = p/size
    # Fix the phase to zero at the desired crossing.
    phase0 = np.dot(np.square(p), integral-bundle(label, 2)[2])/2
    phase = Jet.along(v, 1, 1)+Jet.along(phase0, 0, q@q/2, -sigma@(q*q))
    slope = np.array([h, -h])-sigma**2
    rate = -sigma.sum()/2
    amp = Jet.along(1, 0, rate, rate**2-slope.sum()/2)*(1/sqrt(size.prod()))
    xy = [Jet.along(x, 2, 1), Jet.along(y, 3, 1)]
    transverse = []
    correction = Jet.along(0)
    for i, z in enumerate(xy):
        s = Jet.along(sigma[i], 0, slope[i], (dh, -dh)[i]-2*sigma[i]*slope[i])
        a = Jet.along(q[i], 0, -sigma[i]*q[i], q[i]*(sigma[i]**2-slope[i]))
        phase = phase+z*(a+z*s*(-0.5))
        transverse.append(a+z*s*(-1))
        if tail:
            correction = correction+s*(1j*pol[i, i]/kappa)
    wave = amp*(phase*(1j*kappa)).exp()
    g = [[Jet.along(a) for a in row] for row in
         [[0, -1, 0, 0], [-1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]]
    g[0][0] = (xy[0]*xy[0]+xy[1]*xy[1]*(-1))*Jet.along(h, 0, dh, ddh)
    l = [[Jet.along(0) for _ in range(4)] for _ in range(4)]
    l[0][0] = wave*correction
    for i in range(2):
        for j in range(2):
            l[i+2][j+2] = wave*pol[i, j]
            l[0][i+2] += l[i+2][j+2]*transverse[j]
        l[i+2][0] = l[0][i+2]
        l[0][0] += l[0][i+2]*transverse[i]
    return pack(g), pack(l), wave.value


def curvature(g, l):
    """Direct first variation of the all-lower Riemann tensor and its Ricci trace."""
    inv = np.linalg.inv(g[0])
    change = -inv @ l[0] @ inv

    def gamma(d):
        return (d.transpose(1, 0, 2)+d.transpose(1, 2, 0)-d)/2

    def linear(dd):
        return (np.einsum('bcad->abcd', dd)+np.einsum('adbc->abcd', dd)
                -np.einsum('bdac->abcd', dd)-np.einsum('acbd->abcd', dd))/2

    def product(a, b, c):
        z = np.einsum('ij,ibc,jad->abcd', a, b, c)
        return z-z.swapaxes(2, 3)

    c, dc = gamma(g[1]), gamma(l[1])
    r = linear(g[2])+product(inv, c, c)
    dr = (linear(l[2])+product(change, c, c)
          +product(inv, dc, c)+product(inv, c, dc))
    ric = np.einsum('ac,abcd->bd', inv, r)
    dric = np.einsum('ac,abcd->bd', inv, dr)+np.einsum('ac,abcd->bd', change, r)
    return ric, dric, dr


def electric(dr, q, kappa):
    """Inertial observer's screen-projected, trace-free, strain-normalized tides."""
    time = np.array([1, 1, 0, 0])/ROOT2
    d = 1+q@q/2
    screen = np.column_stack((q/d, -q/d, np.eye(2)-np.outer(q, q)/d))
    omega = kappa*d/ROOT2
    e = 2*np.einsum('a,ib,c,jd,abcd->ij', time, screen, time, screen, dr)/omega**2
    return e-np.eye(2)*np.trace(e)/2


def factors(q, sigma, kappa):
    """Closed form when the phase gradient lies along one coordinate axis."""
    if q[0]*q[1] != 0:
        raise ValueError("The detector formula assumes an axial gradient")
    delta = sigma[0]-sigma[1] if q[1] == 0 else sigma[1]-sigma[0]
    r = q@q
    d = 1+r/2
    c = delta**2/(kappa*d*(r+2))**2
    f = 1+1.5j*r*delta/(kappa*d*d)-0.75*(r*r+4)*c
    return f, 6*c


def check(label):
    print(label, *CONTROLS[label])
    size, sigma, integral = bundle(label, 2)
    np.testing.assert_allclose(size, [1/ROOT2, sqrt(5)/2], rtol=1e-11)
    for name, values in [('A', size), ('sigma', sigma), ('I', integral)]:
        print(f'{name} at exit: {values[0]:.12f} {values[1]:.12f}')
    print(f'Null-screen amplitude ratio: {1/sqrt(size.prod()):.12f}')
    pol = np.array([[1+XI, 1j*(1-XI)], [1j*(1-XI), -1-XI]])/2
    # Probe every smooth segment, plus a generic non-axial complex mode.
    checked = 0
    for u in (-0.25, 0.02, 0.5, 1, 2):
        for _, p, k in (*LEGS, ('oblique', (0.4, -1.2), 0.72)):
            for scale in (0.1, 1, 10, 100):
                for tensor in (pol, np.conj(pol)):
                    kappa = k*scale
                    g, l, wave = metric(label, u, 0.12, -0.23, 0.37, p, kappa, tensor)
                    ric, dric, dr = curvature(g, l)
                    np.testing.assert_allclose(ric, 0, atol=1e-14)
                    np.testing.assert_allclose(dric, 0, atol=2e-9)
                    np.testing.assert_allclose(dr[1, 2:, 1, 2:], wave*tensor*kappa**2/2,
                                               rtol=1e-13, atol=1e-14)
                    checked += 1
    print(f'{checked} off-axis tests: max |Ric| <= 1e-14, max |delta Ric| <= 2e-9')
    g, l, _ = metric(label, 1, 0.12, -0.23, 0.37, (1, 0), 1/ROOT2, pol, tail=False)
    failed = np.max(np.abs(curvature(g, l)[1]))
    if failed < 1e-3:
        raise AssertionError('The negative control did not reject the missing term')
    print(f'Without the shear correction: max |delta Ric| = {failed:.8f} at u = 1')
    print('At the crossing, H and J are helicity coefficients divided by the scalar field.')
    print('leg  scale       Re H            Im H            |J/H - xi|')
    for leg, p, k in LEGS:
        for scale in (1, 10, 100):
            q, kappa = p/size, k*scale
            g, l, wave = metric(label, 2, 0, 0, 0, p, kappa, pol)
            measured = electric(curvature(g, l)[2], q, kappa)/wave
            f, diff = factors(q, sigma, kappa)
            g = f+diff
            np.testing.assert_allclose(measured, pol*[[f, g], [g, f]], atol=1e-12, rtol=1e-12)
            main = measured[0, 0]-1j*measured[0, 1]
            other = measured[0, 0]+1j*measured[0, 1]
            print(f'{leg:3} {scale:5} {main.real:16.11f} {main.imag:15.11f} '
                  f'{abs(other/main-XI):16.8e}')


    cycles = 16
    print('16-cycle cos^4 pulse at 1024 cycles per unit, crossing only')
    print('leg    phase(H) rad      |J/H - xi|')
    for leg, p, k in LEGS:
        q, carrier = p/size, 2*pi*1024*k
        # Finite Fourier expansion is exact on the interior of the pulse.
        observed = np.zeros((2, 2), complex)
        for m, weight in zip(range(-2, 3), [1, 4, 6, 4, 1]):
            g, l, wave = metric(label, 2, 0, 0, 0, p, carrier*(1+m/cycles), pol)
            observed += weight*electric(curvature(g, l)[2], q, carrier)/wave/16
        f, diff = factors(q, sigma, carrier)
        g = f+diff
        np.testing.assert_allclose(observed, pol*(np.array([[f, g], [g, f]])+cycles**-2),
                                   atol=1e-12, rtol=1e-12)
        main = observed[0, 0]-1j*observed[0, 1]
        other = observed[0, 0]+1j*observed[0, 1]
        # Use the closed-form difference to avoid cancellation in the tiny residual.
        defect = abs((1-XI*XI)*diff/(2*main))
        np.testing.assert_allclose(defect, abs(other/main-XI), atol=1e-14, rtol=0)
        print(f'{leg:3} {np.angle(main):17.8e} {defect:15.5e}')


if __name__ == '__main__':
    for key in CONTROLS:
        check(key)
