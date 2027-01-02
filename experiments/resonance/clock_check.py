"""First-order free-clock signal from a symmetric pair of null pulses.

Use t=ct in metres. At t=-D+s and z=D a resting energy 2E becomes
two opposite pulses of energy E each. Compare to the same energy at rest.
The measurement precedes both absorption events at t=D+s. Linear harmonic
gauge, signature (-+++), units mu=GE/c^4. The incident +z plane phase is
proportional to t-z. The receiver starts at rest, synchronized in the
unaffected region, and reads at fixed proper time labelled by T.

Direct calculation: convolve the retarded metric with a smooth distribution
in s, differentiate the convolved metric by finite differences, and integrate
the geodesic acceleration twice. Compare to integrating a closed response
over s instead. This is numerical verification, not a remainder bound.
"""
from math import hypot, log

import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

D, Z, V = 100., 10., 0.
T = Z + V
WIDTH = .25  # Half-support in metres of the emission-time distribution.


def bump(x):
    return np.exp(-1/(1-x*x)) if abs(x) < 1 else 0.


NORM = WIDTH * quad(bump, -1., 1., epsabs=1.e-14, epsrel=1.e-13)[0]


def closed(b):
    """Return optical delay, time lapse, z displacement and phase length / mu."""
    a = D-Z
    r = hypot(a, b)
    lower = b*b/(r+a)

    def terms(s):
        delta = T+D-s-r
        if not (delta > 0 and T < D+s):
            raise ValueError("the test assumes emission front passed, no absorption")
        lp, lm = log(1+delta/(r+a)), log(1+delta/lower)
        # Integrating the null condition starts at the intersection of
        # t=z+V and t+D-s=hypot(D-z,b). The displacement includes the
        # front impulse from the z derivative of the source step.
        return (4*lm, 2*(lp+lm-delta/r),
                2*(lp-lm-a*delta/r**2-a*delta**2/(2*r**3)),
                -2*lower*delta/r**2+a*delta**2/r**3)

    return np.array([quad(lambda s: terms(s)[i]*bump(s/WIDTH)/NORM,
                          -WIDTH, WIDTH, epsabs=1.e-13, epsrel=1.e-13)[0]
                     for i in range(4)])


def direct(b, n, step):
    nodes, weights = roots_legendre(n)

    def metric(t, z):
        """Retarded h_tt=h_zz and h_tz divided by mu, inactive state subtracted."""
        # A pressureless resting 2E has half its trace-reversed 00 source
        # in h_tt, h_zz. Each null source is trace free. Its retarded
        # distance times the angular Doppler factor is t+D-s +/- (D-z).
        t, z = np.broadcast_arrays(t, z)
        a = D-z
        r = np.hypot(a, b)
        stop = np.clip(t+z-b*b/(r+a), -WIDTH, WIDTH)
        half = (stop+WIDTH)[:, None]/2
        s = half*(1+nodes)-WIDTH
        gap = 1-(s/WIDTH)**2
        density = np.exp(np.divide(-1., gap, out=np.full_like(gap, -np.inf), where=gap>0))/NORM
        dw = 4*half*weights*density
        minus = np.divide(dw, (t+z)[:, None]-s, out=np.zeros_like(dw), where=dw != 0)
        plus = dw/((t+2*D-z)[:, None]-s)
        return ((minus+plus-dw/r[:, None]).sum(1), (minus-plus).sum(1))

    def rule(onset, stop, end=None):
        # Split the smeared front from the later logarithmic tail. Nodes
        # include a margin before onset for the finite-difference stencil.
        edges = [onset-2*step, onset, onset+2*WIDTH if end is None else end]
        while edges[-1] < stop:
            edges.append(min(stop, onset+2*(edges[-1]-onset)))
        left = np.array(edges[:-1])[:, None]
        half = np.diff(edges)[:, None]/2
        return (left+half*(1+nodes)).ravel(), (half*weights).ravel()

    # An incoming flat plane wave has no first-order transverse endpoint
    # contribution, so evaluate the eikonal on the unperturbed path.
    z0 = (-WIDTH-V+b*b/(2*D+V+WIDTH))/2
    z1 = (WIDTH-V+b*b/(2*D+V-WIDTH))/2
    z, w = rule(z0, Z, z1)
    h00, h0z = metric(z+V, z)
    ray = w @ (h00+h0z)
    t, w = rule(hypot(D-Z, b)-D-WIDTH, T)
    clock = w @ metric(t, Z)[0]/2

    def difference(h):
        # z'' = (1/2) d_z h00 - d_t h0z on the background worldline.
        return .5*metric(t, Z+h)[0] - metric(t+h, Z)[1]

    def centered(h):
        return (difference(h)-difference(-h))/(2*h)

    acceleration = (4*centered(step)-centered(2*step))/3
    displacement = w @ ((T-t)*acceleration)
    return np.array([ray, clock, displacement, clock-displacement-ray])


def main():
    print("Symmetric emission. D=100 m, Z=T=10 m, V=0, bump half-width 0.25 m")
    print("All lengths divided by GE/c^4. Phase convention t-z.")
    print("b(m) nodes stencil(m)    ray             clock           displacement    signal         max abs error")
    signals = []
    for b in (1., 2., 4.):
        reference = closed(b)
        for n, step in ((40, .004), (80, .002), (160, .001)):
            actual = direct(b, n, step)
            print(f"{b:.0f}    {n:3d}   {step:.3f}     ", *(f"{x: .11f}" for x in actual),
                  f"  {max(abs(actual-reference)):.3e}")
        np.testing.assert_allclose(actual, reference, rtol=0, atol=1.e-7)
        signals.append(actual[-1])
    print("Direct signal differences for (1,2) and (2,4) m",
          *(f"{v:.10g}" for v in -np.diff(signals)))


if __name__ == "__main__":
    main()
