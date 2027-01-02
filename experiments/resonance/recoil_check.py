"""Free transverse trace strain through two absorption fronts.

Linearized harmonic metric with ct in metres. The receiver is on axis at
Z, all vertices belong to the same thin circular ring. We subtract the
inactive hardware and measure strain divided by A=4GE/c^4 (units 1/m).
There is no spring or finite-arm light-transit model in this test.
"""
from math import hypot, pi
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.recoil import response, GAIN

import numpy as np
from scipy.special import roots_legendre

Z = 10.
RING = .04
LAG = 299792458/(2*pi*50000)
# Signed energy kE and speed beta along the direction away from the observer.
ABSORPTION = ((2., .5), (-1., 0.), (-1., 1.))


def component(b, w, d, k, beta, rule):
    """One straight source segment starting at a vertex at w=0.

    For transverse separation vector p of length d, the two metric entries
    h_tt/A and h_xx/A are k(1 +/- beta^2)/(2 L) after the retarded front,
    zero before. L is the retarded distance times the Doppler denominator.
    Since h_tx=0 the coordinate acceleration is (1/2) partial_x h_tt.
    Integrate twice and return displacement coefficient C in p*C and the
    additive local metric strain h_xx/(2 A).
    """
    r = np.sqrt(b*b+d*d)
    delta = w-r
    if delta.real <= 0:
        return 0., 0.
    q = 1-beta**2

    def distance(u):
        return np.sqrt((b+beta*u)**2 + q*d*d)

    # Differentiate the retarded step as well as the interior field.
    impulse = delta/(r*distance(r))
    if rule is None:
        # Exact integral by L''(u)=beta^2*q*d^2/L(u)^3. Rationalize
        # L(w)-L(r)-L'(r)*delta, which also handles beta=0 by continuity.
        start = distance(r)
        slope = beta*(b+beta*r)/start
        tail = q*delta**2/(start**2*(distance(w)+start+slope*delta))
    else:
        nodes, weights = rule
        u = r + delta*(1+nodes)/2
        tail = q*delta/2*np.dot(weights, (w-u)/distance(u)**3)
    return -k*(1+beta**2)*(impulse+tail)/4, k*q/(4*distance(w))


def numerical(b, w, d, k, beta, rule):
    """Trace mean is C + d C'/2 + h_xx/(2 A), equal to each on-axis
    transverse strain by ring symmetry. A complex step differentiates the
    entire displacement, including the quadrature limits, off the front.
    """
    h = 1.e-18
    c, metric = component(b, w, d+1j*h, k, beta, rule)
    return c.real + d*c.imag/(2*h), metric.real


def emission_integral(b, w, d, rule):
    """Compute emission from the three worldline segments separately.

    For beta=+/-1 the interior transverse gradient vanishes. Differentiate
    d^2 C, whose derivative divided by 2d is the same trace mean. This
    avoids subtracting nearly equal terms of order w/d^2 on the inward ray.
    """
    if w <= hypot(b, d):
        return 0.
    result = sum(numerical(b, w, d, -2., 0., rule))
    h = 1.e-18
    r = np.sqrt(b*b + (d+1j*h)**2)
    for beta in (-1, 1):
        # d^2/(r+beta*b) = r-beta*b, including the near-null denominator.
        scaled_impulse = -(w-r)*(r-beta*b)/(2*r)
        result += scaled_impulse.imag/(2*d*h)
    return result


def axial(b, w, k, beta):
    """Leading small-radius answer for one receding component."""
    if w <= b:
        return 0.
    return k*(2*(1-beta**2)-(1+beta**2)*((w/b)**2-1))/(8*(b+beta*w))


def emission(b, w, d):
    """Mean in docs/Impulse.md. The opposite null rays contribute 1/(2R)
    in total, cancelling the metric of the subtracted static energy.
    """
    r = hypot(b, d)
    if w <= r:
        return 0.
    u = w*w-r*r
    return (u-d*d)/(4*r**3)-3*d*d*u/(8*r**5)


def run(distance):
    near, far = distance+Z, 3*distance-Z
    times = [14., distance+near-1., distance+near+1.,
             distance+far-1., distance+far+1., 14.+LAG, 14.+2*LAG, 14.+24*LAG]
    errors = np.zeros(3)
    rules = [roots_legendre(n) for n in (16, 48, 128)]
    worst = 0.
    print("D", distance, "m. Free strains divided by A, in inverse metres")
    print("T          emission       moving         rest removed   null removed   total          thin total")
    for t in sorted(times):
        w = t-distance
        initial = emission_integral(distance-Z, t+distance, RING, rules[-1])
        np.testing.assert_allclose(initial, emission(distance-Z, t+distance, RING),
                                   rtol=1.e-12, atol=1.e-12)
        values = np.zeros(3)
        thin = ((t+distance)**2-(distance-Z)**2)/(4*(distance-Z)**3)
        for b in (near, far):
            point = []
            for j, (k, beta) in enumerate(ABSORPTION):
                reference = np.array(numerical(b, w, RING, k, beta, None))
                for i, rule in enumerate(rules):
                    actual = np.array(numerical(b, w, RING, k, beta, rule))
                    errors[i] = max(errors[i], max(abs(reference-actual)))
                values[j] += sum(actual)
                point.append(axial(b, w, k, beta))
            x = w/b
            check = (x-1)**2*(x+1)/(8*b*(x+2)) if x > 1 else 0.
            np.testing.assert_allclose(sum(point), check, atol=1.e-13, rtol=1.e-13)
            thin += check
        total = initial+sum(values)
        assert abs(thin*GAIN-response(t,distance)[0])<1.e-10
        worst = max(worst, abs((total-thin)/thin))
        print(f"{t:9.3f}", *(f"{v: .7e}" for v in (initial, *values, total, thin)))
    print("Max component quadrature errors vs closed displacement (16,48,128)",
          *(f"{v:.3g}" for v in errors))
    print(f"Max relative difference from thin-ring total {worst:.4g}")
    if errors[-1] > 1.e-9 or worst > 1.e-5:
        raise ArithmeticError("recoil cross-check")


if __name__ == "__main__":
    for source in (100., 500., 850.):
        run(source)
        print("Lag, free and critical axial detuning for fixed control energy")
        for lag in (0.,.94,1.,1.06,2.,3.,4.,24.):
            t = 14.+lag*LAG
            free,damped = response(t,source)
            print(lag, f"{free:.9g}", f"{damped:.9g}")
            if lag==1.:
                assert (damped>.005)==(source==100.)
