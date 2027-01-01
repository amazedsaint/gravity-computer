"""Angular constraints at null infinity. No interior evolution.

Exact arithmetic for the cubic cutoff, two checks of the optimized weight,
and sample energy budgets. All energies use angular mean, with G=c=1.
"""
from fractions import Fraction
from math import atanh, isclose, sqrt
from scipy.integrate import quad


def cubic_norm():
    # In t=5x-3 the norm is 18/5 times the integral on [0,1]
    # of (16-6t-t^2)^2 * (1-2t)^2. Multiply coefficients exactly.
    coeff = [1]
    for poly in ([16, -6, -1], [16, -6, -1], [1, -2], [1, -2]):
        out = [0] * (len(coeff)+len(poly)-1)
        for i, c in enumerate(coeff):
            for j, d in enumerate(poly):
                out[i+j] += c*d
        coeff = out
    return Fraction(18, 5)*sum(Fraction(c, i+1) for i, c in enumerate(coeff))


def moments(a, b):
    # Integral of x^j/(1-x^2)^2 for j=0,1,2.
    r = b/(1-b*b)-a/(1-a*a)
    h = atanh(b)-atanh(a)
    s = 1/(1-b*b)-1/(1-a*a)
    return ((r+h)/2, s/2, (r-h)/2)


def run():
    a, b = .6, .8
    w = lambda x: (1-x*x)**2
    integrate = lambda f: quad(f, a, b, epsabs=1e-12, epsrel=1e-12)[0]
    cubic = cubic_norm()
    assert cubic == Fraction(34884, 175)
    direct = integrate(lambda x: .5*w(x)*(150*(1-2*(5*x-3)))**2)
    assert isclose(direct, float(cubic), rel_tol=1e-13)
    i0, i1, i2 = moments(a, b)
    for j, moment in enumerate((i0, i1, i2)):
        assert isclose(integrate(lambda x: x**j/w(x)), moment, rel_tol=1e-13)
    mu = i1/i0
    v = i2-i1*mu
    assert a < mu < b and v > 0
    second = lambda x: (mu-x)/(v*w(x))
    # Clamped boundary conditions and squared Hessian via independent quadrature.
    assert abs(integrate(second)) < 1e-10
    assert abs(integrate(lambda x: (b-x)*second(x))-1) < 1e-10
    optimum = integrate(lambda x: .5*w(x)*second(x)**2)
    assert isclose(optimum, .5/v, rel_tol=1e-11)
    assert 0 < optimum < cubic
    print("Bondi angular constraint. Initially dark target and collar.")
    print("Mean square trace-free Hessian, cubic and optimized", cubic, f"{optimum:.12g}")
    print("Lower coefficient in T*E_collar >= coefficient*E_history^2",
          2/cubic, f"{4*v:.12g}")
    print("k T allocation_to_dark_cap minimum_collar_energy_if_kept cap_upper_with_budget_2")
    for k in (4, 8, 32, 64):
        available = 2-2/k
        for T in (1, 1/k):
            coefficient = 4*v/T
            cost = coefficient*available**2
            # E_H + coefficient*E_H^2 <= available.
            cap = 2*available/(1+sqrt(1+4*coefficient*available))
            assert 0 < cap < available
            assert isclose(cap+coefficient*cap**2, available)
            print(k, T, available, f"{cost:.10f}", f"{cap:.10f}")
    print("Boundary inequalities checked. No assertion of attainability.")


if __name__ == "__main__":
    run()
