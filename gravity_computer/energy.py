"""Upper bounds on outgoing square-root free energy in selected radiation bands.

See docs/EnergyBounds.md. Convenience calculations use floating point.
The bounds apply to mixed perturbative coefficients only.
"""
from math import isfinite, pi, sqrt

COEFFICIENT = 13*10**18
C = 299792458
G = 6.67430e-11


def _positive(value):
    if not (isfinite(value) and value > 0):
        raise ValueError("expected a finite positive number")
    return value


def energy_unit(hz=900.):
    """Joules per unit squared lab frequency-weighted spectral norm."""
    return pi*C**5/(2*G*_positive(hz))


def _validate_radius(radius, link):
    limit = 1e-7 if link else 1e-3
    if _positive(radius) > limit:
        raise ValueError("outside certified lab spectral radius")


def coefficient(radius, *, link=False):
    """Weighted L² constant including the cap radius. link selects free
    four-wave scattering with fixed fresh plus, plus, cross screens.
    """
    _validate_radius(radius, link)
    # Split the seventh power to avoid premature underflow.
    k = 1424*radius**3.5 if link else (COEFFICIENT*radius**3)*radius**4
    if k < 2.23e-308:
        raise ArithmeticError("coefficient below normal floating point range")
    return k


def gain_bound(radius, joules, hz=900., *, link=False):
    """Upper bound on the smaller amplitude gain using the combined
    auxiliary budget at both destinations. Excludes the signal energy.
    """
    budget = joules/energy_unit(hz)
    if not (isfinite(budget) and budget >= 0):
        raise ValueError("invalid pump budget")
    k = coefficient(radius, link=link)
    return k*(budget/6)**1.5 if link else k*(budget/(6*sqrt(2)))**3


def unity_floor(radius, hz=900., *, link=False):
    """Necessary combined pump joules for unity in both selected terms."""
    _validate_radius(radius, link)
    unit = 6*energy_unit(hz)
    factor = 1424**(-2/3) if link else sqrt(2)*COEFFICIENT**(-1/3)
    return unit*factor*radius**(-7/3)
