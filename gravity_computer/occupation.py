"""Scalar occupation code inspired by Vacuum gravitational collapse I, Vi1.

Data levels are 0 and 1. A separate reference input must be supplied.
Two identical polynomials specify two desired tracks in the ideal scalar
rule. Neither physical routing nor propagation is modeled here.
"""
from dataclasses import dataclass
from fractions import Fraction
from math import isfinite
from numbers import Rational


def _fourth(z):
    """|z|^4, keeping integer and Fraction coordinates exact."""
    if not isinstance(z, (Rational, float, complex)):
        raise TypeError("expected an integer, Fraction, float or complex field")
    if not isinstance(z, Rational) and not (isfinite(z.real) and isfinite(z.imag)):
        raise ValueError("nonfinite input")
    p = (z.real**2 + z.imag**2)**2
    if not isinstance(p, Rational) and not isfinite(p):
        raise OverflowError("fourth power outside numerical range")
    return p


def phi(z):
    """Occupation restorer (4 |z|^4 - |z|^16)/3."""
    p = _fourth(z)
    y = 4*p - p**4
    if isinstance(y, Rational):
        return Fraction(y, 3)
    if not isfinite(y):
        raise OverflowError("restored field outside numerical range")
    return y/3


def xi(z):
    """Common factor on a bit vector multiplied by the same envelope z."""
    return phi(_fourth(z)**4)


def tracks(x, y, reference):
    """Two prescribed scalar NAND outputs. The reference has nominal level 1."""
    u, v, r = _fourth(x), _fourth(y), _fourth(reference)
    s = r*r
    out = phi(s*(s-u*v))
    return out, out


@dataclass(frozen=True)
class ErrorCertificate:
    """Attained output amplitude errors for independent complex input disks."""
    occupied: Fraction  # largest error over 00, 01, 10
    empty: Fraction     # largest error on 11

    @property
    def worst(self):
        return max(self.occupied, self.empty)


def error_certificate(data=Fraction(1, 25), reference=Fraction(1, 1000)):
    """Sharp scalar errors, using rational radii for the two data and reference.

    See docs/Occupation.md for the proof. The range restrictions ensure
    monotonicity of the inner polynomial throughout each input region.
    """
    if not all(isinstance(d, Rational) for d in (data, reference)):
        raise TypeError("use Fraction or integer radii")
    if not 0 <= data <= Fraction(1, 20) or not 0 <= reference <= Fraction(1, 500):
        raise ValueError("data radius must be in [0,.05], reference in [0,.002]")
    lo, hi = (1-reference)**8, (1+reference)**8
    # The H intervals contain 1 for occupied outputs and 0 for empty outputs.
    lower = lo*(lo-data**4*(1+data)**4)
    upper = hi**2
    left = lo*(lo-(1+data)**8)
    right = hi*(hi-(1-data)**8)
    return ErrorCertificate(1-min(phi(lower), phi(upper)), max(phi(left), phi(right)))
