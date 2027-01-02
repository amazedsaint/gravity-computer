"""Action-normalized bounds for a linear probe and fixed pump data."""
from math import sqrt, isfinite
import numpy as np


def budget(copies=2, error=0., overlap=0.):
    """Required norm gain and minimum conjugate norms for line and phase codes.

    Error is relative to the input symbol difference in each output.
    Overlap bounds pairwise overlaps of the normalized target mode vectors.
    """
    if (type(copies) is not int or copies<1 or not isfinite(error)
            or not isfinite(overlap) or not 0<=error<=1 or not 0<=overlap<=1):
        raise ValueError('positive port count and fractions in [0,1] required')
    q = sqrt(copies/(1+(copies-1)*overlap))*(1-error)
    return q, (q*q-1)/(2*q) if q>1 else 0., sqrt(max(q*q-1,0.))


def amplifier(copies=2, error=0., *, phase=False):
    """Tight finite canonical examples. Return A,B in z -> A z + B conj(z).

    Equal split of the amplified signal. Phase-preserving amplification
    requires one extra mode. These matrices specify no gravitational source.
    """
    q = max(1.,budget(copies,error)[0])
    n = copies+int(phase)
    a,b = np.eye(n),np.zeros((n,n))
    if phase:
        a[0,0] = a[-1,-1] = q
        b[0,-1] = b[-1,0] = sqrt(q*q-1)
    else:
        a[0,0],b[0,0] = (q+1/q)/2,(q-1/q)/2
    if copies==1:
        return a,b
    v = np.eye(n)[0].copy()
    v[:copies] -= 1/sqrt(copies)
    h = np.eye(n)-2*np.outer(v,v)/np.dot(v,v)
    return h@a,h@b
