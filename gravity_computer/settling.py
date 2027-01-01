"""Ideal held-control restoration. Times are in slow RC units."""
from math import exp, isfinite, sqrt


def target(f):
    return 2*f/(1+f*f)


def response(f, t, ratio=.1):
    """Zero-history response for zero delay and distinct real rates."""
    if not all(map(isfinite, (f, t, ratio))) or t < 0 or ratio <= 0:
        raise ValueError("expected finite drive, nonnegative time and positive ratio")
    disc = (1-ratio)**2-4*ratio*f*f
    if disc <= 0:
        raise ValueError("this formula requires distinct real rates")
    fast = (1+ratio+sqrt(disc))/(2*ratio)
    slow = (1+f*f)/(ratio*fast)
    return target(f)*(1-(fast*exp(-slow*t)-slow*exp(-fast*t))/(fast-slow))


def margins(max_drive=1.1, ratio=.1, delay=.05, alpha=4., decay=.3):
    """Positive margins suffice for monotonicity after reset (held
    drive, constant delay) and contraction (same bounded drive and lag).
    """
    if not all(map(isfinite, (max_drive, ratio, delay, alpha, decay))) or not (
            max_drive >= 0 and 0 < ratio <= 1 and delay >= 0 and alpha > 0 and decay > 0):
        raise ValueError("invalid control bound, time scale or exponential rate")
    k = max_drive/sqrt(ratio)
    b = k*delay*sqrt(1+k*k)
    return (-(1-alpha)*(1-ratio*alpha)-max_drive**2*exp(alpha*delay),
            1-decay-b*exp(decay*delay))
