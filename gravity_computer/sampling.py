"""Finite exposures on four split-diode currents. See docs/Sampling.md."""
from math import pi, isfinite


def sample(wheel_urad=440., reference_urad=433.436975, *, frequency_hz=100.,
           skew_us=100., ripple=.02, phase_rad=0., paired=True, spacing_ms=5.,
           weight=.5, sample_s=0., speed_urad_s=0., exposure_us=0., nodes=16):
    """Return one limited drive in 51.7 mV units. Shared angular velocity.

    The two beams have opposite sinusoidal power errors. phase_rad is relative
    to a falling zero at the midpoint between the latest right and left reads.
    A positive skew puts the left sample earlier. The second exposure precedes
    the latest one. Weight is the fraction on the latest exposure.
    """
    import numpy as np
    from scipy.special import erf
    pars = (wheel_urad,reference_urad,frequency_hz,skew_us,ripple,phase_rad,
            spacing_ms,weight,sample_s,speed_urad_s,exposure_us)
    if (not all(isfinite(x) for x in pars) or type(paired) is not bool or
            type(nodes) is not int or not 1<=nodes<=128 or not 0<=ripple<=1 or
            not 0<=weight<=1 or min(frequency_hz,spacing_ms,exposure_us)<0):
        raise ValueError("invalid exposure, weight, ripple or time parameter")
    delta = 1e-6*skew_us
    width = 1e-6*exposure_us
    if width:
        t,w = np.polynomial.legendre.leggauss(nodes)
        offsets,weights = (t-1)*width/2,w/2
    else:
        offsets,weights = np.array([0.]),np.array([1.])
    if paired:
        offsets = np.r_[offsets,offsets-spacing_ms*.001]
        weights = np.r_[weights*weight,weights*(1-weight)]
    a = 2**.5

    def half(angle,beam,side):
        times = sample_s+offsets-(delta if side<0 else 0.)
        power = 1-beam*ripple*np.sin(2*pi*frequency_hz*(times+(width+delta)/2)+phase_rad)
        theta = (angle+times*speed_urad_s)*1e-6
        if np.max(abs(theta))>=pi/4:
            raise ValueError("mirror outside reflection range")
        u = side*50*np.tan(2*theta)
        light = erf(3*a)*(erf(a*(3-u))-erf(a*(.01-u)))/2
        return weights@(power*light)

    r,l = (half(wheel_urad,1,i) for i in [1,-1])
    s,t = (half(reference_urad,-1,i) for i in [1,-1])
    return float(np.clip(25000*(r*t-l*s),-20,20))


def shutter(skew_us: float = .8, *, width_us: float = 2000., ripple: float = .02,
            extra_tv: float = 0.) -> float:
    """Relative half-power mismatch ceiling in ppm for arbitrary bounded flicker.

    Compare two equal rectangular exposures. extra_tv is a measured allowance
    on their total variation distance beyond the geometric mismatch.
    """
    values = (skew_us, width_us, ripple, extra_tv)
    if (any(isinstance(x, bool) or not isfinite(x) for x in values)
            or width_us <= 0 or not 0 <= ripple < 1 or not 0 <= extra_tv <= 1):
        raise ValueError("need positive width, 0 <= ripple < 1 and 0 <= extra_tv <= 1")
    d = min(1., abs(skew_us)/width_us+extra_tv)
    return 1e6*ripple*d/(1-ripple+ripple*d)


def optimal_mismatch(bins: int, ripple: float = .02) -> float:
    """Best worst-case ppm for an even number of maximum delays per exposure."""
    from math import log1p, tanh
    if (type(bins) is not int or not 2 <= bins <= 10**9 or bins % 2
            or isinstance(ripple, bool) or not 0 <= ripple < 1):
        raise ValueError("require an even bin count from 2 to 10^9 and 0 <= ripple < 1")
    return 1e6*tanh(-log1p(-ripple)/bins)


def read_margin(skew_us: float = .8, pointing_nrad: float = 97.23) -> float:
    """Conditional lower bound on signed h for one powered read at 300 K.

    Two 2 ms shutters. Each spot may wander by pointing_nrad from its own
    mechanical direction. Includes 20 ppm residual gain, an extra .00008 in
    kernel distance, and a conditional ideal counting allowance. The optical
    assumptions, probability and five-write induction are in docs/Speed.md.
    A bound below 10 does not establish a logic error.
    """
    from math import exp
    if (any(isinstance(x, bool) or not isfinite(x) for x in (skew_us, pointing_nrad))
            or abs(skew_us) > 100 or not 0 <= pointing_nrad <= 3000):
        raise ValueError("require |skew| <= 100 us and 0 <= pointing <= 3000 nrad")
    mismatch = shutter(skew_us, extra_tv=.00008)*1e-6
    eps = 20e-6+1.00002*mismatch
    # 0.695 B is the pre-pointing separation. Use the entire 2.1 ms span.
    gap = .695*9.723e-6-2*pointing_nrad*1e-9-5e-6*.0021
    comparison = (157*.983-.112)*gap-2*eps*(1+.112**2)
    power = .98 if comparison >= 0 else 1.02
    drive = 12500*power**2*comparison-.2-.790126
    target = min(19., max(-21., drive))
    return target-(21+target)*exp(-9.99)
