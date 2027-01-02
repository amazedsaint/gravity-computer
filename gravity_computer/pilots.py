"""Calibrate the affine arrival shift using four angular trigger patches."""
from dataclasses import dataclass
from math import cos, fsum, isfinite, pi, sin


@dataclass(frozen=True)
class PilotClock:
    weights: tuple[float, float, float, float]
    gain: float

    def delay(self, readings) -> float:
        """Predict a shift in the units of four measured offsets, center first."""
        times = tuple(readings)
        if len(times)!=4 or any(isinstance(t,bool) or not isfinite(t) for t in times):
            raise ValueError('supply four finite time offsets')
        return fsum(a*b for a,b in zip(self.weights,times))


def pilot_clock(angle_mrad: float = 1., azimuth_deg: float = 60.,
                patch_mrad: float = .1) -> PilotClock:
    """Weights for an angularly resolved target inside a 1 mrad field.

    Uniform solid-angle trigger patches at the pole and at 1 mrad with
    azimuths 0, 120 and 240 degrees. Gain multiplies a worst-case absolute
    error per clock. Zero patch radius is the limiting ray geometry.
    """
    if (any(isinstance(x,bool) or not isfinite(x) for x in
            (angle_mrad,azimuth_deg,patch_mrad)) or not 0<=angle_mrad<=1
            or not 0<=patch_mrad<=.1):
        raise ValueError('target angle 0–1 mrad, finite azimuth and patch radius 0–0.1 mrad')
    theta = angle_mrad*.001
    phi = (azimuth_deg%360)*pi/180
    loss = sin(patch_mrad*.0005)**2
    mu = 1-loss
    # Use half angles to avoid subtracting two nearly equal cosines.
    t = (2*sin(theta/2)**2-loss)/(mu*2*sin(.0005)**2)
    v = sin(theta)/(mu*sin(.001))
    ring = tuple((t+2*v*cos(phi-2*pi*j/3))/3 for j in range(3))
    weights = (1-t,*ring)
    return PilotClock(weights,fsum(abs(x) for x in weights))
