"""No-gravity transfer from an internal motor to the next receiver."""
from dataclasses import dataclass
from math import isfinite, pi, sqrt


@dataclass(frozen=True)
class Dither:
    plate_urad: float
    leakage_nrad: float
    fraction_of_bias: float
    phase_rad: float | None


def dither(frequency_hz: float = .005, stiffness: float = .1, damping: float = 1.,
           rate: float = 1.0001, drive: float = pi/8) -> Dither:
    """Harmonic response of station 4 to driving station 3 in a seven-site line.

    Ground torsional stiffness in N m/rad, dimensionless damping ratio, uniform
    reference rate in mechanical units and peak command in equivalent radians.
    Neighbor stiffness is 5 percent of ground. Phase refers to the differential
    twist relative to the command. This is an open-loop calibration signal.
    """
    from cmath import phase
    if (any(isinstance(x,bool) or not isfinite(x) for x in
            (frequency_hz,stiffness,damping,rate,drive))
            or not 0 <= frequency_hz <= 10 or not 1e-8 <= stiffness <= 10
            or not .001 <= damping <= 5 or not .1 <= rate <= 2 or not 0 <= drive <= .4):
        raise ValueError('check drive, plate stiffness, damping, frequency and reference rate')
    s = 2j*pi*frequency_hz*sqrt(2300)
    w = sqrt(stiffness/1e-5)
    link = w*w/20
    c = s*s/(s+1)**2
    r = s*s/(s+rate)**2
    base = s*s+2*damping*w*s+w*w+s*s*((1-c)+(2/23)*(1-r))
    # Eliminate the outermost sites on each identical side of the drive.
    end = base+link
    for _ in range(2):
        end = base+2*link-link*link/end
    neighbor = (-c*drive/(base+2*link-2*link*link/end))*link/end
    diff = (r-c)*neighbor
    return Dither(abs(neighbor)*1e6,abs(diff)*1e9,abs(diff)/9.723e-6,
                  phase(diff) if diff else None)
