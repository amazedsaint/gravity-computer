"""Small transverse motion of a torsion balance with a lower counterweight."""
from dataclasses import dataclass
from math import isfinite, pi, sqrt, tanh

GRAVITY = 9.80665
BALLAST = .00268 / (.4*(.10**5-.08**5)/(.10**3-.08**3))
MASS = 2+BALLAST
FIRST = .75*BALLAST
INERTIA = .01+.00032+.00268+.75*FIRST
TENSION = MASS*GRAVITY


@dataclass(frozen=True)
class Suspension:
    length_m: float
    clearance_mm: float
    stress_mpa: float
    bend_mm: float
    low_hz: float
    high_hz: float
    static_urad: float
    hub_nm: float
    rock_urad: float
    dipole_pnm: float
    driven_yaw_nrad: float


def _wire(diameter_um):
    d = diameter_um*1e-6
    length = 31e9*pi*d**4/(32*1e-5)
    bend = sqrt(72e9*pi*d**4/(64*TENSION))
    c = bend*tanh(length/(2*bend))
    k = TENSION/(length-2*c)
    h = FIRST*GRAVITY+TENSION*bend/tanh(length/bend)
    return length,bend,c,k,h


def suspension(frequency_hz: float = 1.44113, base_nm: float = 1.,
               decay_per_s: float = .1, diameter_um: float = 150.,
               swap_mg: float = 1.) -> Suspension:
    """Harmonic response at neutral. Drive the top clamp perpendicular to the dipole.

    The specified damping coefficient multiplies the mass matrix in the moving
    base frame. Length uses an effective loaded shear modulus of 31 GPa. Negative
    clearance means the fiber reaches the reference sphere. The calculation
    does not qualify a material, account for clamp size or certify the readout.
    """
    for x,lo,hi in ((frequency_hz,0,10),(base_nm,0,1000),(decay_per_s,.001,2),
                    (diameter_um,120,200),(swap_mg,0,10)):
        if isinstance(x,bool) or not isfinite(x) or not lo<=x<=hi:
            raise ValueError('need 0–10 Hz, 0–1000 nm, 0.001–2 per s, 120–200 um and 0–10 mg')
    length,bend,c,k,h = _wire(diameter_um)
    a,b,z = k,-k*c,h+k*c*c
    det = MASS*INERTIA-FIRST**2
    trace = a*INERTIA+z*MASS-2*b*FIRST
    root = sqrt(trace**2-4*det*k*h)
    low,high = sqrt(2*k*h/(trace+root)),sqrt((trace+root)/(2*det))
    s = 2j*pi*frequency_hz
    u = s*(s+decay_per_s)
    p,q,r = a+u*MASS,b+u*FIRST,z+u*INERTIA
    # Relative displacement from base acceleration, then return to lab coordinates.
    scale = -s*s*base_nm*1e-9/(p*r-q*q)
    x = base_nm*1e-9+scale*(r*MASS-q*FIRST)
    tilt = scale*(p*FIRST-q*MASS)
    dipole = .2e-6*swap_mg
    torque = dipole*abs(s*s*x+GRAVITY*tilt)
    yaw = torque/(1e-5*(1+2300*abs(s)**2))
    stress = 4*TENSION*1e6/(pi*diameter_um**2)
    return Suspension(length,1000*(.2-length),stress,1000*bend,
                      low/(2*pi),high/(2*pi),1e6*dipole*GRAVITY/h,
                      1e9*abs(x),1e6*abs(tilt),1e12*torque,1e9*yaw)
