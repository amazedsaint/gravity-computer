"""Mass of a four-vane sight and gravitational pickup from fixed hardware."""
from dataclasses import dataclass
from math import cos, sin, pi, isfinite, fsum
from .suspension import BALLAST, GRAVITY

HEIGHT = .0332
WIDTH = .0064
Y0,Y1 = .0005,.0072
GAUGE = .0002
SIDE = .001
DENSITY = 2200.
VANE = (Y1-Y0)*WIDTH*GAUGE*DENSITY
POST = SIDE**2*HEIGHT*DENSITY
SPIN = 4*VANE*(GAUGE**2+Y0**2+Y0*Y1+Y1**2)/3+POST*SIDE**2/6
TRIM = SPIN*BALLAST/.00268
SHELL = BALLAST-TRIM
MASS = 2+SHELL+POST+4*VANE
FIRST = 2*HEIGHT+SHELL*(.75+HEIGHT)+POST*HEIGHT/2+4*VANE*WIDTH/2
INERTIA = (.01032+2*HEIGHT**2 + .00268-SPIN+SHELL*(.75+HEIGHT)**2
           + SPIN/2+POST*HEIGHT**2/3+4*VANE*WIDTH**2/3)


@dataclass(frozen=True)
class Head:
    glass_mg: float
    trim_mg: float
    length_mm: float
    clamp_mm: float
    stress_mpa: float
    local_pnm: float
    other_pnm: float
    total_pnm: float


def _pair(angle,dx,y,z):
    # Group equal masses under reflection before summing over the seven sites.
    def term(j):
        a=angle+j*pi/4
        x0,y0=.1*sin(a),.1*cos(a)
        return 66.743*(.45 if j%2==0 else .05)*(dx*y0-y*x0)/(
            (dx-x0)**2+(y-y0)**2+z*z)**1.5
    return fsum(term(j) for j in range(8))


def head(mass_g: float=500., imbalance: float=1., site: int=3,
         yaw_urad: float=0., diameter_um: float=147.) -> Head:
    """Evaluate fixed bracket spheres on all seven sites against one tip ring.

    The two spherical loads divide mass_g in fractions (1±imbalance)/2.
    Other torques, including glass and fold gravity, are outside this reading.
    The loaded fiber uses 31 GPa effective shear modulus. Dimensions in SI
    internally. Negative clamp space means the proposed parts overlap.
    """
    for x,lo,hi in [(mass_g,0,600),(imbalance,-1,1),(yaw_urad,-400000,400000),
                    (diameter_um,120,200)]:
        if isinstance(x,bool) or not isfinite(x) or not lo<=x<=hi:
            raise ValueError('need 0–600 g, imbalance ±1, yaw ±400000 urad and 120–200 um')
    if type(site) is not int or not 0<=site<7:
        raise ValueError('site is an integer from 0 to 6')
    torque=[]
    for j in range(7):
        dx=.25*(j-site)+.084
        # At yaw zero the reflected terms are equal and opposite.
        high=_pair(yaw_urad*1e-6,dx,.035,.045)
        low=-high if yaw_urad==0 else _pair(yaw_urad*1e-6,dx,-.035,.045)
        torque.append(mass_g*.0005*((1+imbalance)*high+(1-imbalance)*low))
    length=31e9*pi*(diameter_um*1e-6)**4/32e-5
    stress=4*MASS*GRAVITY*1e6/(pi*diameter_um**2)
    return Head(1e6*(POST+4*VANE),1e6*TRIM,length*1000,
                (.2-HEIGHT-length)*1000,stress,torque[site],
                fsum(torque[:site]+torque[site+1:]),fsum(torque))
