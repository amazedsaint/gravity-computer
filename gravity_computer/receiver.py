"""Two receiver geometries. All outputs are model predictions."""
from dataclasses import dataclass
from math import cos, sin, tan, radians, sqrt, pi, isfinite


def _check(value, low, high):
    if isinstance(value,bool) or not isfinite(value) or not low <= value <= high:
        raise ValueError(f'expected a finite number from {low} to {high}')


@dataclass(frozen=True)
class Spot:
    horizontal_nm: float
    vertical_nm: float
    error_nm: float
    translation_nm: float


def spot(yaw_urad: float = 9.723, x_um: float = 1., y_um: float = 0.,
         tilt_x_urad: float = 0., tilt_y_urad: float = 0.,
         incidence_deg: float = 45., aim_y_mm: float = 0.,
         aim_z_mm: float = 0.) -> Spot:
    """Trace the central ray onto a detector 50 mm from the nominal hub.

    All components use the local mount frame. Positive spindle tilt points
    down and toward the named axis. The plane passes through the moving hub.
    Error is the signed horizontal change relative to pure yaw.
    """
    for value in (yaw_urad,tilt_x_urad,tilt_y_urad):
        _check(value,-1000,1000)
    for value in (x_um,y_um):
        _check(value,-100,100)
    _check(incidence_deg,-60,60)
    _check(aim_y_mm,-10,10)
    _check(aim_z_mm,-50,50)
    a = yaw_urad*1e-6
    u,v = tilt_x_urad*1e-6,tilt_y_urad*1e-6
    # Shortest rotation carrying the down axis to (u,v,-sqrt(1-u²-v²)).
    nz = u*cos(a)-v*sin(a)
    d = nz/(1+sqrt(1-u*u-v*v))
    nx,ny = cos(a)-u*d,-sin(a)-v*d
    c,s = cos(radians(incidence_deg)),sin(radians(incidence_deg))
    dot = -c*nx+s*ny
    path = (1000*(nx*x_um+ny*y_um)-1e6*(ny*aim_y_mm+nz*aim_z_mm))/dot
    rx,ry,rz = -c-2*dot*nx,s-2*dot*ny,-2*dot*nz
    length = (50e6+(c*c-s*s)*path)/(c*rx+s*ry)
    dx = s*rx-c*ry
    x = -2*c*s*path+length*dx
    shift = 1000*(nx*x_um+ny*y_um)/dot
    return Spot(x,length*rz,x-50e6*tan(2*a),
                shift*(-2*c*s+(c*c-s*s)*dx/(c*rx+s*ry)))


@dataclass(frozen=True)
class Collector:
    fraction_upper: float
    required_radius_km: float
    light_time_s: float


def collector(radius_km: float = 83000., patch_mrad: float = .1,
              max_hz: float = 900.9, fraction: float = .5) -> Collector:
    """Planar scalar squared-norm budget for one circular angular cap.

    The radius lower bound uses projected cap area bounded by that of an
    on-axis cap. This is a necessary condition, with no detector efficiency.
    """
    for x,lo,hi in ((radius_km,0,1e12),(patch_mrad,1e-6,10),
                    (max_hz,1e-6,1e12),(fraction,1e-12,1)):
        _check(x,lo,hi)
    c = 299792.458
    rate = pi*max_hz*sin(patch_mrad*.001)/c
    # Certified half-norm threshold for arbitrary profiles on a disk.
    lower = 1.6678729536/2 if fraction >= .5 else 0.
    r = max(sqrt(fraction),lower)/rate
    return Collector(min(1.,(radius_km*rate)**2),r,r/c)
