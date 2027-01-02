"""Static installation errors in the seven-station torsion experiment."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, isfinite


@dataclass(frozen=True)
class Leveling:
    geometry_pnm: float
    redistribution_pnm: float
    weight_pnm: float
    residual_weight_pnm: float
    reserved_pnm: float
    remaining_pnm: float
    mount_remaining_pnm: float
    within_allowance: bool


def _costs(shift_um,tilt_urad,swap_mg):
    u,t,m = [F(str(x))/10**6 for x in (shift_um,tilt_urad,swap_mg)]
    a=F('.1')
    geom=dm=0
    for j in range(1,4):
        d=F(j,4)-a
        for mass,arm,dist,tips in [(2,a,d-a,True),(2,F('.25'),max(d,F('.25')),False),
                                  (F('4.174'),F('.75'),max(d,F('.75')),False),
                                  (F('.5'),F('.75'),max(d,F('.75')),False)]:
            delta=2*u+(arm+a)*t
            D=dist-delta
            geom+=2*2*mass*(t/D**2+2*delta/D**3)
            dm+=2*(2*m*mass+4*m*tips)/D**2
    c=F('66.743')*a
    return c*geom,c*dm,2*a*m*F('9.80665')*t*10**12


def leveling(shift_um: float = 2., tilt_urad: float = 3., swap_mg: float = 1., *,
             common_trim: bool = False) -> Leveling:
    """Simultaneous worst-case torque costs, rounded up to 0.001 pN m.

    Each site can have an independent static center error, rotation and mass
    transfer between opposite tips. Uses standard gravity and reserves 0.60
    pN m for nominal coaxial ballast. With common_trim the entire nominal
    rail rotates together about the transverse axis, the dipole points along
    that axis at neutral and a fixed local spring cancels the neutral torque.
    Other wheel errors, including calibration, must fit the returned margin.
    A negative margin is inconclusive.
    """
    if type(common_trim) is not bool:
        raise ValueError('common_trim must be a boolean')
    for x,limit in ((shift_um,1000),(tilt_urad,1000),(swap_mg,100)):
        if isinstance(x,bool) or not isfinite(x) or not 0<=x<=limit:
            raise ValueError('need 0 to 1000 um, 0 to 1000 urad, 0 to 100 mg')
    position,transfer,weight = _costs(shift_um,tilt_urad,swap_mg)
    if common_trim:
        position,transfer,_ = _costs(shift_um,0,swap_mg)
    residual = weight*F('.395')**2/2 if common_trim else weight
    costs = [ceil(1000*x) for x in (position,transfer,weight,residual)]
    static = costs[0]+costs[1]+600
    total = static+costs[3]
    margin = F('14.5845')-F(total,1000)
    mount = (200 if common_trim else 100)-F(static+costs[2],1000)
    return Leveling(*(x/1000 for x in costs),total/1000,float(margin),float(mount),
                    min(margin,mount)>=0)
