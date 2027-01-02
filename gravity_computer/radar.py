"""First-order radar distance of a free transverse arm after complete fronts.

Return ct, pitch and radii in metres. A ring density is proportional to
1 + epsilon cos(mode*azimuth), with even mode for central inversion symmetry.
The result is in detuning units for a fixed fractional linewidth.
"""
from math import isfinite, pi
import numpy as np

from .recoil import GAIN


def radar(time, source=100., z=10., arm=.01, radius=.04,
          mode=4, epsilon=0., orientation=0., nodes=96, directions=None):
    """Use the clock at the center. Reject windows straddling any front."""
    if (not all(map(isfinite,(time,source,z,arm,radius,epsilon,orientation)))
            or not -source < z < source or not 0 < arm < radius
            or abs(epsilon)>1 or not isinstance(mode,int) or mode<2 or mode%2
            or not isinstance(nodes,int) or nodes < 4*mode):
        raise ValueError("require a hollow ring, an even mode and resolved quadrature")
    if directions is None:
        angle = np.arange(nodes)*(2*pi/nodes)
        weight = 1+epsilon*np.cos(mode*(angle+orientation))
    else:
        # Exact angular sum for equally weighted antipodal pairs.
        axes = np.asarray(directions, float)
        if (axes.ndim != 1 or not axes.size or not np.isfinite(axes).all()
                or epsilon != 0):
            raise ValueError("use a finite list of pair axes without a density ripple")
        angle = np.concatenate((axes,axes+pi))-orientation
        weight = np.ones_like(angle)
    along = radius*np.cos(angle)
    p = arm-along
    d2 = arm**2+radius**2-2*arm*along
    def avg(values):
        return float(np.mean(weight*values))

    def active(b, end):
        if end < b:
            return False
        if end-2*arm <= np.hypot(b,radius+arm):
            raise ValueError("front too near the light path for the complete-front formula")
        return True

    a, u = source-z, time+source
    if not active(a,u):
        return 0.
    # The null metric terms cancel the clock. Integrate the singular
    # mirror kick by the Fourier series of log distance inside the ring.
    r = np.sqrt(a*a+d2)
    transverse = np.sqrt(a*a+radius**2-along**2)
    inverse = -epsilon*np.cos(mode*orientation)*(arm/radius)**mode/(2*arm)
    if directions is not None:
        inverse = avg(p/d2)
    value = -(u-arm-a)*inverse
    value += avg(p/(r+a)+p*((u-arm)**2-r*r)/(4*r**3))
    value += arm/(2*np.hypot(a,radius))
    value -= avg(np.arcsinh(p/transverse)+np.arcsinh(along/transverse))

    w = time-source
    for b in (source+z,3*source-z):
        if not active(b,w):
            continue
        r = np.sqrt(b*b+d2)
        delta = w-arm-r
        for k,beta in [(2.,.5),(-1.,0.),(-1.,1.)]:
            q = 1-beta**2
            start = np.sqrt((b+beta*r)**2+q*d2)
            finish = np.sqrt((b+beta*(w-arm))**2+q*d2)
            slope = beta*(b+beta*r)/start
            tail = q*delta**2/(start**2*(finish+start+slope*delta))
            value -= k*(1+beta**2)*avg(p*(delta/(r*start)+tail))/4
            if not q:
                continue  # The null leg cancels its own clock integral.
            # Q^2 = (x+m)^2 + h^2 on either light path.
            for base,sign in [(w-2*arm,1.),(w,-1.)]:
                y = b+beta*base
                m = sign*beta*y-q*along
                h = np.sqrt(y*y+q*radius**2-m*m)
                ray = avg(np.arcsinh((arm+m)/h)-np.arcsinh(m/h))
                value += k*ray/4
            if beta == 0.:
                clock = 2*arm/np.hypot(b,radius)
            else:
                height = np.sqrt(q)*radius
                clock = (np.arcsinh((b+beta*w)/height)
                         -np.arcsinh((b+beta*(w-2*arm))/height))/beta
            value -= k*(1+beta**2)*clock/8
    return GAIN*value/arm


def paired_arm(azimuth, orientation, time, source=850., z=10., arm=.01, radius=.04):
    """Free radar for an antipodal pair after emission and before absorption."""
    a = source-z
    if (not all(map(isfinite,(time,azimuth,orientation,source,z,arm,radius)))
            or not 0 < arm < radius or not -source < z < source
            or time+source-2*arm <= np.hypot(a,radius+arm)
            or time >= 2*source-abs(z)):
        raise ValueError("require all paths inside emission and before absorption")
    p0 = radius*np.cos(np.asarray(orientation)-azimuth)
    w = time+source-arm
    length = arm/(2*np.hypot(a,radius))
    for along in (p0,-p0):
        p = arm-along
        d2 = radius**2+arm**2-2*arm*along
        r = np.sqrt(a*a+d2)
        h = np.sqrt(a*a+radius**2-along**2)
        length += (p*((w*w-r*r)/(4*r**3)-(w-r)/d2)
                   -np.arcsinh(p/h)-np.arcsinh(along/h))/2
    return GAIN*length/arm
