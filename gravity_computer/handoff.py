"""Two rotated six-mode children and finite split-diode wheel readout."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets
from math import lcm
import numpy as np
from scipy.special import erf
from .exchange import CENTERS, POINT, SEED, VERTICES
from .detuning import PORTS, trim, transfer


def frame(n):
    """Rational positively oriented screen, for a unit vector away from -z."""
    e, _, z = np.eye(3,dtype=object)
    e = e - n[0]*(n+z)/(1+n[2])
    return np.array([e,np.cross(n,e),n],dtype=object).T


def turn(t):
    """Rotation about local z. t = tan(roll/2)."""
    c,s = (1-t*t)/(1+t*t),2*t/(1+t*t)
    return np.array([[c,-s,0],[s,c,0],[0,0,1]],dtype=object)


def layout(twists, depth=1):
    """Exact world frames and the indices of each cell in the union."""
    if len(twists)!=2:
        raise ValueError('two half-angle tangents required')
    frames = [frame(np.array(n,dtype=object)*F(1,85)) for n in CENTERS]
    if type(depth) is not int or not 1<=depth<=4:
        raise ValueError('enumerate one to four levels below the root')
    cells = [list(range(6))]
    axes = [np.eye(3,dtype=object)]
    turns = [frames[p]@turn(F(t))@frames[1].T for p,t in zip(PORTS,twists)]
    for i in range(2**depth-1):
        for p,r in zip(PORTS,turns):
            u = axes[i]@r
            axes.append(u)
            ids = []
            for j,f in enumerate(frames[:6]):
                ids.append(cells[i][p] if j==1 else len(frames))
                if j!=1:
                    frames.append(u@f)
            cells.append(ids)
    return frames,cells


def shell(twists, depth=1):
    """Enumerate all non-forward ++- channels with integer momenta."""
    frames,cells = layout(twists,depth)
    n = [tuple(f[:,2]) for f in frames]
    if len(set(n))!=len(n):
        raise ValueError('coincident carriers')
    d = lcm(*(v.denominator for row in n for v in row))
    vectors = [tuple(int(d*v) for v in row) for row in n]
    poles = set()
    gap = 10*d*d
    for i,j in multisets(range(len(n)),2):
        a,b,c = (x+y for x,y in zip(vectors[i],vectors[j]))
        for k,(x,y,z) in enumerate(vectors):
            if k in (i,j):
                continue
            defect = abs((a-x)**2+(b-y)**2+(c-z)**2-d*d)
            if defect==0:
                poles.add((i,j,k))
            else:
                gap = min(gap,defect)
    expected = set()
    for ids in cells:
        for row in VERTICES:
            a,b,c,e = (ids[j] for j in row)
            for i,j,k,l in ((a,b,c,e),(c,e,a,b)):
                expected.update((min(i,j),max(i,j),r) for r in (k,l))
    assert expected<=poles
    return sorted(poles-expected),F(gap,d*d)


TWISTS = (3,1)
ROLL = 2*np.arctan(TWISTS)


def calibration():
    """Fixed phase of H1,H2 relative to each cell's own screen and clock."""
    v = transfer(offsets=trim(1),kappa=1)
    return -np.angle(v[PORTS])-2*ROLL


def branch(seed=SEED, *, errors=(0.,0.), tol=1e-11):
    """Conditional lossless propagation. Errors are additional child rolls in rad."""
    errors = np.asarray(errors,float)
    if errors.shape!=(2,) or not np.isfinite(errors).all():
        raise ValueError('two finite roll errors required')
    params = dict(offsets=trim(1),kappa=1,phases=calibration(),tol=tol)
    parent = transfer(seed,**params)
    incoming = np.exp(2j*(ROLL+errors))*parent[PORTS]
    children = np.array([transfer(z,**params) for z in incoming])
    return parent,incoming,children


def contrast(angle):
    """Split photodiode current / incident current. Fixed translated Gaussian."""
    u = 50*np.tan(2*np.asarray(angle))
    a = np.sqrt(2)
    def half(x):
        return (erf(a*(3-x))-erf(a*(.01-x)))/2
    return erf(3*a)*(half(u)-half(-u))


def sensor(wheel,reference,*,skew=0.):
    """Opposite fractional calibration errors on the two channels."""
    if not np.isfinite(skew):
        raise ValueError('finite calibration error required')
    signal = (1+skew)*contrast(wheel)-(1-skew)*contrast(reference)
    return np.clip(12500*signal,-20,20)


def capture(radius, frequency=900., rho=.0008):
    """Upper bound on the L² fraction in a disk for a transverse spectral cap."""
    if not np.isfinite([radius,frequency,rho]).all() or min(radius,frequency,rho)<=0:
        raise ValueError('positive finite radius (m), frequency (Hz) and cap required')
    x = np.pi*frequency*radius*rho/299792458.
    return min(1.,x)**2


def cross_drive(wheel, reference, *, powers=(1.,1.), gains=(1.,1.,1.,1.)):
    """Simultaneous split-diode target. Radians, powers relative to 10 µW.

    Gains are residual response ratios in wheel R,L and reference R,L order.
    No electronic pedestal, tracking dynamics or light coupling between wheels.
    """
    from math import sqrt, pi
    if (np.shape(powers)!=(2,) or np.shape(gains)!=(4,) or
            not np.isfinite([*powers,*gains]).all() or min(*powers,*gains)<0):
        raise ValueError('two nonnegative powers and four nonnegative gains required')
    a = sqrt(2)
    def half(x):
        return erf(3*a)*(erf(a*(3-x))-erf(a*(.01-x)))/2
    def pair(angle):
        angle = np.asarray(angle,float)
        if not np.isfinite(angle).all() or np.any(abs(angle)>=pi/4):
            raise ValueError("angles must lie inside ±π/4")
        u = 50*np.tan(2*angle)
        return half(u),half(-u)
    r,l = pair(wheel)
    s,t = pair(reference)
    b,c,d,e = gains
    return np.clip(25000*powers[0]*powers[1]*(b*e*r*t-c*d*l*s),-20,20)
