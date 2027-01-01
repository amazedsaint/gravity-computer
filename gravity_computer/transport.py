"""Time-dependent Ricci-flat plane-wave transfer in dimensionless units.

The signal is a linear perturbation on a prescribed background. Coordinates
and the measured curvature component are defined in docs/Conversion.md.
"""
from dataclasses import dataclass
from math import cos, cosh, pi, sin, sinh, sqrt
import numpy as np

START, END, WIDTH = -.25, 2., .25
TARGET = np.sqrt([.5,1.25])
PROBE = np.sqrt([1.,10.])      # |transverse momentum| divided by |k_v|
LIGHT = np.array([1.,.25])    # sqrt(2) |k_v| in units of the reference carrier
G0 = (8/5)**.25
THIN = ((-.27,.33),(.18,-.56))
# Fixed C^7 controls calibrated at 1024 steps per pulse, width 1/4.
CONTROLS = ((-.2711311572267596, .3368765312351881),
            (.16989182966135052, -.5457293927256585))


def profile(u, a, b, width=WIDTH):
    """Two compact cos^8 pulses of signed areas a,b. The extension is C^7."""
    for c,area in ((0.,a),(1.,b)):
        s = (u-c)/width
        if abs(s)<.5:
            return area*(128/(35*width))*cos(pi*s)**8
    return 0.


def _drift(a,b,c,d,h):
    return a+h*c,b+h*d,c,d


def _slab(a,b,c,d,h,k):
    if k==0:
        return _drift(a,b,c,d,h)
    f = sqrt(abs(k))
    co,sn = (cosh(f*h),sinh(f*h)/f) if k>0 else (cos(f*h),sin(f*h)/f)
    return co*a+sn*c,co*b+sn*d,k*sn*a+co*c,k*sn*b+co*d


@dataclass(frozen=True)
class Transfer:
    """One two-by-two Jacobi matrix per transverse axis."""
    A: np.ndarray
    B: np.ndarray
    C: np.ndarray
    D: np.ndarray
    sampled_min: float

    @property
    def gain(self):
        return 1/sqrt(float(np.prod(self.A)))

    @property
    def ratio(self):
        return LIGHT*(1+(PROBE/self.A)**2/2)/1.5

    @property
    def deformation(self):
        """Two eigenvalues of the deformation matrix C A^{-1}."""
        return self.C/self.A

    @property
    def phase_distance(self):
        return self.B/self.A

    @property
    def launch_offset(self):
        """Absolute transverse offset at START required to hit the target."""
        return self.phase_distance*PROBE

    @property
    def caustic(self):
        """First zero of either scale in the flat continuation after END."""
        return min((END-1/s for s in self.deformation if s<0),default=float("inf"))


def _finish(rows,minimum):
    if minimum<=0 or not np.all(np.isfinite(rows)):
        raise ValueError("invalid transfer or sampled caustic before reception")
    return Transfer(*np.asarray(rows).T,minimum)


def rectangles(a, b, width=WIDTH):
    """Exact elementary matrix formulas for the two constant-curvature slabs."""
    if not 0<width<=.5 or not np.isfinite([a,b]).all():
        raise ValueError("invalid pulse parameters")
    rows=[]
    low=1.
    for sign in (1,-1):
        r=(1.,0.,0.,1.)
        last=START
        for center,area in ((0.,a),(1.,b)):
            r=_drift(*r,center-width/2-last)
            low=min(low,r[0])
            if sign*area<0 and sqrt(abs(area)*width)>=pi:
                raise ValueError("at least one oscillatory zero")
            r=_slab(*r,width,sign*area/width)
            low=min(low,r[0])
            last=center+width/2
        r=_drift(*r,END-last)
        low=min(low,r[0])
        rows.append(r)
    return _finish(rows,low)


def propagate(a, b, steps=128, width=WIDTH):
    """RK4 within each smooth pulse, exact drifts in the three flat intervals.

    steps is the number of steps PER PULSE. The minimum is a grid diagnostic.
    """
    if type(steps) is not int or steps<4 or not 0<width<=.5 or not np.isfinite([a,b]).all():
        raise ValueError("invalid integration parameters")
    dt=width/steps
    z=[cos(pi*(i/(2*steps)-.5))**8*(128/(35*width)) for i in range(2*steps+1)]
    rows=[]
    low=1.
    for sign in (1,-1):
        A,B,C,D=1.,0.,0.,1.
        last=START
        for center,area in ((0.,a),(1.,b)):
            A,B,C,D=_drift(A,B,C,D,center-width/2-last)
            low=min(low,A)
            for j in range(0,2*steps,2):
                f=sign*area*z[j]
                g=sign*area*z[j+1]
                k=sign*area*z[j+2]
                def advance(x,v):
                    a1=f*x
                    v2=v+dt*a1/2
                    a2=g*(x+dt*v/2)
                    v3=v+dt*a2/2
                    a3=g*(x+dt*v2/2)
                    v4=v+dt*a3
                    a4=k*(x+dt*v3)
                    return x+dt*(v+2*v2+2*v3+v4)/6,v+dt*(a1+2*a2+2*a3+a4)/6
                A,C=advance(A,C)
                B,D=advance(B,D)
                low=min(low,A)
            last=center+width/2
        A,B,C,D=_drift(A,B,C,D,END-last)
        low=min(low,A)
        rows.append((A,B,C,D))
    return _finish(rows,low)


def tune(branch=0, *, steps=256, width=WIDTH, square=False):
    """Calibrate once on the center rays with no signal labels."""
    from scipy.optimize import root
    if branch not in (0,1):
        raise ValueError("choose branch 0 or 1")
    def error(x):
        a,b=map(float,x)
        t=rectangles(a,b,width) if square else propagate(a,b,steps,width)
        return t.A-TARGET
    answer=root(error,THIN[branch],tol=1.e-12)
    if np.max(abs(error(answer.x)))>1.e-10:
        raise ArithmeticError("calibration residual exceeds tolerance")
    return tuple(map(float,answer.x))


def tidal(z, cycles=16, frequency=1024.):
    """Negative second derivative of a compact cos^4 wave, normalized by Ω²."""
    if type(cycles) is not int or cycles<3 or not np.isfinite(frequency) or frequency<=0:
        raise ValueError("at least three whole cycles and positive frequency required")
    p=2*pi*frequency*np.asarray(z)
    t=p/(2*cycles)
    y=np.cos(t)
    d1=-4*y**3*np.sin(t)
    d2=12*y**2-16*y**4
    signal=(y**4-1j*d1/cycles-d2/(4*cycles**2))*np.exp(1j*p)
    return np.where(np.abs(t)<pi/2,signal,0j)


def received(t, planned, actual, axis, cycles=16, frequency=1024., offset=0.):
    """Return the intended and measured complex curvature on a static detector.

    t is elapsed proper time from the planned crossing. offset is displacement
    along the relevant transverse axis, with the positive momentum convention.
    Phase and initial position are fixed by planned, with no receiver refit.
    """
    if axis not in (0,1):
        raise ValueError("axis must be 0 or 1")
    s=np.asarray(t)/sqrt(2)
    if not np.all(np.isfinite(s)) or np.any(s<-.75) or np.any(s+END>=actual.caustic):
        raise ValueError("observation must be in the final flat interval before focusing")
    ax=actual.A[0]+s*actual.C[0]
    ay=actual.A[1]+s*actual.C[1]
    scale=(ax,ay)[axis]
    j=axis
    p=PROBE[j]
    delay=actual.phase_distance[j]-planned.phase_distance[j]
    v=LIGHT[j]/sqrt(2)
    phase=v*(s+p*p/2*(delay+s/(actual.A[j]*scale))+p*offset/scale
             -.5*actual.C[j]*offset**2/scale)
    desired=v*(s*(1+p*p/(2*TARGET[j]**2))+p*offset/TARGET[j])
    return (G0*tidal(desired,cycles,frequency),
            tidal(phase,cycles,frequency)/np.sqrt(ax*ay))


def score(planned, actual, cycles=16, frequency=1024., samples=4097, offset=0.):
    """Two relative L2 errors at a fixed clock, including the silent margins."""
    if type(samples) is not int or samples<3:
        raise ValueError("need at least three samples")
    t=np.linspace(-cycles/frequency,cycles/frequency,samples)
    result=[]
    for j in (0,1):
        desired,got=received(t,planned,actual,j,cycles,frequency,offset)
        if not np.any(desired):
            raise ValueError("target outside sampled clock interval")
        result.append(np.linalg.norm(got-desired)/np.linalg.norm(desired))
    return np.asarray(result)
