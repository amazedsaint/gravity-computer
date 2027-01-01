"""Classical three-wave logic. Coherent envelopes in power-normalized units.

A gate uses the fields themselves, two residual modes of the input coupler,
fresh harmonic supplies, and a balanced final splitter. No threshold or bit
values enter the propagation. See docs/Parametric.md for validity conditions.
"""
from dataclasses import dataclass
from math import acosh, asinh, cosh, hypot, isfinite, sqrt, tanh


@dataclass(frozen=True)
class Stage:
    pump: complex
    length: float
    transmission: float = 1.0  # field fraction sent to the next interaction

    def __post_init__(self):
        if (not isfinite(abs(self.pump)) or not isfinite(self.length)
                or self.length < 0 or not 0 < self.transmission <= 1):
            raise ValueError("invalid stage")


TWO = (Stage(2.75, .65, .22), Stage(1.33, 1.21))


def stationary():
    """Exact at nominal inputs up to the precision of the real root."""
    lo, hi = 0., 1.
    for _ in range(60):
        m = (lo+hi)/2
        if 1-m*m-2*m*asinh(m)/hypot(1,m) > 0:
            lo = m
        else:
            hi = m
    a = sqrt(2)/3
    return (Stage(0., sqrt(3)*acosh(sqrt(1.5))),
            Stage(m*a, 2*asinh(m)/(a*hypot(1,m))),
            Stage(4/3, acosh(3)/sqrt(2)))


THREE = stationary()


def propagate(signal, pump, length, *, steps=0):
    """Real closed form or RK4 for s'=conj(s)b, b'=-s². Negative length reverses.

    steps=0 chooses the real expression when applicable and otherwise 128
    RK4 steps. A positive count forces integration, including on real inputs.
    """
    if (not all(isfinite(abs(x)) for x in (signal,pump,length))
            or type(steps) is not int or steps<0):
        raise ValueError("need finite fields, length and a nonnegative step count")
    s, b = complex(signal), complex(pump)
    if not steps and s.imag==b.imag==0:
        if not s.real:
            return 0., b.real
        R = hypot(s.real, b.real)
        v = asinh(b.real/abs(s.real))-R*length
        amplitude = R/cosh(v) if abs(v)<710 else 0.
        return (amplitude if s.real>0 else -amplitude), R*tanh(v)

    def rhs(x,y):
        return x.conjugate()*y, -x*x

    n = steps or 128
    dt = length/n
    for _ in range(n):
        f,g = rhs(s,b)
        h,k = rhs(s+dt*f/2,b+dt*g/2)
        u,v = rhs(s+dt*h/2,b+dt*k/2)
        w,z = rhs(s+dt*u,b+dt*v)
        s += dt*(f+2*h+2*u+w)/6
        b += dt*(g+2*k+2*v+z)/6
    if not isfinite(abs(s)+abs(b)):
        raise ArithmeticError("nonfinite propagation, check step size")
    return s,b


@dataclass(frozen=True)
class Gate:
    children: tuple[complex,complex]
    dark: tuple[complex,complex]
    pumps: tuple[complex,...]
    taps: tuple[complex,...]

    @property
    def fields(self):
        return self.children+self.dark+self.pumps+self.taps

    @property
    def power(self):
        return sum(abs(x)**2 for x in self.fields)


def switch(x,y,reference=1.,*,stages=TWO,steps=0):
    """Run the optical NAND candidate with fresh pumps and empty ancillary ports."""
    s = -(x+y+reference)/sqrt(3)
    dark = ((x-y)/sqrt(2),(x+y-2*reference)/sqrt(6))
    taps,pumps = [],[]
    for stage in stages:
        s,b = propagate(s,stage.pump,stage.length,steps=steps)
        pumps.append(b)
        a = stage.transmission
        taps.append(s*sqrt(1-a*a))
        s *= a
    return Gate((s/sqrt(2),s/sqrt(2)),dark,tuple(pumps),tuple(taps))


def recover(gate,*,stages=TWO,steps=0):
    """Reverse every component. Return data, reference, pumps and ancillary inputs."""
    if len(stages)!=len(gate.pumps) or len(stages)!=len(gate.taps):
        raise ValueError("stage count does not match the saved modes")
    c,d = gate.children
    s = (c+d)/sqrt(2)
    residual,pumps = [(c-d)/sqrt(2)],[]
    for stage,b,tap in reversed(list(zip(stages,gate.pumps,gate.taps))):
        a = stage.transmission
        t = sqrt(1-a*a)
        residual.append(-t*s+a*tap)
        s,b = propagate(a*s+t*tap,b,-stage.length,steps=steps)
        pumps.append(b)
    u,v = gate.dark
    return ((-s/sqrt(3)+u/sqrt(2)+v/sqrt(6),
             -s/sqrt(3)-u/sqrt(2)+v/sqrt(6),
             -s/sqrt(3)-2*v/sqrt(6)),tuple(reversed(pumps)),tuple(reversed(residual)))


@dataclass(frozen=True)
class Sum:
    fields: tuple[complex,...]  # low bit first, final carry last
    gates: int
    consumed_ones: int


def add(left,right,*,stages=TWO,steps=0):
    """Ripple adder on signed amplitudes, low bit first. No internal digitization.

    Each result field is used at most once. New logical ones (-1) serve as
    inverter operands. Unused modes can be collected at the gate exits.
    """
    def mixer(x,y):
        return switch(x,y,stages=stages,steps=steps).children

    return route_adder(left,right,mixer,1.,-1.)


def route_adder(left,right,mixer,zero,one):
    """Route entire waves, also permitting array or pulse propagation backends.

    zero and one supply fresh identical constant fields on every use.
    mixer must return two actual fields, each permitted to drive one input.
    """
    if len(left)!=len(right) or not len(left):
        raise ValueError("expected two nonempty equal-length words")
    gates=ones=0

    def node(x,y):
        nonlocal gates
        gates+=1
        return mixer(x,y)

    def split(x):
        nonlocal ones
        ones+=2
        inv,_ = node(x,one)
        return node(inv,one)

    def xor_with_carry(x,y):
        x1,x2=split(x)
        y1,y2=split(y)
        t,neg_carry=node(x1,y1)
        t1,t2=split(t)
        u,_=node(x2,t1)
        v,_=node(y2,t2)
        a,b=node(u,v)
        return a,b,neg_carry

    carry=zero
    out=[]
    for x,y in zip(left,right):
        v,_,r=xor_with_carry(x,y)
        s,_,q=xor_with_carry(v,carry)
        carry,_=node(r,q)
        out.append(s)
    return Sum(tuple(out+[carry]),gates,ones)
