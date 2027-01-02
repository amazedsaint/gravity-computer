"""A line of Newtonian mass pairs with local clocked analog drive.

Operations are electrode orientations: NAND (+1), AND (-1), or precharge
(+true, encoded by omission from a row). The clock supplies no data.
"""
from dataclasses import dataclass
from math import sqrt
from itertools import product

import numpy as np
from scipy.special import erf
from .energy import G

PITCH, ARM, MASS = .2, .1, 1.
K, INERTIA = 1.e-5, .0215
TIME = sqrt(INERTIA/K)
LEVEL, UNIT = .2, G*MASS**2/PITCH
BIAS = .185*UNIT/K
WAIT = 24.
NAND, AND = 1, -1


def torque(theta, weights=1.):
    """Generalized torque in N m via angular derivative of pair distance."""
    theta = np.asarray(theta, float)
    index = np.arange(theta.shape[-1])
    r = index[None,:]-index[:,None]
    u, v = theta[..., :, None], theta[..., None, :]
    su, sv, cu = np.sin(u), np.sin(v), np.cos(u)
    c, s = np.cos(u-v), np.sin(u-v)
    scale = ARM/PITCH
    total = np.zeros_like(theta)
    for i, j in product((-1,1),repeat=2):
        d2 = r*r + 2*r*scale*(j*sv-i*su)+2*scale**2*(1-i*j*c)
        d2 = np.where(r==0, np.inf, d2)
        total += np.sum(weights*(i*scale*r*cu-i*j*scale**2*s)/d2**1.5,axis=-1)
    return total*UNIT


def local_command(sample, angle_error=0., offset=0.):
    """Split detector response and differential pair, before electrode swap."""
    spot = .5*np.tan(2*(sample+angle_error))/.0005
    return LEVEL*np.tanh(500*erf(sqrt(2)*spot)+offset)


@dataclass
class Line:
    """Vectorized damped dynamics. Times are in sqrt(I/K) units."""
    angle: np.ndarray
    speed: np.ndarray
    drive: np.ndarray
    gravity: float | np.ndarray = 1.

    damping: float = 1.

    @classmethod
    def prepare(cls, bits, gravity=1., step=.5, damping=1., duration=WAIT):
        drive = np.where(np.asarray(bits,bool),LEVEL,-LEVEL)
        state = cls(np.zeros_like(drive),np.zeros_like(drive),drive,gravity,damping)
        state.advance(duration,step)
        return state

    def advance(self, duration, step=.5):
        """Second-order frozen midpoint gravity with exact damped flow."""
        if min(step,duration)<=0:
            raise ValueError("positive time and step required")
        n = int(np.ceil(duration/step))
        h = duration/n
        z = self.damping
        if not np.isfinite(z) or z < 0:
            raise ValueError("finite nonnegative damping ratio required")

        def coefficients(t):
            if z == 1.:
                return np.exp(-t), t*np.exp(-t)
            if z < 1.:
                b = sqrt(1.-z*z)
                return np.exp(-z*t)*np.cos(b*t), np.exp(-z*t)*np.sin(b*t)/b
            b = sqrt(z-1.)*sqrt(z+1.)
            slow = np.exp(-t/(z+b))
            return slow*(1+np.exp(-2*b*t))/2, -slow*np.expm1(-2*b*t)/(2*b)

        half, full = coefficients(h/2), coefficients(h)
        def flow(force,coeff):
            c,s = coeff
            q = self.angle-force
            return (force+(c+z*s)*q+s*self.speed,
                    (c-z*s)*self.speed-s*q)
        for _ in range(n):
            mid = flow(self.drive+torque(self.angle,self.gravity)/K,half)[0]
            self.angle,self.speed = flow(self.drive+torque(mid,self.gravity)/K,full)

    def tick(self, parity, gates, step=.5, sense=WAIT, write=WAIT):
        """Execute a row, including precharge. Keep every mass moving."""
        n = self.drive.shape[-1]
        if parity not in (0,1) or any(i%2!=parity or i<=0 or i>=n-1 or
                                      op not in (NAND,AND) for i,op in gates.items()):
            raise ValueError("invalid active sites")
        sites = list(gates)
        self.drive[...,parity::2] = LEVEL
        self.drive[...,sites] = BIAS
        self.advance(sense,step)
        sample = self.angle[...,sites].copy()
        self.drive[...,sites] = np.array(list(gates.values()))*local_command(sample)
        self.advance(write,step)
        return sample


def rows(size, place, op):
    """Overwrite the right register of a pair, or swap. All other bits survive.

    Registers sit at 4*i+4 in 4*size+5 consecutive physical sites. Relative
    coordinates below are centered on the gap between the two registers.
    """
    if not (0 <= place < size-1):
        raise ValueError("need a pair of adjacent registers")
    if op=="swap":
        plan = [([-1,1],[]),([-2,2],[0]),([-3,3],[-1,1]),
                ([-4,4],[0]),([-3,-1,1,3],[]),([-4,0,4],[-2,2]),
                ([],[-3,-1,1,3]),([],[-2,2])]
    elif op in ("nand","copy"):
        plan = [([-3,-1,1] if op=="nand" else [-3,-1],[]),
                ([-4],[0]) if op=="nand" else ([-4,0],[]),
                ([-3,1],[]),([-2,2],[])]
    else:
        raise ValueError("unknown operation")
    center = 4*place+6
    for j,(both,neg) in enumerate(plan):
        parity = 1-j%2
        gates = {center+x:AND for x in both}
        gates.update({center+x:NAND for x in neg})
        for k in range(size):
            if k not in (place,place+1):
                # Let each other register step outward and return.
                gates[4*k+4+parity*(-1 if k<place else 1)] = AND
        yield parity,gates


def adder(width):
    """Compile labeled NAND operations to a fixed nearest-neighbor schedule."""
    if width<1:
        raise ValueError("positive width required")
    names = [f'{x}{i}' for i in range(width) for x in 'ab']+['c0']
    ops = []
    def bring(label,target):
        i = names.index(label)
        while i < target:
            ops.append((i,'swap'))
            names[i],names[i+1] = names[i+1],names[i]
            i += 1
    def nand(a,b,out):
        # Append a copy of a. Bring b to its left. Preserve both originals.
        bring(a,len(names)-1)
        ops.append((len(names)-1,'copy'))
        names.append(out)
        bring(b,len(names)-2)
        ops.append((len(names)-2,'nand'))
    for i in range(width):
        a,b,c = f'a{i}',f'b{i}',f'c{i}'
        p,x,t = f'p{i}',f'x{i}',f't{i}'
        nand(a,b,p)
        nand(a,p,f'l{i}')
        nand(b,p,f'r{i}')
        nand(f'l{i}',f'r{i}',x)
        nand(x,c,t)
        nand(x,t,f'f{i}')
        nand(c,t,f'g{i}')
        nand(f'f{i}',f'g{i}',f's{i}')
        nand(p,t,f'c{i+1}')
    indices = [names.index(f's{i}') for i in range(width)]+[names.index(f'c{width}')]
    return len(names),ops,indices


def packed_add(width):
    """Verify all input pairs by Boolean bitsets under the analog interval proof."""
    if not 1<=width<=6:
        raise ValueError("exhaustive replay supports widths 1 to 6")
    count,ops,indices = adder(width)
    n = 2**width
    full = (1<<(n*n))-1
    state = [full]*(4*count+5)
    for j in range(2*width):
        shift = j//2+(0 if j%2 else width)
        state[4*j+4] = sum(((k>>shift)&1)<<k for k in range(n*n))
    state[4*(2*width)+4]=0
    ticks=gates=0
    for i,op in ops:
        for parity,row in rows(count,i,op):
            ticks += 1
            gates += len(row)
            for s in range(parity,len(state),2):
                if s not in row:
                    state[s] = full
                else:
                    value = state[s-1]&state[s+1]
                    state[s] = value if row[s]==AND else full^value
    outputs = [state[4*i+4] for i in indices]
    result = [sum(((v>>k)&1)<<j for j,v in enumerate(outputs)) for k in range(n*n)]
    return result, (4*count+5,len(ops),ticks,gates)
