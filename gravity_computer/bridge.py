"""Exact exponent and clock accounting for Vacuum I Cc3.2 and Cc5.2.

The constants here describe a family of requests for a periodic geometry.
No metric, optical transport coefficient or phase is supplied by a schedule.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, floor
from numbers import Rational


def _count(k):
    if type(k) is not int or k < 1:
        raise ValueError("expected a positive integer")
    return k


def _rational(z):
    if isinstance(z, bool) or not isinstance(z, Rational):
        raise TypeError("use an integer or Fraction")
    return Q(z)


@dataclass(frozen=True)
class RouteCost:
    paths: int
    receiving_terminals: int
    private_bridges: int
    front_visits: int       # one path per summand, shared vertices counted per visit
    layers: int


@dataclass(frozen=True)
class Plan:
    S: int
    Lam: int
    D: int
    n: int                 # bridges per private chain
    t: Q                   # chamber duration / log(1/h), per bridge
    a: Q                   # logic terminal exponent
    emission: Q            # amplifier entrance exponent
    gain: Q                # drop per private bridge
    front_rate: Q
    chain_rate: Q
    minimum: int           # universal lower bound per chain, including outside the narrow band

    def tight_chain(self):
        """(gain, length, rate) attaining the minimum count in Cc3.2 alone.

        The uniform schedule in path() and clock() uses the narrower Cc5.2
        length band and more bridges. No masks or clock are assigned here.
        """
        gain = (self.emission-self.a)/self.minimum
        t = 2*gain
        rate = Q(1, 2)+(1-Q(2, self.D))/t
        return gain, t, rate

    def path(self, layers=1):
        """Counts (front, chain) for an edge spanning the given number of layers."""
        return (2*_count(layers)-1)*self.n, self.n

    def cost(self, modes=1, fork=False):
        """One seven-quartet NAND, or one parent NAND and two receiving NANDs."""
        m = _count(modes)
        if type(fork) is not bool:
            raise TypeError("fork must be a bool")
        copies = 3 if fork else 1
        return RouteCost(copies*(20+16*m), copies*24, copies*24*self.n,
                         copies*(20+32*m)*self.n, 8 if fork else 4)

    def slots(self, masks, clear=0):
        """Internal links left after reserving final masks and clear buffers."""
        if type(clear) is not int or clear < 0:
            raise ValueError("expected a nonnegative clear-link count")
        left = self.n-1-_count(masks)-clear
        if left < 0:
            raise ValueError("train exceeds internal chain slots")
        return left

    def clock(self, log_per_period, layers=1):
        """Distribution of integer bridge counts for a path from cycle zero.

        The global cut after bridge j is floor(j*t*L/P). For a path starting at
        a later layer, subtract floors at endpoints via boundary(). The two
        possible counts are unchanged, their multiplicities can shift by one.
        """
        k = _rational(log_per_period)
        short = floor(self.t*k)
        if short < 1:
            raise ValueError("need at least one cycle per bridge")
        count = sum(self.path(layers))
        extra = self.boundary(k, layers)-short*count
        return tuple((cycles, times) for cycles, times in
                     ((short, count-extra), (short+1, extra)) if times)

    def boundary(self, log_per_period, layer):
        """Absolute integer cycle at gate layer 0, 1, ... in a finite run."""
        k = _rational(log_per_period)
        if type(layer) is not int or layer < 0 or self.t*k < 1:
            raise ValueError("nonnegative layer and at least one cycle per bridge required")
        return floor(2*self.n*layer*self.t*k)


def plan(S, Lam, D):
    """Build a compressed witness in the narrow t*Lam band from Cc5.2.

    Only the displayed local constraints and the 4*S timing rule are tested.
    S, Lam and D are positive integers, with D even and D >= 100*Lam.
    """
    _count(S)
    _count(Lam)
    _count(D)
    if D % 2 or D < 100*Lam or Lam < 2:
        raise ValueError("need even D >= 100*Lam and Lam >= 2")
    iota = Q(1, D)
    a = Q(61*S, 250)
    emission = 4*a+2-2*iota
    gap = emission-a
    if gap > S:
        raise ValueError("requested gain exceeds the 2*S chain budget")
    n = ceil(Q(5*S*Lam, 2))
    t = Q(2*S, n)
    g = gap/n
    front = (1+t-2*iota)/t
    chain = (1+t-g-2*iota)/t
    if not (Q(7, 10) <= t*Lam <= Q(4, 5) and Lam <= chain <= front <= 2*Lam
            and 0 <= 2*g <= t and chain*t-1 >= Q(1, 10*Lam)):
        raise ArithmeticError("bridge constraints violated")
    return Plan(S, Lam, D, n, t, a, emission, g, front, chain,
                ceil((2*Lam-1)*gap/(1-2*iota)))


def hierarchy_floor(S):
    """Necessary chain count from the weak inequalities of Cc2.1 and Cc3.2.

    This uses only the scale S. It is independent of any smaller trial Lam
    accepted by plan(), which checks a subset of the requested inequalities.
    """
    scale = _rational(S)
    if scale <= 0:
        raise ValueError("S must be positive")
    return floor((10**27-1)*(Q(183, 250)*scale+2))+1


def relative_error(log_gain, phase):
    """Bound |exp(x+i*y)-1| for |x| <= log_gain < 1, |y| <= phase (radians)."""
    u, v = map(_rational, (log_gain, phase))
    if not 0 <= u < 1 or v < 0:
        raise ValueError("need nonnegative bounds and log_gain < 1")
    return u/(1-u)+v
