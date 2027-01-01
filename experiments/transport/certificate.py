"""Certified pulse controls for a four-ray frequency converter.

Run with Python 3.10+ and no dependencies. All arithmetic in the certificate
uses integers and rational numbers. See docs/TransportProof.md for the proof.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import factorial, isqrt

WIDTH = Q(1, 4)
DEGREE = 16
BROAD = Q(1, 200)
TIGHT = Q(1, 10**24)
EDGE = Q(1, 500)
BINS = 16
DATA = (
    (("-0.27983713649282537981821882060556316", "0.35441929063966633218727483462579583"),
     (("0.77265068123", "0.46192775180"), ("-1.04730675545", "-1.42829170512"))),
    (("0.1813638940409703102361214689310479853", "-0.56953386768525971021905938811561379338"),
     (("-0.53205096360", "-0.70061060328"), ("1.57536165538", "0.909271149586"))),
)


def check(condition):
    if not condition:
        raise ArithmeticError("Certificate inequality failed")


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        check(self.lo <= self.hi)

    def __add__(self, other):
        other = point(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = point(other)
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __abs__(self):
        return max(abs(self.lo), abs(self.hi))


def point(x):
    return x if isinstance(x, Interval) else Interval(Q(x), Q(x))


def root(x):
    scale = 10**50
    n = isqrt(x.numerator * scale**2 // x.denominator)
    return Interval(Q(n, scale), Q(n + 1, scale))


def series(z, odd, diff):
    """C or S and their z derivatives, with a common geometric tail."""
    check(abs(z) <= Q(1, 4))
    tail = Q(2*(DEGREE+1), 4**DEGREE * factorial(2*DEGREE+2))
    value = point(0)
    for j in range(DEGREE, diff-1, -1):
        value = z*value + Q(j if diff else 1, factorial(2*j+odd))
    return value + Interval(-tail, tail)


def pulse(control, sign, duration=WIDTH, derivative=False):
    """Transfer matrix or derivative with respect to the pulse strength."""
    k = sign*control*(1/WIDTH)
    z = k*duration*duration
    s = series(z, 1, 0)
    if derivative:
        dz = (sign/WIDTH)*duration*duration
        dc = dz*series(z, 0, 1)
        ds = dz*series(z, 1, 1)
        return ((dc, duration*ds), (duration*((sign/WIDTH)*s + k*ds), dc))
    c = series(z, 0, 0)
    return ((c, duration*s), (duration*k*s, c))


def drift(duration):
    return ((1, duration), (0, 1))


def product(*matrices):
    result = matrices[0]
    for m in matrices[1:]:
        result = tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*m))
                       for row in result)
    return result


def norm(m):
    return max(sum(abs(x) for x in row) for row in m)


def transfer(box, sign):
    a, b = box
    return product(drift(Q(7, 8)), pulse(b, sign), drift(Q(3, 4)),
                   pulse(a, sign), drift(Q(1, 8)))


def jacobian_row(box, sign):
    a, b = box
    return tuple(product(drift(Q(7, 8)), pulse(b, sign, derivative=(i == 1)),
                         drift(Q(3, 4)), pulse(a, sign, derivative=(i == 0)))[0][0]
                 for i in range(2))


def position_floor(box, sign):
    """Enclose every intermediate u, including the final flat segment."""
    a, b = box
    start = drift(Q(1, 8))
    lower = Q(1)
    for control, length in [(a, WIDTH), (None, Q(3, 4)), (b, WIDTH), (None, Q(7, 8))]:
        for i in range(BINS):
            t = Interval(length*i/BINS, length*(i+1)/BINS)
            segment = drift(t) if control is None else pulse(control, sign, t)
            lower = min(lower, product(segment, start)[0][0].lo)
        start = product(drift(length) if control is None else pulse(control, sign), start)
    return lower


def upper(x, digits=6):
    """Round a nonnegative rational upward for reporting only."""
    check(x >= 0)
    n = -((-x * 10**digits) // 1)
    return f"{n // 10**digits}.{n % 10**digits:0{digits}d}"


def certify(center_text, inverse_text):
    center = tuple(map(Q, center_text))
    inverse = tuple(tuple(map(Q, row)) for row in inverse_text)
    (p, q), (r, s) = inverse
    check(p*s != q*r and norm(inverse) <= Q(5, 2))
    residual = tuple((transfer(center, sign)[0][0] - root(target),)
                     for sign, target in [(1, Q(1, 2)), (-1, Q(5, 4))])
    offset = norm(product(inverse, residual))
    check(offset < Q(1, 10**29))
    print("  a =", center_text[0], "+/- 1e-24")
    print("  b =", center_text[1], "+/- 1e-24")
    print("  ||R F(center)||_inf < 1e-29")
    for radius in (TIGHT, BROAD):
        box = tuple(Interval(x-radius, x+radius) for x in center)
        check(sum(map(abs, box)) <= Q(4, 5))
        jac = tuple(jacobian_row(box, sign) for sign in (1, -1))
        (u, v), (w, z) = product(inverse, jac)
        lip = norm(((1-u, -v), (-w, 1-z)))
        check(lip <= Q(1, 4) and offset + lip*radius < radius)
        name = "1e-24" if radius == TIGHT else "1/200"
        print(f"  radius {name}: ||I - R DF||_inf <= {upper(lip)}")
    floors = [position_floor(box, sign) for sign in (1, -1)]
    check(min(floors) > Q(65, 100))
    print("  lower bounds on A_x, A_y throughout broad box and flight:",
          *(f"{(x*10000)//1}/10000" for x in floors))

    # Even convolution in u. Duhamel's formula and the primitive estimate
    # in the proof apply to each axis and every intermediate observation.
    variation = 2*Q(4, 5)*EDGE/WIDTH
    # exp(3.1) < (11/4)^3 * (10/9) < 24.
    check(Q(9, 4) + Q(4, 5) + variation <= Q(31, 10))
    check(Q(11, 4)**3 * Q(10, 9) < 24)
    error = 24*EDGE*variation
    # Sensitivity to one control adds the unit-mass pulse to the
    # coefficient budget. Each Jacobian row has two entries.
    augmented = 2*Q(9, 5)*EDGE/WIDTH
    check(Q(9, 4) + Q(9, 5) + augmented <= Q(41, 10))
    check(Q(11, 4)**4 * Q(10, 9) < 64)
    entry_error = 64*EDGE*augmented
    smooth_lip = lip + 2*norm(inverse)*entry_error
    check(smooth_lip < Q(1, 20))
    image = offset + lip*BROAD + norm(inverse)*error
    check(image < BROAD and min(floors) - error > Q(64, 100))
    print(f"  smoothed position error <= {upper(error, 7)}")
    print(f"  smoothed Jacobian entry error <= {upper(entry_error, 7)}")
    print(f"  smoothed contraction factor <= {upper(smooth_lip)}")
    print(f"  smoothed fixed-point map stays within {upper(image)} of center")


# A separate enclosure for the compact cos^8 profile used by the simulator.
# Integer endpoints in units of 10^-45 speed up the Taylor convolutions.
SCALE = 10**45
STEPS = 64
ORDER = 40
SPEED = 4 * STEPS   # reciprocal step length
COS_CENTERS = (
    ("-0.27113115722670835166", "0.33687653123508309166"),
    ("0.16989182966128684429", "-0.54572939272552468426"),
)


@dataclass(frozen=True, slots=True)
class Fixed:
    lo: int
    hi: int

    def __add__(self, y):
        return Fixed(self.lo+y.lo, self.hi+y.hi)

    def __neg__(self):
        return Fixed(-self.hi, -self.lo)

    def __mul__(self, y):
        values = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Fixed(min(values)//SCALE, -(-max(values)//SCALE))

    def divided(self, n):
        check(n > 0)
        return Fixed(self.lo//n, -(-self.hi//n))

    def interval(self):
        return Interval(Q(self.lo, SCALE), Q(self.hi, SCALE))


def fixed(q):
    x = point(q)
    return Fixed((x.lo*SCALE)//1, -((-x.hi*SCALE)//1))


ZERO = fixed(0)
ONE = fixed(1)


def atan_reciprocal(n):
    # Alternating series, even number of terms.
    s = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(40))
    return Interval(s, s+Q(1, 81*n**81))


def harmonics(c, s, angle, degree):
    """Taylor coefficients of a rotating unit vector on one normalized step."""
    yield c, s
    for j in range(1, degree+1):
        c, s = (-(angle*s)).divided(j), (angle*c).divided(j)
        yield c, s


def cosine_profile():
    # Machin's identity, then cos^8 θ expressed as a finite Fourier series.
    pi = 16*atan_reciprocal(5) - 4*atan_reciprocal(239)
    check(pi.hi < Q(22, 7) and pi.lo > 3)
    rows = [[fixed(35)] + [ZERO]*(ORDER-1) for _ in range(STEPS)]
    for m, weight in enumerate((56, 28, 8, 1), 1):
        angle = fixed(pi*Q(2*m, STEPS))
        check(angle.hi < SCALE)
        rot = list(harmonics(ONE, ZERO, angle, 40))
        # For |angle| < 1 the omitted absolute tail is at most 2/41!.
        err = fixed(Interval(-Q(2, factorial(41)), Q(2, factorial(41))))
        co = sum((x for x, _ in rot), ZERO) + err
        si = sum((y for _, y in rot), ZERO) + err
        c, s = fixed((-1)**m), ZERO
        for row in rows:
            for j, (x, _) in enumerate(harmonics(c, s, angle, ORDER-1)):
                row[j] = row[j] + fixed(weight)*x
            c, s = co*c + -(si*s), si*c + co*s
    return [[x*fixed(Q(4, 35)) for x in row] for row in rows]


def cos_trajectory(controls, sign, profile):
    # Three pairs (position, slope) for the ray and both sensitivities.
    q, p = [ONE, ZERO, ZERO], [ZERO]*3
    lower = SCALE
    # Cauchy tail for all six functions on |normalized time| <= 1.
    limit = Q(64*24, 3*4**ORDER)
    tail = fixed(Interval(-limit, limit))
    for i, strength in enumerate(controls, 1):
        k = fixed(strength)
        for row in profile:
            f = row if sign == 1 else [-x for x in row]
            qcoef = [[x] for x in q]
            pcoef = [[x] for x in p]
            for j in range(ORDER):
                conv = [sum((f[j-t]*x for t, x in enumerate(seq)), ZERO)
                        for seq in qcoef]
                for d in range(3):
                    qcoef[d].append(pcoef[d][-1].divided(SPEED*(j+1)))
                    force = k*conv[d] + (conv[0] if d == i else ZERO)
                    pcoef[d].append(force.divided(SPEED*(j+1)))
            lower = min(lower, q[0].lo + sum(min(0, x.lo) for x in qcoef[0][1:])
                        + tail.lo)
            q = [sum(seq, tail) for seq in qcoef]
            p = [sum(seq, tail) for seq in pcoef]
        duration = fixed(Q(3, 4) if i == 1 else Q(7, 8))
        q = [x + duration*y for x, y in zip(q, p)]
        lower = min(lower, q[0].lo)
    return tuple(x.interval() for x in q), Q(lower, SCALE)


def certify_cosines():
    # Analytic extension is used within one pulse at a time. The real
    # generator has integrated norm <= 4.05. On a radius-four complex
    # disk the profile is bounded by 15 exp(pi/2) < 15*6.
    check(WIDTH == Q(1, 4) and STEPS == 64 and len(COS_CENTERS) == len(DATA))
    check(Q(11, 4)**4 * Q(10, 9) < 64)
    check(Q(11, 4)**3 * Q(10, 9) < 24)
    check(Q(11, 4)**3 * Q(10, 9)**2 < 6**2)
    check(Q(4, SPEED)*Q(9, 5)*15*6 <= 3)
    profile = cosine_profile()
    radius = Q(1, 10**17)
    print("Compact cos^8 pulses of width 1/4, centered at u = 0, 1")
    for i, (texts, (_, pre)) in enumerate(zip(COS_CENTERS, DATA)):
        controls = tuple(map(Q, texts))
        check(sum(map(abs, controls)) + 2*radius <= Q(4, 5))
        inverse = tuple(tuple(map(Q, row)) for row in pre)
        results = [cos_trajectory(controls, sign, profile) for sign in (1, -1)]
        residual = tuple((row[0] - root(target),)
                         for (row, _), target in zip(results, (Q(1, 2), Q(5, 4))))
        offset = norm(product(inverse, residual))
        # Duhamel estimates extend the center enclosure to the whole box.
        variation = Interval(-96*radius, 96*radius)
        jac = [tuple(x+variation for x in row[1:]) for row, _ in results]
        (u, v), (w, z) = product(inverse, jac)
        lip = norm(((1-u, -v), (-w, 1-z)))
        lower = min(low for _, low in results) - 48*radius
        check(offset + lip*radius < radius and lower > Q(64, 100))
        print(f"Branch {i}")
        print("  a =", texts[0], "+/- 1e-17")
        print("  b =", texts[1], "+/- 1e-17")
        print(f"  ||R F(center)||_inf <= {upper(offset, 20)}")
        print(f"  ||I - R DF||_inf <= {upper(lip)}")
        print(f"  A_x, A_y >= {(lower*10000)//1}/10000 throughout box and flight")


def main():
    print("Rectangular pulses of width 1/4, centered at u = 0, 1")
    print("Target A_x = sqrt(1/2), A_y = sqrt(5/4) from u = -1/4 to 2")
    print("Even nonnegative unit-mass smoothing kernels of support radius <= 1/500")
    for i, case in enumerate(DATA):
        print(f"Branch {i}")
        certify(*case)
    print("Each broad box has one rectangular root and one root per allowed smoothing.")
    certify_cosines()


if __name__ == "__main__":
    main()
