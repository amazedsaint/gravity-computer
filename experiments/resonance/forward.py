"""Resolve the transfer pole algebraically before enclosing finite boxes."""
from fractions import Fraction as Q
from itertools import product
from support import I, S, box, check, symbol, tt, enclosed_residual


def numerator(legs, waves):
    sub = [a+b for a, b in zip(*legs[:2])]
    source = enclosed_residual(legs[:2], waves[:2])
    return enclosed_residual([sub, legs[2]], [source, waves[2]])


def central():
    k, h = [[box(1), box(0), box(0), box(i)] for i in (1, -1)]
    legs = [k, [-v for v in k], h]
    def axis(v, cross):
        return symbol.matrix(lambda i, j: (v[3]*v[0] if cross and {i,j} == {1,2}
                             else box(0) if cross else box((i == j == 1)-(i == j == 2))))
    for bits in product([False, True], repeat=4):
        waves = [axis(v, b) for v, b in zip([*legs, h], bits)]
        e = numerator(legs, waves)
        value = symbol.contract(e, waves[-1])/2
        target = 8*int(bits[0] == bits[1] and bits[2] == bits[3])
        check(value.lo == value.hi == target*S)
    print("16 forward contractions exact, diagonal 8 and off-diagonal zero")


def finite():
    r = Q(1, 10000)
    pad = I(-box(r).hi, box(r).hi)
    # Enlarge both transverse x intervals to their symmetric hull.
    def leaf(z):
        return [1+2*pad, 7*pad, (1 if z > 0 else 13)*pad, z+pad]
    s, d, h, out = [leaf(z) for z in (1, 1, -1, -1)]
    legs = [s, [-v for v in d], h]
    waves = [tt(v) for v in legs]
    residue = numerator(legs, waves)
    # Omit only the S-D metric field, retaining its nonlinear connections.
    reg = enclosed_residual(legs, waves, omit=3)
    small = I(0, box(204*r**2).hi)
    tensor = symbol.matrix(lambda i, j: residue[i][j]+small*reg[i][j])
    amplitude = symbol.contract(tensor, tt(out))/2
    print("t times plus amplitude in 1e-6", amplitude.lo*10**6//S, -((-amplitude.hi*10**6)//S))
    check(7*S < amplitude.lo <= amplitude.hi < 9*S)
    # Nonlinear time correction for each of four leaves in scaled units.
    check(2*(50+218)*r/(2*(1-3*r)) < Q(3, 100))
    lower = Q(314, 100)*7/204/2*Q(196, 100)**2*Q(16, 3)**2/64
    check(lower/(1+2*r)**3 > Q(9, 100))
    print("For 0 < delta <= 1/10000, weighted pairing modulus for unit inputs > 0.09")


def angular():
    r, pi = Q(1, 500), Q(3927, 1250)
    s, u, d = 4*(1+r)**2, 4-8*r, 2-32*r*r
    check(pi**3*s**3/(2*u*(1-r)**3*d) < 127)
    print("Angular separation by a great circle, cap .002, cubic norm < 127")


def decoder():
    pi = Q(3927, 1250)
    width, length, band = Q(5, 10000), Q(2, 10000), Q(1, 10000)
    k_min = 2*Q(314, 100)*(1-band)/Q(1064, 10**9)
    slope = (2*pi/3)*Q(21, 10)*(1+band)/(Q(693, 1000)*(1-width))
    # First three positive terms of 2 atanh(1/3).
    check(2*sum(Q(1, (2*i+1)*3**(2*i+1)) for i in range(3)) > Q(693, 1000))
    check(Q(29, 10)**2 > Q(84, 10) and Q(116, 10)**2 > Q(1344, 10))
    lap = Q(116, 10)/width**2 + 2*slope*Q(29, 10)/width + slope**2
    error = width*slope + 2*band*(2*pi/3)*Q(21, 10) + length*lap/(4*k_min)
    check(error < Q(45, 10000))
    spread = Q(1, 10)*2*pi/3*Q(817, 1000)
    check(Q(817, 1000)**2 > Q(2, 3) and Q(1415, 1000)**2 > 2)
    err = Q(1415, 1000)*Q(6, 1000)
    check((spread+err)**2 < Q(33, 1000))
    check(1-spread**2 > Q(985, 1000)**2)
    check((Q(985, 1000)-err)**2 > Q(953, 1000))
    check((1+err)**2 < Q(1018, 1000))
    print("Propagation and profile error < .0045; allowing .006 combined error per norm")
    print("Two readouts, false < .033 and true between .953 and 1.018")


if __name__ == "__main__":
    central()
    finite()
    angular()
    decoder()
