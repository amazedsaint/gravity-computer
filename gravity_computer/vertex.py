"""Two helicities of the normalized t=1/2 resonant vertex.

The mixed vacuum residual is measured in a local plane-wave frame.
A scalar gain is removed at every crossing and tensor frames are assumed
to match between crossings. No propagation model is implicit in this API.
"""

from math import sqrt

Z = (15672+sqrt(249957184))/128
RATIO = 2/(Z+sqrt(Z*Z-4))
NORMALIZER = 65536 + 2592*RATIO - 2108*RATIO**2 + 2592*RATIO**3 + 256*RATIO**4


def line(field):
    return field, RATIO*field


def vertex(a,b,c,d,*,unit=1/NORMALIZER,imag=1j):
    """Quartic two-helicity product with conjugation on the last two legs."""
    x,y = a
    u,v = b
    s,t = (z.conjugate() for z in c)
    p,q = (z.conjugate() for z in d)
    l = y*u+x*v
    r = t*p+s*q
    mixed = -527*l*r
    skew = 336*imag*(x*v-y*u)*(t*p-s*q)
    main = 65536*x*u*s*p + 1296*(x*u*r+l*t*q) + mixed + skew + 256*y*v*t*q
    side = 256*x*u*s*p + 1296*(l*s*p+y*v*r) + mixed - skew + 65536*y*v*t*q
    return main*unit,side*unit


def update(x,y,reference,*,unit=1/NORMALIZER,imag=1j,third=1/3):
    """Three four-arm tracks, two components per arm, no helicity projection."""
    def gate(*arms):
        return vertex(*arms,unit=unit,imag=imag)
    u,v,w = (gate(*z) for z in (x,y,reference))
    pos = gate(w,w,w,w)
    neg = gate(u,v,w,w)
    h = (pos[0]-neg[0],pos[1]-neg[1])
    t = gate(h,h,h,h)
    s = gate(t,t,t,t)
    return tuple((4*i-j)*third for i,j in zip(t,s))
