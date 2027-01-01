"""One-source TT response. Run with Python 3.10+ and g++ on x86-64 with SSE4.1.

Generate an exact azimuthal average and isolate every Gauss node by integer
arithmetic. A directed interval calculation encloses the sum. The polynomial
approximation and its uniform error bound are given in SelfCertificate.md.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
from math import comb, cos, factorial, inf, isqrt, nextafter, pi
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

N = 248
XYZ = range(3)
PAIRS = list(product(XYZ, repeat=2))
NAMES = "x y z F s2 s3 s4 c2 c3 d2 d3 d4".split()
ZERO = (0,)*len(NAMES)


class Poly(dict):
    """Integer monomial arithmetic with sparse exponent tuples."""
    def __add__(self, b):
        if isinstance(b, int):
            b = {ZERO: b}
        out = Poly(self)
        for k, v in b.items():
            out[k] = out.get(k, 0) + v
            if out[k] == 0:
                del out[k]
        return out

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, b):
        return self+(-b)

    def __mul__(self, b):
        if isinstance(b, int):
            return Poly({k: b*v for k, v in self.items() if b*v})
        out = Poly()
        for i, a in self.items():
            for j, c in b.items():
                k = tuple(u+v for u,v in zip(i,j))
                out[k] = out.get(k,0)+a*c
        return out

    __rmul__ = __mul__

    def diff(self, j):
        return Poly({k[:j]+(k[j]-1,)+k[j+1:]: v*k[j]
                     for k, v in self.items() if k[j]})


def field(u, e, t2, t3):
    # Taylor coefficients t_j use the variable squared radius.
    v = [e[(j+1)%3]*u[(j+2)%3]-e[(j+2)%3]*u[(j+1)%3] for j in XYZ]
    s = sum(q*q for q in u)
    w = sum(q*r for q,r in zip(e,u))
    d = [32*t2*e[j]+48*t3*(s*e[j]-w*u[j]) for j in XYZ]
    return [v[i]*d[j]+v[j]*d[i] for i,j in PAIRS]


def gradient(field_values, u, offset, t3, t4):
    # d/dx_k t_j = 2 x_k (j+1) t_(j+1).
    def entry(p,k):
        return p.diff(k)+(p.diff(offset)*t3*6+p.diff(offset+1)*t4*8)*u[k]
    return [[[entry(field_values[i*3+j],k) for j in XYZ] for i in XYZ] for k in XYZ]


def connection(C,k,i,j):
    # Twice the linear Christoffel symbol.
    return C[i][j][k]+C[j][k][i]-C[k][i][j]


def angular_average():
    x,y,z,F,s2,s3,s4,c2,c3,d2,d3,d4 = (
        Poly({ZERO[:i]+(1,)+ZERO[i+1:]: 1}) for i in range(len(ZERO)))
    a,b = [x,y,z],[x-F,y,z]

    def shear(j,t2,t3):
        e1,e2 = [1,0,0],[0,0,0]
        e2[j] = 1
        h = field(a,[i+k for i,k in zip(e1,e2)],t2,t3)
        return [u-v-w for u,v,w in zip(h,field(a,e1,t2,t3),field(a,e2,t2,t3))]

    D = field(b,[0,0,1],d2,d3)
    g = gradient(D,b,9,d3,d4)
    A,B = [shear(j,s2,s3) for j in (1,2)]
    V,W = [shear(j,c2,c3) for j in (1,2)]
    G,H = gradient(A,a,4,s3,s4),gradient(B,a,4,s3,s4)
    # Twice the mixed contraction, leaving the common physical factors outside.
    t = Poly()
    for i,j,m in product(XYZ,repeat=3):
        t -= 2*D[i*3+j]*V[i*3+m]*W[m*3+j]
        for k in XYZ:
            t += g[k][i][j]*(A[k*3+m]*connection(H,m,i,j)+B[k*3+m]*connection(G,m,i,j))
            t -= D[i*3+j]*connection(G,k,j,m)*connection(H,m,i,k)
    # Average y^(2i) z^(2j) around x. Replace y^2+z^2 by p.
    res = {}
    for (u,v,w,r,*jets),coef in t.items():
        if v%2 or w%2:
            continue
        i,j = v//2,w//2
        key = (u,i+j,r,*jets)
        moment = Q(factorial(v)*factorial(w),
                   4**(i+j)*factorial(i)*factorial(j)*factorial(i+j))
        res[key] = res.get(key,0)+coef*moment
    res = {k:v for k,v in res.items() if v}
    assert len(res)==148
    for (u,v,w,*jets),c in res.items():
        assert c.denominator==1 and abs(c)<200_000_000
        assert u+2*v+w<=11 and sum(jets[:5])==2 and sum(jets[5:])==1
    print("Exact azimuthal average:",len(res),"monomials")
    return {k:int(v) for k,v in res.items()}


def horner(terms, order):
    """Emit the polynomial using only addition and multiplication."""
    if not order:
        assert len(terms)==1
        return str(next(iter(terms.values())))
    i,*rest = order
    symbol = ("x","p","F",*NAMES[4:])[i]
    groups = {}
    for k,c in terms.items():
        groups.setdefault(k[i],{})[k] = c
    j = max(groups)
    expr = horner(groups[j],rest)
    for power in reversed(range(j)):
        expr = "("+expr+"*"+symbol+")"
        if power in groups:
            expr = "("+expr+" + "+horner(groups[power],rest)+")"
    return expr


def legendre(x):
    """P_N and P_(N-1) for obtaining approximate roots only."""
    p,q = Decimal(1),x
    for j in range(2,N+1):
        p,q = q,((2*j-1)*x*q-(j-1)*p)/j
    return q,p


SCALE = 1<<1024


def interval_legendre(l,h):
    """Outward rounded fixed-point recurrence on a positive interval."""
    assert 0<l<=h<SCALE
    a,b,c,d = SCALE,SCALE,l,h
    for j in range(2,N+1):
        lo = (2*j-1)*min(l*c,h*c)-(j-1)*SCALE*b
        hi = (2*j-1)*max(l*d,h*d)-(j-1)*SCALE*a
        a,b,c,d = c,d,lo//(j*SCALE),-((-hi)//(j*SCALE))
    return (c,d),(a,b)


def gauss():
    # For even N the positive roots and their reflections exhaust the roots.
    assert N==248
    last = SCALE
    with localcontext() as ctx:
        ctx.prec = 180
        for j in range(N//2):
            x = Decimal(cos(pi*(j+.75)/(N+.5)))
            for _ in range(9):
                p,q = legendre(x)
                x -= p*(1-x*x)/(N*(q-x*p))
            unit = 1<<512
            c = int(x*unit)*unit
            l,h = c-unit,c+2*unit
            assert 0<l<h<last
            last = l
            left,_ = interval_legendre(l,l)
            right,_ = interval_legendre(h,h)
            assert left[1]<0<right[0] or right[1]<0<left[0]
            _,(a,b) = interval_legendre(l,h)
            assert a*b>0
            # Halved weights after mapping [-1,1] to [0,1].
            lower = Q(SCALE**2-h*h,N*N*max(a*a,b*b))
            upper = Q(SCALE**2-l*l,N*N*min(a*a,b*b))
            assert 0<lower<=upper<1
            for u,v in ((l,h),(-h,-l)):
                yield (Q(SCALE+u,2*SCALE),Q(SCALE+v,2*SCALE)),(lower,upper)


def bounds(lo,hi):
    # Transport exact binary endpoints as hexadecimal floating-point strings.
    a,b = nextafter(float(lo),-inf),nextafter(float(hi),inf)
    assert a<=lo<=hi<=b
    return a.hex()+" "+b.hex()+"\n"


def main():
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled")
    code = horner(angular_average(),[*range(3,11),0,1,2])
    # Relative tail and quadrature error bounds from the written derivation.
    q = Q(51,100)
    assert 120+360<=2*N-1
    assert q*Q(386,362)<Q(3,5)
    tail = (1+q)**25*comb(385,24)*q**361*Q(5,2)
    assert tail<Q(3,10**63) and 6*10**40*tail<Q(2,10**22)
    h = Q(137438953472,27521968357125)  # N_template/pi
    width = Q(7,8)
    norm = 4/(9*width*h)
    z = isqrt(2*SCALE*SCALE)
    assert z*z<2*SCALE*SCALE<(z+1)**2
    data = bounds(Q(3*z,2*SCALE),Q(3*(z+1),2*SCALE))+bounds(norm,norm)
    data += bounds(width,width)
    for node,weight in gauss():
        data += bounds(*node)+bounds(*weight)
    print("Isolated",N,"Legendre roots and enclosed all weights")
    src = Path(__file__).with_suffix(".cpp").resolve()
    with TemporaryDirectory() as path:
        folder = Path(path)
        exe = folder/"integrate"
        (folder/"self_mean.inc").write_text("return "+code+";\n")
        subprocess.run(["g++","-std=c++17","-O3","-msse4.1","-fopenmp",
                        "-frounding-math","-ffp-contract=off","-fno-fast-math",
                        "-I",path,str(src),"-o",str(exe)],check=True)
        line = subprocess.check_output([str(exe)],input=data,text=True)
    lo,hi = map(float.fromhex,line.split())
    print("Directed interval for weighted sum:",line.strip())
    err = Q(2,10**22)
    assert Q(46074,10**15)<Q(lo)-err<Q(hi)+err<Q(46075,10**15)
    print("Including the quadrature remainder: 46074 < 10^15 s < 46075")


if __name__=="__main__":
    main()
