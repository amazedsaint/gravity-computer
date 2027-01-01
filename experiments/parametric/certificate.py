"""Integer interval certificate for two lossless degenerate three-wave mixers.

All endpoints represent an integer times 10^-12. No floating point arithmetic
is used for any bound. See docs/Parametric.md for the continuous arguments.
"""
from math import factorial, isqrt
from dataclasses import dataclass

ONE = 10**12


def ceildiv(a,b):
    assert b>0
    return -((-a)//b)


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __post_init__(self):
        assert type(self.lo) is int and type(self.hi) is int and self.lo<=self.hi

    def __add__(self,other):
        p=interval(other)
        return I(self.lo+p.lo,self.hi+p.hi)
    __radd__=__add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self,other):
        return self+(-interval(other))

    def __rsub__(self,other):
        return interval(other)+(-self)

    def __mul__(self,other):
        p=interval(other)
        a,b,c,d=self.lo,self.hi,p.lo,p.hi
        vals=(a*c,a*d,b*c,b*d)
        return I(min(vals)//ONE,ceildiv(max(vals),ONE))
    __rmul__=__mul__

    def __truediv__(self,other):
        p=interval(other)
        assert p.lo>0
        return self*I(ONE**2//p.hi,ceildiv(ONE**2,p.lo))

    def sqrt(self):
        return I(isqrt(self.lo*ONE),isqrt(self.hi*ONE)+1)

    def exp(self):
        assert 0<=self.lo<=self.hi<=3*ONE
        low=high=left=right=ONE
        for j in range(1,25):
            left=(left*self.lo)//(j*ONE)
            right=ceildiv(right*self.hi,j*ONE)
            low+=left
            high+=right
        # For k >= 25 successive terms shrink by at least a factor of two.
        return I(low,high+ceildiv(2*ONE*3**25,factorial(25)))

    def inside(self,low,high):
        return interval(low).hi<=self.lo<=self.hi<=interval(high).lo


def interval(x):
    if isinstance(x,I):
        return x
    if isinstance(x,int):
        return I(x*ONE,x*ONE)
    # Exact endpoints for terminating decimals used by the certificate.
    assert isinstance(x,str)
    a,b=x.lstrip("-").split(".")
    assert len(b)<=12
    v=(int(a)*ONE+int(b)*10**(12-len(b)))*(-1 if x.startswith("-") else 1)
    return I(v,v)


def hull(lo,hi):
    return I(interval(lo).lo,interval(hi).hi)


def partition(x,n):
    edges=[x.lo+(x.hi-x.lo)*j//n for j in range(n+1)]
    return [I(a,b) for a,b in zip(edges,edges[1:])]


def real_stage(a,B,t):
    E2=a*a+B*B
    E=E2.sqrt()
    ratio=(E+B)/(a*(E*t).exp())
    square=ratio*ratio
    # For positive r, 2r/(1+r²) increases to r=1 then decreases.
    ends=[]
    for k in (ratio.lo,ratio.hi):
        r=I(k,k)
        ends.append(2*r/(1+r*r))
    envelope=I(min(y.lo for y in ends),
               ONE if ratio.lo<=ONE<=ratio.hi else max(y.hi for y in ends))
    S=E*envelope
    b=E*(square-1)/(square+1)
    # Derivatives of imaginary signal w.r.t. imaginary signal and pump.
    dy=a/E2*(S*(1-B*t)+B*b/S)
    dq=(S-a*dy)/(2*B)
    return S,dy,dq


def cover(stage,box,split,goals):
    a,p,t=box
    err=hull("0.99","1.01")
    pump=interval(p)*err
    time=interval(t)*err
    ranges=[partition(x,n) for x,n in zip((a,pump,time),split)]
    low=[100*ONE]*3
    high=[-100*ONE]*3
    count=0
    for x in ranges[0]:
        for B in ranges[1]:
            for duration in ranges[2]:
                vals=real_stage(x,B,duration)
                for j,v in enumerate(vals):
                    low[j]=min(low[j],v.lo)
                    high[j]=max(high[j],v.hi)
                count+=1
    print("Stage",stage,"boxes",count,"bounds in trillionths",list(zip(low,high)))
    for l,h,(u,v) in zip(low,high,goals):
        assert I(l,h).inside(u,v), (stage,l,h,u,v)


def check():
    # x and y have real errors <= .1, imaginary errors <= .01.
    # The reference has real error <= .01 and imaginary error <= .001.
    s3=interval(3).sqrt()
    s2=interval(2).sqrt()
    # Also allow a complex residual of magnitude .001 at each named junction.
    pad=hull("-0.001","0.001")
    assert (hull("0.79","3.21")/s3+pad).inside("0.45","1.86")
    assert (interval("0.021")/s3+pad).inside(0,"0.014")
    cover(1,(hull("0.45","1.86"),"2.75","0.65"),(160,6,6),
          (("2.10","3.0"),(-1,1),(-1,1)))
    cover(2,(hull("0.45","0.68"),"1.33","1.21"),(64,6,6),
          (("1.36","1.46"),("-0.6","0.6"),(-1,1)))
    # Bounds on energies of both complex and real trajectories, duration,
    # exponential and the variation-of-constants remainder coefficient.
    for a,B,t,c,T,g,k in (("1.86","2.75","0.65","3.4","0.66",10,27),
                          ("0.68","1.33","1.21","1.52","1.23",7,28)):
        b=interval(B)*"1.01"
        assert (interval(a)*a+b*b+interval("0.014")*"0.014"+interval("0.001")*"0.001").sqrt().inside(0,c)
        assert (interval(t)*"1.01").inside(0,T)
        assert (interval(c)*T).exp().hi<g*ONE
        assert (interval(g)*(g-1)/c).inside(0,k)
    # Pump errors in the imaginary quadrature are absolute .001 per stage.
    u=interval("0.014")
    q=interval("0.001")
    r1=27*(u*u+q*q/2)
    i1=u+q+r1
    assert (hull("2.10","3.0")*"0.22"+hull(-r1,r1)*"0.22"+pad).inside("0.45","0.68")
    i2=i1*"0.22"+q
    assert i2.inside(0,"0.014")
    r2=28*(i2*i2+q*q/2)
    real=(hull("1.36","1.46")+hull(-r2,r2))/s2+pad
    imag=(i2*"0.6"+q+r2)/s2+q
    print("Per child in trillionths",real,"imaginary magnitude <=",imag.hi)
    assert real.inside("0.959","1.041") and imag.inside(0,"0.006")
    assert 41**2+6**2<42**2<64**2
    print("Complex error < 0.042. Output box lies inside input box.")


if __name__=="__main__":
    check()
