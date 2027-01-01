"""Enclose the full two-helicity differential on each Boolean input box.

Integer intervals with outward rounding and one real direction per pass.
Only the SDK polynomial is imported. No propagation or convolution is assumed.
"""
from itertools import product
from math import isqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.vertex import update

DEN = 10**26


class Box:
    __slots__ = ("lo","hi")

    def __init__(self, lo, hi):
        if lo>hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo,hi

    def __add__(self,b):
        return Box(self.lo+b.lo,self.hi+b.hi)

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,b):
        return self+(-b)

    def __mul__(self,b):
        if b is EMPTY or self is EMPTY:
            return EMPTY
        terms = (self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi)
        return Box(min(terms)//DEN,-(-max(terms)//DEN))

    def scale(self,k):
        x,y = self.lo*k,self.hi*k
        return Box(min(x,y),max(x,y))

    def reciprocal(self):
        if self.lo<=0:
            raise ValueError("require a positive denominator")
        return Box(DEN**2//self.hi,-(-DEN**2//self.lo))

    def radius(self):
        return max(abs(self.lo),abs(self.hi))


EMPTY,ONE = Box(0,0),Box(DEN,DEN)


class Dual:
    """Complex rectangle and a rectangle for its derivative."""
    __slots__ = ("x","y","a","b")

    def __init__(self,x,y=EMPTY,a=EMPTY,b=EMPTY):
        self.x,self.y,self.a,self.b = x,y,a,b

    def __add__(self,z):
        return Dual(self.x+z.x,self.y+z.y,self.a+z.a,self.b+z.b)

    def __sub__(self,z):
        return Dual(self.x-z.x,self.y-z.y,self.a-z.a,self.b-z.b)

    def conjugate(self):
        return Dual(self.x,-self.y,self.a,-self.b)

    def __rmul__(self,k):
        return Dual(self.x.scale(k),self.y.scale(k),self.a.scale(k),self.b.scale(k))

    def __mul__(self,z):
        x,y,a,b = self.x,self.y,self.a,self.b
        return Dual(x*z.x-y*z.y,x*z.y+y*z.x,
                    a*z.x-b*z.y+x*z.a-y*z.b,
                    a*z.y+b*z.x+x*z.b+y*z.a)


def evaluate(word,eps,variable):
    q = Box(4065878172545*10**11,4065878172546*10**11)
    r = q*q
    norm = ONE.scale(65536)+q.scale(2592)-r.scale(2108)+(r*q).scale(2592)+(r*r).scale(256)
    err = Box(-eps,eps)
    def incoming(i,j,k):
        slot = 16*i+4*j+2*k
        center = (ONE,q)[k].scale(word[i])
        return Dual(center+err,err,ONE if variable==slot else EMPTY,
                    ONE if variable==slot+1 else EMPTY)
    args = [tuple(tuple(incoming(i,j,k) for k in range(2)) for j in range(4))
            for i in range(3)]
    return update(*args,unit=Dual(norm.reciprocal()),imag=Dual(EMPTY,ONE),
                  third=Dual(ONE.scale(3).reciprocal()))


def bound(word,eps):
    rows = [0]*4
    totals = [0,0]
    for index in range(48):
        first,second = evaluate(word,eps,index)
        for j,z in enumerate([first.a,first.b,second.a,second.b]):
            rows[j] += z.radius()
        if index%2==0:
            left = first,second
        else:
            for j,(x,y) in enumerate(zip(left,(first,second))):
                # Each 2x2 block maps one complex input to one output.
                mass = sum(z.radius()**2 for z in (x.a,x.b,y.a,y.b))
                totals[j] += isqrt(mass)+1
    # For independent complex disks, bound each real component in the
    # larger rectangle and take the Euclidean norm of each output pair.
    return rows,max(totals)


def main():
    for eps in (21*DEN//10**7, 21*DEN//10**8):
        print("Input halfwidth",eps,"/",DEN)
        worst=blocks=0
        for word in product((0,1),repeat=3):
            rows,total = bound(word,eps)
            a,b,c,d = rows
            blocks=max(blocks,total)
            worst=max(worst,a*a+b*b,c*c+d*d)
            print("".join(map(str,word)), *[str(-(-x*10**9//DEN)) for x in rows])
        print("Row units 1e-9. Squared complex differential upper bound in 1e-9",
              -(-worst*10**9//(DEN*DEN)))
        print("Sum of complex block norms in 1e-9",-(-blocks*10**9//DEN))
        if worst*10000 >= 81*DEN**2 or blocks*100>=9*DEN:
            raise ArithmeticError("complex derivative reaches 0.09")

if __name__=="__main__":
    main()
