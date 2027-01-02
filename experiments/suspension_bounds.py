"""Rational enclosures for the two linear modes and the dipole reaction."""
from fractions import Fraction as F


class Box:
    def __init__(self,a,b=None):
        self.lo=F(a)
        self.hi=self.lo if b is None else F(b)
        assert self.lo<=self.hi

    def __add__(self,other):
        b=box(other)
        return Box(self.lo+b.lo,self.hi+b.hi)

    __radd__=__add__

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __sub__(self,other):
        return self+-box(other)

    def __rsub__(self,other):
        return -self+other

    def __mul__(self,other):
        b=box(other)
        v=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return Box(min(v),max(v))

    __rmul__=__mul__

    def __truediv__(self,other):
        b=box(other)
        assert b.lo*b.hi>0
        return self*Box(1/b.hi,1/b.lo)

    def __rtruediv__(self,other):
        return box(other)/self

    def mag(self):
        return max(abs(self.lo),abs(self.hi))


def box(a):
    return a if isinstance(a,Box) else Box(a)


def verify():
    pi=Box('3.14159265358979','3.14159265358980')
    g=F('9.80665')
    d=F('.00015')
    b=F('.00268')*(F('.1')**3-F('.08')**3)/(F('.4')*(F('.1')**5-F('.08')**5))
    m,p,j=b+2,b*F('.75'),F('.013')+b*F('.75')**2
    T=g*m
    length=31*10**9*pi*d**4/(32*F('1e-5'))
    ell=Box('.00027089139646','.00027089139647')
    square=72*10**9*pi*d**4/(64*T)
    assert ell.lo**2<square.lo and square.hi<ell.hi**2
    assert length.lo>560*ell.hi
    # 1-tanh(L/2l) < 2 exp(-560) < 10^-100, likewise at L/l.
    assert 2*10**100<2**560
    th=Box(1-F('1e-100'),1)
    c=ell*th
    k=T/(length-2*c)
    h=p*g+T*ell/th
    a,r,z=k,-k*c,h+k*c*c
    D=F('2e-7')
    lt=-D*g/h
    lx=c*lt
    x=t=0
    acc=lx.mag()*F('.0021')
    for i,(low,high,floor,ceil) in enumerate([
            ('11.978904','11.978905','.550844','.550845'),
            ('81.990901','81.990902','1.441129','1.441130')]):
        def det(v):
            return (a-m*v)*(z-j*v)-(r-p*v)*(r-p*v)
        root=Box(low,high)
        assert (det(root.lo)*(-1)**i).lo>0 and (det(root.hi)*(-1)**i).hi<0
        assert (2*pi.hi*F(floor))**2<root.lo<root.hi<(2*pi.lo*F(ceil))**2
        v=(p*root-r)/(a-m*root)
        norm=m*v*v+2*p*v+j
        assert norm.lo>0
        dot=v*(m*lx+p*lt)+p*lx+j*lt
        force=((v*D+dot).mag()*F('.0021')+dot.mag()*F('.001'))/norm.lo
        nu=F('3.4606' if i==0 else '9.0547')
        assert nu**2<root.lo-F('.0025')
        pos=20*force/nu
        vel=20*force*(1+F('.05')/nu)
        x+=pos*v.mag()
        t+=pos
        acc+=v.mag()*(force+vel/10+root.hi*pos)
    torque=D*(acc+g*t)*10**12
    assert x<F('.9e-9') and t<F('10e-9') and torque<F('.030')
    print('fiber rational Hz .550844 .550845 1.441129 1.441130')
    print('fiber rational nm nrad pNm .9 10 .030')


if __name__=='__main__':
    verify()
