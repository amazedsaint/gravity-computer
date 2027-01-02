"""Rational direct yaw budget for added glass, optical blocks and brackets."""
from fractions import Fraction as F
from math import isqrt
from suspension_bounds import Box

G=F('66.743')
a=F('.1')


def root(n):
    scale=10**12
    m=isqrt(int(n*scale**2))
    assert m*m<=n*scale**2<(m+1)**2
    return F(m,scale),F(m+1,scale)


def norm(x,y,z):
    r2=x*x+y*y+z*z
    return Box(root(r2.lo)[0],root(r2.hi)[1])


def bracket(i):
    # One positive-side sphere of 0.5 kg per column. Also enclose the
    # geometric perturbation sums for both signs by reflection.
    u=Box(*root(F('.005')))
    lever=[(0,a),(u,u),(a,0),(u,-u),(0,-a),(-u,-u),(-a,0),(-u,u)]
    load=Box(0)
    mismatch=shift=0
    for j in range(7):
        X,Y,Z=F(j-i,4)+F('.084'),F('.035'),F('.045')
        site=Box(0)
        for k,(x,y) in enumerate(lever):
            x,y=Box(0)+x,Box(0)+y
            d=norm(X-x,Y-y,Z)
            scale=G*F('.5')*(F('.45') if k%2==0 else F('.05'))
            site+=scale*(X*y-Y*x)/(d*d*d)
            r=d.lo-F('.00005')
            assert r>0
            shift+=scale*a*(F('.00041')/r**2+F('.0001')/r**3)
        mismatch+=site.mag()*F('.005')
        load+=site
    return load,mismatch,shift


def check():
    # Radius (horizontal) of each glass point <=7.3 mm, derivative <=7.4 mm.
    assert F('.0072')**2+F('.0002')**2<F('.0073')**2
    cost=[]
    for i in range(7):
        load,b,e=bracket(i)
        cost.append((b,e*F('1.005')))
        assert load.hi< -114
        print('head neutral',i,*(f'{float(v):.11g}' for v in (load.lo,load.hi,b,e*F('1.005'))))
    b=max(z[0] for z in cost)
    e=max(z[1] for z in cost)
    # Both optical blocks are symmetric at neutral. Fold-point distance
    # exceeds .06 locally. For other sites use the pitch along the line.
    pairs=[F(j,4) for j in (1,2,3)]
    def drift(r):
        return F('.00041')/r**2+F('.0001')/r**3
    fold=G*a*2*F('.0023')*(drift(F('.06'))+2*sum(drift(d-F('.14')) for d in pairs))
    inv=2*sum(1/(d-F('.109'))**2 for d in pairs)
    # Yaw on the moving glass from fixed local and all foreign bodies.
    glass=G*F('.00015')*F('.0074')*(F('.0023')/F('.02')**2+F('.5')/F('.08')**2+
          2/F('.21')**2+F('4.2')/F('.7')**2+F('9.3')*inv)
    remote=G*F('.10001')*2*F('.00015')*inv
    values=[b,e,fold,glass,remote]
    print('head budget pNm',*(f'{float(x):.10g}' for x in [*values,sum(values)]))
    assert sum(values)<F('3.30')
    return sum(values)


if __name__=='__main__':
    check()
