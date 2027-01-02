"""Rational action exclusion, disturbance gain and validated receiver bands."""
from fractions import Fraction as F
from math import factorial
from exchange_bounds import check_rates, check, PUMP, TIME


def bounds():
    lo,hi = F('.646')**2,F('.714')**2
    s,d,k,h,r = map(F,('.407','1.23','.270','8.01','.714'))
    assert s*s>1-2*lo and d*d>1+hi and k*k>F('.49')-lo and 8<PUMP<h
    upper = 2*(s*d*(h+k)*r+F('1.68')*h*k*hi)
    floor = (1-hi+64)*lo+(1-hi+F('.49'))*lo-6*hi**2
    print('Absolute quartet ceiling and self shift floor per unit',float(upper),float(floor))
    assert upper<F('.38')*floor
    # Off-diagonal conjugate block of the Hessian is bipartite.
    v = F('1.68')
    a,b = F('8.1'),F('.7')
    norm2 = a*a*(1+(v*v-1)*b*b)+F('1.25')**2+F('.875')**2+b*b+(v*b)**2
    assert norm2<12**2
    for rate,limit,slack in ((12,'.012','.02246'),(16,'.0039','.027298')):
        t = rate*TIME
        assert 0<t<4
        e = sum(t**n/factorial(n) for n in range(17))+t**17/factorial(17)/(1-t/18)
        gain = (e-1)/rate
        print('Squared norm bound and rate gain',float(norm2),float(gain))
        assert gain*F(limit)+F(slack)<F('.034')
        if rate==12:
            # Common interaction w1, delays of quartets 2 and 3 relative
            # to w1. The integrated translation error is at most 4*T*lag.
            c = F('1.25')
            assert (1+c*c)*b**4+2*c*c*b*b < F('1.466')**2
            assert v*v*(b**4/4+a*a*(b*b+b**4/4)) < F('10.101')**2
            assert e*4*TIME*(F('1.466')+F('10.101')) < 117
            assert F('.02246')+117*F('.00009') < F('.034')
    assert (F(67,15))**3*100**2<1200**2


def calibrated():
    check_rates(trimmed=True)
    center = check(F(0),trimmed=True)
    width = F('.034')
    n = 8
    rows = [check(width/n,j*width/n,trimmed=True) for j in range(1-n,n,2)]
    for i in range(2):
        slope = max(row[i][1] for row in rows)
        span = center[i][0]+slope*width
        print('trimmed port',i+1,'slope',float(slope),'half-width',float(span))
        assert span < (F('.027298'),F('.020930'))[i]


if __name__=='__main__':
    bounds()
    calibrated()
