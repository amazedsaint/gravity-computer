"""Rational bounds for the line, plus continuous swap and compiled addition."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt, pi, sqrt
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.torsion import (BIAS, TIME, K, UNIT, Line, packed_add, rows)


def root(x):
    den = 10**14
    lo = Q(isqrt(int(x*den**2)),den)
    return lo,lo+Q(1,den)


def constants():
    a = Q('.79')
    s2,s3 = a**-2+a**-1,a**-3+a**-2/2
    assert 4*s2 < 12 and 4*(s2+s3) < 24
    def trig(j,n):
        return sum((-1)**k*Q(1,5)**(2*k+j)/factorial(2*k+j) for k in range(n))
    sin = trig(1,6),trig(1,7)
    cos = trig(0,6),trig(0,7)
    def kernel(sign, side):
        x = sorted(1+sign*v/2 for v in sin)
        y = sorted((1+side*v)/2 for v in cos)
        return [x[k]/root(x[1-k]**2+y[1-k]**2)[1-k]**3 for k in range(2)]
    for k in (0,1):
        torque = sum(s*(kernel(s,-1)[k if s>0 else 1-k]
                         -kernel(s,1)[1-k if s>0 else k])/2 for s in (-1,1))
        assert Q('-.184514') < torque < Q('-.184513')
    bias = Q('.185')
    h = Q('.1005')
    assert (1-h)**-3+(1+h)**-3 < Q('2.13')
    assert 2*(Q('.000487')+Q('.00213'))/bias < Q('.029')
    t = Q('.105')
    tail = Q(3,2)*sum((n-t)**-4-(n+t)**-4 for n in range(2,6))
    tail += 12*t/(4*(5-t)**4)
    assert tail < Q('.256')*bias
    unit = Q('6.67430e-11')/(Q('.2')*Q('1e-5'))
    b = bias*unit
    def exp_lower(x):
        return sum(x**i/factorial(i) for i in range(36))
    j12,j24 = 13/exp_lower(Q(12)),25/exp_lower(Q(24))
    assert Q('.20025')+12*unit < Q('.201')
    assert Q('.201')*j12+12*unit+Q('1.15')*b < Q('.0005')
    assert 24*Q('.0005')/bias < Q('.065')
    assert (12/bias+2)*j12+Q('.202')*j24/b < Q('.006')
    assert 1-sum(map(Q,['.029','.256','.065','.15','.04','.006']))>Q('.44')
    u = Q('1.414')*Q('.44')*b/Q('.0005')
    assert 500*Q('1.128')*(u-u**3/3)-Q('.1') > Q('4.2')
    assert Q('1.414')**2 < 2 and Q('1.128')**2*Q(22,7)<4
    assert Q('.4')/exp_lower(Q('8.4')) < Q('.0001')
    assert Q('.00035')+12*unit+Q('.41')*j24 < Q('.00076')
    print("Torque at nearest +.2 in (-.184514,-.184513) Gm^2/d")
    print("Both input errors < .029, far line < .256, residual angle < .065 bias units")
    print("Signed sample > .44 bias, write error < .00076 rad, allowed .001")


def swap():
    data = np.array(list(product([False,True],repeat=2)))
    initial = np.ones((4,13),bool)
    initial[:,4:9:4]=data
    target = np.where(data[:,::-1],.2,-.2)
    last = None
    for step in (.8,.4,.2):
        line = Line.prepare(initial,step=step)
        minimum = 10.
        for parity,gates in rows(2,0,"swap"):
            sample = line.tick(parity,gates,step)
            minimum = min(minimum,np.min(abs(sample))/BIAS)
        final = line.angle[:,4:9:4]
        error = np.max(abs(final-target))
        print("swap step, min sample magnitude in bias units, max written error rad",
              step, f"{minimum:.8g}", f"{error:.8g}")
        if last is not None:
            print("max change in output angles",f"{np.max(abs(final-last)):.4g}")
        assert minimum>.44 and error<.00076
        last = final
    print("Final continuous register positions, inputs 00 01 10 11")
    print(final)


def costs():
    print("width, words, sites, instructions, clock ticks, sensed writes, days without setup")
    for width in range(1,5):
        values,counts = packed_add(width)
        assert all(v==sum(divmod(i,1<<width)) for i,v in enumerate(values))
        print(width,len(values),*counts,f"{counts[2]*48*TIME/86400:.5f}")
    print("SI bias angle, torque, thermal RMS, nominal spring energy, angular frequency")
    print(BIAS, K*BIAS, sqrt(1.380649e-23*300/K),.5*K*.2**2,1/TIME)
    print("Silica fibre radius, tensile stress (2.1 kg)")
    radius = (2*K/(pi*31.e9))**.25
    print(radius,2.1*9.81/(pi*radius**2))
    print("Link torque at nominal angle",UNIT*.1845136772794)


if __name__=='__main__':
    constants()
    swap()
    costs()
