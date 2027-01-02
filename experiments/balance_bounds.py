"""Rational enclosures in pN m for eight-tip balances at 0.25 m pitch."""
from fractions import Fraction as F
from math import comb, factorial


def bounds():
    sums = [F(0)]*8
    for k in range(4,121,2):
        bins = [0]*5
        for n in range(k+1):
            m = k-n
            if (n-m)%4:
                continue
            p = comb(2*n,n)*comb(2*m,m)
            for i in range(n+1):
                for j in range(i%4,m+1,4):
                    s = i-j
                    r = n-m-s
                    if r == 0:
                        continue
                    # 5 times the normalized fourth or eighth moment.
                    c = p*comb(n,i)*comb(m,j)*(5 if s%8==0 else 4)*(5 if r%8==0 else 4)
                    # Fourth entry is minus the nominal torque.
                    multipliers = (abs(r),r*r,abs(r*s),r*[0,1,0,-1][s//4%4],
                                   abs(r) if s else 0)
                    for z,v in enumerate(multipliers):
                        bins[z] += v*c
        unit = F(1067888,1000*25*10**k)
        far = F(k+2,k*2**(k+1))
        for z,v in enumerate(bins[:4]):
            sums[z] += v*unit
        for z,v in enumerate(bins[:3]+[bins[4]]):
            sums[4+z] += v*unit*far
    k = 121
    tail = 1068*F(4,5)**k*(5*k*k+40*k+180)
    print('Near absolute, receiver derivative, sender derivative, minus signed endpoint')
    print(*(f'{float(v):.9f}' for v in sums[:4]))
    print('One side beyond nearest, same first three, then zero-receiver bound')
    print(*(f'{float(v):.9f}' for v in sums[4:]))
    print('Each truncation error at most',f'{float(tail):.10f}')
    assert abs(sums[3]-F('97.23'))+tail < F('.003')
    assert sums[2]+tail < 932 and 2*(sums[7]+tail)<F('.27')
    assert 2*(sums[0]+sums[4]+2*tail)<532
    assert 2*(sums[1]+sums[5]+2*tail)<2950


def margin():
    def exp_lo(x):
        return sum(x**i/factorial(i) for i in range(50))

    def tail(t):
        r = F('.75')
        return (1+r*t)/(r*r*exp_lo(r*t))

    q = 1/exp_lo(F('3.14')*F('.96')/F('.28'))
    mass = F('1.00005')
    assert (1+q)/(1-q)<mass
    b = F('97.23')
    k = 10**7
    assert mass*(F('.393')+F(532,k))<F('.394')
    residual = F('.394')*tail(17)+mass*(532+F('1.15')*b)/k
    assert residual<F('.0001')
    cost = 2*(F('.003')+F('.932'))+F('.27')+F('.295')+F('.15')*b
    history = (532+4*b)*tail(17)+F('.4')*k*tail(34)
    sample = 1-(mass*cost+history)/b-F('.04')
    assert sample>F('.77')
    u = F('1.414')*F('.77')*b/k/F('.0005')
    assert 500*F('1.128')*(u-u**3/3)-F('.1')>11
    assert F('.786')/exp_lo(F(22))<F('1e-8')
    write = mass*(F('.00025001')+F(532,k))+F('.8')*tail(34)
    assert write<F('.00031')
    print('Residual at phase midpoint (rad), signed sample / B lower, write error upper (rad)')
    print(*(f'{float(v):.10f}' for v in (residual,sample,write)))

    # Uniform last-unit margin and signed voltage after tracking, tau <= 0.2.
    sample = 1-(mass*cost+(532+4*b)*tail(16)+F('.4')*k*tail(33))/b-F('.04')
    assert sample>F('.783')
    drive = 500*F('1.128')*(u-u**3/3)-F('.2')
    assert F('11.73')<drive<20
    voltage = drive-(21+drive)/exp_lo(F(5))
    assert voltage>F('11.5')
    assert 16*(1-2/exp_lo(F('22.8')))-F('.2')>F('11.5')
    print('Final sensing unit signed sample / B, tracked voltage / (2 thermal volts) lower')
    print(*(f'{float(v):.10f}' for v in (sample,voltage)))


if __name__ == '__main__':
    bounds()
    margin()
