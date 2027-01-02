"""Rational outer bounds for the matched common yaw transfer and gate margins."""
from fractions import Fraction as F
from math import factorial, isqrt


def exp_lower(x):
    return sum(x**i/factorial(i) for i in range(64))


def main():
    # L1 estimate by convolution and geometric majorant.
    alpha = F('.0175')
    a = F('5.14')
    assert (a-1)**2*F('.025')**2 > F('.05')**2+F('.00875')**2/F('.009375')
    b = F('1.28')
    assert b > 1+2/exp_lower(F(2))
    assert F('1.415')**2>2 and alpha*a*b<1
    norm = F('1.415')*a/(1-alpha*a*b)
    assert norm<F('8.3')

    # The quartic has two roots -f,-g. The remaining quadratic has
    # coefficients 2h,k by Vieta. Enclose its imaginary part v.
    def p(x):
        return (1-x)**2*(x*x-F('.05')*x+F('.01'))+alpha*x*x*(1-2*x)
    f,F1 = F('.88178356'),F('.88178357')
    g,G1 = F('1.15408936'),F('1.15408937')
    assert p(f)*p(F1)<0 and p(g)*p(G1)<0
    h,H = (F('2.085')-F1-G1)/2,(F('2.085')-f-g)/2
    k,K1 = F('.01')/(F1*G1),F('.01')/(f*g)
    v = F('.09603')
    assert h>F('.0245') and k-H**2>v*v and f>H and g>F1 and f>F('.88')
    slow = K1**2/(2*v*(f-H)*(g-H)*(1-H)**2)
    fast = max(F1**4/((1-F1)**2*(g-F1)*((f-H)**2+v*v)),
               G1**4/((g-1)**2*(g-F1)*((g-H)**2+v*v)))
    assert slow<F('.000547') and fast<220
    tail = (2*slow/(h*exp_lower(17*h))+2*fast/(f*exp_lower(17*f))
            +18/(alpha*exp_lower(F(17))))
    print('Impulse norm; slow/fast simple residues; tail from 17 (upper)')
    print(*(f'{float(x):.10g}' for x in (norm,slow,fast,tail)))
    assert tail<F('.030')

    # Torque and derivative bound per foreign ball. Use an outward inverse
    # distance bound from a lower square root. Units pN m and radians.
    balls = 0
    for j in range(1,7):
        d2 = (F('.25')*j-F('.1'))**2+F('.25')**2
        d = F(isqrt(int(d2*10**16)),10**8)
        assert d*d<=d2
        balls += 2*F('66.743')*4*(F('.1')/d2+F('.02')/(d2*d))
    assert balls<1700
    K = 10**7
    bias = F('97.23')
    assert F('.00025001')+F(2232,K)<F('.00048')
    bound = F('.0161')*(F('.786')*F('.030')+F('8.3')*F('.00048'))
    # Each reference may have an independent constant rate ratio within
    # 0.0001, retaining critical damping. v denotes a virtual matched bob.
    delta = F('.0001')
    lo = 1-delta
    # D/D_lambda - 1. The impulse of s/(s+lambda)^2 has mass 2/(e lambda).
    mismatch = 4*delta/(exp_lower(F(1))*lo)+(2+delta)*delta/lo**2
    eps = (a/(1-alpha*a*b))*F('.0014')*(1+b)*mismatch
    peak = F('.0161')*F('8.3')*F('.394')/(1-eps)
    bound += eps*peak
    assert bound<F('.00045')
    # Tail norm of the same difference after 16, integrating
    # 2 delta (1+lambda t) and (2+delta) delta t against exp(-lambda t).
    tail_diff = (2*delta*(2+16*lo)/lo+(2+delta)*delta*(1+16*lo)/lo**2)/exp_lower(16*lo)
    extra = mismatch*bound+tail_diff*peak
    print('Rate mismatch transfer, feedback, peak and late virtual bob, read penalty (rad)')
    print(*(f'{float(x):.10g}' for x in (mismatch,eps,peak,bound,extra)))
    assert extra<F('.02')*bias/K
    def tail_d(t):
        return (1+t)/exp_lower(F(t))
    neutral = bound+F('.4')*tail_d(17)+(2232+F('1.15')*bias)/K
    held = bound+F('.8')*tail_d(34)+F('.00048')
    assert neutral<F('.0007') and held<F('.001')
    cost = F('1.87')+F('.27')+4650*F('.0007')+F('.15')*bias
    cost += (2232+4*bias)*tail_d(16)+F('.4')*K*tail_d(33)
    margin = 1-cost/bias-F('.04')
    assert margin>F('.75')
    x = 2000*F('1.414')*F('.74')*bias/K
    track = 500*F('1.128')*(x-x**3/3)-F('.2')
    signed = track-(track+21)/exp_lower(F(10))
    assert 11<signed<20
    assert 16*(1-2/exp_lower(F('21.8')))-F('.2')>11
    assert F('.786')/exp_lower(F('21.8'))<F('.00000001')
    # Additional stochastic guards. The free process position adds to
    # the forced angle, but its differential only enters the read once.
    assert neutral+F('1e-6')<F('.0007') and held+F('1e-6')<F('.001')
    assert margin-F('.075')>F('.675')
    u = 2000*F('1.414')*F('.675')*bias/K
    lower = 500*F('1.128')*(u-u**3/3)-F('.2')
    assert lower-(lower+21)/exp_lower(F(10))>F('10.26')
    assert 16*(1-2/exp_lower(F('19.8')))-F('.2')>10
    assert F('.786')/exp_lower(F('19.8'))<F('1e-8')
    print('Foreign ball cost, reference, neutral, held (upper), sample and latch (lower)')
    print(*(f'{float(x):.10g}' for x in (balls,bound,neutral,held,margin,signed)))


if __name__=='__main__':
    main()
