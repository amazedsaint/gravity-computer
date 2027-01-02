"""Mills and Rice bounds at 300 K with positive rational exponential sums."""
from fractions import Fraction as F
from math import factorial


def one(z,duration):
    # sqrt(2/pi)<1, pi>3 and both RMS derivative ratios <1.01.
    a = z*z/2
    return (1/z+duration*F('1.01')/3)/sum(a**i/factorial(i) for i in range(151))


if __name__=='__main__':
    angle2 = F('1.380649e-23')*300/F('1e-5')
    diff2 = angle2*(1+F(23,2)/F('.9999')**2)
    assert angle2*30**2<F('1e-6')**2
    assert diff2*F('10.13')**2<(F('.075')*F('9.723e-6'))**2
    assert 1+F('.0023')<F('1.01')**2
    total = 7*one(F(30),272)+5*one(F('10.13'),1)
    print('Upper bound, one word, 300 K',float(total))
    assert total<F('1.2e-22')
