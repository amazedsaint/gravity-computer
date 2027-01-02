"""Angular estimates and a nonzero lab energy exchange at unequal frequencies."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer import forward_bound, forward_symbols
import quartic as q
from cubic_exact import contraction


def constants():
    r,pi = F('.002'), F('3.141593')
    a = 1-r*r
    # Cap chord/r <= 1.000001 and sqrt(a) > .999997.
    lo = F('.999997')
    assert lo*lo < a and F('1.000001')**2*(1+lo)>2
    action = 4*pi/a**2
    sharp = action*pi**2*(1+r)
    energy = action*2*pi*F('1.000001')*(1+r)/lo
    assert sharp<125 and energy<80
    print('forward cap constants',f'{float(sharp):.8f}',f'{float(energy):.8f}')
    for width in (.002,.001,.0001):
        b = forward_bound(radius=width)
        print('forward width energy gain floor',width,
              *(f'{x:.10g}' for x in (b.relative_energy,b.smaller_gain,b.unity_j)))


def symbols():
    # Quadratic identities for the squared norm of the derivative.
    for x in (F(0), F(2,3), F(1)):
        assert 1-4*x*(1-x)==(1-2*x)**2
        assert 4-3*(x*x+4*x*(1-x))==(2-3*x)**2
    print('forward symbol ceilings',*(f'{forward_symbols(2.862e19,both=b):.10g}' for b in (False,True)))


def quartet():
    # Boost a COM scattering event in x. All four screens have e along y.
    b,x = F(1,4000),F(1,2000)
    g,u = (1+b*b)/(1-b*b),2*b/(1-b*b)
    sn,cs = 2*x/(1+x*x),(1-x*x)/(1+x*x)
    rows = [(g+u*i,u+g*i,0,j) for i,j in [(0,1),(0,-1),(sn,cs),(-sn,-cs)]]
    for k,axis in zip(rows,(1,-1,1,-1)):
        assert q.square(k)==0 and k[1]**2+(k[3]-axis)**2<F('.002')**2
    assert all(a+b==c+d for a,b,c,d in zip(*rows))
    screens = [((0,1,0),(-z/w,0,y/w)) for w,y,_,z in rows]
    signed = [tuple(s*t for t in k) for s,k in zip((1,1,-1,-1),rows)]
    gap = rows[3][0]-rows[1][0]
    assert gap and gap==rows[0][0]-rows[2][0]
    for bits in product((1,-1),repeat=4):
        val = contraction(signed,screens,bits)
        reverse = [tuple(-y for y in t) for t in signed]
        rev = contraction(reverse,screens,tuple(-z for z in bits),1)
        assert rev==q.Z(val.a,-val.b)
        if bits==(1,1,-1,-1):
            # Phase quadrature i gives opposite real variations in the two
            # probe rails. Remove the common factor 2 pi and use h units.
            assert val.a==(1+x*x)**2/x**2
            print('quartet gap vertex exchange',gap,val.a,gap*val.a)
    print('reversed helicity contractions',16)


if __name__=='__main__':
    constants()
    symbols()
    quartet()
