"""Rational timing guards and a power ripple that aliases into the passband."""
from fractions import Fraction as F
from math import factorial, exp
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.sampling import sample


def guard():
    pi = F(22,7)
    freq = F('100.75')
    factor = pi*(F('.005')*F('.75')+freq*F('.000005'))+F('.0008')
    skew = F('.02')*factor*pi*freq*F('.0001')/F('.98')
    assert skew<F('.00001')
    assert (1+skew)*(1+F('.00002'))<1+F('.000031')
    span = F('.005005')+F('.0001')+F('.00009')
    assert span<F('.0052')
    assert 10-(F('.020')+F('.010')+span)/F('4.7958')>F('9.99')
    gap = F('6.563025e-6')-F('100e-6')*F('.0052')
    drive = 12500*F('.98')**2*((157*F('.983')-F('.112'))*gap-
                            4*F('.556')**2*(F('1.000031')**2-1))-F('.2')
    end = drive-(21+drive)/sum(F('9.99')**j/factorial(j) for j in range(25))
    assert end>F('10.066')
    print("paired guard ppm drive latch %.8f %.8f %.8f"%(1e6*skew,drive,end))


def track(f,paired):
    h = -21.
    factor = exp(-.01/4.7958)
    for j in range(4795):
        h = factor*h+(1-factor)*sample(frequency_hz=f,sample_s=.01*j,paired=paired)
    return h


if __name__=='__main__':
    guard()
    for paired in [False,True]:
        for r in [433.436975,440.]:
            print("paired reference drive",paired,r,"%.7f"%sample(reference_urad=r,paired=paired))
        for f in [99.25,100.,100.75]:
            print("paired frequency final",paired,f,"%.7f"%track(f,paired))
    assert sample(paired=False)<0 and sample()>12
    for sign in [-1,1]:
        for n in [4,8,16,32]:
            h = sample(440,440-sign*6.563025,frequency_hz=100.75,skew_us=100,
                       spacing_ms=5.005,weight=.5004,speed_urad_s=100.,
                       exposure_us=90.,nodes=n)
            print("signed finite exposure",sign,n,"%.10f"%(sign*h))
            assert sign*h>10
