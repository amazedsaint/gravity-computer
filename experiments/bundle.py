"""Retuned source. Rational delay and free-arm certificates plus controls."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from experiments.resonance.emission import root, logs
from gravity_computer.bundle import PHASE, RADII, JOULES, disturbance, ports
from gravity_computer.recoil import KAPPA, GAIN
from gravity_computer.emission import SCALE
from experiments.radar import direct


def calibration(b):
    vals = []
    w = 864-b
    for r,t in product(root(840**2+b*b),repeat=2):
        for l in logs(b*(r+b)/840):
            vals.append(-l-(w-t)/b-(840-b)*(w*w-t*t)/(4*t**3))
    return min(vals),max(vals)


def certify():
    phase = Q(str(PHASE))
    count = Q('2.1')
    for x,y,z in product(*(calibration(Q(str(b))) for b in RADII)):
        assert Q('16.61379785') < z-x < Q('16.61379787')
        for pi in (Q('3.14159265358'), Q('3.14159265360')):
            assert abs((y-x)*phase-2*pi/3)<Q('1e-8')
            assert abs((z-x)*phase-4*pi/3)<Q('1e-8')
    r,eta,ds = Q('.31'),Q('1e-7'),Q('.0001')
    series = r**12/(1-r**12)+eta*r/(1-r)
    delay = (24*series+ds/(1-r)+r/1680+4*r/1680**2+4*r/840**2
             +(r*42000+841*523)/(4*840**3)+3*841*42000*r/(4*840**4))
    assert 2*865*ds+2*841*r<523
    assert (864+ds)**2-840**2<42000
    assert delay<Q('.0007') and count*(phase*delay+Q('1e-8'))<Q('.0004')
    wrong = (Q('.817')*Q('2.095')*Q('.1')+Q('.0004'))**2
    assert wrong<Q('.030')
    # Smooth radar response and absolute deviations from the axial calculation.
    a,b = 840,860
    t = 3900
    assert 954 < 1/KAPPA < 955 and GAIN*PHASE/SCALE < .121
    assert 24+Q('4.06')*Q('954.27')+ds<t and 1/KAPPA < 954.27
    axial = Q(t*(t+2*a),4*a**3)
    for distance in (860,2540):
        x = Q(t-860,distance)
        axial += (x-1)**2*(x+1)/(8*distance*(x+2))
    d = Q('.32')
    smooth = (32*13+1)*d**2/a**3
    smooth += 8*(32*d**2*11/b**3+(d**2/b**3+Q('.02')/b**2)/2)
    assert smooth<Q('1e-6')
    kick = 10000*(Q(t,29**12-1)+(t*eta+ds)/840)
    total = count*Q('.121')*(axial+smooth+kick)
    assert total < Q('.0041')
    print('Rational caps on delay, wrong power, axial, smooth error, kick per g, full detuning')
    print(*(f'{float(v):.11g}' for v in (delay,wrong,axial,smooth,kick,total)))


def main():
    certify()
    print('Energy per beam direction (J), retuned middle path (m)',f'{JOULES:.9g}',RADII[1])
    print('Nominal count, three ideal port powers')
    for v in (0.,.1,.95,1.,1.05,1.9,2.,2.1):
        values = ports(v)
        print(v,*[f'{x:.10g}' for x in values])
        assert values[round(v)]>.970
    print('Lag, 12 copies, 6 copies, 12 copies plus one part per million in a pair')
    for lag in (.94,1.,1.06,2.,3.,4.,4.06):
        values = (disturbance(lag),disturbance(lag,copies=6),
                  disturbance(lag,imbalance=1.e-6))
        print(lag,*(f'{v:.10g}' for v in values))
        assert abs(values[0]) < .0041
    assert disturbance(4.06,imbalance=1.e-6)>.005
    print('Max direct force and light-path integration discrepancy at each order')
    for order in (24,48,96):
        differences = []
        for lag,r,copies in product((1.,2.,3.,4.06),(.29,.31),(6,12)):
            raw = direct(14+lag/KAPPA,850.,orientation=.23,n=order,radius=r,copies=copies)
            sdk = disturbance(lag,orientation=.23,radius=r,copies=copies)
            differences.append(abs(sdk-2.1*raw*PHASE/SCALE))
        print(order, f'{max(differences):.5g}')
        assert max(differences)<1.e-8
    print('Largest sampled absolute detuning over orientation, radius, lag and pulse endpoints')
    values = [abs(disturbance(lag,radius=r,orientation=u,offset=s))
              for u,r,s,lag in product(np.linspace(0,np.pi/6,13),(.29,.30,.31),
                                        (-.0001,.0001),(.94,1.06,1.94,2.06,2.94,3.06,3.94,4.06))]
    print(len(values),f'{max(values):.10g}')
    assert max(values)<.0041


if __name__ == '__main__':
    main()
