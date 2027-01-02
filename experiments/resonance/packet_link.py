"""Window, oblique plane leakage, and two quadratures for a linear TT packet."""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.packet_link import B,D,C,HZ,K,L,R,T,overlap,feed,energy_unit
from gravity_computer.handoff import layout,TWISTS,PORTS


def certify():
    pi = F(22,7)
    b,d = F('.0007'),F('.0002')
    assert (float(b),float(d),C,HZ,L,R,T)==(B,D,299792458,900,3e10,50,16)
    # Direction rotation < .000701 in chord, including the frequency variation.
    assert (1-d)**2-b*b>F('.999')**2
    assert 2*b*b/((1-d)*(1-d+F('.999')))<F('.000701')**2
    assert b*b+d*d+(d+b*b/F('1.998'))**2<F('.0008')**2
    # Tails of the separated unit test function, in squared norm.
    px = F(22*3840**2,10*50**10)
    pt = pi/(3*16**3*(1-(pi/32)**2)**2)
    assert px+pt<F('.0162')**2
    phase = 2*pi*900*int(L)*b*b/(C*F('1.998'))
    assert phase<F('.139')
    # E[u^2]=1/78 for density 11(1-u)^10.
    loss = F('.000001')+phase**2/156
    assert 2*loss < F('.0159')**2
    low = 1-loss-px-pt-F('.0162')*F('.0159')
    assert low>F('.9993')
    frames,_ = layout(TWISTS)
    n = [f[:,2] for f in frames]
    for p in PORTS:
        cosines = [abs(v@n[p]) for j,v in enumerate(n) if j!=p]
        assert min(cosines)>=F(7,25) and max(cosines)<=F(423,425)
        assert 1-max(cosines)**2>F('.096')**2
        weight = sum(1/(c-F('.000701')) for c in cosines)
        assert weight<F('37.32') and 198*px*weight<F('.00157')**2
        print('port',p,'sum inverse Jacobian upper %.8f'%weight)
    assert 2*F('.00157')+F('1e-12')<F('.0032')
    lower = F('.652702')*F('.9993')-F('.0032')
    upper = F('.707298')+F('.0032')
    assert lower>F('.649') and upper<F('.711')
    far = 22*(1+d)/(2*F('3.14')*900*10**13*b*b/(2*C))
    assert far<F('.477') and (far+F('.0162'))*F('.707298')+F('.0032')<F('.353')
    print('real overlap > 0.9993, leakage < 0.0032, magnitude bounds',float(lower),float(upper))
    print('far control: child magnitude < 0.353')


def screen():
    # Direct rotation of a complex spin tensor independently of the scalar kernel.
    for az in np.arange(11)*2*np.pi/11:
        for theta in np.linspace(0,.000701,9):
            axis = np.array([-np.sin(az),np.cos(az),0.])
            m = np.array([1.,1j,0.])/np.sqrt(2)
            rotated = np.cos(theta)*m+np.sin(theta)*np.cross(axis,m)+(1-np.cos(theta))*axis*(axis@m)
            assert abs(np.vdot(m,rotated)**2-((1+np.cos(theta))/2)**2)<2e-15
            assert abs((m@rotated)**2)<1e-12


if __name__=='__main__':
    certify()
    screen()
    print('radius m, half duration s, flight s',R/(K*B),T/(2*np.pi*HZ*D),L/C)
    assert (1-D)**2-B*B>.999 and (1+D)**2<1.001
    print('energy coefficient J at scale 1e-21 %.8g'%energy_unit())
    print('earliest central collection after flight with immediate relays s %.6f'%
          (L/C+T/(2*np.pi*HZ*D)+R/(K*B*C)))
    for label,kw in [('nominal',{}),('far',dict(length=1e13)),('small',dict(radius=3.)),
                     ('short',dict(time=2.)),('clock',dict(delay=.0001))]:
        last = None
        for n in (24,48,96):
            z = overlap(n=n,**kw)
            alt = overlap(n=n,method='spectrum',**kw)
            change = abs(z-last) if last is not None else 0.
            print('%s %d %.9f %+.9f %.9f %.3g %.3g'%(label,n,z.real,z.imag,abs(z),abs(z-alt),change))
            last = z
        assert abs(z-alt)<1e-11 and change<1e-9
        for x in (.646,.68,.714):
            inputs,out = feed(x,**kw)
            ok = bool(np.all(abs(abs(inputs)-.68)<=.034) and np.all(abs(abs(out)-.68)<=.034))
            assert ok==(label in ('nominal','clock'))
            print('seed %.3f inputs and outputs'%x,*('%.8f'%a for a in abs(np.r_[inputs,out.ravel()])))
