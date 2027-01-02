"""Check tightness, lost quadrature and interference for independent ports."""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.action import budget,amplifier


def main():
    q2 = 2*F(24,25)**2
    assert q2==F(1152,625)>1 and q2-1==F(527,625)
    assert (q2-1)**2/(4*q2)>F(31,100)**2 and q2-1>F(91,100)**2
    print('squared gain for two disjoint slots at 4 percent',q2)
    print('copies error gain lineB phaseB line output real/imag phase output real/imag')
    for m in (2,4,8):
        for e in (0.,.04,.30):
            q,line,phase = budget(m,e)
            out = []
            for full,bound in enumerate((line,phase)):
                a,b = amplifier(m,e,phase=bool(full))
                s = np.block([[a+b,np.zeros_like(a)],[np.zeros_like(a),a-b]])
                n = len(a)
                j = np.block([[np.zeros_like(a),np.eye(n)],[-np.eye(n),np.zeros_like(a)]])
                assert np.max(abs(s.T@j@s-j))<1e-13
                assert abs(np.linalg.norm(b[:,0])-bound)<1e-13
                x,y = (a+b)[:m,0],(a-b)[:m,0]
                assert np.min(x)>=1-e-1e-13 and (not full or np.min(y)>=1-e-1e-13)
                out.extend((x[0],y[0]))
            print(m,e,*(f'{v:.8f}' for v in (q,line,phase,*out)))
    # Two matched filters looking into partially coincident modes.
    for mu in (0.,.8,.8432,1.):
        u = np.array([[1.,0.],[mu,np.sqrt(1-mu**2)]])
        z = u.sum(axis=0)
        response = u@(z/np.linalg.norm(z))
        assert abs(min(response)-np.sqrt((1+mu)/2))<1e-12
        print('overlap, best equal passive read',mu,f'{min(response):.8f}')


if __name__=='__main__':
    main()
