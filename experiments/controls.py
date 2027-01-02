"""Force attribution. All eight-slot readouts are synthetic."""
from math import pi, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gravity_computer.controls import (pair, cross, signature, estimate, SWAP,
                                       DRIVE, WEIGHT, MATCH, interactions)
from gravity_computer.torsion import BIAS, K, UNIT, Line, local_command
from experiments.torsion_check import WORDS, run, expected


def line(weights):
    a,b,u,v = WORDS.T
    yes = np.ones_like(a)
    drive = np.where(np.column_stack([yes,u,a,a,b,v,yes]),.2,-.2)
    drive[:,3] = 0.
    cells = Line(np.zeros_like(drive),np.zeros_like(drive),drive,weights)
    cells.advance(24.,.25)
    reads, writes = [], []
    for sites in [[3],[2,4],[1,5]]:
        cells.drive[:,sites] = BIAS
        cells.advance(24.,.25)
        reads.append(cells.angle[:,sites].copy())
        cells.drive[:,sites] = local_command(reads[-1])
        cells.advance(24.,.25)
        writes.append(cells.angle[:,sites].copy())
    return np.hstack(reads), np.hstack(writes)


def main():
    print("Charge per sphere in pC. Pair match, sufficient all-site cap for 0.15 bias")
    print(f"{MATCH*1e12:.8f} {MATCH*1e12*sqrt(.15*BIAS*K/(12*UNIT)):.8f}")
    print("Case, min signed sample/B, wrong signs in direct and midpoint solvers")
    sign = np.where(expected(),1.,-1.)
    alternating = MATCH*(-1.)**np.arange(7)
    for label,g,q,fail in [('gravity',True,np.zeros(7),0),
                           ('off',False,np.zeros(7),36),
                           ('charge only',False,alternating,0),
                           ('charge cancels gravity',True,abs(alternating),36)]:
        x,_,y = run(gravity=g,charges=q)
        u,v = line(interactions(q,g))
        direct,mid = [np.count_nonzero(sign*z<=0) for z in (y,v)]
        print(label, f'{np.min(sign*x)/BIAS:.8f}',direct,mid)
        assert direct == mid == fail
        np.testing.assert_allclose(x,u,atol=3.e-10,rtol=0)
    print("Pitch m, vertical, transverse, heavy vertical, heavy transverse, swap odd, settled odd (pN m)")
    for pitch in [.2,.25,.3,.4]:
        def steady(phi,swap):
            return K*brentq(lambda r: K*r-cross(phi,swap,pitch,receiver=r),-.001,.001,xtol=1.e-17)
        settled = estimate([steady(.2*d,s) for d,s in zip(DRIVE,SWAP)])
        values = (pair(.2,pitch),pair(.2+pi/2,pitch),cross(.2,1,pitch),
                  cross(.2,-1,pitch),signature(.2,pitch),settled)
        print(pitch,*[f'{1e12*x:.7f}' for x in values])
    print("Equal gross masses. Ordinary and double odd at .2 rad (pN m)")
    print(f"{1e12*cross(.2,1,contrast=0):.7f} {1e12*signature(contrast=0):.7f}")
    print("Synthetic rejection of block offsets, linear slopes, global quadratic drift and drive leakage")
    t = np.arange(8.)
    nuisance = (62*DRIVE+11*t+2*t*t+SWAP*(24-7*t))*1.e-12
    for label,raw in [('nuisance',nuisance),
                      ('correlated false signal',nuisance+WEIGHT*signature()),
                      ('gravity plus nuisance',nuisance+np.array(
                          [cross(.2*d,s) for d,s in zip(DRIVE,SWAP)]))]:
        print(label,f'{estimate(raw)*1e12:.7f} pN m')
    print('1% torque goal, capacitance at 200 V, tilt for 2 kg at 1 um (pN m, fF/rad, nrad)')
    cap = abs(signature())*.01
    print(f'{cap*1e12:.7f} {2*cap*1e15/200**2:.7f} {cap*1e9/(2*9.81e-6):.7f}')


if __name__ == '__main__':
    main()
