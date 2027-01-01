"""Independent checks for the four-seed sign, gauge and timing diagnostics."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

import numpy as np

from analyze_delay import difference
from delayed import caps, launch
from dispersion import direct, symbol
from flat_delay import prediction, quadrature, scaled
from receiver import packet

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from gravity_computer.timing import flat_pump_xy, walsh_contrast


def check():
    # Validate masks against an independent scalar implementation.
    rng=np.random.default_rng(14)
    field=rng.normal(size=(16,37))
    for j in range(16):
        mask=f"{j:04b}"
        expected=[float(walsh_contrast(v.tolist(),mask)) for v in field.T]
        assert np.max(abs(difference(field,mask[::-1])-expected))<1e-14

    # Reconstruct the TT seeds from all physical velocity rows.
    u,axes,w,seeds,meta=launch(8,3,1.25,.01,0)
    psi=(1+u[4][w])**.25
    power=None
    for signs in product((1,-1),repeat=4):
        P=-.5*psi[...,None,None]**2*sum(a*b for a,b in zip(signs,seeds))
        rho=np.sum(P*P,axis=(-2,-1))
        if power is None:
            power=rho
        assert np.array_equal(rho,power)
        assert abs((rho*psi**-7).sum()/(16*np.pi*8**3)-meta["mass"])<1e-16
    # Recover both pump tensors directly, checking centers, orientation and scale.
    x,y,z=np.ix_(*(a[k] for a,k in zip(axes,w)))
    for c,seed in zip((-1.25,1.25),seeds[2:]):
        expected=6*packet(2*x,2*y,2*(z-c),1,0,0)
        assert abs(-.5*psi[...,None,None]**2*seed-expected).max()<2e-15

    grid=np.zeros((20,20,3,5))
    expected=np.zeros(4)
    for j in np.ndindex(*grid.shape[1:]):
        A=rng.normal(size=(3,3))
        g=A.T@A+np.eye(3)
        shift=rng.normal(size=3)/8
        lapse=rng.uniform(.8,1.4)
        k=(slice(None),)+j
        state=grid[k]
        state[0]=1+shift@g@shift-lapse*lapse
        state[1:4]=g@shift
        state[4:10]=(g-np.eye(3))[np.triu_indices(3)]
        q=lapse*np.sqrt(np.linalg.inv(g).diagonal())
        expected=np.maximum(expected,[q[0]-shift[0],q[0]+shift[0],q[2]-shift[2],q[2]+shift[2]])
    assert np.max(abs(caps(grid)-expected))<1e-14

    # Compare the special-time distance law with the full cap integral.
    for j in range(1,65):
        distance=Fraction(1,2)+Fraction(j,17)
        assert flat_pump_xy(distance)==scaled(distance,distance)
    ratio=flat_pump_xy(1.25)/flat_pump_xy(1.5)
    assert ratio==Fraction(26784,22375)
    # Matching the continuum value still leaves a mismatch on this grid.
    relative=float(ratio)*symbol(12,D=1.5)[11]/symbol(12,D=1.25)[9]
    assert abs(relative-.8889990767)<1e-8
    for D,num,den in ((1,-79,960),(1.25,-124,1875),(1.5,-179,3240)):
        assert scaled(D,D)==Fraction(num,den)
        for j in range(1,65):
            t=j/32
            assert abs(prediction(t,D)-quadrature(t,D))<1e-12
    assert np.max(abs(symbol(8)-direct()))<2e-14
    print("Sign order, constrained sources, cone speeds, exact pulse and discrete propagation passed.")


if __name__=="__main__":
    check()
