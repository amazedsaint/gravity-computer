"""Exact steady boxes, direct optical dynamics and a hardware budget."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.resonator import budget, children


def certify():
    lo, hi, bias = Q('1.73205'), Q('1.73206'), Q('.01')
    assert lo*lo < 3 < hi*hi
    for magnitude in (1,3):
        r = lambda x: 2*x/(1+x*x)
        x = (magnitude-Q('.1'))/hi-bias, (magnitude+Q('.1'))/lo+bias
        assert x[0] > 0
        # r rises to one then falls. Both extrema occur at endpoints here.
        assert x[1] < 1 or x[0] > 1
        y = 2*min(map(r,x))/hi-bias, 2*max(map(r,x))/lo+bias
        assert y[0] > 0
        error = 1-min(map(r,y))+bias
        print("abs nominal sum", magnitude, "error <",
              (error.numerator*10**6//error.denominator+1), "millionths")
        assert error < Q('.02')


def replay():
    words = np.array(list(product((-1.,1.),repeat=4)))
    nand = lambda a,b: -1 if a==b==1 else 1
    target = np.array([[nand(a,b),nand(nand(a,b),l),nand(nand(a,b),r)]
                       for a,b,l,r in words])
    for t, tol in [(6.,1.e-8),(16.,1.e-8),(32.,1.e-8),(32.,1.e-10)]:
        outputs = np.array([children(*word,stop=t,tol=tol) for word in words])
        print("time", t, "tolerance", tol, "worst errors for parent and two children",
              *(f"{e:.6g}" for e in np.max(abs(outputs-target),axis=0)))
        if t==6:
            assert np.max(abs(outputs-target)) > .05
        if t==32:
            assert np.max(abs(outputs-target)) < 1.e-5
    for temp in [300.,4.,.001]:
        length, force, power, ratio, rms = budget(temp=temp)
        print(f"{temp:g} K, length {length:.7g} m, force {force:.7g} N, "
              f"pump {power:.7g} W, internal force ratio {ratio:.7g}, thermal RMS {rms:.7g}")


if __name__ == "__main__":
    certify()
    replay()
