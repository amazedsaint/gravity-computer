"""Absolute kernel bounds and extremal error tests for torsion balances."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gravity_computer.torsion import Line, BIAS, LEVEL, local_command
from experiments.torsion_check import WORDS, expected


def bounds():
    def exp_lower(x):
        return sum(x**i/factorial(i) for i in range(48))

    z, upper = Q('.96'), Q('1.04')
    assert (upper-Q('.75'))**2 > upper**2-1
    b = Q('.28')
    assert b*b == 1-z*z
    q = 1/exp_lower(Q('3.14')*z/b)
    mass = Q('1.00005')
    assert (1+q)/(1-q) < mass

    def tail(t):
        rate = Q('.75')
        return (1+t*rate)/(rate**2*exp_lower(t*rate))

    unit = Q('6.67430e-11')/Q('.2')/Q('1e-5')
    bias = Q('.185')*unit
    assert mass*(Q('.20025')+12*unit) < Q('.201')
    assert Q('.201')*tail(17)+mass*(12*unit+Q('1.15')*bias) < Q('.0005')
    history = (12/Q('.185')+2)*tail(17)+Q('.202')*tail(34)/bias
    assert history < Q('.006')
    sample = 1-mass*Q('.500')-Q('.04')-history
    write = mass*(Q('.00035')+12*unit)+Q('.41')*tail(34)
    assert sample > Q('.44') and write < Q('.00076')
    print('Ratio [0.96,1.04], phase >= 34. Rational bounds displayed as decimals')
    print('Mass cap, tail caps at 17 and 34',float(mass),float(tail(17)),float(tail(34)))
    print('Sample lower bound in B, write upper bound in rad',float(sample),float(write))


def stress(z, duration, step=.5):
    # Error directions relative to desired signs are test disturbances only.
    # Vectorize over 16 words and 16 combinations of four error directions.
    ds,dr,do,dw = (np.array(list(product([-1.,1.],repeat=4))).T[:,:,None,None])
    a,b,u,v = WORDS.T
    ones = np.ones(len(a),bool)
    start = np.column_stack((ones,u,a,ones,b,v,ones))
    net = Line.prepare(np.tile(start,(16,1,1)),step=step,damping=z,duration=duration)
    truth = np.where(expected(),1.,-1.)
    minimum, largest, wrong = np.inf, 0., 0
    for sites,target in [([3],truth[:,:1]),([2,4],truth[:,1:3]),([1,5],truth[:,3:])]:
        net.drive[...,sites] = BIAS*(1+.15*ds*target)
        net.advance(duration,step)
        raw = net.angle[...,sites]
        read_error = dr*.04*BIAS*target
        minimum = min(minimum, np.min((raw+read_error)*target/BIAS))
        net.drive[...,sites] = local_command(raw,read_error,do*.1*target)+dw*.00025*target
        net.advance(duration,step)
        largest = max(largest,np.max(np.abs(net.angle[...,sites]-target*LEVEL)))
        wrong += np.count_nonzero(net.angle[...,sites]*target<=0)
    return minimum, largest, wrong


if __name__ == '__main__':
    bounds()
    print('1280 writes per row. Ratio, phase time, step, min signed sample / B, max error rad, wrong')
    for z,t in [(1.,24),(.96,34),(1.04,34),(1.04,24),(2.,34)]:
        coarse = None
        for step in (.5,.25):
            sample, write, wrong = stress(z,t,step)
            print(z,t,step,f'{sample:.9g}',f'{write:.9g}',wrong)
            if coarse is not None:
                assert abs(sample-coarse[0]) < 1.e-4 and wrong == coarse[2]
            coarse = sample,write,wrong
            if (z==1. or t>=34) and .96<=z<=1.04:
                assert sample>.44 and write<.00076 and not wrong
            if z==2.:
                assert wrong == 320
