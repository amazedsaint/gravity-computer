"""DOP853 check of simultaneous errors, including unequal damping ratios."""
from itertools import product
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erf

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from experiments.torsion_check import WORDS, expected, TRUE, BIAS, K, torque


def replay(ratio):
    a,b,u,v = WORDS.T
    t = np.ones(len(a),bool)
    command = np.tile(TRUE*np.where(np.column_stack((t,u,a,t,b,v,t)),1.,-1.),(16,1,1))
    shape = (2,*command.shape)
    x = np.zeros(shape)
    def f(t,y):
        angles,velocity = y.reshape(shape)
        return np.stack((velocity,command-angles-2*ratio*velocity+torque(angles)/K)).ravel()
    def evolve():
        result=solve_ivp(f,(0.,34.),x.ravel(),method="DOP853",rtol=2.e-9,atol=1.e-14)
        assert result.success
        x[:]=result.y[:,-1].reshape(shape)
    evolve()
    goals = np.where(expected(),1.,-1.)
    e = np.array(list(product([1.,-1.],repeat=4)))[:,:,None,None]
    worst=1e6; maxerror=0.; wrong=0
    for sites,cols in [([3],[0]),([2,4],[1,2]),([1,5],[3,4])]:
        target=goals[:,cols]
        sense,read,offset,drive=np.moveaxis(e,1,0)*target
        command[...,sites]=BIAS*(1+.15*sense)
        evolve()
        sample=x[0][...,sites]+BIAS*.04*read
        worst=min(worst,np.min(sample*target/BIAS))
        contrast=erf(1000.*np.sqrt(2)*np.tan(2*sample))
        command[...,sites]=.2*np.tanh(500*contrast+.1*offset)+.00025*drive
        evolve()
        maxerror=max(maxerror,np.max(abs(x[0][...,sites]-.2*target)))
        wrong+=np.sum(x[0][...,sites]*target<0)
    print(ratio, f'{worst:.9g}', f'{maxerror:.9g}', wrong)
    return worst, maxerror, wrong


if __name__ == '__main__':
    print('DOP853, 1280 writes, phase 34. Ratio, min signed sample / B, max error rad, wrong')
    for ratio in (.96, 1.04, 2., np.array([.96,1.04,.96,1.04,.96,1.04,.96])):
        sample, error, wrong = replay(ratio)
        if np.all(ratio == 2.):
            assert wrong == 320 and sample < -3.
        else:
            assert sample > .44 and error < .00076 and not wrong
