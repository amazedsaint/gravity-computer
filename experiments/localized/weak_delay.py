"""Measure propagation error in the full reduced solver at small amplitude."""
import json
import math
import sys

import numpy as np

from delayed import TIMES, launch
from evolution import FOLD, read
from flat_delay import origin
from focus import margins
from receiver import solver


def run(n,p):
    # The -D pump is negative and the +D pump positive.
    u,axes,w,seeds,meta=launch(n,p,1.25,0.,0)
    # Erase both data seeds in the actual measurement and re-solve the
    # constraints through launch(). The two pumps add in this channel.
    state=-seeds[2]+seeds[3]
    for i,j in zip(*np.triu_indices(3)):
        u[10+FOLD[i+1,j+1]][w]=state[...,i,j]
    evolve=solver(False)
    xy=[]
    for t0,t in zip([0]+TIMES,TIMES[:15]):
        steps=math.ceil(n*(t-t0)/.30)
        if evolve(u,*u.shape[1:],1/n,(t-t0)/steps,steps):
            raise RuntimeError("kernel failed")
        margins(u)
        k,x,_=read(u,axes,1/n,0.,1,fields=True,radius=.375)
        xy.append(float(origin(x,n,k[None])[0,0,1]/(2*p)))
    return dict(n=n,p=p,xy=xy,**meta)


if __name__=="__main__":
    print(json.dumps(run(int(sys.argv[1]),float(sys.argv[2])),allow_nan=False))
