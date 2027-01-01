"""Early trapped-sphere diagnostic with both data seeds present. No gate readout."""
import argparse
import json
import math

import numpy as np

from constraints import newton
from evolution import load_row, potential, read, SIGNS
from focus import margins, expansions
from receiver import factory, packet, solver


def launch(n, p, eps=.01, side=3):
    h = 1/n
    axes = tuple((np.arange(m)+.5-m/2)*h for m in (5*n,2*n,2*n))
    x,y,z = np.ix_(*axes)
    bits = factory(.00285,1,eps,-.00019665,0.,'none')
    left,right = (eps*a for a in bits(x,y,z))
    aux = 2*p*packet(2*x,2*y,2*z,0,1,0)
    assert not np.any(left*right) and not np.any((left+right)*aux)
    power = np.sum((left+right+aux)**2,axis=(-2,-1))
    green = newton(power.shape,h)
    # Damped solve on the complete source box. Every sign row has the same source.
    psi = np.full_like(power,1+green(power).max()**.125)
    for _ in range(240):
        source = power*psi**-7
        change = 1 + green(source) - psi
        residual = np.max(abs(change))
        if residual < 2e-12:
            break
        psi += .22*change
    else:
        raise ArithmeticError("elliptic solve unresolved")
    shape = (6*n,side*n,side*n)
    w = tuple(slice((m-k)//2,(m+k)//2) for m,k in zip(shape,power.shape))
    v = potential(source,w,shape,h)
    if np.max(abs(1+v[w]-psi)) > 3e-12 or psi.min() < 1:
        raise ArithmeticError("invalid potential")
    lap = sum(-np.roll(v,2,j)+16*np.roll(v,1,j)-30*v+
              16*np.roll(v,-1,j)-np.roll(v,-2,j) for j in range(3))/(12*h*h)
    meta = dict(n=n,p=p,eps=eps,mass=source.sum()*h**3/(16*np.pi),
                initial_H=np.max(abs(8*lap[w]+source))/source.max(),residual=residual)
    return v*(4+v*(6+v*(4+v))), w, left,right,aux,meta


def run(n,p):
    metric,w,left,right,aux,result = launch(n,p)
    shape = metric.shape
    u = np.empty((20,)+shape)
    h = 1/n
    axes = tuple((np.arange(m)+.5-m/2)*h for m in shape)
    evolve = solver(False)
    steps = math.ceil(.25*n/.24)
    result.update(steps=steps,status="unresolved",rows={})
    for i,(a,b) in enumerate(SIGNS):
        load_row(u,metric,w,left+a*aux,right,a,b,1,h)
        status = evolve(u,*shape,h,.25/steps,steps)
        if status:
            raise RuntimeError(f"kernel returned {status} on row {i:02b}")
        try:
            space,time = margins(u)
            gauge = read(u,axes,h,0.,1,fields=True)[2]
            values = dict(space=space,time=time,harmonic=list(gauge),
                          spheres=expansions(u,h,rings=24))
        except (ArithmeticError,np.linalg.LinAlgError) as exc:
            values = dict(reason=str(exc))
        result["rows"][format(i,"02b")] = values
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n",type=int,choices=[16,24,32],required=True)
    parser.add_argument("--pump",type=float,default=2500)
    args = parser.parse_args()
    print(json.dumps(run(args.n,args.pump),allow_nan=False))
