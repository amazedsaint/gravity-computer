"""Vacuum sign interventions on four disjoint seeds. See docs/Delayed.md."""
import argparse
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from constraints import newton
from evolution import FOLD, PORTS, box, derivative, potential, read
from focus import margins, expansions
from receiver import factory, packet, solver


TIMES = [i/8 for i in range(1,16)] + [1.97]


def launch(n, p, distance, eps, margin):
    h = 1/n
    shape = tuple((side+2*margin)*n for side in (6,9,6))
    axes = tuple((np.arange(m)+.5-m/2)*h for m in shape)
    w = box(axes,(0,0,0),(2.5,1.,2.))
    x,y,z = np.ix_(*(a[j] for a,j in zip(axes,w)))
    bits = factory(.00285,1,eps,-.00019665,0.,'none')
    seeds = [eps*t for t in bits(x,y,z)]
    for center in (-distance,distance):
        seeds.append(2*p*packet(2*x,2*y,2*(z-center),1,0,0))
    powers = [np.sum(a*a,axis=(-2,-1)) for a in seeds]
    if (sum(v>0 for v in powers)>1).any():
        raise ArithmeticError("intersecting supports")
    power = sum(powers)
    green = newton(power.shape,h)
    psi = np.ones_like(power)
    for _ in range(120):
        source = power*psi**-7
        shift = green(source)
        change = 1+shift-psi
        residual = abs(change).max()
        if residual < 3e-15:
            break
        psi += .7*change
    else:
        raise ArithmeticError("initial constraint failed")
    v = potential(source,w,shape,h)
    if np.max(abs(v[w]-shift)) > 2e-14 or psi.min()<1:
        raise ArithmeticError("invalid constraint extension")
    lap = sum(-np.roll(v,2,j)+16*np.roll(v,1,j)-30*v+
              16*np.roll(v,-1,j)-np.roll(v,-2,j) for j in range(3))/(12*h*h)
    meta = dict(mass=source.sum()*h**3/(16*np.pi), residual=residual,
                initial_H=abs(8*lap[w]+source).max()/source.max(),
                center_psi=1+v[tuple(m//2 for m in shape)])
    metric = v*(4+v*(6+v*(4+v)))
    u = np.zeros((20,)+shape)
    for k in (4,7,9):
        u[k]=metric
    core = tuple(slice(2,m-2) for m in shape)
    for i in range(3):
        u[11+i][core] = -.5*derivative(metric,core,i,h)/(1+metric[core])
    scale = -2/np.sqrt(1+metric[w])
    return u, axes, w, [scale[...,None,None]*seed for seed in seeds], meta


def caps(u):
    """Directional ADM speed maxima over the sampled box, in memory-bounded blocks."""
    limits = np.zeros(4)
    for j in range(0,u.shape[1],16):
        block=u[:,j:j+16]
        a,b,c,d,e,f = block[4:10]
        a,d,f = 1+a,1+d,1+f
        xx,xy,xz = d*f-e*e,c*e-b*f,b*e-c*d
        yy,yz,zz = a*f-c*c,b*c-a*e,a*d-b*b
        det = a*xx+b*xy+c*xz
        x,y,z = block[1:4]
        sx = (xx*x+xy*y+xz*z)/det
        sz = (xz*x+yz*y+zz*z)/det
        lapse2 = 1-block[0]+x*sx+z*sz+y*(xy*x+yy*y+yz*z)/det
        cx,cz = np.sqrt(lapse2*xx/det),np.sqrt(lapse2*zz/det)
        limits = np.maximum(limits,[(cx-sx).max(),(cx+sx).max(),
                                    (cz-sz).max(),(cz+sz).max()])
    return limits.tolist()


def crop(u,n,center=0.):
    return u[(slice(None),)+tuple(slice(m//2+round(delta*n)-n,m//2+round(delta*n)+n)
                                  for m,delta in zip(u.shape[1:],(0,0,center)))]


def run(path,n,p,distance=1.25,eps=.01,margin=0,cfl=.30):
    if (n not in (8,12,16,20,24,28,32) or distance not in (1,1.25,1.5)
            or not 0<=p<=10 or not 0<eps<=.01 or margin not in (0,1)
            or not 0<cfl<=.32):
        raise ValueError("invalid launch")
    path.mkdir(parents=True, exist_ok=False)
    base,axes,w,seeds,meta = launch(n,p,distance,eps,margin)
    h=1/n
    evolve=solver(False)
    config=dict(n=n,p=p,distance=distance,eps=eps,margin=margin,cfl=cfl)
    steps = [math.ceil((b-a)*n/cfl) for a,b in zip([0]+TIMES,TIMES)]
    result=dict(config=config,**meta,steps=steps,rows={},times=[0]+TIMES)
    for idx,signs in enumerate(product((1,-1),repeat=4 if p else 2)):
        key = f"{idx:0{len(signs)}b}"
        state = base.copy()
        bundle = sum(a*seed for a,seed in zip(signs,seeds))
        for i,j in zip(*np.triu_indices(3)):
            state[10+FOLD[i+1,j+1]][w]=bundle[...,i,j]
        series=[]
        fields=[]
        for k,t in enumerate(result["times"]):
            if k:
                dt=(t-result["times"][k-1])/steps[k-1]
                status=evolve(state,*state.shape[1:],h,dt,steps[k-1])
                if status:
                    raise RuntimeError(f"solver error {status} for {key} at {t}")
            spatial,time=margins(state)
            K,xyz,gauge=read(state,axes,h,0,1,fields=True,radius=.375)
            fields.append(K)
            diag=dict(space=spatial,time=time,C=list(gauge))
            if idx==0:
                diag["caps"]=caps(state)
                diag["sphere"]=expansions(crop(state,n),h,(.375,),12)[0]
                if k in (0,4,8,10,12,14,16):
                    for j,z in enumerate((0.,-distance,distance)):
                        np.save(path/f"geometry-{k}-{j}.npy",crop(state,n,z))
            series.append(diag)
        result["rows"][key]=series
        ports=[]
        gauges=[]
        for y in PORTS:
            v,r,g=read(state,axes,h,y,eps,fields=True,radius=.5)
            ports.append(v)
            gauges.append(g)
        np.savez(path/f"{key}.npz",central=np.asarray(fields),xyz=xyz,
                 ports=np.asarray(ports),coords=r,gauge=gauges)
        print(key,n,p,round(float(max(v["C"][1] for v in series)),6),flush=True)
    (path/"run.json").write_text(json.dumps(result,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path",type=Path)
    parser.add_argument("n",type=int)
    parser.add_argument("p",type=float)
    parser.add_argument("--distance",type=float,default=1.25)
    parser.add_argument("--margin",type=int,default=0)
    parser.add_argument("--eps",type=float,default=.01)
    parser.add_argument("--cfl",type=float,default=.30)
    run(**vars(parser.parse_args()))
