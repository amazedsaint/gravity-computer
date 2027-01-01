"""Selected opposite-output trials on grids resolving the weak reference pulse."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from adm_residual import residuals
from delayed import TIMES, launch
from evolution import FOLD, PORTS, read
from flat_delay import origin
from focus import margins
from receiver import factory, solver


def region(u, n, y=0., z=0., radius=.375):
    width = math.ceil(radius*n)+4
    mid = [m//2+round(offset*n) for m,offset in zip(u.shape[1:],(0.,y,z))]
    return residuals(u[(slice(None),)+tuple(slice(k-width,k+width) for k in mid)],
                     1/n, radius)


def run(folder,n,words):
    if n not in (8,12,16,20,24,28,32,36,40,48):
        raise ValueError("bad grid")
    p,eps,D = 3.,.01,1.25
    folder.mkdir(parents=True, exist_ok=True)
    base,axes,w,seeds,meta = launch(n,p,D,eps,0)
    evolve = solver(False)
    h = 1/n
    steps = [math.ceil((b-a)*n/.30) for a,b in zip([0]+TIMES,TIMES)]
    for word in words:
        if len(word)!=4 or set(word)-set("01"):
            raise ValueError("need a 4-bit word")
        if (folder/f"{word}.json").exists():
            raise FileExistsError(word)
        u = base.copy()
        bundle = sum((1-2*int(k))*s for k,s in zip(word,seeds))
        for i,j in zip(*np.triu_indices(3)):
            u[10+FOLD[i+1,j+1]][w] = bundle[...,i,j]
        del bundle
        row = dict(n=n,p=p,distance=D,eps=eps,word=word,**meta,steps=steps,
                   initial=region(u,n,z=D),measurements=[],ports=[])
        print(n,word,"started",flush=True)
        for a,b,count in zip([0]+TIMES,TIMES,steps):
            status = evolve(u,*u.shape[1:],h,(b-a)/count,count)
            if status:
                raise RuntimeError(f"solver failure {status} at {b}")
            space,time = margins(u)
            K,xyz,C = read(u,axes,h,0.,1.,fields=True,radius=.375)
            sample = dict(t=b,space=space,time=time,gauge=list(C),
                          xy=float(origin(xyz,n,K[None])[0,0,1]/(2*p)))
            if b in (1.,1.25,1.5,1.97):
                sample["center"] = region(u,n)
            row["measurements"].append(sample)
            print(n,word,b,round(sample["xy"],7),flush=True)
        fields=[]
        for y in PORTS:
            K,r,C=read(u,axes,h,y,eps,fields=True,radius=.5)
            x1,x2,x3=(r/.5).T
            T=factory(.00285,1,eps,-.00019665,0.,'none')(x1-1.5,x2,x3)[0]/.5
            scale=eps*np.linalg.norm(T)
            target=1 if word[:2]=="11" else -1
            row["ports"].append(dict(y=y,adm=region(u,n,y=y,radius=.5),gauge=list(C),
               relative_error=float(np.linalg.norm(K-target*eps*T)/scale),
               projection=float(np.sum(K*T)*eps/scale**2)))
            fields.append(K)
        np.savez(folder/f"{word}.npz",ports=np.asarray(fields),coords=r)
        (folder/f"{word}.json").write_text(json.dumps(row,allow_nan=False)+"\n")
        print(n,word,"complete",flush=True)
        del u


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("n",type=int)
    parser.add_argument("words",nargs="+")
    run(**vars(parser.parse_args()))
