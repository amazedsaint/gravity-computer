"""Two independently phase-coded compact TT inputs. Each row is a separate solve."""
import argparse
import csv
import ctypes as ct
import math
import os
from pathlib import Path
import sys

import numpy as np
from constraints import tt
from evolution import initial, load_row, read, SIGNS, PORTS


def packet(x, y, z, d, r, bias):
    out = tt(x, y, z, (0,0,1))*bias
    if d:
        out += d/math.sqrt(3)*(tt(x,y,z,(1,0,0))-tt(x,y,z,(0,1,0)))
    if r:
        out += r/math.sqrt(3)*(tt(x,y,z,(0,1,-1))-tt(x,y,z,(0,1,1)))
    return out


def factory(theta, ratio, eps, eta, error, remove, sx=1., sy=1.):
    c, s = math.cos(theta), math.sin(theta)
    def packets(x,y,z,tilt=False):
        # Both weak z terms are signed with their own data bit, before launch.
        left = packet(x+1.5,y,z,c,s,eps*eta+error)
        right = packet(x-1.5,y,z,-ratio*s,ratio*c,eps*eta-error)
        if remove=="left":
            left *= 0
        if remove=="right":
            right *= 0
        return sx*left, sy*right
    return packets


def solver(nested):
    lib=ct.CDLL(str((Path(os.getenv("SOLVER_DIR","."))/"harmonic.so").resolve()))
    fn=lib.evolve_nested if nested else lib.evolve
    grid=[np.ctypeslib.ndpointer(np.float64,ndim=4,flags="C_CONTIGUOUS"),ct.c_int,ct.c_int,ct.c_int]
    fn.argtypes=grid+[ct.c_double,ct.c_double,ct.c_int]+(grid if nested else [])
    fn.restype=ct.c_int
    return fn


def run(args):
    evolve=solver(args.nested)
    n=args.n
    h=1/n
    dims=tuple(2*math.ceil((L+args.margin)*n) for L in (4,5,4))
    if args.nested:
        dims=tuple(m+(-m)%4 for m in dims)
    def points(shape,spacing):
        return tuple((np.arange(m)+.5-m/2)*spacing for m in shape)
    axes=points(dims,h)
    eps=args.eps
    gen=factory(args.theta,args.ratio,eps,args.eta,args.error,args.remove,args.sx,args.sy)
    meta={}
    fine=initial(axes,h,eps,False,gen,meta)
    u=np.empty((20,)+dims)
    extra=()
    if args.nested:
        dims2=tuple(m//2+8 for m in dims)
        parent=initial(points(dims2,2*h),2*h,eps,False,gen,{})
        v=np.empty((20,)+dims2)
        extra=(v,*dims2)
    writer=None
    for j,(a,b) in enumerate(SIGNS):
        if args.remove=="left" and a<0 or args.remove=="right" and b<0:
            continue
        load_row(u,*fine,a,b,eps,h)
        if args.nested:
            load_row(v,*parent,a,b,eps,2*h)
        last=0.
        for t in args.times:
            steps=math.ceil((t-last)*n/args.cfl)
            dt=(t-last)/steps
            status=evolve(u,*dims,h,dt,steps,*extra)
            if status or not np.isfinite(u).all():
                raise RuntimeError(f"solver failure {status}")
            last=t
            target=eps*(1 if j==3 else -1)
            for center in PORTS:
                signals,gauge=read(u,axes,h,center,target,args.widths,True)
                for width,(p,err,rms) in zip(args.widths,signals):
                    sample=dict(case=args.name,n=n,eps=eps,eta=args.eta,theta=args.theta,
                                ratio=args.ratio,error=args.error,remove=args.remove,
                                outer=args.margin,nested=int(args.nested),t=t,steps=steps,
                                dt=dt,**meta,row=f"{j:02b}",y=center,width=width,
                                p=p,rms=rms,defect=err,C_rms=gauge[0],C_rel=gauge[1])
                    if args.sx!=1 or args.sy!=1:
                        sample.update(sx=args.sx,sy=args.sy)
                    if writer is None:
                        writer=csv.DictWriter(sys.stdout,fieldnames=list(sample),lineterminator="\n")
                        writer.writeheader()
                    writer.writerow({k:(f"{v:.14g}" if isinstance(v,float) else v)
                                     for k,v in sample.items()})
            sys.stdout.flush()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("name")
    p.add_argument("--n",type=int,default=8)
    p.add_argument("--eps",type=float,default=.01)
    p.add_argument("--eta",type=float,default=-.0002)
    p.add_argument("--error",type=float,default=0.)
    p.add_argument("--sx",type=float,default=1.)
    p.add_argument("--sy",type=float,default=1.)
    p.add_argument("--ratio",type=float,default=1.)
    p.add_argument("--theta",type=float,default=0.)
    p.add_argument("--times",type=float,nargs="+",default=[1.97])
    p.add_argument("--widths",type=float,nargs="+",default=[1.,.75,.5])
    p.add_argument("--cfl",type=float,default=.32)
    p.add_argument("--margin",type=float,default=0.)
    p.add_argument("--nested",action="store_true")
    p.add_argument("--remove",choices=["left","right","none"],default="none")
    cfg=p.parse_args()
    if not (cfg.n>=4 and cfg.eps>0 and 0<cfg.cfl<=.4 and cfg.ratio>0 and
            all(0<x<=1 for x in cfg.widths) and cfg.margin>=0 and
            all(x>y for x,y in zip(cfg.times,[0.]+cfg.times))):
        p.error("positive increasing times, widths in (0,1], CFL in (0,.4] and n>=4 required")
    run(cfg)
