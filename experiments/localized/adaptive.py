"""Two-level harmonic evolution of a loaded R pump. See docs/Adaptive.md."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from evolution import SIGNS, load_row, middle, prolong, read
from focus import margins, expansions
from loaded import launch
from receiver import solver


def initial(data, a, b):
    v, w, left, right, aux, meta = data
    u = np.empty((20,)+v.shape)
    load_row(u, v, w, left+a*aux, right, a, b, 1, 1/meta["n"])
    return u


def size(parent, n):
    """Box the central strong field, retaining a physical buffer on all faces."""
    m = parent.shape[-1]
    box = (n,)*3  # half-width one on the parent
    signal = np.max(abs(parent[middle(parent.shape[1:], box)][14:]), axis=0)
    tags = np.where(signal >= .08*signal.max())
    extent = max(np.max(abs(2*i+1-n)) for i in tags)+1
    wanted = 4*math.ceil(max(n+2, extent+.8*n)/2)
    return min(2*m-16, wanted)


def resize(fine, parent, m):
    new = (m,)*3
    old = fine.shape[1:]
    if m <= min(old):
        return np.ascontiguousarray(fine[middle(old, new)])
    out = prolong(parent, new)
    keep = tuple(min(s-4, m) for s in old)
    out[middle(new, keep)] = fine[middle(old, keep)]
    return out


def speeds(u):
    """Pointwise ADM cone extrema along x, maximized ONLY over given samples."""
    a,b,c,d,e,f = u[4:10]
    a, d, f = 1+a, 1+d, 1+f
    xx,xy,xz = d*f-e*e, c*e-b*f, b*e-c*d
    yy,yz,zz = a*f-c*c, b*c-a*e, a*d-b*b
    det = a*xx+b*xy+c*xz
    x,y,z = u[1:4]
    shift = (xx*x+xy*y+xz*z)/det
    lapse2 = 1-u[0]+(xx*x*x+yy*y*y+zz*z*z+2*(xy*x*y+xz*x*z+yz*y*z))/det
    limit = np.sqrt(lapse2*xx/det)
    return np.array([(limit-shift).max(), (limit+shift).max()])


def measure(fine, parent, h, t):
    interior = fine[:,2:-2,2:-2,2:-2]
    space, time = map(min, zip(margins(interior), margins(parent)))
    caps = np.maximum(speeds(interior), speeds(parent))
    m = fine.shape[-1]
    axes = ((np.arange(m)+.5-m/2)*h,)*3
    gauge = read(fine, axes, h, 0., 1, fields=True, radius=.625)[2]
    sphere = expansions(interior,h,(.375,),rings=24)[0]
    return dict(t=t, m=m, space=space, time=time, harmonic=list(gauge),
                sphere=sphere, speeds=caps.tolist())


def run(n, p, path, rows=1, intervals=4, cfl=.24, fixed=False, eps=.01, cadence=16):
    if (cadence not in (16,32,64) or eps not in (0,.01) or n not in (16,24,32,40,48,56,64) or p <= 0 or rows not in (1,4)
            or not 0 < cfl <= .32 or intervals < 1):
        raise ValueError("invalid experiment")
    path.mkdir(parents=True, exist_ok=True)
    evolve = solver(True)
    h = 1/n
    coarse = launch(n//2,p,eps,side=4)
    data = launch(n,p,eps)
    steps = math.ceil(n/(cadence*cfl))
    schedule = []
    result = dict(data[-1], parent=coarse[-1], steps=steps, cfl=cfl,
                  fixed=fixed, cadence=cadence, intervals=intervals, schedule=schedule, rows={})
    for i,(a,b) in enumerate(SIGNS[:rows]):
        row = f"{i:02b}"
        parent = initial(coarse, a, b)
        fine = initial(data, a, b)
        samples = []
        record = result["rows"][row] = dict(samples=samples)
        for j in range(intervals+1):
            try:
                if j:
                    status = evolve(fine,*fine.shape[1:],h,1/(cadence*steps),steps,
                                    parent,*parent.shape[1:])
                    if status:
                        raise RuntimeError(f"kernel returned {status}")
                else:
                    fine = resize(fine, parent, 3*n)
                sample = measure(fine,parent,h,j/cadence)
                samples.append(sample)
                crop = middle(fine.shape[1:],(7*n//4,)*3)
                np.save(path/f"{row}-{j}.npy",fine[crop])
                if j == intervals:
                    break
                if j == len(schedule):
                    if i:
                        record.update(stop=(j+1)/cadence,reason="reference mesh stopped")
                        break
                    schedule.append(3*n if fixed else size(parent,n))
                fine = resize(fine,parent,schedule[j])
            except (ArithmeticError,np.linalg.LinAlgError) as exc:
                record.update(stop=j/cadence,reason=str(exc))
                break
        print(row, schedule, len(samples), record.get("reason","ok"),flush=True)
    (path/"run.json").write_text(json.dumps(result,allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n",type=int)
    parser.add_argument("p",type=int)
    parser.add_argument("path",type=Path)
    parser.add_argument("--rows",type=int,default=1)
    parser.add_argument("--intervals",type=int,default=4)
    parser.add_argument("--cfl",type=float,default=.24)
    parser.add_argument("--eps",type=float,default=.01)
    parser.add_argument("--cadence",type=int,default=16)
    parser.add_argument("--fixed",action="store_true")
    run(**vars(parser.parse_args()))
