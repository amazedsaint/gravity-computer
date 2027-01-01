"""Preserve the port geometry and one fixed joint receiver in small measurements."""
import argparse
import json
from pathlib import Path
import numpy as np
from receiver import factory

H = np.array([[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]])
FINE = ("1110","0110")


def measure(path,word,n,eps):
    with np.load(path/(word+".npz")) as f:
        X,r=f["ports"],f["coords"]
    x,y,z=(r/.5).T
    target=factory(.00285,1,eps,-.00019665,0.,'none')(x-1.5,y,z)[0]/.5
    data=X.reshape(2,-1)/(eps*np.linalg.norm(target))
    # Transport +y port to -y by the pi rotation keeping z fixed.
    # Pump-only fields are invariant under this rotation for every phase.
    R=np.diag([-1.,-1.,1.])
    indices=np.rint(2*n*r).astype(int)
    assert np.max(abs(indices/(2*n)-r))<1e-14
    keys={tuple(a):i for i,a in enumerate(indices)}
    perm=[keys[-i,-j,k] for i,j,k in indices]
    D=(X[0]-R@X[1,perm]@R)/(2*eps)
    # The same smooth radial window, polynomial moments and nine components
    # are used across grids. No launch signs enter the feature extractor.
    s=x*x+y*y+z*z
    rot=(1-s)**3
    basis=np.array([np.ones_like(s),x,y,z,x*x,y*y,z*z,x*y,x*z,y*z])
    features=((basis*rot)@D.reshape(len(r),9)/n**3).ravel()
    return data,features


def reduce_raw(raw,refined):
    cases={}
    for folder in sorted(raw.iterdir()):
        if not (folder/"run.json").is_file():
            continue
        meta=json.loads((folder/"run.json").read_text())
        cfg=meta["config"]
        n=cfg["n"]
        phases=sorted({w[2:] for w in meta["rows"]})
        for phase in phases:
            words=[f"{i:02b}"+phase for i in range(4)]
            obs,feat=zip(*(measure(folder,w,n,cfg["eps"]) for w in words))
            grams=[]
            for X in np.stack(obs,axis=1):
                # Form the small mixed contrast BEFORE taking products.
                A=((X[0]-X[2])+(X[1]-X[3]))/4
                B=((X[0]-X[1])+(X[2]-X[3]))/4
                M=((X[0]-X[1])-(X[2]-X[3]))/4
                modes=np.stack([A,B,M])
                G=modes@modes.T
                distances=np.linalg.norm(X[:3]-X[3],axis=1)
                assert np.max(abs(np.linalg.norm((H[:,:3]-H[:,3:4]).T@modes,axis=1)-distances))<1e-13
                grams.append(dict(gram=G.tolist(),opposite=distances.tolist()))
            cases[folder.name+"-"+(phase or "off")]=dict(ports=grams,features=np.array(feat).tolist())
    pairs={}
    for folder in sorted(refined.glob("n*")):
        if not all((folder/(w+".json")).is_file() for w in FINE):
            continue
        rows=[json.loads((folder/(w+".json")).read_text()) for w in FINE]
        n=rows[0]["n"]
        obs,feat=zip(*(measure(folder,w,n,.01) for w in FINE))
        pairs[str(n)]=dict(rows=rows,features=np.array(feat).tolist(),
                           distances=np.linalg.norm(obs[0]-obs[1],axis=1).tolist())
    return dict(cases=cases,pairs=pairs)


def compress(raw,refined):
    archive=reduce_raw(raw,refined)
    # Learn exactly two linear filters on a single unpumped calibration.
    train=np.array(archive["cases"]["m0_16-off"]["features"])
    modes=(H[:2]@train)/4
    filters=np.linalg.solve(modes@modes.T,modes)
    archive["filters"]=filters.tolist()
    for group in ("cases","pairs"):
        for record in archive[group].values():
            near=np.array(record.pop("features"))
            record["readings"]=(near@filters.T).tolist()
    return archive


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw",type=Path)
    ap.add_argument("refined",type=Path)
    args=ap.parse_args()
    print(json.dumps(compress(args.raw,args.refined),indent=1,sort_keys=True,allow_nan=False))
