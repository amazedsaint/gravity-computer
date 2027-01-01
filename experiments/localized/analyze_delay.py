"""Compress spatial intervention fields into measurements, retaining signed projections."""
import json
from pathlib import Path
import sys

import numpy as np
from adm_residual import residuals
from flat_delay import origin
from mots import search
from receiver import factory


def difference(fields, bits):
    """Pair opposite signs before subtracting a common field at each stage."""
    work = fields
    for bit in bits:
        work = (work[::2]+(1-2*int(bit))*work[1::2])/2
    return work[0]


def measure(path):
    raw=json.loads((path/"run.json").read_text())
    cfg=raw["config"]
    eps,n=cfg["eps"],cfg["n"]
    order=sorted(raw["rows"])
    assert order==[f"{j:0{len(order[0])}b}" for j in range(len(order))]
    assert len(order)==(16 if cfg["p"] else 4)
    center,ports,port_gauge=[],[],[]
    for key in order:
        with np.load(path/(key+".npz")) as f:
            center.append(f["central"])
            ports.append(f["ports"])
            port_gauge.append(f["gauge"][:,1])
            if key==order[0]:
                xyz,r=f["xyz"],f["coords"]
            assert np.array_equal(xyz,f["xyz"]) and np.array_equal(r,f["coords"])
    X=np.stack(center)
    assert np.max(abs(X[:,0]))==0
    C=np.stack([origin(xyz,n,v) for v in X])
    # Reduce the last binary sign first. Mask 1100 selects the data-data mode.
    def norm(mask):
        v=difference(X,mask[::-1])
        return np.sqrt(np.sum(v*v,axis=(-2,-1)).mean(axis=1)).tolist()
    labels=("1000","0100","0010","0001","1100","1111") if len(X)==16 else ("10","01","11")
    center_data={m:norm(m) for m in labels}
    if len(X)==16:
        # Average over both data signs. These are pump phase controls, not erasures.
        avg=C.reshape(4,4,len(raw["times"]),3,3).mean(axis=0)
        center_data["xy"]=(avg[:,: ,0,1]/cfg["p"]).tolist()
        # Compute products at the same spatial sample before reducing over the ball.
        # First-order sign contrasts can contain arbitrary even powers of the other seeds.
        local=np.stack([np.linalg.norm(difference(X,m[::-1]),axis=(-2,-1))/scale
                        for m,scale in zip(labels[:4],(eps,eps,cfg["p"],cfg["p"]))])
        center_data["joint"]=local.min(axis=0).max(axis=1).tolist()
    x,y,z=(r/.5).T
    template=factory(.00285,1,eps,-.00019665,0.,'none')(x-1.5,y,z)[0]/.5
    scale=np.linalg.norm(template)
    signals=np.stack(ports)
    projection=np.sum(signals*template,axis=(2,3,4))/(scale*scale*eps)
    observations={}
    # The four possible operating settings are kept separate.
    for phase in sorted({k[2:] for k in order}):
        indices=[j for j,key in enumerate(order) if key[2:]==phase]
        target=np.array([-1,-1,-1,1])[:,None,None,None,None]*eps*template
        errors=np.sqrt(np.sum((signals[indices]-target)**2,axis=(2,3,4)))/(scale*eps)
        mixed=difference(signals[indices],"11")
        observations[phase or "off"]=dict(values=projection[indices].T.tolist(),
             errors=errors.T.tolist(), mixed_norm=(np.sqrt(np.sum(mixed**2,axis=(1,2,3)))/(scale*eps)).tolist())
    geometry=[]
    for k in (0,4,8,10,12,14,16):
        adm=[]
        search_results=[]
        for j in range(3):
            u=np.load(path/f"geometry-{k}-{j}.npy",mmap_mode="r")
            adm.append(residuals(u,1/n))
            if cfg["p"] and k in (0,10,16):
                result=search(u,1/n,seed=.45,degree=8)
                search_results.append(result)
        geometry.append(dict(t=raw["times"][k],adm=adm,surfaces=search_results))
    series=list(raw["rows"].values())
    return dict(config=cfg, mass=raw["mass"], initial_H=raw["initial_H"],
                residual=raw["residual"],center_psi=raw["center_psi"],
                steps=raw["steps"],times=raw["times"],words=len(order),
                space=min(a["space"] for row in series for a in row),
                time=min(a["time"] for row in series for a in row),
                max_C=max(a["C"][1] for row in series for a in row),
                max_port_C=float(np.max(port_gauge)),
                caps=[s["caps"] for s in series[0]],sphere=[s["sphere"] for s in series[0]],
                center=center_data,ports=observations,geometry=geometry)


if __name__=="__main__":
    for arg in sys.argv[1:]:
        path=Path(arg)
        result=measure(path)
        (path/"summary.json").write_text(json.dumps(result,sort_keys=True,allow_nan=False)+"\n")
        print(path.name,"ok",flush=True)
