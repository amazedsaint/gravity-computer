"""Raw-field check of the half-turn exchanging both pumps and both ports."""
import json
from pathlib import Path
import sys

import numpy as np
from receiver import factory


def permutation(xyz,n):
    # Reconstruct exact half-cell indices after subtracting the port center.
    integer=np.rint(2*n*xyz).astype(int)
    assert np.max(abs(integer/(2*n)-xyz))<1e-14
    keys={tuple(x):i for i,x in enumerate(integer)}
    assert len(keys)==len(xyz)
    return [keys[x,-y,-z] for x,y,z in integer]


def check(path):
    record=json.loads((path/"summary.json").read_text())
    eps=record["config"]["eps"]
    rotation=np.diag([1.,-1.,-1.])
    worst=dict(center=0.,ports=0.,relative=0.,contrast=0.)
    perm=None
    # The active rotation leaves the data centers and template unchanged.
    # The Euclidean target norm and inner product use all nine components.
    for phase in record["ports"]:
        a,b=0,0
        for i in range(4):
            key=f"{i:02b}"+("" if phase=="off" else phase)
            partner=key[:2]+key[2:][::-1]
            with np.load(path/(key+".npz")) as x, np.load(path/(partner+".npz")) as y:
                coords=x["coords"]
                ports=x["ports"]
                if perm is None:
                    perm=permutation(coords,record["config"]["n"])
                    sub=permutation(x["xyz"],record["config"]["n"])
                    v=coords/.5
                    template=factory(.00285,1,eps,-.00019665,0.,'none')(
                        v[:,0]-1.5,v[:,1],v[:,2])[0]/.5
                    assert np.max(abs(template-rotation@template[perm]@rotation)) < 1e-14
                for name,f,g in (("center",x["central"],y["central"][:,sub]),
                                 ("ports",ports,y["ports"][::-1,perm])):
                    error=f-rotation@g@rotation
                    worst[name]=max(worst[name],float(np.max(abs(error))))
                    worst["relative"]=max(worst["relative"],float(np.linalg.norm(error)/np.linalg.norm(f)))
                sign=1 if i in (0,3) else -1
                # Accumulate the mixed tensor before projecting, unlike the
                # scalar subtraction in the archive audit.
                a=a+sign*ports
                b=b+sign*np.array(record["ports"][phase]["values"])[:,i]
        mixed=np.einsum("pijk,ijk->p",a/4,template)/(eps*np.sum(template**2))
        worst["contrast"]=max(worst["contrast"],float(max(abs(mixed-b/4))))
    return worst


if __name__=="__main__":
    print(json.dumps({Path(p).name:check(Path(p)) for p in sys.argv[1:]},
                     sort_keys=True,indent=1,allow_nan=False))
