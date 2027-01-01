"""Revisit central-pump crops with independently reconstructed spatial constraints."""
import json
from pathlib import Path
import sys
import numpy as np
from adm_residual import residuals
from mots import search


def examine(path):
    results={}
    for n in (16,24,32,40,48):
        seq=[]
        for j in (0,1):
            u=np.load(path/f"a{n}"/f"00-{j}.npy",mmap_mode="r")
            row=dict(t=j/16,adm=residuals(u,1/n,.5),deformations=[])
            if j:
                for offset in (.01,.02,.04,.06):
                    fit=search(u,1/n,offset=offset)
                    row["deformations"].append({k:fit[k] for k in
                        ("offset","status","out_max","inner_out_max","inner_in_max",
                         "outer_out_min","outer_in_max","inner_trapped","outer_positive")})
            seq.append(row)
        results[str(n)]=seq
    return results


if __name__=="__main__":
    print(json.dumps(examine(Path(sys.argv[1])),allow_nan=False,sort_keys=True))
