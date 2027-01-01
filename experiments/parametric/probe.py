"""Which propagation term moves gate 78 of the four-bit adder across tolerance?"""
from dataclasses import replace
import numpy as np
from arithmetic import Case,circuit


def scan(n,steps):
    base=Case()
    mild=Case(walk=.005,dispersion=.0001,loss=.02,mismatch=.03)
    cases={"ideal":base, "all":mild}
    for key in ("walk","dispersion","loss","mismatch"):
        cases[key]=replace(base,**{key:getattr(mild,key)})
        cases["no_"+key]=replace(mild,**{key:0.})
    worst={}
    pairs=[(x,16-x) for x in range(1,16,2)]
    print("N",n,"steps",steps,"gate 78 error, worst wire, passing additions out of eight")
    for name,case in cases.items():
        data={}
        rows=circuit(case,4,n,steps,pairs=pairs,probe=data)
        worst[name]=max(data["error"])
        print(name,f'{worst[name]:.8f}',f'{rows["worst"]:.8f}',rows["passed"],flush=True)
        assert rows["margin"]>0
    return worst


if __name__=="__main__":
    a=scan(2048,32)
    b=scan(4096,64)
    print("Largest gate 78 change",max(abs(b[k]-v) for k,v in a.items()))
