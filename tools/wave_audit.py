"""Recompute sharp receiver thresholds, a joint linear readout and optical cascades."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gravity_computer.parametric import TWO,THREE,switch,add
from gravity_computer.separation import separation_bounds
from examples.parametric import digits

SIGNS = np.array([[1,1],[1,-1],[-1,1],[-1,-1]])
CODES = np.column_stack([SIGNS,SIGNS.prod(axis=1)])


def nand(x,y):
    return 1 if x==y==-1 else -1


def opposite(ports,old):
    for k,port in enumerate(ports):
        gram=np.array(port["gram"])
        # Convert measured Walsh Gram to a centered row Gram *exactly*.
        G=CODES@np.vectorize(Q,otypes=[object])(gram)@CODES.T
        s=separation_bounds(G,radius=Q(1,100),tolerance=Q(64,1000))
        assert s.possible and s.min_affine_gain is None
        assert abs(s.mixed-old["mixed_norm"][k])<1e-15
        assert abs(s.distance-min(port["opposite"]))<1e-12
        assert not separation_bounds(G,radius=Q(32,1000)).possible
        yield s


def check(data):
    old=json.loads((ROOT/"results/delayed.json").read_text())
    cases=data["cases"]
    trained="m0_16-off"
    assert len(cases)==31
    assert set(cases)=={name+"-"+phase for name,r in old.items() if "config" in r
                       for phase in r["ports"]}
    # Only four pump-off rows at n=16 define the two filters.
    train=np.array(cases[trained]["features"])
    basis=SIGNS.T@train/4
    assert train.shape==(4,90) and np.linalg.matrix_rank(basis)==2
    W=np.linalg.solve(basis@basis.T,basis)
    assert np.max(abs(W-data["filters"]))<1e-8
    limits=[]
    max_errors=[]
    test=[]
    additive=[]
    print("Case, min critical radius, max critical radius, max readout error, max mixed readout")
    for name,row in cases.items():
        case,phase=name.split("-")
        s=list(opposite(row["ports"],old[case]["ports"][phase]))
        limits+=s
        fields=np.array(row["features"])
        measured=fields@W.T
        assert np.max(abs(measured-row["readings"]))<1e-12
        err=np.max(abs(measured-SIGNS))
        assert err<.10
        max_errors.append(err)
        # Counterfactual intervention, subtract exactly the two-data term.
        mixed=CODES[:,2]@measured/4
        linear=measured-CODES[:,2,None]*mixed
        if name!=trained:
            test.extend(zip(measured,SIGNS))
            additive.extend(zip(linear,SIGNS))
        radii=[v.critical_radius for v in s]
        print(name,*(f"{x:.9g}" for x in (min(radii),max(radii),err,max(abs(mixed)))))
    for label,values in (
        ("Critical radii across individual ports",[v.critical_radius for v in limits]),
        ("Optimal nonlinear gains at radius .01",[v.min_gain for v in limits]),
        ("Affine radius ceilings",[v.affine_radius_limit for v in limits]),
        ("Hessian floor at radius .01",[v.min_curvature(100) for v in limits])):
        print(label,f"{min(values):.9g} to {max(values):.9g}")
    print("Max error in calibrated readout",max(max_errors))
    assert set(data["pairs"])=={"24","32","40"}
    extra=[]
    for key,item in sorted(data["pairs"].items()):
        n=int(key)
        assert n in (24,32,40)
        assert np.shape(item["features"])==(2,90)
        assert len(item["distances"])==2
        assert all(0<d<2*.032 for d in item["distances"])
        if n==40:
            largest=max(item["distances"])
            assert largest<.0611 and 1-largest/2-.064>.9054
            assert largest+2*.00145<2*.032
        estimates=np.array(item["features"])@W.T
        assert np.max(abs(estimates-item["readings"]))<1e-12
        ids=SIGNS[[3,1]]
        err=np.max(abs(estimates-ids))
        assert err<.1
        extra.extend(zip(estimates,ids))
        print("Refined grid, pair distances, max readout error",n,*item["distances"],err)
        for row,word in zip(item["rows"],("1110","0110"),strict=True):
            assert (row["n"],row["distance"],row["eps"],row["p"],row["word"])==(n,1.25,.01,3,word)
            assert row["mass"]>0 and row["residual"]<3e-15
            t=[s["t"] for s in row["measurements"]]
            assert t==[i/8 for i in range(1,16)]+[1.97]
            assert row["steps"]==[math.ceil((b-a)*n/.30) for a,b in zip([0]+t,t)]
            assert all(min(s["space"],s["time"])>1e-8 for s in row["measurements"])
            sample=row["measurements"][9]
            assert [p["y"] for p in row["ports"]]==[-1.5,1.5]
            assert all(p["relative_error"]>40 for p in row["ports"])
            print(word,"xy at 1.25, pump/center/port H M ratios, output errors")
            regions=[row["initial"],sample["center"]]+[p["adm"] for p in row["ports"]]
            values=[sample["xy"]]+[m[k+"_relative"] for m in regions for k in "HM"]
            print(*(f"{x:.8g}" for x in values+[p["relative_error"] for p in row["ports"]]))
    assert len(test)==len(additive)==120 and len(extra)==6
    for i,design in enumerate((TWO,THREE),start=2):
        for name,samples in (("joint",test),("mixed removed",additive),("refined",extra)):
            if not samples:
                continue
            defects=[]
            for (x,y),(a,b) in samples:
                X,Y=switch(x,y,stages=design).children
                target=nand(a,b)
                for c,d in product((1,-1),repeat=2):
                    left=switch(X,c,stages=design).children
                    right=switch(Y,d,stages=design).children
                    defects.append(max(abs(X-target),abs(Y-target),
                            *(abs(v-nand(target,c)) for v in left),
                            *(abs(v-nand(target,d)) for v in right)))
            print(i,name,len(defects),"forks, max parent/child error",f"{max(defects):.9g}")
            assert max(defects)<.042


def arithmetic():
    for i,design in enumerate((TWO,THREE),start=2):
        rng=np.random.default_rng(843)
        for mode in ("clean","perturbed"):
            errors=[]
            for a,b in product(range(16),repeat=2):
                x,y=digits(a,4),digits(b,4)
                if mode=="perturbed":
                    x,y=[[v+.1*int(rng.choice([-1,1])) for v in w] for w in (x,y)]
                result=add(x,y,stages=design)
                assert result.gates==84 and result.consumed_ones==48
                errors.append(max(abs(m-n) for m,n in zip(result.fields,digits(a+b,5),strict=True)))
            print(i,mode,len(errors),"four-bit additions, worst error",f"{max(errors):.9g}")
            assert max(errors)<.042


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("archive",nargs="?",type=Path,default=ROOT/"results/port_modes.json")
    data=json.loads(ap.parse_args().archive.read_text())
    json.dumps(data,allow_nan=False)
    check(data)
    arithmetic()
