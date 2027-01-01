"""Recompute the four-sign checks from tables. The PDE replay is separate."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/"experiments/localized")]
from gravity_computer.diagnostics import screen_summaries
from gravity_computer.timing import flip_bound, timing_bounds, walsh_contrast
from dispersion import symbol
from flat_delay import prediction

GRIDS=(8,12,16)
CONTROLS={"step":{"cfl":.15},"wide":{"margin":1},
          "far":{"distance":1.5},"half":{"eps":.005}}
WEAK={"weak8":8,"weak12":12,"weak16":16,"small":12}


def collect(folder):
    records={p.parent.name:json.loads(p.read_text()) for p in folder.glob("*/summary.json")}
    for key in ("central","rotation",*WEAK):
        records[key]=json.loads((folder/f"{key}.json").read_text())
    return records


def central_checks(central):
    earlier=json.loads((ROOT/"results/adaptive.json").read_text())
    print("Central launch at t=1/16. n H_rms M_rms H_ratio M_ratio and offset tests")
    previous=None
    for n in (16,24,32,40,48):
        row0,row=central[str(n)]
        assert row0["t"]==0 and row["t"]==1/16
        adm=row["adm"]
        errors=[adm[k] for k in ("H_rms","M_rms","H_relative","M_relative")]
        if previous:
            assert all(0<x<y for x,y in zip(errors,previous))
        previous=errors
        checks=row["deformations"]
        assert [m["offset"] for m in checks]==[.01,.02,.04,.06]
        match=earlier[f"a{n}"]["rows"]["00"]["samples"][1]["surface"]
        for k in ("inner_in_max","inner_out_max","outer_out_min","out_max"):
            assert abs(match[k]-checks[2][k])<1e-7
        for m in checks:
            assert m["inner_trapped"]==(max(m["inner_out_max"],m["inner_in_max"])<0)
            assert m["outer_positive"]==(m["outer_out_min"]>0)
        signs=[m["inner_trapped"] and m["outer_positive"] for m in checks]
        if n>=32:
            assert all(signs)
        print(n,*(f"{x:.8g}" for x in errors),signs)


def linear_checks(d,full):
    spectra=json.loads((ROOT/"results/dispersion.json").read_text())
    exact=[prediction(t/8,1.25) for t in range(1,16)]
    assert np.max(abs(np.subtract(exact,spectra["continuum"])))<1e-15
    print("Single pump Kxy/p at t=5/4. n discrete continuum max trace discrepancy")
    previous=1.
    for n in (8,12,16,20,24,32,40,48):
        trace=np.array(spectra[str(n)])
        if full or n<=16:
            assert np.max(abs(symbol(n)-trace))<1e-13
        error=max(abs(trace-exact))
        assert error<previous
        previous=error
        print(n,f"{trace[9]:.9f} {exact[9]:.9f} {error:.6g}")
    assert np.max(abs(symbol(12,D=1.5)-spectra["far"]))<1e-13
    assert np.max(abs(symbol(8,cfl=.15)-spectra["step"]))<1e-13
    assert np.max(abs(np.subtract(spectra["large"],spectra["16"])))<1e-10
    for name,n in WEAK.items():
        weak=d[name]
        assert weak["n"]==n and weak["p"]==(.0005 if name=="small" else .001)
        assert len(weak["xy"])==15
        discrepancy=max(abs(np.subtract(weak["xy"],spectra[str(n)])))
        print(name,"max weak vs discrete",f"{discrepancy:.6g}")
        assert discrepancy<1e-6
    return spectra


def score(r):
    """Mixed response and full norm error at fixed pump phases."""
    ans={}
    for phase,p in r["ports"].items():
        assert len(p["values"])==len(p["errors"])==len(p["mixed_norm"])==2
        screen=screen_summaries(zip(p["values"],p["errors"]),1.)
        q=[v.mixed for v in screen.ports]
        assert all(abs(x)<=y+1e-13 for x,y in zip(q,p["mixed_norm"]))
        assert not screen.passes_direction and not screen.passes_waveform
        ans[phase]=(q,screen.worst_error,max(p["mixed_norm"]))
    if len(ans)==4:
        assert set(ans)=={"00","01","10","11"}
        for port in range(2):
            vals={f"{i:02b}"+phase:p["values"][port][i]
                  for phase,p in r["ports"].items() for i in range(4)}
            for mask in ("1100","1101","1110","1111"):
                x=walsh_contrast(vals,mask)
                assert abs(x)<=flip_bound(vals,mask)
                weights=[(-1)**((i&int(mask[2:],2)).bit_count()) for i in range(4)]
                check=sum(w*ans[f"{i:02b}"][0][port] for i,w in enumerate(weights))/4
                assert abs(check-float(x))<1e-13
    return ans


def verify(r,expected):
    assert r["config"]==expected
    assert 0<r["mass"] and 0<=r["residual"]<3e-15 and r["center_psi"]>=1
    assert min(r["space"],r["time"])>1e-8
    ts=r["times"]
    assert ts==[j/8 for j in range(16)]+[1.97]
    assert r["steps"]==[math.ceil((b-a)*expected["n"]/expected["cfl"])
                        for a,b in zip(ts,ts[1:])]
    pump=bool(expected["p"])
    assert r["words"]==(16 if pump else 4)
    assert set(r["ports"])==({"00","01","10","11"} if pump else {"off"})
    assert [s["t"] for s in r["geometry"]]==[0,.5,1,1.25,1.5,1.75,1.97]
    for s in r["geometry"]:
        assert len(s["adm"])==3
        for m in s["adm"]:
            assert m["cells"]>0
            for k in "HM":
                assert m[k+"_rms"]>=0 and m[k+"_scale"]>=0
                assert abs(m[k+"_rms"]-m[k+"_relative"]*m[k+"_scale"])<1e-10
        assert len(s["surfaces"])==(3 if pump and s["t"] in (0,1.25,1.97) else 0)
        assert all(m["status"]=="unresolved" for m in s["surfaces"])
    assert len(r["caps"])==len(r["sphere"])==len(ts)
    for a,b,c,e in r["sphere"]:
        assert a<=b and c<=e
    if pump:
        assert len(r["center"]["1111"])==len(r["center"]["joint"])==len(ts)
        assert all(x>=0 for x in r["center"]["1111"]+r["center"]["joint"])
        assert r["center"]["1111"][0]==r["center"]["joint"][0]==0
        assert np.max(abs(np.array(r["center"]["xy"])[[0,3]]))<1e-12


def report(d,full=False):
    json.dumps(d,allow_nan=False)
    names={f"m{p}_{n}":(p,n) for n in GRIDS for p in (0,3)}
    names.update({k:(3,8 if k in ("step","wide") else 12) for k in CONTROLS})
    assert set(d)==set(names)|set(WEAK)|{"central","rotation"}
    assert set(d["rotation"])==set(names)
    for k in ("center","ports","relative","contrast"):
        peak=max(v[k] for v in d["rotation"].values())
        print("Rotation or projection test",k,peak)
        assert 0<=peak<1e-12
    central_checks(d["central"])
    spectra=linear_checks(d,full)
    print("Fixed pump phases. Case signs q_minus q_plus worst_relative_error max_normalized_mixed_norm")
    totals=[]
    count=0
    for name,(p,n) in names.items():
        r=d[name]
        cfg=dict(n=n,p=p,margin=0,distance=1.25,eps=.01,cfl=.30)
        cfg.update(CONTROLS.get(name,{}))
        verify(r,cfg)
        count+=r["words"]
        scores=score(r)
        for key,(q,err,norm) in scores.items():
            print(name,key,*(f"{x:.10g}" for x in [*q,err,norm]))
            if p:
                other=scores[key[::-1]][0]
                assert max(abs(q[0]-other[1]),abs(q[1]-other[0]))<1e-12
                totals.append((max(map(abs,q)),err,norm))
    print("Pumped settings, max |q|, min worst error, max mixed norm",len(totals),
          max(t[0] for t in totals),min(t[1] for t in totals),max(t[2] for t in totals))
    assert len(totals)==28 and max(t[2] for t in totals)<1.45e-6
    assert 300000*1450 < 500000000-64000000
    print("Conditional affine gain floor exceeds 300000 in the sampled norm.")
    print(count,"signed evolutions plus",len(WEAK),"weak controls")
    print("Launch, endpoint-cap contact estimate (0000), normalized Kxy at t=D, discrete prediction, peak four-sign RMS")
    for name,(p,n) in names.items():
        if not p:
            continue
        r=d[name]
        D=r["config"]["distance"]
        i=int(8*D)
        ts,caps=r["times"],r["caps"]
        slabs=[(ts[k]-ts[k-1],*map(max,zip(caps[k-1],caps[k]))) for k in range(1,len(ts))]
        timing=timing_bounds(D,slabs)
        xy=r["center"]["xy"]
        fit=(xy[2][i]-xy[1][i])/4
        spec=spectra[name if name in ("step","far") else str(n)][i-1]
        print(name,*(f"{v:.10g}" for v in (float(timing.earliest),fit,spec,max(r["center"]["1111"]))))
    print("No measured phase passes. Sampled causal speeds and failed surface searches are inconclusive.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--collect",type=Path)
    ap.add_argument("--save",type=Path)
    ap.add_argument("--full",action="store_true",help="also recompute the large Fourier grids")
    a=ap.parse_args()
    d=collect(a.collect) if a.collect else json.loads((ROOT/"results/delayed.json").read_text())
    report(d,a.full)
    if a.save:
        a.save.write_text(json.dumps(d,sort_keys=True,indent=1,allow_nan=False)+"\n")
