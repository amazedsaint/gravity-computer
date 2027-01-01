"""Check measured diagnostics and compute conditional travel budgets offline."""
from fractions import Fraction as Q
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gravity_computer.causal import causal_bounds


def finite(x):
    if isinstance(x, dict):
        return all(map(finite, x.values()))
    if isinstance(x, list):
        return all(map(finite, x))
    return x is None or isinstance(x, str) or math.isfinite(x)


def surface(m):
    assert m["status"] in ("candidate", "unresolved")
    if m["converged"]:
        assert m["projected"] <= 1e-8
    if "out_max" in m:
        assert m["converged"] and 0 < m["r_min"] <= m["r_max"] and m["area"] > 0
        assert m["in_min"] <= m["in_max"] and m["out_max"] >= 0
        assert m["ingoing_negative"] == (m["in_max"] < 0)
        if "inner_trapped" in m:
            assert m["offset"] == .04
            assert m["inner_trapped"] == (max(m["inner_out_max"], m["inner_in_max"]) < 0)
            assert m["outer_positive"] == (m["outer_out_min"] > 0)
        passed = m["out_max"] <= .01 and m["in_max"] < -m["out_max"]
        assert passed == (m["status"]=="candidate")
    if m["status"] == "unresolved":
        assert m["reason"]
    else:
        assert m["converged"] and "out_max" in m


def budgets(samples):
    # Endpoint maxima are illustrative caps. They do not enclose a slab.
    return causal_bounds((b["t"]-a["t"],*map(max,zip(a["speeds"],b["speeds"])))
                         for a,b in zip(samples,samples[1:]))


def check(d):
    n, k = d["n"], d["cadence"]
    assert d["steps"] == math.ceil(n/(k*d["cfl"]))
    assert d["parent"]["n"] == n//2
    for mesh in (d,d["parent"]):
        assert mesh["p"] == d["p"] and mesh["eps"] == d["eps"]
        assert mesh["mass"] > 0 and 0 <= mesh["residual"] < 2e-12
    for m in d["schedule"]:
        assert m%4==0 and 2*n+4 <= m <= 4*n-16
    for row,r in d["rows"].items():
        ss = r["samples"]
        assert 1 < len(ss) <= d["intervals"]+1
        if "stop" in r:
            assert len(ss) <= d["intervals"] and r["stop"] == len(ss)/k and r["reason"]
        else:
            assert len(ss) == d["intervals"]+1
        for j,s in enumerate(ss):
            assert s["t"] == j/k and s["m"] == (d["schedule"][j-1] if j else 3*n)
            assert min(s["space"], s["time"]) > 1e-8 and min(s["harmonic"]) >= 0
            assert len(s["speeds"])==2 and min(s["speeds"])>0
            a,b,c,e = s["sphere"]
            assert a <= b and c <= e
            assert (s["surface"]["seed"],s["surface"]["degree"]) == (.45,8)
            surface(s["surface"])
            for m in s.get("controls",[]):
                surface(m)
        assert str(ss[-1]["t"]) in r["rays"]
        for t,track in r["rays"].items():
            assert "reason" not in track
            assert track["radius"] == .375 and track["t_end"]==float(t)<=ss[-1]["t"]
            assert track["max_null_error"] < 1e-10 and track["rays_per_side"]==17
            for side in ("left","right"):
                ray = track[side]
                assert ray["completed"] + ray["exited"] == 17 and 0 <= ray["hits"] <= 17
                assert bool(ray["hits"]) == (ray["min_radius"] <= .375)
                assert (ray["first_hit"] is None) == (ray["hits"]==0)
                if ray["hits"]:
                    assert 0 < ray["first_hit"] <= float(t)


def main(path):
    runs = json.loads(path.read_text())
    uniform = json.loads((ROOT/"results/critical.json").read_text())
    grids = (16,24,32)
    strong = {f"a{n}":(n,2500) for n in (*grids,40,48)}
    scan = {f"p{p}_{n}":(n,p) for n in grids for p in (10,1000,1500,2000,3000)}
    extras = {key:(32,2500) for key in ("erased","dense","fixed","short")}
    early = {f"fine{n}":(n,2500) for n in (24,40,48)}
    assert finite(runs) and set(runs)==set(strong)|set(scan)|set(extras)|set(early)
    rows = []
    for name,(n,p) in (strong|scan|extras|early).items():
        d = runs[name]
        assert (d["n"],d["p"]) == (n,p)
        assert d["eps"] == (0 if name=="erased" else .01)
        assert d["fixed"] == (name=="fixed")
        assert d["cadence"] == (64 if name=="dense" or name in early else 16)
        assert d["cfl"] == (.12 if name=="short" else .24)
        assert d["intervals"] == dict(dense=16,a48=1,erased=4).get(name,4 if name in early else 8)
        assert set(d["rows"])==({"00","01","10","11"} if name in strong and n in grids else {"00"})
        check(d)
        rows.extend(d["rows"].values())
    assert (len(runs), len(rows), sum("stop" in r for r in rows),
            sum(len(r["samples"]) for r in rows)) == (27,36,8,296)
    print(len(runs),"records,",len(rows),"trajectories,",sum("stop" in r for r in rows),
          "stops,",sum(len(r["samples"]) for r in rows),"returned slices")
    print("First degree-8 candidate on the stored grid, offset signs, last valid time, first left hit")
    for name,d in runs.items():
        r = d["rows"]["00"]
        ss = r["samples"]
        t = ss[-1]["t"]
        first = next((s for s in ss if s["surface"]["status"]=="candidate"),None)
        ray = r["rays"][str(t)].get("left",{})
        print(name,first["t"] if first else "-",first["surface"].get("inner_trapped") if first else "-",
              t,ray.get("first_hit"),r.get("reason","ok"))
    print("p=2500, t=1/16. n, r_min, r_max, area, |out|, max in, max inner out/in, min outer out, gap")
    for name in strong:
        d = runs[name]
        for row,r in d["rows"].items():
            ss = r["samples"]
            n = d["n"]
            m = ss[1]["surface"]
            assert ss[0]["surface"]["status"] == "unresolved"
            if n >= 24:
                assert m["status"] == "candidate" and m["inner_trapped"] and m["outer_positive"]
                assert m["r_max"] <= .425 and max(max(s["speeds"]) for s in ss[:2]) <= .83
                assert ss[1]["sphere"][1]>0 and ss[1]["sphere"][3]>0
            if n in grids:
                assert (m["status"]=="candidate") == (n>=24)
                baseline = uniform[f"loaded{n}"]["rows"][row]["spheres"][2]
                assert max(abs(x-y) for x,y in zip(ss[4]["sphere"],baseline)) < 4e-7
            if row=="00":
                assert [(c["seed"],c["degree"]) for c in ss[1]["controls"]]==[(.38,8),(.52,8),(.45,12)]
                if n>=24:
                    for alt in ss[1]["controls"]:
                        assert alt["status"]=="candidate"
                        assert abs(alt["r_max"]-m["r_max"]) < .00003
                if n<=40:
                    assert all(.427 < r["rays"]["0.5"][k]["first_hit"] < .428
                               for k in ("left","right"))
                print(n,*(round(m[key],7) for key in ("r_min","r_max","area","out_max","in_max",
                      "inner_out_max","inner_in_max","outer_out_min")),float(budgets(ss[:2]).remaining_gap))
    assert len(set(runs["a32"]["schedule"]))>1 and set(runs["fixed"]["schedule"])=={96}
    for name in extras:
        ss = runs[name]["rows"]["00"]["samples"]
        m = next(s["surface"] for s in ss if s["t"]==.0625)
        assert m["status"]=="candidate" and m["inner_trapped"] and m["outer_positive"]
        reference = runs["a32"]["rows"]["00"]["samples"][1]["surface"]
        assert abs(m["r_max"]-reference["r_max"]) < 4e-9
        print(name, "r_max",m["r_max"],"area",m["area"],"out_max",m["out_max"])
    print("Time refinement. n, t, independent residual, ingoing maximum, inner ingoing maximum")
    for name in ("fine24","dense","fine40","fine48"):
        d = runs[name]
        for s in d["rows"]["00"]["samples"][1:5]:
            m = s["surface"]
            assert m["status"]=="candidate" and m["inner_out_max"] < 0
            assert m["inner_trapped"] == (s["t"] >= 3/64)
            print(d["n"],s["t"],m["status"],m["out_max"],m["in_max"],m["inner_in_max"])
    base = runs["a32"]["rows"]["00"]
    assert all(t["completed"] == 17 and t["hits"]==9 for t in
               (base["rays"]["0.5"][k] for k in ("left","right")))
    assert min(base["rays"]["0.0625"][k]["min_radius"] for k in ("left","right")) > .481
    assert next(s["t"] for s in base["samples"] if max(s["sphere"][1::2])<0) == 3/16
    print("Conditional gap to t=.5 using sampled endpoint speeds",float(budgets(base["samples"]).remaining_gap))
    allowance = causal_bounds([(Q(1,16), Q(83,100), Q(83,100))], Q(1,5), Q(435,1000))
    assert allowance.left_entry is None and allowance.right_entry is None
    assert Q(1,2)-Q(435,1000)-allowance.rightward == Q(1,1600)
    print("Conditional clearance 1/1600. No continuum speed or horizon certificate.")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/"results/adaptive.json")
