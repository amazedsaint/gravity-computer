"""Recompute row tests from the printed samples alone. No solver dependencies."""
import math
from pathlib import Path
import sys

def extract(raw):
    runs = []
    for part in raw.split("tilt=")[1:]:
        lines = part.splitlines()
        tag = lines[0].split()
        mode = ("sym" if tag[0]=="0" else "adaptive" if "refinement slab" in part
                else "nested" if "coarse_dims" in part else "grid")
        n = int(tag[1].split("=")[1])
        eps = float(tag[2].split("=")[1])
        if mode=="grid" and f"dims=({8*n}, " not in part:
            mode="large"
        rows = {}
        ref = {}
        for line in lines:
            v = line.split()
            if not v:
                continue
            if v[0] in ("00", "01", "10", "11"):
                assert len(v)==8 and (v[0],v[1]) not in rows
                rows[v[0],v[1]] = tuple(map(float,v[2:]))
            if v[0] in ("-1.5","+1.5"):
                ref[v[0],int(v[1])] = float(v[5])
        assert len(rows)==8 and len(ref)==4
        assert all(math.isfinite(x) for r in rows.values() for x in r)
        worst_C = max(r[1] for r in rows.values())
        mix, p10, vec, defects = [], [], [], []
        for k in (1,2):
            for side in ("-1.5","+1.5"):
                data = [rows[bits,side] for bits in ("00","01","10","11")]
                p = [row[2*k]/eps for row in data]
                defects.extend(row[2*k+1] for row in data)
                vec.extend(p)
                p10.append(p[2])
                m = (p[0]-p[1]-p[2]+p[3])/4
                assert abs(m-eps*ref[side,k]) < 2e-10, "Walsh coefficient mismatch"
                mix.append(m)
                for j, val in enumerate(p):
                    assert data[j][2*k+1] + 1e-8 >= abs(val-(1 if j==3 else -1))
        runs.append((mode,n,eps,worst_C,mix,min(p10),vec,min(defects),max(defects)))
    return runs


def main():
    src = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"results/nonlinear.txt"
    runs = extract(src.read_text())
    base = {n:(C,v) for mode,n,eps,C,M,p,v,lo,hi in runs if mode=="grid" and eps==1}
    assert all(base[i][0] > base[j][0] for i,j in ((6,8),(8,12),(12,16)))
    print("grid n eps max_C_rel  M/eps * 1e6 [k1-,k1+,k2-,k2+]  min_p10/eps  min_defect max_defect max_delta_p/eps")
    for mode,n,eps,C,M,p,v,lo,hi in runs:
        delta = max(abs(x-y) for x,y in zip(v,base[n][1])) if mode in ("large","adaptive","nested") else None
        print(mode,n,eps,f"{C:.6g}",*(f"{x*1e6:.6g}" for x in M),f"{p:.7g} {lo:.7g} {hi:.7g}",
              "-" if delta is None else f"{delta:.5g}")
        if mode=="sym":
            assert max(map(abs,M)) < 1e-12
        if n>=8 and mode!="sym":
            assert p>0 and max(map(abs,M))<.001
    assert len(runs)==12 and {mode for mode,*_ in runs}=={"sym","grid","adaptive","nested","large"}
    print("Verified",4*len(runs),"row evolutions and",16*len(runs),"signed projections.")


if __name__=="__main__":
    main()
