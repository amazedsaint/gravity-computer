"""Check the pair and reflection obstructions without the solver or the SDK.

Decimal measurement entries are treated exactly as recorded. Optional --raw
rebuilds the normalized measurements from independently generated tensor arrays.
"""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import factorial, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def check_tables(cases):
    # For signs ++,+-,-+,-- the single and mixed coefficients A,B,M
    # generate differences to -- equal to 2(A+B),2(A-M),2(B-M).
    assert len(cases) == 31
    radii = []
    for record in cases.values():
        assert len(record["ports"]) == 2
        pair = []
        for p in record["ports"]:
            g = p["gram"]
            assert all(g[i][j] == g[j][i] for i,j in product(range(3), repeat=2))
            squared = [4*(g[i][i]+g[j][j]+2*s*g[i][j])
                       for i,j,s in ((0,1,1),(0,2,-1),(1,2,-1))]
            assert all(d > 0 and abs(d*d-q) < Q(1,10**14)
                       for d,q in zip(p["opposite"], squared, strict=True))
            assert squared[1] < min(squared[0],squared[2])
            pair.append(squared[1])
        # The SAME pair is closest at each port. Independent per-port
        # errors permit the joint midpoint under the maximum port norm.
        assert max(pair) < Q(".064")**2
        radii.append(max(pair)/4)
    print("31 tables, joint max-norm critical radii",
          f"{sqrt(min(radii)):.10f} to {sqrt(max(radii)):.10f}")


def check_pairs(pairs):
    assert set(pairs) == {"24","32","40"}
    print("n   distances             joint RMS floor   optimum subtraction at -y, +y")
    for grid,item in sorted(pairs.items()):
        x,y = item["rows"]
        assert (x["word"],y["word"]) == ("1110","0110")
        for row in (x,y):
            assert (row["n"],row["p"],row["eps"],row["distance"]) == (
                int(grid),3,Q(".01"),Q("1.25"))
            assert row["measurements"][-1]["t"] == Q("1.97")
            assert [r["y"] for r in row["ports"]] == [Q("-1.5"),Q("1.5")]
        ds = item["distances"]
        assert len(ds) == 2 and all(0 < d < Q(".062") for d in ds)
        errs = []
        for d,a,b in zip(ds,x["ports"],y["ports"],strict=True):
            p,q = a["projection"], b["projection"]
            assert p < q
            # Check the reported data against the positive-semidefinite
            # Gram matrix of both fields after projection off the target.
            xx = a["relative_error"]**2 - 1 + 2*p
            yy = b["relative_error"]**2 - 1 - 2*q
            xy = (xx+yy-d*d)/2
            assert xx > p*p and yy > q*q
            assert (xx-p*p)*(yy-q*q) >= (xy-p*q)**2
            error2 = 1 + d*d/4 - (p-q)
            assert error2 > Q("1.00068")**2
            errs.append(sqrt(error2))
        rms2 = sum(d*d for d in ds)/2
        if grid == "40":
            assert max(ds) < Q(".0611")
            assert rms2 < (2*(1-Q(".96946698")))**2
            assert Q("30.65")**2*rms2 < (2*(1-Q(".064")))**2
        print(grid, *(f"{float(d):.9f}" for d in ds),
              f"{1-sqrt(rms2)/2:.9f}", *(f"{e:.9f}" for e in errs))


# Sparse polynomials in three coordinates on the unit ball, with the
# common factor (1-|x|²)^7 left outside every tensor entry.
I = range(3)
ZERO = (0,0,0)
ONE = {ZERO:1}
X = [{tuple(int(i==j) for i in I):1} for j in I]


def linear(*terms):
    out = {}
    for c,p in terms:
        for k,v in p.items():
            out[k] = out.get(k,0) + c*v
    return {k:v for k,v in out.items() if v}


def mul(p,q):
    return linear(*((v*w,{tuple(a+b for a,b in zip(i,j)):1})
                    for i,v in p.items() for j,w in q.items()))


def partial(p,j):
    return {tuple(n-int(i==j) for i,n in enumerate(k)): k[j]*v
            for k,v in p.items() if k[j]}


S = linear(*((1,mul(x,x)) for x in X))
L = linear((1,ONE),(-1,S))


def seed(e):
    # Primitive integer axes. Both factors are linear in the axis.
    dot = linear(*zip(e,X))
    v = [linear((e[(i+1)%3],X[(i+2)%3]),(-e[(i+2)%3],X[(i+1)%3]))
         for i in I]
    u = [linear((2*e[i],ONE),(-10*e[i],S),(8,mul(dot,X[i]))) for i in I]
    c = Q(1,sum(a*a for a in e))
    return {(i,j):linear((c,mul(v[i],u[j])),(c,mul(v[j],u[i])))
            for i,j in product(I,repeat=2)}


def sub(a,b):
    return {ij:linear((1,a[ij]),(-1,b[ij])) for ij in a}


def moment(k):
    # Integral x^k (1-|x|²)^14 / pi on the 3-ball via the beta integral.
    if any(a%2 for a in k):
        return 0
    def half_product(n):
        return Q(factorial(2*n),4**n*factorial(n))
    a,b,c = (i//2 for i in k)
    return (factorial(14)*half_product(a)*half_product(b)*half_product(c)
            / half_product(a+b+c+16))


def inner(a,b):
    return sum(v*moment(k) for ij in a for k,v in mul(a[ij],b[ij]).items())


def check_reflection():
    D = sub(seed((1,0,0)),seed((0,1,0)))
    B = sub(seed((0,1,-1)),seed((0,1,1)))
    Z = seed((0,0,1))
    # D and B omit 1/sqrt(3) here. Check the normalization explicitly.
    assert inner(D,D) == inner(B,B) == 3*inner(Z,Z) > 0
    assert inner(D,B) == inner(D,Z) == inner(B,Z) == 0
    for t,parity in ((D,-1),(B,1),(Z,-1)):
        assert not linear(*((1,t[i,i]) for i in I))
        for i in I:
            div = linear(*((1,partial(t[i,j],j)) for j in I))
            radial = linear(*((1,mul(X[j],t[i,j])) for j in I))
            assert not linear((1,mul(L,div)),(-14,radial))
            for j in I:
                assert t[i,j] == t[j,i]
                assert all((-1)**(k[2]+(i==2)+(j==2)) == parity for k in t[i,j])
    # Alternating series bounds for sin(theta), 0 < theta < 1.
    theta,k = Q(".00285"), Q(".01")*Q("-.00019665")
    hi = theta-theta**3/6+theta**5/120
    lo = hi-theta**7/5040
    assert 0 < lo < hi < theta < 1
    assert Q(".0028499968202")**2 < (lo**2+k*k)/(1+k*k)
    assert (hi**2+k*k)/(1+k*k) < Q(".0028499968203")**2
    assert Q(".9999959387527")**2 < 1-hi**2/(1+k*k)
    assert 1-lo**2/(1+k*k) < Q(".9999959387528")**2
    # Preserve the free norm of each tensor by using unit D and B axes
    # multiplied by sqrt(1+k²). The relative squared distance is
    # 2 - 2 sqrt(1-delta²), delta² = (sin²(theta)+k²)/(1+k²).
    h = Q(".0028499997140")
    assert 0 < 1-h*h/2 and (1-h*h/2)**2 < (1-hi*hi)/(1+k*k)
    print("Exact TT, parity, orthogonality and norm checks passed")
    print("Norm-preserving shape change < 0.0028499997140")
    print("Shape change < 0.0028499968203, odd fraction > 0.9999959387527")


def raw_check(base,pairs):
    # Regenerate the target from the polynomial coefficients at exact
    # half-cell positions. No solver, field extractor or SDK calls.
    import numpy as np
    f = np.longdouble
    D = sub(seed((1,0,0)),seed((0,1,0)))
    B = sub(seed((0,1,-1)),seed((0,1,1)))
    Z = seed((0,0,1))
    theta,k = f(".00285"),f("-.0000019665")
    worst = f(0)
    def compare(value,expected):
        nonlocal worst
        assert np.isfinite(value)
        worst = max(worst,abs(value-f(expected.numerator)/f(expected.denominator)))
    def norm(v):
        return np.sqrt(np.sum(v*v,dtype=f))
    for grid,item in sorted(pairs.items()):
        n = int(grid)
        idx = np.array(list(product(range(1-n,n,2),repeat=3)))
        idx = idx[np.sum(idx**2,axis=1) < n*n]
        xyz = idx.astype(f)/n
        common = f(".02")*(1-np.sum(xyz**2,axis=1))**7
        monomial = {k:np.prod(xyz**np.array(k),axis=1) for k in
                    set().union(*(p.keys() for t in (D,B,Z) for p in t.values()))}
        T = np.zeros((len(idx),3,3),dtype=f)
        for weight,t in ((np.cos(theta)/np.sqrt(f(3)),D),
                         (np.sin(theta)/np.sqrt(f(3)),B),(k,Z)):
            for (i,j),entry in t.items():
                T[:,i,j] += weight*common*sum(
                    (f(v.numerator)/f(v.denominator))*monomial[p] for p,v in entry.items())
        scale = norm(T)
        fields = []
        for sign,row in zip((1,-1),item["rows"],strict=True):
            path = base/("n"+grid)/(row["word"]+".npz")
            with np.load(path,allow_pickle=False) as z:
                assert np.max(abs(z["coords"]-xyz/2)) < 1e-13
                K = z["ports"].astype(f)
                assert K.shape == (2,len(idx),3,3)
                fields.append(K)
                for j,port in enumerate(row["ports"]):
                    compare(norm(K[j]-sign*T)/scale,port["relative_error"])
                    compare(np.sum(K[j]*T)/scale**2,port["projection"])
        for j,d in enumerate(item["distances"]):
            compare(norm(fields[0][j]-fields[1][j])/scale,d)
        print("Replayed",n,"with",len(idx),"cells per port")
    print("Largest absolute discrepancy over 30 measurements",float(worst))
    assert worst < f("1e-11")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw",type=Path,help="pair root containing n24, n32, n40")
    ap.add_argument("--archive",type=Path,default=ROOT/"results/port_modes.json")
    args = ap.parse_args()
    archive = json.loads(args.archive.read_text(),parse_float=Q)
    check_tables(archive["cases"])
    check_pairs(archive["pairs"])
    check_reflection()
    if args.raw is not None:
        raw_check(args.raw,archive["pairs"])
