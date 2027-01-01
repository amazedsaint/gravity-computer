"""Recompute signed truth tables, controls and waveform overlap from raw solves."""
import math
import csv
from pathlib import Path
import sys
from collections import defaultdict

ROOT=Path(__file__).resolve().parents[1]
CASES="""cpucheck base8 base12 dark12 base16 balanced12 timing8 small8 medium8
large8 balanced8 wrong8 left8 right8 jitter8 small12 timing12 medium12 large12
halfstep12 wider8 nested8 balanced16""".split()
TIMES=[1.75,1.875,1.90,1.935,1.95,1.96,1.97,1.98,1.99,2.,2.04,2.10,2.25]
WIDTHS=(1.,.75,.5)
SIGNS=(-1,-1,-1,1)


def data(path):
    with open(path) as f:
        for r in csv.DictReader(f):
            v={k:(x if k in ('case','remove','row') else float(x)) for k,x in r.items()}
            if not all(isinstance(x,str) or math.isfinite(x) for x in v.values()):
                raise ValueError("non-finite number")
            yield v


def check(raw, partial=False):
    rows=list(raw)
    tables=defaultdict(dict)
    meta={}
    for v in rows:
        key=(v['case'],v['t'],v['width'],v['y'])
        i=int(v['row'],2)
        assert i not in tables[key] and i in range(4)
        assert v['y'] in (-1.5,1.5) and v['width'] in WIDTHS
        assert v['mass']>0 and v['overlap']<1e-13 and v['rms']>=abs(v['p'])
        eps=v['eps']
        # Reconstruct total shape error using the amplitude, signal norm and angle.
        err2=1+(v['rms']/eps)**2 - 2*SIGNS[i]*v['p']/eps
        assert abs(err2-v['defect']**2)<2e-11
        same=tuple(v[k] for k in ('mass','n','eps','eta','ratio','theta','error','remove','outer','nested'))
        assert meta.setdefault(key[0],same)==same
        tables[key][i]=v
    cases=set(meta)
    if not partial:
        assert cases==set(CASES), (cases-set(CASES),set(CASES)-cases)
    output={}
    for name in CASES:
        if name not in cases:
            continue
        times=TIMES if name.startswith('timing') else [1.97]
        for t in times:
            for w in WIDTHS:
                entries=[]
                for y in (-1.5,1.5):
                    a=tables[name,t,w,y]
                    if name in ('left8','right8'):
                        assert sorted(a)==([0,2] if name=='left8' else [0,1])
                        # Erased bit never enters the initial data. Duplicate its two rows.
                        a={i:a[i& (2 if name=='left8' else 1)] for i in range(4)}
                    assert sorted(a)==list(range(4)),(name,t,w,y)
                    vals=[a[i] for i in range(4)]
                    p=[v['p'] for v in vals]
                    eps=vals[0]['eps']
                    q=[x*1e6/eps**2 for x in p]
                    C,A,B,M=[sum(x*s for x,s in zip(q,z))/4 for z in
                             ((1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1))]
                    margin=min(x*s for x,s in zip(q,SIGNS))
                    assert math.isclose(margin,min(M-C-abs(A-B),-A-B-abs(C+M)),abs_tol=1e-8)
                    entries.append(dict(C=C,A=A,B=B,M=M,margin=margin,q=q,
                                        pattern=''.join('+' if x>0 else '-' if x<0 else '0' for x in p),
                                        overlap=max(abs(v['p'])/v['rms'] for v in vals),
                                        defect=max(v['defect'] for v in vals),
                                        gauge=max(v['C_rel'] for v in vals)))
                lo,hi=entries
                difference=max(abs(x-y) for x,y in zip(lo['q'],hi['q']))
                assert difference<1e-4,(name,t,w,difference)
                output[name,t,w]={**lo,'diff':difference,'margin':min(lo['margin'],hi['margin'])}
    assert len(output)*2==len(tables)
    return rows,output


def report(path,partial=False):
    rows,d=check(data(path),partial)
    print("Independent evolutions",len(set((v['case'],v['row']) for v in rows)),
          "projections",len(rows),"max two-port difference in q",
          f"{max(x['diff'] for x in d.values()):.4g}")
    print("q=1e6*p/eps^2. Lower-port values. Margins use both ports.")
    print("case width signs q00 q01 q10 q11 C A B M margin maxCos worstDefect maxCrel")
    for (name,t,w),x in d.items():
        if t!=1.97:
            continue
        print(name,w,x['pattern'],*(f"{a:.7g}" for a in x['q']),
              *(f"{x[a]:.7g}" for a in ('C','A','B','M','margin','overlap','defect','gauge')))
    for case in ['timing8','timing12']:
        if (case,1.97,1.) in d:
            print(case, "sampled time and worst signed margin at widths 1, .75, .5")
            for t in TIMES:
                print(t,*(f"{d[case,t,w]['margin']:.6g}" for w in WIDTHS))
    for name,base in [('wider8','base8'),('nested8','base8'),('halfstep12','base12')]:
        if (name,1.97,1.) in d:
            e=max(abs(x-y) for w in WIDTHS for x,y in zip(d[name,1.97,w]['q'],d[base,1.97,w]['q']))
            print(name,"maximum difference in q",f"{e:.6g}")
    if not partial:
        for case in ('base8','base12','base16','balanced12','balanced16'):
            for w in WIDTHS:
                assert d[case,1.97,w]['margin']>0
        for case in ('dark12','left8','right8','wrong8'):
            assert all(d[case,1.97,w]['margin']<0 for w in WIDTHS)
        assert len(rows)==1104 and len(set((v['case'],v['row']) for v in rows))==88
        for w,reference in zip(WIDTHS,(9.33537,11.4818,3.21545)):
            a,b,c=[abs(d['base'+str(n),1.97,w]['M']-reference) for n in (8,12,16)]
            assert a>b>c and c < .03*reference
            for name in ('small8','medium8','large8','small12','medium12','large12'):
                assert d[name,1.97,w]['margin']>0
            assert d['jitter8',1.97,w]['margin']<0
            assert d['timing12',2.25,w]['margin']<0
            assert d['balanced16',1.97,w]['overlap'] < 2e-6
        levels=[abs(x) for x in d['balanced16',1.97,1.]['q']]
        assert max(levels)/min(levels)<1.04 and min(levels)>18
        print("Receiver checks passed.")


if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results/receiver.csv'
    report(path,'--partial' in sys.argv)
