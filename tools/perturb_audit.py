"""Test perturbations of whole inputs against a gain fixed by the clean table."""
from pathlib import Path
import sys
from receiver_audit import ROOT, data, SIGNS


def audit(perturbed,clean):
    baseline=list(data(clean))
    rows=list(data(perturbed))
    assert len(rows)==48
    print("24 fresh evolutions. Slopes use the same gain 1/(2 M) for each clean port.")
    for y in (-1.5,1.5):
        p={int(r['row'],2):r['p'] for r in baseline
           if r['case']=='balanced12' and r['width']==1 and r['y']==y}
        assert set(p)==set(range(4))
        denominator=(p[0]-p[1]-p[2]+p[3])/2
        assert denominator>0
        print("port",y,"2 M",f"{denominator:.10g}")
        print("perturbed input, row, lower and upper launch scale responses, slope, limiting slope")
        for case in ('left','both','right'):
            for i in range(4):
                a,b=1-2*(i//2),1-2*(i%2)
                x,y1=(a if case!='right' else 0),(b if case!='left' else 0)
                exact=(x*(b-1-a)+y1*(a-1-b))/2
                pair=sorted((max(r['sx'],r['sy']) if r['sx']+r['sy']>2 else min(r['sx'],r['sy']),r)
                            for r in rows if r['case']==case and int(r['row'],2)==i and r['y']==y)
                assert [s for s,r in pair]==[.95,1.05]
                for s,r in pair:
                    assert (r['sx'],r['sy'])==(s if x else 1,s if y1 else 1)
                    assert (r['theta'],r['eta'],r['eps'],r['t'],r['n'],r['width'])==(
                        .00285,-.00019665,.01,1.97,12,1)
                    assert r['p']*SIGNS[i]>0
                lo,hi=[r['p']/denominator for s,r in pair]
                slope=(hi-lo)/.1
                print(case,format(i,'02b'),*(f"{v:.7g}" for v in (lo,hi,slope,exact)))
                if (case,i) in (('left',1),('right',2)):
                    assert slope<-1
    print("Perturbation checks passed.")


if __name__=='__main__':
    paths=sys.argv[1:]
    audit(*(map(Path,paths) if paths else (ROOT/'results/perturb.csv',ROOT/'results/receiver.csv')))
