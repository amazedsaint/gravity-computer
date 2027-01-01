"""Validate the four-row sufficient statistics. No dynamics are run here."""
import argparse
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
ARCHIVE=ROOT/'results/pump.json'
TAGS=('base8 plus8 minus8 weak8 dark8 base12 plus12 minus12 weak12 dark12 '
      'bright8 brightOnly8 strong8 reverse8 halfstep8 wider8 plus16 '
      'lateBase8 latePlus8 latePlus12 base16').split()


def summarize(tag,row):
    config=row['config']
    eps=config['eps']
    erased=config['erase']
    assert config['n']==int(tag[-2:] if tag[-1]!='8' else '8')
    assert config.get('late',False)==tag.startswith('late')
    assert (config['polar']=='D')==tag.startswith('bright')
    assert erased==(tag.startswith('dark') or 'Only' in tag)
    assert eps==(.005 if tag.startswith('weak') else .01)
    assert config['margin']==int(tag.startswith(('wider','late')))
    assert config['cfl']==(.16 if tag.startswith('halfstep') else .32)
    expected=0 if 'base' in tag.lower() else (
        -1 if tag.startswith('minus') else dict(strong8=3,reverse8=-3).get(tag,1))
    assert config['pump']==expected
    assert row['mass']>0 and row['overlap']<1e-11 and row['initial_H']<.03
    assert len(row['ports'])==2
    outputs=[]
    for port in row['ports']:
        assert [a['width'] for a in port]==[1.,.5]
        for a in port:
            g=np.array(a['gram'])
            assert g.shape==(3,3) and np.allclose(g,g.T,atol=1e-19)
            assert np.isclose(g[2,2],a['mixed']**2,rtol=1e-9,atol=1e-30)
            assert np.isfinite(a['gauge']).all()
            check_dist=[g[0,0],g[1,1],g[0,0]+g[1,1]-2*g[0,1]]
            assert np.allclose(check_dist,np.square(a['history']),rtol=1e-8,atol=1e-25)
            assert (np.array(a['child']['relative'])>=0).all()
            predicted=np.square(np.array(a['norms'])/eps)+1-(
                2*np.array([-1,-1,-1,1])*a['z']['projection']/eps)
            assert np.allclose(predicted,np.square(a['z']['relative']),rtol=1e-9)
            if not erased:
                assert np.min(np.linalg.eigvalsh(g))>0
                h=g[:2,2]
                b2=4*(g[2,2]-h@np.linalg.solve(g[:2,:2],h))
                assert np.isclose(b2,a['blind']**2,rtol=1e-8,atol=1.e-30)
                assert 0<a['blind']<=2.000001*a['mixed']
            else:
                assert not g.any() and a['blind']==0
            assert np.isfinite(a['child']['projection']).all()
            y=np.array([-1,-1,-1,1])
            outputs.append([min(y*a['z']['projection'])/eps,
                            max(a['child']['relative']),a['blind']/eps,
                            min(a['history'])/eps,max(a['gauge'])])
    # Two ports related by rotation around x.
    assert np.allclose(outputs[:2],outputs[2:],atol=2e-11,rtol=3e-6)
    sh=np.array(row['shell_grams'])
    assert sh.shape==(3,4,4) and np.isfinite(sh).all()
    assert np.allclose(sh,sh.transpose(0,2,1)) and np.min(np.linalg.eigvalsh(sh))>-1.e-16
    if erased:
        assert not sh.any()
        shell=[0.]*3
    else:
        shell=[np.sqrt(sh[:,2,2]).min()/eps,
               (sh[:,0,2]/np.sqrt(sh[:,0,0]*sh[:,2,2])).min(),
               np.sqrt(sh[:,2,2]/sh[:,3,3]).min()]
    if tag.startswith('late'):
        sm=np.array(row['shell_mixed'])
        assert sm.shape==(4,4) and np.linalg.eigvalsh(sm).min()>-1.e-22
        shell.append(np.sqrt(sm[2,2])/eps)
    print(tag,*(f'{z:.7g}' for z in [row['mass'],row['initial_H'],*outputs[0],outputs[1][2],*shell]))
    return np.array(outputs)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--collect',type=Path,help='directory created by pump_cases.sh')
    parser.add_argument('--preview',action='store_true',help='check finished rows only, do not save')
    args=parser.parse_args()
    if args.collect:
        runs={p.stem:json.loads(p.read_text()) for p in sorted(args.collect.glob('*.json'))}
    else:
        runs=json.loads(ARCHIVE.read_text())
    if not args.preview:
        assert set(runs)==set(TAGS),set(TAGS)^set(runs)
    print('case mass H0 margin/eps childError best/eps history/eps Crel halfBest/eps outer/eps match outToIn [outerMixed/eps]')
    out={k:summarize(k,runs[k]) for k in TAGS if k in runs}
    if args.preview:
        return
    solves=sum(1 if r['config']['erase'] else 4 for r in runs.values())
    assert solves==75
    for n in ('8','12','16'):
        base,plus=out['base'+n],out['plus'+n]
        assert np.all(base[:,0]>0) and np.all(plus[::2,0]<0)
        assert np.all((plus[:,2]/base[:,2]>.98)&(plus[:,2]/base[:,2]<1.02))
        assert np.all(plus[:,2]<1e-4) and np.all(plus[::2,1]>1)
        if n!='16':
            ratio=out['weak'+n][:,2]/plus[:,2]
            assert np.all(abs(ratio-.5)<.01)
        print('pump/off at n='+n,*(f'{r:.8f}' for r in plus[0:2,2]/base[0:2,2]))
    print('Validated',len(runs),'settings and',solves,'evolutions. Erasure runs are counted once.')
    if args.collect:
        ARCHIVE.write_text(json.dumps(runs,sort_keys=True,allow_nan=False,indent=1)+'\n')


if __name__=='__main__':
    main()
