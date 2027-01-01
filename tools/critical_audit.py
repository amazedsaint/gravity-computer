"""Audit short vacuum evolution tables and compare measured receiver responses."""
import argparse
import json
from pathlib import Path
import sys
from math import isfinite, isclose

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gravity_computer.critical import compare_runs, background_bounds
from gravity_computer.diagnostics import screen_summaries

ARCHIVE = ROOT/"results/critical.json"
GRIDS = (16,24,32)
PORT_GRIDS = (8,12,16)


def collect(folder):
    result = {}
    for f in sorted(folder.glob('*.json*')):
        if f.suffix == '.jsonl':
            result[f.stem] = [json.loads(s) for s in f.read_text().splitlines()]
        elif f.suffix == '.json':
            result[f.stem] = json.loads(f.read_text())
    return result


def finite(x):
    if isinstance(x,dict):
        return all(map(finite,x.values()))
    if isinstance(x,list):
        return all(map(finite,x))
    return isinstance(x,str) or isfinite(x)


def check_sample(s):
    assert min(s['space'],s['time']) > 1e-8
    assert len(s['harmonic']) == 2 and min(s['harmonic']) >= 0
    assert len(s['spheres']) == 4
    for lo,hi,other_lo,other_hi in s['spheres']:
        assert lo <= hi and other_lo <= other_hi


def sphere_scan(data):
    print('Fixed t=.25, r=.375. n p rings steps box_side max_out max_in relative_C')
    stops = 0
    for key in [*(f'{prefix}{n}' for prefix in ('focus','refine') for n in GRIDS),
                'angle','smallstep','farther']:
        runs = data[key]
        focus = key.startswith('focus')
        refine = key.startswith('refine')
        assert [d['p'] for d in runs] == ([1,10,30,100,300,1000,3000] if focus else
                                         [1500,2000,2500,3000] if refine else [3000])
        for d in runs:
            n = d['n']
            assert n == (int(key[-2:]) if focus or refine else 32)
            assert d['status']=='unresolved' and 0 <= d['residual'] <= 2e-12
            assert d['mass']>0 and d['initial_H']>=0
            assert d['side']==(4 if key=='farther' else 3)
            assert d['rings']==(12 if focus else 48 if key in ('angle','smallstep') else 24)
            assert d['steps']==({16:17,24:25,32:34}[n] if key!='smallstep' else 67)
            samples = d['samples']
            assert samples and all(s['t']==i/4 for i,s in enumerate(samples))
            for s in samples:
                check_sample(s)
            if 'stop' in d:
                assert focus and d['stop']==len(samples)/4 <= .75 and d['reason']
                stops += 1
            else:
                assert len(samples)==(4 if focus else 2)
            if focus and d['p']!=3000:
                continue
            s = samples[1]
            out,inc = s['spheres'][2][1::2]
            print(n,int(d['p']),d['rings'],d['steps'],d['side'],f'{out:.7f} {inc:.7f}',f"{s['harmonic'][1]:.6g}")
            assert inc < 0 and (out < 0) == (d['p']>=2500)
    print('Short scans with unresolved early stops:',stops,'of 21')
    print('Loaded p=2500, worst over four sign rows. n ADM initial_H max_out max_in relative_C')
    for n in GRIDS:
        d = data['loaded'+str(n)]
        assert d['n']==n and d['p']==2500 and d['eps']==.01 and d['status']=='unresolved'
        assert d["steps"]=={16:17,24:25,32:34}[n]
        assert d['residual'] <= 2e-12 and set(d['rows'])=={'00','01','10','11'}
        rows = list(d['rows'].values())
        for row in rows:
            check_sample(row)
        out,inc = [max(s['spheres'][2][k] for s in rows) for k in (1,3)]
        assert max(out,inc)<0
        print(n,*(f'{x:.8g}' for x in [d['mass'],d['initial_H'],out,inc,max(s['harmonic'][1] for s in rows)]))


def receivers(data):
    baseline = json.loads((ROOT/'results/pump.json').read_text())
    off = [baseline[f'base{n}'] for n in PORT_GRIDS]
    for n in PORT_GRIDS:
        d = data[f'plus{n}']
        original = baseline[f'plus{n}']
        assert d['config']==original['config']
        assert isclose(d['mass'],original['mass'],rel_tol=1e-8)
        for a,b in zip(d['ports'],original['ports'],strict=True):
            for i,j in zip(a,b,strict=True):
                for k in ('relative','projection'):
                    assert all(isclose(x,y,rel_tol=1e-6,abs_tol=1e-13)
                               for x,y in zip(i['child'][k],j['child'][k],strict=True))
        erased = data[f'erase{n}']
        assert erased['config']==dict(data[f'ten{n}']['config'],erase=True)
        assert all(s['mixed']==s['blind']==0 for port in erased['ports'] for s in port)
    print('Width p n q_left q_right max_error best_over_eps_max max_port_C')
    for i,width in enumerate((1.,.5)):
        for tag,p in (('base',0),('plus',1),('ten',10)):
            runs = off if not p else [data[f'{tag}{n}'] for n in PORT_GRIDS]
            for n,d in zip(PORT_GRIDS,runs):
                cfg = d['config']
                assert cfg['n']==n and cfg['pump']==p
                ports = [port[i] for port in d['ports']]
                report = screen_summaries([(s['child']['projection'],s['child']['relative'])
                                           for s in ports],cfg['eps'])
                assert not report.passes_waveform and not report.passes_direction
                print(width,p,n,*(f'{s.mixed:.7g}' for s in report.ports),
                      f'{report.worst_error:.7g}',f"{max(s['blind'] for s in ports)/cfg['eps']:.7g}",
                      f"{max(max(s['gauge']) for s in ports):.7g}")
            if p:
                for side,cmp in zip(('left','right'),compare_runs(runs,off,width)):
                    print(side,'min delta %.6g, spread %.6g, above spread %s' %
                          (min(cmp.delta),cmp.spread,cmp.above_spread))
    print('p=10 common subtraction: n width lower upper worst_middle')
    for n in PORT_GRIDS:
        for i in (0,1):
            ports = [port[i] for port in data[f'ten{n}']['ports']]
            b = [background_bounds(port,.01) for port in ports]
            assert all(1 < v.lower and abs(v.lower-v.upper)<1e-12 for v in b)
            print(n,ports[0]['width'],*(f'{x:.10g}' for x in
                [min(v.lower for v in b),max(v.upper for v in b),
                 max(max(v.midpoint_errors[1:3]) for v in b)]))
    print('Erased p=10, n and unit-width field norms relative to the live 00 row')
    for n in PORT_GRIDS:
        print(n,*(f"{a[0]['norms'][0]/b[0]['norms'][0]:.9g}" for a,b in zip(
            data[f'erase{n}']['ports'],data[f'ten{n}']['ports'])))


def sensitivity(data):
    print('Matched controls at half width. key n off on delta delta_per_eps on_error')
    for key in ('half','slow','wide'):
        off,on = [[data[f'{key}-{p}-{n}'] for n in (8,12)] for p in (0,10)]
        for n,a,b in zip((8,12),off,on,strict=True):
            assert a["config"]["n"]==b["config"]["n"]==n
            for r,p in [(a,0),(b,10)]:
                assert r['config']==dict(data['ten'+str(r['config']['n'])]['config'],
                    pump=p,eps=.005 if key=='half' else .01,
                    margin=int(key=='wide'),cfl=.16 if key=='slow' else .32)
        left,right = compare_runs(on,off,.5)
        for i,n in enumerate(left.resolutions):
            assert n == (8,12)[i]
            assert abs(left.delta[i]-right.delta[i])<1.e-12
            error = max(max(s[1]['child']['relative']) for s in on[i]['ports'])
            print(key,n,*(f'{v:.8g}' for v in [left.off[i],left.on[i],left.delta[i],
                                                left.delta[i]/on[i]['config']['eps'],error]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--collect',type=Path,help='read raw output directory')
    parser.add_argument('--save',type=Path,help='save a separate checked archive')
    args = parser.parse_args()
    data = collect(args.collect) if args.collect else json.loads(ARCHIVE.read_text())
    assert len(data)==33 and finite(data)
    sphere_scan(data)
    receivers(data)
    sensitivity(data)
    if args.save:
        args.save.write_text(json.dumps(data,indent=1,sort_keys=True,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
