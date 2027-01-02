"""Refresh the offline fork readings from the midpoint solver."""
from pathlib import Path
import json
import sys
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from gravity_computer.yaw import fork, target, BIAS
from gravity_computer.exchange import COEFF, STOP, aligned_pumps


def main():
    modes = [{},{'subtract':False},{'coupling':0.},{'ratio':.6}]
    tables = []
    for opts in modes:
        x,y,r,_,_ = fork(step=.25,**opts)
        if not opts:
            assert np.array_equal(x>0,y>0)
        print("Instantaneous signs differing from final writes",np.count_nonzero((x>0)!=(y>0)))
        tables.append(np.round(np.stack((x*1e6,r*1e6,y),axis=-1),7).tolist())
    assert 9.723==round(BIAS*1e6,3)
    print('Wrong writes and affected input indices')
    for block in tables:
        wrong = np.array(block)[:,:,2]*target()<0
        print(wrong.sum(),np.flatnonzero(wrong.any(axis=1)))
    def pairs(a):
        return [[z.real,z.imag] for z in a]
    data = dict(rows=tables,coef=pairs(COEFF),pumps=pairs(aligned_pumps()),time=STOP)
    file = ROOT/'examples/reference.html'
    start,end = '// solver data begin','// solver data end'
    html = file.read_text()
    assert html.count(start)==html.count(end)==1
    file.write_text(html.split(start)[0]+start+'\nconst data='+
                    json.dumps(data,separators=(',',':'))+'\n'+end+html.split(end)[1])


if __name__=='__main__':
    main()
