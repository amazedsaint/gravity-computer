"""Embed reproducible offline curves and diode products, or verify them."""
from pathlib import Path
import json
import re
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.shape import ROLLS, select
from gravity_computer.handoff import cross_drive


def path(word,alternate):
    k = np.eye(3)
    rows = [[1.,1.]]
    norm = 1.
    for j in range(64):
        arm = int(word[j%len(word)])
        state = select(k,arm,roll=ROLLS[j%2 if alternate else 0][arm-1])
        k = state.precision
        norm *= state.norm_ratio
        rows.append([float(1/np.sqrt(np.linalg.eigvalsh(k)[-1])),norm])
    return rows


if __name__=='__main__':
    html = Path(__file__).resolve().parents[1]/'examples/shape.html'
    # Attenuate so isolating one large product never reaches the limiter.
    products = [abs(float(cross_drive(.00044,.000433436975,powers=(.001,1),gains=g)))/25
                for g in [(1,0,0,1),(0,1,1,0)]]
    values = dict(paths=[[path(w,a) for a in [False,True]] for w in ['1','2','12']],
                  products=products)
    page = html.read_text()
    if '--write' in sys.argv:
        html.write_text(re.sub('^const data=.*;$','const data='+json.dumps(values)+';',
                               page,flags=re.M))
    else:
        live = json.loads(re.search('^const data=(.*);$',page,re.M)[1])
        assert live.keys()==values.keys()
        for key in values:
            np.testing.assert_allclose(live[key],values[key],rtol=1.e-10,atol=0.)
        print('Checked 384 pump selections and both diode products.')
