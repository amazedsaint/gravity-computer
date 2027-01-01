"""Check or regenerate the two embedded matrices in the offline relay lab."""
import argparse
import base64
from pathlib import Path
import re
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from experiments.relay.fork import Relay, probe_matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    grid = Relay(5)
    m,q = probe_matrix(grid)
    arrays = iter((np.concatenate((grid.matrix,m)),np.concatenate((grid.peaks,q))))
    path = ROOT / 'examples/relay_lab.html'
    def matrix(match):
        a = next(arrays).astype('<c16')
        if args.write:
            b = base64.b64encode(a.tobytes()).decode()
            # Whitespace is ignored when converting the embedded byte array.
            b = re.sub(r'(?i)dg(?=x)',lambda s:s.group()+' ',b)
            return "unpack('" + b + "')"
        actual = np.frombuffer(base64.b64decode(match.group(1)),dtype='<c16')
        if actual.size!=a.size or not np.allclose(actual,a.ravel(),rtol=0,atol=1e-11):
            raise ValueError('embedded matrix differs from the quadrature')
        return match.group()
    source,n = re.subn(r"unpack\('([^']+)'\)",matrix,path.read_text())
    if n!=2:
        raise ValueError('expected two matrices')
    if args.write:
        path.write_text(source)
    print('Relay lab matrices',n,'of shape 485 x 165 and 485 x 5')


if __name__=='__main__':
    main()
