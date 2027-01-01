"""Compare fixed-clock gates on nested grids of independent pump errors."""
import argparse
from pathlib import Path
import subprocess
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from gravity_computer.transport import propagate, score, CONTROLS


def sweep(binary, branch, ppm, side, n, count):
    a,b=CONTROLS[branch]
    planned=propagate(a,b,1024)
    args=[side,n,count,ppm*1e-6,a,b,*map(float,planned.phase_distance)]
    data=subprocess.check_output([binary,*map(str,args)])
    raw=np.frombuffer(data,dtype=np.float64).reshape(side,side,11)
    assert np.isfinite(raw).all() and raw[:,:,8].min()>.70
    for i in (0,4):
        A,C,B,D=raw[:,:,i:i+4].transpose(2,0,1)
        assert np.max(abs(A*D-B*C-1))<1e-10
    m=side//2
    delta=0.
    for i,j in [(x,y) for x in (0,m,side-1) for y in (0,m,side-1)]+[(m//2,m+11)]:
        t=propagate(a*(1+ppm*1e-6*(i/m-1)),b*(1+ppm*1e-6*(j/m-1)),n)
        expected=[*np.stack([t.A,t.C,t.B,t.D],1).ravel(),t.sampled_min,
                  *score(planned,t,samples=count+1)]
        delta=max(delta,np.max(abs(raw[i,j]-expected)))
    assert delta<2e-9
    errors=raw[:,:,9:].max(axis=2)
    keep=errors<.04
    radius=max(r for r in range(m+1) if keep[m-r:m+r+1,m-r:m+r+1].all())
    print(f'{branch} {ppm:2d} {side:3d} {n:3d} {count+1:4d} {keep.sum():5d}/{side**2} '
          f'{radius*ppm/m:9.6f} {errors.max():.8f} {raw[:,:,8].min():.8f} {delta:.2e}')
    return errors


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('binary',help='compiled sweep.cu')
    binary=parser.parse_args().binary
    print('CUDA float64, 16 cycles at 1024, 4% strict joint error, no refit')
    print('branch ppm side RK4 clock pass/total square_ppm max_error min_A CPU_delta')
    for branch in (0,1):
        for ppm in (1,10):
            a=sweep(binary,branch,ppm,129,128,256)
            b=sweep(binary,branch,ppm,257,256,512)
            diff=np.max(abs(a-b[::2,::2]))
            changed=np.sum((a<.04)!=(b[::2,::2]<.04))
            print(f'common nodes: max change {diff:.3e}, verdict changes {changed}')
            assert diff<1.e-5 and changed<5
            assert (b<.04).all() if ppm==1 else not (b<.04).all()
