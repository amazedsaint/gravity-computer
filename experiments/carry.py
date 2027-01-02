"""Cross-check a loaded serial adder against every write and retained record."""
import io
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer.carry import (prepare, program, logic, recover, settled,
                                    BIAS, LEVEL, TILE, COMPACT)
from gravity_computer.balanced import TIME


def run(binary,width,words,steps=0,mode=0,rc=.1,*,archive=False):
    rows = program(width)
    bits = np.stack([prepare(width,*x) for x in words])
    goal,trace = logic(bits,rows)
    n = bits.shape[1]
    drive = np.array([[row.get(j,0) for j in range(n)] for row in rows])
    sign = drive[drive!=0]
    stream = io.StringIO()
    print(n,len(rows),steps,mode,rc,file=stream)
    np.savetxt(stream,np.vstack((drive,bits)),fmt='%d')
    raw = subprocess.check_output([binary],input=stream.getvalue(),text=True)
    data = np.loadtxt(io.StringIO(raw),ndmin=2)
    assert np.isfinite(data).all()
    x,y,end,extra = np.split(data,[len(sign),2*len(sign),2*len(sign)+n],axis=1)
    if archive:
        rows = []
        for j,w in enumerate(words):
            assert np.array_equal(y[j]>0,trace[j]) and np.array_equal(end[j]>0,goal[j])
            assert recover(end[j]>0)==(*w,sum(w))
            assert abs(extra[j,3:]).max()<1.e-10
            assert abs(extra[j,1]-extra[j,2])<2.e-10
            low = np.min(x[j]*sign*(2*trace[j].astype(int)-1))/BIAS
            error = np.max(abs(y[j]-np.where(trace[j],LEVEL,-LEVEL)))
            assert low>.99 and error<.0001
            rows.append(','.join([*(str(v) for v in w),str(recover(end[j]>0)[-1]), ''.join(map(str,(end[j]>0).astype(int))),
                        f'{low:.8f}',f'{error:.8e}',f'{extra[j,1]:.8e}',
                        f'{extra[j,2]:.8e}',f'{abs(extra[j,3:]).max():.3e}']))
        return rows
    bad = np.count_nonzero((y>0)!=trace)
    wrong = np.count_nonzero(np.any((end>0)!=goal,axis=1))
    values = (end[:,1:-2:8]>0)@(1<<np.arange(width))+(end[:,-2]>0)*(1<<width)
    miss = np.count_nonzero(values!=np.sum(words,axis=1))
    low = np.min(x*sign*(2*trace.astype(int)-1))/BIAS
    err = np.max(abs(y-np.where(trace,LEVEL,-LEVEL)))
    print(f'{width} {len(bits):3} {steps:3} {mode} {rc:5.1f} {y.size:6} {bad:5} {wrong:3} {miss:3} {low:10.6f} {err:.4e}')
    if mode==3:
        assert not np.any((y[:,:53]>0)!=trace[:,:53])
    if mode or rc>1:
        assert bad and wrong
    else:
        assert bad==wrong==miss==0 and low>.99 and err<.0001
        assert len(set(map(bytes,end>0)))==len(bits)
        for row,word in zip(end,words):
            assert recover(row>0)==(*word,sum(word))
        if steps:
            before,total,heat = extra[:,:3].T
            reset = abs(extra[:,3:]).max()
            print('  work before clear, through clear, heat (uJ ranges)',
                  ' '.join(f'{1e6*z.min():.4f}..{1e6*z.max():.4f}' for z in (before,total,heat)),
                  'reset peak rad',f'{reset:.3e}')
            assert reset<1e-10 and np.max(abs(total-heat))<2e-10
    return x,y,end


def main(binary):
    def words(n):
        return list(product(range(1<<n),range(1<<n),range(2)))
    for tile in (COMPACT,TILE):
        q = np.stack([prepare(1,*x,tile=tile) for x in words(1)])
        end,trace = logic(q,program(1,tile))
        print(len(tile),'ticks,',trace.shape[1],'writes, retained patterns',
              len(set(map(bytes,end[:,1:-2]))))
        for w,r in zip(words(1),end):
            print(*w,''.join(map(str,r.astype(int))))
    print('bits words steps control RC writes badWrites badRecords badSums minRead/B maxWriteRad')
    print('0 steps = settled estimate. Controls 1 no gravity, 2 uniform, 3 delete pair 9-10 only after tick 16')
    one = run(binary,1,words(1))
    q,x = settled(np.stack([prepare(1,*w) for w in words(1)]),program(1))
    assert np.max(abs(q-one[2]))<1e-12 and np.max(abs(x-one[0]))<1e-12
    for m in (0,1,2,3):
        run(binary,4,words(4),mode=m)
    for m in (0,1,2,3):
        run(binary,2,words(2),34,m)
    run(binary,2,words(2),34,rc=100.)
    cases = [(15,0,1),(15,15,1),(6,9,0),(5,6,1)]
    coarse = run(binary,4,cases)
    for s in (34,68,136):
        fine = run(binary,4,cases,s)
        print('  max sample and final angle differences (rad)',
              *(f'{np.max(abs(a-b)):.3e}' for a,b in zip(coarse,fine)))
        assert np.max(abs(coarse[0]-fine[0]))<1.e-7
        coarse = fine
    print('4-bit hours with preparation and clear',f'{130*34*TIME/3600:.4f}')


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'carry'
        subprocess.run(['g++','-O3','-ffp-contract=off','-std=c++17',
                        Path(__file__).with_suffix('.cpp'),'-o',path],check=True)
        if sys.argv[1:]==['--full']:
            from concurrent.futures import ThreadPoolExecutor
            words = list(product(range(16),range(16),range(2)))
            def batch(offset):
                return run(path,4,words[offset:offset+8],34,archive=True)
            print('a,b,cin,sum,final_labels,read_over_bias,write_error_rad,work_J,heat_J,reset_rad')
            with ThreadPoolExecutor(max_workers=3) as pool:
                for block in pool.map(batch,range(0,len(words),8)):
                    print(*block,sep='\n',flush=True)
        else:
            main(path)
